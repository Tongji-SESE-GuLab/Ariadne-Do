//! Orthonormal Fourier sections in direct-space Å, evaluated with a
//! periodic separable Catmull–Rom interpolant. Contours are joined by
//! shared lattice edge, not by rounded plot coordinates.
use crate::{
    basis::values, cif::Block, fourier::Grid, geometry, lattice::*, model::Model, options::Args,
    report::Report,
};
use anyhow::{Context, Result, ensure};
use serde_json::{Value, json};
use std::{collections::HashMap, fmt::Write};

type XY = [f64; 2];
struct Frame {
    o: V,
    u: V,
    v: V,
    w: V,
    size: XY,
    n: [usize; 2],
    brief: String,
}
fn unit(v: V) -> Result<V> {
    v.try_normalize(1e-10)
        .context("section has no unique direction")
}
impl Frame {
    fn new(m: &Model, b: &Block, a: &Args) -> Result<Self> {
        let [x, y]: XY = values(&a.span)?
            .try_into()
            .ok()
            .context("provide --span width,height")?;
        ensure!(
            x >= 0.1 && y >= 0.1 && x.max(y) <= 12. * x.min(y),
            "use 0.1–100 Å with aspect ratio up to 12"
        );
        let mut preferred = None;
        let (mut o, w, brief) = if let Some(ref names) = a.atoms {
            let sel = a.labels()?;
            let p = geometry::points(m, b, &sel)?;
            match a.section_mode.as_str() {
                "perp" => {
                    let (o, w, _) = geometry::line(&p)?;
                    (o, w, format!("Perpendicular to {names}"))
                }
                "bisector" => {
                    ensure!(
                        p.len() == 3,
                        "angle bisector requires three atoms, vertex second"
                    );
                    let l = unit(p[0] - p[1])?;
                    let r = unit(p[2] - p[1])?;
                    preferred = Some(unit(l + r)?);
                    (p[1], unit(l - r)?, format!("Bisector of {names}"))
                }
                _ => {
                    let (o, w, _) = geometry::plane(&p)?;
                    preferred = Some(p[1] - p[0]);
                    (o, w, format!("Plane through {names}"))
                }
            }
        } else {
            ensure!(
                a.section_mode == "plane",
                "provide --atoms for a perpendicular or bisector"
            );
            let h: H = values(a.plane_hkl.as_deref().unwrap_or("0,0,1"))?
                .into_iter()
                .map(|q| {
                    ensure!(q.fract() == 0., "Miller indices must be integral");
                    Ok(q as i32)
                })
                .collect::<Result<Vec<_>>>()?
                .try_into()
                .ok()
                .context("provide three Miller indices")?;
            let frac = if a.map_type == "patterson" {
                V::zeros()
            } else {
                V::repeat(0.5)
            };
            (
                m.c.a * frac,
                unit(m.c.q(h))?,
                format!("({} {} {})", h[0], h[1], h[2]),
            )
        };
        if let Some(ref s) = a.center {
            o = if s.contains(',') {
                let f = values(s)?;
                ensure!(f.len() == 3, "provide a label or fractional x,y,z");
                m.c.a * V::from_column_slice(&f)
            } else {
                geometry::points(m, b, &[s])?[0]
            };
        }
        o += w * a.section_offset;
        let u = preferred
            .into_iter()
            .chain((0..3).map(|i| m.c.a.column(i).into_owned()))
            .find_map(|t| (t - w * w.dot(&t)).try_normalize(1e-9))
            .context("invalid section axes")?;
        let v = unit(w.cross(&u))?;
        let n =
            [x, y].map(|l| (((a.samples - 1) as f64 * l / x.max(y)).round() as usize + 1).max(3));
        Ok(Self {
            o,
            u,
            v,
            w,
            size: [x, y],
            n,
            brief,
        })
    }
    fn xy(&self, i: usize, j: usize) -> XY {
        std::array::from_fn(|k| self.size[k] * ([i, j][k] as f64 / (self.n[k] - 1) as f64 - 0.5))
    }
    fn frac(&self, c: &Cell, [x, y]: XY) -> V {
        c.inv * (self.o + x * self.u + y * self.v)
    }
    fn sites(&self, m: &Model, a: &Args) -> Result<Vec<Value>> {
        if a.map_type == "patterson" || a.slab == 0. {
            return Ok(vec![]);
        }
        let [x, y] = self.size.map(|t| t / 2.);
        let rad = x.hypot(y).hypot(a.slab);
        let center = m.c.inv * self.o;
        let mut ans = Vec::new();
        let work =
            m.c.recip
                .iter()
                .map(|q| (2. * rad * q).floor() + 1.)
                .product::<f64>()
                * m.images.len() as f64;
        ensure!(
            work < 1e8,
            "reduce section span or disable site projections with --slab 0"
        );
        for (i, im) in m.images.iter().enumerate() {
            let at = m.atom(i);
            if at.occ <= 0. || a.hide_h && at.h() {
                continue;
            }
            m.c.shifts(im.p - center, rad, |s, d, _| {
                let (u, v, w) = (d.dot(&self.u), d.dot(&self.v), d.dot(&self.w));
                if u.abs() > x || v.abs() > y || w.abs() > a.slab || ans.len() > 25000 {
                    return;
                }
                let mut site = m.trace(i, s);
                site["x_A"] = json!(u);
                site["y_A"] = json!(v);
                site["height_A"] = json!(w);
                site["element"] = json!(at.el);
                ans.push(site);
            });
        }
        ensure!(
            ans.len() <= 25000,
            "too many site projections, reduce --slab or --span"
        );
        ans.sort_by(|a, b| {
            a["height_A"]
                .as_f64()
                .unwrap()
                .abs()
                .total_cmp(&b["height_A"].as_f64().unwrap().abs())
        });
        Ok(ans)
    }
}
fn kernel(t: f64) -> [f64; 4] {
    let t2 = t * t;
    let t3 = t * t2;
    [
        -0.5 * t + t2 - 0.5 * t3,
        1. - 2.5 * t2 + 1.5 * t3,
        0.5 * t + 2. * t2 - 1.5 * t3,
        0.5 * t3 - 0.5 * t2,
    ]
}
pub(crate) fn sample(g: &Grid, d: &[f64], f: V) -> f64 {
    let xyz = V::from_fn(|k, _| f[k].rem_euclid(1.) * g.n[k] as f64);
    let base = xyz.map(f64::floor);
    let [x, y, z] = ivec(base);
    let [a, b, c] = std::array::from_fn(|k| kernel(xyz[k] - base[k]));
    let mut sum = 0.;
    for (k, &w) in c.iter().enumerate() {
        for (j, &q) in b.iter().enumerate() {
            let mut s = 0.;
            for (i, &p) in a.iter().enumerate() {
                s += p * d[g.idx([x + i as i32 - 1, y + j as i32 - 1, z + k as i32 - 1])];
            }
            sum += s * w * q;
        }
    }
    sum
}
// Grid edges numbered 2*i for right and 2*i+1 for up. The bilinear
// asymptotic decider uses the sign of the alternating products at saddles.
fn lines(z: &[f64], [nx, ny]: [usize; 2], level: f64) -> Result<Vec<Vec<XY>>> {
    let mut edges: HashMap<usize, Vec<usize>> = HashMap::new();
    let mut order = Vec::new();
    let mut connect = |a: usize, b: usize| {
        if !edges.contains_key(&a) {
            order.push(a)
        }
        if !edges.contains_key(&b) {
            order.push(b)
        }
        edges.entry(a).or_default().push(b);
        edges.entry(b).or_default().push(a);
    };
    for y in 0..ny - 1 {
        for x in 0..nx - 1 {
            let k = x + nx * y;
            let [a, b, c, d] = [k, k + 1, k + nx + 1, k + nx].map(|i| z[i] - level);
            let mask = usize::from(a >= 0.)
                + 2 * usize::from(b >= 0.)
                + 4 * usize::from(c >= 0.)
                + 8 * usize::from(d >= 0.);
            let (lo, r, hi, l) = (2 * k, 2 * k + 3, 2 * (k + nx), 2 * k + 1);
            match mask {
                1 | 14 => connect(l, lo),
                2 | 13 => connect(lo, r),
                3 | 12 => connect(l, r),
                4 | 11 => connect(r, hi),
                6 | 9 => connect(lo, hi),
                7 | 8 => connect(hi, l),
                5 | 10 if a * c > b * d => {
                    connect(lo, r);
                    connect(hi, l)
                }
                5 | 10 => {
                    connect(l, lo);
                    connect(r, hi)
                }
                _ => {}
            }
        }
    }
    ensure!(
        edges.len() <= 500_000,
        "too many intersections on one level, reduce sampling density"
    );
    let point = |id: usize| {
        let i = id / 2;
        let j = i + if id % 2 == 0 { 1 } else { nx };
        let t = ((level - z[i]) / (z[j] - z[i])).clamp(0., 1.);
        [
            (i % nx) as f64 + if id % 2 == 0 { t } else { 0. },
            (i / nx) as f64 + if id % 2 == 1 { t } else { 0. },
        ]
    };
    // Walk open curves from the window borders, then closed components.
    order.sort_by_key(|key| edges[key].len());
    let mut curves = Vec::new();
    for start in order {
        if !edges.contains_key(&start) {
            continue;
        }
        let mut k = start;
        let mut prev = usize::MAX;
        let mut path = Vec::new();
        loop {
            path.push(point(k));
            let Some(link) = edges.remove(&k) else { break };
            let Some(&next) = link.iter().find(|&&n| n != prev) else {
                break;
            };
            prev = k;
            k = next;
        }
        if path.len() > 1 {
            curves.push(path)
        }
    }
    Ok(curves)
}
fn levels(a: &Args, r: &Report) -> Result<Vec<f64>> {
    let mut levels = if let Some(ref raw) = a.levels {
        raw.split(',')
            .map(|s| s.trim().parse::<f64>())
            .collect::<Result<Vec<_>, _>>()?
    } else {
        let sigma = r.metrics["map_rms"];
        if sigma < 1e-12 {
            return Ok(vec![]);
        }
        let mult: &[f64] = if a.map_type == "difference" {
            &[-6., -5., -4., -3., -2., 2., 3., 4., 5., 6.]
        } else {
            &[1., 2., 3., 4., 6., 8., 12., 16., 24., 32.]
        };
        mult.iter().map(|s| sigma * s).collect()
    };
    ensure!(
        levels.len() <= 64 && levels.iter().all(|x| x.is_finite() && x.abs() <= 1e10),
        "use up to 64 finite contour levels"
    );
    levels.sort_by(f64::total_cmp);
    levels.dedup();
    Ok(levels)
}
fn esc(x: &str) -> String {
    html_escape::encode_text(x).into_owned()
}
fn signed_color(x: f64) -> &'static str {
    if x < 0. {
        "#b23c25"
    } else if x > 0. {
        "#4b5ab7"
    } else {
        "#78828b"
    }
}
struct Plot<'a> {
    frame: &'a Frame,
    sites: &'a [Value],
    levels: &'a [f64],
    kind: &'a str,
    units: &'a str,
}
impl Plot<'_> {
    fn render(&self, z: &[f64], a: &Args, r: &mut Report) -> Result<String> {
        let f = self.frame;
        let [nx, ny] = f.n;
        let [sx, sy] = f.size;
        let scale = (880. / sx).min(730. / sy);
        let (w, h) = (sx * scale, sy * scale);
        let width = (w + 156.).max(810.);
        let height = h + 192.;
        let (left, top) = ((width - w) / 2., 92.);
        let mut svg = String::new();
        write!(
            svg,
            r#"<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width:.2} {height:.2}" width="{width:.0}" height="{height:.0}"><title>{} map · {}</title>"#,
            self.kind,
            esc(&f.brief)
        )?;
        write!(
            svg,
            r##"<rect width="100%" height="100%" fill="#fff"/><g font-family="Helvetica,Arial,sans-serif" fill="#182d3c"><text x="32" y="36" font-size="23" font-weight="bold">{} density</text><text x="32" y="62" font-size="15">{}</text>"##,
            match self.kind {
                "fo" => "Observed",
                "fc" => "Calculated",
                "2fo-fc" => "2Fo − Fc",
                "patterson" => "Patterson",
                "solvent" => "Solvent",
                _ => "Difference",
            },
            esc(&f.brief.chars().take(44).collect::<String>())
        )?;
        write!(
            svg,
            r##"<text x="{}" y="35" font-size="15" text-anchor="end">{} × {} samples   ·   {} </text><text x="{}" y="61" font-size="15" text-anchor="end">Offset {:+.3} Å   ·   σ {:.4}</text>"##,
            width - 32.,
            nx,
            ny,
            self.units,
            width - 32.,
            a.section_offset,
            r.metrics["map_rms"]
        )?;
        write!(
            svg,
            r##"<g transform="translate({left:.4},{top:.4})"><rect width="{w}" height="{h}" fill="#fcfcff" stroke="#7b829f"/>"##
        )?;
        for (len, px, horizontal) in [(sx, w, true), (sy, h, false)] {
            let raw = len / (px / 100.).max(1.);
            let p10 = 10f64.powf(raw.log10().floor());
            let step = [1., 2., 2.5, 5., 10.]
                .into_iter()
                .map(|t| t * p10)
                .find(|&s| s >= raw)
                .unwrap_or(10. * p10);
            let n = (len * 0.49999 / step).floor() as i32;
            for i in -n..=n {
                let d = step * i as f64;
                let t = px / 2. + d * scale;
                let label = format!("{:.3}", if horizontal || d == 0. { d } else { -d });
                let label = label
                    .trim_end_matches('0')
                    .trim_end_matches('.')
                    .replace("-", "−");
                if horizontal {
                    write!(
                        svg,
                        r##"<path stroke="#dce0f0" d="M{t:.2} 0V{h}"/><text x="{t:.2}" y="{}" text-anchor="middle" font-size="13">{label}</text>"##,
                        h + 19.
                    )?;
                } else {
                    write!(
                        svg,
                        r##"<path stroke="#dce0f0" d="M0 {t:.2}H{w}"/><text x="-9" y="{}" text-anchor="end" font-size="13">{label}</text>"##,
                        t + 4.
                    )?;
                }
            }
        }
        write!(
            svg,
            r#"<text x="{}" y="{}" text-anchor="middle" font-size="15">u (Å)</text><text transform="translate(-53,{}) rotate(-90)" text-anchor="middle" font-size="15">v (Å)</text>"#,
            w / 2.,
            h + 40.,
            h / 2.
        )?;
        let mut stats = Vec::new();
        let mut total = 0usize;
        for &level in self.levels {
            let curves = lines(z, f.n, level)?;
            let n: usize = curves.iter().map(|p| p.len() - 1).sum();
            total += n;
            ensure!(
                total <= 1_200_000,
                "reduce --levels or --samples to render this section"
            );
            stats.push(json!({"level":level,"curves":curves.len(),"segments":n}));
            if n == 0 {
                continue;
            }
            let dash = if level < 0. {
                r#" stroke-dasharray="4 2.5""#
            } else {
                ""
            };
            write!(
                svg,
                r#"<path fill="none" stroke="{}" stroke-width="1.35" stroke-linejoin="round"{dash} data-density="{level}" d=""#,
                signed_color(level)
            )?;
            for line in &curves {
                for (i, &[x, y]) in line.iter().enumerate() {
                    write!(
                        svg,
                        "{}{:.2},{:.2}",
                        if i == 0 { 'M' } else { 'L' },
                        w * x / (nx - 1) as f64,
                        h - h * y / (ny - 1) as f64
                    )?;
                }
            }
            write!(svg, r#""><title>{level:.6} {}</title></path>"#, self.units)?;
        }
        let mut occupied: Vec<(f64, f64, f64)> = Vec::new();
        for atom in self.sites {
            let name = atom["atom"].as_str().unwrap_or("");
            let x = w / 2. + scale * atom["x_A"].as_f64().unwrap();
            let y = h / 2. - scale * atom["y_A"].as_f64().unwrap();
            write!(
                svg,
                r##"<circle cx="{x:.2}" cy="{y:.2}" r="3.9" fill="#1c2837" stroke="#fff" stroke-width="1.4"><title>{}  {:+.3} Å</title></circle>"##,
                esc(name),
                atom["height_A"].as_f64().unwrap()
            )?;
            if a.labels == "none" || a.labels == "auto" && self.sites.len() > 160 {
                continue;
            }
            let size = name.chars().count() as f64 * 8. + 2.;
            let choices = [
                (x + 6., y - 6.),
                (x + 6., y + 17.),
                (x - size - 6., y - 6.),
                (x - size - 6., y + 17.),
            ];
            let choice = choices.into_iter().find(|&(p, q)| {
                p >= 1.
                    && p + size < w
                    && q > 14.
                    && q < h - 2.
                    && occupied
                        .iter()
                        .all(|&(s, t, l)| (t - q).abs() > 16. || s > p + size || p > s + l)
            });
            if choice.is_none() && a.labels != "all" {
                continue;
            }
            let (x, y) = choice.unwrap_or(choices[0]);
            occupied.push((x, y, size));
            write!(
                svg,
                r##"<text x="{x:.2}" y="{y:.2}" font-size="14" font-weight="bold" stroke="#fff" stroke-width="3" paint-order="stroke">{}</text>"##,
                esc(name)
            )?;
        }
        let txt = self
            .levels
            .iter()
            .map(|n| format!("{n:.3}"))
            .collect::<Vec<_>>()
            .join(", ");
        let summary = if self.levels.len() > 8 || txt.len() > 65 {
            format!(
                "{} levels  ·  {:.4} to {:.4}",
                self.levels.len(),
                self.levels[0],
                self.levels.last().unwrap()
            )
        } else if txt.is_empty() {
            "Flat map".into()
        } else {
            txt.clone()
        };
        write!(
            svg,
            r##"</g><g transform="translate(30,{})" font-size="14"><path d="M0 -5H30" stroke="#4b5ab7" stroke-width="2"/><text x="38">Positive</text><path d="M115 -5H145" stroke="#b23c25" stroke-dasharray="4 3" stroke-width="2"/><text x="153">Negative</text><text x="{}" text-anchor="end">{}<title>{}</title></text></g></g></svg>"##,
            height - 23.,
            width - 60.,
            esc(&summary),
            esc(&txt)
        )?;
        r.put("contours", stats);
        r.count("contour_segments", total);
        Ok(svg)
    }
}
pub fn run(
    m: &Model,
    b: &Block,
    grid: &Grid,
    d: &[f64],
    a: &Args,
    r: &mut Report,
    kind: &str,
) -> Result<()> {
    let f = Frame::new(m, b, a)?;
    let [nx, ny] = f.n;
    let mut z = Vec::with_capacity(nx * ny);
    let mut min = (f64::INFINITY, 0, 0);
    let mut max = (f64::NEG_INFINITY, 0, 0);
    for j in 0..ny {
        for i in 0..nx {
            let value = sample(grid, d, f.frac(&m.c, f.xy(i, j)));
            z.push(value);
            if value < min.0 {
                min = (value, i, j)
            }
            if value > max.0 {
                max = (value, i, j)
            }
        }
    }
    let point = |(value, i, j)| {
        let xy = f.xy(i, j);
        json!({"density":value,"xy_A":xy,"fractional":f.frac(&m.c,xy).as_slice()})
    };
    let sites = f.sites(m, a)?;
    let lev = levels(a, r)?;
    let units = if r.info.contains_key("map_units") {
        "I Å⁻³"
    } else if kind == "patterson" {
        "e² Å⁻³"
    } else {
        "e Å⁻³"
    };
    r.metric("section_min", min.0);
    r.metric("section_max", max.0);
    r.put("section",json!({"description":f.brief,"axes_cartesian":[f.u.as_slice(),f.v.as_slice(),f.w.as_slice()],
        "center_fractional":(m.c.inv*f.o).as_slice(),"span_A":f.size,"shape_xy":f.n,"order":"row j increases along v, column i along u, centred extent includes endpoints",
        "units":units,"interpolation":"periodic tricubic Catmull-Rom","contour_levels":lev,"min":point(min),"max":point(max)}));
    let plot = Plot {
        frame: &f,
        sites: &sites,
        levels: &lev,
        kind,
        units,
    };
    if a.output_format() == "csv" && a.table.is_none() {
        let mut csv = String::from("i,j,u_A,v_A,frac_x,frac_y,frac_z,density\n");
        for (k, t) in z.iter().enumerate() {
            let (i, j) = (k % nx, k / nx);
            let xy = f.xy(i, j);
            let p = f.frac(&m.c, xy);
            writeln!(
                csv,
                "{i},{j},{:.9},{:.9},{:.10},{:.10},{:.10},{t:.12}",
                xy[0], xy[1], p.x, p.y, p.z
            )?;
        }
        r.put("content", csv);
        r.info("export_format", "csv");
    } else {
        let svg = plot.render(&z, a, r)?;
        if a.output_format() == "svg" || a.session {
            r.put("content", svg);
            r.info("export_format", "svg")
        }
    }
    if a.full || a.table.as_deref() == Some("section_values") {
        r.put("section_values", z.chunks_exact(nx).collect::<Vec<_>>())
    }
    r.put("section_sites", sites);
    Ok(())
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn periodic_nodes_and_saddle() {
        let g = Grid {
            n: [5, 6, 7],
            len: 210,
        };
        let v = (0..g.len).map(|i| (i as f64).sin()).collect::<Vec<_>>();
        for i in 0..g.len {
            assert!((sample(&g, &v, g.frac(i) + V::new(-3., 0., 1.)) - v[i]).abs() < 1e-12)
        }
        let a = lines(&[2., -1., -1., 2.], [2, 2], 0.).unwrap();
        assert_eq!(a.len(), 2);
        assert!(a.iter().all(|curve| curve[0][0] > 0.5 || curve[0][1] > 0.5));
        let b = lines(&[0., 0., 0., 0., 1., 0., 0., 0., 0.], [3, 3], 0.5).unwrap();
        assert_eq!(b.len(), 1);
        assert_eq!(b[0].len(), 5);
        assert_eq!(b[0].first(), b[0].last());
    }
}
