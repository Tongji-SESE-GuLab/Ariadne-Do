//! Editable vector diagrams, directly projected from Cartesian positions,
//! periodic connectivity and displacement covariance tensors.
mod interactive;
use crate::{
    cif::Block,
    graph::{Graph, add, sub},
    lattice::*,
    model::Model,
    options::Args,
    report::Report,
};
use anyhow::{Context, Result, ensure};
use html_escape::encode_text as esc;
use nalgebra::{Matrix2, Vector2};
use serde_json::json;
use std::{
    collections::{BTreeMap, BTreeSet},
    f64::consts::PI,
    fmt::Write,
};

type Site = (usize, H);
type Point = Vector2<f64>;
fn color(el: &str) -> &'static str {
    match el {
        "H" | "D" => "#ebedf6",
        "C" => "#485766",
        "N" => "#316bc0",
        "O" => "#d74746",
        "F" => "#83bdfa",
        "P" => "#de852d",
        "S" => "#d5a620",
        "Cl" => "#9964d8",
        "Br" => "#a94835",
        "I" => "#7d52a5",
        "Na" | "K" | "Li" => "#7a63b2",
        "Fe" => "#bb6334",
        "Cu" => "#3d7dbc",
        "Ag" => "#7993ab",
        "Au" => "#ce9025",
        "Co" => "#5062aa",
        "Ni" => "#9950bf",
        "Zn" => "#7289a3",
        "Zr" => "#4895d4",
        "Cd" => "#9b79af",
        "Si" => "#d18e62",
        _ => "#77849e",
    }
}
fn sphere(p: f64) -> f64 {
    // Quantile of sqrt(chi-square_3). Evaluate the Maxwell distribution.
    let (mut lo, mut hi) = (0., 10.);
    for _ in 0..60 {
        let q: f64 = (lo + hi) / 2.;
        let x = q / 2f64.sqrt();
        let t = 1. / (1. + 0.3275911 * x);
        let erf = 1.
            - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - 0.284496736) * t
                + 0.254829592)
                * t
                * (-x * x).exp();
        let v = erf - (2. / PI).sqrt() * q * (-0.5 * q * q).exp();
        if v < p { lo = q } else { hi = q }
    }
    (lo + hi) * 0.5
}
fn vector(view: &str) -> Result<V> {
    let v = match view.trim_end_matches('*').to_ascii_lowercase().as_str() {
        "a" | "x" => V::x(),
        "b" | "y" => V::y(),
        "c" | "z" => V::z(),
        "iso" => V::new(1., 1., 0.86),
        x => {
            let parts = x
                .split([',', ' '])
                .filter(|s| !s.is_empty())
                .map(|s| s.parse())
                .collect::<std::result::Result<Vec<f64>, _>>()?;
            ensure!(
                parts.len() == 3,
                "--view requires a, b, c, iso or three integers"
            );
            V::from_column_slice(&parts)
        }
    };
    ensure!(
        v.iter().all(|x| x.is_finite() && x.abs() < 1e4) && v.norm() > 1e-9,
        "invalid view"
    );
    Ok(v)
}
fn camera(n: V, hint: V) -> M {
    let z = n.normalize();
    let mut x = hint - z * z.dot(&hint);
    if x.norm() < 1e-7 {
        x = if z.x.abs() < 0.7 { V::x() } else { V::y() };
        x -= z * z.dot(&x)
    }
    let x = x.normalize();
    let y = x.cross(&z);
    M::from_columns(&[x, y, z]).transpose()
}
fn header(title: &str, subtitle: &str) -> String {
    format!(
        r##"<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1120 890" width="1120" height="890" font-family="Helvetica,Arial,sans-serif" fill="#173044" stroke-linecap="round" stroke-linejoin="round">
<title>{}</title><rect width="1120" height="890" fill="#fff"/><g id="heading"><text x="52" y="53" font-size="25" font-weight="600">{}</text><text x="1068" y="53" font-size="16" text-anchor="end" fill="#516878">{}</text><path stroke="#e2e5f5" d="M52 76H1068"/></g>
"##,
        esc(title),
        esc(&crate::tui::truncate(title, 44)),
        esc(&crate::tui::truncate(subtitle, 67))
    )
}
fn view_sites(m: &Model, g: &Graph, a: &Args) -> Result<Vec<Site>> {
    let mut selected = BTreeSet::new();
    if let Some(names) = a.atoms.as_ref() {
        let labels = names
            .split(',')
            .map(|s| m.atom_id(s.trim()))
            .collect::<Result<Vec<_>>>()?;
        if labels.len() == 1 {
            let i = m.origin[labels[0]];
            let p = m.images[i].p;
            selected.insert((i, [0; 3]));
            for (j, im) in m.images.iter().enumerate() {
                m.c.shifts(im.p - p, a.radius, |s, _, _| {
                    selected.insert((j, s));
                })
            }
        } else {
            let mut prev = None;
            for label in labels {
                let i = m.origin[label];
                let p = m.images[i].p;
                let shift = prev.map_or([0; 3], |old| m.c.nearest(p - old).0);
                selected.insert((i, shift));
                prev = Some(p + vec(shift));
            }
        }
    } else if a.packing {
        for (i, x) in m.images.iter().enumerate() {
            let options: [Vec<i32>; 3] = std::array::from_fn(|j| {
                if x.p[j] < 1e-7 {
                    vec![0, 1]
                } else if x.p[j] > 1. - 1e-7 {
                    vec![-1, 0]
                } else {
                    vec![0]
                }
            });
            for &h in &options[0] {
                for &k in &options[1] {
                    for &l in &options[2] {
                        selected.insert((i, [h, k, l]));
                    }
                }
            }
        }
    } else {
        // Lift each first independent molecular component through its bond
        // translations. For infinite components retain one ASU plus ligands.
        let mut represented = BTreeSet::new();
        for &i in &m.origin {
            if represented.contains(&m.images[i].site) {
                continue;
            }
            let id = g.component[i];
            let base = m.images[i].shift.map(|x| -x);
            if g.basis[id].is_empty() {
                let offset = sub(base, g.offset[i]);
                for (j, im) in m.images.iter().enumerate() {
                    if g.component[j] == id {
                        selected.insert((j, add(offset, g.offset[j])));
                        represented.insert(im.site);
                    }
                }
            } else {
                selected.insert((i, base));
                for edge in &g.adj[i] {
                    let j = edge.to;
                    if m.atom(i).e().metal
                        || m.images[j].op != m.images[m.origin[m.images[j].site]].op
                        || m.images[i].shift != m.images[j].shift
                    {
                        selected.insert((j, add(base, edge.s)));
                    }
                }
            }
        }
    }
    let out = selected
        .into_iter()
        .filter(|&(i, _)| (!a.hide_h || !m.atom(i).h()) && m.atom(i).occ > 0.)
        .collect::<Vec<_>>();
    ensure!(
        !out.is_empty() && out.len() < 20000,
        "select between 1 and 19999 sites"
    );
    Ok(out)
}
/// One finite shell around the displayed metal centres. Extending only
/// this frozen list avoids growing an entire coordination network.
fn complete_shell(m: &Model, g: &Graph, sites: &mut Vec<Site>) -> Result<usize> {
    let base = sites.len();
    let mut known = sites.iter().copied().collect::<BTreeSet<_>>();
    for k in 0..base {
        let (i, t) = sites[k];
        if !m.atom(i).e().metal {
            continue;
        }
        for edge in &g.adj[i] {
            let j = edge.to;
            if m.atom(j).h() || m.atom(j).occ <= 0. {
                continue;
            }
            let ligand = (j, add(t, edge.s));
            if known.insert(ligand) {
                sites.push(ligand);
                ensure!(
                    sites.len() < 20000,
                    "reduce the site selection to complete the coordination shells"
                )
            }
        }
    }
    Ok(base)
}
fn choose_view(m: &Model, sites: &[Site]) -> M {
    // Rigid rotations only. Minimise overlap of projected thermal envelopes
    // across a deterministic Fibonacci sampling of the viewing hemisphere.
    let every = sites.len().div_ceil(260).max(1);
    let v = sites
        .iter()
        .step_by(every)
        .map(|&(i, s)| {
            let a = m.atom(i);
            let radius = if a.h() {
                0.15
            } else {
                (1.54 * a.u.unwrap_or(0.03).max(0.001).sqrt()).clamp(0.18, 0.55)
            };
            (m.c.a * (m.images[i].p + vec(s)), radius + 0.11)
        })
        .collect::<Vec<_>>();
    let mut best = (f64::INFINITY, M::identity());
    let samples = if v.len() < 100 { 420 } else { 128 };
    for i in 0..samples {
        let z = (i as f64 + 0.5) / samples as f64;
        let radial = (1. - z * z).sqrt();
        let theta = i as f64 * PI * (3. - 5f64.sqrt());
        let normal = V::new(radial * theta.cos(), radial * theta.sin(), z);
        let base = camera(normal, V::x());
        let mut score = 0.;
        for (i, (p, r)) in v.iter().enumerate() {
            for (q, s) in &v[..i] {
                let d = q - p;
                let d2 = (d.norm_squared() - d.dot(&normal).powi(2)).max(0.);
                let limit = (r + s).powi(2);
                score += if d2 < limit {
                    2. + 12. * (1. - d2 / limit)
                } else {
                    0.1 * limit / d2
                };
            }
        }
        if score > best.0 {
            continue;
        }
        for angle in 0..12 {
            let t = angle as f64 * PI / 12.;
            let (c, s) = (t.cos(), t.sin());
            let orient = M::new(c, s, 0., -s, c, 0., 0., 0., 1.) * base;
            let mut low = V::repeat(f64::INFINITY);
            let mut high = V::repeat(f64::NEG_INFINITY);
            for (p, _) in &v {
                let q = orient * p;
                low = low.inf(&q);
                high = high.sup(&q)
            }
            let span = high - low;
            let adjusted = score + 0.065 * span.x.max(1.45 * span.y);
            if adjusted < best.0 {
                best = (adjusted, orient)
            }
        }
    }
    best.1
}
fn projection(q: V) -> Point {
    Point::new(q.x, q.y)
}
fn path_points(v: &[Point]) -> String {
    v.iter()
        .map(|p| format!("{:.2},{:.2}", p.x, p.y))
        .collect::<Vec<_>>()
        .join(" ")
}
fn convex(mut pts: Vec<Point>) -> Vec<Point> {
    pts.sort_by(|a, b| a.x.total_cmp(&b.x).then(a.y.total_cmp(&b.y)));
    pts.dedup_by(|a, b| (*a - *b).norm() < 0.01);
    if pts.len() < 3 {
        return pts;
    }
    let half = |v: &[Point]| {
        let mut h: Vec<Point> = Vec::new();
        for &p in v {
            while h.len() > 1 {
                let n = h.len();
                let a = h[n - 1] - h[n - 2];
                let b = p - h[n - 1];
                if a.x * b.y - a.y * b.x > 0. {
                    break;
                }
                h.pop();
            }
            h.push(p)
        }
        h.pop();
        h
    };
    let mut h = half(&pts);
    pts.reverse();
    h.extend(half(&pts));
    h
}
struct Node {
    index: Site,
    p: V,
    r: f64,
    rx: f64,
    ry: f64,
    angle: f64,
    adp: bool,
}
fn molecule(m: &Model, g: &Graph, a: &Args, r: &mut Report, b: &Block) -> Result<String> {
    let mut sites = view_sites(m, g, a)?;
    let base = if a.style == "polyhedra" {
        complete_shell(m, g, &mut sites)?
    } else {
        sites.len()
    };
    let centers = sites[..base].iter().copied().collect::<BTreeSet<_>>();
    r.count("additional_coordination_images", sites.len() - base);
    let rotation = if a.view == "auto" {
        choose_view(m, &sites)
    } else {
        let v = vector(&a.view)?;
        let normal = if a.view.ends_with('*') {
            m.c.inv.transpose() * v
        } else {
            m.c.a * v
        };
        camera(normal, m.c.a.column(0).into_owned())
    };
    ensure!(
        a.probability > 0. && a.probability < 100.,
        "ellipsoid probability is a percentage between 0 and 100"
    );
    let q = sphere(a.probability / 100.);
    let mut nodes = Vec::new();
    for &(id, shift) in &sites {
        let im = &m.images[id];
        let atom = m.atom(id);
        let p = rotation * m.c.a * (im.p + vec(shift));
        let cov = rotation * im.u * rotation.transpose();
        let t = Matrix2::new(cov[(0, 0)], cov[(0, 1)], cov[(0, 1)], cov[(1, 1)]);
        let eig = t.symmetric_eigen();
        let adp = a.style == "ortep"
            && atom.u.is_some()
            && eig.eigenvalues.min() > 0.
            && im.u.symmetric_eigen().eigenvalues.min() > 0.;
        let size = if a.style == "wire" {
            0.042
        } else if atom.h() {
            0.115
        } else {
            (atom.e().cov * 0.29).clamp(0.17, 0.48)
        };
        let (rx, ry, angle) = if adp {
            let dir = eig.eigenvectors.column(0);
            (
                q * eig.eigenvalues[0].sqrt(),
                q * eig.eigenvalues[1].sqrt(),
                dir.y.atan2(dir.x).to_degrees(),
            )
        } else {
            (size, size, 0.)
        };
        nodes.push(Node {
            index: (id, shift),
            p,
            r: rx.max(ry),
            rx,
            ry,
            angle,
            adp,
        })
    }
    nodes.sort_by(|p, q| p.p.z.total_cmp(&q.p.z));
    let mut lo = V::repeat(f64::INFINITY);
    let mut hi = V::repeat(f64::NEG_INFINITY);
    for x in &nodes {
        lo = lo.inf(&(x.p - V::repeat(x.r)));
        hi = hi.sup(&(x.p + V::repeat(x.r)))
    }
    let corners: Vec<_> = (0..8)
        .map(|i| rotation * m.c.a * vec([i & 1, (i >> 1) & 1, (i >> 2) & 1]))
        .collect();
    if a.packing {
        for x in &corners {
            lo = lo.inf(x);
            hi = hi.sup(x)
        }
    }
    let span = hi - lo;
    let zoom = (906. / span.x.max(0.5))
        .min(624. / span.y.max(0.5))
        .min(210.);
    let middle = projection((lo + hi) / 2.);
    let xy = |p: V| (projection(p) - middle) * zoom + Point::new(560., 459.);
    let mut svg = header(
        &b.name,
        &format!(
            "{}  ·  view {}  ·  {}",
            r.info.get("space_group").map(String::as_str).unwrap_or(""),
            a.view,
            if a.style == "ortep" {
                format!("{}% displacement ellipsoids", a.probability)
            } else {
                a.style.clone()
            }
        ),
    );
    if a.packing {
        svg.push_str(r##"<g id="unit-cell" fill="none" stroke="#798e9d" stroke-width="1.5">"##);
        for i in 0..8 {
            for j in [1, 2, 4] {
                if i & j == 0 {
                    let p = xy(corners[i]);
                    let z = xy(corners[i | j]);
                    write!(
                        svg,
                        r#"<path d="M{:.2} {:.2}L{:.2} {:.2}"/>"#,
                        p.x, p.y, z.x, z.y
                    )?
                }
            }
        }
        svg.push_str("</g>\n");
    }
    let ids: BTreeMap<_, _> = nodes
        .iter()
        .enumerate()
        .map(|(i, x)| (x.index, i))
        .collect();
    let mut bonds = Vec::new();
    for (i, x) in nodes.iter().enumerate() {
        let (site, shift) = x.index;
        let mut poly = Vec::new();
        for edge in &g.adj[site] {
            if let Some(&j) = ids.get(&(edge.to, add(shift, edge.s))) {
                if centers.contains(&x.index) && m.atom(site).e().metal && !m.atom(edge.to).h() {
                    poly.push(xy(nodes[j].p))
                }
                if j > i {
                    bonds.push((i, j, edge.d))
                }
            }
        }
        if a.style == "polyhedra" && poly.len() >= 3 {
            let col = color(&m.atom(site).el);
            write!(
                svg,
                r#"<polygon points="{}" fill="{col}" stroke="{col}" stroke-width="2" fill-opacity=".19"/>"#,
                path_points(&convex(poly))
            )?
        }
    }
    let lw = if a.style == "wire" {
        1.6
    } else {
        (zoom * 0.042).clamp(1., 6.)
    };
    svg.push_str(r#"<g id="bonds" fill="none">"#);
    for &(i, j, d) in &bonds {
        let p = xy(nodes[i].p);
        let z = xy(nodes[j].p);
        let mid = (p + z) * 0.5;
        write!(
            svg,
            r#"<g><title>{} — {}   {d:.4} Å</title>"#,
            esc(m.label(nodes[i].index.0)),
            esc(m.label(nodes[j].index.0))
        )?;
        for (k, end) in [(i, p), (j, z)] {
            let col = color(&m.atom(nodes[k].index.0).el);
            write!(
                svg,
                r##"<path stroke="#344b60" stroke-width="{:.2}" d="M{:.2} {:.2}L{:.2} {:.2}"/><path stroke="{col}" stroke-width="{lw:.2}" d="M{:.2} {:.2}L{:.2} {:.2}"/>"##,
                lw + 1.,
                end.x,
                end.y,
                mid.x,
                mid.y,
                end.x,
                end.y,
                mid.x,
                mid.y
            )?
        }
        svg.push_str("</g>\n");
    }
    svg.push_str("</g><g id=\"sites\">");
    let mut centers = Vec::new();
    for (i, x) in nodes.iter().enumerate() {
        let (site, shift) = x.index;
        let atom = m.atom(site);
        let pt = xy(x.p);
        let col = color(&atom.el);
        let (rx, ry) = ((x.rx * zoom).max(1.5), (x.ry * zoom).max(1.5));
        let rmax = rx.max(ry);
        centers.push((pt, rmax));
        let tr = m.trace(site, shift);
        let opacity = atom.occ.clamp(0.28, 1.);
        let rim = (0.025 * zoom).clamp(0.7, 1.8);
        write!(
            svg,
            r##"<g id="site-{i}" transform="translate({:.2} {:.2}) rotate({:.3})" opacity="{opacity:.3}"><title>{}</title><ellipse rx="{rx:.3}" ry="{ry:.3}" stroke="#334659" stroke-width="{rim:.2}" fill="{col}"/>"##,
            pt.x,
            pt.y,
            x.angle,
            esc(&tr.to_string())
        )?;
        if x.adp && rmax > 3. && atom.aniso.is_some() {
            let u = rotation * m.images[site].u * rotation.transpose();
            let basis = u.symmetric_eigen();
            write!(svg, r#"<g transform="rotate({:.3})">"#, -x.angle)?;
            for axis in 0..3 {
                let a0 = (axis + 1) % 3;
                let b0 = (axis + 2) % 3;
                let a = basis.eigenvectors.column(a0) * (q * zoom * basis.eigenvalues[a0].sqrt());
                let b = basis.eigenvectors.column(b0) * (q * zoom * basis.eigenvalues[b0].sqrt());
                let start = (-a.z).atan2(b.z);
                let pts = (0..=36)
                    .map(|i| {
                        let t = start + PI * i as f64 / 36.;
                        projection(a * t.cos() + b * t.sin())
                    })
                    .collect::<Vec<_>>();
                write!(
                    svg,
                    r##"<polyline points="{}" fill="none" stroke="#ffffff" stroke-opacity=".86" stroke-width="1.05"/>"##,
                    path_points(&pts)
                )?;
            }
            svg.push_str("</g>")
        } else if rmax >= 5. {
            write!(
                svg,
                r##"<ellipse cx="{:.2}" cy="{:.2}" rx="{:.2}" ry="{:.2}" fill="#fff" opacity=".29"/>"##,
                -rx * 0.3,
                -ry * 0.3,
                rx * 0.29,
                ry * 0.23
            )?
        }
        svg.push_str("</g>\n");
    }
    svg.push_str("</g><g id=\"labels\" font-size=\"16\" text-anchor=\"middle\">");
    let mut occupied = Vec::<(Point, f64)>::new();
    let mut shown = BTreeSet::new();
    for (i, x) in nodes.iter().enumerate().rev() {
        let site = x.index.0;
        let atom = m.atom(site);
        if a.labels == "none"
            || a.labels == "auto"
                && (atom.h()
                    || a.packing
                    || nodes.len() > 120 && !atom.e().metal
                    || shown.contains(&m.images[site].site))
        {
            continue;
        }
        let (pt, rmax) = centers[i];
        let half = (atom.label.len() as f64 * 4.4 + 3.).max(12.);
        let mut best = (f64::INFINITY, pt);
        for layer in 0..4 {
            for j in 0..16 {
                let theta = (j as f64 - 2.) * PI / 8.;
                let n = Point::new(theta.cos(), theta.sin());
                let offset = (rmax + 13. + (half - 9.) * n.x.abs() + layer as f64 * 14.) * n;
                let center = pt + offset;
                if center.x < half + 15.
                    || center.x > 1105. - half
                    || center.y < 100.
                    || center.y > 812.
                {
                    continue;
                }
                let mut score = layer as f64 * 0.8 + j as f64 * 0.012;
                for &(p, r) in &centers {
                    let q = (p - center).abs();
                    let d = (q.x - half).max(0.).hypot((q.y - 10.).max(0.));
                    if d < r + 1. {
                        score += 50.
                    }
                }
                for &(u, v, _) in &bonds {
                    let from = centers[u].0;
                    let delta = centers[v].0 - from;
                    let t = ((center - from).dot(&delta) / delta.norm_squared().max(1e-8))
                        .clamp(0., 1.);
                    let d = (from + t * delta - center).abs();
                    if d.x < half + 1. && d.y < 11. {
                        score += 7.
                    }
                }
                for (p, r) in &occupied {
                    if (p.x - center.x).abs() < half + r + 1. && (p.y - center.y).abs() < 21. {
                        score += 200.
                    }
                }
                if score < best.0 {
                    best = (score, center)
                }
            }
        }
        if best.0 >= 50. && a.labels == "auto" {
            continue;
        }
        let pos = best.1;
        if (pos - pt).norm() > rmax + 29. {
            let u = (pos - pt).normalize();
            let from = pt + u * (rmax + 2.);
            let to = pos - u * 9.;
            write!(
                svg,
                r##"<line x1="{:.1}" y1="{:.1}" x2="{:.1}" y2="{:.1}" stroke="#8495a2" stroke-width=".9"/>"##,
                from.x, from.y, to.x, to.y
            )?
        }
        write!(
            svg,
            r##"<text x="{:.1}" y="{:.1}" stroke="#fff" stroke-width="4" paint-order="stroke" font-weight="500">{}</text>"##,
            pos.x,
            pos.y + 5.,
            esc(&atom.label)
        )?;
        occupied.push((pos, half));
        shown.insert(m.images[site].site);
    }
    svg.push_str("</g>");
    let elements = nodes
        .iter()
        .map(|x| m.atom(x.index.0).el.as_str())
        .collect::<BTreeSet<_>>();
    for (i, el) in elements.iter().take(11).enumerate() {
        let x = 62 + i * 63;
        write!(
            svg,
            r##"<circle cx="{x}" cy="845" r="7" fill="{}" stroke="#485766"/><text x="{}" y="851" font-size="16">{}</text>"##,
            color(el),
            x + 13,
            el
        )?
    }
    let len = [0.5, 1., 2., 5., 10., 20., 50.]
        .into_iter()
        .find(|x| x * zoom >= 48.)
        .unwrap_or(50.);
    let width = zoom * len;
    write!(
        svg,
        r##"<path d="M{:.2} 843v8m0-4h{width:.2}m0-4v8" stroke="#30485b" stroke-width="2"/><text x="1068" y="853" font-size="16" text-anchor="end">{len} Å</text></svg>"##,
        994. - width
    )?;
    r.count("drawn_sites", nodes.len());
    r.count("ellipsoids", nodes.iter().filter(|n| n.adp).count());
    r.count("drawn_bonds", bonds.len());
    r.put("view_matrix", rows(rotation));
    r.metric("ellipsoid_scale", q);
    r.put(
        "drawn_images",
        nodes
            .iter()
            .map(|x| m.trace(x.index.0, x.index.1))
            .collect::<Vec<_>>(),
    );
    Ok(svg)
}

fn newman(m: &Model, g: &Graph, a: &Args, r: &mut Report, b: &Block) -> Result<String> {
    let names = a.labels()?;
    ensure!(names.len() == 2, "Newman view requires --atoms FRONT,BACK");
    let ia = m.atom_id(names[0])?;
    let ib = m.atom_id(names[1])?;
    let front = m.origin[ia];
    let axis = g.adj[front]
        .iter()
        .find(|e| m.images[e.to].site == ib)
        .context("select a bonded pair")?;
    let back = axis.to;
    let hint = g.adj[front]
        .iter()
        .find(|e| e.delta.cross(&axis.delta).norm() > 1e-6)
        .map(|e| e.delta)
        .unwrap_or(V::x());
    let rot = camera(-axis.delta, hint);
    let mut svg = header(
        &b.name,
        &format!("Newman  ·  {} → {}  ·  {:.4} Å", names[0], names[1], axis.d),
    );
    let center = Point::new(560., 460.);
    let mut entries = Vec::new();
    svg.push_str(
        r##"<circle cx="560" cy="460" r="124" stroke="#313b5a" stroke-width="5" fill="white"/>"##,
    );
    for (id, near) in [(back, false), (front, true)] {
        let col = if near { "#6651b5" } else { "#a45429" };
        for edge in &g.adj[id] {
            let atom = m.atom(edge.to);
            if a.hide_h && atom.h() {
                continue;
            }
            let dp = projection(rot * edge.delta);
            if dp.norm() < 1e-7 {
                continue;
            }
            let n = dp.normalize();
            let start = center + n * if near { 0. } else { 124. };
            let end = center + n * if near { 212. } else { 277. };
            let label = end + n * 30.;
            let t = n.y.atan2(n.x).to_degrees().rem_euclid(360.);
            write!(
                svg,
                r##"<g><title>{:.4} Å</title><line x1="{:.2}" y1="{:.2}" x2="{:.2}" y2="{:.2}" stroke="{col}" stroke-width="6"/><text x="{:.2}" y="{:.2}" fill="{col}" text-anchor="middle" font-size="23" font-weight="600" stroke="white" stroke-width="6" paint-order="stroke">{}</text></g>"##,
                edge.d,
                start.x,
                start.y,
                end.x,
                end.y,
                label.x,
                label.y + 8.,
                esc(&atom.label)
            )?;
            entries.push(json!({"at":m.label(id),"front":near,"to":m.trace(edge.to,if near{edge.s}else{add(axis.s,edge.s)}),"azimuth_deg":t,"length_A":edge.d}))
        }
    }
    write!(
        svg,
        r##"<circle cx="560" cy="460" r="11" fill="#6651b5"/><text x="56" y="850" fill="#6651b5" font-size="19">Front  {}</text><text x="260" y="850" fill="#a45429" font-size="19">Back  {}</text></svg>"##,
        esc(names[0]),
        esc(names[1])
    )?;
    r.put("newman", entries);
    r.metric("axis_bond_A", axis.d);
    Ok(svg)
}
fn reciprocal(m: &Model, a: &Args, r: &mut Report, b: &Block) -> Result<String> {
    let data = crate::engine::read_data(a, b)?;
    if let Some((_, Some(t))) = &data {
        crate::reflection::check_pair(&m.c, t)?
    }
    reciprocal_plot(m, a, r, b, data.as_ref().map(|x| &x.0))
}
pub fn measured(
    m: &Model,
    a: &Args,
    r: &mut Report,
    data: &crate::reflection::Data,
    path: &str,
) -> Result<String> {
    reciprocal_plot(
        m,
        a,
        r,
        &Block {
            name: crate::files::base_name(path),
            ..Block::default()
        },
        Some(data),
    )
}
fn reciprocal_plot(
    m: &Model,
    a: &Args,
    r: &mut Report,
    b: &Block,
    data: Option<&crate::reflection::Data>,
) -> Result<String> {
    if interactive::enabled(a) {
        return interactive::reciprocal(m, b, a, r, data);
    }
    let v = if a.view == "auto" {
        V::z()
    } else {
        vector(&a.view)?
    };
    ensure!(
        v.iter().all(|x| x.fract() == 0.),
        "zone axis must have integer indices"
    );
    let h = ivec(v);
    let rot = camera(m.c.a * v, m.c.q([1, 0, 0]));
    let mut spots: BTreeMap<H, (f64, usize)> = BTreeMap::new();
    let accept = |p: H| (0..3).map(|i| h[i] as i64 * p[i] as i64).sum::<i64>() == a.layer as i64;
    if let Some(data) = data {
        for x in data.single()? {
            if !accept(x.h) {
                continue;
            }
            let e = spots.entry(x.h).or_default();
            e.0 += x.i;
            e.1 += 1
        }
        r.info("reciprocal_source", &data.source);
    } else {
        let scatter = crate::diffraction::Scatter::new(
            m,
            b,
            a.wavelength.unwrap_or(b.num("diffrn_radiation_wavelength")),
            r,
        )?;
        for p in
            crate::diffraction::enumerate(&m.c, &[Op::identity()], a.d_min.unwrap_or(1.), false)?
        {
            if accept(p) && !extinct(&m.ops, p) {
                spots.insert(p, (scatter.fc(p).norm_sqr(), 1));
            }
        }
        r.info("reciprocal_source", "calculated IT92 intensities")
    }
    ensure!(
        !spots.is_empty() && spots.len() < 200_000,
        "reciprocal section empty or too large"
    );
    let max = spots
        .values()
        .map(|(v, n)| (v / *n as f64).abs())
        .fold(1e-9, f64::max);
    let span = spots
        .keys()
        .map(|&p| projection(rot * m.c.q(p)).norm())
        .fold(1e-7, f64::max);
    let scale = 317. / span;
    let center = Point::new(560., 445.);
    let mut svg = header(
        &b.name,
        &format!(
            "Reciprocal layer   ({}, {}, {})  ·  n = {}",
            h[0], h[1], h[2], a.layer
        ),
    );
    svg.push_str(r##"<g stroke="#abb1c9" stroke-width="1" opacity=".7"><path d="M160 445H960M560 112V778"/></g>"##);
    let mut points = Vec::new();
    let mut absent = 0;
    for (p, (v, n)) in spots {
        let mean = v / n as f64;
        let q = m.c.q(p);
        let xy = center + projection(rot * q) * scale;
        let bad = extinct(&m.ops, p);
        let col = if bad {
            absent += 1;
            "#c43935"
        } else if mean >= 0. {
            "#5852b8"
        } else {
            "#a1acba"
        };
        let radius = 1. + 9. * (mean.abs() / max).powf(0.25);
        write!(
            svg,
            r#"<circle cx="{:.2}" cy="{:.2}" r="{:.3}" fill="{col}" opacity=".9"><title>{} {} {} · I {:.3} · d {:.4} Å</title></circle>"#,
            xy.x,
            xy.y,
            radius,
            p[0],
            p[1],
            p[2],
            mean,
            1. / q.norm()
        )?;
        points.push(json!({"hkl":p,"I":mean,"multiplicity_observed":n,"forbidden":bad,"qx_A-1":(xy.x-center.x)/scale,"qy_A-1":(center.y-xy.y)/scale}));
    }
    write!(
        svg,
        r##"<text x="60" y="844" font-size="17" fill="#5852b8">Positive I</text><text x="190" y="844" font-size="17" fill="#657788">Negative I</text><text x="320" y="844" font-size="17" fill="#c43935">Systematic absences</text><path d="M810 839h100" stroke="#334858" stroke-width="3"/><text x="935" y="845" font-size="17">{:.3} Å⁻¹</text></svg>"##,
        100. / scale
    )?;
    r.count("reciprocal_spots", points.len());
    r.count("reciprocal_absences", absent);
    r.put("reciprocal_slice", points);
    Ok(svg)
}
pub fn run(m: &Model, b: &Block, a: &Args, r: &mut Report) -> Result<()> {
    let svg = if a.style == "reciprocal" {
        reciprocal(m, a, r, b)?
    } else {
        let g = Graph::configured(m, b, a, r)?;
        if interactive::enabled(a) {
            interactive::structure(m, b, &g, a, r)?
        } else {
            match a.style.as_str() {
                "newman" => newman(m, &g, a, r, b)?,
                _ => molecule(m, &g, a, r, b)?,
            }
        }
    };
    r.info("drawing", &a.style);
    if !interactive::enabled(a) {
        r.info("export_format", "svg");
    }
    r.put("content", svg);
    Ok(())
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn ellipsoid_quantiles() {
        assert!((sphere(0.5) - 1.538172).abs() < 2e-6);
        assert!((sphere(0.9) - 2.500278).abs() < 2e-6)
    }
}
