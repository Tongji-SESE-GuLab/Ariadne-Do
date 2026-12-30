//! Homogeneous-crystal attenuation. All lengths here are mm. Beam vectors
//! follow propagation, from source into crystal and from crystal to detector.
//! A measured HKLF5 group is attenuated once, as a single physical ray pair.
mod cosines;
mod poly;
mod psi;
use crate::{
    files,
    lattice::*,
    options::Args,
    reflection::{Data, Obs, hkl_text},
    report::Report,
    xprep::{Experiment, Metadata},
};
use anyhow::{Context, Result, bail, ensure};
pub(crate) use cosines::transform_text;
use poly::{Crystal, Plane};
use serde::Deserialize;
use serde_json::{Value, json};
use std::{collections::BTreeMap, f64::consts::PI};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Face {
    normal: Option<[f64; 3]>,
    hkl: Option<H>,
    distance_mm: f64,
}
#[derive(Deserialize, Clone)]
#[serde(deny_unknown_fields)]
struct Ray {
    group: Option<usize>,
    hkl: Option<H>,
    incident: [f64; 3],
    diffracted: [f64; 3],
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Cosines {
    basis: String,
    order: String,
    first: String,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Shape {
    psi_scan: Option<psi::Scan>,
    box_mm: Option<[f64; 3]>,
    sphere_radius_mm: Option<f64>,
    faces: Option<Vec<Face>>,
    mu_mm_inverse: Option<f64>,
    cell: Option<[f64; 6]>,
    wavelength: Option<f64>,
    rays: Option<Vec<Ray>>,
    hkl_cosines: Option<Cosines>,
    bragg_tolerance: Option<f64>,
}
fn unit(x: V) -> Result<V> {
    ensure!(
        x.iter().all(|v| v.is_finite() && v.abs() < 1e12),
        "invalid direction"
    );
    x.try_normalize(1e-14).context("zero beam or face normal")
}
pub(crate) fn nodes(n: usize) -> Vec<(f64, f64)> {
    // Gauss-Legendre quadrature on [0,1].
    let mut out = Vec::with_capacity(n);
    for k in 0..n {
        let mut x = (PI * (k as f64 + 0.75) / (n as f64 + 0.5)).cos();
        let mut derivative = 0.;
        for _ in 0..32 {
            let (mut p, mut q) = (1., 0.);
            for j in 1..=n {
                let y = ((2 * j - 1) as f64 * x * p - (j - 1) as f64 * q) / j as f64;
                q = p;
                p = y;
            }
            derivative = n as f64 * (q - x * p) / (1. - x * x);
            let step = p / derivative;
            x -= step;
            if step.abs() < 1e-15 {
                break;
            }
        }
        out.push(((1. - x) * 0.5, 1. / ((1. - x * x) * derivative.powi(2))));
    }
    out
}
fn sphere(alpha: f64, c: f64, q: &[(f64, f64)]) -> f64 {
    // u is half chord length / R on the incident axis. v runs along
    // that chord. The azimuth has two identical half circles.
    let s = (1. - c * c).max(0.).sqrt();
    let cos = q
        .iter()
        .map(|&(p, w)| ((PI * p).cos(), w))
        .collect::<Vec<_>>();
    let mut total = 0.;
    for &(u, wu) in q {
        let rho = (1. - u * u).sqrt();
        let mut chord = 0.;
        for &(v, wv) in q {
            let z = u * (2. * v - 1.);
            let l1 = u + z;
            let calc = |t: f64| {
                let h = rho * s * t + z * c;
                let l2 = (u * u - z * z + h * h).max(0.).sqrt() - h;
                (-alpha * (l1 + l2)).exp()
            };
            let avg = if s < 1e-10 {
                calc(0.)
            } else {
                cos.iter().map(|&(t, w)| w * calc(t)).sum()
            };
            chord += wv * avg;
        }
        total += 3. * wu * u * u * chord
    }
    total
}
enum Body {
    Solid(Crystal),
    Sphere(f64),
}
impl Shape {
    fn body(&self, c: Option<&Cell>) -> Result<Body> {
        match (&self.box_mm, self.sphere_radius_mm, &self.faces) {
            (Some(size), None, None) => {
                let mut p = Vec::new();
                for (j, &d) in size.iter().enumerate() {
                    for k in [-1., 1.] {
                        p.push(Plane {
                            n: V::from_fn(|i, _| if i == j { k } else { 0. }),
                            d: 0.5 * d,
                        })
                    }
                }
                Ok(Body::Solid(Crystal::new(p)?))
            }
            (None, Some(r), None) => {
                ensure!(r > 0. && r <= 100., "invalid sphere radius");
                Ok(Body::Sphere(r))
            }
            (None, None, Some(faces)) => {
                ensure!(
                    (4..=96).contains(&faces.len()),
                    "provide 4–96 outward faces"
                );
                let mut p = Vec::new();
                for face in faces {
                    let direction = match (face.normal, face.hkl) {
                        (Some(n), None) => V::from(n),
                        (None, Some(h)) => c.context("indexed faces require a cell")?.q(h),
                        _ => bail!("specify one hkl or Cartesian normal per face"),
                    };
                    p.push(Plane {
                        n: unit(direction)?,
                        d: face.distance_mm,
                    });
                }
                Ok(Body::Solid(Crystal::new(p)?))
            }
            _ => bail!("specify one of box_mm, sphere_radius_mm or faces"),
        }
    }
}
fn read_rays(file: &str) -> Result<Vec<Ray>> {
    let s = files::read(file)?;
    if s.trim_start().starts_with('[') {
        return Ok(serde_json::from_str(&s)?);
    }
    let mut lines = s
        .lines()
        .filter(|l| !l.trim().is_empty() && !l.trim_start().starts_with('#'));
    let head = lines
        .next()
        .context("empty ray table")?
        .split(',')
        .map(|s| s.trim().to_ascii_lowercase())
        .collect::<Vec<_>>();
    let find = |key: &str| head.iter().position(|c| c == key);
    let xyz = ["ix", "iy", "iz", "ox", "oy", "oz"].map(find);
    ensure!(
        xyz.iter().all(Option::is_some),
        "CSV needs ix,iy,iz,ox,oy,oz"
    );
    let hkl = ["h", "k", "l"].map(find);
    ensure!(
        hkl.iter().all(Option::is_some) || hkl.iter().all(Option::is_none),
        "provide h,k,l together"
    );
    let mut rows = Vec::new();
    for row in lines {
        let f = row.split(',').map(str::trim).collect::<Vec<_>>();
        ensure!(f.len() == head.len(), "invalid ray column count");
        let h = if let [Some(i), Some(j), Some(k)] = hkl {
            Some([f[i].parse()?, f[j].parse()?, f[k].parse()?])
        } else {
            None
        };
        let x = xyz.map(|k| crate::cif::number(f[k.unwrap()]));
        rows.push(Ray {
            group: find("group").map(|k| f[k].parse()).transpose()?,
            hkl: h,
            incident: [x[0], x[1], x[2]],
            diffracted: [x[3], x[4], x[5]],
        })
    }
    Ok(rows)
}
fn cosine_transform(spec: &Cosines, c: Option<&Cell>) -> Result<M> {
    Ok(match spec.basis.as_str() {
        "cartesian" => M::identity(),
        "direct" | "reciprocal" => {
            let cell = c.context("direction cosines in crystal axes require a cell")?;
            let mut basis = if spec.basis == "direct" {
                cell.a
            } else {
                cell.inv.transpose()
            };
            for i in 0..3 {
                basis.column_mut(i).normalize_mut();
            }
            basis
                .transpose()
                .try_inverse()
                .context("invalid direction cosine basis")?
        }
        _ => bail!("cosine basis must be cartesian, direct or reciprocal"),
    })
}
fn cosine_rays(spec: &Cosines, c: Option<&Cell>, data: &Data) -> Result<Vec<Ray>> {
    read_cosines(spec, c, data, false)
}
fn read_cosines(
    spec: &Cosines,
    c: Option<&Cell>,
    data: &Data,
    components: bool,
) -> Result<Vec<Ray>> {
    ensure!(
        data.format.starts_with("HKLF") && data.source != "embedded HKL",
        "hkl_cosines requires an external signed or independent HKL file"
    );
    let transform = cosine_transform(spec, c)?;
    let (i, j) = match spec.order.as_str() {
        "paired" => ([0, 2, 4], [1, 3, 5]),
        "vectors" => ([0, 1, 2], [3, 4, 5]),
        _ => bail!("cosine order must be paired or vectors"),
    };
    let sign = match spec.first.as_str() {
        "incident" => 1.,
        "source" => -1.,
        _ => bail!("cosine first must be incident or source"),
    };
    let text = files::read(&data.source)?;
    let lines = text.lines().collect::<Vec<_>>();
    let mut out = Vec::new();
    for obs in data
        .rows
        .iter()
        .filter(|o| components || data.hklf == 4 || o.batch > 0)
    {
        let row = lines.get(obs.row - 1).context("missing input row")?;
        let v = if row.is_ascii()
            && row.len() >= 80
            && (0..6).all(|k| row[32 + 8 * k..40 + 8 * k].trim().parse::<f64>().is_ok())
        {
            std::array::from_fn(|k| crate::cif::number(&row[32 + 8 * k..40 + 8 * k]))
        } else {
            let tokens = row.split_ascii_whitespace().collect::<Vec<_>>();
            ensure!(
                tokens.len() >= 12,
                "row {} needs 3I4,2F8.2,I4,6F8.5 or 12 space-separated fields",
                obs.row
            );
            std::array::from_fn(|k| crate::cif::number(tokens[k + 6]))
        };
        let v: [f64; 6] = v;
        let a = sign * transform * V::from(i.map(|k| v[k]));
        let b = transform * V::from(j.map(|k| v[k]));
        ensure!(
            (a.norm() - 1.).abs() < 0.005 && (b.norm() - 1.).abs() < 0.005,
            "non-unit direction recovered at row {}, check order and basis",
            obs.row
        );
        out.push(Ray {
            group: Some(obs.group),
            hkl: Some(obs.h),
            incident: a.into(),
            diffracted: b.into(),
        })
    }
    Ok(out)
}
struct Engine {
    body: Body,
    mu: f64,
    quadrature: Vec<(f64, f64)>,
}
impl Engine {
    fn pair(&self, (i, o): (V, V)) -> Result<(f64, f64)> {
        let (t, err) = match &self.body {
            Body::Solid(k) => k.transmission(
                i,
                o,
                self.mu,
                (!self.quadrature.is_empty()).then_some(&self.quadrature),
            )?,
            Body::Sphere(r) => (
                sphere(self.mu * r, i.dot(&o).clamp(-1., 1.), &self.quadrature),
                0.,
            ),
        };
        ensure!(
            t.is_finite() && t > 1e-100 && t <= 1.0000005,
            "transmission outside numerical range, check μ and lengths"
        );
        Ok((t.min(1.), err))
    }
    fn calculate(&self, rays: &[(V, V)]) -> Result<Vec<(f64, f64)>> {
        let workers = std::thread::available_parallelism()
            .map_or(1, |n| n.get().min(12))
            .min(rays.len().div_ceil(64))
            .max(1);
        if workers == 1 {
            return rays.iter().map(|&p| self.pair(p)).collect();
        }
        std::thread::scope(|s| {
            let handles = rays
                .chunks(rays.len().div_ceil(workers))
                .map(|part| {
                    s.spawn(|| {
                        part.iter()
                            .map(|&p| self.pair(p))
                            .collect::<Result<Vec<_>>>()
                    })
                })
                .collect::<Vec<_>>();
            let mut out = Vec::with_capacity(rays.len());
            for h in handles {
                out.extend(
                    h.join()
                        .map_err(|_| anyhow::anyhow!("ray calculation failed"))??,
                )
            }
            Ok(out)
        })
    }
}
fn correct(
    path: &str,
    a: &Args,
    c: Option<&Cell>,
    wl: Option<f64>,
    data: Option<&mut Data>,
    r: &mut Report,
) -> Result<()> {
    let mut shape: Shape =
        serde_json::from_str(&files::read(path)?).context("crystal shape JSON")?;
    let fallback = shape.cell.map(Cell::new).transpose()?;
    if let (Some(cell), Some(other)) = (c, &fallback) {
        ensure!(
            (cell.inv * other.a - M::identity()).norm() < 0.002,
            "shape and observation cell mismatch"
        )
    }
    let cell = c.or(fallback.as_ref());
    let wl = a.wavelength.or(wl).or(shape.wavelength);
    if let Some(spec) = &shape.psi_scan {
        return psi::correct(spec, &shape, a, cell, wl, data, r);
    }
    let mu =
        a.mu.or(shape.mu_mm_inverse)
            .context("provide mu_mm_inverse or --mu (mm^-1)")?;
    ensure!((0.0..=1e6).contains(&mu), "invalid absorption coefficient");
    let body = shape.body(cell)?;
    let solid = matches!(body, Body::Solid(_));
    let quad = a.integration == "gauss" || !solid;
    let quadrature = if quad { nodes(a.order) } else { vec![] };
    let engine = Engine {
        body,
        mu,
        quadrature,
    };
    r.info(
        "integration",
        match (&engine.body, quad) {
            (Body::Sphere(_), _) => "Gauss-Legendre chords",
            (_, false) => "analytical piecewise-affine ray paths",
            (_, true) => "Gauss-Legendre tetrahedral volume quadrature",
        },
    );
    if quad {
        r.count("quadrature_order", a.order)
    }
    r.info(
        "beam_convention",
        "unit propagation directions, right-handed Cartesian frame shared with the shape",
    );
    r.metric("mu_mm_inverse", mu);
    let geom = match &engine.body {
        Body::Solid(k) => k.geometry(),
        Body::Sphere(radius) => {
            json!({"sphere_radius_mm":radius,"volume_mm3":4.*PI*radius.powi(3)/3.})
        }
    };
    r.metric("crystal_volume_mm3", geom["volume_mm3"].as_f64().unwrap());
    r.put("crystal_shape", geom);
    let obs = data.as_deref().map(|d| {
        d.rows
            .iter()
            .filter(|o| d.hklf == 4 || o.batch > 0)
            .collect::<Vec<_>>()
    });
    ensure!(
        usize::from(a.rays.is_some())
            + usize::from(shape.rays.is_some())
            + usize::from(shape.hkl_cosines.is_some())
            <= 1,
        "choose a ray table, embedded rays or HKL direction cosines"
    );
    let mut rays = if let Some(path) = &a.rays {
        read_rays(path)?
    } else if let Some(rays) = shape.rays.take() {
        rays
    } else if let Some(spec) = &shape.hkl_cosines {
        cosine_rays(
            spec,
            cell,
            data.as_deref()
                .context("provide a reflection file with direction cosines")?,
        )?
    } else if !solid && obs.is_some() {
        let cell = cell.context("volume-equivalent spherical correction requires a cell")?;
        let wavelength = wl.context("provide a wavelength for the spherical correction")?;
        ensure!(
            wavelength > 0. && wavelength.is_finite(),
            "positive wavelength required"
        );
        ensure!(
            data.as_deref().is_some_and(|d| d.hklf == 4),
            "provide measured ray pairs for overlapping contributions"
        );
        obs.as_ref()
            .unwrap()
            .iter()
            .map(|o| {
                let sin_t = 0.5 * wavelength / cell.d(o.h);
                ensure!(
                    sin_t <= 1. + 1e-6,
                    "unreachable scattering angle at row {}",
                    o.row
                );
                let t = sin_t.min(1.);
                let q = unit(cell.q(o.h))?;
                let p = unit(q.cross(&if q.x.abs() < 0.95 { V::x() } else { V::y() }))?
                    * (1. - t * t).sqrt();
                Ok(Ray {
                    group: Some(o.group),
                    hkl: Some(o.h),
                    incident: (p - t * q).into(),
                    diffracted: (p + t * q).into(),
                })
            })
            .collect::<Result<Vec<_>>>()?
    } else {
        bail!("supply rays with incident and diffracted vectors")
    };
    ensure!(
        !rays.is_empty() && rays.len() <= 2_000_000,
        "expected 1–2,000,000 ray pairs"
    );
    if let Some(o) = &obs {
        ensure!(
            o.len() == rays.len(),
            "{} measured groups require one ray pair each, received {}",
            o.len(),
            rays.len()
        )
    }
    let mut pairs = Vec::with_capacity(rays.len());
    let mut unique = Vec::new();
    let mut ids = Vec::new();
    let mut cache = BTreeMap::new();
    let mut worst = 0_f64;
    if let Some(t) = shape.bragg_tolerance {
        ensure!(
            t.is_finite() && t > 0. && t <= 0.25,
            "bragg_tolerance must be in (0,0.25]"
        )
    }
    for (j, ray) in rays.iter_mut().enumerate() {
        let n = j + 1;
        if let Some(obs) = &obs {
            let o = obs[j];
            ensure!(
                ray.hkl.is_none_or(|h| h == o.h) && ray.group.is_none_or(|k| k == o.group),
                "ray {n} does not match terminal group {} {:?}",
                o.group,
                o.h
            );
            ray.group = Some(o.group);
            ray.hkl = Some(o.h);
        }
        let i = unit(V::from(ray.incident))?;
        let o = unit(V::from(ray.diffracted))?;
        if let Some(t) = shape.bragg_tolerance {
            let h = ray.hkl.context("Bragg checking requires hkl indices")?;
            let target = cell.context("Bragg checking requires a cell")?.q(h)
                * wl.context("Bragg checking requires wavelength")?;
            let d = (o - i - target).norm();
            worst = worst.max(d);
            ensure!(
                d <= t,
                "beam geometry mismatch on ray {n}, |out-in-λq| = {d:.6}"
            );
        }
        let key = if solid {
            [i.x, i.y, i.z, o.x, o.y, o.z].map(f64::to_bits)
        } else {
            [i.dot(&o).clamp(-1., 1.).to_bits(), 0, 0, 0, 0, 0]
        };
        let id = *cache.entry(key).or_insert_with(|| {
            let k = unique.len();
            unique.push((i, o));
            k
        });
        pairs.push((i, o));
        ids.push(id);
    }
    if shape.bragg_tolerance.is_some() {
        r.metric("max_bragg_vector_error", worst)
    }
    let values = engine.calculate(&unique)?;
    let mut low = 1f64;
    let mut high = 0f64;
    let mut delta = 0f64;
    let mut table = Vec::new();
    let mut factors = Vec::with_capacity(pairs.len());
    for (j, (ray, &(i, o))) in rays.iter().zip(&pairs).enumerate() {
        let (t, loss) = values[ids[j]];
        low = low.min(t);
        high = high.max(t);
        delta = delta.max(loss);
        factors.push(t);
        if a.full
            || j < 100
            || a.command == "absorption"
            || a.table.as_deref() == Some("transmission")
        {
            let mut row = json!({"group":ray.group.unwrap_or(j+1),"hkl":ray.hkl,"incident":i.as_slice(),"diffracted":o.as_slice(),
                "two_theta_deg":angle(i,o),"transmission":t,"correction":1./t,"effective_path_mm":(mu>0.).then(||-t.ln()/mu)});
            if let Some(obs) = &obs {
                let v = obs[j];
                row["I_input"] = json!(v.i);
                row["sigma_input"] = json!(v.sig);
                row["I_corrected"] = json!(v.i / t);
                row["sigma_corrected"] = json!(v.sig / t);
            }
            table.push(row)
        }
    }
    r.count("ray_pairs", pairs.len());
    r.count("integrations", unique.len());
    r.metric("T_min", low);
    r.metric("T_max", high);
    if solid && !quad {
        r.metric("max_relative_volume_error", delta)
    }
    r.put("transmission", table);
    if let Some(d) = data {
        let mut k = 0;
        for x in &mut d.rows {
            ensure!(
                x.sig.is_finite() && x.sig > 0.,
                "invalid sigma in reflection row {}",
                x.row
            );
            x.remember();
            x.i /= factors[k];
            x.sig /= factors[k];
            x.fc2 = None;
            x.phase = None;
            ensure!(
                x.i.is_finite() && x.sig.is_finite(),
                "intensity overflow at group {}",
                k + 1
            );
            if d.hklf == 4 || x.batch > 0 {
                k += 1
            }
        }
        r.info(
            "absorption",
            "intensity and its standard uncertainty both divided by the group transmission",
        );
    }
    Ok(())
}
pub fn prepare(exp: &mut Experiment, a: &Args, r: &mut Report) -> Result<()> {
    if let Some(shape) = &a.shape {
        correct(
            shape,
            a,
            Some(&exp.cell),
            exp.meta.wl,
            Some(&mut exp.data),
            r,
        )?;
    }
    Ok(())
}
pub fn run(path: &str, a: &Args) -> Result<Report> {
    let mut r = Report::new(path, "", "rust");
    r.info("command", "absorption");
    if let Some(shape) = &a.shape {
        let mut exp = Experiment::load(path, a)?;
        correct(
            shape,
            a,
            Some(&exp.cell),
            exp.meta.wl,
            Some(&mut exp.data),
            &mut r,
        )?;
        if a.output_format() == "hkl" {
            ensure!(
                exp.data.rows.iter().all(Obs::work),
                "use xprep with --shape to retain free or excluded rows"
            );
            let (s, scale) = hkl_text(
                &exp.data.rows,
                exp.data.hklf == 5 || exp.data.rows.iter().any(|o| o.batch != 0),
            )?;
            r.metric("hkl_output_scale", scale);
            r.put("content", s);
        } else if matches!(
            a.output_format().as_str(),
            "ariadnexl" | "axl" | "mtz" | "xds" | "sca"
        ) {
            ensure!(
                exp.data.rows.iter().all(Obs::work)
                    || matches!(a.output_format().as_str(), "ariadnexl" | "axl" | "mtz"),
                "use CSV or MTZ to preserve held-out data"
            );
            crate::exchange::export(&exp, &exp.data.rows, &a.output_format(), a, &mut r)?;
        }
    } else {
        ensure!(
            a.hkl.is_none() && a.fcf.is_none(),
            "use absorption DATA --shape SHAPE.json for reflection correction"
        );
        let mut meta = if let Some(m) = &a.meta {
            Metadata::load(m)?
        } else {
            Metadata::default()
        };
        meta.overrides(a)?;
        let c = meta.p.map(Cell::new).transpose()?;
        correct(path, a, c.as_ref(), meta.wl, None, &mut r)?;
    }
    Ok(r)
}
