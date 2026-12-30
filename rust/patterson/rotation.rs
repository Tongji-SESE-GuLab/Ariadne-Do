//! Self-rotation function using the correlation of the Patterson density
//! on a spherical annulus. Integrate on equal-volume radial shells with
//! deterministic Fibonacci directions. Remove the radial mean per shell.
//! The 180-degree section is an unoriented axis map on a hemisphere.
use crate::{fourier::Grid, lattice::*, options::Args, report::Report, xprep::Experiment};
use anyhow::{Result, ensure};
use nalgebra::{Rotation3, Unit};
use serde_json::json;
use std::{f64::consts::TAU, fmt::Write};

#[inline]
fn interp(g: &Grid, rho: &[f64], p: V) -> f64 {
    let [nx, ny, nz] = g.n;
    let scaled = [p.x * nx as f64, p.y * ny as f64, p.z * nz as f64];
    let floor = scaled.map(f64::floor);
    let [x, y, z]: [f64; 3] = std::array::from_fn(|i| scaled[i] - floor[i]);
    let ix = (floor[0] as i32).rem_euclid(nx as i32) as usize;
    let iy = (floor[1] as i32).rem_euclid(ny as i32) as usize;
    let iz = (floor[2] as i32).rem_euclid(nz as i32) as usize;
    let nx1 = if ix + 1 == nx { 0 } else { ix + 1 };
    let ny1 = if iy + 1 == ny { 0 } else { iy + 1 };
    let nz1 = if iz + 1 == nz { 0 } else { iz + 1 };
    let line = |off: usize| rho[off + ix] * (1. - x) + rho[off + nx1] * x;
    let plane = |k: usize| line((k * ny + iy) * nx) * (1. - y) + line((k * ny + ny1) * nx) * y;
    plane(iz) * (1. - z) + plane(nz1) * z
}
struct Samples<'a> {
    g: &'a Grid,
    rho: &'a [f64],
    inv: M,
    input: Vec<(V, f64)>,
    norm: f64,
    n: usize,
}
impl<'a> Samples<'a> {
    fn new(
        c: &Cell,
        g: &'a Grid,
        rho: &'a [f64],
        inner: f64,
        outer: f64,
        n: usize,
    ) -> Result<Self> {
        let mut input = Vec::new();
        let shells = 12;
        let offset = TAU * 0.3819660112501051;
        let mut norm = 0.;
        for k in 0..shells {
            let radius = (inner.powi(3)
                + (outer.powi(3) - inner.powi(3)) * (k as f64 + 0.5) / shells as f64)
                .cbrt();
            let mut mean = 0.;
            for i in 0..n {
                let z = 2. * (i as f64 + 0.5) / n as f64 - 1.;
                let r = (1. - z * z).sqrt();
                let (s, t) = ((i + k * n) as f64 * offset).sin_cos();
                let p = V::new(r * t, r * s, z) * radius;
                let value = interp(g, rho, c.inv * p);
                input.push((p, value));
                mean += value
            }
            mean /= n as f64;
            for (_, v) in &mut input[k * n..] {
                *v -= mean;
                norm += *v * *v
            }
        }
        ensure!(
            norm > 1e-18,
            "Patterson is constant on this integration annulus"
        );
        Ok(Self {
            g,
            rho,
            inv: c.inv,
            input,
            norm,
            n,
        })
    }
    fn score(&self, rot: M) -> f64 {
        let transform = self.inv * rot;
        let mut cov = 0.;
        let mut var = 0.;
        for shell in self.input.chunks_exact(self.n) {
            let mut sum = 0.;
            let mut sq = 0.;
            for &(p, x) in shell {
                let y = interp(self.g, self.rho, transform * p);
                sum += y;
                sq += y * y;
                cov += x * y
            }
            var += sq - sum * sum / self.n as f64;
        }
        if var > 0. {
            (cov / (var * self.norm).sqrt()).clamp(-1., 1.)
        } else {
            0.
        }
    }
}
fn orient(mut axis: V) -> V {
    if axis.z < -1e-12
        || axis.z.abs() <= 1e-12 && (axis.y < -1e-12 || axis.y.abs() <= 1e-12 && axis.x < 0.)
    {
        axis = -axis
    }
    axis
}
fn matrix(axis: V, k: f64) -> M {
    Rotation3::from_axis_angle(&Unit::new_normalize(axis), k.to_radians()).into_inner()
}
fn scan(samples: &Samples, axis: V, k: f64) -> f64 {
    let rot = matrix(axis, k);
    let value = samples.score(rot);
    if (k - 180.).abs() <= 1e-8 {
        value
    } else {
        0.5 * (value + samples.score(rot.transpose()))
    }
}
fn angles(u: V) -> [f64; 2] {
    let polar = u.z.clamp(-1., 1.).acos().to_degrees();
    let phi = if u.x.hypot(u.y) < 1e-10 {
        0.
    } else {
        u.y.atan2(u.x).to_degrees().rem_euclid(360.)
    };
    [polar, phi]
}
fn refine(axis: V, k: f64, data: &Samples, step: f64) -> (V, f64) {
    let mut best = (axis, scan(data, axis, k));
    for div in [2., 4., 8., 16., 32.] {
        let s = (step / div).to_radians().tan();
        let u = best.0;
        let x = u
            .cross(&if u.z.abs() < 0.8 { V::z() } else { V::x() })
            .normalize();
        let y = u.cross(&x);
        for i in -1..=1 {
            for j in -1..=1 {
                if i == 0 && j == 0 {
                    continue;
                }
                let v = orient((u + x * (s * i as f64) + y * (s * j as f64)).normalize());
                let score = scan(data, v, k);
                if score > best.1 {
                    best = (v, score)
                }
            }
        }
    }
    best
}
fn chart(
    scores: &[(V, f64)],
    peaks: &[(V, f64)],
    step: f64,
    k: f64,
    inner: f64,
    outer: f64,
) -> Result<String> {
    let mut body = String::from(
        r##"<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 940 810" width="940" height="810" font-family="Helvetica,Arial,sans-serif" fill="#232b4c"><rect width="940" height="810" fill="white"/><defs><clipPath id="cap"><circle cx="402" cy="418" r="310"/></clipPath></defs>"##,
    );
    write!(
        body,
        r##"<text x="42" y="45" font-size="24" font-weight="bold">Patterson self-rotation  ·  κ = {k:.2}°</text><text x="42" y="75" font-size="16">Stereographic projection   ·   {inner:.2}–{outer:.2} Å integration radii</text><g clip-path="url(#cap)">"##
    )?;
    let xy = |u: V| {
        [
            402. + 310. * u.x / (1. + u.z),
            418. - 310. * u.y / (1. + u.z),
        ]
    };
    let color = |cc: f64| {
        let s = (cc.max(0.).sqrt() * 4.).clamp(0., 4.);
        let lut = [
            [244., 245., 255.],
            [139., 169., 237.],
            [77., 64., 165.],
            [212., 97., 142.],
            [246., 144., 40.],
        ];
        let i = (s.floor() as usize).min(3);
        let q: [u8; 3] = std::array::from_fn(|j| {
            (lut[i][j] + (s - i as f64) * (lut[i + 1][j] - lut[i][j])).round() as u8
        });
        format!("#{:02x}{:02x}{:02x}", q[0], q[1], q[2])
    };
    for &(axis, value) in scores {
        let [x, y] = xy(axis);
        let [psi, phi] = angles(axis);
        let radius = step.to_radians() * 310. * 0.77 / (1. + axis.z) + 0.6;
        write!(
            body,
            r#"<circle cx="{x:.2}" cy="{y:.2}" r="{radius:.2}" fill="{}"><title>ψ {psi:.1}°, φ {phi:.1}°, CC {value:.4}</title></circle>"#,
            color(value)
        )?;
    }
    body.push_str(r##"</g><g fill="none" stroke="#2d3760" stroke-opacity="0.55"><path d="M92 418H712M402 108V728" stroke-dasharray="4 5"/>"##);
    for p in [30f64, 60., 90.] {
        let rad = 310. * (p / 2.).to_radians().tan();
        write!(body, r#"<circle cx="402" cy="418" r="{rad:.2}"/>"#)?
    }
    body.push_str(r##"</g><g font-size="17"><text x="723" y="424">X</text><text x="405" y="102">Y</text><text x="408" y="438">Z</text><text x="792" y="195" font-weight="bold">CC</text>"##);
    for j in 0..=100 {
        let v = j as f64 / 100.;
        let y = 596. - 380. * v;
        write!(
            body,
            r#"<rect x="793" y="{y}" width="28" height="4.2" fill="{}"/>"#,
            color(v)
        )?;
        if j % 20 == 0 {
            write!(body, r#"<text x="832" y="{}">{v:.1}</text>"#, y + 7.)?
        }
    }
    body.push_str("</g>");
    for (j, &(u, s)) in peaks.iter().enumerate().take(8) {
        let [x, y] = xy(u);
        write!(
            body,
            r##"<circle cx="{x:.2}" cy="{y:.2}" r="9" stroke="#151d3a" stroke-width="1.4" fill="white"/><text x="{x:.2}" y="{:.2}" text-anchor="middle" font-size="12">{}<title>CC {s:.5}</title></text>"##,
            y + 4.,
            j + 1
        )?
    }
    body.push_str(r##"<text x="42" y="785" font-size="16">Polar rings   30° · 60° · 90°      X ∥ a,  Z ∥ c*      Numbered axes are refined maxima</text></svg>"##);
    Ok(body)
}
pub fn search(exp: &Experiment, g: &Grid, d: &[f64], a: &Args, r: &mut Report) -> Result<()> {
    let c = &exp.cell;
    let inner = a.inner_radius;
    let outer = a.radius;
    let k = a.kappa;
    let tilt_n = (90. / a.angular_step).ceil() as usize;
    let step = 90. / tilt_n as f64;
    let mut axes = Vec::new();
    for i in 0..=tilt_n {
        let (s, z) = (i as f64 * step).to_radians().sin_cos();
        let n = if i == 0 {
            1
        } else {
            ((360. * s / step).ceil() as usize).div_ceil(4) * 4
        };
        for j in 0..n {
            let (y, x) = (TAU * j as f64 / n as f64).sin_cos();
            axes.push(V::new(x * s, y * s, z))
        }
    }
    ensure!(
        (axes.len() + 1000) * a.samples * 12 < 450_000_000,
        "reduce --samples or increase --angular-step for this integration"
    );
    let probe = Samples::new(c, g, d, inner, outer, a.samples)?;
    let jobs = std::thread::available_parallelism().map_or(1, |x| x.get().min(10));
    let mut scores = axes.iter().copied().map(|v| (v, 0.)).collect::<Vec<_>>();
    std::thread::scope(|scope| {
        let size = scores.len().div_ceil(jobs);
        for part in scores.chunks_mut(size) {
            let data = &probe;
            scope.spawn(move || {
                for (v, y) in part {
                    *y = scan(data, *v, k)
                }
            });
        }
    });
    let mut order = scores.clone();
    order.sort_by(|x, y| y.1.total_cmp(&x.1));
    let mut top = Vec::<(V, f64)>::new();
    let separation = (1.65 * step).max(4.).to_radians().cos();
    for (axis, _) in order {
        if top.iter().any(|p| axis.dot(&p.0).abs() > separation) {
            continue;
        }
        let result = refine(axis, k, &probe, step);
        if !top.iter().any(|p| result.0.dot(&p.0).abs() > separation) {
            top.push(result)
        }
        if top.len() >= a.top.min(30) {
            break;
        }
    }
    top.sort_by(|x, y| y.1.total_cmp(&x.1));
    r.info("rotation_convention","Patterson shell-centred correlation in 12 equal-volume shells. Cartesian X parallel to a, Z parallel to c*. Polar psi from +Z and azimuth phi from +X. Axes are antipodal.");
    r.metric("kappa_deg", k);
    r.metric("angular_step_deg", step);
    r.count("integration_points", probe.input.len());
    r.count("rotation_directions", scores.len());
    r.put("integration_radii_A", [inner, outer]);
    let mut peaks = Vec::new();
    for (i, &(axis, cc)) in top.iter().enumerate() {
        let rot = matrix(axis, k);
        let fractional = c.inv * rot * c.a;
        let error = exp
            .ops
            .iter()
            .map(|op| {
                let m = c.a * op.rot.cast::<f64>() * c.inv;
                (rot - m).norm().min((rot + m).norm())
            })
            .fold(f64::INFINITY, f64::min);
        let [polar, azimuth] = angles(axis);
        peaks.push(json!({"rank":i+1,"CC":cc,"psi_deg":polar,"phi_deg":azimuth,"axis_cartesian":axis.as_slice(),
            "direct_fractional_rotation":rows(fractional),"reciprocal_rotation":rows(fractional.transpose().try_inverse().unwrap()),
            "nearest_crystal_rotation_delta_deg":2.*(error/(2.*2_f64.sqrt())).clamp(0.,1.).asin().to_degrees(),
            "crystallographic":error<0.025}));
    }
    r.put("rotation_peaks", peaks);
    if a.full || a.table.is_some() {
        r.put(
            "rotation_grid",
            scores
                .iter()
                .map(|&(u, cc)| {
                    let [psi, phi] = angles(u);
                    json!({"psi_deg":psi,"phi_deg":phi,"CC":cc})
                })
                .collect::<Vec<_>>(),
        )
    }
    if a.output_format() == "svg" {
        r.put("content", chart(&scores, &top, step, k, inner, outer)?)
    }
    Ok(())
}
