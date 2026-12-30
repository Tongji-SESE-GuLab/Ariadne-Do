//! Fourier convention: A(h) = exp(+2πih·x), density uses the forward
//! transform (negative sign) divided by cell volume. Origin is grid point 0.
use crate::{
    diffraction::{C, Calc},
    files,
    lattice::*,
    model::Model,
    options::Args,
    report::Report,
};
use anyhow::{Result, ensure};
use rustfft::{FftDirection, FftPlanner};
use serde_json::{Value, json};
use std::{f64::consts::TAU, path::Path};

#[derive(Debug, Clone, Copy)]
pub struct Grid {
    pub n: [usize; 3],
    pub len: usize,
}
fn smooth(mut n: usize) -> usize {
    loop {
        let mut k = n;
        for p in [2, 3, 5] {
            while k % p == 0 {
                k /= p
            }
        }
        if k == 1 {
            return n;
        }
        n += 1
    }
}
impl Grid {
    pub fn new(c: &Cell, spacing: f64, hmax: H) -> Result<Self> {
        let n: [usize; 3] = std::array::from_fn(|k| {
            smooth(
                ((c.p[k] / spacing).ceil() as usize)
                    .max(2 * hmax[k] as usize + 1)
                    .max(4),
            )
        });
        let len = n
            .iter()
            .try_fold(1usize, |a, &b| a.checked_mul(b))
            .unwrap_or(usize::MAX);
        ensure!(
            len <= 12_000_000,
            "grid {n:?} too large ({len} samples), increase --grid or restrict resolution"
        );
        Ok(Self { n, len })
    }
    pub fn diffraction(m: &Model, calc: &Calc, grid: f64) -> Result<Self> {
        let mut hmax = [0; 3];
        for x in &calc.obs {
            for op in &m.ops {
                let h = op.hkl(x.h);
                for i in 0..3 {
                    hmax[i] = hmax[i].max(h[i].abs())
                }
            }
        }
        Self::new(&m.c, grid, hmax)
    }
    #[inline]
    pub fn idx(&self, h: H) -> usize {
        let [x, y, z] = h;
        let [nx, ny, nz] = self.n;
        (z.rem_euclid(nz as i32) as usize * ny + y.rem_euclid(ny as i32) as usize) * nx
            + x.rem_euclid(nx as i32) as usize
    }
    #[inline]
    pub fn xyz(&self, i: usize) -> H {
        let [nx, ny, _] = self.n;
        [
            (i % nx) as i32,
            (i / nx % ny) as i32,
            (i / (nx * ny)) as i32,
        ]
    }
    pub fn frac(&self, i: usize) -> V {
        let h = self.xyz(i);
        V::from_fn(|k, _| h[k] as f64 / self.n[k] as f64)
    }
    pub fn fft(&self, v: &mut [C], inverse: bool) {
        let [nx, ny, nz] = self.n;
        let mut plan = FftPlanner::new();
        let direction = if inverse {
            FftDirection::Inverse
        } else {
            FftDirection::Forward
        };
        let fx = plan.plan_fft(nx, direction);
        let fy = plan.plan_fft(ny, direction);
        let fz = plan.plan_fft(nz, direction);
        let mut col = vec![C::default(); ny.max(nz)];
        let mut scratch = vec![
            C::default();
            [&fx, &fy, &fz]
                .iter()
                .map(|f| f.get_inplace_scratch_len())
                .max()
                .unwrap()
        ];
        fx.process_with_scratch(v, &mut scratch);
        for z in 0..nz {
            for x in 0..nx {
                let start = z * nx * ny + x;
                for y in 0..ny {
                    col[y] = v[start + y * nx]
                }
                fy.process_with_scratch(&mut col[..ny], &mut scratch);
                for y in 0..ny {
                    v[start + y * nx] = col[y]
                }
            }
        }
        for i in 0..nx * ny {
            for z in 0..nz {
                col[z] = v[i + z * nx * ny]
            }
            fz.process_with_scratch(&mut col[..nz], &mut scratch);
            for z in 0..nz {
                v[i + z * nx * ny] = col[z]
            }
        }
    }
    pub fn synthesize(&self, m: &Model, calc: &Calc, coef: &[C], patterson: bool) -> Vec<C> {
        let mut grid = vec![C::default(); self.len];
        let mut counts = vec![0_u32; self.len];
        for (x, &value) in calc.obs.iter().zip(coef) {
            if extinct(&m.ops, x.h) || !value.re.is_finite() || !value.im.is_finite() {
                continue;
            }
            for op in &m.ops {
                let h = op.hkl(x.h);
                let f = if patterson {
                    value
                } else {
                    value * C::from_polar(1., -TAU * op.phase24(x.h) as f64 / 24.)
                };
                let j = self.idx(h);
                let k = self.idx(h.map(|v| -v));
                grid[j] += f;
                grid[k] += f.conj();
                counts[j] += 1;
                counts[k] += 1;
            }
        }
        for (f, n) in grid.iter_mut().zip(counts) {
            if n > 0 {
                *f /= n as f64 * m.c.volume
            }
        }
        self.fft(&mut grid, false);
        grid
    }
    fn hydrogen_samples(&self, m: &Model, density: &[f64], a: &Args, r: &mut Report) {
        let mut sites = Vec::new();
        for &i in &m.origin {
            let atom = m.atom(i);
            if atom.occ <= 0. {
                continue;
            }
            let h = std::array::from_fn(|j| (m.images[i].p[j] * self.n[j] as f64).round() as i32);
            let k = self.idx(h);
            let v = density[k];
            let evidence = json!({"atom":atom.label,"density_e_A3":v,"grid_index":self.xyz(k),"sample_fractional":self.frac(k).as_slice(),"fractional":m.images[i].p.as_slice()});
            if a.full {
                sites.push(evidence.clone())
            }
            if r.current() && atom.h() && v < -0.30 {
                r.plat(
                    977,
                    crate::validation::grade(-v, [0.30, 1.5, 2.]),
                    format!("Negative difference density on {} {v:.2} e/Å³", atom.label),
                );
                r.evidence(evidence)
            }
        }
        if a.full {
            r.put("site_density", sites)
        }
    }
    pub fn report(
        &self,
        m: &Model,
        b: &crate::cif::Block,
        density: &[f64],
        a: &Args,
        r: &mut Report,
        kind: &str,
    ) -> Result<()> {
        ensure!(
            density.len() == self.len && density.iter().all(|x| x.is_finite()),
            "invalid map values"
        );
        let mut min = 0;
        let mut max = 0;
        let mut sum = 0.;
        let mut ss = 0.;
        for (i, &v) in density.iter().enumerate() {
            sum += v;
            ss += v * v;
            if v < density[min] {
                min = i
            }
            if v > density[max] {
                max = i
            }
        }
        let mean = sum / self.len as f64;
        let rms = (ss / self.len as f64 - mean.powi(2)).max(0.).sqrt();
        r.info("map_type", kind);
        r.metric("map_min", density[min] as f32 as f64);
        r.metric("map_max", density[max] as f32 as f64);
        r.metric("map_rms", rms);
        r.metric("map_mean", mean);
        r.put("grid", self.n);
        for (k, i) in [("min", min), ("max", max)] {
            let p = self.frac(i);
            let (at, d) = nearest(m, p);
            r.info(
                &format!("map_{k}_xyz"),
                format!("{:.5},{:.5},{:.5}", p.x, p.y, p.z),
            );
            r.info(
                &format!("map_{k}_near"),
                format!("{} {:.4} at {d:.3} A", m.label(at), density[i]),
            );
        }
        if kind == "difference" && rms > 1e-8 {
            let validation = r
                .info
                .get("map_selection")
                .is_some_and(|v| v == "validation");
            let peaks = self.peaks(m, density, rms, validation, r.scientific());
            r.info(
                "peak_position_method",
                if validation && !r.scientific() {
                    "section-order 19-point validation fit, voxel height"
                } else {
                    "XYZ Hessian stationary point, signed-definite curvature, voxel fallback"
                },
            );
            let screen = !r.info.contains_key("refinement_twin")
                && !r.info.contains_key("aspherical_scattering");
            if screen {
                self.hydrogen_samples(m, density, a, r)
            }
            let mut cc = 0;
            let mut seen = [0usize, 0];
            for x in &peaks {
                let Some(v) = x["density_e_A3"].as_f64() else {
                    continue;
                };
                let sign = (v < 0.) as usize;
                seen[sign] += 1;
                if seen[sign] > 25 || v.abs() < 0.10 {
                    continue;
                }
                let d = x["heavy_distance_A"].as_f64().unwrap_or(f64::INFINITY);
                let atom = x["heavy_atom"].as_str().unwrap_or("");
                let nearest_heavy = x["heavy_atom"].as_str().unwrap_or("");
                let d1 = x["heavy_distance_A"].as_f64().unwrap_or(f64::INFINITY);
                let d2 = x["second_distance_A"].as_f64().unwrap_or(f64::INFINITY);
                let metal = x["on_metal"] == true;
                let historical_metal =
                    !r.current() && x["nearest_heavy_is_metal"] == true && !metal;
                let limits = if metal {
                    [1., 1.5, 2.]
                } else {
                    [1.5, 2.5, 3.5]
                };
                let height = if r.scientific() {
                    v.abs()
                } else {
                    (100. * v.abs()).round() / 100.
                };
                if screen && !historical_metal && d < 3.2 && height > limits[0] && r.era() >= 201101
                {
                    let code = if metal { 973 } else { 971 } + (v < 0.) as usize;
                    r.plat(
                        code,
                        crate::validation::grade(height, limits),
                        format!("{atom} residual density {v:.3} e/A^3 at {d:.3} A"),
                    );
                    r.evidence(x.clone())
                }
                if screen
                    && r.era() >= 201112
                    && matches!(x["heavy_element"].as_str(), Some("N" | "O"))
                    && (x["heavy_element"] == "O" || d2 < 3.2)
                    && d1 > 0.4
                    && d1 < 1.1
                    && d2 > 1.75
                    && v.abs() > 0.4
                {
                    r.plat(
                        if v > 0. { 975 } else { 976 },
                        crate::validation::grade(v.abs(), [0.30, 1.5, 2.]),
                        format!("Residual density {v:.3} e/A^3 at {d1:.3} A from {nearest_heavy}"),
                    );
                    r.evidence(x.clone())
                }
                if v > 0. && d1 < 0.9 && d2 < 0.9 && x["on_carbon_bond"] == true {
                    cc += 1
                }
            }
            r.count("positive_CC_peaks", cc);
            r.count("screened_positive_peaks", seen[0].min(25));
            r.count("screened_negative_peaks", seen[1].min(25));
            if screen
                && r.era() >= 201601
                && a.mode == "experiment"
                && r.metrics.contains_key("fcf_R1_2sigma")
                && has_carbon_bond(m)
            {
                r.plat(
                    978,
                    if r.era() < 201801 && cc == 0 {
                        'C'
                    } else {
                        'G'
                    },
                    format!("Positive residual maxima close to two carbon sites: {cc}"),
                )
            }
            if a.full {
                r.put("peaks", &peaks)
            }
        }
        if a.command == "contour" {
            crate::contour::run(m, b, self, density, a, r, kind)?
        }
        if let Some(path) = &a.map {
            self.ccp4(&m.c, density, path, kind)?;
            r.info("map", path.display())
        }
        Ok(())
    }
    /// Stationary point of the 3-D quadratic defined by central differences.
    /// Accept a subvoxel move only inside the local extremum's quadratic basin.
    pub(crate) fn stationary(&self, v: &[f64], i: usize) -> (V, f64) {
        let k = self.xyz(i);
        let mut grad = V::zeros();
        let mut h = M::zeros();
        for u in 0..3 {
            let mut p = k;
            p[u] += 1;
            let mut n = k;
            n[u] -= 1;
            grad[u] = (v[self.idx(p)] - v[self.idx(n)]) * 0.5;
            h[(u, u)] = v[self.idx(p)] + v[self.idx(n)] - 2. * v[i];
            for t in 0..u {
                let mut z = 0.;
                for du in [-1, 1] {
                    for dt in [-1, 1] {
                        let mut x = k;
                        x[u] += du;
                        x[t] += dt;
                        z += v[self.idx(x)] * (du * dt) as f64;
                    }
                }
                h[(u, t)] = 0.25 * z;
                h[(t, u)] = h[(u, t)];
            }
        }
        let pos = self.frac(i);
        if let Some(inv) = h.try_inverse() {
            let dp = -inv * grad;
            if dp.amax() <= 0.8 && (-v[i].signum() * h).cholesky().is_some() {
                let delta = V::from_fn(|j, _| dp[j] / self.n[j] as f64);
                return (wrap(pos + delta), v[i] + 0.5 * grad.dot(&dp));
            }
        }
        (pos, v[i])
    }
    // Isotropic least-squares quadratic on the centre, six axial and
    // twelve edge samples. Coordinates are fitted. Alert heights use the
    // original sample, independent of the tensor interpolation for export.
    fn validation_position(&self, v: &[f64], i: usize) -> V {
        let k = self.xyz(i);
        let mut grad = V::zeros();
        let mut num = 0.;
        let mut den = 0.;
        let sign = v[i].signum();
        let mean_r2 = 30. / 19.;
        for a in -1..=1 {
            for b in -1..=1 {
                for c in -1..=1 {
                    let h = [a, b, c];
                    let p = vec(h);
                    let r2 = p.norm_squared();
                    if r2 > 2. {
                        continue;
                    }
                    let val = (sign * v[self.idx(crate::graph::add(k, h))]).max(0.);
                    grad += val * p;
                    num += (r2 - mean_r2) * val;
                    den += (r2 - mean_r2).powi(2)
                }
            }
        }
        let curvature = -2. * num / den;
        if curvature > 1e-15 {
            // The historical validation peak list uses the two transverse
            // offsets in section-then-row order. The raw map, voxel location
            // and full Hessian fit stay in ordinary crystallographic XYZ.
            let offset = V::new(grad.x, grad.z, grad.y) / (10. * curvature);
            if offset.amax() <= 1. {
                return wrap(self.frac(i) + V::from_fn(|k, _| offset[k] / self.n[k] as f64));
            }
        }
        self.frac(i)
    }
    fn peaks(
        &self,
        m: &Model,
        v: &[f64],
        rms: f64,
        validation: bool,
        scientific: bool,
    ) -> Vec<Value> {
        let legacy = validation && !scientific;
        let mut peaks = Vec::new();
        for (i, &x) in v.iter().enumerate() {
            if x.abs() < if validation { 0.05 } else { 2.5 * rms } {
                continue;
            }
            let [a, b, c] = self.xyz(i);
            let mut is_peak = true;
            'test: for dx in -1..=1 {
                for dy in -1..=1 {
                    for dz in -1..=1 {
                        if dx == 0 && dy == 0 && dz == 0 || legacy && dx != 0 && dy != 0 && dz != 0
                        {
                            continue;
                        }
                        let j = self.idx([a + dx, b + dy, c + dz]);
                        if (x > 0. && v[j] > x) || (x < 0. && v[j] < x) || v[j] == x && j < i {
                            is_peak = false;
                            break 'test;
                        }
                    }
                }
            }
            if is_peak {
                peaks.push(i)
            }
        }
        peaks.sort_by(|&i, &j| v[j].abs().total_cmp(&v[i].abs()));
        let mut result = Vec::new();
        let fit: Vec<_> = peaks
            .into_iter()
            .take(6000)
            .map(|i| {
                let fitted = self.stationary(v, i);
                let (p, val) = if legacy {
                    (self.validation_position(v, i), v[i])
                } else {
                    fitted
                };
                (i, p, val, fitted)
            })
            .collect();
        let tol = if validation { 0.5 } else { 0.45 };
        let bins = crate::graph::Bins::from_points(&m.c, tol, fit.iter().map(|a| a.1));
        let atoms = crate::graph::Bins::new(m, 3.5);
        let mut suppressed = vec![false; fit.len()];
        for (rank, &(i, p, value, fitted)) in fit.iter().enumerate() {
            if suppressed[rank] {
                continue;
            }
            // Mark equivalent lower-ranked extrema, keeping the original
            // sign and peak order. No all-pairs symmetry scan is required.
            for op in &m.ops {
                let q = op.apply(p);
                bins.neighbors(q, |u| {
                    if u > rank
                        && v[i].is_sign_positive() == v[fit[u].0].is_sign_positive()
                        && m.c.near(q - fit[u].1, tol)
                    {
                        suppressed[u] = true
                    }
                })
            }
            let mut near = (3.5, usize::MAX);
            let mut closest = [(3.5, usize::MAX, [0; 3]); 2];
            let mut local = Vec::new();
            atoms.neighbors(p, |j| local.push(j));
            local.sort_unstable();
            for other in local {
                let y = &m.images[other];
                let a = m.atom(other);
                if scientific && a.occ <= 0. {
                    continue;
                }
                m.c.shifts(y.p - p, closest[1].0, |s, _, dist| {
                    if dist < near.0 {
                        near = (dist, other)
                    }
                    if a.h() || a.occ <= 0. {
                        return;
                    }
                    let same = |u: usize| legacy && u != usize::MAX && m.images[u].site == y.site;
                    if dist < closest[0].0 {
                        if !same(closest[0].1) {
                            closest[1] = closest[0]
                        }
                        closest[0] = (dist, other, s)
                    } else if dist < closest[1].0 && !same(closest[0].1) {
                        closest[1] = (dist, other, s)
                    }
                });
            }
            let (j, d) = if near.1 == usize::MAX {
                nearest(m, p)
            } else {
                (near.1, near.0)
            };
            let [(d1, k, s), (d2, k2, s2)] = closest;
            let present = |u: usize| u != usize::MAX;

            let trace = |j: usize, s: H| present(j).then(|| m.trace(j, s));
            let carbon_bond = present(k)
                && present(k2)
                && cc_link(
                    m,
                    k,
                    k2,
                    (m.c.a * (m.images[k].p - m.images[k2].p + vec(s) - vec(s2))).norm(),
                );
            result.push(json!({"fractional":p.as_slice(),"voxel_fractional":self.frac(i).as_slice(),"fitted_fractional":fitted.0.as_slice(),"fitted_density_e_A3":fitted.1,"density_e_A3":value,"sample_e_A3":v[i],"sigma":value/rms,"nearest":m.label(j),"distance_A":d,
            "on_metal":present(k)&&m.atom(k).e().metal&&d1<0.20,"nearest_heavy_is_metal":present(k)&&m.atom(k).e().metal,"on_carbon_bond":carbon_bond,"element":m.atom(j).el,
            "heavy_atom":present(k).then(||m.label(k)),"heavy_element":present(k).then(||&m.atom(k).el),
            "heavy_distance_A":present(k).then_some(d1),"heavy_image":trace(k,s),
            "second_distance_A":present(k2).then_some(d2),"second_element":present(k2).then(||&m.atom(k2).el),"second_image":trace(k2,s2)}));
            if result.len() >= 100 && (!validation || v[i].abs() < 0.4) || result.len() >= 1500 {
                break;
            }
        }
        result
    }
    pub fn ccp4(&self, c: &Cell, density: &[f64], path: &Path, kind: &str) -> Result<()> {
        let mut bytes = vec![0u8; 1024];
        bytes.reserve(4 * self.len);
        let mut head = [0i32; 256];
        let f32n = |x: f64| (x as f32).to_bits() as i32;
        for i in 0..3 {
            head[i] = self.n[i] as i32;
            head[i + 7] = head[i];
            head[i + 16] = i as i32 + 1
        }
        for i in 0..6 {
            head[10 + i] = f32n(c.p[i])
        }
        head[3] = 2;
        head[22] = 1; // full expanded cell in P1
        let mean = density.iter().sum::<f64>() / density.len() as f64;
        head[19] = f32n(density.iter().copied().fold(f64::INFINITY, f64::min));
        head[20] = f32n(density.iter().copied().fold(f64::NEG_INFINITY, f64::max));
        head[21] = f32n(mean);
        head[54] = f32n(
            (density.iter().map(|&v| (v - mean).powi(2)).sum::<f64>() / self.len as f64).sqrt(),
        );
        head[55] = 1;
        for (i, x) in head.iter().enumerate() {
            bytes[4 * i..4 * i + 4].copy_from_slice(&x.to_le_bytes())
        }
        bytes[208..212].copy_from_slice(b"MAP ");
        bytes[212..216].copy_from_slice(&[68, 65, 0, 0]);
        let label = format!("Ariadne Do {kind} / full cell / XYZ");
        bytes[224..224 + label.len()].copy_from_slice(label.as_bytes());
        for &v in density {
            bytes.extend_from_slice(&(v as f32).to_le_bytes())
        }
        files::save(path, bytes)
    }
}
fn cc_link(m: &Model, i: usize, j: usize, d: f64) -> bool {
    let a = m.atom(i);
    let b = m.atom(j);
    a.el == "C"
        && b.el == "C"
        && a.occ > 0.
        && b.occ > 0.
        && !a.exclusive(b)
        && d >= 0.4
        && d <= a.e().cov + b.e().cov + 0.34
}
fn has_carbon_bond(m: &Model) -> bool {
    if !m.counts.contains_key("C") {
        return false;
    }
    let cut = 2. * ELEMENTS["C"].cov + 0.34;
    let bins = crate::graph::Bins::new(m, cut);
    for &i in &m.origin {
        if m.atom(i).el != "C" {
            continue;
        }
        let p = m.images[i].p;
        let mut found = false;
        bins.neighbors(p, |j| {
            if !found && m.atom(j).el == "C" {
                m.c.shifts(m.images[j].p - p, cut, |_, _, d| {
                    if cc_link(m, i, j, d) {
                        found = true
                    }
                })
            }
        });
        if found {
            return true;
        }
    }
    false
}
fn nearest(m: &Model, p: V) -> (usize, f64) {
    let mut at = 0;
    let mut dist = f64::INFINITY;
    for (j, x) in m.images.iter().enumerate() {
        let d = x.p - p;
        let wrapped = d - d.map(f64::round);
        let v = (m.c.a * wrapped).norm();
        if v < dist {
            dist = v;
            at = j
        }
    }
    for (j, x) in m.images.iter().enumerate() {
        let d = x.p - p;
        if (0..3).any(|k| (d[k] - d[k].round()).abs() > dist * m.c.recip[k]) {
            continue;
        }
        m.c.shifts(d, dist, |_, _, v| {
            if v < dist {
                at = j;
                dist = v
            }
        })
    }
    (at, dist)
}
fn validation_grid(m: &Model, c: &Calc) -> Result<Grid> {
    let mut n = std::array::from_fn(|k| {
        ((m.c.p[k] * 3.).floor() as usize + 1)
            .max(16)
            .next_power_of_two()
    });
    for o in &c.obs {
        for op in &m.ops {
            let h = op.hkl(o.h);
            for j in 0..3 {
                n[j] = n[j].max((h[j].unsigned_abs() as usize * 2 + 1).next_power_of_two())
            }
        }
    }
    let len = n
        .iter()
        .try_fold(1usize, |n, &k| n.checked_mul(k))
        .unwrap_or(usize::MAX);
    ensure!(
        len <= 12_000_000,
        "validation grid {n:?} too large, use --map-selection all and set --grid"
    );
    Ok(Grid { n, len })
}
/// Reconstruct real scattering amplitudes, merging equivalent reflections
/// after subtracting the complex anomalous contribution at each measured
/// phase. The cutoff is on calculated F, not on the observed intensity.
fn validation_coefficients(m: &Model, c: &Calc, r: &mut Report) -> Result<Vec<C>> {
    let scale = c.absolute_scale.unwrap_or(c.scale);
    let mut groups = std::collections::HashMap::<H, (f64, f64, f64)>::new();
    let mut keys = Vec::with_capacity(c.obs.len());
    for ((o, fc), normal) in c.obs.iter().zip(&c.coeff).zip(&c.normal) {
        let k = canonical(&m.ops, o.h, true);
        keys.push(k);
        if !o.sig.is_finite()
            || o.sig <= 0.
            || fc.norm() < 1e-10
            || matches!(o.status.as_str(), "x" | "X" | "f" | "F")
            || extinct(&m.ops, o.h)
        {
            continue;
        }
        let fo = o.fo() / scale;
        let sigma_i = o.sig / scale.powi(2);
        let sigma_f = (sigma_i.sqrt().min(sigma_i / fo.max(1e-4))
            * std::f64::consts::FRAC_1_SQRT_2)
            .max(0.0001);
        let observed = (*fc * (fo / fc.norm()) - (*fc - *normal)).norm();
        let w = 1. / sigma_f.powi(2);
        let entry = groups.entry(k).or_insert((0., 0., sigma_f));
        entry.0 += w * observed;
        entry.1 += w
    }
    let mut used = 0;
    let mut selected = std::collections::HashSet::new();
    let coeff = c
        .normal
        .iter()
        .zip(keys)
        .map(|(&normal, h)| {
            if let Some(&(sum, weight, sd)) = groups.get(&h)
                && normal.norm()
                    > 4. * if r.scientific() {
                        1. / weight.sqrt()
                    } else {
                        sd
                    }
            {
                used += 1;
                selected.insert(h);
                normal * (sum / (weight * normal.norm()) - 1.)
            } else {
                C::new(f64::NAN, 0.)
            }
        })
        .collect();
    ensure!(used > 0, "no reflections for the validation map");
    r.info(
        "map_merged_sigma",
        if r.scientific() {
            "inverse square root of summed inverse-variance weights"
        } else {
            "first observation in orbit"
        },
    );
    r.count("map_reflections", used);
    r.count("map_independent_reflections", selected.len());
    r.metric("map_amplitude_scale", scale);
    r.info("map_selection", "validation");
    r.info(
        "map_criterion",
        "Fc(normal) > 4 sigma(F), anomalous contribution removed, weighted Friedel merge",
    );
    Ok(coeff)
}
pub fn fourier(m: &Model, b: &crate::cif::Block, c: &Calc, a: &Args, r: &mut Report) -> Result<()> {
    let validate = a.map_selection == "validation"
        || a.map_selection == "auto"
            && a.mode == "experiment"
            && a.map_type == "difference"
            && c.absolute_scale.is_some()
            && c.obs.iter().any(|o| o.sig > 0.);
    if validate {
        ensure!(
            a.map_type == "difference",
            "validation selection is for difference maps"
        );
        let grid = if (a.grid - 0.25).abs() < 1e-9 {
            validation_grid(m, c)?
        } else {
            crate::solvent::mesh(m, a.grid, Some(c))?
        };
        let coef = validation_coefficients(m, c, r)?;
        let map = grid.synthesize(m, c, &coef, false);
        r.metric(
            "map_max_imag",
            map.iter().map(|z| z.im.abs()).fold(0., f64::max),
        );
        let density = map.iter().map(|z| z.re).collect::<Vec<_>>();
        return grid.report(m, b, &density, a, r, &a.map_type);
    }
    let grid = crate::solvent::mesh(m, a.grid, Some(c))?;
    let filter = (a.map_selection == "observed"
        || a.mode == "experiment" && a.map_selection == "auto" && a.map_type == "difference")
        && c.obs.iter().any(|o| o.sig > 0.);
    let mut used = 0;
    let coef = c
        .obs
        .iter()
        .zip(&c.coeff)
        .map(|(o, &fc)| {
            if filter && !o.strong(2.) {
                return C::new(f64::NAN, 0.);
            }
            used += 1;
            let fo = o.fo() / c.scale;
            let f = fc.norm();
            if a.map_type == "patterson" {
                return C::new(o.i / c.scale.powi(2), 0.);
            }
            if f < 1e-10 {
                return C::new(0., 0.);
            }
            let mag = match a.map_type.as_str() {
                "fo" => fo,
                "fc" => f,
                "2fo-fc" => 2. * fo - f,
                _ => fo - f,
            };
            fc * (mag / f)
        })
        .collect::<Vec<_>>();
    r.count("map_reflections", used);
    r.info("map_selection", if filter { "I > 2 sigma" } else { "all" });
    ensure!(used > 0, "no reflections for selected map");
    let v = grid.synthesize(m, c, &coef, a.map_type == "patterson");
    r.metric(
        "map_max_imag",
        v.iter().map(|z| z.im.abs()).fold(0., f64::max),
    );
    let density = v.iter().map(|x| x.re).collect::<Vec<_>>();
    grid.report(m, b, &density, a, r, &a.map_type)
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn fft_roundtrip() {
        let g = Grid {
            n: [6, 5, 4],
            len: 120,
        };
        let mut v = vec![C::default(); 120];
        v[52] = C::new(2., 3.);
        let copy = v.clone();
        g.fft(&mut v, false);
        g.fft(&mut v, true);
        for (a, b) in v.iter().zip(copy) {
            assert!((*a / 120. - b).norm() < 1e-11)
        }
    }
}
