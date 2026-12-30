//! Symmetry-constrained structure solution. Only measured intensities enter
//! the search, never supplied phases, calculated amplitudes or coordinates.
use crate::{
    cif::Block,
    diffraction::C,
    formats,
    fourier::Grid,
    lattice::*,
    model::formula,
    options::Args,
    reflection::Obs,
    report::Report,
    xprep::{Experiment, merge},
};
use anyhow::{Context, Result, ensure};
use nalgebra::{DMatrix, DVector};
use serde_json::json;
use std::{
    collections::BTreeMap,
    f64::consts::{PI, TAU},
};

#[derive(Clone, Copy)]
struct Site {
    el: usize,
    p: V,
    u: f64,
}
struct Reflection {
    s2: f64,
    fo: f64,
    sig: f64,
    expected: f64,
    amplitudes: Vec<f64>,
    mappings: Vec<(H, C)>,
}
struct Search<'a> {
    c: &'a Cell,
    ops: &'a [Op],
    elements: Vec<String>,
    inventory: Vec<usize>,
    obs: Vec<Reflection>,
    grid: Grid,
    sharpen: f64,
    u0: f64,
}
pub fn inventory(exp: &Experiment) -> Result<Vec<(String, usize)>> {
    let z = exp.meta.z.context("provide --z for structure solution")?;
    let sum = exp
        .meta
        .sum
        .as_deref()
        .context("provide --formula for structure solution")?;
    let mut result = Vec::new();
    for (el, n) in formula(sum)? {
        if ELEMENTS[&el].z <= 1 {
            continue;
        }
        let sites = z * n / exp.ops.len() as f64;
        ensure!(
            sites.round() >= 1. && sites <= 1000. && (sites - sites.round()).abs() < 1e-6,
            "{el} requires special positions or fractional occupancies, use --phasing ariadnexl for a whole-cell hypothesis"
        );
        ensure!(
            ELEMENTS[&el].it.is_some(),
            "missing scattering factors for {el}"
        );
        result.push((el, sites.round() as usize))
    }
    result.sort_by_key(|(el, _)| std::cmp::Reverse(ELEMENTS[el].z));
    ensure!(!result.is_empty(), "non-hydrogen content required");
    Ok(result)
}
pub fn prefer(exp: &Experiment, a: &Args) -> bool {
    if a.phasing != "auto" {
        return a.phasing != "ariadnexl";
    }
    if a.options.is_some() || exp.meta.sg.is_none() {
        return false;
    }
    inventory(exp).is_ok_and(|v| v.iter().map(|i| i.1).sum::<usize>() <= 40)
}
fn symmetric_grid(c: &Cell, ops: &[Op], spacing: f64, hmax: H) -> Result<Grid> {
    let base = Grid::new(c, spacing, hmax)?;
    let mut n = base.n;
    for _ in 0..3 {
        for op in ops {
            for i in 0..3 {
                for j in 0..3 {
                    if op.rot[(i, j)] != 0 {
                        n[i] = n[i].max(n[j])
                    }
                }
                while !(n[i] * op.t[i].unsigned_abs() as usize).is_multiple_of(24) {
                    n[i] += 1
                }
            }
        }
    }
    let len = n.iter().product::<usize>();
    ensure!(
        len <= 6_000_000,
        "phasing FFT requires {len} points, use a coarser --grid"
    );
    Ok(Grid { n, len })
}
impl<'a> Search<'a> {
    fn new(e: &'a Experiment, rows: &[Obs], a: &Args) -> Result<Self> {
        let content = inventory(e)?;
        let elements = content.iter().map(|x| x.0.clone()).collect::<Vec<_>>();
        let inventory: Vec<_> = content
            .iter()
            .enumerate()
            .flat_map(|(k, v)| std::iter::repeat_n(k, v.1))
            .collect();
        ensure!(
            inventory.len() <= 160,
            "use a smaller asymmetric unit for atomic search"
        );
        let mut obs = Vec::new();
        let mut hmax = [0; 3];
        let mut stats = [0.; 5];
        let mut ortho: Vec<_> = e.ops.iter().filter(|op| op.rot != IM::identity()).collect();
        ortho.sort_by_key(|op| irows(op.rot));
        ortho.dedup_by_key(|op| irows(op.rot));
        ortho.push(
            e.ops
                .iter()
                .find(|o| **o == Op::identity())
                .context("identity operation required")?,
        );
        for x in merge(rows, &e.ops, true)? {
            let h = x.h;
            if extinct(&e.ops, h) {
                continue;
            }
            let s2 = e.cell.q(h).norm_squared() / 4.;
            let amplitudes = elements
                .iter()
                .map(|el| {
                    let t = ELEMENTS[el].it.unwrap();
                    t[8] + (0..4).map(|j| t[j] * (-t[j + 4] * s2).exp()).sum::<f64>()
                })
                .collect::<Vec<_>>();
            let mappings = ortho
                .iter()
                .map(|op| {
                    let t = op.hkl(h);
                    for j in 0..3 {
                        hmax[j] = hmax[j].max(t[j].abs())
                    }
                    (t, C::from_polar(1., TAU * op.phase24(h) as f64 / 24.))
                })
                .collect::<Vec<_>>();
            let eps = mappings.iter().filter(|(k, _)| *k == h).count() as f64;
            let expected = inventory
                .iter()
                .map(|&i| amplitudes[i].powi(2))
                .sum::<f64>()
                * eps
                * e.ops.len() as f64;
            if x.i > 0. && expected > 0. {
                let y = (x.i / expected).ln();
                stats[0] += 1.;
                stats[1] += s2;
                stats[2] += s2 * s2;
                stats[3] += y;
                stats[4] += s2 * y;
            }
            obs.push(Reflection {
                s2,
                fo: x.fo(),
                sig: x.sig,
                expected,
                amplitudes,
                mappings,
            })
        }
        ensure!(
            obs.len() >= 30.max(inventory.len() * 5) && stats[0] > 20.,
            "too few independent intensities for a phase search"
        );
        let [n, x, xx, y, xy] = stats;
        let slope = (n * xy - x * y) / (n * xx - x * x);
        let u0 = if slope.is_finite() {
            (-slope / (16. * PI * PI)).clamp(0.008, 0.065)
        } else {
            0.025
        };
        let grid = symmetric_grid(&e.cell, &e.ops, a.grid, hmax)?;
        Ok(Self {
            c: &e.cell,
            ops: &e.ops,
            elements,
            inventory,
            obs,
            grid,
            u0,
            sharpen: 4. * PI * PI * u0,
        })
    }
    fn normal(&self, x: &Reflection) -> f64 {
        let weight = x.fo * x.fo / (x.fo * x.fo + x.sig);
        (x.fo * x.fo * weight / x.expected * (2. * self.sharpen * x.s2).exp())
            .max(0.)
            .sqrt()
    }
    fn synthesize(&self, coef: &[C], pat: bool) -> Vec<f64> {
        let mut buf = vec![C::default(); self.grid.len];
        let mut count = vec![0u16; self.grid.len];
        for (r, &v) in self.obs.iter().zip(coef) {
            for &(h, phase) in &r.mappings {
                let z = if pat { v } else { v * phase.conj() };
                let j = self.grid.idx(h);
                let k = self.grid.idx(h.map(|v| -v));
                buf[j] += z;
                buf[k] += z.conj();
                count[j] += 1;
                count[k] += 1
            }
        }
        for (x, n) in buf.iter_mut().zip(count) {
            *x /= n.max(1) as f64
        }
        self.grid.fft(&mut buf, false);
        buf.into_iter().map(|v| v.re).collect()
    }
    fn peaks(&self, values: &[f64], n: usize) -> Vec<(V, f64)> {
        let mut peaks = Vec::new();
        for (i, &v) in values.iter().enumerate() {
            if v <= 0. {
                continue;
            }
            let h = self.grid.xyz(i);
            if (0..3).any(|j| {
                let mut k = h;
                k[j] += 1;
                let plus = values[self.grid.idx(k)];
                k[j] -= 2;
                plus > v || values[self.grid.idx(k)] >= v
            }) {
                continue;
            }
            peaks.push((i, v))
        }
        peaks.sort_by(|a, b| b.1.total_cmp(&a.1));
        peaks
            .into_iter()
            .take(n)
            .map(|(i, _)| self.grid.stationary(values, i))
            .collect()
    }
    fn allowed(&self, sites: &[Site], el: usize, p: V) -> bool {
        let r = ELEMENTS[&self.elements[el]].cov;
        for op in self.ops {
            let v = op.apply(p);
            if *op != Op::identity() && self.c.near(v - p, (1.27 * r).clamp(0.85, 1.55)) {
                return false;
            }
            for x in sites {
                let d = (0.63 * (r + ELEMENTS[&self.elements[x.el]].cov)).clamp(0.86, 1.65);
                if self.c.near(v - x.p, d) {
                    return false;
                }
            }
        }
        true
    }
    fn distinct(&self, sites: &[Site], p: V, dist: f64) -> bool {
        self.ops
            .iter()
            .all(|op| sites.iter().all(|x| !self.c.near(x.p - op.apply(p), dist)))
    }
    fn factor(&self, s: &Site, r: &Reflection) -> f64 {
        let mult = self.ops.len() / r.mappings.len();
        mult as f64 * r.amplitudes[s.el] * (-8. * PI * PI * s.u * r.s2).exp()
    }
    fn atom(&self, s: &Site, r: &Reflection) -> C {
        self.factor(s, r)
            * r.mappings
                .iter()
                .map(|&(h, t)| t * C::from_polar(1., TAU * s.p.dot(&vec(h))))
                .sum::<C>()
    }
    fn coefficient(&self, sites: &[Site]) -> Vec<C> {
        self.obs
            .iter()
            .map(|r| sites.iter().map(|s| self.atom(s, r)).sum())
            .collect()
    }
    fn score(&self, f: &[C]) -> (f64, f64, f64) {
        let mut xy = 0.;
        let mut xx = 0.;
        let mut yy = 0.;
        let mut sum = 0.;
        for (r, z) in self.obs.iter().zip(f) {
            xy += r.fo * z.norm();
            xx += z.norm_sqr();
            yy += r.fo * r.fo;
            sum += r.fo
        }
        let scale = xy / xx.max(1e-20);
        let r1 = self
            .obs
            .iter()
            .zip(f)
            .map(|(r, z)| (r.fo - scale * z.norm()).abs())
            .sum::<f64>()
            / sum;
        (scale, r1, (1. - xy * scale / yy).max(0.))
    }

    // Minimize the squared amplitude residual while eliminating the common
    // scale at every step. Each derivative sums all images of a single ASU
    // parameter. A damped step also accommodates floating origin directions.
    fn improve(&self, sites: &mut [Site], cycles: usize, thermal: bool) -> f64 {
        let stride = if thermal { 4 } else { 3 };
        let dim = stride * sites.len() + 1;
        let mut fc = self.coefficient(sites);
        let mut score = self.score(&fc);
        let mut damping = 0.01;
        let lengths = V::from_fn(|j, _| self.c.p[j]);
        let mut derivatives = vec![C::default(); dim];
        for _ in 0..cycles {
            let mut design = DMatrix::zeros(dim, self.obs.len());
            let mut residual = DVector::zeros(self.obs.len());
            for (k, r) in self.obs.iter().enumerate() {
                let amplitude = fc[k].norm().max(1e-12);
                let unit = fc[k].conj() / amplitude;
                for (i, s) in sites.iter().enumerate() {
                    let j = i * stride;
                    let mut term = C::default();
                    let factor = self.factor(s, r);
                    let mut dx = [C::default(); 3];
                    for &(h, t) in &r.mappings {
                        let phase = t * C::from_polar(factor, TAU * s.p.dot(&vec(h)));
                        term += phase;
                        for l in 0..3 {
                            dx[l] += phase * h[l] as f64
                        }
                    }
                    for l in 0..3 {
                        derivatives[j + l] = C::new(-dx[l].im, dx[l].re) * (TAU / lengths[l])
                    }
                    if thermal {
                        derivatives[j + 3] = -8. * PI * PI * r.s2 * term * 0.025
                    }
                }
                for i in 0..dim - 1 {
                    design[(i, k)] = score.0 * (derivatives[i] * unit).re
                }
                design[(dim - 1, k)] = score.0 * amplitude;
                residual[k] = r.fo - score.0 * amplitude;
            }
            let rhs = &design * residual;
            let norm = &design * design.transpose();
            let mut accepted = false;
            for _ in 0..6 {
                let mut normal = norm.clone();
                for j in 0..dim {
                    normal[(j, j)] += damping * norm[(j, j)].max(1e-6)
                }
                let Some(ch) = normal.cholesky() else {
                    damping *= 10.;
                    continue;
                };
                let step = ch.solve(&rhs);
                let mut next = sites.to_vec();
                for (i, s) in next.iter_mut().enumerate() {
                    let j = i * stride;
                    let delta = V::new(step[j], step[j + 1], step[j + 2]);
                    let shift = delta.component_div(&lengths);
                    s.p = wrap(s.p + shift * (0.19 / (self.c.a * shift).norm().max(0.19)));
                    if thermal {
                        s.u = (s.u + (step[j + 3] * 0.025).clamp(-0.012, 0.012)).clamp(0.004, 0.14)
                    }
                }
                let pred = self.coefficient(&next);
                let test = self.score(&pred);
                if test.2 < score.2 {
                    let diff = score.2 - test.2;
                    sites.copy_from_slice(&next);
                    fc = pred;
                    score = test;
                    accepted = true;
                    if diff < 1e-9 {
                        return score.1;
                    }
                    damping = (damping * 0.35).max(1e-6);
                    break;
                }
                damping *= 6.;
            }
            if !accepted {
                break;
            }
        }
        score.1
    }
    fn patterson(&self, trials: usize) -> Vec<(Vec<Site>, f64)> {
        let el = self.inventory[0];
        let atom = |p| Site { el, p, u: self.u0 };
        let mut relevant = Vec::new();
        for op in self.ops {
            if op.rot != IM::identity() && !relevant.iter().any(|v: &&Op| v.rot == op.rot) {
                relevant.push(op)
            }
        }
        if relevant.is_empty() {
            return vec![(vec![atom(V::zeros())], 1.)];
        }
        let coeff = self
            .obs
            .iter()
            .map(|r| C::new(self.normal(r).powi(2), 0.))
            .collect::<Vec<_>>();
        let pat = self.synthesize(&coeff, true);
        let mut score = vec![0.; self.grid.len];
        let dim = V::from_fn(|j, _| self.grid.n[j] as f64);
        // Harker-vector minimum function, with a mean term to discriminate
        // between symmetry-related planes and axes.
        for (i, v) in score.iter_mut().enumerate() {
            let p = self.grid.frac(i);
            let mut low = f64::INFINITY;
            let mut sum = 0.;
            for op in &relevant {
                let d = op.apply(p) - p;
                if self.c.near(d, 0.93) {
                    low = f64::NEG_INFINITY;
                    break;
                }
                let x = pat[self.grid.idx(ivec(d.component_mul(&dim)))];
                low = low.min(x);
                sum += x;
            }
            *v = (low * 0.65 + sum * 0.35 / relevant.len() as f64).max(0.);
        }
        let mut unique = Vec::new();
        let mut seeds = Vec::new();
        let m = trials.max(3) * 10;
        let peaks = self.peaks(&score, m * self.ops.len().min(12) * 4);
        for (p, h) in peaks {
            if !self.allowed(&[], el, p) || !self.distinct(&unique, p, 0.32) {
                continue;
            }
            let site = atom(p);
            // Space-group origin choices can yield the same complete
            // heavy-atom intensity pattern. Test actual amplitudes.
            let sig: Vec<_> = self
                .obs
                .iter()
                .step_by((self.obs.len() / 45).max(1))
                .map(|r| self.atom(&site, r).norm() / r.amplitudes[el].max(1e-10))
                .collect();
            if seeds.iter().any(|(_, _, x): &(Site, f64, Vec<f64>)| {
                x.iter()
                    .zip(&sig)
                    .map(|(u, v)| (u - v).powi(2))
                    .sum::<f64>()
                    < 0.0005 * sig.len() as f64
            }) {
                continue;
            }
            seeds.push((site, h, sig));
            unique.push(site);
            if unique.len() >= m {
                break;
            }
        }
        let mut rows = seeds
            .into_iter()
            .map(|(mut s, _, _)| {
                let r = self.improve(std::slice::from_mut(&mut s), 5, false);
                (s, r)
            })
            .collect::<Vec<_>>();
        rows.sort_by(|a, b| a.1.total_cmp(&b.1));
        let mut out = Vec::new();
        for (s, q) in rows {
            if !self.allowed(&[], el, s.p)
                || out
                    .iter()
                    .any(|(_, v): &(Vec<Site>, f64)| (v - q).abs() < 1e-7)
            {
                continue;
            }
            out.push((vec![s], q));
            if out.len() >= trials {
                break;
            }
        }
        out
    }

    fn dual_space(&self, trials: usize, cycles: usize, seed: u64) -> Vec<(Vec<Site>, f64)> {
        let mut state = seed;
        let mut random = || {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 11) as f64 / ((1u64 << 53) as f64) - 0.5
        };
        let target: Vec<_> = self.obs.iter().map(|r| self.normal(r)).collect();
        let mut out = Vec::new();

        for trial in 0..trials {
            let mut rho: Vec<_> = (0..self.grid.len).map(|_| C::new(random(), 0.)).collect();
            let mut best = f64::INFINITY;
            let mut winner = None;
            let mut phases = vec![C::default(); target.len()];
            let limit = 0.92 + 0.10 * (trial % 5) as f64;
            for cycle in 0..cycles {
                self.grid.fft(&mut rho, true);
                let mut err = 0.;
                let mut mean = 0.;
                let mut norm = 0.;
                for ((x, &t), phase) in self.obs.iter().zip(&target).zip(&mut phases) {
                    let estimate = x
                        .mappings
                        .iter()
                        .map(|&(k, q)| rho[self.grid.idx(k)] * q)
                        .sum::<C>()
                        / (x.mappings.len() * self.grid.len) as f64;
                    let amp = estimate.norm();
                    if amp > 1e-14 {
                        *phase = estimate * (t / amp)
                    }
                    err += amp * amp;
                    mean += amp * t;
                    norm += t * t;
                }
                let residual = 1. - mean / err.sqrt() / norm.sqrt();
                let dense = self.synthesize(&phases, false);
                let sigma = (dense.iter().map(|x| x * x).sum::<f64>() / dense.len() as f64).sqrt();
                if residual < best && cycle >= cycles / 4 && sigma > 0. {
                    best = residual;
                    winner = Some(phases.clone())
                }
                let cutoff = sigma * limit;
                for (v, x) in rho.iter_mut().zip(dense) {
                    v.re = if x < cutoff { -x } else { x };
                    v.im = 0.
                }
            }
            if let Some(f) = winner {
                let dense = self.synthesize(&f, false);
                let mut sites = Vec::new();
                for (p, _) in self.peaks(&dense, (self.inventory.len() + 8) * self.ops.len() * 8) {
                    let el = self.inventory[sites.len()];
                    if self.allowed(&sites, el, p) {
                        sites.push(Site { el, p, u: self.u0 });
                        if sites.len() == self.inventory.len() {
                            break;
                        }
                    }
                }
                if !sites.is_empty() {
                    out.push((sites, best))
                }
            }
        }

        out
    }
    fn add(&self, sites: &mut Vec<Site>, el: usize) -> bool {
        let fc = self.coefficient(sites);
        let (scale, _, _) = self.score(&fc);
        let coef = self
            .obs
            .iter()
            .zip(&fc)
            .map(|(r, f)| {
                let amp = f.norm();
                if amp < 1e-10 {
                    return C::default();
                }
                let reliability = (r.fo * r.fo / (r.fo * r.fo + r.sig)).sqrt();
                f * ((r.fo * reliability / amp - scale) * (self.sharpen * r.s2).min(1.5).exp())
            })
            .collect::<Vec<_>>();
        let map = self.synthesize(&coef, false);
        let mut best = None;
        let mut cost = f64::INFINITY;
        let mut candidates = Vec::new();
        for (p, _) in self.peaks(&map, (sites.len() + 25) * self.ops.len() * 3) {
            if !self.allowed(sites, el, p) || !self.distinct(&candidates, p, 0.45) {
                continue;
            }
            let site = Site { el, p, u: self.u0 };
            candidates.push(site);
            let with: Vec<_> = self
                .obs
                .iter()
                .zip(&fc)
                .map(|(r, f)| f + self.atom(&site, r))
                .collect();
            let loss = self.score(&with).2;
            if loss < cost {
                cost = loss;
                best = Some(site)
            }
            if candidates.len() >= 10 {
                break;
            }
        }
        if let Some(site) = best {
            sites.push(site);
            true
        } else {
            false
        }
    }
    fn assign(&self, sites: &mut [Site]) {
        if sites.len() > 48 || self.elements.len() < 2 {
            return;
        }
        let mut fc = self.coefficient(sites);
        let mut loss = self.score(&fc).2;
        for _ in 0..sites.len().min(10) {
            let mut best = None;
            for (i, s) in sites.iter().enumerate() {
                for (j, t) in sites.iter().enumerate().skip(i + 1) {
                    if s.el == t.el {
                        continue;
                    }
                    let z1 = ELEMENTS[&self.elements[s.el]].z;
                    let z2 = ELEMENTS[&self.elements[t.el]].z;
                    if z1.max(z2) > 2 * z1.min(z2) {
                        continue;
                    }
                    let mut test = Vec::with_capacity(self.obs.len());
                    for (r, f) in self.obs.iter().zip(&fc) {
                        let da = r.amplitudes[t.el] / r.amplitudes[s.el] - 1.;
                        let db = r.amplitudes[s.el] / r.amplitudes[t.el] - 1.;
                        test.push(f + da * self.atom(s, r) + db * self.atom(t, r))
                    }
                    let trial = self.score(&test).2;
                    if trial + 1e-9 < loss {
                        best = Some((i, j, test));
                        loss = trial
                    }
                }
            }
            if let Some((i, j, test)) = best {
                let el = sites[i].el;
                sites[i].el = sites[j].el;
                sites[j].el = el;
                fc = test
            } else {
                break;
            }
        }
    }
    fn complete(&self, mut sites: Vec<Site>) -> Option<(Vec<Site>, f64)> {
        while sites.len() < self.inventory.len() {
            let next = self.inventory[sites.len()];
            if !self.add(&mut sites, next) {
                return None;
            }
            if sites.len() < 8 || sites.len() % 4 == 0 {
                self.improve(&mut sites, 3, false);
            }
        }
        self.improve(&mut sites, 5, false);
        self.assign(&mut sites);
        let score = self.improve(&mut sites, 10, true);
        if sites
            .iter()
            .enumerate()
            .any(|(i, s)| !self.allowed(&sites[..i], s.el, s.p))
        {
            return None;
        }
        Some((sites, score))
    }
}
pub fn solve(exp: &Experiment, obs: &[Obs], a: &Args, r: &mut Report) -> Result<Block> {
    ensure!(
        exp.data.hklf == 4,
        "phase search requires single-domain intensities"
    );
    let work = obs.iter().filter(|o| o.work()).cloned().collect::<Vec<_>>();
    let search = Search::new(exp, &work, a)?;
    let method = match a.phasing.as_str() {
        "auto" if exp.ops.len() > 1 || ELEMENTS[&search.elements[0]].z >= 14 => "patterson",
        "auto" => "dual-space",
        x => x,
    };
    r.info("phasing", method);
    r.put("phase_grid", search.grid.n);
    r.count("phasing_observations", search.obs.len());
    r.count("sites_requested", search.inventory.len());
    r.metric("initial_Uiso_A2", search.u0);
    r.put("phasing_elements", &search.elements);
    let mut seeds = match method {
        "patterson" => search.patterson(a.trials),
        "dual-space" => search.dual_space(a.trials, a.iterations, a.seed),
        _ => anyhow::bail!("select --phasing patterson or dual-space for the Rust phase command"),
    };
    if seeds.is_empty() && a.phasing == "auto" {
        r.info("phasing", "dual-space");
        seeds = search.dual_space(a.trials, a.iterations, a.seed)
    }
    let mut best = f64::INFINITY;
    let mut winner = None;
    let mut trials = Vec::new();
    for (i, (sites, q)) in seeds.into_iter().enumerate() {
        let n = sites.len();
        if let Some((v, score)) = search.complete(sites) {
            trials.push(json!({"trial":i+1,"seed_sites":n,"initial_score":q,"R1_all":score,"status":"model"}));
            if score < best {
                best = score;
                winner = Some((i + 1, v))
            }
        } else {
            trials.push(
                json!({"trial":i+1,"initial_score":q,"status":"incomplete or short contacts"}),
            );
        }
    }
    r.put("phase_trials", trials);
    let (i, sites) = winner.context(
        "no complete model with allowed distances. Try --phasing dual-space or more trials",
    )?;
    r.count("phase_trial_selected", i);
    r.metric("phasing_R1_all", best);
    if best > 0.22 {
        r.add(
            'B',
            "PHASE.WEAK",
            format!("High amplitude residual for initial model: R1 = {best:.4}"),
        )
    }
    r.info("phase_scoring","Minimum R1 on allowed Friedel-merged amplitudes with non-hydrogen IT92 neutral atoms and isotropic ADPs");
    let mut b = Block {
        name: "ariadne_phase".into(),
        ..Block::default()
    };
    for (tag, v) in CELL_TAGS.iter().zip(exp.cell.p) {
        b.set(tag, v)
    }
    b.set("audit_creation_method", format!("Ariadne Do {method}"));
    if let Some(v) = &exp.meta.sum {
        b.set("chemical_formula_sum", v)
    }
    if let Some(v) = exp.meta.z {
        b.set("cell_formula_units_Z", v)
    }
    if let Some(v) = exp.meta.wl {
        b.set("diffrn_radiation_wavelength", v)
    }
    formats::add_ops(&mut b, &exp.ops);
    let mut counts = BTreeMap::new();
    let mut table = Vec::new();
    for x in sites {
        let el = &search.elements[x.el];
        let n = counts.entry(el.clone()).or_insert(0usize);
        *n += 1;
        let label = format!("{el}{n}");
        formats::add_site(&mut b, &label, el, x.p, 1., Some(x.u), None, "", "");
        table.push(json!({"label":label,"element":el,"fractional":x.p.as_slice(),"Uiso_A2":x.u}))
    }
    r.put("phase_sites", table);
    Ok(b)
}
pub fn run(path: &str, a: &Args) -> Result<Report> {
    let mut r = Report::new(path, "", "rust");
    r.info("command", "phase");
    let mut exp = Experiment::load(path, a)?;
    crate::xprep::scale(&mut exp, a, &mut r)?;
    let rows = crate::xprep::exported(&exp, a)?;
    let b = solve(&exp, &rows, a, &mut r)?;
    r.block = b.name.clone();
    r.put("cell", exp.cell.p);
    r.put("experiment", exp.meta.json());
    r.put("content", formats::block_text(&b)?);
    Ok(r)
}
