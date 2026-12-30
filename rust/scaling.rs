//! Global batch adjustment in log-intensity space. Each symmetry class
//! has an unknown common intensity, eliminated by weighted centering.
use crate::{
    lattice::*,
    reflection::Obs,
    xprep::{av, group},
};
use anyhow::{Context, Result, ensure};
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone)]
struct Measure {
    batch: usize,
    log_i: f64,
    precision: f64,
    w: f64,
}
struct Common {
    f: Features,
    obs: Vec<Measure>,
}
fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
type Features = [f64; 7];

/// Project the six Cartesian quadratic terms into the invariant subspace.
/// The coordinates of q are in A^-1. The intensity correction is
/// exp(log_k + 0.5 q^T B q). The isotropic B multiplies the identity.
fn tensors(model: &str, c: &Cell, ops: &[Op]) -> Vec<M> {
    if model == "constant" {
        return Vec::new();
    }
    if model == "isotropic" {
        return vec![M::identity()];
    }
    let mut out = Vec::<M>::new();
    let rotations: Vec<_> = ops
        .iter()
        .map(|op| c.a * op.rot.cast::<f64>() * c.inv)
        .collect();
    for (i, j) in [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)] {
        let mut e = M::zeros();
        e[(i, j)] = 1.;
        e[(j, i)] = 1.;
        let mut f =
            rotations.iter().map(|r| r * e * r.transpose()).sum::<M>() / (rotations.len() as f64);
        for y in &out {
            f -= y * f.dot(y)
        }
        let norm = f.norm();
        if norm > 1e-8 {
            out.push(f / norm)
        }
    }
    out
}
fn features(q: V, basis: &[M]) -> Features {
    let mut f = [0.; 7];
    f[0] = 1.;
    for (i, b) in basis.iter().enumerate() {
        f[i + 1] = 0.5 * q.dot(&(b * q))
    }
    f
}
fn correction(beta: &[f64], batch: usize, f: &Features, width: usize) -> f64 {
    if batch == 0 {
        0.
    } else {
        dot(&beta[(batch - 1) * width..batch * width], f)
    }
}
fn add(row: &mut [f64], batch: usize, f: &Features, w: f64, width: usize) {
    if batch > 0 {
        for (x, v) in row[(batch - 1) * width..batch * width].iter_mut().zip(f) {
            *x += w * v
        }
    }
}
fn equations(data: &[Common], beta: &[f64], width: usize, rhs: bool) -> Vec<f64> {
    let mut out = vec![0.; beta.len()];
    for term in data {
        let val = |o: &Measure| {
            if rhs {
                -o.log_i
            } else {
                correction(beta, o.batch, &term.f, width)
            }
        };
        let w = term.obs.iter().map(|o| o.w).sum::<f64>();
        let center = term.obs.iter().map(|o| o.w * val(o)).sum::<f64>() / w;
        for o in &term.obs {
            add(&mut out, o.batch, &term.f, o.w * (val(o) - center), width)
        }
    }
    out
}
fn solve(data: &[Common], n: usize, width: usize) -> Result<Vec<f64>> {
    let mut x = vec![0.; n];
    let mut diag = x.clone();
    for row in data {
        let w = row.obs.iter().map(|o| o.w).sum::<f64>();
        for v in &row.obs {
            add(
                &mut diag,
                v.batch,
                &row.f.map(|x| x * x),
                v.w * (1. - v.w / w),
                width,
            )
        }
    }
    ensure!(
        diag.iter().all(|x| *x > 1e-10),
        "batch scale is not estimable over this resolution range"
    );
    let mut r = equations(data, &x, width, true);
    let initial = dot(&r, &r);
    if initial < 1e-23 {
        return Ok(x);
    }
    let pre = |r: &[f64]| r.iter().zip(&diag).map(|(v, d)| v / d).collect::<Vec<_>>();
    let mut search = pre(&r);
    let mut res = dot(&r, &search);
    for _ in 0..(3 * n + 10).min(1500) {
        let applied = equations(data, &search, width, false);
        let den = dot(&search, &applied);
        ensure!(den > 0., "singular batch scaling system");
        let alpha = res / den;
        for i in 0..n {
            x[i] += alpha * search[i];
            r[i] -= alpha * applied[i]
        }
        if dot(&r, &r) < 1e-18 * initial + 1e-23 {
            return Ok(x);
        }
        let z = pre(&r);
        let next = dot(&r, &z);
        for i in 0..n {
            search[i] = z[i] + next / res * search[i]
        }
        res = next;
    }
    anyhow::bail!(
        "ill-conditioned scale adjustment. Increase the number of common measurements per batch"
    )
}
pub fn adjust(
    rows: &mut [Obs],
    labels: &[i32],
    ops: &[Op],
    c: &Cell,
    friedel: bool,
    model: &str,
    anchor: Option<i32>,
) -> Result<Vec<Value>> {
    let basis = tensors(model, c, ops);
    let width = 1 + basis.len();
    ensure!(labels.len() == rows.len(), "missing batch labels");
    ensure!(
        rows.iter().all(|v| v.sig > 0. && v.sig.is_finite()),
        "scaling requires positive uncertainties"
    );
    let mut batches = BTreeMap::new();
    for (&i, o) in labels.iter().zip(rows.iter()) {
        *batches.entry(i).or_insert(0usize) += usize::from(o.work())
    }
    let reference = anchor.unwrap_or(
        *batches
            .iter()
            .max_by_key(|x| x.1)
            .context("no observations")?
            .0,
    );
    let mut names = vec![reference];
    names.extend(batches.keys().copied().filter(|k| *k != reference));
    if names.len() == 1 {
        return Ok(vec![
            json!({"batch":reference,"I_scale":1.,"reference":true,"n":rows.len()}),
        ]);
    }
    let ids: BTreeMap<_, _> = names.iter().enumerate().map(|(k, &v)| (v, k)).collect();
    let mut data = Vec::new();
    let mut count = vec![0usize; names.len()];
    let mut links = vec![BTreeSet::new(); names.len()];
    let mut ranges = vec![(f64::INFINITY, 0_f64); names.len()];
    for (h, indices) in group(rows, ops, friedel) {
        if indices.len() < 2 || extinct(ops, h) {
            continue;
        }
        let mut subsets = BTreeMap::new();
        for i in indices {
            if rows[i].work() {
                subsets
                    .entry(ids[&labels[i]])
                    .or_insert_with(Vec::new)
                    .push(i)
            }
        }
        if subsets.len() < 2 {
            continue;
        }
        let mut obs = Vec::new();
        for (batch, indices) in subsets {
            let (x, s, _) = av(rows, &indices);
            if x <= 2. * s {
                continue;
            }
            let precision = 1. / ((s / x).powi(2) + 0.015_f64.powi(2));
            obs.push(Measure {
                batch,
                log_i: x.ln(),
                precision,
                w: precision,
            })
        }
        if obs.len() < 2 {
            continue;
        }
        let t = 0.25 * c.q(h).norm_squared();
        for o in &obs {
            count[o.batch] += 1;
            ranges[o.batch].0 = ranges[o.batch].0.min(t);
            ranges[o.batch].1 = ranges[o.batch].1.max(t);
            links[o.batch].insert(obs[0].batch);
            links[obs[0].batch].insert(o.batch);
        }
        data.push(Common {
            obs,
            f: features(c.q(h), &basis),
        })
    }
    let mut connected = BTreeSet::from([0]);
    let mut queue = vec![0];
    while let Some(i) = queue.pop() {
        for &j in &links[i] {
            if connected.insert(j) {
                queue.push(j)
            }
        }
    }
    let disconnected = names
        .iter()
        .enumerate()
        .filter(|(i, _)| !connected.contains(i))
        .map(|(_, v)| *v)
        .collect::<Vec<_>>();
    ensure!(
        disconnected.is_empty(),
        "no scale connection to batch {reference} for {disconnected:?}"
    );
    for (i, &n) in count.iter().enumerate() {
        ensure!(
            n >= width * 3,
            "batch {} requires at least {} common reflections above 2 sigma, found {n}",
            names[i],
            width * 3
        );
        if width > 1 {
            ensure!(
                ranges[i].1 - ranges[i].0 > 1e-7,
                "batch {} has no resolution spread for a B-factor model",
                names[i]
            )
        }
    }
    let mut center = [0.; 7];
    let mut spread = [1.; 7];
    for j in 1..width {
        let n = data.len() as f64;
        center[j] = data.iter().map(|x| x.f[j]).sum::<f64>() / n;
        spread[j] = (data
            .iter()
            .map(|x| (x.f[j] - center[j]).powi(2))
            .sum::<f64>()
            / n)
            .sqrt();
        ensure!(
            spread[j] > 1e-10,
            "degenerate scale term {j}, common observations lack directional or resolution spread"
        );
    }
    let normalize = |f: Features| std::array::from_fn(|i| (f[i] - center[i]) / spread[i]);
    for x in &mut data {
        x.f = normalize(x.f)
    }
    if width > 2 {
        // Detect directional null spaces before using CG. A zero RHS can
        // otherwise appear to solve a singular system for identical inputs.
        let mut gram = vec![nalgebra::SMatrix::<f64, 7, 7>::zeros(); names.len()];
        for x in &data {
            let v = nalgebra::SVector::<f64, 7>::from(x.f);
            let g = v * v.transpose();
            for term in &x.obs {
                gram[term.batch] += g
            }
        }
        for (idx, g) in gram.iter().enumerate() {
            let m = g.view((0, 0), (width, width)).into_owned();
            let vals = m.symmetric_eigen().eigenvalues;
            ensure!(
                vals.min() > vals.max() * 1e-10,
                "batch {} anisotropic terms are not identifiable",
                names[idx]
            );
        }
    }
    let mut beta = vec![0.; width * (names.len() - 1)];
    let mut down = vec![0usize; names.len()];
    let mut rounds = 0;
    for round in 0..15 {
        let next = solve(&data, beta.len(), width)?;
        let diff = beta
            .iter()
            .zip(&next)
            .map(|(x, y)| (x - y).abs())
            .fold(0., f64::max);
        beta = next;
        rounds = round + 1;
        down.fill(0);
        for row in &mut data {
            let val = |v: &Measure| v.log_i + correction(&beta, v.batch, &row.f, width);
            let w = row.obs.iter().map(|v| v.w).sum::<f64>();
            let mu = row.obs.iter().map(|v| v.w * val(v)).sum::<f64>() / w;
            for v in &mut row.obs {
                let st = (val(v) - mu).abs() * v.precision.sqrt() / (1. - v.w / w).max(1e-4).sqrt();
                let robust = if st > 1.5 {
                    down[v.batch] += 1;
                    1.5 / st
                } else {
                    1.
                };
                v.w = v.precision * robust
            }
        }
        if diff < 1e-9 && round >= 1 {
            break;
        }
    }
    let mut residual = vec![[0.; 3]; names.len()];
    for row in &data {
        let val = |o: &Measure| (o.log_i + correction(&beta, o.batch, &row.f, width)).exp();
        let mean = row.obs.iter().map(val).sum::<f64>() / row.obs.len() as f64;
        let start = row.obs.iter().map(|o| o.log_i.exp()).sum::<f64>() / row.obs.len() as f64;
        for v in &row.obs {
            let x = &mut residual[v.batch];
            x[0] += (val(v) - mean).abs() / mean;
            x[1] += (v.log_i.exp() - start).abs() / start;
            x[2] += 1.;
        }
    }
    for (row, &id) in rows.iter_mut().zip(labels) {
        let f = normalize(features(c.q(row.h), &basis));
        let log_k = correction(&beta, ids[&id], &f, width);
        ensure!(
            log_k.abs() < 40.,
            "unstable scale extrapolation in batch {id}"
        );
        let k = log_k.exp();
        row.i *= k;
        row.sig *= k;
        row.fc2 = None;
        row.phase = None;
    }
    Ok(names.iter().enumerate().map(|(id,name)|{
        let log_k=correction(&beta,id,&normalize(features(V::zeros(),&basis)),width);
        let mut tensor=M::zeros();
        if id>0{
            for (i,b)in basis.iter().enumerate(){tensor+=b*(beta[(id-1)*width+i+1]/spread[i+1])}
        }
        let db=tensor.trace()/3.;
        let v=residual[id];
        let mut fit=json!({"batch":name,"I_scale":log_k.exp(),"delta_B_A2":db,"reference":id==0,"n":batches[name],"common_gt2sigma":count[id],
            "s2_range_A-2":ranges[id],"downweighted":down[id],"cycles":rounds,"mean_relative_before":v[1]/v[2],"mean_relative_after":v[0]/v[2],
            "estimator":"Huber simultaneous log-intensity adjustment","correction":"I and sigma multiplied by I_scale * exp(2 * delta_B * (sin(theta)/lambda)^2)"});
        if model=="anisotropic"{
            fit["tensor_terms"]=json!(width-1);
            fit["delta_B_cart_A2"]=json!(crate::lattice::rows(tensor));
            fit["correction"]=json!("I and sigma multiplied by I_scale * exp(q^T delta_B_cart q / 2), q = A^-T h in 1/A. delta_B = trace(delta_B_cart)/3");
        }
        fit
    }).collect())
}

/// Compare each observation with the weighted center of all its other
/// equivalents. Keep pairs intact and record every exclusion explicitly.
pub fn clip(rows: &mut Vec<Obs>, ops: &[Op], friedel: bool, cut: f64) -> Result<Vec<Value>> {
    ensure!(
        rows.iter().all(|v| v.sig > 0. && v.sig.is_finite()),
        "outlier screening needs positive sigma(I)"
    );
    let mut rejected = vec![false; rows.len()];
    let mut log = Vec::new();
    for (h, mut ids) in group(rows, ops, friedel) {
        ids.retain(|&i| rows[i].work());
        let maximum = ids.len() / 3;
        for _ in 0..maximum {
            if ids.len() < 3 {
                break;
            }
            let mut values = ids.iter().map(|&j| rows[j].i).collect::<Vec<_>>();
            values.sort_by(f64::total_cmp);
            let median = (values[(values.len() - 1) / 2] + values[values.len() / 2]) * 0.5;
            let pos = ids
                .iter()
                .enumerate()
                .max_by(|(_, a), (_, b)| {
                    let d = |i: usize| ((rows[i].i - median) / rows[i].sig).abs();
                    d(**a).total_cmp(&d(**b))
                })
                .unwrap()
                .0;
            let i = ids.remove(pos);
            let v = &rows[i];
            let (mu, sig, _) = av(rows, &ids);
            let z = (v.i - mu) / v.sig.hypot(sig);
            if z.abs() <= cut {
                break;
            }
            rejected[i] = true;
            log.push(json!({"representative":h,"index":i+1,"hkl":v.h,"row":v.row,"batch":v.batch,
                "I":v.i,"sigma":v.sig,"z_leave_one_out":z,"other_mean":mu,"other_sigma":sig,"others":ids.len()}))
        }
    }
    let mut index = 0;
    rows.retain(|_| {
        let keep = !rejected[index];
        index += 1;
        keep
    });
    Ok(log)
}

/// Estimate one common uncertainty multiplier from internally studentized
/// residuals of repeated observations. The fitted-intensity weight is the
/// leverage. The median absolute normal deviate protects against outliers.
pub fn calibrate_sigma(rows: &mut [Obs], ops: &[Op], friedel: bool) -> Result<Value> {
    ensure!(
        rows.iter().all(|v| v.sig > 0. && v.sig.is_finite()),
        "normalization requires positive sigmas"
    );
    let mut values = Vec::new();
    let mut dof = 0;
    let mut groups = 0;
    for (h, mut ids) in group(rows, ops, friedel) {
        if extinct(ops, h) {
            continue;
        }
        ids.retain(|&i| rows[i].work());
        if ids.len() < 2 {
            continue;
        }
        let mu = av(rows, &ids).0;
        let den = ids.iter().map(|&i| rows[i].sig.powi(-2)).sum::<f64>();
        for &i in &ids {
            let z = &rows[i];
            let lev = z.sig.powi(-2) / den;
            if lev < 1. - 1e-10 {
                values.push((z.i - mu).abs() / z.sig / (1. - lev).sqrt())
            }
        }
        groups += 1;
        dof += ids.len() - 1;
    }
    ensure!(
        dof >= 10 && groups >= 3 && !values.is_empty(),
        "sigma normalization requires at least 10 independent contrasts and 3 repeated families"
    );
    values.sort_by(f64::total_cmp);
    let median = (values[(values.len() - 1) / 2] + values[values.len() / 2]) * 0.5;
    let factor = median / 0.6744897501960817;
    ensure!(
        factor.is_finite() && factor > 1e-8,
        "uncertainties are not estimable from exact repeats"
    );
    for row in rows {
        row.remember();
        row.sig *= factor;
    }
    Ok(
        json!({"method":"median |studentized residual| / normal MAD on work repeats","work_groups":groups,
        "independent_contrasts":dof,"studentized_residuals":values.len(),"median_before":median,"multiplier":factor}),
    )
}
