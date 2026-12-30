//! French & Wilson (1978) posterior for signed intensity observations.
//! Use F/sqrt(sigma) as integration variable. This cancels the centric
//! J^(-1/2) singularity at the origin and keeps E[F] distinct from sqrt(E[J]).
use crate::{
    lattice::*,
    options::Args,
    reflection::Obs,
    report::Report,
    xprep::{self, Experiment},
};
use anyhow::{Result, ensure};
use serde_json::{Value, json};
use std::{collections::BTreeMap, fmt::Write, sync::LazyLock};
static QUAD: LazyLock<Vec<(f64, f64)>> = LazyLock::new(|| crate::absorption::nodes(72));

pub fn posterior(i: f64, sig: f64, mean: f64, centric: bool) -> Result<[f64; 4]> {
    ensure!(
        sig > 0. && mean > 0. && i.is_finite() && sig.is_finite() && mean.is_finite(),
        "invalid I, sigma or Wilson mean"
    );
    let a = if centric { 0.5 } else { 1. };
    let m = i / sig - a * sig / mean;
    ensure!(m.is_finite(), "intensity outside numerical range");
    let scale = sig.sqrt();
    if m > 1e7 {
        let f = scale * m.sqrt();
        return Ok([f, 0.5 * scale / m.sqrt(), sig * m, sig]);
    }
    let lo = (m - 12.).max(0.).sqrt();
    let hi = if m < 0. {
        (144. / (m.hypot(12.) - m)).sqrt()
    } else {
        (m + 12.).sqrt()
    };
    let origin = m.max(0.).sqrt();
    let mut sums = [0.; 5];
    for &(x, w) in QUAD.iter() {
        let t = lo + (hi - lo) * x;
        let v = t * t;
        let log = if m < 0. {
            v * (m - 0.5 * v)
        } else {
            -0.5 * (v - m).powi(2)
        };
        let z = w * log.exp() * if centric { 1. } else { t };
        let df = t - origin;
        let dj = v - m.max(0.);
        for (sum, y) in sums.iter_mut().zip([1., df, df * df, dj, dj * dj]) {
            *sum += z * y
        }
    }
    let [norm, f, f2, j, j2] = sums;
    let f = f / norm;
    let j = j / norm;
    let out = [
        scale * (origin + f),
        scale * (f2 / norm - f * f).max(0.).sqrt(),
        sig * (m.max(0.) + j),
        sig * (j2 / norm - j * j).max(0.).sqrt(),
    ];
    ensure!(
        out.iter().all(|x| x.is_finite() && *x > 0.),
        "Wilson posterior lost precision"
    );
    Ok(out)
}

pub fn centric(ops: &[Op], h: H) -> bool {
    ops.iter().any(|op| op.hkl(h) == h.map(|k| -k))
}
fn epsilon(ops: &[Op], h: H) -> f64 {
    let n = ops.iter().filter(|o| o.hkl(h) == h).count();
    let center = ops.iter().filter(|o| o.rot == IM::identity()).count();
    n as f64 / center.max(1) as f64
}

/// Equal-population bins with interpolation between resolution centres.
/// Estimate the signed mean on work reflections only. Weak outer bins with
/// nonpositive means borrow their immediate neighbours' intensities.
pub struct Prior {
    knots: Vec<(f64, f64, usize)>,
}
impl Prior {
    pub fn fit(
        obs: &[Obs],
        ops: &[Op],
        c: &Cell,
        shells: usize,
        constant: Option<f64>,
    ) -> Result<Self> {
        if let Some(x) = constant {
            return Ok(Self {
                knots: vec![(0., x, 0)],
            });
        }
        let mut rows = obs
            .iter()
            .filter(|x| x.work() && !extinct(ops, x.h))
            .map(|x| (c.q(x.h).norm_squared(), x.i / epsilon(ops, x.h)))
            .collect::<Vec<_>>();
        ensure!(
            !rows.is_empty(),
            "no allowed working reflections to estimate a Wilson prior"
        );
        rows.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        let count = shells.min((rows.len() / 40).max(1));
        let mut knots = Vec::new();
        for s in 0..count {
            let (lo, hi) = (rows.len() * s / count, rows.len() * (s + 1) / count);
            let n = (hi - lo) as f64;
            let t = rows[lo..hi].iter().map(|z| z.0).sum::<f64>() / n;
            let mut k = 0;
            let (mean, points) = loop {
                let (left, right) = (lo.saturating_sub(k), (hi + k).min(rows.len()));
                let sum = rows[left..right].iter().map(|z| z.1).sum::<f64>();
                if sum > 0. {
                    break (sum / (right - left) as f64, right - left);
                }
                ensure!(
                    left > 0 || right < rows.len(),
                    "no positive signed mean intensity. Supply a measured --wilson-mean"
                );
                k += hi - lo;
            };
            knots.push((t, mean, points));
        }
        Ok(Self { knots })
    }
    fn value(&self, t: f64) -> f64 {
        let k = self.knots.partition_point(|p| p.0 < t);
        if k == 0 {
            return self.knots[0].1;
        }
        let (p, x, _) = self.knots[k - 1];
        if k == self.knots.len() {
            return x;
        }
        let (q, y, _) = self.knots[k];
        (x.ln() + (y / x).ln() * (t - p) / (q - p).max(1e-15)).exp()
    }
    pub fn mean(&self, exp: &Experiment, h: H) -> f64 {
        self.value(exp.cell.q(h).norm_squared()) * epsilon(&exp.ops, h)
    }
}

pub struct Table {
    pub f: Vec<Obs>,
    pub csv: String,
}
pub fn convert(exp: &Experiment, merged: &[Obs], a: &Args, r: &mut Report) -> Result<Table> {
    let prior = Prior::fit(merged, &exp.ops, &exp.cell, a.shells, a.wilson_mean)?;
    let mut csv = String::from("h,k,l,I,sigma_I,F,sigma_F,J,sigma_J,centric,prior_mean,role\n");
    let mut table = Vec::new();
    let mut f = Vec::with_capacity(merged.len());
    let mut neg = 0;
    for o in merged {
        if extinct(&exp.ops, o.h) {
            continue;
        }
        let cen = centric(&exp.ops, o.h);
        let mean = prior.mean(exp, o.h);
        let [amp, std, j, sdj] = posterior(o.i, o.sig, mean, cen)?;
        neg += usize::from(o.i < 0.);
        let [h, k, l] = o.h;
        writeln!(
            csv,
            "{h},{k},{l},{},{},{amp},{std},{j},{sdj},{cen},{mean},{}",
            o.i,
            o.sig,
            o.role()
        )?;
        table.push(json!({"h":h,"k":k,"l":l,"I":o.i,"sigma_I":o.sig,"F":amp,"sigma_F":std,"J":j,"sigma_J":sdj,
            "centric":cen,"prior_mean":mean,"role":o.role()}));
        let mut q = o.clone();
        q.i = amp;
        q.sig = std;
        f.push(q)
    }
    ensure!(
        !f.is_empty(),
        "no allowed reflections for amplitude estimation"
    );
    r.info("amplitude_method","French-Wilson E[F] and E[J], with posterior standard deviations for F and J=F². Allowed reflections only.");
    r.info(
        "wilson_prior",
        if a.wilson_mean.is_some() {
            "specified mean times epsilon"
        } else {
            "log interpolation of signed work-shell means, corrected for epsilon"
        },
    );
    r.count("negative_merged_used", neg);
    r.count("amplitudes", f.len());
    r.put(
        "wilson_prior_knots",
        prior
            .knots
            .iter()
            .map(|&(q, v, n)| json!({"inv_d2":q,"mean_I_over_epsilon":v,"work_samples":n}))
            .collect::<Vec<_>>(),
    );
    r.put("amplitudes", table);
    Ok(Table { f, csv })
}

#[derive(Default)]
struct Anomalous {
    paired: usize,
    singles: usize,
    expected: usize,
    valid: usize,
    d: f64,
    sum: f64,
    z: f64,
    z2: f64,
    gt3: usize,
    halves: Vec<(f64, f64)>,
    cent_count: usize,
}
impl Anomalous {
    fn record(&mut self, x: f64, sx: f64, y: f64, sy: f64, half: Option<(f64, f64)>) {
        self.paired += 1;
        self.d += (x - y).abs();
        self.sum += 0.5 * (x.abs() + y.abs());
        if sx > 0. && sy > 0. {
            let z = (x - y).abs() / sx.hypot(sy);
            self.valid += 1;
            self.z += z;
            self.z2 += z * z;
            self.gt3 += usize::from(z > 3.);
        }
        if let Some(v) = half {
            self.halves.push(v)
        }
    }
    fn json(&self) -> Value {
        let ratio = |a: f64, b: f64| if b > 0. { Some(a / b) } else { None };
        let cc = xprep::correlation(&self.halves);
        json!({"expected_pairs":self.expected,"paired":self.paired,"singles":self.singles,
           "centric":self.cent_count,"paired_completeness":ratio(self.paired as f64,self.expected as f64),
           "R_anom":ratio(self.d,self.sum),"with_sigma":self.valid,"abs_difference_gt3sigma":self.gt3,
           "mean_abs_D_over_sigma_D":ratio(self.z,self.valid as f64),"rms_D_over_sigma_D":ratio(self.z2,self.valid as f64).map(f64::sqrt),
           "CC_anom_half":cc,"independent_quartets":self.halves.len()})
    }
}
fn half(rows: &[Obs], ids: &[usize]) -> Option<[f64; 2]> {
    if ids.len() < 2 {
        return None;
    }
    let mut subset: [Vec<usize>; 2] = Default::default();
    // A reproducible split by row, independent of the intensity and sigma.
    let mut ids = ids.to_vec();
    ids.sort_by_key(|&i| {
        let k = (rows[i].row as u64).wrapping_mul(0x9e3779b97f4a7c15);
        (k ^ (k >> 29)).wrapping_mul(0xbf58476d1ce4e5b9)
    });
    for (j, key) in ids.into_iter().enumerate() {
        subset[j % 2].push(key)
    }
    Some(subset.map(|s| xprep::av(rows, &s).0))
}
pub fn anomalous(
    exp: &Experiment,
    edges: &xprep::diagnostics::Shells,
    dmin: f64,
    dmax: f64,
    r: &mut Report,
) -> Result<()> {
    if exp.ops.iter().any(|op| op.rot == -IM::identity()) {
        return Ok(());
    }
    let (c, ops, rows) = (&exp.cell, &exp.ops, &exp.data.rows);
    let shell = |h| edges.index(c.d(h));
    let mut overall = Anomalous::default();
    let mut bins = (0..edges.len())
        .map(|_| Anomalous::default())
        .collect::<Vec<_>>();
    for h in crate::diffraction::enumerate(c, ops, dmin * (1. - 1e-8), true)? {
        if c.d(h) > dmax + 1e-7 || centric(ops, h) {
            continue;
        }
        overall.expected += 1;
        bins[shell(h)].expected += 1
    }
    let mut sets = BTreeMap::<H, Vec<usize>>::new();
    for (i, o) in rows.iter().enumerate() {
        if o.work() {
            sets.entry(canonical(ops, o.h, false)).or_default().push(i)
        }
    }
    for (&h, x) in &sets {
        if extinct(ops, h) {
            continue;
        }
        let mate = canonical(ops, h.map(|k| -k), false);
        let b = &mut bins[shell(h)];
        if mate == h {
            overall.cent_count += 1;
            b.cent_count += 1;
            continue;
        }
        let Some(y) = sets.get(&mate) else {
            overall.singles += 1;
            b.singles += 1;
            continue;
        };
        if mate < h {
            continue;
        }
        let measure = |ids: &[usize]| {
            let (v, e, _) = xprep::av(rows, ids);
            (
                v,
                if ids.iter().all(|&i| rows[i].sig > 0.) {
                    e
                } else {
                    0.
                },
            )
        };
        let (p, sp) = measure(x);
        let (q, sq) = measure(y);
        let split = half(rows, x)
            .zip(half(rows, y))
            .map(|(u, v)| (u[0] - v[0], u[1] - v[1]));
        b.record(p, sp, q, sq, split);
        overall.record(p, sp, q, sq, split);
    }
    let all = overall.json();
    r.count("friedel_pairs", overall.paired);
    for name in ["mean_abs_D_over_sigma_D", "R_anom", "CC_anom_half"] {
        if let Some(x) = all[name].as_f64() {
            r.metric(name, x)
        }
    }
    r.info("anomalous_sampling","Work pairs, I(+) minus I(-), separate even when merging Friedel mates for export. CC_anom_half splits each sign independently by measurement row. Gaussian noise mean absolute z = 0.797885.");
    r.put("anomalous", all);
    r.put(
        "anomalous_shells",
        bins.iter()
            .enumerate()
            .map(|(i, v)| {
                let mut row = v.json();
                edges.label(&mut row, i);
                row
            })
            .collect::<Vec<_>>(),
    );
    Ok(())
}
