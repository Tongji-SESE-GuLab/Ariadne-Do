//! Independent count likelihoods with a nonnegative, jointly fitted
//! background. A contrast is profiled under a single linear equality.
use super::*;
use nalgebra::{DMatrix as Mat, DVector as V};
use std::f64::consts::{PI, TAU};

#[derive(Clone, Copy)]
enum Law {
    Poisson,
    Readout { gain: f64, var: f64 },
}
#[derive(Clone, Copy)]
struct Score {
    loss: f64,
    first: f64,
    second: f64,
    terms: usize,
}
fn log_factorial(n: usize) -> f64 {
    if n < 32 {
        return (2..=n).map(|i| (i as f64).ln()).sum();
    }
    let x = n as f64;
    let inv = 1. / x;
    (x + 0.5) * x.ln() - x
        + 0.5 * TAU.ln()
        + inv * (1. / 12. + inv * inv * (-1. / 360. + inv * inv * (1. / 1260. - inv * inv / 1680.)))
}
fn poisson(y: f64, mu: f64) -> Option<Score> {
    if y == 0. {
        return Some(Score {
            loss: mu,
            first: 1.,
            second: 0.,
            terms: 1,
        });
    }
    if mu <= 0. {
        return None;
    }
    let u = (mu - y) / y;
    let loss = if u.abs() < 1e-4 {
        y * u * u * (0.5 + u * (-1. / 3. + u * (0.25 - u / 5.)))
    } else if u.abs() < 0.5 {
        y * (u - u.ln_1p())
    } else {
        mu - y + y * (y.ln() - mu.ln())
    };
    Some(Score {
        loss,
        first: (mu - y) / mu,
        second: y / mu / mu,
        terms: 1,
    })
}
// The ratio between adjacent joint photon/readout masses decreases in k.
// Locate its crossing, then add both tails in units of the maximum mass.
// A geometric bound is applied also to the first two centred moments.
fn readout(y: f64, mu: f64, gain: f64, var: f64) -> Option<Score> {
    let c = 0.5 * (TAU * var).ln();
    if mu == 0. {
        let a = (gain * (y - 0.5 * gain) / var).min(340.).exp();
        return Some(Score {
            loss: c + 0.5 * y * y / var,
            first: 1. - a,
            second: a * a * (-(-gain * gain / var).exp_m1()),
            terms: 1,
        });
    }
    let log = mu.ln();
    let ratio = |k: usize| log - ((k + 1) as f64).ln() + gain * (y - gain * (k as f64 + 0.5)) / var;
    let mut lo = 0usize;
    let mut hi = 1usize;
    while ratio(hi) > 0. {
        if hi > (1usize << 40) {
            return None;
        }
        hi *= 2
    }
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        if ratio(mid) > 0. {
            lo = mid + 1
        } else {
            hi = mid
        }
    }
    let mode = lo;
    let (mut mass, mut one, mut two, mut terms) = (1., 0., 0., 1usize);
    for sign in [-1., 1.] {
        let mut item = 1.;
        for d in 1..=100_000 {
            if sign < 0. && d > mode {
                break;
            }
            let delta = if sign < 0. {
                -ratio(mode - d)
            } else {
                ratio(mode + d - 1)
            };
            let q = delta.min(0.).exp();
            item *= q;
            terms += 1;
            let r = d as f64;
            mass += item;
            one += sign * r * item;
            two += r * r * item;
            if q < 1. {
                let t = 1. / (1. - q);
                if item * q * t * ((r + t).powi(2) + q * t * t) < 2e-15 * mass {
                    break;
                }
            }
            if d == 100_000 {
                return None;
            }
        }
    }
    let mean_shift = one / mass;
    let mean = mode as f64 + mean_shift;
    let dispersion = two / mass - mean_shift * mean_shift;
    let loss = mu - mode as f64 * log
        + log_factorial(mode)
        + 0.5 * (y - gain * mode as f64).powi(2) / var
        + c
        - mass.ln();
    Some(Score {
        loss,
        first: 1. - mean / mu,
        second: ((mean - dispersion) / mu / mu).max(0.),
        terms,
    })
}
struct Eval {
    f: f64,
    grad: V<f64>,
    h: Mat<f64>,
    terms: usize,
}
struct Solution {
    x: V<f64>,
    eval: Eval,
    kkt: f64,
    success: bool,
    steps: usize,
    calls: usize,
}
struct Design {
    law: Law,
    a: Mat<f64>,
    y: V<f64>,
    offset: V<f64>,
    norm: V<f64>,
    start: V<f64>,
}
impl Design {
    fn new(r: &Region, g: &Geometry) -> Result<Self> {
        let law = if r.noise["kind"] == "poisson" {
            Law::Poisson
        } else {
            Law::Readout {
                gain: r.noise["gain"].as_f64().unwrap(),
                var: r.noise["readout_variance"].as_f64().unwrap(),
            }
        };
        let n = g.rows.len();
        let p = g.k + g.nb;
        let mut a = Mat::from_fn(p, n, |j, i| {
            if j < g.k {
                r.signal(g.rows[i], j)
            } else {
                r.background(g.rows[i], j - g.k)
            }
        });
        let norm = V::from_fn(p, |j, _| {
            let s = a.row(j).sum();
            if s > 0. { s } else { 1. }
        });
        ensure!(
            norm.iter().all(|v| v.is_finite()),
            "unnormalizable counts design"
        );
        for mut c in a.column_iter_mut() {
            c.component_div_assign(&norm)
        }
        let y = V::from_fn(n, |i, _| r.y(g.rows[i]));
        let offset = V::from_fn(n, |i, _| r.offset(g.rows[i]));
        if matches!(law, Law::Poisson) {
            for i in 0..n {
                ensure!(
                    y[i] == 0. || a.column(i).sum() > 0. || offset[i] > 0.,
                    "positive count at pixel {} has zero support",
                    g.rows[i] + 1
                )
            }
        }
        let gain = match law {
            Law::Readout { gain, .. } => gain,
            _ => 1.,
        };
        let x0 = (y.sum() / gain - offset.sum()).max(1.) / p as f64;
        let start = V::from_fn(p, |i, _| if a.row(i).max() > 0. { x0 } else { 0. });
        Ok(Self {
            law,
            a,
            y,
            offset,
            norm,
            start,
        })
    }
    fn evaluate(&self, x: &V<f64>, derivatives: bool) -> Option<Eval> {
        let p = x.len();
        let dim = if derivatives { p } else { 0 };
        let mut e = Eval {
            f: 0.,
            grad: V::zeros(dim),
            h: Mat::zeros(dim, dim),
            terms: 0,
        };
        for i in 0..self.y.len() {
            let a = self.a.column(i);
            let mu = a.dot(x) + self.offset[i];
            if mu < 0. || !mu.is_finite() {
                return None;
            }
            let s = match self.law {
                Law::Poisson => poisson(self.y[i], mu)?,
                Law::Readout { gain, var } => readout(self.y[i], mu, gain, var)?,
            };
            e.f += s.loss;
            e.terms += s.terms;
            if derivatives {
                e.grad.axpy(s.first, &a, 1.);
                for j in 0..p {
                    if a[j] != 0. {
                        e.h.column_mut(j).rows_mut(j, p - j).axpy(
                            s.second * a[j],
                            &a.rows(j, p - j),
                            1.,
                        );
                    }
                }
            }
        }
        if !e.f.is_finite() || e.grad.iter().chain(e.h.iter()).any(|x| !x.is_finite()) {
            return None;
        }
        for i in 0..dim {
            for j in 0..i {
                e.h[(j, i)] = e.h[(i, j)]
            }
        }
        Some(e)
    }
    // The optional equality is normalized to scaled count units.
    fn optimize(&self, start: &V<f64>, eq: Option<(&V<f64>, f64)>) -> Option<Solution> {
        let p = start.len();
        let mut x = start.clone();
        let mut fixed = vec![false; p];
        if let Some((c, t)) = eq {
            let previous = x.dot(c);
            let scale = c.norm_squared();
            for j in 0..p {
                if c[j] > 0. {
                    if t == 0. {
                        fixed[j] = true;
                        x[j] = 0.
                    } else {
                        x[j] = if previous > 0. {
                            x[j] * t / previous
                        } else {
                            t * c[j] / scale
                        }
                    }
                }
            }
        }
        let eq = eq.filter(|(_, t)| *t > 0.);
        let mut calls = 0;
        for it in 0..=160 {
            let ev = self.evaluate(&x, true)?;
            calls += 1;
            let multiplier = eq.map_or(0., |(c, _)| {
                let mut up = 0.;
                let mut down = 0.;
                for j in 0..p {
                    if x[j] > 0. {
                        up += ev.grad[j] * c[j];
                        down += c[j] * c[j]
                    }
                }
                if down > 0. { -up / down } else { 0. }
            });
            let lag = V::from_fn(p, |j, _| {
                ev.grad[j] + eq.map_or(0., |(c, _)| multiplier * c[j])
            });
            let kkt = (0..p)
                .filter(|&j| !fixed[j])
                .map(|j| {
                    if x[j] == 0. {
                        (-lag[j]).max(0.)
                    } else {
                        lag[j].abs()
                    }
                })
                .fold(0., f64::max);
            if kkt < 1e-9 || it == 160 {
                return Some(Solution {
                    x,
                    eval: ev,
                    kkt,
                    success: kkt < 2e-7,
                    steps: it,
                    calls,
                });
            }
            let mut accepted = None;
            for attempt in 0..7 {
                let mut free = (0..p)
                    .filter(|&j| !fixed[j] && (x[j] > 0. || lag[j] < 0.))
                    .collect::<Vec<_>>();
                let mut direction = V::zeros(p);
                while !free.is_empty() {
                    let m = free.len();
                    let ridge = (1e-11 * 100_f64.powi(attempt)) / (1. + x.max());
                    let h = Mat::from_fn(m, m, |i, j| {
                        ev.h[(free[i], free[j])] + if i == j { ridge } else { 0. }
                    });
                    let Some(factor) = h.cholesky() else { break };
                    let g = V::from_fn(m, |i, _| -ev.grad[free[i]]);
                    let mut step = factor.solve(&g);
                    if let Some((c, _)) = eq {
                        let u = V::from_fn(m, |i, _| c[free[i]]);
                        let normal = factor.solve(&u);
                        let den = normal.dot(&u);
                        if den > 0. {
                            step.axpy(-step.dot(&u) / den, &normal, 1.)
                        }
                    }
                    let remove = (0..m)
                        .filter(|&i| x[free[i]] == 0. && step[i] < 0.)
                        .min_by(|&i, &j| step[i].total_cmp(&step[j]));
                    if let Some(i) = remove {
                        free.swap_remove(i);
                        continue;
                    }
                    for (j, &t) in free.iter().enumerate() {
                        direction[t] = step[j]
                    }
                    break;
                }
                let slope = direction.dot(&ev.grad);
                if slope >= 0. || !slope.is_finite() {
                    continue;
                }
                let mut alpha = 1_f64;
                let mut hit = None;
                for j in 0..p {
                    if direction[j] < 0. && x[j] <= -alpha * direction[j] {
                        alpha = -x[j] / direction[j];
                        hit = Some(j)
                    }
                }
                for backtrack in 0..50 {
                    let mut trial = (&x + &direction * alpha).map(|v| v.max(0.));
                    if backtrack == 0
                        && let Some(j) = hit
                    {
                        trial[j] = 0.
                    }
                    if let Some((c, t)) = eq {
                        let sum = c.dot(&trial);
                        if sum <= 0. {
                            alpha *= 0.5;
                            continue;
                        }
                        for j in 0..p {
                            if c[j] > 0. {
                                trial[j] *= t / sum
                            }
                        }
                    }
                    calls += 1;
                    if self.evaluate(&trial, false).is_some_and(|w| {
                        w.f <= ev.f + 1e-4 * alpha * slope + 2e-14 * ev.f.abs().max(1.)
                    }) {
                        accepted = Some(trial);
                        break;
                    }
                    alpha *= 0.5;
                }
                if accepted.is_some() {
                    break;
                }
            }
            if let Some(v) = accepted {
                x = v
            } else {
                return Some(Solution {
                    x,
                    eval: ev,
                    kkt,
                    success: kkt < 2e-7,
                    steps: it,
                    calls,
                });
            }
        }
        None
    }
    fn interval(
        &self,
        fit: &Solution,
        geometry: &linear::Fit,
        c: &[f64],
        level: f64,
    ) -> Result<Value> {
        let cut = quantile_squared(level);
        let mut out = json!({"contrast":c,"confidence_level":level,"threshold":cut,"lower":null,"upper":null,
            "method":"profile likelihood with nonnegative signal and background, asymptotic chi-square(1)"});
        if !geometry.estimable(&V::from_column_slice(c)) {
            out["status"] = json!("not_estimable");
            return Ok(out);
        }
        if !fit.success {
            out["status"] = json!("fit_not_converged");
            return Ok(out);
        }
        let u = V::from_fn(fit.x.len(), |i, _| {
            c.get(i).copied().unwrap_or_default() / self.norm[i]
        });
        let center = u.dot(&fit.x);
        out["estimate"] = json!(center);
        let cost = |t: f64| -> Option<f64> {
            if t == center {
                return Some(-cut);
            }
            if t == 0.
                && matches!(self.law, Law::Poisson)
                && (0..self.y.len()).any(|i| {
                    self.y[i] > 0.
                        && self.offset[i] == 0.
                        && (0..u.len()).all(|j| u[j] > 0. || self.a[(j, i)] == 0.)
                })
            {
                return Some(f64::INFINITY);
            }
            for x in [&fit.x, &self.start] {
                if let Some(s) = self.optimize(x, Some((&u, t)))
                    && s.success
                {
                    return Some(2. * (s.eval.f - fit.eval.f) - cut);
                }
            }
            None
        };
        let search = || -> Option<(f64, f64)> {
            let root = |mut inside: f64, mut outside: f64| -> Option<f64> {
                for _ in 0..48 {
                    let mid = 0.5 * (inside + outside);
                    if cost(mid)? > 0. {
                        outside = mid
                    } else {
                        inside = mid
                    }
                    if (inside - outside).abs() <= 2e-9 * (mid.abs() + 1.) {
                        break;
                    }
                }
                Some(0.5 * (inside + outside))
            };
            let lower = if center == 0. || cost(0.)? <= 0. {
                0.
            } else {
                root(center, 0.)?
            };
            let mut gap = (center + 1.).sqrt().max(u.max());
            for _ in 0..64 {
                if cost(center + gap)? > 0. {
                    return Some((lower, root(center, center + gap)?));
                }
                gap *= 2.;
            }
            None
        };
        if let Some((l, h)) = search() {
            out["status"] = json!("ok");
            out["lower"] = json!(l);
            out["upper"] = json!(h);
        } else {
            out["status"] = json!("profile_unresolved")
        }
        Ok(out)
    }
    fn fisher(&self, x: &V<f64>) -> Option<Mat<f64>> {
        if x.iter().any(|&v| v <= 0.) {
            return None;
        }
        let mut m = Mat::zeros(x.len(), x.len());
        for i in 0..self.y.len() {
            let a = self.a.column(i);
            let mean = a.dot(x) + self.offset[i];
            if mean > 0. {
                m += a * a.transpose() / mean
            }
        }
        m.cholesky().map(|v| v.inverse())
    }
}
fn quantile_squared(target: f64) -> f64 {
    // Integrate the standard normal between -x and x as a positive series.
    let mut lo = 0.;
    let mut hi = 10.;
    for _ in 0..58 {
        let x: f64 = 0.5 * (lo + hi);
        let mut term = 1.;
        let mut sum = 1.;
        for k in 1..=180 {
            term *= x * x / ((2 * k + 1) as f64);
            sum += term;
            if term < 1e-17 * sum {
                break;
            }
        }
        let mass = (2. / PI).sqrt() * x * (-0.5 * x * x).exp() * sum;
        if mass < target { lo = x } else { hi = x }
    }
    ((lo + hi) * 0.5).powi(2)
}
pub(super) fn fit(region: &Region, g: &Geometry, geometry: &linear::Fit) -> Result<(Value, Value)> {
    let d = Design::new(region, g)?;
    let s = d
        .optimize(&d.start, None)
        .context("count objective could not be evaluated at a feasible starting point")?;
    let values = s.x.component_div(&d.norm);
    let estimated = (0..g.k)
        .map(|j| (geometry.identifiable[j] && s.success).then_some(values[j]))
        .collect::<Vec<_>>();
    let mut result = json!({"converged":s.success,"kkt_error":s.kkt,"kkt_coordinates":"pixel-summed counts",
        "objective_evaluations":s.calls,"newton_iterations":s.steps,"rank_after_background":geometry.rank(),
        "individual_identifiable":geometry.identifiable,"intensities":estimated,"nullspace":linear::rows(&geometry.nullspace),
        "active_zero_parameters":s.x.iter().enumerate().filter_map(|(j,&v)|(v==0.).then_some(j)).collect::<Vec<_>>(),
        "background_coefficients":(s.success&&geometry.rank()==g.k&&geometry.observation["background_rank"]==g.nb).then(||&values.as_slice()[g.k..]),
        "units":"expected photons integrated over the supplied full profile"});
    let interior = s.success
        && geometry.rank() == g.k
        && geometry.observation["background_rank"] == g.nb
        && s.x.iter().all(|&x| x > 0.);
    let rescale = |m: Mat<f64>| {
        let v = Mat::from_diagonal(&d.norm.map(f64::recip));
        linear::rows(&(&v * m * &v))
    };
    match d.law {
        Law::Poisson => {
            result["schema"] = json!("ariadne-joint-poisson-fit/1");
            result["poisson_deviance"] = json!(2. * s.eval.f);
            result["fisher_joint_covariance_intensity_then_background"] = json!(if interior {
                d.fisher(&s.x).map(rescale)
            } else {
                None
            });
        }
        Law::Readout { .. } => {
            result["schema"] = json!("ariadne-do.poisson-gaussian-fit/1");
            result["negative_log_likelihood"] = json!(s.eval.f);
            result["final_convolution_terms"] = json!(s.eval.terms);
            result["offset_units"] = json!("expected photons");
            result["observed_information_inverse"] = json!(if interior {
                s.eval.h.clone().cholesky().map(|m| rescale(m.inverse()))
            } else {
                None
            });
        }
    }
    let mut intervals = Vec::new();
    for c in region.interval_contrasts.iter().flatten() {
        intervals.push(d.interval(&s, geometry, c, region.confidence_level.unwrap_or(0.95))?);
    }
    Ok((result, json!(intervals)))
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn count_quantile() {
        assert!((quantile_squared(0.95) - 3.841458820694124).abs() < 1e-12);
        assert!((quantile_squared(0.90) - 2.705543454095404).abs() < 1e-12);
    }
    #[test]
    fn convolution_score_and_curvature() {
        for (y, mu) in [(-3.1, 0.25), (12.54, 7.32), (2450.9, 1010.)] {
            let f = |x| readout(y, x, 2.3, 3.15).unwrap();
            let t = mu * 1e-5;
            let (a, b, c) = (f(mu - t), f(mu), f(mu + t));
            assert!(((c.loss - a.loss) / (2. * t) - b.first).abs() < 2e-8);
            assert!(((c.first - a.first) / (2. * t) - b.second).abs() < 2e-8);
        }
    }
}
