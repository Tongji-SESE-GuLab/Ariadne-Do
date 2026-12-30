//! Experimental phasing with one scattering species.
//! Let x=(T,A cos(alpha),A sin(alpha)). Then I+/- at one energy is
//! T² + |d|² A² + 2 T (d_r x1 +/- d_i x2). Each signed measurement
//! contributes one scalar residual, including negative intensities.
use crate::lattice::{M, V};
use serde_json::{Value, json};

#[derive(Clone, Copy)]
pub struct Row {
    pub y: f64,
    pub sigma: f64,
    pub real: f64,
    pub imag: f64,
}
impl Row {
    fn power(&self) -> f64 {
        self.real.powi(2) + self.imag.powi(2)
    }
    fn terms(&self, x: V) -> (f64, V) {
        let b = self.real * x.y + self.imag * x.z;
        let d = self.power();
        let mu = x.x * x.x + d * (x.y * x.y + x.z * x.z) + 2. * x.x * b;
        let grad = V::new(
            x.x + b,
            d * x.y + x.x * self.real,
            d * x.z + x.x * self.imag,
        ) * (2. / self.sigma);
        ((mu - self.y) / self.sigma, grad)
    }
}
#[derive(Clone)]
pub struct Estimate {
    pub fa: f64,
    pub su: f64,
    pub alpha: f64,
    pub alpha_su: Option<f64>,
    pub chi: Option<f64>,
    pub ft: Option<f64>,
    pub alternatives: Vec<Value>,
}
impl Estimate {
    fn branch(&self) -> Value {
        json!({"FA":self.fa,"alpha_deg":self.alpha,"FT":self.ft,"chi_squared":self.chi})
    }
}
pub fn proxy(d: f64, err: f64, axis: f64) -> Estimate {
    Estimate {
        fa: d.abs(),
        su: err,
        alpha: if d >= 0. { axis } else { axis + 180. },
        alpha_su: None,
        chi: None,
        ft: None,
        alternatives: Vec::new(),
    }
}
fn normal(rows: &[Row], x: V) -> (f64, V, M) {
    let mut grad = V::zeros();
    let mut h = M::zeros();
    let mut cost = 0.;
    for observation in rows {
        let (r, j) = observation.terms(x);
        cost += r * r;
        grad += j * r;
        h += j * j.transpose();
    }
    (cost, grad, h)
}
fn solve(rows: &[Row], mut x: V) -> Option<Estimate> {
    let mut lambda = 1e-4;
    let mut success = false;
    let (mut cost, mut g, mut h) = normal(rows, x);
    for _ in 0..64 {
        let scale = h.diagonal().map(|a| a.max(1e-30).sqrt());
        let norm = g.component_div(&scale).amax();
        if norm < 1e-8 * (1. + cost.sqrt()) {
            success = true;
            break;
        }
        let step = (h + M::from_diagonal(&h.diagonal()) * lambda)
            .cholesky()?
            .solve(&(-g));
        let y = x + step;
        let (next, gg, hh) = normal(rows, y);
        if y.x <= 0. || !next.is_finite() || next > cost {
            lambda *= 5.;
            if lambda > 1e11 {
                break;
            }
            continue;
        }
        let close = (cost - next) < 1e-11 * (1. + cost) && norm < 1e-5 * (1. + cost.sqrt());
        (cost, g, h) = (next, gg, hh);
        x = y;
        if close {
            success = true;
            break;
        }
        lambda = (lambda * 0.2).max(1e-10)
    }
    if !success {
        return None;
    }
    let vals = h.symmetric_eigen().eigenvalues;
    if vals.min() <= vals.max() * 1e-12 {
        return None;
    }
    let cov = h.cholesky()?.inverse();
    let fa = x.y.hypot(x.z);
    if fa <= 0. {
        return None;
    }
    let unit = V::new(0., x.y, x.z) / fa;
    let tangent = V::new(0., -x.z, x.y) / (fa * fa);
    let su = unit.dot(&(cov * unit)).sqrt();
    let alpha = x.z.atan2(x.y).to_degrees().rem_euclid(360.);
    let sd = tangent.dot(&(cov * tangent)).sqrt().to_degrees();
    if !su.is_finite() || !sd.is_finite() || su <= 0. {
        return None;
    }
    Some(Estimate {
        fa,
        su,
        alpha,
        alpha_su: Some(sd),
        chi: Some(cost),
        ft: Some(x.x),
        alternatives: vec![],
    })
}

/// Condition on z=A² and solve the remaining *linear* equations in
/// (T²,T A cos(alpha),T A sin(alpha)) = p + q z. Intersect this line
/// with the intensity identity to seed both algebraic branches.
pub fn estimate(rows: &[Row]) -> Option<Estimate> {
    if rows.len() < 3 {
        return None;
    }
    let mut g = M::zeros();
    let mut rhs = V::zeros();
    let mut slope = V::zeros();
    for r in rows {
        let v = V::new(1., 2. * r.real, 2. * r.imag) / r.sigma;
        g += v * v.transpose();
        rhs += v * (r.y / r.sigma);
        slope -= v * (r.power() / r.sigma);
    }
    let chol = g.cholesky()?;
    let p = chol.solve(&rhs);
    let q = chol.solve(&slope);
    // |p_perp + q_perp z|² - z (p0+q0 z) = 0
    let a = q.y * q.y + q.z * q.z - q.x;
    let b = 2. * (p.y * q.y + p.z * q.z) - p.x;
    let c = p.y * p.y + p.z * p.z;
    let mut seeds = vec![0.];
    let disc = b * b - 4. * a * c;
    if a.abs() > 1e-18 {
        let u = -0.5 * (b + disc.max(0.).sqrt().copysign(b));
        seeds.push(u / a);
        if u != 0. {
            seeds.push(c / u)
        }
    } else if b != 0. {
        seeds.push(-c / b)
    }
    let mut fits: Vec<Estimate> = Vec::new();
    for z in seeds {
        if z < 0. {
            continue;
        }
        let start = p + q * z;
        if start.x <= 0. {
            continue;
        }
        let guess = start / start.x.sqrt();
        if let Some(v) = solve(rows, guess) {
            if fits.iter().any(|f| {
                (f.fa - v.fa).abs() < 1e-6 * (1. + v.fa)
                    && (f.ft.unwrap() - v.ft.unwrap()).abs() < 1e-6 * (1. + v.ft.unwrap())
                    && (f.alpha - v.alpha).to_radians().cos() > 1. - 1e-9
            }) {
                continue;
            }
            fits.push(v);
        }
    }
    // Among fits tied in residual choose the smaller marker contribution,
    // and report other distinct solutions for scientific review.
    let best = fits.iter().map(|v| v.chi.unwrap()).min_by(f64::total_cmp)?;
    fits.sort_by(|x, y| {
        let key = |v: &Estimate| {
            if v.chi.unwrap() <= best + 1e-7 {
                best
            } else {
                v.chi.unwrap()
            }
        };
        key(x)
            .total_cmp(&key(y))
            .then_with(|| x.fa.total_cmp(&y.fa))
    });
    let mut chosen = fits.remove(0);
    chosen.alternatives = fits.iter().map(Estimate::branch).collect();
    Some(chosen)
}
