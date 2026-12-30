//! Conditional twin fractions. Holding coordinates and ADPs fixed makes the
//! observed group intensity linear in beta_d = scale * fraction_d.
//! Each signed group contributes one equation, including negative intensities.
use super::{Plan, cpu};
use anyhow::{Result, ensure};
use nalgebra::{DMatrix, DVector};
use serde_json::{Value, json};

pub(super) struct Profile {
    gram: DMatrix<f64>,
    rhs: DVector<f64>,
    norm: f64,
    pub fractions: Option<Vec<f64>>,
    pub summary: Value,
}

impl Profile {
    pub fn evaluate(plan: &Plan) -> Result<Self> {
        let nd = plan.fractions.len();
        ensure!(
            nd <= 64 && nd * plan.groups.len() <= 16_000_000,
            "use direct refinement for a large number of domains"
        );
        let f = cpu::state_factors(plan, &plan.state(&plan.params.start));
        let mut gram = DMatrix::zeros(nd, nd);
        let mut rhs = DVector::zeros(nd);
        let mut norm = 0.;
        let mut row = vec![0.; nd];
        let mut unique = Vec::new();
        let mut singles = vec![0u64; nd];
        for g in &plan.groups {
            if g.weight == 0. {
                continue;
            }
            let target = g.observed * g.weight;
            norm += target * target;
            for c in plan.components(g) {
                let k = c.domain as usize;
                let [a, b] = f[c.id as usize];
                if row[k] == 0. && !unique.contains(&k) {
                    unique.push(k)
                }
                row[k] += g.weight * c.projection * (a * a + b * b);
            }
            if plan.correction.mode != 0 {
                let power = unique
                    .iter()
                    .map(|&k| plan.fractions[k] * row[k])
                    .sum::<f64>()
                    / g.weight;
                let a = plan
                    .correction
                    .apply(plan.correction.initial, g.argument, power)
                    .multiplier;
                for &k in &unique {
                    row[k] *= a
                }
            }
            if unique.len() == 1 {
                singles[unique[0]] += 1;
            }
            for &i in &unique {
                rhs[i] += row[i] * target;
                for &j in &unique {
                    gram[(i, j)] += row[i] * row[j];
                }
            }
            for i in unique.drain(..) {
                row[i] = 0.;
            }
        }
        let mut profile = Self::from_normal(gram, rhs, norm)?;
        if plan.correction.mode != 0 {
            profile.summary["conditional_correction"] =
                json!("frozen at the initial mixture for the linear seed only")
        }
        let mut curve = Vec::new();
        if nd == 2 {
            for k in 0..=20 {
                let t = k as f64 / 20.;
                let (s, chi) = profile.score(&[t, 1. - t]);
                curve.push(json!({"fraction_1":t,"scale":s,"chi_squared":chi}));
            }
        }
        let equal = vec![1. / nd as f64; nd];
        let (scale, chi) = profile.score(&equal);
        let (start_s, start_chi) = profile.score(&plan.fractions);
        profile.summary["input"] =
            json!({"fractions":plan.fractions,"scale":start_s,"chi_squared":start_chi});
        profile.summary["equal"] = json!({"fractions":equal,"scale":scale,"chi_squared":chi});
        profile.summary["single_domain_groups"] = json!(singles);
        if nd == 2 {
            profile.summary["curve"] = json!(curve);
        }
        Ok(profile)
    }
    fn from_normal(gram: DMatrix<f64>, rhs: DVector<f64>, norm: f64) -> Result<Self> {
        let n = rhs.len();
        ensure!(
            norm.is_finite() && gram.iter().chain(rhs.iter()).all(|v| v.is_finite()),
            "nonfinite profile moments"
        );
        let scale = gram
            .diagonal()
            .map(|x| if x > 0. { 1. / x.sqrt() } else { 1. });
        let s = DMatrix::from_diagonal(&scale);
        let g = &s * &gram * &s;
        let b = &s * &rhs;
        let eig = g.clone().symmetric_eigen().eigenvalues;
        // Rank in the normalized design, conservatively limited by the
        // precision of the small normal product. A nullspace can make
        // infinitely many partitions equally plausible.
        let rank = eig.iter().filter(|&&x| x > eig.max() * 1e-12).count();
        let mut out = Self {
            gram,
            rhs,
            norm,
            fractions: None,
            summary: json!({
                "method":"nonnegative weighted least squares at fixed input coordinates and ADPs",
                "unknowns":"one scale times fraction per domain","domain_count":n,
                "design_rank":rank,"status":"rank_deficient"
            }),
        };
        if rank < n {
            return Ok(out);
        }
        let beta = nnls(&g, &b)?.component_mul(&scale);
        let sum = beta.sum();
        if !(sum > 0. && sum.is_finite()) {
            out.summary["status"] = json!("no_positive_signal");
            return Ok(out);
        }
        let f = beta.iter().map(|x| x / sum).collect::<Vec<_>>();
        let (scale, chi) = out.score(&f);
        out.summary["status"] = json!(if f.iter().any(|&x| x == 0.) {
            "boundary"
        } else {
            "interior"
        });
        out.summary["optimum"] = json!({"fractions":f,"scale":scale,"chi_squared":chi});
        out.summary["normalized_design_condition"] = json!((eig.max() / eig.min()).sqrt());
        out.fractions = Some(f);
        Ok(out)
    }
    pub fn score(&self, f: &[f64]) -> (f64, f64) {
        let v = DVector::from_column_slice(f);
        let den = v.dot(&(&self.gram * &v));
        let num = v.dot(&self.rhs);
        let scale = if den > 0. { (num / den).max(0.) } else { 0. };
        (scale, (self.norm - scale * num).max(0.))
    }
}

// Active-set NNLS in a column-normalized, full-rank domain design.
fn nnls(g: &DMatrix<f64>, b: &DVector<f64>) -> Result<DVector<f64>> {
    let n = b.len();
    let tol = 64. * f64::EPSILON * b.amax().max(f64::MIN_POSITIVE);
    let mut x = DVector::<f64>::zeros(n);
    let mut passive = vec![false; n];
    let mut pivots = 0;
    loop {
        let r = b - g * &x;
        let Some(j) = (0..n)
            .filter(|&j| !passive[j] && r[j] > tol)
            .max_by(|&i, &j| r[i].total_cmp(&r[j]))
        else {
            return Ok(x);
        };
        passive[j] = true;
        loop {
            pivots += 1;
            ensure!(pivots <= 8 * n * n, "fraction active set did not converge");
            let active = (0..n).filter(|&i| passive[i]).collect::<Vec<_>>();
            let h = g.select_rows(&active).select_columns(&active);
            let chol = h
                .cholesky()
                .ok_or_else(|| anyhow::anyhow!("dependent domain design"))?;
            let sol = chol.solve(&b.select_rows(&active));
            let mut z = DVector::zeros(n);
            for (i, &k) in active.iter().enumerate() {
                z[k] = sol[i];
            }
            if active.iter().all(|&i| z[i] > 0.) {
                x = z;
                break;
            }
            let alpha = active
                .iter()
                .filter(|&&i| z[i] <= 0.)
                .map(|&i| if x[i] > 0. { x[i] / (x[i] - z[i]) } else { 0. })
                .fold(1., f64::min);
            x += alpha * (z - &x);
            for &k in &active {
                if x[k] <= tol {
                    x[k] = 0.;
                    passive[k] = false;
                }
            }
        }
    }
}
pub(super) struct Start {
    pub label: String,
    pub x: Vec<f64>,
}
pub(super) fn starts(
    plan: &Plan,
    mode: &str,
    custom: &[String],
) -> Result<(Vec<Start>, Option<Value>)> {
    let original = Start {
        label: "input".into(),
        x: plan.params.start.clone(),
    };
    if mode == "direct" {
        return Ok((vec![original], None));
    }
    ensure!(
        plan.domain_col >= 0 && plan.scale_col >= 0,
        "fraction profiling requires free scale and domain fractions"
    );
    let profile = Profile::evaluate(plan)?;
    let n = plan.fractions.len();
    let mut choices = Vec::<(String, Vec<f64>)>::new();
    let mut seeds = Vec::new();
    if mode == "multistart" {
        seeds.push(original)
    }
    if let Some(mut f) = profile.fractions.clone() {
        // A nonlinear logit needs strictly positive starting values.
        for v in &mut f {
            *v = v.max(1e-3);
        }
        let sum: f64 = f.iter().sum();
        for v in &mut f {
            *v /= sum;
        }
        choices.push(("profile".into(), f))
    } else {
        ensure!(
            mode != "profile",
            "no unique positive fraction profile. Inspect domain rank first"
        )
    }
    if mode == "multistart" {
        choices.push(("equal".into(), vec![1. / n as f64; n]));
        if custom.is_empty() {
            let mut rotated = plan.fractions.clone();
            rotated.rotate_left(1);
            choices.push(("cyclic".into(), rotated));
            if plan
                .fractions
                .iter()
                .all(|&x| (x - 1. / n as f64).abs() < 1e-9)
            {
                for j in 0..n.min(3) {
                    let mut f = vec![0.3 / (n - 1) as f64; n];
                    f[j] = 0.7;
                    choices.push((format!("domain_{}_rich", j + 1), f));
                }
            }
        }
        for (i, text) in custom.iter().enumerate() {
            let f = text
                .split(',')
                .map(|x| x.trim().parse::<f64>())
                .collect::<Result<Vec<_>, _>>()?;
            ensure!(
                f.len() == n
                    && f.iter().all(|&x| x > 0. && x.is_finite())
                    && (f.iter().sum::<f64>() - 1.).abs() < 1e-10,
                "start {} requires {n} positive fractions summing to one",
                i + 1
            );
            choices.push((format!("custom_{}", i + 1), f));
        }
    }
    for (label, f) in choices {
        let mut x = plan.params.start.clone();
        let offset = plan.domain_col as usize;
        for j in 1..n {
            x[offset + j - 1] = (f[j] / f[0]).ln();
        }
        let scale = profile.score(&f).0;
        ensure!(scale > 0., "no positive scale for {label}");
        x[plan.scale_col as usize] = scale.ln();
        ensure!(
            x.iter()
                .enumerate()
                .all(|(j, &t)| t >= plan.params.lo[j] && t <= plan.params.hi[j]),
            "start {label} outside parameter bounds"
        );
        if seeds
            .iter()
            .all(|s| s.x.iter().zip(&x).any(|(a, b)| (a - b).abs() > 1e-10))
        {
            seeds.push(Start { label, x });
        }
    }
    ensure!(!seeds.is_empty(), "no usable starting fractions");
    Ok((seeds, Some(profile.summary)))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn constrained_domain_projection() {
        let g = DMatrix::from_row_slice(3, 3, &[4., 1., 0., 1., 9., 0., 0., 0., 2.]);
        let b = DVector::from_vec(vec![6., -10., 1.]);
        let p = Profile::from_normal(g, b, 120.).unwrap();
        assert_eq!(p.summary["status"], "boundary");
        assert!(
            p.fractions
                .as_ref()
                .unwrap()
                .iter()
                .zip([0.75, 0., 0.25])
                .all(|(x, y)| (x - y).abs() < 5e-15)
        );
        assert!((p.score(&[0.75, 0., 0.25]).1 - 110.5).abs() < 1e-12);
        let p =
            Profile::from_normal(DMatrix::repeat(2, 2, 1.), DVector::repeat(2, 1.), 2.).unwrap();
        assert_eq!(p.summary["status"], "rank_deficient");
        assert!(p.fractions.is_none());
    }
}
