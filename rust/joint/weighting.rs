//! Optional iteratively reweighted least squares for total intensities.
//! The original group and sigma stay immutable. At each outer step the
//! weight is frozen before the line search and its analytic derivatives.
use super::{Plan, cpu};
use crate::{files, options::Args};
use anyhow::{Result, ensure};
use serde_json::{Value, json};
use std::path::Path;

#[derive(Clone, Copy)]
pub(super) struct Specification {
    pub a: f64,
    pub b: f64,
    pub cycles: usize,
    pub absolute: bool,
}
impl Specification {
    pub fn parse(args: &Args) -> Result<Option<Self>> {
        let Some(pair) = &args.joint_weights else {
            return Ok(None);
        };
        let ab = pair
            .split(',')
            .map(|s| s.trim().parse::<f64>())
            .collect::<Result<Vec<_>, _>>()?;
        ensure!(
            ab.len() == 2
                && ab.iter().all(|x| x.is_finite() && *x >= 0.)
                && ab.iter().any(|&x| x > 0.),
            "joint weights require two nonnegative finite coefficients a,b with at least one positive term"
        );
        Ok(Some(Self {
            a: ab[0],
            b: ab[1],
            cycles: args.weight_cycles.unwrap_or(4),
            absolute: args.weight_units.as_deref() == Some("absolute"),
        }))
    }
    pub fn measured_b(self, scale: f64) -> f64 {
        if self.absolute {
            self.b * scale
        } else {
            self.b
        }
    }
}
#[inline]
pub(super) fn inverse_sigma(initial: f64, observed: f64, calc: f64, a: f64, b: f64) -> f64 {
    if initial == 0. {
        return 0.;
    }
    let p = (observed.max(0.) + 2. * calc) / 3.;
    (initial.recip().powi(2) + (a * p).powi(2) + b * p)
        .sqrt()
        .recip()
}

pub(super) struct Frozen {
    pub spec: Specification,
    pub trajectory: Vec<Vec<f64>>,
    pub weights: Vec<f64>,
    pub reference_scale: f64,
}
impl Frozen {
    // Rebuild only the final vector independently from the accepted anchor.
    // It is also used by the direct Jacobian fallback on deficient problems.
    pub fn new(plan: &Plan, spec: Specification, trajectory: Vec<Vec<f64>>) -> Result<Self> {
        let st = plan.state(trajectory.last().unwrap());
        let factors = cpu::state_factors(plan, &st);
        let weights = plan
            .groups
            .iter()
            .map(|g| {
                let intensity = plan
                    .components(g)
                    .iter()
                    .map(|c| {
                        let [x, y] = factors[c.id as usize];
                        c.projection * st.fractions[c.domain as usize] * (x * x + y * y)
                    })
                    .sum::<f64>();
                let intensity = intensity
                    * plan
                        .correction
                        .apply(st.response, g.argument, intensity)
                        .multiplier
                    * st.scale;
                inverse_sigma(
                    g.weight,
                    g.observed,
                    intensity,
                    spec.a,
                    spec.measured_b(st.scale),
                )
            })
            .collect::<Vec<_>>();
        ensure!(
            weights
                .iter()
                .zip(&plan.roles)
                .all(|(&w, &role)| if role == "work" {
                    w > 0. && w.is_finite()
                } else {
                    w == 0.
                }),
            "nonfinite empirical observation weight"
        );
        Ok(Self {
            spec,
            trajectory,
            weights,
            reference_scale: st.scale,
        })
    }
    pub fn archive(&self, dir: &Path, plan: &Plan, chi: f64, raw_chi: f64) -> Result<Value> {
        let denominator = plan
            .groups
            .iter()
            .zip(&self.weights)
            .map(|(g, w)| (g.observed * w).powi(2))
            .sum::<f64>();
        let dof = plan.n_work().saturating_sub(plan.p());
        let spec = self.spec;
        let info = json!({"scheme":"frozen_weight_IRLS","a":spec.a,"b":spec.b,"cycles":spec.cycles,
            "units":if spec.absolute{"absolute"}else{"measured"},"anchor_scale":self.reference_scale,
            "b_measured":spec.measured_b(self.reference_scale),"chi_squared":chi,"chi_squared_sigma":raw_chi,
            "wR2":(denominator>0.).then(||(chi/denominator).sqrt()),"GooF":(dof>0).then(||(chi/dof as f64).sqrt()),
            "covariance":"conditional on the last frozen weights","archive":"weighting.json"});
        let data = json!({"schema":"ariadne.joint-weights/1","weighting":info,
            "P":"(max(Iobs, 0) + 2 Icalc_at_anchor) / 3, in observed intensity units",
            "formula":"sqrt_weight = 1 / sqrt(sigma^2 + (a P)^2 + b_measured P) for work, zero otherwise",
            "anchor_parameters":self.trajectory,"sqrt_weight":self.weights});
        files::save(&dir.join("weighting.json"), serde_json::to_vec(&data)?)?;
        Ok(info)
    }
}
