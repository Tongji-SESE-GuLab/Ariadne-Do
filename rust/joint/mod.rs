//! Joint HKLF5 refinement for AriadneXL input. Domain interference is
//! incoherent. The likelihood always belongs to the measured overlap group.
mod correction;
mod cpu;
#[cfg(feature = "cuda")]
mod cuda;
pub(crate) mod dense;
mod export;
mod links;
mod mask;
mod orbit;
mod plan;
mod profile;
mod restraints;
mod special;
mod weighting;
#[cfg(feature = "cuda")]
pub fn prewarm() -> anyhow::Result<()> {
    cuda::prewarm()
}
#[cfg(test)]
mod tests;

use crate::{cif, model::Model, options::Args, reflection::Obs, report::Report};
use anyhow::{Context, Result, ensure};
use nalgebra::DMatrix;
use plan::{Plan, State};
use serde_json::{Value, json};
use std::{
    path::Path,
    time::{Duration, Instant},
};

#[derive(Debug)]
pub(crate) struct RequiresXl(String);
impl std::fmt::Display for RequiresXl {
    fn fmt(&self, fmt: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(fmt, "option {} requires AriadneXL", self.0)
    }
}
impl std::error::Error for RequiresXl {}
const DAMPING: f64 = 1e-9;
#[derive(PartialEq, Clone, Copy)]
enum Mode {
    Gradient,
    Refresh,
    Final,
}
struct Evaluation {
    f: f64,
    gradient: Vec<f64>,
    // An accelerator can apply the inverse metric to the gradient before
    // returning it. A CPU solves once after the first L-BFGS recursion.
    inverse_gradient: Option<Vec<f64>>,
}
impl Evaluation {
    fn valid(&self) -> bool {
        self.f.is_finite() && self.gradient.iter().all(|x| x.is_finite())
    }
}
trait Backend {
    fn name(&self) -> &'static str;
    fn freeze(&mut self, a: f64, b: f64);
    fn evaluate(&mut self, plan: &Plan, state: &State, mode: Mode) -> Result<Evaluation>;
    fn solve(&mut self, b: &mut [f64]) -> Result<()>;
    fn normal(&mut self) -> Result<DMatrix<f64>>;
    fn stats(&self) -> Value;
}
struct Fit {
    diffraction_rank: usize,
    chemical: restraints::Extra,
    weights: Option<weighting::Frozen>,
    x: Vec<f64>,
    state: State,
    spectrum: dense::Spectrum,
    initial: f64,
    objective: f64,
    success: bool,
    message: String,
    active: Vec<i32>,
    evaluations: usize,
    backend: &'static str,
    statistics: Value,
}
struct Update {
    step: Vec<f64>,
    y: Vec<f64>,
    sy: f64,
    inverse_y: Option<Vec<f64>>,
}
fn dot(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).map(|(a, b)| a * b).sum()
}
fn diff(x: &[f64], y: &[f64]) -> Vec<f64> {
    x.iter().zip(y).map(|(a, b)| a - b).collect()
}
fn axpy(y: &mut [f64], a: f64, x: &[f64]) {
    for (y, x) in y.iter_mut().zip(x) {
        *y += a * x
    }
}
fn direction(
    backend: &mut dyn Backend,
    g: &[f64],
    inverse_gradient: Option<&[f64]>,
    history: &[Update],
) -> Result<Vec<f64>> {
    let mut v = g.iter().map(|a| -a).collect::<Vec<_>>();
    let mut alpha = Vec::with_capacity(history.len());
    for u in history.iter().rev() {
        let a = dot(&u.step, &v) / u.sy;
        axpy(&mut v, -a, &u.y);
        alpha.push(a);
    }
    // H is fixed between metric refreshes. H(g + sum a_i y_i) can
    // therefore be assembled exactly from Hg and the stored differences
    // H(g_i - g_{i-1}). This removes a device roundtrip per interior step.
    if let Some(z) = inverse_gradient
        && history.iter().all(|u| u.inverse_y.is_some())
    {
        for (x, y) in v.iter_mut().zip(z) {
            *x = -*y
        }
        for (u, &a) in history.iter().rev().zip(&alpha) {
            axpy(&mut v, -a, u.inverse_y.as_ref().unwrap());
        }
    } else {
        backend.solve(&mut v)?;
    }
    for (u, a) in history.iter().zip(alpha.into_iter().rev()) {
        let beta = dot(&u.y, &v) / u.sy;
        axpy(&mut v, a - beta, &u.step);
    }
    Ok(v)
}
fn active_set(plan: &Plan, x: &[f64]) -> Vec<i32> {
    x.iter()
        .enumerate()
        .map(|(i, &v)| {
            let lo = plan.params.lo[i];
            let hi = plan.params.hi[i];
            if lo.is_finite() && v - lo <= plan.xtol * lo.abs().max(1.) {
                -1
            } else if hi.is_finite() && hi - v <= plan.xtol * hi.abs().max(1.) {
                1
            } else {
                0
            }
        })
        .collect()
}

struct Trial {
    x: Vec<f64>,
    initial: f64,
    objective: f64,
    success: bool,
    message: &'static str,
    evaluations: usize,
    accepted: usize,
    rejected: usize,
    refreshes: usize,
    trace: Vec<f64>,
}

fn minimize(
    plan: &Plan,
    backend: &mut dyn Backend,
    started: Instant,
    timeout: Duration,
    mut x: Vec<f64>,
) -> Result<Trial> {
    let mut current = backend.evaluate(plan, &plan.state(&x), Mode::Refresh)?;
    ensure!(
        current.valid(),
        "nonfinite starting objective or derivatives"
    );
    let initial = current.f;
    let mut history = Vec::new();
    let (mut accepted, mut rejected, mut evaluations, mut refreshes) = (0, 0, 1, 1);
    let mut success = false;
    let mut message = "Maximum number of evaluations reached";
    let mut trace = vec![initial];
    let mut retry = false;
    // Sample curvature more often early, when scale and ADPs change
    // quickly. Increase reuse as the fit settles. Poor agreement with
    // the secant model triggers an earlier rebuild.
    let (mut age, mut budget, mut poor) = (0usize, 1usize, 0usize);
    loop {
        ensure!(
            started.elapsed() < timeout,
            "joint refinement exceeded {} seconds",
            timeout.as_secs()
        );
        if x.is_empty() {
            success = true;
            message = "All parameters fixed";
            break;
        }
        let mask = active_set(plan, &x);
        let mut g = current.gradient.clone();
        for (v, &bound) in g.iter_mut().zip(&mask) {
            if *v * (bound as f64) < 0. {
                *v = 0.;
            }
        }
        let gmax = g.iter().map(|a| a.abs()).fold(0., f64::max);
        if gmax <= plan.gtol {
            success = true;
            message = "Projected gradient below gtol";
            break;
        }
        if evaluations >= plan.max_eval {
            break;
        }
        let seed = if g == current.gradient {
            current.inverse_gradient.as_deref()
        } else {
            None
        };
        let mut step = direction(backend, &g, seed, &history)?;
        for (v, &bound) in step.iter_mut().zip(&mask) {
            if *v * (bound as f64) > 0. {
                *v = 0.;
            }
        }
        if dot(&current.gradient, &step) >= 0. || step.iter().any(|v| !v.is_finite()) {
            step = g.iter().map(|v| -v / gmax.max(1.) * 0.01).collect();
            history.clear();
        }
        // A conditional linear scale/fraction fit can already be optimal
        // to roundoff before the first nonlinear step. Require both the
        // parameter displacement and the predicted reduction to be tiny,
        // using a fresh local metric with no secant history.
        let forecast = -dot(&current.gradient, &step);
        if age == 0
            && history.is_empty()
            && forecast > 0.
            && dot(&step, &step).sqrt() <= plan.xtol * (1. + dot(&x, &x).sqrt())
            && forecast <= plan.ftol * current.f.max(f64::EPSILON)
        {
            success = true;
            message = "Projected Gauss-Newton step and predicted decrease below tolerance";
            break;
        }
        let mut length = 1.;
        let mut next = None;
        // Trial steps need the gradient only. On a metric refresh the next
        // point is linearized once, unless backtracking rejects it.
        let refresh = age + 1 >= budget || poor >= 2;
        for _ in 0..12 {
            if evaluations >= plan.max_eval {
                break;
            }
            let trial: Vec<f64> = (0..x.len())
                .map(|j| (x[j] + length * step[j]).clamp(plan.params.lo[j], plan.params.hi[j]))
                .collect();
            let delta = diff(&trial, &x);
            let slope = dot(&delta, &current.gradient);
            if slope >= 0. {
                break;
            }
            let mode = if refresh {
                Mode::Refresh
            } else {
                Mode::Gradient
            };
            let Some(trial_state) = plan.try_state(&trial) else {
                rejected += 1;
                length *= 0.5;
                continue;
            };
            let result = backend.evaluate(plan, &trial_state, mode)?;
            evaluations += 1;
            if refresh {
                refreshes += 1
            }
            if result.valid() && result.f <= current.f + 2e-4 * slope {
                next = Some((trial, delta, result, slope));
                break;
            }
            rejected += 1;
            let ratio = -slope / (result.f - current.f - 2. * slope);
            length *= if ratio.is_finite() {
                ratio.clamp(0.1, 0.5)
            } else {
                0.1
            };
        }
        let Some((trial, delta, result, slope)) = next else {
            if evaluations >= plan.max_eval {
                break;
            }
            if retry {
                message = "No descent step within the parameter bounds";
                break;
            }
            history.clear();
            current = backend.evaluate(plan, &plan.state(&x), Mode::Refresh)?;
            refreshes += 1;
            evaluations += 1;
            retry = true;
            age = 0;
            poor = 0;
            continue;
        };
        retry = false;
        accepted += 1;
        let df = current.f - result.f;
        let rel = dot(&delta, &delta).sqrt() / (plan.xtol + dot(&x, &x).sqrt());
        let y = diff(&result.gradient, &current.gradient);
        let sy = dot(&delta, &y);
        if refresh {
            // Secants transformed by the previous metric cannot be reused.
            history.clear();
            age = 0;
            poor = 0;
            budget = if accepted < 2 {
                1
            } else if accepted == 2 {
                6
            } else {
                24
            };
        } else {
            age += 1;
            poor = if length < 0.25 || df < 0.1 * (-slope) || sy <= 0. {
                poor + 1
            } else {
                0
            };
            if sy > 0.05 * (-slope) && sy > 1e-14 {
                let inverse_y = result
                    .inverse_gradient
                    .as_deref()
                    .zip(current.inverse_gradient.as_deref())
                    .map(|(a, b)| diff(a, b));
                if history.len() == 12 {
                    history.remove(0);
                }
                history.push(Update {
                    step: delta,
                    y,
                    sy,
                    inverse_y,
                });
            }
        }
        let fconv = df <= plan.ftol * current.f
            && -slope <= plan.ftol * current.f * 2.
            && df >= 0.25 * (-slope);
        trace.push(result.f);
        x = trial;
        current = result;
        if fconv {
            success = true;
            message = "Relative objective improvement below ftol";
            break;
        }
        if rel < plan.xtol {
            success = true;
            message = "Relative parameter step below xtol";
            break;
        }
    }
    Ok(Trial {
        x,
        initial,
        objective: current.f,
        success,
        message,
        evaluations,
        accepted,
        rejected,
        refreshes,
        trace,
    })
}

// The immutable experiment, atom plan and device arrays span every start.
// Only the selected fit needs a final undamped spectrum and full covariance.
fn optimize(
    plan: &Plan,
    backend: &mut dyn Backend,
    started: Instant,
    timeout: Duration,
) -> Result<Fit> {
    let optimization_started = Instant::now();
    let mut best: Option<(usize, Trial)> = None;
    let mut trials = Vec::new();
    let mut total_evaluations = 0;
    let mut total_refreshes = 0;
    let mut anchors = Vec::new();
    let mut cycles = Vec::new();
    let mut starts = plan
        .starts
        .iter()
        .map(|v| (v.label.as_str(), v.x.clone()))
        .collect::<Vec<_>>();
    if let Some(spec) = plan.weighting {
        // Pilot cycles are common to all final starts. Thus their costs use
        // the same residual metric and can legitimately be compared.
        let mut x = starts[0].1.clone();
        for i in 0..spec.cycles {
            let st = plan.state(&x);
            backend.freeze(spec.a, spec.measured_b(st.scale));
            anchors.push(x.clone());
            if i + 1 == spec.cycles {
                break;
            }
            let pilot = minimize(plan, backend, started, timeout, x)?;
            ensure!(
                pilot.success,
                "weighting pilot {} did not converge: {}",
                i + 1,
                pilot.message
            );
            total_evaluations += pilot.evaluations;
            total_refreshes += pilot.refreshes;
            cycles.push(json!({"cycle":i+1,"scale":st.scale,"evaluations":pilot.evaluations,
                "initial_frozen_cost":pilot.initial,"final_frozen_cost":pilot.objective,"message":pilot.message}));
            x = pilot.x;
        }
        if spec.cycles > 1 {
            if starts.len() == 1 {
                starts.clear()
            }
            starts.insert(0, ("reweighted", x));
        }
    }
    for (i, (label, initial_x)) in starts.iter().enumerate() {
        let now = Instant::now();
        let trial = minimize(plan, backend, started, timeout, initial_x.clone())?;
        let start_state = plan.state(initial_x);
        let endpoint = plan.state(&trial.x);
        total_evaluations += trial.evaluations;
        total_refreshes += trial.refreshes;
        trials.push(json!({"label":label,"fractions":start_state.fractions,"scale":start_state.scale,
            "initial_objective":trial.initial,"objective":trial.objective,"success":trial.success,
            "message":trial.message,"final_fractions":endpoint.fractions,"evaluations":trial.evaluations,
            "ms":now.elapsed().as_secs_f64()*1e3}));
        if best.as_ref().is_none_or(|(_, b)| {
            trial.success && !b.success
                || trial.success == b.success && trial.objective < b.objective
        }) {
            best = Some((i, trial))
        }
    }
    let (
        chosen,
        Trial {
            x,
            initial,
            objective,
            success,
            message,
            evaluations,
            accepted,
            rejected,
            refreshes,
            trace,
        },
    ) = best.context("missing refinement start")?;
    let optimize_ms = optimization_started.elapsed().as_secs_f64() * 1e3;
    let elapsed = started.elapsed().as_secs_f64() * 1e3;
    let state = plan.state(&x);
    let now = Instant::now();
    let final_eval = backend.evaluate(plan, &state, Mode::Final)?;
    ensure!(
        final_eval.valid() && (objective - final_eval.f).abs() <= 1e-8 * objective.max(1.),
        "inconsistent final objective"
    );
    let mut h = backend.normal()?;
    let final_ms = now.elapsed().as_secs_f64() * 1e3;
    let now = Instant::now();
    let weights = plan
        .weighting
        .map(|s| weighting::Frozen::new(plan, s, anchors))
        .transpose()?;
    let chemical = plan.restraints.evaluate(plan, &state)?;
    let diffraction_jacobian = || {
        let mut cpu = cpu::Cpu::new(plan);
        if let Some(w) = &weights {
            cpu.set_weights(&w.weights)
        }
        Ok(cpu.jacobian(plan, &state))
    };
    let rank = if chemical.rows.is_empty() {
        None
    } else {
        let diffraction = dense::spectrum(
            h.clone(),
            plan.groups.len(),
            plan.rcond,
            diffraction_jacobian,
        )?;
        chemical.normal(&mut h);
        Some(diffraction.rank)
    };
    let spectrum = dense::spectrum(
        h,
        plan.groups.len() + chemical.rows.len(),
        plan.rcond,
        || {
            let mut j = diffraction_jacobian()?;
            chemical.append(&mut j, plan.p());
            Ok(j)
        },
    )?;
    let diffraction_rank = rank.unwrap_or(spectrum.rank);
    let spectrum_ms = now.elapsed().as_secs_f64() * 1e3;
    let active = active_set(plan, &x);
    let mut statistics = json!({"algorithm":"L-BFGS with adaptive Gauss-Newton preconditioning","accepted_steps":accepted,"rejected_steps":rejected,
        "objective_history":trace,"preconditioner_builds":refreshes,"adjoint_evaluations":evaluations-refreshes,
        "work_observations":plan.n_work(),"unique_reflections":plan.n(),"components":plan.components.len(),"groups":plan.groups.len(),"active_sites":plan.active.len(),
        "fixed_sites":plan.sites.len()-plan.active.len(),"symmetry_operations":plan.operations,"evaluated_operations":plan.nsym,
        "centric_pairs":plan.centric,"symmetry_gain":plan.operations/plan.nsym,
        "parameter_count":plan.p(),"through_optimization_ms":elapsed,"optimization_ms":optimize_ms,"final_normal_ms":final_ms,
        "spectrum_ms":spectrum_ms,"rank_method":spectrum.method,"operators":backend.stats()});
    statistics["total_evaluations"] = json!(total_evaluations);
    statistics["total_preconditioner_builds"] = json!(total_refreshes);
    statistics["selected_start"] = json!(starts[chosen].0);
    if !cycles.is_empty() {
        statistics["weight_pilots"] = json!(cycles)
    }
    statistics["starts"] = json!(trials);
    Ok(Fit {
        weights,
        chemical,
        diffraction_rank,
        x,
        state,
        spectrum,
        initial,
        objective: final_eval.f,
        success,
        message: message.into(),
        active,
        evaluations,
        backend: backend.name(),
        statistics,
    })
}

pub fn run(
    dir: &Path,
    a: &Args,
    obs: &[Obs],
    request: &Value,
) -> Result<(Value, crate::post::Native, export::Archive)> {
    run_job(dir, a, obs, request, None)
}
pub(crate) fn run_job(
    dir: &Path,
    a: &Args,
    obs: &[Obs],
    request: &Value,
    modes: Option<&crate::gaussian::Layout>,
) -> Result<(Value, crate::post::Native, export::Archive)> {
    let started = Instant::now();
    let b = cif::parse(&std::fs::read_to_string(dir.join("model.cif"))?)?
        .into_iter()
        .next()
        .context("missing input block")?;
    let m =
        Model::make(&b, &mut Report::default()).context("invalid model for joint refinement")?;
    let mut plan = Plan::projected(
        &b,
        &m,
        obs,
        request,
        modes.map_or(&[], |v| v.projection.as_slice()),
    )?;
    if modes.is_some_and(|v| !v.totals) {
        ensure!(
            a.joint_weights.is_none() && plan.correction.mode == 0,
            "whitened modes require fixed supplied variance and an unmodified linear intensity response"
        );
    }
    plan.weighting = weighting::Specification::parse(a)?;
    let (starts, profile) = profile::starts(&plan, &a.strategy, &a.start_fractions)?;
    plan.starts = starts;
    let plan_ms = started.elapsed().as_secs_f64() * 1e3;
    let timeout = Duration::from_secs(a.timeout);
    #[cfg(feature = "cuda")]
    let fit = if a.joint_backend.starts_with("cuda")
        || (a.joint_backend == "auto" && prefer_cuda(&plan, a.session))
    {
        let gpu = cuda::fit(&plan, &a.joint_backend, a.session, started, timeout);
        match gpu {
            Ok(v) => Some(v),
            Err(e) if a.joint_backend == "auto" => {
                plan.warnings
                    .push(format!("CUDA unavailable, used CPU: {e:#}"));
                None
            }
            Err(e) => return Err(e),
        }
    } else {
        None
    };
    #[cfg(not(feature = "cuda"))]
    let fit: Option<Fit> = {
        ensure!(
            !a.joint_backend.starts_with("cuda"),
            "CUDA backend is not compiled. Build with --features cuda on the NVIDIA host"
        );
        None
    };
    let mut fit = if let Some(fit) = fit {
        fit
    } else {
        let mut cpu = cpu::Cpu::new(&plan);
        cpu.set_mixed(a.joint_backend == "cpu-mixed");
        optimize(&plan, &mut cpu, started, timeout)?
    };
    fit.statistics["strategy"] = json!(a.strategy);
    if let Some(mut p) = profile {
        p.as_object_mut().unwrap().remove("curve");
        fit.statistics["input_profile"] = p;
    }
    fit.statistics["plan_ms"] = json!(plan_ms);
    fit.statistics["requested"] = json!(a.joint_backend);
    export::write(dir, &b, &m, &mut plan, fit, modes)
}

pub fn inspect(
    b: &cif::Block,
    m: &Model,
    obs: &[Obs],
    req: &Value,
    a: &Args,
    r: &mut Report,
) -> Result<bool> {
    inspect_modes(b, m, obs, req, a, r, &[])
}
pub(crate) fn inspect_modes(
    b: &cif::Block,
    m: &Model,
    obs: &[Obs],
    req: &Value,
    a: &Args,
    r: &mut Report,
    projection: &[f64],
) -> Result<bool> {
    let plan = if projection.is_empty() {
        Plan::create(b, m, obs, req)?
    } else {
        Plan::projected(b, m, obs, req, projection)?
    };
    let p = plan.p();
    let ng = plan.groups.len();
    let n = plan.n();
    if !plan.mask.evidence.is_null() {
        r.put("solvent_factors", &plan.mask.evidence)
    }
    if plan.correction.mode != 0 {
        r.put("intensity_correction", plan.correction.describe())
    }
    r.count("working_observations", plan.n_work());
    if let Some(map) = &plan.links {
        r.count("local_modes_before_constraints", map.inputs.len());
        r.count("local_modes_after_constraints", plan.local_cols());
        r.put("constraints", &plan.exact);
    }
    if plan.restraints.n > 0 {
        r.count("restraint_residuals", plan.restraints.n);
        r.put(
            "initial_restraints",
            plan.restraints
                .evaluate(&plan, &plan.state(&plan.params.start))?
                .report(&plan.restraints),
        );
    }
    r.count("parameters", p);
    r.count("domains", plan.fractions.len());
    r.count("unique_reflections", n);
    r.count("active_sites", plan.active.len());
    r.count("fixed_sites", plan.sites.len() - plan.active.len());
    r.put("workload",json!({"dense_jacobian_bytes":ng*p*8,"packed_normal_bytes":4*p*(p+1),
        "atomic_terms_bytes":n*plan.active.len()*plan.nsym*16,
        "symmetry_operations":plan.operations,"evaluated_operations":plan.nsym,"centric_pairs":plan.centric,"cuda_compiled":cfg!(feature="cuda"),
        "preferred_backend":if cfg!(feature="cuda")&&prefer_cuda(&plan,a.session){"cuda"}else{"cpu"},
        "gradient":"analytic","covariance":"FP64 at the accepted parameters"}));
    if plan.projections.iter().any(Option::is_some) {
        r.put("site_symmetry", plan.site_symmetry(m))
    }
    for warning in &plan.warnings {
        r.note(warning.clone())
    }
    if plan.fractions.len() < 2 {
        return Ok(true);
    }
    if plan.fractions.len() > 64 || plan.fractions.len().saturating_mul(ng) > 16_000_000 {
        r.note("Large domain design. Use direct fitting with a supplied fraction vector.");
        return Ok(false);
    }
    let mut profile = profile::Profile::evaluate(&plan)?;
    if let Some(curve) = profile.summary.as_object_mut().unwrap().remove("curve") {
        r.put("profile_curve", curve)
    }
    r.put("fraction_profile", profile.summary);
    Ok(profile.fractions.is_some())
}

fn prefer_cuda(plan: &Plan, session: bool) -> bool {
    plan.p() >= 96
        && plan.groups.len() >= 1000
        && (session || plan.p() * plan.groups.len() >= 16_000_000)
}
