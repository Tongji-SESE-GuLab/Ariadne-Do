//! Paired predictive comparison. Rebuild families from the measured indices,
//! preserve repeated measurements, and use supplied sigmas for both fits.
//! A weighted work objective cannot be compared across weighting schemes.
use super::evidence::artifact;
use crate::{
    cif,
    lattice::{H, same_ops},
    model::Model,
    options::Args,
    partition::Families,
    report::Report,
};
use anyhow::{Context, Result, bail, ensure};
use serde::Deserialize;
use serde_json::{Value, json};
use std::{
    collections::BTreeMap,
    path::{Path, PathBuf},
};

struct Job {
    dir: PathBuf,
    model: Model,
    card: Value,
    wavelength: f64,
}
impl Job {
    fn load(path: &str) -> Result<Self> {
        let dir = Path::new(path)
            .canonicalize()
            .with_context(|| format!("open job {path}"))?;
        let manifest: Value = serde_json::from_slice(&artifact(&dir, "manifest.json")?)?;
        ensure!(
            manifest["tool"] == "ariadne-do",
            "expected a saved Ariadne Do job"
        );
        let card: Value = serde_json::from_slice(&artifact(&dir, "agent.json")?)?;
        ensure!(card["schema"] == "ariadne.job/1", "unknown job schema");
        let text = String::from_utf8(artifact(&dir, "model.cif")?)?;
        let blocks = cif::parse(&text)?;
        ensure!(blocks.len() == 1, "expected a single starting model");
        let model =
            Model::make(&blocks[0], &mut Report::default()).context("invalid comparison model")?;
        let wavelength = blocks[0].num("diffrn_radiation_wavelength");
        Ok(Self {
            dir,
            card,
            model,
            wavelength,
        })
    }
    fn profile(&self, path: &str) -> Value {
        let d = &self.card;
        json!({"path":path,"parameters":d["parameters"],"rank":d["rank"],"diffraction_rank":d["diffraction_rank"],
            "converged":d["converged"],"backend":d["backend"],"sites":self.model.atoms.len(),
            "review_flags":d["review_flags"],"fractions":d["domain_fractions"],"fraction_su":d["fraction_su"]})
    }
    fn eligible(&self) -> bool {
        let d = &self.card;
        d["converged"] == true
            && d["rank"].is_u64()
            && d["rank"] == d["parameters"]
            && !d["review_flags"].as_array().is_some_and(|v| {
                v.iter()
                    .any(|f| f == "postcheck_error" || f == "fraction_not_estimable")
            })
    }
}
#[derive(Clone, Copy)]
struct Pair {
    group: usize,
    role: &'static str,
    n: usize,
    trial: f64,
    base: f64,
    amplitudes: Option<[f64; 3]>,
}
#[derive(Default)]
struct IntensityScores {
    sum_fo: f64,
    trial: f64,
    base: f64,
    trial_z: Vec<f64>,
    base_z: Vec<f64>,
}
impl IntensityScores {
    fn add(&mut self, p: &Pair) {
        if let Some([fo, trial, base]) = p.amplitudes {
            self.sum_fo += fo;
            self.trial += (fo - trial).abs();
            self.base += (fo - base).abs();
            self.trial_z.push(p.trial.sqrt());
            self.base_z.push(p.base.sqrt());
        }
    }
    fn report(mut self) -> Value {
        let median = |v: &mut [f64]| {
            let n = v.len();
            let i = n / 2;
            let (left, x, _) = v.select_nth_unstable_by(i, f64::total_cmp);
            if left.len() * 2 == n {
                (*x + left.iter().copied().max_by(f64::total_cmp).unwrap()) / 2.
            } else {
                *x
            }
        };
        let r1 = |x: f64| (self.sum_fo > 0.).then(|| x / self.sum_fo);
        json!({"groups":self.trial_z.len(),"trial_R1":r1(self.trial),"reference_R1":r1(self.base),
            "trial_median_abs_z":median(&mut self.trial_z),"reference_median_abs_z":median(&mut self.base_z),
            "definition":"R1 uses sqrt(max(Iobs,0)) and sqrt(sum of predicted contributions), with one term per measured total. Absolute z uses the original sigma."})
    }
}
fn role(s: &str) -> Result<&'static str> {
    match s {
        "work" => Ok("work"),
        "selection" => Ok("selection"),
        "audit" => Ok("audit"),
        "excluded" => Ok("excluded"),
        _ => bail!("unknown role {s}"),
    }
}
fn totals(trial: &Job, base: &Job, sets: &mut Families) -> Result<Vec<Pair>> {
    let table = |job: &Job| -> Result<String> {
        Ok(String::from_utf8(artifact(&job.dir, "observations.csv")?)?)
    };
    let left = table(trial)?;
    let right = table(base)?;
    let mut lhs = left.lines();
    let mut rhs = right.lines();
    ensure!(
        lhs.next() == Some(crate::replay::HEADER) && rhs.next() == Some(crate::replay::HEADER),
        "comparison requires observation and input row identities"
    );
    let mut pairs = Vec::new();
    for (i, line) in lhs.enumerate() {
        let group = i + 1;
        let a = line.split(',').collect::<Vec<_>>();
        let b = rhs
            .next()
            .context("candidate has extra observations")?
            .split(',')
            .collect::<Vec<_>>();
        ensure!(
            a.len() == 14 && b.len() == 14 && a[0].parse::<usize>()? == group,
            "invalid group {group}"
        );
        ensure!(
            a[..8] == b[..8] && a[10..13] == b[10..13],
            "measurement, assignment, partition or input lineage differs at group {group}"
        );
        let mut indices = Vec::<H>::new();
        for part in a[5].split('|') {
            let (idx, k) = part.split_once('@').context("invalid overlap identity")?;
            ensure!(k.parse::<u32>()? > 0, "invalid domain");
            let h = idx
                .split_whitespace()
                .map(str::parse::<i32>)
                .collect::<Result<Vec<_>, _>>()?;
            ensure!(
                h.len() == 3 && h.iter().all(|v| v.unsigned_abs() < 1_000_000),
                "invalid Miller index"
            );
            indices.push([h[0], h[1], h[2]]);
        }
        ensure!(
            indices.last() == Some(&[a[1].parse()?, a[2].parse()?, a[3].parse()?]),
            "terminating HKL mismatch at group {group}"
        );
        sets.push(&trial.model.ops, indices.iter().copied());
        let y = a[6].parse::<f64>()?;
        let sigma = a[7].parse::<f64>()?;
        ensure!(
            sigma > 0. && sigma.is_finite() && y.is_finite(),
            "invalid measurement at group {group}"
        );
        let loss = |cols: &[&str]| -> Result<f64> {
            let calc = cols[8].parse::<f64>()?;
            let z = cols[9].parse::<f64>()?;
            let values = cols[13]
                .split('|')
                .map(str::parse::<f64>)
                .collect::<Result<Vec<_>, _>>()?;
            let sum = values.iter().sum::<f64>();
            ensure!(
                values.len() == indices.len()
                    && values.iter().all(|&v| v.is_finite() && v >= 0.)
                    && (sum - calc).abs() <= 1e-10 * calc.abs() + 1e-12
                    && (y - calc - z * sigma).abs()
                        <= 2e-9 * sigma + 2e-12 + 1e-12 * (y.abs() + calc.abs()),
                "inconsistent calculated intensity or residual at group {group}"
            );
            Ok(((y - sum) / sigma).powi(2))
        };
        pairs.push(Pair {
            group,
            role: role(a[10])?,
            n: 1,
            trial: loss(&a)?,
            base: loss(&b)?,
            amplitudes: Some([
                y.max(0.).sqrt(),
                a[8].parse::<f64>()?.sqrt(),
                b[8].parse::<f64>()?.sqrt(),
            ]),
        });
    }
    ensure!(rhs.next().is_none(), "reference has extra observations");
    Ok(pairs)
}

#[derive(Deserialize, PartialEq)]
struct Design {
    group: usize,
    hkl: Vec<H>,
    coefficients: Vec<f64>,
    domain_ids: Vec<usize>,
    role: String,
    #[serde(rename = "R")]
    r: Vec<Vec<f64>>,
    z: Vec<f64>,
    residual_constant: f64,
    background_rank: usize,
    valid_pixels: Option<usize>,
}
#[derive(Deserialize)]
struct Modes {
    #[serde(flatten)]
    design: Design,
    predicted_components: Vec<f64>,
    predicted_modes: Vec<f64>,
    chi_squared: f64,
}
impl Modes {
    fn loss(&self) -> Result<f64> {
        let d = &self.design;
        ensure!(
            self.predicted_components.len() == d.hkl.len()
                && d.r.len() == d.z.len()
                && self.predicted_modes.len() == d.z.len()
                && d.residual_constant >= 0.,
            "invalid mode dimensions"
        );
        let mut cost = d.residual_constant;
        for ((row, &z), &pred) in d.r.iter().zip(&d.z).zip(&self.predicted_modes) {
            ensure!(row.len() == d.hkl.len(), "invalid projection row");
            let v = row
                .iter()
                .zip(&self.predicted_components)
                .map(|(a, b)| a * b)
                .sum::<f64>();
            ensure!(
                (v - pred).abs() < 1e-10 * (1. + v.abs()),
                "inconsistent projection in group {}",
                d.group
            );
            cost += (v - z).powi(2);
        }
        ensure!(
            (cost - self.chi_squared).abs() < 1e-10 * (1. + cost),
            "inconsistent mode residuals in group {}",
            d.group
        );
        Ok(cost)
    }
}
fn modes(trial: &Job, base: &Job, sets: &mut Families) -> Result<Vec<Pair>> {
    let a = artifact(&trial.dir, "modes.json")?;
    let b = artifact(&base.dir, "modes.json")?;
    type Raw<'a> = Vec<&'a serde_json::value::RawValue>;
    let left: Raw = serde_json::from_slice(&a)?;
    let right: Raw = serde_json::from_slice(&b)?;
    ensure!(
        left.len() == right.len(),
        "different numbers of measured regions"
    );
    left.iter()
        .zip(right)
        .enumerate()
        .map(|(i, (v, w))| {
            let a: Modes = serde_json::from_str(v.get())?;
            let b: Modes = serde_json::from_str(w.get())?;
            let g = &a.design;
            ensure!(
                g.group == i + 1 && *g == b.design,
                "mode design, observations or partition differ at group {}",
                i + 1
            );
            ensure!(
                !g.hkl.is_empty() && g.hkl.iter().flatten().all(|v| v.unsigned_abs() < 1_000_000),
                "invalid measured indices"
            );
            sets.push(&trial.model.ops, g.hkl.iter().copied());
            Ok(Pair {
                group: g.group,
                role: role(&g.role)?,
                n: g.z.len(),
                trial: a.loss()?,
                base: b.loss()?,
                amplitudes: None,
            })
        })
        .collect()
}
#[derive(Default)]
struct Cluster {
    count: usize,
    modes: usize,
    trial: f64,
    base: f64,
    worst: Option<Pair>,
}
impl Cluster {
    fn delta(&self) -> f64 {
        self.trial - self.base
    }
    fn add(&mut self, p: Pair) {
        self.count += 1;
        self.modes += p.n;
        self.trial += p.trial;
        self.base += p.base;
        if self
            .worst
            .is_none_or(|w| (p.trial - p.base).abs() > (w.trial - w.base).abs())
        {
            self.worst = Some(p);
        }
    }
}
fn summarize(set: &BTreeMap<H, Cluster>, top: usize) -> Result<(Value, Vec<Value>)> {
    let n = set.values().map(|x| x.count).sum::<usize>();
    let g = set.len();
    let m = set.values().map(|x| x.modes).sum::<usize>();
    let trial = set.values().map(|x| x.trial).sum::<f64>();
    let base = set.values().map(|x| x.base).sum::<f64>();
    ensure!(
        n > 0 && trial.is_finite() && base.is_finite(),
        "invalid paired costs"
    );
    // Match repeated measurements. CR1 variance for an intercept-only
    // regression of the paired losses, clustered by complete reflection family.
    let delta = set.values().map(Cluster::delta).sum::<f64>();
    let mean = delta / n as f64;
    let se = if g > 1 {
        let ss = set
            .values()
            .map(|x| (x.delta() - x.count as f64 * mean).powi(2))
            .sum::<f64>();
        let value = (ss * g as f64 / (g - 1) as f64).sqrt() / n as f64;
        ensure!(value.is_finite(), "invalid family dispersion");
        Some(value)
    } else {
        None
    };
    // Delete a complete family at a time. The extrema give the full range
    // of paired loss differences under one-family deletion in linear time.
    let extent = if g >= 2 {
        let lo = set
            .values()
            .map(Cluster::delta)
            .fold(f64::INFINITY, f64::min);
        let hi = set
            .values()
            .map(Cluster::delta)
            .fold(f64::NEG_INFINITY, f64::max);
        Some([delta - hi, delta - lo])
    } else {
        None
    };
    let tolerance = 1e-11 * (base + 1.);
    let stable = extent.is_some_and(|[lo, hi]| {
        delta > tolerance && lo > tolerance || delta < -tolerance && hi < -tolerance
    });
    let mut ranked = set.iter().collect::<Vec<_>>();
    ranked.sort_by(|a, b| {
        b.1.delta()
            .abs()
            .total_cmp(&a.1.delta().abs())
            .then(a.0.cmp(b.0))
    });
    let influential = ranked
        .iter()
        .take(top)
        .map(|(h, s)| {
            json!({"family_hkl":h,"groups":s.count,"modes":s.modes,
        "delta_chi_squared":s.delta(),"most_changed_group":s.worst.unwrap().group})
        })
        .collect();
    Ok((
        json!({"groups":n,"modes":m,"families":g,"trial_chi_squared":trial,"reference_chi_squared":base,
        "delta_chi_squared":delta,"log_likelihood_gain":-0.5*delta,"mean_paired_loss_change":mean,
        "family_cluster_se":se,"leave_one_family_out_delta_range":extent,
        "direction_stable_to_one_family_deletion":stable,"families_improved":set.values().filter(|s|s.delta()<0.).count(),
        "families_worse":set.values().filter(|s|s.delta()>0.).count()}),
        influential,
    ))
}

pub fn run(path: &str, a: &Args) -> Result<Report> {
    let reference = a
        .reference
        .as_deref()
        .context("provide --reference BASELINE_JOB")?;
    let trial = Job::load(path)?;
    let base = Job::load(reference)?;
    ensure!(
        same_ops(&trial.model.ops, &base.model.ops)
            && trial.model.c.p == base.model.c.p
            && trial.wavelength == base.wavelength,
        "compare jobs with identical cell, wavelength, basis and crystallographic symmetry"
    );
    let is_modes = trial.card["gaussian_observations"].is_object();
    ensure!(
        is_modes == base.card["gaussian_observations"].is_object(),
        "different observation likelihoods"
    );
    let mut sets = Families::new();
    let pairs = if is_modes {
        modes(&trial, &base, &mut sets)?
    } else {
        totals(&trial, &base, &mut sets)?
    };
    ensure!(!pairs.is_empty(), "no measured groups");
    let mut roles = BTreeMap::new();
    let mut costs = BTreeMap::<&str, BTreeMap<H, Cluster>>::new();
    let mut intensity = BTreeMap::<&str, IntensityScores>::new();
    let mut hidden = 0;
    for (p, h) in pairs.into_iter().zip(sets.representatives()) {
        if p.role == "excluded" {
            continue;
        }
        ensure!(
            roles.insert(h, p.role).is_none_or(|old| old == p.role),
            "reflection family {h:?} crosses roles"
        );
        if p.role == "audit" && !a.show_audit {
            hidden += 1;
            continue;
        }
        if p.amplitudes.is_some() {
            intensity.entry(p.role).or_default().add(&p);
        }
        costs
            .entry(p.role)
            .or_default()
            .entry(h)
            .or_default()
            .add(p);
    }
    ensure!(costs.contains_key("work"), "no work groups");
    let mut scores = json!({});
    let mut r = Report::new(path, "", "rust");
    r.info("command", "compare-fits");
    for (k, set) in costs {
        let (score, top) = summarize(&set, a.top)?;
        scores[k] = score;
        if let Some(s) = intensity.remove(k) {
            scores[k]["intensity"] = s.report();
        }
        r.put(&format!("{k}_families"), top);
    }
    let ready = trial.eligible() && base.eligible();
    let selection = &scores["selection"];
    let (status, preferred) = if !ready {
        ("review_fit", None)
    } else if selection["modes"].as_u64().unwrap_or(0) == 0 {
        ("no_selection", None)
    } else {
        let change = selection["delta_chi_squared"]
            .as_f64()
            .context("invalid selection score")?;
        let tol = 1e-11 * (selection["reference_chi_squared"].as_f64().unwrap_or(0.) + 1.);
        if change.abs() <= tol {
            ("equivalent_predictions", None)
        } else {
            (
                "compared",
                Some(if change < 0. { "trial" } else { "reference" }),
            )
        }
    };
    // A large outlier can improve the mean squared loss while most
    // predictions and the amplitude residual get worse. Expose the
    // discrepancy as a branch for review, keeping the primary score.
    let mut reasons = Vec::new();
    if status != "compared" {
        reasons.push(status)
    } else {
        if selection["direction_stable_to_one_family_deletion"] != true {
            reasons.push("family_influence")
        }
        if selection["families"].as_u64().unwrap_or(0) < 30 {
            reasons.push("few_families")
        }
        let delta = selection["mean_paired_loss_change"].as_f64().unwrap_or(0.);
        if selection["family_cluster_se"]
            .as_f64()
            .is_none_or(|e| delta.abs() <= 1.96 * e)
        {
            reasons.push("within_1.96_cluster_se")
        }
        let intensity = &selection["intensity"];
        if intensity.is_object() {
            for (criterion, issue) in [
                ("R1", "amplitude_conflict"),
                ("median_abs_z", "median_residual_conflict"),
            ] {
                if let (Some(a), Some(b)) = (
                    intensity[format!("trial_{criterion}")].as_f64(),
                    intensity[format!("reference_{criterion}")].as_f64(),
                ) && (a - b) * delta < 0.
                {
                    reasons.push(issue)
                }
            }
        }
    }
    let stable = if reasons.is_empty() { preferred } else { None };
    r.put("decision",json!({"schema":"ariadne.paired-fit/1","status":status,"lower_selection_loss":preferred,"stable_direction":stable,
        "sensitivity_flags":reasons,"stability_screen":"At least 30 families, |mean delta| above 1.96 cluster SE, same sign after any one family deletion and no contradictory R1 or median absolute z when defined.",
        "selection":selection,"audit_groups_withheld":hidden,"audit_in_selection":false,"selection_criterion":"minimum held-out selection chi squared with original measurement variance",
        "trial":trial.profile(path),"reference":base.profile(reference)}));
    r.put("paired_scores", scores);
    r.note("Differences are trial minus reference. Each measured total or calibrated region contributes once. Standard errors cluster all equivalent and overlap-linked measurements.");
    r.note("The split evaluates these fits conditional on the supplied models, hypotheses and calibration. Verify how starting models and profiles were generated.");
    Ok(r)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn unequal_family_sizes() {
        let mut clusters = BTreeMap::<H, Cluster>::new();
        for (i, &(h, d)) in [(1, 2.), (1, 4.), (2, 3.), (3, 7.)].iter().enumerate() {
            clusters.entry([h, 1, 3]).or_default().add(Pair {
                group: i + 1,
                role: "selection",
                n: 1,
                trial: d,
                base: 0.,
                amplitudes: None,
            });
        }
        let (s, t) = summarize(&clusters, 2).unwrap();
        assert_eq!(s["mean_paired_loss_change"], 4.);
        assert!((s["family_cluster_se"].as_f64().unwrap() - 21f64.sqrt() / 4.).abs() < 1e-13);
        assert_eq!(t[0]["most_changed_group"], 4);
    }
}
