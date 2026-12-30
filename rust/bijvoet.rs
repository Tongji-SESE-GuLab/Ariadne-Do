//! Hooft, Straver & Spek, J. Appl. Cryst. 41, 96 (2008),
//! doi:10.1107/S0021889807059870.  Dobs = (1 - 2 y) Dcalc + error.
//! Use intensities and independent calculated single-crystal F, never FCF
//! predictions already mixed by a refined inversion parameter.
use crate::{
    cif::{Block, su},
    diffraction::{Calc, Scatter},
    lattice::*,
    model::Model,
    options::Args,
    reflection::Data,
    report::Report,
    validation::grade,
};
use anyhow::{Result, ensure};
use serde_json::{Value, json};
use std::{collections::BTreeMap, f64::consts::PI};

#[derive(Clone, Copy)]
struct Difference {
    z: f64,
    e: f64,
}
#[derive(Clone, Copy)]
struct Fit {
    slope: f64,
    scale: f64,
    nu: usize,
    score: f64,
}
fn probabilities<const N: usize>(log: [f64; N]) -> [f64; N] {
    let peak = log.into_iter().fold(f64::NEG_INFINITY, f64::max);
    let weights = log.map(|x| (x - peak).exp());
    let sum = weights.iter().sum::<f64>();
    weights.map(|p| p / sum)
}
fn log_likelihood(v: &[Difference], slope: f64, scale: f64, nu: usize) -> f64 {
    if nu == 0 {
        return -0.5
            * v.iter()
                .map(|x| ((x.z - slope * x.e) / scale).powi(2))
                .sum::<f64>()
            - v.len() as f64 * (scale.ln() + 0.5 * (2. * PI).ln());
    }
    let n = nu as f64;
    // Even degrees of freedom give a compact exact gamma recurrence.
    let mut log = 0.5 * PI.ln();
    for i in 0..nu / 2 {
        log += (i as f64 + 0.5).ln();
        if i > 0 {
            log -= (i as f64).ln()
        }
    }
    let a = v
        .iter()
        .map(|x| (((x.z - slope * x.e) / scale).powi(2) / n).ln_1p())
        .sum::<f64>();
    (log - scale.ln() - 0.5 * (n * PI).ln()) * v.len() as f64 - 0.5 * (1. + n) * a
}
fn robust(v: &[Difference], slope: f64, rms: f64) -> Fit {
    let fixed = |s, d| Fit {
        slope,
        scale: s,
        nu: 0,
        score: log_likelihood(v, slope, s, d),
    };
    if v.len() < 10 || rms < 1e-4 {
        return fixed(1., 0);
    }
    let mut best = fixed(rms, 0);
    for nu in [2, 4, 6, 8, 12, 16, 20, 30, 50, 100] {
        let n = nu as f64;
        let (mut s, mut t) = (slope, rms);
        for _ in 0..60 {
            let (mut xx, mut xy, mut yy) = (0., 0., 0.);
            for x in v {
                let w = (n + 1.) / (n + ((x.z - s * x.e) / t).powi(2));
                xx += w * x.e * x.e;
                xy += w * x.e * x.z;
                yy += w * x.z * x.z;
            }
            let a = xy / xx;
            let d = ((yy - xy * a).max(0.) / v.len() as f64).sqrt().max(1e-5);
            let converged = (s - a).abs() < 1e-9 && (d - t).abs() < 1e-8 * t;
            s = a;
            t = d;
            if converged {
                break;
            }
        }
        let score = log_likelihood(v, s, t, nu);
        if score > best.score {
            best = Fit {
                slope: s,
                scale: t,
                nu,
                score,
            }
        }
    }
    best
}
fn estimate(v: &[Difference]) -> Option<Value> {
    let xx = v.iter().map(|x| x.e * x.e).sum::<f64>();
    if v.len() < 2 || xx < 1e-10 || !xx.is_finite() {
        return None;
    }
    let xy = v.iter().map(|x| x.e * x.z).sum::<f64>();
    let slope = xy / xx;
    let rms =
        (v.iter().map(|x| (x.z - slope * x.e).powi(2)).sum::<f64>() / (v.len() - 1) as f64).sqrt();
    let fit = robust(v, slope, rms);
    let nu = fit.nu as f64;
    let info = if fit.nu == 0 {
        xx
    } else {
        v.iter()
            .map(|x| {
                let r2 = ((x.z - fit.slope * x.e) / fit.scale).powi(2);
                x.e * x.e * (nu + 1.) * (nu - r2) / (nu + r2).powi(2)
            })
            .sum()
    };
    let sigma = (info > 0.).then(|| 0.5 * fit.scale / info.sqrt());
    let [a, b, c] = [1., 0., -1.].map(|s| log_likelihood(v, s, fit.scale, fit.nu));
    let pair = probabilities([a, c]);
    let triple = probabilities([a, b, c]);
    let raw = [1., 0., -1.].map(|s| -0.5 * xx * (s - slope).powi(2));
    let raw2 = probabilities([raw[0], raw[2]]);
    let raw3 = probabilities(raw);
    Some(json!({
        "n_pairs":v.len(),"method":"Bijvoet intensity differences, calculated from the atomic model",
        "gaussian":{"y":0.5*(1.-slope),"su":0.5/xx.sqrt(),"rms_z":rms,
            "P2":raw2,"P3":raw3,"variance":"as supplied"},
        "robust":{"y":0.5*(1.-fit.slope),"su":sigma,"sigma_scale":fit.scale,
            "likelihood":if fit.nu==0{"normal"}else{"Student t"},"df":(fit.nu!=0).then_some(fit.nu),
            "uncertainty":"observed curvature conditional on scale and tail model",
            "P2":pair,"P3":triple},
        "hypotheses":{"P2":["reported","inverted"],"P3":["reported","racemic_twin","inverted"],"prior":"equal"}
    }))
}
pub fn analyze(m: &Model, b: &Block, calc: &Calc, r: &mut Report, full: bool, isolated: bool) {
    if m.ops.iter().any(|x| x.rot == -IM::identity()) {
        r.info("absolute_structure", "centrosymmetric");
        return;
    }
    let mut factors = BTreeMap::<H, [f64; 3]>::new();
    for (o, f) in calc.obs.iter().zip(&calc.coeff) {
        if !(o.sig > 0. && o.sig.is_finite()) || !o.work() || extinct(&m.ops, o.h) {
            continue;
        }
        let k = canonical(&m.ops, o.h, false);
        let v = factors.entry(k).or_default();
        let w = o.sig.powi(-2);
        v[0] += o.i * w;
        v[1] += f.norm_sqr() * w;
        v[2] += w
    }
    let mut pairs = Vec::new();
    let mut sxx = 0.;
    let mut sxy = 0.;
    let mut differences = Vec::new();
    let mut details = Vec::new();
    let scale = calc.absolute_scale.unwrap_or(calc.scale).powi(2);
    let mixed = !isolated && r.info.get("refinement_hklf").is_some_and(|v| v == "5");
    for (&h, &[a, x, w]) in &factors {
        let k = canonical(&m.ops, h.map(|x| -x), false);
        if k <= h {
            continue;
        }
        let Some(&[b, y, v]) = factors.get(&k) else {
            continue;
        };
        let (a, b, x, y) = (a / w, b / v, x / w, y / v);
        let sigma_d = (1. / w + 1. / v).sqrt();
        if !sigma_d.is_finite() || sigma_d <= 0. || x + y <= 1e-12 {
            continue;
        }
        differences.push(Difference {
            z: (a - b) / sigma_d,
            e: scale * (x - y) / sigma_d,
        });
        if full {
            details.push(json!({"plus":h,"minus":k,"Dobs":a-b,"Dcalc":scale*(x-y),"sigma":sigma_d}))
        }
        if a + b <= 3. * sigma_d {
            continue;
        }
        let qobs = (a - b) / (a + b);
        let qcalc = (x - y) / (x + y);
        let sigma = 2. * (b * b / w + a * a / v).sqrt() / (a + b).powi(2);
        if !sigma.is_finite() || sigma <= 1e-12 {
            continue;
        }
        pairs.push((h, k, qobs, qcalc, sigma));
        sxx += (qcalc / sigma).powi(2);
        sxy += qobs * qcalc / sigma.powi(2);
    }
    r.count("absolute_difference_pairs", differences.len());
    r.count("absolute_quotient_pairs", pairs.len());
    let coverage = r.metrics.get("Bijvoet_pair_coverage").copied();
    if let Some(mut result) = estimate(&differences) {
        let x = b.num("refine_ls_abs_structure_flack");
        let sx = su(b.get("refine_ls_abs_structure_flack"));
        let y = result["robust"]["y"].as_f64().unwrap_or(f64::NAN);
        let sy = result["robust"]["su"].as_f64().unwrap_or(f64::INFINITY);
        let delta = (x - y).abs();
        result["I_scale"] = json!(scale);
        result["reported_Flack_x"] = json!(x);
        result["difference_from_Flack"] = json!(delta);
        result["pair_coverage"] = json!(coverage);
        result["observations"] = json!(if mixed {
            "FCF terminal indices, includes unresolved overlaps"
        } else if isolated {
            "HKLF5 single-contribution groups, domain scales from isolated reflections"
        } else {
            "independent intensities"
        });
        if mixed {
            for key in ["gaussian", "robust"] {
                for field in ["P2", "P3", "su"] {
                    result[key].as_object_mut().unwrap().remove(field);
                }
            }
            result.as_object_mut().unwrap().remove("hypotheses");
            r.info("absolute_structure", "mixed FCF indices, diagnostic only");
            r.metric("FCF_overlap_diagnostic_y", y);
        } else {
            r.metric("Hooft_y", y);
            r.metric("Hooft_y_su", sy);
            r.metric(
                "Hooft_y_gaussian",
                result["gaussian"]["y"].as_f64().unwrap_or(f64::NAN),
            );
        }
        if !isolated
            && differences.len() >= 10
            && delta > 0.1
            && (mixed && !r.scientific() || !mixed && coverage.is_some_and(|p| p >= 0.8))
        {
            let weak = mixed
                || !sx.is_finite()
                || delta <= 3. * sx.hypot(sy)
                || r.info.contains_key("refinement_twin");
            let level = if weak {
                'G'
            } else {
                grade(delta, [0.1, 0.2, 0.3])
            };
            r.plat(
                916,
                level,
                format!(
                    "Difference between Bijvoet y and reported Flack x = {delta:.2}{}",
                    if mixed { " (overlap diagnostic)" } else { "" }
                ),
            );
            r.evidence(result.clone());
        }
        r.put(
            if mixed {
                "overlap_difference_diagnostic"
            } else {
                "hooft"
            },
            result,
        )
    }
    if full {
        r.put("bijvoet_differences", details)
    }
    if mixed {
        return;
    }
    if pairs.len() < 2 || sxx < 1e-9 {
        r.info("absolute_structure", "insufficient quotient information");
        return;
    }
    let slope = sxy / sxx;
    let chi = pairs
        .iter()
        .map(|v| ((v.2 - slope * v.3) / v.4).powi(2))
        .sum::<f64>()
        / (pairs.len() - 1) as f64;
    let x = (1. - slope) / 2.;
    let esd = 0.5 * (chi.max(1.) / sxx).sqrt();
    r.metric("quotient_x", x);
    r.metric("quotient_x_su", esd);
    r.metric("quotient_reduced_chi2", chi);
    let p = probabilities([0., 0.5, 1.].map(|beta| -0.5 * ((x - beta) / esd).powi(2)));
    r.put("absolute_hypotheses",json!({"model":"Gaussian quotient fit, equal priors","probabilities":{"reported":p[0],"racemic_twin":p[1],"inverted":p[2]}}));
    if full {
        r.put("bijvoet_quotients",pairs.iter().map(|(h,k,q,calc,s)|json!({"plus":h,"minus":k,"observed":q,"calculated":calc,"sigma":s})).collect::<Vec<_>>())
    }
}
/// A multi-domain HKLF5 observation is a single measured total. Use only
/// singleton groups. Estimate one nuisance intensity scale per domain.
pub fn isolated(m: &Model, b: &Block, data: &Data, a: &Args, r: &mut Report) -> Result<()> {
    let wl = a
        .wavelength
        .unwrap_or_else(|| b.num("diffrn_radiation_wavelength"));
    let scatter = Scatter::new(m, b, wl, r)?;
    let mut obs = Vec::new();
    let mut width = 0;
    for x in &data.rows {
        width += 1;
        if x.batch > 0 {
            if width == 1 && x.work() && x.sig > 0. && !extinct(&m.ops, x.h) {
                obs.push(x.clone())
            }
            width = 0;
        }
    }
    ensure!(
        !obs.is_empty(),
        "no isolated HKLF5 intensities for Bijvoet analysis"
    );
    let coeff = scatter
        .batch(&obs.iter().map(|o| o.h).collect::<Vec<_>>())
        .into_iter()
        .map(|(x, y)| x + y)
        .collect::<Vec<_>>();
    let mut design = BTreeMap::<i32, (usize, f64, f64)>::new();
    for (o, f) in obs.iter().zip(&coeff) {
        let d = design.entry(o.batch).or_default();
        let x = f.norm_sqr();
        d.0 += 1;
        d.1 += x * o.i;
        d.2 += x * x;
    }
    let mut scales = BTreeMap::new();
    for (id, (n, xy, xx)) in design {
        ensure!(
            n >= 3 && xy > 0. && xx > 0.,
            "insufficient scale information in isolated domain {id}"
        );
        scales.insert(id, xy / xx);
    }
    for o in &mut obs {
        let k = scales[&o.batch];
        o.i /= k;
        o.sig /= k
    }
    r.put("single_domain_scales", scales);
    r.count("isolated_observations", obs.len());
    let calc = Calc {
        obs,
        coeff,
        normal: vec![],
        scale: 1.,
        absolute_scale: Some(1.),
    };
    analyze(m, b, &calc, r, a.full, true);
    Ok(())
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn inversion_and_outlier_resistance() {
        for p in [0., 0.5, 1.] {
            let mut v = (0..500)
                .map(|i| {
                    let e = 4. * (0.731 * i as f64).sin();
                    let z = (1. - 2. * p) * e + (i as f64 * 0.217).cos();
                    Difference { e, z }
                })
                .collect::<Vec<_>>();
            let q = estimate(&v).unwrap();
            assert!((q["gaussian"]["y"].as_f64().unwrap() - p).abs() < 0.005);
            assert!(q["robust"]["P3"][(p * 2.) as usize].as_f64().unwrap() > 0.999);
            v[0] = Difference { e: 12., z: 2000. };
            let q = estimate(&v).unwrap();
            assert!((q["robust"]["y"].as_f64().unwrap() - p).abs() < 0.005);
            assert!((q["gaussian"]["y"].as_f64().unwrap() - p).abs() > 1.);
        }
        assert!(estimate(&[Difference { e: 0., z: 1. }; 20]).is_none());
    }
}
