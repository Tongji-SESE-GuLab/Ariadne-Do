pub(crate) mod diagnostics;
mod inspect;
pub(crate) mod review;
pub use inspect::run as inspect;
mod evidence;
pub(crate) mod paired;
use crate::{
    files,
    report::{Report, VERSION},
};
use anyhow::Result;
pub use evidence::run as evidence;
use serde_json::{Value, json};
use std::path::Path;

/// A portable decision record is usable after the server's cache is gone.
/// Numerical convergence and scientific review have independent status.
pub fn decision(dir: &Path, out: &Path, job: &Report, calc: &Value) -> Value {
    let s = &calc["summary"];
    let perf = &s["performance"];
    let fitted = s["success"].as_bool().unwrap_or(false);
    let rank = s["jacobian_rank"].as_u64();
    let p = s["n_parameters"].as_u64();
    let unidentifiable = s["identifiable"] == false || rank.zip(p).is_some_and(|(r, n)| r < n);
    let counts = job.data.get("post_check").map(|p| &p["counts"]);
    let diagnostic_count = job
        .data
        .get("post_check")
        .and_then(|d| d["diagnostic_count"].as_u64());
    let mut flags = Vec::new();
    if job
        .data
        .get("reflection_counts")
        .is_some_and(|v| v["inconsistent_deposit"] == true)
    {
        flags.push("inconsistent_deposited_reflection_counts")
    }
    if job
        .data
        .get("publication")
        .is_some_and(|v| v["max_line_width"].as_u64().unwrap_or(0) > 80)
    {
        flags.push("review_long_cif_lines")
    }
    if job
        .data
        .get("inversion_candidates")
        .is_some_and(|lst| lst.as_array().is_some_and(|v| !v.is_empty()))
    {
        flags.push("review_inversion_symmetry")
    }
    if diagnostic_count.is_some_and(|n| n > 0) {
        flags.push("review_ariadne_diagnostics")
    }
    if !fitted {
        flags.push("optimizer_unresolved")
    }
    let restraint = s["restraint_statistics"]["max_abs_z"].as_f64();
    if restraint.is_some_and(|v| v > 3.) {
        flags.push("restraint_above_3su")
    }
    if s["diffraction_jacobian_rank"]
        .as_u64()
        .zip(rank)
        .is_some_and(|(d, r)| d < r)
    {
        flags.push("rank_supported_by_restraints")
    }
    if unidentifiable {
        flags.push("rank_deficient")
    }
    if s["domain_fraction_status"]
        .as_array()
        .is_some_and(|v| v.iter().any(|x| x == "boundary" || x == "unidentifiable"))
    {
        flags.push("fraction_not_estimable");
    }
    if job.data.get("measurement_treatment").is_some_and(|v| {
        v["unmatched_omit_indices"]
            .as_array()
            .is_some_and(|l| !l.is_empty())
    }) {
        flags.push("unmatched_omit_indices")
    }
    if s["solvent_factors"]["missing_work"]
        .as_u64()
        .is_some_and(|n| n > 0)
    {
        flags.push("missing_solvent_factors")
    }
    if s["solvent_factors"].is_object()
        && s["scores"]["audit"]["groups"]
            .as_u64()
            .is_some_and(|n| n > 0)
    {
        flags.push("verify_mask_derived_from_work_only")
    }
    if job
        .metrics
        .get("shelx_control_review_count")
        .is_some_and(|v| *v > 0.)
    {
        flags.push("review_shelx_translation")
    }
    if job
        .metrics
        .get("hydrogen_review_count")
        .is_some_and(|v| *v > 0.)
    {
        flags.push("hydrogen_assignment")
    }
    if job.error {
        flags.push("postcheck_error")
    } else if counts.is_none() {
        flags.push("validation_not_run")
    } else if counts
        .is_some_and(|c| c["A"].as_u64().unwrap_or(0) + c["B"].as_u64().unwrap_or(0) > 0)
    {
        flags.push("review_A_B_alerts")
    }
    let g = job.metrics.get("recomputed_GooF_sigma");
    if g.is_some_and(|&x| !(0.5..=2.).contains(&x)) {
        flags.push("review_sigma_residual_scale")
    }
    if s["weighting"]["GooF"]
        .as_f64()
        .is_some_and(|v| !(0.5..=2.).contains(&v))
    {
        flags.push("review_empirical_residual_scale")
    }
    let mut span = Vec::new();
    let mut converged = 0usize;
    if let Some(trials) = perf["starts"].as_array() {
        let good: Vec<_> = trials.iter().filter(|v| v["success"] == true).collect();
        converged = good.len();
        if good.len() < trials.len() {
            flags.push("start_failed")
        }
        if good.len() > 1
            && let Some(f) = s["domain_fractions"].as_array()
        {
            for j in 0..f.len() {
                let iter = good.iter().filter_map(|v| v["final_fractions"][j].as_f64());
                let lo = iter.clone().fold(f64::INFINITY, f64::min);
                let hi = iter.fold(f64::NEG_INFINITY, f64::max);
                span.push(hi - lo);
            }
            if span.iter().enumerate().any(|(i, d)| {
                s["domain_fraction_standard_uncertainties"][i]
                    .as_f64()
                    .is_some_and(|su| *d > 3. * su)
            }) {
                flags.push("start_dependence_above_3su");
            }
        }
    }
    let mut actions = Vec::new();
    let mut query = |topic: &str| {
        actions.push(json!({"tool":"ariadne_evidence","arguments":{"path":out,"topic":topic}}))
    };
    if dir.join("modes.json").is_file() {
        query("modes")
    }
    if dir.join("observations.csv").is_file() {
        query("diagnostics");
        query("observations")
    }
    if dir.join("hydrogen.json").is_file() {
        query("hydrogen")
    }
    if job.data.contains_key("twin_model") || job.data.contains_key("observed_twin_laws") {
        query("orientation")
    }
    if dir.join("shelx-translation.json").is_file() {
        query("instructions")
    }
    if dir.join("chemical.json").is_file() {
        query("chemical")
    }
    if dir.join("publication.cif").is_file() {
        query("publication")
    }
    if job.data.contains_key("inversion_candidates") {
        query("symmetry")
    }
    if counts.is_some() {
        query("review");
        query("alerts")
    }
    if converged > 1 {
        query("starts")
    }
    if job.data.contains_key("reference_agreement") {
        query("comparison")
    }
    let mut card = json!({
        "schema":"ariadne.job/1","version":VERSION,
        "engine":calc["engine"],"backend":s["numeric_backend"],"converged":fitted,"optimizer_message":s["message"],
        "review":if flags.is_empty(){"complete"}else{"inspect"},"review_flags":flags,
        "weighting":s["weighting"],"selected_start":perf["selected_start"],"strategy":perf["strategy"],"objective":s["objective"],"parameters":p,"rank":rank,
        "solvent_factors":s["solvent_factors"],
        "intensity_correction":s["intensity_correction"],
        "domain_fractions":s["domain_fraction_estimates"],"fraction_status":s["domain_fraction_status"],
        "fraction_su":s["domain_fraction_standard_uncertainties"],
        "converged_starts":perf["starts"].is_array().then_some(converged),"fraction_range_across_converged_starts":span,
        "reflection_counts":job.data.get("reflection_counts"),"role_counts":job.data.get("observation_roles"),"orientation_pairs":job.metrics.get("orientation_pairs"),"R1_work":job.metrics.get("recomputed_R1_all"),
        "R1_free":job.data.get("residuals_audit").and_then(|v|v.get("R1_all")),
        "R1_gt":job.metrics.get("recomputed_R1_gt"),"wR2_sigma":job.metrics.get("recomputed_wR2_sigma"),
        "GooF_sigma":g,"validation_counts":counts,"diagnostic_count":diagnostic_count,"alert_source":job.info.get("validation_engine"),
        "residuals":job.data.get("residual_summary"),"partition":job.data.get("partition"),
        "agreement":job.data.get("reference_agreement"),
        "evidence":{"model":"analysis.cif","residuals":"observations.csv","validation":job.info.get("validation"),
            "covariance":job.info.get("covariance"),"fit":"result.json"},
        "next":actions
    });
    if let Some(t) = job.data.get("triage") {
        card["triage"] = t.clone()
    }
    if !s["gaussian_observations"].is_null() {
        card["gaussian_observations"] = s["gaussian_observations"].clone();
        card["scores"] = s["scores"].clone();
        card["evidence"]["modes"] = json!("modes.json");
        if s["gaussian_observations"]["hklf5_totals"] == false {
            card["evidence"]["residuals"] = json!("modes.json")
        }
    }
    if let Some(h) = job.data.get("hydrogen") {
        card["hydrogen"] = json!({"mode":h["mode"],"added":h["new_hydrogen_sites"],"review":h["review"],"file":"hydrogen.json"});
    }
    if let Some(model) = job.data.get("twin_model") {
        card["twin_model"] = model.clone();
        if model["inversion_pair"] == true {
            card["inversion_fraction"] = json!({"value":s["domain_fraction_estimates"][1],"su":s["domain_fraction_standard_uncertainties"][1],"status":s["domain_fraction_status"][1]});
        }
    }
    for (key, file) in [
        ("publication", "publication.cif"),
        ("measurement_history", "measurement-history.json"),
        ("solvent", "solvent.fab"),
        ("chemical", "chemical.json"),
        ("weighting", "weighting.json"),
        ("instructions", "shelx-translation.json"),
        ("request", "request.json"),
        ("replay", "replay.json"),
        ("scattering", "scattering.json"),
    ] {
        if dir.join(file).is_file() {
            card["evidence"][key] = json!(file)
        }
    }
    if let Some(table) = job.data.get("publication") {
        card["publication"] = table.clone()
    }
    if let Some(items) = job.data.get("inversion_candidates")
        && let Some(v) = items.get(0)
    {
        let ext = &v["extinction_test"];
        card["inversion_test"] = json!({"group":v["group"],"type":v["position_test"],"rms_A":v["rms_A"],"max_A":v["max_A"],
            "origin_shift":v["origin_shift_add_to_input"],"extinctions":ext["status"],"strong_violations":ext["above_5sigma"],"tested":ext["new_absences_measured"]});
    }
    card["diffraction_rank"] = s["diffraction_jacobian_rank"].clone();
    card["restraint_count"] = s["metrics"]["restraint_residual_count"].clone();
    card["largest_restraint_z"] = json!(restraint);
    card["eliminated_parameters"] = s["eliminated_parameters"].clone();
    card["wR2_work"] = s["metrics"]["wr2"].clone();
    card["GooF_work"] = s["metrics"]["gof"].clone();
    card
}

pub fn record(dir: &Path, out: &Path, job: &mut Report) -> Result<()> {
    let Some(calc) = job.data.get("calculation") else {
        return Ok(());
    };
    let mut card = decision(dir, out, job, calc);
    let saved = calc["summary"]["performance"].clone();
    job.put("decision", &card);
    card["performance"] = saved;
    card["job_timing_ms"] = job
        .data
        .get("job_timing_ms")
        .cloned()
        .unwrap_or(Value::Null);
    files::save(&dir.join("agent.json"), serde_json::to_vec_pretty(&card)?)
}
