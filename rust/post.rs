//! Reconcile the numerical result of AriadneXL with the exact HKL records
//! read by the solver. Preserve raw engine exports next to a separate CIF.
use crate::{
    basis,
    cif::{self, Block},
    engine, files, formats,
    lattice::*,
    options::Args,
    output,
    reflection::{Data, Obs},
    report::Report,
    xprep::Experiment,
};
use anyhow::{Context, Result, ensure};
use serde_json::{Value, json};
use std::{collections::BTreeMap, fmt::Write, path::Path};

fn measured_properties(exp: &Experiment, b: &mut Block, start: Option<&Block>, a: &Args) {
    if let Some(source) = start {
        for (tag, col) in &source.columns {
            if col.len() == 1
                && !source.loops.contains_key(tag)
                && !source.get(tag).is_empty()
                && (tag.starts_with("exptl_crystal_")
                    || tag.starts_with("exptl_absorpt_")
                    || tag.starts_with("cell_measurement_")
                    || tag.starts_with("diffrn_detector")
                    || tag.starts_with("diffrn_source")
                    || tag.starts_with("diffrn_measurement")
                    || a.combine.is_empty()
                        && a.d_min.is_none()
                        && a.d_max.is_none()
                        && (tag.starts_with("diffrn_measured_fraction_")
                            || tag.starts_with("diffrn_reflns_")
                                && (!tag.starts_with("diffrn_reflns_limit_")
                                    || exp.change.is_none()))
                    || matches!(
                        tag.as_str(),
                        "chemical_formula_moiety"
                            | "atom_sites_solution_primary"
                            | "atom_sites_solution_secondary"
                            | "atom_sites_solution_hydrogens"
                            | "diffrn_radiation_source"
                    )
                    || matches!(
                        tag.as_str(),
                        "cell_measurement_temperature"
                            | "diffrn_ambient_temperature"
                            | "chemical_formula_weight"
                            | "diffrn_radiation_type"
                            | "diffrn_radiation_probe"
                            | "diffrn_radiation_monochromator"
                    ))
            {
                b.set(tag, &col[0])
            }
        }
        for (i, k) in CELL_TAGS.iter().enumerate() {
            if (source.num(k) - exp.cell.p[i]).abs() < 1e-9 {
                b.set(k, source.get(k))
            }
        }
        if source.col("atom_site_label") == b.col("atom_site_label") {
            let group = b.loops["atom_site_label"];
            for tag in [
                "atom_site_disorder_assembly",
                "atom_site_disorder_group",
                "atom_site_calc_flag",
            ] {
                if !b.has(tag) && source.same("atom_site_label", tag) {
                    for v in source.col(tag) {
                        b.push(tag, v, group)
                    }
                }
            }
        }
    }
    if let Some(f) = &exp.meta.sum {
        b.set("chemical_formula_sum", f);
        if b.get("chemical_formula_weight").is_empty()
            && let Ok(items) = crate::model::formula(f)
        {
            let mr = items.iter().map(|(k, n)| ELEMENTS[k].mass * n).sum::<f64>();
            b.set("chemical_formula_weight", format!("{mr:.4}"))
        }
    }
    if let Some(w) = exp.meta.wl {
        b.set("diffrn_radiation_wavelength", w)
    }
    if let Some(z) = exp.meta.z {
        b.set("cell_formula_units_Z", z)
    }
    b.set("cell_volume", format!("{:.6}", exp.cell.volume));
}
fn precision(b: &mut Block, uncertainty: &Value) {
    let mut disp = BTreeMap::new();
    let mut conflict = false;
    for i in 0..b.col("atom_site_label").len() {
        let label = b.row("atom_site_label", i).to_owned();
        for (short, suffix) in [
            ("x", "fract_x"),
            ("y", "fract_y"),
            ("z", "fract_z"),
            ("occupancy", "occupancy"),
            ("Uiso", "u_iso_or_equiv"),
        ] {
            let tag = format!("atom_site_{suffix}");
            if let Some(u) = uncertainty[format!("{label}.{short}")].as_f64() {
                let n = b.n(&tag, i);
                if n.is_finite() {
                    b.columns.get_mut(&tag).unwrap()[i] = basis::with_uncertainty(n, u)
                }
            }
        }
        let a = b.n("ariadne_atom_site_f_prime", i);
        let c = b.n("ariadne_atom_site_f_double_prime", i);
        let el = b.row("atom_site_type_symbol", i).to_string();
        if a.is_finite()
            && c.is_finite()
            && let Some(v) = disp.insert(el, (a, c))
            && v != (a, c)
        {
            conflict = true
        }
    }
    if !conflict && !b.has("atom_type_symbol") {
        let group = b.loops.values().max().copied().unwrap_or(0) + 1;
        for (el, (fp, fpp)) in disp {
            b.push("atom_type_symbol", el, group);
            b.push("atom_type_scat_dispersion_real", fp, group);
            b.push("atom_type_scat_dispersion_imag", fpp, group)
        }
    }
}
fn set_metrics(b: &mut Block, summary: &Value, opt: &Value) {
    let metrics = &summary["metrics"];
    for (key, tag) in [
        ("r1_all", "R_factor_all"),
        ("r1_gt", "R_factor_gt"),
        ("wr2", "wR_factor_ref"),
        ("gof", "goodness_of_fit_ref"),
        ("n_parameters", "number_parameters"),
        ("n_work", "number_reflns"),
        ("restraint_residual_count", "number_restraints"),
    ] {
        if let Some(x) = metrics[key].as_f64() {
            b.set(&format!("refine_ls_{tag}"), x)
        }
    }
    if let Some(v) = summary["combined_GooF"].as_f64() {
        b.set("refine_ls_restrained_S_all", v)
    }
    if let Some(v) = summary["n_parameters"].as_u64() {
        b.set("refine_ls_number_parameters", v)
    }
    b.set("refine_ls_structure_factor_coef", "Fsqd");
    b.set("refine_ls_matrix_type", "full");
    if opt.is_object() {
        let a = opt["weight_a"].as_f64().unwrap_or(0.);
        let b0 = opt["weight_b"].as_f64().unwrap_or(0.);
        b.set(
            "refine_ls_weighting_details",
            format!("w=1/[sigma^2^(Fo^2^)+({a}P)^2^+{b0}P] where P=(max(Fo^2^,0)+2Fc^2^)/3"),
        );
        b.set(
            "refine_ls_weighting_scheme",
            if a == 0. && b0 == 0. { "sigma" } else { "calc" },
        )
    }
}
/// Declaration, deposited refinement log and actual objective size are
/// distinct observations. Do not use a reported count to select reflections.
fn reflection_counts(source: &Block, nwork: usize) -> Option<Value> {
    let tag = "refine_ls_number_reflns";
    let x = source.num(tag);
    let declared = (x >= 0. && x.fract() == 0. && x <= usize::MAX as f64).then_some(x as usize);
    let base = source
        .value_lines
        .get("shelx_res_file")
        .copied()
        .unwrap_or(1);
    let mut records = Vec::new();
    for (i, line) in source.embedded("res").lines().enumerate() {
        let w = line.split_ascii_whitespace().collect::<Vec<_>>();
        if w.len() < 7
            || !w[0].eq_ignore_ascii_case("REM")
            || !w[1].eq_ignore_ascii_case("R1")
            || w[2] != "="
            || !cif::number(w[3]).is_finite()
        {
            continue;
        }
        if let [a, b, c, d] = &w[w.len() - 4..]
            && a.eq_ignore_ascii_case("for")
            && b.eq_ignore_ascii_case("all")
            && d.eq_ignore_ascii_case("data")
            && let Ok(n) = c.parse::<usize>()
        {
            records.push(json!({"line":base+i,"reflections":n,"difference_work_minus_log":nwork as i64-n as i64}));
        }
    }
    if declared.is_none() && records.is_empty() {
        return None;
    }
    let conflict = declared.is_some_and(|n| records.iter().any(|v| v["reflections"] != n))
        || records
            .windows(2)
            .any(|p| p[0]["reflections"] != p[1]["reflections"]);
    Some(
        json!({"cif":declared,"cif_line":source.lines.get(tag),"res_R1":records,"work":nwork,
        "difference_work_minus_cif":declared.map(|n|nwork as i64-n as i64),"inconsistent_deposit":conflict}),
    )
}
fn ratios(rows: &[&Obs], pred: &[f64], mask: &[bool]) -> Value {
    let (mut ss, mut ss_o, mut sum, mut dif, mut gt_sum, mut gt_dif) = (0., 0., 0., 0., 0., 0.);
    let (mut n, mut ngt) = (0, 0);
    for ((x, &fc), &use_it) in rows.iter().zip(pred).zip(mask) {
        if !use_it {
            continue;
        }
        let d = (x.fo() - fc.max(0.).sqrt()).abs();
        n += 1;
        sum += x.fo();
        dif += d;
        ss += ((x.i - fc) / x.sig).powi(2);
        ss_o += (x.i / x.sig).powi(2);
        if x.strong(2.) {
            gt_sum += x.fo();
            gt_dif += d;
            ngt += 1
        }
    }
    json!({"n":n,"n_gt":ngt,"R1_all":dif/sum,"R1_gt":gt_dif/gt_sum,"chi2_sigma":ss,"wR2_sigma":(ss/ss_o).sqrt()})
}
fn reflection_file(
    b: &Block,
    rows: &[&Obs],
    pred: &[f64],
    roles: &Value,
    scale: f64,
    multipliers: Option<&[f64]>,
) -> Result<String> {
    let mut header = Block {
        name: b.name.clone(),
        ..Block::default()
    };
    for k in CELL_TAGS {
        header.set(k, b.get(k))
    }
    header.set("shelx_refln_list_code", "4");
    header.set("shelx_F_squared_multiplier", scale);
    if multipliers.is_some() {
        header.set("ariadne_intensity_conversion","Calculated and measured intensities and sigma on the common scale before extinction or diffuse-solvent attenuation. Original readings in observations.csv.")
    }
    let mut text = formats::block_text(&header)?;
    text.push_str("\nloop_\n_refln_index_h\n_refln_index_k\n_refln_index_l\n_refln_F_squared_calc\n_refln_F_squared_meas\n_refln_F_squared_sigma\n_refln_observed_status\n");
    for (i, (x, &fc)) in rows.iter().zip(pred).enumerate() {
        let [h, k, l] = x.h;
        let flag = if roles[i] == "audit" {
            "f"
        } else if roles[i] == "excluded" || roles[i] == "selection" {
            "x"
        } else if x.strong(2.) {
            "o"
        } else {
            "<"
        };
        let m = multipliers.map_or(1., |v| v[i]);
        ensure!(
            m > 0. && m.is_finite(),
            "nonpositive intensity correction for FCF"
        );
        let fc = fc / m;
        writeln!(
            text,
            " {h} {k} {l} {fc:.12} {} {} {flag}",
            x.i / m,
            x.sig / m
        )?
    }
    Ok(text)
}
fn file(dir: &Path, name: &str) -> Result<String> {
    Ok(std::fs::read_to_string(dir.join(name))?)
}
/// Format each measured total once at round-trip precision. Split on group
/// boundaries, so a multi-domain overlap is never divided between workers.
/// The same checked rows feed the summary and the re-openable CSV.
fn observation_table(
    path: &Path,
    cell: &Cell,
    all: &[Obs],
    pred: &[f64],
    roles: &Value,
    components: Option<&[f64]>,
    joint: bool,
    native: bool,
) -> Result<Value> {
    use crate::agent::diagnostics::{Row, summarize};
    use std::io::Write as _;
    ensure!(
        components.is_none_or(|v| v.len() == all.len() && v.iter().all(|x| x.is_finite())),
        "component prediction count or value mismatch"
    );
    let detail = joint || native;
    let mut first = Vec::with_capacity(pred.len() + 1);
    first.push(0);
    for (i, x) in all.iter().enumerate() {
        if joint {
            ensure!(x.batch != 0, "missing domain for contribution {}", i + 1)
        }
        if !joint || x.batch > 0 {
            first.push(i + 1)
        }
    }
    ensure!(
        first.len() == pred.len() + 1 && first.last() == Some(&all.len()),
        "unterminated or missing observation group"
    );
    let workers = std::thread::available_parallelism()
        .map_or(1, usize::from)
        .min(pred.len() / 2048)
        .clamp(1, 4);
    let chunk = pred.len().div_ceil(workers).max(1);
    let emit = |start: usize| -> Result<_> {
        let end = (start + chunk).min(pred.len());
        let mut csv = String::with_capacity(128 * (end - start));
        let mut checked = Vec::with_capacity(end - start);
        for i in start..end {
            let group = i + 1;
            let range = first[i]..first[i + 1];
            let parts = &all[range.clone()];
            let x = parts.last().unwrap();
            let [h, k, l] = x.h;
            let domain = if joint { x.batch as u32 } else { 1 };
            let role = roles[i].as_str().unwrap_or("work");
            let fc = pred[i];
            let z = (x.i - fc) / x.sig;
            let class = if parts.len() > 1 { 0 } else { domain };
            checked.push(Row::new(group, x.h, x.i, x.sig, fc, z, role, class, cell)?);
            write!(csv, "{group},{h},{k},{l},{domain},")?;
            for (j, y) in parts.iter().enumerate() {
                if j != 0 {
                    csv.push('|')
                }
                write!(
                    csv,
                    "{} {} {}@{}",
                    y.h[0],
                    y.h[1],
                    y.h[2],
                    if joint { y.batch.unsigned_abs() } else { 1 }
                )?;
            }
            write!(csv, ",{},{},{fc},{z},{role}", x.i, x.sig)?;
            if detail {
                write!(csv, ",{},", x.group)?;
                for (j, y) in parts.iter().enumerate() {
                    if j != 0 {
                        csv.push('|')
                    }
                    write!(csv, "{}", y.row)?;
                }
                csv.push(',');
                if let Some(v) = components {
                    for (j, n) in v[range].iter().enumerate() {
                        if j != 0 {
                            csv.push('|')
                        }
                        write!(csv, "{n}")?;
                    }
                }
            }
            csv.push('\n');
        }
        Ok((csv, checked))
    };
    let pieces = std::thread::scope(|scope| -> Result<_> {
        let mut jobs = Vec::new();
        for start in (chunk..pred.len()).step_by(chunk) {
            jobs.push(scope.spawn(move || emit(start)))
        }
        let mut pieces = vec![emit(0)?];
        for job in jobs {
            pieces.push(
                job.join()
                    .map_err(|_| anyhow::anyhow!("observations writer panicked"))??,
            );
        }
        Ok(pieces)
    })?;
    let mut rows = Vec::with_capacity(pred.len());
    files::write_new(path, |w| {
        let header = if detail {
            crate::replay::HEADER
        } else {
            "observation,h,k,l,domain,contributions,Iobs,sigma,Icalc,z_sigma,role"
        };
        writeln!(w, "{header}")?;
        for (csv, mut part) in pieces {
            rows.append(&mut part);
            w.write_all(csv.as_bytes())?;
        }
        Ok(())
    })?;
    summarize(&rows)
}

pub struct Native {
    pub multipliers: Option<Vec<f64>>,
    pub covariance: Option<crate::covariance::Dataset>,
    pub calculated: Vec<f64>,
    pub components: Vec<f64>,
    pub roles: Vec<&'static str>,
}
pub fn run(
    dir: &Path,
    a: &Args,
    exp: &Experiment,
    start: Option<&Block>,
    calc: &Value,
    job: &mut Report,
    native: Option<Native>,
    observations: &[Obs],
) -> Result<()> {
    let tmp = dir.join(".post.json");
    let is_native = native.is_some();
    let mut native = native;
    let multipliers = native.as_mut().and_then(|v| v.multipliers.take());
    let (info, dataset, pred, components) = if let Some(v) = native {
        (
            json!({"options":{},"roles":v.roles}),
            v.covariance,
            v.calculated,
            Some(v.components),
        )
    } else {
        if !tmp.is_file() {
            return Ok(());
        }
        let mut info: Value =
            serde_json::from_reader(std::io::BufReader::new(std::fs::File::open(&tmp)?))?;
        std::fs::remove_file(tmp)?;
        let dataset = serde_json::from_value(info["physical_covariance"].take())?;
        let pred = serde_json::from_value(info["calculated"].take())?;
        (info, dataset, pred, None)
    };
    let summary = &calc["summary"];
    let mut b = cif::parse(&file(dir, "refined.cif")?)?.remove(0);
    b.name = if job.block.is_empty() {
        "ariadne_refined".into()
    } else {
        formats::name(&job.block)
    };
    measured_properties(exp, &mut b, start, a);
    precision(&mut b, &info["standard_uncertainties"]);
    if let Some(note) = info["covariance_note"].as_str() {
        job.note(note)
    }
    let mut covariance = None;
    if let Some(raw) = dataset {
        let model = crate::model::Model::make(&b, &mut Report::default())
            .context("invalid model for projected covariance")?;
        let cov = crate::covariance::Physical::new(raw, &model)?;
        cov.annotate(&mut b, &model)?;
        job.info("covariance", "covariance.json");
        job.count("covariance_parameters", cov.dataset.parameters.len());
        covariance = Some(std::sync::Arc::new(cov))
    }
    // A physical marginal and the independent post-check share a
    // validated immutable covariance. Join both before publishing the job.
    std::thread::scope(|scope| -> Result<()> {
        let writer = if let Some(cov) = covariance.as_ref() {
            let handle = std::sync::Arc::clone(cov);
            let write = move || -> Result<()> {
                files::save(
                    &dir.join("covariance.json"),
                    serde_json::to_vec(&handle.dataset)?,
                )
            };
            if cov.dataset.lower.len() > 32768 {
                Some(scope.spawn(write))
            } else {
                write()?;
                None
            }
        } else {
            None
        };
        let result = (|| -> Result<()> {
            let engine = format!(
                "{} {}",
                calc["engine"].as_str().unwrap_or("AriadneXL"),
                calc["version"].as_str().unwrap_or("")
            );
            b.set("computing_structure_refinement", engine.trim());
            let modes = summary["gaussian_observations"]["hklf5_totals"] == false;
            let joint = !modes && exp.data.hklf == 5;
            let (separate, all, diagnostics) = if modes {
                // Whitened modes can have either sign. They are not independent F²
                // measurements and cannot be interpreted as an FCF, R1 or map.
                b.set("refine_ls_matrix_type", "full");
                b.set(
                    "refine_ls_number_parameters",
                    summary["n_parameters"]
                        .as_u64()
                        .context("missing parameter count")?,
                );
                b.set(
                    "refine_ls_number_restraints",
                    summary["metrics"]["restraint_residual_count"]
                        .as_u64()
                        .unwrap_or(0),
                );
                b.set(
                    "ariadne_observation_model",
                    "Gaussian projected intensities",
                );
                b.set(
                    "ariadne_work_modes",
                    summary["scores"]["work"]["compressed_modes"]
                        .as_u64()
                        .unwrap_or_default(),
                );
                b.set(
                    "ariadne_work_chi_squared",
                    summary["scores"]["work"]["chi_squared"]
                        .as_f64()
                        .context("missing work score")?,
                );
                b.set("refine_special_details",format!("Gaussian likelihood on calibrated overlapping components. Domain fractions {}. See observations.json and modes.json for factors, role assignments, predictions and residuals.",summary["domain_fractions"]));
                b.set("iucr_refine_reflections_details","Joint fit to the measured modes after profiling background. Mode chi squared includes residual constants.");
                let counts = ["work", "selection", "audit"]
                    .into_iter()
                    .map(|k| (k, summary["scores"][k]["groups"].clone()))
                    .collect::<BTreeMap<_, _>>();
                job.put("observation_roles", counts);
                job.put("residual_summary", &summary["scores"]);
                (false, Value::Null, summary["scores"].clone())
            } else {
                set_metrics(&mut b, summary, &info["options"]);
                // HKLF5 was fitted from full-precision Gaussian groups. Use exactly those
                // observations, before fixed-width rounding or export-only rescaling.
                let hkl = if joint || is_native {
                    None
                } else {
                    Some(Data::hkl(
                        &file(dir, "data.hkl")?,
                        "data.hkl",
                        Some(exp.data.hklf),
                    )?)
                };
                let allrows = hkl.as_ref().map_or(observations, |h| h.rows.as_slice());
                let rows = allrows
                    .iter()
                    .filter(|x| !joint || x.batch > 0)
                    .collect::<Vec<_>>();
                ensure!(
                    pred.len() == rows.len() && pred.iter().all(|n| n.is_finite() && *n >= 0.),
                    "AriadneXL predicted and observed row count or value mismatch"
                );
                let roles = &info["roles"];
                let work = (0..rows.len())
                    .map(|i| roles[i].as_str().is_none_or(|v| v == "work"))
                    .collect::<Vec<_>>();
                let nwork = work.iter().filter(|x| **x).count();
                if let Some(counts) = start.and_then(|v| reflection_counts(v, nwork)) {
                    if counts["inconsistent_deposit"] == true {
                        job.note("Deposited reflection counts disagree. Compare _refine_ls_number_reflns and the R1 record in the embedded refinement log.");
                    }
                    job.put("reflection_counts", counts);
                }
                let all = ratios(&rows, &pred, &work);
                for key in ["R1_all", "R1_gt", "chi2_sigma", "wR2_sigma"] {
                    if let Some(x) = all[key].as_f64() {
                        job.metric(&format!("recomputed_{key}"), x)
                    }
                }
                if let Some(rs) = roles.as_array() {
                    ensure!(rs.len() == rows.len(), "incorrect role count");
                    for role in ["work", "selection", "audit", "excluded"] {
                        let mask = rs.iter().map(|v| v == role).collect::<Vec<_>>();
                        job.put(&format!("residuals_{role}"), ratios(&rows, &pred, &mask))
                    }
                }
                let diagnostics = observation_table(
                    &dir.join("observations.csv"),
                    &exp.cell,
                    allrows,
                    &pred,
                    roles,
                    components.as_deref(),
                    joint,
                    is_native,
                )?;
                let role_counts = diagnostics["by_role"]
                    .as_array()
                    .context("invalid role summary")?
                    .iter()
                    .filter_map(|v| Some((v["role"].as_str()?, v["n"].as_u64()?)))
                    .collect::<BTreeMap<_, _>>();
                job.put("observation_roles", role_counts);
                job.put("residual_summary", &diagnostics["all"]);
                let mut separate = true;
                if joint || is_native {
                    b.set("refine_ls_number_reflns", nwork);
                    for (key, tag) in [
                        ("R1_all", "R_factor_all"),
                        ("R1_gt", "R_factor_gt"),
                        ("wR2_sigma", "wR_factor_ref"),
                    ] {
                        if let Some(v) = all[key].as_f64() {
                            b.set(&format!("refine_ls_{tag}"), v)
                        }
                    }
                    let df = nwork as f64 - summary["n_parameters"].as_f64().unwrap_or(0.);
                    if df > 0.
                        && let Some(chi) = all["chi2_sigma"].as_f64()
                    {
                        let gof = (chi / df).sqrt();
                        b.set("refine_ls_goodness_of_fit_ref", gof);
                        job.metric("recomputed_GooF_sigma", gof);
                    }
                    if let Some(w) = summary.get("weighting") {
                        let a = w["a"].as_f64().context("missing empirical a")?;
                        let b0 = w["b_measured"].as_f64().context("missing empirical b")?;
                        b.set("refine_ls_weighting_scheme", "calc");
                        b.set("refine_ls_weighting_details",format!("w=1/[sigma^2^(Fo^2^)+({a}P)^2^+{b0}P], P=(max(0,Fo^2^)+2Fc^2^)/3 in measured units. Frozen at the start of the final weight cycle."));
                        for (k, tag) in [("GooF", "goodness_of_fit_ref"), ("wR2", "wR_factor_ref")]
                        {
                            if let Some(x) = w[k].as_f64() {
                                b.set(&format!("refine_ls_{tag}"), x);
                                job.metric(&format!("empirical_{k}"), x)
                            } else {
                                b.columns
                                    .remove(&format!("refine_ls_{tag}").to_ascii_lowercase());
                            }
                        }
                        job.info("weighting", "frozen_weight_IRLS");
                    }
                }
                if let Some(audit) = job.data.get("residuals_audit")
                    && audit["n"].as_u64().unwrap_or(0) > 0
                {
                    b.set(
                        "refine_ls_number_reflns_R_free",
                        audit["n"].as_u64().unwrap(),
                    );
                    if let Some(v) = audit["R1_all"].as_f64() {
                        b.set("refine_ls_R_factor_R_free", v)
                    }
                }
                if joint {
                    separate = false;
                    let fractions = &summary["domain_fractions"];
                    let source = if exp.twin_model.is_some() {
                        "HKLF4 totals with fully overlapping twin domains from the supplied reciprocal matrices"
                    } else {
                        "observed HKLF5 groups"
                    };
                    b.set("refine_special_details",format!("Same-phase joint least squares on {source}. Domain fractions {fractions}. R indices refer to summed predicted contributions."));
                    if let Some(twin) = &exp.twin_model {
                        let g = b.loops.values().max().copied().unwrap_or(0) + 1;
                        for (k, law) in twin.laws.iter().enumerate() {
                            b.push("twin_individual_id", k + 1, g);
                            b.push(
                                "twin_individual_mass_fraction_refined",
                                basis::with_uncertainty(
                                    fractions[k].as_f64().context("invalid domain fraction")?,
                                    summary["domain_fraction_standard_uncertainties"][k]
                                        .as_f64()
                                        .unwrap_or_default(),
                                ),
                                g,
                            );
                            for i in 0..3 {
                                for j in 0..3 {
                                    b.push(
                                        &format!("twin_individual_twin_matrix_{}{}", i + 1, j + 1),
                                        law[(i, j)],
                                        g,
                                    )
                                }
                            }
                        }
                        if twin.evidence["inversion_pair"] == true
                            && summary["domain_fraction_status"][1] == "estimable"
                        {
                            b.set(
                                "refine_ls_abs_structure_Flack",
                                basis::with_uncertainty(
                                    fractions[1].as_f64().unwrap(),
                                    summary["domain_fraction_standard_uncertainties"][1]
                                        .as_f64()
                                        .unwrap(),
                                ),
                            );
                            b.set("refine_ls_abs_structure_details","Full-matrix two-domain inversion refinement against measured intensities.");
                        }
                    }
                    let group = b.loops.values().max().copied().unwrap_or(0) + 1;
                    for (i, v) in fractions
                        .as_array()
                        .context("missing domain fractions")?
                        .iter()
                        .enumerate()
                    {
                        b.push("ariadne_domain_id", i + 1, group);
                        b.push(
                            "ariadne_domain_fraction",
                            basis::with_uncertainty(
                                v.as_f64().unwrap_or_default(),
                                summary["domain_fraction_standard_uncertainties"][i]
                                    .as_f64()
                                    .unwrap_or_default(),
                            ),
                            group,
                        );
                        b.push(
                            "ariadne_domain_status",
                            summary["domain_fraction_status"][i]
                                .as_str()
                                .unwrap_or("unknown"),
                            group,
                        )
                    }
                } else if summary["twin_fractions"]
                    .as_array()
                    .is_some_and(|v| v.len() > 1)
                {
                    separate = false;
                    b.set(
                        "refine_special_details",
                        format!(
                            "Merohedral intensity mixture. Domain fractions {}",
                            summary["twin_fractions"]
                        ),
                    );
                }
                let wl = b.num("diffrn_radiation_wavelength");
                let stol = rows.iter().map(|x| 0.5 / exp.cell.d(x.h));
                for (tag, v) in [
                    ("max", stol.clone().fold(0., f64::max)),
                    ("min", stol.fold(f64::INFINITY, f64::min)),
                ] {
                    let name = format!("diffrn_reflns_theta_{tag}");
                    if wl * v <= 1. && b.get(&name).is_empty() {
                        b.set(&name, (wl * v).asin().to_degrees())
                    }
                }
                if separate {
                    let scale = summary["scale"]
                        .as_f64()
                        .context("missing intensity scale")?;
                    files::save(
                        &dir.join("refined.fcf"),
                        reflection_file(&b, &rows, &pred, roles, scale, multipliers.as_deref())?,
                    )?;
                }
                b.set("reflns_number_total", rows.len());
                b.set(
                    "reflns_number_gt",
                    rows.iter()
                        .zip(&work)
                        .filter(|(x, v)| **v && x.strong(2.))
                        .count(),
                );
                b.set("reflns_threshold_expression", "I>2sigma(I)");
                b.set("iucr_refine_reflections_details",format!("Signed intensities and sigmas in {}. HKLF {}. The table observations.csv lists measured and predicted totals.",if is_native{"observations.csv (full precision)"}else if joint{"observations.json (weighted) and observations.csv"}else{"data.hkl"},exp.data.hklf));
                (separate, all, diagnostics)
            };
            if !b.embedded("fab").is_empty() {
                files::save(
                    &dir.join("solvent.fab"),
                    b.embedded("fab").trim_start_matches('\n'),
                )?;
                job.info("solvent_table", "solvent.fab")
            }
            if a.post_check == "none" {
                let m = crate::model::Model::make(&b, &mut Report::default())
                    .context("missing fitted model")?;
                let g = crate::graph::Graph::configured(&m, &b, a, job)?;
                crate::publication::annotate(&mut b, &m, &g, job)?;
                return files::save(&dir.join("analysis.cif"), formats::block_text(&b)?);
            }
            let mut opts = a.clone();
            opts.covariance = None;
            opts.command = "report".into();
            opts.engine = "native".into();
            opts.mode = a.post_check.clone();
            opts.deep = true;
            opts.files = vec![dir.join("analysis.cif").to_string_lossy().into_owned()];
            opts.fcf = separate.then(|| dir.join("refined.fcf").to_string_lossy().into_owned());
            opts.hkl = (joint && dir.join("data.hkl").is_file())
                .then(|| dir.join("data.hkl").to_string_lossy().into_owned());
            opts.hklf = opts.hkl.is_some().then_some(5);
            opts.columns = None;
            opts.dataset = None;
            opts.reflection_format = "auto".into();
            opts.reference = None;
            opts.block = None;
            opts.out_dir = None;
            opts.map = None;
            opts.fab = None;
            opts.map_type = "difference".into();
            if separate {
                opts.map = Some(dir.join("difference.map"))
            }
            let mut checked = Report::new("analysis.cif", &b.name, "rust");
            checked.info("command", "report");
            let result = engine::with_covariance(
                &mut b,
                &opts,
                &mut checked,
                true,
                covariance,
                Some(&dir.join("publication.cif")),
            );
            let analysis = formats::block_text(&b)?;
            files::save(&dir.join("analysis.cif"), &analysis)?;
            result?;
            // Generated CIF tags and atom rows acquire their final line numbers only
            // during serialization. Anchor native findings to the file we deliver.
            let archived = cif::parse(&analysis)?;
            for f in &mut checked.findings {
                if f.source == "rust" {
                    f.line = None;
                }
            }
            checked.locate(archived.first().context("missing archived model")?);
            let mut doc = crate::report::Document::new(vec![checked]);
            let report = doc.reports.first_mut().context("empty refinement check")?;
            if separate {
                report.info("map", "difference.map")
            }
            ensure!(
                !report.error,
                "post-refinement validation: {}",
                report
                    .findings
                    .last()
                    .map_or("input error", |f| f.message.as_str())
            );
            report.file = "analysis.cif".into();
            for (k, v) in &mut report.info {
                if matches!(
                    k.as_str(),
                    "reflection_source" | "fcf" | "observations_file"
                ) {
                    *v = if joint { "data.hkl" } else { "refined.fcf" }.into()
                }
            }
            for k in ["publication", "inversion_candidates", "hydrogen_treatment"] {
                if let Some(v) = report.data.get(k) {
                    job.put(k, v)
                }
            }
            report.put("diagnostics", diagnostics);
            report.info("refinement", engine);
            report.put("calculation", calc);
            if modes {
                report.put("gaussian_observations", &summary["gaussian_observations"]);
                report.put("scores", &summary["scores"])
            } else {
                report.put("recomputed_intensity_residuals", all)
            }
            for k in [
                "explicit_scattering",
                "reflection_counts",
                "twin_model",
                "hydrogen",
                "shelx_translation",
                "observed_twin_laws",
                "partition",
                "residuals_work",
                "residuals_audit",
                "residuals_excluded",
                "residuals_selection",
            ] {
                if let Some(v) = job.data.get(k) {
                    report.put(k, v)
                }
            }
            if modes {
                report.note("Calibrated Gaussian likelihood. Work, selection and audit scores are independent. Projection matrices and component predictions are in modes.json.")
            } else if exp.twin_model.is_some() {
                report.note("HKLF4 twin contributions are generated from the supplied matrix. One intensity and uncertainty per measured row.")
            } else if joint {
                report.note("For each indexed overlap, R1 uses the square root of the sum of domain intensities. See observations.csv for the contributing indices.")
            }
            for k in ["phase_sites", "phase_trials", "scales"] {
                if let Some(v) = job.data.get(k) {
                    report.put(k, v)
                }
            }
            if let Some(file) = &a.reference {
                let reference = engine::reference(file, a.block.as_deref())?;
                engine::attach(report, &reference)?;
                let mut comparison = report.data["comparison"].clone();
                comparison.as_object_mut().unwrap().remove("entries");
                job.put("reference_agreement", comparison);
            }
            job.info("validation_engine", "rust");
            job.put("post_check",json!({"mode":opts.mode,"counts":report.counts,"diagnostic_count":report.data.get("ariadne_diagnostics").and_then(Value::as_array).map_or(0,Vec::len),"metrics":report.metrics,"report":"validation/report.html"}));
            job.info("validation", "validation/report.html");
            crate::agent::review::annotate(report);
            if let Some(triage) = report.data.get("triage") {
                job.put("triage", triage)
            }
            let mut decision = crate::agent::decision(dir, Path::new("."), job, calc);
            decision.as_object_mut().unwrap().remove("next");
            report.put("decision", decision);
            output::bundle(&doc, &opts, &dir.join("validation"))
        })();
        if let Some(t) = writer {
            t.join()
                .map_err(|_| anyhow::anyhow!("physical covariance writer panicked"))??
        }
        result
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn csv_reopens_with_identical_diagnostics_at_every_overlap_boundary() {
        let temp = tempfile::tempdir().unwrap();
        let cell = Cell::new([9.1, 11., 15., 90., 103.6, 90.]).unwrap();
        let mut all = Vec::new();
        let mut components = Vec::new();
        let mut pred = Vec::new();
        let mut roles = Vec::new();
        for group in 1..=8311 {
            let n = group % 3 + 1;
            let fc = (group as f64).cos().powi(2) * 2.43;
            for j in 0..n {
                let h = [1 + group as i32 % 9, -1 - j as i32, 4];
                all.push(Obs {
                    original: None,
                    h,
                    i: fc - 0.27,
                    sig: 0.23,
                    fc2: None,
                    phase: None,
                    batch: if j + 1 == n { 1 } else { -2 - j as i32 },
                    group,
                    row: all.len() + 2,
                    status: String::new(),
                });
                components.push(fc / n as f64);
            }
            pred.push(fc);
            roles.push(["work", "selection", "audit", "excluded"][group % 4]);
        }
        let path = temp.path().join("observations.csv");
        let roles = json!(roles);
        let d = observation_table(
            &path,
            &cell,
            &all,
            &pred,
            &roles,
            Some(&components),
            true,
            true,
        )
        .unwrap();
        let csv = std::fs::read_to_string(&path).unwrap();
        assert_eq!(
            crate::agent::diagnostics::calculate(&csv, &cell).unwrap(),
            d
        );
        let reopened = crate::replay::data(&csv, "test", Some(5)).unwrap();
        assert_eq!(reopened.rows.len(), all.len());
        for (x, y) in reopened.rows.iter().zip(&all) {
            assert_eq!(
                (x.h, x.i, x.sig, x.batch, x.group, x.row),
                (y.h, y.i, y.sig, y.batch, y.group, y.row)
            );
        }
        let cutoff = temp.path().join("broken.csv");
        all.last_mut().unwrap().batch = -1;
        assert!(observation_table(&cutoff, &cell, &all, &pred, &roles, None, true, false).is_err());
        assert!(!cutoff.exists());
    }
    #[test]
    fn separate_declared_logged_and_working_counts() {
        let text = "data_one\n_refine_ls_number_reflns 830\n_shelx_res_file\n;\nREM R1 = 0.03 for 700 Fo > 4sig(Fo) and 0.04 for all 820 data\n;\n";
        let b = cif::parse(text).unwrap().remove(0);
        let v = reflection_counts(&b, 720).unwrap();
        assert_eq!(v["cif_line"], 2);
        assert_eq!(v["res_R1"][0]["line"], 5);
        assert_eq!(v["res_R1"][0]["difference_work_minus_log"], -100);
        assert_eq!(v["difference_work_minus_cif"], -110);
        assert_eq!(v["inconsistent_deposit"], true);
    }
}
