//! Read-only planning from the same calibrated model and signed groups as
//! refinement. A conditional profile can be computed before phase identity
//! is established. It does not establish it.
use crate::{
    files, formats, jobs, joint, model::Model, options::Args, report::Report, xprep::Experiment,
};
use anyhow::{Context, Result, ensure};
use serde_json::{Value, json};
use std::collections::BTreeMap;
use std::path::Path;

pub fn run(path: &str, a: &Args) -> Result<Report> {
    let mut r = Report::new(path, "", "rust");
    r.info("command", "inspect");
    let mut args = json!({"path":path});
    for (k, s) in [
        ("block", &a.block),
        ("hkl", &a.hkl),
        ("fcf", &a.fcf),
        ("meta", &a.meta),
        ("columns", &a.columns),
        ("dataset", &a.dataset),
        ("free_column", &a.free_column),
        ("rays", &a.rays),
        ("shape", &a.shape),
    ] {
        if let Some(s) = s {
            args[k] = json!(s)
        }
    }
    if let Some(mu) = a.mu {
        args["mu"] = json!(mu)
    }
    if a.integration != "analytical" {
        args["integration"] = json!(a.integration)
    }
    if a.order != 16 {
        args["order"] = json!(a.order)
    }
    if let Some(value) = a.free_value {
        args["free_value"] = json!(value)
    }
    if let Some(size) = a.batch_size {
        args["batch_size"] = json!(size)
    }
    if a.reflection_format != "auto" {
        args["reflection_format"] = json!(a.reflection_format)
    }
    if let Some(w) = a.wavelength {
        args["wavelength"] = json!(w)
    }
    if let Some(h) = a.hklf {
        args["hklf"] = json!(h)
    }
    let mut model = None;
    let mut has_data = a.hkl.is_some() || a.fcf.is_some();
    if has_data
        || matches!(
            files::extension(path).as_str(),
            "cif" | "res" | "ins" | "spf" | "pdb" | "axl"
        )
        || path == "-"
        || files::extension(path) == "json" && crate::xl::looks_like_model(&files::read(path)?)
    {
        let mut blocks = formats::input(path, &files::read(path)?)?;
        blocks.retain(|b| {
            a.block
                .as_ref()
                .is_none_or(|name| name.eq_ignore_ascii_case(&b.name))
                && b.has("atom_site_label")
        });
        if blocks.len() > 1 {
            let names = blocks.iter().map(|b| b.name.as_str()).collect::<Vec<_>>();
            r.put("decision", json!({"status":"select_block","blocks":names}));
            return Ok(r);
        }
        if let Some(b) = blocks.pop() {
            r.block = b.name.clone();
            let m = Model::make(&b, &mut r).context("a complete model is required")?;
            ensure!(
                m.atoms.len() == b.col("atom_site_label").len(),
                "one or more atom rows are invalid"
            );
            r.count(
                "special_positions",
                m.atoms.iter().filter(|a| a.mult != m.ops.len()).count(),
            );
            r.count("sites", m.atoms.len());
            r.count("symmetry_operations", m.ops.len());
            r.put("cell", m.c.p);
            has_data |=
                crate::reflection::Data::has_measurements(&b) || !b.embedded("hkl").is_empty();
            model = Some((b, m));
        }
    }
    if model.is_some() && !has_data {
        let mut companions = Vec::new();
        for suffix in ["fcf", "hkl", "mtz", "HKL", "FCF"] {
            let candidate = Path::new(path).with_extension(suffix);
            if candidate.symlink_metadata().is_ok_and(|m| m.is_file()) {
                let mut call = args.clone();
                call[if suffix.eq_ignore_ascii_case("fcf") {
                    "fcf"
                } else {
                    "hkl"
                }] = json!(candidate);
                companions.push(json!({"tool":"ariadne_inspect","arguments":call}));
            }
        }
        args.as_object_mut().unwrap().remove("meta");
        r.put(
            "decision",
            json!({"status":"model_only","next":{"tool":"ariadne_check","arguments":args},
            "reflection_candidates":companions,"pairing":"explicit paths or CIF data"}),
        );
        return Ok(r);
    }
    let mut exp = Experiment::load(path, a)?;
    crate::xprep::scale(&mut exp, a, &mut r)?;
    if let Some(f) = a.selection {
        args["selection"] = json!(f);
        args["seed"] = json!(a.seed)
    }
    if let Some(f) = a.holdout {
        args["holdout"] = json!(f);
        args["seed"] = json!(a.seed)
    }
    let data = &exp.data;
    let overlap = data.hklf == 5;
    let rows = &data.rows;
    let mut counts = BTreeMap::new();
    let mut contributions = BTreeMap::new();
    let mut width = 0usize;
    let mut negative = 0;
    let mut invalid = 0;
    for o in rows {
        if overlap {
            *contributions
                .entry(o.batch.unsigned_abs())
                .or_insert(0usize) += 1;
        }
        width += 1;
        if !overlap || o.batch > 0 {
            *counts.entry(width).or_insert(0usize) += 1;
            negative += usize::from(o.i < 0.);
            invalid += usize::from(!(o.sig > 0. && o.sig.is_finite()));
            width = 0;
        }
    }
    ensure!(width == 0, "unfinished HKLF5 observation group");
    let n = counts.values().sum::<usize>();
    let domains = contributions.len();
    r.count("contributions", rows.len());
    r.count("observations", n);
    r.count("negative_observations", negative);
    r.count("invalid_uncertainties", invalid);
    r.count("overlap_groups", n - counts.get(&1).copied().unwrap_or(0));
    r.put("experiment", exp.meta.json());
    r.put("observations",json!({"source":data.source,"format":data.format,"hklf":data.hklf,
        "width_histogram":counts,"contributions_by_domain":contributions,"invalid_rows":data.invalid}));
    args["hklf"] = json!(if exp.twin_model.is_some() {
        4
    } else {
        data.hklf
    });
    if let Some(law) = &a.twin_law {
        args["twin_law"] = json!(law)
    } else if exp.twin_model.is_some() {
        args["twin_law"] = json!("reported")
    }
    if let Some(n) = a.twin_domains {
        args["twin_domains"] = json!(n)
    }
    if invalid > 0 || !data.invalid.is_empty() {
        r.put("decision",json!({"status":"review_measurements","invalid_sigmas":invalid,"invalid_rows":data.invalid}));
        return Ok(r);
    }
    if model.is_none() {
        args["full"] = json!(false);
        r.put(
            "decision",
            json!({"status":"reflections_only","next":{"tool":"ariadne_xprep","arguments":args}}),
        );
        return Ok(r);
    }
    for (key, v) in [
        ("merge", a.merge),
        ("omit_absent", a.omit_absent),
        ("shelx_reduction", a.shelx_reduction),
    ] {
        if v {
            args[key] = json!(true)
        }
    }
    if a.friedel == "merge" {
        args["friedel"] = json!(a.friedel)
    }
    if let Some(d) = a.d_min {
        args["d_min"] = json!(d)
    }
    if let Some(d) = a.d_max {
        args["d_max"] = json!(d)
    }
    let reduced;
    let rows = if exp.selection.is_some() || a.merge || a.omit_absent {
        reduced = crate::measurements::prepared(&exp, a, &mut r)?.0;
        r.count(
            "fit_observations",
            reduced.iter().filter(|v| !overlap || v.batch > 0).count(),
        );
        &reduced
    } else {
        rows
    };
    let (b, m) = model.unwrap();
    if overlap && exp.twin_model.is_none() {
        crate::twin::overlaps(&exp.cell, rows, Some(&b), &mut r)
    }
    let mut unmet = Vec::new();
    if !exp.meta.wl.is_some_and(|w| w > 0. && w < 100.) {
        unmet.push("wavelength")
    }
    let mut next = "ariadne_refine";
    let mut backend = "ariadnexl";
    let same_phase;
    {
        ensure!(
            !overlap || contributions.keys().copied().eq(1..=domains as u32),
            "nonconsecutive HKLF5 domain identifiers"
        );
        if let Some(([u, v], source)) = jobs::reported_weights(&b) {
            r.put(
                "reported_weighting",
                json!({"source":source,"a":u,"b":v,"units":"absolute","default_applied":false,
                "refine_option":{"joint_weights":"reported"}}),
            );
        }
        let mut calibrated = jobs::calibrate(&b, &m, &exp, &mut r)?;
        jobs::initialize_adps(&mut calibrated, &m, &a.adp, rows.len(), false, &mut r)?;
        let generated = crate::hydrogen::for_job(&mut calibrated, Some(&b), a, rows, &exp, &mut r)?;
        if let Some(v) = &a.solvent_factors {
            args["solvent_factors"] = json!(v)
        }
        if let Some(v) = &a.solvent_fit {
            args["solvent_fit"] = json!(v)
        }
        if let Some(v) = &a.extinction {
            args["extinction"] = json!(v)
        }
        if let Some(v) = &a.swat {
            args["swat"] = json!(v)
        }
        if a.shelx_controls {
            args["shelx_controls"] = json!(true)
        }
        if a.hydrogen != "input" {
            args["hydrogen"] = json!(a.hydrogen)
        }
        if a.h_sites.is_some() {
            args["h_sites"] = json!(a.h_sites)
        }
        let mut req = json!({"action":if overlap{"joint-refine"}else{"refine"}});
        for (k, file) in [
            ("options", &a.options),
            ("constraints", &a.constraints),
            ("restraints", &a.restraints),
        ] {
            if let Some(file) = file {
                args[k] = json!(file);
                let mut v: Value = serde_json::from_str(&files::read(file)?)?;
                ensure!(
                    if k == "options" {
                        v.is_object()
                    } else {
                        v.is_array()
                    },
                    "invalid {k} JSON"
                );
                if k == "options" && overlap {
                    for field in [
                        "phase_relation",
                        "domain_fractions",
                        "refine_domain_fractions",
                    ] {
                        if let Some(x) = v.as_object_mut().unwrap().remove(field) {
                            req[field] = x
                        }
                    }
                }
                req[k] = v;
            }
        }
        for k in ["options", "constraints", "restraints"] {
            generated.merge(k, &mut req[k])?
        }
        if overlap {
            let start = if let Some(model) = &exp.twin_model {
                model.fractions.clone()
            } else {
                jobs::starting_fractions(&b, domains)
            };
            jobs::configure_joint(&mut req, a, &mut r, domains, start)?;
        } else {
            ensure!(
                !(a.same_phase || a.domain_fractions.is_some()),
                "domain flags require HKLF5"
            );
        }
        same_phase = !overlap || domains == 1 || req["phase_relation"] == "same_phase_supported";
        if !same_phase {
            unmet.push("independent evidence of one shared phase");
        }
        if a.same_phase {
            args["same_phase"] = json!(true)
        }
        r.info("fraction_adjustment_proposed", domains > 1);
        if domains > 1 {
            req["phase_relation"] = json!("same_phase_supported");
            req["refine_domain_fractions"] = json!(true);
            args["refine_fractions"] = json!(true);
        }
        if let Some(f) = req.get("domain_fractions").and_then(Value::as_array) {
            args["domain_fractions"] =
                json!(f.iter().map(Value::to_string).collect::<Vec<_>>().join(","))
        }
        args["adp"] = json!(&a.adp);
        let model = Model::make(&calibrated, &mut Report::default())
            .context("calibration lost the model")?;
        match joint::inspect(&calibrated, &model, rows, &req, a, &mut r) {
            Ok(identified) => {
                backend = "auto";
                args["joint_backend"] = json!("auto");
                if domains > 1 && identified {
                    args["strategy"] = json!("multistart");
                } else if !identified {
                    unmet.push("independent domain contrasts or externally fixed fractions");
                }
            }
            Err(e) => {
                if !e.is::<joint::RequiresXl>() {
                    unmet.push("correct the structural model or refinement controls");
                    next = "ariadne_inspect";
                }
                r.info("native_issue", format!("{e:#}"));
            }
        }
    }
    if next == "ariadne_inspect" {
        backend = "auto";
    }
    if backend == "ariadnexl" && rows.iter().any(|o| !o.work()) {
        next = "ariadne_prepare";
        unmet.push("native refinement support for protected test reflections");
    } else if backend == "ariadnexl" && (a.native_only || jobs::xl_python().is_none()) {
        next = "ariadne_prepare";
        unmet.push("AriadneXL execution for refinement");
    }
    if next == "ariadne_inspect" {
        for k in ["strategy", "refine_fractions", "joint_backend"] {
            args.as_object_mut().unwrap().remove(k);
        }
    } else {
        args["out_dir"] = json!("fit");
    }
    let status = if unmet.is_empty() {
        "ready"
    } else {
        "needs_evidence"
    };
    r.put("decision",json!({"status":status,"backend":backend,"common_phase_confirmed":overlap.then_some(same_phase),
        "requires":unmet,"next":{"tool":next,"arguments":args,"new_directory_required":next!="ariadne_inspect"}}));
    Ok(r)
}
