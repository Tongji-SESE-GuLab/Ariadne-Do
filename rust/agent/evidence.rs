//! Reopen a published job by path. Each query reads a fixed artifact of the
//! job, never a file named by a manifest, report, CIF tag or user reply.
use crate::{
    covariance::Dataset,
    files,
    options::Args,
    report::{Document, Report},
};
use anyhow::{Context, Result, ensure};
use serde_json::{Value, json};
use std::{collections::BTreeMap, path::Path};

pub(super) fn artifact(dir: &Path, name: &str) -> Result<Vec<u8>> {
    let p = dir
        .join(name)
        .canonicalize()
        .with_context(|| format!("missing {name} in this job"))?;
    ensure!(p.starts_with(dir), "job artifact outside the job directory");
    files::bytes(p.to_str().context("non-Unicode path")?)
}

pub fn run(path: &str, a: &Args) -> Result<Report> {
    let dir = Path::new(path).canonicalize()?;
    ensure!(dir.is_dir(), "use the published refinement job directory");
    let mut r = Report::new(path, "", "rust");
    r.info("command", "evidence");
    r.info("topic", &a.topic);
    let manifest: Value = serde_json::from_slice(&artifact(&dir, "manifest.json")?)?;
    ensure!(
        manifest["tool"] == "ariadne-do",
        "expected an Ariadne Do job"
    );
    match a.topic.as_str() {
        "summary" | "starts" | "performance" => {
            let summary: Value = serde_json::from_slice(&artifact(&dir, "agent.json")?)?;
            ensure!(
                summary["schema"] == "ariadne.job/1",
                "unknown job evidence format"
            );
            if a.topic == "summary" {
                let mut card = summary;
                card.as_object_mut().unwrap().remove("performance");
                // Rebase action paths to the directory actually opened.
                if let Some(actions) = card.get_mut("next").and_then(Value::as_array_mut) {
                    actions
                        .retain(|v| v["tool"] == "ariadne_evidence" && v["arguments"].is_object());
                    for action in actions {
                        action["arguments"]["path"] = json!(path);
                    }
                }
                r.put("decision", card);
            } else if a.topic == "starts" {
                r.put("starts", &summary["performance"]["starts"]);
            } else {
                r.put("performance", &summary["performance"])
            }
        }
        "instructions" => {
            let s: Value = serde_json::from_slice(&artifact(&dir, "shelx-translation.json")?)?;
            ensure!(
                s["schema"] == "ariadne.shelx-controls/1",
                "invalid control translation"
            );
            r.put("review", &s["review"]);
            r.put("renamed_sites", &s["renamed_sites"]);
            r.put("translated", &s["translated"]);
            r.put("shelx_translation", s)
        }
        "hydrogen" => {
            let h: Value = serde_json::from_slice(&artifact(&dir, "hydrogen.json")?)?;
            r.put("hydrogen_groups", &h["groups"]);
            r.put("hydrogen", h);
        }
        "chemical" => {
            let c: Value = serde_json::from_slice(&artifact(&dir, "chemical.json")?)?;
            ensure!(
                c["schema"] == "ariadne.refinement-controls/1",
                "unknown refinement control format"
            );
            if let Some(v) = c["restraint_statistics"]["items"].as_array() {
                r.put("restraints", v);
            }
            r.put("chemical", c);
        }
        "orientation" => {
            if manifest["operation"]["twin_model"].is_object() {
                r.put("twin_model", &manifest["operation"]["twin_model"]);
            } else {
                let laws = manifest["operation"]["observed_twin_laws"]
                    .as_array()
                    .context("no paired overlap indices in this job")?;
                r.put("observed_twin_laws", laws);
            }
        }
        "alerts" | "review" | "comparison" | "publication" | "symmetry" => {
            let mut doc: Document =
                serde_json::from_slice(&artifact(&dir, "validation/report.json")?)?;
            ensure!(doc.reports.len() == 1, "expected a single validated model");
            let mut v = doc.reports.remove(0);
            r.block = v.block;
            r.info(
                "alert_source",
                v.info.get("engine").map_or("unknown", String::as_str),
            );
            if a.topic == "review" {
                for k in [
                    "decision",
                    "diagnostics",
                    "calculation",
                    "comparison",
                    "symmetry_code_review",
                    "ariadne_diagnostics",
                ] {
                    if let Some(value) = v.data.remove(k) {
                        r.data.insert(k.into(), value);
                    }
                }
                r.findings = v.findings;
                r.error = v.error;
                r.info(
                    "engine",
                    v.info.get("engine").map_or("unknown", String::as_str),
                );
                r.info("command", "review");
                r.info("job_artifact", "validation/report.json");
                if let Some(guide) = v.info.get("alert_source") {
                    r.info("alert_source", guide)
                }
            } else if a.topic == "publication" {
                let table = v
                    .data
                    .remove("publication")
                    .context("no publication CIF in this job")?;
                r.put("publication", table);
                for k in [
                    "hydrogen_treatment",
                    "reflection_counts",
                    "explicit_scattering",
                    "solvent_factors",
                    "measurement_treatment",
                ] {
                    if let Some(row) = v.data.remove(k) {
                        r.put(k, row)
                    }
                }
            } else if a.topic == "symmetry" {
                for k in [
                    "inversion_candidates",
                    "additional_symmetry",
                    "partial_symmetry",
                    "metric_twin_laws",
                    "symmetry_operations",
                ] {
                    if let Some(row) = v.data.remove(k) {
                        r.put(k, row)
                    }
                }
                for key in [
                    "space_group",
                    "inversion_supergroup",
                    "possible_space_group",
                ] {
                    if let Some(text) = v.info.get(key) {
                        r.info(key, text)
                    }
                }
                r.findings = v
                    .findings
                    .into_iter()
                    .filter(|f| {
                        matches!(
                            f.code.as_str(),
                            "PLAT110" | "PLAT111" | "PLAT112" | "PLAT113"
                        )
                    })
                    .collect();
            } else if a.topic == "comparison" {
                let compare = v
                    .data
                    .remove("comparison")
                    .context("no reference was supplied to this job")?;
                r.put("comparison", compare)
            } else {
                r.findings = v.findings;
                if let Some(d) = v.data.remove("ariadne_diagnostics") {
                    r.put("ariadne_diagnostics", d)
                }
                if let Some(s) = v.data.remove("reference") {
                    r.put("reference", s);
                }
            }
        }
        "diagnostics" => {
            let raw = artifact(&dir, "observations.csv")?;
            let meta: Value = serde_json::from_slice(&artifact(&dir, "experiment.json")?)?;
            let cell = crate::lattice::Cell::new(serde_json::from_value(meta["cell"].clone())?)?;
            r.put(
                "diagnostics",
                super::diagnostics::calculate(std::str::from_utf8(&raw)?, &cell)?,
            );
        }
        "modes" => {
            let summary: Value = serde_json::from_slice(&artifact(&dir, "agent.json")?)?;
            ensure!(
                summary["gaussian_observations"].is_object(),
                "use a joint-refine request for mode diagnostics"
            );
            r.put("gaussian_observations", &summary["gaussian_observations"]);
            r.put("scores", &summary["scores"]);
            crate::gaussian::evidence(&artifact(&dir, "modes.json")?, a, &mut r)?;
        }
        "observations" => {
            let raw = artifact(&dir, "observations.csv")?;
            let csv = std::str::from_utf8(&raw)?;
            observation_rows(csv, a, &mut r)?;
            if manifest["refinement"]["weighting"].is_object() {
                let w: Value = serde_json::from_slice(&artifact(&dir, "weighting.json")?)?;
                ensure!(
                    w["schema"] == "ariadne.joint-weights/1"
                        && w["weighting"] == manifest["refinement"]["weighting"],
                    "weight archive mismatch"
                );
                let weights = w["sqrt_weight"]
                    .as_array()
                    .context("missing frozen weights")?;
                for row in r
                    .data
                    .get_mut("observation_evidence")
                    .unwrap()
                    .as_array_mut()
                    .unwrap()
                {
                    let i = row["group"].as_u64().unwrap() as usize;
                    let factor = weights
                        .get(i - 1)
                        .and_then(Value::as_f64)
                        .context("missing weight for group")?;
                    ensure!(
                        factor.is_finite()
                            && if row["role"] == "work" {
                                factor > 0.
                            } else {
                                factor == 0.
                            },
                        "invalid weight"
                    );
                    row["used_in_fit"] = json!(row["role"] == "work");
                    let z =
                        (row["Iobs"].as_f64().unwrap() - row["Icalc"].as_f64().unwrap()) * factor;
                    row["z_frozen"] = json!(z);
                    row["chi_squared_frozen"] = json!(z * z);
                    row["frozen_sqrt_weight"] = json!(factor);
                }
            }
            if let Some(offset) = manifest["source_lines"]["offset"].as_u64() {
                for obs in r
                    .data
                    .get_mut("observation_evidence")
                    .unwrap()
                    .as_array_mut()
                    .unwrap()
                {
                    for item in obs["components"].as_array_mut().unwrap() {
                        if let Some(i) = item["input_row"].as_u64() {
                            item["source_line"] =
                                json!(i.checked_add(offset).context("line number overflow")?);
                        }
                    }
                }
                r.put("source_lines", &manifest["source_lines"]);
            }
            if manifest["operation"]["measurement_treatment"].is_object() {
                let data: Value =
                    serde_json::from_slice(&artifact(&dir, "measurement-history.json")?)?;
                ensure!(
                    data["schema"] == "ariadne.measurement-history/1",
                    "unknown measurement archive format"
                );
                for obs in r
                    .data
                    .get_mut("observation_evidence")
                    .unwrap()
                    .as_array_mut()
                    .unwrap()
                {
                    let i = obs["group"].as_u64().context("missing group")? as usize;
                    let history = data["groups"]
                        .get(i - 1)
                        .context("missing measurement history")?;
                    ensure!(
                        history["role"] == obs["role"] && history["used_intensity"] == obs["Iobs"],
                        "measurement history differs from observations"
                    );
                    if data["treatment"]["merge"] == true {
                        if let Some(parts) = obs["components"].as_array_mut() {
                            for part in parts {
                                part.as_object_mut().unwrap().remove("input_row");
                                part.as_object_mut().unwrap().remove("source_line");
                                part["merged_index"] = json!(i);
                            }
                        }
                    }
                    obs["measurement_history"] = history.clone();
                }
                r.put("measurement_treatment", &data["treatment"]);
            }
            if let Some(counts) = manifest["operation"].get("reflection_counts") {
                r.put("reflection_counts", counts);
            }
            r.put("source", &manifest["reflections"]);
        }
        "covariance" => {
            let data: Dataset = serde_json::from_slice(&artifact(&dir, "covariance.json")?)?;
            let n = data.values.len();
            ensure!(
                data.schema == "ariadne.physical-covariance/1"
                    && data.basis == "fractional_xyz_cartesian_U"
                    && data.parameters.len() == n
                    && data.lower.len() == n * (n + 1) / 2,
                "invalid physical covariance"
            );
            let idx = |i: usize, j: usize| {
                let k = i.max(j);
                k * (k + 1) / 2 + i.min(j)
            };
            let labels: BTreeMap<_, _> = data
                .parameters
                .iter()
                .enumerate()
                .map(|(i, key)| (key.as_str(), i))
                .collect();
            ensure!(labels.len() == n, "ambiguous covariance labels");
            let mut selected = Vec::new();
            if let Some(text) = &a.parameters {
                for key in text.split(',').map(str::trim) {
                    let &i = labels
                        .get(key)
                        .with_context(|| format!("unknown physical parameter {key}"))?;
                    ensure!(!selected.contains(&i), "duplicate parameter {key}");
                    selected.push(i);
                }
            } else if let Some(text) = &a.atoms {
                for atom in text.split(',').map(str::trim) {
                    let before = selected.len();
                    for (i, key) in data.parameters.iter().enumerate() {
                        if key
                            .rsplit_once('.')
                            .is_some_and(|(s, _)| s.eq_ignore_ascii_case(atom))
                            && !selected.contains(&i)
                        {
                            selected.push(i)
                        }
                    }
                    ensure!(selected.len() > before, "unknown or duplicate atom {atom}")
                }
            } else {
                r.count("parameter_count", n);
                r.put("parameters", data.parameters);
                return Ok(r);
            }
            ensure!(
                selected.len() <= 32,
                "select at most 32 physical parameters per query"
            );
            let mut rows = Vec::new();
            let unavailable = |i: usize| data.unavailable.contains(&data.parameters[i]);
            for &i in &selected {
                let var = data.lower[idx(i, i)];
                ensure!(var.is_finite() && var >= 0., "invalid variance");
                rows.push(json!({"name":data.parameters[i],"value":data.values[i],
                    "status":if unavailable(i){"boundary"}else if var==0.{"fixed"}else{"estimated"},
                    "su":(!unavailable(i)&&var>0.).then(||var.sqrt())}))
            }
            let mut cov = Vec::new();
            let mut cor = Vec::new();
            for &i in &selected {
                let mut cv = Vec::new();
                let mut cr = Vec::new();
                for &j in &selected {
                    let v = data.lower[idx(i, j)];
                    let divisor = (data.lower[idx(i, i)] * data.lower[idx(j, j)]).sqrt();
                    let ok = !unavailable(i) && !unavailable(j);
                    cv.push(ok.then_some(v));
                    cr.push((ok && divisor > 0.).then(|| v / divisor));
                }
                cov.push(cv);
                cor.push(cr);
            }
            r.put(
                "uncertainty",
                json!({"basis":data.basis,"parameters":rows,"covariance":cov,"correlation":cor}),
            );
        }
        _ => anyhow::bail!("unknown evidence topic"),
    }
    Ok(r)
}

// The writer emits only fixed names, numbers, spaces, @ and | in this
// table. Unsupported columns or malformed rows are rejected, never executed.
fn observation_rows(csv: &str, a: &Args, r: &mut Report) -> Result<()> {
    let mut lines = csv.lines();
    let header = lines.next().context("empty observation table")?;
    let base = "observation,h,k,l,domain,contributions,Iobs,sigma,Icalc,z_sigma,role";
    ensure!(
        header == base || header == format!("{base},input_group,input_rows,component_Icalc"),
        "unrecognized observation table"
    );
    let target = if let Some(t) = &a.reflection {
        let v = t
            .split(',')
            .map(|s| s.trim().parse::<i32>())
            .collect::<Result<Vec<_>, _>>()?;
        ensure!(v.len() == 3, "supply h,k,l");
        Some(format!("{} {} {}", v[0], v[1], v[2]))
    } else {
        None
    };
    let mut indices = Vec::new();
    let mut count = 0usize;
    for (i, line) in lines.enumerate() {
        count += 1;
        let mut cols = line.split(',');
        let index = cols.next().context("missing group")?.parse::<usize>()?;
        ensure!(
            index == i + 1,
            "unexpected observation index at line {}",
            i + 2
        );
        if a.group.is_some_and(|g| g != index) {
            continue;
        }
        let parts = cols.nth(4).context("short observation record")?;
        if let Some(h) = &target
            && !parts
                .split('|')
                .any(|s| s.split_once('@').is_some_and(|(t, _)| t == h))
        {
            continue;
        }
        let z = cols
            .nth(3)
            .context("missing standardized residual")?
            .parse::<f64>()?;
        ensure!(z.is_finite(), "invalid standardized residual");
        if z.abs() >= a.min_z {
            indices.push((index, z.abs(), line))
        }
    }
    ensure!(
        a.group.is_none_or(|i| i <= count),
        "observation group outside range 1–{count}"
    );
    indices.sort_unstable_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    r.count("matching_observations", indices.len());
    let mut rows = Vec::new();
    for (i, _, line) in indices.into_iter().take(a.top) {
        let cols = line.split(',').collect::<Vec<_>>();
        ensure!(
            cols.len() == 11 || cols.len() == 14,
            "malformed observation"
        );
        let obs = cols[6].parse::<f64>()?;
        let sigma = cols[7].parse::<f64>()?;
        let calc = cols[8].parse::<f64>()?;
        let z = cols[9].parse::<f64>()?;
        ensure!(
            obs.is_finite() && sigma > 0. && sigma.is_finite() && calc.is_finite(),
            "invalid intensity or uncertainty"
        );
        let source = cols
            .get(12)
            .map(|s| {
                s.split('|')
                    .map(str::parse::<usize>)
                    .collect::<Result<Vec<_>, _>>()
            })
            .transpose()?;
        let pred = cols
            .get(13)
            .filter(|x| !x.is_empty())
            .map(|s| {
                s.split('|')
                    .map(str::parse::<f64>)
                    .collect::<Result<Vec<_>, _>>()
            })
            .transpose()?;
        let mut parts = Vec::new();
        for (j, part) in cols[5].split('|').enumerate() {
            let (h, d) = part.split_once('@').context("invalid indexed component")?;
            let h = h
                .split_whitespace()
                .map(str::parse::<i32>)
                .collect::<Result<Vec<_>, _>>()?;
            ensure!(h.len() == 3, "invalid Miller index");
            parts.push(json!({"hkl":h,"domain":d.parse::<usize>()?,
                "input_row":source.as_ref().and_then(|v|v.get(j)),
                "predicted_intensity":pred.as_ref().and_then(|v|v.get(j))}));
        }
        ensure!(
            source.is_none_or(|v| v.len() == parts.len())
                && pred.is_none_or(|v| v.len() == parts.len()),
            "component count mismatch"
        );
        rows.push(
            json!({"group":i,"input_group":cols.get(11).map(|s|s.parse::<usize>()).transpose()?,
            "role":cols[10],"Iobs":obs,"sigma":sigma,"Icalc":calc,"z_sigma":z,"chi_squared":z*z,
            "components":parts,"evidence":format!("observations.csv#L{}",i+1)}),
        );
    }
    r.put("observation_evidence", rows);
    r.info("ordering", "descending absolute (Iobs − Icalc) / sigma");
    Ok(())
}
