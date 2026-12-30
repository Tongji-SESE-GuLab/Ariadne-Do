//! Typed, bounded dataflow for MCP clients and reproducible CLI recipes.
//! The same server handles every step. Links can retrieve only identifiers
//! and outputs that an earlier call in this recipe actually produced.
use super::*;
use serde::Deserialize;
use std::collections::{BTreeMap, BTreeSet};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Recipe {
    steps: Vec<Step>,
    #[serde(default)]
    brief: bool,
    #[serde(default)]
    continue_on_error: bool,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Step {
    id: String,
    tool: String,
    #[serde(default)]
    arguments: Map<String, Value>,
    when: Option<Gate>,
    #[serde(default)]
    bindings: BTreeMap<String, Binding>,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Gate {
    step: String,
    state: String,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Binding {
    step: String,
    artifact: String,
}

const STATES: &[&str] = &[
    "success",
    "ready",
    "converged",
    "review",
    "has_alerts",
    "trial_stable",
    "reference_stable",
    "selection_uncertain",
];
const ARTIFACTS: &[&str] = &[
    "result_id",
    "out_dir",
    "output",
    "amplitudes",
    "map",
    "fab",
    "model",
    "refined",
    "validation",
    "covariance",
    "observations",
    "responses",
    "hkl",
    "fcf",
    "experiment",
    "reflections",
    "reflections_all",
    "partition",
    "model_json",
    "refined_json",
    "difference_map",
    "agent",
    "publication",
    "measurement_history",
    "solvent",
    "chemical",
    "weighting",
    "instructions",
    "request",
    "scattering",
    "constraints",
    "restraints",
    "options",
    "modes",
    "gaussian_groups",
    "replay",
    "structure_groups",
];
const COMPACT: &[&str] = &[
    "inspect", "check", "refine", "evidence", "report", "result", "files", "discover", "workflow",
];
pub(super) fn visible(cmd: &str) -> bool {
    COMPACT.contains(&cmd)
}

pub(super) fn steps_schema() -> Value {
    json!({"type":"array","minItems":1,"maxItems":16,
    "items":{"type":"object","required":["id","tool"],"additionalProperties":false,
    "properties":{
        "id":{"type":"string","description":"Unique step name"},
        "tool":{"type":"string","description":"Name returned by ariadne_discover, e.g. ariadne_inspect"},
        "arguments":{"type":"object","description":"Tool arguments. Use bindings for paths from earlier steps."},
        "when":{"type":"object","required":["step","state"],"additionalProperties":false,
            "properties":{"step":{"type":"string"},"state":{"type":"string","enum":STATES}}},
        "bindings":{"type":"object","description":"Map an input argument such as path to a prior step output.",
            "additionalProperties":{"type":"object","required":["step","artifact"],"additionalProperties":false,"properties":{
                "step":{"type":"string"},"artifact":{"type":"string","enum":ARTIFACTS}
            }}}
    }}})
}

fn method(s: &str) -> String {
    s.strip_prefix("ariadne_").unwrap_or(s).replace('_', "-")
}
struct Completed {
    status: &'static str,
    result: Value,
}
impl Completed {
    fn state(&self, s: &str) -> bool {
        if self.status != "ok" {
            return false;
        }
        let r = &self.result["reports"][0];
        let d = &r["data"]["decision"];
        match s {
            "success" => true,
            "ready" => d["status"] == "ready",
            "converged" => d["converged"] == true,
            "review" => d["review"] == "inspect" || r["data"]["triage"]["status"] == "inspect",
            "trial_stable" | "reference_stable" => {
                d["schema"] == "ariadne.paired-fit/1"
                    && d["status"] == "compared"
                    && d["stable_direction"] == s.trim_end_matches("_stable")
            }
            "selection_uncertain" => {
                d["schema"] == "ariadne.paired-fit/1"
                    && (d["status"] != "compared" || d["stable_direction"].is_null())
            }
            "has_alerts" => [&d["validation_counts"], &r["counts"]].iter().any(|c| {
                c.as_object()
                    .is_some_and(|o| o.values().any(|v| v.as_u64().unwrap_or(0) > 0))
            }),
            _ => false,
        }
    }
    fn link(&self, b: &Binding) -> Result<Value> {
        ensure!(
            self.status == "ok",
            "dependency {} did not complete",
            b.step
        );
        let key = b.artifact.as_str();
        if key == "result_id" {
            return self
                .result
                .get("result_id")
                .cloned()
                .context("step has no cached result");
        }
        let written = &self.result["written"];
        if let Some(v) = written.get(key) {
            return Ok(v.clone());
        }
        let folder = written["out_dir"]
            .as_str()
            .context("step has no output directory")?;
        let report = &self.result["reports"][0];
        let job = report["data"]["manifest"].is_object();
        let file = match key {
            "model" if job => "analysis.cif",
            "model" => "model.cif",
            "refined" if job => "refined.cif",
            "validation" if job => "validation/report.json",
            "validation" => "report.json",
            "covariance" if job => "covariance.json",
            "observations" if job => "observations.csv",
            "responses" if job => "validation/responses.json",
            "responses" => "responses.json",
            "hkl" => "data.hkl",
            "amplitudes" => "amplitudes.csv",
            "fcf" if job => "refined.fcf",
            "experiment" => "experiment.json",
            "reflections" => "reflections.json",
            "reflections_all" => "reflections-all.json",
            "partition" => "partition.json",
            "model_json" => "model.json",
            "refined_json" if job => "refined.json",
            "difference_map" if job => "difference.map",
            "publication" if job => "publication.cif",
            "measurement_history" if job => "measurement-history.json",
            "solvent" if job => "solvent.fab",
            "chemical" if job => "chemical.json",
            "weighting" if job => "weighting.json",
            "instructions" if job => "shelx-translation.json",
            "structure_groups" => "structure_groups.json",
            "modes" if job => "modes.json",
            "gaussian_groups" if job => "observations.json",
            "replay" if job => "replay.json",
            "request" if job => "request.json",
            "scattering" if job => "scattering.json",
            "constraints" if job => "constraints.json",
            "restraints" if job => "restraints.json",
            "options" if job => "options.json",
            "agent" if job => "agent.json",
            _ => anyhow::bail!("{} did not produce {key}", b.step),
        };
        Ok(json!(Path::new(folder).join(file)))
    }
    fn compact(&self, id: &str, tool: &str, brief: bool) -> Value {
        let v = &self.result;
        let r = &v["reports"][0];
        let mut row = json!({"id":id,"tool":tool,"status":self.status});
        for key in ["written", "result_id", "error", "reason"] {
            if let Some(x) = v.get(key) {
                row[key] = x.clone()
            }
        }
        if self.status == "error" {
            if let Some(message) = r["findings"][0].get("message") {
                row["error"] = message.clone()
            }
        } else if self.status == "ok" {
            if let Some(d) = r["data"].get("decision") {
                row["decision"] = d.clone()
            }
            if let Some(c) = r.get("counts") {
                row["counts"] = c.clone()
            }
            if let Some(t) = r["data"].get("triage") {
                row["triage"] = t.clone()
            }
            if brief {
                // The first decision and the paired selection are enough for
                // branching. Avoid displaying audit scores during selection.
                if let Some(d) = row.get_mut("decision").and_then(Value::as_object_mut) {
                    if d.get("schema").is_some_and(|s| s == "ariadne.job/1") {
                        d.retain(|k, _| {
                            matches!(
                                k.as_str(),
                                "schema"
                                    | "backend"
                                    | "converged"
                                    | "rank"
                                    | "parameters"
                                    | "domain_fractions"
                                    | "fraction_su"
                                    | "fraction_status"
                                    | "review"
                                    | "review_flags"
                                    | "validation_counts"
                                    | "GooF_work"
                                    | "R1_work"
                                    | "triage"
                                    | "role_counts"
                            )
                        });
                    } else if d.get("status").is_some_and(|s| s == "ready") {
                        d.remove("next");
                    }
                }
                if row
                    .get("decision")
                    .is_some_and(|d| d.get("triage").is_some())
                {
                    row.as_object_mut().unwrap().remove("triage");
                }
                if let Some(p) = v.get("page") {
                    if tool == "ariadne_result"
                        && serde_json::to_vec(p).is_ok_and(|v| v.len() <= 4096)
                    {
                        row["page"] = p.clone()
                    } else {
                        row["page_total"] = p["total"].clone()
                    }
                }
                return row;
            }
            if let Some(sections) = r.get("sections") {
                row["sections"] = sections.clone()
            }
            if let Some(p) = v.get("page") {
                if serde_json::to_vec(p).is_ok_and(|x| x.len() <= 12000) {
                    row["page"] = p.clone()
                } else {
                    row["page_total"] = p["total"].clone();
                    row["reduce_limit"] = json!(true)
                }
            }
            if let Some(p) = v.get("items")
                && serde_json::to_vec(p).is_ok_and(|x| x.len() <= 8000)
            {
                row["items"] = p.clone()
            }
            for k in ["metrics", "info", "findings", "matching_findings"] {
                if let Some(x) = r.get(k) {
                    let mut x = x.clone();
                    if let Some(arr) = x.as_array_mut() {
                        arr.truncate(5);
                    }
                    if serde_json::to_vec(&x).is_ok_and(|v| v.len() < 5000) {
                        row[k] = x
                    }
                }
            }
            if let Some(n) = v.get("total") {
                row["total"] = n.clone()
            }
            for k in [
                "paired_scores",
                "reported_weighting",
                "diagnostics",
                "fit",
                "plane",
                "merging",
                "reduction",
                "unit_cell_contents",
                "dataset_correlations",
                "rotation_peaks",
                "anomalous",
                "tls",
                "measurement",
                "reference_agreement",
                "comparison",
                "uncertainty",
                "observation_evidence",
                "gaussian_observations",
                "scores",
                "starts",
                "fraction_profile",
            ] {
                if let Some(x) = r["data"].get(k)
                    && serde_json::to_vec(x).is_ok_and(|v| v.len() <= 12000)
                {
                    row[k] = x.clone();
                }
            }
        }
        row
    }
}

impl Server {
    pub(super) fn discover(&self, p: &Value) -> Result<Value> {
        let query = p["query"].as_str().unwrap_or("").to_lowercase();
        let requested = p["tool"].as_str().map(method);
        let mut tools = Vec::new();
        for mut t in self.all_tools() {
            let name = t["name"].as_str().unwrap();
            if let Some(cmd) = &requested {
                if &method(name) == cmd {
                    t["direct"] = json!(!self.compact || visible(cmd));
                    return Ok(t);
                }
            } else if query.is_empty()
                || format!("{name} {}", t["description"])
                    .to_lowercase()
                    .contains(&query)
            {
                tools.push(json!({"name":name,"description":t["description"],"direct":!self.compact||visible(&method(name))}))
            }
        }
        ensure!(
            requested.is_none(),
            "tool is unavailable with this server configuration"
        );
        Ok(
            json!({"tools":tools,"allow_write":self.write,"allow_external":self.external,"cuda_compiled":cfg!(feature="cuda"),
            "invocation":"Use ariadne_workflow for tools with direct=false. Pass tool to ariadne_discover for its input schema."}),
        )
    }
    fn validate_steps(&self, steps: &[Step]) -> Result<()> {
        ensure!(
            !steps.is_empty() && steps.len() <= 16,
            "expected 1 to 16 steps"
        );
        let mut ids = BTreeSet::new();
        let mut outputs = BTreeSet::new();
        for s in steps {
            ensure!(
                !s.id.is_empty()
                    && s.id.len() <= 64
                    && s.id
                        .chars()
                        .all(|x| x.is_ascii_alphanumeric() || matches!(x, '_' | '-')),
                "bad workflow id"
            );
            let cmd = method(&s.tool);
            ensure!(
                cmd != "workflow" && cmd != "discover" && self.available(&cmd),
                "{} unavailable in workflow",
                s.tool
            );
            let schema = self.properties(&cmd);
            self.validate_arguments(&cmd, &s.arguments)
                .with_context(|| format!("step {}", s.id))?;
            for &k in WRITE_PATHS {
                if let Some(v) = s.arguments.get(k).and_then(Value::as_str) {
                    ensure!(
                        outputs.insert(self.output(v)?),
                        "duplicate workflow output {}",
                        v
                    );
                }
            }
            if let Some(w) = &s.when {
                ensure!(
                    ids.contains(&w.step) && STATES.contains(&w.state.as_str()),
                    "unknown gate or forward dependency at {}",
                    s.id
                );
            }
            for (k, b) in &s.bindings {
                ensure!(
                    ids.contains(&b.step) && !s.arguments.contains_key(k) && schema.contains_key(k),
                    "invalid binding {k} at {}",
                    s.id
                );
                ensure!(
                    ARTIFACTS.contains(&b.artifact.as_str()),
                    "unknown artifact at {}",
                    s.id
                );
                ensure!(
                    if k == "result_id" {
                        b.artifact == "result_id"
                    } else {
                        (k == "path" || READ_PATHS.contains(&k.as_str()))
                            && b.artifact != "result_id"
                    },
                    "only input paths and result_id can be bound"
                );
            }
            ensure!(ids.insert(s.id.clone()), "duplicate step id {}", s.id);
        }
        Ok(())
    }
    pub(super) fn execute(&mut self, recipe: &Value) -> Result<(Value, bool)> {
        let Recipe {
            steps,
            continue_on_error,
            brief,
        } = serde_json::from_value(recipe.clone()).context("invalid workflow")?;
        self.validate_steps(&steps)?;
        let mut done = BTreeMap::<String, Completed>::new();
        let mut trace = Vec::new();
        let mut failed = false;
        for s in steps {
            let started = std::time::Instant::now();
            let cmd = method(&s.tool);
            let name = format!("ariadne_{}", cmd.replace('-', "_"));
            let gate = s.when.as_ref().map(
                |g| json!({"step":g.step,"state":g.state,"matched":done[&g.step].state(&g.state)}),
            );
            let dependency = s
                .bindings
                .values()
                .find(|b| done[&b.step].status != "ok")
                .map(|b| b.step.clone())
                .or_else(|| {
                    s.when
                        .as_ref()
                        .filter(|g| done[&g.step].status != "ok")
                        .map(|g| g.step.clone())
                });
            let skip = if failed && !continue_on_error {
                Some("earlier step failed")
            } else if dependency.is_some() {
                Some("dependency unavailable")
            } else if gate.as_ref().is_some_and(|g| g["matched"] == false) {
                Some("condition not met")
            } else {
                None
            };
            let completed = if let Some(reason) = skip {
                Completed {
                    status: "skipped",
                    result: json!({"reason":reason}),
                }
            } else {
                let attempt = (|| -> Result<(Value, bool)> {
                    let mut args = s.arguments;
                    for (k, b) in &s.bindings {
                        args.insert(k.clone(), done[&b.step].link(b)?);
                    }
                    self.call(&name, &Value::Object(args))
                })();
                match attempt {
                    Ok((result, false)) => Completed {
                        status: "ok",
                        result,
                    },
                    Ok((result, true)) => Completed {
                        status: "error",
                        result,
                    },
                    Err(e) => Completed {
                        status: "error",
                        result: json!({"error":format!("{e:#}")}),
                    },
                }
            };
            failed |= completed.status == "error";
            let mut row = completed.compact(&s.id, &name, brief);
            row["elapsed_ms"] = json!(started.elapsed().as_secs_f64() * 1e3);
            if let Some(v) = gate {
                row["when"] = v
            }
            if let Some(v) = dependency {
                row["unavailable_step"] = json!(v)
            }
            trace.push(row);
            // Preserve only the status, paths and small fields needed by later bindings.
            let mut saved = completed;
            if let Some(rows) = saved
                .result
                .get_mut("reports")
                .and_then(Value::as_array_mut)
            {
                rows.truncate(1);
                if let Some(r) = rows.first_mut() {
                    *r = json!({"counts":r["counts"],"data":{"triage":r["data"]["triage"],"decision":r["data"]["decision"],"manifest":r["data"]["manifest"]}});
                }
            } else if let Some(obj) = saved.result.as_object_mut() {
                obj.retain(|k, _| matches!(k.as_str(), "result_id" | "written"));
            }
            done.insert(s.id, saved);
        }
        let skipped = trace.iter().filter(|r| r["status"] == "skipped").count();
        let status = if failed {
            "error"
        } else if skipped > 0 {
            "partial"
        } else {
            "complete"
        };
        // Preserve v1 status for callers counting skipped steps. A valid
        // alternate branch can finish even when other gates are false.
        let errors = trace.iter().filter(|r| r["status"] == "error").count();
        let gated = trace
            .iter()
            .filter(|r| r["reason"] == "condition not met")
            .count();
        let blocked = skipped - gated;
        let ready_gate = trace
            .iter()
            .any(|r| r["reason"] == "condition not met" && r["when"]["state"] == "ready");
        let outcome = if failed {
            "failed"
        } else if blocked > 0 || ready_gate {
            "blocked"
        } else {
            "completed"
        };
        let execution = json!({"outcome":outcome,"succeeded":trace.len()-errors-skipped,"errors":errors,
            "conditions_not_met":gated,"unavailable":blocked});
        Ok((
            json!({"schema":"ariadne.workflow/1","version":VERSION,"status":status,"execution":execution,"steps":trace}),
            failed,
        ))
    }
}

pub fn cli(a: &Args) -> Result<i32> {
    ensure!(a.files.len() == 1, "supply one workflow.json");
    let recipe: Value = serde_json::from_slice(&files::bytes(&a.files[0])?)?;
    let mut server = Server::new(a)?;
    let (mut result, err) = server.execute(&recipe)?;
    for row in result["steps"].as_array_mut().unwrap() {
        row.as_object_mut().unwrap().remove("result_id");
    }
    let output = if a.pretty {
        serde_json::to_vec_pretty(&result)?
    } else {
        serde_json::to_vec(&result)?
    };
    if let Some(file) = &a.output
        && file != Path::new("-")
    {
        files::save(file, output)?
    } else {
        let mut stdout = io::stdout().lock();
        stdout.write_all(&output)?;
        stdout.write_all(b"\n")?;
    }
    Ok(if err { 2 } else { 0 })
}
