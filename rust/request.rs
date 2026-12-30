//! Native dispatcher for declarative AriadneXL requests. Paths are resolved
//! against the request directory before opening any scientific input.
use crate::{
    agent, files, formats, gaussian, jobs, joint,
    lattice::*,
    model::Model,
    options::Args,
    reflection::{Data, hkl_text},
    report::{Report, VERSION},
    xprep::{self, Experiment, Metadata},
};
use anyhow::{Context, Result, bail, ensure};
use serde_json::{Value, json};
use std::{
    collections::BTreeMap,
    path::{Component, Path},
    time::Instant,
};

struct Request {
    path: String,
    value: Value,
}
impl Request {
    fn load(path: &str) -> Result<Self> {
        let p = Path::new(path).canonicalize().context("resolve request")?;
        let path = p.to_str().context("non-Unicode request path")?.to_owned();
        let v: Value = serde_json::from_slice(&files::bytes(&path)?)
            .context("invalid AriadneXL JSON request")?;
        let action = v["action"]
            .as_str()
            .context("expected an AriadneXL request with action")?;
        let allowed: &[&str] = match action {
            "replay" => &[
                "schema",
                "request",
                "measurements",
                "hklf",
                "strategy",
                "start_fractions",
                "weights",
                "post_check",
                "rules",
            ],
            "capabilities" => &[],
            "integrate" => &["problem"],
            "inspect" => &["structure", "hkl", "spacegroup_candidates"],
            "refine" => &[
                "structure",
                "hkl",
                "options",
                "restraints",
                "constraints",
                "graphics",
            ],
            "joint-refine" => &[
                "structure",
                "observations",
                "options",
                "domain_fractions",
                "refine_domain_fractions",
                "phase_relation",
                "restraints",
                "constraints",
            ],
            "solve" => &["cell", "elements", "hkl", "options", "scale"],
            "autosolve" => &[
                "cell",
                "elements",
                "hkl",
                "options",
                "phasing_options",
                "refinement_options",
                "spacegroup_candidates",
            ],
            "absolute" => &["structure", "hkl", "options"],
            "maps" => &["structure", "hkl", "scale"],
            _ => bail!("unknown native request action {action:?}"),
        };
        for (key, val) in v.as_object().unwrap() {
            ensure!(
                matches!(key.as_str(), "id" | "action") || allowed.contains(&key.as_str()),
                "unexpected {action} field {key}"
            );
            match key.as_str() {
                "options" | "refinement_options" | "phasing_options" => {
                    ensure!(val.is_object(), "{key} must be an object")
                }
                "restraints" | "constraints" | "spacegroup_candidates" => {
                    ensure!(val.is_array(), "{key} must be an array")
                }
                "refine_domain_fractions" | "graphics" => {
                    ensure!(val.is_boolean(), "{key} must be boolean")
                }
                "id" => ensure!(
                    val.is_string() || val.is_number() || val.is_null(),
                    "invalid id"
                ),
                _ => {}
            }
        }
        Ok(Self { path, value: v })
    }
    fn input(&self, key: &str) -> Result<String> {
        let s = self.value[key]
            .as_str()
            .with_context(|| format!("provide the relative {key} input path"))?;
        let input = Path::new(s);
        ensure!(
            input
                .components()
                .all(|c| matches!(c, Component::Normal(_) | Component::CurDir))
                && !s.is_empty()
                && s != "-",
            "{key} must be relative to the request directory"
        );
        let root = files::parent(Path::new(&self.path));
        let path = root
            .join(input)
            .canonicalize()
            .with_context(|| format!("open request field {key}"))?;
        ensure!(
            path.starts_with(root) && path.is_file() && path != Path::new(&self.path),
            "{key} must name a file within the request directory"
        );
        Ok(path.to_str().context("non-Unicode input path")?.to_owned())
    }
    fn action(&self) -> &str {
        self.value["action"].as_str().unwrap()
    }
    fn info(&self) -> Value {
        json!({"path":self.path,"action":self.action(),"id":self.value["id"],"format":"AriadneXL"})
    }
    fn controls(&self, dir: &Path, a: &mut Args) -> Result<()> {
        for (name, field) in [
            ("options", &mut a.options),
            ("constraints", &mut a.constraints),
            ("restraints", &mut a.restraints),
        ] {
            if let Some(val) = self.value.get(name) {
                let p = dir.join(format!("{name}.json"));
                files::save(&p, serde_json::to_vec(val)?)?;
                *field = Some(p.to_string_lossy().into_owned());
            }
        }
        Ok(())
    }
    fn joint(&self, a: &Args, inspect: bool) -> Result<Report> {
        let now = Instant::now();
        let path = self.input("structure")?;
        let observation_file = self.input("observations")?;
        self.joint_inputs(a, inspect, path, observation_file, now)
    }
    fn joint_inputs(
        &self,
        a: &Args,
        inspect: bool,
        path: String,
        observation_file: String,
        now: Instant,
    ) -> Result<Report> {
        let mut blocks = formats::input(&path, &files::read(&path)?)?;
        blocks.retain(|b| {
            b.has("atom_site_label")
                && a.block
                    .as_ref()
                    .is_none_or(|k| b.name.eq_ignore_ascii_case(k))
        });
        ensure!(blocks.len() == 1, "select exactly one starting model");
        let b = blocks.remove(0);
        let mut r = Report::new(&self.path, &b.name, "rust");
        r.info("command", if inspect { "inspect" } else { "run" });
        r.info("action", "joint-refine");
        r.put("request", self.info());
        let model = Model::make(&b, &mut r).context("missing structure in request")?;
        ensure!(
            model.atoms.len() == b.col("atom_site_label").len(),
            "invalid sites in structural model"
        );
        let mut meta = Metadata::default();
        meta.update(&b);
        if a.wavelength.is_some() {
            meta.wl = a.wavelength
        }
        ensure!(
            meta.wl.is_some_and(|w| w > 0. && w < 100.),
            "provide an explicit wavelength for the starting structure"
        );
        ensure!(a.sg.is_none(), "an explicit model determines its symmetry");
        let raw = files::bytes(&observation_file)?;
        let (layout, obs) = gaussian::Layout::parse(&raw, &model.ops)?;
        let mut data = Data {
            source: observation_file.clone(),
            format: "AriadneXL GaussianStructureGroup".into(),
            ..Data::default()
        };
        if layout.totals {
            data.hklf = 5;
            meta.hklf = Some(5)
        } else {
            meta.hklf = None
        }
        let exp = Experiment {
            origins: vec![],
            selection: None,
            twin_model: None,
            meta,
            data,
            cell: model.c.clone(),
            ops: model.ops.clone(),
            change: None,
            input_basis: M::identity(),
            input_scale: 1.,
            input_ops: model.ops.clone(),
            removed: 0,
        };
        let mut metadata = exp.meta.json();
        if !layout.totals {
            metadata["hklf"] = Value::Null
        }
        metadata["gaussian_observations"] = layout.describe();
        r.put("experiment", &metadata);
        r.put("cell", model.c.p);
        r.put("gaussian_observations", layout.describe());
        r.count("sites", model.atoms.len());
        r.count("observations", layout.count());
        r.count("modes", layout.modes);
        r.count("contributions", layout.components);
        let mut clean = jobs::calibrate(&b, &model, &exp, &mut r)?;
        crate::shelx_controls::solvent(&mut clean, Some(&b), a, &obs, &mut r)?;
        let mut req = self.value.clone();
        req["structure"] = json!("model.cif");
        req["observations"] = json!("observations.json");
        let domains = obs
            .iter()
            .map(|o| o.batch.unsigned_abs() as usize)
            .max()
            .unwrap();
        ensure!(
            a.strategy == "direct" || req["refine_domain_fractions"] == true,
            "a fraction strategy requires refine_domain_fractions=true in the request"
        );
        ensure!(
            layout.totals
                || req["options"].get("swat").is_none()
                    && req["options"].get("extinction").is_none(),
            "whitened modes require a linear response"
        );
        if layout.totals && domains >= 2 {
            crate::twin::overlaps(&model.c, &obs, Some(&b), &mut r)
        }
        r.info(
            "joint_phase_evidence",
            req["phase_relation"].as_str().unwrap_or("single_phase"),
        );
        jobs::configure_joint(&mut req, a, &mut r, domains, None)?;
        if inspect {
            let calibrated =
                Model::make(&clean, &mut Report::default()).context("invalid calibrated model")?;
            let ok = joint::inspect_modes(
                &clean,
                &calibrated,
                &obs,
                &req,
                a,
                &mut r,
                &layout.projection,
            )?;
            r.put("decision",json!({"status":"ready","conditional_fraction_profile_identifiable":ok,"requires":["new out_dir"],
                "next":{"tool":"ariadne_run","arguments":{"path":self.path}}}));
            return Ok(r);
        }
        let out = a
            .out_dir
            .as_ref()
            .context("provide --out-dir NEW_DIRECTORY for joint-refine")?;
        let temp = files::staging(out)?;
        let dir = temp.path();
        r.info("output_dir", out.display());
        let save =
            |name: &str, val: &Value| files::save(&dir.join(name), serde_json::to_vec_pretty(val)?);
        save("request.json", &req)?;
        save("source-request.json", &self.value)?;
        save("experiment.json", &metadata)?;
        files::save(&dir.join("model.cif"), formats::block_text(&clean)?)?;
        files::save(&dir.join("observations.json"), raw)?;
        if let Some(table) = r.data.get("explicit_scattering") {
            save("scattering.json", table)?
        }
        for k in ["options", "constraints", "restraints"] {
            if let Some(value) = req.get(k) {
                save(&format!("{k}.json"), value)?
            }
        }
        let mut scale = None;
        if layout.totals {
            let fit = obs.iter().filter(|o| o.work()).cloned().collect::<Vec<_>>();
            match hkl_text(&fit, true) {
                Ok((text, k)) => {
                    files::save(&dir.join("data.hkl"), text)?;
                    scale = Some(k)
                }
                Err(e) => r.note(format!(
                    "Kept exact observations.json. Fixed-column export: {e:#}"
                )),
            }
        }
        let prepared = now.elapsed();
        let (result, payload, archive) = joint::run_job(dir, a, &obs, &req, Some(&layout))?;
        let solved = now.elapsed();
        r.info("refinement_engine", "Ariadne Do");
        r.info(
            "joint_backend",
            result["summary"]["numeric_backend"]
                .as_str()
                .unwrap_or_default(),
        );
        if result["summary"]["success"] == false {
            r.add('B', "REFINE.UNRESOLVED", "Refinement did not converge")
        }
        let check = std::thread::scope(|scope| -> Result<_> {
            let writer = scope.spawn(move || archive.write(dir));
            let checked =
                crate::post::run(dir, a, &exp, Some(&b), &result, &mut r, Some(payload), &obs);
            writer
                .join()
                .map_err(|_| anyhow::anyhow!("archive writer failed"))??;
            Ok(checked)
        })?;
        if let Err(e) = check {
            r.error = true;
            r.add('A', "POSTCHECK.ERROR", format!("{e:#}"))
        }
        r.put("job_timing_ms",json!({"prepare":prepared.as_secs_f64()*1e3,"fit_and_projection":(solved-prepared).as_secs_f64()*1e3,"postcheck_and_export":(now.elapsed()-solved).as_secs_f64()*1e3}));
        r.put("calculation", &result);
        crate::replay::write(dir, a, None, &r)?;
        agent::record(dir, out, &mut r)?;
        let mut names = dir
            .read_dir()?
            .map(|p| p.map(|e| e.file_name().to_string_lossy().into_owned()))
            .collect::<std::io::Result<Vec<_>>>()?;
        names.sort();
        let manifest = json!({"tool":"ariadne-do","version":VERSION,"source":path,"source_request":self.info(),
            "reflections":observation_file,"target":"ariadnexl","hklf":layout.totals.then_some(5),"file_scale":scale,
            "rows":layout.components,"files":names,"notes":r.notes,
            "operation":{"command":"run","action":"joint-refine","source_format":exp.data.format,
                "gaussian_observations":layout.describe(),"role_counts":r.data.get("observation_roles"),"rules":a.rules,"observed_twin_laws":r.data.get("observed_twin_laws"),"requested_backend":a.joint_backend,
                "initial_domain_fractions":req["domain_fractions"],"refine_fractions":req["refine_domain_fractions"],"phase_evidence":req["phase_relation"]},
            "refinement":{"engine":"Ariadne Do","backend":result["summary"]["numeric_backend"],"strategy":a.strategy,"post_check":a.post_check}});
        save("manifest.json", &manifest)?;
        r.put("manifest", manifest);
        files::publish(temp, out)?;
        Ok(r)
    }
    fn prepare_solution(&self, options: &mut Args, path: &str) -> Result<Vec<Value>> {
        let v = &self.value;
        let cell = &v["cell"];
        let p: [f64; 6] = if cell.is_array() {
            serde_json::from_value(cell.clone())?
        } else {
            ensure!(
                cell.as_object().is_some_and(|o| o.len() == 6),
                "expected a six-parameter cell"
            );
            let mut p = [0.; 6];
            for (i, key) in ["a", "b", "c", "alpha", "beta", "gamma"].iter().enumerate() {
                p[i] = cell[*key].as_f64().context("invalid cell field")?
            }
            p
        };
        Cell::new(p)?;
        options.cell = Some(p.map(|v| v.to_string()).join(","));
        let sites = v["elements"]
            .as_array()
            .context("supply the unit cell atom inventory in elements")?;
        ensure!(
            !sites.is_empty() && sites.len() <= 500,
            "supply 1 to 500 atoms in the cell"
        );
        let mut inventory = BTreeMap::<String, usize>::new();
        for val in sites {
            let name = val.as_str().context("missing chemical element")?;
            let el = element(name, false)
                .filter(|s| name.eq_ignore_ascii_case(s))
                .with_context(|| format!("invalid element {name}"))?;
            *inventory.entry(el).or_default() += 1;
        }
        options.formula = Some(
            inventory
                .iter()
                .map(|(k, n)| format!("{k}{n}"))
                .collect::<Vec<_>>()
                .join(" "),
        );
        options.z = Some(1.);
        let controls = if self.action() == "autosolve" {
            &v["phasing_options"]
        } else {
            &v["options"]
        };
        if let Some(obj) = controls.as_object() {
            for (k, x) in obj {
                match k.as_str() {
                    "trials" | "n_trials" => {
                        options.trials = x.as_u64().context("invalid phasing trials")?.try_into()?
                    }
                    "iterations" | "cycles" => {
                        options.iterations =
                            x.as_u64().context("invalid phasing cycles")?.try_into()?
                    }
                    "seed" => options.seed = x.as_u64().context("invalid phasing seed")?,
                    "method" => {
                        options.phasing = x
                            .as_str()
                            .filter(|v| matches!(*v, "patterson" | "dual-space" | "auto"))
                            .context("unknown phasing method")?
                            .to_owned()
                    }
                    _ => bail!("unknown native phasing option {k}"),
                }
            }
        }
        ensure!(
            (1..=64).contains(&options.trials) && (5..=4000).contains(&options.iterations),
            "use 1–64 trials and 5–4000 cycles"
        );
        ensure!(
            v.get("scale").is_none(),
            "native phasing estimates intensity scale from the observations"
        );
        ensure!(
            self.action() != "autosolve"
                || v.get("options")
                    .is_none_or(|o| o.as_object().is_some_and(|o| o.is_empty())),
            "provide phasing_options and refinement_options for native autosolve"
        );
        let candidates: Vec<String> = v
            .get("spacegroup_candidates")
            .map(|c| serde_json::from_value(c.clone()))
            .transpose()?
            .unwrap_or_default();
        let mut scores = Vec::new();
        if !candidates.is_empty() {
            let exp = Experiment::load(path, options)?;
            scores = xprep::compare_settings(&exp, &candidates)?;
            if options.sg.is_none() {
                options.sg=Some(scores.iter().filter(|s|s["isometry"]==true).find_map(|s|{
                    let n=s["operations"].as_u64()? as usize;
                    inventory.iter().all(|(e,k)|ELEMENTS[e].z<=1||k%n==0).then(||s["candidate"].as_str().unwrap().to_owned())
                }).context("no proposed setting has a compatible metric and general-position inventory")?);
            }
        }
        if options.sg.is_none() {
            options.sg = Some("P 1".into())
        }
        Ok(scores)
    }
    fn replay(&self, mut opt: Args, dry: bool) -> Result<Report> {
        let config: crate::replay::Settings = serde_json::from_value(self.value.clone())?;
        config.apply(&mut opt)?;
        let request = self.input("request")?;
        let inner = Request::load(&request)?;
        ensure!(
            matches!(inner.action(), "refine" | "joint-refine")
                && inner.value["structure"] == "model.cif",
            "expected the prepared model in this job"
        );
        ensure!(
            files::parent(Path::new(&inner.path)) == files::parent(Path::new(&self.path)),
            "expected a sibling request"
        );
        if config.measurements.is_none() {
            ensure!(
                inner.action() == "joint-refine",
                "expected explicit Gaussian groups"
            );
            return inner.joint(&opt, dry);
        }
        let path = inner.input("structure")?;
        opt.hklf = config.hklf;
        opt.hkl = Some(self.input("measurements")?);
        let overlap = config.hklf == Some(5);
        ensure!(
            overlap == (inner.action() == "joint-refine"),
            "inconsistent replay format"
        );
        let tmp = tempfile::tempdir()?;
        inner.controls(tmp.path(), &mut opt)?;
        if overlap {
            let v = &inner.value;
            opt.same_phase = v["phase_relation"] == "same_phase_supported";
            opt.refine_fractions = v["refine_domain_fractions"] == true;
            if let Some(f) = v.get("domain_fractions") {
                let values: Vec<f64> = serde_json::from_value(f.clone())?;
                opt.domain_fractions = Some(
                    values
                        .iter()
                        .map(f64::to_string)
                        .collect::<Vec<_>>()
                        .join(","),
                );
            }
        }
        ensure!(
            opt.strategy == "direct" || overlap && opt.refine_fractions,
            "multiple starts require free domain fractions"
        );
        opt.files = vec![path.clone()];
        opt.command = if dry { "inspect" } else { "refine" }.to_owned();
        if dry {
            let mut r = agent::inspect(&path, &opt)?;
            r.put("request", self.info());
            if let Some(d) = r.data.get_mut("decision") {
                d["next"] = json!({"tool":"ariadne_run","arguments":{"path":self.path}});
            }
            return Ok(r);
        }
        jobs::run_source(&path, &opt, Some((&self.path, &self.value)))
    }
    fn dispatch(&self, a: &Args, dry: bool) -> Result<Report> {
        let mut opt = a.clone();
        opt.native_only = true;
        let action = self.action();
        if action == "integrate" {
            ensure!(!dry, "use integrate on the calibrated pixel problem");
            let mut r = crate::pixel::run(&self.input("problem")?, &opt)?;
            r.put("request", self.info());
            return Ok(r);
        }
        if action == "replay" {
            return self.replay(opt, dry);
        }
        if action == "joint-refine" {
            return self.joint(&opt, dry);
        }
        ensure!(
            opt.strategy == "direct",
            "fraction strategies require joint-refine"
        );
        if action == "capabilities" {
            ensure!(
                a.out_dir.is_none(),
                "capabilities returns a report directly"
            );
            let mut r = Report::new(&self.path, "", "rust");
            r.info("command", "run");
            r.put(
                "actions",
                [
                    "capabilities",
                    "inspect",
                    "integrate",
                    "refine",
                    "joint-refine",
                    "solve",
                    "autosolve",
                    "maps",
                    "absolute",
                    "replay",
                ],
            );
            r.put("backends",json!({"cpu":true,"cpu_mixed":true,"cuda":cfg!(feature="cuda"),"cuda_mixed":cfg!(feature="cuda")}));
            return Ok(r);
        }
        let solution = matches!(action, "solve" | "autosolve");
        ensure!(
            solution || a.sg.is_none(),
            "the starting structure determines its symmetry"
        );
        let path = if solution {
            self.input("hkl")?
        } else {
            self.input("structure")?
        };
        if !solution && (self.value.get("hkl").is_some() || action != "inspect") {
            opt.hkl = Some(self.input("hkl")?)
        }
        let temp = tempfile::tempdir()?;
        let mut scores = Vec::new();
        if solution {
            scores = self.prepare_solution(&mut opt, &path)?;
            if let Some(v) = self.value.get("refinement_options") {
                let p = temp.path().join("options.json");
                files::save(&p, serde_json::to_vec(v)?)?;
                opt.options = Some(p.to_string_lossy().into_owned());
                if opt.phasing == "auto" {
                    opt.phasing = "patterson".into()
                }
            }
        } else if action == "refine" {
            self.controls(temp.path(), &mut opt)?
        }
        opt.files = vec![path.clone()];
        opt.command = if dry {
            "inspect"
        } else {
            match action {
                "maps" => "map",
                "solve" => "phase",
                "autosolve" => "solve",
                k => k,
            }
        }
        .to_string();
        ensure!(opt.phasing != "ariadnexl", "run uses native phasing");
        let mut r = match opt.command.as_str() {
            "inspect" => {
                let r = agent::inspect(&path, &opt)?;
                if let Some(v) = self.value.get("spacegroup_candidates")
                    && opt.hkl.is_some()
                {
                    scores = xprep::compare_settings(
                        &Experiment::load(&path, &opt)?,
                        &serde_json::from_value::<Vec<String>>(v.clone())?,
                    )?;
                }
                r
            }
            "refine" | "solve" => jobs::run_source(&path, &opt, Some((&self.path, &self.value)))?,
            "phase" => crate::phase::run(&path, &opt)?,
            "map" | "absolute" => {
                ensure!(
                    self.value.get("scale").is_none()
                        && self
                            .value
                            .get("options")
                            .is_none_or(|o| o.as_object().is_some_and(|o| o.is_empty())),
                    "native map and absolute structure requests estimate scale and use default statistics"
                );
                opt.full = true;
                opt.deep = true;
                let stage = opt.out_dir.as_deref().map(files::staging).transpose()?;
                if action == "maps" {
                    opt.map = Some(
                        stage
                            .as_ref()
                            .context("provide --out-dir for maps")?
                            .path()
                            .join("difference.map"),
                    )
                }
                let mut doc = crate::engine::run(&opt);
                ensure!(doc.reports.len() == 1, "expected a single model");
                let mut report = doc.reports.remove(0);
                if let Some(stage) = stage
                    && !report.error
                {
                    if action == "maps" {
                        report.info("map", "difference.map")
                    }
                    files::save(
                        &stage.path().join("result.json"),
                        serde_json::to_vec_pretty(&report)?,
                    )?;
                    files::publish(stage, opt.out_dir.as_ref().unwrap())?;
                }
                report
            }
            _ => bail!("unsupported action"),
        };
        r.put("request", self.info());
        if !scores.is_empty() {
            r.put("space_group_candidates", scores)
        }
        if dry && matches!(action, "refine" | "autosolve") {
            if let Some(d) = r.data.get_mut("decision") {
                d["next"] = json!({"tool":"ariadne_run","arguments":{"path":self.path}});
            }
        }
        if !dry
            && matches!(action, "inspect" | "solve")
            && let Some(out) = a.out_dir.as_ref()
        {
            let stage = files::staging(out)?;
            if let Some(s) = r.data.get("content").and_then(Value::as_str) {
                files::save(&stage.path().join("model.cif"), s)?
            }
            files::save(
                &stage.path().join("result.json"),
                serde_json::to_vec_pretty(&r)?,
            )?;
            files::publish(stage, out)?;
        }
        Ok(r)
    }
}
pub fn run(path: &str, a: &Args) -> Result<Report> {
    Request::load(path)?.dispatch(a, false)
}
pub fn inspect(path: &str, a: &Args) -> Result<Report> {
    Request::load(path)?.dispatch(a, true)
}

/// These two paths are explicit CLI inputs. MCP checks each one against
/// its root. The saved portable request always uses sibling snapshots.
pub fn grouped(path: &str, groups: &str, a: &Args) -> Result<Report> {
    let mut req =
        json!({"action":"joint-refine","structure":"model.cif","observations":"observations.json"});
    for (k, f) in [
        ("options", &a.options),
        ("constraints", &a.constraints),
        ("restraints", &a.restraints),
    ] {
        if let Some(f) = f {
            let mut v: Value = serde_json::from_slice(&files::bytes(f)?)?;
            ensure!(
                if k == "options" {
                    v.is_object()
                } else {
                    v.is_array()
                },
                "invalid {k}"
            );
            if k == "options" {
                for x in [
                    "phase_relation",
                    "domain_fractions",
                    "refine_domain_fractions",
                ] {
                    if let Some(val) = v.as_object_mut().unwrap().remove(x) {
                        req[x] = val
                    }
                }
            }
            req[k] = v;
        }
    }
    if a.refine_fractions {
        req["refine_domain_fractions"] = json!(true)
    }
    if a.same_phase {
        req["phase_relation"] = json!("same_phase_supported")
    }
    let request = Request {
        path: path.to_owned(),
        value: req,
    };
    let inspect = a.command == "inspect";
    let mut r = request.joint_inputs(
        a,
        inspect,
        path.to_owned(),
        groups.to_owned(),
        Instant::now(),
    )?;
    if inspect {
        let mut arguments = json!({"path":path,"observations":groups,"same_phase":a.same_phase,"refine_fractions":a.refine_fractions});
        for (key, value) in [
            ("options", &a.options),
            ("constraints", &a.constraints),
            ("restraints", &a.restraints),
            ("domain_fractions", &a.domain_fractions),
        ] {
            if let Some(s) = value {
                arguments[key] = json!(s)
            }
        }
        if let Some(w) = a.wavelength {
            arguments["wavelength"] = json!(w)
        }
        if let Some(d) = r.data.get_mut("decision") {
            d["next"] = json!({"tool":"ariadne_refine","arguments":arguments})
        }
    }
    Ok(r)
}
