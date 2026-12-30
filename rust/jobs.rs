//! AriadneXL and Twins interchange. A job is published only after its
//! input records and any requested local calculation have been written.
use crate::{
    cif::Block,
    files, formats,
    lattice::*,
    model::{Model, formula},
    options::Args,
    reflection::{Obs, hkl_text},
    report::{Report, VERSION},
    xprep::{self, Experiment},
};
use anyhow::{Context, Result, ensure};
use serde_json::{Value, json};
use std::{
    collections::BTreeSet,
    path::{Path, PathBuf},
    process::Command,
};

pub fn xl_python() -> Option<PathBuf> {
    if let Some(p) = std::env::var_os("ARIADNE_XL_PYTHON") {
        let p = PathBuf::from(p);
        return p.is_file().then_some(p);
    }
    let xl = files::executable("ariadne-xtal")?;
    let p = xl.parent()?.join(if cfg!(windows) {
        "python.exe"
    } else {
        "python"
    });
    p.is_file().then_some(p)
}
fn external_json(cmd: &mut Command, timeout: u64) -> Result<Value> {
    let (ok, s, e) = files::run(cmd, timeout)?;
    ensure!(
        ok,
        "local calculation failed. {} {}",
        crate::report::clean(
            &e.chars()
                .rev()
                .take(1600)
                .collect::<String>()
                .chars()
                .rev()
                .collect::<String>()
        ),
        crate::report::clean(&s.chars().take(500).collect::<String>())
    );
    let mut v: Value =
        serde_json::from_str(s.trim()).context("expected JSON from local program")?;
    if v.is_object() && !e.trim().is_empty() {
        v["diagnostics"] = json!(e.chars().take(1600).collect::<String>())
    }
    Ok(v)
}
fn put(dir: &Path, key: &str, v: &Value) -> Result<()> {
    files::save(&dir.join(key), serde_json::to_vec_pretty(v)?)
}
fn controls(a: &Args, dir: &Path, generated: &crate::hydrogen::Controls) -> Result<Vec<String>> {
    let mut args = Vec::new();
    for (key, path) in [
        ("options", &a.options),
        ("constraints", &a.constraints),
        ("restraints", &a.restraints),
    ] {
        let mut value = if let Some(s) = path {
            serde_json::from_str(&files::read(s)?)?
        } else {
            Value::Null
        };
        ensure!(path.is_none() || !value.is_null(), "invalid null {key}");
        generated.merge(key, &mut value)?;
        if !value.is_null() {
            ensure!(
                if key == "options" {
                    value.is_object()
                } else {
                    value.is_array()
                },
                "invalid {key} JSON"
            );
            let file = format!("{key}.json");
            put(dir, &file, &value)?;
            args.push(format!("--{key}"));
            args.push(file);
        }
    }
    Ok(args)
}
// Write one signed HKLF5 group directly into the array. Retaining a
// serde_json tree for every h, k, l and weight dominated input overhead.
fn groups(out: &[Obs]) -> Result<Vec<u8>> {
    #[derive(serde::Serialize)]
    struct Row<'a> {
        #[serde(rename = "R")]
        matrix: [&'a [f64]; 1],
        domain_ids: &'a [u32],
        hkl: &'a [[i32; 3]],
        label: String,
        z: [f64; 1],
    }
    let mut bytes = Vec::with_capacity(out.len() * 112);
    bytes.push(b'[');
    let (mut hkls, mut domains, mut weights) = (Vec::new(), Vec::new(), Vec::new());
    let mut ids = BTreeSet::new();
    for o in out {
        ensure!(o.batch != 0, "missing domain at line {}", o.row);
        ids.insert(o.batch.unsigned_abs());
        hkls.push(o.h);
        domains.push(o.batch.unsigned_abs() - 1);
        if o.batch > 0 {
            ensure!(o.sig > 0., "invalid HKLF5 uncertainty at line {}", o.row);
            weights.resize(hkls.len(), 1. / o.sig);
            if bytes.len() > 1 {
                bytes.push(b',')
            }
            serde_json::to_writer(
                &mut bytes,
                &Row {
                    hkl: &hkls,
                    domain_ids: &domains,
                    matrix: [&weights],
                    z: [o.i / o.sig],
                    label: format!("observation-{}", o.group),
                },
            )?;
            domains.clear();
            hkls.clear();
            weights.clear();
        }
    }
    ensure!(
        hkls.is_empty() && ids.iter().copied().eq(1..=ids.len() as u32),
        "incomplete or nonconsecutive HKLF5 domains"
    );
    bytes.push(b']');
    Ok(bytes)
}
pub(crate) fn calibrate(b: &Block, m: &Model, exp: &Experiment, r: &mut Report) -> Result<Block> {
    ensure!(
        same_ops(&m.ops, &exp.ops),
        "model symmetry differs from the reflection setting"
    );
    for (i, v) in m.c.p.iter().enumerate() {
        ensure!(
            (*v - exp.cell.p[i]).abs() < 1e-6,
            "model cell and experiment differ, transform the model first"
        )
    }
    let mut x = formats::model_block(b, m);
    if let Some(w) = exp.meta.wl {
        x.set("diffrn_radiation_wavelength", w)
    }
    if let Some(z) = exp.meta.z {
        x.set("cell_formula_units_z", z)
    }
    if let Some(s) = &exp.meta.sum {
        x.set("chemical_formula_sum", s)
    }
    for tag in ["diffrn_radiation_type", "diffrn_radiation_probe"] {
        let text = b.get(tag).to_ascii_lowercase();
        ensure!(
            !text.contains("neutron") && !text.contains("electron"),
            "AriadneXL requires X-ray intensities"
        );
    }
    let scattering = crate::scattering::Table::read(b)?;
    scattering.describe(r);
    scattering.write(&mut x);
    let mut missing = 0;
    let mut fixed = 0;
    let mut ionic = 0;
    let mut dispersion = 0;
    for (i, a) in m.atoms.iter().enumerate() {
        if a.u.is_none() {
            x.columns.get_mut("atom_site_u_iso_or_equiv").unwrap()[i] = "0.05".into();
            x.columns.get_mut("atom_site_adp_type").unwrap()[i] = "Uiso".into();
            missing += 1
        }
        let el = b.row("atom_site_type_symbol", a.row);
        if !el.is_empty()
            && !el.eq_ignore_ascii_case(&a.el)
            && scattering
                .lookup(b, a)
                .is_none_or(|v| v.coefficients.is_none())
        {
            ionic += 1
        }
        for key in ["refine_xyz", "refine_u", "refine_occupancy"] {
            let k = format!("ariadne_atom_site_{key}");
            let old = b.row(&k, a.row);
            let value = if old.is_empty() {
                if key == "refine_occupancy" || a.h() {
                    "0"
                } else {
                    "1"
                }
            } else {
                old
            };
            x.push(&k, value, 1);
        }
        if a.h() && b.row("ariadne_atom_site_refine_xyz", a.row).is_empty() {
            fixed += 1
        }
        let (real, imag, source) = scattering.dispersion(b, a, exp.meta.wl.unwrap_or(f64::NAN));
        if source != "zero" {
            dispersion += 1
        }
        for (key, v) in [
            ("ariadne_atom_site_f_prime", real),
            ("ariadne_atom_site_f_double_prime", imag),
        ] {
            x.push(key, v, 1)
        }
    }
    if exp.selection.as_ref().is_some_and(|s| s.merge == 4) {
        for v in x
            .columns
            .get_mut("ariadne_atom_site_f_double_prime")
            .context("missing imaginary scattering")?
        {
            *v = "0".into()
        }
        r.note("MERG 4 merged Friedel opposites and set f'' to zero in the model");
    }
    if missing > 0 {
        r.note(format!(
            "Starting Uiso 0.05 A² assigned to {missing} sites without displacement data"
        ))
    }
    if fixed > 0 {
        r.note(format!("{fixed} input hydrogen sites had no explicit AriadneXL flags. Their default parameters are fixed until linked by a hydrogen model."))
    }
    if ionic > 0 {
        r.note(format!(
            "Neutral IT92 scattering selected for {ionic} labelled ionic sites"
        ))
    }
    r.count("sites_with_dispersion", dispersion);
    Ok(x)
}
pub(crate) fn initialize_adps(
    x: &mut Block,
    m: &Model,
    requested: &str,
    n: usize,
    solution: bool,
    r: &mut Report,
) -> Result<()> {
    let nheavy = m.atoms.iter().filter(|a| !a.h()).count();
    let method = if requested == "auto" {
        if solution
            && n >= 8 * (9 * nheavy + 1)
            && r.metrics.get("phasing_R1_all").is_some_and(|&x| x < 0.22)
        {
            "anisotropic"
        } else {
            "input"
        }
    } else {
        requested
    };
    r.info("initial_adps", method);
    if method == "input" {
        return Ok(());
    }
    if method == "isotropic" {
        x.columns.retain(|k, _| !k.starts_with("atom_site_aniso_"));
        x.loops.retain(|k, _| !k.starts_with("atom_site_aniso_"));
        for v in x
            .columns
            .get_mut("atom_site_adp_type")
            .context("missing ADP assignment")?
        {
            *v = "Uiso".into()
        }
        return Ok(());
    }
    let d = (m.c.a * M::from_diagonal(&m.c.recip))
        .try_inverse()
        .context("invalid cell")?;
    let mut added = 0;
    for (i, a) in m.atoms.iter().enumerate() {
        if a.h() || a.aniso.is_some() || x.row("ariadne_atom_site_refine_u", i) == "0" {
            continue;
        }
        let u = d * d.transpose() * a.u.unwrap_or(0.05).max(0.001);
        formats::add_aniso(
            x,
            &a.label,
            [
                u[(0, 0)],
                u[(1, 1)],
                u[(2, 2)],
                u[(0, 1)],
                u[(0, 2)],
                u[(1, 2)],
            ],
        );
        x.columns.get_mut("atom_site_adp_type").unwrap()[i] = "Uani".into();
        added += 1
    }
    r.count("initialized_anisotropic_sites", added);
    Ok(())
}
// Only read numerical records from the active refinement instruction block.
// A suggested WGHT after the HKLF/END delimiter is for a later refinement.
pub(crate) fn reported_weights(b: &Block) -> Option<([f64; 2], String)> {
    let mut active = None;
    for (n, line) in formats::records(b.embedded("res")) {
        let mut fields = line.split_whitespace();
        if fields
            .next()
            .is_some_and(|k| k.eq_ignore_ascii_case("WGHT"))
        {
            if active.is_some() {
                return None;
            }
            let rest = fields
                .map(str::parse::<f64>)
                .collect::<std::result::Result<Vec<_>, _>>()
                .ok()?;
            if rest.is_empty() || rest.len() > 2 || rest.iter().any(|v| !v.is_finite() || *v < 0.) {
                return None;
            }
            active = Some((
                [rest[0], rest.get(1).copied().unwrap_or(0.)],
                format!(
                    "active WGHT record, line {}",
                    b.value_lines
                        .get("shelx_res_file")
                        .map_or(n, |line| line + n - 1)
                ),
            ));
        }
    }
    let details = b.get("refine_ls_weighting_details");
    // Match the entire SHELXL two-parameter expression. A mention of Fo or
    // Fc elsewhere in a paragraph is not evidence for this weighting law.
    let normalized = details
        .to_ascii_lowercase()
        .replace(['^', ' ', '\t', '\r', '\n', '*'], "");
    static FORMULA: std::sync::LazyLock<regex::Regex> = std::sync::LazyLock::new(|| {
        regex::Regex::new(r"^w=1/\[(?:\\s|sigma|σ)2\(fo2\)\+\((\d*\.?\d+(?:e[+-]?\d+)?)p\)2(?:\+(\d*\.?\d+(?:e[+-]?\d+)?)p)?\](?:,?where|,)p=\((?:fo2|max\(fo2,0\)|max\(0,fo2\))\+2fc2\)/3\.?$").unwrap()
    });
    let from_cif = FORMULA.captures(&normalized).and_then(|captures| {
        let a = captures.get(1)?.as_str().parse::<f64>().ok()?;
        let b = captures
            .get(2)
            .map_or(Some(0.), |m| m.as_str().parse::<f64>().ok())?;
        (a.is_finite() && b.is_finite())
            .then_some(([a, b], "_refine_ls_weighting_details".to_string()))
    });
    if let (Some((x, _)), Some((y, _))) = (&active, &from_cif)
        && x.iter().zip(y).any(|(u, v)| (u - v).abs() > 5.1e-5)
    {
        return None;
    }
    active
        .or(from_cif)
        .filter(|(ab, _)| ab.iter().any(|&v| v > 0.))
}
pub(crate) fn starting_fractions(b: &Block, count: usize) -> Option<Vec<f64>> {
    let text = b.embedded("res");
    if !text.lines().any(|l| {
        let mut it = l.split_whitespace();
        it.next().is_some_and(|k| k.eq_ignore_ascii_case("HKLF")) && it.next() == Some("5")
    }) {
        return None;
    }
    let mut v = Vec::new();
    for (_, line) in formats::records(text) {
        let mut it = line.split('!').next()?.split_whitespace();
        if it.next().is_some_and(|x| x.eq_ignore_ascii_case("BASF")) {
            v.extend(it.take_while(|&x| x != "=").map(crate::cif::number))
        }
    }
    if v.is_empty() || v.len() + 1 != count || v.iter().any(|&x| !x.is_finite() || x <= 0.) {
        return None;
    }
    let first = 1. - v.iter().sum::<f64>();
    if first <= 0. {
        return None;
    }
    v.insert(0, first);
    Some(v)
}
pub(crate) fn configure_joint(
    request: &mut Value,
    a: &Args,
    r: &mut Report,
    domains: usize,
    start: Option<Vec<f64>>,
) -> Result<()> {
    if a.same_phase
        || a.twin_law.is_some()
        || start.is_some() && request.get("phase_relation").is_none()
    {
        request["phase_relation"] = json!("same_phase_supported");
        r.info(
            "joint_phase_evidence",
            if r.data.contains_key("twin_model") && a.twin_law.is_none() {
                "active HKLF4 TWIN and BASF"
            } else if a.twin_law.is_some() {
                "supplied one-phase twin law"
            } else if a.same_phase {
                "--same-phase"
            } else {
                "one structural model with HKLF 5 and BASF"
            },
        )
    }
    if let Some(x) = &a.domain_fractions {
        request["domain_fractions"] = json!(
            x.split(',')
                .map(|v| v.trim().parse::<f64>())
                .collect::<std::result::Result<Vec<_>, _>>()?
        );
    } else if request.get("domain_fractions").is_none()
        && let Some(v) = start
    {
        request["domain_fractions"] = json!(v);
        r.info("initial_domain_fractions_source", "BASF")
    }
    if a.refine_fractions
        || a.shelx_controls
            && r.info
                .get("initial_domain_fractions_source")
                .is_some_and(|v| v == "BASF")
            && request.get("refine_domain_fractions").is_none()
    {
        request["refine_domain_fractions"] = json!(true)
    }
    let free = request["refine_domain_fractions"]
        .as_bool()
        .unwrap_or(false);
    if let Some(values) = request.get("domain_fractions") {
        let v: Vec<f64> = serde_json::from_value(values.clone())?;
        ensure!(
            v.len() == domains
                && v.iter().all(|x| *x >= 0. && (!free || *x > 0.))
                && (v.iter().sum::<f64>() - 1.).abs() < 1e-10,
            "expected {domains} domain fractions summing to one, strictly positive for refinement"
        );
        r.put("initial_domain_fractions", v);
    }
    if domains > 1 && request["phase_relation"] != "same_phase_supported" {
        ensure!(
            a.command != "refine",
            "AriadneXL joint refinement requires a shared phase. For a confirmed twin use --same-phase or provide phase_relation in --options"
        );
        r.note("Confirm phase_relation in request.json before joint refinement");
    }
    r.count("domains", domains);
    r.info("refine_domain_fractions", free);
    Ok(())
}
fn xl_request(meta: &xprep::Metadata) -> Result<Value> {
    let z = meta.z.context("provide --z for the unit-cell inventory")?;
    let f = meta.sum.as_ref().context("supply --formula for solution")?;
    let mut elements = Vec::new();
    for (el, n) in formula(f)? {
        if matches!(el.as_str(), "H" | "D") {
            continue;
        }
        let x = z * n;
        ensure!(
            x > 0. && (x.round() - x).abs() < 1e-5 && x <= 500.,
            "integer whole-cell counts required for {el}"
        );
        elements.extend(std::iter::repeat_n(el, x.round() as usize));
    }
    ensure!(
        !elements.is_empty() && elements.len() <= 500,
        "provide 1 to 500 non-hydrogen atoms in the unit cell"
    );
    let [a, b, c, alpha, beta, gamma] = meta.p.context("missing cell")?;
    Ok(
        json!({"action":"autosolve","cell":{"a":a,"b":b,"c":c,"alpha":alpha,"beta":beta,"gamma":gamma},"hkl":"data.hkl","elements":elements,"spacegroup_candidates":meta.sg.iter().collect::<Vec<_>>()}),
    )
}
fn shell_input(meta: &xprep::Metadata, ops: &[Op]) -> Result<String> {
    let p = meta.p.context("missing cell")?;
    let w = meta.wl.context("supply --wavelength")?;
    let z = meta.z.context("supply --z")?;
    let formula = formula(meta.sum.as_ref().context("supply --formula")?)?;
    let elems = formula.keys().cloned().collect::<Vec<_>>().join(" ");
    let numbers = formula
        .values()
        .map(|v| format!("{}", v * z))
        .collect::<Vec<_>>()
        .join(" ");
    let cell = p
        .iter()
        .map(|x| format!("{x:.6}"))
        .collect::<Vec<_>>()
        .join(" ");
    Ok(format!(
        "TITL Ariadne Do\nCELL {w:.6} {cell}\nZERR {z} 0 0 0 0 0 0\n{}SFAC {elems}\nUNIT {numbers}\nTREF\nHKLF {}\nEND\n",
        formats::shelx_symmetry(ops)?,
        meta.hklf.unwrap_or(4)
    ))
}
pub fn run(path: &str, a: &Args) -> Result<Report> {
    run_source(path, a, None)
}
pub(crate) fn run_source(path: &str, a: &Args, source: Option<(&str, &Value)>) -> Result<Report> {
    let job_start = std::time::Instant::now();
    let mut r = Report::new(path, "", "rust");
    r.info("command", &a.command);
    if matches!(a.command.as_str(), "twins-status" | "twins-audit") {
        let action = if a.command == "twins-status" {
            "status"
        } else {
            "audit"
        };
        let exe = files::executable("ariadne-twin").context("set ARIADNE_TWINS")?;
        let result = external_json(
            Command::new(exe)
                .arg(action)
                .arg(Path::new(path).canonicalize()?),
            a.timeout,
        )?;
        r.info("engine", "Ariadne Pro Twins");
        r.put("twins", result);
        return Ok(r);
    }
    let out = a
        .out_dir
        .as_ref()
        .context("provide --out-dir NEW_DIRECTORY")?;
    let temp = files::staging(out)?;
    let dir = temp.path();
    if let Some((request_path, v)) = source {
        put(dir, "source-request.json", v)?;
        r.put("request",json!({"path":request_path,"action":v["action"],"id":v["id"],"source":"source-request.json"}));
    }
    let mut exp = Experiment::load(path, a)?;
    xprep::scale(&mut exp, a, &mut r)?;
    let (obs, trace) = crate::measurements::prepared(&exp, a, &mut r)?;
    if let Some(history) = trace {
        files::save(
            &dir.join("measurement-history.json"),
            serde_json::to_vec(&history)?,
        )?
    }
    let hklf = exp.data.hklf;
    let overlap = hklf == 5;
    ensure!(
        !(a.native_only && a.joint_backend == "ariadnexl"),
        "enable --allow-external for AriadneXL"
    );
    let protected = obs.iter().any(|o| !o.work());
    let work;
    let fit_rows = if protected {
        work = obs.iter().filter(|o| o.work()).cloned().collect::<Vec<_>>();
        r.note("The exported solver input contains working measurements only. Other observations are scored separately.");
        put(
            dir,
            "partition.json",
            &json!({"schema":"ariadne.partition/1","observations":obs}),
        )?;
        if !overlap
            && a.target == "ariadnexl"
            && obs.iter().all(|o| matches!(o.role(), "work" | "audit"))
        {
            files::save(
                &dir.join("reflections-all.json"),
                crate::xl::reflection_text(&obs)?,
            )?;
        }
        work.as_slice()
    } else {
        &obs
    };
    ensure!(
        !protected || a.joint_backend != "ariadnexl",
        "free and excluded observations require native refinement"
    );
    ensure!(
        overlap || !(a.same_phase || a.refine_fractions || a.domain_fractions.is_some()),
        "joint domain flags require HKLF5"
    );
    let domains = obs
        .iter()
        .map(|x| x.batch.unsigned_abs() as usize)
        .max()
        .unwrap_or(0);
    let mut start = None;
    let (text, scale) = hkl_text(fit_rows, overlap || fit_rows.iter().any(|x| x.batch != 0))?;
    let target = a.target.as_str();
    r.count("contributions", obs.len());
    r.count(
        "observations",
        if overlap {
            obs.iter().filter(|x| x.batch > 0).count()
        } else {
            obs.len()
        },
    );
    r.metric("hkl_output_scale", scale);
    r.info("target", target);
    r.info("output_dir", out.display());
    r.put("experiment", exp.meta.json());
    ensure!(
        exp.meta.wl.is_some_and(|w| w > 0. && w < 100.),
        "provide an explicit --wavelength in A"
    );
    if target == "twins" {
        ensure!(
            exp.meta.sum.is_some() && exp.meta.z.is_some() && exp.meta.sg.is_some(),
            "Twins requires formula, Z and space group"
        );
        let exe = files::executable("ariadne-twin")
            .context("install Ariadne Pro Twins 2.3 or set ARIADNE_TWINS")?;
        put(dir, "experiment.json", &exp.meta.json())?;
        files::save(&dir.join("data.hkl"), text)?;
        let result = external_json(
            Command::new(&exe).current_dir(dir).args([
                "prepare",
                "--hklf",
                &hklf.to_string(),
                "--case",
                &a.case,
                "--hkl",
                "data.hkl",
                "--meta",
                "experiment.json",
                "--out",
                "job",
            ]),
            a.timeout,
        )?;
        let job = dir.join("job");
        ensure!(
            job.join("manifest.json").is_file() && job.join("study").is_dir(),
            "unexpected Twins job format"
        );
        r.put("twins", result);
        r.info("program", exe.display());
        // Publish only the partitioned job. Retain no extra source model or
        // unpartitioned observations in the working tree.
        let publish = files::staging(out)?;
        for entry in job.read_dir()? {
            let entry = entry?;
            std::fs::rename(entry.path(), publish.path().join(entry.file_name()))?
        }
        files::publish(publish, out)?;
        return Ok(r);
    }
    ensure!(
        target == "ariadnexl" || a.command == "prepare",
        "refine and solve use AriadneXL"
    );
    let use_model = a.command != "solve"
        && (a.hkl.is_some()
            || a.fcf.is_some()
            || matches!(
                files::extension(path).as_str(),
                "cif" | "res" | "ins" | "spf" | "pdb"
            ));
    let mut generated = crate::hydrogen::Controls::default();
    let mut model_text = None;
    let mut original = None;
    if use_model {
        let s = files::read(path)?;
        let selected = formats::input(path, &s)?.into_iter().find(|b| {
            b.has("atom_site_label")
                && a.block
                    .as_ref()
                    .is_none_or(|k| b.name.eq_ignore_ascii_case(k))
        });
        if let Some(b) = selected {
            if let Some(t) = &exp.twin_model {
                start = t.fractions.clone()
            } else if overlap {
                start = starting_fractions(&b, domains)
            }
            let b = if let Some(change) = &exp.change {
                let source =
                    Model::make(&b, &mut Report::default()).context("invalid starting model")?;
                ensure!(
                    source.atoms.len() == b.col("atom_site_label").len(),
                    "invalid sites before transformation"
                );
                change.model(&b, &source)?
            } else {
                b
            };
            let m = Model::make(&b, &mut r).context("invalid structural model")?;
            r.block = b.name.clone();
            ensure!(
                m.atoms.len() == b.col("atom_site_label").len(),
                "invalid sites in structural model"
            );
            let mut clean = calibrate(&b, &m, &exp, &mut r)?;
            if target == "ariadnexl" {
                initialize_adps(&mut clean, &m, &a.adp, fit_rows.len(), false, &mut r)?;
                generated = crate::hydrogen::for_job(&mut clean, Some(&b), a, &obs, &exp, &mut r)?;
            }
            model_text = Some(if target == "shelx" {
                formats::shelx(&clean, &m, hklf)?
            } else {
                formats::block_text(&clean)?
            });
            original = Some(b);
        }
    }
    if a.command == "solve" && crate::phase::prefer(&exp, a) {
        let b = crate::phase::solve(&exp, &obs, a, &mut r)?;
        let m = Model::make(&b, &mut Report::default()).context("invalid solution model")?;
        let mut clean = calibrate(&b, &m, &exp, &mut r)?;
        initialize_adps(&mut clean, &m, &a.adp, fit_rows.len(), true, &mut r)?;
        generated = crate::hydrogen::for_job(&mut clean, None, a, &obs, &exp, &mut r)?;
        model_text = Some(formats::block_text(&clean)?);
        r.block = b.name.clone()
    }
    ensure!(
        a.hydrogen == "input" || model_text.is_some(),
        "requested hydrogen treatment needs a model or explicit native solution"
    );
    if let Some(table) = r.data.get("explicit_scattering") {
        put(dir, "scattering.json", table)?;
        if r.metrics
            .get("explicit_form_factors")
            .is_some_and(|v| *v > 0.)
        {
            ensure!(
                a.command == "prepare" || a.joint_backend != "ariadnexl",
                "explicit Cromer–Mann factors require the native backend"
            );
            r.note("Use model.cif and refined.cif to retain explicit Cromer–Mann coefficients. AriadneXL v1 JSON contains coordinates, ADPs and dispersion terms.");
        }
    }
    if let Some(h) = r.data.get("hydrogen") {
        put(dir, "hydrogen.json", h)?
    }
    if let Some(t) = r.data.get("measurement_treatment").cloned()
        && let Some(log) = r.data.get_mut("shelx_translation")
    {
        log["measurement_treatment"] = t
    }
    if let Some(h) = r.data.get("shelx_translation") {
        put(dir, "shelx-translation.json", h)?
    }
    ensure!(
        a.command != "refine" || model_text.is_some(),
        "refine requires a starting model and observations"
    );
    put(dir, "experiment.json", &exp.meta.json())?;
    let mut run = Vec::<String>::new();
    if target == "shelx" {
        let data = if let Some(s) = model_text {
            s
        } else {
            shell_input(&exp.meta, &exp.ops)?
        };
        files::save(&dir.join("model.ins"), data)?;
        files::save(&dir.join("model.hkl"), text)?;
    } else {
        files::save(&dir.join("data.hkl"), text)?;
        if !overlap {
            files::save(
                &dir.join("reflections.json"),
                crate::xl::reflection_text(fit_rows)?,
            )?;
        }
        let mut request = if let Some(model) = model_text {
            if !overlap || a.command == "prepare" {
                let b = crate::cif::parse(&model)?.remove(0);
                let m =
                    Model::make(&b, &mut Report::default()).context("invalid output structure")?;
                files::save(&dir.join("model.json"), crate::xl::export(&b, &m, &mut r)?)?;
            }
            files::save(&dir.join("model.cif"), model)?;
            if overlap {
                files::save(&dir.join("observations.json"), groups(fit_rows)?)?;
                json!({"action":"joint-refine","structure":"model.cif","observations":"observations.json"})
            } else {
                json!({"action":"refine","structure":"model.cif","hkl":"data.hkl","graphics":false})
            }
        } else {
            ensure!(
                !overlap,
                "a starting model or --target twins is required for HKLF5"
            );
            xl_request(&exp.meta)?
        };
        let control = controls(a, dir, &generated)?;
        if request["action"] == "refine" {
            run = vec![
                "ariadne-xtal".into(),
                "refine".into(),
                "model.cif".into(),
                "--hkl".into(),
                "data.hkl".into(),
                "--no-graphics".into(),
            ];
            run.extend(control);
        } else {
            run.extend([
                "ariadne-xtal".to_string(),
                "run".to_string(),
                "request.json".to_string(),
            ])
        }
        for k in ["options", "restraints", "constraints"] {
            let p = dir.join(format!("{k}.json"));
            if p.is_file() {
                let mut v: Value = serde_json::from_slice(&std::fs::read(p)?)?;
                if request["action"] == "autosolve" {
                    ensure!(
                        k == "options" && v.is_object(),
                        "autosolve accepts phasing_options, refinement_options and options"
                    );
                    for (key, value) in v.as_object().unwrap() {
                        ensure!(
                            matches!(
                                key.as_str(),
                                "phasing_options" | "refinement_options" | "options"
                            ),
                            "unexpected autosolve control {key}"
                        );
                        request[key] = value.clone();
                    }
                    continue;
                }
                if k == "options" && overlap {
                    for field in [
                        "phase_relation",
                        "domain_fractions",
                        "refine_domain_fractions",
                    ] {
                        if let Some(val) = v.as_object_mut().unwrap().remove(field) {
                            request[field] = val
                        }
                    }
                }
                request[k] = v
            }
        }
        if overlap && exp.twin_model.is_none() {
            crate::twin::overlaps(&exp.cell, &obs, original.as_ref(), &mut r)
        }
        if overlap {
            configure_joint(&mut request, a, &mut r, domains, start)?
        }
        put(dir, "request.json", &request)?;
        r.info("action", request["action"].as_str().unwrap());
        r.put("invocation", &run);
        if a.command == "refine" || a.command == "solve" {
            let prepared = job_start.elapsed();
            let need_external = request["action"] == "autosolve";
            ensure!(
                !need_external
                    || (!a.native_only
                        && !protected
                        && matches!(a.joint_backend.as_str(), "auto" | "ariadnexl")
                        && a.joint_weights.is_none()),
                "external autosolve requested or no supported native phasing inventory. Use --phasing patterson or dual-space with an explicit space group and unit-cell inventory"
            );
            let native = if !need_external && a.joint_backend != "ariadnexl" {
                let mut options = a.clone();
                if a.joint_weights.as_deref() == Some("reported") {
                    let ([u,v],source)=original.as_ref().and_then(reported_weights)
                        .context("no unambiguous two-term WGHT record. Supply explicit --joint-weights a,b and --weight-units measured or absolute")?;
                    options.joint_weights = Some(format!("{u},{v}"));
                    options.weight_units = Some("absolute".to_string());
                    r.info("weight_source", source);
                }
                match crate::joint::run(dir, &options, &obs, &request) {
                    Ok(v) => Some(v),
                    Err(e)
                        if e.is::<crate::joint::RequiresXl>()
                            && !a.shelx_controls
                            && !r.data.contains_key("solvent_factors")
                            && request["options"].get("swat").is_none()
                            && request["options"].get("extinction").is_none()
                            && a.hydrogen == "input"
                            && !protected
                            && a.joint_backend == "auto"
                            && a.joint_weights.is_none()
                            && a.strategy == "direct"
                            && !a.native_only
                            && !r
                                .metrics
                                .get("explicit_form_factors")
                                .is_some_and(|v| *v > 0.)
                            && xl_python().is_some()
                            && !dir.join("refined.json").exists() =>
                    {
                        r.note(format!("Using AriadneXL for refinement: {e:#}"));
                        None
                    }
                    Err(e) => return Err(e),
                }
            } else {
                None
            };
            let (result, payload, archive) = if let Some((result, payload, archive)) = native {
                r.info("refinement_engine", "Ariadne Do");
                r.info(
                    "joint_backend",
                    result["summary"]["numeric_backend"].as_str().unwrap_or(""),
                );
                (result, Some(payload), Some(archive))
            } else {
                ensure!(!a.native_only, "external refinements disabled");
                let py = xl_python().context(
                    "set ARIADNE_XL_PYTHON to the interpreter in the AriadneXL environment",
                )?;
                let result = external_json(
                    Command::new(&py)
                        .current_dir(dir)
                        .args(["-I", "-B", "-c", include_str!("ariadnexl.py")])
                        .env("OMP_NUM_THREADS", "1")
                        .env("OPENBLAS_NUM_THREADS", "1")
                        .env("VECLIB_MAXIMUM_THREADS", "1"),
                    a.timeout,
                )?;
                r.info("refinement_engine", "AriadneXL");
                r.info("interpreter", py.display());
                (result, None, None)
            };
            let solved = job_start.elapsed();
            if result["summary"]["success"] == false || result["model_written"] == false {
                r.add(
                    'B',
                    "REFINE.UNRESOLVED",
                    "Refinement returned an unconverged or unresolved solution",
                )
            }
            // Export the full covariance and residuals while validating
            // the independent CIF. Join before publishing the staged job.
            let post = std::thread::scope(|scope| -> Result<_> {
                let writer = archive.map(|archive| scope.spawn(move || archive.write(dir)));
                let checked = crate::post::run(
                    dir,
                    a,
                    &exp,
                    original.as_ref(),
                    &result,
                    &mut r,
                    payload,
                    &obs,
                );
                if let Some(handle) = writer {
                    handle
                        .join()
                        .map_err(|_| anyhow::anyhow!("joint result writer panicked"))??;
                }
                ensure!(
                    dir.join("result.json").is_file(),
                    "missing refinement result"
                );
                Ok(checked)
            })?;
            if let Err(e) = post {
                r.error = true;
                r.add('A', "POSTCHECK.ERROR", format!("{e:#}"));
                let _ = std::fs::remove_file(dir.join(".post.json"));
            }
            {
                let checked = job_start.elapsed();
                r.put("job_timing_ms",json!({"prepare":prepared.as_secs_f64()*1e3,"fit_and_projection":(solved-prepared).as_secs_f64()*1e3,
                    "postcheck_and_export":(checked-solved).as_secs_f64()*1e3}));
            }
            r.put("calculation", result);
            crate::replay::write(dir, a, Some(hklf), &r)?;
            crate::agent::record(dir, out, &mut r)?;
        }
    }
    let mut contents = dir
        .read_dir()?
        .filter_map(|entry| {
            entry
                .ok()
                .map(|p| p.file_name().to_string_lossy().to_string())
        })
        .collect::<Vec<_>>();
    contents.sort();
    let mut manifest = json!({"tool":"ariadne-do","version":VERSION,"source":path,"reflections":exp.data.source,
        "target":target,"hklf":hklf,"file_scale":scale,"rows":obs.len(),"files":contents,"invocation":run,"notes":r.notes});
    manifest["operation"] = json!({"command":a.command,"hydrogen":a.hydrogen,"h_sites":a.h_sites,"block":r.block,"adp":a.adp,
        "source_format":exp.data.format,"input_basis":rows(exp.input_basis),"intensity_scale":exp.input_scale,
        "resolution_A":[a.d_min,a.d_max],"merge":a.merge,"friedel":a.friedel,"omit_absent":a.omit_absent,
        "scale_model":a.scale_model,"scale_batches":a.scale_batches,"combine":a.combine,
        "reindex":a.reindex,"shift":a.shift,"requested_backend":a.joint_backend,"same_phase":a.same_phase,
        "requested_refine_fractions":a.refine_fractions,"refine_fractions":r.info.get("refine_domain_fractions").map_or(a.refine_fractions,|s|s=="true"),"domain_fractions":a.domain_fractions,
        "phase_evidence":r.info.get("joint_phase_evidence"),"initial_domain_fractions":r.data.get("initial_domain_fractions"),
        "joint_weights":a.joint_weights,"weight_cycles":a.weight_cycles,"weight_units":a.weight_units,
        "partition":r.data.get("partition"),"observed_twin_laws":r.data.get("observed_twin_laws"),"work_file_rows":fit_rows.len(),"rules":a.rules,"reference":a.reference,"validation_engine":r.info.get("validation_engine"),
        "role_counts":r.data.get("observation_roles"),"file_invocation_is":"AriadneXL interchange command"});
    if let Some(value) = r.data.get("request") {
        manifest["source_request"] = value.clone()
    }
    manifest["operation"]["reflection_counts"] = r
        .data
        .get("reflection_counts")
        .cloned()
        .unwrap_or(Value::Null);
    manifest["operation"]["measurement_treatment"] = r
        .data
        .get("measurement_treatment")
        .cloned()
        .unwrap_or(Value::Null);
    manifest["operation"]["shelx_reduction"] = json!(a.shelx_reduction);
    manifest["operation"]["solvent_factors"] = r
        .data
        .get("solvent_factors")
        .cloned()
        .unwrap_or(Value::Null);
    manifest["operation"]["intensity_correction"] = r
        .data
        .get("intensity_correction")
        .cloned()
        .unwrap_or(Value::Null);
    manifest["operation"]["shelx_controls"] = json!(a.shelx_controls);
    manifest["operation"]["twin_model"] = r.data.get("twin_model").cloned().unwrap_or(Value::Null);
    if manifest["operation"]["measurement_treatment"]["merge"] == true {
        manifest["operation"]["merge"] = json!(true)
    } else if let Some(offset) = exp.data.source_offset {
        manifest["source_lines"] =
            json!({"path":path,"field":"_shelx_hkl_file","offset":offset,"base":1});
    } else if exp.data.format.starts_with("HKLF")
        && a.combine.is_empty()
        && !a.merge
        && exp.data.source != "embedded HKL"
    {
        manifest["source_lines"] = json!({"path":exp.data.source,"offset":0,"base":1});
    }
    if let Some(d) = r.data.get("decision") {
        manifest["refinement"] = json!({"engine":d["engine"],"backend":d["backend"],
            "strategy":d["strategy"],"weighting":d["weighting"],"weight_source":r.info.get("weight_source"),
            "post_check":a.post_check,"selected_start":d["selected_start"],"start_fractions":a.start_fractions});
    }
    put(dir, "manifest.json", &manifest)?;
    r.put("manifest", manifest);
    files::publish(temp, out)?;
    Ok(r)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn reported_formula_and_instruction_provenance() {
        let mut b = Block::default();
        let correct = r"w=1/[\s^2^(Fo^2^)+(0.0500P)^2^+2.5000P] where P=(Fo^2^+2Fc^2^)/3";
        for wrong in [
            correct.replace("/3", "/4"),
            correct.replace("1/[", "2/["),
            correct.replace("2Fc", "4Fc"),
            correct.replace("2.5000P", "2.5000P+0.1"),
            format!("{correct} (measured units)"),
        ] {
            b.set("refine_ls_weighting_details", wrong);
            assert!(reported_weights(&b).is_none());
        }
        b.set("refine_ls_weighting_details", correct);
        assert_eq!(reported_weights(&b).unwrap().0, [0.05, 2.5]);
        b.set(
            "shelx_res_file",
            "TITL anything\nWGHT 0.05 =\n2.5 ! used\nHKLF 5\nEND\nWGHT 0.11 0.75",
        );
        b.value_lines.insert("shelx_res_file".to_owned(), 100);
        assert_eq!(
            reported_weights(&b),
            Some(([0.05, 2.5], "active WGHT record, line 101".into()))
        );
        b.set("shelx_res_file", "WGHT 0.05 2.61\nHKLF 5");
        assert!(reported_weights(&b).is_none());
        b.set("shelx_res_file", "WGHT 0.05 2.5 0.2 0 0 0\nHKLF 5");
        assert!(reported_weights(&b).is_none());
        b.set("shelx_res_file", "END\nWGHT 1.1 5.2");
        assert_eq!(reported_weights(&b).unwrap().0, [0.05, 2.5]);
    }
}
