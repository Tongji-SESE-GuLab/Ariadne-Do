use crate::{
    alerts,
    cif::{self, Block},
    diffraction, files, geometry,
    graph::Graph,
    lattice::*,
    model::Model,
    options::Args,
    reflection::{Data, check_pair},
    report::*,
    validation,
};
use anyhow::{Context, Result, bail, ensure};
pub(crate) fn reference(path: &str, block: Option<&str>) -> Result<Report> {
    let mut reports = alerts::import(path, &files::read(path)?)?.reports;
    if let Some(id) = block
        && reports.len() > 1
    {
        reports.retain(|r| r.block.eq_ignore_ascii_case(id))
    }
    ensure!(reports.len() == 1, "select a single reference block");
    Ok(reports.remove(0))
}
pub fn run(a: &Args) -> Document {
    let mut reports = Vec::new();
    if matches!(a.command.as_str(), "doctor" | "catalog") {
        let result = if a.command == "doctor" {
            crate::tools::doctor(a)
        } else {
            crate::tools::codes(a)
        };
        return Document::new(vec![
            result.unwrap_or_else(|e| Report::failed(&a.command, format!("{e:#}"))),
        ]);
    }
    if a.command == "compare" && a.files.len() == 2 && a.reference.is_none() {
        let result = (|| -> Result<Report> {
            let mut actual = reference(&a.files[0], a.block.as_deref())?;
            let reference = reference(&a.files[1], a.block.as_deref())?;
            attach(&mut actual, &reference)?;
            Ok(actual)
        })();
        return Document::new(vec![
            result.unwrap_or_else(|e| Report::failed(&a.files[0], format!("{e:#}"))),
        ]);
    }
    for path in &a.files {
        match one(path, a) {
            Ok(mut result) => reports.append(&mut result),
            Err(e) => reports.push(Report::failed(path, format!("{e:#}"))),
        }
    }
    Document::new(reports)
}
pub(crate) fn attach(r: &mut Report, reference: &Report) -> Result<()> {
    if let (Some(x), Some(y)) = (r.data.get("cell"), reference.data.get("cell")) {
        let a: [f64; 6] = serde_json::from_value(x.clone())?;
        let b: [f64; 6] = serde_json::from_value(y.clone())?;
        for (i, &p) in a.iter().enumerate() {
            ensure!(
                (p - b[i]).abs() <= if i < 3 { p * 0.005 } else { 0.2 },
                "reference report cell mismatch at {}",
                CELL_TAGS[i]
            )
        }
    }
    if !r.block.is_empty()
        && !reference.block.is_empty()
        && !r.block.eq_ignore_ascii_case(&reference.block)
    {
        r.note(format!(
            "Reference block {} differs from {}",
            reference.block, r.block
        ))
    }
    let doi = match (r.info.get("doi"), reference.info.get("doi")) {
        (Some(x), Some(y)) => Some(x.eq_ignore_ascii_case(y)),
        _ => None,
    };
    let block = (!r.block.is_empty() && !reference.block.is_empty())
        .then(|| r.block.eq_ignore_ascii_case(&reference.block));
    let cell = (r.data.contains_key("cell") && reference.data.contains_key("cell")).then_some(true);
    if doi == Some(false) {
        r.note("The reference article DOI differs from the model DOI")
    }
    r.finish();
    let mut comparison = alerts::compare(r, reference);
    comparison["identity"] = serde_json::json!({"cell_compatible":cell,"article_doi_match":doi,"block_name_match":block,
        "actual_block":r.block,"reference_block":reference.block,"actual_doi":r.info.get("doi"),"reference_doi":reference.info.get("doi")});
    r.put("comparison", comparison);
    r.put("reference", reference);
    Ok(())
}
fn one(path: &str, a: &Args) -> Result<Vec<Report>> {
    if path == "-"
        && matches!(a.command.as_str(), "list" | "table")
        && a.items
            .as_deref()
            .is_some_and(|s| crate::tables::item(s) == Some("radii"))
    {
        return Ok(vec![crate::tables::radii(a)?]);
    }
    if a.command == "review" {
        let mut opts = a.clone();
        if std::path::Path::new(path).is_dir() {
            ensure!(
                a.fcf.is_none()
                    && a.hkl.is_none()
                    && a.reference.is_none()
                    && a.covariance.is_none()
                    && a.engine == "native",
                "the fitted job supplies its recorded validation. Use its analysis.cif to run a new check"
            );
            opts.topic = "review".into();
            return Ok(vec![crate::agent::evidence(path, &opts)?]);
        }
        opts.command = "report".into();
        let mut reports = one(path, &opts)?;
        for r in &mut reports {
            r.info("command", "review")
        }
        return Ok(reports);
    }
    let cmd = a.command.as_str();
    if matches!(cmd, "rotation" | "patterson")
        || crate::patterson::measured(a, path)
            && (cmd == "draw" && a.style == "reciprocal"
                || cmd == "powder"
                || matches!(cmd, "map" | "contour") && a.map_type == "patterson")
    {
        return Ok(vec![crate::patterson::run(path, a)?]);
    }
    if a.command == "substructure" {
        return Ok(vec![crate::marker::run(path, a)?]);
    }
    if a.command == "compare-fits" {
        return Ok(vec![crate::agent::paired::run(path, a)?]);
    }
    if a.command == "integrate" {
        return Ok(vec![crate::pixel::run(path, a)?]);
    }
    if let Some(g) = &a.observations {
        return Ok(vec![crate::request::grouped(path, g, a)?]);
    }
    if a.command == "run" {
        return Ok(vec![crate::request::run(path, a)?]);
    }
    if a.command == "evidence" {
        return Ok(vec![crate::agent::evidence(path, a)?]);
    }
    if a.command == "inspect" {
        if path != "-"
            && files::extension(path) == "json"
            && a.hkl.is_none()
            && a.fcf.is_none()
            && serde_json::from_slice::<serde_json::Value>(&files::bytes(path)?)
                .is_ok_and(|v| v["action"].is_string() && v.get("atoms").is_none())
        {
            return Ok(vec![crate::request::inspect(path, a)?]);
        }
        return Ok(vec![crate::agent::inspect(path, a)?]);
    }
    if a.command == "official" {
        return crate::tools::official(path, a);
    }
    if matches!(
        a.command.as_str(),
        "prepare" | "refine" | "solve" | "twins-status" | "twins-audit"
    ) {
        return Ok(vec![crate::jobs::run(path, a)?]);
    }
    if a.command == "absorption" {
        return Ok(vec![crate::absorption::run(path, a)?]);
    }
    if a.command == "phase" {
        return Ok(vec![crate::phase::run(path, a)?]);
    }
    if matches!(a.command.as_str(), "xprep" | "reduce") {
        return Ok(vec![crate::xprep::run(path, a)?]);
    }
    let ext = files::extension(path);
    let mut out = if a.command == "read"
        || matches!(a.command.as_str(), "report" | "compare" | "tui")
            && (matches!(ext.as_str(), "html" | "htm" | "txt" | "chk")
                || ext == "json" && !crate::xl::looks_like_model(&files::read(path)?))
    {
        let mut v = alerts::import(path, &files::read(path)?)?.reports;
        if let Some(block) = &a.block {
            if v.len() == 1 && v[0].block.is_empty() {
                v[0].block = block.clone()
            }
            v.retain(|r| r.block.eq_ignore_ascii_case(block));
            ensure!(!v.is_empty(), "report block {block} not found")
        }
        v
    } else if a.engine == "platon" {
        local_platon(path, a)?
    } else {
        native(path, a)?
    };
    if let Some(p) = &a.reference {
        ensure!(out.len() == 1, "a comparison requires one structure");
        let baseline = reference(p, a.block.as_deref())?;
        ensure!(
            !out[0].error,
            "calculation failed before comparison: {}",
            out[0]
                .findings
                .last()
                .map_or("input error", |f| f.message.as_str())
        );
        attach(&mut out[0], &baseline)?;
        if a.engine == "checkcif" {
            ensure!(
                baseline
                    .info
                    .get("engine")
                    .is_some_and(|e| e.starts_with("checkcif")),
                "select a saved checkCIF report"
            );
            let native = &mut out[0];
            ensure!(
                native.info.get("engine").is_some_and(|e| e == "rust"),
                "--engine checkcif needs a structural input, use compare for saved reports"
            );
            let id = &native.data["comparison"]["identity"];
            ensure!(
                id["article_doi_match"] != false,
                "reference and model have different article DOIs"
            );
            ensure!(
                id["block_name_match"] != false || id["cell_compatible"] == true,
                "reference and model block names differ without matching cells"
            );
            let engine = baseline.info.get("engine").unwrap().clone();
            let findings = std::mem::take(&mut native.findings);
            native.put("native_findings", findings);
            native.findings = baseline.findings;
            native.info("engine", engine);
            native.info("alert_source", &baseline.file);
            native.info("metrics_source", "rust");
            native.info("comparison_direction", "Rust vs imported reference")
        }
    } else if a.command == "compare" {
        bail!("compare requires two reports or --reference")
    }
    Ok(out)
}
fn local_platon(path: &str, a: &Args) -> Result<Vec<Report>> {
    let executable =
        files::executable("platon").context("install PLATON or specify ARIADNE_PLATON")?;
    let input = files::read(path)?;
    let blocks = cif::parse(&input)?;
    let structures = blocks.iter().filter(|b| b.structure()).collect::<Vec<_>>();
    ensure!(!structures.is_empty(), "no structural CIF block");
    let temp = tempfile::tempdir()?;
    files::save(&temp.path().join("sample.cif"), &input)?;
    if let Some(f) = &a.fcf {
        ensure!(
            structures.len() == 1,
            "pair one structural block with an FCF"
        );
        let s = files::read(f)?;
        let (_, fb) = Data::parse(&s, f, None)?;
        let cell = Cell::new(CELL_TAGS.map(|k| structures[0].num(k)))?;
        check_pair(&cell, &fb.context("use an FCF table for --engine platon")?)?;
        files::save(&temp.path().join("sample.fcf"), &s)?;
    }
    ensure!(
        a.hkl.is_none() && a.map.is_none(),
        "use --fcf for local PLATON validation and native mode for map export"
    );
    let (ok, stdout, stderr) = files::run(
        std::process::Command::new(&executable)
            .current_dir(temp.path())
            .args(["-U", "sample.cif"]),
        a.timeout,
    )?;
    let chk = temp.path().join("sample.chk");
    ensure!(
        ok && chk.exists(),
        "PLATON failed: {stdout:.500} {stderr:.500}"
    );
    let raw = std::fs::read(&chk)?;
    let mut imported = alerts::import(path, &alerts::decode(&raw))?.reports;
    if let Some(id) = &a.block {
        imported.retain(|r| r.block.eq_ignore_ascii_case(id));
        ensure!(
            !imported.is_empty(),
            "PLATON report missing requested block"
        )
    }
    for r in &mut imported {
        r.info("engine", "platon");
        r.info("program", executable.display());
        for f in &mut r.findings {
            f.source = "platon-local".into()
        }
        if let Some(f) = &a.fcf {
            r.info("fcf", f)
        }
        if a.full {
            r.put("platon_stdout", &stdout);
            if !stderr.is_empty() {
                r.put("platon_stderr", &stderr)
            }
        }
    }
    if let Some(dir) = &a.out_dir
        && a.command == "check"
    {
        std::fs::create_dir(dir)?;
        for ext in ["chk", "ckf", "vrf", "ps"] {
            let src = temp.path().join(format!("sample.{ext}"));
            if src.is_file() {
                files::save(&dir.join(format!("validation.{ext}")), std::fs::read(src)?)?
            }
        }
    }
    Ok(imported)
}
pub fn read_data(a: &Args, b: &Block) -> Result<Option<(Data, Option<Block>)>> {
    if let Some(path) = a.fcf.as_ref().or(a.hkl.as_ref()) {
        let card = if a.hkl.is_some() {
            crate::basis::shelx_card(b)?
        } else {
            None
        };
        let mut data = crate::exchange::load(path, a, a.hklf.or(card.map(|v| v.0)))?;
        if data.1.is_none()
            && let Some((_, h, scale)) = card
        {
            crate::basis::raw_transform(&mut data.0, h, scale)?
        }
        if a.fcf.is_some() {
            ensure!(
                data.1
                    .as_ref()
                    .is_some_and(|b| b.has("refln_index_h") || b.has("diffrn_refln_index_h")),
                "--fcf requires a CIF reflection loop, use --hkl for other formats"
            )
        }
        Ok(Some(data))
    } else if Data::has_measurements(b) && (!a.shelx_reduction || b.embedded("hkl").is_empty()) {
        Ok(Some((Data::from_block(b, "CIF")?, None)))
    } else if !b.embedded("hkl").is_empty()
        && (a.deep
            || matches!(
                a.command.as_str(),
                "inspect"
                    | "refine"
                    | "prepare"
                    | "xprep"
                    | "substructure"
                    | "solve"
                    | "reflections"
                    | "twin"
                    | "absolute"
                    | "patterson"
                    | "rotation"
                    | "map"
                    | "powder"
                    | "draw"
                    | "contour"
                    | "hydrogen"
                    | "symmetry"
                    | "newsym"
                    | "tui"
            ))
    {
        let card = crate::basis::shelx_card(b)?;
        let mut data = Data::hkl(
            b.embedded("hkl"),
            "embedded HKL",
            a.hklf.or(card.map(|v| v.0)),
        )?;
        data.source_offset = b
            .value_lines
            .get("shelx_hkl_file")
            .and_then(|n| n.checked_sub(1));
        if let Some((_, h, scale)) = card {
            crate::basis::raw_transform(&mut data, h, scale)?
        }
        Ok(Some((data, None)))
    } else {
        Ok(None)
    }
}
fn native(path: &str, a: &Args) -> Result<Vec<Report>> {
    let input = files::read(path)?;
    let mut blocks = crate::formats::input(path, &input)?;
    let period = |b: &Block| -> Option<u32> {
        for tag in [
            "journal_date_recd_electronic",
            "audit_creation_date",
            "journal_date_accepted",
            "journal_year",
        ] {
            let date = b.get(tag).trim();
            let Some(year) = date.get(..4).and_then(|s| s.parse::<u32>().ok()) else {
                continue;
            };
            if !(1900..=2100).contains(&year) {
                continue;
            }
            let month = date
                .get(5..7)
                .and_then(|s| s.parse::<u32>().ok())
                .filter(|n| (1..=12).contains(n))
                .unwrap_or(6);
            return Some(year * 100 + month);
        }
        None
    };
    // Deposited publication metadata can follow the model. A single
    // independent publication block is sufficient regardless of its name.
    let mut publications = blocks.iter().filter(|b| {
        !b.structure()
            && (b.has("journal_paper_doi")
                || b.has("journal_date_recd_electronic")
                || b.has("publ_author_name"))
    });
    let publication = publications
        .next()
        .filter(|_| publications.next().is_none());
    let header = blocks
        .iter()
        .find(|b| b.name.eq_ignore_ascii_case("global") && !b.structure())
        .or(publication);
    let global = header.and_then(period);
    let article = header
        .map(|b| b.get("journal_paper_doi").to_string())
        .unwrap_or_default();
    let fields = header.map(|b| validation::Submission::read(b));
    let mut long = std::collections::HashMap::<usize, Vec<[usize; 2]>>::new();
    if a.mode == "experiment" && blocks.first().is_some_and(|b| b.header_line > 0) {
        let mut k = 0;
        for (i, line) in input.lines().enumerate() {
            while k + 1 < blocks.len() && blocks[k + 1].header_line <= i + 1 {
                k += 1
            }
            let text = line.trim_end();
            if text.len() > 80 {
                let n = text.chars().count();
                if n > 80 {
                    long.entry(blocks[k].header_line)
                        .or_default()
                        .push([i + 1, n])
                }
            }
        }
    }
    blocks.retain(|b| {
        b.structure()
            && a.block
                .as_ref()
                .is_none_or(|x| b.name.eq_ignore_ascii_case(x))
    });
    if blocks.is_empty() {
        if a.block.is_some() {
            bail!("requested structural block not found")
        }
        let mut r = Report::new(path, "", "rust");
        r.add(
            'A',
            "CIF.NO_STRUCTURE",
            "No small-molecule structure block found",
        );
        return Ok(vec![r]);
    }
    if a.fcf.is_some()
        || a.hkl.is_some()
        || a.covariance.is_some()
        || a.out_dir.is_some()
        || a.map.is_some()
        || a.fab.is_some()
    {
        ensure!(
            blocks.len() == 1,
            "select one structural block for pairing or export"
        )
    }
    let mut output = Vec::new();
    for mut b in blocks {
        let mut r = Report::new(path, &b.name, "rust");
        r.info("command", &a.command);
        let doi = b.get("journal_paper_doi");
        let doi = if doi.is_empty() {
            article.as_str()
        } else {
            doi
        };
        if let Some(pos) = doi.find("10.") {
            r.info("doi", doi[pos..].trim_end_matches('.'))
        }
        if a.rules == "archive" {
            let inferred = period(&b).or(global);
            let (date, source) = if let Some(d) = &a.as_of {
                (d.replace('-', "").parse::<u32>()?, "argument")
            } else if let Some(v) = inferred {
                (v, "CIF date")
            } else {
                (201206, "default")
            };
            r.info("archive_period", date);
            r.info("period_source", source);
            r.info(
                "historical_rules",
                "Estimated from reference periods in public IUCr archives",
            )
        }
        if let Some(lines) = long.remove(&b.header_line) {
            r.count("cif_lines_over_80", lines.len());
            r.plat(
                802,
                'G',
                format!("{} input records extend past column 80", lines.len()),
            );
            r.evidence(serde_json::json!({"columns":["line","characters"],"records":lines}));
        }
        if let Err(e) = process(&mut b, a, &mut r, false) {
            r.error = true;
            r.add('A', "INPUT.ERROR", format!("{e:#}"))
        }
        if !r.error
            && matches!(
                a.command.as_str(),
                "report" | "check" | "compare" | "analyze" | "tui"
            )
            && (a.profile == "publication" || a.rules == "archive" && a.mode == "experiment")
        {
            let local = validation::Submission::read(&b);
            fields
                .as_ref()
                .unwrap_or(&local)
                .check(&mut r, a.profile == "publication");
        }
        r.locate(&b);
        if a.map.is_some() && !r.info.contains_key("map") {
            r.error = true;
            r.add('A', "MAP.ERROR", "No map written")
        }
        output.push(r)
    }
    Ok(output)
}
pub(crate) fn process(b: &mut Block, a: &Args, r: &mut Report, derived: bool) -> Result<()> {
    with_covariance(b, a, r, derived, None, None)
}
pub(crate) fn with_covariance(
    b: &mut Block,
    a: &Args,
    r: &mut Report,
    derived: bool,
    existing: Option<std::sync::Arc<crate::covariance::Physical>>,
    publication: Option<&std::path::Path>,
) -> Result<()> {
    let exp = a.mode == "experiment";
    r.info("rules", &a.rules);
    let mut model = Model::make(b, r);
    if let Some(cov) = existing {
        let m = model.as_mut().context("missing refined model")?;
        r.info("covariance", "covariance.json");
        r.count("covariance_parameters", cov.dataset.parameters.len());
        r.count("covariance_unavailable", cov.dataset.unavailable.len());
        r.info("uncertainties", crate::uncertainty::CORRELATED);
        m.covariance = Some(cov);
    } else if let Some(path) = &a.covariance {
        let m = model
            .as_mut()
            .context("a structural model is required for a covariance file")?;
        m.covariance = Some(crate::covariance::Physical::read(path, m, r)?);
        r.info("uncertainties", crate::uncertainty::CORRELATED);
    }
    if derived {
        let m = model.as_ref().context("invalid refined structure")?;
        r.info("mode", &a.mode);
        reflection_check(m, b, a, r, true)?;
        for (metric, tag) in [
            ("map_min", "refine_diff_density_min"),
            ("map_max", "refine_diff_density_max"),
            ("map_rms", "refine_diff_density_rms"),
            ("observed_coverage", "diffrn_measured_fraction_theta_max"),
        ] {
            if b.get(tag).is_empty()
                && let Some(&v) = r.metrics.get(metric)
            {
                b.set(tag, format!("{v:.7}"))
            }
        }
    }
    validation::basic(b, model.as_ref(), r, exp);
    let Some(m) = model else {
        if !matches!(a.command.as_str(), "check" | "report" | "tui") {
            bail!("a complete, valid structural model is required")
        }
        return Ok(());
    };
    let cmd = a.command.as_str();
    if cmd == "newsym" {
        return crate::addsym::symmetrize::run(b, &m, a, r);
    }
    if cmd == "transform" || cmd == "convert" && crate::basis::active(a) {
        return crate::basis::run(b, &m, a, r);
    }
    if matches!(cmd, "list" | "table") {
        return crate::tables::run(&m, b, a, r);
    }
    if cmd == "tls" {
        return crate::tls::run(&m, b, a, r);
    }
    if cmd == "draw" {
        return crate::draw::run(&m, b, a, r);
    }
    if cmd == "powder" {
        return crate::powder::simulate(b, &m, a, r);
    }
    if cmd == "void" {
        return crate::solvent::voids(&m, a, r);
    }
    if cmd == "hydrogen" {
        return crate::hydrogen::run(b, &m, a, r);
    }
    if cmd == "convert" {
        return crate::formats::export(b, &m, a, r);
    }
    if a.full {
        r.put(
            "atoms",
            m.atoms.iter().map(|x| x.species()).collect::<Vec<_>>(),
        );
        r.put(
            "symmetry_operations",
            m.ops.iter().map(Op::xyz).collect::<Vec<_>>(),
        );
        r.put("cell_matrix_A", rows(m.c.a));
    }
    if matches!(
        cmd,
        "measure" | "line" | "centroid" | "ring" | "plane" | "fit"
    ) {
        return geometry::interactive(&m, b, a, r);
    }
    if cmd == "nonsym" {
        let g = Graph::configured(&m, b, a, r)?;
        let fragments = crate::fragments::analyze(&m, &g, r, true, true);
        return crate::fragments::nonsym(&m, &g, &fragments, a.tolerance, r);
    }
    if cmd == "stereo" {
        let g = Graph::configured(&m, b, a, r)?;
        crate::stereo::run(&m, &g, r, true, true);
        return Ok(());
    }
    if cmd == "coordination" {
        let g = Graph::configured(&m, b, a, r)?;
        g.summarize(&m, r, true);
        return crate::coordination::run(&m, &g, r, true, true, a.atoms.as_deref());
    }
    let deep = a.deep
        || matches!(
            cmd,
            "geometry" | "symmetry" | "twin" | "absolute" | "tui" | "void"
        );
    if deep {
        let g = Graph::configured(&m, b, a, r)?;
        g.summarize(&m, r, a.full);
        if derived {
            crate::publication::annotate(b, &m, &g, r)?
        }
        validation::instructions(b, &m, r, exp);
        let compatibility;
        let checks = if exp
            && !r.scientific()
            && a.bond_radii.is_none()
            && a.join.is_empty()
            && a.detach.is_empty()
        {
            compatibility = Graph::compatibility(&m, b, a, r)?;
            &compatibility
        } else {
            &g
        };
        if exp {
            validation::metadata(b, &m, &g, r);
            if matches!(cmd, "check" | "report" | "analyze" | "tui")
                && let Err(e) = crate::solvent::validate(&m, a, r)
            {
                r.note(format!("Solvent void check: {e}"))
            }
        }
        validation::chemistry(b, &m, &g, checks, r, exp, a.full);
        crate::coordination::run(&m, &g, r, a.full, exp, None)?;
        crate::stereo::run(&m, &g, r, a.full, exp);
        if exp
            && r.current()
            && r.findings.iter().any(|f| f.code == "PLAT791")
            && b.get("chemical_absolute_configuration").is_empty()
        {
            r.plat(
                35,
                'B',
                "Missing _chemical_absolute_configuration for a chiral molecule in a Sohncke group",
            );
            r.evidence(serde_json::json!({"field":"_chemical_absolute_configuration",
                "stereocentres":r.metrics.get("stereocentres"),"codes":["rm","ad","rmad","syn","unk"]}))
        }
        let fragments = crate::fragments::analyze(&m, &g, r, a.full, exp);
        if a.full && matches!(cmd, "analyze" | "symmetry" | "tui") {
            crate::fragments::nonsym(&m, &g, &fragments, a.tolerance, r)?
        }
        geometry::tables(&m, b, checks, r, exp);
        if a.full && matches!(cmd, "geometry" | "analyze" | "tui") {
            geometry::list(&m, b, &g, a, r)?
        }
        if !matches!(cmd, "geometry" | "void") {
            crate::addsym::search(&m, r, a.tolerance, a.full);
            if derived
                && r.data.contains_key("inversion_candidates")
                && let Some((data, _)) = read_data(a, b)?
            {
                crate::addsym::inversion::reflections(&m, &data, r)
            }
        }
        if let Some(path) = publication {
            crate::publication::write(path, b, &m, &g, a, r)?;
        }
    }
    if derived {
        Ok(())
    } else {
        reflection_check(&m, b, a, r, deep)
    }
}
fn reflection_check(m: &Model, b: &Block, a: &Args, r: &mut Report, deep: bool) -> Result<()> {
    let cmd = a.command.as_str();
    if let Some((data, fb)) = read_data(a, b)? {
        if let Some(f) = fb {
            if a.fcf.is_some() && !b.name.eq_ignore_ascii_case(&f.name) {
                r.info("reflection_label_match", "no");
                r.note(format!("The CIF block data_{} and FCF block data_{} have different labels. Check that both describe the same refinement.",b.name,f.name));
                if a.rules == "current" && a.mode == "experiment" && deep {
                    validation::unpaired(b, r, Some(&f.name));
                }
            }
            if let Err(error) = check_pair(&m.c, &f) {
                r.add('A', "FCF.CELL", error.to_string());
                r.info("reflection_pair", "rejected");
                if cmd != "check" || a.deep || a.reference.is_some() {
                    r.error = true
                }
                return Ok(());
            }
            r.info("reflection_pair", "accepted");
            r.info("reflection_block", f.name);
            r.info(
                if a.fcf.is_some() {
                    "fcf"
                } else {
                    "observations_file"
                },
                &data.source,
            );
        }
        data.diagnose(&m.c, &m.ops, r, a.full);
        crate::addsym::inversion::reflections(m, &data, r);
        if cmd == "symmetry" {
            crate::addsym::symmetrize::list(b, m, r, a, Some(&data))?
        }
        if data.hklf == 5 && matches!(cmd, "inspect" | "twin" | "analyze" | "reflections" | "tui") {
            crate::twin::overlaps(&m.c, &data.rows, Some(b), r);
        }
        if data.hklf == 5 && cmd == "absolute" {
            return crate::bijvoet::isolated(m, b, &data, a, r);
        }
        if data.hklf == 5 && matches!(cmd, "squeeze" | "map" | "contour") {
            bail!("overlapping contributions require a joint model")
        }
        if deep && data.hklf == 4 {
            let calc = diffraction::calculate(m, b, &data, a, r)?;
            if cmd == "squeeze" || cmd == "contour" && a.map_type == "solvent" {
                return crate::solvent::squeeze(m, b, &calc, a, r);
            }
            if a.deep {
                crate::fourier::fourier(m, b, &calc, a, r)?;
            }
        }
    } else if cmd == "symmetry" {
        crate::addsym::symmetrize::list(b, m, r, a, None)?
    } else if matches!(
        cmd,
        "map" | "contour" | "reflections" | "absolute" | "squeeze"
    ) {
        bail!("provide --fcf or --hkl, or an embedded reflection table")
    } else if a.mode == "experiment"
        && deep
        && matches!(cmd, "report" | "check" | "compare" | "analyze" | "tui")
        && r.current()
    {
        validation::unpaired(b, r, None)
    }
    Ok(())
}
