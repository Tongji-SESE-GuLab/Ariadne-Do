use crate::{
    alerts, files,
    lattice::*,
    options::{Args, COMMANDS},
    output,
    report::*,
};
use anyhow::{Context, Result, ensure};
use serde_json::json;
use std::process::Command;

pub fn doctor(a: &Args) -> Result<Report> {
    let mut r = Report::new("Ariadne Do", "", "rust");
    r.info("command", "doctor");
    r.info("version", VERSION);
    r.info("os", std::env::consts::OS);
    r.info("architecture", std::env::consts::ARCH);
    r.info("executable", std::env::current_exe()?.display());
    r.count("space_group_settings", GROUPS.len());
    r.count(
        "reference_groups",
        GROUPS.iter().filter(|g| g.reference).count(),
    );
    r.count("alert_catalog", catalog().len());
    let (mapped, observed) = crate::validation_index::counts();
    r.count("native_alert_codes", mapped);
    r.count("development_emitted_codes", observed);
    r.put("commands", COMMANDS);
    r.put("interfaces", ["CLI", "TUI", "MCP stdio"]);
    r.info("refinement_target", "AriadneXL");
    r.put("joint_backends",json!({"cpu":true,"cpu_mixed":true,"cuda_compiled":cfg!(feature="cuda"),"cuda_mixed_compiled":cfg!(feature="cuda"),"ariadnexl":crate::jobs::xl_python().is_some(),"blas":if cfg!(target_os="macos"){"Accelerate"}else if cfg!(feature="blas"){"OpenBLAS"}else{"nalgebra"}}));
    for k in [
        "ariadne-xtal",
        "ariadne-twin",
        "platon",
        "shelxl",
        "shelxt",
        "xprep",
    ] {
        if let Some(x) = files::executable(k) {
            r.info(k, x.display());
            if k == "ariadne-xtal" && a.full {
                match files::run(Command::new(&x).arg("--version"), a.timeout) {
                    Ok((true, out, _)) => r.info("ariadnexl_version", out.trim()),
                    _ => r.note("AriadneXL version query failed"),
                }
            }
        } else {
            r.info(k, "unavailable")
        }
    }
    if let Some(x) = crate::jobs::xl_python() {
        r.info("ariadnexl_python", x.display())
    }
    if let Some(x) = output::chromium() {
        r.info("pdf_renderer", x.display())
    }
    Ok(r)
}
pub fn codes(a: &Args) -> Result<Report> {
    let mut r = Report::new("checkCIF", "", "catalog");
    r.info("command", "catalog");
    let filter = a
        .files
        .iter()
        .map(|x| crate::validation_index::normalize(x))
        .collect::<Result<Vec<_>>>()?;
    let mut table = Vec::new();
    for (code, kind) in catalog() {
        if filter.is_empty() || filter.iter().any(|k| code.starts_with(k)) {
            table.push(crate::validation_index::entry(code, kind));
        }
    }
    ensure!(!table.is_empty(), "unknown checkCIF code");
    r.count("matches", table.len());
    r.count(
        "native_calculations",
        table
            .iter()
            .filter(|v| v["native_calculation"] == true)
            .count(),
    );
    r.info("development","Per-structure multiset counts for the development cohort. typed = code, type, level. object also includes the site or reflection identity.");
    r.put("catalog", table);
    Ok(r)
}
/// A separate opt-in transport for the public IUCr web form. Ordinary checks
/// and local reports never reach this function.
pub fn official(path: &str, a: &Args) -> Result<Vec<Report>> {
    ensure!(
        a.submit,
        "official submission requires --submit. Use read for a saved IUCr report"
    );
    ensure!(
        a.files.len() == 1 && a.fcf.is_none() && a.hkl.is_none(),
        "submit one CIF with embedded data"
    );
    let bytes = if path == "-" {
        files::read(path)?.into_bytes()
    } else {
        let meta = std::fs::metadata(path)?;
        ensure!(
            meta.is_file() && meta.len() <= 128 * 1024 * 1024,
            "expected a CIF file up to 128 MiB"
        );
        std::fs::read(path)?
    };
    let blocks = crate::cif::parse(&alerts::decode(&bytes))?;
    ensure!(
        blocks.iter().any(|b| b.structure()),
        "missing structural CIF block"
    );
    let exe = files::executable("curl").context("curl is required for checkCIF submission")?;
    let dir = tempfile::tempdir()?;
    files::save(&dir.path().join("model.cif"), bytes)?;
    let profile = match a.profile.as_str() {
        "publication" => "iucr_checkcif_with_hkl",
        "model" => "checkcif_only",
        _ => "checkcif_with_hkl",
    };
    let (ok, _, err) = files::run(
        Command::new(exe).current_dir(dir.path()).args([
            "-q",
            "--silent",
            "--show-error",
            "--fail",
            "--proto",
            "=https",
            "--connect-timeout",
            "20",
            "--max-filesize",
            "67108864",
            "--output",
            "iucr.html",
            "-F",
            "filecif=@model.cif",
            "-F",
            "from_index=from_index",
            "-F",
            "runtype=symmonly",
            "-F",
            "referer=checkcif_server",
            "-F",
            "outputtype=HTML",
            "-F",
            &format!("validtype={profile}"),
            "-F",
            "valout=vrfno",
            "-F",
            "duplic=duplicyes",
            "-F",
            "UPLOAD=Send CIF for checking",
            "https://checkcif.iucr.org/cgi-bin/checkcif_hkl.pl",
        ]),
        a.timeout,
    )?;
    ensure!(ok, "IUCr request failed. {err:.500}");
    let raw = std::fs::read(dir.path().join("iucr.html"))?;
    if let Some(p) = &a.raw_report {
        files::save(p, &raw)?
    }
    let mut d = alerts::import(path, &alerts::decode(&raw))
        .context("IUCr did not return a recognized report. Retain the HTML using --raw-report")?;
    for r in &mut d.reports {
        r.info("engine", "checkcif-online");
        r.info("profile", &a.profile);
        if r.block.is_empty() && blocks.iter().filter(|b| b.structure()).count() == 1 {
            r.block = blocks.iter().find(|b| b.structure()).unwrap().name.clone()
        }
        for f in &mut r.findings {
            f.source = "iucr-online".into()
        }
    }
    Ok(d.reports)
}
