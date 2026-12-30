mod absorption;
mod addsym;
mod alerts;
mod amplitudes;
mod basis;
#[cfg(test)]
mod benches;
mod bijvoet;
mod bravais;
mod cif;
mod contents;
mod contour;
mod coordination;
mod covariance;
mod diffraction;
mod draw;
mod exchange;
mod formats;
mod fourier;
mod fragments;
mod gaussian;
mod geometry;
mod graph;
mod hydrogen;
mod interactions;
mod jobs;
mod joint;
mod lattice;
mod marker;
mod mcp;
mod measurements;
mod mero;
mod model;
mod motif;
mod mtz;
mod options;
mod output;
mod partition;
mod patterson;
mod phase;
mod pixel;
mod post;
mod powder;
mod publication;
mod reduction;
mod reflection;
mod replay;
mod report;
mod request;
mod rolling;
mod scaling;
mod scattering;
mod shelx_controls;
mod solvent;
mod stereo;
mod tables;
mod tls;
mod tools;
mod tui;
mod twin;
mod uncertainty;
mod validation;
mod validation_index;
mod xl;
mod xprep;

mod agent;
mod engine;
mod files;
use anyhow::{Context, Result};
use clap::Parser;
use std::io::IsTerminal;
fn run() -> Result<i32> {
    let argv: Vec<_> = std::env::args_os().collect();
    if let Some(first) = argv.get(1).and_then(|s| s.to_str())
        && matches!(first, "platon" | "twins")
    {
        let name = if first == "platon" {
            "platon"
        } else {
            "ariadne-twin"
        };
        let exe = files::executable(name).with_context(|| format!("{name} not installed"))?;
        return Ok(std::process::Command::new(exe)
            .args(&argv[2..])
            .status()?
            .code()
            .unwrap_or(2));
    }
    let mut a = if argv.len() != 1 {
        options::Args::parse()
    } else if std::io::stdin().is_terminal() && std::io::stdout().is_terminal() {
        options::Args::parse_from(["ariadne-do", "tui"])
    } else {
        println!("{}", options::HELP);
        return Ok(0);
    };
    a.normalize()?;
    #[cfg(feature = "cuda")]
    if a.prewarm_cuda {
        joint::prewarm()?;
    }
    if a.command == "workflow" {
        return mcp::run_workflow(&a);
    }
    if a.command == "mcp" {
        mcp::serve(&a)?;
        return Ok(0);
    }
    if a.command == "tui" {
        tui::run(&a)?;
        return Ok(0);
    }
    let mut d = engine::run(&a);
    if let Some(f) = &a.responses {
        output::apply_responses(&mut d, f, &a.vrf_levels)?
    }
    output::write_document(&d, &a)?;
    Ok(d.exit(a.threshold()))
}
fn main() {
    match run() {
        Ok(status) => std::process::exit(status),
        Err(e)
            if e.downcast_ref::<std::io::Error>()
                .is_some_and(|v| v.kind() == std::io::ErrorKind::BrokenPipe) => {}
        Err(e) => {
            eprintln!("ariadne-do   {}", report::clean(&format!("{e:#}")));
            std::process::exit(2)
        }
    }
}
