//! Terminal workbench. Each tab is a view over the same in-memory report
//! the CLI and MCP use. A command never runs through a shell.
use crate::{
    engine, files,
    options::Args,
    output,
    report::{Document, Report, VERSION, clean},
};
use anyhow::{Context, Result, bail, ensure};
use clap::Parser;
use crossterm::{
    cursor::Show,
    event::{
        self, DisableBracketedPaste, EnableBracketedPaste, Event, KeyCode, KeyEvent, KeyEventKind,
        KeyModifiers,
    },
    execute,
    terminal::{self, EnterAlternateScreen, LeaveAlternateScreen},
};
use ratatui::{
    backend::TestBackend,
    prelude::*,
    widgets::{Block, Borders, Clear, Paragraph, Wrap},
};
use serde_json::Value;
use std::{
    io::{self, IsTerminal},
    path::{Path, PathBuf},
};
use unicode_width::UnicodeWidthChar;
mod art;
mod datasets;
mod diagram;
mod palette;
mod screen;
mod signature;
mod snapshot;
use datasets::PAGE;
use screen::draw;
const TABS: [&str; 9] = [
    "Summary",
    "Alerts",
    "Geometry",
    "Symmetry",
    "Reflections",
    "Voids",
    "Tables",
    "Files",
    "Datasets",
];
const BG: Color = Color::Rgb(13, 15, 30);
const PANEL: Color = Color::Rgb(21, 24, 46);
const ACTIVE: Color = Color::Rgb(48, 45, 84);
const TEXT: Color = Color::Rgb(235, 236, 255);
const DIM: Color = Color::Rgb(161, 168, 204);
const MUTED: Color = Color::Rgb(123, 132, 174);
const HAIRLINE: Color = Color::Rgb(55, 60, 99);
const ACCENT: Color = Color::Rgb(157, 198, 255);
const LILAC: Color = Color::Rgb(197, 171, 255);
const GOLD: Color = Color::Rgb(255, 202, 133);
const HELP: &str = "WORKBENCH\n\nh            Return to the home screen\np            Open a path from Home or Files\nSpace / t    Summary · change projection / direct or reciprocal cell\n1–9 / Tab    Switch between views\n↑ ↓ / j k    Select a row\nEnter        Open a table, selected file or detail\nEsc          Return to the list or clear a filter\nPgUp PgDn    Scroll details      Home End    First / last\n[ ]          Previous / next dataset\n9            Manage datasets, names, scales and exports\nSpace        Mark extra data on tab 9, then highlight the primary\ny / l        Compare intensities / scale and merge\nt / p        Scale model / write data to CSV, MTZ, HKL or JSON\nn / x / z    Name / close view / restore view\n/            Search the active table or alert text\nA B C G      Filter alerts      0    All levels\nu            Prioritize alerts by physical question · Enter opens first finding\nw            Edit the selected validation response\ne            Export the current report as HTML, PDF, JSON, CSV or VRF\n             A directory name creates a report bundle\nf            Attach an FCF or HKL file and recalculate\nm            Switch model / experiment profile\nr            Recalculate from the original files\no            Open the file browser        Backspace    Parent folder\n:            Run a calculation on the current structure\n\nExamples     list --items bonds,uij\n             table --hide-h -o structure.html\n             measure --atoms C1,C2,C3\n             plane --atoms C1,C2,C3 --with C4,C5,C6\n             symmetry --tolerance 0.1\n             newsym --sg auto --out-dir trial\n             void --probe 1.2 --grid 0.2\n             patterson --plane-hkl 0,0,1 -o uv.svg\n             rotation --kappa 180 --radius 5 -o axes.svg\n             contour --atoms C1,C2,C3 -o map.svg\n             draw --packing -o packing.svg\n             view -o interactive.html\n             hydrogen --h-sites N3=NH2 -o model-H.cif\n             prepare --out-dir xl-job\n             inspect --hklf 5\n             refine --same-phase --strategy multistart --out-dir fit\n             evidence --topic observations --group 1\n             evidence --topic covariance --parameters Ni1.x,Ni1.y\n\ni    Inspect data       v    Residuals of a saved fit       s    Starts\n?    Close this guide                         q    Quit";
fn level(l: char) -> Color {
    match l {
        'A' => Color::Rgb(255, 123, 142),
        'B' => Color::Rgb(255, 173, 98),
        'C' => Color::Rgb(246, 210, 111),
        'G' => Color::Rgb(133, 187, 228),
        _ => TEXT,
    }
}
pub fn truncate(s: &str, width: usize) -> String {
    if width == 0 {
        return String::new();
    }
    let mut out = String::new();
    let mut len = 0;
    for c in s.chars() {
        let c = if c.is_control() { ' ' } else { c };
        let w = c.width().unwrap_or(0);
        if len + w > width {
            if len == width {
                out.pop();
            }
            out.push('…');
            break;
        }
        out.push(c);
        len += w
    }
    out
}
#[derive(Clone, Debug)]
enum Item {
    Dataset(usize),
    Info(String, String),
    Alert(usize),
    Table(String),
    Entry(String, usize),
    File(PathBuf),
}
#[derive(Clone, Copy, PartialEq)]
enum Mode {
    Normal,
    Name,
    WriteData,
    Search,
    Open,
    Export,
    Reply,
    Pair,
    Command,
    Help,
}
struct App {
    home: bool,
    artwork: std::cell::RefCell<art::Poster>,
    projection: usize,
    reciprocal: bool,
    rack: datasets::Rack,
    args: Args,
    doc: Document,
    sources: Vec<Args>,
    active: usize,
    tab: usize,
    sel: usize,
    scroll: u16,
    expanded: bool,
    table: Option<String>,
    items: Vec<Item>,
    directory: PathBuf,
    query: String,
    filter: Option<char>,
    mode: Mode,
    entry: String,
    status: String,
}
fn numeric_array(v: &Value) -> String {
    v.as_array()
        .map(|a| a.iter().map(output::brief).collect::<Vec<_>>().join(" "))
        .unwrap_or_default()
}
fn describe(v: &Value) -> String {
    if let Some(o) = v.as_object() {
        if o.contains_key("group") && o.contains_key("z_sigma") {
            return format!(
                "Group {}   z {}   Iobs {}",
                v["group"],
                output::brief(&v["z_sigma"]),
                output::brief(&v["Iobs"])
            );
        }
        if o.contains_key("final_fractions") {
            return format!(
                "{}   {}",
                output::brief(&v["label"]),
                numeric_array(&v["final_fractions"])
            );
        }
        let mut parts = Vec::new();
        for k in [
            "label",
            "site",
            "element",
            "hkl",
            "I",
            "Fo2",
            "d_A",
            "from",
            "a",
            "center",
            "b",
            "to",
            "distance_A",
            "angle_deg",
            "labels",
            "torsion_deg",
            "hm",
            "score",
            "id",
            "volume_A3",
            "atom",
            "donor",
            "hydrogen",
            "acceptor",
            "fractional",
            "Ueq_A2",
            "type",
            "level",
            "code",
        ] {
            if let Some(x) = o.get(k) {
                let s = if let Some(a) = x.get("atom") {
                    output::brief(a)
                } else if x.is_array() {
                    numeric_array(x)
                } else {
                    output::brief(x)
                };
                parts.push(s);
                if parts.len() >= 5 {
                    break;
                }
            }
        }
        if !parts.is_empty() {
            return parts.join("   ");
        }
    }
    truncate(&output::brief(v), 140)
}
fn is_job(p: &Path) -> bool {
    p.is_dir() && p.join("agent.json").is_file() && p.join("manifest.json").is_file()
}

fn job_view(file: &str, a: &Args) -> Result<Document> {
    let mut summary = crate::agent::evidence(file, a)?;
    if a.topic == "summary" {
        // Build the interactive overview from the same persistent evidence
        // queries used over MCP. A restart never relaunches the optimizer.
        let mut query = a.clone();
        if !summary.data["decision"]["validation_counts"].is_null() {
            query.topic = "review".to_owned();
            let mut alerts = crate::agent::evidence(file, &query)?;
            crate::agent::review::annotate(&mut alerts);
            for k in [
                "triage",
                "review_groups",
                "symmetry_code_review",
                "ariadne_diagnostics",
            ] {
                if let Some(v) = alerts.data.remove(k) {
                    summary.data.insert(k.into(), v);
                }
            }
            summary.findings = alerts.findings;
            summary.block = alerts.block;
            summary.info(
                "alert_source",
                alerts.info.get("alert_source").cloned().unwrap_or_default(),
            );
        }
        if !summary.data["decision"]["converged_starts"].is_null() {
            query.topic = "starts".to_owned();
            if let Some(v) = crate::agent::evidence(file, &query)?.data.remove("starts")
                && v.is_array()
            {
                summary.put("starts", v)
            }
        }
        summary.note("v  Residuals     s  Starts     d  Diagnostics     2  Alerts");
        summary.note(":evidence --topic covariance --parameters Ni1.x,Ni1.y");
    }
    Ok(Document::new(vec![summary]))
}
fn overview(d: &Value) -> Vec<Item> {
    let mut result = vec![];
    for (k, label) in [
        ("status", "Readiness"),
        ("requires", "Required"),
        ("backend", "Backend"),
        ("converged", "Converged"),
        ("rank", "Jacobian rank"),
        ("parameters", "Parameters"),
        ("domain_fractions", "Fractions"),
        ("fraction_su", "s.u."),
        ("R1_gt", "R1 (observed)"),
        ("wR2_sigma", "wR2 (sigma)"),
        ("GooF_sigma", "GooF (sigma)"),
        ("review", "Review"),
        ("review_flags", "Review flags"),
        ("converged_starts", "Converged starts"),
    ] {
        if k == "wR2_sigma" {
            for (key, title) in [("wR2", "wR2 (frozen)"), ("GooF", "GooF (frozen)")] {
                if d["weighting"][key].is_number() {
                    result.push(Item::Info(
                        title.into(),
                        output::brief(&d["weighting"][key]),
                    ))
                }
            }
        }
        let v = &d[k];
        if v.is_null() {
            continue;
        }
        let value = if let Some(arr) = v.as_array() {
            arr.iter().map(output::brief).collect::<Vec<_>>().join("  ")
        } else {
            output::brief(v)
        };
        if !value.is_empty() {
            result.push(Item::Info(label.into(), value))
        }
    }
    result
}
fn load(a: &Args) -> Result<(Document, Vec<Args>)> {
    if a.files.is_empty() {
        return Ok((Document::new(Vec::new()), Vec::new()));
    }
    let mut results = Vec::new();
    let mut sources = Vec::new();
    for file in &a.files {
        let mut sub = a.clone();
        sub.files = vec![file.clone()];
        sub.output = None;
        sub.out_dir = None;
        sub.map = None;
        sub.fab = None;
        if sub.command == "tui"
            && matches!(
                files::extension(file).as_str(),
                "hkl" | "fcf" | "mtz" | "sca" | "xds" | "csv"
            )
        {
            sub.command = "xprep".into();
            sub.fcf = None;
            sub.hkl = None;
            let meta = PathBuf::from(file).with_extension("json");
            if meta.exists() && sub.meta.is_none() {
                sub.meta = Some(meta.display().to_string())
            }
        }
        let mut d = if is_job(Path::new(file)) {
            sub.command = "evidence".into();
            sub.hkl = None;
            sub.fcf = None;
            sub.block = None;
            sub.meta = None;
            job_view(file, &sub)?
        } else {
            engine::run(&sub)
        };
        for r in d.reports.drain(..) {
            let mut src = sub.clone();
            if !r.block.is_empty() {
                src.block = Some(r.block.clone())
            }
            sources.push(src);
            results.push(r)
        }
    }
    let mut document = Document::new(results);
    if let Some(p) = &a.responses {
        output::apply_responses(&mut document, p, &a.vrf_levels)?
    }
    Ok((document, sources))
}
fn first_view(r: &Report) -> usize {
    // Open structures on the cell view and imported validation reports on alerts.
    if r.data.contains_key("decision")
        || (!r.error
            && r.data.contains_key("cell")
            && !matches!(
                r.info.get("engine").map(String::as_str),
                Some("checkcif-import" | "checkcif-online" | "alert-text" | "platon")
            ))
    {
        0
    } else if !r.findings.is_empty() {
        1
    } else {
        0
    }
}

fn file_order(p: &Path) -> u8 {
    if p.is_dir() {
        return 3;
    }
    match files::extension(&p.to_string_lossy()).as_str() {
        "cif" | "res" | "ins" | "pdb" | "spf" => 0,
        "mtz" | "hkl" | "fcf" | "xds" | "sca" | "csv" => 1,
        _ => 2,
    }
}
impl App {
    fn new(args: &Args) -> Result<Self> {
        let mut a = args.clone();
        let mut directory = std::env::current_dir()?;
        if a.files.len() == 1 && Path::new(&a.files[0]).is_dir() {
            directory = PathBuf::from(&a.files[0]).canonicalize()?;
            if !is_job(&directory) {
                a.files.clear()
            }
        }
        a.snapshot = false;
        a.tui_page = None;
        a.term_size = None;
        a.output = None;
        a.format = None;
        let (doc, sources) = load(&a)?;
        let mut tab = doc.reports.first().map_or(7, first_view);
        let mut home = doc.reports.is_empty();
        if let Some(page) = &args.tui_page {
            home = page.eq_ignore_ascii_case("home");
            tab = if home {
                7
            } else {
                TABS.iter()
                    .enumerate()
                    .position(|(i, name)| {
                        name.eq_ignore_ascii_case(page) || page == &(i + 1).to_string()
                    })
                    .context("--tui-page expects home, a tab name or 1–9")?
            };
        }
        let mut app = Self {
            home,
            artwork: Default::default(),
            projection: 0,
            reciprocal: false,
            rack: Default::default(),
            args: a,
            doc,
            sources,
            active: 0,
            tab,
            sel: 0,
            scroll: 0,
            expanded: false,
            table: None,
            items: vec![],
            directory,
            query: String::new(),
            filter: None,
            mode: Mode::Normal,
            entry: String::new(),
            status: "Ready".into(),
        };
        app.refresh()?;
        Ok(app)
    }
    fn current(&self) -> Option<&Report> {
        self.doc.reports.get(self.active)
    }
    fn refresh(&mut self) -> Result<()> {
        let mut items = Vec::new();
        if self.tab == PAGE {
            items.extend((0..self.sources.len()).map(Item::Dataset))
        } else if self.tab == 7 {
            let parent = self.directory.parent().map(|p| Item::File(p.to_owned()));
            if !self.home {
                items.extend(parent.clone());
            }
            let mut files = Vec::new();
            for entry in self.directory.read_dir()? {
                let Ok(e) = entry else { continue };
                let p = e.path();
                if e.file_name().to_string_lossy().starts_with('.') {
                    continue;
                }
                if p.is_dir()
                    || matches!(
                        files::extension(&p.to_string_lossy()).as_str(),
                        "cif"
                            | "res"
                            | "ins"
                            | "hkl"
                            | "fcf"
                            | "pdb"
                            | "spf"
                            | "chk"
                            | "txt"
                            | "html"
                            | "htm"
                            | "json"
                            | "mtz"
                            | "sca"
                            | "xds"
                            | "csv"
                    )
                {
                    files.push(p)
                }
            }
            // Avoid repeated metadata lookups during sorting on network volumes.
            files.sort_by_cached_key(|p| {
                (
                    if self.home {
                        file_order(p)
                    } else {
                        u8::from(!p.is_dir())
                    },
                    p.file_name().unwrap_or_default().to_os_string(),
                )
            });
            items.extend(files.into_iter().map(Item::File));
            if self.home {
                items.extend(parent)
            }
        } else if let Some(r) = self.current() {
            if let Some(k) = &self.table {
                if let Some(rows) = r.data.get(k).and_then(Value::as_array) {
                    items.extend((0..rows.len()).map(|i| Item::Entry(k.clone(), i)))
                }
            } else if self.tab == 0 {
                if let Some(d) = r.data.get("decision") {
                    items.extend(overview(d))
                }
                let metadata_start = items.len();
                for (k, v) in &r.info {
                    items.push(Item::Info(k.clone(), v.clone()))
                }
                for (k, v) in &r.metrics {
                    items.push(Item::Info(k.clone(), output::num(*v)))
                }
                if r.data.contains_key("cell") {
                    const KEYS: &[&str] = &[
                        "space_group",
                        "space_group_number",
                        "crystal_system",
                        "formula",
                        "cell_contents",
                        "Z",
                        "volume_A3",
                        "model_density_g_cm3",
                        "formula_Mr",
                        "model_electrons",
                        "sites_asu",
                        "sites_cell",
                        "operators",
                        "R1_gt",
                        "fcf_R1_2sigma",
                        "fcf_wR2",
                        "fcf_GoF",
                        "observations",
                        "Rint",
                        "R_int",
                        "d_min_A",
                        "temperature_K",
                        "completeness_max",
                        "independent_data_per_parameter",
                        "map_max",
                        "map_min",
                        "nonhydrogen_sites",
                        "hydrogen_sites",
                        "aniso_sites",
                        "bond_precision_CC_A",
                        "connected_components",
                        "network_dimension",
                        "metric_twin_candidates",
                        "absolute_structure",
                        "hall",
                        "doi",
                    ];
                    items[metadata_start..].sort_by_key(|item| {
                        if let Item::Info(k, _) = item {
                            KEYS.iter().position(|&s| s == k).unwrap_or(KEYS.len())
                        } else {
                            KEYS.len()
                        }
                    });
                }
                for n in &r.notes {
                    items.push(Item::Info("Note".into(), n.clone()))
                }
            } else if self.tab == 1 {
                items.extend(
                    r.findings
                        .iter()
                        .enumerate()
                        .filter(|(_, f)| self.filter.is_none_or(|l| f.level == l))
                        .map(|(i, _)| Item::Alert(i)),
                )
            } else {
                for k in r.data.keys() {
                    let t = match k.as_str() {
                        "atoms"
                        | "uij"
                        | "methyl_geometry"
                        | "radii"
                        | "table_rows"
                        | "connectivity_edits"
                        | "adp"
                        | "bonds"
                        | "angles"
                        | "contacts"
                        | "torsions"
                        | "metal_contacts"
                        | "ligands_and_guests"
                        | "components"
                        | "coordination"
                        | "radial_counts"
                        | "hydrogen_bonds"
                        | "hydrogen_bond_network"
                        | "rings"
                        | "rigid_bonds"
                        | "line"
                        | "centroid"
                        | "ring"
                        | "plane"
                        | "fit"
                        | "tls"
                        | "tls_sites"
                        | "tls_bonds"
                        | "selection" => 2,
                        "residues"
                        | "stereocentre_alternatives"
                        | "stereocentres"
                        | "polyhedra"
                        | "bond_valences" => 2,
                        "molecular_fits"
                        | "projection"
                        | "site_orbits"
                        | "supergroups"
                        | "inversion_candidates"
                        | "cell"
                        | "cell_matrix_A"
                        | "metric_rotations"
                        | "metric_twin_laws"
                        | "symmetry_operations"
                        | "additional_symmetry"
                        | "partial_symmetry"
                        | "space_group_candidates"
                        | "laue_tests"
                        | "bravais_candidates"
                        | "reduction"
                        | "centering_tests"
                        | "zonal_absences" => 3,
                        "fraction_profile"
                        | "profile_curve"
                        | "starts"
                        | "observation_evidence"
                        | "reflections"
                        | "expected_max_hkl"
                        | "peaks"
                        | "strong_missing"
                        | "dispersion"
                        | "twin_models"
                        | "absolute_hypotheses"
                        | "bijvoet_quotients"
                        | "grid"
                        | "overlaps"
                        | "reflection_import"
                        | "Z_candidates"
                        | "unit_cell_contents"
                        | "resolution_shells"
                        | "anomalous_shells"
                        | "additional_datasets"
                        | "batch_statistics"
                        | "batch_correlations"
                        | "dataset_shells"
                        | "dataset_correlations"
                        | "merging"
                        | "merge_outliers"
                        | "scales"
                        | "rejections"
                        | "missing_hkl"
                        | "wilson"
                        | "domain_contributions"
                        | "patterson_peaks"
                        | "rotation_peaks"
                        | "rotation_grid"
                        | "powder_peaks"
                        | "powder_pattern"
                        | "section"
                        | "section_values"
                        | "section_sites"
                        | "transmission"
                        | "psi_curve"
                        | "psi_calibration"
                        | "crystal_shape"
                        | "contours"
                        | "observed_twin_laws" => 4,
                        "voids"
                        | "void_grid"
                        | "vdw_radii_A"
                        | "solvent_structure_factors"
                        | "solvent_iterations" => 5,
                        _ => 6,
                    };
                    if self.tab == 6 || self.tab == t {
                        items.push(Item::Table(k.clone()))
                    }
                }
                if self.tab == 5 && !r.data.contains_key("voids") {
                    items.push(Item::Info(
                        "Calculate accessible voids".into(),
                        "Enter to calculate solvent volumes and channel directions".into(),
                    ))
                }
            }
        }
        if !self.query.is_empty() {
            let q = self.query.to_lowercase();
            items.retain(|i| {
                if self.title(i).to_lowercase().contains(&q) {
                    return true;
                }
                match i {
                    Item::Alert(_) | Item::Entry(_, _) => {
                        self.details(i).to_lowercase().contains(&q)
                    }
                    _ => false,
                }
            });
        }
        self.items = items;
        self.sel = self.sel.min(self.items.len().saturating_sub(1));
        self.scroll = 0;
        Ok(())
    }
    fn title(&self, i: &Item) -> String {
        match i {
            Item::Dataset(i) => self.dataset_title(*i),
            Item::Info(k, v) => format!("{k}   {v}"),
            Item::File(p) => {
                if self.directory.parent() == Some(p) {
                    "..".into()
                } else {
                    format!(
                        "{}{}",
                        if p.is_dir() { "▸  " } else { "   " },
                        p.file_name().unwrap_or_default().to_string_lossy()
                    )
                }
            }
            Item::Alert(idx) => {
                let f = &self.current().unwrap().findings[*idx];
                format!(
                    "{}  {}  {}{}",
                    f.level,
                    f.label(),
                    f.subject,
                    if f.author_response.is_empty() {
                        ""
                    } else {
                        "  ✓"
                    }
                )
            }
            Item::Table(k) => {
                let v = &self.current().unwrap().data[k];
                format!(
                    "{}   {k}",
                    v.as_array()
                        .map_or_else(|| "   ·".into(), |v| format!("{:>4}", v.len()))
                )
            }
            Item::Entry(k, j) if k == "review_groups" => {
                let v = &self.current().unwrap().data[k][j];
                format!(
                    "{}   {} × {}   {}",
                    output::brief(&v["level"]),
                    output::brief(&v["count"]),
                    output::brief(&v["title"]),
                    output::brief(&v["example"]["code"])
                )
            }
            Item::Entry(k, j) => format!(
                "{:>4}   {}",
                j + 1,
                describe(&self.current().unwrap().data[k][j])
            ),
        }
    }
    fn details(&self, item: &Item) -> String {
        match item {
            Item::Dataset(i) => self.dataset_detail(*i),
            Item::File(p) => format!(
                "{}\n\n{}\n\n{}",
                p.file_name().unwrap_or_default().to_string_lossy(),
                p.display(),
                if is_job(p) {
                    "Enter   Open saved refinement"
                } else if p.is_dir() {
                    "Enter   Browse directory"
                } else {
                    "Enter   Open and analyze"
                }
            ),
            Item::Info(k, v) => {
                let mut out = format!("{k}\n\n{v}\n\n");
                if let Some(r) = self.current() {
                    if let Some(d) = r.data.get("decision") {
                        if let Some(message) = d["optimizer_message"].as_str() {
                            out.push_str(&format!("Optimizer   {message}\n\n"))
                        }
                        if let Some(fractions) = d["domain_fractions"].as_array() {
                            for (i, x) in fractions.iter().enumerate() {
                                let su = &d["fraction_su"][i];
                                let val = if su.is_number() {
                                    format!(" ± {}", output::brief(su))
                                } else {
                                    String::new()
                                };
                                out.push_str(&format!(
                                    "Domain {}   {}{}   {}\n",
                                    i + 1,
                                    output::brief(x),
                                    val,
                                    output::brief(&d["fraction_status"][i])
                                ));
                            }
                            out.push('\n');
                        }
                        let w = &d["weighting"];
                        if w.is_object() {
                            out.push_str(&format!(
                                "WGHT   {}  {}   ({})\nwR2 (frozen)   {}    GooF (frozen)   {}\n",
                                output::brief(&w["a"]),
                                output::brief(&w["b"]),
                                output::brief(&w["units"]),
                                output::brief(&w["wR2"]),
                                output::brief(&w["GooF"])
                            ));
                        }
                        for k in ["R1_gt", "wR2_sigma", "GooF_sigma"] {
                            if d[k].is_number() {
                                out.push_str(&format!("{k}   {}\n", output::brief(&d[k])))
                            }
                        }
                        if let Some(flags) = d["review_flags"].as_array()
                            && !flags.is_empty()
                        {
                            out.push_str("\nReview\n");
                            for flag in flags {
                                out.push_str(&format!(
                                    "· {}\n",
                                    output::brief(flag).replace('_', " ")
                                ))
                            }
                        }
                        if let Some(call) = d["next"]["tool"].as_str() {
                            out.push_str(&format!("Next   {call}\n"))
                        }
                        out.push('\n');
                    }
                    if let Some(c) = r.data.get("cell") {
                        out.push_str(&format!("Cell   Å, °\n{}\n\n", numeric_array(c)))
                    }
                    for name in [
                        "space_group",
                        "formula",
                        "cell_contents",
                        "crystal_system",
                        "reflection_format",
                    ] {
                        if let Some(s) = r.info.get(name) {
                            out.push_str(&format!("{name}   {s}\n"))
                        }
                    }
                    out.push('\n');
                    for key in [
                        "sites_asu",
                        "sites_cell",
                        "model_density_g_cm3",
                        "R1_gt",
                        "fcf_R1_2sigma",
                        "fcf_wR2",
                        "fcf_GoF",
                        "number_of_voids",
                        "accessible_volume_A3",
                        "channel_dimension",
                    ] {
                        if let Some(v) = r.metrics.get(key) {
                            out.push_str(&format!("{key}   {}\n", output::num(*v)))
                        }
                    }
                }
                out
            }
            Item::Alert(j) => {
                let f = &self.current().unwrap().findings[*j];
                let mut s = format!(
                    "{}\n{}   ·   level {}   ·   type {}\n\n{}\n",
                    f.label(),
                    f.source,
                    f.level,
                    f.kind,
                    f.message
                );
                for l in &f.details {
                    s.push_str(l);
                    s.push('\n')
                }
                let target = if f.subject.is_empty() {
                    &f.object
                } else {
                    &f.subject
                };
                if !target.is_empty() {
                    s.push_str(&format!("\nObject   {target}\n"));
                }
                if let Some(line) = f.line {
                    s.push_str(&format!("Source line   {line}\n"));
                }
                let topic = crate::agent::review::family(f);
                let (title, guide) = crate::agent::review::guide(topic);
                s.push_str(&format!("\nReview   {title}\n{guide}\n"));
                if let Some(link) = crate::validation_index::link(&f.code) {
                    s.push_str(&format!("\ncheckCIF\n{link}\n"));
                }
                if !f.author_response.is_empty() {
                    s.push_str(&format!("\nAuthor response\n{}\n", f.author_response))
                }
                if !f.evidence.is_null() {
                    s.push_str(&format!(
                        "\nEvidence\n{}",
                        serde_json::to_string_pretty(&f.evidence).unwrap_or_default()
                    ))
                }
                s
            }
            Item::Table(k) => {
                let v = &self.current().unwrap().data[k];
                if let Some(items) = v.as_array() {
                    let mut s = format!(
                        "{k}   ·   {} rows\nEnter   inspect records\n\n",
                        items.len()
                    );
                    for (i, item) in items.iter().take(28).enumerate() {
                        s.push_str(&format!("{:>3}  {}\n", i + 1, describe(item)))
                    }
                    s
                } else {
                    format!(
                        "{k}\n\n{}",
                        serde_json::to_string_pretty(v).unwrap_or_default()
                    )
                }
            }
            Item::Entry(k, i) => format!(
                "{k}   ·   {}\n\n{}",
                i + 1,
                serde_json::to_string_pretty(&self.current().unwrap().data[k][i])
                    .unwrap_or_default()
            ),
        }
    }
    fn switch(&mut self, tab: usize) -> Result<()> {
        self.home = false;
        self.tab = tab % TABS.len();
        self.sel = if self.tab == PAGE { self.active } else { 0 };
        self.query.clear();
        self.table = None;
        self.expanded = false;
        self.status = "Ready".into();
        self.refresh()
    }
    fn browse(&mut self, directory: PathBuf, home: bool) -> Result<()> {
        // Do not leave the user in an unreadable directory on an I/O error.
        let directory = directory
            .canonicalize()
            .context("could not resolve directory")?;
        std::fs::read_dir(&directory).context("could not read directory")?;
        self.home = home;
        self.tab = 7;
        self.directory = directory;
        self.table = None;
        self.expanded = false;
        self.query.clear();
        self.sel = 0;
        self.status = "Ready".into();
        self.refresh()
    }
    fn open(&mut self, p: PathBuf) -> Result<()> {
        if p.is_dir() && !is_job(&p) {
            return self.browse(p, self.home);
        }
        let mut a = self.args.clone();
        a.files = vec![p.display().to_string()];
        a.fcf = None;
        a.hkl = None;
        a.hklf = None;
        a.meta = None;
        a.cell = None;
        a.sg = None;
        a.formula = None;
        a.z = None;
        a.wavelength = None;
        a.block = None;
        a.reference = None;
        a.responses = None;
        a.engine = "native".into();
        let (d, src) = load(&a)?;
        let tab = first_view(
            d.reports
                .first()
                .context("file contains no readable dataset")?,
        );
        if let Some(parent) = p.parent().filter(|x| x.is_dir()) {
            self.directory = parent.to_owned();
        }
        self.active = self.doc.reports.len();
        self.doc.reports.extend(d.reports);
        self.sources.extend(src);
        self.filter = None;
        self.projection = 0;
        self.reciprocal = false;
        self.switch(tab)
    }
    fn rerun(&mut self) -> Result<()> {
        let a = self
            .sources
            .get(self.active)
            .context("open a data file first")?
            .clone();
        let old = self.current().unwrap();
        let (d, _) = load(&a)?;
        let mut result = d.reports.into_iter().next().context("no result")?;
        if result.error {
            bail!(
                "{}",
                result
                    .findings
                    .last()
                    .map(|f| f.message.as_str())
                    .unwrap_or("failed to load data")
            )
        }
        let mut used = std::collections::BTreeSet::new();
        for f in &mut result.findings {
            if let Some((i, prev)) = old.findings.iter().enumerate().find(|(i, g)| {
                g.label() == f.label() && g.message == f.message && !used.contains(i)
            }) {
                f.author_response = prev.author_response.clone();
                used.insert(i);
            }
        }
        if let Some(label) = old.info.get("workspace_label") {
            result.info("workspace_label", label)
        }
        self.doc.reports[self.active] = result;
        self.switch(0)?;
        self.status = format!("Recalculated   {}", a.mode);
        Ok(())
    }
    fn calculate(&mut self, s: &str) -> Result<()> {
        let mut args = words(s)?;
        ensure!(!args.is_empty(), "type a command");
        let src = self
            .sources
            .get(self.active)
            .context("open a structure first")?
            .clone();
        let mut path = src.files[0].clone();
        let specified = |k: &str| {
            args.iter()
                .any(|x| x == k || x.starts_with(&format!("{k}=")))
        };
        let mode = specified("--mode");
        let rules = specified("--rules");
        let token = args[0].clone();
        args.insert(1, path.clone());
        args.insert(0, "ariadne-do".into());
        let mut a = Args::try_parse_from(args).map_err(|e| anyhow::anyhow!(e.to_string()))?;
        ensure!(
            a.files.first() == Some(&token),
            "start with an analysis command"
        );
        let cmd = a
            .resolve_command()
            .context("use a native analysis or preparation command")?;
        ensure!(
            !matches!(
                cmd.as_str(),
                "tui"
                    | "mcp"
                    | "workflow"
                    | "platon"
                    | "twins"
                    | "official"
                    | "twins-audit"
                    | "twins-status"
                    | "catalog"
                    | "doctor"
            ),
            "use a native analysis or preparation command"
        );
        let from_job = is_job(Path::new(&path));
        if cmd == "evidence" {
            ensure!(from_job, "open a saved refinement directory first")
        } else if from_job {
            let job = Path::new(&path).canonicalize()?;
            let model = job.join("analysis.cif").canonicalize()?;
            ensure!(
                model.starts_with(&job),
                "job artifact outside the job directory"
            );
            path = model.display().to_string();
            a.files[1] = path.clone();
            let covariance = job.join("covariance.json");
            if a.covariance.is_none()
                && matches!(
                    cmd.as_str(),
                    "review"
                        | "check"
                        | "analyze"
                        | "list"
                        | "table"
                        | "report"
                        | "compare"
                        | "geometry"
                        | "measure"
                        | "plane"
                        | "line"
                        | "centroid"
                        | "ring"
                        | "fit"
                )
                && covariance.is_file()
            {
                let p = covariance.canonicalize()?;
                ensure!(p.starts_with(&job), "covariance outside the job directory");
                a.covariance = Some(p.display().to_string())
            }
        }
        if a.fcf.is_none() && a.hkl.is_none() {
            a.fcf = src.fcf.clone();
            a.hkl = src.hkl.clone();
            if a.hklf.is_none() {
                a.hklf = src.hklf
            }
        }
        if !mode {
            a.mode = src.mode.clone()
        }
        if !rules {
            a.rules = src.rules.clone()
        }
        if a.meta.is_none() {
            a.meta = src.meta.clone()
        }
        if a.wavelength.is_none() {
            a.wavelength = src.wavelength
        }
        if a.free_column.is_none() {
            a.free_column = src.free_column.clone()
        }
        if a.free_value.is_none() {
            a.free_value = src.free_value
        }
        if a.columns.is_none() {
            a.columns = src.columns.clone()
        }
        if a.dataset.is_none() {
            a.dataset = src.dataset.clone()
        }
        if a.reflection_format == "auto" {
            a.reflection_format = src.reflection_format.clone()
        }
        if matches!(
            cmd.as_str(),
            "xprep"
                | "substructure"
                | "phase"
                | "prepare"
                | "reduce"
                | "patterson"
                | "rotation"
                | "draw"
                | "powder"
                | "map"
                | "contour"
                | "solve"
                | "refine"
        ) {
            if a.cell.is_none() {
                a.cell = src.cell.clone()
            }
            if a.sg.is_none() {
                a.sg = src.sg.clone()
            }
            if a.formula.is_none() {
                a.formula = src.formula.clone()
            }
            if a.z.is_none() {
                a.z = src.z
            }
        }
        if !from_job
            && a.block.is_none()
            && let Some(r) = self.current()
            && !r.block.is_empty()
        {
            a.block = Some(r.block.clone())
        }
        a.session = true;
        a.normalize()?;
        ensure!(
            a.files.len() == 1 && a.files[0] == path && a.command == cmd && a.engine == "native",
            "one structure per calculation"
        );
        let mut d = if cmd == "evidence" {
            job_view(&path, &a)?
        } else {
            engine::run(&a)
        };
        if let Some(r) = d.reports.iter().find(|r| r.error) {
            bail!(
                "{}",
                r.findings
                    .last()
                    .map(|f| f.message.as_str())
                    .unwrap_or("calculation error")
            )
        }
        if let Some(p) = &a.output {
            files::save(p, output::render(&d, &a, &a.output_format())?)?
        }
        if matches!(cmd.as_str(), "report" | "read" | "compare")
            && let Some(dir) = &a.out_dir
        {
            output::bundle(&d, &a, dir)?
        }
        self.active = self.doc.reports.len();
        // Recalculation is read-only and never repeats an external job or export.
        let mut source = if matches!(
            a.command.as_str(),
            "run" | "prepare" | "refine" | "solve" | "report" | "compare" | "read" | "squeeze"
        ) {
            let mut s = src;
            s.fcf = a.fcf.clone();
            s.hkl = a.hkl.clone();
            s.hklf = a.hklf;
            s.meta = a.meta.clone();
            s.mode = a.mode.clone();
            s.rules = a.rules.clone();
            s
        } else {
            a.clone()
        };
        if matches!(cmd.as_str(), "run" | "refine" | "solve")
            && let Some(dir) = a.out_dir.as_ref()
            && is_job(dir)
        {
            source.command = "evidence".into();
            source.files = vec![dir.display().to_string()];
            source.topic = "summary".into();
            source.fcf = None;
            source.hkl = None;
            source.meta = None;
            source.block = None;
            let view = job_view(&source.files[0], &source)?.reports.remove(0);
            let result = &mut d.reports[0];
            result.file = view.file;
            result.findings.extend(view.findings);
            result.notes.extend(view.notes);
            result.data.extend(view.data);
            result.finish();
        }
        if source.command == "draw" && source.format.is_none() {
            source.format = Some(source.output_format())
        }
        source.map = None;
        source.fab = None;
        source.output = None;
        source.out_dir = None;
        source.pdf = false;
        for r in d.reports {
            if !r.block.is_empty() {
                source.block = Some(r.block.clone())
            }
            self.sources.push(source.clone());
            self.doc.reports.push(r)
        }
        self.switch(match cmd.as_str() {
            "void" | "squeeze" => 5,
            "geometry" | "hydrogen" | "list" | "table" | "tls" | "coordination" | "stereo"
            | "line" | "centroid" | "ring" => 2,
            "symmetry" | "newsym" | "nonsym" | "reduce" => 3,
            "reflections" | "xprep" | "patterson" | "rotation" | "substructure" | "absorption"
            | "map" | "contour" | "twin" | "absolute" | "powder" => 4,
            "draw" | "fit" | "plane" | "prepare" | "phase" | "convert" => 6,
            "evidence" => match a.topic.as_str() {
                "summary" => 0,
                "alerts" => 1,
                "observations" | "starts" => 4,
                _ => 6,
            },
            _ => 0,
        })?;
        if cmd == "evidence" && matches!(a.topic.as_str(), "observations" | "starts") {
            self.table = Some(
                if a.topic == "starts" {
                    "starts"
                } else {
                    "observation_evidence"
                }
                .to_string(),
            );
            self.refresh()?;
        }
        self.status = format!("Completed   {cmd}    [  previous dataset");
        Ok(())
    }
    fn export(&mut self, s: &str) -> Result<()> {
        let d = Document::new(vec![self.current().context("open a report first")?.clone()]);
        let target = PathBuf::from(s);
        let mut a = self.sources.get(self.active).unwrap_or(&self.args).clone();
        a.command = "report".into();
        a.pretty = false;
        a.json = false;
        a.output = Some(target.clone());
        a.format = None;
        if target.extension().is_none() {
            output::bundle(&d, &a, &target)?
        } else {
            files::save(&target, output::render(&d, &a, &a.output_format())?)?
        }
        self.status = format!("Saved   {s}");
        Ok(())
    }
    fn accept(&mut self) -> Result<()> {
        let mode = self.mode;
        self.mode = Mode::Normal;
        let text = std::mem::take(&mut self.entry);
        match mode {
            Mode::Search => {
                self.query = text;
                self.sel = 0;
                self.refresh()?
            }
            Mode::Reply => {
                if let Some(&Item::Alert(i)) = self.items.get(self.sel) {
                    self.doc.reports[self.active].findings[i].author_response = text;
                    self.status = "Response edited   e  export".into()
                }
            }
            Mode::Open => {
                let path = text.trim();
                ensure!(!path.is_empty(), "enter a file or directory");
                let mut value = path.to_owned();
                if !self.directory.join(path).exists() {
                    if let [first, .., last] = path.as_bytes()
                        && first == last
                        && matches!(first, b'\'' | b'"')
                    {
                        value = path[1..path.len() - 1].to_string();
                    } else {
                        value = value.replace("\\ ", " ");
                    }
                }
                let path = Path::new(&value);
                let p = if let Ok(relative) = path.strip_prefix("~") {
                    PathBuf::from(std::env::var_os("HOME").context("home directory unavailable")?)
                        .join(relative)
                } else {
                    self.directory.join(path)
                };
                ensure!(p.is_file() || p.is_dir(), "file or directory not found");
                self.open(p)?;
            }
            Mode::Name => self.rename_dataset(text.trim())?,
            Mode::WriteData => self.write_dataset(text.trim())?,
            Mode::Export => self.export(text.trim())?,
            Mode::Command => self.calculate(text.trim())?,
            Mode::Pair => {
                let mut next = self
                    .sources
                    .get(self.active)
                    .context("open a structure first")?
                    .clone();
                next.hklf = None;
                if !matches!(
                    next.command.as_str(),
                    "tui" | "check" | "analyze" | "reflections" | "twin" | "absolute" | "map"
                ) {
                    let mut base = self.args.clone();
                    base.files = next.files;
                    base.block = next.block;
                    base.mode = next.mode;
                    base.rules = next.rules;
                    base.reference = None;
                    base.engine = "native".into();
                    base.responses = None;
                    base.hklf = None;
                    base.meta = None;
                    next = base;
                }
                match files::extension(text.trim()).as_str() {
                    "fcf" => {
                        next.fcf = Some(text.trim().into());
                        next.hkl = None
                    }
                    "hkl" => {
                        next.hkl = Some(text.trim().into());
                        next.fcf = None
                    }
                    _ => bail!("supply an FCF or HKL path"),
                }
                next.deep = true;
                let previous = std::mem::replace(&mut self.sources[self.active], next);
                if let Err(e) = self.rerun() {
                    self.sources[self.active] = previous;
                    return Err(e);
                }
            }
            _ => {}
        }
        Ok(())
    }
    fn key(&mut self, event: KeyEvent) -> Result<bool> {
        let key = event.code;
        if event.modifiers.contains(KeyModifiers::CONTROL) && key == KeyCode::Char('c') {
            return Ok(true);
        }
        if self.mode == Mode::Help {
            match key {
                KeyCode::Down | KeyCode::Char('j') => {
                    self.scroll = self
                        .scroll
                        .saturating_add(1)
                        .min(HELP.lines().count().saturating_sub(1) as u16)
                }
                KeyCode::PageDown => {
                    self.scroll = self
                        .scroll
                        .saturating_add(10)
                        .min(HELP.lines().count().saturating_sub(1) as u16)
                }
                KeyCode::Up | KeyCode::Char('k') => self.scroll = self.scroll.saturating_sub(1),
                KeyCode::PageUp => self.scroll = self.scroll.saturating_sub(10),
                _ => {
                    self.mode = Mode::Normal;
                    self.scroll = 0;
                }
            }
            return Ok(false);
        }
        if self.mode != Mode::Normal {
            match key {
                KeyCode::Esc => {
                    self.mode = Mode::Normal;
                    self.entry.clear();
                    self.status = "Cancelled".into()
                }
                KeyCode::Enter => self.accept()?,
                KeyCode::Backspace => {
                    self.entry.pop();
                }
                KeyCode::Char('u') if event.modifiers.contains(KeyModifiers::CONTROL) => {
                    self.entry.clear()
                }
                KeyCode::Char(c) if self.entry.len() < 16384 && !c.is_control() => {
                    self.entry.push(c)
                }
                _ => {}
            }
            return Ok(false);
        }
        self.entry.clear();
        let n = self.items.len().saturating_sub(1);
        match key {
            KeyCode::Char('q') => return Ok(true),
            KeyCode::Char('?') | KeyCode::F(1) => {
                self.mode = Mode::Help;
                self.scroll = 0
            }
            KeyCode::Tab | KeyCode::Right => self.switch(self.tab + 1)?,
            KeyCode::BackTab | KeyCode::Left => self.switch(self.tab + TABS.len() - 1)?,
            KeyCode::Char(c @ '1'..='9') => self.switch((c as usize) - ('1' as usize))?,
            KeyCode::Char('h') => self.browse(self.directory.clone(), true)?,
            KeyCode::Char('p') if self.tab == 7 => self.mode = Mode::Open,
            KeyCode::Char(' ') if self.tab == 0 && !self.expanded => {
                self.projection = (self.projection + 1) % 4
            }
            KeyCode::Char('t') if self.tab == 0 && !self.expanded => {
                self.reciprocal = !self.reciprocal
            }
            KeyCode::Char('o') => self.switch(7)?,
            KeyCode::Char('D') => self.switch(PAGE)?,
            KeyCode::Char(' ') if self.tab == PAGE => self.mark_dataset()?,
            KeyCode::Char('n') if self.tab == PAGE => {
                let i = self.dataset_index()?;
                self.entry = self.doc.reports[i]
                    .info
                    .get("workspace_label")
                    .cloned()
                    .unwrap_or_default();
                self.mode = Mode::Name;
            }
            KeyCode::Char('p') if self.tab == PAGE => self.mode = Mode::WriteData,
            KeyCode::Char('y' | 'l') if self.tab == PAGE => {
                self.calculate_series(key == KeyCode::Char('l'))?
            }
            KeyCode::Char('x') if self.tab == PAGE => self.close_dataset()?,
            KeyCode::Char('z') if self.tab == PAGE => self.restore_dataset()?,
            KeyCode::Char('t') if self.tab == PAGE => self.next_scale(),
            KeyCode::Char(']') | KeyCode::Char('[') if !self.sources.is_empty() => {
                let len = self.sources.len();
                self.active = (self.active
                    + if key == KeyCode::Char(']') {
                        1
                    } else {
                        len - 1
                    })
                    % len;
                self.switch(if self.tab == 7 { 0 } else { self.tab })?;
            }
            KeyCode::Up | KeyCode::Char('k') => {
                if self.expanded {
                    self.scroll = self.scroll.saturating_sub(1)
                } else {
                    self.sel = self.sel.saturating_sub(1);
                    self.scroll = 0
                }
            }
            KeyCode::Down | KeyCode::Char('j') => {
                if self.expanded {
                    self.scroll = self.scroll.saturating_add(1)
                } else {
                    self.sel = (self.sel + 1).min(n);
                    self.scroll = 0
                }
            }
            KeyCode::Home => {
                self.sel = 0;
                self.scroll = 0
            }
            KeyCode::End => {
                self.sel = n;
                self.scroll = 0
            }
            KeyCode::PageUp if self.home => self.sel = self.sel.saturating_sub(8),
            KeyCode::PageDown if self.home => self.sel = (self.sel + 8).min(n),
            KeyCode::PageUp => self.scroll = self.scroll.saturating_sub(8),
            KeyCode::PageDown => self.scroll = self.scroll.saturating_add(8),
            KeyCode::Char('a' | 'A' | 'b' | 'B' | 'c' | 'C' | 'g' | 'G' | '0') => {
                if self.tab != 1 {
                    self.switch(1)?
                }
                let KeyCode::Char(c) = key else {
                    unreachable!()
                };
                let c = c.to_ascii_uppercase();
                self.filter = if self.filter == Some(c) || c == '0' {
                    None
                } else {
                    Some(c)
                };
                self.sel = 0;
                self.refresh()?
            }
            KeyCode::Esc => {
                if self.expanded {
                    self.expanded = false;
                    self.scroll = 0
                } else if !self.query.is_empty() {
                    self.query.clear();
                    self.refresh()?
                } else if self.table.is_some() {
                    self.switch(self.tab)?
                } else if self.filter.is_some() {
                    self.filter = None;
                    self.refresh()?
                } else if self.sources.is_empty() {
                    self.browse(self.directory.clone(), true)?
                } else {
                    self.switch(0)?
                }
            }
            KeyCode::Backspace if self.tab == 7 => {
                if let Some(p) = self.directory.parent() {
                    self.open(p.to_owned())?
                }
            }
            KeyCode::Enter => {
                if self.expanded {
                    self.expanded = false;
                    self.scroll = 0
                } else if let Some(item) = self.items.get(self.sel).cloned() {
                    match item {
                        Item::Dataset(i) => self.select_dataset(i)?,
                        Item::File(path) => self.open(path)?,
                        Item::Entry(k, i) if k == "review_groups" => {
                            let idx = self.current().unwrap().data[&k][i]["example"]["offset"]
                                .as_u64()
                                .context("missing alert offset")?
                                as usize;
                            self.filter = None;
                            self.switch(1)?;
                            self.sel = idx.min(self.items.len().saturating_sub(1));
                            self.expanded = true;
                        }
                        Item::Table(k) if self.current().unwrap().data[&k].is_array() => {
                            self.table = Some(k);
                            self.query.clear();
                            self.sel = 0;
                            self.refresh()?
                        }
                        Item::Info(_, _) if self.tab == 5 => self.calculate("void --grid 0.2")?,
                        _ => self.expanded = true,
                    }
                }
            }
            KeyCode::Char('/') => self.mode = Mode::Search,
            KeyCode::Char('e') => self.mode = Mode::Export,
            KeyCode::Char('w') => {
                if let Some(Item::Alert(i)) = self.items.get(self.sel) {
                    self.entry = self.current().unwrap().findings[*i].author_response.clone();
                    self.mode = Mode::Reply
                }
            }
            KeyCode::Char('f') => self.mode = Mode::Pair,
            KeyCode::Char(':') => self.mode = Mode::Command,
            KeyCode::Char('m') => {
                let src = self
                    .sources
                    .get_mut(self.active)
                    .context("open a dataset first")?;
                let previous = src.mode.clone();
                src.mode = if previous == "model" {
                    "experiment".into()
                } else {
                    "model".into()
                };
                if let Err(e) = self.rerun() {
                    self.sources[self.active].mode = previous;
                    return Err(e);
                }
            }
            KeyCode::Char('u') => {
                if self.current().is_some_and(|r| {
                    r.data
                        .get("review_groups")
                        .and_then(Value::as_array)
                        .is_some_and(|v| !v.is_empty())
                }) {
                    self.switch(6)?;
                    self.table = Some("review_groups".into());
                    self.refresh()?;
                    self.status =
                        "Enter opens the first matching alert · Esc returns to the tables".into()
                } else {
                    self.status = "No grouped validation alerts for this dataset".into()
                }
            }
            KeyCode::Char('i') => self.calculate("inspect")?,
            KeyCode::Char('d') => self.calculate("evidence --topic diagnostics")?,
            KeyCode::Char('v') => self.calculate("evidence --topic observations")?,
            KeyCode::Char('s') => self.calculate("evidence --topic starts")?,
            KeyCode::Char('r') => self.rerun()?,
            _ => {}
        }
        Ok(false)
    }
}
fn words(s: &str) -> Result<Vec<String>> {
    let mut args = Vec::new();
    let mut word = String::new();
    let mut q = None;
    for c in s.chars() {
        if let Some(t) = q {
            if c == t { q = None } else { word.push(c) }
        } else if matches!(c, '\'' | '"') {
            q = Some(c)
        } else if c.is_whitespace() {
            if !word.is_empty() {
                args.push(std::mem::take(&mut word))
            }
        } else {
            word.push(c)
        }
    }
    ensure!(q.is_none(), "unclosed quote");
    if !word.is_empty() {
        args.push(word)
    }
    Ok(args)
}

struct Reset;
impl Drop for Reset {
    fn drop(&mut self) {
        let _ = terminal::disable_raw_mode();
        let _ = execute!(
            io::stdout(),
            DisableBracketedPaste,
            Show,
            LeaveAlternateScreen
        );
    }
}
pub fn run(a: &Args) -> Result<()> {
    let mut app = App::new(a)?;
    if a.snapshot {
        return snapshot::render(a, &app);
    }
    ensure!(
        io::stdout().is_terminal() && io::stdin().is_terminal(),
        "a terminal is required. Use --snapshot to render a static view"
    );
    terminal::enable_raw_mode()?;
    let _guard = Reset;
    execute!(io::stdout(), EnterAlternateScreen, EnableBracketedPaste)?;
    let indexed = palette::indexed();
    let mut terminal = Terminal::new(CrosstermBackend::new(io::stdout()))?;
    loop {
        terminal.draw(|frame| {
            draw(frame, &app);
            if indexed {
                palette::apply(frame);
            }
        })?;
        match event::read()? {
            Event::Paste(text) => {
                if app.mode == Mode::Normal && app.tab == 7 {
                    app.mode = Mode::Open;
                    app.entry.clear();
                }
                if !matches!(app.mode, Mode::Normal | Mode::Help) {
                    for c in text.chars() {
                        if app.entry.len() + c.len_utf8() > 16384 {
                            break;
                        }
                        if !c.is_control() {
                            app.entry.push(c);
                        }
                    }
                }
            }
            Event::Key(k) if k.kind != KeyEventKind::Release => match app.key(k) {
                Ok(true) => break,
                Ok(false) => {}
                Err(e) => {
                    app.status = format!("Error  {e:#}");
                    app.mode = Mode::Normal
                }
            },
            _ => {}
        }
    }
    Ok(())
}
