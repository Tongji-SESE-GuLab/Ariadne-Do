//! Terminal layout. Only the empty workspace uses the poster. All other
//! views share one responsive header, selection strip, detail area and prompt.
use super::*;
use unicode_width::UnicodeWidthStr;

fn style(fg: Color) -> Style {
    Style::default().fg(fg)
}
fn span(text: impl Into<String>, fg: Color) -> Span<'static> {
    Span::styled(text.into(), style(fg))
}
fn strong(text: impl Into<String>, fg: Color) -> Span<'static> {
    Span::styled(text.into(), style(fg).bold())
}
pub(super) fn paint(f: &mut Frame, area: Rect, bg: Color) {
    f.render_widget(Block::default().style(style(TEXT).bg(bg)), area);
}
pub(super) fn put(f: &mut Frame, x: u16, y: u16, text: &str, style: Style) {
    if f.area().contains((x, y).into()) {
        f.buffer_mut().set_string(x, y, text, style);
    }
}
pub(super) fn right(f: &mut Frame, end: u16, y: u16, text: &str, fg: Color) {
    let x = end.saturating_sub(text.width() as u16);
    put(f, x, y, text, style(fg))
}
pub(super) fn line(f: &mut Frame, x: u16, y: u16, width: u16, parts: Vec<Span<'_>>) {
    if width > 0 && f.area().contains((x, y).into()) {
        f.buffer_mut().set_line(x, y, &Line::from(parts), width);
    }
}
pub(super) fn rule(f: &mut Frame, x: u16, y: u16, width: u16) {
    put(f, x, y, &"─".repeat(width as usize), style(HAIRLINE))
}
fn tail(s: &str, width: usize) -> String {
    if width == 0 {
        return String::new();
    }
    if s.width() <= width {
        return clean(s);
    }
    let mut n = 1;
    let mut start = s.len();
    for (i, ch) in s.char_indices().rev() {
        n += ch.width().unwrap_or(0);
        if n > width {
            break;
        }
        start = i;
    }
    format!("…{}", clean(&s[start..]))
}
fn location(path: &Path, width: usize) -> String {
    let text = std::env::var_os("HOME")
        .and_then(|home| path.strip_prefix(home).ok())
        .map(|x| Path::new("~").join(x))
        .unwrap_or_else(|| path.to_owned());
    tail(&text.to_string_lossy(), width)
}
fn file_kind(path: &Path, up: bool) -> (&'static str, &'static str, Color) {
    if up {
        return ("↑", "Parent", DIM);
    }
    if path.is_dir() {
        if is_job(path) {
            return ("◆", "Refinement", GOLD);
        }
        return ("▸", "Folder", DIM);
    }
    match files::extension(&path.to_string_lossy()).as_str() {
        "cif" | "res" | "ins" | "pdb" | "spf" => ("◇", "Structure", ACCENT),
        "hkl" | "mtz" | "sca" | "xds" | "csv" => ("∷", "Reflections", LILAC),
        "fcf" => ("∷", "F factors", LILAC),
        "chk" | "html" | "htm" | "txt" => ("≡", "Report", GOLD),
        _ => ("·", "JSON", DIM),
    }
}
fn active_row(f: &mut Frame, rect: Rect) {
    paint(f, rect, ACTIVE);
    put(f, rect.x, rect.y, "▌", style(LILAC).bg(ACTIVE));
}
fn files_row(f: &mut Frame, app: &App, r: Rect, path: &Path, on: bool) {
    let up = app.directory.parent() == Some(path);
    let (symbol, kind, fg) = file_kind(path, up);
    let name = if up {
        "..".into()
    } else {
        path.file_name().unwrap_or_default().to_string_lossy()
    };
    let tag = r.width >= 34;
    let end = if tag { r.right() - 14 } else { r.right() - 1 };
    if on {
        active_row(f, r);
    }
    let ww = (end - r.x).saturating_sub(5) as usize;
    put(f, r.x + 2, r.y, symbol, style(if on { GOLD } else { fg }));
    let title = truncate(&name, ww);
    put(
        f,
        r.x + 5,
        r.y,
        &title,
        if on {
            style(TEXT).bold()
        } else {
            style(if path.is_dir() { DIM } else { TEXT })
        },
    );
    if tag {
        right(f, r.right() - 2, r.y, kind, if on { LILAC } else { MUTED });
    }
}
fn start_row(app: &App, capacity: usize) -> usize {
    app.sel
        .saturating_sub(capacity / 2)
        .min(app.items.len().saturating_sub(capacity))
}
fn counter(app: &App) -> String {
    let count = app.items.len();
    format!("{}/{}", (app.sel + 1).min(count), count)
}

fn home(f: &mut Frame, app: &App, area: Rect) {
    let wide = area.width >= 74 && area.height >= 14;
    let h = area.height;
    let w = area.width;
    let margin = match w {
        132.. => 7,
        105.. => 5,
        78.. => 4,
        52.. => 3,
        _ => 2,
    };
    let width = if wide {
        ((w as u32 * 47 / 100) as u16).clamp(37, 73)
    } else {
        (w - margin * 2).min(68)
    };
    let x = if !wide { (w - width) / 2 } else { margin };
    let end = x + width;
    let tall = h >= 27;
    let mut y = if h > 40 {
        (h - 31) / 3
    } else if tall {
        2
    } else {
        1
    };
    if wide {
        let start = end + 1;
        app.artwork
            .borrow_mut()
            .paint(f, Rect::new(start, 0, w - start - 1, h));
    }
    let mark = signature::wordmark(
        width,
        if h >= 25 {
            5
        } else if h >= 18 {
            4
        } else if h >= 13 {
            3
        } else {
            0
        },
    );
    if h >= 18 {
        let title = if width >= 36 {
            "S I N G L E   C R Y S T A L"
        } else {
            "SINGLE CRYSTAL"
        };
        line(
            f,
            x,
            y,
            width,
            vec![strong("✦  ", GOLD), span(title, ACCENT)],
        );
        y += if tall { 3 } else { 2 };
    }
    if mark.is_empty() {
        line(
            f,
            x,
            y,
            width,
            vec![
                strong("✧  ", GOLD),
                strong("Ariadne Do", TEXT),
                span(format!("    v{VERSION}"), DIM),
            ],
        );
        y += 1;
    } else {
        for (i, (name, word)) in mark.iter().enumerate() {
            let ink = if i < mark.len() / 2 {
                Color::Rgb(249, 247, 255)
            } else {
                Color::Rgb(219, 224, 255)
            };
            line(
                f,
                x,
                y,
                width,
                vec![span(*name, ink), span("  ", TEXT), span(*word, LILAC)],
            );
            y += 1;
        }
    }
    if h >= 25 {
        y += 1;
        let label = if width >= 43 {
            "Structure   ·   Diffraction   ·   Refinement"
        } else {
            "Structure  ·  Diffraction  ·  Refinement"
        };
        if width >= label.width() as u16 {
            put(f, x, y, label, style(DIM));
            y += 1;
        }
    }
    y += if h >= 31 {
        3
    } else if h >= 21 {
        2
    } else if h >= 10 {
        1
    } else {
        0
    };
    let count = counter(app);
    let n = width.saturating_sub(count.width() as u16 + 10) as usize;
    let dir = if app.query.is_empty() {
        let folder = app
            .directory
            .file_name()
            .map(|s| format!("…/{}", s.to_string_lossy()))
            .unwrap_or_else(|| "/".into());
        if app.directory.starts_with(
            std::env::var_os("HOME")
                .map(PathBuf::from)
                .unwrap_or_default(),
        ) {
            location(&app.directory, n)
        } else {
            tail(&folder, n)
        }
    } else {
        truncate(&format!("/{}", app.query), n)
    };
    line(
        f,
        x,
        y,
        width,
        vec![strong("Open   ", TEXT), span(dir, DIM)],
    );
    right(f, end - 1, y, &count, LILAC);
    y += 1;
    if h.saturating_sub(y) >= 4 {
        rule(f, x, y, width);
        y += if tall { 2 } else { 1 };
    }
    let slots = h.saturating_sub(y + u16::from(h > 16)).max(1) as usize;
    let step = if slots >= 11 && app.items.len() <= slots.div_ceil(2) {
        2usize
    } else {
        1
    };
    let visible = slots.div_ceil(step);
    let start = start_row(app, visible);
    let grouped = step == 1 && slots >= app.items.len() + 4;
    let mut previous = None;
    for (j, item) in app.items.iter().enumerate().skip(start).take(visible) {
        if let Item::File(path) = item {
            if grouped {
                let kind = if app.directory.parent() == Some(path) {
                    4
                } else {
                    file_order(path)
                };
                if previous.is_some_and(|last| last != kind) {
                    y += 1;
                }
                previous = Some(kind);
            }
            files_row(f, app, Rect::new(x, y, width, 1), path, app.sel == j);
            y += step as u16;
        }
    }
    if app.items.is_empty() {
        put(f, x, y, "  No matching files", style(DIM));
    }
}

fn title_bar(f: &mut Frame, app: &App, r: Rect) {
    let margin = if r.width >= 78 { 3 } else { 1 };
    let x = r.x + margin;
    let end = r.right() - margin;
    let y = r.y + u16::from(r.height >= 5);
    let mut title = vec![strong("✦  ", GOLD), strong("Ariadne Do", TEXT)];
    let mut room = end - x;
    if let Some(report) = app.current() {
        let n = format!("[{}/{}]", app.active + 1, app.sources.len());
        title.push(span(format!("   {n}  "), LILAC));
        let name = Path::new(&report.file)
            .file_name()
            .unwrap_or_default()
            .to_string_lossy();
        title.push(strong(clean(&name), ACCENT));
        if r.width >= 84 && !report.block.is_empty() {
            title.push(span(format!("  /  {}", clean(&report.block)), DIM));
        }
        let mut counts = vec![];
        for l in crate::report::LEVELS {
            let num = report.counts.get(&l).copied().unwrap_or(0);
            counts.push(strong(
                format!("{l} {num}"),
                if num > 0 { level(l) } else { DIM },
            ));
            if l != 'G' {
                counts.push(span("   ", MUTED));
            }
        }
        let n = Line::from(counts.clone()).width() as u16;
        if r.width >= 76 {
            line(f, end - n, y, n, counts);
            room = room.saturating_sub(n + 2);
        } else if r.height >= 3 {
            line(f, x, y + 1, room, counts);
        }
        if r.width >= 76 && r.height >= 4 {
            let mut parts = vec![];
            for key in ["space_group", "formula", "mode"] {
                if let Some(s) = report.info.get(key) {
                    parts.push(span(format!("{}   ", clean(s)), DIM));
                }
            }
            if let Some(value) = report.metrics.get("R1_gt") {
                parts.push(span(format!("R1 {value:.4}   "), TEXT));
            }
            let engine = clean(output::source(report));
            let cmd = report.info.get("command").map_or("", String::as_str);
            let note = if cmd.is_empty() || cmd == "tui" {
                engine
            } else {
                format!("{engine}   ·   {}", clean(cmd))
            };
            let note = tail(&note, ((end - x) / 2) as usize);
            line(
                f,
                x,
                y + 1,
                (end - x).saturating_sub(note.width() as u16 + 2),
                parts,
            );
            right(f, end, y + 1, &note, MUTED);
        }
    } else {
        title.push(span(format!("   v{VERSION}"), MUTED));
        if r.height >= 3 {
            put(
                f,
                x,
                y + 1,
                &location(&app.directory, (end - x) as usize),
                style(DIM),
            );
        }
    }
    line(f, x, y, room, title);
    let width = end - x;
    let compact = width < 100;
    let mut tabs = vec![];
    for (i, name) in TABS.iter().enumerate() {
        let t = if !compact || app.tab == i {
            format!(" {} {} ", i + 1, name)
        } else if width >= 71 {
            format!(" {} {} ", i + 1, &name[..3])
        } else if width >= 39 {
            format!(" {} ", i + 1)
        } else {
            format!("{} ", i + 1)
        };
        tabs.push(Span::styled(
            t,
            if app.tab == i {
                style(LILAC).bg(ACTIVE).bold()
            } else {
                style(DIM)
            },
        ));
    }
    let y = r.bottom() - 1;
    paint(f, Rect::new(0, y, r.width, 1), PANEL);
    line(f, x, y, width, tabs);
}

fn key_name(key: &str) -> String {
    match key {
        "space_group" => "Space group",
        "crystal_system" => "Crystal system",
        "space_group_number" => "Group number",
        "temperature_K" => "Temperature / K",
        "R_int" | "Rint" => "Rint",
        "d_min_A" => "d min / Å",
        "completeness_max" => "Completeness",
        "independent_data_per_parameter" => "Data / parameter",
        "nonhydrogen_sites" => "Non-H sites",
        "hydrogen_sites" => "Hydrogen sites",
        "aniso_sites" => "Anisotropic sites",
        "network_dimension" => "Network dimension",
        "bond_precision_CC_A" => "C–C precision / Å",
        "connected_components" => "Components",
        "metric_twin_candidates" => "Metric twin laws",
        "absolute_structure" => "Absolute structure",
        "map_max" => "Map max / e Å⁻³",
        "map_min" => "Map min / e Å⁻³",
        "hall" => "Hall symbol",
        "doi" => "DOI",
        "formula" => "Formula",
        "cell_contents" => "Cell contents",
        "volume_A3" => "Volume / Å³",
        "model_density_g_cm3" => "Density / g cm⁻³",
        "formula_Mr" => "Formula mass",
        "model_electrons" => "Electrons / cell",
        "sites_asu" => "Sites / ASU",
        "sites_cell" => "Sites / cell",
        "operators" => "Symmetry operators",
        "R1_gt" => "R1 (observed)",
        "fcf_R1_2sigma" => "R1 (FCF, 2σ)",
        "fcf_wR2" => "wR2 (FCF)",
        "fcf_GoF" => "GoF (FCF)",
        _ => return key.into(),
    }
    .into()
}
fn data_row(f: &mut Frame, app: &App, item: &Item, area: Rect, on: bool) {
    if let Item::File(p) = item {
        files_row(f, app, area, p, on);
        return;
    }
    if on {
        active_row(f, area);
    }
    let x = area.x + 2;
    let w = area.width.saturating_sub(3);
    let y = area.y;
    let fg = if on { TEXT } else { Color::Rgb(204, 209, 237) };
    if let Item::Info(k, v) = item
        && app.tab == 0
        && w >= 26
    {
        let key = key_name(k);
        let split = (w * 5 / 11).clamp(12, 28);
        let label = truncate(&key, split.saturating_sub(1) as usize);
        let val = truncate(v.trim(), (w - split) as usize);
        put(f, x, y, &label, style(if on { LILAC } else { DIM }));
        put(
            f,
            x + split,
            y,
            &val,
            if on { style(TEXT).bold() } else { style(fg) },
        );
        return;
    }
    if let Item::Alert(idx) = item {
        let alert = &app.current().unwrap().findings[*idx];
        let suffix = if alert.author_response.is_empty() {
            ""
        } else {
            "  ✓"
        };
        let label = alert.label();
        let message = if !alert.subject.is_empty() {
            &alert.subject
        } else if !alert.object.is_empty() {
            &alert.object
        } else {
            &alert.message
        };
        let room = (w as usize).saturating_sub(label.width() + suffix.width() + 6);
        let text = truncate(message, room);
        line(
            f,
            x,
            y,
            w,
            vec![
                strong(format!("{}  ", alert.level), level(alert.level)),
                strong(label, fg),
                span(suffix, ACCENT),
                span(format!("   {text}"), DIM),
            ],
        );
        return;
    }
    let title = truncate(&app.title(item), w as usize);
    put(
        f,
        x,
        y,
        &title,
        if on { style(fg).bold() } else { style(fg) },
    );
}
fn list(f: &mut Frame, app: &App, area: Rect) {
    if area.width < 8 || area.height < 2 {
        return;
    }
    let count = counter(app);
    let mut title = app.table.as_deref().unwrap_or(TABS[app.tab]).to_owned();
    if app.tab == 1
        && let Some(l) = app.filter
    {
        title.push_str(&format!(" · {l}"));
    }
    if !app.query.is_empty() {
        title.push_str(&format!("  /{}", app.query));
    }
    let x = area.x;
    let w = area.width;
    let mut y = area.y;
    let room = w.saturating_sub(count.width() as u16 + 5);
    put(
        f,
        x + 1,
        y,
        &truncate(&title, room as usize),
        style(LILAC).bold(),
    );
    right(f, area.right() - 1, y, &count, DIM);
    y += 1;
    if area.height >= 8 {
        rule(f, x, y, w);
        y += 1;
    }
    let capacity = (area.bottom() - y) as usize;
    let start = start_row(app, capacity);
    for (i, item) in app.items.iter().enumerate().skip(start).take(capacity) {
        data_row(f, app, item, Rect::new(x, y, w, 1), i == app.sel);
        y += 1;
    }
    if app.items.is_empty() {
        let note = if app.tab == 1 {
            "No matching alerts"
        } else {
            "No records"
        };
        put(f, x + 2, y, note, style(DIM))
    }
}

fn detail(f: &mut Frame, app: &App, r: Rect) {
    if r.width < 10 || r.height < 3 {
        return;
    }
    if diagram::draw(f, app, r) {
        return;
    }
    paint(f, r, PANEL);
    let y = r.y + u16::from(r.height >= 15);
    let title = if app.expanded {
        "Detail    Esc to return"
    } else {
        "Detail"
    };
    put(f, r.x + 2, y, title, style(LILAC).bold());
    if !app.expanded && r.width > 38 {
        let action = match app.items.get(app.sel) {
            Some(Item::Alert(_)) => "w  Response",
            Some(Item::Dataset(_)) => "Enter  Activate",
            Some(Item::File(_) | Item::Table(_)) => "Enter  Open",
            _ => "Enter  Expand",
        };
        right(f, r.right() - 2, y, action, MUTED);
    }
    let content = app
        .items
        .get(app.sel)
        .map(|i| app.details(i))
        .unwrap_or_else(|| {
            if app.tab == 1 && app.current().is_some() {
                "No alerts in this selection.\n\n0  Show all levels".to_owned()
            } else {
                "Press o to browse or : to run an analysis.\n\nUse ? for all shortcuts.".to_owned()
            }
        });
    let mut body = Vec::new();
    for (i, s) in content.lines().enumerate() {
        let ink = if i == 0 {
            style(TEXT).bold()
        } else if s.starts_with("Review   ") {
            style(GOLD).bold()
        } else if s.starts_with("https://") {
            style(ACCENT)
        } else if matches!(s, "Author response" | "Evidence" | "Review" | "checkCIF") {
            style(ACCENT).bold()
        } else if i == 1 && app.tab == 1 {
            style(DIM)
        } else {
            style(TEXT)
        };
        body.push(Line::styled(clean(s), ink));
    }
    let start = y + if r.height >= 10 { 2 } else { 1 };
    let inner = Rect::new(
        r.x + 2,
        start,
        r.width - 4,
        r.bottom().saturating_sub(start),
    );
    f.render_widget(
        Paragraph::new(body)
            .wrap(Wrap { trim: false })
            .scroll((app.scroll, 0)),
        inner,
    );
}

fn workbench(f: &mut Frame, app: &App, area: Rect) {
    let hh = match area.height {
        24.. => 5,
        16.. => 4,
        10.. => 3,
        _ => 2,
    };
    title_bar(f, app, Rect::new(area.x, area.y, area.width, hh));
    let margin = if area.width >= 78 { 2 } else { 1 };
    let start = area.y + hh + u16::from(area.height >= 18);
    let r = Rect::new(
        margin,
        start,
        area.width - 2 * margin,
        area.bottom() - start,
    );
    if app.expanded {
        detail(f, app, r);
        return;
    }
    if area.width >= 76 {
        let gap = if area.width >= 102 { 3 } else { 1 };
        let l = (r.width as u32 * 44 / 100) as u16;
        list(f, app, Rect::new(r.x, r.y, l, r.height));
        detail(
            f,
            app,
            Rect::new(r.x + l + gap, r.y, r.width - l - gap, r.height),
        );
    } else if r.height >= 11 {
        let top = if diagram::available(app) && r.height >= 18 {
            (r.height / 3).min(10).min(r.height - 13)
        } else {
            r.height * 46 / 100
        };
        list(f, app, Rect::new(r.x, r.y, r.width, top));
        detail(
            f,
            app,
            Rect::new(r.x, r.y + top + 1, r.width, r.height - top - 1),
        );
    } else {
        list(f, app, r)
    }
}

fn shortcuts(app: &App) -> &'static [(&'static str, &'static str)] {
    if app.mode == Mode::Help {
        return &[("↑↓", "scroll"), ("Esc", "close")];
    }
    if app.expanded {
        return &[("Esc", "return"), ("↑↓", "scroll"), ("PgUp/PgDn", "page")];
    }
    if app.home {
        return &[
            ("↑↓", "select"),
            ("Enter", "open"),
            ("/", "find"),
            ("p", "path"),
            ("o", "files"),
            ("⌫", "parent"),
        ];
    }
    match app.tab {
        PAGE => &[
            ("Space", "mark"),
            ("y", "compare"),
            ("l", "merge"),
            ("p", "write"),
            ("t", "scale"),
            ("n", "name"),
            ("x", "close"),
            ("z", "undo"),
        ],
        0 if diagram::available(app) => &[
            ("Enter", "detail"),
            ("Space", "axis"),
            ("t", "dual cell"),
            ("2", "alerts"),
            (":", "run"),
            ("e", "export"),
            ("h", "home"),
        ],
        1 => &[
            ("Enter", "detail"),
            ("ABCG", "level"),
            ("u", "group"),
            ("w", "reply"),
            ("/", "find"),
            ("e", "export"),
            ("h", "home"),
        ],
        7 => &[
            ("Enter", "open"),
            ("p", "path"),
            ("/", "find"),
            ("⌫", "parent"),
            ("h", "home"),
        ],
        _ => &[
            ("Tab", "view"),
            ("/", "find"),
            (":", "run"),
            ("e", "export"),
            ("[]", "dataset"),
            ("o", "files"),
            ("h", "home"),
        ],
    }
}
fn footer(f: &mut Frame, app: &App, r: Rect) {
    let pad = if r.width >= 90 { 3 } else { 1 };
    let w = r.width - 2 * pad;
    let x = r.x + pad;
    let end = x + w;
    let y = r.y;
    let prefix = match app.mode {
        Mode::Name => "Dataset name",
        Mode::WriteData => "Write dataset",
        Mode::Reply => "Response",
        Mode::Pair => "FCF or HKL",
        Mode::Search => "/",
        Mode::Open => "Open path",
        Mode::Export => "Save as",
        Mode::Command => ":",
        _ => "",
    };
    if !prefix.is_empty() {
        paint(f, Rect::new(0, y, r.width, 1), ACTIVE);
        let input = tail(&app.entry, (w as usize).saturating_sub(prefix.len() + 3));
        line(
            f,
            x,
            y,
            w,
            vec![
                strong(format!("{prefix}  "), GOLD),
                span(input, TEXT),
                span("▌", LILAC),
            ],
        );
        line(
            f,
            x,
            y + 1,
            w,
            vec![
                strong("Enter ", ACCENT),
                span("accept   ", DIM),
                strong("Esc ", ACCENT),
                span("cancel   ", DIM),
                strong("Ctrl+U ", ACCENT),
                span("clear", DIM),
            ],
        );
        return;
    }
    let ready = app.status == "Ready";
    let show_name = app.home && r.width >= 65;
    if ready && app.home {
        rule(f, x, y, w);
    } else {
        let text = if ready {
            format!("{}   ", app.status)
        } else {
            clean(&app.status)
        };
        let fg = if app.status.starts_with("Error") {
            level('B')
        } else {
            ACCENT
        };
        let width = text.width().min(w as usize);
        put(
            f,
            x,
            y,
            &truncate(&text, width),
            style(if ready { MUTED } else { fg }),
        );
        if width < w as usize {
            rule(f, x + width as u16, y, w - width as u16);
        }
    }
    let mut parts = Vec::new();
    let mut available = w as usize;
    let sep = if r.width >= 106 { "    " } else { "  " };
    let name = format!("Ariadne Do   v{VERSION}");
    if show_name {
        available = available.saturating_sub(name.width() + 3);
    }
    let opt = if w >= 40 { "? help" } else { "?" };
    let trailing = format!("{opt}{sep}q quit");
    available = available.saturating_sub(trailing.width());
    for &(key, action) in shortcuts(app) {
        let need = key.width() + 1 + action.width() + sep.len();
        if available < need {
            continue;
        }
        available -= need;
        parts.push(strong(key, if key == "Enter" { GOLD } else { ACCENT }));
        parts.push(span(format!(" {action}{sep}"), DIM));
    }
    parts.push(strong("?", ACCENT));
    parts.push(span(format!("{}{sep}", &opt[1..]), DIM));
    parts.push(strong("q", ACCENT));
    parts.push(span(" quit", DIM));
    line(f, x, y + 1, w, parts);
    if show_name {
        right(f, end, y + 1, &name, MUTED);
    }
}

fn help(f: &mut Frame, app: &App, r: Rect) {
    let w = r.width.saturating_sub(2).min(83);
    let h = r.height.saturating_sub(2).min(32);
    let p = Rect::new((r.width - w) / 2, (r.height - h) / 2, w, h);
    f.render_widget(Clear, p);
    let heading = if w >= 48 {
        " ✦  Ariadne Do · Quick keys    ↑ ↓ scroll "
    } else {
        " Quick keys "
    };
    let block = Block::default()
        .borders(Borders::ALL)
        .border_type(ratatui::widgets::BorderType::Rounded)
        .title(strong(heading, LILAC))
        .border_style(style(HAIRLINE))
        .padding(ratatui::widgets::Padding::horizontal(1));
    f.render_widget(
        Paragraph::new(HELP)
            .scroll((app.scroll, 0))
            .block(block)
            .bg(PANEL)
            .fg(TEXT)
            .wrap(Wrap { trim: false }),
        p,
    );
}

pub(super) fn draw(f: &mut Frame, app: &App) {
    let area = f.area();
    paint(f, area, BG);
    if area.width < 34 || area.height < 9 {
        f.render_widget(
            Paragraph::new("Ariadne Do\nEnlarge terminal\nq quit").fg(ACCENT),
            area,
        );
        return;
    }
    let foot = if area.height >= 20 { 3 } else { 2 };
    let body = Rect::new(0, 0, area.width, area.height - foot);
    if app.home {
        home(f, app, body);
    } else {
        workbench(f, app, body);
    }
    footer(f, app, Rect::new(0, body.bottom(), area.width, foot));
    if app.mode == Mode::Help {
        help(f, app, area);
    }
}
