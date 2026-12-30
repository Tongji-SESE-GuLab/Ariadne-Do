//! Reflection interchange. One Obs represents one measured intensity,
//! including each individual member of an anomalous pair.
use crate::{
    cif::{Block, number},
    files,
    lattice::*,
    mtz,
    options::Args,
    reflection::{Data, Obs},
    xprep::Experiment,
};
use anyhow::{Context, Result, bail, ensure};
use serde_json::json;
use std::{collections::BTreeMap, fmt::Write};

type Pair = (Data, Option<Block>);
pub fn load(path: &str, a: &Args, hklf: Option<u8>) -> Result<Pair> {
    let raw = files::bytes(path)?;
    let format = a.reflection_format.as_str();
    if format == "mtz" || format == "auto" && raw.starts_with(b"MTZ ") {
        ensure!(
            hklf != Some(5),
            "MTZ observations cannot be interpreted as HKLF5 overlap records"
        );
        return mtz::read(&raw, path, a);
    }
    ensure!(
        !raw.contains(&0),
        "unsupported binary reflection format in {path}"
    );
    let text = crate::alerts::decode(&raw);
    let text = text.trim_start_matches('\u{feff}');
    if matches!(format, "auto" | "csv") && text.lines().next() == Some(crate::replay::HEADER) {
        return Ok((crate::replay::data(text, path, hklf)?, None));
    }
    let head = text
        .lines()
        .find(|s| !s.trim().is_empty())
        .unwrap_or("")
        .trim_start()
        .to_ascii_uppercase()
        .replace(' ', "");
    let detected = if format != "auto" {
        format
    } else if head.starts_with('{') {
        "ariadnexl"
    } else if head.starts_with("!FORMAT=XDS_ASCII")
        || head.contains("!OUTPUT_FILE=INTEGRATE.HKL")
        || head.contains("!FORMAT=INTEGRATE")
        || head.contains("!OUTPUT_FILE=XDS_ASCII")
    {
        "xds"
    } else if files::extension(path) == "sca"
        || text.lines().nth(1).is_some_and(|l| l.trim() == "-987")
    {
        "sca"
    } else if head.starts_with("H,K,L,") || files::extension(path) == "csv" {
        "csv"
    } else {
        "auto"
    };
    if matches!(detected, "sca" | "xds" | "csv") {
        ensure!(
            hklf != Some(5),
            "overlap groups require explicit HKLF5 records"
        )
    }
    ensure!(
        a.columns.is_none() && a.free_value.is_none() && a.free_column.is_none(),
        "--columns, --free-value and --free-column select MTZ columns"
    );
    match detected {
        "ariadnexl" => {
            ensure!(
                hklf != Some(5),
                "AriadneXL Reflections contains independent observations. Use signed HKLF5 for overlap groups"
            );
            Ok((crate::xl::reflections(text, path)?, None))
        }
        "xds" => xds(text, path, a),
        "sca" => sca(text, path),
        "csv" => csv(text, path),
        "hkl" => Ok((Data::hkl(text, path, hklf)?, None)),
        _ => {
            let data = Data::parse(text, path, hklf)?;
            if detected == "cif" {
                ensure!(data.1.is_some(), "expected a reflection CIF")
            }
            Ok(data)
        }
    }
}
pub(crate) fn create(path: &str, format: &str) -> Data {
    Data {
        format: format.into(),
        source: path.into(),
        hklf: 4,
        ..Data::default()
    }
}
pub(crate) fn push(
    d: &mut Data,
    h: H,
    i: f64,
    sig: f64,
    batch: i32,
    row: usize,
    status: &str,
) -> Result<()> {
    ensure!(
        h.iter().all(|x| x.unsigned_abs() <= 100000) && h != [0; 3],
        "invalid Miller index at row {row}"
    );
    ensure!(i.is_finite(), "invalid intensity at row {row}");
    if !sig.is_finite() || sig <= 0. {
        d.invalid.push(row)
    }
    d.rows.push(Obs {
        original: None,
        h,
        i,
        sig,
        fc2: None,
        phase: None,
        batch,
        row,
        group: d.rows.len() + 1,
        status: status.into(),
    });
    Ok(())
}
pub(crate) fn cell(b: &mut Block, p: &[f64]) -> Result<()> {
    let c = Cell::new(
        p.try_into()
            .map_err(|_| anyhow::anyhow!("expected six cell constants"))?,
    )?;
    for (tag, x) in CELL_TAGS.iter().zip(c.p) {
        b.set(tag, x)
    }
    Ok(())
}
pub(crate) fn finish(d: Data, b: Block) -> Result<Pair> {
    ensure!(!d.rows.is_empty(), "no usable intensities in {}", d.source);
    Ok((d, Some(b)))
}
fn csv(s: &str, path: &str) -> Result<Pair> {
    let mut d = create(path, "CSV");
    let mut lines = s
        .lines()
        .enumerate()
        .filter(|(_, l)| !l.trim().is_empty() && !l.starts_with('#'));
    let head = lines.next().context("missing CSV header")?.1;
    let names: Vec<_> = head
        .split(',')
        .map(|s| s.trim().trim_matches('"').to_ascii_lowercase())
        .collect();
    let col = |aliases: &[&str]| names.iter().position(|k| aliases.contains(&k.as_str()));
    let cols = [
        col(&["h"]),
        col(&["k"]),
        col(&["l"]),
        col(&["i", "intensity", "f2", "fo2"]),
        col(&["sigi", "sigma", "sig", "sigma_i", "sigma(i)"]),
    ];
    ensure!(
        cols.iter().all(Option::is_some),
        "CSV requires columns h,k,l,I,sigma"
    );
    let batch = col(&["batch", "frame", "iset"]);
    let role = col(&["role", "set_role"]);
    for (j, l) in lines {
        let f: Vec<_> = l.split(',').map(|s| s.trim().trim_matches('"')).collect();
        ensure!(f.len() == names.len(), "invalid CSV width at row {}", j + 1);
        let [h, k, l, x, y] = cols.map(|t| f[t.unwrap()]);
        let tag = match role.map(|t| f[t].to_ascii_lowercase()).as_deref() {
            None | Some("work" | "o" | "observed") => "",
            Some("f" | "audit" | "test" | "free") => "f",
            Some("selection") => "selection",
            Some("x" | "excluded") => "x",
            _ => bail!("unknown reflection role at row {}", j + 1),
        };
        push(
            &mut d,
            [h.parse()?, k.parse()?, l.parse()?],
            number(x),
            number(y),
            batch.map(|t| f[t].parse::<i32>()).transpose()?.unwrap_or(0),
            j + 1,
            tag,
        )?
    }
    d.import = json!({"columns":names});
    finish(d, Block::default())
}
fn xds(s: &str, path: &str, a: &Args) -> Result<Pair> {
    let mut b = Block {
        name: "XDS".into(),
        ..Block::default()
    };
    let mut d = create(path, "XDS_ASCII");
    let mut items = BTreeMap::new();
    let mut fields = 0usize;
    let mut merged = false;
    let mut law = None;
    let mut header = false;
    let mut integrate = false;
    let mut lines = s.lines().enumerate();
    let mut iset_info = BTreeMap::<i32, BTreeMap<String, String>>::new();
    let chosen = a
        .dataset
        .as_deref()
        .map(str::parse::<i32>)
        .transpose()
        .context("XDS --dataset needs an ISET number")?;
    for (j, line) in lines.by_ref() {
        let line = line.trim();
        if line.is_empty() {
            continue;
        }
        ensure!(
            line.starts_with('!'),
            "expected XDS header at line {}",
            j + 1
        );
        let line = line.trim_start_matches('!').trim();
        if line.starts_with("END_OF_HEADER") {
            header = true;
            break;
        }
        if line.contains("INTEGRATE.HKL") || line.starts_with("FORMAT=INTEGRATE") {
            integrate = true
        }
        let Some((key, value)) = line.split_once('=') else {
            continue;
        };
        let key = key.trim();
        let value = value.trim();
        let val = value.split_whitespace().next().unwrap_or_default();
        match key {
            "FORMAT" => {
                let v = line.replace(' ', "").to_ascii_uppercase();
                merged = v.contains("MERGE=TRUE");
                if v.contains("FRIEDEL'S_LAW=") {
                    law = Some(v.contains("FRIEDEL'S_LAW=TRUE"))
                }
            }
            "SPACE_GROUP_NUMBER" => {
                let n = val.parse::<usize>()?;
                if n != 0 {
                    b.set("space_group_IT_number", n)
                }
            }
            "UNIT_CELL_CONSTANTS" => cell(
                &mut b,
                &value
                    .split_whitespace()
                    .take(6)
                    .map(number)
                    .collect::<Vec<_>>(),
            )?,
            "X-RAY_WAVELENGTH" => b.set("diffrn_radiation_wavelength", val),
            "NUMBER_OF_ITEMS_IN_EACH_DATA_RECORD" => fields = val.parse()?,
            "ISET" => {
                if let Some((label, rest)) = value[val.len()..].trim().split_once('=') {
                    iset_info
                        .entry(val.parse()?)
                        .or_default()
                        .insert(label.trim().to_string(), rest.trim().to_string());
                }
            }
            _ if key.starts_with("ITEM_") => {
                let n = val.parse::<usize>()?;
                ensure!((1..=4096).contains(&n), "invalid XDS item {key}={n}");
                items.insert(key[5..].to_string(), n - 1);
            }
            _ => {}
        }
    }
    ensure!(header, "missing XDS END_OF_HEADER");
    if integrate && items.is_empty() {
        for (n, name) in ["H", "K", "L", "IOBS", "SIGMA(IOBS)", "XCAL", "YCAL", "ZCAL"]
            .iter()
            .enumerate()
        {
            items.insert(name.to_string(), n);
        }
    }
    if integrate {
        d.format = "INTEGRATE.HKL".into()
    }
    let field = |names: &[&str]| names.iter().find_map(|&k| items.get(k).copied());
    let required = [
        field(&["H"]),
        field(&["K"]),
        field(&["L"]),
        field(&["IOBS", "I", "I-OBS"]),
        field(&["SIGMA(IOBS)", "SIGMA(I)", "SIGMA"]),
    ];
    ensure!(
        required.iter().all(Option::is_some),
        "missing XDS H K L IOBS SIGMA(IOBS) definitions"
    );
    let iset = field(&["ISET"]);
    let zd = field(&["ZD", "ZCAL"]);
    if let Some(n) = chosen {
        ensure!(iset.is_some(), "XDS has no ITEM_ISET");
        if let Some(x) = iset_info.get(&n) {
            if let Some(w) = x.get("X-RAY_WAVELENGTH") {
                b.set("diffrn_radiation_wavelength", w)
            }
            if let Some(u) = x.get("UNIT_CELL_CONSTANTS") {
                cell(
                    &mut b,
                    &u.split_whitespace().take(6).map(number).collect::<Vec<_>>(),
                )?
            }
        }
    }
    ensure!(
        a.batch_size.is_none() || zd.is_some(),
        "--batch-size requires XDS ZD or ZCAL"
    );
    let max = *items.values().max().unwrap();
    let mut rejected = Vec::new();
    let mut omitted = 0usize;
    let mut terminated = false;
    let mut batches = BTreeMap::new();
    let mut sets = BTreeMap::new();
    for (j, line) in lines {
        let line = line.trim();
        if line.starts_with("!END_OF_DATA") {
            terminated = true;
            break;
        }
        if line.starts_with('!') || line.is_empty() {
            continue;
        }
        let parts: Vec<_> = line.split_whitespace().collect();
        ensure!(
            parts.len() > max && (fields == 0 || parts.len() == fields),
            "wrong XDS width at row {}",
            j + 1
        );
        let [h, k, l, x, y] = required.map(|id| parts[id.unwrap()]);
        let id = iset
            .map(|i| parts[i].parse::<i32>())
            .transpose()?
            .unwrap_or(0);
        if chosen.is_some_and(|n| n != id) {
            omitted += 1;
            continue;
        }
        let (intensity, sigma) = (number(x), number(y));
        if sigma <= 0. {
            rejected.push(j + 1);
            continue;
        }
        let batch = if let Some(size) = a.batch_size {
            let z = number(parts[zd.unwrap()]);
            ensure!(z.is_finite(), "invalid ZD at row {}", j + 1);
            let group = (id, (z / size as f64).floor() as i32);
            let n = i32::try_from(batches.len() + 1)?;
            *batches.entry(group).or_insert(n)
        } else {
            id
        };
        *sets.entry(id).or_insert(0usize) += 1;
        push(
            &mut d,
            [h.parse()?, k.parse()?, l.parse()?],
            intensity,
            sigma,
            batch,
            j + 1,
            "",
        )?
    }
    ensure!(terminated, "XDS file ends before !END_OF_DATA");
    if chosen.is_none() && sets.len() > 1 {
        let w: Vec<_> = sets
            .keys()
            .filter_map(|x| iset_info.get(x)?.get("X-RAY_WAVELENGTH").map(|v| number(v)))
            .collect();
        ensure!(
            w.iter().all(|v| (v - w[0]).abs() < 1e-6),
            "multiple wavelengths in XDS, select --dataset ISET"
        )
    }
    d.import = json!({"merged":merged,"friedel_law":law,"sets":sets,"columns_zero_based":items,"dataset_metadata":iset_info,
        "excluded_other_sets":omitted,"rejected_sigma_rows":rejected,"frame_batches":batches.iter().map(|(&(set,frame),&n)|json!({"iset":set,"bin":frame,"batch":n})).collect::<Vec<_>>()});
    finish(d, b)
}

fn fixed<'a>(s: &'a str, widths: &[usize]) -> Result<Vec<&'a str>> {
    ensure!(s.is_ascii(), "non-ASCII numeric record");
    let mut i = 0usize;
    let mut out = Vec::new();
    for &width in widths {
        out.push(
            s.get(i..(i + width).min(s.len()))
                .unwrap_or_default()
                .trim(),
        );
        i += width
    }
    Ok(out)
}
fn sca(s: &str, path: &str) -> Result<Pair> {
    let mut d = create(path, "Scalepack");
    let mut b = Block {
        name: "Scalepack".into(),
        ..Block::default()
    };
    let mut lines = s.lines().enumerate().filter(|(_, l)| !l.trim().is_empty());
    let first = lines.next().context("missing Scalepack header")?.1;
    let n = first.split_whitespace().next().unwrap().parse::<usize>()?;
    let original = first.split_whitespace().count() > 1;
    if original {
        ensure!((1..=384).contains(&n), "invalid Scalepack operation count");
        let sg = first
            .split_whitespace()
            .skip(1)
            .collect::<Vec<_>>()
            .join(" ");
        b.set("space_group_name_H-M_alt", &sg);
        for _ in 0..n {
            for width in [9, 3] {
                let record = lines
                    .next()
                    .context("incomplete Scalepack symmetry table")?
                    .1;
                ensure!(
                    record
                        .split_whitespace()
                        .filter_map(|s| s.parse::<i32>().ok())
                        .count()
                        == width,
                    "invalid Scalepack symmetry table"
                )
            }
        }
        d.format = "Scalepack original index".into()
    } else {
        ensure!(n == 1, "unexpected Scalepack header");
        lines.next().context("missing Scalepack second line")?;
        let line = lines.next().context("missing Scalepack unit cell")?.1;
        let mut parts = line.split_whitespace().collect::<Vec<_>>();
        if parts.len() < 7 && line.len() > 60 && line.is_ascii() {
            parts = fixed(&line[..60], &[10; 6])?;
            parts.push(line[60..].trim())
        }
        ensure!(parts.len() >= 7, "invalid Scalepack unit cell");
        cell(
            &mut b,
            &parts[..6].iter().map(|v| number(v)).collect::<Vec<_>>(),
        )?;
        b.set("space_group_name_H-M_alt", parts[6..].join(" "));
    }
    let mut pairs = 0;
    for (j, l) in lines {
        let parts: Vec<_> = l.split_whitespace().collect();
        let p = if original {
            if parts.len() == 12 {
                parts
            } else {
                fixed(l, &[4, 4, 4, 4, 4, 4, 6, 2, 2, 3, 8, 8])?
            }
        } else if l.len() >= 44 || parts.len() != 5 && parts.len() != 7 {
            fixed(l, &[4, 4, 4, 8, 8, 8, 8])?
        } else {
            parts
        };
        let h = [p[0].parse()?, p[1].parse()?, p[2].parse()?];
        if original {
            push(
                &mut d,
                h,
                number(p[10]),
                number(p[11]),
                p[6].parse()?,
                j + 1,
                "",
            )?
        } else {
            let plus = !p[3].is_empty();
            let minus = p.len() > 5 && !p[5].is_empty();
            ensure!(plus || minus, "empty Scalepack record {}", j + 1);
            if plus {
                push(
                    &mut d,
                    h,
                    number(p[3]),
                    number(p[4]),
                    0,
                    j + 1,
                    if minus { "I+" } else { "" },
                )?
            }
            if minus {
                push(
                    &mut d,
                    h.map(|x| -x),
                    number(p[5]),
                    number(p[6]),
                    0,
                    j + 1,
                    "I-",
                )?
            }
            if plus && minus {
                pairs += 1
            }
        }
    }
    d.import = json!({"original_indices":original,"anomalous_pairs":pairs});
    finish(d, b)
}

pub fn export(
    exp: &Experiment,
    obs: &[Obs],
    fmt: &str,
    a: &Args,
    r: &mut crate::report::Report,
) -> Result<()> {
    ensure!(exp.data.hklf == 4, "HKLF5 groups must be exported as HKLF5");
    let together = a.friedel == "merge";
    let mut out = String::new();
    match fmt {
        "ariadnexl" | "axl" => out = crate::xl::reflection_text(obs)?,
        "csv" => {
            let flagged = obs.iter().any(|v| !v.work());
            writeln!(
                out,
                "h,k,l,I,sigma,batch,row,d_A{}",
                if flagged { ",role" } else { "" }
            )?;
            for v in obs {
                let [h, k, l] = v.h;
                write!(
                    out,
                    "{h},{k},{l},{},{},{},{},{:.9}",
                    v.i,
                    v.sig,
                    v.batch,
                    v.row,
                    exp.cell.d(v.h)
                )?;
                if flagged {
                    write!(out, ",{}", v.role())?
                }
                out.push('\n')
            }
        }
        "mtz" => {
            let bytes = mtz::write(exp, obs, together, a.amplitudes, a.dataset_name.as_deref())?;
            r.count("mtz_bytes", bytes.len());
            r.binary = Some(bytes);
            return Ok(());
        }
        "sca" => {
            let sg = identify(&exp.ops).context("Scalepack requires a recognized space group")?;
            let table = mtz::paired(sg, obs, together)?;
            writeln!(out, "    1\n -987")?;
            for x in exp.cell.p {
                let v = format!("{x:10.3}");
                ensure!(v.len() == 10, "cell outside Scalepack format");
                out.push_str(&v)
            }
            writeln!(out, " {}", sg.short.to_ascii_lowercase())?;
            for ([h, k, l], pair) in table {
                let indices = format!("{h:4}{k:4}{l:4}");
                ensure!(indices.len() == 12, "Scalepack indices outside I4 range");
                out.push_str(&indices);
                for x in pair.iter().take(if pair[1].is_some() { 2 } else { 1 }) {
                    if let Some(v) = x {
                        for (n, y) in [v.i, v.sig].into_iter().enumerate() {
                            let mut t = format!("{y:8.1}");
                            if t.len() > 8 {
                                t = format!("{y:8.0}")
                            }
                            ensure!(
                                t.len() == 8 && (n == 0 || number(&t) > 0.),
                                "Scalepack cannot represent observation at row {}",
                                v.row
                            );
                            out.push_str(&t)
                        }
                    } else {
                        out.push_str("                ")
                    }
                }
                out.push('\n')
            }
        }
        "xds" => {
            let sg = identify(&exp.ops).context("XDS requires a recognized space group")?;
            let tf = |x| if x { "TRUE" } else { "FALSE" };
            ensure!(
                sg.reference,
                "XDS SPACE_GROUP_NUMBER requires the reference setting"
            );
            writeln!(
                out,
                "!FORMAT=XDS_ASCII    MERGE={}    FRIEDEL'S_LAW={}",
                tf(a.merge),
                tf(together && a.merge)
            )?;
            writeln!(out, "!SPACE_GROUP_NUMBER= {}", sg.n)?;
            writeln!(
                out,
                "!UNIT_CELL_CONSTANTS= {}",
                exp.cell
                    .p
                    .iter()
                    .map(|v| format!("{v:.7}"))
                    .collect::<Vec<_>>()
                    .join(" ")
            )?;
            if let Some(w) = exp.meta.wl {
                writeln!(out, "!X-RAY_WAVELENGTH= {w}")?
            }
            let has_batch = obs.iter().any(|v| v.batch != 0);
            writeln!(
                out,
                "!NUMBER_OF_ITEMS_IN_EACH_DATA_RECORD= {}",
                if has_batch { 6 } else { 5 }
            )?;
            writeln!(
                out,
                "!ITEM_H=1\n!ITEM_K=2\n!ITEM_L=3\n!ITEM_IOBS=4\n!ITEM_SIGMA(IOBS)=5"
            )?;
            if has_batch {
                writeln!(out, "!ITEM_ISET=6")?
            }
            writeln!(out, "!END_OF_HEADER")?;
            for v in obs {
                ensure!(
                    v.sig > 0. && v.sig.is_finite() && v.i.is_finite(),
                    "XDS requires a positive sigma at row {}",
                    v.row
                );
                let [h, k, l] = v.h;
                write!(out, " {h} {k} {l} {} {}", v.i, v.sig)?;
                if has_batch {
                    write!(out, " {}", v.batch)?
                }
                out.push('\n')
            }
            writeln!(out, "!END_OF_DATA")?
        }
        _ => bail!("unknown exchange format {fmt}"),
    }
    r.put("content", out);
    Ok(())
}
