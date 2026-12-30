//! Loss-aware interchange between CIF, SHELX instruction records and SPF.
//! Internal coordinates and occupancies are always crystallographic.
use crate::{
    cif::{self, Block, number, quote},
    files,
    lattice::*,
    model::{Model, tensor},
    options::Args,
    reflection::{check_pair, hkl_text},
    report::Report,
};
use anyhow::{Context, Result, bail, ensure};
use std::{
    collections::{BTreeMap, HashSet},
    fmt::Write,
};

pub fn input(path: &str, body: &str) -> Result<Vec<Block>> {
    let ext = files::extension(path);
    let first = body
        .trim_start_matches('\u{feff}')
        .lines()
        .map(str::trim)
        .find(|l| !l.is_empty() && !l.starts_with('#'))
        .unwrap_or("")
        .to_ascii_lowercase();
    if first.starts_with('{') {
        return Ok(vec![crate::xl::input(path, body)?]);
    }
    if first.starts_with("data_") || first.starts_with("global_") {
        return cif::parse(body);
    }
    if matches!(ext.as_str(), "ins" | "res" | "spf" | "shelx")
        || first.starts_with("titl ")
        || first.starts_with("cell ")
    {
        return Ok(vec![parse_records(path, body)?]);
    }
    if matches!(ext.as_str(), "pdb" | "ent") || first.starts_with("cryst1 ") {
        return Ok(vec![pdb_input(path, body)?]);
    }
    cif::parse(body)
}
pub fn name(s: &str) -> String {
    let mut n = s
        .chars()
        .map(|x| {
            if x.is_ascii_alphanumeric() || "_-.".contains(x) {
                x
            } else {
                '_'
            }
        })
        .collect::<String>();
    if n.trim_matches('_').is_empty() {
        n = "crystal".into()
    }
    n
}
pub(crate) fn records(body: &str) -> Vec<(usize, String)> {
    let mut v = Vec::new();
    let mut line = String::new();
    let mut start = 0;
    for (n, l) in body.trim_start_matches('\u{feff}').lines().enumerate() {
        let raw = l.split('!').next().unwrap().trim();
        if raw.is_empty() || raw.starts_with('#') {
            continue;
        }
        if line.is_empty() {
            start = n + 1
        } else {
            line.push(' ')
        }
        let mut f = raw.split_whitespace();
        let key = f.next().unwrap_or("").to_ascii_uppercase();
        if matches!(key.as_str(), "REM" | "TITL") && line.is_empty() {
            v.push((start, raw.to_owned()));
            continue;
        }
        if let Some((s, _)) = raw.split_once('=') {
            line.push_str(s.trim_end());
            continue;
        }
        line.push_str(raw);
        v.push((start, std::mem::take(&mut line)));
        if matches!(key.as_str(), "END" | "HKLF") {
            break;
        }
    }
    if !line.is_empty() {
        v.push((start, line))
    }
    v
}
fn numeric(s: &str) -> Result<f64> {
    let n = number(s);
    ensure!(n.is_finite(), "expected a number, found {s}");
    Ok(n)
}
fn free(v: f64, fvar: &[f64]) -> Result<f64> {
    let idx = (v.abs() / 10.).floor() as usize;
    if idx == 0 {
        return Ok(v);
    }
    let rest = v.abs() - 10. * idx as f64;
    if idx == 1 {
        return Ok(rest.copysign(v));
    }
    let x = *fvar
        .get(idx - 1)
        .with_context(|| format!("undefined FVAR {idx}"))?;
    Ok(if v > 0. { x * rest } else { (1. - x) * rest })
}
const LATT: &str = " PIRFABC";
pub fn lattice_generators(latt: i32) -> Result<Vec<Op>> {
    let mut v = vec![Op::identity()];
    if latt > 0 {
        v.push(Op {
            rot: -IM::identity(),
            t: [0; 3],
        })
    }
    let translations: &[H] = match latt.unsigned_abs() {
        1 => &[],
        2 => &[[12, 12, 12]],
        3 => &[[16, 8, 8]],
        4 => &[[0, 12, 12], [12, 0, 12]],
        5 => &[[0, 12, 12]],
        6 => &[[12, 0, 12]],
        7 => &[[12, 12, 0]],
        _ => bail!("invalid LATT {latt}"),
    };
    for &t in translations {
        v.push(Op {
            rot: IM::identity(),
            t,
        })
    }
    Ok(v)
}
pub fn latt(ops: &[Op]) -> i32 {
    let pure: HashSet<_> = ops
        .iter()
        .filter(|op| op.rot == IM::identity())
        .map(|o| o.t)
        .collect();
    let mut code = 1;
    for a in 2..=7 {
        let generators = lattice_generators(-a).unwrap();
        if let Ok(set) = closure(&generators)
            && set.len() == pure.len()
            && set.iter().all(|op| pure.contains(&op.t))
        {
            code = a;
            break;
        }
    }
    if ops
        .iter()
        .any(|o| o.rot == -IM::identity() && o.t == [0; 3])
    {
        code
    } else {
        -code
    }
}
pub fn centering(ops: &[Op]) -> char {
    LATT.as_bytes()[latt(ops).unsigned_abs() as usize] as char
}
pub(crate) fn add_ops(b: &mut Block, ops: &[Op]) {
    if let Some(s) = identify(ops) {
        b.set("space_group_name_h-m_alt", &s.hm);
        b.set("space_group_it_number", s.n);
        b.set("space_group_name_hall", &s.hall)
    }
    for (i, o) in ops.iter().enumerate() {
        b.push("space_group_symop_id", i + 1, 3);
        b.push("space_group_symop_operation_xyz", o.xyz(), 3)
    }
}
pub(crate) fn add_site(
    b: &mut Block,
    label: &str,
    el: &str,
    p: V,
    occ: f64,
    u: Option<f64>,
    aniso: Option<[f64; 6]>,
    part: &str,
    resi: &str,
) {
    b.push("atom_site_label", label, 1);
    b.push("atom_site_type_symbol", el, 1);
    for (x, k) in p.iter().zip(["x", "y", "z"]) {
        b.push(&format!("atom_site_fract_{k}"), x, 1)
    }
    b.push("atom_site_occupancy", occ, 1);
    b.push(
        "atom_site_u_iso_or_equiv",
        u.map_or("?".into(), |x| x.to_string()),
        1,
    );
    b.push(
        "atom_site_adp_type",
        if aniso.is_some() {
            "Uani"
        } else if u.is_some() {
            "Uiso"
        } else {
            "?"
        },
        1,
    );
    b.push(
        "atom_site_disorder_group",
        if part.is_empty() || part == "0" {
            "."
        } else {
            part
        },
        1,
    );
    b.push(
        "atom_site_disorder_assembly",
        if resi.is_empty() || part.is_empty() || part == "0" {
            "."
        } else {
            resi
        },
        1,
    );
    if let Some(t) = aniso {
        add_aniso(b, label, t)
    }
}
pub(crate) fn add_aniso(b: &mut Block, label: &str, t: [f64; 6]) {
    b.push("atom_site_aniso_label", label, 2);
    for (k, v) in ["11", "22", "33", "12", "13", "23"].iter().zip(t) {
        b.push(&format!("atom_site_aniso_u_{k}"), v, 2)
    }
}
fn ueq(c: &Cell, u: [f64; 6]) -> f64 {
    let t = c.a * M::from_diagonal(&c.recip);
    (t * tensor(u) * t.transpose()).trace() / 3.
}
fn parse_records(path: &str, body: &str) -> Result<Block> {
    let mut b = Block {
        name: name(&files::base_name(path)),
        ..Block::default()
    };
    let lines = records(body);
    let spf = files::extension(path) == "spf"
        || lines
            .iter()
            .any(|(_, l)| l.to_ascii_uppercase().starts_with("ATOM "));
    let mut fvar = Vec::new();
    let mut sfac = Vec::new();
    let mut types = Vec::new();
    let mut unit = Vec::new();
    let mut generators = Vec::new();
    let mut lat = 1;
    let mut group = None;
    let mut explicit_lat = false;
    let mut displacements = BTreeMap::new();
    for (n, l) in &lines {
        let mut f = l.split_whitespace();
        let key = f.next().unwrap().to_ascii_uppercase();
        let a = f.collect::<Vec<_>>();
        let nums = || a.iter().map(|v| numeric(v)).collect::<Result<Vec<_>>>();
        match key.as_str() {
            "CELL" => {
                let v = nums()?;
                ensure!(v.len() >= 6, "line {n}: incomplete CELL");
                let offset = usize::from(v.len() > 6);
                if offset != 0 && v[0] > 0. {
                    b.set("diffrn_radiation_wavelength", v[0])
                }
                for (tag, x) in CELL_TAGS.iter().zip(&v[offset..]) {
                    b.set(tag, x)
                }
            }
            "ZERR" if !a.is_empty() => {
                b.set("cell_formula_units_z", numeric(a[0])?);
                for (k, v) in CELL_TAGS.into_iter().zip(a.iter().skip(1)) {
                    let sd = numeric(v)?;
                    if sd > 0. && b.num(k).is_finite() {
                        b.set(k, crate::basis::with_uncertainty(b.num(k), sd))
                    }
                }
            }
            "TEMP" if !a.is_empty() => b.set("diffrn_ambient_temperature", numeric(a[0])? + 273.15),
            "SIZE" if a.len() >= 3 => {
                for (tag, x) in ["max", "mid", "min"].iter().zip(&a) {
                    b.set(&format!("exptl_crystal_size_{tag}"), x)
                }
            }
            "WGHT" => b.set(
                "refine_ls_weighting_details",
                format!("WGHT {}", a.join(" ")),
            ),
            "SPGR" => group = Some(a.join(" ")),
            "SYMM" => generators.push(Op::parse(&a.join("")).with_context(|| format!("line {n}"))?),
            "LATT" if !a.is_empty() => {
                explicit_lat = true;
                lat = if let Ok(v) = a[0].parse::<i32>() {
                    v
                } else {
                    let text = a.join("").to_ascii_uppercase();
                    let code = LATT
                        .find(text.chars().last().unwrap())
                        .context("invalid lattice code")? as i32;
                    if text.starts_with('A') && text.len() > 1 {
                        -code
                    } else {
                        code
                    }
                };
            }
            "SFAC" => {
                let end = if a.get(1).is_some_and(|x| number(x).is_finite()) {
                    1
                } else {
                    a.len()
                };
                for v in &a[..end] {
                    let v = v.trim_start_matches('$');
                    let el = element(v, false)
                        .with_context(|| format!("line {n}: unknown SFAC element {v}"))?;
                    types.push(if v.eq_ignore_ascii_case(&el) {
                        el.clone()
                    } else {
                        v.to_owned()
                    });
                    sfac.push(el);
                }
            }
            "UNIT" => unit = nums()?,
            "FVAR" => fvar.extend(nums()?),
            "U" | "UIJ" if spf && a.len() >= 2 => {
                let start = if number(a[1]).is_finite() { 1 } else { 2 };
                let vals = a[start..]
                    .iter()
                    .map(|v| numeric(v))
                    .collect::<Result<Vec<_>>>()?;
                displacements.insert(a[0].to_lowercase(), (key, vals));
            }
            _ => {}
        }
    }
    let c = Cell::new(CELL_TAGS.map(|k| b.num(k)))?;
    let ops = if let Some(ref s) = group
        && generators.is_empty()
        && !explicit_lat
    {
        find_group(s)
            .with_context(|| format!("unknown space group {s}"))?
            .ops
            .clone()
    } else {
        generators.extend(lattice_generators(lat)?);
        closure(&generators)?
    };
    add_ops(&mut b, &ops);
    if !spf {
        b.set(
            "shelx_res_file",
            body.replace("\r\n", "\n").replace('\r', "\n"),
        )
    }
    let z = b.num("cell_formula_units_z");
    if z > 0. && !unit.is_empty() && sfac.len() == unit.len() {
        let mut amounts = BTreeMap::new();
        for (k, v) in sfac.iter().zip(unit) {
            *amounts.entry(k).or_insert(0.) += v / z
        }
        b.set(
            "chemical_formula_sum",
            amounts
                .into_iter()
                .filter(|(_, x)| *x > 0.)
                .map(|(el, x)| format!("{el}{x}"))
                .collect::<Vec<_>>()
                .join(" "),
        )
    }
    let mut part = String::new();
    let mut resi = String::new();
    let mut part_sof = None;
    let mut pivot = None;
    let mut frag = false;
    for (n, l) in &lines {
        let fields = l.split_whitespace().collect::<Vec<_>>();
        let key = fields[0].to_ascii_uppercase();
        let a = &fields[1..];
        match key.as_str() {
            "RESI" | "RESD" => {
                resi = a
                    .iter()
                    .find(|v| v.parse::<i32>().is_ok() && **v != "0")
                    .copied()
                    .unwrap_or("")
                    .to_owned();
                continue;
            }
            "PART" => {
                part = a.first().copied().unwrap_or("0").to_string();
                part_sof = a
                    .get(1)
                    .map(|s| numeric(s))
                    .transpose()?
                    .filter(|v| *v != 0.);
                continue;
            }
            "FRAG" => {
                frag = true;
                continue;
            }
            "FEND" => {
                frag = false;
                continue;
            }
            "REM" | "TITL" | "UNIT" | "LATT" | "SYMM" | "SFAC" | "ZERR" | "CELL" | "FVAR"
            | "HKLF" | "END" | "TWIN" | "WGHT" | "BASF" | "SHEL" | "TEMP" | "SIZE" | "OMIT"
            | "MERG" | "AFIX" | "HFIX" | "EQIV" | "SUMP" | "MPLA" | "L.S." | "CGLS" | "BOND"
            | "CONF" | "ACTA" | "PLAN" | "SWAT" | "EXTI" | "DISP" | "ABIN" | "ANIS" | "FMAP"
            | "BIND" | "FREE" | "XNPD" | "ISOR" | "SIMU" | "RIGU" | "DELU" | "FLAT" | "SAME"
            | "CHIV" | "DFIX" | "DANG" | "SADI" | "EXYZ" | "EADP" | "RTAB" | "HTAB" | "DEFS"
            | "LIST" | "CONN" | "GRID" | "SPEC" | "MORE" | "TIME" | "BLOC" | "MOVE" | "MERO"
            | "NCSY" | "DAMP" | "BUMP" | "STIR" | "LAUE" | "WIGL" | "LINK" | "PRIG" | "XNPD_"
            | "BARR" | "TWST" => continue,
            _ => {}
        }
        if frag {
            continue;
        }
        if spf {
            if key != "ATOM" {
                continue;
            }
            ensure!(a.len() >= 4, "line {n}: incomplete ATOM");
            let raw = a[0];
            let off = if number(a[1]).is_finite() { 1 } else { 2 };
            ensure!(a.len() >= off + 3, "line {n}: missing coordinates");
            let el = if off == 2 {
                element(a[1], false)
            } else {
                element(raw, true)
            }
            .with_context(|| format!("line {n}: unknown element"))?;
            let p = V::new(numeric(a[off])?, numeric(a[off + 1])?, numeric(a[off + 2])?);
            let occ = a
                .get(off + 3)
                .map(|v| numeric(v))
                .transpose()?
                .unwrap_or(1.);
            let mut u = None;
            let mut t = None;
            if let Some((k, v)) = displacements.get(&raw.to_lowercase()) {
                if k == "UIJ" && v.len() >= 6 {
                    t = Some([v[0], v[1], v[2], v[5], v[4], v[3]]);
                    u = t.map(|a| ueq(&c, a))
                } else {
                    u = v.first().copied()
                }
            }
            add_site(&mut b, raw, &el, p, occ, u, t, &part, &resi);
            continue;
        }
        if a.len() < 4
            || !fields[0].starts_with(|c: char| c.is_ascii_alphabetic())
            || key.starts_with('Q')
            || key.contains('_')
        {
            continue;
        }
        let Ok(idx) = a[0].parse::<usize>() else {
            continue;
        };
        if a[1..4].iter().any(|s| !number(s).is_finite()) {
            continue;
        }
        ensure!(
            idx > 0 && idx <= sfac.len(),
            "line {n}: SFAC index {idx} out of range"
        );
        let el = &sfac[idx - 1];
        let val = |i: usize| -> Result<f64> {
            free(numeric(a[i])?, &fvar).with_context(|| format!("line {n}"))
        };
        let p = V::new(val(1)?, val(2)?, val(3)?);
        let order = ops.iter().filter(|o| c.near(o.apply(p) - p, 0.002)).count();
        let occ = if let Some(v) = part_sof {
            free(v, &fvar)?
        } else if a.len() >= 5 {
            val(4)?
        } else {
            1.
        } * order as f64;
        let mut t = None;
        let u = if a.len() >= 11 {
            let adp = [val(5)?, val(6)?, val(7)?, val(10)?, val(9)?, val(8)?];
            t = Some(adp);
            Some(ueq(&c, adp))
        } else if a.len() >= 6 {
            let raw = val(5)?;
            if raw < -0.5 {
                pivot.map(|u: f64| -raw * u)
            } else {
                Some(raw)
            }
        } else {
            None
        };
        if el != "H" && el != "D" {
            pivot = u
        }
        let label = if resi.is_empty() {
            fields[0].into()
        } else {
            format!("{}_{}", fields[0], resi)
        };
        add_site(&mut b, &label, &types[idx - 1], p, occ, u, t, &part, &resi);
    }
    Ok(b)
}

fn pdb_input(path: &str, s: &str) -> Result<Block> {
    let mut b = Block {
        name: name(&files::base_name(path)),
        ..Block::default()
    };
    let line = s
        .lines()
        .find(|l| l.starts_with("CRYST1"))
        .context("PDB requires CRYST1")?;
    ensure!(line.is_ascii() && line.len() >= 55, "invalid CRYST1");
    let p = [(6, 15), (15, 24), (24, 33), (33, 40), (40, 47), (47, 54)];
    for (k, (i, j)) in CELL_TAGS.into_iter().zip(p) {
        b.set(k, numeric(&line[i..j])?)
    }
    let c = Cell::new(CELL_TAGS.map(|k| b.num(k)))?;
    let symbol = line[55..line.len().min(66)].trim();
    b.set(
        "space_group_name_h-m_alt",
        if symbol.is_empty() { "P 1" } else { symbol },
    );
    if let Some(x) = line.get(66..70)
        && number(x) > 0.
    {
        b.set("cell_formula_units_z", x.trim())
    }
    let mut serials = BTreeMap::new();
    let mut labels = HashSet::new();
    for l in s.lines() {
        if l.starts_with("ENDMDL") {
            break;
        }
        if !l.starts_with("HETATM") && !l.starts_with("ATOM  ") && !l.starts_with("ANISOU") {
            continue;
        }
        ensure!(l.is_ascii() && l.len() >= 54, "invalid PDB atom record");
        let serial = &l[6..11];
        if l.starts_with("ANISOU") {
            let label: &String = serials
                .get(serial)
                .context("ANISOU without matching atom")?;
            ensure!(l.len() >= 70, "short ANISOU record");
            let mut v = [0.; 6];
            for (i, x) in v.iter_mut().enumerate() {
                *x = numeric(&l[28 + i * 7..35 + i * 7])? / 10000.
            }
            let t = (c.a * M::from_diagonal(&c.recip)).try_inverse().unwrap();
            let u = t * tensor(v) * t.transpose();
            add_aniso(
                &mut b,
                label,
                [
                    u[(0, 0)],
                    u[(1, 1)],
                    u[(2, 2)],
                    u[(0, 1)],
                    u[(0, 2)],
                    u[(1, 2)],
                ],
            );
            continue;
        }
        let mut label = l[12..16].trim().to_string();
        let alt = l[16..17].trim();
        let element_field = l.get(76..78).unwrap_or("").trim();
        let el = element(element_field, false)
            .or_else(|| element(&l[12..14], true))
            .context("PDB element missing")?;
        let residue = l[21..27].trim().replace(' ', "");
        label.push_str(alt);
        if !labels.insert(label.clone()) {
            label = format!("{}_{}", label, serial.trim());
            ensure!(labels.insert(label.clone()), "duplicate PDB identifier")
        }
        serials.insert(serial, label.clone());
        let p = c.inv
            * V::new(
                numeric(&l[30..38])?,
                numeric(&l[38..46])?,
                numeric(&l[46..54])?,
            );
        let occ = l
            .get(54..60)
            .and_then(|s| s.trim().parse().ok())
            .unwrap_or(1.);
        let u = l
            .get(60..66)
            .and_then(|s| s.trim().parse::<f64>().ok())
            .map(|x| x / (8. * std::f64::consts::PI.powi(2)));
        add_site(&mut b, &label, &el, p, occ, u, None, alt, &residue)
    }
    Ok(b)
}
pub fn block_text(b: &Block) -> Result<String> {
    let mut out = format!("data_{}\n", name(&b.name));
    let mut loops = BTreeMap::<usize, Vec<&String>>::new();
    for (tag, col) in &b.columns {
        if let Some(&i) = b.loops.get(tag) {
            loops.entry(i).or_default().push(tag)
        } else if let Some(s) = col.first() {
            ensure!(
                !s.contains("\n;"),
                "CIF field _{tag} contains a text delimiter"
            );
            let value = quote(s);
            let sep = if tag.len() + value.len() + 2 > 80 && !value.starts_with('\n') {
                "\n"
            } else {
                " "
            };
            writeln!(out, "_{tag}{sep}{value}")?;
        }
    }
    for (_, mut tags) in loops {
        tags.sort_by_key(|t| {
            (
                b.lines.get(*t).copied().unwrap_or(usize::MAX),
                !t.ends_with("label"),
                !t.ends_with("symbol"),
            )
        });
        let count = b.col(tags[0]).len();
        ensure!(
            tags.iter().all(|k| b.col(k).len() == count),
            "inconsistent CIF loop"
        );
        if count == 0 {
            continue;
        }
        out.push_str("\nloop_\n");
        for &t in &tags {
            writeln!(out, "_{t}")?
        }
        for i in 0..count {
            let mut row = Vec::new();
            for t in &tags {
                let s = &b.col(t)[i];
                ensure!(!s.contains("\n;"), "embedded text delimiter in loop");
                row.push(quote(s))
            }
            let mut width = 0;
            for token in row {
                if width > 0 {
                    if width + 1 + token.len() > 80 {
                        out.push('\n');
                        width = 0
                    } else {
                        out.push(' ');
                        width += 1
                    }
                }
                out.push_str(&token);
                if token.ends_with('\n') {
                    width = 0
                } else {
                    width += token.len()
                }
            }
            if width > 0 {
                out.push('\n')
            }
        }
    }
    Ok(out)
}
/// A model CIF for refinement, independent of archived calculated tables.
pub fn model_block(b: &Block, m: &Model) -> Block {
    let mut x = Block {
        name: b.name.clone(),
        ..Block::default()
    };
    for k in CELL_TAGS.into_iter().chain([
        "cell_formula_units_Z",
        "chemical_formula_sum",
        "diffrn_radiation_wavelength",
        "diffrn_ambient_temperature",
        "cell_measurement_temperature",
        "chemical_formula_weight",
    ]) {
        if !b.get(k).is_empty() {
            x.set(k, b.get(k))
        }
    }
    add_ops(&mut x, &m.ops);
    for a in &m.atoms {
        let kind = b.row("atom_site_type_symbol", a.row);
        let symbol =
            if element(kind, false).as_ref() == Some(&a.el) && !kind.eq_ignore_ascii_case(&a.el) {
                kind
            } else {
                &a.el
            };
        add_site(
            &mut x,
            &a.label,
            symbol,
            a.p,
            a.occ,
            a.u,
            a.aniso,
            &a.group,
            &a.assembly,
        )
    }
    x
}
pub fn shelx_symmetry(ops: &[Op]) -> Result<String> {
    let code = latt(ops);
    let mut s = format!("LATT {code}\n");
    let sub = closure(&lattice_generators(code)?)?;
    let mut seen = HashSet::new();
    for op in std::iter::once(&Op::identity()).chain(ops) {
        if seen.contains(op) {
            continue;
        }
        if *op != Op::identity() {
            writeln!(s, "SYMM {}", op.xyz().to_ascii_uppercase())?
        }
        seen.extend(sub.iter().map(|g| g.mul(op)));
    }
    ensure!(
        seen.len() == ops.len(),
        "cannot encode symmetry as LATT/SYMM"
    );
    Ok(s)
}
pub fn shelx(b: &Block, m: &Model, hklf: u8) -> Result<String> {
    let w = b.num("diffrn_radiation_wavelength");
    let z = b.num("cell_formula_units_z");
    let mut s = format!(
        "TITL {} | Ariadne Do\nCELL {:.6}",
        name(&b.name),
        if w > 0. { w } else { 0.71073 }
    );
    for x in m.c.p {
        write!(s, " {x:.7}")?
    }
    write!(s, "\nZERR {}", if z > 0. { z } else { 1. })?;
    for k in CELL_TAGS {
        let esd = cif::su(b.get(k));
        write!(s, " {:.6}", if esd.is_finite() { esd } else { 0. })?
    }
    s.push('\n');
    s.push_str(&shelx_symmetry(&m.ops)?);
    let mut symbols = m.counts.keys().collect::<Vec<_>>();
    symbols.sort_by_key(|k| match k.as_str() {
        "C" => 0,
        "H" => 1,
        _ => 2,
    });
    s.push_str("SFAC");
    for el in &symbols {
        write!(s, " {el}")?
    }
    s.push_str("\nUNIT");
    for &el in &symbols {
        let n = m.counts[el];
        write!(
            s,
            " {}",
            if (n - n.round()).abs() < 0.0001 {
                n.round().to_string()
            } else {
                format!("{n:.5}")
            }
        )?
    }
    s.push_str("\nL.S. 4\nLIST 4\nBOND $H\nACTA\nFMAP 2\nPLAN 20\nFVAR 1.0\n");
    let mut part = 0i32;
    let mut labels = HashSet::new();
    let mut renames = Vec::new();
    let mut names = BTreeMap::new();
    for a in &m.atoms {
        ensure!(
            a.occ >= 0. && a.occ <= 1.005,
            "invalid occupancy for {}",
            a.label
        );
        let group = if a.group.is_empty() {
            0
        } else if let Ok(v) = a.group.parse::<i32>() {
            v
        } else {
            let i = names.len() as i32 + 1;
            *names.entry(&a.group).or_insert(i)
        };
        if group != part {
            writeln!(s, "PART {group}")?;
            part = group
        }
        let mut label = a.label.clone();
        if !label.is_ascii()
            || label.len() > 4
            || label.contains(|c: char| !c.is_ascii_alphanumeric())
            || labels.contains(&label.to_ascii_uppercase())
            || matches!(
                label.to_ascii_uppercase().as_str(),
                "TITL"
                    | "CELL"
                    | "LATT"
                    | "SYMM"
                    | "FVAR"
                    | "PART"
                    | "REM"
                    | "UNIT"
                    | "BOND"
                    | "TEMP"
                    | "SIZE"
                    | "PLAN"
                    | "END"
            )
        {
            let i = (1..1000)
                .find(|i| {
                    let n = format!("{}{i}", a.el);
                    n.len() <= 4
                        && !labels.contains(&n.to_ascii_uppercase())
                        && !m.ids.contains_key(&n.to_ascii_lowercase())
                })
                .context("no free four-character SHELX label")?;
            label = format!("{}{i}", a.el);
            renames.push(format!("REM LABEL {} {}\n", label, name(&a.label)))
        }
        labels.insert(label.to_ascii_uppercase());
        let index = symbols.iter().position(|&el| el == &a.el).unwrap() + 1;
        let sof = 10. + a.occ * a.mult as f64 / m.ops.len() as f64;
        write!(
            s,
            "{label:<4} {index:2} {:11.7} {:11.7} {:11.7} {sof:.7}",
            a.p.x, a.p.y, a.p.z
        )?;
        if let Some([x, y, z, d, e, f]) = a.aniso {
            writeln!(s, " =\n   {x:.7} {y:.7} {z:.7} {f:.7} {e:.7} {d:.7}")?
        } else {
            writeln!(s, " {:.7}", a.u.unwrap_or(0.05))?
        }
    }
    if part != 0 {
        s.push_str("PART 0\n")
    }
    for rename in renames {
        s.push_str(&rename)
    }
    writeln!(s, "HKLF {hklf}\nEND")?;
    Ok(s)
}
fn spf(b: &Block, m: &Model) -> Result<String> {
    let mut s = format!(
        "TITL {}\nCELL {:.6}",
        name(&b.name),
        if b.num("diffrn_radiation_wavelength") > 0. {
            b.num("diffrn_radiation_wavelength")
        } else {
            0.71073
        }
    );
    for x in m.c.p {
        write!(s, " {x:.6}")?
    }
    s.push('\n');
    if let Some(sg) = identify(&m.ops) {
        writeln!(s, "SPGR {}", sg.hm)?
    } else {
        s.push_str(&shelx_symmetry(&m.ops)?)
    }
    if b.num("cell_formula_units_z") > 0. {
        writeln!(s, "ZERR {} 0 0 0 0 0 0", b.num("cell_formula_units_z"))?
    }
    for a in &m.atoms {
        let p = a.p;
        writeln!(
            s,
            "ATOM {} {} {:.8} {:.8} {:.8} {:.7}",
            a.label, a.el, p.x, p.y, p.z, a.occ
        )?;
        if let Some([x, y, z, d, e, f]) = a.aniso {
            writeln!(
                s,
                "UIJ {} {} =\n   {x:.7} {y:.7} {z:.7} {f:.7} {e:.7} {d:.7}",
                a.label, a.el
            )?
        } else if let Some(u) = a.u {
            writeln!(s, "U {} {} {u:.7}", a.label, a.el)?
        }
    }
    s.push_str("END\n");
    Ok(s)
}
fn pdb(b: &Block, m: &Model) -> Result<String> {
    let [a, bx, c, al, be, ga] = m.c.p;
    let sg = identify(&m.ops).context("PDB requires an identified space group")?;
    ensure!(
        sg.base.len() <= 11 && m.atoms.len() <= 99999 && a.max(bx).max(c) < 100000.,
        "PDB field width exceeded"
    );
    let z = b.num("cell_formula_units_z");
    let z = if z > 0. {
        format!("{z:4.0}")
    } else {
        "    ".into()
    };
    let mut s = format!(
        "CRYST1{a:9.3}{bx:9.3}{c:9.3}{al:7.2}{be:7.2}{ga:7.2} {:<11}{z}\n",
        sg.base
    );
    for (n, atom) in m.atoms.iter().enumerate() {
        let p = m.c.a * atom.p;
        ensure!(
            p.min() > -1000. && p.max() < 10000. && atom.label.len() <= 4 && atom.label.is_ascii(),
            "PDB field width exceeded for {}",
            atom.label
        );
        let prefix = format!("{:5} {:<4} UNL A   1", n + 1, atom.label);
        let b = atom.u.unwrap_or(0.) * 8. * std::f64::consts::PI.powi(2);
        writeln!(
            s,
            "HETATM{prefix}    {:8.3}{:8.3}{:8.3}{:6.2}{b:6.2}          {:>2}",
            p.x, p.y, p.z, atom.occ, atom.el
        )?;
        if atom.aniso.is_some() {
            let u = m.images[m.origin[n]].u;
            write!(s, "ANISOU{prefix}  ")?;
            for (i, j) in [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)] {
                write!(s, "{:7.0}", u[(i, j)] * 10000.)?
            }
            writeln!(s, "      {:>2}", atom.el)?
        }
    }
    s.push_str("END\n");
    Ok(s)
}
fn xyz(b: &Block, m: &Model, packing: bool) -> Result<String> {
    let p = if packing {
        m.images
            .iter()
            .map(|im| (&m.atoms[im.site], im.p))
            .collect::<Vec<_>>()
    } else {
        m.atoms.iter().map(|x| (x, x.p)).collect()
    };
    let lattice =
        m.c.a
            .iter()
            .map(|v| format!("{v:.8}"))
            .collect::<Vec<_>>()
            .join(" ");
    let mut s = format!(
        "{}\nLattice=\"{lattice}\" Properties=species:S:1:pos:R:3:occupancy:R:1 source={} pbc=\"{}\"\n",
        p.len(),
        name(&b.name),
        if packing { "T T T" } else { "F F F" }
    );
    for (a, x) in p {
        let v = m.c.a * x;
        writeln!(s, "{} {:.8} {:.8} {:.8} {:.6}", a.el, v.x, v.y, v.z, a.occ)?
    }
    Ok(s)
}
pub fn export(b: &Block, m: &Model, a: &Args, r: &mut Report) -> Result<()> {
    let fmt = a
        .format
        .as_ref()
        .map(|s| s.to_lowercase())
        .unwrap_or_else(|| match a.output_format().as_str() {
            "json" => "cif".into(),
            v => v.into(),
        });
    let text = match fmt.as_str() {
        "ariadnexl" | "axl" => crate::xl::export(b, m, r)?,
        "cif" => block_text(b)?,
        "ins" | "res" => shelx(b, m, a.hklf.unwrap_or(4))?,
        "pdb" => pdb(b, m)?,
        "xyz" => xyz(b, m, a.packing)?,
        "spf" => spf(b, m)?,
        "hkl" => {
            let (d, f) =
                crate::engine::read_data(a, b)?.context("provide observations for HKL export")?;
            if let Some(f) = f {
                check_pair(&m.c, &f)?
            }
            let (s, scale) = hkl_text(&d.rows, d.hklf == 5 || d.rows.iter().any(|o| o.batch != 0))?;
            r.metric("hkl_output_scale", scale);
            s
        }
        _ => bail!("unknown conversion format {fmt}"),
    };
    r.info("export_format", fmt);
    r.put("content", text);
    Ok(())
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn roundtrip() {
        let salt = include_str!("../examples/NaCl.cif");
        let b = cif::parse(salt).unwrap().remove(0);
        let m = Model::make(&b, &mut Report::default()).unwrap();
        for (fmt, data) in [
            ("ins", shelx(&b, &m, 4).unwrap()),
            ("spf", spf(&b, &m).unwrap()),
            ("pdb", pdb(&b, &m).unwrap()),
        ] {
            let other = input(&format!("a.{fmt}"), &data).unwrap().remove(0);
            let mut r = Report::default();
            let x = Model::make(&other, &mut r).unwrap();
            assert_eq!(x.ops.len(), 192, "{fmt}");
            assert!((x.counts["Na"] - 4.).abs() < 1e-4, "{fmt}: {:?}", x.counts)
        }
    }
    #[test]
    fn disorder() {
        let t = "TITL test\nCELL .71073 10 10 10 90 90 90\nLATT -1\nSFAC C H\nFVAR 1 0.35\nPART 1\nC1 1 .1 .2 .3 21 .02 .03 =\n .04 .006 .005 .004\nH1 2 .2 .3 .4 21 -1.5\nPART 2\nC2 1 .1 .2 .3 -21 .03\nHKLF 4\nEND";
        let b = parse_records("x.res", t).unwrap();
        let m = Model::make(&b, &mut Report::default()).unwrap();
        assert_eq!(m.atoms[0].aniso.unwrap()[5], 0.006);
        assert!((m.atoms[1].u.unwrap() - 0.045).abs() < 1e-9);
        assert!((m.atoms[2].occ - 0.65).abs() < 1e-6);
        assert!(m.atoms[0].exclusive(&m.atoms[2]))
    }
}
