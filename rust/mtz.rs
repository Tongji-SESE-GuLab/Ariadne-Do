//! CCP4 MTZ V1.1 reflection records, labels, data sets and symmetry.
//! M/ISYM recovers the original index before any intensity merging.
use crate::{
    cif::{Block, number},
    exchange::*,
    lattice::*,
    options::Args,
    reflection::Obs,
    xprep::Experiment,
};
use anyhow::{Context, Result, bail, ensure};
use serde_json::json;
use std::collections::BTreeMap;

#[derive(Debug)]
struct Column {
    label: String,
    kind: char,
    dataset: i32,
}
#[derive(Default)]
struct Header {
    columns: Vec<Column>,
    ncol: usize,
    nref: usize,
    nbatches: usize,
    sym: Vec<Op>,
    sg: String,
    missing: Option<f64>,
    cells: BTreeMap<i32, Vec<f64>>,
    datasets: BTreeMap<i32, String>,
    wavelengths: BTreeMap<i32, f64>,
}
impl Header {
    fn parse(raw: &[u8]) -> Result<Self> {
        let mut h = Self::default();
        let mut end = false;
        for record in raw.chunks_exact(80).take(100000) {
            let s = String::from_utf8_lossy(record);
            let s = s.trim_end_matches([' ', '\0']);
            let fields = s.split_ascii_whitespace().collect::<Vec<_>>();
            if fields.is_empty() {
                continue;
            }
            let v = |n: usize| {
                fields
                    .get(n)
                    .copied()
                    .with_context(|| format!("incomplete MTZ {} header", fields[0]))
            };
            match fields[0] {
                "END" => {
                    end = true;
                    break;
                }
                "NCOL" => {
                    h.ncol = v(1)?.parse()?;
                    h.nref = v(2)?.parse()?;
                    h.nbatches = v(3)?.parse()?
                }
                "SYMINF" => h.sg = s.split('\'').nth(1).unwrap_or(v(4)?).trim().to_string(),
                "SYMM" => {
                    ensure!(h.sym.len() < 384, "too many MTZ symmetry operations");
                    h.sym.push(Op::parse(s[4..].trim())?)
                }
                "COLUMN" | "COL" => h.columns.push(Column {
                    label: v(1)?.to_string(),
                    kind: v(2)?.chars().next().unwrap(),
                    dataset: fields.get(5).and_then(|s| s.parse().ok()).unwrap_or(0),
                }),
                "CELL" | "DCELL" => {
                    let id = if fields[0] == "CELL" {
                        -1
                    } else {
                        v(1)?.parse()?
                    };
                    let p = fields
                        .iter()
                        .skip(if id < 0 { 1 } else { 2 })
                        .take(6)
                        .map(|x| number(x))
                        .collect::<Vec<_>>();
                    if p.len() == 6 && p.iter().all(|v| *v > 0.) {
                        h.cells.insert(id, p);
                    }
                }
                "DATASET" => {
                    if fields.len() >= 3 {
                        h.datasets.insert(v(1)?.parse()?, fields[2..].join(" "));
                    }
                }
                "DWAVEL" => {
                    let w = number(v(2)?);
                    if w > 0. {
                        h.wavelengths.insert(v(1)?.parse()?, w);
                    }
                }
                "VALM" => h.missing = v(1)?.parse::<f32>().ok().map(f64::from),
                _ => {}
            }
        }
        ensure!(
            end && h.columns.len() == h.ncol && (4..=16384).contains(&h.ncol) && h.nref > 0,
            "invalid MTZ header, column or reflection count"
        );
        ensure!(
            h.columns[..3].iter().all(|c| c.kind == 'H'),
            "MTZ must begin with H K L"
        );
        Ok(h)
    }
    fn select(&self, a: &Args) -> Result<Vec<usize>> {
        let requested = if let Some(s) = &a.dataset {
            let mut ids = self
                .datasets
                .iter()
                .filter(|(_, v)| v.eq_ignore_ascii_case(s))
                .map(|(&k, _)| k);
            let id = s
                .parse::<i32>()
                .ok()
                .or_else(|| ids.next())
                .context("unknown MTZ dataset")?;
            ensure!(ids.next().is_none(), "ambiguous MTZ dataset, give a number");
            Some(id)
        } else {
            None
        };
        let cols = &self.columns;
        let list = || {
            cols.iter()
                .skip(3)
                .map(|c| format!("{}[{}:{}]", c.label, c.kind, c.dataset))
                .collect::<Vec<_>>()
                .join(", ")
        };
        let lookup = |label: &str, ds: Option<i32>| -> Result<Option<usize>> {
            let mut m = cols.iter().enumerate().filter(|(_, c)| {
                c.label.eq_ignore_ascii_case(label) && ds.is_none_or(|n| n == c.dataset)
            });
            let pos = m.next().map(|x| x.0);
            ensure!(
                m.next().is_none(),
                "ambiguous MTZ label {label}, select --dataset: {}",
                list()
            );
            Ok(pos)
        };
        let check = |v: Vec<usize>| -> Result<Vec<usize>> {
            ensure!(
                v.len() == 2 || v.len() == 4,
                "--columns requires I,SIGI or I(+),SIGI(+),I(-),SIGI(-)"
            );
            let base = &cols[v[0]];
            for pair in v.chunks_exact(2) {
                let (f, s) = (&cols[pair[0]], &cols[pair[1]]);
                ensure!(
                    f.kind == base.kind
                        && matches!(f.kind, 'J' | 'K' | 'F' | 'G')
                        && matches!(s.kind, 'Q' | 'L' | 'M')
                        && f.dataset == base.dataset
                        && s.dataset == base.dataset,
                    "invalid MTZ observation, sigma or dataset combination: {}",
                    list()
                )
            }
            ensure!(
                !v.iter().enumerate().any(|(i, val)| v[..i].contains(val)),
                "MTZ columns must be distinct"
            );
            Ok(v)
        };
        if let Some(arg) = &a.columns {
            let v = arg
                .split(',')
                .map(|s| {
                    lookup(s.trim(), requested)?
                        .with_context(|| format!("unknown MTZ label {s}: {}", list()))
                })
                .collect::<Result<Vec<_>>>()?;
            return check(v);
        }
        for prefix in ["I", "F"] {
            for (plus, minus) in [
                ("(+)", "(-)"),
                ("plus", "minus"),
                ("+", "-"),
                ("_plus", "_minus"),
            ] {
                let first = format!("{prefix}{plus}");
                let last = format!("{prefix}{minus}");
                let Some(i) = lookup(&first, requested)? else {
                    continue;
                };
                let ds = Some(cols[i].dataset);
                if let (Some(si), Some(j), Some(sj)) = (
                    lookup(&format!("SIG{first}"), ds)?,
                    lookup(&last, ds)?,
                    lookup(&format!("SIG{last}"), ds)?,
                ) {
                    return check(vec![i, si, j, sj]);
                }
            }
            let choices: &[&str] = if prefix == "I" {
                &[
                    "I",
                    "IMEAN",
                    "IOBS",
                    "I-obs",
                    "Iobs-merged",
                    "IOT",
                    "Ipr",
                    "I_SUM",
                ]
            } else {
                &[
                    "F",
                    "FP",
                    "FOBS",
                    "F-obs",
                    "F-obs-filtered",
                    "FMEAN",
                    "F_native",
                ]
            };
            for &label in choices {
                if let Some(i) = lookup(label, requested)?
                    && let Some(si) = lookup(&format!("SIG{label}"), Some(cols[i].dataset))?
                {
                    return check(vec![i, si]);
                }
            }
        }
        let mut pairs = Vec::new();
        for (i, c) in cols.iter().enumerate() {
            if !matches!(c.kind, 'J' | 'F') || requested.is_some_and(|id| id != c.dataset) {
                continue;
            }
            if let Some(s) = lookup(&format!("SIG{}", c.label), Some(c.dataset))? {
                pairs.push(vec![i, s])
            }
        }
        ensure!(
            pairs.len() == 1,
            "select observed MTZ --columns I,SIGI from {}",
            list()
        );
        check(pairs.remove(0))
    }
}
fn offset(raw: &[u8], little: bool) -> Option<usize> {
    let u = |v| {
        if little {
            u32::from_le_bytes(v)
        } else {
            u32::from_be_bytes(v)
        }
    };
    let word = u(raw.get(4..8)?.try_into().ok()?);
    let word = if word == u32::MAX || word == 0 {
        let x = raw.get(12..20)?.try_into().ok()?;
        if little {
            u64::from_le_bytes(x)
        } else {
            u64::from_be_bytes(x)
        }
    } else {
        u64::from(word)
    };
    let p = usize::try_from(word.checked_sub(1)?.checked_mul(4)?).ok()?;
    if p >= 80
        && p <= raw.len().saturating_sub(80)
        && matches!(&raw[p..p + 4], b"VERS" | b"TITL" | b"NCOL")
    {
        Some(p)
    } else {
        None
    }
}
fn integer(x: f64, what: &str) -> Result<i32> {
    ensure!(
        x.is_finite() && x.abs() < i32::MAX as f64 && x.fract() == 0.,
        "invalid MTZ {what} {x}"
    );
    Ok(x as i32)
}
pub fn read(raw: &[u8], path: &str, a: &Args) -> Result<(crate::reflection::Data, Option<Block>)> {
    ensure!(
        raw.starts_with(b"MTZ ") && raw.len() >= 160,
        "invalid MTZ signature or length"
    );
    let (little, start) = [raw[8] != 0x11, raw[8] == 0x11]
        .into_iter()
        .find_map(|le| offset(raw, le).map(|k| (le, k)))
        .context("invalid MTZ header offset or byte order")?;
    let hdr = Header::parse(&raw[start..])?;
    ensure!(
        hdr.ncol.checked_mul(hdr.nref) == Some((start - 80) / 4),
        "inconsistent MTZ data length"
    );
    let cols = hdr.select(a)?;
    let ds = hdr.columns[cols[0]].dataset;
    let amplitude = matches!(hdr.columns[cols[0]].kind, 'F' | 'G');
    let mut b = Block {
        name: hdr
            .datasets
            .get(&ds)
            .cloned()
            .unwrap_or_else(|| "MTZ".into()),
        ..Block::default()
    };
    if let Some(p) = hdr.cells.get(&ds).or_else(|| hdr.cells.get(&-1)) {
        cell(&mut b, p)?
    }
    if let Some(w) = hdr.wavelengths.get(&ds) {
        b.set("diffrn_radiation_wavelength", w)
    }
    if !hdr.sg.is_empty() {
        b.set("space_group_name_H-M_alt", &hdr.sg)
    }
    let mut inverse = Vec::new();
    for op in &hdr.sym {
        b.push("space_group_symop_operation_xyz", op.xyz(), 1);
        let mat = op
            .rot
            .cast::<f64>()
            .transpose()
            .try_inverse()
            .context("singular MTZ symmetry")?;
        inverse.push(mat.map(|n| n.round() as i32))
    }
    let pos = |name: &str| {
        hdr.columns
            .iter()
            .position(|x| x.label.eq_ignore_ascii_case(name))
    };
    let batch = pos("BATCH");
    let misym = pos("M/ISYM").or(pos("M_ISYM"));
    let candidates = hdr
        .columns
        .iter()
        .enumerate()
        .filter(|(_, c)| {
            a.free_column.as_ref().map_or_else(
                || {
                    matches!(
                        c.label
                            .to_ascii_lowercase()
                            .replace(['_', '-', ' '], "")
                            .as_str(),
                        "freerflag"
                            | "freerflags"
                            | "rfreeflag"
                            | "rfreeflags"
                            | "free"
                            | "rfree"
                            | "freer"
                    )
                },
                |s| c.label.eq_ignore_ascii_case(s),
            )
        })
        .map(|(i, _)| i)
        .collect::<Vec<_>>();
    let free = if candidates.len() <= 1 {
        candidates.first().copied()
    } else {
        let matching = candidates
            .iter()
            .filter(|&&k| hdr.columns[k].dataset == ds)
            .copied()
            .collect::<Vec<_>>();
        ensure!(
            matching.len() == 1,
            "multiple MTZ free-set columns, select --free-column"
        );
        Some(matching[0])
    };
    ensure!(
        free.is_some() || a.free_column.is_none() && a.free_value.is_none(),
        "no MTZ free-set flag column matched"
    );
    let test_value = a.free_value.unwrap_or(0);
    let mut free_codes = BTreeMap::<i32, usize>::new();
    let mut d = create(
        path,
        if misym.is_some() {
            "MTZ unmerged"
        } else {
            "MTZ"
        },
    );
    let (mut missing, mut partial, mut pairs) = (0usize, 0usize, 0usize);
    for (j, record) in raw[80..start].chunks_exact(hdr.ncol * 4).enumerate() {
        let val = |col: usize| {
            let arr = record[4 * col..4 * col + 4].try_into().unwrap();
            let x = f64::from(if little {
                f32::from_le_bytes(arr)
            } else {
                f32::from_be_bytes(arr)
            });
            if Some(x) == hdr.missing { f64::NAN } else { x }
        };
        let mut h = [
            integer(val(0), "h")?,
            integer(val(1), "k")?,
            integer(val(2), "l")?,
        ];
        ensure!(
            h.iter().all(|x| x.unsigned_abs() <= 100000),
            "invalid MTZ index"
        );
        let bn = batch
            .map(|i| integer(val(i), "batch"))
            .transpose()?
            .unwrap_or(0);
        let mut status = "";
        if let Some(k) = misym {
            let m = integer(val(k), "M/ISYM")?;
            let isym = (m & 255) as usize;
            ensure!(
                m >= 0 && isym > 0,
                "invalid M/ISYM at MTZ reflection {}",
                j + 1
            );
            let inv = inverse
                .get((isym - 1) / 2)
                .context("M/ISYM outside MTZ operator table")?;
            h = (inv * nalgebra::Vector3::from(h)).into();
            if isym % 2 == 0 {
                h = h.map(|v| -v)
            }
            if m >> 8 != 0 {
                partial += 1;
                status = "partial"
            }
        }
        let audit = if let Some(k) = free {
            let f = integer(val(k), "free-set flag")?;
            *free_codes.entry(f).or_default() += 1;
            f == test_value
        } else {
            false
        };
        let before = d.rows.len();
        for (which, ij) in cols.chunks_exact(2).enumerate() {
            let (v, mut sig) = (val(ij[0]), val(ij[1]));
            if !v.is_finite() {
                missing += 1;
                continue;
            }
            let x = if amplitude {
                sig *= 2. * v.abs();
                v * v
            } else {
                v
            };
            let key = if which == 0 { h } else { h.map(|v| -v) };
            let tag = if cols.len() == 4 {
                if which == 0 { "I+" } else { "I-" }
            } else {
                status
            };
            push(
                &mut d,
                key,
                x,
                sig,
                bn,
                j + 1,
                if audit { "f" } else { tag },
            )?
        }
        if d.rows.len() == before + 2 {
            pairs += 1
        }
    }
    d.import = json!({"byte_order":if little{"little"}else{"big"},"records":hdr.nref,"datasets":hdr.datasets,"dataset_id":ds,
        "columns":hdr.columns.iter().map(|c|json!({"label":c.label,"type":c.kind,"dataset":c.dataset})).collect::<Vec<_>>(),
        "selected":cols.iter().map(|&j|&hdr.columns[j].label).collect::<Vec<_>>(),"from_amplitudes":amplitude,"missing_values":missing,
        "anomalous_pairs":pairs,"batch_headers":hdr.nbatches,"original_index_recovered":misym.is_some(),"partial_records":partial});
    if let Some(k) = free {
        let chosen = free_codes.get(&test_value).copied().unwrap_or(0);
        ensure!(
            chosen > 0 || a.free_value.is_none() && free_codes.len() == 1,
            "specified MTZ free flag value absent. Use --free-value with one of {free_codes:?}"
        );
        ensure!(
            a.free_value.is_some() || chosen * 2 <= hdr.nref,
            "MTZ flag 0 would reserve most rows. Select --free-value explicitly from {free_codes:?}"
        );
        d.import["free_set"] = json!({"column":hdr.columns[k].label,"value":test_value,"records":chosen,"distribution":free_codes});
    }
    finish(d, b)
}

pub fn in_asu(g: &SpaceGroup, h: H) -> bool {
    let [h, k, l]: H = std::array::from_fn(|j| (0..3).map(|i| g.basis24[i][j] * h[i]).sum());
    match g.asu {
        0 => l > 0 || l == 0 && (h > 0 || h == 0 && k >= 0),
        1 => k >= 0 && (l > 0 || l == 0 && h >= 0),
        2 => h >= 0 && k >= 0 && l >= 0,
        3 => l >= 0 && (h >= 0 && k > 0 || h == 0 && k == 0),
        4 => h >= k && k >= 0 && l >= 0,
        5 => h >= 0 && k > 0 || h == 0 && k == 0 && l >= 0,
        6 => h >= k && k >= 0 && (k > 0 || l >= 0),
        7 => h >= k && k >= 0 && (h > k || l >= 0),
        8 => h >= 0 && (l >= h && k > h || l == h && k == h),
        9 => k >= l && l >= h && h >= 0,
        _ => false,
    }
}
pub fn to_asu(g: &SpaceGroup, h: H) -> Result<(H, usize)> {
    for (i, op) in g.ops.iter().enumerate() {
        let k = op.hkl(h);
        if in_asu(g, k) {
            return Ok((k, 2 * i + 1));
        }
        let inv = k.map(|x| -x);
        if in_asu(g, inv) {
            return Ok((inv, 2 * i + 2));
        }
    }
    bail!("no reciprocal ASU representative of {h:?} in {}", g.hm)
}
type PairTable<'a> = BTreeMap<H, [Option<&'a Obs>; 2]>;
pub fn paired<'a>(sg: &SpaceGroup, rows: &'a [Obs], together: bool) -> Result<PairTable<'a>> {
    let mut table = PairTable::new();
    for x in rows {
        ensure!(
            x.sig > 0. && x.i.is_finite() && x.sig.is_finite(),
            "invalid intensity or sigma at row {}",
            x.row
        );
        let (h, isym) = to_asu(sg, x.h)?;
        let minus =
            !together && isym % 2 == 0 && !sg.ops.iter().any(|op| op.hkl(h) == h.map(|x| -x));
        let row = &mut table.entry(h).or_default()[usize::from(minus)];
        ensure!(
            row.replace(x).is_none(),
            "multiple measurements of {h:?}, supply --merge for merged reflection output"
        )
    }
    Ok(table)
}
pub fn write(
    exp: &Experiment,
    rows: &[Obs],
    together: bool,
    amps: bool,
    label: Option<&str>,
) -> Result<Vec<u8>> {
    let g = identify(&exp.ops).context("MTZ requires a recognized space-group setting")?;
    let merge = together || g.centro;
    let table = paired(g, rows, merge)?;
    let mut cols = vec![("H", "H"), ("K", "H"), ("L", "H")];
    if amps && merge {
        cols.extend([("F", "F"), ("SIGF", "Q")])
    } else if amps {
        cols.extend([
            ("F(+)", "G"),
            ("SIGF(+)", "L"),
            ("F(-)", "G"),
            ("SIGF(-)", "L"),
        ])
    } else if merge {
        cols.extend([("IMEAN", "J"), ("SIGIMEAN", "Q")])
    } else {
        cols.extend([
            ("I(+)", "K"),
            ("SIGI(+)", "M"),
            ("I(-)", "K"),
            ("SIGI(-)", "M"),
        ])
    }
    let flags = rows.iter().any(|o| !o.work());
    ensure!(
        rows.iter().all(|o| matches!(o.role(), "work" | "audit")),
        "MTZ output with excluded or selection rows requires --work-only. CSV preserves all roles"
    );
    if flags {
        cols.push(("FreeR_flag", "I"))
    }
    let n = cols.len();
    let mut out = vec![0u8; 80];
    out[..4].copy_from_slice(b"MTZ ");
    let header = u32::try_from(n * table.len() + 21)?;
    out[4..8].copy_from_slice(&header.to_le_bytes());
    out[8..10].copy_from_slice(b"DA");
    let mut low = vec![f32::INFINITY; n];
    let mut high = vec![f32::NEG_INFINITY; n];
    let (mut qmin, mut qmax) = (f64::INFINITY, 0_f64);
    for (&h, row) in &table {
        let q = exp.cell.q(h).norm_squared();
        qmin = qmin.min(q);
        qmax = qmax.max(q);
        let mut v = [f64::NAN; 8];
        for i in 0..3 {
            v[i] = h[i] as f64
        }
        for (i, obs) in row.iter().enumerate() {
            if let Some(x) = obs {
                v[3 + 2 * i] = x.i;
                v[4 + 2 * i] = x.sig
            }
        }
        if flags {
            let audit = row.iter().flatten().any(|o| !o.work());
            ensure!(
                !audit || row.iter().flatten().all(|o| !o.work()),
                "Friedel mates have incompatible free flags"
            );
            v[n - 1] = if audit { 0. } else { 1. }
        }
        for (i, &x) in v[..n].iter().enumerate() {
            let y = x as f32;
            ensure!(
                !y.is_infinite()
                    && (i < 3 || flags && i == n - 1 || i % 2 == 1 || y.is_nan() || y > 0.),
                "MTZ floating point overflow or sigma underflow"
            );
            low[i] = low[i].min(y);
            high[i] = high[i].max(y);
            out.extend_from_slice(&y.to_le_bytes())
        }
    }
    let mut record = |s: &str| -> Result<()> {
        ensure!(s.len() <= 80 && s.is_ascii(), "MTZ record too long: {s}");
        out.extend_from_slice(s.as_bytes());
        out.resize(out.len() + 80 - s.len(), b' ');
        Ok(())
    };
    let cell = exp
        .cell
        .p
        .iter()
        .map(|x| format!("{x:.5}"))
        .collect::<Vec<_>>()
        .join(" ");
    record("VERS MTZ:V1.1")?;
    record(if amps {
        "TITLE Ariadne Do French-Wilson amplitudes"
    } else {
        "TITLE Ariadne Do merged intensities"
    })?;
    record(&format!("NCOL {n} {} 0", table.len()))?;
    record(&format!("CELL {cell}"))?;
    record("SORT 1 2 3 0 0")?;
    let center = g.ops.iter().filter(|o| o.rot == IM::identity()).count();
    let symbol = if g.ccp4 == 0 { g.n } else { g.ccp4 };
    record(&format!(
        "SYMINF {} {} {} {symbol} '{}' PG{}",
        g.ops.len(),
        g.ops.len() / center,
        g.centering,
        g.hm,
        g.point
    ))?;
    for op in &g.ops {
        record(&format!("SYMM {}", op.xyz().to_ascii_uppercase()))?
    }
    record(&format!("RESO {qmin:.12} {qmax:.12}"))?;
    record("VALM NAN")?;
    for (i, (label, ty)) in cols.iter().enumerate() {
        let (min, max) = if low[i].is_finite() {
            (low[i], high[i])
        } else {
            (0., 0.)
        };
        record(&format!(
            "COLUMN {label:<26} {ty} {min:.8e} {max:.8e} {}",
            usize::from(i >= 3)
        ))?
    }
    record("NDIF 2")?;
    for (i, name) in ["HKL_base", label.unwrap_or("AriadneDo")]
        .iter()
        .enumerate()
    {
        for tag in ["PROJECT", "CRYSTAL", "DATASET"] {
            record(&format!("{tag} {i} {name}"))?
        }
        record(&format!("DCELL {i} {cell}"))?;
        record(&format!(
            "DWAVEL {i} {:.8}",
            if i == 0 {
                0.
            } else {
                exp.meta.wl.unwrap_or(0.)
            }
        ))?;
    }
    record("END")?;
    record("MTZENDOFHEADERS")?;
    Ok(out)
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn representatives() {
        for g in GROUPS.iter() {
            for h in [
                [-1, -2, 3],
                [0, 1, -5],
                [0, 0, -1],
                [1, -3, -2],
                [-2, 2, -2],
            ] {
                let (v, s) = to_asu(g, h).unwrap();
                assert!(in_asu(g, v));
                let key = g.ops[(s - 1) / 2].hkl(h);
                assert_eq!(if s % 2 == 0 { key.map(|v| -v) } else { key }, v);
                for op in &g.ops {
                    assert_eq!(to_asu(g, op.hkl(h)).unwrap().0, v, "{} {:?}", g.hm, h)
                }
            }
        }
    }
}

/// Read even a flags-only MTZ (H,K,L,FreeR_flag). A change of setting must
/// be explicit, since inversion, translations and selection are orbit-wide.
pub fn read_flags(
    raw: &[u8],
    c: &Cell,
    ops: &[Op],
    label: Option<&str>,
    test: Option<i32>,
) -> Result<Vec<(H, bool)>> {
    ensure!(
        raw.starts_with(b"MTZ ") && raw.len() >= 160,
        "invalid flag MTZ file"
    );
    let (little, start) = [raw[8] != 0x11, raw[8] == 0x11]
        .into_iter()
        .find_map(|le| offset(raw, le).map(|k| (le, k)))
        .context("invalid MTZ header offset or byte order")?;
    let hdr = Header::parse(&raw[start..])?;
    ensure!(
        hdr.ncol.checked_mul(hdr.nref) == Some((start - 80) / 4),
        "inconsistent flag data length"
    );
    let mut cols = hdr.columns.iter().enumerate().filter(|(_, f)| {
        label.map_or_else(
            || {
                matches!(
                    f.label
                        .to_ascii_lowercase()
                        .replace(['_', '-', ' '], "")
                        .as_str(),
                    "freerflag"
                        | "freerflags"
                        | "rfreeflag"
                        | "rfreeflags"
                        | "free"
                        | "rfree"
                        | "freer"
                )
            },
            |s| f.label.eq_ignore_ascii_case(s),
        )
    });
    let (k, col) = cols.next().context("no matching R-free flag column")?;
    ensure!(
        cols.next().is_none() && col.kind == 'I',
        "choose one integer column with --flag-label"
    );
    if let Some(p) = hdr.cells.get(&col.dataset).or_else(|| hdr.cells.get(&-1)) {
        let mut b = Block::default();
        cell(&mut b, p)?;
        crate::reflection::check_pair(c, &b)?;
    }
    if !hdr.sym.is_empty() {
        ensure!(
            hdr.sym
                .iter()
                .all(|op| ops.iter().any(|v| v.rot == op.rot || v.rot == -op.rot)),
            "flag file has extra symmetry. Choose a common setting before importing"
        );
    }
    let mut out = Vec::with_capacity(hdr.nref);
    for record in raw[80..start].chunks_exact(hdr.ncol * 4) {
        let read = |index: usize| -> Result<i32> {
            let b = record[4 * index..4 * index + 4].try_into().unwrap();
            let x = f64::from(if little {
                f32::from_le_bytes(b)
            } else {
                f32::from_be_bytes(b)
            });
            ensure!(Some(x) != hdr.missing, "missing FreeR flag or index");
            integer(x, "flag or Miller index")
        };
        let h = [read(0)?, read(1)?, read(2)?];
        ensure!(
            h.iter().all(|x| x.unsigned_abs() <= 100000),
            "invalid MTZ Miller index"
        );
        if h != [0; 3] {
            out.push((h, read(k)? == test.unwrap_or(0)))
        }
    }
    let n = out.iter().filter(|x| x.1).count();
    ensure!(n > 0, "no matching test rows in flag file");
    ensure!(
        test.is_some() || n * 2 <= out.len(),
        "specify --flag-value. Flag zero would reserve most reflections"
    );
    Ok(out)
}
