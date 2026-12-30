//! Fixed-width and whitespace HKLF, LIST 4/6 FCF and measured CIF reflection tables.
use crate::{
    cif::{Block, number},
    lattice::*,
    model::opt,
    report::Report,
};
use anyhow::{Context, Result, bail, ensure};
use serde::{Deserialize, Serialize};
use serde_json::json;
use std::fmt::Write;

#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
pub struct RawObservation {
    pub hkl: H,
    pub intensity: f64,
    pub sigma: f64,
    pub batch: i32,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Obs {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub original: Option<Box<RawObservation>>,
    pub h: H,
    pub i: f64,
    pub sig: f64,
    pub fc2: Option<f64>,
    pub phase: Option<f64>,
    pub batch: i32,
    pub group: usize,
    pub row: usize,
    pub status: String,
}
impl Obs {
    pub(crate) fn remember(&mut self) {
        if self.original.is_none() {
            self.original = Some(Box::new(RawObservation {
                hkl: self.h,
                intensity: self.i,
                sigma: self.sig,
                batch: self.batch,
            }))
        }
    }
    pub fn role(&self) -> &'static str {
        match self.status.as_str() {
            "f" | "F" => "audit",
            "x" | "X" => "excluded",
            "selection" => "selection",
            _ => "work",
        }
    }
    pub fn work(&self) -> bool {
        self.role() == "work"
    }
    pub fn fo(&self) -> f64 {
        self.i.max(0.).sqrt()
    }
    pub fn strong(&self, n: f64) -> bool {
        self.sig > 0. && self.i > n * self.sig
    }
}
#[derive(Clone, Debug, Default)]
pub struct Data {
    pub rows: Vec<Obs>,
    pub format: String,
    pub hklf: u8,
    pub source: String,
    pub invalid: Vec<usize>,
    pub terminator: bool,
    pub f2_multiplier: Option<f64>,
    pub import: serde_json::Value,
    /// One-based source line equals this offset plus the local HKL row.
    pub source_offset: Option<usize>,
}
/// Some data-reduction exports include a short input deck after the
/// reflections, even without a 0 0 0 delimiter. It describes the export,
/// not the refined model. Require a complete suffix, including its END.
fn shelx_footer<'a>(lines: impl Iterator<Item = &'a str>) -> Option<usize> {
    let (mut cell, mut hklf, mut end, mut n) = (false, false, false, 0);
    for line in lines {
        let mut words = line.split_ascii_whitespace();
        let Some(record) = words.next() else { continue };
        n += 1;
        let fields = words.collect::<Vec<_>>();
        if end {
            return None;
        }
        let numeric = || !fields.is_empty() && fields.iter().all(|s| number(s).is_finite());
        match record.to_ascii_uppercase().as_str() {
            "TITL" if n == 1 => (),
            "CELL" if !cell && fields.len() == 7 && numeric() => cell = true,
            "ZERR" if cell && !hklf && fields.len() == 7 && numeric() => (),
            "UNIT" if cell && !hklf && numeric() => (),
            "SFAC"
                if cell
                    && !hklf
                    && !fields.is_empty()
                    && fields
                        .iter()
                        .all(|v| v.len() <= 3 && v.chars().all(|c| c.is_ascii_alphabetic())) =>
            {
                ()
            }
            "HKLF" if cell && !hklf && matches!(fields.first(), Some(&"4" | &"5")) && numeric() => {
                hklf = true
            }
            "END" if hklf && fields.is_empty() => end = true,
            _ => return None,
        }
    }
    end.then_some(n)
}
impl Data {
    pub fn hkl(text: &str, source: &str, requested: Option<u8>) -> Result<Self> {
        let mut rows = Vec::new();
        let mut terminal = false;
        let mut import = serde_json::Value::Null;
        for (n, line) in text.lines().enumerate() {
            let line = line.trim_end_matches('\r');
            let trim = line.trim();
            if trim.is_empty() || trim.starts_with(['#', '!', ';']) {
                continue;
            }
            // Some deposition tools append CIF metadata after an unterminated
            // SHELX table. Only accept an unambiguous all-metadata suffix.
            if trim.starts_with('_')
                && !rows.is_empty()
                && text
                    .lines()
                    .skip(n)
                    .all(|l| l.trim().is_empty() || l.trim_start().starts_with(['_', '#']))
            {
                import = json!({"CIF_metadata_after_last_observation_at_row":n+1,"zero_terminator":false});
                break;
            }
            if !rows.is_empty()
                && trim
                    .split_ascii_whitespace()
                    .next()
                    .is_some_and(|s| s.eq_ignore_ascii_case("TITL"))
                && let Some(count) = shelx_footer(text.lines().skip(n))
            {
                import = json!({"SHELX_metadata_after_last_observation_at_row":n+1,"metadata_records":count,"zero_terminator":false});
                break;
            }
            ensure!(line.is_ascii(), "non-ASCII HKL row {}", n + 1);
            let ws = line.split_ascii_whitespace().collect::<Vec<_>>();
            let fixed = (line.len() >= 28).then(|| {
                vec![
                    &line[..4],
                    &line[4..8],
                    &line[8..12],
                    &line[12..20],
                    &line[20..28],
                    &line[28..line.len().min(32)],
                ]
            });
            let parse = |a: &[&str], formatted: bool| -> Option<(H, f64, f64, i32)> {
                if a.len() < 3 {
                    return None;
                }
                let h: H = [
                    a[0].trim().parse().ok()?,
                    a[1].trim().parse().ok()?,
                    a[2].trim().parse().ok()?,
                ];
                if h == [0; 3] {
                    return Some((h, 0., 0., 0));
                }
                if a.len() < 5 || h.iter().any(|x| x.abs_diff(0) > 100000) {
                    return None;
                }
                let value = |s: &str| {
                    let v = number(&s.replace(['d', 'D'], "E"));
                    if formatted && !s.contains(['.', 'e', 'E', 'd', 'D']) {
                        v * 0.01
                    } else {
                        v
                    }
                };
                let i = value(a[3]);
                let sig = value(a[4]);
                if !i.is_finite() || !sig.is_finite() {
                    return None;
                }
                let batch = match a.get(5).map(|s| s.trim()) {
                    None | Some("") => 0,
                    Some(v) => v.parse().ok()?,
                };
                Some((h, i, sig, batch))
            };
            let (h, i, sig, batch) = fixed
                .as_ref()
                .and_then(|f| parse(f, true))
                .or_else(|| parse(&ws, false))
                .with_context(|| format!("invalid HKL row {}", n + 1))?;
            if h == [0; 3] {
                terminal = true;
                break;
            }
            rows.push(Obs {
                original: None,
                h,
                i,
                sig,
                fc2: None,
                phase: None,
                batch,
                row: n + 1,
                group: 0,
                status: String::new(),
            });
        }
        ensure!(!rows.is_empty(), "no valid reflections in {source}");
        let hklf = requested.unwrap_or_else(|| {
            if rows.iter().any(|x| x.batch < 0) {
                5
            } else {
                4
            }
        });
        ensure!(hklf == 4 || hklf == 5, "expected HKLF 4 or 5");
        let mut group = 1;
        for x in &mut rows {
            x.group = group;
            if hklf == 5 {
                ensure!(
                    x.batch != 0 && x.batch.abs_diff(0) <= 999,
                    "invalid HKLF5 domain at row {}",
                    x.row
                )
            }
            if hklf == 4 || x.batch > 0 {
                group += 1
            }
        }
        if hklf == 5 {
            ensure!(
                rows.last().unwrap().batch > 0,
                "HKLF5 ends with an unfinished overlap group"
            )
        }
        Ok(Self {
            rows,
            hklf,
            source_offset: None,
            format: format!("HKLF{hklf}"),
            source: source.into(),
            invalid: vec![],
            terminator: terminal,
            f2_multiplier: None,
            import,
        })
    }
    pub(crate) fn has_measurements(b: &Block) -> bool {
        ["refln_", "diffrn_refln_"].into_iter().any(|prefix| {
            b.has(&format!("{prefix}index_h"))
                && [
                    "f_squared_meas",
                    "intensity_meas",
                    "intensity_net",
                    "f_meas",
                ]
                .iter()
                .any(|n| b.has(&format!("{prefix}{n}")))
        })
    }
    pub fn from_block(b: &Block, source: &str) -> Result<Self> {
        let prefix = if b.has("refln_index_h")
            && (!b.has("diffrn_refln_index_h")
                || [
                    "f_squared_meas",
                    "intensity_meas",
                    "intensity_net",
                    "f_meas",
                ]
                .iter()
                .any(|n| b.has(&format!("refln_{n}"))))
        {
            "refln_"
        } else {
            "diffrn_refln_"
        };
        let tag = |s: &str| format!("{prefix}{s}");
        let hkl = ["index_h", "index_k", "index_l"].map(tag);
        let sel = |opts: &[&str]| {
            opts.iter()
                .map(|s| tag(s))
                .find(|k| b.has(k))
                .unwrap_or_default()
        };
        let obs = sel(&[
            "f_squared_meas",
            "intensity_meas",
            "intensity_net",
            "f_meas",
        ]);
        let sigma = sel(&[
            "f_squared_sigma",
            "intensity_sigma",
            "intensity_sigma_net",
            "f_sigma",
        ]);
        let calc = sel(&["f_squared_calc", "f_calc"]);
        let status = sel(&["observed_status", "status"]);
        let phase = sel(&["phase_calc"]);
        let batch = sel(&["scale_group_code", "batch_code", "batch"]);
        ensure!(
            !obs.is_empty(),
            "reflection table has no Fo², Fo or I column"
        );
        let total = b.col(&hkl[0]).len();
        ensure!(total > 0, "missing reflection indices");
        for name in hkl
            .iter()
            .chain([&obs, &sigma, &calc, &status, &phase, &batch])
        {
            if !name.is_empty() {
                ensure!(b.same(&hkl[0], name), "unaligned _{name}")
            }
        }
        let f2_multiplier = opt(b.num("shelx_F_squared_multiplier")).filter(|v| *v > 0.);
        let mut data = Self {
            hklf: 4,
            f2_multiplier,
            source: source.into(),
            format: if b.has("shelx_refln_list_code") {
                format!("LIST{}", b.get("shelx_refln_list_code"))
            } else {
                "CIF".into()
            },
            ..Self::default()
        };
        for i in 0..total {
            let ind = hkl.each_ref().map(|k| b.n(k, i));
            let mut v = b.n(&obs, i);
            let mut sig = b.n(&sigma, i);
            let fc = opt(b.n(&calc, i));
            let p = opt(b.n(&phase, i));
            if !v.is_finite()
                || !ind
                    .iter()
                    .all(|x| x.is_finite() && x.abs() <= 100000. && x.fract() == 0.)
                || ind == [0.; 3]
            {
                data.invalid.push(i + 1);
                continue;
            }
            if obs.ends_with("_f_meas") {
                sig *= 2. * v.abs();
                v *= v
            }
            let fc2 = fc
                .map(|x| if calc.ends_with("_f_calc") { x * x } else { x })
                .filter(|x| *x >= 0.);
            if (!sigma.is_empty() && !(sig > 0.)) || (!calc.is_empty() && fc2.is_none()) {
                data.invalid.push(i + 1)
            }
            data.rows.push(Obs {
                original: None,
                h: ind.map(|x| x as i32),
                i: v,
                sig,
                fc2,
                phase: p,
                batch: b.row(&batch, i).parse().unwrap_or(0),
                row: i + 1,
                group: i + 1,
                status: b.row(&status, i).into(),
            });
        }
        ensure!(!data.rows.is_empty(), "no valid rows in reflection loop");
        Ok(data)
    }
    pub fn parse(text: &str, source: &str, hklf: Option<u8>) -> Result<(Self, Option<Block>)> {
        if text.lines().any(|l| {
            l.trim_start()
                .get(..5)
                .is_some_and(|x| x.eq_ignore_ascii_case("data_"))
        }) && text.to_ascii_lowercase().contains("_refln_index_h")
        {
            let mut list = crate::cif::parse(text)?
                .into_iter()
                .filter(|b| b.has("refln_index_h") || b.has("diffrn_refln_index_h"));
            let b = list.next().context("no reflection data block")?;
            ensure!(
                list.next().is_none(),
                "multiple reflection blocks, select one file per structure"
            );
            Ok((Self::from_block(&b, source)?, Some(b)))
        } else {
            Ok((Self::hkl(text, source, hklf)?, None))
        }
    }
    pub fn nobs(&self) -> usize {
        if self.hklf == 5 {
            self.rows.iter().filter(|x| x.batch > 0).count()
        } else {
            self.rows.len()
        }
    }
    pub fn single(&self) -> Result<&[Obs]> {
        ensure!(
            self.hklf == 4,
            "HKLF5 overlaps require joint domain analysis, use twin or prepare --target twins"
        );
        Ok(&self.rows)
    }
    pub fn diagnose(&self, c: &Cell, ops: &[Op], r: &mut Report, full: bool) {
        if !self.import.is_null() {
            r.put("reflection_import", &self.import)
        }
        if self.format.starts_with("HKLF") {
            r.info("zero_terminator", self.terminator)
        }
        r.info("reflection_source", &self.source);
        r.info("reflection_format", &self.format);
        r.count("fcf_rows", self.rows.len());
        r.count("observations", self.nobs());
        r.count(
            "negative_intensities",
            self.rows
                .iter()
                .filter(|o| (self.hklf != 5 || o.batch > 0) && o.i < 0.)
                .count(),
        );
        if !self.invalid.is_empty() {
            r.add(
                'B',
                "FCF.ROWS",
                format!(
                    "{} invalid reflection rows or uncertainties",
                    self.invalid.len()
                ),
            );
            r.evidence(json!({"rows":self.invalid}))
        }
        if self.hklf == 5 {
            let mut domains = std::collections::BTreeMap::new();
            let mut groups = Vec::new();
            let mut set = Vec::new();
            for x in &self.rows {
                *domains.entry(x.batch.unsigned_abs()).or_insert(0usize) += 1;
                set.push(json!({"hkl":x.h,"domain":x.batch.unsigned_abs(),"line":x.row}));
                if x.batch > 0 {
                    if set.len() > 1 && (full || groups.len() < 15) {
                        groups.push(json!({"group":x.group,"intensity":x.i,"sigma":x.sig,"contributions":set}))
                    }
                    set.clear();
                }
            }
            r.put("domain_contributions", domains);
            r.put("overlaps", groups);
            r.count(
                "overlap_contributions",
                self.rows.iter().filter(|x| x.batch < 0).count(),
            );
            r.count(
                "overlap_observations",
                self.rows
                    .windows(2)
                    .filter(|x| x[0].batch < 0 && x[1].batch > 0)
                    .count(),
            );
            return;
        }
        let mut bad = Vec::new();
        let mut forbidden = 0;
        let (mut num, mut den, mut num2, mut den2, mut n, mut n2, mut qmax) =
            (0., 0., 0., 0., 0, 0, 0.0_f64);
        for x in &self.rows {
            qmax = qmax.max(c.q(x.h).norm());
            if extinct(ops, x.h) {
                forbidden += 1;
                if x.strong(3.) {
                    bad.push(json!({"hkl":x.h,"I":x.i,"sigma":x.sig,"ratio":x.i/x.sig,"row":x.row}))
                }
            }
            if x.work()
                && let Some(fc) = x.fc2
            {
                let d = (x.fo() - fc.sqrt()).abs();
                num += d;
                den += x.fo();
                n += 1;
                if x.strong(2.) {
                    num2 += d;
                    den2 += x.fo();
                    n2 += 1
                }
            }
        }
        r.metric("fcf_d_min_A", 1. / qmax);
        r.count("fcf_forbidden", forbidden);
        if den > 0. {
            r.metric("fcf_R1_all", num / den);
            r.count("fcf_R1_n", n)
        }
        if den2 > 0. {
            r.metric("fcf_R1_2sigma", num2 / den2);
            r.count("fcf_R1_2sigma_n", n2)
        }
        if !bad.is_empty() {
            r.add(
                'B',
                "FCF.ABSENCE",
                format!("{} forbidden reflections above 3 sigma", bad.len()),
            );
            r.evidence(json!({"reflections":bad}))
        }
        if self.rows.iter().all(|x| !x.sig.is_finite()) {
            r.add('C', "FCF.NO_SIGMA", "No sigma(I) column")
        }
        if self.format.starts_with("LIST") && den == 0. {
            r.add('C', "FCF.NO_R1", "No supplied Fo/Fc pairs for R1")
        }
    }
}
pub fn check_pair(cell: &Cell, f: &Block) -> Result<()> {
    for (i, k) in CELL_TAGS.iter().enumerate() {
        if !f.get(k).is_empty() {
            let x = f.num(k);
            ensure!(
                x.is_finite()
                    && (x - cell.p[i]).abs() <= if i < 3 { 0.005 * cell.p[i] } else { 0.2 },
                "mismatched reflection cell at _{k}"
            );
        }
    }
    Ok(())
}
pub fn hkl_text(rows: &[Obs], domain: bool) -> Result<(String, f64)> {
    ensure!(!rows.is_empty(), "cannot export an empty reflection set");
    let mut scale = 1_f64;
    for o in rows {
        ensure!(
            o.sig > 0. && o.sig.is_finite() && o.i.is_finite(),
            "missing or nonpositive sigma at row {}",
            o.row
        );
        ensure!(
            o.h.iter().all(|x| (-999..=9999).contains(x)),
            "HKL index exceeds I4 at row {}",
            o.row
        );
        if o.i.abs() > 0. {
            scale = scale.min(if o.i < 0. {
                99999. / o.i.abs()
            } else {
                999999. / o.i
            })
        }
        scale = scale.min(999999. / o.sig)
    }
    fn fixed(v: f64) -> Result<String> {
        for prec in (1..=6).rev() {
            let s = format!("{v:8.prec$}");
            if s.len() == 8 {
                return Ok(s);
            }
        }
        bail!("number {v} outside HKLF field range")
    }
    let mut out = String::new();
    for o in rows {
        let [h, k, l] = o.h;
        let sigma = fixed(o.sig * scale)?;
        ensure!(
            number(&sigma) > 0.,
            "sigma would round to zero at row {}",
            o.row
        );
        write!(out, "{h:4}{k:4}{l:4}{}{sigma}", fixed(o.i * scale)?)?;
        if domain {
            ensure!((-999..=9999).contains(&o.batch), "invalid domain");
            write!(out, "{:4}", o.batch)?
        }
        out.push('\n')
    }
    out.push_str("   0   0   0    0.00    0.00");
    if domain {
        out.push_str("   0")
    }
    out.push('\n');
    Ok((out, scale))
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn footer_is_metadata_only() {
        let s = "1 0 -1 160 4\nTITL reduced\nCELL 0.71 6 8 4 90 90 90\nZERR 4 0 0 0 0 0 0\nSFAC SI O\nUNIT 8 16\nHKLF 4\nEND\n";
        let d = Data::hkl(s, "data", None).unwrap();
        assert_eq!(d.nobs(), 1);
        assert_eq!(d.import["SHELX_metadata_after_last_observation_at_row"], 2);
        assert!(!d.terminator);
        for bad in [
            format!("{s}1 1 1 5 9"),
            s.replace("END", ""),
            s.replace("CELL", "REM"),
            s.replace("UNIT", "1 4 1"),
            s.replace("HKLF", "REM"),
            s.replace("END", "L.S. 8\nEND"),
        ] {
            assert!(Data::hkl(&bad, "bad", None).is_err(), "{bad}");
        }
    }
    #[test]
    fn overlaps() {
        let s = "   1  16  -4 3128.05 77.6110  -2\n   0 -16   4 3128.05 77.6110   1\n   0  15  -1 4896.62 67.0673   1\n";
        let a = Data::hkl(s, "data", None).unwrap();
        assert_eq!(a.nobs(), 2);
        assert_eq!(a.rows[0].group, a.rows[1].group);
        let (output, _) = hkl_text(&a.rows, true).unwrap();
        let b = Data::hkl(&output, "roundtrip", None).unwrap();
        assert_eq!(b.nobs(), 2);
        assert_eq!(b.rows[0].batch, -2);
        assert!(Data::hkl("1 0 1 10 2 -2", "x", Some(5)).is_err())
    }
}
