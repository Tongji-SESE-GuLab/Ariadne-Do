//! Reading, lossless alert occurrence tracking and comparison.
//! An archived report is an independent observation, never a rule input.
use crate::report::*;
use anyhow::{Context, Result, bail, ensure};
use regex::Regex;
use serde_json::{Value, json};
use std::{collections::BTreeMap, sync::LazyLock};

macro_rules! re {
    ($pattern:literal) => {{
        static RE: LazyLock<Regex> = LazyLock::new(|| Regex::new($pattern).unwrap());
        &*RE
    }};
}
mod comparison;
mod identity;
pub use comparison::compare;
pub(crate) use identity::{Quantity, annotate};
pub fn decode(bytes: &[u8]) -> String {
    match std::str::from_utf8(bytes) {
        Ok(s) => s.into(),
        Err(_) => bytes.iter().map(|x| char::from(*x)).collect(),
    }
}
fn strip(html: &str) -> String {
    let section = re!(r"(?i)checkCIF/PLATON results</h3>")
        .find(html)
        .map_or(html, |m| &html[m.end()..]);
    let section = if !std::ptr::eq(section, html) {
        re!(r"(?i)</pre\s*>\s*<hr\s*/?>")
            .find(section)
            .map_or(section, |end| &section[..end.start()])
    } else {
        section
    };
    let s = re!(r"(?is)<script\b[^>]*>.*?</script\s*>|<style\b[^>]*>.*?</style\s*>|<!--.*?-->")
        .replace_all(section, "");
    let s = re!(r"(?i)<(?:br|hr|/p|/div|/tr|/pre)\b[^>]*>").replace_all(&s, "\n");
    let s = re!(r"(?s)</?[a-zA-Z!][^<>]*>").replace_all(&s, "");
    html_escape::decode_html_entities(&s).replace('\u{a0}', " ")
}
fn normalize_code(s: &str) -> String {
    let code = s.to_ascii_uppercase().replace('_', "");
    if code.len() == 3 && code.bytes().all(|v| v.is_ascii_digit()) {
        format!("PLAT{code}")
    } else {
        code
    }
}
pub fn import(file: &str, body: &str) -> Result<Document> {
    let text = body.trim_start_matches('\u{feff}').trim_start();
    if let Some((_, rest)) =
        text.split_once(r#"<script type="application/json" id="ariadne-document">"#)
        && let Some((data, _)) = rest.split_once("</script>")
        && data.trim_start().starts_with('{')
    {
        return import(file, data);
    }
    if text.starts_with('{') {
        let mut d: Document = serde_json::from_str(text).context("invalid report JSON")?;
        ensure!(!d.reports.is_empty(), "no reports in JSON");
        for r in &mut d.reports {
            if r.error {
                bail!("error report as reference: {}", r.file)
            }
            for f in &mut r.findings {
                ensure!(
                    LEVELS.contains(&f.level) && !f.id.is_empty(),
                    "invalid alert entry"
                );
                if f.code.is_empty() {
                    f.code = canonical(&f.id, &f.message);
                    f.kind = kind(&f.code);
                    f.update_signature();
                }
                if f.source.is_empty() {
                    f.source = d.tool.clone()
                }
                if f.subject.is_empty() {
                    f.subject = subject(&f.code, &f.message)
                }
            }
            r.finish();
        }
        return Ok(d);
    }
    let html = re!(r"(?i)<(?:!DOCTYPE|html\b|pre\b|a\s+href|body\b)").is_match(text);
    let text = if html { strip(body) } else { body.to_string() };
    let raw = text.replace("\r\n", "\n").replace('\r', "\n");
    let mut docs = Vec::new();
    let is_platon = raw.contains("PLATON/CHECK-")
        || raw.contains("ALERT_Level and ALERT_Type")
        || re!(r"(?m)^\s*\d{3}_ALERT_").is_match(&raw);
    let engine = if is_platon {
        "platon"
    } else if html || raw.to_lowercase().contains("checkcif") {
        "checkcif-import"
    } else {
        "alert-text"
    };
    let mut r = Report::new(file, "", engine);
    let mut totals = BTreeMap::<char, usize>::new();
    let mut types = BTreeMap::<String, usize>::new();
    let mut start = 0;
    let mut publication = false;
    let mut summ = false;
    let mut collecting = false;
    let mut zero = false;
    let mut in_response = false;
    for (i, line) in raw.lines().enumerate() {
        let s = line.trim();
        // IUCr supplementary pages can carry two summaries for one
        // structure. Check each section locally before adding the next.
        if re!(r"(?i)^checkcif\s+publication\s+(?:errors|alerts|results)\s*:?\s*$").is_match(s) {
            if summ || !totals.is_empty() || !types.is_empty() {
                check_totals(&mut r, start, &totals, &types)?;
            }
            start = r.findings.len();
            publication = true;
            totals.clear();
            types.clear();
            summ = false;
            in_response = false;
            collecting = false;
            r.info("publication_section", "present");
            continue;
        }
        if !summ
            && collecting
            && let Some(t) = s.strip_prefix("Author Response:")
        {
            if let Some(f) = r.findings.last_mut() {
                f.author_response = t.trim().to_string()
            }
            in_response = true;
            continue;
        }
        if in_response {
            if s.is_empty() || s.contains("_ALERT_") || s.contains("Alert level") {
                in_response = false
            } else if let Some(f) = r.findings.last_mut() {
                f.author_response.push(' ');
                f.author_response.push_str(s);
                continue;
            }
        }
        if let Some(m) =
            re!(r"(?i)PLATON/CHECK-\(([^)]*)\).*?check\.def version\s*(\S+),?\s*Entry:\s*(\S+)")
                .captures(s)
        {
            if !r.findings.is_empty() || summ {
                check_totals(&mut r, start, &totals, &types)?;
                docs.push(r);
                r = Report::new(file, "", engine);
                totals.clear();
                types.clear();
                summ = false;
                start = 0;
                publication = false;
                in_response = false;
                collecting = false;
            }
            r.info("platon_version", &m[1]);
            r.info("checkdef_version", m[2].trim_end_matches(','));
            r.block = m[3].into();
            continue;
        }
        if let Some(m) = re!(r"(?i)^(?:data\s*block(?:\s+name)?|block)\s*[:=]\s*(\S+)").captures(s)
        {
            if !r.findings.is_empty() || summ {
                if summ {
                    check_totals(&mut r, start, &totals, &types)?
                }
                docs.push(r);
                r = Report::new(file, "", engine);
                totals.clear();
                types.clear();
                summ = false;
                start = 0;
                publication = false;
                in_response = false;
            }
            r.block = m[1].trim_start_matches("data_").to_string();
            collecting = false;
            continue;
        }
        if s.starts_with("# Cell ") || s.starts_with("# Cell  ") {
            let cell: Vec<f64> = s
                .split_whitespace()
                .skip(2)
                .take(6)
                .map(crate::cif::number)
                .collect();
            if cell.len() == 6 && cell.iter().all(|x| x.is_finite()) {
                r.put("cell", cell)
            }
        }
        if s.starts_with("# SpaceGroup from Symmetry") {
            r.info(
                "space_group",
                s.split("Hall:")
                    .next()
                    .unwrap_or("")
                    .trim_start_matches("# SpaceGroup from Symmetry")
                    .trim(),
            )
        }
        if s.starts_with("#    SumFormula ") {
            r.info("formula", s.trim_start_matches("#    SumFormula ").trim())
        }
        if is_platon && s.starts_with("# R=") {
            for cap in re!(r"(R|wR2|S)\s*=\s*(\d*\.\d+)").captures_iter(s) {
                let key = match &cap[1] {
                    "R" => "R1_gt",
                    "wR2" => "wR_ref",
                    _ => "GoF",
                };
                let val = crate::cif::number(&cap[2]);
                if s.contains("IAM") {
                    r.metric(&format!("IAM_{key}"), val)
                } else if s.contains("FCF data only") {
                    r.metric(&format!("fcf_{key}"), val)
                } else {
                    r.metric(key, val)
                }
            }
        }
        if let Some(m) = re!(r"(?i)^\s*(\d+)\s+ALERT[ _]+level[ _]+([ABCG])\b").captures(s) {
            totals.insert(
                m[2].to_ascii_uppercase().chars().next().unwrap(),
                m[1].parse()?,
            );
            summ = true;
            collecting = false;
            continue;
        }
        if let Some(m) = re!(r"(?i)^\s*(\d+)\s+ALERT[ _]+type[ _]+(\d+)\b").captures(s) {
            types.insert(m[2].into(), m[1].parse()?);
            summ = true;
            collecting = false;
            continue;
        }
        if s.contains("ALERT_Level and ALERT_Type")
            || s.starts_with("Validation Response Form")
            || s.starts_with("Validation Reply Form")
            || s.starts_with("_vrf_")
        {
            summ = true;
            collecting = false;
            continue;
        }
        if re!(r"(?i)\bno alerts?\s+(?:were |have been )?(?:generated|found|reported|detected)")
            .is_match(s)
        {
            zero = true;
            continue;
        }
        if summ {
            continue;
        }
        if let Some(m) =
            re!(r"(?i)^(?:\*+\s*)?([A-Z0-9]+(?:_\d{2,3})?)_ALERT_(\d+)_([ABCG])\b(.*)").captures(s)
        {
            let code = normalize_code(&m[1]);
            let level = m[3].to_ascii_uppercase().chars().next().unwrap();
            let mut f = Finding::new(level, &code, m[4].trim());
            if publication {
                f.section = "publication".into()
            }
            f.source = engine.into();
            f.kind = m[2].into();
            f.line = Some(i + 1);
            f.update_signature();
            r.findings.push(f);
            collecting = true;
            continue;
        }
        if re!(r"(?i)^[A-Z0-9_]+_ALERT_").is_match(s) {
            bail!("unrecognized alert signature at line {}", i + 1)
        }
        if s.starts_with('#')
            || s.starts_with("Alert level")
            || s.starts_with("ALERT level")
            || s.starts_with("====")
            || s.starts_with("----")
        {
            collecting = false;
            continue;
        }
        if collecting
            && !s.is_empty()
            && let Some(f) = r.findings.last_mut()
        {
            f.details.push(s.to_string());
        }
    }
    ensure!(
        !r.findings.is_empty()
            || !totals.is_empty()
            || zero
            || (!docs.is_empty() && summ)
            || (is_platon && summ && raw.contains("Satisf")),
        "no alert records or explicit zero-alert summary in {file}"
    );
    check_totals(&mut r, start, &totals, &types)?;
    docs.push(r);
    if docs.len() == 1 && docs[0].block.is_empty() && html {
        let mut candidates = std::collections::BTreeSet::new();
        let mut reflection = std::collections::BTreeSet::new();
        let mut untyped = std::collections::BTreeSet::new();
        // A structural CIF may itself be named data_global while the
        // separately deposited FCF uses data_I. Match each download link
        // to its own declaration before discarding a global metadata block.
        for c in re!(r"(?i)Contains datablocks?\s+([^<\r\n]{1,256})").captures_iter(body) {
            let pos = c.get(0).unwrap().start();
            let link = body[..pos].rsplit_once("<a ").map(|(_, s)| s).unwrap_or("");
            let rows = if link.len() < 1500 && link.to_ascii_lowercase().contains(".cif<") {
                &mut candidates
            } else if link.len() < 1500 && re!(r"(?i)\.(?:fcf|hkl)<").is_match(link) {
                &mut reflection
            } else {
                &mut untyped
            };
            for name in c[1].split([',', ' ']).filter(|k| !k.is_empty()) {
                rows.insert(name.trim_start_matches("data_").to_string());
            }
        }
        if candidates.is_empty() {
            candidates = untyped
        }
        if candidates.len() > 1 {
            candidates.retain(|v| !v.eq_ignore_ascii_case("global"))
        }
        if candidates.len() == 1 {
            docs[0].block = candidates.into_iter().next().unwrap()
        }
        if reflection.len() == 1 {
            docs[0].info("reflection_block", reflection.into_iter().next().unwrap())
        }
    }
    let total: usize = docs.iter().map(|r| r.findings.len()).sum();
    ensure!(total <= 250_000, "excessive number of alerts");
    // Identify the article using its own metadata. Citations in the text,
    // author responses and help URLs can refer to other structures.
    if let Some(doi)=re!(r#"(?i)(?:name=["'](?:dc\.identifier|prism\.doi|citation_doi)["']\s+content=["'](?:doi:|https?://(?:dx\.)?doi\.org/)?|(?:^|\n)DOI\s*[:=]\s*)(10\.\d{4,9}/[A-Za-z\d._/-]+)"#).captures(body){
        for r in &mut docs{r.info("doi",doi[1].trim_end_matches('.'))}
    }
    Ok(Document::new(docs))
}
fn check_totals(
    r: &mut Report,
    start: usize,
    totals: &BTreeMap<char, usize>,
    types: &BTreeMap<String, usize>,
) -> Result<()> {
    r.finish();
    for (&k, &v) in totals {
        let parsed = r.findings[start..].iter().filter(|f| f.level == k).count();
        ensure!(
            parsed == v,
            "{}: {k} summary reports {v} but parsed {parsed}",
            r.file
        );
    }
    for (k, &v) in types {
        let n = r.findings[start..].iter().filter(|f| f.kind == *k).count();
        ensure!(
            v == n,
            "{}: type {k} summary reports {v} but parsed {n}",
            r.file
        );
    }
    if totals.is_empty() {
        r.info("summary_check", "no level totals")
    } else {
        r.info("summary_check", "consistent")
    }
    for f in &mut r.findings[start..] {
        if !matches!(
            f.code.as_str(),
            "PLAT910"
                | "PLAT911"
                | "PLAT912"
                | "PLAT913"
                | "PLAT918"
                | "PLAT919"
                | "PLAT933"
                | "PLAT934"
        ) {
            continue;
        }
        let indices: Vec<[i32; 3]> = f
            .details
            .iter()
            .flat_map(|x| {
                re!(r"(?:^|\s|\()\s*([-+]?\d+)\s+([-+]?\d+)\s+([-+]?\d+)\s*(?:\)|,|$)")
                    .captures_iter(x)
            })
            .filter_map(|m| Some([m[1].parse().ok()?, m[2].parse().ok()?, m[3].parse().ok()?]))
            .collect();
        if !indices.is_empty() {
            f.evidence = json!({"hkl":indices})
        }
    }
    Ok(())
}
pub fn score(tp: usize, fp: usize, fn_: usize) -> Value {
    let div = |a: usize, b: usize| {
        if b == 0 {
            None
        } else {
            Some(a as f64 / b as f64)
        }
    };
    json!({"tp":tp,"fp":fp,"fn":fn_,"precision":div(tp,tp+fp),"recall":div(tp,tp+fn_),"f1":div(2*tp,2*tp+fp+fn_)})
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn repeat() {
        let a = import(
            "a",
            "242_ALERT_2_C Low C6 Check\n242_ALERT_2_C Low C2 Check\n2 ALERT_Level_C = check",
        )
        .unwrap();
        let b = import(
            "b",
            "<pre><a>PLAT242_ALERT_2_C</a> Low C2 Check\nPLAT242_ALERT_2_B Low C6 Check</pre>",
        )
        .unwrap();
        let diff = compare(&a.reports[0], &b.reports[0]);
        assert_eq!(diff["code"]["tp"], 2);
        assert_eq!(diff["severity"]["tp"], 1);
        assert_eq!(diff["entries"][0]["reference"], 2)
    }
    #[test]
    fn two_iucr_sections() {
        let text = "<pre>PLAT234_ALERT_4_C C1 -- C2\n0 ALERT level A\n1 ALERT level C\n1 ALERT type 4\n<hr>checkCIF publication errors<hr>\nPUBL024_ALERT_1_A Review authors\n1 ALERT level A\n0 ALERT level G</pre>";
        let d = import("report", text).unwrap();
        assert_eq!(d.reports.len(), 1);
        let r = &d.reports[0];
        assert_eq!(r.findings[1].section, "publication");
        assert_eq!(r.counts[&'C'], 1);
        assert_eq!(r.counts[&'A'], 1);
        assert!(import("bad", &text.replace("0 ALERT level A", "1 ALERT level A")).is_err());
        assert!(import("bad", &text.replace("1 ALERT level A", "0 ALERT level A")).is_err());
    }
    #[test]
    fn structure_and_reflection_can_use_different_names() {
        let d = import(
            "page",
            r#"<html><a href="model.cif">model.cif</a>Contains datablock global</p>
        <a href="model.hkl">model.hkl</a>Contains datablock I</p>
        <h3>checkCIF/PLATON results</h3><pre>No alerts found</pre></html>"#,
        )
        .unwrap();
        assert_eq!(d.reports[0].block, "global");
        assert_eq!(d.reports[0].info["reflection_block"], "I");
    }
    #[test]
    fn corrupt() {
        assert!(import("x", "no data").is_err());
        assert!(import("x", "PLAT123_ALERT_2_C x\n2 ALERT level C").is_err());
    }
}

#[cfg(test)]
mod reconciliation {
    use super::*;
    fn report(s: &str) -> Report {
        import("in", s).unwrap().reports.pop().unwrap()
    }
    #[test]
    fn precision_and_pairs() {
        let a = report(
            "230_ALERT_2_C O9 -- C2 6.549 s.u.\n230_ALERT_2_C C2 -- O9 8.2 s.u.\n793_ALERT_4_G Chirality at F1 R\n794_ALERT_4_G Valence for Cu1 (II) -1.20 Note\n220_ALERT_2_C C Ueq(max)/Ueq(min) 4.8\n342_ALERT_3_C Mean C-C bond precision 0.01303 A",
        );
        let b = report(
            "230_ALERT_2_C Test O9--C2 8.2 su\n230_ALERT_2_C Test C2--O9 6.5 su\n793_ALERT_4_G Model chirality at F1 S Verify\n794_ALERT_4_G Valence for Cu1 (II) -1.32 Note\n220_ALERT_2_C NonSolvent Resd 1 C Ueq(max)/Ueq(min) Range 4.8 Ratio\n342_ALERT_3_C Low Bond Precision on C-C Bonds (x 1000) Ang ... 13",
        );
        let c = compare(&a, &b);
        let e = &c["entries"];
        assert_eq!(c["identified"]["tp"], 6);
        assert_eq!(e[0]["reference"], 2);
        assert_eq!(e[1]["reference"], 1);
        assert_eq!(e[2]["changes"][0], "hand");
        assert_eq!(e[3]["quantity"]["actual"], -1.2);
        assert_eq!(e[4]["actual_object"], "C");
        assert_eq!(c["quantities"]["comparable"], 5);
        assert_eq!(c["quantities"]["outside_rounding"], 1);
        assert_eq!(c["differences"], 2);
    }
    #[test]
    fn hkl_multiplicity_orbits_and_omits() {
        let a = report(
            "# SpaceGroup from Symmetry P 21/c Hall: -P 2ybc\n911_ALERT_3_C 2 missing reflections\n  1 2 3, 4 5 6,\n933_ALERT_3_G 2 omitted\n  -1 2 3, -1 2 3,\n910_ALERT_3_G 5 missing\n  1 2 3,  4 5 6,",
        );
        let b = report(
            "911_ALERT_3_C Missing 0.600 2 Report\n -1 2 -3, -4 -5 -6,\n933_ALERT_3_G OMIT 2 Note\n -1 2 3, 1 -2 -3,\n910_ALERT_3_G Missing Below Theta(Min)[Deg]= 2.92 Note\n -1 2 -3,",
        );
        let c = compare(&a, &b);
        let e = &c["entries"];
        assert_eq!(e[0]["reflections"]["matches"], 2);
        assert_eq!(e[0]["reflections"]["literal_matches"], 0);
        assert_eq!(e[1]["reflections"]["matches"], 1);
        assert_eq!(e[1]["reflections"]["actual_only"], 1);
        assert_eq!(e[1]["changes"][0], "listed_hkl");
        assert!(e[2]["quantity"].is_null());
        assert_eq!(e[2]["changes"][0], "partial_list");
        assert_eq!(c["differences"], 1);
    }
}
