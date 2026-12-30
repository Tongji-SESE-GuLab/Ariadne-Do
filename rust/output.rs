//! All presentation formats consume the same document and alert occurrences.
use crate::{files, formats, options::Args, report::*};
use anyhow::{Context, Result, bail, ensure};
use serde_json::{Value, json};
use std::{
    borrow::Cow,
    collections::{BTreeMap, BTreeSet},
    fmt::Write,
    path::{Path, PathBuf},
};

mod comparison;
fn escape(s: &str) -> Cow<'_, str> {
    html_escape::encode_text(s)
}
fn attr(s: &str) -> Cow<'_, str> {
    html_escape::encode_double_quoted_attribute(s)
}
pub fn num(v: f64) -> String {
    if v == 0. {
        return "0".into();
    }
    if v.abs() < 1e-5 || v.abs() >= 1e9 {
        return format!("{v:.5e}");
    }
    let t = format!("{v:.7}");
    t.trim_end_matches('0').trim_end_matches('.').to_string()
}
pub fn brief(v: &Value) -> String {
    match v {
        Value::String(s) => clean(s),
        Value::Number(n) => n.as_f64().map(num).unwrap_or_default(),
        Value::Null => "—".into(),
        _ => v.to_string(),
    }
}
pub fn source(r: &Report) -> &str {
    match r.info.get("engine").map(String::as_str).unwrap_or("") {
        "rust" => "Rust · Ariadne Do",
        "platon" => "PLATON · local",
        "checkcif-import" => "checkCIF · imported",
        "checkcif-online" => "checkCIF · IUCr",
        "alert-text" => "Alert text",
        e => e,
    }
}
pub fn counts(r: &Report) -> String {
    LEVELS
        .iter()
        .map(|k| format!("{k} {}", r.counts.get(k).unwrap_or(&0)))
        .collect::<Vec<_>>()
        .join("   ")
}
fn sections(r: &Report) -> String {
    r.data
        .iter()
        .filter(|(k, _)| !matches!(k.as_str(), "content" | "reference" | "comparison"))
        .map(|(k, v)| match v {
            Value::Array(a) => format!("{k}[{}]", a.len()),
            _ => k.clone(),
        })
        .collect::<Vec<_>>()
        .join("  ")
}
fn plain(d: &Document, markdown: bool, full: bool) -> Result<String> {
    let mut text = String::new();
    let p = if markdown { "## " } else { "" };
    writeln!(
        text,
        "{}Ariadne Do   {}\n",
        if markdown { "# " } else { "" },
        VERSION
    )?;
    for r in &d.reports {
        let path = clean(&r.file);
        let block = clean(&r.block);
        writeln!(text, "{p}{path}  {block}  ·  {}\n", clean(source(r)))?;
        writeln!(text, "{}\n", counts(r))?;
        for (k, v) in &r.info {
            if !matches!(k.as_str(), "engine") {
                writeln!(
                    text,
                    "{}{}  {}",
                    if markdown { "- " } else { "  " },
                    clean(k),
                    clean(v)
                )?
            }
        }
        if r.info.get("command").is_some_and(|c| c == "review") {
            if let Some(v) = r.data.get("triage") {
                writeln!(
                    text,
                    "\n{p}Review   {} groups · {} A/B",
                    brief(&v["groups"]),
                    brief(&v["high_priority"])
                )?;
                if let Some(w) = v.get("work_residuals") {
                    writeln!(
                        text,
                        "Work residuals   n = {}   RMS(z) = {}   MAD σ = {}   {}",
                        brief(&w["n"]),
                        brief(&w["rms_z"]),
                        brief(&w["mad_sigma"]),
                        brief(&w["screen"])
                    )?;
                }
                for g in r
                    .data
                    .get("review_groups")
                    .and_then(Value::as_array)
                    .into_iter()
                    .flatten()
                {
                    writeln!(
                        text,
                        "- {}  {} × {}   #{} {}   {}",
                        brief(&g["level"]),
                        brief(&g["count"]),
                        brief(&g["title"]),
                        brief(&g["example"]["ordinal"]),
                        brief(&g["example"]["code"]),
                        brief(&g["inspect"])
                    )?;
                }
            }
        }
        if let Some(c) = r.data.get("cell") {
            writeln!(text, "  cell  {c}")?
        }
        if !r.metrics.is_empty() {
            if markdown {
                text.push_str("\n|Metric|Value|\n|---|---:|\n")
            }
            for (k, &v) in &r.metrics {
                if markdown {
                    writeln!(text, "|{}|{}|", clean(k), num(v))?
                } else {
                    writeln!(text, "  {:<33} {}", clean(k), num(v))?
                }
            }
        }
        if !r.findings.is_empty() {
            writeln!(text, "\n{p}Alerts\n")?
        }
        for (i, f) in r.findings.iter().enumerate() {
            writeln!(
                text,
                "{}{:>3}  {}  {:<20}  {}",
                if markdown { "- " } else { "" },
                i + 1,
                f.level,
                clean(f.label()),
                clean(&f.message)
            )?;
            if f.source == "rust"
                && let Some(line) = f.line
            {
                writeln!(text, "       CIF line {line}")?
            }
            for s in &f.details {
                writeln!(text, "       {}", clean(s))?
            }
            if !f.author_response.is_empty() {
                writeln!(
                    text,
                    "       Author response  {}",
                    clean(&f.author_response)
                )?
            }
            if !f.evidence.is_null() && full {
                writeln!(text, "       {}", f.evidence)?
            }
        }
        if let Some(c) = r.data.get("comparison") {
            comparison::plain(&mut text, c, markdown, full)?
        }
        if let Some(xs) = r.data.get("ariadne_diagnostics").and_then(Value::as_array) {
            writeln!(text, "\n{p}Ariadne diagnostics\n")?;
            for x in xs {
                writeln!(
                    text,
                    "  {}  {}   {}",
                    brief(&x["level"]),
                    brief(&x["id"]),
                    clean(x["message"].as_str().unwrap_or(""))
                )?
            }
        }
        for note in &r.notes {
            writeln!(text, "\n  · {}", clean(note))?
        }
        if !r.data.is_empty() {
            writeln!(text, "\n{p}Data   {}\n", sections(r))?;
            let cmd = r.info.get("command").map(String::as_str).unwrap_or("");
            for (k, v) in &r.data {
                if matches!(
                    k.as_str(),
                    "reference"
                        | "comparison"
                        | "native_findings"
                        | "content"
                        | "cell"
                        | "ariadne_diagnostics"
                ) {
                    continue;
                }
                let show = matches!(
                    cmd,
                    "inspect"
                        | "evidence"
                        | "compare-fits"
                        | "measure"
                        | "plane"
                        | "fit"
                        | "line"
                        | "centroid"
                        | "ring"
                        | "catalog"
                        | "doctor"
                        | "reduce"
                ) || matches!(
                    k.as_str(),
                    "calculation"
                        | "twins"
                        | "invocation"
                        | "experiment"
                        | "reduction"
                        | "merging"
                        | "voids"
                        | "transmission"
                        | "twin_fits"
                        | "twin_laws"
                        | "inversion_candidates"
                        | "additional_symmetry"
                        | "supergroups"
                        | "projection"
                        | "space_group_candidates"
                        | "resolution_shells"
                        | "geometry"
                        | "tls"
                        | "cell_parameters"
                );
                if !show && (!(full || markdown) || cmd == "tui") {
                    continue;
                }
                let copy = match v {
                    Value::Array(items) if items.len() > 16 && !markdown => {
                        Value::Array(items[..16].to_vec())
                    }
                    _ => v.clone(),
                };
                let val = serde_json::to_string_pretty(&copy)?;
                if markdown {
                    writeln!(text, "### {}\n\n```json\n{val}\n```\n", clean(k))?
                } else {
                    writeln!(text, "  {}", clean(k))?;
                    if let Some(rows) = copy.as_array() {
                        for row in rows {
                            writeln!(text, "    {}", brief(row))?
                        }
                    } else {
                        writeln!(text, "{val}")?
                    }
                    if v.as_array().is_some_and(|items| items.len() > 16) {
                        writeln!(
                            text,
                            "    … {} more rows available with --json or --table {}",
                            v.as_array().unwrap().len() - 16,
                            k
                        )?
                    }
                }
            }
        }
        text.push('\n');
    }
    Ok(text)
}
fn csv_field(s: &str) -> String {
    let mut b = s.to_string();
    if s.trim_start().starts_with(['=', '+', '-', '@']) && s.parse::<f64>().is_err() {
        b.insert(0, '\'')
    }
    format!("\"{}\"", b.replace('"', "\"\""))
}
fn csv_row(out: &mut String, fields: impl IntoIterator<Item = String>) {
    out.push_str(
        &fields
            .into_iter()
            .map(|v| csv_field(&v))
            .collect::<Vec<_>>()
            .join(","),
    );
    out.push_str("\r\n")
}
fn csv(d: &Document, table: Option<&str>) -> Result<String> {
    let mut s = String::new();
    if table == Some("comparison") {
        return comparison::csv(d);
    }
    if let Some(k) = table {
        let mut fields = BTreeSet::new();
        let mut items = Vec::new();
        for r in &d.reports {
            let value = r.data.get(k);
            let rows = value
                .and_then(Value::as_array)
                .with_context(|| format!("no array named {k} in {}", r.file))?;
            for row in rows {
                if let Some(obj) = row.as_object() {
                    fields.extend(obj.keys().cloned())
                } else {
                    fields.insert("value".into());
                }
                items.push((&r.file, &r.block, row))
            }
        }
        csv_row(
            &mut s,
            ["file".to_string(), "block".to_string()]
                .into_iter()
                .chain(fields.iter().cloned()),
        );
        for (file, block, row) in items {
            csv_row(
                &mut s,
                [file.clone(), block.clone()]
                    .into_iter()
                    .chain(fields.iter().map(|name| {
                        if !row.is_object() {
                            brief(row)
                        } else {
                            brief(&row[name])
                        }
                    })),
            )
        }
        return Ok(s);
    }
    csv_row(
        &mut s,
        [
            "file",
            "block",
            "occurrence",
            "source",
            "signature",
            "code",
            "type",
            "level",
            "subject",
            "message",
            "details",
            "author_response",
            "evidence",
            "section",
            "object",
            "line",
            "metric",
            "unit",
            "value",
            "half_step",
        ]
        .map(String::from),
    );
    for r in &d.reports {
        for (i, f) in r.findings.iter().enumerate() {
            csv_row(
                &mut s,
                [
                    r.file.clone(),
                    r.block.clone(),
                    (i + 1).to_string(),
                    f.source.clone(),
                    f.signature.clone(),
                    f.code.clone(),
                    f.kind.clone(),
                    f.level.to_string(),
                    f.subject.clone(),
                    f.message.clone(),
                    f.details.join("\n"),
                    f.author_response.clone(),
                    if f.evidence.is_null() {
                        String::new()
                    } else {
                        f.evidence.to_string()
                    },
                    if f.section.is_empty() {
                        "structure".into()
                    } else {
                        f.section.clone()
                    },
                    f.object.clone(),
                    f.line.map(|x| x.to_string()).unwrap_or_default(),
                    f.quantity
                        .as_ref()
                        .map(|v| v.metric.clone())
                        .unwrap_or_default(),
                    f.quantity
                        .as_ref()
                        .map(|v| v.unit.clone())
                        .unwrap_or_default(),
                    f.quantity
                        .as_ref()
                        .map(|v| v.value.to_string())
                        .unwrap_or_default(),
                    f.quantity
                        .as_ref()
                        .map(|v| v.half_step.to_string())
                        .unwrap_or_default(),
                ],
            )
        }
    }
    Ok(s)
}
fn block_name(r: &Report) -> String {
    if r.block.is_empty() {
        formats::name(&files::base_name(&r.file))
    } else {
        formats::name(&r.block)
    }
}
fn field(r: &Report, f: &Finding) -> String {
    let scope = if f.section == "publication" || f.code.starts_with("PUBL") {
        "GLOBAL".into()
    } else {
        block_name(r)
    };
    format!("_vrf_{}_{}", formats::name(&f.code), scope)
}
fn vrf_text(s: &str) -> String {
    s.replace("\r\n", "\n")
        .replace('\r', "\n")
        .lines()
        .map(|l| {
            if l.starts_with(';') {
                format!(" {l}")
            } else {
                l.to_owned()
            }
        })
        .collect::<Vec<_>>()
        .join("\n")
}
fn groups<'a>(r: &'a Report, levels: &str) -> Vec<(String, Vec<&'a Finding>)> {
    let mut out = Vec::<(String, Vec<&Finding>)>::new();
    let mut ids = BTreeMap::new();
    for f in &r.findings {
        if !levels.contains(f.level) || f.code.contains('.') || f.code.is_empty() {
            continue;
        }
        let k = field(r, f);
        let i = *ids.entry(k.clone()).or_insert_with(|| {
            out.push((k, Vec::new()));
            out.len() - 1
        });
        out[i].1.push(f)
    }
    out
}
pub fn apply_responses(d: &mut Document, filename: &str, levels: &str) -> Result<()> {
    let values: BTreeMap<String, Value> = serde_json::from_str(&files::read(filename)?)?;
    let mut used = BTreeSet::new();
    let mut assigned = BTreeSet::new();
    for r in &mut d.reports {
        let mut counts = BTreeMap::new();
        let mut indices = BTreeMap::new();
        for (k, list) in groups(r, levels) {
            if values.contains_key(&k) {
                ensure!(
                    assigned.insert(k.clone()),
                    "ambiguous response field {k}. Apply responses to each report separately"
                )
            }
            counts.insert(k, list.len());
        }
        for i in 0..r.findings.len() {
            let f = &r.findings[i];
            if !levels.contains(f.level) {
                continue;
            }
            let key = field(r, f);
            if let Some(v) = values.get(&key) {
                let id = indices.entry(key.clone()).or_insert(0usize);
                let t = if let Some(a) = v.as_array() {
                    ensure!(
                        Some(&a.len()) == counts.get(&key),
                        "response count mismatch for {key}"
                    );
                    a[*id].as_str().context("response must be a string")?
                } else {
                    ensure!(
                        counts.get(&key) == Some(&1),
                        "provide one response per occurrence as a JSON array for {key}"
                    );
                    v.as_str().context("response must be a string")?
                };
                r.findings[i].author_response = t.to_string();
                *id += 1;
                used.insert(key);
            }
        }
    }
    for key in values.keys() {
        ensure!(used.contains(key), "unused response field {key}")
    }
    Ok(())
}
fn vrf(d: &Document, levels: &str, template: bool) -> Result<String> {
    let mut out = String::new();
    let mut mapping = BTreeMap::new();
    let mut names = BTreeSet::new();
    for r in &d.reports {
        let b = block_name(r);
        ensure!(
            names.insert(b.to_ascii_lowercase()),
            "repeated block {b}. Export each report separately"
        );
        writeln!(out, "data_{b}\n# Validation Reply Form\n")?;
        for (k, list) in groups(r, levels) {
            writeln!(out, "{k}\n;")?;
            for f in &list {
                writeln!(out, "PROBLEM: {}", vrf_text(&f.message))?;
                for detail in &f.details {
                    writeln!(out, "{}", vrf_text(detail))?
                }
                writeln!(
                    out,
                    "RESPONSE: {}",
                    if f.author_response.trim().is_empty() {
                        "...".into()
                    } else {
                        vrf_text(&f.author_response)
                    }
                )?
            }
            ensure!(
                !mapping.contains_key(&k),
                "duplicate response field {k}. Export each report separately"
            );
            mapping.insert(
                k,
                if list.len() == 1 {
                    json!(list[0].author_response)
                } else {
                    json!(
                        list.into_iter()
                            .map(|f| &f.author_response)
                            .collect::<Vec<_>>()
                    )
                },
            );
            out.push_str(";\n\n");
        }
    }
    if template {
        return Ok(serde_json::to_string_pretty(&mapping)? + "\n");
    }
    crate::cif::parse(&out).context("checking generated reply form")?;
    Ok(out)
}

fn value_table(v: &Value) -> Result<String> {
    let mut html = String::new();
    if let Some(rows) = v.as_array()
        && rows.iter().all(Value::is_object)
    {
        let keys: BTreeSet<_> = rows
            .iter()
            .take(100)
            .flat_map(|v| v.as_object().unwrap().keys())
            .collect();
        html.push_str("<div class='scroll'><table><thead><tr>");
        for key in &keys {
            write!(html, "<th>{}</th>", escape(key))?
        }
        html.push_str("</tr></thead><tbody>");
        for row in rows.iter().take(100) {
            html.push_str("<tr>");
            for &k in &keys {
                write!(html, "<td><code>{}</code></td>", escape(&brief(&row[k])))?
            }
            html.push_str("</tr>")
        }
        html.push_str("</tbody></table></div>");
        if rows.len() > 100 {
            write!(
                html,
                "<small>前 100 行 · 完整 {} 行见 JSON</small>",
                rows.len()
            )?
        }
    } else {
        let val = if let Some(a) = v.as_array()
            && a.len() > 100
        {
            Value::Array(a[..100].to_vec())
        } else {
            v.clone()
        };
        write!(
            html,
            "<pre class='evidence'>{}</pre>",
            escape(&serde_json::to_string_pretty(&val)?)
        )?
    }
    Ok(html)
}

// The fit status and the residual evidence are deliberately independent.
// Never infer review success solely from an optimizer stop condition.
fn fit_summary(out: &mut String, r: &Report) -> Result<()> {
    let Some(d) = r
        .data
        .get("decision")
        .filter(|d| d["schema"] == "ariadne.job/1")
    else {
        return Ok(());
    };
    let diag = r.data.get("diagnostics").unwrap_or(&Value::Null);
    let status = if d["converged"] == true {
        "已收敛"
    } else {
        "需检查收敛性"
    };
    let review = if d["review"] == "inspect" {
        "需复核"
    } else {
        "已完成数值检查"
    };
    write!(
        out,
        "<section class='joint'><div class='flex'><h3 class='fill'>精修结果 · {status}</h3><small>{} · {review}</small></div><dl>",
        escape(&brief(&d["backend"]))
    )?;
    for (key, title) in [
        ("rank", "Jacobian 秩"),
        ("parameters", "参数数"),
        ("converged_starts", "收敛起点"),
        ("R1_gt", "R1 · I &gt; 2σ(I)"),
        ("wR2_sigma", "wR2 · σ(I)"),
        ("GooF_sigma", "GooF · σ(I)"),
    ] {
        if !d[key].is_null() {
            write!(
                out,
                "<div><dt>{title}</dt><dd>{}</dd></div>",
                escape(&brief(&d[key]))
            )?
        }
    }
    out.push_str("</dl>");
    if let Some(w) = d.get("weighting").filter(|w| w.is_object()) {
        write!(
            out,
            "<p class='review'>固定权重迭代 · {} 轮　a = {}，b = {}（{}）　wR2 = {}　GooF = {}</p>",
            escape(&brief(&w["cycles"])),
            escape(&brief(&w["a"])),
            escape(&brief(&w["b"])),
            if w["units"] == "absolute" {
                "绝对强度尺度"
            } else {
                "观测强度尺度"
            },
            escape(&brief(&w["wR2"])),
            escape(&brief(&w["GooF"]))
        )?;
    }
    if let Some(h) = d.get("hydrogen").filter(|h| h.is_object()) {
        write!(
            out,
            "<p class='review'>补建氢原子　{}　处理方式　{}　待复核　{} 项</p>",
            escape(&brief(&h["added"])),
            escape(&brief(&h["mode"])),
            h["review"].as_array().map_or(0, Vec::len)
        )?;
    }
    if d["restraint_count"].as_u64().unwrap_or(0) > 0 {
        write!(
            out,
            "<p class='review'>衍射数据矩阵秩　{}　附加约束残差　{} 个　最大绝对偏差　{} σ</p>",
            escape(&brief(&d["diffraction_rank"])),
            escape(&brief(&d["restraint_count"])),
            escape(&brief(&d["largest_restraint_z"]))
        )?;
    }
    if d["twin_model"]["generated_indices"] == true {
        write!(
            out,
            "<p class='review'>HKLF4 完全重叠模型　{}　共 {} 条实测强度。各晶畴指数由指定矩阵生成。</p>",
            escape(&brief(&d["twin_model"]["source"])),
            escape(&brief(&d["twin_model"]["observations"]))
        )?;
    }
    if let Some(fractions) = d["domain_fractions"].as_array() {
        out.push_str("<div class='scroll'><table><thead><tr><th>晶畴</th><th>比例</th><th>标准不确定度</th><th>跨起点极差</th><th>可辨识性</th></tr></thead><tbody>");
        for (i, f) in fractions.iter().enumerate() {
            let text = match d["fraction_status"][i].as_str() {
                Some("estimable") => "可估计",
                Some("fixed") => "固定",
                Some("boundary") => "位于边界",
                Some("unidentifiable") => "不可辨识",
                _ => "—",
            };
            write!(
                out,
                "<tr><td>{}</td><td>{}</td><td>{}</td><td>{}</td><td>{text}</td></tr>",
                i + 1,
                escape(&brief(f)),
                escape(&brief(&d["fraction_su"][i])),
                escape(&brief(&d["fraction_range_across_converged_starts"][i]))
            )?
        }
        out.push_str("</tbody></table></div>");
    }
    if let Some(flags) = d["review_flags"].as_array()
        && !flags.is_empty()
    {
        out.push_str("<p class='review'>复核项目　");
        let texts = flags
            .iter()
            .map(|x| match x.as_str().unwrap_or_default() {
                "review_sigma_residual_scale" => "检查观测标准差与残差量级",
                "review_empirical_residual_scale" => "检查经验权重下的残差量级",
                "review_A_B_alerts" => "逐条核对 A、B 级告警",
                "rank_deficient" => "检查秩亏与参数相关性",
                "fraction_not_estimable" => "检查晶畴比例的可辨识性",
                "start_failed" => "检查未收敛的起点",
                "start_dependence_above_3su" => "起点差异超过三个标准不确定度",
                "optimizer_unresolved" => "优化器未收敛",
                "validation_not_run" => "尚未执行结构检查",
                "review_shelx_translation" => "核对未采用的 SHELX 记录",
                "restraint_above_3su" => "检查偏离目标超过 3σ 的约束",
                "rank_supported_by_restraints" => "检查依赖化学条件才可辨识的参数",
                "hydrogen_assignment" => "复核氢位点与分子式",
                "postcheck_error" => "检查后验验证错误",
                x => x,
            })
            .collect::<Vec<_>>();
        write!(out, "{}</p>", escape(&texts.join(" · ")))?;
    }
    out.push_str("</section>");
    if diag["schema"] == "ariadne.residuals/1" {
        let a = &diag["all"];
        write!(
            out,
            "<section class='residuals'><h3>观测残差 · {} 组</h3><p class='muted'>z = (Iobs − Icalc) / σ(Iobs)　|z| ≥ 5 的观测有 {} 组。最大偏差在第 {} 组，z = {}。</p>",
            escape(&brief(&a["n"])),
            escape(&brief(&a["abs_z_ge_5"])),
            escape(&brief(&a["worst_group"])),
            escape(&brief(&a["worst_z"]))
        )?;
        if let Some(classes) = diag["by_domain"].as_array().filter(|v| v.len() > 1) {
            out.push_str("<div class='scroll'><table><thead><tr><th>观测类别</th><th>组数</th><th>平均 z</th><th>RMS(z)</th><th>χ² 占比</th></tr></thead><tbody>");
            for item in classes {
                let label = match item["class"].as_str().unwrap_or_default() {
                    "overlap" => "多组分重叠".to_string(),
                    s => format!(
                        "仅晶畴 {}",
                        s.trim_start_matches("domain_").trim_end_matches("_alone")
                    ),
                };
                let share = item["chi_squared_share"]
                    .as_f64()
                    .map_or("—".into(), |x| format!("{:.1}%", x * 100.));
                write!(
                    out,
                    "<tr><td>{}</td><td>{}</td><td>{:.3}</td><td>{:.3}</td><td>{share}</td></tr>",
                    escape(&label),
                    escape(&brief(&item["n"])),
                    item["mean_z"].as_f64().unwrap_or(0.),
                    item["rms_z"].as_f64().unwrap_or(0.)
                )?;
            }
            out.push_str("</tbody></table></div>");
        }
        for (k, label) in [
            ("by_resolution", "按分辨率分组"),
            ("by_signal", "按预测信噪比分组"),
        ] {
            if let Some(rows) = diag[k].as_array() {
                write!(
                    out,
                    "<details><summary>{label}</summary><div class='scroll'><table><thead><tr><th>{}</th><th>组数</th><th>RMS(z)</th><th>χ² 占比</th><th>最大偏差组</th></tr></thead><tbody>",
                    if k == "by_resolution" {
                        "d / Å"
                    } else {
                        "Icalc / σ(Iobs)"
                    }
                )?;
                for v in rows {
                    let range = if k == "by_resolution" {
                        format!(
                            "{:.3} – {:.3}",
                            v["d_min_A"].as_f64().unwrap_or(0.),
                            v["d_max_A"].as_f64().unwrap_or(0.)
                        )
                    } else {
                        brief(&v["Icalc_over_sigma"])
                    };
                    write!(
                        out,
                        "<tr><td>{}</td><td>{}</td><td>{:.3}</td><td>{:.2}%</td><td>{}</td></tr>",
                        escape(&range),
                        escape(&brief(&v["n"])),
                        v["rms_z"].as_f64().unwrap_or(0.),
                        v["chi_squared_share"].as_f64().unwrap_or(0.) * 100.,
                        escape(&brief(&v["worst_group"]))
                    )?;
                }
                out.push_str("</tbody></table></div></details>")
            }
        }
        out.push_str("</section>")
    }
    Ok(())
}

fn html(d: &Document, levels: &str) -> Result<String> {
    let mut out = String::from(include_str!("../assets/report.html"));
    for (i, r) in d.reports.iter().enumerate() {
        let title = if r.block.is_empty() {
            files::base_name(&r.file)
        } else {
            format!("data_{}", r.block)
        };
        let summary = [
            ("space_group", "空间群"),
            ("formula", "分子式"),
            ("doi", "DOI"),
            ("platon_version", "PLATON"),
            ("checkdef_version", "check.def"),
        ]
        .iter()
        .filter_map(|(k, t)| r.info.get(*k).map(|v| format!("{t}  {v}")))
        .collect::<Vec<_>>()
        .join("   ·   ");
        let filename = Path::new(&r.file)
            .file_name()
            .and_then(|s| s.to_str())
            .unwrap_or(&r.file);
        write!(
            out,
            "<article data-block=\"{}\"><section class='summary'><div class='fill'><div class='eyebrow'>{}</div><h2>{}</h2><div class='muted path'>{}</div><p>{}</p></div><div class='counts'>",
            attr(&block_name(r)),
            escape(source(r)),
            escape(&title),
            escape(filename),
            escape(&summary)
        )?;
        for l in LEVELS {
            write!(
                out,
                "<div class='total {l}'><small>{l}</small><strong>{}</strong></div>",
                r.counts.get(&l).unwrap_or(&0)
            )?
        }
        out.push_str("</div></section>");
        if let Some(groups) = r
            .data
            .get("review_groups")
            .and_then(Value::as_array)
            .filter(|g| g.len() > 0)
        {
            out.push_str("<section class='joint'><h3>优先复核</h3>");
            if let Some(w) = r.data.get("triage").and_then(|v| v.get("work_residuals")) {
                write!(
                    out,
                    "<p>工作集 {} 组观测　标准化残差 RMS {}　尺度化 MAD {}　|z| ≥ 5 的观测 {} 组</p>",
                    escape(&brief(&w["n"])),
                    escape(&brief(&w["rms_z"])),
                    escape(&brief(&w["mad_sigma"])),
                    escape(&brief(&w["abs_z_ge_5"]))
                )?;
            }
            for g in groups.iter().take(5) {
                write!(
                    out,
                    "<p><b>{}　{} × {}　{}　#{}</b>　{}</p>",
                    escape(&brief(&g["level"])),
                    escape(&brief(&g["title"])),
                    escape(&brief(&g["count"])),
                    escape(&brief(&g["example"]["code"])),
                    escape(&brief(&g["example"]["ordinal"])),
                    escape(&brief(&g["inspect"]))
                )?;
            }
            out.push_str("</section>");
        }
        if let Some(c) = r
            .data
            .get("reflection_counts")
            .filter(|c| c["inconsistent_deposit"] == true)
        {
            write!(
                out,
                "<section><h3>反射数复核</h3><p>CIF 第 {} 行记录 {} 条，当前精修使用 {} 条。</p>",
                escape(&brief(&c["cif_line"])),
                escape(&brief(&c["cif"])),
                escape(&brief(&c["work"]))
            )?;
            for row in c["res_R1"].as_array().into_iter().flatten() {
                write!(
                    out,
                    "<p>嵌入精修日志第 {} 行记录 {} 条。</p>",
                    escape(&brief(&row["line"])),
                    escape(&brief(&row["reflections"]))
                )?;
            }
            out.push_str("</section>");
        }
        if let Some(candidates) = r.data.get("inversion_candidates").and_then(Value::as_array) {
            out.push_str("<section><h3>反演中心与系统消光</h3>");
            for item in candidates.iter().take(8) {
                let test = &item["extinction_test"];
                write!(
                    out,
                    "<p><b>{}</b>　{} 个有序非氢位点　RMS {} Å　最大偏差 {} Å</p>",
                    escape(&brief(&item["group"])),
                    escape(&brief(&item["matched"])),
                    escape(&brief(&item["rms_A"])),
                    escape(&brief(&item["max_A"]))
                )?;
                write!(
                    out,
                    "<p>加到原分数坐标的原点变换　{}　位置容差 {} Å</p>",
                    escape(&brief(&item["origin_shift_add_to_input"])),
                    escape(&brief(&item["tolerance_A"]))
                )?;
                if test["new_absences_measured"].as_u64().unwrap_or(0) > 0 {
                    write!(
                        out,
                        "<p>候选空间群新增的消光条件涉及 {} 条实测反射，{} 条超过 3σ，{} 条超过 5σ。</p>",
                        escape(&brief(&test["new_absences_measured"])),
                        escape(&brief(&test["above_3sigma"])),
                        escape(&brief(&test["above_5sigma"]))
                    )?;
                    if test["above_5sigma"].as_u64().unwrap_or(0) > 0 {
                        write!(
                            out,
                            "<p>强反射与候选消光条件矛盾。请结合积分和双晶贡献复核。</p><details><summary>最强违反消光的反射</summary>{}</details>",
                            value_table(&test["strongest"])?
                        )?;
                    }
                }
            }
            out.push_str("</section>")
        }
        fit_summary(&mut out, r)?;
        if !r.metrics.is_empty() || r.data.contains_key("cell") {
            out.push_str("<section><h3>Crystal data</h3><dl>");
            if let Some(cell) = r
                .data
                .get("cell")
                .and_then(Value::as_array)
                .filter(|v| v.len() == 6)
            {
                for (label, vs) in [("a, b, c · Å", &cell[..3]), ("α, β, γ · °", &cell[3..])]
                {
                    write!(
                        out,
                        "<div><dt>{label}</dt><dd>{}</dd></div>",
                        escape(&vs.iter().map(brief).collect::<Vec<_>>().join("　"))
                    )?
                }
            }
            for k in [
                "volume_A3",
                "Z",
                "temperature_K",
                "wavelength_A",
                "R_int",
                "R1_gt",
                "wR_ref",
                "GoF",
                "fcf_R1_2sigma",
                "fcf_wR2",
                "fcf_GoF",
                "map_min",
                "map_max",
                "accessible_volume_A3",
                "solvent_electrons",
            ] {
                if r.data
                    .get("decision")
                    .is_some_and(|v| v["GooF_sigma"].is_number())
                    && matches!(k, "R1_gt" | "wR_ref" | "GoF")
                {
                    continue;
                }
                if let Some(&v) = r.metrics.get(k) {
                    let t = match k {
                        "volume_A3" => "V · Å³",
                        "temperature_K" => "T · K",
                        "wavelength_A" => "λ · Å",
                        "R_int" => "Rᵢₙₜ",
                        "R1_gt" => "R1 · CIF (gt)",
                        "wR_ref" => "wR2 · CIF",
                        "GoF" => "S · CIF",
                        "fcf_R1_2sigma" => "R1 · FCF (I > 2σ)",
                        "fcf_wR2" => "wR2 · FCF",
                        "fcf_GoF" => "S · FCF",
                        "map_min" => "Δρ min · e Å⁻³",
                        "map_max" => "Δρ max · e Å⁻³",
                        "accessible_volume_A3" => "Accessible volume · Å³",
                        "solvent_electrons" => "Solvent · e",
                        _ => k,
                    };
                    write!(out, "<div><dt>{t}</dt><dd>{}</dd></div>", num(v))?
                }
            }
            out.push_str("</dl></section>");
        }
        if let Some(rows) = r.data.get("symmetry_code_review").and_then(Value::as_array) {
            out.push_str("<section><h3>氢键对称码复核</h3><p>按 H···A、D···A 距离及 D–H···A 夹角筛选晶体学像。候选保留在报告中，原始 CIF 未改动。</p><div class='scroll'><table><thead><tr><th>CIF 行</th><th>D–H···A</th><th>原始码</th><th>候选像数</th><th>对称码 · H···A / Å · D···A / Å · 角度 / °</th></tr></thead><tbody>");
            for item in rows {
                let labels = item["labels"]
                    .as_array()
                    .into_iter()
                    .flatten()
                    .filter_map(Value::as_str)
                    .collect::<Vec<_>>()
                    .join(" · ");
                let hits = item["candidates"]
                    .as_array()
                    .into_iter()
                    .flatten()
                    .map(|h| {
                        format!(
                            "{} · {:.3} · {:.3} · {:.1}",
                            h["code"].as_str().unwrap_or(""),
                            h["HA_A"].as_f64().unwrap_or_default(),
                            h["DA_A"].as_f64().unwrap_or_default(),
                            h["DHA_deg"].as_f64().unwrap_or_default()
                        )
                    })
                    .collect::<Vec<_>>()
                    .join(" / ");
                let hits = match item["status"].as_str().unwrap_or_default() {
                    "inconsistent_geometry" => format!(
                        "表内几何不自洽。由两条边和夹角得到 D···A {:.3} Å，表中为 {:.3} Å",
                        item["closure"]["implied_DA_A"].as_f64().unwrap_or_default(),
                        item["reported"]["DA_A"].as_f64().unwrap_or_default()
                    ),
                    "no_fit" => "没有同时满足三项几何量的晶体学像".into(),
                    "check_donor" => "先核对 D–H 键和原子标识".into(),
                    "inferred_operator_order" => format!("{hits}（按推定操作顺序，需核对编号）"),
                    _ => hits,
                };
                write!(
                    out,
                    "<tr><td>{}</td><td>{}</td><td>{}</td><td>{}</td><td>{}</td></tr>",
                    escape(&brief(&item["cif_line"])),
                    escape(&labels),
                    escape(&brief(&item["input"])),
                    escape(&brief(&item["matching_images"])),
                    escape(&hits)
                )?
            }
            out.push_str("</tbody></table></div></section>")
        }
        if let Some(v) = r.data.get("comparison") {
            comparison::html(&mut out, r, v, i)?
        }
        out.push_str("<section><div class='flex'><h3 class='fill'>Alerts</h3><small class='visible-count interactive'></small></div>");
        if r.findings.is_empty() {
            out.push_str("<p class='muted'>No alerts in this result.</p>")
        }
        for (j, f) in r.findings.iter().enumerate() {
            let l = f.level;
            write!(
                out,
                "<div class='alert {l}' id='alert-{i}-{}' data-level='{l}'><span class='badge'>{l}</span><div><div class='flex'><code class='sig'>{}</code>",
                j + 1,
                escape(f.label())
            )?;
            if let Some(link) = crate::validation_index::link(&f.code) {
                write!(
                    out,
                    "<a href='{}' rel='noreferrer noopener' target='_blank' class='help-link'>IUCr 说明</a>",
                    attr(&link)
                )?
            }
            let object = if f.object.is_empty() {
                &f.subject
            } else {
                &f.object
            };
            if !object.is_empty() {
                write!(out, "<code class='subject'>{}</code>", escape(object))?
            }
            if f.section == "publication" {
                out.push_str("<small>投稿检查</small>")
            }
            write!(
                out,
                "<div class='fill'></div><small>#{} · {}</small></div><div class='message'>{}</div>",
                j + 1,
                escape(&f.source),
                escape(&f.message)
            )?;
            if f.source == "rust"
                && let Some(line) = f.line
            {
                write!(out, "<small class='muted'>CIF · 第 {line} 行</small>")?
            }
            if !f.details.is_empty() {
                write!(out, "<pre>{}</pre>", escape(&f.details.join("\n")))?
            }
            if crate::report::catalog().contains_key(f.code.as_str()) {
                let (topic, action) = crate::agent::review::guide(crate::agent::review::family(f));
                write!(
                    out,
                    "<details class='interactive'><summary>{} · 复核建议</summary><p>{}</p></details>",
                    escape(topic),
                    escape(action)
                )?
            }
            if !f.evidence.is_null() {
                write!(
                    out,
                    "<details><summary>计算依据</summary>{}</details>",
                    value_table(&f.evidence)?
                )?
            }
            if levels.contains(l) && !f.code.contains('.') && !f.code.is_empty() {
                write!(
                    out,
                    "<div role='textbox' aria-label='Response {}' contenteditable='plaintext-only' class='answer' data-index='{j}' data-report='{i}' data-field=\"{}\" data-placeholder='填写本条告警的答复'>{}</div>",
                    j + 1,
                    attr(&field(r, f)),
                    escape(&f.author_response)
                )?
            } else if !f.author_response.is_empty() {
                write!(
                    out,
                    "<div class='answer' data-index='{j}' data-report='{i}'>{}</div>",
                    escape(&f.author_response)
                )?
            }
            out.push_str("</div></div>");
        }
        if let Some(xs) = r.data.get("ariadne_diagnostics").and_then(Value::as_array) {
            out.push_str("<h3>Ariadne diagnostics</h3><ul>");
            for x in xs {
                write!(
                    out,
                    "<li><code>{} · {}</code>  {}</li>",
                    escape(x["level"].as_str().unwrap_or("")),
                    escape(x["id"].as_str().unwrap_or("")),
                    escape(x["message"].as_str().unwrap_or(""))
                )?
            }
            out.push_str("</ul>");
        }
        if !r.notes.is_empty() {
            out.push_str("<ul class='notes'>");
            for note in &r.notes {
                write!(out, "<li>{}</li>", escape(note))?
            }
            out.push_str("</ul>")
        }
        out.push_str("</section><section class='provenance'><h3>Data &amp; provenance</h3><details><summary>计算参数与来源</summary><dl>");
        for (k, v) in &r.info {
            write!(
                out,
                "<div><dt>{}</dt><dd>{}</dd></div>",
                escape(k),
                escape(v)
            )?
        }
        out.push_str("</dl></details>");
        if !r.metrics.is_empty() {
            out.push_str("<details><summary>全部指标</summary><dl>");
            for (k, &v) in &r.metrics {
                write!(out, "<div><dt>{}</dt><dd>{}</dd></div>", escape(k), num(v))?
            }
            out.push_str("</dl></details>");
        }
        for (k, v) in &r.data {
            if matches!(
                k.as_str(),
                "comparison"
                    | "reference"
                    | "native_findings"
                    | "content"
                    | "cell"
                    | "ariadne_diagnostics"
            ) {
                continue;
            }
            write!(
                out,
                "<details><summary>{}{}</summary>{}</details>",
                escape(k),
                v.as_array()
                    .map(|a| format!(" · {}", a.len()))
                    .unwrap_or_default(),
                value_table(v)?
            )?
        }
        out.push_str("</section></article>")
    }
    let body = serde_json::to_string(d)?
        .replace('<', "\\u003c")
        .replace('>', "\\u003e")
        .replace('&', "\\u0026");
    write!(
        out,
        "</main><footer>Ariadne Do {} · Crystal analysis &amp; validation</footer><script type=\"application/json\" id=\"ariadne-document\">{body}</script><script>{}</script></body></html>\n",
        VERSION,
        include_str!("../assets/report.js")
    )?;
    Ok(out)
}
pub fn chromium() -> Option<PathBuf> {
    if let Some(p) = std::env::var_os("ARIADNE_CHROME") {
        return Some(p.into());
    }
    for f in [
        "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
        "/Applications/Microsoft Edge.app/Contents/MacOS/Microsoft Edge",
    ] {
        if Path::new(f).is_file() {
            return Some(PathBuf::from(f));
        }
    }
    [
        "chromium",
        "chromium-browser",
        "google-chrome",
        "chrome",
        "msedge",
    ]
    .into_iter()
    .find_map(files::executable)
}
fn pdf(doc: &Document, a: &Args) -> Result<Vec<u8>> {
    let exe =
        chromium().context("set ARIADNE_CHROME to a local Chrome, Chromium or Edge executable")?;
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path().canonicalize()?;
    let page = dir.join("report.html");
    let path = dir.join("report.pdf");
    files::save(
        &page,
        if matches!(a.command.as_str(), "list" | "table") {
            crate::tables::render(doc, "html")?
        } else {
            html(doc, &a.vrf_levels)?
        },
    )?;
    let (ok, _, e) = files::run(
        std::process::Command::new(exe)
            .current_dir(&dir)
            .args([
                "--headless",
                "--no-first-run",
                "--no-default-browser-check",
                "--disable-background-networking",
                "--disable-sync",
                "--disable-extensions",
                "--no-pdf-header-footer",
            ])
            .arg(format!("--user-data-dir={}", dir.join("browser").display()))
            .arg(format!("--print-to-pdf={}", path.display()))
            .arg(&page),
        a.timeout,
    )?;
    ensure!(ok && path.is_file(), "PDF export failed. {e:.500}");
    let bytes = std::fs::read(&path)?;
    ensure!(
        bytes.starts_with(b"%PDF") && bytes.len() > 1500,
        "invalid PDF output"
    );
    Ok(bytes)
}
pub fn render(d: &Document, a: &Args, fmt: &str) -> Result<Vec<u8>> {
    if fmt == "pdf" {
        return pdf(d, a);
    }
    if a.command == "draw" && matches!(fmt, "html" | "htm" | "scene") {
        ensure!(
            d.reports.len() == 1,
            "select one dataset for a crystal viewer"
        );
        let content = d.reports[0]
            .data
            .get("content")
            .and_then(Value::as_str)
            .context("missing interactive scene")?;
        return Ok(content.as_bytes().to_vec());
    }
    if matches!(a.command.as_str(), "list" | "table") {
        if matches!(
            fmt,
            "html" | "htm" | "tex" | "latex" | "text" | "txt" | "plain" | "md" | "markdown"
        ) {
            return Ok(crate::tables::render(d, fmt)?.into_bytes());
        }
        if fmt == "csv" && a.table.is_none() {
            let item = a
                .items
                .as_deref()
                .and_then(crate::tables::item)
                .filter(|&k| k != "all")
                .context("choose one table with --items for CSV")?;
            return Ok(
                csv(d, Some(if item == "cell" { "cell_table" } else { item }))?.into_bytes(),
            );
        }
    }
    if fmt == "mtz" {
        ensure!(d.reports.len() == 1, "export one MTZ dataset at a time");
        return d.reports[0]
            .binary
            .clone()
            .context("use xprep to export MTZ");
    }
    let s = match fmt {
        "json" => {
            (if a.pretty {
                serde_json::to_string_pretty(d)?
            } else {
                serde_json::to_string(d)?
            }) + "\n"
        }
        "md" | "markdown" => plain(d, true, true)?,
        "text" | "txt" | "plain" => plain(d, false, a.full)?,
        "html" | "htm" => html(d, &a.vrf_levels)?,
        "responses" | "response-json" => vrf(d, &a.vrf_levels, true)?,
        "vrf" => vrf(d, &a.vrf_levels, false)?,
        "csv" if a.command == "absorption" && a.table.is_none() => csv(d, Some("transmission"))?,
        "csv"
            if !matches!(
                a.command.as_str(),
                "powder" | "xprep" | "contour" | "patterson"
            ) || a.table.is_some() =>
        {
            csv(d, a.table.as_deref())?
        }
        "ariadnexl" | "axl" | "svg" | "sca" | "xds" | "cif" | "ins" | "res" | "pdb" | "xyz"
        | "hkl" | "spf" | "csv" | "fcf" | "mol" | "sdf" => {
            ensure!(d.reports.len() == 1, "export one dataset at a time");
            d.reports[0]
                .data
                .get("content")
                .and_then(Value::as_str)
                .with_context(|| format!("no {fmt} output for this command"))?
                .to_string()
        }
        _ => bail!("unsupported output format {fmt}"),
    };
    Ok(s.into_bytes())
}
pub fn bundle(d: &Document, a: &Args, dir: &Path) -> Result<()> {
    let tmp = files::staging(dir)?;
    let mut list = vec![
        ("report.json", "json"),
        ("report.html", "html"),
        ("alerts.csv", "csv"),
        ("reply.cif", "vrf"),
        ("responses.json", "responses"),
    ];
    if d.reports.iter().all(|r| r.data.contains_key("comparison")) {
        let s = csv(d, Some("comparison"))?;
        files::save(&tmp.path().join("comparison.csv"), s)?
    }
    if a.pdf {
        list.push(("report.pdf", "pdf"))
    }
    let mut settings = a.clone();
    settings.table = None;
    for (file, fmt) in list {
        files::save(&tmp.path().join(file), render(d, &settings, fmt)?)?
    }
    files::publish(tmp, dir)
}
pub fn write_document(d: &Document, a: &Args) -> Result<()> {
    use std::io::Write as IoWrite;
    let failed = d.reports.iter().any(|r| r.error);
    let fmt = a.output_format();
    if failed && fmt != "json" {
        for r in d.reports.iter().filter(|r| r.error) {
            for f in r.findings.iter().filter(|f| f.id.ends_with("ERROR")) {
                eprintln!(
                    "{}  {}  {}",
                    clean(&r.file),
                    clean(&f.id),
                    clean(&f.message)
                )
            }
        }
        if a.output.is_some() || fmt != "text" || d.reports.len() == 1 {
            return Ok(());
        }
    }
    if !failed
        && let Some(dir) = &a.out_dir
        && matches!(
            a.command.as_str(),
            "report" | "read" | "compare" | "official"
        )
    {
        bundle(d, a, dir)?;
        if a.output.is_none() && !a.json && !a.pretty && a.format.is_none() {
            println!("Report bundle   {}", dir.display());
            return Ok(());
        }
    }
    let data = render(d, a, &fmt)?;
    if let Some(path) = &a.output
        && path != Path::new("-")
    {
        files::save(path, data)?
    } else {
        std::io::stdout().lock().write_all(&data)?
    }
    Ok(())
}
