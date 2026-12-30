//! Compact presentation shared by reports, audit tables and the terminal.
//! An occurrence number always indexes its own source, even when the
//! imported source supplies the alert list shown in the main report.
use super::*;

const MATCH: [(&str, &str); 6] = [
    ("code", "编号"),
    ("severity", "编号与等级"),
    ("typed", "编号、类型与等级"),
    ("subject", "含旧版对象字段"),
    ("object", "含原子、键或残基"),
    ("identified", "仅识别出对象的记录"),
];
fn changes(row: &Value, zh: bool) -> String {
    row["changes"]
        .as_array()
        .into_iter()
        .flatten()
        .filter_map(Value::as_str)
        .filter_map(|s| {
            if zh {
                Some(match s {
                    "actual_only" => "仅当前",
                    "reference_only" => "仅参考",
                    "level" => "等级",
                    "type" => "类型",
                    "object" => "对象",
                    "value" => "数值",
                    "section" => "章节",
                    "listed_hkl" => "反射",
                    "hand" => "手性",
                    "partial_list" => "反射清单不全",
                    "subject" if row["review"] == true => return None,
                    "text" if row["review"] == true => return None,
                    "subject" => "旧版字段",
                    "text" => "措辞",
                    _ => s,
                })
            } else {
                Some(s)
            }
        })
        .collect::<Vec<_>>()
        .join(if zh { "、" } else { ", " })
}
fn side(row: &Value, name: &str) -> String {
    let Some(i) = row[name].as_u64() else {
        return "—".into();
    };
    let mut p = format!(
        "#{i}  {} · {}",
        brief(&row[format!("{name}_level")]),
        brief(&row[format!("{name}_type")])
    );
    if let Some(s) = row[format!("{name}_object")]
        .as_str()
        .or_else(|| row[format!("{name}_subject")].as_str())
        .filter(|x| !x.is_empty())
    {
        p.push_str("  ");
        p.push_str(&clean(s))
    }
    if let Some(line) = row[format!("{name}_line")].as_u64() {
        p.push_str(&format!("  L{line}"))
    }
    p
}
fn measurement(row: &Value, zh: bool) -> String {
    let mut t = Vec::new();
    let q = &row["quantity"];
    if q.is_object() {
        let unit = match q["unit"].as_str() {
            Some("1" | "count" | "index") | None => String::new(),
            Some(s) => format!(" {s}"),
        };
        t.push(format!(
            "{} / {}{unit}  Δ {}",
            brief(&q["actual"]),
            brief(&q["reference"]),
            brief(&q["difference"])
        ));
    }
    let h = &row["reflections"];
    if h.is_object() {
        let full = if h["complete_lists"] == true {
            ""
        } else if zh {
            " · 已列出"
        } else {
            " · listed"
        };
        t.push(format!(
            "hkl  {} / {}{}  (+{} −{})",
            brief(&h["actual_listed"]),
            brief(&h["reference_listed"]),
            full,
            brief(&h["actual_only"]),
            brief(&h["reference_only"])
        ));
    }
    if let Some(hand) = row.get("chirality") {
        t.push(format!(
            "{} / {}",
            brief(&hand["actual"]),
            brief(&hand["reference"])
        ))
    }
    t.join("  ·  ")
}
fn review(row: &Value) -> bool {
    row["review"].as_bool().unwrap_or_else(|| {
        row["changes"]
            .as_array()
            .is_some_and(|c| c.iter().any(|x| x != "text"))
    })
}
fn message(r: &Report, row: &Value, name: &str) -> String {
    let Some(index) = row[name].as_u64().and_then(|v| v.checked_sub(1)) else {
        return String::new();
    };
    let i = index as usize;
    let val = if name == "reference" {
        r.data.get("reference").map(|v| &v["findings"])
    } else {
        r.data.get("native_findings")
    };
    let text = if let Some(v) = val {
        v[i]["message"].as_str().unwrap_or("")
    } else {
        r.findings.get(i).map_or("", |f| f.message.as_str())
    };
    clean(text)
}
fn sources(v: &Value) -> String {
    let f = v["reference_file"].as_str().unwrap_or("");
    let name = Path::new(f)
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or(f);
    format!(
        "{} / {}  ·  {}",
        brief(&v["actual_engine"]),
        brief(&v["reference_engine"]),
        name
    )
}
pub(super) fn plain(out: &mut String, c: &Value, markdown: bool, full: bool) -> Result<()> {
    writeln!(
        out,
        "\n{}Alert comparison   {}\n",
        if markdown { "## " } else { "" },
        clean(&sources(c))
    )?;
    for (key, _) in MATCH {
        let s = &c[key];
        if s.is_null() {
            continue;
        }
        writeln!(
            out,
            "  {key:<12}  TP {}   FP {}   FN {}   F1 {}",
            s["tp"],
            s["fp"],
            s["fn"],
            brief(&s["f1"])
        )?
    }
    let q = &c["quantities"];
    if q.is_object() {
        writeln!(
            out,
            "  Within rounding  {} / {}    Review  {}    Δ = actual − reference",
            q["within_rounding"], q["comparable"], c["differences"]
        )?;
    }
    for row in c["entries"].as_array().into_iter().flatten() {
        if !review(row) && !full {
            continue;
        }
        writeln!(
            out,
            "{}{}   {} / {}   {}  {}",
            if markdown { "- " } else { "  " },
            brief(&row["code"]),
            side(row, "actual"),
            side(row, "reference"),
            changes(row, false),
            measurement(row, false)
        )?;
    }
    Ok(())
}
fn pairs(out: &mut String, r: &Report, rows: &[&Value], id: usize, open: bool) -> Result<()> {
    if rows.is_empty() {
        return Ok(());
    }
    write!(
        out,
        "<table class='pairs'><colgroup><col style='width:19%'><col span='2' style='width:23%'><col style='width:35%'></colgroup><thead><tr><th>编号与差异</th><th>当前 · 等级 / 类型</th><th>参考 · 等级 / 类型</th><th>当前 / 参考　Δ 当前减参考</th></tr></thead><tbody>"
    )?;
    for &row in rows {
        let mut reason = changes(row, true);
        if reason.is_empty() {
            reason = "一致".into()
        }
        write!(
            out,
            "<tr><td><code>{}</code><small class='{}'>{}</small></td>",
            escape(&brief(&row["code"])),
            if open { "attention" } else { "" },
            escape(&reason)
        )?;
        for k in ["actual", "reference"] {
            let label = side(row, k);
            let target = if r.data.contains_key("native_findings") {
                "reference"
            } else {
                "actual"
            };
            if k == target
                && let Some(n) = row[k].as_u64()
            {
                write!(
                    out,
                    "<td><a href='#alert-{id}-{n}'><code>{}</code></a></td>",
                    escape(&label)
                )?
            } else {
                write!(out, "<td><code>{}</code></td>", escape(&label))?
            }
        }
        let summary = measurement(row, true);
        write!(out, "<td>{}", escape(&summary))?;
        for k in ["actual", "reference"] {
            let msg = message(r, row, k);
            if msg.is_empty() {
                continue;
            }
            let tag = if k == "actual" { "当前" } else { "参考" };
            if summary.is_empty() && (row["actual"].is_null() || row["reference"].is_null()) {
                write!(out, "<span>{}</span>", escape(&msg))?;
            } else {
                write!(
                    out,
                    "<details class='excerpt'><summary>{tag}原文</summary><span>{}</span></details>",
                    escape(&msg)
                )?
            }
        }
        if let Some(h) = row.get("reflections") {
            write!(
                out,
                "<details class='excerpt'><summary>指数匹配</summary><div>{} · {} / {}<br>仅当前　{}<br>仅参考　{}</div></details>",
                escape(&brief(&h["scope"])),
                escape(&brief(&h["literal_matches"])),
                escape(&brief(&h["matches"])),
                escape(&brief(&h["actual_only_examples"])),
                escape(&brief(&h["reference_only_examples"]))
            )?
        }
        out.push_str("</td></tr>")
    }
    out.push_str("</tbody></table>");
    Ok(())
}
pub(super) fn html(out: &mut String, r: &Report, v: &Value, id: usize) -> Result<()> {
    let items = v["entries"].as_array().into_iter().flatten();
    let (issues, matches): (Vec<_>, Vec<_>) = items.partition(|row| review(row));
    write!(
        out,
        "<section class='comparison'><h3>告警比对 <span class='muted'>· Alert comparison</span></h3><p class='muted path'>当前 / 参考　{}</p>",
        escape(&sources(v))
    )?;
    let identity = &v["identity"];
    let mut checks = Vec::new();
    for (k, label) in [
        ("article_doi_match", "文章 DOI"),
        ("block_name_match", "数据块名"),
        ("cell_compatible", "晶胞"),
    ] {
        match identity[k].as_bool() {
            Some(true) => checks.push(format!("{label}相符")),
            Some(false) => checks.push(format!("{label}不同")),
            _ => (),
        }
    }
    if !checks.is_empty() {
        write!(out, "<p class='muted'>{}</p>", checks.join(" · "))?
    }
    out.push_str("<table class='scores'><thead><tr><th>匹配条件</th><th>匹配</th><th>仅当前</th><th>仅参考</th><th>F1</th></tr></thead><tbody>");
    for (k, t) in MATCH {
        let q = &v[k];
        if !q.is_object() || k == "subject" && v["object"].is_object() {
            continue;
        }
        write!(
            out,
            "<tr{}><td>{t}</td>",
            if k == "typed" {
                " class='primary-score'"
            } else {
                ""
            }
        )?;
        for key in ["tp", "fp", "fn", "f1"] {
            let val = if key == "f1" && q[key].is_number() {
                format!("{:.4}", q[key].as_f64().unwrap())
            } else {
                brief(&q[key])
            };
            write!(out, "<td>{}</td>", escape(&val))?
        }
        out.push_str("</tr>");
    }
    write!(
        out,
        "</tbody></table><p class='pair-summary'><b>{} 条待复核</b>",
        issues.len()
    )?;
    let q = &v["quantities"];
    if q["comparable"].as_u64().unwrap_or(0) > 0 {
        write!(
            out,
            "　{} 对可比数值中，{} 对在显示精度内，{} 对超出舍入误差。",
            escape(&brief(&q["comparable"])),
            escape(&brief(&q["within_rounding"])),
            escape(&brief(&q["outside_rounding"]))
        )?
    }
    out.push_str("</p>");
    pairs(out, r, &issues, id, true)?;
    if !matches.is_empty() {
        write!(
            out,
            "<details class='extra-pairs'><summary>其余 {} 对记录及原文</summary>",
            matches.len()
        )?;
        pairs(out, r, &matches, id, false)?;
        out.push_str("</details>");
    }
    if !issues.is_empty() || !matches.is_empty() {
        out.push_str("<p class='muted small-key'># 为各来源的记录序号，L 为解析后的文本行号。数值按双方末位半个单位之和判断，计数逐个核对。缺失反射按 Laue 对称等价归并，OMIT 和异常强度保留带符号指数。</p>");
    }
    out.push_str("</section>");
    Ok(())
}
pub(super) fn csv(d: &Document) -> Result<String> {
    let mut out = String::new();
    let columns = [
        "code",
        "review",
        "matched_by",
        "changes",
        "actual",
        "reference",
        "actual_level",
        "reference_level",
        "actual_type",
        "reference_type",
        "actual_object",
        "reference_object",
        "actual_section",
        "reference_section",
        "actual_line",
        "reference_line",
        "actual_subject",
        "reference_subject",
        "quantity.metric",
        "quantity.unit",
        "quantity.actual",
        "quantity.reference",
        "quantity.difference",
        "quantity.rounding_tolerance",
        "quantity.within_rounding",
        "chirality.actual",
        "chirality.reference",
        "reflections.scope",
        "reflections.literal_matches",
        "reflections.matches",
        "reflections.actual_listed",
        "reflections.reference_listed",
        "reflections.complete_lists",
        "reflections.actual_only",
        "reflections.reference_only",
        "reflections.actual_only_examples",
        "reflections.reference_only_examples",
    ];
    csv_row(
        &mut out,
        [
            "file",
            "block",
            "reference_file",
            "actual_engine",
            "reference_engine",
        ]
        .into_iter()
        .chain(columns)
        .chain(["actual_message", "reference_message"])
        .map(String::from),
    );
    for r in &d.reports {
        let v = r
            .data
            .get("comparison")
            .context("no comparison for this report")?;
        for row in v["entries"]
            .as_array()
            .context("missing comparison entries")?
        {
            let vals = columns.map(|key| {
                let item = key.split('.').fold(row, |p, k| &p[k]);
                if key == "changes" {
                    changes(row, false)
                } else if item.is_null() {
                    String::new()
                } else if item.is_number() {
                    item.to_string()
                } else {
                    brief(item)
                }
            });
            csv_row(
                &mut out,
                [
                    r.file.clone(),
                    r.block.clone(),
                    brief(&v["reference_file"]),
                    brief(&v["actual_engine"]),
                    brief(&v["reference_engine"]),
                ]
                .into_iter()
                .chain(vals)
                .chain([message(r, row, "actual"), message(r, row, "reference")]),
            )
        }
    }
    Ok(out)
}
