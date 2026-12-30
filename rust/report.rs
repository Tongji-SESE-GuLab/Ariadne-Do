//! One structured output schema for the CLI, the terminal and MCP.
use regex::Regex;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::collections::BTreeMap;
use std::sync::LazyLock;
pub const VERSION: &str = env!("CARGO_PKG_VERSION");
pub const LEVELS: [char; 4] = ['A', 'B', 'C', 'G'];
pub fn catalog() -> &'static BTreeMap<&'static str, &'static str> {
    static TABLE: LazyLock<BTreeMap<&str, &str>> = LazyLock::new(|| {
        include_str!("../assets/iucr_catalog.csv")
            .lines()
            .skip(1)
            .chain(
                include_str!("../assets/validation-codes.csv")
                    .lines()
                    .skip(1),
            )
            .filter_map(|s| s.split_once(','))
            .collect()
    });
    &TABLE
}
pub fn canonical(id: &str, msg: &str) -> String {
    let name = match id {
        "CELL.VOLUME" => "PLAT150",
        "CHEM.DENSITY" => "PLAT044",
        "CHEM.F000" => "PLAT068",
        "CHEM.SUM" => "CELLZ01",
        "CHEM.MASS" => "CHEMW01",
        "SYM.NAME" => "PLAT121",
        "SYM.OP" => "PLAT119",
        "SYM.HALL" => "PLAT126",
        "SYM.NUMBER" => "SYMMG02",
        "SITE.LABEL" => "PLAT070",
        "SITE.ELEMENT" => "PLAT071",
        "OCC.ZERO" => "PLAT074",
        "ADP.INCOMPLETE" => "PLAT217",
        "ADP.RATIO" => "PLAT213",
        "ADP.NPD" => "PLAT211",
        "FCF.CELL" => "PLAT901",
        "EXP.RESIDUAL" => "DIFMN01",
        "EXP.VALUE" if msg.contains("R_factor_gt") => "PLAT082",
        "EXP.VALUE" if msg.contains("wR_factor_ref") => "PLAT084",
        "EXP.VALUE" if msg.contains("equivalents") => "PLAT020",
        "EXP.VALUE" if msg.contains("goodness_of_fit") => "GOODF01",
        _ => id,
    };
    name.to_string()
}
pub fn kind(code: &str) -> String {
    catalog()
        .get(code)
        .and_then(|s| (s.len() == 1).then_some(*s))
        .unwrap_or("")
        .into()
}
pub fn subject(code: &str, msg: &str) -> String {
    static ATOM: LazyLock<Regex> = LazyLock::new(|| {
        Regex::new(r"\b([A-Z][a-zA-Z]?\d+[A-Za-z]*)(?:_[A-Za-z0-9]+)?\b").unwrap()
    });
    static HASH: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"#\s*(\d+)").unwrap());
    let i = code
        .strip_prefix("PLAT")
        .and_then(|s| s.parse::<u32>().ok())
        .unwrap_or(0);
    let n = match i {
        230..=234 | 410..=417 => 2,
        201 | 211..=213 | 241..=245 | 305 | 306 | 315 | 973..=977 => 1,
        710 => {
            return HASH
                .captures(msg)
                .map(|c| format!("#{}", &c[1]))
                .unwrap_or_default();
        }
        _ => return String::new(),
    };
    let mut a: Vec<_> = ATOM
        .captures_iter(msg)
        .filter(|c| !matches!(&c[1], "XH3" | "XH2" | "CH3") || !msg.contains("XH"))
        .take(n)
        .map(|c| c[1].to_ascii_uppercase())
        .collect();
    if a.len() < n {
        return String::new();
    }
    a.sort();
    a.join("+")
}
#[derive(Debug, Clone, Serialize, Deserialize, Default)]
#[serde(default)]
pub struct Finding {
    pub id: String,
    pub code: String,
    pub level: char,
    #[serde(rename = "type")]
    pub kind: String,
    pub message: String,
    pub source: String,
    pub subject: String,
    #[serde(skip_serializing_if = "String::is_empty")]
    pub object: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub quantity: Option<crate::alerts::Quantity>,
    #[serde(skip_serializing_if = "String::is_empty")]
    pub section: String,
    #[serde(skip_serializing_if = "String::is_empty")]
    pub author_response: String,
    #[serde(skip_serializing_if = "String::is_empty")]
    pub signature: String,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub details: Vec<String>,
    #[serde(skip_serializing_if = "Value::is_null")]
    pub evidence: Value,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub line: Option<usize>,
}
impl Finding {
    pub fn new(level: char, id: &str, msg: impl Into<String>) -> Self {
        let message = msg.into();
        let code = canonical(id, &message);
        let kind = kind(&code);
        let subject = subject(&code, &message);
        let mut f = Self {
            id: id.into(),
            level,
            message,
            kind,
            code,
            subject,
            source: "rust".into(),
            ..Self::default()
        };
        f.update_signature();
        f
    }
    pub fn update_signature(&mut self) {
        self.signature = if self.kind.is_empty() {
            String::new()
        } else {
            format!("{}_ALERT_{}_{}", self.code, self.kind, self.level)
        }
    }
    pub fn label(&self) -> &str {
        if self.signature.is_empty() {
            &self.code
        } else {
            &self.signature
        }
    }
}
#[derive(Debug, Clone, Serialize, Deserialize, Default)]
#[serde(default)]
pub struct Report {
    pub file: String,
    pub block: String,
    pub error: bool,
    #[serde(skip)]
    pub binary: Option<Vec<u8>>,
    pub info: BTreeMap<String, String>,
    pub metrics: BTreeMap<String, f64>,
    pub findings: Vec<Finding>,
    pub counts: BTreeMap<char, usize>,
    #[serde(skip_serializing_if = "BTreeMap::is_empty")]
    pub data: BTreeMap<String, Value>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub notes: Vec<String>,
}
impl Report {
    pub fn new(path: &str, name: &str, engine: &str) -> Self {
        let mut r = Self {
            file: path.into(),
            block: name.into(),
            ..Self::default()
        };
        r.info("engine", engine);
        r
    }
    pub fn failed(file: &str, err: impl ToString) -> Self {
        let mut r = Self::new(file, "", "error");
        r.error = true;
        r.add('A', "INPUT.ERROR", err.to_string());
        r.finish();
        r
    }
    pub fn scientific(&self) -> bool {
        self.info.get("rules").is_some_and(|s| s == "scientific")
    }
    pub fn current(&self) -> bool {
        self.era() >= 201801
    }
    /// Approximate date of an archived ruleset, inferred from publication
    /// metadata, never from the file name or an imported list of findings.
    pub fn era(&self) -> u32 {
        if self.info.get("rules").is_none_or(|s| s != "archive") {
            return u32::MAX;
        }
        self.info
            .get("archive_period")
            .and_then(|v| v.parse().ok())
            .unwrap_or(201206)
    }
    pub fn add(&mut self, l: char, id: &str, msg: impl Into<String>) {
        self.findings.push(Finding::new(l, id, msg))
    }
    pub fn typed(&mut self, level: char, id: &str, kind: &str, msg: impl Into<String>) {
        let mut f = Finding::new(level, id, msg);
        f.kind = kind.into();
        f.update_signature();
        self.findings.push(f)
    }
    pub fn plat(&mut self, n: usize, l: char, msg: impl Into<String>) {
        self.add(l, &format!("PLAT{n:03}"), msg)
    }
    /// Keep the original diagnostic id for scripts when an issue has a more
    /// specific external signature. One physical finding is counted once.
    pub fn plat_id(&mut self, n: usize, level: char, id: &str, msg: impl Into<String>) {
        let mut f = Finding::new(level, &format!("PLAT{n:03}"), msg);
        f.id = id.into();
        self.findings.push(f)
    }
    pub fn evidence(&mut self, details: Value) {
        if let Some(f) = self.findings.last_mut() {
            if let Some(n) = details.get("cif_line").and_then(Value::as_u64) {
                f.line = Some(n as usize)
            }
            f.evidence = details
        }
    }
    pub fn info(&mut self, k: &str, v: impl ToString) {
        self.info.insert(k.to_string(), v.to_string());
    }
    pub fn metric(&mut self, k: &str, v: f64) {
        if v.is_finite() {
            self.metrics.insert(k.into(), v);
        }
    }
    pub fn count(&mut self, k: &str, v: usize) {
        self.metric(k, v as f64)
    }
    pub fn put(&mut self, k: &str, v: impl Serialize) {
        self.data.insert(k.into(), json!(v));
    }
    pub fn note(&mut self, s: impl Into<String>) {
        self.notes.push(s.into())
    }
    pub fn locate(&mut self, b: &crate::cif::Block) {
        if b.header_line == 0 {
            return;
        }
        let sites = b
            .col("atom_site_label")
            .iter()
            .enumerate()
            .map(|(k, s)| (s.to_ascii_lowercase(), k))
            .collect::<BTreeMap<_, _>>();
        for f in &mut self.findings {
            if f.source != "rust" || f.line.is_some() {
                continue;
            }
            let ev = &f.evidence;
            let field = ev
                .get("field")
                .or_else(|| ev.get("tag"))
                .and_then(Value::as_str);
            let row = ev
                .get("row")
                .and_then(Value::as_u64)
                .and_then(|n| n.checked_sub(1))
                .unwrap_or(0) as usize;
            let line = field.and_then(|k| b.source_line(k, row)).or_else(|| {
                ev.get("atom")
                    .and_then(Value::as_str)
                    .or_else(|| ev.get("a")?.get("atom")?.as_str())
                    .or_else(|| ev.get("labels")?.get(0)?.as_str())
                    .and_then(|k| sites.get(&k.to_ascii_lowercase()))
                    .and_then(|&i| b.source_line("atom_site_label", i))
            });
            if let Some(v) = line {
                f.line = Some(v)
            }
        }
    }
    pub fn finish(&mut self) {
        if self.info.get("engine").is_some_and(|v| v == "rust") {
            self.findings.sort_by_key(|f| f.level);
            if !self.scientific() && self.info.get("mode").is_some_and(|s| s == "experiment") {
                let mut diagnostics = Vec::new();
                let local = self.info.get("rules").is_some_and(|s| s == "current");
                // Standalone PLATON and IUCr's dictionary checks have
                // separate namespaces. Retain the latter as diagnostics
                // when the chosen reference is standalone PLATON.
                self.findings.retain(|f| {
                    if matches!(
                        f.id.as_str(),
                        "ADP.LARGE" | "GEO.SHORT" | "GEO.DEGENERATE" | "OCC.SHARED"
                    ) || local && matches!(f.id.as_str(), "CHEM.SUM" | "CHEM.MASS" | "CELLZ01")
                    {
                        diagnostics.push(f.clone());
                        false
                    } else {
                        true
                    }
                });
                if !diagnostics.is_empty() {
                    let rows = self
                        .data
                        .entry("ariadne_diagnostics".into())
                        .or_insert_with(|| json!([]));
                    if let Some(v) = rows.as_array_mut() {
                        v.extend(diagnostics.into_iter().map(|x| json!(x)))
                    }
                }
            }
        }
        for f in &mut self.findings {
            crate::alerts::annotate(f)
        }
        for l in LEVELS {
            self.counts
                .insert(l, self.findings.iter().filter(|f| f.level == l).count());
        }
    }
    pub fn exit(&self, threshold: Option<char>) -> i32 {
        if self.error {
            2
        } else if threshold.is_some_and(|l| {
            self.findings.iter().any(|f| f.level <= l)
                || self
                    .data
                    .get("ariadne_diagnostics")
                    .and_then(Value::as_array)
                    .is_some_and(|v| {
                        v.iter().any(|item| {
                            item["level"]
                                .as_str()
                                .and_then(|v| v.chars().next())
                                .is_some_and(|level| level <= l)
                        })
                    })
        }) {
            1
        } else {
            0
        }
    }
}
#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct Document {
    pub tool: String,
    pub version: String,
    #[serde(default)]
    pub schema_version: String,
    pub reports: Vec<Report>,
}
impl Document {
    pub fn new(mut reports: Vec<Report>) -> Self {
        for r in &mut reports {
            r.finish();
            if r.info.get("command").is_some_and(|k| {
                matches!(
                    k.as_str(),
                    "report" | "check" | "tui" | "read" | "review" | "compare" | "analyze"
                )
            }) || r.info.get("engine").is_some_and(|s| {
                s.starts_with("platon") || s.starts_with("checkcif") || s == "alert-text"
            }) || r.info.get("topic").is_some_and(|s| s == "alerts")
            {
                crate::agent::review::annotate(r);
            }
        }
        Self {
            tool: "ariadne-do".into(),
            version: VERSION.into(),
            schema_version: "1.0".into(),
            reports,
        }
    }
    pub fn exit(&self, t: Option<char>) -> i32 {
        self.reports.iter().map(|r| r.exit(t)).max().unwrap_or(2)
    }
}
pub fn clean(s: &str) -> String {
    s.chars()
        .map(|c| if c.is_control() { ' ' } else { c })
        .collect()
}
