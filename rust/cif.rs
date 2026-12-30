//! CIF 1.x data blocks. A loop owns its columns even when another loop has
//! the same row count. DDL2 aliases are normalized at parse time.
use anyhow::{Context, Result, bail, ensure};
use std::collections::{BTreeMap, HashMap};

#[derive(Clone, Default, Debug)]
pub struct Block {
    pub name: String,
    pub header_line: usize,
    pub columns: BTreeMap<String, Vec<String>>,
    pub loops: HashMap<String, usize>,
    pub lines: HashMap<String, usize>,
    /// First line of a scalar's value token, including the opening semicolon.
    pub value_lines: HashMap<String, usize>,
    /// Exact value locations for structure tables, including wrapped rows.
    /// Avoid storing another index of millions of measured intensities.
    pub loop_lines: HashMap<String, Vec<u32>>,
}
pub fn key(tag: &str) -> String {
    tag.trim_start_matches('_')
        .to_ascii_lowercase()
        .replace('.', "_")
}
// Most callers already use the canonical spelling. Keep a borrowed
// reference in the hot path of the coordinate and reflection loops.
fn lookup(tag: &str) -> std::borrow::Cow<'_, str> {
    let t = tag.trim_start_matches('_');
    if t.bytes().any(|x| x == b'.' || x.is_ascii_uppercase()) {
        std::borrow::Cow::Owned(key(t))
    } else {
        std::borrow::Cow::Borrowed(t)
    }
}
pub fn at(col: &[String], i: usize) -> &str {
    col.get(i)
        .map(String::as_str)
        .filter(|x| !matches!(*x, "." | "?"))
        .unwrap_or("")
}
impl Block {
    pub fn set(&mut self, tag: &str, s: impl ToString) {
        self.columns.insert(key(tag), vec![s.to_string()]);
    }
    pub fn push(&mut self, tag: &str, s: impl ToString, group: usize) {
        self.loops.insert(key(tag), group);
        self.columns
            .entry(key(tag))
            .or_default()
            .push(s.to_string());
    }
    pub fn has(&self, tag: &str) -> bool {
        self.columns.contains_key(lookup(tag).as_ref())
    }
    pub fn col(&self, tag: &str) -> &[String] {
        self.columns
            .get(lookup(tag).as_ref())
            .map_or(&[], Vec::as_slice)
    }
    pub fn source_line(&self, tag: &str, i: usize) -> Option<usize> {
        let k = lookup(tag);
        if let Some(rows) = self.loop_lines.get(k.as_ref()) {
            return rows.get(i).map(|&v| v as usize);
        }
        if i == 0 {
            self.value_lines.get(k.as_ref()).copied()
        } else {
            None
        }
    }
    pub fn row(&self, tag: &str, i: usize) -> &str {
        at(self.col(tag), i)
    }
    pub fn get(&self, t: &str) -> &str {
        self.row(t, 0)
    }
    pub fn first(&self, tags: &[&str]) -> &str {
        tags.iter()
            .map(|t| self.get(t))
            .find(|x| !x.is_empty())
            .unwrap_or("")
    }
    pub fn num(&self, t: &str) -> f64 {
        number(self.get(t))
    }
    pub fn n(&self, t: &str, i: usize) -> f64 {
        number(self.row(t, i))
    }
    pub fn same(&self, a: &str, b: &str) -> bool {
        self.loops.get(&key(a)) == self.loops.get(&key(b)) && self.col(a).len() == self.col(b).len()
    }
    pub fn structure(&self) -> bool {
        ["atom_site_label", "atom_site_fract_x", "cell_length_a"]
            .iter()
            .any(|k| self.has(k))
    }
    pub fn embedded(&self, suffix: &str) -> &str {
        self.get(&format!("shelx_{suffix}_file"))
    }
}
pub fn number(s: &str) -> f64 {
    let s = s.trim();
    let val = if let Some((first, last)) = s.split_once('(') {
        let Some((u, end)) = last.split_once(')') else {
            return f64::NAN;
        };
        if u.is_empty()
            || !u.bytes().all(|c| c.is_ascii_digit())
            || !(end.is_empty() || end.starts_with(['E', 'e']))
        {
            return f64::NAN;
        }
        if end.is_empty() {
            first.parse()
        } else {
            format!("{first}{end}").parse()
        }
    } else {
        s.parse()
    };
    val.ok().filter(|x: &f64| x.is_finite()).unwrap_or(f64::NAN)
}
pub fn su(s: &str) -> f64 {
    let Some((v, unc)) = s.trim().split_once('(') else {
        return f64::NAN;
    };
    let Some((d, tail)) = unc.split_once(')') else {
        return f64::NAN;
    };
    let (a, e) = v
        .split_once(['e', 'E'])
        .unwrap_or((v, tail.trim_start_matches(['e', 'E'])));
    let dec = a.split_once('.').map_or(0, |(_, x)| x.len() as i32);
    let power = e.parse::<i32>().unwrap_or(0).clamp(-100, 100) - dec;
    number(d) * 10f64.powi(power)
}
#[derive(Debug)]
struct Tok<'a> {
    s: &'a str,
    line: usize,
    quoted: bool,
}
impl Tok<'_> {
    fn word(&self, s: &str) -> bool {
        !self.quoted && self.s.eq_ignore_ascii_case(s)
    }
    fn header(&self) -> bool {
        !self.quoted
            && self
                .s
                .get(..5)
                .is_some_and(|x| x.eq_ignore_ascii_case("data_"))
    }
    fn tag(&self) -> bool {
        !self.quoted && self.s.starts_with('_')
    }
    fn reserved(&self) -> bool {
        !self.quoted
            && (self.tag()
                || self.header()
                || self.word("loop_")
                || self.word("stop_")
                || self.word("global_")
                || self
                    .s
                    .get(..5)
                    .is_some_and(|x| x.eq_ignore_ascii_case("save_")))
    }
}
fn tokenize(s: &str) -> Result<Vec<Tok<'_>>> {
    let b = s.as_bytes();
    let (mut tokens, mut i, mut line) = (Vec::new(), 0, 1);
    while i < b.len() {
        if b[i].is_ascii_whitespace() {
            if b[i] == b'\n' {
                line += 1
            }
            i += 1;
            continue;
        }
        if b[i] == b'#' {
            while i < b.len() && b[i] != b'\n' {
                i += 1
            }
            continue;
        }
        let l = line;
        let q = b[i];
        let (text, quoted) = if q == b';' && (i == 0 || b[i - 1] == b'\n') {
            let start = i + 1;
            i += 1;
            while i < b.len() && !(b[i] == b';' && b[i - 1] == b'\n') {
                if b[i] == b'\n' {
                    line += 1
                }
                i += 1
            }
            ensure!(i < b.len(), "line {l}: unterminated semicolon text");
            let t = s[start..i].strip_suffix('\n').unwrap_or(&s[start..i]);
            i += 1;
            (t, true)
        } else if q == b'\'' || q == b'"' {
            i += 1;
            let start = i;
            while i < b.len()
                && !(b[i] == q
                    && (i + 1 == b.len() || b[i + 1].is_ascii_whitespace() || b[i + 1] == b'#'))
            {
                ensure!(b[i] != b'\n', "line {l}: unterminated quoted field");
                i += 1
            }
            ensure!(i < b.len(), "line {l}: unterminated quoted field");
            let t = &s[start..i];
            i += 1;
            (t, true)
        } else {
            let start = i;
            while i < b.len() && !b[i].is_ascii_whitespace() {
                i += 1
            }
            (&s[start..i], false)
        };
        tokens.push(Tok {
            s: text,
            line: l,
            quoted,
        });
        ensure!(tokens.len() <= 12_000_000, "CIF exceeds token budget")
    }
    Ok(tokens)
}
pub fn parse(text: &str) -> Result<Vec<Block>> {
    let input = text.trim_start_matches('\u{feff}');
    let normalized;
    let s = if input.as_bytes().contains(&b'\r') {
        normalized = input.replace("\r\n", "\n").replace('\r', "\n");
        normalized.as_str()
    } else {
        input
    };
    let t = tokenize(s)?;
    let mut blocks = Vec::<Block>::new();
    let (mut i, mut group) = (0, 0);
    while i < t.len() {
        let tok = &t[i];
        let l = tok.line;
        if tok.header() || tok.word("global_") {
            let name = if tok.header() { &tok.s[5..] } else { "global" };
            ensure!(
                !blocks.iter().any(|b| b.name.eq_ignore_ascii_case(name)),
                "line {l}: duplicate data_{name}"
            );
            blocks.push(Block {
                name: name.into(),
                header_line: l,
                ..Block::default()
            });
            i += 1;
            continue;
        }
        let b = blocks.last_mut().context("expected a data_ block")?;
        if tok.word("loop_") {
            group += 1;
            i += 1;
            let start = i;
            let mut names = Vec::new();
            while i < t.len() && t[i].tag() {
                let k = key(t[i].s);
                ensure!(!b.has(&k), "line {}: duplicate tag _{k}", t[i].line);
                b.columns.insert(k.clone(), Vec::new());
                b.loops.insert(k.clone(), group);
                b.lines.insert(k.clone(), t[i].line);
                names.push(k);
                i += 1;
            }
            ensure!(i > start, "line {l}: loop without tags");
            let begin = i;
            while i < t.len() && !t[i].reserved() {
                i += 1;
            }
            ensure!(
                i > begin && (i - begin) % names.len() == 0,
                "line {l}: loop has {} values for {} columns",
                i - begin,
                names.len()
            );
            // Fill columns in row order without searching the tag tree
            // or reallocating the vector for each individual value.
            let rows = (i - begin) / names.len();
            let mut cols = vec![Vec::<String>::new(); names.len()];
            for col in &mut cols {
                col.reserve_exact(rows)
            }
            for row in t[begin..i].chunks_exact(names.len()) {
                for (col, token) in cols.iter_mut().zip(row) {
                    col.push(token.s.into())
                }
            }
            let width = names.len();
            for (j, (tag, col)) in names.into_iter().zip(cols).enumerate() {
                if tag.starts_with("geom_")
                    || tag.starts_with("atom_site_")
                    || matches!(
                        tag.as_str(),
                        "space_group_symop_operation_xyz" | "symmetry_equiv_pos_as_xyz"
                    )
                {
                    b.loop_lines.insert(
                        tag.clone(),
                        t[begin..i]
                            .chunks_exact(width)
                            .map(|r| r[j].line as u32)
                            .collect(),
                    );
                }
                b.columns.insert(tag, col);
            }
            if t.get(i).is_some_and(|x| x.word("stop_")) {
                i += 1;
            }
        } else if tok.tag() {
            let tag = key(tok.s);
            ensure!(!b.has(&tag), "line {l}: duplicate tag _{tag}");
            ensure!(
                t.get(i + 1).is_some_and(|x| !x.reserved()),
                "line {l}: missing value for _{tag}"
            );
            b.set(&tag, t[i + 1].s);
            b.value_lines.insert(tag.clone(), t[i + 1].line);
            b.lines.insert(tag, l);
            i += 2;
        } else {
            bail!("line {l}: unexpected token {:.65}", tok.s)
        }
    }
    ensure!(!blocks.is_empty(), "empty CIF");
    Ok(blocks)
}
pub fn quote(s: &str) -> String {
    if s.is_empty() {
        return "''".into();
    }
    if s.contains('\n') || s.contains(['\'', '"']) && s.contains('"') && s.contains('\'') {
        return format!("\n;{s}\n;\n");
    }
    if s.chars().any(char::is_whitespace)
        || s.starts_with(['_', '#', '\'', '"', '$', ';', '[', ']'])
        || ["data_", "loop_", "stop_", "global_", "save_"]
            .iter()
            .any(|x| s.to_ascii_lowercase().starts_with(x))
    {
        let q = if s.contains('\'') { '"' } else { '\'' };
        format!("{q}{s}{q}")
    } else {
        s.to_string()
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn multi() {
        let b=parse("data_a\r\n_TAG\n;abc\ndef\n;\nloop_\n_a\n_b\n'#hi' 'O1\'a' # comment\nstop_\ndata_b\n_v 1.234(3)e-1").unwrap();
        assert_eq!(b[0].lines["tag"], 2);
        assert_eq!(b[0].value_lines["tag"], 3);
        assert_eq!(b[0].get("tag"), "abc\ndef");
        assert_eq!(b[0].get("a"), "#hi");
        assert!((b[1].num("v") - 0.1234).abs() < 1e-8);
        assert!((su("1.234(3)e-1") - 0.0003).abs() < 1e-8)
    }
}
