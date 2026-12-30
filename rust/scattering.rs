//! Explicit Cromer–Mann fits are associated with an atom type, including
//! its charge. Retain the fit separately from wavelength-dependent terms.
use crate::{
    cif::{Block, number},
    formats,
    model::Atom,
    report::Report,
};
use anyhow::{Context, Result, ensure};
use serde::Serialize;
use serde_json::json;
use std::collections::BTreeMap;
const KEYS: [&str; 9] = ["a1", "a2", "a3", "a4", "b1", "b2", "b3", "b4", "c"];
fn tag(k: &str) -> String {
    format!("atom_type_scat_cromer_mann_{k}")
}
#[derive(Default, Serialize)]
pub struct Type {
    symbol: String,
    pub coefficients: Option<[f64; 9]>,
    dispersion: Option<[f64; 2]>,
    record_line: Option<usize>,
    source: Option<&'static str>,
    /// SHELX optional trailing quantities in barns, angstroms, daltons.
    pub mu_r_mass: Option<[f64; 3]>,
}
#[derive(Default)]
pub struct Table {
    types: BTreeMap<String, Type>,
}
fn code(symbol: &str) -> String {
    symbol.trim_start_matches('$').to_ascii_uppercase()
}
fn check(coeff: [f64; 9], name: &str) -> Result<[f64; 9]> {
    ensure!(
        coeff.iter().all(|v| v.is_finite() && v.abs() < 1e6),
        "missing or invalid Cromer–Mann coefficients for {name}"
    );
    Ok(coeff)
}
impl Table {
    fn entry(&mut self, s: &str) -> &mut Type {
        self.types.entry(code(s)).or_insert_with(|| Type {
            symbol: s.trim_start_matches('$').into(),
            ..Default::default()
        })
    }
    pub fn read(b: &Block) -> Result<Self> {
        let mut table = Self::default();
        let offset = b.value_lines.get("shelx_res_file").copied().unwrap_or(1) - 1;
        for (n, l) in formats::records(b.embedded("res")) {
            let mut it = l.split_ascii_whitespace();
            let Some(k) = it.next() else { continue };
            let key = k.to_ascii_uppercase();
            if !matches!(key.as_str(), "SFAC" | "DISP") {
                continue;
            }
            let Some(name) = it.next() else { continue };
            let fields = it.map(number).collect::<Vec<_>>();
            if fields.first().is_none_or(|x| !x.is_finite()) {
                continue;
            }
            let entry = table.entry(name);
            let pos = if key == "SFAC" {
                ensure!(
                    fields.len() >= 11,
                    "line {}: incomplete SFAC for {name}",
                    offset + n
                );
                let normal = [0, 2, 4, 6, 1, 3, 5, 7, 8].map(|i| fields[i]);
                entry.coefficients = Some(check(normal, name)?);
                if fields.len() >= 14 && fields[11..14].iter().all(|t| t.is_finite()) {
                    entry.mu_r_mass = Some([fields[11], fields[12], fields[13]])
                }
                entry.source = Some("SFAC");
                9
            } else {
                entry.source = Some(if entry.coefficients.is_some() {
                    "SFAC + DISP"
                } else {
                    "DISP"
                });
                0
            };
            // DISP with omitted imaginary part retains the tabulated value.
            entry.dispersion = Some([
                fields[pos],
                fields
                    .get(pos + 1)
                    .copied()
                    .filter(|x| x.is_finite())
                    .unwrap_or(f64::NAN),
            ]);
            entry.record_line = Some(offset + n);
        }
        let cm = KEYS.map(tag);
        let index = if b.has("atom_type_scat_symbol") {
            "atom_type_scat_symbol"
        } else {
            "atom_type_symbol"
        };
        if cm.iter().any(|k| b.has(k)) {
            ensure!(
                b.has(index) && cm.iter().all(|k| b.same(index, k)),
                "Cromer–Mann coefficients require a complete, aligned atom-type loop"
            );
            for (i, name) in b.col(index).iter().enumerate() {
                if cm.iter().all(|k| b.row(k, i).is_empty()) {
                    continue;
                }
                let row = table.entry(name);
                row.coefficients = Some(check(cm.each_ref().map(|k| b.n(k, i)), name)?);
                row.source = Some("CIF Cromer-Mann");
            }
        }
        Ok(table)
    }
    pub fn get(&self, s: &str) -> Option<&Type> {
        if self.types.is_empty() {
            None
        } else {
            self.types.get(&code(s))
        }
    }
    pub fn lookup<'a>(&'a self, b: &Block, a: &Atom) -> Option<&'a Type> {
        let name = b.row("atom_site_type_symbol", a.row);
        self.get(if name.is_empty() { &a.el } else { name })
    }
    pub fn normal(&self, b: &Block, a: &Atom) -> Result<[f64; 9]> {
        self.lookup(b, a)
            .and_then(|x| x.coefficients)
            .or(a.e().it)
            .with_context(|| format!("missing scattering factors for {}", a.label))
    }
    pub fn dispersion(&self, b: &Block, a: &Atom, wl: f64) -> (f64, f64, &'static str) {
        let (u, v, source) = crate::xl::site_dispersion(b, a, wl);
        if source != "AriadneXL site"
            && !(wl > 0. && (b.num("diffrn_radiation_wavelength") - wl).abs() > 0.0002)
            && let Some(row) = self.lookup(b, a)
            && let Some([fp, fpp]) = row.dispersion
        {
            return (
                fp,
                if fpp.is_finite() { fpp } else { v },
                row.source.unwrap_or("SFAC"),
            );
        }
        (u, v, source)
    }
    pub fn write(&self, x: &mut Block) {
        if x.has("atom_type_scat_symbol") {
            return;
        }
        let idx = x.loops.values().max().copied().unwrap_or(0) + 1;
        for row in self.types.values() {
            if let Some(c) = row.coefficients {
                x.push("atom_type_scat_symbol", &row.symbol, idx);
                for (k, v) in KEYS.into_iter().zip(c) {
                    x.push(&tag(k), v, idx)
                }
            }
        }
    }
    pub fn describe(&self, r: &mut Report) {
        if !self.types.is_empty() {
            r.put("explicit_scattering",json!({"coefficient_order":KEYS,"types":self.types,"model":"c + sum(a_i exp(-b_i (sin(theta)/lambda)^2))"}));
            r.count(
                "explicit_form_factors",
                self.types
                    .values()
                    .filter(|v| v.coefficients.is_some())
                    .count(),
            );
        }
    }
    pub fn custom(&self) -> bool {
        self.types.values().any(|x| x.coefficients.is_some())
    }
}
