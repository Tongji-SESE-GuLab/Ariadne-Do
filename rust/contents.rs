//! Unit-cell composition, repeat multiplicity and F(000).
use crate::{
    cif::Block,
    fragments,
    graph::Graph,
    lattice::ELEMENTS,
    model::{Model, opt},
    report::Report,
};
use regex::Regex;
use serde_json::json;
use std::{collections::BTreeMap, sync::LazyLock};

/// Each independent residue constrains the repeat period. Use the number
/// of molecular copies for guests and the integral elemental totals for
/// polymers. Fractional disorder remains in the composition.
pub fn repeat_z(m: &Model, g: &Graph, current: bool) -> usize {
    fn gcd(mut a: usize, mut b: usize) -> usize {
        while b != 0 {
            (a, b) = (b, a % b)
        }
        a
    }
    let mut z = m.ops.len();
    for res in fragments::collect(m, g) {
        if res.dimension == 0 {
            let mut n = res.copies;
            if current && res.sites.len() > 1 {
                let occ = m.atom(res.sites[0]).occ;
                let v = occ * n as f64;
                if v > 0.99
                    && (v - v.round()).abs() < 0.01
                    && res
                        .sites
                        .iter()
                        .all(|&i| (m.atom(i).occ - occ).abs() < 0.001)
                {
                    n = v.round() as usize
                }
            }
            z = gcd(z, n);
        } else {
            let mut elements = BTreeMap::<&str, f64>::new();
            for atom in res.sites {
                let a = m.atom(atom);
                *elements.entry(&a.el).or_default() += a.occ * res.copies as f64
            }
            for count in elements.values() {
                if *count > 0.99 && (count - count.round()).abs() < 0.02 {
                    z = gcd(z, count.round() as usize)
                }
            }
        }
    }
    z
}
pub fn check(b: &Block, m: &Model, r: &mut Report) {
    let f = b.num("exptl_crystal_F_000");
    let electrons = r.metrics["model_electrons"];
    let mut real = electrons;
    let mut imag = 0.;
    let wl = b.num("diffrn_radiation_wavelength");
    for (el, n) in &m.counts {
        let disp = b
            .col("atom_type_symbol")
            .iter()
            .position(|s| s == el)
            .and_then(|id| {
                let x = b.n("atom_type_scat_dispersion_real", id);
                let y = b.n("atom_type_scat_dispersion_imag", id);
                (x.is_finite() && y.is_finite()).then_some([x, y])
            })
            .or_else(|| {
                ELEMENTS[el]
                    .disp
                    .iter()
                    .find(|p| (p[0] - wl).abs() < 0.0002)
                    .map(|p| [p[1], p[2]])
            });
        if let Some([x, y]) = disp {
            real += n * x;
            imag += n * y
        }
    }
    let corrected = real.hypot(imag);
    r.metric("F000_dispersion", corrected);
    let margin = (electrons - f).abs().min((corrected - f).abs());
    r.findings.retain(|x| x.id != "CHEM.F000");
    if !r.info.contains_key("solvent_mask")
        && (margin > if r.current() { 0.10000001 } else { 1. } || !f.is_finite())
    {
        r.add(if margin<1.{'G'}else{'C'},"CHEM.F000",format!("Reported F(000) {} vs neutral {electrons:.3} or dispersion-corrected {corrected:.3}",b.get("exptl_crystal_F_000")));
        r.evidence(json!({"reported":opt(f),"electrons":electrons,"with_dispersion":corrected,"difference":opt(margin)}))
    }
    if r.current() {
        static UNITY: LazyLock<Regex> =
            LazyLock::new(|| Regex::new(r"(?:^|[\s,(])([A-Z][a-z]?)1\b").unwrap());
        for (id, tag) in [
            (787, "chemical_formula_sum"),
            (788, "chemical_formula_moiety"),
        ] {
            for cap in UNITY.captures_iter(b.get(tag)) {
                if !b.get(tag)[cap.get(0).unwrap().end()..].starts_with('.') {
                    let s = &cap[1];
                    r.plat(id, 'C', format!("Change {s}1 to {s} in _{tag}"))
                }
            }
        }
    }
}
