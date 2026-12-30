//! Complementary SHELX population variables can survive deposition even
//! when the CIF assembly and disorder-group columns are blank.
use super::*;
use crate::cif::{Block, number};
use std::collections::BTreeMap;

/// A signed entry +/-k denotes a verified full site population v_k or 1-v_k.
/// Test the XYZ, symmetry multiplicity and numerical population against
/// this model. Ignore ambiguous labels, scale factors and partial weights.
pub(super) fn coupled(m: &Model, b: &Block) -> BTreeMap<usize, i32> {
    let mut result = BTreeMap::new();
    if !m.atoms.iter().any(|x| x.occ > 0. && x.occ < 0.999) {
        return result;
    }
    let lines = crate::formats::records(b.embedded("res"));
    let mut vars = Vec::new();
    for (_, line) in &lines {
        let mut words = line.split_whitespace();
        if words.next().is_some_and(|t| t.eq_ignore_ascii_case("FVAR")) {
            vars.extend(words.map(number))
        }
    }
    if vars.len() < 2 {
        return result;
    }
    let mut seen = HashSet::new();
    let mut part = None;
    for (_, line) in &lines {
        let mut words = line.split_whitespace();
        let Some(label) = words.next() else { continue };
        if label.eq_ignore_ascii_case("PART") {
            part = words
                .nth(1)
                .map(number)
                .filter(|&x| x.is_finite() && x != 0.);
            continue;
        }
        let Ok(site) = m.atom_id(label) else { continue };
        let a = &m.atoms[site];
        if a.occ <= 0. || a.occ >= 0.999 || a.mult == 0 {
            continue;
        }
        if !seen.insert(site) {
            result.remove(&site);
            continue;
        }
        let Some(_sfac) = words.next().and_then(|v| v.parse::<usize>().ok()) else {
            continue;
        };
        let mut value = || words.next().map(number).unwrap_or(f64::NAN);
        let xyz = V::new(value(), value(), value());
        let sof = part.unwrap_or_else(&mut value);
        if !sof.is_finite()
            || !xyz.iter().all(|x| x.is_finite() && x.abs() < 100.)
            || !m.c.near(xyz - a.p, 0.03)
        {
            continue;
        }
        let k = (sof.abs() / 10.).floor() as usize;
        if k < 2 || k > vars.len() {
            continue;
        }
        let weight = (sof.abs() - k as f64 * 10.) * m.ops.len() as f64 / a.mult as f64;
        let pop = if sof > 0. {
            vars[k - 1]
        } else {
            1. - vars[k - 1]
        };
        if (weight - 1.).abs() < 0.001 && (a.occ - pop).abs() < 0.001 {
            result.insert(site, if sof > 0. { k as i32 } else { -(k as i32) });
        }
    }
    result
}
