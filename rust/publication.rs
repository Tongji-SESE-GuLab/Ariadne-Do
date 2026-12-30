//! Append measured geometry and publication precision to a second CIF.
//! The analysis model and covariance retain the fitted parameter precision.
use crate::{
    cif::{self, Block},
    files, formats,
    graph::Graph,
    lattice::*,
    model::Model,
    options::Args,
    report::Report,
    tables,
};
use anyhow::{Context, Result};
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, BTreeSet},
    path::Path,
};

#[derive(Default)]
struct Flags {
    rider: bool,
    rigid: bool,
    linked_u: bool,
    occupancy: bool,
    position_restraint: bool,
    adp_restraint: bool,
}

fn labels(item: &Value, f: &mut impl FnMut(&str)) {
    match item {
        Value::Array(items) => {
            for x in items {
                labels(x, f)
            }
        }
        Value::String(name) => f(name),
        Value::Object(_) => {
            if let Some(name) = item["label"].as_str() {
                f(name)
            }
        }
        _ => (),
    }
}
fn flags(b: &Block, m: &Model) -> Result<Vec<Flags>> {
    let mut all: Vec<_> = m.atoms.iter().map(|_| Flags::default()).collect();
    for key in [
        "ariadne_refinement_constraints",
        "ariadne_refinement_restraints",
    ] {
        let text = b.get(key);
        if text.is_empty() {
            continue;
        }
        let controls: Vec<Value> = serde_json::from_str(text)?;
        for item in controls {
            let ty = item["type"].as_str().unwrap_or("");
            let mut names = vec![];
            for k in ["atoms", "pairs", "sites"] {
                labels(&item[k], &mut |v| names.push(v.to_owned()));
            }
            for (i, name) in names.into_iter().enumerate() {
                let Ok(site) = m.atom_id(&name) else { continue };
                let flag = &mut all[site];
                match ty {
                    "rotor" | "riding" if i > 0 => {
                        flag.rider = true;
                        flag.linked_u = true
                    }
                    "rotor_xyz" | "riding_xyz" if i > 0 => flag.rider = true,
                    "uiso_ratio" if i > 0 => flag.linked_u = true,
                    "rigid_body" => flag.rigid = true,
                    "equal_xyz" if i > 0 => flag.rigid = true,
                    "equal_adp" if i > 0 => flag.linked_u = true,
                    "occupancy_variable" | "equal_occupancy" | "occupancy_sum" => {
                        flag.occupancy = true
                    }
                    "distance" | "angle" | "similar_distance" | "dihedral" | "planarity"
                    | "signed_volume" => flag.position_restraint = true,
                    "rigid_bond" | "enhanced_rigid_bond" | "similar_adp" | "isotropic_adp" => {
                        flag.adp_restraint = true
                    }
                    _ => (),
                }
            }
        }
    }
    Ok(all)
}
fn hydrogen_code(types: &[(bool, &'static str)]) -> Option<&'static str> {
    let first = types.first()?.1;
    if types.iter().all(|v| v.1 == first) {
        return Some(first);
    }
    if types.iter().any(|v| v.0) && types.iter().all(|v| !v.0 || v.1 == "constr") {
        let other = types
            .iter()
            .filter(|v| !v.0)
            .map(|v| v.1)
            .collect::<BTreeSet<_>>();
        let mixed = other.contains("constr");
        if other.len() == 1 + usize::from(mixed) {
            let source = other.iter().find(|s| **s != "constr").copied()?;
            return Some(match (source, mixed) {
                ("refall", false) => "hetero",
                ("refall", true) => "hetero-mixed",
                ("refxyz", false) => "heteroxyz",
                ("refxyz", true) => "heteroxyz-mixed",
                ("refU", false) => "heteroU",
                ("refU", true) => "heteroU-mixed",
                ("noref", false) => "heteronoref",
                ("noref", true) => "heteronoref-mixed",
                _ => "mixed",
            });
        }
    }
    Some("mixed")
}
pub(crate) fn annotate(b: &mut Block, m: &Model, g: &Graph, r: &mut Report) -> Result<()> {
    let all = flags(b, m)?;
    let mut types = vec![];
    let mut details = Vec::new();
    let group = b.loops["atom_site_label"];
    let pos = "atom_site_refinement_flags_posn";
    let adp = "atom_site_refinement_flags_adp";
    let occ = "atom_site_refinement_flags_occupancy";
    for tag in [pos, adp, occ] {
        b.columns.remove(tag);
        b.loops.remove(tag);
    }
    for (i, x) in m.atoms.iter().enumerate() {
        let f = &all[i];
        let special = x.mult < m.ops.len();
        let code = |bits: &[(bool, char)]| {
            let s: String = bits
                .iter()
                .filter_map(|(set, v)| set.then_some(*v))
                .collect();
            if s.is_empty() { ".".to_string() } else { s }
        };
        b.push(
            pos,
            code(&[
                (f.position_restraint, 'D'),
                (f.rigid, 'G'),
                (f.rider, 'R'),
                (special, 'S'),
            ]),
            group,
        );
        b.push(
            adp,
            code(&[(special && x.aniso.is_some(), 'T'), (f.adp_restraint, 'U')]),
            group,
        );
        b.push(occ, if f.occupancy { "P" } else { "." }, group);
        if !x.h() {
            continue;
        }
        let free = |field: &str| match b
            .row(&format!("ariadne_atom_site_refine_{field}"), x.row)
            .to_ascii_lowercase()
            .as_str()
        {
            "1" | "true" | "yes" => Some(true),
            "0" | "false" | "no" => Some(false),
            _ => None,
        };
        let xyz = free("xyz").map(|v| v && !f.rider && !f.rigid);
        let u = free("u").map(|v| v && !f.linked_u);
        let state = match (xyz, u) {
            (Some(true), Some(true)) => "refall",
            (Some(true), Some(false)) => "refxyz",
            (Some(false), Some(true)) => "refU",
            (Some(false), Some(false)) if f.rider || f.rigid || f.linked_u => "constr",
            (Some(false), Some(false)) => "noref",
            _ => "undef",
        };
        let heavy = g.adj[m.origin[i]]
            .iter()
            .filter(|edge| !m.atom(edge.to).h())
            .collect::<Vec<_>>();
        let carbon = heavy.len() == 1 && m.atom(heavy[0].to).el == "C";
        types.push((carbon, state));
        details.push(json!({"site":x.label,"state":state,"independent_xyz":xyz,"independent_U":u,"riding":f.rider,"constrained_U":f.linked_u}));
    }
    if let Some(k) = hydrogen_code(&types) {
        b.set("refine_ls_hydrogen_treatment", k);
        r.put("hydrogen_treatment", json!({"code":k,"sites":details}));
    }
    if b.get("exptl_crystal_density_diffrn").is_empty() {
        let z = b.num("cell_formula_units_z");
        let mass = b.num("chemical_formula_weight");
        if mass > 0. && z > 0. {
            b.set(
                "exptl_crystal_density_diffrn",
                format!("{:.5}", mass * z / (0.602214076 * m.c.volume)),
            )
        }
    }
    if b.get("exptl_crystal_f_000").is_empty()
        && b.embedded("fab").is_empty()
        && b.get("chemical_formula_sum").is_empty() == false
        && let Ok(formula) = crate::model::formula(b.get("chemical_formula_sum"))
    {
        let z = b.num("cell_formula_units_z");
        let e = formula
            .iter()
            .map(|(el, q)| q * ELEMENTS[el].z as f64)
            .sum::<f64>()
            * z;
        if e > 0. && e.is_finite() {
            b.set("exptl_crystal_f_000", format!("{e:.3}"));
            r.info("F000_source", "formula and Z, neutral electron count")
        }
    }
    Ok(())
}

fn wrapped(text: &str) -> String {
    let mut out = String::new();
    let mut col = 0;
    for s in text.split_whitespace() {
        if col > 0 {
            if col + 1 + s.len() > 77 {
                out.push('\n');
                col = 0
            } else {
                out.push(' ');
                col += 1
            }
        }
        out.push_str(s);
        col += s.len()
    }
    if out.len() > 77 && !out.contains('\n') {
        out.push('\n')
    }
    out
}
fn shorten(b: &mut Block) {
    for (tag, column) in &mut b.columns {
        let decimals = if tag.starts_with("atom_site_fract_") {
            Some(7)
        } else if tag.starts_with("atom_site_aniso_u_") || tag == "atom_site_u_iso_or_equiv" {
            Some(6)
        } else if tag == "atom_site_occupancy" {
            Some(5)
        } else if tag.starts_with("refine_ls_r_factor")
            || tag.starts_with("refine_ls_wr_factor")
            || tag.starts_with("refine_ls_goodness_of_fit")
            || tag == "refine_ls_restrained_s_all"
        {
            Some(5)
        } else if tag.starts_with("refine_diff_density_")
            || tag.starts_with("diffrn_reflns_theta_")
            || tag == "exptl_crystal_density_diffrn"
        {
            Some(4)
        } else if tag == "twin_individual_mass_fraction_refined"
            || tag == "refine_ls_abs_structure_flack"
            || tag == "refine_ls_extinction_coef"
            || tag.starts_with("diffrn_measured_fraction_")
        {
            Some(6)
        } else {
            None
        };
        if let Some(n) = decimals {
            for x in column.iter_mut() {
                let value = cif::number(x);
                if !value.is_finite() {
                    continue;
                }
                if tag == "atom_site_occupancy" && value == 1. && !x.contains('(') {
                    *x = "1".into();
                    continue;
                }
                *x = tables::display(value, cif::su(x), n);
            }
        }
        if !b.loops.contains_key(tag)
            && let Some(x) = column.first_mut()
            && x.len() > 77
            && matches!(
                tag.as_str(),
                "refine_special_details"
                    | "refine_ls_weighting_details"
                    | "refine_ls_abs_structure_details"
                    | "iucr_refine_reflections_details"
                    | "refine_ls_extinction_expression"
                    | "exptl_absorpt_process_details"
                    | "chemical_formula_moiety"
                    | "chemical_formula_sum"
                    | "geom_special_details"
            )
        {
            *x = wrapped(x);
        }
    }
}
pub fn write(path: &Path, b: &Block, m: &Model, g: &Graph, a: &Args, r: &mut Report) -> Result<()> {
    let mut out = b.clone();
    // Analysis-only constraints, high precision restart and embedded factor
    // archives are kept in analysis.cif and separate numerical artifacts.
    let keep =
        |s: &str| !s.starts_with("ariadne_") && !s.starts_with("shelx_") && !s.starts_with("geom_");
    out.columns.retain(|k, _| keep(k));
    out.loops.retain(|k, _| keep(k));
    // Separate table groups from the IDs reserved by the geometry writer.
    let ids: BTreeSet<_> = out.loops.values().copied().collect();
    let mapping = ids
        .into_iter()
        .enumerate()
        .map(|(i, id)| (id, 30 + i))
        .collect::<BTreeMap<_, _>>();
    for group in out.loops.values_mut() {
        *group = mapping[group]
    }
    if m.covariance.is_some() {
        out.set("geom_special_details","Geometry uncertainties use the projected atomic covariance and available cell standard uncertainties. The cell and refined structural parameters are treated as independent.");
    }
    if b.has("ariadne_domain_id") && !b.has("twin_individual_id") {
        let f = b
            .col("ariadne_domain_fraction")
            .iter()
            .map(|v| tables::display(cif::number(v), cif::su(v), 6))
            .collect::<Vec<_>>();
        out.set("refine_special_details",format!("Same-phase joint refinement of indexed overlaps. Domain fractions in input order {}. Agreement indices use observed and calculated totals.",f.join(", ")));
    }
    if !b.embedded("fab").is_empty() {
        let note = out.get("refine_special_details");
        out.set("refine_special_details",format!("{note} Complex partial structure factors from solvent.fab contributed to the calculated amplitudes.").trim());
    }
    let counts = tables::publication_geometry(m, b, g, a, &mut out)?;
    shorten(&mut out);
    let text = formats::block_text(&out)?;
    let width = text.lines().map(|v| v.chars().count()).max().unwrap_or(0);
    let parsed = cif::parse(&text)?
        .pop()
        .context("invalid publication block")?;
    anyhow::ensure!(
        parsed.col("atom_site_label") == b.col("atom_site_label"),
        "lost atom labels when writing the publication CIF"
    );
    files::save(path, text.as_bytes())?;
    r.put("publication",json!({"file":"publication.cif","geometry":counts,"max_line_width":width,
        "sites":m.atoms.len(),"hydrogen_treatment":b.get("refine_ls_hydrogen_treatment"),
        "uncertainties":if m.covariance.is_some(){"projected covariance and available cell s.u."}else{"available input uncertainties"}}));
    Ok(())
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn classify_by_parameterization() {
        assert_eq!(
            hydrogen_code(&[(false, "refxyz"), (false, "refxyz")]),
            Some("refxyz")
        );
        assert_eq!(
            hydrogen_code(&[(false, "refxyz"), (true, "constr")]),
            Some("heteroxyz")
        );
        assert_eq!(
            hydrogen_code(&[(false, "refxyz"), (false, "constr"), (true, "constr")]),
            Some("heteroxyz-mixed")
        );
        assert_eq!(
            hydrogen_code(&[(false, "refall"), (false, "refxyz")]),
            Some("mixed")
        );
        assert_eq!(hydrogen_code(&[]), None);
    }
}
