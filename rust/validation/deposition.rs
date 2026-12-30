//! Consistency between model, refinement metadata and submitted geometry.
use super::*;

pub(super) fn inspect(b: &Block, m: &Model, r: &mut Report) {
    let mut computed = vec![];
    let mut negative = vec![];
    let mut h_labels = HashSet::new();
    let mut any_adp_su = false;
    let refined =
        b.num("refine_ls_number_parameters") > 0. || b.num("refine_ls_number_reflns") > 0.;
    if refined
        && !b.has("atom_site_aniso_label")
        && m.atoms
            .iter()
            .any(|x| !x.h() && x.u.is_some() && x.occ > 0.)
    {
        r.plat(210, 'B', "Only isotropic displacement parameters reported");
        r.evidence(json!({"field":if b.has("atom_site_u_iso_or_equiv"){"_atom_site_u_iso_or_equiv"}else{"_atom_site_b_iso_or_equiv"},
        "non_h_sites":m.atoms.iter().filter(|x|!x.h() && x.u.is_some()).count()}));
    }
    for (tag, code) in [("atom_site_label", 798), ("atom_site_aniso_label", 799)] {
        for (row, label) in b.col(tag).iter().enumerate() {
            if !label.is_empty() && label.bytes().all(|b| b.is_ascii_digit()) {
                r.plat(
                    code,
                    'C',
                    format!("Entirely numeric atom label {label} in _{tag}"),
                );
                r.evidence(json!({"atom":label,"field":format!("_{tag}"),"row":row+1}));
            }
        }
    }
    for atom in &m.atoms {
        let flag = b.row("atom_site_calc_flag", atom.row);
        if refined
            && !atom.h()
            && atom.mult == m.ops.len()
            && atom.occ > 0.
            && !matches!(
                flag.to_ascii_lowercase().as_str(),
                "calc" | "c" | "calculated" | "dummy" | "dum"
            )
            && b.has("atom_site_fract_x")
        {
            for (axis, name) in ["x", "y", "z"].iter().enumerate() {
                if atom.sigma[axis] <= 0. {
                    let tag = format!("_atom_site_fract_{name}");
                    r.plat(
                        161 + axis,
                        'C',
                        format!(
                            "{} lacks a positive standard uncertainty for fractional {name}",
                            atom.label
                        ),
                    );
                    r.evidence(json!({"atom":atom.label,"field":tag,"row":atom.row+1,"fractional":atom.p[axis],
                        "general_position":true,"reported":b.row(&tag,atom.row)}));
                }
            }
        }
        if matches!(
            flag.to_ascii_lowercase().as_str(),
            "calc" | "c" | "calculated"
        ) && atom.sigma.max() > 0.
        {
            computed.push(
                json!({"atom":atom.label,"cif_line":b.source_line("atom_site_calc_flag",atom.row),
                "calculation_flag":flag,"fractional_su":atom.sigma.as_slice()}),
            )
        }
        if atom.symmetry_disorder() {
            negative.push(
                json!({"atom":atom.label,"group":atom.group,"assembly":atom.assembly,
                "cif_line":b.source_line("atom_site_disorder_group",atom.row)}),
            )
        }
        if atom.h() {
            h_labels.insert(atom.label.to_ascii_lowercase());
        }
        any_adp_su |= atom.err.iter().any(|&x| x > 0.);
    }
    if !computed.is_empty() {
        let n = computed.len();
        r.plat(
            166,
            if n > 10 { 'A' } else { 'C' },
            format!("Coordinates with s.u. on {n} calculated sites"),
        );
        r.evidence(json!({"field":"_atom_site_calc_flag","cif_line":computed[0]["cif_line"],"sites":computed,"count":n}))
    }
    if !negative.is_empty() && r.era() >= 201601 {
        r.plat(
            789,
            'G',
            format!("{} sites with negative disorder group", negative.len()),
        );
        r.evidence(json!({"field":"_atom_site_disorder_group","cif_line":negative[0]["cif_line"],
            "interpretation":"component subject to symmetry disorder","count":negative.len(),"sites":negative}))
    }
    if any_adp_su {
        for atom in &m.atoms {
            if let Some(u) = atom.aniso
                && atom.err.iter().all(|&e| e == 0.)
                && !atom.h()
                && atom.occ > 0.
            {
                let k = "atom_site_aniso_label";
                let line = b
                    .col(k)
                    .iter()
                    .position(|s| s.eq_ignore_ascii_case(&atom.label))
                    .and_then(|i| b.source_line(k, i));
                r.plat(
                    218,
                    'C',
                    format!(
                        "{} all six Uij components lack standard uncertainties",
                        atom.label
                    ),
                );
                r.evidence(json!({"atom":atom.label,"cif_line":line,"Uij_A2":u,
                    "components":["11","22","33","12","13","23"],"components_without_su":6,
                    "review":"Check fixed displacement tensors and the deposited uncertainty fields"}))
            }
        }
    }
    if !h_labels.is_empty()
        && b.has("geom_angle")
        && b.has("geom_angle_atom_site_label_1")
        && b.has("geom_angle_atom_site_label_3")
        && !["1", "3"].iter().any(|j| {
            b.col(&format!("geom_angle_atom_site_label_{j}"))
                .iter()
                .any(|s| h_labels.contains(&s.to_ascii_lowercase()))
        })
    {
        r.plat(762, 'C', "Angle table contains no X–Y–H or H–Y–H angles");
        r.evidence(json!({"field":"_geom_angle","angle_rows":b.col("geom_angle").len(),"hydrogen_sites":h_labels.len()}))
    }
    if r.current() {
        let key = "diffrn_radiation_type";
        let kind = b.get(key).to_ascii_uppercase().replace(' ', "");
        let wl = b.num("diffrn_radiation_wavelength");
        let nominal = [
            ("MOK", 0.71073),
            ("CUK", 1.54178),
            ("AGK", 0.56087),
            ("GAK", 1.34139),
            ("COK", 1.78897),
            ("FEK", 1.93735),
            ("CRK", 2.29090),
        ];
        if !kind.is_empty()
            && wl > 0.
            && !matches!(
                b.get("diffrn_radiation_probe")
                    .to_ascii_lowercase()
                    .as_str(),
                "electron" | "neutron"
            )
        {
            let code = nominal.iter().find(|(k, _)| kind.starts_with(k));
            let characteristic = nominal.iter().find(|(_, d)| (wl - d).abs() < 0.0002);
            let nonstandard = code.is_none() && characteristic.is_some();
            if code.is_some_and(|(_, d)| (wl - d).abs() > 0.02) || nonstandard && !r.scientific() {
                r.plat(
                    9,
                    'G',
                    format!(
                        "Verify radiation designation {} and wavelength {wl} A",
                        b.get(key)
                    ),
                );
                r.evidence(json!({"field":format!("_{key}"),"type":b.get(key),"wavelength_A":wl,
                    "expected_wavelength_A":code.map(|(_,d)|d),"matching_anode":characteristic.map(|(k,_)|k),
                    "nonstandard_designation":nonstandard}))
            }
        }
    }
    let key = "refine_ls_extinction_coef";
    let x = b.num(key);
    let u = su(b.get(key));
    if x.is_finite() && u > 0. && u.is_finite() {
        let z = x / u;
        r.metric("extinction_over_su", z);
        if z <= 3.30 + 1e-9 {
            let level = if z < 1. {
                'A'
            } else if z < 2.5 {
                'B'
            } else {
                'C'
            };
            r.plat(
                31,
                level,
                format!("Refined extinction coefficient {:.3} sigma", z.max(0.)),
            );
            r.evidence(json!({"field":format!("_{key}"),"value":x,"su":u,"signed_z":z,"display_z":z.max(0.)}))
        }
    }
    let max = b.num("diffrn_measured_fraction_theta_max");
    let full = b.num("diffrn_measured_fraction_theta_full");
    let theta = b.num("diffrn_reflns_theta_max");
    let tf = b.num("diffrn_reflns_theta_full");
    if tf >= theta - 0.001 && theta > 0. && (full - max).abs() > 0.002000001 && r.current() {
        r.plat(
            18,
            'C',
            format!("Fraction at full theta {full:.5} differs from {max:.5} at maximum theta"),
        );
        r.evidence(json!({"field":"_diffrn_measured_fraction_theta_full","fraction_full":full,"fraction_max":max,
            "theta_full_deg":tf,"theta_max_deg":theta}))
    }
}
