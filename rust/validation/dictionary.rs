//! IUCr dictionary-level checks kept separate from standalone validation.
use super::*;

pub(super) fn iucr_metadata(b: &Block, m: &Model, r: &mut Report) {
    if b.get("diffrn_measurement_method").trim().is_empty()
        && (b.has("diffrn_reflns_number") || b.has("diffrn_reflns_theta_max"))
        && !b.columns.keys().any(|k| k.starts_with("pd_"))
    {
        r.typed('A', "DIFF005", "1", "Missing _diffrn_measurement_method");
        r.evidence(json!({"field":"_diffrn_measurement_method","cif_line":b.source_line("diffrn_measurement_method",0)}))
    }
    let theta = b.num("diffrn_reflns_theta_max");
    let wavelength = b.num("diffrn_radiation_wavelength");
    let resolution = theta.to_radians().sin() / wavelength;
    if (0.0..=90.).contains(&theta)
        && wavelength > 0.
        && resolution < 0.550
        && !matches!(
            b.get("diffrn_radiation_probe")
                .to_ascii_lowercase()
                .as_str(),
            "electron" | "neutron"
        )
    {
        r.typed(
            'A',
            "THETM01",
            "3",
            format!("sin(theta_max)/lambda = {resolution:.4} A^-1 is less than 0.550"),
        );
        r.evidence(json!({"theta_max_deg":theta,"wavelength_A":wavelength,"sin_theta_over_lambda":resolution,
            "cif_line":b.source_line("diffrn_reflns_theta_max",0)}))
    }
    friedel_estimate(b, m, r, resolution);
    absolute_structure(b, m, r);
    let z = b.num("cell_formula_units_Z");
    let mr = b.num("chemical_formula_weight");
    if !(z > 0. && mr > 0.) {
        return;
    }
    let components = m
        .counts
        .iter()
        .map(|(el, n)| {
            let mass = ELEMENTS[el].mass;
            json!({"element":el,"sites_per_formula":n/z,"mass_Da":mass,"sub_total_Da":mass*n/z})
        })
        .collect::<Vec<_>>();
    let sites = m
        .counts
        .iter()
        .map(|(el, n)| ELEMENTS[el].mass * n)
        .sum::<f64>()
        / z;
    let source = b.source_line("chemical_formula_weight", 0);
    if sites > 0. {
        let ratio = mr / sites;
        r.metric("mass_from_sites_Da", sites);
        if (ratio - 1.).abs() > 0.01 {
            let severity = grade((ratio - 1.).abs(), [0.01, 0.05, 0.10]);
            r.typed(
                severity,
                "CHEMW03",
                "2",
                format!("Reported formula mass {mr:.3} vs atom sites per Z {sites:.3} Da"),
            );
            r.evidence(
                json!({"cif_line":source,"reported":mr,"calculated":sites,"Z":z,"ratio":ratio,
                "by_element":components,"solvent_mask":r.info.contains_key("solvent_mask")}),
            )
        }
    }
    if let Some(&weight) = r.metrics.get("formula_Mr").filter(|v| **v > 0.) {
        let delta = (weight - mr).abs();
        let ratio = mr / weight;
        r.findings.retain(|f| f.id != "CHEM.MASS");
        if (ratio - 1.).abs() > 0.01 {
            r.typed(
                grade((ratio - 1.).abs(), [0.01, 0.05, 0.10]),
                "CHEMW01",
                "1",
                format!("Formula mass ratio {ratio:.5} from reported Mr and _chemical_formula_sum"),
            );
            r.evidence(json!({"cif_line":source,"reported":mr,"calculated":weight,"ratio":ratio}))
        }
        if delta > 1. {
            r.typed(
                'C',
                "CHEMW01",
                "1",
                format!("Formula mass discrepancy of {delta:.3} Da exceeds 1 Da"),
            );
            r.evidence(
                json!({"cif_line":source,"reported":mr,"calculated":weight,"difference_Da":delta}),
            )
        }
    }
    let reported = b.num("exptl_crystal_density_diffrn");
    let density = mr * z / (0.602214076 * m.c.volume);
    if reported > 0. && density > 0. && (reported / density - 1.).abs() > 0.01 {
        r.typed(
            grade((reported / density - 1.).abs(), [0.01, 0.05, 0.10]),
            "DENSD01",
            "1",
            format!("Reported density {reported:.4} vs {density:.4} g/cm3 from Mr, Z and V"),
        );
        r.evidence(
            json!({"reported":reported,"calculated":density,"Z":z,"Mr":mr,"V_A3":m.c.volume,
            "cif_line":b.source_line("exptl_crystal_density_diffrn",0)}),
        )
    }
}

/// The coordinate must be symmetry constrained. A freely refined value
/// rounded to .3333 is insufficient evidence for a special position.
pub(super) fn special_fraction_digits(b: &Block, m: &Model, r: &mut Report) {
    if m.ops.len() < 2 {
        return;
    }
    for x in &m.atoms {
        let mut p = x.p;
        let mut test = Vec::new();
        for j in 0..3 {
            let tag = [
                "atom_site_fract_x",
                "atom_site_fract_y",
                "atom_site_fract_z",
            ][j];
            let text = b.row(tag, x.row);
            let Some((_, tail)) = text.split_once('.') else {
                continue;
            };
            if !(3..=4).contains(&tail.len()) || !tail.bytes().all(|v| v.is_ascii_digit()) {
                continue;
            }
            let n = (3. * x.p[j]).round();
            let target = n / 3.;
            if n.rem_euclid(3.) < 0.5 || (x.p[j] - target).abs() > 10f64.powi(-(tail.len() as i32))
            {
                continue;
            }
            p[j] = target;
            test.push((j, tag, text));
        }
        for (j, tag, text) in test {
            if let Some(op) = m.ops.iter().find(|op| {
                let d = op.apply(p) - p;
                (d - d.map(f64::round)).amax() < 1e-7
                    && (0..3).any(|a| op.rot[(a, j)] != i32::from(a == j))
            }) {
                r.plat(
                    101 + j,
                    'B',
                    format!(
                        "Limited precision for {} fractional {} coordinate {text}",
                        x.label,
                        ["x", "y", "z"][j]
                    ),
                );
                r.evidence(json!({"atom":x.label,"field":format!("_{tag}"),"cif_line":b.source_line(tag,x.row),
                    "input":text,"exact_fraction_candidate":p[j],"operation":op.xyz(),"fractional":x.p.as_slice()}))
            }
        }
    }
}
/// The older IUCr test inferred a Friedel-pair count from the reported
/// total. A missing singleton lowers this estimate. Keep it distinct from
/// the measured pair count obtained directly from reflection records.
fn friedel_estimate(b: &Block, m: &Model, r: &mut Report, stol: f64) {
    if r.era() >= 201301
        || m.ops.iter().any(|o| o.rot == -IM::identity())
        || !(0.0..=5.).contains(&stol)
        || stol <= 0.
    {
        return;
    }
    let total = b.num("reflns_number_total");
    if !(total > 0. && total.fract() == 0.) {
        return;
    }
    let Ok(unique) = crate::diffraction::enumerate(&m.c, &m.ops, 0.5 / stol, true) else {
        return;
    };
    if unique.is_empty() {
        return;
    }
    let expected = unique.len();
    let maximum: H = std::array::from_fn(|axis| (2. * stol * m.c.p[axis] + 1e-6).floor() as i32);
    let extent = ["h", "k", "l"].map(|axis| {
        let reported =
            ["min", "max"].map(|end| b.num(&format!("diffrn_reflns_limit_{axis}_{end}")));
        reported
            .iter()
            .all(|v| v.is_finite())
            .then(|| reported[0].abs().max(reported[1].abs()))
    });
    let extra = (total - expected as f64).max(0.);
    let fraction = extra / expected as f64;
    let info = json!({"field":"_reflns_number_total","cif_line":b.source_line("reflns_number_total",0),
        "total":total,"theta_max_deg":b.num("diffrn_reflns_theta_max"),"sin_theta_over_lambda":stol,
        "unique_count_Friedel_merged":expected,"estimated_Friedel_pairs":extra,
        "estimated_fraction":fraction,"reported_abs_max_hkl":extent,"calculated_abs_max_hkl":maximum,
        "estimate_method":"reported total minus unique allowed indices within theta_max"});
    r.put("archive_Friedel_estimate", &info);
    if extent
        .iter()
        .zip(maximum)
        .any(|(v, h)| v.is_some_and(|n| (n - h as f64).abs() > 2.))
    {
        r.typed(
            'G',
            "REFLT03",
            "1",
            format!("Expected index limits {maximum:?} differ from the reported ranges"),
        );
    } else if extra > 0. && fraction <= 1.05 {
        r.typed('G',"REFLT03","4",format!("Verify the estimated {extra:.0} Friedel pairs against the measured data ({:.1}% of {expected} unique indices)",100.*fraction))
    } else {
        return;
    }
    r.evidence(info)
}

fn absolute_structure(b: &Block, m: &Model, r: &mut Report) {
    if m.ops.iter().any(|o| o.rot == -IM::identity()) {
        return;
    }
    let key = "refine_ls_abs_structure_flack";
    let x = b.num(key);
    let sigma = su(b.get(key));
    let sigma = if sigma.is_finite() {
        sigma
    } else {
        b.num("refine_ls_abs_structure_flack_su")
    };
    if !x.is_finite() || !sigma.is_finite() || sigma <= 0. {
        return;
    }
    let issue = if x < -0.20 || x > 1.20 {
        "Estimate outside the physical inversion fraction range"
    } else if (x - 0.5).abs() <= 0.1 && (x - 0.5).abs() <= 2. * sigma {
        "Ambiguous absolute structure near equal inversion fractions"
    } else {
        return;
    };
    r.typed(
        'C',
        "STRVA01",
        "4",
        format!("{issue}, Flack x = {x:.4}, s.u. = {sigma:.4}"),
    );
    r.evidence(json!({"field":format!("_{key}"),"cif_line":b.source_line(key,0),"Flack_x":x,
        "su":sigma,"distance_from_half_su":(x-0.5).abs()/sigma,"interval_2su":[x-2.*sigma,x+2.*sigma]}))
}
