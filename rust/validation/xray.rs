//! Atomic attenuation at the experimental wavelength. Cross sections are
//! in barn per atom. 1 barn / Å³ = 10² m⁻¹ = 0.1 mm⁻¹.
use super::*;

#[derive(serde::Deserialize)]
struct Reference {
    edges: Vec<f64>,
    values: Vec<[f64; 4]>,
}
static TABLE: LazyLock<BTreeMap<String, Reference>> = LazyLock::new(|| {
    serde_json::from_str(include_str!("../../assets/xray.json")).expect("X-ray coefficient table")
});

fn interpolate(el: &str, wl: f64) -> Option<[f64; 3]> {
    let table = TABLE.get(if el == "D" { "H" } else { el })?;
    let i = table.values.partition_point(|r| r[0] < wl);
    let &[x, s, f, g] = table.values.get(i)?;
    if (x - wl).abs() < 1e-10 {
        return Some([s, f, g]);
    }
    let &[x0, s0, f0, g0] = table.values.get(i.checked_sub(1)?)?;
    if table.edges.iter().any(|&e| x0 <= e && e <= x) {
        return None;
    }
    let a = (wl / x0).ln() / (x / x0).ln();
    Some([s0 * (s / s0).powf(a), f0 + a * (f - f0), g0 + a * (g - g0)])
}
fn coefficient(atoms: &BTreeMap<String, f64>, volume: f64, wl: f64) -> Option<f64> {
    let sum = atoms
        .iter()
        .try_fold(0., |v, (el, n)| Some(v + n * interpolate(el, wl)?[0]))?;
    let mu = 0.1 * sum / volume;
    (mu > 0. && mu.is_finite()).then_some(mu)
}

pub(super) fn analyze(b: &Block, m: &Model, r: &mut Report) {
    let wl = b.num("diffrn_radiation_wavelength");
    if !(0.25..=2.5).contains(&wl)
        || matches!(
            b.get("diffrn_radiation_probe")
                .to_ascii_lowercase()
                .as_str(),
            "electron" | "neutron"
        )
    {
        return;
    }
    let volume = m.c.volume;
    let z = b.num("cell_formula_units_Z");
    let declared = formula(b.get("chemical_formula_sum"))
        .ok()
        .filter(|_| z > 0.)
        .and_then(|atoms| coefficient(&atoms, volume / z, wl));
    let sites = coefficient(&m.counts, volume, wl);
    if let Some(mu) = sites {
        r.metric("mu_from_sites_mm_inverse", mu)
    }
    if let Some(mu) = declared {
        r.metric("mu_from_formula_mm_inverse", mu)
    }
    let reported = b.num("exptl_absorpt_coefficient_mu");
    let solvent = r.info.contains_key("solvent_mask");
    let selected = if r.scientific() {
        declared.or(sites)
    } else {
        sites
    };
    let mut ev = json!({"field":"_exptl_absorpt_coefficient_mu","reported_mm_inverse":opt(reported),
        "from_sites_mm_inverse":sites,"from_formula_mm_inverse":declared,"wavelength_A":wl,
        "volume_A3":volume,"Z":opt(z),"solvent_mask":solvent,"calculated_mm_inverse":selected,
        "selected_composition":if r.scientific()&&declared.is_some(){"formula"}else{"sites"},
        "method":"0.1 times total atomic cross sections in barn per unit cell divided by volume in cubic angstrom. xraylib 4.3.0 CSb_Total"});
    if let Some(calc) = selected
        && reported > 0.
        && reported.is_finite()
    {
        let pct = 100. * (calc / reported - 1.).abs();
        ev["relative_difference_percent"] = json!(pct);
        // Suppress differences within the last printed digit for small mu.
        let rounding = b
            .get("exptl_absorpt_coefficient_mu")
            .split('(')
            .next()
            .and_then(|s| s.split_once('.'))
            .map_or(0., |(_, v)| 0.5 * 10f64.powi(-(v.len().min(12) as i32)));
        if pct > 1. && (calc - reported).abs() > rounding + 1e-10 {
            let level = if solvent && (!r.scientific() || declared.is_none()) {
                'G'
            } else {
                grade(pct, [1., 5., 10.])
            };
            r.plat(
                51,
                level,
                format!(
                    "Linear attenuation {calc:.5} vs {reported:.5} mm^-1, deviation {pct:.2} %"
                ),
            );
            r.evidence(ev.clone())
        }
    }
    r.put("attenuation", ev);
    // Compare explicit off-anode values independently of the actual factors
    // used to calculate Fc. Omit comparisons close to absorption edges.
    let synchrotron = [
        "diffrn_radiation_type",
        "diffrn_radiation_source",
        "diffrn_source",
    ]
    .iter()
    .any(|key| b.get(key).to_ascii_lowercase().contains("synchrotron"));
    if !synchrotron {
        return;
    }
    let mut dispersion = vec![];
    for (i, symbol) in b.col("atom_type_symbol").iter().enumerate() {
        let Some(name) = element(symbol, false) else {
            continue;
        };
        let Some(t) = TABLE.get(&name) else { continue };
        if t.edges.iter().any(|e| (wl / e - 1.).abs() < 0.003) {
            continue;
        }
        let Some([_, fp, fpp]) = interpolate(&name, wl) else {
            continue;
        };
        for (tag, v, component) in [
            ("atom_type_scat_dispersion_real", fp, "f'"),
            ("atom_type_scat_dispersion_imag", fpp, "f''"),
        ] {
            let reported = b.n(tag, i);
            if !reported.is_finite() {
                continue;
            }
            let delta = reported - v;
            let record = json!({"atom_type":symbol,"component":component,"field":format!("_{tag}"),"cif_line":b.source_line(tag,i),
                "wavelength_A":wl,"reported_e":reported,"reference_e":v,"difference_e":delta,"reference":"Cromer–Liberman, neutral atom"});
            if delta.abs() > 0.005f64.max(0.1 * v.abs()) {
                r.plat(
                    984,
                    'G',
                    format!("{symbol} {component} {reported:.4} vs atomic estimate {v:.4} e"),
                );
                r.evidence(record.clone())
            }
            dispersion.push(record)
        }
    }
    if !dispersion.is_empty() {
        r.put("dispersion_reference", dispersion)
    }
}
