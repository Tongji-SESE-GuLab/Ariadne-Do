//! Numerical consistency, experiment metadata, displacement and geometry checks.
use crate::{
    cif::{Block, number, su},
    graph::{Bins, Graph},
    lattice::*,
    model::*,
    report::*,
};
use regex::Regex;
use serde_json::json;
use std::{
    collections::{BTreeMap, BTreeSet, HashSet},
    sync::LazyLock,
};
mod aryl;
pub(crate) mod cell;
mod deposition;
mod directives;
mod methyl;
mod xray;
pub fn grade(v: f64, limits: [f64; 3]) -> char {
    for (i, k) in limits.into_iter().rev().enumerate() {
        if v > k {
            return ['A', 'B', 'C'][i];
        }
    }
    'G'
}
/// Submission metadata have a global scope and a separate IUCr summary.
/// An edited deposited CIF may no longer contain the original requested
/// journal. Its assigned journal identifies the publication in archive mode.
pub struct Submission {
    authors: usize,
    contact: bool,
    contact_field: bool,
    requested: bool,
    journal: String,
}
impl Submission {
    pub fn read(b: &Block) -> Self {
        Self {
            authors: b
                .col("publ_author_name")
                .iter()
                .filter(|v| !matches!(v.trim(), "" | "." | "?"))
                .count(),
            contact: !b.get("publ_contact_author_name").trim().is_empty(),
            contact_field: b.has("publ_contact_author_name"),
            requested: !b.get("publ_requested_journal").trim().is_empty(),
            journal: b.get("journal_name_full").to_lowercase(),
        }
    }
    pub fn check(&self, r: &mut Report, explicit: bool) {
        let archive = r.info.get("rules").is_some_and(|s| s == "archive");
        let historical = archive
            && self.journal.contains("acta crystallographica")
            && self.journal.contains("section e")
            && self.authors > 0;
        if !explicit && !historical {
            return;
        }
        let contact_missing = !self.contact && (explicit || self.contact_field);
        let missing_journal = !self.requested && (explicit || contact_missing);
        let legacy = (201501..202201).contains(&r.era());
        r.info(
            "publication_section",
            if explicit {
                "requested"
            } else {
                "inferred from archive metadata"
            },
        );
        let entries = [
            (
                contact_missing,
                "PUBL003",
                "Missing contact author name",
                "_publ_contact_author_name",
            ),
            (
                missing_journal,
                "PUBL006",
                "Missing requested journal",
                "_publ_requested_journal",
            ),
            (
                legacy && self.authors > 5,
                "PUBL024",
                "More than five authors, state their contributions",
                "_publ_author_name",
            ),
        ];
        for (bad, code, message, field) in entries {
            if !bad {
                continue;
            }
            r.typed('A', code, "1", message);
            r.evidence(json!({"tag":field,"author_count":self.authors,"block":"GLOBAL"}));
            r.findings.last_mut().unwrap().section = "publication".into()
        }
    }
}
pub fn basic(b: &Block, m: Option<&Model>, r: &mut Report, required: bool) {
    r.info("mode", if required { "experiment" } else { "model" });
    if required {
        for tag in [
            "chemical_formula_sum",
            "chemical_formula_weight",
            "cell_formula_units_Z",
            "cell_volume",
            "diffrn_radiation_wavelength",
            "diffrn_reflns_theta_max",
            "diffrn_ambient_temperature",
            "refine_ls_R_factor_gt",
            "refine_ls_wR_factor_ref",
            "refine_ls_goodness_of_fit_ref",
            "refine_ls_number_reflns",
            "refine_ls_number_parameters",
            "refine_diff_density_max",
            "refine_diff_density_min",
        ] {
            if b.get(tag).is_empty()
                && (tag != "diffrn_ambient_temperature"
                    || b.get("cell_measurement_temperature").is_empty())
            {
                r.add('C', "EXP.MISSING", format!("Missing _{tag}"))
            }
        }
        if b.first(&[
            "diffrn_measured_fraction_theta_max",
            "diffrn_measured_fraction_theta_full",
        ])
        .is_empty()
        {
            r.add('C', "EXP.MISSING", "Missing reflection completeness")
        }
        if ![
            "atom_site_u_iso_or_equiv",
            "atom_site_b_iso_or_equiv",
            "atom_site_aniso_label",
        ]
        .iter()
        .any(|k| b.has(k))
        {
            r.add('B', "EXP.ADP", "No displacement data")
        }
    }
    for (tag, key, low, high) in [
        ("refine_ls_R_factor_gt", "R1_gt", 0., 0.08),
        ("refine_ls_wR_factor_ref", "wR_ref", 0., 0.20),
        ("diffrn_reflns_av_R_equivalents", "R_int", 0., 0.12),
        ("refine_ls_goodness_of_fit_ref", "GoF", 0.8, 1.2),
    ] {
        let x = b.num(tag);
        r.metric(key, x);
        if x < 0. {
            r.add('A', "EXP.RANGE", format!("_{tag} is negative"))
        } else if required && key == "GoF" && x.is_finite() && (x < 0.8 || x > 2.) {
            let (code, level, limits) = if x < 0.8 {
                (
                    86,
                    if x < 0.4 {
                        'A'
                    } else if x < 0.6 {
                        'B'
                    } else {
                        'C'
                    },
                    [0.4, 0.6, 0.8],
                )
            } else {
                (87, grade(x, [2., 4., 6.]), [2., 4., 6.])
            };
            r.plat_id(
                code,
                level,
                "EXP.VALUE",
                format!("Goodness of fit S = {x:.5}"),
            );
            r.evidence(json!({"field":format!("_{tag}"),"value":x,"thresholds":limits}));
        } else if required && !r.scientific() && matches!(key, "R1_gt" | "wR_ref") {
            let (id, thresholds) = if key == "R1_gt" {
                (82, [0.10, 0.15, 0.20])
            } else {
                (84, [0.25, 0.35, 0.45])
            };
            if x > thresholds[0] {
                r.plat(id, grade(x, thresholds), format!("High {key} = {x:.5}"));
                r.evidence(json!({"field":format!("_{tag}"),"value":x,"thresholds":thresholds}));
            }
        } else if required && !r.scientific() && key == "R_int" && x > 0.12 {
            let level = if x > 0.25 {
                'A'
            } else if x > 0.18 {
                'B'
            } else {
                'G'
            };
            r.plat(20, level, format!("Reported Rint above 0.12, {x:.5}"));
            r.evidence(json!({"field":format!("_{tag}"),"value":x,"thresholds":[0.12,0.18,0.25]}));
            if r.info.get("rules").is_some_and(|v| v == "archive") {
                r.typed(
                    if x > 0.18 { 'B' } else { 'C' },
                    "RINTA01",
                    "3",
                    format!("Rint exceeds 0.12, {x:.5}"),
                );
                r.evidence(json!({"field":format!("_{tag}"),"value":x}))
            }
        } else if x < low || x > high {
            r.add('C', "EXP.VALUE", format!("Review _{tag} = {x:.5}"))
        }
        if !b.get(tag).is_empty() && !x.is_finite() {
            r.add('B', "NUM.INVALID", format!("Invalid number _{tag}"))
        }
    }
    for k in ["full", "max"] {
        let x = b.num(&format!("diffrn_measured_fraction_theta_{k}"));
        r.metric(&format!("completeness_{k}"), x);
        if x.is_finite() && !(0.0..=1.).contains(&x) {
            r.add('A', "EXP.FRACTION", "Completeness must be a fraction")
        } else if x < 0.95 && (k == "full" || !(b.num("diffrn_measured_fraction_theta_full") >= x))
        {
            r.add(
                'C',
                "EXP.COMPLETENESS",
                format!("Completeness at theta_{k} = {x:.4}"),
            )
        }
    }
    let t = b.num("diffrn_reflns_theta_max");
    let t0 = b.num("diffrn_reflns_theta_min");
    let wl = b.num("diffrn_radiation_wavelength");
    r.metric("wavelength_A", wl);
    r.metric(
        "temperature_K",
        number(b.first(&["diffrn_ambient_temperature", "cell_measurement_temperature"])),
    );
    if t <= 0. || t > 90. || t0 < 0. || t0 >= t || wl <= 0. {
        r.add('A', "EXP.BRAGG", "Invalid theta range or wavelength")
    } else {
        let stol = t.to_radians().sin() / wl;
        r.metric("d_min_A", 0.5 / stol);
        if stol < 0.59 {
            let msg = format!("sin(theta_max)/lambda = {stol:.4} A^-1");
            if required {
                r.plat(23, grade(0.6 - stol, [0.010, 0.025, 0.05]), msg);
                r.evidence(
                    json!({"sin_theta_over_lambda":stol,"wavelength_A":wl,"theta_max_deg":t}),
                )
            } else {
                r.add('C', "EXP.RESOLUTION", msg)
            }
        }
    }
    let n = b.num("refine_ls_number_reflns");
    let k = b.num("refine_ls_number_parameters");
    if n <= 0. || k <= 0. {
        r.add('A', "EXP.COUNT", "Invalid data or parameter count")
    } else {
        r.metric("data_per_parameter", n / k);
        if n / k < 7. {
            r.add(
                'C',
                "EXP.RATIO",
                format!("Data/parameter ratio {:.3}", n / k),
            )
        }
    }
    let max = b.num("refine_diff_density_max");
    let min = b.num("refine_diff_density_min");
    r.metric("reported_rho_max_e_A3", max);
    r.metric("reported_rho_min_e_A3", min);
    if max < min {
        r.add(
            'A',
            "EXP.RESIDUAL",
            "Maximum residual density below minimum",
        )
    }
    let threshold = 1.5_f64.max(0.08 * m.map_or(0, Model::max_z) as f64);
    if max > threshold || min < -threshold {
        r.add(
            'C',
            "EXP.PEAK",
            format!("Residual extrema {min:.3} / {max:.3} e/A^3"),
        )
    }
}
pub fn weights(b: &Block) -> Option<[f64; 2]> {
    let res = b.embedded("res");
    for l in res.lines() {
        let mut parts = l.split_whitespace();
        let Some(k) = parts.next() else { continue };
        if k.eq_ignore_ascii_case("HKLF") {
            break;
        }
        if k.eq_ignore_ascii_case("WGHT")
            && let Some(w) = parts.next().and_then(|x| x.parse().ok())
        {
            return Some([w, parts.next().and_then(|x| x.parse().ok()).unwrap_or(0.)]);
        }
    }
    cif_weights(b)
}
fn cif_weights(b: &Block) -> Option<[f64; 2]> {
    static RE: LazyLock<Regex> =
        LazyLock::new(|| Regex::new(r"([(+\-])([0-9]*\.?[0-9]+)P").unwrap());
    let s = b
        .get("refine_ls_weighting_details")
        .to_ascii_uppercase()
        .replace([' ', '*', '\n', '\t'], "");
    let mut val = [0.; 2];
    let mut ok = false;
    for cap in RE.captures_iter(&s) {
        let x = number(&cap[2]);
        if !x.is_finite() {
            continue;
        }
        match &cap[1] {
            "(" => val[0] = x,
            "+" => val[1] = x,
            _ => val[1] = -x,
        }
        ok = true
    }
    ok.then_some(val)
}
/// The current standalone validator pairs the FCF by block label.
/// Preserve the data for physical checks after checking the cell independently.
pub fn unpaired(b: &Block, r: &mut Report, fcf: Option<&str>) {
    if !b
        .first(&[
            "shelx_hkl_file",
            "iucr_refine_reflections_details",
            "diffrn_refln_index_h",
            "refln_index_h",
        ])
        .is_empty()
    {
        return;
    }
    let evidence = json!({"model_block":b.name,"fcf_block":fcf,"embedded_hkl":false,
        "reason":if fcf.is_some(){"block_label_mismatch"}else{"no_measurements"}});
    let msg = if fcf.is_some() {
        "No embedded observations and no FCF with a matching block label"
    } else {
        "No reflection data supplied for validation"
    };
    r.plat(10, 'A', msg);
    r.evidence(evidence.clone());
    if !r.scientific() && b.embedded("res").is_empty() {
        r.plat(
            995,
            'B',
            "Cannot reconstruct FCF from the missing embedded RES and HKL files",
        );
        r.evidence(evidence)
    }
}
fn uses_modern_shelxl(b: &Block) -> bool {
    static VERSION: LazyLock<Regex> =
        LazyLock::new(|| Regex::new(r"(?i)shelxl[- /]?20[1-9][0-9]").unwrap());
    !b.embedded("res").is_empty()
        || ["audit_creation_method", "computing_structure_refinement"]
            .iter()
            .any(|t| VERSION.is_match(b.get(t)))
}
// Published SHELX five-digit arithmetic total. B. Stöger, Bruker users
// list, also documented in FinalCif's CIF file checks. Ignore whitespace
// and line ending conventions. Do not guess an encoding for non-ASCII data.
pub(crate) fn shelx_total(raw: &str) -> Option<u32> {
    if !raw.is_ascii() {
        return None;
    }
    let sum = raw
        .bytes()
        .filter(|&c| c > b' ')
        .map(u64::from)
        .sum::<u64>();
    Some(((1366 * (sum % 714025) + 150889) % 714025 % 100000) as u32)
}
pub(crate) fn refresh_embedded(b: &mut Block, suffix: &str) {
    let value = b.embedded(suffix);
    if !value.is_empty()
        && let Some(total) = shelx_total(value)
    {
        b.set(&format!("shelx_{suffix}_checksum"), total)
    }
}
fn check_embedded(b: &Block, r: &mut Report, modern: bool) {
    let mut rows = Vec::new();
    for (suffix, k) in [("res", 12), ("hkl", 13), ("fab", 14)] {
        let field = format!("shelx_{suffix}_file");
        let tag = format!("shelx_{suffix}_checksum");
        let native = b.get(&field);
        let recorded = b.get(&tag);
        let legacy = match suffix {
            "res" => "iucr_refine_instructions_details",
            "hkl" => "iucr_refine_reflections_details",
            _ => "",
        };
        let alias = native.is_empty()
            && !legacy.is_empty()
            && !b.get(legacy).is_empty()
            && (modern || !recorded.is_empty());
        let body = if alias { b.get(legacy) } else { native };
        if body.is_empty() && recorded.is_empty() {
            continue;
        }
        let computed = (!body.is_empty()).then(|| shelx_total(body)).flatten();
        let declared = recorded.parse::<u32>().ok();
        let status = if body.is_empty() {
            "no_payload"
        } else if recorded.is_empty() {
            "missing"
        } else if declared.is_none() {
            "invalid"
        } else if computed.is_none() {
            "encoding_unknown"
        } else if declared != computed {
            "mismatch"
        } else {
            "match"
        };
        let row = json!({"field":if alias{legacy}else{&field},"tag":tag,"reported":declared,"computed":computed,
            "comparison":status,"line":b.value_lines.get(&tag),"payload_line":b.value_lines.get(if alias{legacy}else{field.as_str()})});
        if !(alias
            && status == "missing"
            && !b
                .get("audit_creation_method")
                .to_ascii_uppercase()
                .contains("OLEX2"))
            && r.current()
            && status != "match"
            && status != "encoding_unknown"
            && (status != "no_payload"
                || suffix == "hkl" && !b.get("iucr_refine_instructions_details").is_empty())
        {
            let why = match status {
                "missing" => "No accompanying value",
                "invalid" => "Invalid numeric value",
                "no_payload" => "The referenced embedded file is absent",
                _ => "The embedded content has a different character total",
            };
            r.plat(k, 'G', format!("_{tag}  {why}"));
            r.evidence(row.clone());
        } else if status == "encoding_unknown" {
            r.note(format!("Non-ASCII content in _{field}. Confirm the original encoding before checking _{tag}."))
        }
        rows.push(row);
    }
    if !rows.is_empty() {
        r.put("embedded_file_checks", rows)
    }
}
pub fn instructions(b: &Block, m: &Model, r: &mut Report, exp: bool) {
    let tag = if b.embedded("res").is_empty() {
        "iucr_refine_instructions_details"
    } else {
        "shelx_res_file"
    };
    let text = b.get(tag);
    let mut card_lines = BTreeMap::<String, Vec<usize>>::new();
    let mut cards = BTreeMap::<String, usize>::new();
    let mut hklf5 = false;
    let mut explicit_merg = None;
    let mut inversion = false;
    let mut explicit_scattering = Vec::new();
    let mut afix_one = Vec::new();
    let source = b.source_line(tag, 0);
    let base = source.unwrap_or(1) - 1;
    for (line, l) in crate::formats::records(text) {
        let mut words = l.split_whitespace();
        if let Some(key) = words.next() {
            let code = key.split('_').next().unwrap_or(key);
            let k = code.to_ascii_uppercase();
            if k == "END" {
                break;
            }
            if exp {
                if k == "AFIX" && words.clone().next().map(number) == Some(1.) {
                    afix_one.push(source.map(|_| base + line));
                }
                directives::record(b, m, r, &k, words.clone(), source.map(|_| base + line));
            }
            if k == "HKLF" {
                hklf5 = words.clone().next().map(number) == Some(5.)
            }
            if k == "MERG" {
                explicit_merg = words.clone().next().map(number)
            }
            if k == "TWIN" {
                let a: Vec<_> = words.clone().take(10).map(number).collect();
                inversion = a.is_empty()
                    || a.len() >= 9
                        && a.get(9).copied().unwrap_or(2.) == 2.
                        && a.iter().all(|v| v.is_finite())
                        && (M::from_row_slice(&a[..9]) + M::identity()).amax() < 1e-8;
                if a.len() >= 9
                    && (M::from_row_slice(&a[..9]).determinant().abs() - 1.).abs() > 0.001
                {
                    r.plat(108, 'B', "Non-unimodular TWIN matrix")
                }
            }
            if exp && r.era() >= 201801 && !key.contains('_') {
                let first_two = words.clone().take(2).map(number);
                let test = match k.as_str() {
                    "SAME" => Some((189, [0.02, 0.04], "A")),
                    "RIGU" => Some((190, [0.004, 0.004], "A^2")),
                    "SADI" => Some((191, [0.02, 0.], "A")),
                    "DELU" => Some((192, [0.01, 0.01], "A^2")),
                    _ => None,
                };
                if let Some((code, defaults, unit)) = test {
                    for (idx, sd) in first_two.enumerate() {
                        let standard = defaults[idx];
                        if sd > 0. && standard > 0. && (sd - standard).abs() > 1e-8 {
                            r.plat(
                                code,
                                'G',
                                format!("Non-default {k} parameter {} = {sd:.4} {unit}", idx + 1),
                            );
                            r.evidence(json!({"instruction":k,"parameter":idx+1,"sigma":sd,"usual":standard,"unit":unit,"line":base+line}))
                        }
                    }
                }
            }
            if exp && r.current() {
                let mut rest = words.clone();
                let first = rest.next().unwrap_or("");
                let f = number(first);
                match k.as_str() {
                    "CELL"
                        if r.era() >= 202501
                            && f > 0.
                            && (f - b.num("diffrn_radiation_wavelength")).abs() > 0.0001 =>
                    {
                        let wl = b.num("diffrn_radiation_wavelength");
                        r.plat(105,'B',format!("Reported wavelength {wl} A differs from the embedded CELL value {f} A"));
                        r.evidence(json!({"cif_A":wl,"CELL_A":f,"line":base+line}))
                    }
                    "SIMU" if !key.contains('_') && f > 0. && (f - 0.04).abs() > 1e-8 => {
                        r.plat(
                            188,
                            'G',
                            format!("Non-default SIMU restraint s.u. {f:.4} A^2"),
                        );
                        r.evidence(json!({"sigma":f,"line":base+line}))
                    }
                    "LIST" if r.era() >= 202501 && matches!(f, 6. | 8.) => {
                        r.plat(
                            if f == 6. { 767 } else { 766 },
                            'C',
                            format!("Embedded LIST {f}, use LIST 4 for a validation FCF"),
                        );
                        r.evidence(json!({"list":f,"line":base+line}))
                    }
                    "SFAC"
                        if !first.is_empty()
                            && rest.take(11).filter(|x| number(x).is_finite()).count() == 11 =>
                    {
                        explicit_scattering.push(json!({"symbol":first,"line":base+line}))
                    }
                    _ => (),
                }
            }
            if matches!(
                k.as_str(),
                "DFIX"
                    | "EADP"
                    | "EXYZ"
                    | "TEMP"
                    | "DANG"
                    | "FLAT"
                    | "SAME"
                    | "SADI"
                    | "DELU"
                    | "SIMU"
                    | "CHIV"
                    | "ISOR"
                    | "RIGU"
                    | "DEFS"
                    | "OMIT"
                    | "DAMP"
                    | "TWIN"
                    | "BASF"
                    | "ABIN"
                    | "SWAT"
                    | "PART"
                    | "EXTI"
                    | "HKLF"
                    | "AFIX"
                    | "FVAR"
                    | "SUMP"
            ) {
                if source.is_some() {
                    card_lines.entry(k.clone()).or_default().push(base + line)
                }
                *cards.entry(k).or_default() += 1
            }
        }
    }
    if !afix_one.is_empty() {
        r.plat(
            169,
            'G',
            format!(
                "{} AFIX 1 records in the applied refinement",
                afix_one.len()
            ),
        );
        r.evidence(json!({"instruction":"AFIX","parameter":1,"count":afix_one.len(),"cif_line":afix_one[0],"cif_lines":afix_one}));
    }
    if !text.is_empty() {
        r.info("instructions", "embedded");
        r.info("instruction_field", format!("_{tag}"));
        r.put("instruction_counts", &cards)
    }
    if let Some([a, w]) = weights(b) {
        r.metric("weight_a", a);
        r.metric("weight_b", w);
        if exp {
            if a > 0.10 {
                r.plat(
                    72,
                    if r.current() {
                        'G'
                    } else {
                        grade(a, [0.1, 0.2, 0.3])
                    },
                    format!("Large first WGHT parameter {a}"),
                )
            }
            if w > 5. {
                r.plat(83, 'G', format!("Large second WGHT parameter {w}"))
            }
            if a == 0. && w == 0. {
                r.plat(963, 'G', "WGHT a=b=0")
            }
            if a == 0.1 && w == 0. {
                r.plat(85, 'G', "Default SHELX weights")
            }
        }
    }
    // Generic FAB scattering terms also occur without a solvent mask.
    // Only a SQUEEZE declaration identifies the SQUEEZE validation profile.
    let direct = ["platon_squeeze_void_nr", "platon_squeeze_void_volume"]
        .into_iter()
        .find(|k| b.has(k));
    let inside = b.embedded("fab").lines().enumerate().find(|(_, line)| {
        line.split_whitespace().next().is_some_and(|x| {
            x.eq_ignore_ascii_case("_platon_squeeze_void_volume")
                || x.eq_ignore_ascii_case("_platon_squeeze_void_nr")
        })
    });
    let squeeze = direct.is_some() || inside.is_some();
    let mask = b
        .columns
        .keys()
        .any(|s| s.contains("mask_void") || s.contains("mask_special"));
    if squeeze || mask || !b.embedded("fab").is_empty() {
        r.info(
            "solvent_mask",
            if squeeze {
                "SQUEEZE"
            } else if mask {
                "MASK"
            } else {
                "partial structure factors"
            },
        );
    }
    if exp && squeeze {
        let field = direct.unwrap_or("shelx_fab_file");
        let line = b.source_line(field, 0).map(|n| {
            n + if direct.is_none() {
                inside.map_or(0, |(i, _)| i)
            } else {
                0
            }
        });
        r.plat(
            869,
            'G',
            "SQUEEZE model. Independent atom-only structure factor comparisons suppressed",
        );
        r.evidence(
            json!({"field":format!("_{field}"),"cif_line":line,"embedded_fab":inside.is_some(),
            "suppressed":["PLAT926","PLAT927","PLAT928"]}),
        );
    }
    if hklf5 {
        r.info("refinement_hklf", "5")
    }
    if inversion && !hklf5 && cards.get("TWIN") == Some(&1) {
        r.info("inversion_twin", "yes")
    } else if hklf5 || cards.contains_key("TWIN") || cards.contains_key("BASF") {
        r.info("refinement_twin", "yes")
    }
    if !explicit_scattering.is_empty() {
        let n = explicit_scattering.len();
        r.plat(
            768,
            'G',
            format!("{n} explicit SFAC records in the deposited model"),
        );
        r.evidence(json!({"count":n,"records":explicit_scattering}));
        if r.info.contains_key("fcf") || b.has("shelx_hkl_file") {
            r.plat(
                948,
                'G',
                format!("Explicit scattering factors supplied for {n} types"),
            );
            r.evidence(json!({"count":n,"records":explicit_scattering}));
        }
    }
    if b.get("computing_structure_refinement")
        .to_ascii_uppercase()
        .contains("NOSPHERA2")
        || text.to_ascii_uppercase().contains("DISP $") && text.contains("TSC")
    {
        r.info("aspherical_scattering", "yes")
    }
    if !exp {
        return;
    }
    let modern = uses_modern_shelxl(b);
    let program = b.get("audit_creation_method").to_ascii_uppercase();
    let is_97 = program.contains("SHELXL-97") || program.contains("SHELXL97");
    let is_xl = program.contains("SHELXL-20");
    if r.current() {
        if text.lines().filter(|l| !l.trim().is_empty()).count() < 5 {
            r.plat(
                5,
                if is_xl { 'B' } else { 'G' },
                "No embedded refinement instructions in the CIF",
            )
        } else if b.embedded("res").is_empty() && is_xl {
            r.plat(1, 'A', "Missing _shelx_res_file in a modern SHELXL CIF")
        }
    } else if r.era() >= 201106 && b.embedded("res").is_empty() {
        r.plat(5, 'G', "No embedded SHELXL RES file")
    }
    if r.era() >= 201407
        && (is_97
            || !is_xl
                && r.era() < 201501
                && b.get("computing_structure_refinement").contains("SHELXL97"))
        || r.era() >= 202310 && program.contains("SHELXL-2018")
    {
        r.plat(
            899,
            'G',
            format!(
                "Review earlier SHELXL version {}",
                b.get("audit_creation_method")
            ),
        )
    }
    if r.current() {
        if b.first(&[
            "shelx_hkl_file",
            "iucr_refine_reflections_details",
            "diffrn_refln_index_h",
        ])
        .is_empty()
        {
            if is_xl {
                r.plat(15, 'A', "Missing embedded SHELXL measurement file")
            } else {
                r.plat(
                    8,
                    'B',
                    "No _iucr_refine_reflections_details or embedded measurements",
                )
            }
        }
        if r.info.contains_key("solvent_mask")
            && b.embedded("fab").is_empty()
            && !cards.contains_key("ABIN")
            && b.has("platon_squeeze_void_nr")
        {
            r.plat(990,'B',"SQUEEZE voids declared without an embedded partial structure-factor list or ABIN instruction");
            r.evidence(json!({"field":"_platon_squeeze_void_nr","voids":b.col("platon_squeeze_void_nr").len()}));
        }
        if b.has("atom_site_symmetry_multiplicity") {
            r.plat(700, 'G', "Superseded _atom_site_symmetry_multiplicity tag")
        }
        if r.era() >= 202401
            && !b.has("geom_torsion")
            && b.has("geom_bond_distance")
            && m.counts.contains_key("C")
        {
            r.plat(760, 'G', "No torsion angles reported")
        }
        let mut explicit = Vec::new();
        let mut suggested = None;
        let mut final_list = false;
        let mut standard_weights = true;
        let criterion = b.first(&["reflns_threshold_expression", "reflns_observed_criterion"]);
        if let Some((_, value)) = criterion.split_once('>')
            && let Some((num, _)) = value.split_once('\\')
        {
            let v = number(num.trim());
            if v.is_finite() && v != 2. {
                r.plat(966, 'G', format!("Intensity threshold {v} sigma(I)"))
            }
        }
        for line in text.lines() {
            let mut s = line.split_whitespace();
            let Some(key) = s.next() else { continue };
            let nums = s.map(number).take(3).collect::<Vec<_>>();
            match key.to_ascii_uppercase().as_str() {
                "HKLF" | "END" => final_list = true,
                "WGHT" if final_list && nums.first().is_some_and(|v| v.is_finite()) => {
                    suggested = Some([nums[0], nums.get(1).copied().unwrap_or(0.)])
                }
                "WGHT" if !final_list => {
                    let params = line
                        .split_whitespace()
                        .skip(3)
                        .take(4)
                        .map(number)
                        .collect::<Vec<_>>();
                    standard_weights = params
                        .iter()
                        .enumerate()
                        .all(|(i, &x)| (x - if i == 3 { 1. / 3. } else { 0. }).abs() < 0.001)
                }
                "OMIT"
                    if !final_list
                        && nums.len() == 3
                        && nums.iter().all(|n| n.is_finite() && n.fract() == 0.) =>
                {
                    explicit.push([nums[0] as i32, nums[1] as i32, nums[2] as i32])
                }
                "OMIT" if !final_list && nums.len() == 2 => {
                    if nums[0].is_finite() {
                        r.metric("omit_sigma_cutoff", nums[0])
                    }
                    if nums[1] > 0. && nums[1] < 180. {
                        r.plat(967, 'G', format!("OMIT 2-theta cutoff {:.3} deg", nums[1]))
                    }
                }
                _ => {}
            }
        }
        if !explicit.is_empty() {
            r.plat(
                933,
                'G',
                format!("Explicitly omitted reflections: {}", explicit.len()),
            );
            r.evidence(json!({"hkl":explicit}))
        }
        if let Some(declared) = cif_weights(b)
            && standard_weights
        {
            let applied = crate::formats::records(text)
                .into_iter()
                .find_map(|(_, line)| {
                    let mut w = line.split_whitespace();
                    if !w.next()?.eq_ignore_ascii_case("WGHT") {
                        return None;
                    }
                    let a = number(w.next()?);
                    let b = w.next().map(number).unwrap_or(0.);
                    (a.is_finite() && b.is_finite()).then_some([a, b])
                });
            let mismatch = applied.is_some_and(|w| {
                (declared[0] - w[0]).abs() > 0.0001 || (declared[1] - w[1]).abs() > 0.001
            });
            let missing = b.has("shelx_res_checksum") && text.is_empty() && is_xl;
            if mismatch || missing {
                r.plat(964,'B',if mismatch{"Reported weights differ from the applied WGHT instruction"}else{"Reported weights cannot be verified against the missing referenced RES file"});
                r.evidence(json!({"field":"_refine_ls_weighting_details","reported":declared,"applied":applied,"missing_res":missing}))
            }
        }
        if let (Some(old), Some(new)) = (weights(b), suggested) {
            r.put("weight_recommendation", new);
            if is_xl
                && standard_weights
                && ((new[0] - old[0]).abs() > 0.01 || (new[1] - old[1]).abs() > 0.01)
            {
                r.plat(965, 'G', "Suggested and applied refinement weights differ");
                r.evidence(json!({"applied":old,"suggested":new}))
            }
        }
    }
    if r.era() >= 202201
        && cards.contains_key("HKLF")
        && !cards.contains_key("TEMP")
        && b.num("cell_measurement_temperature").is_finite()
        && b.num("cell_measurement_temperature").round() != 293.
    {
        r.plat(
            196,
            if r.current() { 'B' } else { 'G' },
            "No TEMP instruction with a cell measurement temperature different from 293 K",
        )
    }
    if cards.contains_key("DEFS") {
        for line in text.lines() {
            let mut words = line.split_whitespace();
            if words.next().is_some_and(|k| k.eq_ignore_ascii_case("DEFS"))
                && let Some(sd) = words.next().map(number)
                && sd > 0.
                && (sd - 0.02).abs() > 1e-6
            {
                r.plat(
                    194,
                    'G',
                    format!("Non-default DEFS standard deviation {sd:.4} A"),
                );
                break;
            }
        }
    }
    if !b.embedded("res").is_empty() || r.current() && cards.contains_key("HKLF") {
        for (k, c) in [
            ("EXYZ", 168),
            ("EADP", 171),
            ("DFIX", 172),
            ("DANG", 173),
            ("FLAT", 174),
            ("SAME", 175),
            ("SADI", 176),
            ("DELU", 177),
            ("SIMU", 178),
            ("CHIV", 179),
            ("ISOR", 186),
            ("RIGU", 187),
            ("OMIT", 933),
            ("DAMP", 936),
            ("SWAT", 650),
        ] {
            if c == 933 && r.current() {
                continue;
            }
            if let Some(n) = cards.get(k) {
                r.plat(c, 'G', format!("{k} instructions: {n}"));
                let lines = card_lines.get(k);
                r.evidence(json!({"field":format!("_{tag}"),"cif_line":lines.and_then(|v|v.first()),"cif_lines":lines,"instruction":k,"count":n}))
            }
        }
    }
    if cards.contains_key("TWIN") && !cards.contains_key("BASF") {
        r.plat(850, 'C', "TWIN without BASF")
    }
    if r.info.contains_key("refinement_twin") {
        r.plat(
            870,
            'G',
            "Single-domain validation tests suppressed for the reported twin model",
        );
        r.evidence(json!({"HKLF5":hklf5,"BASF":cards.get("BASF"),"TWIN":cards.get("TWIN"),"suppressed":["PLAT926","PLAT927","PLAT928"]}));
    }
    if r.era() >= 202501 && (hklf5 || explicit_merg == Some(0.)) {
        r.plat(
            994,
            'G',
            if hklf5 {
                "HKLF 5 implies unmerged observations (MERG 0)"
            } else {
                "Explicit MERG 0 instruction"
            },
        );
    }
    if text.to_ascii_uppercase().contains("PART -") {
        r.plat(822, 'G', "Negative PART instruction")
    }
    if cards.contains_key("ABIN") && !squeeze && !mask {
        r.plat(609, 'A', "ABIN without SQUEEZE or MASK void metadata");
        r.evidence(json!({"field":format!("_{tag}"),"cif_line":card_lines.get("ABIN").and_then(|v|v.first()),"instruction":"ABIN"}))
    }
    if cards.contains_key("ABIN") && b.embedded("fab").is_empty() {
        r.plat(16, 'A', "ABIN without embedded FAB structure factors")
    }
    check_embedded(b, r, modern);
    if b.num("refine_ls_extinction_coef").is_finite() {
        r.metric("extinction_coefficient", b.num("refine_ls_extinction_coef"));
        if (201112..201207).contains(&r.era()) {
            r.plat(
                6,
                'G',
                format!(
                    "Extinction parameter refined {}",
                    b.get("refine_ls_extinction_coef")
                ),
            )
        }
    }
    // The invariant subspace gives the number of floating origin coordinates.
    let invariant = m.ops.iter().map(|o| o.rot.cast::<f64>()).sum::<M>() / m.ops.len() as f64;
    let floating = invariant.trace().round().clamp(0., 3.);
    r.metric("floating_origin_dimensions", floating);
    if b.num("refine_ls_number_restraints") > floating {
        r.plat(
            860,
            'G',
            format!(
                "Refinement restraints: {}",
                b.get("refine_ls_number_restraints")
            ),
        )
    }
}
pub fn data_ratio(b: &Block, m: &Model, independent: f64, r: &mut Report) {
    let np = b.num("refine_ls_number_parameters");
    let all = b.num("diffrn_reflns_number");
    if independent <= 0. || !independent.is_finite() {
        return;
    }
    r.findings.retain(|f| {
        !matches!(
            f.code.as_str(),
            "PLAT088" | "PLAT089" | "PLAT090" | "PLAT941"
        )
    });
    if r.era() >= 202201 && !b.embedded("hkl").is_empty() && all / independent < 5. && all > 0. {
        r.plat(
            941,
            'G',
            format!("Mean measurement multiplicity {:.1}", all / independent),
        )
    }
    let centro = m.ops.iter().any(|o| o.rot == -IM::identity());
    let (test, limits) = if centro {
        (88, [10., 12.5, 16.7])
    } else if m.max_z() > 18 {
        (90, [12.5, 16.5, 25.])
    } else {
        (89, [14.4, 18., 25.])
    };
    let quality = 100. * np / independent;
    r.metric("independent_data_per_parameter", independent / np);
    if quality > limits[0] {
        r.plat(
            test,
            grade(quality, limits),
            format!(
                "Low independent data/parameter ratio {:.2}",
                independent / np
            ),
        )
    }
}
mod dictionary;
use dictionary::{iucr_metadata, special_fraction_digits};
pub fn metadata(b: &Block, m: &Model, g: &Graph, r: &mut Report) {
    crate::contents::check(b, m, r);
    deposition::inspect(b, m, r);
    xray::analyze(b, m, r);
    let archive = r.info.get("rules").is_some_and(|v| v == "archive");
    if archive {
        iucr_metadata(b, m, r)
    }
    if r.current() {
        special_fraction_digits(b, m, r)
    }
    let n = |k: &str| b.num(k);
    let get = |k: &str| b.get(k);
    for (k, tag) in [
        (47, "chemical_formula_sum"),
        (48, "chemical_formula_moiety"),
        (50, "exptl_absorpt_coefficient_mu"),
        (52, "exptl_absorpt_correction_type"),
        (91, "diffrn_radiation_wavelength"),
        (95, "refine_diff_density_max"),
        (96, "refine_diff_density_min"),
        (183, "cell_measurement_reflns_used"),
        (184, "cell_measurement_theta_min"),
        (185, "cell_measurement_theta_max"),
        (197, "cell_measurement_temperature"),
        (198, "diffrn_ambient_temperature"),
        (880, "diffrn_reflns_number"),
        (881, "diffrn_reflns_av_R_equivalents"),
        (882, "diffrn_reflns_av_unetI/netI"),
        (883, "atom_sites_solution_primary"),
        (37, "diffrn_reflns_theta_full"),
        (38, "diffrn_measured_fraction_theta_max"),
        (39, "diffrn_measured_fraction_theta_full"),
        (699, "exptl_crystal_description"),
    ] {
        if !r.current() && matches!(k, 183..=185 | 882 | 883) {
            continue;
        }
        if k == 881 && r.info.get("refinement_hklf").is_some_and(|v| v == "5") {
            continue;
        }
        if get(tag).is_empty() && (k != 882 || get("diffrn_reflns_av_sigmaI/netI").is_empty()) {
            let level = if r.current() {
                match k {
                    47 | 50 | 91 | 95 | 96 | 183..=185 | 197 | 198 | 37..=39 => 'A',
                    882 | 883 | 699 => 'G',
                    _ => 'C',
                }
            } else {
                'C'
            };
            r.plat(k, level, format!("Missing _{tag}"))
        }
    }
    if get("exptl_crystal_description").eq_ignore_ascii_case("sphere") {
        if get("exptl_crystal_size_rad").is_empty() {
            r.plat(56, 'C', "Missing crystal radius")
        }
    } else {
        for (i, x) in ["min", "mid", "max"].iter().enumerate() {
            let k = format!("exptl_crystal_size_{x}");
            if !n(&k).is_finite() || n(&k) <= 0. {
                r.plat(53 + i, 'C', format!("Check _{k}"))
            }
        }
    }
    for (k, tags) in [
        (
            125,
            ["space_group_name_hall", "symmetry_space_group_name_hall"],
        ),
        (
            122,
            ["space_group_name_h-m_alt", "symmetry_space_group_name_h-m"],
        ),
        (
            124,
            [
                "symmetry_equiv_pos_as_xyz",
                "space_group_symop_operation_xyz",
            ],
        ),
    ] {
        if b.first(&tags).is_empty() {
            r.plat(k, 'C', format!("Missing _{}", tags[0]))
        }
    }
    if let Some(group) = r.info.get("space_group").and_then(|s| find_group(s)) {
        if group.system == "monoclinic" && m.c.p[3] == 90. && m.c.p[5] == 90. {
            let [a, _, c, _, beta, _] = m.c.p;
            let projection = -beta.to_radians().cos();
            let change_a = projection * a > 0.5 * c + 0.001;
            let change_c = projection * c > 0.5 * a + 0.001;
            // C2/c retains C centering under c -> a+c. In P21/c the
            // same change turns the c-glide into a diagonal glide.
            let alt = if !r.current() {
                GROUPS
                    .iter()
                    .find(|s| s.n == group.n && s.reference && !group.reference)
                    .map(|s| s.short.as_str())
            } else {
                match group.short.as_str() {
                    "C2/c" if change_a => Some("I2/a"),
                    "I2/a" if change_a || change_c => Some("C2/c"),
                    "P21/c" if change_c => Some("P21/n"),
                    "P2/c" if change_c => Some("P2/n"),
                    "P21/n" if change_a || change_c => Some("P21/c"),
                    "P2/n" if change_a || change_c => Some("P2/c"),
                    _ => None,
                }
            };
            if let Some(alt) = alt {
                r.plat(
                    128,
                    'G',
                    format!("Alternate setting of space group {}  {alt}", group.short),
                );
                r.evidence(json!({"original":group.short,"alternative":alt,"shorten_a":change_a,"shorten_c":change_c,"a_plus_c_A":(a*a+c*c-2.*a*c*projection).sqrt()}))
            } else if r.current() && (change_a || change_c) {
                r.plat(158, 'G', "The input monoclinic unit cell can be reduced");
                r.evidence(json!({"shorten_a":change_a,"shorten_c":change_c,"a_plus_c_A":(a*a+c*c-2.*a*c*projection).sqrt()}))
            }
        }
        let system = &group.system;
        let setting = b.first(&["space_group_crystal_system", "symmetry_cell_setting"]);
        if !(setting.is_empty()
            || setting.eq_ignore_ascii_case(system)
            || system == "trigonal"
                && matches!(
                    setting.to_ascii_lowercase().as_str(),
                    "rhombohedral" | "hexagonal"
                ))
        {
            r.add(
                'B',
                "SYMMS02",
                format!("Reported {setting}, symmetry is {system}"),
            )
        }
        if r.current()
            && !r.scientific()
            && !setting.is_empty()
            && !setting.eq_ignore_ascii_case(system)
        {
            r.plat(
                104,
                'G',
                format!(
                    "Reported crystal system {setting}, group {} belongs to {system}",
                    group.short
                ),
            );
            r.evidence(json!({"field":if b.has("space_group_crystal_system"){"_space_group_crystal_system"}else{"_symmetry_cell_setting"},
                "reported":setting,"system":system,"group":group.short,"centering":group.centering,"basis":group.hm}))
        }
        let es = CELL_TAGS.map(|k| su(b.get(k)));
        cell::precision(group, m, &es, r);
        let mut var = 0.;
        for j in 0..6 {
            let mut p = m.c.p;
            if es[j] > 0. {
                if j < 3 && es[j] / p[j] > 0.001 {
                    r.plat(
                        148,
                        'C',
                        format!(
                            "Large s.u. on the {} axis {:.5} A",
                            ["a", "b", "c"][j],
                            es[j]
                        ),
                    );
                    r.evidence(json!({"field":format!("_{}",CELL_TAGS[j]),"value":p[j],"su_A":es[j],"relative":es[j]/p[j]}))
                }
                if j >= 3 && es[j] > 0.050000001 {
                    r.plat(
                        149,
                        'B',
                        format!(
                            "Large s.u. on the {} angle {:.5} deg",
                            ["alpha", "beta", "gamma"][j - 3],
                            es[j]
                        ),
                    );
                    r.evidence(
                        json!({"field":format!("_{}",CELL_TAGS[j]),"value":p[j],"su_deg":es[j]}),
                    )
                }
                p[j] += es[j] * 0.001;
                if let Ok(v) = Cell::new(p) {
                    var += ((v.volume - m.c.volume) * 1000.).powi(2)
                }
            } else if j < 3 || ![60., 90., 120.].contains(&p[j]) {
                r.plat(141 + j, 'C', format!("No uncertainty _{}", CELL_TAGS[j]))
            }
        }
        if var > 0. {
            r.metric("volume_sigma_independent_A3", var.sqrt());
            let v = get("cell_volume");
            let u = su(v);
            let volume_su = crate::basis::cell_modes(b, m)
                .iter()
                .map(|mode| {
                    let volume = |s: f64| {
                        Cell::new(std::array::from_fn(|j| m.c.p[j] + s * mode[j]))
                            .map_or(m.c.volume, |c| c.volume)
                    };
                    ((volume(0.001) - volume(-0.001)) * 500.).powi(2)
                })
                .sum::<f64>()
                .sqrt();
            r.metric("volume_sigma_A3", volume_su);
            if !u.is_finite() {
                r.plat(151, 'C', "Missing volume uncertainty")
            } else if let Some((_, digits)) = v.split_once('(') {
                let mult = number(digits.split(')').next().unwrap_or("")) / u;
                let diff = (volume_su * mult).round() - (u * mult).round();
                if diff.abs() > 1. {
                    r.plat(
                        152,
                        'G',
                        format!("Volume uncertainty differs by {diff:.0} last-digit units"),
                    );
                    r.evidence(json!({"reported":u,"calculated":volume_su}))
                }
            }
        }
        if system == "triclinic" && es[3] > 0. && es[3] == es[4] && es[4] == es[5] {
            r.plat(154, 'G', "All three angle standard uncertainties are equal")
        }
        if !matches!(
            system.as_str(),
            "tetragonal" | "cubic" | "hexagonal" | "trigonal"
        ) && es[0] > 0.
            && es[0] == es[1]
            && es[1] == es[2]
        {
            r.plat(
                153,
                'G',
                "All three cell lengths have equal standard uncertainty",
            )
        }
        if system == "monoclinic" && m.c.p[4] < 90. {
            r.plat(157, 'G', "Acute monoclinic beta")
        }
        if system == "monoclinic" && m.c.p[3..] == [90., 90., 90.] {
            r.plat(
                181,
                'B',
                "All three angles of a monoclinic cell are exactly 90 degrees",
            );
            if archive {
                r.typed(
                    'B',
                    "SYMMS02",
                    "1",
                    "All angles are 90 degrees in a monoclinic cell",
                )
            }
        }
        if archive && system == "orthorhombic" {
            for (j, k) in [(0, 1), (0, 2), (1, 2)] {
                if m.c.p[j] == m.c.p[k] {
                    r.typed(
                        'B',
                        "SYMMS02",
                        "1",
                        format!(
                            "Exact equality of {} and {} in an orthorhombic cell",
                            CELL_TAGS[j], CELL_TAGS[k]
                        ),
                    );
                    r.evidence(json!({"fields":[CELL_TAGS[j],CELL_TAGS[k]],"length_A":m.c.p[j]}))
                }
            }
        }
    }
    let (mu, lo, mid, hi, t0, t1) = (
        n("exptl_absorpt_coefficient_mu"),
        n("exptl_crystal_size_min"),
        n("exptl_crystal_size_mid"),
        n("exptl_crystal_size_max"),
        n("exptl_absorpt_correction_T_min"),
        n("exptl_absorpt_correction_T_max"),
    );
    let corr = get("exptl_absorpt_correction_type").to_ascii_lowercase();
    if corr == "none" {
        if mu * mid > 1. {
            r.plat(57, 'C', "Review absorption correction")
        }
    } else {
        if !t0.is_finite() {
            r.plat(59, 'A', "Missing minimum transmission")
        }
        if !t1.is_finite() {
            r.plat(58, 'A', "Missing maximum transmission")
        }
    }
    if corr == "other" && get("exptl_absorpt_process_details").is_empty() {
        r.add('C', "ABSTY02", "Describe the absorption correction")
    }
    if t0 > t1 {
        r.plat(
            64,
            'A',
            "The minimum transmission is greater than the maximum",
        )
    }
    if t0 < 0. || t1 <= 0. {
        r.add(
            'A',
            "EXP.TRANSMISSION",
            "Nonphysical absorption transmission",
        )
    }
    if t1 > 1.001 && t0 > 0. {
        r.plat(
            62,
            'G',
            format!(
                "Rescale relative transmissions by {:.5}",
                (-mu * lo).exp() / t1
            ),
        )
    }
    let t_high = (-mu * lo).exp();
    let t_low = (-mu * (lo * lo + mid * mid + hi * hi).sqrt()).exp();
    if archive
        && r.era() < 201001
        && corr == "multi-scan"
        && mu > 0.
        && lo > 0.
        && t0 > 0.
        && t0 <= t1
        && t1 < 1.
    {
        let factor = t_high / t1;
        if factor < 0.9 {
            r.typed('G',"ABSTM02","3",format!("Transmission scale {factor:.4} gives {:.4} to {t_high:.4} with the recorded Tmin/Tmax ratio",t0*factor));
            r.evidence(json!({"field":"_exptl_absorpt_correction_T_max","reported":[t0,t1],
                "scale":factor,"scaled":[t0*factor,t_high],"mu_mm_inv":mu,"minimum_dimension_mm":lo}))
        }
    }
    if t_high > 0. && t_high <= 1. {
        r.metric("transmission_max_est", t_high);
        r.metric("transmission_diagonal_est", t_low)
    }
    if lo > 0.
        && mid >= lo
        && hi >= mid
        && mu >= 0.
        && !matches!(
            get("diffrn_radiation_probe").to_ascii_lowercase().as_str(),
            "neutron" | "electron"
        )
    {
        let scale = (2. * mu * mid).round().min(6.) as usize;
        let wavelength = n("diffrn_radiation_wavelength");
        let shape = if wavelength < 0.63 {
            1.
        } else if wavelength < 1. {
            [1., 1.01, 1.04, 1.09, 1.15, 1.25, 1.40][scale]
        } else {
            [1., 1.05, 1.15, 1.25, 1.50, 1.90, 2.50][scale]
        };
        let limits = [
            (-mu * hi).exp() / shape,
            (-mu * (1.2 * mid).min(hi)).exp() * shape,
        ];
        r.metric("transmission_min_est", limits[0]);
        r.metric("transmission_min_shape_est", limits[1]);
        if r.era() >= 201401
            && limits
                .iter()
                .any(|v| (v - t0).abs() + (t_high - t1).abs() < 0.011)
        {
            r.plat(
                66,
                'G',
                "Reported transmission limits match the estimate from crystal dimensions",
            );
            r.evidence(json!({"reported":[t0,t1],"predicted_max":t_high,"predicted_min_alternatives":limits}))
        }
        if r.scientific()
            && mu * mid > 3.
            && matches!(
                corr.as_str(),
                "multi-scan" | "empirical" | "none" | "psi-scan"
            )
        {
            r.plat(
                65,
                'A',
                format!(
                    "Consider a numerical absorption correction, mu·mid = {:.3}",
                    mu * mid
                ),
            )
        }
    }
    if lo > hi || lo > mid || mid > hi {
        r.plat(67, 'B', "Crystal dimensions out of order")
    }
    if hi > 0.6 {
        r.plat(
            63,
            if hi > 9.999 { 'A' } else { 'G' },
            format!("Maximum crystal size {hi:.3} mm, check beam size"),
        )
    }
    let (z, mr, dx) = (
        n("cell_formula_units_z"),
        n("chemical_formula_weight"),
        n("exptl_crystal_density_diffrn"),
    );
    if z.fract().abs() > 1e-5 {
        r.plat(100, 'G', "Non-integral Z")
    }
    if dx < 1. {
        r.plat(49, 'C', format!("Density {dx:.3} g/cm3"))
    }
    let based_on_mr = mr * z / (0.602214076 * m.c.volume);
    if r.scientific() {
        if (based_on_mr - dx).abs() > 0.02 {
            r.plat(46, 'B', "Density versus Mr, Z and cell volume")
        }
    } else if dx > 0. && mr > 0. && z > 0. {
        let percent = 100. * (based_on_mr - dx).abs() / dx;
        if percent > 1. {
            r.plat(
                46,
                grade(percent, [1., 5., 10.]),
                format!("Reported Z and Mr give a density of {based_on_mr:.3} g/cm3"),
            );
            r.evidence(json!({"calculated":based_on_mr,"reported":dx,"percent":percent,"Z":z,"Mr":mr,"cell_volume_A3":m.c.volume}))
        }
    }
    let (temp, ambient) = (
        n("cell_measurement_temperature"),
        n("diffrn_ambient_temperature"),
    );
    if (temp - ambient).abs() > 5. {
        r.plat(
            193,
            'C',
            "Cell and diffraction temperatures differ by more than 5 K",
        )
    }
    for (k, v) in [(199, temp), (200, ambient)] {
        if v.round() == 273. || v.round() == 293. {
            r.plat(
                k,
                if r.current()
                    && v.round() == 293.
                    && b.get("audit_creation_method")
                        .to_ascii_uppercase()
                        .contains("SHELXL-97")
                {
                    'C'
                } else {
                    'G'
                },
                format!("Check temperature {v} K"),
            )
        }
    }
    if temp <= 0. || ambient <= 0. {
        r.add('A', "CELLK01", "Nonpositive temperature")
    }
    if n("cell_measurement_theta_min") >= n("cell_measurement_theta_max") {
        r.add('B', "CELLT01", "Invalid cell theta limits")
    }
    let (ng, nu, all, nr, np) = (
        n("reflns_number_gt"),
        n("reflns_number_total"),
        n("diffrn_reflns_number"),
        n("refine_ls_number_reflns"),
        n("refine_ls_number_parameters"),
    );
    if ng > nu {
        r.add('A', "REFLG01", "Observed count exceeds unique count")
    }
    if nu > all {
        r.plat(30, 'B', "Unique count exceeds measured count")
    }
    if nr > nu {
        r.add('C', "REFLT02", "Refined count exceeds unique data")
    }
    if nr <= np {
        r.plat(904, 'A', "Nonpositive residual degrees of freedom")
    }
    if ng / nu < 0.50 {
        r.plat(
            26,
            grade(1. - ng / nu, [0.50, 0.60, 0.70]),
            format!("Observed fraction {:.3}", ng / nu),
        )
    }
    let centro = m.ops.iter().any(|o| o.rot == -IM::identity());
    data_ratio(b, m, nr, r);
    let max = n("diffrn_measured_fraction_theta_max");
    let full = n("diffrn_measured_fraction_theta_full");
    let max_t = n("diffrn_reflns_theta_max");
    let full_t = n("diffrn_reflns_theta_full");
    if full_t > max_t + 0.05 {
        r.add('C', "EXP.THETA", "Full theta exceeds maximum")
    }
    if max > 0.
        && full > 0.
        && max - full > 0.002000001
        && (r.current() && full_t < max_t || !r.current())
    {
        let ratio = full / max;
        r.plat(
            19,
            if r.current() {
                'G'
            } else {
                grade(1. - ratio, [0., 0.02, 1.])
            },
            format!("Completeness ratio at theta_full vs theta_max = {ratio:.5}"),
        );
        r.evidence(json!({"field":"_diffrn_measured_fraction_theta_full","fraction_full":full,"fraction_max":max,
            "theta_full_deg":opt(full_t),"theta_max_deg":opt(max_t),"ratio":ratio}))
    }
    let use_full = full >= max || (!max.is_finite() && full.is_finite());
    let (x, k, code, limits) = if use_full {
        (full, "full", 29, [0.02, 0.04, 0.06])
    } else {
        (max, "max", 28, [0.05, 0.10, 0.15])
    };
    if 1. - x > limits[0] + 1e-9 {
        r.findings.retain(|f| f.id != "EXP.COMPLETENESS");
        r.plat(
            code,
            grade(1. - x - 1e-9, limits),
            format!("Fraction at theta {k} = {x:.4}"),
        )
    }
    let full_stol = full_t.to_radians().sin() / n("diffrn_radiation_wavelength");
    if use_full && full_t < max_t && full_stol < 0.594 {
        r.plat(
            27,
            grade(10. * (0.6 - full_stol), [0.06, 0.07, 0.08]),
            format!("Low theta_full {full_t:.2} degrees"),
        )
    }
    for h in ["h", "k", "l"] {
        if n(&format!("diffrn_reflns_limit_{h}_min")) > n(&format!("diffrn_reflns_limit_{h}_max")) {
            r.add('B', "REFLL01", format!("Inverted {h} limits"))
        }
    }
    let f = n("refine_ls_abs_structure_Flack");
    let s = su(get("refine_ls_abs_structure_Flack"));
    if !centro && m.max_z() > 14 && !f.is_finite() {
        r.plat(34, 'C', "No Flack parameter")
    }
    if f.is_finite() {
        r.metric("Flack_x", f);
        r.metric("Flack_sigma", s);
        if s > 0.2 {
            r.plat(32, 'G', format!("Flack uncertainty {s}"))
        }
        if !s.is_finite() && f != 0.5 {
            r.plat(36, 'C', "Missing Flack uncertainty")
        }
        if centro {
            r.plat(781, 'C', "Flack parameter in a centrosymmetric group")
        } else if m.ops.iter().all(|o| o.rot.cast::<f64>().determinant() > 0.) {
            let limit = if (201301..201601).contains(&r.era()) {
                2.
            } else {
                3.
            };
            if s.is_finite() && f > limit * s + 1e-10
                || !r.scientific()
                    && r.current()
                    && f == 0.5
                    && !s.is_finite()
                    && r.info.contains_key("inversion_twin")
            {
                let message = if s.is_finite() {
                    format!("Flack x {f} exceeds {limit} standard uncertainties")
                } else {
                    "Inversion twin fraction fixed at 0.5, review the absolute structure".into()
                };
                r.plat(33, 'G', message);
                r.evidence(json!({"field":"_refine_ls_abs_structure_Flack","x":f,"su":opt(s),"limit":limit,"fixed":!s.is_finite()}))
            }
        }
        if !centro
            && f > 3. * s + 1e-10
            && s > 0.
            && m.max_z() > 14
            && (r.scientific()
                || m.ops
                    .iter()
                    .all(|op| op.rot.cast::<f64>().determinant() > 0.))
            && !r.info.contains_key("refinement_twin")
            && !r.info.contains_key("inversion_twin")
            && !get("refine_ls_abs_structure_details")
                .to_lowercase()
                .contains("inversion twin")
            && (uses_modern_shelxl(b)
                || get("refine_ls_abs_structure_details")
                    .to_lowercase()
                    .contains("parsons"))
        {
            r.plat(
                987,
                'B',
                format!("Flack x = {f} exceeds 3 s.u. Check inversion-twin refinement"),
            );
            r.evidence(json!({"field":"_refine_ls_abs_structure_Flack","Flack_x":f,"su":s,"z":f/s,"method":get("refine_ls_abs_structure_details")}))
        }
        if f > 0.5 {
            r.plat(
                907,
                'C',
                format!("Check inversion of the model, Flack x = {f}"),
            )
        }
        if f == 0. && s > 0. {
            r.plat(
                850,
                if r.current() { 'G' } else { 'C' },
                format!("Flack parameter exactly zero with s.u. {s}"),
            )
        }
        if get("refine_ls_abs_structure_details").is_empty() {
            r.add('C', "STRDE01", "Missing absolute-structure explanation")
        }
    }
    let shift_tags = [
        "refine_ls_shift/su_max",
        "refine_ls_shift/esd_max",
        "refine_ls_shift_over_su_max",
    ];
    let shift = number(b.first(&shift_tags));
    if shift.abs() > 0.05 {
        r.plat(
            80,
            grade(shift.abs(), [0.05, 0.10, 0.20]),
            format!("Maximum shift/s.u. {shift:.5}"),
        );
        r.evidence(json!({"value":shift,"field":shift_tags.iter().find(|tag|b.has(tag))}))
    } else if !shift.is_finite() && n("refine_ls_number_parameters") > 0. && !r.scientific() {
        r.plat(
            81,
            'A',
            "No numerical maximum shift/s.u. for the final refinement cycle",
        );
        r.evidence(json!({"field":"_refine_ls_shift/su_max","accepted_fields":shift_tags}));
    }
    let (hi, lo) = (n("refine_diff_density_max"), n("refine_diff_density_min"));
    if lo > 0. {
        r.plat(99, 'C', "Positive residual minimum")
    }
    if hi > 0. && lo < 0. {
        let ratio = hi / (-lo);
        r.metric("residual_asymmetry", ratio);
        if ratio > 2. && hi > 0.40 {
            r.plat(
                94,
                grade(ratio, [2., 4., 8.]),
                format!("Ratio of residual extrema {ratio:.3}"),
            )
        }
    }
    if !matches!(
        get("diffrn_radiation_probe").to_ascii_lowercase().as_str(),
        "neutron" | "electron"
    ) {
        for (code, v) in [(97, hi), (98, -lo)] {
            let test = 10. * v / m.max_z().max(1) as f64;
            if test > 0.75 {
                r.plat(
                    code,
                    grade(test, [0.75, 1., 2.]),
                    format!(
                        "Large residual density {:.3} e/Å³",
                        if code == 97 { hi } else { lo }
                    ),
                )
            }
        }
    }
    if get("diffrn_radiation_probe").eq_ignore_ascii_case("electron") {
        r.plat(970, 'G', "Electron diffraction")
    }
    let wl = n("diffrn_radiation_wavelength");
    for (k, v) in [
        ("MO", 0.71073),
        ("CU", 1.54178),
        ("AG", 0.56087),
        ("GA", 1.34139),
    ] {
        if get("diffrn_radiation_type")
            .to_ascii_uppercase()
            .starts_with(k)
            && (wl - v).abs() > 0.02
        {
            r.add('B', "RADNW01", format!("Wavelength {wl} A versus {k}"))
        }
    }
    if let Ok(sum) = formula(get("chemical_formula_sum"))
        && z > 0.
    {
        let diff = |a: &BTreeMap<String, f64>, b: &BTreeMap<String, f64>| {
            a.keys().chain(b.keys()).any(|k| {
                (a.get(k).unwrap_or(&0.) - b.get(k).unwrap_or(&0.)).abs()
                    > 0.03_f64.max(0.005 * a.get(k).unwrap_or(&0.))
            })
        };
        let site = m.counts.iter().map(|(k, v)| (k.clone(), *v / z)).collect();
        let mismatch = diff(&sum, &site);
        let level = if r.current() && r.info.contains_key("solvent_mask") {
            'G'
        } else {
            'C'
        };
        if mismatch {
            if let Some(f) = r.findings.iter_mut().find(|x| x.id == "CHEM.SUM") {
                f.level = 'G';
                f.update_signature();
            } else {
                r.typed(
                    'G',
                    "CELLZ01",
                    "1",
                    "Atom content differs from the formula times Z",
                )
            }
            r.plat(41, level, "Sum formula versus atom sites");
            r.evidence(json!({"declared":sum,"modeled":site,"Z":z}))
        }
        let polymer = g.dimension() > 0;
        let calc_z = if polymer {
            crate::contents::repeat_z(m, g, r.current()) as f64
        } else {
            z
        };
        r.metric("Z_from_repeat", calc_z);
        let factor = calc_z / z;
        if !r.scientific()
            && calc_z > 0.
            && mr > 0.
            && let Some(&rho) = r.metrics.get("model_density_g_cm3")
        {
            let mask = r.info.contains_key("solvent_mask");
            let weight = rho * 0.602214076 * m.c.volume / calc_z;
            let delta = mr / factor - weight;
            let percent = 100. * delta.abs() / weight;
            if !mask && percent > 0.1 && r.era() >= 201401 {
                r.plat(
                    43,
                    grade(percent, [0.1, 1., 10.]),
                    format!("Formula mass differs by {delta:.3} Da per structural repeat"),
                );
                r.evidence(json!({"mass_from_sites":weight,"mass_from_CIF":mr/factor,"Z_from_repeat":calc_z,"percent":percent}))
            }
            if dx > 0. {
                let p = 100. * (dx - rho).abs() / dx;
                r.findings.retain(|x| x.id != "CHEM.DENSITY");
                if p > 1. && (!mask || !r.current()) {
                    r.plat(
                        44,
                        if mask { 'G' } else { grade(p, [1., 5., 10.]) },
                        format!(
                            "Calculated and reported densities differ by {:.4} g/cm3",
                            (rho - dx).abs()
                        ),
                    );
                    r.evidence(json!({"reported_density":dx,"atom_site_density":rho,"percent":p,"solvent_mask":mask}))
                }
            }
        }
        let reducible = polymer && (factor - 1.).abs() > 0.001;
        if reducible {
            if !mismatch && (r.current() || r.era() < 201101) {
                r.plat(
                    41,
                    level,
                    "Different normalization of the reported formula and the polymer repeat",
                );
                r.evidence(json!({"declared":sum,"factor":factor}))
            }
            r.plat(
                45,
                if r.era() >= 201205 { 'G' } else { 'C' },
                format!("Calculated and reported Z differ by a factor {factor}"),
            );
            r.evidence(json!({"Z":z,"Z_from_repeat":z*factor,"factor":factor}))
        }
        let moiety_text = get("chemical_formula_moiety");
        if let Ok(moiety) = formula(moiety_text) {
            let other = diff(&moiety, &site);
            let charges = moiety_text.contains(['+', '-']);
            let parts = moiety_text.split(',').map(str::trim).collect::<Vec<_>>();
            let mut masses = Vec::new();
            let mut fractional = false;
            let mut syntax = moiety_text.contains('[');
            static ONE: LazyLock<Regex> =
                LazyLock::new(|| Regex::new(r"(?:^|[\s,(])([A-Z][a-z]?)1\b").unwrap());
            for &p in &parts {
                let until = p
                    .bytes()
                    .take_while(|b| b.is_ascii_digit() || *b == b'.')
                    .count();
                let scale = if until == 0 { 1. } else { number(&p[..until]) };
                fractional |= scale < 1.;
                syntax |= p.starts_with('(') || ONE.is_match(p);
                if let Ok(f) = formula(p) {
                    let total = f.iter().map(|(k, n)| ELEMENTS[k].mass * *n).sum::<f64>();
                    masses.push(total / scale);
                }
            }
            let order = masses.windows(2).any(|w| w[1] > w[0] + 0.1) && (charges || polymer);
            r.put(
                "moiety_comparison",
                json!({"text":moiety_text,"formula":moiety,"masses_Da":masses,
                "contains_charge":charges,"fractional_moieties":fractional,"formula_order":!order,
                "noncanonical_notation":syntax,"differs_from_site_sum":other}),
            );
            let notation = !r.scientific() && (fractional || syntax || order) && r.era() >= 201401;
            let precision_difference = r.current()
                && moiety
                    .iter()
                    .any(|(k, n)| sum.get(k).is_some_and(|x| (n - x).abs() > 0.0005));
            if other || reducible || notation || precision_difference || mismatch && r.current() {
                let why = if other {
                    "Moiety formula versus atom sites"
                } else if reducible {
                    "Moiety formula differs from the polymer repeat"
                } else if precision_difference {
                    "Formula coefficients differ in precision"
                } else if fractional {
                    "Reported fractional multiplier for a molecular component"
                } else if syntax {
                    "Noncanonical moiety formula notation"
                } else if order {
                    "Reported moiety order differs from the major residue first convention"
                } else {
                    "Inconsistent sum and moiety formulae"
                };
                r.plat(
                    42,
                    if r.era() >= 202401 {
                        level
                    } else if r.era() >= 201205 {
                        'G'
                    } else {
                        'C'
                    },
                    why,
                );
                r.evidence(
                    json!({"declared":moiety,"modeled":site,"Z":z,"factor":factor,"order":order}),
                )
            }
            if !r.current() && diff(&moiety, &sum) {
                r.typed('G', "FORMU01", "1", "Sum and moiety formula counts differ");
                r.evidence(json!({"sum":sum,"moiety":moiety}))
            }
        }
        let missing_h = sum.get("H").unwrap_or(&0.) - site.get("H").unwrap_or(&0.);
        if !r.current() && mismatch {
            r.typed('G', "FORMU01", "2", "Atom site and formula counts differ");
            r.evidence(json!({"sum":sum,"modeled":site}));
            let only_h = sum.keys().chain(site.keys()).all(|key| {
                key == "H"
                    || (sum.get(key).unwrap_or(&0.) - site.get(key).unwrap_or(&0.)).abs() <= 0.03
            });
            if missing_h > 0.1 || !only_h {
                r.typed(
                    'G',
                    "CELLZ01",
                    "1",
                    if only_h {
                        "Hydrogen deficit in atom sites"
                    } else {
                        "Mismatch in non-hydrogen counts. Review symmetry, disorder and solvent"
                    },
                );
                r.evidence(json!({"missing_H_per_formula":missing_h,"only_H":only_h,"Z":z,"modeled":site,"sum":sum}))
            }
        }
        if missing_h > 0.1 {
            r.info("hydrogen_deficit", "yes")
        }
    }
}

/// Round only the displayed traditional test. The full directional
/// uncertainty and both unrounded projections remain available as evidence.
fn legacy_hirshfeld(delta: f64, sigma: f64) -> (f64, f64) {
    let unit = 10f64.powf(sigma.log10().floor());
    if !(unit > 0. && unit.is_finite()) {
        return (delta, sigma);
    }
    let step = (if sigma < 1.95 * unit {
        0.1 * unit
    } else {
        unit
    })
    .max(1e-5);
    (
        ((delta / step) + 0.05).round() * step,
        (sigma / step).round().max(1.) * step,
    )
}

pub fn chemistry(
    b: &Block,
    m: &Model,
    g: &Graph,
    adp: &Graph,
    r: &mut Report,
    exp: bool,
    full: bool,
) {
    let mut methyl = Vec::new();
    let mut pairs = HashSet::new();
    let mut rigid = Vec::new();
    let mut unavailable = Vec::new();
    // The historical thermal-motion protocol is applied to organic
    // residues containing enough non-H tensors to determine a rigid body.
    // Report all projected deltas even when the thermal test is inapplicable.
    let organic =
        m.counts.contains_key("C") && ["H", "D", "F"].iter().any(|k| m.counts.contains_key(*k));
    let mut anisotropic = vec![0usize; adp.size.len()];
    for (i, &p) in adp.component.iter().enumerate() {
        if !m.atom(i).h() && m.atom(i).aniso.is_some() && m.atom(i).occ > 0. {
            anisotropic[p] += 1
        }
    }
    let compatibility = exp && !r.scientific();
    if compatibility {
        r.info("rigid_bond_significance","Traditional organic residue test, ≥7 non-H tensors. Display precision for the difference and mean diagonal s.u., directional values retained separately.")
    }
    let uncertainty = crate::uncertainty::Uncertainties::new(m, b);
    if r.scientific() {
        r.info(
            "rigid_bond_significance",
            "bond-axis projection of Uij with available coordinate and ADP standard uncertainties",
        );
        r.info(
            "contact_connectivity",
            "integer translation lattice of periodic bond paths",
        );
    }
    let population = g.heavy_population(m);
    let solvent = g.component_class(m, &population);
    if compatibility {
        let archive = r.info.get("rules").is_some_and(|v| v == "archive");
        r.findings.retain_mut(|f| {
            if !matches!(f.id.as_str(), "ADP.RATIO" | "ADP.NPD") {
                return true;
            }
            let Some(id) = f.evidence["atom"].as_str().and_then(|s| m.atom_id(s).ok()) else {
                return true;
            };
            let minor = solvent[g.component[m.origin[id]]];
            if f.id == "ADP.NPD" {
                if minor {
                    f.code = "PLAT212".into();
                    f.kind = kind(&f.code);
                    f.evidence["minor_residue"] = json!(true);
                    f.update_signature();
                }
                return true;
            }
            let x = &m.atoms[id];
            let disordered = archive && (x.occ < 0.999 || !matches!(x.group.as_str(), "" | "0"));
            let limits = if disordered && minor {
                [5., 7., 9.]
            } else if minor {
                [4., 5., 6.]
            } else {
                [3., 4., 5.]
            };
            let ratio =
                (f.evidence["amplitude_ratio"].as_f64().unwrap_or_default() * 10.).round() / 10.;
            if ratio <= limits[0] {
                return false;
            }
            if disordered || minor {
                f.code = match (disordered, minor) {
                    (true, true) => "PLAT216",
                    (true, false) => "PLAT215",
                    _ => "PLAT214",
                }
                .into();
                f.kind = kind(&f.code);
            }
            f.level = grade(ratio, limits);
            f.evidence["minor_residue"] = json!(minor);
            f.update_signature();
            true
        })
    }
    let mut u_ranges = BTreeMap::<(bool, usize, String), Vec<(f64, &str)>>::new();
    let (mut hcount, mut h_ref, mut nh, mut dflag, mut uflag, mut donor_h, mut refined_c) =
        (0, 0, 0, 0, 0, 0, 0);
    let mut heavy_bonds = BTreeSet::new();
    let mut tabulated_centres = BTreeMap::new();
    let mut tensors = Vec::new();
    let bins = Bins::new(m, 4.);
    let mut isolated_oxygen = Vec::new();
    let bridges = crate::interactions::protons::bridges(m, g);
    let proton_sites: HashSet<_> = bridges.iter().map(|v| v.h).collect();
    crate::interactions::protons::analyze(m, &bridges, exp, r);
    let mut constrained = [Vec::new(), Vec::new()];
    let mut riding = Vec::new();
    let shared: HashSet<_> = m
        .origin
        .iter()
        .copied()
        .filter(|&i| {
            if m.atom(i).occ >= 0.999 {
                return false;
            }
            let p = m.images[i].p;
            let mut coincident = false;
            bins.neighbors(p, |j| {
                if j != i && m.c.near(p - m.images[j].p, 0.002) {
                    coincident = true
                }
            });
            coincident
        })
        .map(|i| m.images[i].site)
        .collect();
    for (id, &i) in m.origin.iter().enumerate() {
        let x = m.atom(i);
        let centered = &m.images[i];
        if x.occ <= 0. {
            continue;
        }
        if exp {
            methyl::inspect(m, g, i, r, &mut methyl, full);
            // Confusing the SHELX population factor with the CIF occupancy
            // gives precisely 1 / site symmetry order on a fully occupied site.
            if !x.h()
                && x.occ < 0.999
                && x.mult < m.ops.len()
                && !shared.contains(&id)
                && matches!(x.group.as_str(), "" | "0")
            {
                let order = m.ops.len() as f64 / x.mult as f64;
                if (x.occ * order - 1.).abs() < 1e-4
                    && !su(b.row("atom_site_occupancy", x.row)).is_finite()
                {
                    r.plat(76,'C',format!("{} special-position occupancy {} equals 1 / site-symmetry order {order}",x.label,x.occ));
                    r.evidence(json!({"field":"_atom_site_occupancy","row":x.row+1,"atom":x.label,
                     "occupancy":x.occ,"multiplicity":x.mult,"site_symmetry_order":order,
                     "review":"Confirm partial occupation against stoichiometry and the original population factor"}))
                }
            }
        }
        let sol = solvent[g.component[i]];
        let part = x.occ < 0.999 || !matches!(x.group.as_str(), "" | "0");
        let nb = &g.adj[i];
        let flags = [
            "atom_site_refinement_flags",
            "atom_site_refinement_flags_posn",
            "atom_site_refinement_flags_adp",
        ]
        .map(|tag| b.row(tag, x.row))
        .join("")
        .to_ascii_uppercase();
        if exp && r.current() {
            let su_occ = su(b.row("atom_site_occupancy", x.row));
            if x.occ < 0.999 && (!su_occ.is_finite() || su_occ == 0.) {
                if r.era() >= 202401 && (x.occ == 0.5 || x.occ == 0.25) {
                    constrained[(x.occ == 0.25) as usize].push(&x.label)
                } else {
                    r.plat(
                        300,
                        'G',
                        format!("Occupancy of {} constrained at {}", x.label, x.occ),
                    );
                    r.evidence(json!({"atom":x.label,"occupancy":x.occ}))
                }
            }
            if !x.h() {
                let sd = V::from_fn(|j, _| x.sigma[j] * m.c.p[j]);
                let ratio = sd.max() / sd.min();
                if sd.min() > 0. && ratio > 3. {
                    r.plat(
                        160,
                        grade(ratio, [10., 99., 999.]),
                        format!("{} max/min coordinate s.u. ratio {ratio:.2}", x.label),
                    );
                    r.evidence(json!({"atom":x.label,"axis_sigma_A":sd.as_slice(),"ratio":ratio}))
                }
            }
        }
        if flags.contains('D') {
            dflag += 1
        }
        if !x.h() && flags.contains(['U', 'T']) {
            uflag += 1
        }
        if x.h() {
            hcount += 1;
            let refined = x.sigma.max() > 0.;
            if refined {
                h_ref += 1
            }
            if let Some(edge) = nb.first() {
                let y = m.atom(edge.to);
                if y.el == "C" && refined && m.max_z() > 18 {
                    refined_c += 1
                }
                if let Some((uh, up)) = x.u.zip(y.u)
                    && up - uh > 0.01
                    && x.occ >= 0.999
                {
                    r.plat(
                        245,
                        grade(up - uh, [0.01, 0.05, 0.1]),
                        format!(
                            "{} Uiso below {} Ueq by {:.4} A^2",
                            x.label,
                            y.label,
                            up - uh
                        ),
                    )
                }
                if !refined && matches!(y.el.as_str(), "O" | "N" | "S") {
                    donor_h += 1
                }
            }
        } else {
            nh += 1
        }
        if let Some(u) = x.u
            && u > 0.
            && (!part || x.occ >= 0.5 || r.scientific())
        {
            u_ranges
                .entry((sol, g.component[i], x.el.clone()))
                .or_default()
                .push((u, &x.label))
        }
        if x.aniso.is_some() && !x.h() {
            let eig = centered.u.symmetric_eigen();
            let val = eig.eigenvalues;
            if full {
                tensors.push(json!({"atom":x.label,"U_cart_A2":rows(centered.u),"eigenvalues_A2":val.as_slice(),"axes_columns":rows(eig.eigenvectors),"Ueq_A2":x.u,"positive":val.min()>0.}))
            }
        }
        if !x.h() {
            // Keep the number of independent bond orbits distinct from
            // a geometry table centred on a site of higher symmetry.
            // Each distinct ligand at that physical centre is legitimate.
            let compatibility =
                |z: usize| matches!(z, 3 | 4 | 11 | 12 | 19 | 20 | 37 | 38 | 55 | 56 | 87 | 88);
            let mut record = |e: &crate::graph::Edge| {
                let y = m.atom(e.to);
                if y.h() || y.occ <= 0. {
                    return;
                }
                let orbit = crate::graph::bond_orbit(m, i, e);
                heavy_bonds.insert(orbit);
                if x.mult < y.mult {
                    *tabulated_centres.entry(orbit).or_insert(0usize) += 1;
                }
            };
            for e in &adp.adj[i] {
                record(e)
            }
            if !std::ptr::eq(g, adp) {
                for e in nb {
                    let y = m.atom(e.to);
                    if (compatibility(x.e().z) || compatibility(y.e().z))
                        && !adp.connected(i, e.to, e.s)
                        && !(x.e().metal && y.e().metal)
                    {
                        record(e)
                    }
                }
            }
        }
        let mut neqs = Vec::new();
        let mut local_values = Vec::new();
        let parent = |e: &crate::graph::Edge| {
            let j = e.to;
            j == m.origin[m.images[j].site]
                && centered.shift == crate::graph::add(m.images[j].shift, e.s)
        };
        let mut add_neighbor = |e: &crate::graph::Edge| {
            let y = m.atom(e.to);
            if y.h() || y.occ <= 0. {
                return;
            }
            if (r.scientific() || parent(e))
                && let Some(u) = y.u
                && u > 0.
            {
                neqs.push((u, if r.scientific() { y.occ } else { 1. }));
                local_values.push((y.label.as_str(), u, y.occ, e.d))
            }
        };
        if !x.h() {
            // Ionic donors can lie beyond the sum of covalent radii.
            // Use the observed/validated coordination shell for comparison
            // of thermal motion. Retain the independent rigid-bond screen.
            let ionic = |a: &Atom| {
                matches!(
                    a.e().z,
                    3 | 4 | 11 | 12 | 19 | 20 | 37 | 38 | 55 | 56 | 87 | 88
                )
            };
            for e in &adp.adj[i] {
                let y = m.atom(e.to);
                let through = compatibility
                    && ((x.e().metal && y.el == "C" || y.e().metal && x.el == "C")
                        && e.d > 2.36
                        && adp.adj[if x.e().metal { e.to } else { i }]
                            .iter()
                            .filter(|f| {
                                matches!(m.atom(f.to).el.as_str(), "N" | "O" | "S") && f.d < 1.85
                            })
                            .count()
                            >= 2);
                if !through {
                    add_neighbor(e)
                }
            }
            if compatibility {
                for e in nb {
                    let y = m.atom(e.to);
                    if (ionic(x) && matches!(y.el.as_str(), "N" | "O" | "F")
                        || ionic(y) && matches!(x.el.as_str(), "N" | "O" | "F"))
                        && !adp.connected(i, e.to, e.s)
                    {
                        add_neighbor(e)
                    }
                }
            }
        }
        for e in &adp.adj[i] {
            let j = e.to;
            let jj = m.images[j].site;
            let y = m.atom(j);
            if x.h() || y.h() {
                continue;
            }
            let orbit = crate::graph::bond_orbit(m, i, e);
            if x.aniso.is_none() || y.aniso.is_none() {
                continue;
            }
            if !pairs.insert(orbit) {
                continue;
            }
            let v = e.delta / e.d;
            let a = v.dot(&(centered.u * v));
            let other = &m.images[j];
            let u = v.dot(&(other.u * v));
            let var = centered
                .projected_error(x, v)
                .hypot(other.projected_error(y, v));
            let delta = (a - u).abs();
            let metal = x.e().metal || y.e().metal;
            let pair = format!("{} -- {}", x.label, y.label);
            // Traditional rigid-bond screening uses per-atom mean diagonal s.u.
            // Keep the full directional error propagation as an independent quantity.
            let diagonal = |a: &Atom| a.err[..3].iter().sum::<f64>() / 3.;
            let legacy = diagonal(x).hypot(diagonal(y));
            let (display_delta, display_su) = legacy_hirshfeld(delta, legacy);
            let projected = uncertainty.rigid_bond(m, i, e);
            let complete = projected.is_some();
            let (z, method) = if !complete {
                (f64::NAN, "unavailable")
            } else if r.scientific() {
                if let Some(bond) = &projected
                    && bond.total > 0.
                {
                    (delta / bond.total, bond.method)
                } else {
                    (f64::NAN, "unavailable")
                }
            } else if diagonal(x) > 0. && diagonal(y) > 0. {
                (display_delta / display_su, "rounded_mean_diagonal_su")
            } else {
                (delta / var, "directional_independent")
            };
            let same_major = (x.occ - y.occ).abs() < 0.0001 && x.occ > 0.5;
            let ionic = |a: &Atom| {
                matches!(
                    a.el.as_str(),
                    "Li" | "Na"
                        | "K"
                        | "Rb"
                        | "Cs"
                        | "Fr"
                        | "Be"
                        | "Mg"
                        | "Ca"
                        | "Sr"
                        | "Ba"
                        | "Ra"
                )
            };
            let bonded = if metal {
                let (metal, ligand, lig) = if x.e().metal { (x, y, j) } else { (y, x, i) };
                let through = matches!(ligand.el.as_str(), "C" | "N" | "S" | "P")
                    && g.adj[lig].iter().filter(|a| m.atom(a.to).el == "O").count() >= 2;
                let limit = if r.scientific() {
                    metal.e().cov + ligand.e().cov + 0.46
                } else {
                    crate::graph::validation_radius(metal)
                        + crate::graph::validation_radius(ligand)
                        + 0.40
                };
                !ionic(metal) && !ligand.e().metal && !through && e.d < limit
            } else {
                true
            };
            let eligible = !compatibility || organic && anisotropic[adp.component[i]] >= 7;
            let candidate = eligible
                && bonded
                && !shared.contains(&id)
                && !shared.contains(&jj)
                && (same_major || x.occ >= 0.999 || y.occ >= 0.999);
            let screen = candidate && complete;
            if candidate && !complete {
                unavailable.push(
                    json!({"a":m.trace(i,[0;3]),"b":m.trace(j,e.s),"delta_A2":delta,
                    "reason":"missing_or_degenerate_projected_uncertainty"}),
                );
            }
            let evidence = json!({"a":m.trace(i,[0;3]),"b":m.trace(j,e.s),"screened":screen,"thermal_test_eligible":eligible,"distance_A":e.d,"U_parallel_A2":[a,u],"delta_A2":delta,"sigma_independent_A2":complete.then_some(var),"z_independent":opt(delta/var).filter(|_|complete),"mean_diagonal_sigma_A2":legacy,"rounded_delta_A2":display_delta,"rounded_sigma_A2":display_su,"z":opt(z),"screening_method":method,
                "projection":projected.as_ref().map(|p|json!({"method":p.method,"sigma_A2":p.total,
                "sigma_ADP_A2":p.adp,"sigma_xyz_A2":p.coord,"sigma_cell_A2":p.cell,"cross_variance_A4":p.cross,
                "z":opt(delta/p.total)}))});
            if full {
                rigid.push(evidence.clone())
            }
            if !screen {
                continue;
            }
            let z_screen = if r.scientific() {
                z
            } else {
                (z * 10.).round() / 10.
            };
            let code = 230 + 2 * metal as usize + sol as usize;
            let cutoff = if code == 233 { 10. } else { 5. };
            if (r.scientific() || var > 0.) && z_screen > cutoff && delta > 0.001 {
                let critical = match code {
                    231 => 9.,
                    232 => 10.,
                    233 => 15.,
                    _ => 7.,
                };
                let stol = b.num("diffrn_reflns_theta_max").to_radians().sin()
                    / b.num("diffrn_radiation_wavelength");
                let halogen = |t: &Atom| matches!(t.el.as_str(), "F" | "Cl" | "Br" | "I");
                let linear = |at: usize| {
                    let edges = &g.adj[at];
                    edges.len() == 2
                        && !m.atom(at).e().metal
                        && angle(edges[0].delta, edges[1].delta) > 165.
                };
                let long_o = (x.el == "O" || y.el == "O")
                    && ((x.el == "Zn" || y.el == "Zn") && e.d > 2.30
                        || x.e().z.max(y.e().z) > 36 && e.d > 2.60);
                let gentle = part
                    || y.occ < 0.999
                    || long_o
                    || linear(i)
                    || linear(j)
                    || (metal || x.el == "Si" || y.el == "Si") && (halogen(x) || halogen(y))
                    || (metal || sol)
                        && r.era() >= 201101
                        && ((stol > 0.60 && z < 10.) || (stol > 0.65 && z <= 15.));
                r.plat(
                    code,
                    if gentle {
                        'G'
                    } else {
                        grade(z_screen, [cutoff, critical, 99.])
                    },
                    format!("Hirshfeld rigid bond {pair} {z:.1} s.u."),
                );
                r.evidence(evidence.clone())
            }
            let absolute = if r.scientific() {
                delta.sqrt()
            } else {
                (delta.sqrt() * 100.).round() / 100.
            };
            if z > 2.0 && z <= 5. && absolute > 0.15 {
                r.plat(
                    234,
                    grade(absolute, [0.15, 0.25, 0.30]),
                    format!("{pair} square root of |ΔU_parallel| {:.3} A", delta.sqrt()),
                );
                r.evidence(evidence)
            }
        }
        if !x.h()
            && x.occ >= 0.999
            && neqs.len() >= 2
            && let Some(u) = x.u
        {
            let mean = neqs.iter().map(|(u, w)| u * w).sum::<f64>()
                / neqs.iter().map(|(_, w)| w).sum::<f64>();
            // Legacy neighbour tables store thermal parameters in 0.001 Å².
            // Keep the physical mean and the actual screening mean separate.
            let screen_mean = if r.scientific() {
                mean
            } else {
                neqs.iter().map(|(u, _)| (u * 1000.).round()).sum::<f64>()
                    / (1000. * neqs.len() as f64)
            };
            let diff = if r.scientific() {
                (u - mean).abs()
            } else {
                ((u - screen_mean).abs() * 1000.).round() / 1000.
            };
            let ligand = nb.iter().filter(|e| m.atom(e.to).el == "F").count();
            let special = u < mean
                && u >= 0.025
                && (x.el == "Cl" && nb.iter().filter(|e| m.atom(e.to).el == "O").count() == 4
                    || x.el == "C" && ligand >= 3
                    || x.el == "B" && ligand == 4
                    || x.el == "P" && ligand >= 6);
            if diff > 0.015 || special && mean - u > 0.005 {
                let level = if special {
                    'G'
                } else if sol {
                    'C'
                } else {
                    grade(diff, [0.015, 0.05, 0.15])
                };
                let minor = sol && population[g.component[i]] < 10.;
                r.plat(
                    (if u > mean { 241 } else { 242 }) + if minor { 2 } else { 0 },
                    level,
                    format!("{} Ueq {u:.4} vs neighbor mean {mean:.4} A^2", x.label),
                );
                r.evidence(json!({"atom":x.label,"Ueq_A2":u,"neighbor_mean_A2":mean,"neighbor_count":neqs.len(),"difference_A2":u-mean,"screening_mean_A2":screen_mean,"screened_abs_difference_A2":diff,
                    "neighbors":local_values.iter().map(|(name,value,occ,d)|json!({"atom":name,"Ueq_A2":value,"occupancy":occ,"distance_A":d})).collect::<Vec<_>>(),
                    "comparison":if r.scientific(){"occupancy-weighted periodic shell"}else{"direct ASU neighbours"}}))
            }
        }
        if !exp {
            continue;
        }
        if !part {
            let deg = nb.iter().filter(|e| m.atom(e.to).occ >= 0.5).count();
            let nonmetal = nb
                .iter()
                .filter(|e| !m.atom(e.to).e().metal && m.atom(e.to).occ > 0.5)
                .count();
            if x.h() && !proton_sites.contains(&i) && deg == 0 {
                r.plat(305, 'B', format!("{} isolated hydrogen", x.label))
            }
            if x.h() && !proton_sites.contains(&i) && deg > 1 {
                let metal = nb.iter().any(|e| m.atom(e.to).e().metal);
                let acid = nb.len() == 2
                    && (nb[0].delta - nb[1].delta).norm() < 2.50
                    && nb
                        .iter()
                        .all(|e| matches!(m.atom(e.to).el.as_str(), "O" | "N" | "F" | "S"));
                let count = nb.iter().map(|e| m.atom(e.to).occ).sum::<f64>();
                if count > 1.001 {
                    r.plat(
                        303,
                        if metal || acid {
                            'G'
                        } else {
                            grade(count, [1., 2., 3.])
                        },
                        format!("{} H atom with {count:.2} connections", x.label),
                    )
                }
            }
            if x.el == "O"
                && nb.len() == 3
                && nb.iter().filter(|e| m.atom(e.to).h()).count() == 2
                && let Some(center) = nb.iter().find(|e| m.atom(e.to).e().metal)
            {
                for h in nb.iter().filter(|e| m.atom(e.to).h()) {
                    let theta = angle(center.delta, h.delta);
                    if theta < 95. {
                        r.plat(
                            314,
                            'C',
                            format!(
                                "Small metal-water angle {}-{}-{} {theta:.2} deg",
                                m.label(center.to),
                                x.label,
                                m.label(h.to)
                            ),
                        );
                        r.evidence(json!({"metal":m.trace(center.to,center.s),"oxygen":m.trace(i,[0;3]),"hydrogen":m.trace(h.to,h.s),"angle_deg":theta}))
                    }
                }
            }
            if !x.h() && x.aniso.is_none() && b.has("atom_site_aniso_label") && x.u.is_some() {
                r.plat(
                    if sol { 202 } else { 201 },
                    'C',
                    format!("{} isotropic non-H atom", x.label),
                )
            }
            if x.el == "O" && deg == 0 {
                isolated_oxygen.push(&x.label)
            }
            if x.el == "O" && nonmetal > 2 {
                r.plat(
                    313,
                    'C',
                    format!("{} has {nonmetal} nonmetal contacts", x.label),
                )
            }
            if x.el == "C" && deg == 1 && m.atoms.iter().any(Atom::h) {
                r.plat(315, 'C', format!("{} singly connected carbon", x.label))
            }
            if matches!(x.el.as_str(), "C" | "N")
                && nonmetal > 4
                && nb.iter().all(|e| m.atom(e.to).occ >= 0.999)
            {
                r.plat(
                    (if x.el == "N" { 318 } else { 320 }) + sol as usize,
                    'B',
                    format!("{} has {nonmetal} nonmetal neighbors", x.label),
                )
            }
            if x.e().metal && deg < 2 {
                r.plat(
                    307 + deg,
                    'C',
                    format!("{} metal coordination {deg}", x.label),
                )
            }
            if !x.h() && flags.contains('R') && nb.len() == 1 {
                riding.push(&x.label)
            }
        } else if x.el == "O" && nb.is_empty() {
            r.plat(311, 'G', format!("{} isolated disordered oxygen", x.label))
        }
        if x.el == "O"
            && nb.len() == 2
            && nb
                .iter()
                .all(|e| !m.atom(e.to).h() && !m.atom(e.to).e().metal)
            && !m.atom(nb[0].to).exclusive(m.atom(nb[1].to))
        {
            let (a, b) = (m.atom(nb[0].to), m.atom(nb[1].to));
            let (idx, expected) = match (a.el.as_str(), b.el.as_str()) {
                ("C", "C") => (398, 120.),
                ("B", "B") => (397, 120.),
                ("Si", "Si") => (396, 150.),
                _ => (395, 120.),
            };
            let theta = angle(nb[0].delta, nb[1].delta);
            if (theta - expected).abs() > 10. {
                r.plat(
                    idx,
                    'G',
                    format!(
                        "{}-O-{} angle at {} is {theta:.1} degrees, expected {expected:.0}",
                        a.el, b.el, x.label
                    ),
                );
                r.evidence(json!({"atom":x.label,"angle_deg":theta,"expected_deg":expected,"ends":[m.trace(nb[0].to,nb[0].s),m.trace(nb[1].to,nb[1].s)]}))
            }
        }
    }
    if !methyl.is_empty() {
        r.put("methyl_geometry", methyl)
    }
    if !unavailable.is_empty() {
        r.count("rigid_bonds_without_su", unavailable.len());
        r.put("rigid_bonds_without_su", unavailable);
        r.note("Some rigid-bond projections lack a positive standard uncertainty. Review the available Uij terms in rigid_bonds_without_su.");
    }
    if exp {
        crate::interactions::validate(m, adp, g, b, &bridges, r)
    }
    r.count("hydrogen_sites", hcount);
    if full {
        r.put("adp", tensors);
        r.put("rigid_bonds", rigid)
    }
    for ((sol, component, el), us) in u_ranges {
        if us.len() < 2 {
            continue;
        }
        let max = us.iter().max_by(|a, b| a.0.total_cmp(&b.0)).unwrap();
        let min = us.iter().min_by(|a, b| a.0.total_cmp(&b.0)).unwrap();
        let ratio = max.0 / min.0;
        let hydrogen = matches!(el.as_str(), "H" | "D");
        let lim = if hydrogen {
            [4., 10., 99.]
        } else if sol {
            [4., 8., 12.]
        } else if r.era() >= 201401 {
            [3., 6., 10.]
        } else {
            [3., 4., 10.]
        };
        if ratio > lim[0] {
            r.plat(
                220 + sol as usize + 2 * hydrogen as usize,
                grade(ratio, lim),
                format!("{el} Ueq(max)/Ueq(min) {ratio:.3}"),
            );
            r.evidence(
                json!({"element":el,"max_site":max.1,"min_site":min.1,"min_A2":min.0,"max_A2":max.0,
                "ratio":ratio,"component":component+1,"sites":us.len()}),
            )
        }
    }
    // A lattice-wide mean can hide a highly anisotropic guest, or
    // mix tensors of independent molecules in different orientations.
    let mut means = Vec::new();
    for fragment in crate::fragments::collect(m, g) {
        let ids = fragment
            .sites
            .iter()
            .map(|&i| m.images[i].site)
            .filter(|&j| m.atoms[j].aniso.is_some() && !m.atoms[j].h())
            .collect::<BTreeSet<_>>();
        if ids.len() < 3 {
            continue;
        }
        let mut mean = M::zeros();
        let mut wt = 0.;
        for &j in &ids {
            let w = if r.scientific() { m.atoms[j].occ } else { 1. };
            mean += m.images[m.origin[j]].u * w;
            wt += w;
        }
        if wt <= 0. {
            continue;
        }
        mean /= wt;
        let ev = mean.symmetric_eigen().eigenvalues;
        if ev.min() <= 0. {
            continue;
        }
        let ratio = ev.max() / ev.min();
        let evidence = json!({"residue":fragment.id,"asymmetric_sites":ids.len(),"occupancy_weighted":r.scientific(),
            "labels":ids.iter().map(|&j|&m.atoms[j].label).collect::<Vec<_>>(),"U_cart_A2":rows(mean),
            "principal_min_A2":ev.min(),"principal_max_A2":ev.max(),"ratio":ratio});
        if if r.scientific() {
            ratio > 2.
        } else {
            ids.len() >= 6 && organic && (ratio * 10.).round() > 20.
        } {
            r.plat(
                250,
                grade(ratio, [2., 4., 9.]),
                format!(
                    "Mean ADP principal ratio for residue #{} {ratio:.3}",
                    fragment.id
                ),
            );
            r.evidence(evidence.clone())
        }
        if full {
            means.push(evidence)
        }
    }
    if !means.is_empty() {
        r.put("residue_displacements", means)
    }
    r.count("nonhydrogen_sites", nh);
    if !exp {
        return;
    }
    if !isolated_oxygen.is_empty() {
        r.plat(
            306,
            if r.current() {
                'B'
            } else if r.info.contains_key("hydrogen_deficit") {
                'A'
            } else {
                'C'
            },
            format!(
                "{} isolated oxygen sites, verify hydrogen content",
                isolated_oxygen.len()
            ),
        );
        r.evidence(json!({"atoms":isolated_oxygen}))
    }
    if !riding.is_empty() {
        r.plat(165, 'C', format!("{} non-H riding sites", riding.len()));
        r.evidence(json!({"atoms":riding}))
    }
    for (i, labels) in constrained.iter().enumerate() {
        if labels.is_empty() {
            continue;
        }
        let occ = [0.5, 0.25][i];
        r.plat(299, 'G', format!("Atom occupancy constrained at {occ}"));
        r.evidence(json!({"atoms":labels,"occupancy":occ}))
    }
    // Older publication exports frequently remove the per-site flag
    // columns. Recover explicit labels in embedded refinement records.
    // These counts are kept distinct from the deposited flags.
    let mut derived = [BTreeSet::new(), BTreeSet::new()];
    let mut lines = [Vec::new(), Vec::new()];
    if !b.has("atom_site_refinement_flags")
        && (!b.has("atom_site_refinement_flags_posn") || !b.has("atom_site_refinement_flags_adp"))
    {
        for (line, text) in crate::formats::records(
            b.first(&["shelx_res_file", "iucr_refine_instructions_details"]),
        ) {
            let mut fields = text
                .split(|c: char| c.is_whitespace() || c == ',')
                .filter(|s| !s.is_empty());
            let Some(code) = fields.next() else { continue };
            let kind = match code
                .split('_')
                .next()
                .unwrap_or("")
                .to_ascii_uppercase()
                .as_str()
            {
                "DFIX" | "DANG" | "SADI" | "SAME" | "FLAT" => 0,
                "SIMU" | "DELU" | "RIGU" | "ISOR" => 1,
                _ => continue,
            };
            let mut from = None;
            let mut range = false;
            for word in fields {
                if word == ">" || word == "<" {
                    range = true;
                    continue;
                }
                let name = word.split("_$").next().unwrap_or(word);
                if let Ok(j) = m.atom_id(name) {
                    let k = if range { from.unwrap_or(j) } else { j };
                    for id in j.min(k)..=j.max(k) {
                        let x = &m.atoms[id];
                        if kind == 0 || !x.h() {
                            derived[kind].insert(x.label.as_str());
                        }
                    }
                    from = Some(j)
                }
                range = false;
            }
            lines[kind].push(line);
        }
    }
    if derived.iter().any(|s| !s.is_empty()) {
        r.put("restraint_sites",json!({"source":"explicit labels and ranges in the embedded refinement records",
            "geometric":derived[0],"adp":derived[1],"geometric_records":lines[0],"adp_records":lines[1]}));
        if r.scientific()
            || r.info.get("rules").is_some_and(|s| s == "archive") && r.era() >= 201501
        {
            if !b.has("atom_site_refinement_flags_posn") {
                dflag = derived[0].len()
            }
            if !b.has("atom_site_refinement_flags_adp") {
                uflag = derived[1].len()
            }
        }
    }
    for (code, count, desc) in [
        (2, dflag, "Distance/angle restraints on sites"),
        (3, uflag, "ADP restraints on non-H sites"),
        (7, donor_h, "Unrefined donor H atoms"),
        (164, refined_c, "Refined carbon-bound H sites"),
    ] {
        if count > 0 && (code != 7 || r.era() >= 201112) {
            r.plat(code, 'G', format!("{desc}: {count}"));
            if matches!(code, 2 | 3) && !derived[code - 2].is_empty() {
                r.evidence(json!({"count":count,"labels":derived[code-2],"source":"embedded instructions"}))
            }
        }
    }
    let treat = b.get("refine_ls_hydrogen_treatment").to_ascii_lowercase();
    if hcount == 0 && treat == "mixed" {
        r.plat(79, 'C', "Mixed H treatment without H sites")
    }
    if hcount > 0 && h_ref == 0 && treat == "mixed" {
        r.plat(93, 'C', "Mixed H treatment without refined H positions")
    }
    if h_ref > 0 && treat == "constr" {
        r.plat(73, 'A', "Refined H positions with constrained treatment")
    }
    let unusual = m
        .atoms
        .iter()
        .filter(|x| {
            let s = x.label.to_ascii_uppercase();
            let el = x.el.to_ascii_uppercase();
            let tail = s.strip_prefix(&el).unwrap_or(&s);
            let rest = tail.trim_start_matches(|c: char| c.is_ascii_digit());
            s.len() > 4
                || s.contains(|c: char| !c.is_ascii_alphanumeric())
                || rest.len() > 1
                || !s.starts_with(&el)
        })
        .map(|x| x.label.as_str())
        .collect::<Vec<_>>();
    if !unusual.is_empty() {
        r.plat(720, 'G', format!("{} nonstandard labels", unusual.len()));
        r.evidence(json!({"atoms":unusual}))
    }
    let numeric = m
        .atoms
        .iter()
        .filter(|x| !x.label.contains(|c: char| c.is_ascii_digit()))
        .map(|x| &x.label)
        .collect::<Vec<_>>();
    if r.current() && !numeric.is_empty() {
        r.plat(
            69,
            'G',
            format!("{} atom labels without a number", numeric.len()),
        );
        r.evidence(json!({"atoms":numeric}))
    }
    let partial: Vec<_> = m
        .counts
        .iter()
        .filter(|(_, n)| (**n - n.round()).abs() > 0.02)
        .collect();
    if !partial.is_empty() {
        r.plat(77, 'C', "Nonintegral atom count in the unit cell");
        r.evidence(json!({"elements":partial}))
    }
    let nskip = m.atoms.iter().filter(|a| !a.h() && a.occ < 0.99).count();
    if r.current() && !r.scientific() && nskip < nh && nskip / 2 > (nskip / 2 + nh - nskip) / 4 {
        r.plat(
            811,
            'G',
            format!("Disordered non-H sites excluded from ADDSYM: {nskip}"),
        );
        r.evidence(
            json!({"ordered":nh-nskip,"excluded":nskip,"native_search":"ordered sites only"}),
        )
    }
    let main_component = g.component[m.origin[0]];
    let main_sites = g
        .component
        .iter()
        .zip(&m.images)
        .filter_map(|(&c, im)| (c == main_component).then_some(im.site))
        .collect::<HashSet<_>>();
    let single_residue = main_sites.len() == m.atoms.len();
    if r.current() && !r.scientific() && single_residue {
        for (code, symbol) in [(795, "C"), (796, "O"), (797, "N")] {
            let mut prev = 0;
            for x in &m.atoms {
                if x.el != symbol {
                    continue;
                }
                let Some(n) = x.label.get(1..).and_then(|s| s.parse::<usize>().ok()) else {
                    continue;
                };
                if n < prev && n > 0 {
                    r.plat(
                        code,
                        'G',
                        format!("{} appears after {symbol}{prev} in the site list", x.label),
                    );
                    break;
                }
                prev = n
            }
        }
    }
    aryl::inspect(m, g, r, full);
    bond_ranges(m, b, g, r);
    if b.has("geom_bond_distance") {
        let mut listed = 0;
        let mut table = BTreeSet::new();
        let mut h = 0;
        for i in 0..b.col("geom_bond_distance").len() {
            if let (Ok(a), Ok(c)) = (
                m.atom_id(b.row("geom_bond_atom_site_label_1", i)),
                m.atom_id(b.row("geom_bond_atom_site_label_2", i)),
            ) {
                if m.atoms[a].h() || m.atoms[c].h() {
                    h += 1;
                    continue;
                }
                if m.atoms[a].occ <= 0. || m.atoms[c].occ <= 0. {
                    continue;
                }
                listed += 1;
                let [Ok(left), Ok(right)] = [(1, a), (2, c)].map(|(k, id)| {
                    crate::geometry::point(
                        m,
                        b,
                        &m.atoms[id].label,
                        b.row(&format!("geom_bond_site_symmetry_{k}"), i),
                    )
                }) else {
                    continue;
                };
                table.insert(crate::graph::bond_orbit_at(m, a, left.frac, c, right.frac));
            }
        }
        let missing = heavy_bonds.difference(&table).count();
        r.count("bond_pairs_missing", missing);
        let expected = heavy_bonds.len();
        let centered = expected
            + tabulated_centres
                .values()
                .map(|&n| n.saturating_sub(1))
                .sum::<usize>();
        let ratio = listed as f64 / centered as f64;
        let stats = json!({"nonhydrogen_rows":listed,"distinct_reported_orbits":table.len(),"expected_orbits":expected,
            "expected_centered_rows":centered,"special_position_extra_rows":centered-expected,
            "reported_expected_ratio":opt(ratio),"missing_orbits":missing,"unmatched_orbits":table.difference(&heavy_bonds).count(),
            "hydrogen_rows":h,"occupancy":"all occupied, compatible sites"});
        r.put("bond_table", &stats);
        if centered > 0
            && if r.scientific() {
                listed > table.len() && listed > centered
            } else {
                (ratio * 100.).round() > 110.
            }
        {
            r.plat(
                764,
                'G',
                format!("Reported / expected heavy-atom bond rows {ratio:.3}"),
            );
            r.evidence(stats.clone())
        }
        if missing > 2.max(expected / 5) && table.len() < expected {
            r.plat(
                763,
                'G',
                format!("Missing heavy-atom bond orbits {missing}"),
            );
            r.evidence(stats)
        }
        if hcount > 0 && h == 0 {
            r.plat(761, 'G', "No X-H bonds listed")
        }
    }
}

/// Check distances with a shared image-aware record. Only compare a C–C
/// distance against a hybridization-dependent interval when both end
/// geometries support that classification.
fn bond_ranges(m: &Model, b: &Block, g: &Graph, r: &mut Report) {
    let neutron = b
        .get("diffrn_radiation_probe")
        .eq_ignore_ascii_case("neutron");
    let har = b
        .get("computing_structure_refinement")
        .to_ascii_lowercase()
        .contains("nosphera2");
    let carbon = |i: usize| {
        let nb = g.adj[i]
            .iter()
            .filter(|e| !m.atom(e.to).e().metal && m.atom(e.to).occ >= 0.999)
            .collect::<Vec<_>>();
        match nb.len() {
            2 if angle(nb[0].delta, nb[1].delta) > 160. => 1,
            3 if angle(nb[0].delta, nb[1].delta)
                + angle(nb[1].delta, nb[2].delta)
                + angle(nb[0].delta, nb[2].delta)
                > 350. =>
            {
                2
            }
            4 => 3,
            _ => 0,
        }
    };
    let mut checked = HashSet::new();
    for (idx, &i) in m.origin.iter().enumerate() {
        let x = m.atom(i);
        if x.h() || x.occ < 0.999 {
            continue;
        }
        if x.el == "C"
            && carbon(i) == 0
            && g.adj[i].len() == 3
            && g.adj[i]
                .iter()
                .all(|e| !m.atom(e.to).e().metal && m.atom(e.to).occ >= 0.999)
        {
            let n = &g.adj[i];
            let sum = (0..3)
                .map(|k| angle(n[k].delta, n[(k + 1) % 3].delta))
                .sum::<f64>();
            if (333.0..=350.0).contains(&sum) {
                r.plat(
                    329,
                    'C',
                    format!(
                        "Ambiguous carbon geometry at {}, angle sum {sum:.2} deg",
                        x.label
                    ),
                );
                r.evidence(json!({"atom":x.label,"angle_sum_deg":sum,"neighbours":n.iter().map(|e|m.trace(e.to,e.s)).collect::<Vec<_>>()}))
            }
        }
        for e in &g.adj[i] {
            let y = m.atom(e.to);
            let j = m.images[e.to].site;
            if y.occ < 0.999
                || !checked.insert((idx.min(j), idx.max(j), (e.d * 1e5).round() as u64))
            {
                continue;
            }
            let (base, ref_d) = if y.h() {
                match x.el.as_str() {
                    "C" => (350, if neutron || har { 1.08 } else { 0.96 }),
                    "N" if g.adj[e.to].len() == 1 => {
                        (352, if neutron || har { 1.009 } else { 0.87 })
                    }
                    "O" if g.adj[e.to].len() == 1 => (354, if neutron { 0.983 } else { 0.82 }),
                    "B" if g.adj[i].len() == 4 => {
                        match g.adj[i].iter().filter(|d| m.atom(d.to).h()).count() {
                            3 => (356, 1.16),
                            1 => (358, 1.06),
                            _ => continue,
                        }
                    }
                    _ => continue,
                }
            } else if x.el == "N" && y.el == "N" && e.d > 1.45 {
                (373, 1.45)
            } else if x.el == "C" && y.el == "C" {
                let (u, v) = (carbon(i), carbon(e.to));
                match (u.max(v), u.min(v)) {
                    (3, 3) => (360, 1.54),
                    (3, 2) => (362, 1.52),
                    (3, 1) => (364, 1.46),
                    (2, 2) => {
                        if [i, e.to].iter().all(|&at| {
                            g.adj[at].iter().filter(|f| m.atom(f.to).el == "O").count() == 2
                        }) {
                            continue;
                        }
                        (368, 1.34)
                    }
                    (2, 1) => {
                        let nitrile = g.adj[if u == 1 { i } else { e.to }]
                            .iter()
                            .any(|f| m.atom(f.to).el == "N");
                        (370, if nitrile { 1.44 } else { 1.31 })
                    }
                    (1, 1) => (372, 1.25),
                    _ if e.d < 1.15 || e.d > 1.55 => (366, 1.50),
                    _ => continue,
                }
            } else {
                continue;
            };
            let code = base + (e.d > ref_d) as usize;
            let lim = match code {
                350 => [0.11, 0.2, 0.3],
                351 => [0.14, 0.2, 0.3],
                353 => [0.13, 0.2, 0.3],
                355 => [0.18, 0.25, 0.30],
                356 | 358 => [0.05, 0.16, 0.25],
                366 => [0.35, 0.5, 1.],
                367 => [0.05, 0.2, 0.3],
                369 => [0.18, 0.22, 0.30],
                374 => [0.05, 0.15, 0.25],
                _ => [0.10, 0.20, 0.30],
            };
            let delta = if r.scientific() {
                (e.d - ref_d).abs()
            } else {
                ((e.d - ref_d).abs() * 100.).round() / 100.
            };
            if delta <= lim[0] {
                continue;
            }
            r.plat(
                code,
                if code == 371 { 'G' } else { grade(delta, lim) },
                format!(
                    "{} {} -- {} {:.4} Å",
                    if e.d > ref_d { "Long" } else { "Short" },
                    x.label,
                    y.label,
                    e.d
                ),
            );
            r.evidence(json!({"a":m.trace(i,[0;3]),"b":m.trace(e.to,e.s),"distance_A":e.d,"reference_A":ref_d,"deviation_A":e.d-ref_d}))
        }
    }
}

#[cfg(test)]
mod validation_tests {
    use super::*;
    #[test]
    fn equal_length_translated_bonds_remain_distinct() {
        let input = "data_chain
_cell_length_a 3
_cell_length_b 10
_cell_length_c 11
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_space_group_name_H-M_alt 'P 1'
loop_
_atom_site_label
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
C1 0.1 0.2 0.3
C2 0.6 0.2 0.3
loop_
_geom_bond_atom_site_label_1
_geom_bond_atom_site_label_2
_geom_bond_site_symmetry_2
_geom_bond_distance
C1 C2 . 1.50
C1 C2 1_455 1.50
";
        for (suffix, distinct, missing, extra) in [
            ("", 2, 0, false),
            ("C2 C1 1_655 1.50\n", 2, 0, true),
            ("C2 C1 . 1.50\n", 2, 0, true),
        ] {
            let b = crate::cif::parse(&format!("{input}{suffix}"))
                .unwrap()
                .remove(0);
            let mut r = Report::new("", "chain", "rust");
            let m = Model::make(&b, &mut r).unwrap();
            let g = Graph::build(&m, &b).unwrap();
            chemistry(&b, &m, &g, &g, &mut r, true, true);
            assert_eq!(r.data["bond_table"]["expected_orbits"], 2);
            assert_eq!(r.data["bond_table"]["distinct_reported_orbits"], distinct);
            assert_eq!(r.data["bond_table"]["missing_orbits"], missing);
            assert_eq!(r.findings.iter().any(|f| f.code == "PLAT764"), extra);
        }
    }
    #[test]
    fn traditional_precision_and_experiment_diagnostics() {
        for (s, z) in [
            (0.001f64.hypot(0.001), 14.3),
            (0.001f64.hypot(0.002), 10.),
            (0.002f64.hypot(0.002), 6.7),
        ] {
            let (w, t) = legacy_hirshfeld(0.02, s);
            assert_eq!((10. * w / t).round() / 10., z);
        }
        let mut r = Report::new("", "a", "rust");
        r.info("mode", "experiment");
        r.add('C', "GEO.SHORT", "C1 C2");
        r.add('G', "PLAT794", "Zn1");
        r.finish();
        r.finish();
        assert_eq!(r.findings.len(), 1);
        assert_eq!(r.counts[&'C'], 0);
        assert_eq!(r.data["ariadne_diagnostics"].as_array().unwrap().len(), 1);
        assert_eq!(r.exit(Some('C')), 1);
        assert_eq!(r.exit(Some('B')), 0);
    }
    #[test]
    fn embedded_payload_status() {
        let mut b = Block::default();
        b.set("shelx_hkl_file", " 1 2 3  4 5\n");
        refresh_embedded(&mut b, "hkl");
        b.set("shelx_hkl_file", "1 2 3  4   5\r\n");
        let mut r = Report::default();
        check_embedded(&b, &mut r, true);
        assert_eq!(r.data["embedded_file_checks"][0]["comparison"], "match");
        assert!(r.findings.is_empty());
        b.set("shelx_hkl_file", "1 2 3 4 6");
        check_embedded(&b, &mut r, true);
        assert_eq!(r.findings[0].signature, "PLAT013_ALERT_1_G");
        assert_eq!(r.findings[0].evidence["comparison"], "mismatch");
    }
}
