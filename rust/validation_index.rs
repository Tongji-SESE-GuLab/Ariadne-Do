//! Offline checkCIF catalogue. Help links are ordinary hyperlinks, never fetched by validation.
use crate::{
    agent::review,
    report::{Finding, catalog},
};
use anyhow::{Result, ensure};
use regex::Regex;
use serde_json::{Value, json};
use std::{collections::BTreeMap, sync::LazyLock};

static INDEX: LazyLock<BTreeMap<String, Value>> = LazyLock::new(|| {
    serde_json::from_str(include_str!("../assets/native_rules.json"))
        .expect("packaged validation inventory")
});
const HELP: &str = "https://journals.iucr.org/services/cif/checking/";

/// Match the filenames and anchors used in IUCr's makeHelpWindow(entry).
pub fn link(code: &str) -> Option<String> {
    if !catalog().contains_key(code) {
        return None;
    }
    let i = code.find(|c: char| c.is_ascii_digit())?;
    let (base, no) = code.split_at(i);
    Some(if base == "PLAT" {
        format!("{HELP}{code}.html")
    } else if no.len() == 3 {
        format!("{HELP}prefilter.html#{base}_{no}")
    } else {
        format!("{HELP}{base}_{no}.html")
    })
}
pub fn normalize(s: &str) -> Result<String> {
    static CODE: LazyLock<Regex> = LazyLock::new(|| {
        Regex::new(r"^([A-Z]{1,12})?_?([0-9]{0,4})(?:_ALERT_[0-9]{1,2}_[ABCG])?$").unwrap()
    });
    let val = s.trim().to_ascii_uppercase();
    let cap = CODE
        .captures(&val)
        .ok_or_else(|| anyhow::anyhow!("expected an alert code, prefix or full signature"))?;
    let base = cap.get(1).map(|v| v.as_str()).unwrap_or("PLAT");
    let number = &cap[2];
    ensure!(
        !val.is_empty() && (!number.is_empty() || val == base),
        "empty alert number"
    );
    Ok(
        if base == "PLAT" && !number.is_empty() && (cap.get(1).is_none() || val.contains("_ALERT_"))
        {
            format!("PLAT{:03}", number.parse::<usize>()?)
        } else {
            format!("{base}{number}")
        },
    )
}
pub fn native(code: &str) -> bool {
    INDEX
        .get(code)
        .and_then(|e| e["source"].as_array())
        .is_some_and(|a| !a.is_empty())
}
pub fn counts() -> (usize, usize) {
    let calculated = INDEX.keys().filter(|code| native(code)).count();
    let observed = INDEX
        .values()
        .filter(|v| {
            v["development"].as_object().is_some_and(|d| {
                d.values()
                    .any(|x| x["calculated_cases"].as_u64().is_some_and(|n| n > 0))
            })
        })
        .count();
    (calculated, observed)
}

fn requirements(code: &str) -> &'static str {
    let n = code
        .strip_prefix("PLAT")
        .and_then(|q| q.parse::<usize>().ok());
    match (code, n) {
        ("REFLT03", _) => {
            "archive before 2013 · noncentrosymmetric model, theta_max, wavelength and total reflections"
        }
        ("STRVA01", _) => "archive · noncentrosymmetric model, Flack parameter and s.u.",
        ("ABSTM02", _) => {
            "archive before 2010 · multi-scan transmission, absorption coefficient and crystal dimensions"
        }
        ("DIFF005" | "RINTA01" | "THETM01" | "CHEMW03" | "DENSD01" | "SYMMS02", _) => {
            "experiment · archive dictionary checks"
        }
        ("PUBL024", _) => "publication · archive, 2015–2021",
        (s, _) if s.starts_with("PUBL") => "publication · global CIF metadata",
        (
            _,
            Some(
                12..=14
                | 107..=109
                | 167..=169
                | 195
                | 610
                | 813
                | 823..=824
                | 937
                | 171..=179
                | 186..=192
                | 650
                | 766
                | 767
                | 860
                | 869
                | 870
                | 933
                | 936,
            ),
        ) => "experiment · embedded refinement records",
        (_, Some(110..=114 | 811)) => {
            "space group, coordinates, occupancies and candidate symmetry"
        }
        (_, Some(51)) => {
            "experiment · photon wavelength, volume, site populations and formula times Z"
        }
        (_, Some(984)) => {
            "experiment · synchrotron wavelength and explicit CIF dispersion coefficients"
        }
        (_, Some(130..=140 | 159)) => "unit cell, space group and axis setting",
        (_, Some(141..=158 | 181 | 182)) => {
            "experiment · cell parameters, standard uncertainties and space group"
        }
        (_, Some(74..=76)) => "occupancy, site multiplicity and disorder groups",
        (_, Some(80 | 81 | 86 | 87)) => "experiment · final refinement statistics",
        (_, Some(161..=163)) => {
            "experiment · general-position non-hydrogen fractional coordinates and standard uncertainties"
        }
        (_, Some(201..=203 | 210..=245)) => "site displacements, symmetry and local connectivity",
        (_, Some(340..=342 | 480..=484 | 701..=758 | 776 | 779)) => {
            "experiment · reported geometry, coordinates and image codes"
        }
        (_, Some(290..=439 | 777 | 778 | 790..=794 | 804)) => {
            "sites, occupancies and periodic geometry"
        }
        (_, Some(601 | 605 | 606)) => {
            "experiment · solvent-accessible volume and refinement records"
        }
        (_, Some(971..=978)) => "deep · difference Fourier map with reflection data",
        (_, Some(901..=969 | 992)) => "experiment · reflection records and refinement metadata",
        _ => "model or experiment · CIF metadata and sites",
    }
}

pub fn entry(code: &str, kind: &str) -> Value {
    let f = Finding {
        code: code.to_owned(),
        ..Finding::default()
    };
    let (topic, instruction) = review::guide(review::family(&f));
    let mut record = json!({"code":code,"type":kind,"help":link(code),
        "native_calculation":native(code),"review":{"topic":topic,"action":instruction}});
    if let Some(v) = INDEX.get(code) {
        if native(code) {
            record["source"] = v["source"].clone();
            record["inputs"] = json!(requirements(code));
        }
        if let Some(d) = v.get("development") {
            record["development"] = d.clone()
        }
    }
    record
}
