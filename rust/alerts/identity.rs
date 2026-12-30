//! A structured identity for a single alert, in addition to the legacy
//! benchmark subject. Only field-specific patterns supply numeric values.
//! E.g. "0.600" in a shell name is a cutoff, not a reflection count.
use crate::report::Finding;
use regex::Regex;
use serde::{Deserialize, Serialize};
use serde_json::Value;
use std::sync::LazyLock;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Quantity {
    pub metric: String,
    pub unit: String,
    pub value: f64,
    /// Half of the least significant displayed digit. Zero for counts.
    pub half_step: f64,
}

fn read_number(text: &str, metric: &str, unit: &str) -> Option<Quantity> {
    let value = text.parse::<f64>().ok().filter(|x| x.is_finite())?;
    let decimals = text.split_once('.').map_or(0, |p| p.1.len()).min(32);
    let half_step = if unit == "count" || unit == "index" {
        0.
    } else {
        0.5 * 10_f64.powi(-(decimals as i32))
    };
    Some(Quantity {
        metric: metric.into(),
        unit: unit.into(),
        value,
        half_step,
    })
}
fn measurement(f: &Finding, n: u32) -> Option<Quantity> {
    let s = &f.message;
    let raw = |metric: &str, unit: &str, x: f64| {
        x.is_finite().then(|| Quantity {
            metric: metric.into(),
            unit: unit.into(),
            value: x,
            half_step: 0.,
        })
    };
    let exact =
        |metric: &str, unit: &str, field: &str| raw(metric, unit, f.evidence[field].as_f64()?);
    let parse = |p: &Regex, k: &str, u: &str| read_number(p.captures(s)?.get(1)?.as_str(), k, u);
    let number_end = |k: &str, u: &str| {
        parse(
            re!(
                r"(?i)(?:^|\s|=)([-+]?\d+(?:\.\d+)?)\s*(?:ratio|info|times|low|note|report|check|oblat(?:e)?|prolat(?:e)?|units?|perc)?[.!]?\s*$"
            ),
            k,
            u,
        )
    };
    let decimal_angstrom =
        |k: &str| parse(re!(r"(?i)(?:^|\s)(\d+\.\d+)\s*(?:ang\.?|Å|A)\s*$"), k, "Å");
    let first_count = || parse(re!(r"^\s*(\d+)\s+"), "count", "count");
    let count = || {
        exact("count", "count", "count")
            .or_else(first_count)
            .or_else(|| number_end("count", "count"))
    };
    let percentage =
        |metric: &str| parse(re!(r"([-+]?\d+(?:\.\d+)?)\s*(?:%|[Pp]erc\.)"), metric, "%");
    match n {
        2
        | 3
        | 4
        | 7
        | 69
        | 164
        | 165
        | 166
        | 168
        | 169
        | 171..=179
        | 186
        | 187
        | 306
        | 720
        | 768
        | 789
        | 802
        | 804
        | 860
        | 913
        | 918
        | 919
        | 933
        | 934
        | 948
        | 978 => count().filter(|q| q.value.fract() == 0. && q.value >= 0.),
        19 => exact("completeness_ratio", "1", "ratio")
            .or_else(|| number_end("completeness_ratio", "1"))
            .or_else(|| parse(re!(r"([0-9]+\.[0-9]+)\s+Why"), "completeness_ratio", "1")),
        20 => number_end("Rint", "1"),
        75 | 76 => exact("occupancy", "1", "occupancy")
            .or_else(|| parse(re!(r"(?i)occupancy\s+(\d+(?:\.\d+)?)"), "occupancy", "1")),
        86 | 87 => {
            exact("goodness_of_fit", "1", "value").or_else(|| number_end("goodness_of_fit", "1"))
        }
        203 => exact("Uiso", "Å²", "U_A2").or_else(|| number_end("Uiso", "Å²")),
        224 => exact("delta_Ueq", "Å²", "absolute_difference_A2")
            .or_else(|| parse(re!(r"(?i)by\s*([-+]?\d*\.\d+)"), "delta_Ueq", "Å²")),
        148 => exact("cell_su", "Å", "su_A").or_else(|| decimal_angstrom("cell_su")),
        149 => exact("cell_su", "°", "su_deg")
            .or_else(|| parse(re!(r"(?i)([0-9]+\.[0-9]+)\s+deg"), "cell_su", "°")),
        23 => parse(
            re!(r"(?i)\b(\d+(?:\.\d+)?)\s*(?:Ang-1|A\^-1|Å⁻¹)"),
            "sin_theta_over_lambda",
            "Å⁻¹",
        ),
        88..=90 => number_end("data_per_parameter", "1"),
        72 | 83 => number_end("WGHT", "1"),
        94 => number_end("residual_extrema_ratio", "1"),
        160 => number_end("coordinate_su_ratio", "1"),
        167 | 188..=192 | 195 => {
            let u = if matches!(n, 167 | 189 | 191 | 195) {
                "Å"
            } else {
                "Å²"
            };
            exact("restraint_sigma", u, "sigma").or_else(|| number_end("restraint_sigma", u))
        }
        31 => exact("extinction_significance", "s.u.", "display_z").or_else(|| {
            parse(
                re!(r"(?i)([-+]?[0-9]+(?:\.[0-9]+)?)\s*sigma"),
                "extinction_significance",
                "s.u.",
            )
        }),
        51 => exact("attenuation_difference", "%", "relative_difference_percent")
            .or_else(|| percentage("attenuation_difference")),
        213..=216 => number_end("amplitude_ratio", "1"),
        220..=223 => number_end("U_ratio", "1"),
        230..=233 => parse(
            re!(r"(?i)([-+]?\d+(?:\.\d+)?)\s*s\.?u\.?(?:\s|$)"),
            "rigid_bond_z",
            "s.u.",
        ),
        234 => decimal_angstrom("rigid_bond_sqrt_delta"),
        245 => parse(
            re!(r"(?i)by\s+(\d+(?:\.\d+)?)\s*(?:ang|A|Å)"),
            "delta_U",
            "Å²",
        ),
        250 => number_end("mean_U_ratio", "1"),
        260 => exact("mean_Ueq", "Å²", "mean_Ueq_A2").or_else(|| number_end("mean_Ueq", "Å²")),
        300 => number_end("occupancy", "1"),
        301 | 302 => percentage("disorder").or_else(|| number_end("disorder", "%")),
        303 => parse(
            re!(r"(?i)(\d+(?:\.\d+)?)\s+connections"),
            "coordination",
            "1",
        )
        .or_else(|| number_end("coordination", "1")),
        304 => number_end("site_total", "1"),
        314 | 390 | 391 | 395..=398 | 482 | 484 | 779 => parse(
            re!(r"(?i)([-+]?\d+(?:\.\d+)?)\s+deg(?:ree)?s?\b"),
            "angle",
            "°",
        ),
        330 | 331 | 333 | 334 => {
            exact("ring_mean_bond", "Å", "mean_A").or_else(|| decimal_angstrom("ring_mean_bond"))
        }
        332 | 335 => {
            exact("ring_bond_range", "Å", "range_A").or_else(|| decimal_angstrom("ring_bond_range"))
        }
        340..=342 if s.contains("1000") => number_end("mean_bond_su", "Å").map(|mut q| {
            q.value *= 0.001;
            q.half_step *= 0.001;
            q
        }),
        340..=342 => decimal_angstrom("mean_bond_su"),
        410..=417 | 430..=435 | 480 | 481 | 770..=778 => decimal_angstrom("distance"),
        601 | 605 => parse(
            re!(r"(?i)(\d+(?:\.\d+)?)\s*(?:Å³|Ang\*\*3|A\*\*3|A\^3|A\s+3\b)"),
            "void_volume",
            "Å³",
        ),
        701..=708 | 721..=728 | 741..=748 | 751..=758 => {
            let unit = if matches!(n % 10, 2 | 3 | 8) {
                "°"
            } else {
                "Å"
            };
            parse(
                re!(r"(?i)\bcalc(?:ulated)?\.?\s+([-+]?\d+(?:\.\d+)?)"),
                "calculated",
                unit,
            )
        }
        764 => number_end("row_ratio", "1"),
        794 => number_end("BVS", "v.u."),
        906 => exact("K", "1", "K").or_else(|| number_end("K", "1")),
        909 => percentage("observed_outer"),
        910 => {
            if re!(r"(?i)\[\s*deg\s*\]").is_match(s) {
                number_end("theta_min", "°")
            } else {
                count()
            }
        }
        911 | 912 => count().filter(|q| q.value.fract() == 0. && q.value >= 0.),
        915 => percentage("Friedel_coverage"),
        921..=923 | 926..=928 => {
            if let (Some(x), Some(y)) = (
                f.evidence["reported"].as_f64(),
                f.evidence["calculated"].as_f64(),
            ) {
                raw("reported_minus_calculated", "1", x - y)
            } else {
                number_end("reported_minus_calculated", "1")
            }
        }
        930 | 931 => parse(
            re!(r"(?i)\b(?:BASF|beta)\s+([-+]?\d+(?:\.\d+)?)"),
            "twin_fraction",
            "1",
        ),
        941 => number_end("multiplicity", "1"),
        953..=955 => exact("index_difference", "index", "difference")
            .or_else(|| number_end("index_difference", "index")),
        969 => parse(
            re!(r"(?i)\bgap(?: value)?[ .:]+(\d+\.\d+)"),
            "R_factor_gap",
            "1",
        ),
        971..=977 => parse(
            re!(r"(?i)([-+]?\d+(?:\.\d+)?)\s*e(?:/Å³|/A\^3|A-3|A\*\*-3|/A\*\*3)"),
            "density",
            "e Å⁻³",
        ),
        _ => None,
    }
}

fn normalized(labels: &[String], reverse: bool) -> String {
    let mut v = labels
        .iter()
        .map(|v| v.to_ascii_uppercase())
        .collect::<Vec<_>>();
    if reverse && v.iter().rev().cmp(v.iter()).is_lt() {
        v.reverse()
    }
    v.join("+")
}
fn labels(text: &str, count: usize, reverse: bool) -> String {
    let mut sites = Vec::new();
    for m in re!(r"(?i)\b([a-z]{1,2}[0-9][a-z0-9'’]*(?:_[a-z0-9]+)?)").captures_iter(text) {
        let name = m[1].to_ascii_uppercase();
        if matches!(name.as_str(), "XH3" | "XH2") || name == "CH3" && text.contains("XH") {
            continue;
        }
        sites.push(name);
        if sites.len() == count {
            break;
        }
    }
    if sites.len() == count {
        normalized(&sites, reverse)
    } else {
        String::new()
    }
}
fn identity(f: &Finding, n: u32) -> String {
    let s = &f.message;
    let ev = &f.evidence;
    let empty = || String::new();
    let atom = || {
        ev["atom"]
            .as_str()
            .map(str::to_ascii_uppercase)
            .unwrap_or_else(|| labels(s, 1, false))
    };
    let group = || {
        re!(r"(?i)\bres(?:d\.?|idue)\s*#?\s*(\d+)")
            .captures(s)
            .map(|x| format!("residue#{}", &x[1]))
            .unwrap_or_default()
    };
    match n {
        75
        | 76
        | 101..=103
        | 160..=163
        | 201
        | 203
        | 224
        | 211..=216
        | 218
        | 241..=244
        | 260
        | 300
        | 303
        | 305
        | 315
        | 329
        | 390
        | 391
        | 395..=398
        | 791..=793
        | 971..=977 => atom(),
        380 => ev["atom"]
            .as_str()
            .map(str::to_ascii_uppercase)
            .unwrap_or_else(|| {
                // "X(sp2)-Methyl" describes a hybridisation, not site SP2.
                let suffix = re!(r"(?i)\b(?:moiety|methyl orientation at)\b")
                    .split(s)
                    .last()
                    .unwrap_or(s);
                labels(suffix, 1, false)
            }),
        220..=223 => re!(r"(?i)\b([a-z]{1,2})\s+U(?:eq|iso)\(")
            .captures(s)
            .map(|x| x[1].to_ascii_uppercase())
            .unwrap_or_default(),
        306 => {
            if let Some(v) = ev["atoms"].as_array().filter(|v| v.len() == 1) {
                v[0].as_str().unwrap_or_default().to_ascii_uppercase()
            } else {
                let site = labels(s, 1, false);
                if site.is_empty() {
                    f.details
                        .first()
                        .map(|v| labels(v, 1, false))
                        .unwrap_or_default()
                } else {
                    site
                }
            }
        }
        230..=234 | 410..=417 | 430..=435 => {
            if let (Some(a), Some(b)) = (ev["a"]["atom"].as_str(), ev["b"]["atom"].as_str()) {
                normalized(&[a.to_string(), b.to_string()], true)
            } else if let Some(pair) =
                re!(r"(?i)(?:^|\s)([a-z][a-z0-9_'’]*)\s*(?:--|\.\.\.?)\s*([a-z][a-z0-9_'’]*)\b")
                    .captures_iter(s)
                    .last()
                    .filter(|p| {
                        [&p[1], &p[2]].iter().all(|t| {
                            t.bytes().any(|c| c.is_ascii_digit())
                                || crate::lattice::element(t, false).is_some()
                        })
                    })
            {
                normalized(&[pair[1].into(), pair[2].into()], true)
            } else {
                labels(s, 2, true)
            }
        }
        245 | 420 | 480..=484 | 770..=778 => labels(s, 2, false),
        250 | 302 | 304 | 790 => group(),
        314 => {
            if let (Some(a), Some(b)) = (
                ev["oxygen"]["atom"].as_str(),
                ev["hydrogen"]["atom"].as_str(),
            ) {
                normalized(&[a.to_string(), b.to_string()], false)
            } else {
                labels(s.split("Metal").last().unwrap_or(s), 2, false)
            }
        }
        340..=342 => re!(r"(?i)\b([a-z]{1,2})-([a-z]{1,2})\b")
            .captures(s)
            .map(|x| normalized(&[x[1].into(), x[2].into()], true))
            .unwrap_or_default(),
        710 => {
            let v = if let Some(a) = ev["labels"].as_array() {
                normalized(
                    &a.iter()
                        .filter_map(Value::as_str)
                        .map(String::from)
                        .collect::<Vec<_>>(),
                    true,
                )
            } else {
                f.details
                    .first()
                    .map(|s| labels(s, 4, true))
                    .unwrap_or_default()
            };
            if v.is_empty() { f.subject.clone() } else { v }
        }
        701..=708 | 721..=728 | 741..=748 | 751..=758 => {
            let reverse = matches!(n % 10, 1..=4);
            let count = match n % 10 {
                2 | 8 => 3,
                3 => 4,
                _ => 2,
            };
            if let Some(v) = ev["labels"].as_array() {
                let ns = v
                    .iter()
                    .filter_map(Value::as_str)
                    .map(str::to_string)
                    .collect::<Vec<_>>();
                if ns.len() == count {
                    return normalized(&ns, reverse);
                }
            }
            f.details
                .first()
                .map(|t| labels(t, count, reverse))
                .unwrap_or_else(empty)
        }
        794 => ev["atom"]
            .as_str()
            .map(str::to_ascii_uppercase)
            .or_else(|| {
                re!(r"(?i)\bfor\s+([a-z][a-z0-9'’]*)(?:_\w+)?\s*\(")
                    .captures(s)
                    .map(|c| c[1].to_ascii_uppercase())
            })
            .unwrap_or_else(empty),
        _ => f.subject.clone(),
    }
}

pub(crate) fn descriptor(f: &Finding) -> Option<String> {
    if !matches!(f.code.as_str(), "PLAT791" | "PLAT792" | "PLAT793") {
        return None;
    }
    if let Some(v) = f.evidence["descriptor"]
        .as_str()
        .filter(|v| matches!(*v, "R" | "S"))
    {
        return Some(v.into());
    }
    re!(r"(?i)\b([RS])\s*(?:Verify|Check)?\s*[!.]?\s*$")
        .captures(&f.message)
        .map(|m| m[1].to_ascii_uppercase())
}

pub(crate) fn annotate(f: &mut Finding) {
    let Some(n) = f
        .code
        .strip_prefix("PLAT")
        .and_then(|x| x.parse::<u32>().ok())
    else {
        return;
    };
    f.object = identity(f, n);
    f.quantity = measurement(f, n)
}
