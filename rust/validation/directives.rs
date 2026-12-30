//! Numeric parameters of the applied refinement records. Only use explicit
//! fields, before HKLF/END. A suggested WGHT for the next cycle is separate.
use super::*;

pub(super) fn record(
    b: &Block,
    m: &Model,
    r: &mut Report,
    key: &str,
    words: std::str::SplitWhitespace<'_>,
    line: Option<usize>,
) {
    match key {
        "DFIX" | "DANG" => {
            let mut args = words;
            let Some(target) = args.next().map(number).filter(|v| v.is_finite()) else {
                return;
            };
            // The optional second number is the restraint s.u., not a bond
            // length. A negative distance is legal in a DFIX instruction.
            let Some(sigma) = args.next().map(number).filter(|v| v.is_finite() && *v > 0.) else {
                return;
            };
            let (code, usual) = if key == "DFIX" {
                (195, 0.02)
            } else {
                (167, 0.04)
            };
            if (sigma - usual).abs() > 1e-8 {
                r.plat(
                    code,
                    'G',
                    format!("{key} restraint s.u. {sigma:.5} A, usual value {usual} A"),
                );
                r.evidence(json!({"instruction":key,"cif_line":line,"target_parameter":target,"sigma":sigma,"usual":usual,"unit":"A"}));
            }
        }
        "WGHT" => {
            if let Some(c) = words
                .clone()
                .nth(2)
                .map(number)
                .filter(|v| v.is_finite() && v.abs() > 1e-10)
            {
                r.plat(
                    937,
                    grade(c.abs(), [0., 10., 20.]),
                    format!("WGHT includes an exponential coefficient {c}"),
                );
                r.evidence(json!({"instruction":"WGHT","cif_line":line,"parameter":3,"value":c}));
            }
        }
        "HKLF" => {
            let mut args = words.map(number);
            let Some(k) = args.next().filter(|x| x.is_finite()) else {
                r.plat(813, 'A', "HKLF lacks a numeric reflection format");
                r.evidence(json!({"instruction":"HKLF","cif_line":line}));
                return;
            };
            // HKLF n s R11 ... R33 sm m. Multipliers s and sm have distinct roles.
            if let Some(sm) = args
                .nth(10)
                .filter(|v| v.is_finite() && *v != 0. && *v != 1.)
            {
                r.plat(610, 'G', format!("HKLF multiplier for sigma(I) is {sm}"));
                r.evidence(json!({"instruction":"HKLF","cif_line":line,"hklf":k,"sigma_scale":sm}));
            }
        }
        "TWIN" => {
            let values = words.take(10).map(number).collect::<Vec<_>>();
            let law = if values.is_empty() {
                -M::identity()
            } else if values.len() >= 9
                && values.get(9).copied().unwrap_or(2.) == 2.
                && values.iter().all(|v| v.is_finite())
            {
                M::from_row_slice(&values[..9])
            } else {
                return;
            };
            let centro = m.ops.iter().any(|o| o.rot == -IM::identity());
            if (law + M::identity()).amax() < 1e-9 {
                if centro {
                    r.plat(
                        107,
                        'B',
                        "Inversion is already a symmetry. Its twin fraction is unidentifiable",
                    );
                    r.evidence(json!({"instruction":"TWIN","cif_line":line,"law_hkl":rows(law),"centrosymmetric":true}));
                }
            } else if !centro
                && let Some(op) = m
                    .ops
                    .iter()
                    .find(|op| (law + op.rot.transpose().cast::<f64>()).amax() < 1e-9)
            {
                r.plat(
                    109,
                    'G',
                    "TWIN equals inversion composed with a crystal symmetry operation",
                );
                r.evidence(json!({"instruction":"TWIN","cif_line":line,"law_hkl":rows(law),"symmetry_operation":op.xyz(),
                "relation":"T = -R^T","fraction_interpretation":"inversion twin fraction"}));
            }
        }
        "ABIN" if !b.embedded("res").is_empty() => {
            if let Ok((terms, true)) = crate::diffraction::SolventTerms::controls(b) {
                for (code, value, unit, name, unusual) in [
                    (
                        823,
                        terms.scale,
                        "1",
                        "scale",
                        terms.scale != 0. && terms.scale != 1.,
                    ),
                    (
                        824,
                        terms.displacement,
                        "A^2",
                        "U",
                        terms.displacement != 0.,
                    ),
                ] {
                    if unusual {
                        r.plat(
                            code,
                            'G',
                            format!("ABIN {name} = {value} for the partial structure factors"),
                        );
                        r.evidence(json!({"instruction":"ABIN","cif_line":line,"parameter":name,"value":value,"unit":unit}));
                    }
                }
            }
        }
        _ => {}
    }
}
