//! AriadneXL GaussianStructureGroup. R acts on calibrated component intensities.
//! Factor the linear observation map into the sparse gather and its transpose.
//! The model, not an inverse of a possibly singular R, supplies the intensities.
use crate::{
    files,
    lattice::{H, Op, canonical},
    options::Args,
    reflection::Obs,
    report::Report,
};
use anyhow::{Context, Result, ensure};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::{collections::HashMap, path::Path};

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct Input {
    hkl: Vec<[f64; 3]>,
    #[serde(rename = "R")]
    r: Vec<Vec<f64>>,
    z: Vec<f64>,
    #[serde(default)]
    residual_constant: f64,
    coefficients: Option<Vec<f64>>,
    domain_ids: Option<Vec<f64>>,
    #[serde(default)]
    role: Role,
    #[serde(default)]
    label: String,
    valid_pixels: Option<usize>,
    #[serde(default)]
    background_rank: usize,
}
#[derive(Deserialize, Serialize, Default, Copy, Clone, Debug, PartialEq, Eq, Hash)]
#[serde(rename_all = "lowercase")]
enum Role {
    #[default]
    Work,
    Selection,
    Audit,
}
impl Role {
    fn name(self) -> &'static str {
        match self {
            Self::Work => "work",
            Self::Selection => "selection",
            Self::Audit => "audit",
        }
    }
    fn status(self) -> &'static str {
        match self {
            Self::Work => "",
            Self::Selection => "selection",
            Self::Audit => "f",
        }
    }
}
struct Group {
    hkl: Vec<H>,
    domains: Vec<usize>,
    coefficients: Vec<f64>,
    input: Input,
    offset: usize,
}
pub(crate) struct Layout {
    pub projection: Vec<f64>,
    pub totals: bool,
    groups: Vec<Group>,
    pub modes: usize,
    pub components: usize,
}
#[derive(Serialize)]
pub(crate) struct Diagnostic {
    pub label: String,
    pub role: &'static str,
    pub n_components: usize,
    pub n_modes: usize,
    pub chi_squared: f64,
    pub predicted_components: Vec<f64>,
    pub prediction_semantics: &'static str,
}
#[derive(Default)]
struct Score {
    n: usize,
    modes: usize,
    constant: f64,
    chi: f64,
    valid: usize,
    background: usize,
    missing: usize,
}
#[derive(Deserialize)]
struct File {
    groups: Vec<Input>,
}
impl Layout {
    pub fn parse(bytes: &[u8], ops: &[Op]) -> Result<(Self, Vec<Obs>)> {
        let input: Vec<Input> = if bytes.iter().find(|c| !c.is_ascii_whitespace()) == Some(&b'[') {
            serde_json::from_slice(bytes)?
        } else {
            serde_json::from_slice::<File>(bytes)?.groups
        };
        ensure!(
            !input.is_empty() && input.len() <= 500_000,
            "supply 1–500000 Gaussian groups"
        );
        // Totals with a common 1/sigma are interoperable with HKLF5. The
        // full z and R remain on disk, including all labels and fixed roles.
        let totals = input.iter().all(|g| {
            g.r.len() == 1
                && g.r[0]
                    .first()
                    .is_some_and(|&c| c > 0. && g.r[0].iter().all(|&u| u == c))
                && g.coefficients
                    .as_ref()
                    .is_none_or(|v| v.iter().all(|&u| u == 1.))
                && g.residual_constant == 0.
        });
        let mut assigned = HashMap::new();
        let mut groups = Vec::with_capacity(input.len());
        let mut rows = Vec::new();
        let mut projection = Vec::new();
        let (mut modes, mut components, mut work) = (0, 0, 0);
        for (i, g) in input.into_iter().enumerate() {
            let n = g.hkl.len();
            let m = g.z.len();
            let ordinal = i + 1;
            ensure!(
                n > 0 && g.r.len() == m && g.r.iter().all(|r| r.len() == n),
                "group {ordinal}: expected R with {m} rows and {n} columns"
            );
            ensure!(
                g.residual_constant >= 0. && g.residual_constant.is_finite(),
                "group {ordinal}: invalid residual_constant"
            );
            ensure!(
                g.valid_pixels
                    .is_none_or(|v| v >= m && g.background_rank <= v - m),
                "group {ordinal}: modes plus background rank exceed valid pixels"
            );
            ensure!(
                g.domain_ids.as_ref().is_none_or(|d| d.len() == n
                    && d.iter()
                        .all(|&v| v.fract() == 0. && (0.0..256.).contains(&v))),
                "group {ordinal}: expected {n} integer domain IDs in 0..255"
            );
            ensure!(
                g.coefficients
                    .as_ref()
                    .is_none_or(|c| c.len() == n && c.iter().all(|&x| x >= 0. && x.is_finite())),
                "group {ordinal}: expected {n} nonnegative calibration coefficients"
            );
            components += n;
            let offset = rows.len();
            ensure!(
                components <= 1_000_000
                    && modes + m <= 1_000_000
                    && offset + n.saturating_mul(m.max(1)) <= 4_000_000,
                "too many Gaussian modes or projected components"
            );
            let mut hkl = Vec::with_capacity(n);
            for h in &g.hkl {
                ensure!(
                    h.iter().all(|x| x.fract() == 0. && x.abs() <= 100000.) && *h != [0.; 3],
                    "group {ordinal}: invalid Miller index"
                );
                let h = h.map(|v| v as i32);
                // Keep Friedel opposites together for validation, while the
                // scattering model retains their distinct anomalous signal.
                let key = canonical(ops, h, true);
                if let Some((r, other)) = assigned.insert(key, (g.role, ordinal)) {
                    ensure!(
                        r == g.role,
                        "equivalent reflection {h:?} crosses roles at groups {other} and {ordinal}"
                    );
                }
                hkl.push(h);
            }
            let domains = (0..n)
                .map(|j| g.domain_ids.as_ref().map_or(0, |d| d[j] as usize))
                .collect::<Vec<_>>();
            let coefficients = g.coefficients.clone().unwrap_or_else(|| vec![1.; n]);
            if g.role == Role::Work {
                work += m
            }
            // A group with no modes needs its model prediction and constant.
            // A zero-weight gather row lets it share the same cached factors.
            for k in 0..m.max(1) {
                let status = if m == 0 { "x" } else { g.role.status() };
                let sig = if totals { 1. / g.r[0][0] } else { 1. };
                let z = g.z.get(k).copied().unwrap_or_default();
                ensure!(
                    sig > 0. && sig.is_finite() && (sig * z).is_finite(),
                    "group {ordinal}: invalid scale"
                );
                for (j, &h) in hkl.iter().enumerate() {
                    let id = (domains[j] + 1) as i32;
                    let batch = if j + 1 == n { id } else { -id };
                    if !totals {
                        projection.push(if m == 0 {
                            0.
                        } else {
                            coefficients[j] * g.r[k][j]
                        })
                    }
                    rows.push(Obs {
                        original: None,
                        h,
                        i: z * sig,
                        sig,
                        fc2: None,
                        phase: None,
                        batch,
                        group: ordinal,
                        row: j + 1,
                        status: status.into(),
                    })
                }
            }
            modes += m;
            groups.push(Group {
                hkl,
                domains,
                coefficients,
                input: g,
                offset,
            });
        }
        ensure!(work > 0, "at least one work mode is required");
        Ok((
            Self {
                totals,
                groups,
                projection,
                modes,
                components,
            },
            rows,
        ))
    }
    pub fn count(&self) -> usize {
        self.groups.len()
    }
    pub fn describe(&self) -> Value {
        json!({"groups":self.count(),"modes":self.modes,"components":self.components,"hklf5_totals":self.totals,
            "basis":"R diag(coefficients) diag(domain fractions) scale |Fc|^2","domain_index_base":0})
    }
    pub fn score(
        &self,
        dir: &Path,
        components: &[f64],
        summary: &mut Value,
        diffraction: f64,
    ) -> Result<Vec<Diagnostic>> {
        let mut rows = Vec::with_capacity(self.count());
        let mut stats = HashMap::<Role, Score>::new();
        let mut bytes = Vec::new();
        bytes.push(b'[');
        for (i, group) in self.groups.iter().enumerate() {
            let g = &group.input;
            let n = group.hkl.len();
            let values = components
                .get(group.offset..group.offset + n)
                .context("missing component predictions")?
                .iter()
                .zip(&group.coefficients)
                .map(|(x, c)| x * c)
                .collect::<Vec<_>>();
            let prediction =
                g.r.iter()
                    .map(|row| row.iter().zip(&values).map(|(c, p)| c * p).sum::<f64>())
                    .collect::<Vec<_>>();
            let residual = prediction
                .iter()
                .zip(&g.z)
                .map(|(a, b)| a - b)
                .collect::<Vec<_>>();
            let chi = residual.iter().map(|v| v * v).sum::<f64>();
            let chi_squared = chi + g.residual_constant;
            ensure!(
                chi_squared.is_finite() && values.iter().all(|v| v.is_finite()),
                "nonfinite group prediction"
            );
            let s = stats.entry(g.role).or_default();
            s.n += 1;
            s.modes += g.z.len();
            s.chi += chi;
            s.constant += g.residual_constant;
            if let Some(pixels) = g.valid_pixels {
                s.valid = s
                    .valid
                    .checked_add(pixels)
                    .context("pixel count overflow")?;
                s.background += g.background_rank;
            } else {
                s.missing += 1
            }
            if i != 0 {
                bytes.push(b',')
            }
            serde_json::to_writer(
                &mut bytes,
                &json!({
                    "group":i+1,"label":g.label,"role":g.role,"hkl":group.hkl,"domain_ids":group.domains,
                    "coefficients":group.coefficients,"R":g.r,"z":g.z,"predicted_components":values,
                    "predicted_modes":prediction,"predicted_minus_observed":residual,"chi_squared":chi_squared,
                    "residual_constant":g.residual_constant,"valid_pixels":g.valid_pixels,"background_rank":g.background_rank
                }),
            )?;
            rows.push(Diagnostic {
                label: g.label.clone(),
                role: g.role.name(),
                n_components: n,
                n_modes: g.z.len(),
                chi_squared,
                predicted_components: values,
                prediction_semantics: "calibrated structural intensity predictions",
            });
        }
        bytes.push(b']');
        files::save(&dir.join("modes.json"), bytes)?;
        let work = stats.get(&Role::Work).context("missing work scores")?;
        ensure!(
            (work.chi - diffraction).abs() < 1e-8 * diffraction.max(1.),
            "reconstructed mode chi squared disagrees with solver objective"
        );
        summary["gaussian_observations"] = self.describe();
        summary["gaussian_observations"]["work_residual_constant"] = json!(work.constant);
        summary["gaussian_observations"]["objective_convention"] =
            json!("sum squared work mode residuals plus work constants and restraint penalty");
        let rank = summary["diffraction_jacobian_rank"].as_u64().unwrap_or(0) as usize;
        let constant = work.constant;
        for k in ["initial_objective", "objective"] {
            let adjusted = summary[k].as_f64().context("invalid solver cost")? + constant;
            ensure!(adjusted.is_finite(), "nonfinite total objective");
            summary[k] = json!(adjusted)
        }
        if let Some(starts) = summary["performance"]["starts"].as_array_mut() {
            for t in starts {
                for k in ["initial_objective", "objective"] {
                    if let Some(v) = t[k].as_f64() {
                        t[k] = json!(v + constant)
                    }
                }
            }
        }
        if !self.totals {
            summary["scores"] = json!({});
            summary["metrics"] = json!({"n_parameters":summary["n_parameters"],"work_modes":work.modes,
                "restraint_residual_count":summary["metrics"]["restraint_residual_count"]});
            summary["diffraction_chi_squared"] = json!(work.chi + work.constant);
            summary.as_object_mut().unwrap().remove("combined_GooF");
        }
        for role in [Role::Work, Role::Selection, Role::Audit] {
            let s = stats.remove(&role).unwrap_or_default();
            let total = s.constant + s.chi;
            ensure!(total.is_finite(), "nonfinite {} chi squared", role.name());
            let complete = s.missing == 0 && s.n > 0;
            let dof = if complete {
                (s.valid - s.background).checked_sub(if role == Role::Work { rank } else { 0 })
            } else {
                None
            };
            let row = &mut summary["scores"][role.name()];
            row["groups"] = json!(s.n);
            row["compressed_modes"] = json!(s.modes);
            row["used_in_fit"] = json!(role == Role::Work);
            row["mode_chi_squared"] = json!(s.chi);
            row["chi_squared"] = json!(total);
            row["residual_constant"] = json!(s.constant);
            row["valid_pixels"] = json!(complete.then_some(s.valid));
            row["background_rank"] = json!(complete.then_some(s.background));
            row["nominal_pixel_dof"] = json!(dof);
            row["nominal_reduced_chi_squared"] =
                json!(dof.filter(|&x| x > 0).map(|n| total / n as f64));
        }
        Ok(rows)
    }
}
pub fn evidence(raw: &[u8], a: &Args, r: &mut Report) -> Result<()> {
    // Read group slices and retain only requested rows.
    let groups: Vec<&serde_json::value::RawValue> = serde_json::from_slice(raw)?;
    ensure!(
        a.group.is_none_or(|i| i <= groups.len()),
        "group index out of range"
    );
    let key = if let Some(ref h) = a.reflection {
        let v = h
            .split(',')
            .map(|v| v.trim().parse::<i32>())
            .collect::<Result<Vec<_>, _>>()?;
        ensure!(v.len() == 3, "expected h,k,l");
        Some(json!(v))
    } else {
        None
    };
    let mut hits = Vec::new();
    for (i, raw) in groups.into_iter().enumerate() {
        if a.group.is_some_and(|n| i + 1 != n) {
            continue;
        }
        let v: Value = serde_json::from_str(raw.get())?;
        if let Some(ref k) = key
            && v["hkl"].as_array().is_none_or(|rows| !rows.contains(k))
        {
            continue;
        }
        let z = v["predicted_minus_observed"]
            .as_array()
            .context("missing mode residuals")?
            .iter()
            .filter_map(Value::as_f64)
            .map(f64::abs)
            .fold(0., f64::max);
        if z >= a.min_z {
            hits.push((z, i, raw))
        }
    }
    hits.sort_unstable_by(|x, y| y.0.total_cmp(&x.0).then(x.1.cmp(&y.1)));
    r.count("matching_groups", hits.len());
    let rows = hits
        .into_iter()
        .take(a.top)
        .map(|(_, _, v)| serde_json::from_str::<Value>(v.get()))
        .collect::<Result<Vec<_>, _>>()?;
    r.put("modes", rows);
    Ok(())
}
