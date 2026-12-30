//! Integration of a supplied calibrated detector region. Pixel i belongs
//! to one joint likelihood, even when several reflections cover that pixel.
mod counts;
mod linear;
use crate::{files, lattice::H, options::Args, report::Report};
use anyhow::{Context, Result, bail, ensure};
use serde::Deserialize;
use serde_json::{Value, json};

#[derive(Deserialize)]
#[serde(untagged)]
enum Field {
    Constant(f64),
    Samples(Vec<Option<f64>>),
}
impl Field {
    fn size(&self, n: usize) -> bool {
        match self {
            Self::Constant(_) => true,
            Self::Samples(v) => v.len() == n,
        }
    }
    fn at(&self, i: usize) -> f64 {
        match self {
            Self::Constant(v) => *v,
            Self::Samples(v) => v[i].unwrap_or(f64::NAN),
        }
    }
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Region {
    data: Vec<Option<f64>>,
    profiles: Vec<Vec<Option<f64>>>,
    variance: Option<Field>,
    background: Option<Vec<Vec<Option<f64>>>>,
    valid: Option<Vec<bool>>,
    noise: Value,
    offset: Option<Field>,
    expected_counts: Option<Vec<f64>>,
    chunk_rows: Option<usize>,
    component_hkl: Option<Vec<H>>,
    coefficients: Option<Vec<f64>>,
    domain_ids: Option<Vec<usize>>,
    role: Option<String>,
    label: Option<String>,
    interval_contrasts: Option<Vec<Vec<f64>>>,
    confidence_level: Option<f64>,
}
struct Geometry {
    rows: Vec<usize>,
    k: usize,
    nb: usize,
    chunk: usize,
    regime: &'static str,
}
impl Region {
    fn offset(&self, i: usize) -> f64 {
        self.offset.as_ref().map_or(0., |v| v.at(i))
    }
    fn variance(&self, i: usize) -> f64 {
        self.variance.as_ref().map_or(1., |v| v.at(i))
    }
    fn signal(&self, i: usize, j: usize) -> f64 {
        self.profiles[i][j].unwrap_or(f64::NAN)
    }
    fn background(&self, i: usize, j: usize) -> f64 {
        self.background.as_ref().unwrap()[i][j].unwrap_or(f64::NAN)
    }
    fn y(&self, i: usize) -> f64 {
        self.data[i].unwrap_or(f64::NAN)
    }
    fn check(&self) -> Result<Geometry> {
        let n = self.data.len();
        let k = self.profiles.first().map_or(0, Vec::len);
        let nb = self
            .background
            .as_ref()
            .and_then(|b| b.first())
            .map_or(0, Vec::len);
        ensure!(
            (1..=1_000_000).contains(&n)
                && (1..=256).contains(&k)
                && nb <= 64
                && n * (k + nb) <= 8_000_000,
            "expected 1–1000000 pixels, 1–256 components, 0–64 background columns and at most 8 million design entries per region"
        );
        ensure!(
            self.profiles.len() == n
                && self.profiles.iter().all(|r| r.len() == k)
                && self
                    .background
                    .as_ref()
                    .is_none_or(|b| b.len() == n && b.iter().all(|r| r.len() == nb)),
            "nonrectangular or inconsistent pixel arrays"
        );
        ensure!(
            self.variance.as_ref().is_none_or(|v| v.size(n))
                && self.offset.as_ref().is_none_or(|v| v.size(n))
                && self.valid.as_ref().is_none_or(|v| v.len() == n),
            "mask, variance and offset must match the pixels"
        );
        ensure!(
            self.noise["source"]
                .as_str()
                .is_some_and(|v| !v.trim().is_empty()),
            "provide the source of the noise calibration"
        );
        let gaussian = match self.noise["kind"].as_str() {
            Some("gaussian") => {
                ensure!(
                    self.noise["variance_fixed"] == true && self.variance.is_some(),
                    "Gaussian noise needs calibrated variance with variance_fixed=true"
                );
                true
            }
            Some("poisson") => {
                ensure!(
                    self.noise["poisson_counts_verified"] == true
                        && self.noise["gain"].as_f64() == Some(1.)
                        && self.noise["readout_variance"].as_f64() == Some(0.),
                    "Poisson requires verified integer photon counts, unit gain and zero readout variance"
                );
                false
            }
            Some("poisson_gaussian") => {
                ensure!(
                    self.noise["gain"].as_f64().is_some_and(|v| v > 0.)
                        && self.noise["readout_variance"]
                            .as_f64()
                            .is_some_and(|v| v > 0.),
                    "the Poisson-Gaussian model needs positive ADU gain and readout variance"
                );
                false
            }
            _ => bail!("specify noise.kind as gaussian, poisson or poisson_gaussian"),
        };
        let mut regime = "unspecified_count_regime";
        if let Some(values) = self.expected_counts.as_ref() {
            ensure!(
                self.noise["expected_counts_source"]
                    .as_str()
                    .is_some_and(|x| !x.trim().is_empty())
                    && values.len() == n
                    && values.iter().all(|&x| x >= 0.),
                "expected_counts need independent provenance and one nonnegative value per pixel"
            );
            let mut x = values.clone();
            x.sort_unstable_by(f64::total_cmp);
            regime = if 0.5 * (x[(n - 1) / 2] + x[n / 2]) < 10. {
                "sparse_counts"
            } else {
                "regular_counts"
            };
        }
        let chunk = self.chunk_rows.unwrap_or(4096);
        ensure!(chunk > 0, "chunk_rows must be positive");
        let rows = (0..n)
            .filter(|&i| self.valid.as_ref().is_none_or(|v| v[i]))
            .collect::<Vec<_>>();
        ensure!(!rows.is_empty(), "at least one valid pixel is required");
        for &i in &rows {
            ensure!(
                self.y(i).is_finite()
                    && self.offset(i).is_finite()
                    && (!gaussian || self.variance(i) > 0.),
                "invalid unmasked pixel, mean offset or variance at row {}",
                i + 1
            );
            ensure!(
                (0..k)
                    .map(|j| self.signal(i, j))
                    .chain((0..nb).map(|j| self.background(i, j)))
                    .all(|v| v.is_finite() && (gaussian || v >= 0.)),
                "invalid profile or background at pixel {}",
                i + 1
            );
            if !gaussian {
                ensure!(
                    self.offset(i) >= 0.,
                    "count-model offsets must be known nonnegative expected counts"
                )
            }
            if self.noise["kind"] == "poisson" {
                ensure!(
                    self.y(i) >= 0. && self.y(i).fract() == 0.,
                    "Poisson pixel {} is not a nonnegative integer",
                    i + 1
                )
            }
        }
        ensure!(
            self.component_hkl.as_ref().is_none_or(|v| v.len() == k
                && v.iter()
                    .all(|h| h != &[0; 3] && h.iter().all(|i| i.unsigned_abs() <= 100_000))),
            "expected one nonzero hkl per component"
        );
        ensure!(
            self.domain_ids
                .as_ref()
                .is_none_or(|v| v.len() == k && v.iter().all(|&i| i < 256))
                && self
                    .coefficients
                    .as_ref()
                    .is_none_or(|v| v.len() == k && v.iter().all(|&x| x >= 0.)),
            "invalid domain ids or calibration coefficients"
        );
        ensure!(
            self.role
                .as_deref()
                .is_none_or(|k| matches!(k, "work" | "selection" | "audit")),
            "invalid region role"
        );
        ensure!(
            self.interval_contrasts
                .as_ref()
                .is_none_or(|v| v.len() <= 16
                    && v.iter().all(|a| a.len() == k
                        && a.iter().all(|x| x.is_finite())
                        && (gaussian || a.iter().all(|&v| v >= 0.) && a.iter().any(|&v| v > 0.)))),
            "expected up to 16 contrasts matching the profile count"
        );
        ensure!(
            self.confidence_level.is_none_or(|v| v > 0. && v < 1.),
            "invalid confidence level"
        );
        Ok(Geometry {
            rows,
            k,
            nb,
            chunk,
            regime,
        })
    }
    fn integrate(&self) -> Result<Value> {
        let g = self.check()?;
        let gauss = self.noise["kind"] == "gaussian";
        let fit = linear::eliminate(self, &g, gauss)?;
        let rank = fit.rank();
        let route = if gauss {
            "gaussian_observable_likelihood"
        } else if self.noise["kind"] == "poisson" {
            "joint_poisson_background"
        } else {
            "calibrated_poisson_gaussian"
        };
        let overlap = if rank < g.k {
            "unresolved_combinations"
        } else if fit.ratios.iter().any(|&v| v < 1e-3) {
            "ill_conditioned_overlap"
        } else {
            "separable_profiles"
        };
        let mass = (0..g.k)
            .map(|j| g.rows.iter().map(|&i| self.signal(i, j)).sum::<f64>())
            .collect::<Vec<_>>();
        let mut result = json!({"status":"completed","label":self.label,"role":self.role.as_deref().unwrap_or("work"),
            "route":{"schema":"ariadne-region-route/1","likelihood_action":route,"overlap_regime":overlap,"count_regime":g.regime,
                "rank_after_background":rank,"components":g.k,"conditional_information_ratio":fit.ratios,"noise_source":self.noise["source"]},
            "valid_profile_sums":mass,"noise":self.noise,"valid_pixels":g.rows.len(),"masked_pixels":self.data.len()-g.rows.len(),
            "known_mean_offset_applied":self.offset.is_some()});
        if gauss {
            result["observation"] = fit.observation;
            result["diagnostic_fit"] = fit.diagnostic;
            if let Some(h) = &self.component_hkl {
                let obs = &result["observation"];
                result["structure_group"] = json!({"hkl":h,"z":obs["z"],"R":obs["R"],"residual_constant":obs["residual_constant"],
                    "coefficients":self.coefficients.clone().unwrap_or_else(||vec![1.;g.k]),
                    "domain_ids":self.domain_ids.clone().unwrap_or_else(||vec![0;g.k]),
                    "role":self.role.as_deref().unwrap_or("work"),"label":self.label.as_deref().unwrap_or(""),
                    "valid_pixels":g.rows.len(),"background_rank":obs["background_rank"]});
            }
        } else {
            let (model, intervals) = counts::fit(self, &g, &fit)?;
            if model["converged"] != true {
                result["status"] = json!("not_converged")
            }
            result["fit"] = model;
            result["intervals"] = intervals;
        }
        Ok(result)
    }
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Batch {
    regions: Vec<Region>,
}
pub fn run(path: &str, a: &Args) -> Result<Report> {
    let raw = files::bytes(path)?;
    let mut r = Report::new(path, "", "rust");
    r.info("command", "integrate");
    let regions = if raw.iter().find(|c| !c.is_ascii_whitespace()) == Some(&b'[') {
        serde_json::from_slice::<Vec<Region>>(&raw)?
    } else {
        let root: std::collections::HashMap<&str, &serde_json::value::RawValue> =
            serde_json::from_slice(&raw)?;
        if root.contains_key("regions") {
            serde_json::from_slice::<Batch>(&raw)?.regions
        } else {
            vec![serde_json::from_slice::<Region>(&raw)?]
        }
    };
    ensure!(
        !regions.is_empty() && regions.len() <= 100_000,
        "supply 1–100000 detector regions"
    );
    let mut results = Vec::new();
    let mut groups = Vec::new();
    let (mut n_unresolved, mut pixels, mut n_failed) = (0, 0, 0);
    for (i, region) in regions.iter().enumerate() {
        let result = region
            .integrate()
            .with_context(|| format!("detector region {}", i + 1))?;
        pixels += result["valid_pixels"].as_u64().unwrap() as usize;
        if result["route"]["overlap_regime"] == "unresolved_combinations" {
            n_unresolved += 1
        }
        if result["status"] != "completed" {
            n_failed += 1
        }
        if let Some(v) = result.get("structure_group") {
            groups.push(v.clone())
        }
        results.push(result);
    }
    let complete = groups.len() == results.len();
    let summary = json!({"regions":regions.len(),"valid_pixels":pixels,"rank_deficient_regions":n_unresolved,
        "structure_groups":groups.len(),"joint_input_ready":complete,"nonconverged_regions":n_failed,
        "conditional_on":"calibration, profiles, masks, pixel geometry and background basis"});
    r.count("regions", regions.len());
    r.count("valid_pixels", pixels);
    r.count("rank_deficient_regions", n_unresolved);
    if n_failed > 0 {
        r.add(
            'B',
            "INTEGRATION.UNRESOLVED",
            format!("{n_failed} count fits require inspection"),
        )
    }
    if n_unresolved > 0 {
        r.note("For dependent profiles, use estimable contrasts or the observation matrix for joint likelihood refinement.")
    }
    if let Some(out) = &a.out_dir {
        let stage = files::staging(out)?;
        let dir = stage.path();
        files::save(
            &dir.join("result.json"),
            if results.len() == 1 {
                serde_json::to_vec_pretty(&results[0])?
            } else {
                serde_json::to_vec(&json!({"summary":summary,"regions":results}))?
            },
        )?;
        if complete {
            files::save(
                &dir.join("structure_groups.json"),
                serde_json::to_vec(&json!({"groups":groups}))?,
            )?;
            r.info("structure_groups", "structure_groups.json");
        }
        let ticket =
            json!({"tool":"ariadne-do","operation":"integrate","source":path,"summary":summary});
        files::save(
            &dir.join("manifest.json"),
            serde_json::to_vec_pretty(&ticket)?,
        )?;
        files::publish(stage, out)?;
        r.info("output_dir", out.display());
    }
    r.put("integration", summary);
    if results.len() == 1 {
        r.put("region", results.pop().unwrap())
    } else {
        r.put("regions", results)
    }
    Ok(r)
}
