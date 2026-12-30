//! Convert the fitted parameter modes into the portable AriadneXL schema and
//! propagate their full marginal covariance into fractional xyz and Cartesian U.
use super::{Fit, Plan, cpu, plan::Site};
use crate::{
    cif::Block,
    covariance::{Dataset, PAIRS},
    files, formats,
    lattice::*,
    model::Model,
    post::Native,
    report::VERSION,
};
use anyhow::{Context, Result, ensure};
use serde::Serialize;
use serde_json::{Value, json};
use std::path::Path;

type Row = Vec<(usize, f64)>;
fn physical(m: &Model, sites: &[Site], fit: &Fit, plan: &Plan) -> Dataset {
    let mut jac = Vec::<Row>::new();
    let mut parameters = Vec::new();
    let mut values = Vec::new();
    let mut unavailable = Vec::new();
    for (site, (a, s)) in m.atoms.iter().zip(sites).enumerate() {
        let sym = plan.projections[site].as_ref();
        let mut add = |axis: &str, value: f64, d: Row| {
            let name = format!("{}.{axis}", a.label);
            if d.iter()
                .any(|&(i, v)| fit.active[i] != 0 && v.abs() > 1e-10)
            {
                unavailable.push(name.clone())
            }
            parameters.push(name);
            values.push(value);
            jac.push(d);
        };
        let d = super::links::Physical::from_site(s, sym, fit.state.tangent.as_ref());
        for (k, row) in d.xyz.into_iter().enumerate() {
            add(["x", "y", "z"][k], s.xyz[k], row)
        }
        add("occupancy", s.occ, d.occupancy);
        let u = s.tensor();
        if s.iso != 0 {
            add("Uiso", u[(0, 0)], d.adp.into_iter().next().unwrap());
        } else {
            for ((ij, name), row) in PAIRS
                .into_iter()
                .zip([
                    "U11_cart", "U22_cart", "U33_cart", "U12_cart", "U13_cart", "U23_cart",
                ])
                .zip(d.adp)
            {
                add(name, u[ij], row)
            }
        }
    }
    let mut lower = Vec::with_capacity(jac.len() * (jac.len() + 1) / 2);
    for (i, row) in jac.iter().enumerate() {
        for other in &jac[..=i] {
            let mut value = 0.;
            for &(k, x) in row {
                for &(j, y) in other {
                    value += x * y * fit.spectrum.pseudo[(k, j)];
                }
            }
            lower.push(value)
        }
    }
    Dataset {
        schema: "ariadne.physical-covariance/1".into(),
        basis: "fractional_xyz_cartesian_U".into(),
        cell: m.c.p,
        elements: m
            .atoms
            .iter()
            .map(|a| (a.label.clone(), a.el.clone()))
            .collect(),
        parameters,
        values,
        lower,
        unavailable,
    }
}

fn structure(b: &Block, m: &Model, sites: &[Site], joint: bool) -> Result<(Block, Value)> {
    let mut out = b.clone();
    out.name = "ariadne_do".into();
    out.set(
        "audit_creation_method",
        format!(
            "Ariadne Do {VERSION} {}",
            if joint { "joint HKLF5" } else { "HKLF4" }
        ),
    );
    let mut atoms = Vec::new();
    let conv = (m.c.a * M::from_diagonal(&m.c.recip))
        .try_inverse()
        .context("invalid cell")?;
    for (i, (a, s)) in m.atoms.iter().zip(sites).enumerate() {
        for key in [
            "atom_site_fract_x",
            "atom_site_fract_y",
            "atom_site_fract_z",
        ]
        .into_iter()
        .zip(s.xyz)
        {
            out.columns
                .get_mut(key.0)
                .context("missing position column")?[i] = key.1.to_string();
        }
        let u = s.tensor();
        let ueq = u.trace() / 3.;
        out.columns
            .get_mut("atom_site_occupancy")
            .context("missing occupancy")?[i] = s.occ.to_string();
        out.columns
            .get_mut("atom_site_u_iso_or_equiv")
            .context("missing Ueq")?[i] = ueq.to_string();
        if s.iso == 0 {
            let j = out
                .col("atom_site_aniso_label")
                .iter()
                .position(|label| a.label.eq_ignore_ascii_case(label))
                .context("missing anisotropic label")?;
            let t = conv * u * conv.transpose();
            for (tag, key) in ["11", "22", "33", "12", "13", "23"].into_iter().zip(PAIRS) {
                out.columns
                    .get_mut(&format!("atom_site_aniso_u_{tag}"))
                    .context("missing tensor column")?[j] = t[key].to_string()
            }
        }
        let xyz = matches!(
            b.row("ariadne_atom_site_refine_xyz", i)
                .to_ascii_lowercase()
                .as_str(),
            "1" | "yes" | "true"
        );
        atoms.push(json!({"label":a.label,"element":a.el,"frac":s.xyz,"occupancy":s.occ,"u_iso":ueq,"u_aniso":(s.iso==0).then(||rows(u)),"f_prime":s.fp*s.order as f64,"f_double_prime":s.fpp*s.order as f64,"refine_xyz":xyz,"refine_u":s.adp>=0,"refine_occupancy":s.occupancy>=0}));
    }
    let [a, b, c, alpha, beta, gamma] = m.c.p;
    let model = json!({"schema_version":1,"cell":{"a":a,"b":b,"c":c,"alpha":alpha,"beta":beta,"gamma":gamma},"atoms":atoms,"spacegroup":out.get("space_group_name_h-m_alt"),"wavelength":out.num("diffrn_radiation_wavelength"),"sym_ops":m.ops.iter().map(Op::xyz).collect::<Vec<_>>()});
    let check = Model::make(&out, &mut Default::default()).context("invalid final model")?;
    ensure!(
        check.atoms.len() == sites.len()
            && check
                .atoms
                .iter()
                .zip(&m.atoms)
                .all(|(a, v)| a.mult == v.mult),
        "site multiplicity changed during refinement"
    );
    Ok((out, model))
}
use crate::gaussian::{Diagnostic, Layout};
#[derive(Serialize)]
struct Full<'a> {
    #[serde(flatten)]
    summary: &'a Value,
    schema_version: &'static str,
    structure: &'a Value,
    parameter_names: &'a [String],
    parameters: &'a [f64],
    active_mask: &'a [i32],
    singular_values: &'a [f64],
    nullspace: &'a [Vec<f64>],
    groups: &'a [Diagnostic],
    domain_fractions_semantics: &'static str,
    uncertainty_conditioning: &'static str,
    component_intensities_were_detwinned: bool,
}
pub(crate) struct Archive {
    joint: bool,
    summary: Value,
    model: Value,
    names: Vec<String>,
    fit: Fit,
    groups: Vec<Diagnostic>,
}
pub(super) fn write(
    dir: &Path,
    b: &Block,
    m: &Model,
    plan: &mut Plan,
    fit: Fit,
    modes: Option<&Layout>,
) -> Result<(Value, Native, Archive)> {
    let mut sites = plan.sites.clone();
    for (&i, &s) in plan.active.iter().zip(&fit.state.sites) {
        sites[i] = s;
    }
    let (mut block, model) = structure(b, m, &sites, plan.joint)?;
    let n = plan.p();
    let f = &fit.state.fractions;
    let mut unc = Vec::new();
    let mut estimates = Vec::new();
    let mut status = Vec::new();
    let identifiable = fit.spectrum.rank == n;
    let cov = if identifiable {
        Some(physical(m, &sites, &fit, plan))
    } else {
        plan.warnings
            .push("Rank deficient joint Jacobian. Ordinary covariance is undefined.".into());
        None
    };
    if fit.active.iter().any(|&v| v != 0) {
        plan.warnings
            .push("Covariance describes the interior curvature at a parameter bound".into())
    }
    for (k, &value) in f.iter().enumerate() {
        let mut d = vec![0.; n];
        if plan.domain_col >= 0 {
            for (l, &v) in f.iter().enumerate().skip(1) {
                d[plan.domain_col as usize + l - 1] = value * (f64::from(k == l) - v);
            }
        }
        let unresolved = fit
            .spectrum
            .nullspace
            .iter()
            .map(|v| super::dot(&d, v).powi(2))
            .sum::<f64>()
            > 1e-16 * super::dot(&d, &d);
        let boundary = d.iter().zip(&fit.active).any(|(&v, &i)| v != 0. && i != 0);
        let condition = if plan.domain_col < 0 {
            "fixed"
        } else if unresolved {
            "unidentifiable"
        } else if boundary {
            "boundary"
        } else {
            "estimable"
        };
        status.push(condition);
        estimates.push((!unresolved).then_some(value));
        let mut var = 0.;
        for (i, &x) in d.iter().enumerate().filter(|(_, v)| **v != 0.) {
            for (j, &y) in d.iter().enumerate() {
                var += x * fit.spectrum.pseudo[(i, j)] * y;
            }
        }
        unc.push((condition == "estimable").then(|| var.max(0.).sqrt()));
    }
    // Independent CPU pass also validates the last GPU objective before publishing.
    let factors = cpu::state_factors(plan, &fit.state);
    let correction = plan.correction;
    let mut multipliers = (correction.mode != 0).then(|| Vec::with_capacity(plan.groups.len()));
    let mut groups = Vec::with_capacity(plan.groups.len());
    let mut calculated = Vec::with_capacity(plan.groups.len());
    let mut components = Vec::with_capacity(plan.components.len());
    let mut chi = 0.;
    let mut raw_chi = 0.;
    let mut scores = json!({});
    let mut role_stats = std::collections::BTreeMap::<&str, [f64; 9]>::new();
    for role in ["work", "audit", "selection", "excluded"] {
        role_stats.insert(role, [0.; 9]);
    }
    for (i, g) in plan.groups.iter().enumerate() {
        let mut values = plan
            .components(g)
            .iter()
            .map(|c| {
                let [a, b] = factors[c.id as usize];
                fit.state.scale * f[c.domain as usize] * (a * a + b * b)
            })
            .collect::<Vec<_>>();
        if let Some(list) = &mut multipliers {
            let raw = values.iter().sum::<f64>() / fit.state.scale;
            let m = correction
                .apply(fit.state.response, g.argument, raw)
                .multiplier;
            for v in &mut values {
                *v *= m
            }
            list.push(m);
        }
        let estimate = values
            .iter()
            .zip(plan.components(g))
            .map(|(v, c)| *v * c.projection)
            .sum::<f64>();
        let weight = fit.weights.as_ref().map_or(g.weight, |w| w.weights[i]);
        raw_chi += ((estimate - g.observed) * g.weight).powi(2);
        let role = plan.roles[i];
        let ss = ((estimate - g.observed) * weight).powi(2);
        chi += ss;
        let inv = plan.inverse_sigmas[i];
        let score = if role == "work" {
            ss
        } else {
            ((estimate - g.observed) * inv).powi(2)
        };
        let fo = g.observed.max(0.).sqrt();
        let delta = (estimate.max(0.).sqrt() - fo).abs();
        let t = role_stats.get_mut(role).unwrap();
        t[0] += 1.;
        t[1] += score;
        t[2] += fo;
        t[3] += delta;
        if g.observed * inv > 2. {
            t[4] += 1.;
            t[5] += fo;
            t[6] += delta
        }
        t[7] += (g.observed * if role == "work" { weight } else { inv }).powi(2);
        t[8] += ((estimate - g.observed) * inv).powi(2);
        calculated.push(estimate);
        components.extend_from_slice(&values);
        if modes.is_none() {
            groups.push(Diagnostic{label:format!("observation-{}",i+1),role,n_components:values.len(),n_modes:1,chi_squared:score,predicted_components:values,prediction_semantics:"structure predictions, not independently measured intensities"});
        }
    }
    ensure!(
        chi.is_finite()
            && (chi + fit.chemical.cost - fit.objective).abs() < 1e-8 * fit.objective.max(1.),
        "final group predictions disagree with solver objective"
    );
    for (role, t) in role_stats {
        let count = t[0] as usize;
        let df = count.saturating_sub(if role == "work" { n } else { 0 });
        scores[role] = json!({"chi_squared":t[1],"chi_squared_sigma":t[8],"compressed_modes":count,"groups":count,"n_gt":t[4] as usize,
            "R1_all":t[3]/t[2],"R1_gt":t[6]/t[5],"wR2":(t[1]/t[7]).sqrt(),
            "GooF":(df>0).then(||(t[1]/df as f64).sqrt()),"degrees_of_freedom":df,
            "weights":if role=="work"&&fit.weights.is_some(){"frozen_weight_IRLS"}else{"sigma"},
            "used_in_fit":role=="work"});
    }
    let mut summary = json!({"success":fit.success,"message":fit.message,"scale":fit.state.scale,"domain_fractions":f,"domain_fraction_estimates":estimates,"domain_fraction_status":status,"domain_fraction_standard_uncertainties":unc,"warnings":plan.warnings,"initial_objective":fit.initial,"objective":fit.objective,"jacobian_rank":fit.spectrum.rank,"diffraction_jacobian_rank":fit.diffraction_rank,"n_parameters":n,"identifiable":identifiable,"evaluation_count":fit.evaluations,"diffraction_evaluations":fit.statistics["total_evaluations"].as_u64().unwrap_or(fit.evaluations as u64)+1,"diffraction_derivative_method":"analytic","scores":scores,"numeric_backend":fit.backend,"numeric_backend_requested":fit.statistics["requested"],"performance":fit.statistics});
    if correction.mode != 0 {
        let mut details = correction.describe();
        let n = correction.mode as usize;
        details["values"] = json!(&fit.state.response[..n]);
        details["standard_uncertainties"] = json!(
            (0..n)
                .map(|i| {
                    if correction.col < 0 || !identifiable {
                        return None;
                    }
                    let k = correction.col as usize + i;
                    (fit.active[k] == 0).then(|| fit.spectrum.pseudo[(k, k)].max(0.).sqrt())
                })
                .collect::<Vec<_>>()
        );
        let factors = multipliers.as_ref().unwrap();
        details["multiplier_range"] = json!([
            factors.iter().copied().fold(1., f64::min),
            factors.iter().copied().fold(0., f64::max)
        ]);
        summary["intensity_correction"] = details;
    }
    if !plan.mask.evidence.is_null() {
        let mut evidence = plan.mask.evidence.clone();
        evidence["scale"] = json!(fit.state.solvent[0]);
        evidence["U_A2"] = json!(fit.state.solvent[1]);
        evidence["standard_uncertainties"] = json!(
            (0..plan.mask.n)
                .map(|i| {
                    let k = plan.mask.col as usize + i;
                    (identifiable && fit.active[k] == 0)
                        .then(|| fit.spectrum.pseudo[(k, k)].max(0.).sqrt())
                })
                .collect::<Vec<_>>()
        );
        summary["solvent_factors"] = evidence;
        block.set("ariadne_abin_scale", fit.state.solvent[0]);
        block.set("ariadne_abin_U", fit.state.solvent[1]);
    }
    if plan.projections.iter().any(Option::is_some) {
        summary["site_symmetry"] = json!(plan.site_symmetry(m))
    }
    let w = &scores["work"];
    summary["metrics"] = json!({"n_work":w["groups"],"n_parameters":n,"r1_all":w["R1_all"],
        "r1_gt":w["R1_gt"],"wr2":w["wR2"],"gof":w["GooF"],"restraint_residual_count":fit.chemical.rows.len()});
    if let Some(map) = &plan.links {
        let mut controls = plan.exact.clone();
        for item in controls
            .as_array_mut()
            .context("expected exact constraints")?
        {
            if item["type"] == "occupancy_variable" {
                let label = item["atoms"][0]
                    .as_str()
                    .context("missing occupancy anchor")?;
                let i = m.atom_id(label)?;
                let coefficient = item["factors"][0]
                    .as_f64()
                    .context("missing occupancy factor")?;
                let fraction = sites[i].occ / coefficient + f64::from(coefficient < 0.);
                item["fraction"] = json!(fraction.clamp(0., 1.));
            }
        }
        summary["constraints"] = controls;
        summary["eliminated_parameters"] = json!(map.inputs.len() - plan.local_cols());
    }
    if !fit.chemical.rows.is_empty() {
        let report = fit.chemical.report(&plan.restraints);
        let dof = (plan.n_work() + fit.chemical.rows.len()).saturating_sub(n);
        summary["restraints"] = json!(
            plan.restraints
                .items
                .iter()
                .map(|v| v.record.clone())
                .collect::<Vec<_>>()
        );
        summary["restraint_statistics"] = report;
        summary["diffraction_chi_squared"] = json!(chi);
        summary["combined_GooF"] = json!((dof > 0).then(|| (fit.objective / dof as f64).sqrt()));
    }
    if let Some(layout) = modes {
        groups = layout.score(dir, &components, &mut summary, chi)?;
        block.set(
            "audit_creation_method",
            format!("Ariadne Do {VERSION} Gaussian joint refinement"),
        );
    }
    if !plan.joint {
        for key in [
            "domain_fractions",
            "domain_fraction_estimates",
            "domain_fraction_status",
            "domain_fraction_standard_uncertainties",
        ] {
            summary.as_object_mut().unwrap().remove(key);
        }
    }
    if let Some(w) = &fit.weights {
        summary["weighting"] = w.archive(dir, plan, chi, raw_chi)?;
    }
    if plan.links.is_some() || !fit.chemical.rows.is_empty() {
        files::save(
            &dir.join("chemical.json"),
            serde_json::to_vec_pretty(&json!({
                "schema":"ariadne.refinement-controls/1","constraints":summary["constraints"],
                "eliminated_parameters":summary["eliminated_parameters"],"parameters":n,"diffraction_rank":fit.diffraction_rank,
                "rank":fit.spectrum.rank,"diffraction_chi_squared":summary.get("diffraction_chi_squared").cloned().unwrap_or(json!(chi)),"restraint_statistics":summary["restraint_statistics"],"total":summary["objective"]
            }))?,
        )?;
    }
    files::save(
        &dir.join("refined.json"),
        serde_json::to_vec_pretty(&model)?,
    )?;

    if correction.mode != 0 {
        let details = &summary["intensity_correction"];
        block.set(
            "ariadne_refinement_response",
            serde_json::to_string_pretty(details)?,
        );
        if correction.mode == 1 {
            block.set(
                "refine_ls_extinction_method",
                "SHELXL empirical intensity correction",
            );
            block.set(
                "refine_ls_extinction_expression",
                "Fc* = k Fc [1 + 0.001 x Fc^2^ lambda^3^/sin(2theta)]^-1/4^",
            );
            block.set(
                "refine_ls_extinction_coef",
                crate::basis::with_uncertainty(
                    fit.state.response[0],
                    details["standard_uncertainties"][0].as_f64().unwrap_or(0.),
                ),
            );
        }
    }
    for k in ["constraints", "restraints"] {
        if let Some(x) = summary.get(k) {
            block.set(
                &format!("ariadne_refinement_{k}"),
                serde_json::to_string_pretty(x)?,
            )
        }
    }
    files::save(&dir.join("refined.cif"), formats::block_text(&block)?)?;
    let output = json!({"engine":"Ariadne Do","version":VERSION,"action":if plan.joint{"joint-refine"}else{"refine"},"model_written":true,"summary":summary});
    Ok((
        output,
        Native {
            covariance: cov,
            calculated,
            components,
            multipliers,
            roles: plan.roles.clone(),
        },
        Archive {
            joint: plan.joint,
            summary,
            model,
            names: std::mem::take(&mut plan.params.names),
            fit,
            groups,
        },
    ))
}
impl Archive {
    pub(crate) fn write(self, dir: &Path) -> Result<()> {
        let Archive {
            joint,
            summary,
            model,
            names,
            fit,
            groups,
        } = self;
        let n = names.len();
        let identifiable = fit.spectrum.rank == n;
        // AriadneXL exposes both fields when full rank. Serialize the shared
        // numbers just once. The normal matrix and its inverse are symmetric.
        let columns = (0..n)
            .map(|j| &fit.spectrum.pseudo.as_slice()[j * n..(j + 1) * n])
            .collect::<Vec<_>>();
        let full = Full {
            summary: &summary,
            schema_version: if joint {
                "ariadne.joint-structure/1"
            } else {
                "ariadne.refinement/1"
            },
            structure: &model,
            parameter_names: &names,
            parameters: &fit.x,
            active_mask: &fit.active,
            singular_values: &fit.spectrum.s,
            nullspace: &fit.spectrum.nullspace,
            groups: &groups,
            domain_fractions_semantics: if joint {
                "Use domain_fraction_estimates and domain_fraction_status for inference"
            } else {
                "Single crystal"
            },
            uncertainty_conditioning: if fit.weights.is_some() {
                "Final frozen empirical weights, input cell and fixed parameters"
            } else {
                "Fixed geometry, profiles, calibration, Gaussian variances and background basis"
            },
            component_intensities_were_detwinned: false,
        };
        write_archive(&dir.join("result.json"), &full, &columns, identifiable)
    }
}

/// Serialize disjoint rows in order, without a second 20+ MB buffer for
/// the two aliases of the same matrix in the AriadneXL interchange format.
fn write_archive(
    path: &Path,
    header: &impl Serialize,
    columns: &[&[f64]],
    full_rank: bool,
) -> Result<()> {
    use std::io::Write;
    let n = columns.len();
    let workers = if n < 256 {
        1
    } else {
        std::thread::available_parallelism()
            .map_or(1, usize::from)
            .min(4)
    };
    let (mut head, pieces) = std::thread::scope(|scope| -> Result<_> {
        let mut tasks = Vec::new();
        let mut blocks = Vec::new();
        if workers > 1 {
            for rows in columns.chunks(n.div_ceil(workers)) {
                tasks.push(scope.spawn(move || serde_json::to_vec(rows)));
            }
        } else if n > 0 {
            blocks.push(serde_json::to_vec(columns)?)
        }
        let head = serde_json::to_vec(header)?;
        for task in tasks {
            blocks.push(
                task.join()
                    .map_err(|_| anyhow::anyhow!("matrix serialization worker panicked"))??,
            );
        }
        Ok((head, blocks))
    })?;
    ensure!(
        head.pop() == Some(b'}') && head.len() > 1 && head[0] == b'{',
        "expected a nonempty archive header"
    );
    files::write_new(path, |file| {
        let mut writer = std::io::BufWriter::new(file);
        writer.write_all(&head)?;
        writer.write_all(br#","covariance":"#)?;
        let matrix = |out: &mut dyn Write| -> Result<()> {
            out.write_all(b"[")?;
            for (i, block) in pieces.iter().enumerate() {
                if i != 0 {
                    out.write_all(b",")?
                }
                // serde_json always encloses a nonempty slice with [ ].
                out.write_all(&block[1..block.len() - 1])?
            }
            out.write_all(b"]")?;
            Ok(())
        };
        if full_rank {
            matrix(&mut writer)?
        } else {
            writer.write_all(b"null")?
        }
        writer.write_all(br#","normal_matrix_pseudoinverse":"#)?;
        matrix(&mut writer)?;
        writer.write_all(b"}")?;
        writer.flush()?;
        Ok(())
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn parallel_export_preserves_zero_singular_and_full_matrices() {
        let temp = tempfile::tempdir().unwrap();
        for (n, identifiable) in [(0, true), (3, false), (257, true), (258, false)] {
            let rows = (0..n)
                .map(|i| {
                    (0..n)
                        .map(|j| ((n * i + j) as f64 + 0.321).sin())
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>();
            let slices = rows.iter().map(Vec::as_slice).collect::<Vec<_>>();
            let path = temp.path().join(format!("record{n}.json"));
            let header = json!({"id":"experiment","groups":[1,2,3]});
            write_archive(&path, &header, &slices, identifiable).unwrap();
            let expected = std::fs::read(&path).unwrap();
            let result: Value = serde_json::from_slice(&expected).unwrap();
            assert_eq!(result["groups"], header["groups"]);
            assert_eq!(result["normal_matrix_pseudoinverse"], json!(rows));
            assert_eq!(
                result["covariance"],
                if identifiable {
                    json!(rows)
                } else {
                    Value::Null
                }
            );
            assert!(write_archive(&path, &header, &[], true).is_err());
            assert_eq!(std::fs::read(path).unwrap(), expected);
        }
    }
}
