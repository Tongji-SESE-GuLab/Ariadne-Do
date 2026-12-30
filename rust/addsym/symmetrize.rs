//! Structural supergroup search, space-group projection and trial-model export.
use crate::{
    basis::Change,
    cif::Block,
    files, formats,
    graph::Bins,
    lattice::*,
    model::Model,
    options::Args,
    reflection::{Data, check_pair, hkl_text},
    report::Report,
};
use anyhow::{Context, Result, bail, ensure};
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, HashSet},
    fmt::Write,
};
mod evidence;
mod origin;
mod projection;
use origin::Operators;
use projection::{Fit, Metric, project};

fn fit_group(
    b: &Block,
    m: &Model,
    g: &'static SpaceGroup,
    ops: &Operators,
    a: &Args,
    manual: bool,
) -> Result<Fit> {
    let metric = Metric::new(&m.c, g, a.lattice_strain)?;
    let bins = Bins::from_points(
        &metric.cell,
        a.tolerance + 1e-8,
        m.images.iter().map(|im| im.p),
    );
    let origins = if let Some(shift) = &a.shift {
        let values = crate::basis::values(shift)?;
        ensure!(
            values.len() == 3,
            "--shift needs three coordinates added after reindexing"
        );
        vec![wrap(V::from_row_slice(&values))]
    } else {
        ops.candidates(m, g, a.tolerance, manual)?
    };
    ensure!(
        !origins.is_empty(),
        "{} has no compatible origin in this setting",
        g.hm
    );
    let mut best: Option<Fit> = None;
    let mut failure = None;
    for s in origins {
        match project(b, m, g, s, a.tolerance, &metric, &bins, false) {
            Ok(fit) => {
                if best.as_ref().is_none_or(|v| v.rms > fit.rms + 1e-10) {
                    best = Some(fit)
                }
                if best.as_ref().is_some_and(|v| v.rms < 1e-10) {
                    break;
                }
            }
            Err(e) => {
                if failure.is_none() {
                    failure = Some(e)
                }
            }
        }
    }
    if let Some(fit) = best {
        Ok(fit)
    } else {
        Err(failure.context("no origin trials")?)
    }
}

fn ranked(b: &Block, m: &Model, r: &Report, a: &Args) -> Result<Vec<Fit>> {
    let ops = Operators::read(m, r, a.tolerance);
    if let Some(s) = a.sg.as_deref().filter(|s| !s.eq_ignore_ascii_case("auto")) {
        let g = find_group(s).with_context(|| format!("unknown space group or setting {s}"))?;
        return Ok(vec![fit_group(b, m, g, &ops, a, true)?]);
    }
    let mut groups = GROUPS
        .iter()
        .filter(|g| g.ops.len() > m.ops.len() && g.ops.len() % m.ops.len() == 0 && ops.possible(g))
        .collect::<Vec<_>>();
    groups.sort_by_key(|g| (std::cmp::Reverse(g.ops.len()), !g.reference, g.n));
    let mut fits: Vec<Fit> = vec![];
    for g in groups {
        if fits.iter().any(|f| same_ops(&f.group.ops, &g.ops)) {
            continue;
        }
        if let Ok(fit) = fit_group(b, m, g, &ops, a, false) {
            fits.push(fit)
        }
        if fits.len() >= 24 {
            break;
        }
    }
    // Equivalent settings differ by floating point noise of order 1e−14.
    // Break such ties by the tabulated conventional setting, consistently
    // across builds. Quantized keys also keep ordering transitive.
    fits.sort_by_key(|fit| {
        (
            std::cmp::Reverse(fit.group.ops.len()),
            (fit.rms * 1e9).round() as u64,
            (fit.strain * 1e10).round() as u64,
            !fit.group.reference,
            fit.group.n,
        )
    });
    Ok(fits)
}

pub(crate) fn list(
    b: &Block,
    m: &Model,
    r: &mut Report,
    a: &Args,
    data: Option<&Data>,
) -> Result<()> {
    let candidates = ranked(b, m, r, a)?;
    let mut group_rows = vec![];
    for mut fit in candidates {
        if let Some(data) = data {
            evidence::annotate(&mut fit, &m.ops, data)
        }
        group_rows.push(fit.summary);
    }
    r.count("complete_symmetry_fits", group_rows.len());
    r.put("supergroups", group_rows);
    Ok(())
}

pub(crate) fn run(source: &Block, original: &Model, a: &Args, r: &mut Report) -> Result<()> {
    let mut measurements = crate::engine::read_data(a, source)?
        .map(|(d, f)| {
            if let Some(f) = f {
                check_pair(&original.c, &f)?
            }
            ensure!(
                d.invalid.is_empty(),
                "inspect invalid observation records before symmetry projection"
            );
            Ok::<_, anyhow::Error>(d)
        })
        .transpose()?;
    let mut input = source.clone();
    if let Some(w) = a.wavelength {
        ensure!(w.is_finite() && w > 0., "expected a positive wavelength");
        input.set("diffrn_radiation_wavelength", w)
    }
    let mut changed = None;
    if a.reindex.is_some() {
        let mut change_args = a.clone();
        change_args.shift = None;
        let change = Change::new(&original.c, &original.ops, &change_args)?;
        change.describe(r);
        if let Some(d) = &mut measurements {
            let n = change.observations(d, &original.ops, false)?;
            ensure!(n == 0, "reindexing removed measurements");
        }
        input = change.model(&input, original)?;
        changed = Some(
            Model::make(&input, &mut Report::default())
                .context("invalid model after reindexing")?,
        );
    }
    let m = changed.as_ref().unwrap_or(original);
    let b = &input;
    let mut search = Report::default();
    if a.shift.is_none()
        || a.sg
            .as_deref()
            .is_none_or(|v| v.eq_ignore_ascii_case("auto"))
    {
        super::search(m, &mut search, a.tolerance, true)
    }
    let fits = ranked(b, m, &search, a)?;
    let Some(chosen) = fits.first() else {
        bail!(
            "no complete supergroup fit at {:.5} Å. Use symmetry to inspect partial matches or specify --sg and --shift",
            a.tolerance
        )
    };
    let shift: V = V::from(serde_json::from_value::<[f64; 3]>(
        chosen.summary["origin_shift_add_to_input"].clone(),
    )?);
    let g = chosen.group;
    let metric = Metric::new(&m.c, g, a.lattice_strain)?;
    let bins = Bins::from_points(
        &metric.cell,
        a.tolerance + 1e-8,
        m.images.iter().map(|im| im.p),
    );
    let mut fit = project(b, m, g, shift, a.tolerance, &metric, &bins, true)?;
    let output = &fit.model;
    let text = formats::block_text(output)?;
    // Verify the serialized model including special multiplicities.
    let parsed = crate::cif::parse(&text)?.remove(0);
    let mut diag = Report::default();
    let model = Model::make(&parsed, &mut diag).context("invalid serialized projection")?;
    ensure!(
        same_ops(&model.ops, &g.ops)
            && model.images.len() == m.images.len()
            && model.counts.len() == m.counts.len()
            && m.counts
                .iter()
                .all(|(k, v)| model.counts.get(k).is_some_and(|q| (*q - v).abs() <= 1e-5))
            && !diag
                .findings
                .iter()
                .any(|f| matches!(f.id.as_str(), "SITE.ORDER" | "SITE.MULT" | "SITE.LABEL")),
        "projection changed orbit multiplicity or chemical content"
    );
    if let Some(d) = &measurements {
        evidence::annotate(&mut fit, &m.ops, d)
    }
    if fit.summary["review_required"] == true {
        r.note("The trial symmetry has contradictory intensities or crosses holdout assignments. Inspect the listed orbits before refinement.");
    }
    r.info("new_space_group", &g.hm);
    r.info("model_status","Trial coordinates and tensors projected by orbit averaging. Re-refine against the original observations.");
    r.count("new_asu_sites", model.atoms.len());
    r.count("new_cell_sites", model.images.len());
    r.metric("rms_site_shift_A", fit.rms);
    r.metric("max_principal_strain", fit.strain);
    r.put("new_cell", model.c.p);
    r.put("new_cell_contents", &model.counts);
    r.put("projection", &fit.summary);
    r.put("site_orbits", &fit.orbits);
    r.put(
        "supergroups",
        fits.into_iter()
            .skip(1)
            .map(|f| f.summary)
            .collect::<Vec<_>>(),
    );
    if let Some(d) = &measurements {
        r.count("measurements", d.nobs());
        r.count("hklf", d.hklf as usize)
    }
    let fmt = a.output_format();
    if matches!(
        fmt.as_str(),
        "ins" | "res" | "pdb" | "xyz" | "spf" | "ariadnexl" | "axl"
    ) {
        let mut settings = a.clone();
        if let Some(d) = &measurements {
            settings.hklf = Some(d.hklf)
        }
        formats::export(&parsed, &model, &settings, r)?;
    } else {
        r.put("content", &text)
    }
    if let Some(folder) = &a.out_dir {
        let temp = files::staging(folder)?;
        let path = temp.path();
        files::save(&path.join("model.cif"), &text)?;
        if parsed.num("diffrn_radiation_wavelength") > 0. {
            let xl = crate::xl::export(&parsed, &model, r)?;
            crate::xl::input("model.json", &xl)?;
            files::save(&path.join("model.json"), xl)?;
        } else {
            r.note("Supply --wavelength to include model.json for AriadneXL")
        }
        if let Some(d) = &measurements {
            let mut csv = String::from("h,k,l,I,sigma,batch,role,group,source_row\n");
            for o in &d.rows {
                let [h, k, l] = o.h;
                writeln!(
                    csv,
                    "{h},{k},{l},{},{},{},{},{},{}",
                    o.i,
                    o.sig,
                    o.batch,
                    o.role(),
                    o.group,
                    o.row
                )?;
            }
            files::save(&path.join("observations.csv"), csv)?;
            if d.hklf != 5
                && let Ok(json) = crate::xl::reflection_text(&d.rows)
            {
                files::save(&path.join("reflections.json"), json)?
            }
            if d.rows.iter().all(|v| v.work()) {
                let (hkl, factor) =
                    hkl_text(&d.rows, d.hklf == 5 || d.rows.iter().any(|v| v.batch != 0))?;
                r.metric("hkl_output_scale", factor);
                files::save(&path.join("data.hkl"), hkl)?;
            } else {
                r.note("Reflections retain their assigned roles in observations.csv. HKL export omitted.")
            }
        }
        let audit = json!({"source":r.file,"input_group":r.info.get("space_group"),"reindex":r.data.get("transformation"),
            "projection":fit.summary,"site_orbits":fit.orbits,"metrics":r.metrics,"notes":r.notes});
        files::save(
            &path.join("projection.json"),
            serde_json::to_vec_pretty(&audit)?,
        )?;
        files::publish(temp, folder)?;
        r.info("output_dir", folder.display())
    }
    Ok(())
}
