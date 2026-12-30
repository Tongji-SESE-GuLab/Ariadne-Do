//! Model-independent intensity maps. A Patterson peak is a vector between
//! sites. Screw and glide translations cancel, lattice centring does not.
mod rotation;
use crate::{
    cif::Block,
    diffraction::C,
    fourier::Grid,
    lattice::*,
    model::Model,
    options::Args,
    reflection::Obs,
    report::Report,
    xprep::{self, Experiment},
};
use anyhow::{Result, ensure};
use serde_json::json;
use std::collections::{BTreeMap, HashSet};

pub fn measured(a: &Args, path: &str) -> bool {
    a.measured
        || matches!(
            crate::files::extension(path).as_str(),
            "mtz" | "sca" | "xds" | "hkl" | "fcf" | "csv"
        )
        || a.meta.is_some()
        || a.cell.is_some()
}
fn blank(exp: &Experiment) -> Model {
    Model {
        c: exp.cell.clone(),
        ops: exp.ops.clone(),
        atoms: vec![],
        images: vec![],
        origin: vec![],
        ids: BTreeMap::new(),
        counts: BTreeMap::new(),
        covariance: None,
    }
}

fn transform(exp: &Experiment, work: &[Obs], a: &Args, r: &mut Report) -> Result<(Grid, Vec<f64>)> {
    let c = &exp.cell;
    let ops = &exp.ops;
    let mut hmax = [0; 3];
    for v in work {
        for op in ops {
            let p = op.hkl(v.h);
            for k in 0..3 {
                hmax[k] = hmax[k].max(p[k].abs())
            }
        }
    }
    let g = Grid::new(c, a.grid, hmax)?;
    let mut v = vec![C::default(); g.len];
    for x in work {
        // One coefficient per reciprocal-lattice point, including on axes.
        let f = x.i / c.volume;
        for o in ops {
            let h = o.hkl(x.h);
            v[g.idx(h)].re = f;
            v[g.idx(h.map(|k| -k))].re = f;
        }
    }
    let origin = v.iter().map(|v| v.re).sum::<f64>();
    g.fft(&mut v, false);
    ensure!(
        (v[0].re - origin).abs() <= 1e-7 * origin.abs().max(1.),
        "Patterson origin mismatch"
    );
    let rho = v.into_iter().map(|z| z.re).collect::<Vec<_>>();
    let rms = (rho.iter().map(|v| v * v).sum::<f64>() / g.len as f64).sqrt();
    ensure!(rms.is_finite() && rms > 0., "empty Patterson function");
    r.info("map_type", "patterson");
    r.info("map_units", "I Å⁻³");
    r.info("coefficient_source","Merged measured signed work intensities, no model phases. Missing reflections and the unmeasured origin coefficient are zero.");
    r.put("map_grid", g.n);
    r.metric("map_rms", rms);
    r.metric("map_origin", rho[0]);
    r.metric("map_min", rho.iter().copied().fold(f64::INFINITY, f64::min));
    r.metric(
        "map_max",
        rho.iter().copied().fold(f64::NEG_INFINITY, f64::max),
    );
    if let Some(p) = &a.map {
        g.ccp4(c, &rho, p, "measured Patterson (I/A^3)")?;
        r.info("map_file", p.display())
    }
    Ok((g, rho))
}
fn vector_peaks(exp: &Experiment, g: &Grid, d: &[f64], r: &mut Report) {
    let c = &exp.cell;
    let mut vecs = Vec::new();
    let rms = r.metrics["map_rms"];
    let mut candidates = Vec::new();
    'point: for (i, &value) in d.iter().enumerate() {
        if value < rms {
            continue;
        }
        let p = g.xyz(i);
        for u in -1..=1 {
            for v in -1..=1 {
                for w in -1..=1 {
                    if d[g.idx([p[0] + u, p[1] + v, p[2] + w])] > value {
                        continue 'point;
                    }
                }
            }
        }
        candidates.push(i)
    }
    candidates.sort_by(|&i, &j| d[j].total_cmp(&d[i]));
    let tol = 1.35 * (0..3).map(|i| c.p[i] / g.n[i] as f64).fold(0., f64::max);
    let translations = exp
        .ops
        .iter()
        .filter(|v| v.rot == IM::identity())
        .map(|v| vec(v.t) / 24.)
        .collect::<Vec<_>>();
    let unique = exp.ops.iter().map(|v| v.rot).collect::<HashSet<_>>();
    let mut seen = Vec::<V>::new();
    'next: for &i in candidates.iter().take(2500) {
        let (p, value) = g.stationary(d, i);
        if translations.iter().any(|&t| c.near(p - t, tol)) {
            continue;
        }
        if seen
            .iter()
            .any(|&q| c.near(p - q, tol) || c.near(p + q, tol))
        {
            continue;
        }
        let mut nearest = (f64::INFINITY, p);
        for &t in &translations {
            let (s, _, dist) = c.nearest(p - t);
            if dist < nearest.0 {
                nearest = (dist, p - t + vec(s))
            }
        }
        for &op in &unique {
            for &t in &translations {
                let q = op.cast::<f64>() * p + t;
                if seen.len() > 200000 {
                    break 'next;
                }
                seen.push(q);
            }
        }
        vecs.push(json!({"vector_fractional":nearest.1.as_slice(),"vector_cartesian_A":(c.a*nearest.1).as_slice(),
            "distance_A":nearest.0,"height":value,"height_over_rms":value/rms,"fraction_of_origin":value/d[0]}));
        if vecs.len() == 100 {
            break;
        }
    }
    r.count("patterson_vectors", vecs.len());
    r.put("patterson_peaks", vecs)
}
pub fn run(path: &str, a: &Args) -> Result<Report> {
    ensure!(
        a.map_selection != "validation" || matches!(a.command.as_str(), "draw" | "powder"),
        "measured Patterson uses --map-selection all or observed"
    );
    let mut r = Report::new(path, "", "rust");
    r.info("command", &a.command);
    let mut exp = Experiment::load(path, a)?;
    let overlap_draw = exp.data.hklf == 5
        && a.command == "draw"
        && matches!(a.output_format().as_str(), "html" | "htm" | "scene");
    ensure!(
        exp.data.hklf == 4 || overlap_draw,
        "use independent observations for intensity maps, or draw HKLF5 groups with --format html"
    );
    xprep::scale(&mut exp, a, &mut r)?;
    r.put("cell", exp.cell.p);
    r.info("reflection_source", &exp.data.source);
    if let Some(g) = identify(&exp.ops) {
        r.info("space_group", &g.hm)
    }
    let total = exp.data.rows.len();
    if !overlap_draw {
        exp.data.rows.retain(Obs::work);
    }
    r.count("input_rows", total);
    r.count(
        "work_measurements",
        exp.data
            .rows
            .iter()
            .filter(|o| o.work() && (!overlap_draw || o.batch > 0))
            .count(),
    );
    if a.command == "draw" {
        let svg = crate::draw::measured(&blank(&exp), a, &mut r, &exp.data, path)?;
        r.put("content", svg);
        r.info("drawing", "reciprocal");
        return Ok(r);
    }
    exp.data
        .rows
        .retain(|x| !extinct(&exp.ops, x.h) && !(a.map_selection == "observed" && !x.strong(2.)));
    let work = xprep::merge(&exp.data.rows, &exp.ops, true)?;
    ensure!(!work.is_empty(), "no allowed working intensities");
    r.count("work_families", work.len());
    if a.command == "powder" {
        crate::powder::measured(&exp, &work, path, a, &mut r)?;
        return Ok(r);
    }
    let (grid, density) = transform(&exp, &work, a, &mut r)?;
    if a.command == "rotation" {
        rotation::search(&exp, &grid, &density, a, &mut r)?
    } else {
        vector_peaks(&exp, &grid, &density, &mut r);
        if a.command == "contour"
            || matches!(a.output_format().as_str(), "svg" | "csv") && a.table.is_none()
            || a.plane_hkl.is_some()
            || a.center.is_some()
        {
            ensure!(
                a.atoms.is_none() && a.center.as_ref().is_none_or(|v| v.contains(',')),
                "intensity-only sections use a fractional centre and plane indices"
            );
            crate::contour::run(
                &blank(&exp),
                &Block::default(),
                &grid,
                &density,
                a,
                &mut r,
                "patterson",
            )?;
        }
    }
    Ok(r)
}
