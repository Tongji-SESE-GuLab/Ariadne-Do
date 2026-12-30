//! Work-set experimental phasing, using the common measurement pipeline.
//! Preserve individual signed intensities through multi-energy fitting.
mod fit;
mod local;
use crate::{
    amplitudes::{self, Prior},
    files, formats,
    lattice::*,
    mtz,
    options::Args,
    reflection::{Obs, hkl_text},
    report::Report,
    scaling,
    xprep::{self, Experiment},
};
use anyhow::{Context, Result, ensure};
use fit::{Estimate, Row};
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write,
};

struct Pair {
    data: [Option<(f64, f64)>; 2],
    mean: f64,
    adjust: f64,
}
impl Pair {
    fn amp(&self, j: usize, centric: bool) -> Option<(f64, f64)> {
        let (i, s) = self.data[j]?;
        let [f, sd, _, _] = amplitudes::posterior(i, s, self.mean, centric).ok()?;
        Some((f, sd))
    }
    fn average(&self, centric: bool) -> Option<(f64, f64)> {
        let mut sum = 0.;
        let mut den = 0.;
        for (i, s) in self.data.iter().flatten() {
            sum += i / (s * s);
            den += 1. / (s * s)
        }
        if den == 0. {
            return None;
        }
        let [f, sd, _, _] =
            amplitudes::posterior(sum / den, den.sqrt().recip(), self.mean, centric).ok()?;
        Some((f, sd))
    }
    fn raw_difference(&self) -> Option<f64> {
        let [Some((x, _)), Some((y, _))] = self.data else {
            return None;
        };
        Some(x - y)
    }
}

fn pair_data(
    exp: &Experiment,
    merged: &[Obs],
    g: &SpaceGroup,
    need_prior: bool,
    a: &Args,
) -> Result<BTreeMap<H, Pair>> {
    let prior = need_prior
        .then(|| Prior::fit(merged, &exp.ops, &exp.cell, a.shells, None))
        .transpose()?;
    let mut table = BTreeMap::new();
    for (key, obs) in mtz::paired(g, merged, false)? {
        let mean = prior.as_ref().map_or(0., |p| p.mean(exp, key));
        table.insert(
            key,
            Pair {
                data: obs.map(|x| x.map(|o| (o.i, o.sig))),
                mean,
                adjust: 1.,
            },
        );
    }
    Ok(table)
}
fn associations(v: &[BTreeMap<H, Pair>], r: &mut Report) {
    let mut table = Vec::new();
    for i in 0..v.len() {
        for j in i + 1..v.len() {
            let mut data = Vec::new();
            let mut diff = Vec::new();
            for (h, p) in &v[i] {
                let Some(q) = v[j].get(h) else { continue };
                for (x, y) in p.data.iter().zip(q.data.iter()) {
                    if let (Some((u, _)), Some((w, _))) = (x, y) {
                        data.push((*u, *w))
                    }
                }
                if let Some(pair) = p.raw_difference().zip(q.raw_difference()) {
                    diff.push(pair)
                }
            }
            let d = data.iter().map(|v| v.0.abs() + v.1.abs()).sum::<f64>();
            table.push(
                json!({"left":i,"right":j,"common":data.len(),"CC_I":xprep::correlation(&data),
            "R_iso":2.*data.iter().map(|v|(v.0-v.1).abs()).sum::<f64>()/d,
            "pairs":diff.len(),"CC_delta_I":xprep::correlation(&diff)}),
            )
        }
    }
    if !table.is_empty() {
        r.put("dataset_correlations", table)
    }
}
fn datasets(
    path: &str,
    a: &Args,
    r: &mut Report,
) -> Result<(Experiment, Vec<Vec<Obs>>, Vec<Option<f64>>)> {
    let mut exp = Experiment::load(path, a)?;
    let mut energies = vec![exp.meta.wl];
    ensure!(
        exp.data.hklf == 4,
        "provide independently measured intensities for each dataset"
    );
    let mut labels = vec![0; exp.data.rows.len()];
    for (i, p) in a.combine.iter().enumerate() {
        let mut b = a.clone();
        b.hkl = None;
        b.fcf = None;
        b.combine.clear();
        b.block = None;
        // Treat experiment-level geometry as fallback only. In particular an
        // explicit --sg for raw data must never hide a second MTZ setting.
        b.cell = None;
        b.sg = None;
        b.meta = None;
        let other = Experiment::with_reference(p, &b, Some(&exp))?;
        ensure!(
            other.data.hklf == 4 && same_ops(&other.ops, &exp.ops),
            "dataset {} incompatible with this space group or measurement type",
            i + 1
        );
        let n = other.data.rows.len();
        labels.resize(labels.len() + n, (i + 1) as i32);
        exp.data.rows.extend(other.data.rows);
        energies.push(other.meta.wl);
    }
    crate::partition::import(&mut exp, a, r)?;
    crate::partition::apply(
        &mut exp.data.rows,
        &exp.ops,
        false,
        a.holdout,
        a.selection,
        a.seed,
        r,
    )?;
    if !a.common_scale && !a.combine.is_empty() {
        let log = scaling::adjust(
            &mut exp.data.rows,
            &labels,
            &exp.ops,
            &exp.cell,
            true,
            &a.scale_model,
            Some(0),
        )?;
        r.put("scales", log);
    }
    let mut separate = vec![vec![]; energies.len()];
    for (o, id) in std::mem::take(&mut exp.data.rows).into_iter().zip(labels) {
        if o.work() && !extinct(&exp.ops, o.h) {
            separate[id as usize].push(o)
        }
    }
    let mut merged = Vec::new();
    for (i, rows) in separate.iter().enumerate() {
        ensure!(
            !rows.is_empty(),
            "dataset {i} has no allowed work observations"
        );
        merged.push(xprep::merge(rows, &exp.ops, false)?);
    }
    exp.data.rows = separate.remove(0);
    Ok((exp, merged, energies))
}
fn dispersion(a: &Args, waves: &[Option<f64>], el: &str) -> Result<Vec<(f64, f64)>> {
    if !matches!(a.method.as_str(), "mad" | "siras" | "ripas") {
        return Ok(vec![]);
    }
    let begin = usize::from(a.method != "mad");
    let mut items = Vec::new();
    if begin == 1 {
        items.push((0., 0.))
    }
    if let Some(arg) = &a.dispersion {
        for v in arg.split(';') {
            let parts = crate::basis::values(v)?;
            ensure!(
                parts.len() == 2 && parts[1] >= 0.,
                "provide f-prime,f-double-prime in electrons for each energy"
            );
            items.push((parts[0], parts[1]))
        }
    } else {
        for (i, w) in waves.iter().enumerate().skip(begin) {
            let d = ELEMENTS[el]
                .disp
                .iter()
                .find(|v| w.is_some_and(|x| (v[0] - x).abs() < 0.0002))
                .with_context(|| format!("supply --dispersion for marker {el} and dataset {i}"))?;
            items.push((d[1], d[2]))
        }
    }
    ensure!(
        items.len() == waves.len(),
        "supply f',f'' for {} derivative energies in input order",
        waves.len() - begin
    );
    ensure!(
        items.iter().any(|v| v.1 > 0.),
        "a nonzero imaginary scattering term is required"
    );
    Ok(items)
}
fn physical(
    h: H,
    d: &[(f64, f64)],
    sets: &[BTreeMap<H, Pair>],
    f0: f64,
    mad: bool,
) -> Option<Estimate> {
    let mut rows = Vec::new();
    for (i, set) in sets.iter().enumerate() {
        let Some(p) = set.get(&h) else { continue };
        let (real, imag) = if !mad && i == 0 {
            (0., 0.)
        } else {
            (d[i].0 / f0 + if mad { 0. } else { 1. }, d[i].1 / f0)
        };
        for (j, obs) in p.data.iter().enumerate() {
            if let Some(&(y, sigma)) = obs.as_ref() {
                rows.push(Row {
                    y,
                    sigma,
                    real,
                    imag: if j == 0 { imag } else { -imag },
                })
            }
        }
    }
    fit::estimate(&rows)
}
fn estimate(
    a: &Args,
    h: H,
    sets: &[BTreeMap<H, Pair>],
    centric: bool,
    d: &[(f64, f64)],
    f0: f64,
) -> Option<Estimate> {
    match a.method.as_str() {
        "sad" if !centric => {
            let p = sets[0].get(&h)?;
            let (x, s) = p.amp(0, false)?;
            let (y, t) = p.amp(1, false)?;
            Some(fit::proxy(x - y, s.hypot(t), 90.))
        }
        "sir" | "rip" => {
            let (x, s) = sets[0].get(&h)?.average(centric)?;
            let (y, t) = sets[1].get(&h)?.average(centric)?;
            Some(fit::proxy(y - x, s.hypot(t), 0.))
        }
        "mad" | "siras" | "ripas" if !centric => physical(h, d, sets, f0, a.method == "mad"),
        _ => None,
    }
}

fn write_shelx(
    dir: &std::path::Path,
    exp: &Experiment,
    el: &str,
    n: usize,
    cut: f64,
    fa: &[(H, f64, f64, f64)],
) -> Result<f64> {
    let wl = exp
        .meta
        .wl
        .context("give a measured wavelength for SHELX input")?;
    let cell = exp.cell.p.map(|x| format!("{x:.6}")).join(" ");
    let ins = format!(
        "TITL Ariadne Do marker search\nCELL {wl:.7} {cell}\n{}SFAC {el}\nUNIT {}\nSHEL 999 {cut:.5}\nFIND {n}\nNTRY 100\nHKLF 3\nEND\n",
        formats::shelx_symmetry(&exp.ops)?,
        n * exp.ops.len()
    );
    files::save(&dir.join("marker_fa.ins"), ins)?;
    let mx = fa.iter().map(|x| x.1.max(x.2)).fold(0., f64::max);
    let scale = 10_f64.powf((99999. / mx).log10().floor());
    let mut text = String::new();
    for &([h, k, l], amp, sd, alpha) in fa {
        let line = format!(
            "{h:4}{k:4}{l:4}{:8.2}{:8.2}{:4}",
            amp * scale,
            sd * scale,
            alpha.round() as i32 % 360
        );
        ensure!(
            line.len() == 32 && sd * scale >= 0.005,
            "HKLF3 precision insufficient, export to AriadneXL instead"
        );
        writeln!(text, "{line}")?
    }
    writeln!(text, "   0   0   0    0.00    0.00   0")?;
    files::save(&dir.join("marker_fa.hkl"), text)?;
    Ok(scale)
}
fn shell_report(r: &mut Report, values: &[(f64, f64)], n: usize) {
    if values.is_empty() {
        return;
    }
    let mut bins = vec![vec![]; n];
    let hi = values.iter().map(|x| x.0).fold(0., f64::max);
    for &(q, z) in values {
        bins[((q / hi * n as f64) as usize).min(n - 1)].push(z)
    }
    let stats=bins.iter().enumerate().map(|(i,v)|{
        json!({"shell":i+1,"d_high_A":(hi*(i+1)as f64/n as f64).powf(-1./3.),"n":v.len(),
            "mean_FA_over_sigma":v.iter().sum::<f64>()/v.len()as f64,"gt3sigma":v.iter().filter(|&&x|x>3.).count()})
    }).collect::<Vec<_>>();
    r.put("signal_shells", stats)
}

pub fn run(path: &str, a: &Args) -> Result<Report> {
    let mut r = Report::new(path, "", "rust");
    r.info("command", "substructure");
    r.info("method", a.method.to_ascii_uppercase());
    let el = a
        .marker
        .as_deref()
        .map(|s| element(s, false).context("unknown marker element"))
        .transpose()?;
    let exact = matches!(a.method.as_str(), "mad" | "siras" | "ripas");
    let (exp, merged, waves) = datasets(path, a, &mut r)?;
    let g =
        identify(&exp.ops).context("use a recognized setting for signed Bijvoet coordinates")?;
    r.info("space_group", &g.hm);
    r.put("cell", exp.cell.p);
    r.put("wavelengths_A", &waves);
    let d = dispersion(a, &waves, el.as_deref().unwrap_or(""))?;
    if exact {
        r.put("dispersion_e", &d)
    }
    let coeff = el.as_ref().and_then(|e| ELEMENTS[e].it);
    ensure!(
        !exact || coeff.is_some(),
        "a marker with tabulated IT92 f0 is required"
    );
    let mut sets = merged
        .iter()
        .map(|m| pair_data(&exp, m, g, !exact, a))
        .collect::<Result<Vec<_>>>()?;
    if let Some(n) = a.local_scale {
        r.put("local_scaling", local::balance(&exp.cell, &mut sets[0], n))
    }
    associations(&sets, &mut r);
    let keys = sets
        .iter()
        .flat_map(|set| set.keys().copied())
        .collect::<BTreeSet<_>>();
    let mut observations = Vec::new();
    let mut fa = Vec::new();
    let mut table = Vec::<Value>::new();
    let mut values = Vec::new();
    let mut skipped = 0;
    let mut multiple = 0;
    let mut centric = 0;
    let mut csv = String::from("h,k,l,FA,sigma_FA,alpha_deg,d_A,scale\n");
    for key in keys {
        let cen = amplitudes::centric(&exp.ops, key);
        let q = exp.cell.q(key).norm();
        let s2 = 0.25 * q * q;
        let f0 = coeff.map_or(1., |c| {
            c[8] + (0..4).map(|j| c[j] * (-c[j + 4] * s2).exp()).sum::<f64>()
        });
        if cen {
            centric += 1
        }
        let Some(est) = estimate(a, key, &sets, cen, &d, f0) else {
            skipped += 1;
            continue;
        };
        let k = (a.effective_b * s2).exp();
        let f = k * est.fa;
        let sigma = k * est.su;
        ensure!(
            sigma.is_finite() && sigma > 0. && f.is_finite() && f < 1e50 && sigma < 1e50,
            "unstable B normalization"
        );
        let idx = observations.len() + 1;
        // Variance of a squared normal variate includes the 2 sigma^4 term.
        // Retain the signed noise-corrected squared-amplitude estimate.
        let measured = f * f - sigma * sigma;
        let sigma_i = (2. * f * sigma).hypot(2_f64.sqrt() * sigma * sigma);
        observations.push(Obs {
            h: key,
            i: measured,
            sig: sigma_i,
            original: None,
            fc2: None,
            phase: None,
            batch: 0,
            group: idx,
            row: idx,
            status: String::new(),
        });
        fa.push((key, f, sigma, est.alpha));
        values.push((q.powi(3), f / sigma));
        let [h1, h2, h3] = key;
        writeln!(
            csv,
            "{h1},{h2},{h3},{f},{sigma},{},{},{k}",
            est.alpha,
            1. / q
        )?;
        if !est.alternatives.is_empty() {
            multiple += 1
        }
        table.push(json!({"hkl":key,"FA":f,"sigma_FA":sigma,"alpha_deg":est.alpha,"sigma_alpha_deg":est.alpha_su,
            "FT":est.ft,"d_A":1./q,"B_scale":k,"FA_unscaled":est.fa,"chi_squared":est.chi,
            "alternative_unscaled":est.alternatives,"local_ratio_sqrt":sets[0].get(&key).map(|v|v.adjust),
            "I_marker":measured,"sigma_I_marker":sigma_i}));
    }
    ensure!(
        !fa.is_empty(),
        "no estimable work contrasts. Verify symmetry, Friedel coverage, scales and dispersion"
    );
    r.info("marker_estimator",match a.method.as_str(){
        "sad"=>"Absolute difference of posterior Bijvoet amplitudes with 90 or 270 degree phase shift",
        "sir"|"rip"=>"Absolute isomorphous difference of posterior amplitudes with 0 or 180 degree phase shift",
        _=>"Weighted signed-intensity fit for T, FA cos(alpha), FA sin(alpha), one marker species. Smallest marker for tied branches. Local covariance uses measured sigmas."
    });
    if matches!(a.method.as_str(), "rip" | "ripas") {
        r.info(
            "dataset_order",
            "After damage as reference, before damage as derivative",
        )
    }
    r.info(
        "signed_index_basis",
        "CCP4 reciprocal ASU, alpha = phi_T - phi_A",
    );
    r.info(
        "marker_intensities",
        "I_marker = FA^2 - sigma_FA^2, propagated normal uncertainty including 2 sigma_FA^4",
    );
    r.count("estimated_families", fa.len());
    r.count("unestimated_families", skipped);
    r.count("centric_families", centric);
    r.count("multiple_solutions", multiple);
    r.metric("effective_B_A2", a.effective_b);
    if let Some(el) = &el {
        r.info("marker", el)
    }
    shell_report(&mut r, &values, a.shells);
    r.put("marker_factors", table);
    if let Some(out) = &a.out_dir {
        let temp = files::staging(out)?;
        let dir = temp.path();
        let native = xprep::merge(&exp.data.rows, &exp.ops, true)?;
        let (native_hkl, scale) = hkl_text(&native, false)?;
        r.metric("reference_hkl_scale", scale);
        files::save(&dir.join("reference.hkl"), &native_hkl)?;
        files::save(
            &dir.join("reference.json"),
            crate::xl::reflection_text(&native)?,
        )?;
        files::save(
            &dir.join("reflections.json"),
            crate::xl::reflection_text(&observations)?,
        )?;
        files::save(&dir.join("marker.csv"), csv)?;
        let mut meta = exp.meta.clone();
        meta.sum = el.as_ref().zip(a.sites).map(|(el, n)| format!("{el}{n}"));
        meta.z = meta.sum.as_ref().map(|_| exp.ops.len() as f64);
        files::save(
            &dir.join("experiment.json"),
            serde_json::to_vec_pretty(&meta.json())?,
        )?;
        if a.target == "shelx" {
            let cut = a
                .d_min
                .unwrap_or_else(|| values.iter().map(|x| x.0).fold(0., f64::max).powf(-1. / 3.));
            let fa_scale =
                write_shelx(dir, &exp, el.as_ref().unwrap(), a.sites.unwrap(), cut, &fa)?;
            r.metric("marker_hkl_scale", fa_scale);
            files::save(&dir.join("marker.hkl"), native_hkl)?;
        }
        files::save(&dir.join("statistics.json"), serde_json::to_vec_pretty(&r)?)?;
        files::publish(temp, out)?;
        r.info("output_dir", out.display())
    }
    Ok(r)
}
