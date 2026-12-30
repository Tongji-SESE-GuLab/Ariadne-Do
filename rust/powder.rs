//! Bragg-Brentano powder pattern, IT92 independent atoms, unpolarized
//! radiation and unit-area pseudo-Voigt profiles on a 2-theta grid.
use crate::{
    cif::Block,
    diffraction::{Scatter, enumerate_subgrid},
    lattice::*,
    model::Model,
    options::Args,
    report::Report,
};
use anyhow::{Result, ensure};
use serde_json::json;
use std::{
    collections::BTreeSet,
    f64::consts::{LN_2, PI},
    fmt::Write,
};

struct Peak {
    tt: f64,
    d: f64,
    area: f64,
    mult: usize,
    hkls: Vec<H>,
}
fn peaks(m: &Model, scatter: &Scatter, a: &Args, lambda: f64) -> Result<Vec<Peak>> {
    let lo = a.start;
    let hi = a.two_theta;
    let d_min = lambda / (2. * (hi * 0.5).to_radians().sin());
    let mut indices = enumerate_subgrid(&m.c, &m.ops, d_min, false, scatter.motif.periods)?;
    indices.retain(|&h| 2. * (lambda / (2. * m.c.d(h))).clamp(0., 1.).asin().to_degrees() >= lo);
    ensure!(
        indices.len().saturating_mul(scatter.motif.sites.len()) < 500_000_000,
        "powder calculation too large, reduce --two-theta"
    );
    let mut sticks = Vec::new();
    let values = scatter.batch(&indices);
    for (h, (f, disp)) in indices.into_iter().zip(values) {
        let d = m.c.d(h);
        let theta = (lambda / (2. * d)).clamp(0., 1.).asin();
        let tt = theta.to_degrees() * 2.;
        if tt < lo || tt > hi || theta <= 0. {
            continue;
        }
        let f2 = (f + disp).norm_sqr();
        let lp = (1. + (2. * theta).cos().powi(2)) / (theta.sin().powi(2) * theta.cos());
        let mult = m
            .ops
            .iter()
            .map(|op| op.hkl(h))
            .collect::<BTreeSet<_>>()
            .len();
        let area = f2 * lp * mult as f64;
        if area <= 1e-14 {
            continue;
        }
        let mut hkl = h;
        if hkl < [0; 3] {
            hkl = hkl.map(|x| -x)
        }
        sticks.push(Peak {
            tt,
            d,
            area,
            mult,
            hkls: vec![hkl],
        });
    }
    merge(sticks)
}
fn merge(mut sticks: Vec<Peak>) -> Result<Vec<Peak>> {
    sticks.sort_by(|p, q| p.tt.total_cmp(&q.tt));
    let mut merged: Vec<Peak> = Vec::new();
    for p in sticks {
        if let Some(last) = merged.last_mut()
            && (last.tt - p.tt).abs() < 1e-6
        {
            last.mult += p.mult;
            last.area += p.area;
            for h in p.hkls {
                if !last.hkls.contains(&h) {
                    last.hkls.push(h)
                }
            }
        } else {
            merged.push(p)
        }
    }
    ensure!(
        !merged.is_empty(),
        "no allowed reflections within this angular range"
    );
    Ok(merged)
}
fn chart(block: &str, p: &[Peak], max: f64, y: &[f64], a: &Args, lambda: f64) -> Result<String> {
    let mut svg = String::from(
        r##"<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1200 700" width="1200" height="700" font-family="Helvetica,Arial,sans-serif" fill="#162e3e"><rect width="1200" height="700" fill="white"/>"##,
    );
    write!(
        svg,
        r##"<text x="92" y="52" font-size="27" font-weight="bold">{}</text><text x="1150" y="50" text-anchor="end" font-size="17">λ {lambda:.5} Å  ·  FWHM {:.3}°  ·  η {:.2}</text>"##,
        html_escape::encode_text(block),
        a.fwhm,
        a.eta
    )?;
    let x = |tt: f64| 92. + 1055. * (tt - a.start) / (a.two_theta - a.start);
    for i in 0..=5 {
        let v = 20 * i;
        let y = 555. - v as f64 * 4.35;
        write!(
            svg,
            r##"<path stroke="#e3e6f4" d="M92 {y}h1055"/><text x="79" y="{}" font-size="16" text-anchor="end">{v}</text>"##,
            y + 5.
        )?
    }
    let inc = [0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1., 2., 5., 10., 20.]
        .into_iter()
        .find(|v| (a.two_theta - a.start) / v <= 14.)
        .unwrap_or(20.);
    for i in ((a.start / inc).ceil() as i32)..=((a.two_theta / inc).floor() as i32) {
        let val = i as f64 * inc;
        let px = x(val);
        write!(
            svg,
            r##"<path stroke="#26304e" d="M{px:.2} 600v8"/><text x="{px:.2}" y="633" text-anchor="middle" font-size="17">{}</text>"##,
            crate::output::num(val)
        )?
    }
    svg.push_str(r##"<path d="M92 85V600H1147" stroke="#26304e" stroke-width="1.7" fill="none"/><text x="620" y="676" text-anchor="middle" font-size="22">2θ (°)</text><text transform="translate(32,335) rotate(-90)" text-anchor="middle" font-size="20">Relative intensity (%)</text><polyline stroke="#4a51ac" stroke-linecap="round" stroke-linejoin="round" stroke-width="2.2" fill="none" points=""##);
    for (i, &v) in y.iter().enumerate() {
        write!(
            svg,
            "{:.2},{:.2} ",
            x(a.start + a.step * i as f64),
            555. - v * 4.35
        )?
    }
    svg.push_str("\"/>");
    let mut occupied = Vec::new();
    let mut order: Vec<_> = p.iter().collect();
    order.sort_by(|a, b| b.area.total_cmp(&a.area));
    for peak in order {
        let xx = x(peak.tt);
        let weight = peak.area / max;
        let [h, k, l] = peak.hkls[0];
        write!(
            svg,
            r##"<path d="M{xx:.2} 595v-{:.2}" stroke="#cb6a3a" stroke-width="1.4"><title>({h} {k} {l}) · 2θ {:.4}° · d {:.5} Å</title></path>"##,
            weight.sqrt() * 26. + 2.,
            peak.tt,
            peak.d
        )?;
        if occupied.len() >= 9
            || weight < 0.05
            || occupied.iter().any(|&px: &f64| (px - xx).abs() < 90.)
            || xx < 125.
            || xx > 1110.
        {
            continue;
        }
        let i = ((peak.tt - a.start) / a.step).round() as usize;
        let yy = 535. - 4.35 * y[i.min(y.len() - 1)];
        occupied.push(xx);
        write!(
            svg,
            r##"<text x="{xx:.2}" y="{yy:.2}" text-anchor="middle" font-size="16">({h} {k} {l})</text>"##
        )?
    }
    svg.push_str("</svg>\n");
    Ok(svg)
}
fn validate(a: &Args) -> Result<()> {
    ensure!(
        (0.0..179.99).contains(&a.start)
            && a.two_theta > a.start
            && a.two_theta < 180.
            && a.step > 0.
            && (a.two_theta - a.start) / a.step <= 500_000.,
        "invalid powder range or more than 500000 samples"
    );
    ensure!(
        (0.001..=10.).contains(&a.fwhm) && (0.0..=1.).contains(&a.eta) && a.step <= a.fwhm,
        "require 0 < step <= FWHM and 0 <= eta <= 1"
    );
    Ok(())
}
pub fn measured(
    exp: &crate::xprep::Experiment,
    rows: &[crate::reflection::Obs],
    name: &str,
    a: &Args,
    r: &mut Report,
) -> Result<()> {
    validate(a)?;
    let lambda = a.wavelength.or(exp.meta.wl).unwrap_or(1.54056);
    let mut sticks = Vec::new();
    let mut nonpositive = 0;
    for o in rows {
        let d = exp.cell.d(o.h);
        let s = lambda / (2. * d);
        if !(0.0..1.).contains(&s) {
            continue;
        }
        let theta = s.asin();
        let tt = theta.to_degrees() * 2.;
        if tt < a.start || tt > a.two_theta {
            continue;
        }
        let lp = (1. + (2. * theta).cos().powi(2)) / (s * s * theta.cos());
        let mult = exp
            .ops
            .iter()
            .flat_map(|op| {
                let p = op.hkl(o.h);
                [p, p.map(|v| -v)]
            })
            .collect::<BTreeSet<_>>()
            .len();
        if o.i <= 0. {
            nonpositive += 1;
            continue;
        }
        sticks.push(Peak {
            tt,
            d,
            area: o.i * lp * mult as f64,
            mult,
            hkls: vec![o.h],
        });
    }
    r.count("nonpositive_lines", nonpositive);
    r.info("powder_model","Measured working intensities, signed merge, positive lines with point-group multiplicity, Bragg-Brentano Lorentz-polarization and pseudo-Voigt");
    render(&crate::files::base_name(name), merge(sticks)?, a, lambda, r)
}
pub fn simulate(b: &Block, m: &Model, a: &Args, r: &mut Report) -> Result<()> {
    validate(a)?;
    let lambda = a.wavelength.unwrap_or(1.54056);
    let mut model = b.clone();
    if (b.num("diffrn_radiation_wavelength") - lambda).abs() > 0.0002 {
        for tag in [
            "atom_type_scat_dispersion_real",
            "atom_type_scat_dispersion_imag",
            "ariadne_atom_site_f_prime",
            "ariadne_atom_site_f_double_prime",
        ] {
            model.columns.remove(tag);
        }
    }
    let scatter = Scatter::new(m, &model, lambda, r)?;
    if a.full {
        scatter.describe(r)
    }
    let v = peaks(m, &scatter, a, lambda)?;
    r.info(
        "powder_model",
        "Kinematic X-ray, IT92, Bragg-Brentano Lorentz-polarization, pseudo-Voigt",
    );
    render(&b.name, v, a, lambda, r)
}
fn render(name: &str, v: Vec<Peak>, a: &Args, lambda: f64, r: &mut Report) -> Result<()> {
    let max = v.iter().map(|p| p.area).fold(0., f64::max);
    let mut y = vec![0.; ((a.two_theta - a.start) / a.step + 1e-8).floor() as usize + 1];
    let eta = a.eta;
    let width = if eta == 0. { 3. } else { 40. } * a.fwhm;
    ensure!(
        (v.len() as f64) * (2. * width / a.step).min(y.len() as f64) <= 500_000_000.,
        "powder profile too dense"
    );
    for peak in &v {
        let left = ((peak.tt - width - a.start) / a.step).ceil() as usize;
        let right = (((peak.tt + width - a.start) / a.step).floor() as usize).min(y.len() - 1);
        for (j, value) in y.iter_mut().enumerate().take(right + 1).skip(left) {
            let t = (a.start + a.step * j as f64 - peak.tt) / a.fwhm;
            let g = (4. * LN_2 / PI).sqrt() * (-4. * LN_2 * t * t).exp();
            let lor = 2. / (PI * (1. + 4. * t * t));
            *value += peak.area * ((1. - eta) * g + eta * lor) / a.fwhm
        }
    }
    let peak = y.iter().copied().fold(0., f64::max);
    ensure!(peak > 0., "empty diffraction profile");
    for val in &mut y {
        *val *= 100. / peak
    }
    r.metric("powder_wavelength_A", lambda);
    r.metric("powder_fwhm_deg", a.fwhm);
    r.metric("powder_eta", eta);
    r.count("powder_lines", v.len());
    r.put("powder_peaks",v.iter().map(|p|json!({"two_theta_deg":p.tt,"d_A":p.d,"relative_area":100.*p.area/max,"multiplicity":p.mult,"hkl":p.hkls})).collect::<Vec<_>>());
    r.put(
        "powder_pattern",
        y.iter()
            .enumerate()
            .map(|(j, &v)| [a.start + j as f64 * a.step, v])
            .collect::<Vec<_>>(),
    );
    let fmt = a.output_format();
    if fmt == "svg" {
        r.put("content", chart(name, &v, max, &y, a, lambda)?)
    } else if fmt == "csv" && a.table.is_none() {
        let mut s = String::from("two_theta_deg,relative_intensity\n");
        for (i, z) in y.iter().enumerate() {
            writeln!(s, "{:.7},{z:.7}", a.start + a.step * i as f64)?
        }
        r.put("content", s)
    }
    Ok(())
}
