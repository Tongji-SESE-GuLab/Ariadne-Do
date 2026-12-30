//! Periodic azimuth calibration with a separate intensity scale for each
//! standard reflection. Curve covariance is common to corrected reflections.
use super::*;
use nalgebra::{DMatrix, DVector};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Standard {
    psi_deg: Vec<f64>,
    intensity: Vec<f64>,
    sigma: Option<Vec<f64>>,
    #[serde(default)]
    offset_deg: f64,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct Scan {
    harmonics: usize,
    period_deg: Option<u16>,
    standards: Vec<Standard>,
    group_angles_deg: Option<Vec<f64>>,
    axis: Option<[f64; 3]>,
    zero: Option<[f64; 3]>,
    propagate: Option<bool>,
}
type VecD = DVector<f64>;
struct Curve {
    period: f64,
    n: usize,
    coef: VecD,
    cov: DMatrix<f64>,
    peak: VecD,
}
fn terms(deg: f64, n: usize, period: f64) -> VecD {
    let angle = deg.rem_euclid(period) * (2. * PI / period);
    let (s, c) = angle.sin_cos();
    let (mut a, mut b) = (c, s);
    let mut values = VecD::zeros(n * 2);
    for j in 0..n {
        values[2 * j] = a;
        values[2 * j + 1] = b;
        (a, b) = (a * c - b * s, a * s + b * c);
    }
    values
}
impl Curve {
    fn value(&self, angle: f64) -> VecD {
        terms(angle, self.n, self.period)
    }
    fn maximum(&self) -> (f64, VecD) {
        // Bracket the global maximum on a periodic mesh then refine locally.
        let m = 2048 * self.n;
        let step = self.period / m as f64;
        let score = |x: f64| self.coef.dot(&self.value(x));
        let mut best = (0., f64::NEG_INFINITY);
        for i in 0..m {
            let x = step * i as f64;
            let y = score(x);
            if y > best.1 {
                best = (x, y)
            }
        }
        let (mut a, mut b) = (best.0 - step, best.0 + step);
        // Bracket the derivative zero instead of subtracting nearly equal
        // heights. Peak-position roundoff enters the covariance directly.
        for _ in 0..62 {
            let p = (a + b) * 0.5;
            let t = self.value(p);
            let derivative = (0..self.n)
                .map(|j| {
                    (j + 1) as f64
                        * (self.coef[2 * j + 1] * t[2 * j] - self.coef[2 * j] * t[2 * j + 1])
                })
                .sum::<f64>();
            if derivative > 0. { a = p } else { b = p }
        }
        let angle = 0.5 * (a + b);
        (angle.rem_euclid(self.period), self.value(angle))
    }
    fn evaluate(&self, x: VecD) -> (f64, f64) {
        let g = x - &self.peak;
        let v = self.coef.dot(&g).min(0.).exp();
        let u = g.dot(&(&self.cov * &g)).max(0.).sqrt();
        (v, u)
    }
}
impl Scan {
    fn fit(&self, r: &mut Report) -> Result<Curve> {
        let n = self.harmonics;
        let period = f64::from(self.period_deg.unwrap_or(360));
        ensure!(
            matches!(self.period_deg, None | Some(180 | 360)) && (1..=18).contains(&n),
            "psi_scan needs period_deg 180 or 360 and 1–18 harmonics"
        );
        let m = self.standards.len();
        let total = self
            .standards
            .iter()
            .map(|v| v.psi_deg.len())
            .sum::<usize>();
        ensure!(
            (1..=512).contains(&m) && total > m + 2 * n && total <= 200000,
            "insufficient independent psi observations or oversized calibration"
        );
        let weighted = self.standards[0].sigma.is_some();
        let mut x = DMatrix::<f64>::zeros(total, 2 * n);
        let mut y = VecD::zeros(total);
        let mut means = Vec::new();
        let mut index = 0;
        let mut angles = Vec::new();
        for (j, s) in self.standards.iter().enumerate() {
            let k = s.psi_deg.len();
            ensure!(
                k >= 2
                    && s.intensity.len() == k
                    && s.sigma.is_some() == weighted
                    && s.sigma.as_ref().is_none_or(|v| v.len() == k),
                "inconsistent angle, intensity or uncertainty columns in standard {}",
                j + 1
            );
            let mut mean = VecD::zeros(2 * n);
            let mut level = 0.;
            let mut norm = 0.;
            let mut weights = Vec::new();
            for i in 0..k {
                let value = s.intensity[i];
                let psi = s.psi_deg[i] + s.offset_deg;
                ensure!(
                    value.is_finite() && value > 0. && psi.is_finite(),
                    "psi standards require positive intensities and finite angles"
                );
                let w = s.sigma.as_ref().map_or(1., |v| value / v[i]);
                ensure!(
                    (1e-10..=1e12).contains(&w),
                    "invalid uncertainty for standard {}",
                    j + 1
                );
                let t = terms(psi, n, period);
                angles.push(psi.rem_euclid(period));
                let log = value.ln();
                weights.push(w);
                mean.axpy(w * w, &t, 1.);
                norm += w * w;
                level += log * w * w;
                x.row_mut(index + i).copy_from(&t.transpose());
                y[index + i] = log;
            }
            level /= norm;
            mean /= norm;
            for i in 0..k {
                for p in 0..2 * n {
                    x[(index + i, p)] = (x[(index + i, p)] - mean[p]) * weights[i]
                }
                y[index + i] = (y[index + i] - level) * weights[i];
            }
            means.push((mean, level));
            index += k;
        }
        angles.sort_by(f64::total_cmp);
        let max_gap = angles
            .windows(2)
            .map(|v| v[1] - v[0])
            .fold(period + angles[0] - angles[total - 1], f64::max);
        ensure!(
            max_gap <= period * 0.5,
            "psi standards have an uncovered arc larger than half the period"
        );
        if max_gap > period / (2 * n) as f64 {
            r.note("The largest azimuth gap exceeds half the shortest fitted period. Review the curve between standards.")
        }
        let decomp = x.clone().svd(true, true);
        let s = &decomp.singular_values;
        ensure!(
            s[2 * n - 1] > s[0] * 1e-8 && s[0].is_finite(),
            "unresolved psi harmonics, use fewer terms or improve angular coverage"
        );
        let coef = decomp.solve(&y, s[0] * 1e-8).map_err(anyhow::Error::msg)?;
        let ss = (&x * &coef - y).norm_squared();
        let dof = total - m - 2 * n;
        let var = ss / dof as f64;
        let vt = decomp.v_t.as_ref().unwrap();
        let cov = vt.transpose()
            * DMatrix::from_diagonal(&s.map(|v| v.powi(-2)))
            * vt
            * if weighted { var.max(1.) } else { var };
        let mut curve = Curve {
            period,
            n,
            coef,
            cov,
            peak: VecD::zeros(2 * n),
        };
        let (peak_deg, peak) = curve.maximum();
        curve.peak = peak;
        let fitted = means
            .iter()
            .map(|(mean, level)| (level + curve.coef.dot(&(&curve.peak - mean))).exp())
            .collect::<Vec<_>>();
        let mut samples = Vec::new();
        for i in 0..=360 {
            let psi = i as f64 * period / 360.;
            let (t, sig) = curve.evaluate(curve.value(psi));
            ensure!(
                t >= 1e-8 && sig.is_finite(),
                "psi fit outside the useful transmission range"
            );
            samples.push(json!({"psi_deg":psi,"transmission":t,"sigma_T":t*sig}))
        }
        let cov = curve
            .cov
            .row_iter()
            .map(|r| r.iter().copied().collect::<Vec<_>>())
            .collect::<Vec<_>>();
        r.info(
            "integration",
            "Empirical psi scan, least squares of log intensity with one intercept per standard",
        );
        r.info("transmission_scale","Relative to the fitted maximum. Standard errors use first-order propagation and share calibration covariance.");
        r.put("psi_calibration",json!({"standard_peak_I":fitted,"measurements":total,"degrees_of_freedom":dof,
            "period_deg":period,"harmonics":n,"coefficients_cos_sin":curve.coef.as_slice(),"weighted":weighted,
            "residual_sum_squares":ss,"variance_of_unit_weight":var,"coefficient_covariance":cov,
            "condition_number":s[0]/s[2*n-1],"max_angular_gap_deg":max_gap,"maximum_at_deg":peak_deg}));
        r.put("psi_curve", samples);
        Ok(curve)
    }
}
pub(super) fn correct(
    spec: &Scan,
    shape: &Shape,
    a: &Args,
    cell: Option<&Cell>,
    wl: Option<f64>,
    data: Option<&mut Data>,
    r: &mut Report,
) -> Result<()> {
    ensure!(
        shape.box_mm.is_none()
            && shape.sphere_radius_mm.is_none()
            && shape.faces.is_none()
            && shape.mu_mm_inverse.is_none()
            && a.mu.is_none()
            && a.integration == "analytical"
            && a.order == 16,
        "use a single empirical or shape-based correction"
    );
    let curve = spec.fit(r)?;
    let propagate = spec.propagate.unwrap_or(true);
    let obs = data.as_deref().map(|d| {
        d.rows
            .iter()
            .filter(|o| d.hklf == 4 || o.batch > 0)
            .collect::<Vec<_>>()
    });
    let n_ray = usize::from(a.rays.is_some())
        + usize::from(shape.rays.is_some())
        + usize::from(shape.hkl_cosines.is_some());
    let mut sample = Vec::new();
    if let Some(angles) = &spec.group_angles_deg {
        ensure!(
            n_ray == 0
                && spec.axis.is_none()
                && spec.zero.is_none()
                && shape.bragg_tolerance.is_none(),
            "supply group angles or projected beams, not both"
        );
        ensure!(
            !angles.is_empty() && angles.len() <= 2_000_000,
            "expected 1–2000000 azimuths"
        );
        for &p in angles {
            ensure!(p.is_finite(), "nonfinite azimuth");
            sample.push((p, None))
        }
        r.info(
            "psi_geometry",
            "Direct observation azimuths, one per measured group",
        );
    } else if n_ray > 0 {
        ensure!(n_ray == 1, "supply one beam table or HKL cosines");
        let axis = unit(spec.axis.context("provide the psi axis")?.into())?;
        let v = V::from(spec.zero.context("provide the psi zero direction")?);
        let x = unit(v - axis * axis.dot(&v))?;
        let y = axis.cross(&x);
        let azimuth = |p: V| -> Result<f64> {
            let (u, v) = (x.dot(&p), y.dot(&p));
            ensure!(
                u.hypot(v) > 1e-6,
                "beam along psi axis has no azimuth, supply group_angles_deg"
            );
            Ok(v.atan2(u).to_degrees().rem_euclid(360.))
        };
        let rays = if let Some(path) = &a.rays {
            read_rays(path)?
        } else if let Some(rays) = &shape.rays {
            rays.clone()
        } else {
            cosine_rays(
                shape.hkl_cosines.as_ref().unwrap(),
                cell,
                data.as_deref().context("supply an HKL file")?,
            )?
        };
        ensure!(
            !rays.is_empty()
                && rays.len() <= 2_000_000
                && obs.as_ref().is_none_or(|x| x.len() == rays.len()),
            "expected one beam pair per measured group"
        );
        let mut err = 0_f64;
        for (j, ray) in rays.iter().enumerate() {
            let h = if let Some(rows) = &obs {
                let v = rows[j];
                ensure!(
                    ray.hkl.is_none_or(|k| k == v.h) && ray.group.is_none_or(|g| g == v.group),
                    "psi ray {} differs from measured group",
                    j + 1
                );
                Some(v.h)
            } else {
                ray.hkl
            };
            let i = unit(ray.incident.into())?;
            let o = unit(ray.diffracted.into())?;
            if let Some(t) = shape.bragg_tolerance {
                let q = cell
                    .context("Bragg checks require a cell")?
                    .q(h.context("Bragg checks require hkl")?);
                let loss = (o - i - q * wl.context("Bragg checks require wavelength")?).norm();
                ensure!(
                    t > 0. && t <= 0.25 && loss <= t,
                    "Bragg geometry mismatch in group {}",
                    j + 1
                );
                err = err.max(loss)
            }
            sample.push((azimuth(-i)?, Some(azimuth(o)?)));
        }
        if shape.bragg_tolerance.is_some() {
            r.metric("max_bragg_vector_error", err)
        }
        r.info("psi_geometry","Geometric mean of relative transmissions toward source and detector, projected normal to the common scan axis");
    } else {
        ensure!(
            obs.is_none()
                && spec.axis.is_none()
                && spec.zero.is_none()
                && shape.bragg_tolerance.is_none(),
            "supply one group azimuth or beam pair per measurement"
        );
        return Ok(());
    }
    if let Some(rows) = &obs {
        ensure!(
            sample.len() == rows.len(),
            "expected {} group angles, received {}",
            rows.len(),
            sample.len()
        )
    }
    let mut table = Vec::new();
    let mut factors = Vec::new();
    let (mut lo, mut hi) = (1_f64, 0_f64);
    for (j, &(x, y)) in sample.iter().enumerate() {
        let mut v = curve.value(x);
        if let Some(b) = y {
            v = (v + curve.value(b)) * 0.5
        }
        let (t, u) = curve.evaluate(v);
        let su = if propagate { u } else { 0. };
        ensure!(
            t >= 1e-8 && u.is_finite(),
            "invalid transmission for group {}",
            j + 1
        );
        lo = lo.min(t);
        hi = hi.max(t);
        factors.push((t, su));
        if a.full
            || j < 100
            || a.command == "absorption"
            || a.table.as_deref() == Some("transmission")
        {
            let mut item = json!({"group":j+1,"psi_deg":x,"detector_psi_deg":y,"transmission":t,"sigma_T":u*t,"correction":t.recip()});
            if let Some(rows) = &obs {
                let o = rows[j];
                item["group"] = json!(o.group);
                item["hkl"] = json!(o.h);
                item["I_input"] = json!(o.i);
                item["sigma_input"] = json!(o.sig);
                item["I_corrected"] = json!(o.i / t);
                item["sigma_corrected"] = json!(o.sig.hypot(su * o.i) / t)
            }
            table.push(item)
        }
    }
    r.metric("T_min", lo);
    r.metric("T_max", hi);
    r.count("psi_groups", sample.len());
    r.put("transmission", table);
    r.put("propagate_psi_uncertainty", propagate);
    if let Some(d) = data {
        let mut k = 0;
        for o in &mut d.rows {
            let (t, su) = factors[k];
            ensure!(
                o.sig > 0. && o.sig.is_finite(),
                "invalid uncertainty at line {}",
                o.row
            );
            o.remember();
            o.sig = o.sig.hypot(o.i * su) / t;
            o.i /= t;
            o.fc2 = None;
            o.phase = None;
            ensure!(
                o.i.is_finite() && o.sig.is_finite(),
                "overflow in corrected observation {}",
                o.row
            );
            if d.hklf == 4 || o.batch > 0 {
                k += 1
            }
        }
        r.info(
            "absorption",
            "One relative transmission per independent measurement or intact overlap group",
        );
    }
    Ok(())
}
