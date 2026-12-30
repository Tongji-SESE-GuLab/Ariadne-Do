//! Eliminate an unrestricted background by orthogonal projection. QR on
//! [B P y] carries the quadratic form forward without an N x N projector.
//! Work in equilibrated units for rank and physical units for covariance.
use super::*;
use nalgebra::{DMatrix as Mat, DVector as VecD};

pub(super) fn rows(m: &Mat<f64>) -> Vec<Vec<f64>> {
    (0..m.nrows())
        .map(|i| m.row(i).iter().copied().collect())
        .collect()
}
pub(super) struct Fit {
    pub observation: Value,
    pub diagnostic: Value,
    pub ratios: Vec<f64>,
    pub nullspace: Mat<f64>,
    pub identifiable: Vec<bool>,
}
impl Fit {
    pub fn rank(&self) -> usize {
        self.ratios.len() - self.nullspace.nrows()
    }
    pub fn estimable(&self, c: &VecD<f64>) -> bool {
        (&self.nullspace * c).norm() <= 1e-9 * c.norm()
    }
}

fn reduced(region: &Region, g: &Geometry, measure: bool) -> Result<Mat<f64>> {
    let p = g.k + g.nb + 1;
    let mut triangular = Mat::zeros(0, p);
    let chunk = g.chunk.clamp(p, 32768);
    for ids in g.rows.chunks(chunk) {
        let n = triangular.nrows();
        let mut w = Mat::zeros(ids.len() + n, p);
        w.rows_mut(0, n).copy_from(&triangular);
        for (t, &i) in ids.iter().enumerate() {
            let scale = if measure {
                1. / region.variance(i).sqrt()
            } else {
                1.
            };
            for j in 0..g.nb {
                w[(t + n, j)] = region.background(i, j) * scale
            }
            for j in 0..g.k {
                w[(t + n, j + g.nb)] = region.signal(i, j) * scale
            }
            if measure {
                w[(t + n, p - 1)] = (region.y(i) - region.offset(i)) * scale
            }
        }
        ensure!(w.iter().all(|v| v.is_finite()), "pixel whitening overflow");
        triangular = w.qr().r();
    }
    // Padding the small factor also supplies a full physical null space
    // when there are fewer usable pixels than unknown amplitudes.
    Ok(triangular.resize(p, p, 0.))
}
fn colnorm(m: &Mat<f64>, j: usize) -> f64 {
    m.column(j).iter().fold(0., |n, x| n.hypot(*x))
}
/// One-sided Jacobi on the compact factor. The left basis is formed
/// from the actually rotated columns. This avoids a spurious direction
/// when a duplicate background column produces a tiny QR diagonal.
struct Axes {
    left: Mat<f64>,
    right: Mat<f64>,
    values: Vec<f64>,
}
fn axes(mut a: Mat<f64>) -> Result<Axes> {
    let (n, p) = a.shape();
    let mut v = Mat::identity(p, p);
    let scale = a.amax();
    if scale > 0. {
        a.unscale_mut(scale)
    }
    let mut converged = false;
    for _ in 0..96 {
        let mut changed = false;
        for i in 0..p {
            for j in i + 1..p {
                let l = a.column(i);
                let r = a.column(j);
                let (s, t, c) = (l.norm_squared(), r.norm_squared(), l.dot(&r));
                if s == 0. || t == 0. || c.abs() <= 4. * f64::EPSILON * s.sqrt() * t.sqrt() {
                    continue;
                }
                let tau = (t - s) / (2. * c);
                let tan = tau.signum() / (tau.abs() + tau.hypot(1.));
                if tan == 0. {
                    continue;
                }
                let cos = 1. / tan.hypot(1.);
                let sin = tan * cos;
                for x in [&mut a, &mut v] {
                    for k in 0..x.nrows() {
                        let (u, w) = (x[(k, i)], x[(k, j)]);
                        x[(k, i)] = cos * u - sin * w;
                        x[(k, j)] = sin * u + cos * w;
                    }
                }
                changed = true;
            }
        }
        if !changed {
            converged = true;
            break;
        }
    }
    ensure!(converged, "orthogonalization did not converge");
    let norms = (0..p).map(|j| colnorm(&a, j)).collect::<Vec<_>>();
    let mut order = (0..p).collect::<Vec<_>>();
    order.sort_by(|&i, &j| norms[j].total_cmp(&norms[i]));
    let left = Mat::from_fn(n, p, |i, j| {
        let k = order[j];
        if norms[k] > 0. {
            a[(i, k)] / norms[k]
        } else {
            0.
        }
    });
    let right = v.select_columns(order.iter());
    let values = order.iter().map(|&i| norms[i] * scale).collect();
    Ok(Axes {
        left,
        right,
        values,
    })
}
struct Basis {
    q: Mat<f64>,
    inverse: Mat<f64>,
    singular: Vec<f64>,
    cutoff: f64,
}
fn orthogonal(mut m: Mat<f64>, pixels: usize, cap: usize) -> Result<Basis> {
    let (n, p) = m.shape();
    if p == 0 || m.iter().all(|&x| x == 0.) {
        return Ok(Basis {
            q: Mat::zeros(n, 0),
            inverse: Mat::zeros(p, n),
            singular: vec![0.; p],
            cutoff: 0.,
        });
    }
    let mut scale = VecD::zeros(p);
    for j in 0..p {
        let norm = colnorm(&m, j);
        scale[j] = if norm > 0. { 1. / norm } else { 1. };
        m.column_mut(j).scale_mut(scale[j]);
    }
    ensure!(
        m.iter().all(|v| v.is_finite()),
        "column normalization overflow"
    );
    let svd = axes(m)?;
    let s = svd.values;
    let cutoff = f64::EPSILON * (pixels.max(p) as f64) * s[0];
    let r = s.iter().take_while(|&&v| v > cutoff).count().min(cap);
    let q = svd.left.columns(0, r).into_owned();
    let mut right = svd.right.columns(0, r).into_owned();
    for (j, &v) in s.iter().take(r).enumerate() {
        right.column_mut(j).scale_mut(1. / v)
    }
    let inverse = Mat::from_diagonal(&scale) * right * q.transpose();
    Ok(Basis {
        q,
        inverse,
        singular: s,
        cutoff,
    })
}

pub(super) fn eliminate(region: &Region, g: &Geometry, measure: bool) -> Result<Fit> {
    let t = reduced(region, g, measure)?;
    let n = g.rows.len();
    let k = g.k;
    let background = orthogonal(t.columns(0, g.nb).into_owned(), n, n)?;
    let rank_b = background.q.ncols();
    let signal = t.columns(g.nb, k);
    let target = t.column(k + g.nb);
    let mut projected = signal.into_owned();
    let mut y = target.into_owned();
    if rank_b > 0 {
        for _ in 0..2 {
            projected -= &background.q * (background.q.transpose() * &projected);
            y -= &background.q * (background.q.transpose() * &y);
        }
    }
    for j in 0..k {
        if colnorm(&projected, j) <= 8. * f64::EPSILON * t.ncols() as f64 * colnorm(&t, g.nb + j) {
            projected.column_mut(j).fill(0.)
        }
    }
    let range = orthogonal(projected.clone(), n, n - rank_b)?;
    let rank = range.q.ncols();
    let z = range.q.transpose() * &y;
    let r = range.q.transpose() * projected;
    let constant = (y - &range.q * &z).norm_squared();
    let (pinv, nullspace) = if rank == 0 {
        (Mat::zeros(k, 0), Mat::identity(k, k))
    } else {
        let svd = axes(r.clone().resize(k, k, 0.))?;
        let mut inverse = svd.right.columns(0, rank).into_owned();
        for j in 0..rank {
            let s = svd.values[j];
            ensure!(
                s > 0.,
                "physical intensity column has no numerical precision"
            );
            inverse.column_mut(j).scale_mut(1. / s);
        }
        (
            inverse * svd.left.view((0, 0), (rank, rank)).transpose(),
            svd.right.columns(rank, k - rank).transpose(),
        )
    };
    let estimate = &pinv * &z;
    let cov = &pinv * pinv.transpose();
    let beta = &background.inverse * (target - signal * &estimate);
    let joint = if rank == k && rank_b == g.nb {
        let mut project = Mat::zeros(k + g.nb, t.nrows());
        let signal_map = &pinv * range.q.transpose();
        project.rows_mut(0, k).copy_from(&signal_map);
        project
            .rows_mut(k, g.nb)
            .copy_from(&(&background.inverse - &background.inverse * signal * &signal_map));
        Some(rows(&(&project * project.transpose())))
    } else {
        None
    };
    ensure!(
        constant.is_finite()
            && estimate
                .iter()
                .chain(cov.iter())
                .chain(beta.iter())
                .chain(r.iter())
                .chain(z.iter())
                .all(|v| v.is_finite()),
        "pixel fit exceeds numeric range"
    );
    let identifiable = (0..k)
        .map(|j| nullspace.column(j).norm() <= 1e-9)
        .collect::<Vec<_>>();
    let intensities = (0..k)
        .map(|j| identifiable[j].then_some(estimate[j]))
        .collect::<Vec<_>>();
    let ratios = (0..k)
        .map(|j| {
            let info = r.column(j).norm_squared() * cov[(j, j)];
            if identifiable[j] && info > 0. {
                info.recip().clamp(0., 1.)
            } else {
                0.
            }
        })
        .collect::<Vec<_>>();
    let contrast = |c: VecD<f64>| {
        let ok = (&nullspace * &c).norm() <= 1e-9 * c.norm();
        json!({"contrast":c.as_slice(),"estimable":ok,"estimate":ok.then(||c.dot(&estimate)),"variance":ok.then(||c.dot(&(&cov*&c)))})
    };
    let requested = region
        .interval_contrasts
        .iter()
        .flatten()
        .map(|c| contrast(VecD::from_column_slice(c)))
        .collect::<Vec<_>>();
    let observation = json!({"schema":"ariadne-gaussian-observation/2","rank":rank,"R":rows(&r),"z":z.as_slice(),"residual_constant":constant,
        "valid_pixels":n,"background_count":g.nb,"background_rank":rank_b,"nullspace":rows(&nullspace),
        "normalized_singular_values":range.singular,"rank_cutoff":range.cutoff,"identity":"min_beta chi2(I,beta) = ||R I - z||^2 + residual_constant",
        "intensity_units":"full-profile amplitude on the supplied calibration"});
    let diagnostic = json!({"schema":"ariadne-gaussian-pixel-fit/2","intensities":intensities,
        "individual_identifiable":identifiable,"total":contrast(VecD::from_element(k,1.)),"contrasts":requested,
        "background_coefficients_internal":beta.as_slice(),"background_identifiable":rank==k&&rank_b==g.nb,
        "chi2":constant+(&r*&estimate-&z).norm_squared(),"rank":rank,"nullspace":rows(&nullspace),"conditional_information_ratio":ratios,
        "covariance":(rank==k).then(||rows(&cov)),"covariance_identifiable_subspace":rows(&cov),
        "joint_covariance_intensity_then_background":joint,"residual_dof":n-rank-rank_b});
    Ok(Fit {
        observation,
        diagnostic,
        ratios,
        nullspace,
        identifiable,
    })
}
