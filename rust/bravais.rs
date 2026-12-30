//! Bravais-cell search in the primitive Niggli basis. Candidate conventional
//! bases must regenerate the *same* translation lattice (determinant and
//! congruences). Compare the strain of the measured and projected metrics.
//! Reindexing always uses measured dimensions and an exact change of basis.
use crate::{lattice::*, reduction, reflection::Obs, report::Report};
use anyhow::{Context, Result};
use serde_json::json;
use std::collections::BTreeMap;

#[derive(Clone)]
struct Fit {
    symbol: &'static str,
    direct: M,
    strain: V,
    ideal: [f64; 6],
    observed: [f64; 6],
    // Absolute metric residual, conventional axis order, shear and label changes.
    preference: (i64, i32, i64, i64, i64),
}
impl Fit {
    fn error(&self) -> f64 {
        self.strain.amax()
    }
    fn group(&self) -> usize {
        match self.symbol {
            "cF" => 225,
            "cI" => 229,
            "cP" => 221,
            "hP" => 191,
            "hR" => 166,
            "tI" => 139,
            "tP" => 123,
            "oF" => 69,
            "oI" => 71,
            "oC" => 65,
            "oP" => 47,
            "mC" => 12,
            "mP" => 10,
            _ => 2,
        }
    }
    fn order(&self) -> usize {
        match self.symbol.as_bytes()[0] {
            b'c' => 48,
            b'h' if self.symbol == "hP" => 24,
            b'h' => 12,
            b't' => 16,
            b'o' => 8,
            b'm' => 4,
            _ => 2,
        }
    }
    fn json(&self) -> serde_json::Value {
        json!({"bravais":self.symbol,"lattice_point_group_order":self.order(),
              "conventional_cell":self.observed,"projected_cell":self.ideal,
              "max_abs_strain":self.error(),"principal_strains":self.strain.as_slice(),
              "direct_basis_right_matrix":rows(self.direct),
              "hkl_left_matrix":rows(self.direct.transpose()),
              "fractional_left_matrix":rows(self.direct.try_inverse().unwrap()),
              "volume_ratio":self.direct.determinant(),"reindex":format!("bravais:{}",self.symbol)})
    }
}

fn project(a: M, kind: u8) -> M {
    let g = a.transpose() * a;
    let all = g.trace() / 3.;
    let ab = (g[(0, 0)] + g[(1, 1)]) / 2.;
    match kind {
        b'c' => M::identity() * all,
        b'h' => {
            // Average over the three equivalent basal directions a, b and a+b.
            let x = (4. * ab + 2. * g[(0, 1)]) / 3.;
            M::new(x, -0.5 * x, 0., -0.5 * x, x, 0., 0., 0., g[(2, 2)])
        }
        b't' => M::from_diagonal(&V::new(ab, ab, g[(2, 2)])),
        b'o' => M::from_diagonal(&g.diagonal()),
        b'm' => M::new(
            g[(0, 0)],
            0.,
            g[(0, 2)],
            0.,
            g[(1, 1)],
            0.,
            g[(2, 0)],
            0.,
            g[(2, 2)],
        ),
        _ => g,
    }
}

fn fit(symbol: &'static str, direct: M, basis: M, limit: f64) -> Option<Fit> {
    let kind = symbol.as_bytes()[0];
    let ideal = project(basis, kind);
    let inv = basis.try_inverse()?;
    let stretches = inv.transpose() * ideal * inv;
    // Fast bound before the eigenproblem. Principal strains are invariant
    // under reorientation in either Cartesian frame.
    if (stretches - M::identity()).amax() > limit * (2. + limit) + 1e-10 {
        return None;
    }
    let mut strain = stretches
        .symmetric_eigen()
        .eigenvalues
        .map(|v| v.sqrt() - 1.);
    if !strain
        .iter()
        .all(|s| s.is_finite() && s.abs() <= limit + 1e-10)
    {
        return None;
    }
    strain.as_mut_slice().sort_by(f64::total_cmp);
    let ideal = Cell::from_basis(ideal.cholesky()?.l().transpose()).ok()?.p;
    let observed = Cell::from_basis(basis).ok()?.p;
    let [a, b, c, _, beta, _] = ideal;
    let ab = (a > b + 1e-7) as i32;
    let bc = (b > c + 1e-7) as i32;
    let order = match symbol {
        "oC" => ab,
        "oP" | "oI" | "oF" => ab + bc + (a > c + 1e-7) as i32,
        "mP" => (a > c + 1e-7) as i32 + 2 * (beta < 90. - 1e-7) as i32,
        "mC" => (beta < 90. - 1e-7) as i32,
        _ => 0,
    };
    let quant = |x: f64| (1e8 * x).round() as i64;
    let preference = (
        quant(strain.amax()),
        order,
        quant(a + b + c),
        quant((direct - M::identity()).norm_squared()),
        quant(beta),
    );
    Some(Fit {
        symbol,
        direct,
        strain,
        ideal,
        observed,
        preference,
    })
}

#[derive(Clone, Copy)]
struct Axis {
    v: nalgebra::Vector3<i32>,
    unit: V,
    len: f64,
}
fn axes(basis: M) -> Vec<Axis> {
    let mut out = Vec::new();
    for i in -3i32..=3 {
        for j in -3i32..=3 {
            for k in -3i32..=3 {
                // Each axial repeat of a conventional basis is primitive.
                if [2, 3]
                    .iter()
                    .any(|&m| i % m == 0 && j % m == 0 && k % m == 0)
                {
                    continue;
                }
                let v = nalgebra::Vector3::new(i, j, k);
                let q = basis * v.cast::<f64>();
                out.push(Axis {
                    v,
                    len: q.norm(),
                    unit: q.normalize(),
                });
            }
        }
    }
    out.sort_by(|x, y| x.len.total_cmp(&y.len));
    out
}
fn candidates(c: &Cell, centering: char, limit: f64) -> Result<Vec<Fit>> {
    let p = reduction::primitive(centering);
    let (basis, u, _) = reduction::niggli(c.a * p)?;
    let reduced = p * u;
    let primitive = fit("aP", reduced, basis, limit).context("ill-conditioned reduced cell")?;
    let mut best = BTreeMap::from([("aP", primitive)]);
    let axes = axes(basis);
    let tol = 2.1 * limit / (1. - limit).powi(2) + 1e-10;
    let equal = |a: f64, b: f64| (a - b).abs() <= tol * a.min(b);
    for &b in &axes {
        // b is normal to the other two axes. It becomes c for a hexagonal cell.
        let normal = axes
            .iter()
            .filter(|a| a.unit.dot(&b.unit).abs() <= tol)
            .copied()
            .collect::<Vec<_>>();
        for &a in &normal {
            for &z in &normal {
                let cross = a.v.cross(&b.v);
                let volume = cross.dot(&z.v);
                if !(1..=4).contains(&volume) {
                    continue;
                }
                let cos = a.unit.dot(&z.unit);
                let hex = (cos + 0.5).abs() < 2. * tol && equal(a.len, z.len);
                let orth = cos.abs() < tol;
                let ratio = a.len.min(z.len) / a.len.max(z.len);
                if !hex && !orth && (volume > 2 || cos > tol || cos < -ratio - tol) {
                    continue;
                }
                let mat = IM::from_columns(&[a.v, b.v, z.v]);
                let mut add = |symbol: &'static str, axes: IM| {
                    // A_candidate P_center = A_reduced U, with U integral and det U = 1.
                    let center = symbol.as_bytes()[1] as char;
                    let u = axes.cast::<f64>() * reduction::primitive(center);
                    if u.iter().any(|x| (x - x.round()).abs() > 1e-7) {
                        return;
                    }
                    let direct = reduced * axes.cast::<f64>();
                    if let Some(proposal) = fit(symbol, direct, basis * axes.cast::<f64>(), limit)
                        && best
                            .get(symbol)
                            .is_none_or(|v| proposal.preference < v.preference)
                    {
                        best.insert(symbol, proposal);
                    }
                };
                if hex && (volume == 1 || volume == 3) {
                    let h = IM::from_columns(&[z.v, a.v, b.v]);
                    add(if volume == 1 { "hP" } else { "hR" }, h);
                }
                if volume == 1 || volume == 2 {
                    if cos <= tol && cos >= -ratio * (if volume == 1 { 0.5 } else { 1. }) - tol {
                        add(if volume == 1 { "mP" } else { "mC" }, mat);
                    }
                }
                if !orth || volume == 3 {
                    continue;
                }
                if volume == 2 {
                    add("oC", mat)
                }
                add(
                    match volume {
                        1 => "oP",
                        2 => "oI",
                        _ => "oF",
                    },
                    mat,
                );
                if equal(a.len, b.len) {
                    if volume != 4 {
                        add(if volume == 1 { "tP" } else { "tI" }, mat)
                    }
                    if equal(b.len, z.len) {
                        add(
                            match volume {
                                1 => "cP",
                                2 => "cI",
                                _ => "cF",
                            },
                            mat,
                        )
                    }
                }
            }
        }
    }
    let mut ranked = best.into_values().collect::<Vec<_>>();
    ranked.sort_by(|a, b| {
        b.order()
            .cmp(&a.order())
            .then(a.preference.cmp(&b.preference))
    });
    Ok(ranked)
}

pub fn matrix(c: &Cell, centering: char, limit: f64, symbol: &str) -> Result<M> {
    Ok(candidates(c,centering,limit)?.into_iter()
        .find(|v|v.symbol.eq_ignore_ascii_case(symbol))
        .with_context(||format!("no {symbol} conventional cell at maximum principal strain {limit}. Inspect reduce --json"))?
        .direct.transpose())
}

pub fn describe(c: &Cell, centering: char, limit: f64, obs: &[Obs], r: &mut Report) -> Result<()> {
    let choices = candidates(c, centering, limit)?;
    r.info("highest_metric_symmetry", choices[0].symbol);
    r.metric("lattice_strain_limit", limit);
    r.info("bravais_method","Niggli primitive basis, conventional translation congruences, projection to the lattice holohedry. The observed cell and the projected cell are separate. Agreement uses measured work intensities.");
    let mut table = Vec::new();
    for choice in choices {
        let mut v = choice.json();
        if !obs.is_empty() {
            let h = choice.direct.transpose();
            let mut rows = Vec::with_capacity(obs.len());
            let mut inconsistent = 0;
            for o in obs {
                let Some(k) = crate::basis::integer_indices(h, o.h) else {
                    if o.strong(3.) {
                        inconsistent += 1
                    }
                    continue;
                };
                let mut next = o.clone();
                next.h = k;
                rows.push(next)
            }
            let g = find_group(&choice.group().to_string()).unwrap();
            v["metric_laue_group"] = json!(g.laue);
            v["nonintegral_indices"] = json!(obs.len() - rows.len());
            v["nonintegral_gt3sigma"] = json!(inconsistent);
            v["holohedry_test"] = crate::xprep::metric_agreement(&rows, &g.ops);
        }
        table.push(v)
    }
    r.count("bravais_count", table.len());
    r.put("bravais_candidates", table);
    Ok(())
}
