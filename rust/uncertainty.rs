//! First-order propagation. An image and its ASU source share the same
//! physical variables. Use the marginal covariance when supplied.
use crate::{
    basis,
    cif::Block,
    covariance::{Gradient, Physical},
    graph::add,
    lattice::*,
    model::Model,
};
use serde_json::{Value, json};
use std::collections::BTreeMap;

#[derive(Clone, Copy)]
pub struct Point {
    pub site: usize,
    pub rotation: IM,
    pub frac: V,
}
impl Point {
    pub fn image(m: &Model, index: usize, shift: H) -> Self {
        let i = &m.images[index];
        Self {
            site: i.site,
            rotation: m.ops[i.op].rot,
            frac: i.p + vec(shift),
        }
    }
    pub fn neighbour(m: &Model, parent: H, e: &crate::graph::Edge) -> Self {
        Self::image(m, e.to, add(parent, e.s))
    }
}

pub struct Uncertainties {
    cell: M,
    changes: Vec<M>,
    coordinate: Vec<M>,
    cov: Option<std::sync::Arc<Physical>>,
}
impl Uncertainties {
    pub fn new(m: &Model, b: &Block) -> Self {
        let changes = basis::cell_modes(b, m)
            .into_iter()
            .filter_map(|d| {
                let vary =
                    |scale: f64| Cell::new(std::array::from_fn(|i| m.c.p[i] + d[i] * scale)).ok();
                Some((vary(0.001)?.a - vary(-0.001)?.a) * 500.)
            })
            .collect();
        let coordinate = m
            .atoms
            .iter()
            .map(|a| {
                if a.mult == m.ops.len() {
                    return M::from_diagonal(&a.sigma);
                }
                // A site-symmetry constraint such as (x,x,z) represents the
                // same variable twice. Normalising rows restores the reported
                // marginal s.u.s for the allowed displacements.
                let mut projection = m
                    .ops
                    .iter()
                    .filter(|op| m.c.near(op.apply(a.p) - a.p, 0.002))
                    .map(|op| op.rot.cast::<f64>())
                    .sum::<M>();
                for i in 0..3 {
                    let norm = projection.row(i).norm();
                    if norm > 0. {
                        projection.row_mut(i).scale_mut(a.sigma[i] / norm)
                    }
                }
                projection
            })
            .collect();
        Self {
            cell: m.c.a,
            changes,
            coordinate,
            cov: m.covariance.clone(),
        }
    }
    pub fn propagate<F>(&self, points: &[Point], func: F, periodic: &[usize]) -> Option<Estimate>
    where
        F: Fn(&[V]) -> Option<Vec<f64>>,
    {
        let original = points
            .iter()
            .map(|a| self.cell * a.frac)
            .collect::<Vec<_>>();
        let values = func(&original)?;
        if values.iter().any(|x| !x.is_finite()) {
            return None;
        }
        let mut site_var = vec![0.; values.len()];
        let mut cell_var = site_var.clone();
        let mut plus = original.clone();
        let mut minus = plus.clone();
        let variance = |p: &[V], q: &[V], v: &mut [f64]| -> Option<()> {
            let x = func(p)?;
            let y = func(q)?;
            for (j, var) in v.iter_mut().enumerate() {
                let mut delta = x[j] - y[j];
                if periodic.contains(&j) {
                    delta = (delta + 180.).rem_euclid(360.) - 180.
                }
                if !delta.is_finite() {
                    return None;
                }
                *var += (delta * 500.).powi(2);
            }
            Some(())
        };
        let mut ids = BTreeMap::<usize, Vec<usize>>::new();
        for (i, pt) in points.iter().enumerate() {
            ids.entry(pt.site).or_default().push(i)
        }
        let mut modes = 0;
        let mut gradients = vec![Gradient::new(); values.len()];
        for (id, indices) in ids {
            for j in 0..3 {
                let dx = if self.cov.is_some() {
                    V::from_fn(|k, _| if k == j { 1e-4 } else { 0. })
                } else {
                    self.coordinate[id].column(j).into_owned()
                };
                if dx.norm_squared() == 0. {
                    continue;
                }
                for &i in &indices {
                    let step = self.cell * points[i].rotation.cast::<f64>() * dx * 0.001;
                    plus[i] = original[i] + step;
                    minus[i] = original[i] - step
                }
                if self.cov.is_some() {
                    let xp = func(&plus)?;
                    let xm = func(&minus)?;
                    for (k, g) in gradients.iter_mut().enumerate() {
                        let mut d = xp[k] - xm[k];
                        if periodic.contains(&k) {
                            d = (d + 180.).rem_euclid(360.) - 180.
                        }
                        g.push((id, j, d * 5e6));
                    }
                } else {
                    variance(&plus, &minus, &mut site_var)?;
                }
                for &i in &indices {
                    plus[i] = original[i];
                    minus[i] = original[i]
                }
                modes += 1
            }
        }
        if let Some(cov) = &self.cov {
            for (v, g) in site_var.iter_mut().zip(gradients) {
                *v = cov.variance(&g)?
            }
        }
        for change in &self.changes {
            for (i, pt) in points.iter().enumerate() {
                let step = change * pt.frac * 0.001;
                plus[i] = original[i] + step;
                minus[i] = original[i] - step
            }
            variance(&plus, &minus, &mut cell_var)?
        }
        if modes + self.changes.len() == 0 {
            return None;
        }
        let total = site_var
            .iter()
            .zip(&cell_var)
            .map(|(a, b)| (a + b).sqrt())
            .collect();
        Some(Estimate {
            total,
            site: site_var.iter().map(|x| x.sqrt()).collect(),
            cell: cell_var.iter().map(|x| x.sqrt()).collect(),
            modes,
        })
    }
    fn cartesian_gradient(&self, points: &[Point], derivatives: &[V]) -> Gradient {
        let mut g = Gradient::with_capacity(3 * points.len());
        for (p, v) in points.iter().zip(derivatives) {
            let q = p.rotation.transpose().cast::<f64>() * self.cell.transpose() * v;
            for i in 0..3 {
                g.push((p.site, i, q[i]))
            }
        }
        g
    }
    fn coordinate_variance(&self, g: &Gradient) -> Option<(f64, usize)> {
        if let Some(cov) = &self.cov {
            return Some((cov.variance(g)?, g.len()));
        }
        let mut total = 0.;
        let mut n = 0;
        let mut groups = Vec::<(usize, V)>::new();
        for &(id, j, v) in g {
            if let Some(t) = groups.iter_mut().find(|p| p.0 == id) {
                t.1[j] += v
            } else {
                let mut x = V::zeros();
                x[j] = v;
                groups.push((id, x))
            }
        }
        for (id, s) in groups {
            let mat = self.coordinate[id];
            n += mat.column_iter().filter(|p| p.norm_squared() > 0.).count();
            total += (mat.transpose() * s).norm_squared();
        }
        Some((total, n))
    }
    pub fn geometry(&self, points: &[Point]) -> Option<Estimate> {
        let deriv = match points {
            [a, b] => {
                let unit = (self.cell * (b.frac - a.frac)).try_normalize(1e-12)?;
                vec![-unit, unit]
            }
            [a, b, c] => {
                let u = self.cell * (a.frac - b.frac);
                let v = self.cell * (c.frac - b.frac);
                let x = u.try_normalize(1e-12)?;
                let y = v.try_normalize(1e-12)?;
                let sn = x.cross(&y).norm();
                let cs = x.dot(&y);
                if sn < 1e-10 {
                    return None;
                }
                let k = 1.0_f64.to_degrees() / sn;
                let da = (x * cs - y) * (k / u.norm());
                let dc = (y * cs - x) * (k / v.norm());
                vec![da, -da - dc, dc]
            }
            _ => return self.propagate(points, |p| Some(vec![crate::geometry::measure(p)]), &[0]),
        };
        let g = self.cartesian_gradient(points, &deriv);
        let (var, modes) = self.coordinate_variance(&g)?;
        if modes == 0 && self.changes.is_empty() {
            return None;
        }
        let unit = self
            .changes
            .iter()
            .map(|dc| {
                points
                    .iter()
                    .zip(&deriv)
                    .map(|(p, w)| w.dot(&(dc * p.frac)))
                    .sum::<f64>()
                    .powi(2)
            })
            .sum::<f64>();
        Some(Estimate {
            total: vec![(var + unit).sqrt()],
            site: vec![var.sqrt()],
            cell: vec![unit.sqrt()],
            modes,
        })
    }
    /// Hirshfeld difference nᵀ(Ua-Ub)n. Deriving n from the bond introduces
    /// coordinate derivatives and the cross term between coordinates and U.
    pub fn rigid_bond(&self, m: &Model, i: usize, e: &crate::graph::Edge) -> Option<BondSu> {
        let j = e.to;
        let n = e.delta / e.d;
        let a = &m.images[i];
        let b = &m.images[j];
        let dy = (a.u - b.u) * n;
        let dx = (dy - n * n.dot(&dy)) * (2. / e.d);
        let points = [Point::image(m, i, [0; 3]), Point::image(m, j, e.s)];
        let xyz = self.cartesian_gradient(&points, &[-dx, dx]);
        let coord = self.coordinate_variance(&xyz)?.0;
        let joint = self
            .cov
            .as_ref()
            .is_some_and(|c| c.has(a.site, 4) && c.has(b.site, 4));
        let mut u = Gradient::new();
        let mut independent = BTreeMap::<(usize, usize), f64>::new();
        for (im, sign) in [(a, 1.), (b, -1.)] {
            let t = if joint {
                self.cell * m.ops[im.op].rot.cast::<f64>() * m.c.inv
            } else {
                im.transform
            };
            let v = t.transpose() * n;
            for (k, (s, t)) in crate::covariance::PAIRS.into_iter().enumerate() {
                let w = sign * v[s] * v[t] * if s == t { 1. } else { 2. };
                u.push((im.site, 4 + k, w));
                *independent.entry((im.site, k)).or_default() += w;
            }
        }
        let (adp, structural, method) = if let Some(cov) = &self.cov
            && joint
        {
            let var = cov.variance(&u)?;
            u.extend(xyz);
            (var, cov.variance(&u)?, "full_physical_covariance")
        } else {
            // A missing standard uncertainty on either atom is not a
            // measurement of zero variance. Combine repeated images first:
            // shared parameters may cancel in this specific projection.
            let mut var = 0.;
            for ((idx, k), factor) in independent {
                if factor.abs() <= 1e-12 {
                    continue;
                }
                let atom = &m.atoms[idx];
                let err = atom.err[k];
                if err > 0. {
                    var += (factor * err).powi(2);
                    continue;
                }
                if atom.mult == m.ops.len() {
                    return None;
                }
                // A site stabilizer can force a tensor component to zero.
                // Project each basis tensor into the invariant subspace.
                let (s, t) = crate::covariance::PAIRS[k];
                let stabilizer = m
                    .ops
                    .iter()
                    .filter(|op| m.c.near(op.apply(atom.p) - atom.p, 0.002))
                    .map(|op| op.rot.cast::<f64>())
                    .collect::<Vec<_>>();
                if crate::covariance::PAIRS.iter().any(|&(j, l)| {
                    let coefficient = stabilizer
                        .iter()
                        .map(|a| {
                            a[(s, j)] * a[(t, l)] + if j != l { a[(s, l)] * a[(t, j)] } else { 0. }
                        })
                        .sum::<f64>();
                    coefficient.abs() > 1e-8
                }) {
                    return None;
                }
            }
            if var == 0. {
                return None;
            }
            (
                var,
                coord + var,
                if self.cov.is_some() {
                    "coordinate_covariance_CIF_ADP"
                } else {
                    "directional_CIF_su"
                },
            )
        };
        let mut cell = 0.;
        for d in &self.changes {
            let evaluate = |mat: M| -> Option<f64> {
                let inv = mat.try_inverse()?;
                let recip = V::from_fn(|j, _| inv.row(j).norm());
                let unit = (mat * (points[1].frac - points[0].frac)).try_normalize(1e-12)?;
                let projection = |im: &crate::model::Image| {
                    let rot = mat * m.ops[im.op].rot.cast::<f64>();
                    let (transform, raw) = if joint {
                        (rot * inv, m.images[m.origin[im.site]].u)
                    } else {
                        (
                            rot * M::from_diagonal(&recip),
                            crate::model::tensor(m.atoms[im.site].aniso.unwrap()),
                        )
                    };
                    let v = transform.transpose() * unit;
                    v.dot(&(raw * v))
                };
                Some(projection(a) - projection(b))
            };
            cell += ((evaluate(self.cell + d * 0.001)? - evaluate(self.cell - d * 0.001)?) * 500.)
                .powi(2)
        }
        Some(BondSu {
            total: (structural + cell).sqrt(),
            coord: coord.sqrt(),
            adp: adp.sqrt(),
            cell: cell.sqrt(),
            cross: structural - adp - coord,
            method,
        })
    }
}
pub struct BondSu {
    pub total: f64,
    pub coord: f64,
    pub adp: f64,
    pub cell: f64,
    pub cross: f64,
    pub method: &'static str,
}
pub const CORRELATED: &str = "First-order propagation of the joint physical covariance with shared symmetry copies. Cell uncertainties use the independent crystal system modes.";
pub struct Estimate {
    pub total: Vec<f64>,
    pub site: Vec<f64>,
    pub cell: Vec<f64>,
    pub modes: usize,
}
impl Estimate {
    pub fn json(&self, keys: &[&str]) -> Value {
        let mut value = json!({});
        for (i, &key) in keys.iter().enumerate() {
            value[key] =
                json!({"su":self.total[i],"su_coordinate":self.site[i],"su_cell":self.cell[i]});
        }
        value["coordinate_modes"] = json!(self.modes);
        value
    }
}
pub const METHOD: &str = "First-order propagation from CIF s.u.s, shared parameters for periodic and symmetry copies, site-symmetry constraints and symmetry-related cell parameters. Other input errors are treated as independent.";
