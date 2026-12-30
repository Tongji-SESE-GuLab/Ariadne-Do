//! Site-stabilizer constraints. Use a Reynolds average for each orbit and
//! independent columns of the invariant subspace as parameter directions.
//! Because all operations are summed, the derivative of the sum is already
//! invariant under this group. Its selected columns differentiate P e_j
//! exactly, including the factor of two in off-diagonal U derivatives.
use super::plan::Site;
use crate::{covariance::PAIRS, lattice::*, model::Model};
use anyhow::{Result, ensure};
use serde_json::{Value, json};

pub(super) struct Projection {
    pub xyz: V,
    pub order: usize,
    pub pos: Vec<(usize, V)>,
    pub adps: Vec<(usize, M)>,
    pub u0: M,
    pub min: f64,
    pub max: f64,
    pub correction: f64,
    pub tensor_correction: f64,
}

fn independent<const N: usize>(basis: &mut Vec<[f64; N]>, mut x: [f64; N]) -> bool {
    for v in basis.iter() {
        let dot = x.iter().zip(v).map(|(a, b)| a * b).sum::<f64>();
        for (a, b) in x.iter_mut().zip(v) {
            *a -= dot * b
        }
    }
    let norm = x.iter().map(|z| z * z).sum::<f64>().sqrt();
    if norm < 1e-9 {
        return false;
    }
    basis.push(x.map(|z| z / norm));
    true
}

/// Removing a basis for the common translational freedom works for both
/// conventional polar axes and oblique choices such as rhombohedral R.
pub(super) fn origin(ops: &[Op]) -> M {
    ops.iter().map(|op| op.rot.cast::<f64>()).sum::<M>() / ops.len() as f64
}
pub(super) fn directions(p: M, gauge: M) -> Vec<(usize, V)> {
    let mut basis = Vec::new();
    for v in gauge.column_iter() {
        independent(&mut basis, v.into_owned().into());
    }
    p.column_iter()
        .enumerate()
        .filter_map(|(j, col)| {
            let d = col.into_owned();
            independent(&mut basis, d.into()).then_some((j, d))
        })
        .collect()
}
impl Projection {
    pub fn new(m: &Model, i: usize, free: bool, gauge: M, min: f64, max: f64) -> Result<Self> {
        let a = &m.atoms[i];
        let mut rotations = vec![];
        let mut fix = V::zeros();
        let mut p = M::zeros();
        for op in &m.ops {
            let delta = op.apply(a.p) - a.p;
            if !m.c.near(delta, 0.002) {
                continue;
            }
            let r = op.rot.cast::<f64>();
            p += r;
            let (s, _, _) = m.c.nearest(delta);
            fix += delta + vec(s);
            rotations.push(m.c.a * r * m.c.inv);
        }
        let order = rotations.len();
        ensure!(
            order > 1 && a.mult * order == m.ops.len(),
            "ambiguous site stabilizer at {}",
            a.label
        );
        let n = order as f64;
        p /= n;
        let xyz = a.p + fix / n;
        let correction = (m.c.a * (xyz - a.p)).norm();
        ensure!(
            (p * p - p).norm() < 1e-9
                && m.ops
                    .iter()
                    .filter(|op| m.c.near(op.apply(xyz) - xyz, 1e-7))
                    .count()
                    == order,
            "inconsistent site stabilizer at {}",
            a.label
        );
        let pos = if free { directions(p, gauge) } else { vec![] };
        let project = |u: M| {
            let v = rotations.iter().map(|r| r * u * r.transpose()).sum::<M>() / n;
            ((v + v.transpose()) * 0.5).map(|x| if x.abs() < 1e-15 { 0. } else { x })
        };
        let before = m.images[m.origin[i]].u;
        let u0 = if a.aniso.is_some() {
            project(before)
        } else {
            before
        };
        let tensor_correction = (u0 - before).norm();
        let mut adps = Vec::new();
        let mut basis = Vec::new();
        if a.aniso.is_some() {
            for (j, (k, l)) in PAIRS.into_iter().enumerate() {
                let mut e = M::zeros();
                e[(k, l)] = 1.;
                e[(l, k)] = 1.;
                let b = project(e);
                if independent(&mut basis, PAIRS.map(|ij| b[ij])) {
                    adps.push((j, b))
                }
            }
            ensure!(!adps.is_empty(), "no invariant U tensor at {}", a.label);
        }
        Ok(Self {
            xyz,
            order,
            pos,
            adps,
            u0,
            min,
            max,
            correction,
            tensor_correction,
        })
    }
    pub fn update(&self, s: &mut Site, x: &[f64]) -> Option<()> {
        if s.pos >= 0 {
            let mut point = self.xyz;
            for ((_, v), &t) in self.pos.iter().zip(&x[s.pos as usize..]) {
                point += v * t
            }
            s.xyz = point.into()
        }
        if s.adp >= 0 {
            let values = &x[s.adp as usize..];
            if s.iso != 0 {
                s.l[..3].fill((0.5 * values[0]).exp())
            } else {
                let mut u = self.u0;
                for ((_, d), &t) in self.adps.iter().zip(values) {
                    u += d * t
                }
                if !u.iter().all(|v| v.is_finite()) {
                    return None;
                }
                let ev = u.symmetric_eigen().eigenvalues;
                if ev.min() < self.min - 1e-12 || ev.max() > self.max + 1e-12 {
                    return None;
                }
                let l = u.cholesky()?.l();
                s.l = [
                    l[(0, 0)],
                    l[(1, 1)],
                    l[(2, 2)],
                    l[(1, 0)],
                    l[(2, 0)],
                    l[(2, 1)],
                ]
            }
        }
        if s.occupancy >= 0 {
            s.occ = x[s.occupancy as usize]
        }
        Some(())
    }
    pub fn describe(&self, label: &str, site: &Site, nsym: usize) -> Value {
        json!({"atom":label,"stabilizer_order":self.order,"multiplicity":nsym/self.order,
            "coordinate_correction_A":self.correction,"tensor_correction_A2":self.tensor_correction,
            "xyz_modes":self.pos.iter().map(|(_,d)|d.as_slice()).collect::<Vec<_>>(),
            "adp_modes":if site.adp<0{0}else if site.iso!=0{1}else{self.adps.len()},
            "U_cartesian_basis":self.adps.iter().map(|(_,d)|rows(*d)).collect::<Vec<_>>()})
    }
}
