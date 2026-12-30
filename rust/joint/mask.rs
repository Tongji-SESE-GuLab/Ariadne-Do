//! Partial structure factors are coherent complex amplitudes added before
//! squaring in each twin domain. A fixed mask is folded into the immutable
//! part of the plan. Variable masks add at most two global Jacobian columns.
use super::plan::{ABSENT, Params};
use crate::{cif::Block, diffraction::SolventTerms, lattice::*, model::Model};
use anyhow::{Result, ensure};
use serde_json::{Value, json};

#[derive(Clone, Copy, PartialEq, Debug)]
#[repr(C)]
pub(super) struct Entry {
    pub z: [f64; 2],
    pub argument: f64,
}
pub(super) struct ModelTerms {
    pub col: i32,
    pub n: usize,
    pub initial: [f64; 2],
    pub table: Vec<Entry>,
    pub evidence: Value,
}
impl ModelTerms {
    pub fn prepare(
        b: &Block,
        m: &Model,
        params: &mut Params,
        indices: &[H],
        active: &[bool],
    ) -> Result<Self> {
        let mut out = Self {
            col: ABSENT,
            n: 0,
            initial: [1., 0.],
            table: Vec::new(),
            evidence: Value::Null,
        };
        if b.embedded("fab").is_empty() {
            return Ok(out);
        }
        let t = SolventTerms::read(b, m)?;
        out.initial = [t.scale, t.displacement];
        out.n = t.fitted;
        let mut missing = Vec::new();
        let mut used = 0;
        for (&h, &work) in indices.iter().zip(active) {
            let z = t.bare(m, h);
            if z.is_some() {
                used += 1
            } else if work && !extinct(&m.ops, h) {
                missing.push(h)
            }
            let v = z.unwrap_or_default();
            let argument = -2. * std::f64::consts::PI.powi(2) * m.c.q(h).norm_squared();
            ensure!(
                argument * t.displacement < 500.,
                "partial-factor damping overflows"
            );
            out.table.push(Entry {
                z: [v.re, v.im],
                argument,
            });
        }
        ensure!(used > 0, "no matching FAB reflection in this setting");
        out.evidence = json!({"table_orbits":t.count(),"friedel_symmetry":t.friedel,"unique_hkl":indices.len(),
            "matched":used,"missing_work":missing.len(),"missing_examples":&missing[..missing.len().min(16)],
            "initial_scale":t.scale,"initial_U_A2":t.displacement,"free_parameters":t.fitted,
            "model":"Fmodel + k exp(-2 pi^2 U |q|^2) (A + iB), before summing domain intensities"});
        if out.n > 0 {
            out.col = params.add("solvent.scale".into(), t.scale, 0., f64::INFINITY)?;
            if out.n > 1 {
                params.add("solvent.U".into(), t.displacement, 0., f64::INFINITY)?;
            }
        }
        Ok(out)
    }
    pub fn parameters(&self, x: &[f64]) -> [f64; 2] {
        let mut out = self.initial;
        if self.col >= 0 {
            out[..self.n].copy_from_slice(&x[self.col as usize..self.col as usize + self.n])
        }
        out
    }
    pub fn apply(&self, values: [f64; 2], f: &mut [[f64; 2]]) {
        if self.table.is_empty() {
            return;
        }
        for (v, e) in f.iter_mut().zip(&self.table) {
            let k = values[0] * (values[1] * e.argument).exp();
            v[0] += k * e.z[0];
            v[1] += k * e.z[1]
        }
    }
    #[inline]
    pub fn add(&self, j: usize, f: [f64; 2], values: [f64; 2], k: f64, row: &mut [f64]) {
        if self.col >= 0 {
            let e = self.table[j];
            let d = 2. * k * (values[1] * e.argument).exp() * (e.z[0] * f[0] + e.z[1] * f[1]);
            row[self.col as usize] += d;
            if self.n == 2 {
                row[self.col as usize + 1] += values[0] * e.argument * d
            }
        }
    }
}
