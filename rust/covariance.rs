//! AriadneXL marginal covariance. Coordinates are fractional, ADPs are
//! Cartesian in the upper-triangular direct basis. Constrained, fixed and
//! unavailable parameters have distinct meanings. CIF cell errors are
//! propagated separately because the fit holds the cell fixed.
use crate::{
    basis,
    cif::Block,
    files,
    lattice::*,
    model::{Model, tensor},
    report::Report,
};
use anyhow::{Context, Result, ensure};
use serde::{Deserialize, Serialize};
use std::{
    collections::{BTreeMap, HashSet},
    sync::Arc,
};

pub const COMPONENTS: [&str; 11] = [
    "x",
    "y",
    "z",
    "occupancy",
    "U11_cart",
    "U22_cart",
    "U33_cart",
    "U12_cart",
    "U13_cart",
    "U23_cart",
    "Uiso",
];
pub const PAIRS: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)];
#[derive(Serialize, Deserialize)]
pub struct Dataset {
    pub schema: String,
    pub basis: String,
    pub cell: [f64; 6],
    pub elements: BTreeMap<String, String>,
    pub parameters: Vec<String>,
    pub values: Vec<f64>,
    #[serde(default)]
    pub unavailable: Vec<String>,
    pub lower: Vec<f64>,
}
pub struct Physical {
    pub dataset: Dataset,
    index: Vec<[Option<usize>; 11]>,
    excluded: Vec<bool>,
}
pub type Gradient = Vec<(usize, usize, f64)>;

#[inline]
fn packed(i: usize, j: usize) -> usize {
    let r = i.max(j);
    r * (r + 1) / 2 + i.min(j)
}
impl Physical {
    pub fn new(dataset: Dataset, m: &Model) -> Result<Self> {
        let d = &dataset;
        ensure!(
            d.schema == "ariadne.physical-covariance/1" && d.basis == "fractional_xyz_cartesian_U",
            "unknown covariance schema or basis"
        );
        ensure!(
            d.cell
                .iter()
                .zip(m.c.p)
                .all(|(&x, y)| x.is_finite() && (x - y).abs() <= 1e-8),
            "covariance unit cell does not match model"
        );
        let n = d.parameters.len();
        ensure!(
            n > 0
                && n <= 11 * m.atoms.len()
                && d.values.len() == n
                && d.lower.len() == n * (n + 1) / 2,
            "incorrect covariance dimensions"
        );
        ensure!(
            d.elements.len() == m.atoms.len(),
            "covariance atom count mismatch"
        );
        ensure!(
            d.lower.iter().all(|v| v.is_finite()),
            "nonfinite covariance entry"
        );
        let unavailable: HashSet<_> = d.unavailable.iter().collect();
        let mut excluded = vec![false; n];
        let mut index = vec![[None; 11]; m.atoms.len()];
        let mut sd = Vec::with_capacity(n);
        for (i, name) in d.parameters.iter().enumerate() {
            let (label, component) = name
                .rsplit_once('.')
                .context("expected atom.component covariance name")?;
            let j = COMPONENTS
                .iter()
                .position(|&k| k == component)
                .with_context(|| format!("unsupported covariance component {name}"))?;
            let site = m.atom_id(label)?;
            let x = &m.atoms[site];
            ensure!(
                index[site][j].replace(i).is_none(),
                "duplicate covariance parameter {name}"
            );
            let reference = match j {
                0..=2 => x.p[j],
                3 => x.occ,
                4..=9 => {
                    ensure!(
                        x.aniso.is_some(),
                        "covariance tensor disagrees with {label} ADP type"
                    );
                    m.images[m.origin[site]].u[PAIRS[j - 4]]
                }
                _ => {
                    ensure!(
                        x.aniso.is_none(),
                        "covariance isotropic ADP disagrees with {label}"
                    );
                    x.u.context("missing model Uiso")?
                }
            };
            let mut diff = reference - d.values[i];
            if j < 3 {
                diff -= diff.round()
            }
            ensure!(
                diff.abs() <= 1e-8,
                "covariance does not describe this model at {name}"
            );
            let diag = d.lower[packed(i, i)];
            ensure!(diag >= 0., "negative variance for {name}");
            sd.push(diag.sqrt());
            excluded[i] = unavailable.contains(name);
        }
        ensure!(
            excluded.iter().filter(|&&v| v).count() == d.unavailable.len(),
            "invalid unavailable-parameter list"
        );
        for (i, x) in m.atoms.iter().enumerate() {
            ensure!(
                d.elements.get(&x.label) == Some(&x.el),
                "covariance element mismatch at {}",
                x.label
            );
            ensure!(
                index[i][..3].iter().all(Option::is_some),
                "missing coordinate covariance at {}",
                x.label
            );
            let n_u = index[i][4..10].iter().filter(|s| s.is_some()).count();
            ensure!(
                n_u == 0 || n_u == 6,
                "incomplete Cartesian ADP covariance at {}",
                x.label
            );
        }
        // Cholesky on a scaled correlation matrix admits physically
        // singular constrained directions while rejecting negative modes.
        for i in 0..n {
            for j in 0..i {
                let max = sd[i] * sd[j];
                ensure!(
                    d.lower[packed(i, j)].abs() <= max * (1. + 1e-7),
                    "invalid covariance between {} and {}",
                    d.parameters[i],
                    d.parameters[j]
                );
            }
        }
        let active = (0..n).filter(|&i| sd[i] > 0.).collect::<Vec<_>>();
        let q = active.len();
        if q > 0 {
            // The Cholesky implementations read the lower triangle. Keep the
            // PSD test for every source and reuse the accelerated LAPACK path.
            let mut corr = nalgebra::DMatrix::<f64>::zeros(q, q);
            for (j, &v) in active.iter().enumerate() {
                corr[(j, j)] = 1. + 1e-8;
                for (i, &u) in active.iter().enumerate().skip(j + 1) {
                    corr[(i, j)] = d.lower[packed(u, v)] / (sd[u] * sd[v]);
                }
            }
            crate::joint::dense::Factor::build(corr, 0.)
                .context("physical covariance is not positive semidefinite")?;
        }
        Ok(Self {
            dataset,
            index,
            excluded,
        })
    }
    pub fn read(path: &str, m: &Model, r: &mut Report) -> Result<Arc<Self>> {
        let bytes = files::bytes(path)?;
        let d = Self::new(
            serde_json::from_slice(&bytes).context("reading physical covariance JSON")?,
            m,
        )?;
        r.info(
            "covariance",
            std::path::Path::new(path)
                .file_name()
                .unwrap_or_default()
                .to_string_lossy(),
        );
        r.count("covariance_parameters", d.dataset.parameters.len());
        r.count("covariance_unavailable", d.dataset.unavailable.len());
        Ok(Arc::new(d))
    }
    pub fn has(&self, site: usize, j: usize) -> bool {
        self.index[site][j].is_some()
    }
    /// Sparse gradients are in ASU coordinates. Combine contributions from
    /// all symmetry copies before evaluating unavailable or correlated terms.
    pub fn variance(&self, terms: &[(usize, usize, f64)]) -> Option<f64> {
        let mut v = Vec::<(usize, f64)>::with_capacity(terms.len());
        for &(site, component, x) in terms {
            if !x.is_finite() {
                return None;
            }
            if x == 0. {
                continue;
            }
            let j = self.index[site][component]?;
            v.push((j, x));
        }
        v.sort_unstable_by_key(|p| p.0);
        v.dedup_by(|a, b| {
            if a.0 == b.0 {
                b.1 += a.1;
                true
            } else {
                false
            }
        });
        v.retain(|p| p.1 != 0.);
        if v.iter().any(|&(j, _)| self.excluded[j]) {
            return None;
        }
        let mut var = 0.;
        for (k, &(i, a)) in v.iter().enumerate() {
            let mut row = self.dataset.lower[packed(i, i)] * a;
            for &(j, b) in &v[..k] {
                row += 2. * b * self.dataset.lower[packed(i, j)]
            }
            var += a * row;
        }
        var.is_finite().then_some(var.max(0.))
    }
    pub fn sigma(&self, site: usize, component: usize) -> Option<f64> {
        self.variance(&[(site, component, 1.)]).map(f64::sqrt)
    }
    fn tensor_sd(&self, site: usize, weights: [f64; 6]) -> Option<f64> {
        let g: Gradient = weights
            .into_iter()
            .enumerate()
            .map(|(k, w)| (site, k + 4, w))
            .collect();
        self.variance(&g).map(f64::sqrt)
    }
    pub fn annotate(&self, b: &mut Block, m: &Model) -> Result<()> {
        let basis = m.c.a * M::from_diagonal(&m.c.recip);
        let inv = basis
            .try_inverse()
            .context("singular Cartesian ADP basis")?;
        let jac: [M; 6] = std::array::from_fn(|j| {
            let mut unit = [0.; 6];
            unit[j] = 1.;
            inv * tensor(unit) * inv.transpose()
        });
        let put = |b: &mut Block, key: &str, row: usize, s: Option<f64>| {
            if let Some(sd) = s.filter(|&x| x > 0.) {
                let value = b.n(key, row);
                if value.is_finite() {
                    b.columns.get_mut(key).unwrap()[row] = basis::with_uncertainty(value, sd)
                }
            }
        };
        for (i, a) in m.atoms.iter().enumerate() {
            for (k, tag) in ["fract_x", "fract_y", "fract_z", "occupancy"]
                .iter()
                .enumerate()
            {
                put(b, &format!("atom_site_{tag}"), a.row, self.sigma(i, k))
            }
            let ueq = if a.aniso.is_some() {
                self.tensor_sd(i, [1. / 3., 1. / 3., 1. / 3., 0., 0., 0.])
            } else {
                self.sigma(i, 10)
            };
            put(b, "atom_site_u_iso_or_equiv", a.row, ueq);
        }
        for row in 0..b.col("atom_site_aniso_label").len() {
            let site = m.atom_id(b.row("atom_site_aniso_label", row))?;
            for (a, k) in PAIRS {
                let sd = self.tensor_sd(site, jac.map(|t| t[(a, k)]));
                put(b, &format!("atom_site_aniso_u_{}{}", a + 1, k + 1), row, sd)
            }
        }
        Ok(())
    }
}
