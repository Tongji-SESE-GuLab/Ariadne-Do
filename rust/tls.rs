//! Small-motion Schomaker–Trueblood translation/libration/screw model.
//! S is E[t omega^T]. Its trace does not affect the observable U tensors.
//! Fit six independent components per site with a column-scaled least squares
//! solve. A rank-deficient set cannot yield a unique 20-parameter model.
use crate::{
    cif::Block,
    geometry,
    graph::Graph,
    lattice::*,
    model::{Model, tensor},
    options::Args,
    report::Report,
};
use anyhow::{Context, Result, ensure};
use nalgebra::{DMatrix, DVector};
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};

const COMPONENTS: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)];
const TERMS: [&str; 20] = [
    "T11", "T22", "T33", "T12", "T13", "T23", "L11", "L22", "L33", "L12", "L13", "L23", "S11",
    "S22", "S12", "S13", "S21", "S23", "S31", "S32",
];

#[derive(Clone, Copy, Default)]
struct Tls {
    t: M,
    l: M,
    s: M,
}
impl Tls {
    fn new(p: &[f64]) -> Self {
        let t = tensor(p[0..6].try_into().unwrap());
        let l = tensor(p[6..12].try_into().unwrap());
        let s = M::new(
            p[12],
            p[14],
            p[15],
            p[16],
            p[13],
            p[17],
            p[18],
            p[19],
            -p[12] - p[13],
        );
        Self { t, l, s }
    }
    fn u(&self, p: V) -> M {
        let a = M::new(0., p.z, -p.y, -p.z, 0., p.x, p.y, -p.x, 0.);
        self.t + a * self.l * a.transpose() + self.s * a.transpose() + a * self.s.transpose()
    }
    fn correction(&self, delta: V) -> f64 {
        let unit = delta.normalize();
        0.5 * delta.norm() * (self.l.trace() - unit.dot(&(self.l * unit)))
    }
}
fn principal(x: M, angle: bool) -> Value {
    let e = x.symmetric_eigen();
    let mut ii = [0, 1, 2];
    ii.sort_by(|&a, &b| e.eigenvalues[b].total_cmp(&e.eigenvalues[a]));
    let axes=ii.map(|i|{
        let mut unit=e.eigenvectors.column(i).into_owned();
        if unit[unit.iamax()]<0.{unit= -unit}
        let lambda=e.eigenvalues[i];
        json!({"axis":unit.as_slice(),"eigenvalue":lambda,"rms":(lambda>=0.).then(||if angle{lambda.sqrt().to_degrees()}else{lambda.sqrt()})})
    });
    json!({"axes":axes,"rms_unit":if angle{"degree"}else{"angstrom"},"semidefinite":e.eigenvalues.min()>=-1e-10})
}
#[derive(Clone)]
struct Observation {
    label: String,
    position: V,
    u: M,
    to_cif: M,
    su: [f64; 6],
    site: usize,
}
struct Fit {
    parameters: Tls,
    origin: V,
    summary: Value,
    predictions: Vec<Value>,
    rms: f64,
    relative: f64,
}
fn fit(data: &[Observation], weighted: bool) -> Result<Fit> {
    let n = data.len();
    ensure!(
        (4..=10000).contains(&n),
        "TLS requires 4–10000 anisotropic sites, received {n}"
    );
    let origin = data.iter().map(|o| o.position).sum::<V>() / n as f64;
    let bases: [Tls; 20] = std::array::from_fn(|k| {
        let mut p = [0.; 20];
        p[k] = 1.;
        Tls::new(&p)
    });
    let mut design = DMatrix::<f64>::zeros(6 * n, 20);
    let mut y = DVector::<f64>::zeros(6 * n);
    for (k, o) in data.iter().enumerate() {
        let p = o.position - origin;
        let to_fit = |u: M| {
            if weighted {
                o.to_cif * u * o.to_cif.transpose()
            } else {
                u
            }
        };
        let observed = to_fit(o.u);
        let u = bases.map(|t| to_fit(t.u(p)));
        for (l, &(i, j)) in COMPONENTS.iter().enumerate() {
            let w = if weighted {
                ensure!(
                    o.su[l] > 0. && o.su[l].is_finite(),
                    "missing positive s.u. for {} U{}{}, use --tls-weights uniform",
                    o.label,
                    i + 1,
                    j + 1
                );
                o.su[l].recip()
            } else if i == j {
                1.
            } else {
                2_f64.sqrt()
            };
            let row = 6 * k + l;
            y[row] = w * observed[(i, j)];
            for col in 0..20 {
                design[(row, col)] = w * u[col][(i, j)]
            }
        }
    }
    let mut scale = DVector::zeros(20);
    for (i, mut col) in design.column_iter_mut().enumerate() {
        scale[i] = col.norm().max(1e-14);
        col /= scale[i];
    }
    let svd = design.svd(true, true);
    let d = &svd.singular_values;
    let eps = d[0] * 1e-10;
    let rank = d.iter().filter(|&&v| v > eps).count();
    ensure!(
        rank == 20,
        "TLS design rank {rank}/20. Select more spatially independent sites"
    );
    let beta = svd
        .solve(&y, eps)
        .map_err(anyhow::Error::msg)?
        .component_div(&scale);
    let parameters = Tls::new(beta.as_slice());
    let mut zz = 0.;
    let mut residual = 0.;
    let mut total = 0.;
    let mut predictions = Vec::new();
    for o in data {
        let predicted = parameters.u(o.position - origin);
        let diff = o.u - predicted;
        let mut q = diff.norm_squared();
        if weighted {
            let transformed = o.to_cif * diff * o.to_cif.transpose();
            q = COMPONENTS
                .iter()
                .zip(o.su)
                .map(|(ij, s)| (transformed[*ij] / s).powi(2))
                .sum()
        }
        zz += q;
        residual += diff.norm_squared();
        total += o.u.norm_squared();
        predictions.push(json!({"atom":o.label,"position_A":o.position.as_slice(),"U_observed_A2":rows(o.u),"U_TLS_A2":rows(predicted),
            "U_residual_A2":rows(diff),"residual_norm_A2":diff.norm(),"Ueq_observed_A2":o.u.trace()/3.,"Ueq_TLS_A2":predicted.trace()/3.,
            "minimum_predicted_U_A2":predicted.symmetric_eigen().eigenvalues.min()}));
    }
    let df = 6 * n - 20;
    let v_t = svd.v_t.as_ref().unwrap();
    let estimates=(0..20).map(|i|{
        let variance=(0..20).map(|j|(v_t[(j,i)]/d[j]).powi(2)).sum::<f64>()*zz/df as f64;
        json!({"parameter":TERMS[i],"value":beta[i],"conditional_su":variance.max(0.).sqrt()/scale[i]})
    }).collect::<Vec<_>>();
    let rms = (residual / (n * 9) as f64).sqrt();
    let relative = (residual / total).sqrt();
    let summary = json!({"atoms":n,"origin_A":origin.as_slice(),"rank":rank,"dof":df,"scaled_condition":d[0]/d[19],
        "weights":if weighted{"CIF component s.u., independent"}else{"Cartesian Frobenius norm"},
        "parameters":estimates,"T_A2":rows(parameters.t),"L_rad2":rows(parameters.l),"S_A_rad":rows(parameters.s),
        "S_convention":"E[t omega^T], trace = 0","translation":principal(parameters.t,false),"libration":principal(parameters.l,true),
        "weighted_residual_sum":zz,"rms_A2":rms,"relative_residual":relative});
    Ok(Fit {
        parameters,
        origin,
        summary,
        predictions,
        rms,
        relative,
    })
}

fn observation(m: &Model, im: usize, p: V, label: String) -> Result<Observation> {
    let atom = m.atom(im);
    ensure!(atom.aniso.is_some(), "{label} has no anisotropic tensor");
    let x = &m.images[im];
    Ok(Observation {
        label,
        position: p,
        u: x.u,
        to_cif: x
            .transform
            .try_inverse()
            .context("singular tensor transform")?,
        su: atom.err,
        site: x.site,
    })
}
fn explicit(m: &Model, b: &Block, a: &Args) -> Result<Vec<Observation>> {
    let labels = a.labels()?;
    let mut result = Vec::new();
    let mut known = BTreeSet::new();
    for label in labels {
        let id = m.atom_id(label.split('@').next().unwrap())?;
        ensure!(
            known.insert(id),
            "an asymmetric site may only enter a TLS fit once"
        );
        let p = geometry::points(m, b, &[label])?[0];
        let (start, end) = (
            m.origin[id],
            m.origin.get(id + 1).copied().unwrap_or(m.images.len()),
        );
        let im = (start..end)
            .find(|&i| m.c.near(m.images[i].p - m.c.inv * p, 1e-4))
            .context("selected image absent")?;
        result.push(observation(m, im, p, label.into())?)
    }
    Ok(result)
}
fn automatic(m: &Model, g: &Graph) -> Result<Vec<Vec<Observation>>> {
    let mut groups = BTreeMap::<usize, Vec<Observation>>::new();
    // The independent parameters of a symmetry-generated site enter once.
    let mut assigned = BTreeSet::new();
    for (im, x) in m.images.iter().enumerate() {
        let atom = m.atom(im);
        let k = g.component[im];
        if atom.h() || atom.aniso.is_none() || atom.occ < 0.999 || !g.basis[k].is_empty() {
            continue;
        }
        if !assigned.insert((k, x.site)) {
            continue;
        }
        let p = m.c.a * (x.p + vec(g.offset[im]));
        groups
            .entry(k)
            .or_default()
            .push(observation(m, im, p, atom.label.clone())?)
    }
    let mut seen = BTreeSet::new();
    let mut eligible = groups
        .into_values()
        .filter(|group| {
            group.len() >= 4 && seen.insert(group.iter().map(|o| o.site).collect::<Vec<_>>())
        })
        .collect::<Vec<_>>();
    if eligible.is_empty() {
        let fallback = m
            .origin
            .iter()
            .filter_map(|&im| {
                let x = m.atom(im);
                (!x.h() && x.aniso.is_some() && x.occ >= 0.999)
                    .then(|| observation(m, im, m.c.a * x.p, x.label.clone()))
            })
            .collect::<Result<Vec<_>>>()?;
        if fallback.len() >= 4 {
            eligible.push(fallback)
        }
    }
    Ok(eligible)
}

pub fn run(m: &Model, b: &Block, a: &Args, r: &mut Report) -> Result<()> {
    let g = Graph::configured(m, b, a, r)?;
    let explicit_selection = a.atoms.is_some();
    let groups = if explicit_selection {
        vec![explicit(m, b, a)?]
    } else {
        automatic(m, &g)?
    };
    ensure!(
        !groups.is_empty(),
        "provide a rigid group with at least 4 independent anisotropic sites"
    );
    let mut models = Vec::new();
    let mut sites = Vec::new();
    let mut corrections = Vec::new();
    let mut skipped = Vec::new();
    for group in groups {
        let fit = match fit(&group, a.tls_weights == "su") {
            Ok(x) => x,
            Err(e) if !explicit_selection => {
                skipped.push(format!("{}: {e}", group[0].label));
                continue;
            }
            Err(e) => return Err(e),
        };
        let number = models.len() + 1;
        let name = group.iter().map(|o| o.label.as_str()).collect::<Vec<_>>();
        let mut summary = fit.summary;
        summary["group"] = json!(number);
        summary["selection"] = json!(name);
        summary["origin_fractional"] = json!((m.c.inv * fit.origin).as_slice());
        let periodic = group
            .iter()
            .any(|o| !g.basis[g.component[m.origin[o.site]]].is_empty());
        summary["selection_type"] = json!(if explicit_selection {
            "specified"
        } else if periodic {
            "ASU, periodic network"
        } else {
            "finite sites"
        });
        if periodic && !explicit_selection {
            r.note("Network ASU fit. Use --atoms to select a single rigid fragment for local interpretation.")
        }
        if fit.parameters.l.symmetric_eigen().eigenvalues.min() < -1e-10
            || fit.parameters.t.symmetric_eigen().eigenvalues.min() < -1e-10
        {
            r.note(format!("TLS group {number} has a negative translation or libration eigenvalue. Inspect residuals and fragment membership."))
        }
        if number == 1 {
            r.metric("TLS_rms_A2", fit.rms);
            r.metric("TLS_relative_residual", fit.relative)
        }
        for mut row in fit.predictions {
            row["group"] = json!(number);
            sites.push(row)
        }
        let ids = group
            .iter()
            .enumerate()
            .map(|(i, x)| (x.site, i))
            .collect::<BTreeMap<_, _>>();
        let mut paired = BTreeSet::new();
        for (i, o) in group.iter().enumerate() {
            for edge in &g.adj[m.origin[o.site]] {
                let Some(&j) = ids.get(&m.images[edge.to].site) else {
                    continue;
                };
                if j <= i || paired.contains(&(i, j)) {
                    continue;
                }
                let delta = group[j].position - o.position;
                if (delta.norm() - edge.d).abs() > 1e-4 {
                    continue;
                }
                paired.insert((i, j));
                let shift = fit.parameters.correction(delta);
                corrections.push(json!({"group":number,"a":o.label,"b":group[j].label,"observed_A":edge.d,
                    "libration_correction_A":shift,"corrected_A":edge.d+shift,"positive_semidefinite_L":summary["libration"]["semidefinite"]}))
            }
        }
        models.push(summary)
    }
    ensure!(
        !models.is_empty(),
        "no full-rank TLS model. {}",
        skipped.join(" | ")
    );
    for msg in skipped {
        r.note(msg)
    }
    r.count("TLS_groups", models.len());
    r.count("TLS_sites", sites.len());
    r.put("tls", models);
    r.put("tls_sites", sites);
    r.put("tls_bonds", corrections);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn exact_inversion() {
        let mut q = [0.; 20];
        for (j, v) in q.iter_mut().enumerate() {
            *v = ((j + 1) as f64).cos() * 0.0003
        }
        q[..3].copy_from_slice(&[0.031, 0.034, 0.028]);
        q[6..9].copy_from_slice(&[0.006, 0.003, 0.001]);
        let t = Tls::new(&q);
        let mut data = Vec::new();
        for p in [
            V::x(),
            V::y(),
            V::z(),
            V::new(1., 2., 3.),
            V::new(-1., 2., 1.),
        ] {
            for v in [p, -p] {
                data.push(Observation {
                    label: "X".into(),
                    u: t.u(v),
                    position: v,
                    to_cif: M::identity(),
                    su: [0.001; 6],
                    site: data.len(),
                })
            }
        }
        for weight in [false, true] {
            let f = fit(&data, weight).unwrap();
            assert!(f.rms < 1e-11);
            assert!(
                (f.parameters.t - t.t).norm()
                    + (f.parameters.l - t.l).norm()
                    + (f.parameters.s - t.s).norm()
                    < 1e-10
            );
            assert!((f.parameters.correction(2. * V::x()) - 0.004).abs() < 1e-10);
        }
        for o in &mut data {
            o.position.z = 0.;
            o.position.y = 0.
        }
        assert!(fit(&data, false).is_err())
    }
}
