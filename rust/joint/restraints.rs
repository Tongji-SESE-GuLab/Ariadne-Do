//! AriadneXL geometric and displacement pseudo-observations. Derivatives
//! are analytical, including rotation of the best-fit plane and the
//! direction-dependent projection in the rigid-bond test.
use super::{
    Evaluation, Plan, State,
    links::{self, Physical, Row, accumulate, compact},
    plan::Site,
};
use crate::{covariance::PAIRS, lattice::*, model::Model};
use anyhow::{Context, Result, bail, ensure};
use nalgebra::DMatrix;
use serde_json::{Value, json};
use std::f64::consts::SQRT_2;

struct AtomRef {
    site: usize,
    op: Op,
    rot: M,
    translation: V,
    explicit: bool,
}
impl AtomRef {
    fn parse(m: &Model, a: &Value) -> Result<Self> {
        let explicit = a.is_object();
        let (label, op, t) = if explicit {
            for key in a.as_object().unwrap().keys() {
                ensure!(
                    matches!(key.as_str(), "label" | "symop" | "translation"),
                    "unknown image field {key}"
                )
            }
            let label = a["label"].as_str().context("image needs an atom label")?;
            let text = a
                .get("symop")
                .map_or(Some("x,y,z"), Value::as_str)
                .context("invalid symop")?;
            let op = Op::raw(text)?;
            ensure!(
                m.ops.contains(&Op::parse(text)?),
                "symop {text} is absent from the model"
            );
            let shift = if let Some(v) = a.get("translation") {
                let values = serde_json::from_value::<[f64; 3]>(v.clone())?;
                ensure!(
                    values.iter().all(|v| v.abs() < 1e6 && v.fract() == 0.),
                    "image translation must use three integers"
                );
                V::from(values)
            } else {
                V::zeros()
            };
            (label, op, shift)
        } else {
            (
                a.as_str()
                    .context("restraint requires atom labels or image objects")?,
                Op::identity(),
                V::zeros(),
            )
        };
        let site = m
            .atoms
            .iter()
            .position(|a| a.label == label)
            .with_context(|| format!("unknown restraint atom {label}"))?;
        let rot = m.c.a * op.rot.cast::<f64>() * m.c.inv;
        Ok(Self {
            site,
            op,
            rot,
            explicit,
            translation: t,
        })
    }
    fn image<'a>(&self, c: &Cell, d: &'a [(Site, Physical)]) -> Image<'a> {
        let (s, p) = &d[self.site];
        Image {
            frac: self.op.apply(V::from(s.xyz)) + self.translation,
            xyz: c.a * self.op.rot.cast::<f64>(),
            explicit: self.explicit,
            u: self.rot * s.tensor() * self.rot.transpose(),
            rot: self.rot,
            dp: p,
        }
    }
}
struct Image<'a> {
    frac: V,
    xyz: M,
    explicit: bool,
    u: M,
    rot: M,
    dp: &'a Physical,
}
impl Image<'_> {
    fn vector(&self, c: &Cell, b: &Self) -> V {
        let delta = b.frac - self.frac;
        if self.explicit || b.explicit {
            c.a * delta
        } else {
            c.nearest(delta).1
        }
    }
    fn position(&self, d: V, out: &mut Row) {
        let frac = self.xyz.transpose() * d;
        for i in 0..3 {
            accumulate(out, &self.dp.xyz[i], frac[i])
        }
    }
    fn tensor(&self, d: M, out: &mut Row) {
        let u = self.rot.transpose() * d * self.rot;
        for (k, &(i, j)) in PAIRS.iter().enumerate() {
            accumulate(
                out,
                &self.dp.adp[k],
                if i == j {
                    u[(i, j)]
                } else {
                    u[(i, j)] + u[(j, i)]
                },
            )
        }
    }
}
pub(super) struct Item {
    kind: String,
    refs: Vec<AtomRef>,
    sigma: f64,
    target: f64,
    pub record: Value,
}
pub(super) struct Set {
    pub items: Vec<Item>,
    pub n: usize,
    cell: Cell,
}
pub(super) struct Extra {
    pub rows: Vec<(f64, Row)>,
    pub cost: f64,
}
impl Extra {
    pub fn augment(&self, e: &mut Evaluation) {
        e.f += self.cost;
        for (r, row) in &self.rows {
            for &(j, d) in row {
                e.gradient[j] += r * d
            }
        }
    }
    pub fn normal(&self, h: &mut DMatrix<f64>) {
        for (_, row) in &self.rows {
            for &(j, v) in row {
                for &(i, u) in row {
                    h[(i, j)] += u * v;
                }
            }
        }
    }
    pub fn append(&self, jac: &mut Vec<f64>, p: usize) {
        for (_, row) in &self.rows {
            let base = jac.len();
            jac.resize(base + p, 0.);
            for &(i, x) in row {
                jac[base + i] = x
            }
        }
    }
    pub fn report(&self, set: &Set) -> Value {
        let mut start = 0;
        let results = set
            .items
            .iter()
            .map(|item| {
                let end = start + item.width();
                let z = self.rows[start..end]
                    .iter()
                    .map(|(r, _)| *r)
                    .collect::<Vec<_>>();
                start = end;
                let mut v = item.record.clone();
                v["residuals"] = json!(z);
                v["chi_squared"] = json!(z.iter().map(|x| x * x).sum::<f64>());
                v["deviations"] = json!(z.iter().map(|x| x * item.sigma).collect::<Vec<_>>());
                if matches!(item.kind.as_str(), "angle" | "distance" | "chiral_volume") {
                    v["calculated"] = json!(item.target + z[0] * item.sigma)
                }
                v
            })
            .collect::<Vec<_>>();
        json!({"rows":self.rows.len(),"chi_squared":self.cost,"items":results,
            "max_abs_z":self.rows.iter().map(|(r,_)|r.abs()).fold(0.,f64::max),"derivative_method":"analytic"})
    }
}
impl Set {
    pub fn parse(m: &Model, v: &Value) -> Result<Self> {
        let mut r = Set {
            items: vec![],
            n: 0,
            cell: m.c.clone(),
        };
        if v.is_null() {
            return Ok(r);
        }
        for d in v.as_array().context("restraints must be an array")? {
            let ty = d["type"].as_str().context("a restraint needs type")?;
            let sigma = d["sigma"]
                .as_f64()
                .context("a restraint needs an explicit sigma")?;
            ensure!(
                sigma > 0. && sigma.is_finite(),
                "nonpositive restraint sigma"
            );
            let target = if matches!(ty, "angle" | "distance" | "chiral_volume") {
                let x = d["target"].as_f64().context("missing restraint target")?;
                ensure!(
                    (x > 0. || ty == "chiral_volume")
                        && x.is_finite()
                        && (ty != "angle" || x < 180.),
                    "invalid {ty} target"
                );
                x
            } else {
                ensure!(d["target"].is_null(), "{ty} does not use target");
                0.
            };
            for key in d.as_object().unwrap().keys() {
                ensure!(
                    matches!(
                        key.as_str(),
                        "atoms" | "type" | "sigma" | "pairs" | "target"
                    ),
                    "unknown {ty} field {key}"
                )
            }
            let mut refs = Vec::new();
            if ty == "similar_distance" {
                ensure!(d.get("atoms").is_none(), "similar_distance uses pairs");
                let pairs = d["pairs"].as_array().context("missing pairs")?;
                ensure!(pairs.len() >= 2, "specify two or more pairs");
                for x in pairs {
                    let pair = x
                        .as_array()
                        .filter(|p| p.len() == 2)
                        .context("each pair must contain two atoms")?;
                    for a in pair {
                        refs.push(AtomRef::parse(m, a)?)
                    }
                }
            } else {
                ensure!(d.get("pairs").is_none(), "{ty} requires atoms");
                let a = d["atoms"].as_array().context("missing restraint atoms")?;
                let n = a.len();
                let ok = match ty {
                    "distance" | "adp_similarity" | "rigid_bond" | "enhanced_rigid_bond" => n == 2,
                    "chiral_volume" => n == 4,
                    "angle" => n == 3,
                    "adp_isotropy" => n == 1,
                    "planarity" => (4..=512).contains(&n),
                    _ => bail!("unknown restraint {ty}"),
                };
                ensure!(ok, "invalid number of atoms for {ty}");
                for v in a {
                    refs.push(AtomRef::parse(m, v)?)
                }
            }
            let item = Item {
                kind: ty.to_owned(),
                refs,
                sigma,
                target,
                record: d.clone(),
            };
            r.n += item.width();
            r.items.push(item);
        }
        ensure!(r.n <= 200_000, "chemical restraint workspace exceeded");
        Ok(r)
    }
    pub fn evaluate(&self, plan: &Plan, state: &State) -> Result<Extra> {
        let mut extra = Extra {
            rows: Vec::with_capacity(self.n),
            cost: 0.,
        };
        if self.n == 0 {
            return Ok(extra);
        }
        let sites = links::physical(plan, state);
        for (i, item) in self.items.iter().enumerate() {
            item.evaluate(&self.cell, &sites, &mut extra)
                .with_context(|| format!("{} restraint {}", item.kind, i + 1))?;
        }
        ensure!(
            extra.cost.is_finite()
                && extra
                    .rows
                    .iter()
                    .all(|(_, t)| t.iter().all(|(_, v)| v.is_finite())),
            "nonfinite restraint"
        );
        Ok(extra)
    }
}
impl Item {
    fn width(&self) -> usize {
        match self.kind.as_str() {
            "similar_distance" => self.refs.len() / 2 - 1,
            "planarity" => self.refs.len(),
            "adp_similarity" | "adp_isotropy" => 6,
            "enhanced_rigid_bond" => 3,
            _ => 1,
        }
    }
    fn evaluate(&self, c: &Cell, d: &[(Site, Physical)], out: &mut Extra) -> Result<()> {
        let s = self.refs.iter().map(|a| a.image(c, d)).collect::<Vec<_>>();
        let mut emit = |r: f64, mut row: Row| {
            let z = r / self.sigma;
            compact(&mut row);
            for e in &mut row {
                e.1 /= self.sigma
            }
            out.rows.push((z, row));
            out.cost += z * z;
        };
        let dist = |i: usize| -> Result<(f64, Row)> {
            let mut row = vec![];
            let v = s[i].vector(c, &s[i + 1]);
            let len = v.norm();
            ensure!(len > 1e-12, "zero-length bond");
            s[i].position(-v / len, &mut row);
            s[i + 1].position(v / len, &mut row);
            Ok((len, row))
        };
        match self.kind.as_str() {
            "distance" => {
                let (l, row) = dist(0)?;
                emit(l - self.target, row)
            }
            "similar_distance" => {
                let (l0, refrow) = dist(0)?;
                for i in (2..s.len()).step_by(2) {
                    let (l, mut row) = dist(i)?;
                    accumulate(&mut row, &refrow, -1.);
                    emit(l - l0, row)
                }
            }
            "angle" => {
                let a = s[1].vector(c, &s[0]);
                let b = s[1].vector(c, &s[2]);
                let (l, r) = (a.norm(), b.norm());
                ensure!(l * r > 1e-14, "coincident angle atoms");
                let (u, v) = (a / l, b / r);
                let cos = u.dot(&v).clamp(-1., 1.);
                let sin = u.cross(&v).norm();
                ensure!(sin > 1e-12, "angle derivative undefined at collinearity");
                let du = (cos * u - v) * (1f64.to_degrees() / (sin * l));
                let dv = (cos * v - u) * (1f64.to_degrees() / (sin * r));
                let mut row = vec![];
                s[0].position(du, &mut row);
                s[2].position(dv, &mut row);
                s[1].position(-du - dv, &mut row);
                emit(sin.atan2(cos).to_degrees() - self.target, row)
            }
            "planarity" => {
                let mut x = s.iter().map(|a| s[0].vector(c, a)).collect::<Vec<_>>();
                let inv = 1. / x.len() as f64;
                let center = x.iter().sum::<V>() * inv;
                for v in &mut x {
                    *v -= center
                }
                let e = x
                    .iter()
                    .map(|v| v * v.transpose())
                    .sum::<M>()
                    .symmetric_eigen();
                let k = e.eigenvalues.imin();
                let lambda = e.eigenvalues[k];
                let mut n = e.eigenvectors.column(k).into_owned();
                if n[n.iamax()] < 0. {
                    n = -n
                }
                let mut response = M::zeros();
                for j in 0..3 {
                    if j == k {
                        continue;
                    }
                    let gap = e.eigenvalues[j] - lambda;
                    ensure!(
                        gap > e.eigenvalues.max().max(1.) * 1e-14,
                        "plane normal is underdetermined"
                    );
                    let v = e.eigenvectors.column(j);
                    response += v * v.transpose() / gap;
                }
                // Differentiate the eigenvector equation for the smallest
                // eigenpair. The centered scatter matrix kills d(centroid).
                for (i, v) in x.iter().enumerate() {
                    let w = response * v;
                    let mut row = vec![];
                    for (j, t) in x.iter().enumerate() {
                        let gradient = n * (f64::from(i == j) - inv - t.dot(&w)) - w * t.dot(&n);
                        s[j].position(gradient, &mut row);
                    }
                    emit(v.dot(&n), row)
                }
            }
            "adp_similarity" | "adp_isotropy" => {
                let iso = s.len() == 1;
                let delta = s[0].u
                    - if iso {
                        M::identity() * (s[0].u.trace() / 3.)
                    } else {
                        s[1].u
                    };
                for (i, j) in PAIRS {
                    let mut g = M::zeros();
                    let factor = if i == j { 1. } else { SQRT_2 };
                    g[(i, j)] = factor;
                    if iso && i == j {
                        g -= M::identity() / 3.
                    }
                    let mut row = vec![];
                    s[0].tensor(g, &mut row);
                    if !iso {
                        s[1].tensor(-g, &mut row)
                    }
                    emit(delta[(i, j)] * factor, row)
                }
            }
            "chiral_volume" => {
                let (x, y, z) = (
                    s[0].vector(c, &s[1]),
                    s[0].vector(c, &s[2]),
                    s[0].vector(c, &s[3]),
                );
                let (dx, dy, dz) = (y.cross(&z), z.cross(&x), x.cross(&y));
                let mut row = vec![];
                s[0].position(-dx - dy - dz, &mut row);
                s[1].position(dx, &mut row);
                s[2].position(dy, &mut row);
                s[3].position(dz, &mut row);
                emit(x.dot(&dx) - self.target, row)
            }
            "enhanced_rigid_bond" => {
                let v = s[0].vector(c, &s[1]);
                let l = v.norm();
                ensure!(l > 1e-10, "coincident rigid-bond atoms");
                let n = v / l;
                let diff = s[0].u - s[1].u;
                // Isotropically weighted vector of the axial and two
                // transverse differences in a fixed Cartesian frame.
                for e in M::identity().column_iter() {
                    let w = diff * e;
                    let d = (w - n * n.dot(&w)) / l;
                    let q = e * n.transpose();
                    let mut row = vec![];
                    s[0].position(-d, &mut row);
                    s[1].position(d, &mut row);
                    s[0].tensor(q, &mut row);
                    s[1].tensor(-q, &mut row);
                    emit(n.dot(&w), row)
                }
            }
            "rigid_bond" => {
                let v = s[0].vector(c, &s[1]);
                let l = v.norm();
                ensure!(l > 1e-10, "coincident rigid-bond atoms");
                let n = v / l;
                let f = (s[0].u - s[1].u) * n;
                let value = f.dot(&n);
                let gradient = (f - n * value) * (2. / l);
                let mut row = vec![];
                let g = n * n.transpose();
                s[0].tensor(g, &mut row);
                s[1].tensor(-g, &mut row);
                s[0].position(-gradient, &mut row);
                s[1].position(gradient, &mut row);
                emit(value, row)
            }
            _ => unreachable!(),
        }
        Ok(())
    }
}
