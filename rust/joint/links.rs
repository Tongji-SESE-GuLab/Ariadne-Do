//! Exact constraints are coordinate maps. The same sparse chain rule maps
//! diffraction, chemical pseudo-observations and Cartesian covariance.
use super::{
    plan::{Params, Plan, Site, State},
    special::Projection,
};
use crate::{covariance::PAIRS, lattice::*, model::Model};
use anyhow::{Context, Result, bail, ensure};
use serde_json::Value;
use std::collections::{BTreeMap, HashMap, HashSet};

pub(super) type Row = Vec<(usize, f64)>;
pub(super) fn compact(row: &mut Row) {
    row.sort_unstable_by_key(|a| a.0);
    let mut n = 0;
    for i in 0..row.len() {
        let (j, v) = row[i];
        if n > 0 && row[n - 1].0 == j {
            row[n - 1].1 += v
        } else {
            row[n] = (j, v);
            n += 1
        }
    }
    row.truncate(n);
    row.retain(|item| item.1 != 0.);
}
pub(super) fn accumulate(dst: &mut Row, src: &[(usize, f64)], a: f64) {
    if a != 0. {
        dst.extend(src.iter().map(|&(i, x)| (i, x * a)))
    }
}
#[derive(Clone, Debug)]
pub(super) struct Tangent {
    pub rows: Vec<Row>,
}
impl Tangent {
    pub fn add(&self, raw: &[f64], gradient: &mut [f64]) {
        debug_assert_eq!(raw.len(), self.rows.len());
        for (row, &x) in self.rows.iter().zip(raw) {
            for &(i, v) in row {
                gradient[i] += x * v
            }
        }
    }
}
#[derive(Default)]
pub(super) struct Physical {
    pub xyz: [Row; 3],
    pub occupancy: Row,
    pub adp: [Row; 6],
}
impl Physical {
    pub fn from_site(s: &Site, sym: Option<&Projection>, tangent: Option<&Tangent>) -> Self {
        let mut p = Self::default();
        let push = |row: &mut Row, j: usize, x: f64| {
            if x == 0. {
                return;
            }
            if let Some(t) = tangent {
                accumulate(row, &t.rows[j], x)
            } else {
                row.push((j, x))
            }
        };
        for (j, d) in pos_modes(s, sym) {
            for k in 0..3 {
                push(&mut p.xyz[k], j, d[k]);
            }
        }
        if s.occupancy >= 0 {
            push(&mut p.occupancy, s.occupancy as usize, 1.)
        }
        for (j, d) in u_modes(s, sym) {
            for (i, ab) in PAIRS.iter().enumerate() {
                push(&mut p.adp[i], j, d[*ab]);
            }
        }
        for row in p.xyz.iter_mut().chain(&mut p.adp).chain([&mut p.occupancy]) {
            compact(row)
        }
        p
    }
}
pub(super) fn physical(plan: &Plan, st: &State) -> Vec<(Site, Physical)> {
    let mut sites = plan.sites.clone();
    for (&i, &s) in plan.active.iter().zip(&st.sites) {
        sites[i] = s;
    }
    sites
        .into_iter()
        .enumerate()
        .map(|(i, s)| {
            (
                s,
                Physical::from_site(&s, plan.projections[i].as_ref(), st.tangent.as_ref()),
            )
        })
        .collect()
}
fn pos_modes(s: &Site, sym: Option<&Projection>) -> Vec<(usize, V)> {
    if s.pos < 0 {
        return Vec::new();
    }
    let base = s.pos as usize;
    if let Some(q) = sym {
        return q
            .pos
            .iter()
            .enumerate()
            .map(|(j, (_, v))| (base + j, *v))
            .collect();
    }
    (0..3)
        .filter(|&j| s.mask & (1 << j) != 0)
        .enumerate()
        .map(|(j, k)| (base + j, M::identity().column(k).into_owned()))
        .collect()
}
fn u_modes(s: &Site, sym: Option<&Projection>) -> Vec<(usize, M)> {
    if s.adp < 0 {
        return Vec::new();
    }
    let base = s.adp as usize;
    if s.iso != 0 {
        return vec![(base, M::identity() * (s.l[0] * s.l[0]))];
    }
    if let Some(q) = sym {
        return q
            .adps
            .iter()
            .enumerate()
            .map(|(j, (_, v))| (base + j, *v))
            .collect();
    }
    let [a, b, c, d, e, f] = s.l;
    let l = M::new(a, 0., 0., d, b, 0., e, f, c);
    [(0, 0), (1, 1), (2, 2), (1, 0), (2, 0), (2, 1)]
        .into_iter()
        .enumerate()
        .map(|(k, (r, col))| {
            let mut dl = M::zeros();
            dl[(r, col)] = if k < 3 { s.l[k] } else { 1. };
            let v = dl * l.transpose();
            (base + k, v + v.transpose())
        })
        .collect()
}

struct Simplex {
    raw: Vec<usize>,
    start: usize,
    total: f64,
}
struct Ratio {
    parent: usize,
    child: usize,
    factor: f64,
}
struct SharedTensor {
    members: Vec<usize>,
    basis: Vec<M>,
    first: usize,
    initial: M,
}
pub(super) struct Links {
    init: Vec<f64>,
    pub inputs: Vec<Row>,
    rotors: Vec<Rotor>,
    rigid: Vec<Rigid>,
    radial: Vec<Radial>,
    nested: Vec<(usize, usize)>,
    sums: Vec<Simplex>,
    ratios: Vec<Ratio>,
    shared: Vec<SharedTensor>,
    min: f64,
    max: f64,
}
#[derive(Default)]
pub(super) struct Parsed {
    factors: Vec<(Vec<usize>, Vec<f64>, f64)>,
    rotors: Vec<Rotor>,
    rigid: Vec<Rigid>,
    radial: Vec<Radial>,
    nested: Vec<(usize, usize)>,
    pub ride: HashSet<usize>,
    pub ratio: HashSet<usize>,
    xyz: Vec<Vec<usize>>,
    adp: Vec<Vec<usize>>,
    occ: Vec<Vec<usize>>,
    sums: Vec<(Vec<usize>, f64)>,
    parents: Vec<(usize, usize, bool, Option<f64>)>,
}
fn merge_sets(groups: Vec<Vec<usize>>, n: usize) -> Vec<Vec<usize>> {
    let mut roots = (0..n).collect::<Vec<_>>();
    fn find(parent: &mut [usize], mut j: usize) -> usize {
        while parent[j] != j {
            parent[j] = parent[parent[j]];
            j = parent[j]
        }
        j
    }
    for g in groups {
        let k = find(&mut roots, g[0]);
        for &i in &g[1..] {
            let z = find(&mut roots, i);
            roots[z] = k
        }
    }
    let mut sets = BTreeMap::<usize, Vec<usize>>::new();
    for j in 0..n {
        sets.entry(find(&mut roots, j)).or_default().push(j);
    }
    sets.into_values().filter(|g| g.len() > 1).collect()
}
impl Parsed {
    pub(super) fn parse(m: &Model, v: &Value) -> Result<Self> {
        let mut p = Self::default();
        if v.is_null() {
            return Ok(p);
        }
        let index = m
            .atoms
            .iter()
            .enumerate()
            .map(|(i, a)| (a.label.as_str(), i))
            .collect::<HashMap<_, _>>();
        let mut sums = HashSet::new();
        for item in v.as_array().context("constraints must be an array")? {
            let ty = item["type"]
                .as_str()
                .context("constraint type is required")?;
            let g = item["atoms"]
                .as_array()
                .context("constraint needs atoms")?
                .iter()
                .map(|a| {
                    let label = a.as_str().context("exact constraints expect atom labels")?;
                    index
                        .get(label)
                        .copied()
                        .with_context(|| format!("unknown constraint atom {label}"))
                })
                .collect::<Result<Vec<_>>>()?;
            ensure!(
                (g.len() >= 2 || ty == "occupancy_variable" && !g.is_empty())
                    && g.iter().copied().collect::<HashSet<_>>().len() == g.len(),
                "constraint needs at least two distinct labels"
            );
            for k in item.as_object().unwrap().keys() {
                ensure!(
                    matches!(k.as_str(), "type" | "atoms")
                        || k == "target" && ty == "occupancy_sum"
                        || k == "factor" && matches!(ty, "uiso_ratio" | "riding" | "rotor")
                        || k == "axis" && matches!(ty, "rotor" | "rotor_xyz")
                        || k == "refine_distance"
                            && matches!(ty, "riding" | "riding_xyz" | "rotor" | "rotor_xyz")
                            && item[k].is_boolean()
                        || k == "refine_size" && ty == "rigid_body" && item[k].is_boolean()
                        || matches!(k.as_str(), "factors" | "fraction")
                            && ty == "occupancy_variable",
                    "unexpected {ty} constraint field {k}"
                )
            }
            match ty {
                "equal_xyz" => p.xyz.push(g),
                "equal_adp" => p.adp.push(g),
                "equal_occupancy" => p.occ.push(g),
                "occupancy_sum" => {
                    let t = item
                        .get("target")
                        .map_or(Some(1.), Value::as_f64)
                        .context("invalid occupancy sum")?;
                    ensure!(
                        t > 0. && t <= 1. && g.len() <= 512,
                        "occupancy sum requires target in (0,1] and up to 512 sites"
                    );
                    for &i in &g {
                        ensure!(sums.insert(i), "occupancy_sum groups overlap")
                    }
                    p.sums.push((g, t))
                }
                "occupancy_variable" => {
                    let factors = serde_json::from_value::<Vec<f64>>(item["factors"].clone())?;
                    let fraction = item["fraction"]
                        .as_f64()
                        .context("missing occupancy variable fraction")?;
                    ensure!(
                        (0.0..=1.).contains(&fraction)
                            && factors.len() == g.len()
                            && factors.iter().all(|v| v.abs() > 0. && v.abs() <= 1.),
                        "invalid occupancy variable or factors"
                    );
                    for &i in &g {
                        ensure!(sums.insert(i), "incompatible occupancy couplings")
                    }
                    p.factors.push((g, factors, fraction));
                }
                "riding" | "riding_xyz" | "uiso_ratio" | "rotor" | "rotor_xyz" | "rigid_body" => {
                    if ty == "rigid_body" {
                        p.rigid
                            .push(Rigid::new(m, &g, item["refine_size"] == true)?)
                    }
                    if matches!(ty, "rotor" | "rotor_xyz") {
                        p.rotors.push(Rotor::new(m, &g, &item["axis"])?)
                    }
                    if item["refine_distance"] == true {
                        p.radial.push(Radial::new(m, &g)?)
                    }
                    let xyz = ty != "uiso_ratio";
                    let ratio = if matches!(ty, "riding_xyz" | "rotor_xyz" | "rigid_body") {
                        None
                    } else {
                        let k = item
                            .get("factor")
                            .map_or(Some(1.2), Value::as_f64)
                            .context("invalid Uiso ratio")?;
                        ensure!(k > 0. && k.is_finite(), "invalid Uiso ratio");
                        Some(k)
                    };
                    for &child in &g[1..] {
                        ensure!(!xyz || p.ride.insert(child), "multiple riding parents");
                        ensure!(
                            ratio.is_none() || p.ratio.insert(child),
                            "multiple Uiso parents"
                        );
                        ensure!(
                            ratio.is_none() || m.atoms[child].aniso.is_none(),
                            "uiso_ratio expects isotropic children"
                        );
                        p.parents.push((g[0], child, xyz, ratio));
                    }
                }
                _ => bail!("unknown exact constraint {ty}"),
            }
        }
        ensure!(
            !p.occ.iter().flatten().any(|i| sums.contains(i)),
            "occupancy_sum overlaps equal_occupancy"
        );
        let body_sites = p
            .rigid
            .iter()
            .flat_map(|b| b.offsets.iter().map(|v| v.0))
            .collect::<HashSet<_>>();
        ensure!(
            p.rigid.iter().all(|b| !p.ride.contains(&b.origin)),
            "a rigid body needs an independent pivot"
        );
        for &(i, c, xyz, r) in &p.parents {
            if xyz && p.ride.contains(&i) {
                ensure!(
                    body_sites.contains(&i),
                    "riding parent must be independent or part of a rigid body"
                );
                p.nested.push((i, c));
            }
            ensure!(
                !(r.is_some() && p.ratio.contains(&i)),
                "Uiso links need a direct parent"
            );
        }
        ensure!(
            !p.rotors
                .iter()
                .any(|v| p.ride.contains(&v.anchor) && !body_sites.contains(&v.anchor)),
            "rotor anchor must be independent or in a rigid body"
        );
        ensure!(
            !p.xyz.iter().flatten().any(|i| p.ride.contains(i))
                && !p.adp.iter().flatten().any(|i| p.ratio.contains(i)),
            "conflicting equality and riding constraints"
        );
        p.xyz = merge_sets(p.xyz, m.atoms.len());
        p.adp = merge_sets(p.adp, m.atoms.len());
        p.occ = merge_sets(p.occ, m.atoms.len());
        Ok(p)
    }
    pub fn anchors_scale(&self) -> bool {
        !self.sums.is_empty()
            || self
                .factors
                .iter()
                .any(|(_, f, _)| f.iter().any(|x| *x > 0.) && f.iter().any(|x| *x < 0.))
    }
    pub fn build(
        &self,
        m: &Model,
        sites: &mut [Site],
        sym: &[Option<Projection>],
        params: &mut Params,
        min: f64,
        max: f64,
    ) -> Result<Option<Links>> {
        if self.xyz.is_empty()
            && self.adp.is_empty()
            && self.occ.is_empty()
            && self.sums.is_empty()
            && self.factors.is_empty()
            && self.parents.is_empty()
        {
            return Ok(None);
        }
        let raw = std::mem::take(params);
        let mut map = Links {
            rotors: self.rotors.clone(),
            rigid: self.rigid.clone(),
            radial: self.radial.clone(),
            nested: self.nested.clone(),
            init: raw.start.clone(),
            inputs: vec![vec![]; raw.start.len()],
            sums: vec![],
            ratios: vec![],
            shared: vec![],
            min,
            max,
        };
        let mut omit = vec![false; raw.start.len()];
        let mut copies: Vec<(usize, usize)> = Vec::new();
        for g in &self.xyz {
            let &master = g
                .iter()
                .min_by_key(|&&i| pos_modes(&sites[i], sym[i].as_ref()).len())
                .unwrap();
            let root = pos_modes(&sites[master], sym[master].as_ref());
            let anchor = V::from(sites[master].xyz);
            for &i in g {
                if i == master {
                    continue;
                }
                let delta = V::from(sites[i].xyz) - anchor;
                let offset = delta.map(f64::round);
                ensure!(
                    (delta - offset).amax() <= 1e-8,
                    "equal_xyz requires coincident initial sites modulo lattice translations"
                );
                let local = pos_modes(&sites[i], sym[i].as_ref());
                sites[i].xyz = (anchor + offset).into();
                for (col, v) in local {
                    omit[col] = true;
                    if let Some(&(k, _)) = root.iter().find(|(_, d)| (*d - v).norm() < 1e-10) {
                        copies.push((col, k))
                    }
                }
                ensure!(
                    root.iter()
                        .all(|(k, _)| copies.iter().any(|(_, src)| k == src)),
                    "incompatible equal_xyz site modes"
                );
            }
        }
        for g in &self.adp {
            let first = g[0];
            let u = sites[first].tensor();
            let mut frozen = false;
            for &i in g {
                ensure!(
                    sites[i].iso == sites[first].iso && (sites[i].tensor() - u).amax() <= 1e-8,
                    "equal_adp requires same tensor type and initial Cartesian U"
                );
                frozen |= sites[i].adp < 0;
            }
            let same_modes = g.iter().all(|&i| {
                sites[i].iso != 0
                    || match (&sym[first], &sym[i]) {
                        (None, None) => true,
                        (Some(a), Some(b)) => {
                            a.adps.len() == b.adps.len()
                                && a.adps
                                    .iter()
                                    .zip(&b.adps)
                                    .all(|((_, x), (_, y))| (x - y).norm() < 1e-10)
                        }
                        _ => false,
                    }
            });
            for &i in g {
                if same_modes && !frozen && i == first {
                    continue;
                }
                sites[i].l = sites[first].l;
                for (k, (col, _)) in u_modes(&sites[i], sym[i].as_ref()).into_iter().enumerate() {
                    omit[col] = true;
                    if same_modes && !frozen {
                        copies.push((col, sites[first].adp as usize + k))
                    } else {
                        map.init[col] = if sites[i].iso != 0 {
                            u[(0, 0)].ln()
                        } else if sym[i].is_some() {
                            0.
                        } else if k < 3 {
                            sites[i].l[k].ln()
                        } else {
                            sites[i].l[k]
                        };
                    }
                }
            }
            if !frozen && !same_modes {
                let basis = intersection(g, sym)?;
                map.shared.push(SharedTensor {
                    members: g.clone(),
                    basis,
                    first: 0,
                    initial: u,
                });
            }
        }
        for g in &self.occ {
            let first = g[0];
            let val = sites[first].occ;
            let fixed = g.iter().any(|&i| sites[i].occupancy < 0);
            for &i in g {
                ensure!(
                    (sites[i].occ - val).abs() <= 1e-8,
                    "equal_occupancy requires equal initial occupancies"
                );
                sites[i].occ = val;
                let col = sites[i].occupancy;
                if col >= 0 && (fixed || i != first) {
                    omit[col as usize] = true;
                    map.init[col as usize] = val;
                    if !fixed {
                        copies.push((col as usize, sites[first].occupancy as usize))
                    }
                }
            }
        }
        for (g, sum) in &self.sums {
            let total = g.iter().map(|&i| sites[i].occ).sum::<f64>();
            ensure!(
                (total - sum).abs() <= 1e-8,
                "initial occupancies do not sum to the requested target"
            );
            for &i in g {
                ensure!(
                    sites[i].occupancy >= 0 && sites[i].occ > 0.,
                    "every occupancy_sum site must have positive free occupancy"
                );
                omit[sites[i].occupancy as usize] = true;
            }
        }
        for &(parent, child, xyz, ratio) in &self.parents {
            if xyz {
                ensure!(
                    sym[child].is_none() && sites[child].mask & 7 == 7,
                    "riding atom needs general position and all coordinate directions"
                );
                for k in 0..3 {
                    omit[sites[child].pos as usize + k] = true
                }
            }
            if let Some(factor) = ratio {
                ensure!(sites[child].adp >= 0, "Uiso link needs a variable child");
                omit[sites[child].adp as usize] = true;
                map.ratios.push(Ratio {
                    parent,
                    child,
                    factor,
                });
            }
        }
        for (g, f, frac) in &self.factors {
            for (&i, &coef) in g.iter().zip(f) {
                let value = if coef > 0. {
                    frac * coef
                } else {
                    (frac - 1.) * coef
                };
                let col = sites[i].occupancy;
                ensure!(
                    col >= 0 && (sites[i].occ - value).abs() <= 0.00051,
                    "inconsistent or fixed occupancy in variable at {}",
                    m.atoms[i].label
                );
                omit[col as usize] = true;
            }
        }
        for (i, skip) in omit.into_iter().enumerate() {
            if !skip {
                let id = params.add(raw.names[i].clone(), raw.start[i], raw.lo[i], raw.hi[i])?;
                map.inputs[i].push((id as usize, 1.));
                map.init[i] = 0.;
            }
        }
        for (dest, src) in copies {
            map.init[dest] = map.init[src];
            map.inputs[dest] = map.inputs[src].clone();
        }
        for &(parent, child, xyz, _) in &self.parents {
            if xyz && !self.ride.contains(&parent) {
                for (col, dir) in pos_modes(&sites[parent], sym[parent].as_ref()) {
                    for k in 0..3 {
                        let dst = sites[child].pos as usize + k;
                        let src = map.inputs[col].clone();
                        accumulate(&mut map.inputs[dst], &src, dir[k]);
                    }
                }
            }
        }
        for (g, f, &frac) in self.factors.iter().map(|(g, f, frac)| (g, f, frac)) {
            let j = params.add(
                format!("{}.occupancy_variable", m.atoms[g[0]].label),
                frac,
                0.,
                1.,
            )?;
            for (&i, &coef) in g.iter().zip(f) {
                let col = sites[i].occupancy as usize;
                map.init[col] = (-coef).max(0.);
                map.inputs[col] = vec![(j as usize, coef)];
            }
        }
        for rotor in &mut map.rotors {
            rotor.col = params.add(
                format!("{}.torsion_rad", m.atoms[rotor.parent].label),
                0.,
                f64::NEG_INFINITY,
                f64::INFINITY,
            )? as usize;
        }
        for body in &mut map.rigid {
            body.col = params.start.len();
            for k in ["x", "y", "z"] {
                params.add(
                    format!("{}.rotation_{k}_rad", m.atoms[body.origin].label),
                    0.,
                    f64::NEG_INFINITY,
                    f64::INFINITY,
                )?;
            }
            if body.size.is_some() {
                body.size = Some(params.add(
                    format!("{}.rigid_scale", m.atoms[body.origin].label),
                    1.,
                    1e-6,
                    f64::INFINITY,
                )? as usize);
            }
        }
        for radial in &mut map.radial {
            let min = radial
                .children
                .iter()
                .map(|e| e.2)
                .fold(f64::INFINITY, f64::min);
            radial.col = params.add(
                format!("{}.bond_shift_A", m.atoms[radial.parent].label),
                0.,
                1e-6 - min,
                f64::INFINITY,
            )? as usize;
        }
        for sh in &mut map.shared {
            sh.first = params.start.len();
            for k in 0..sh.basis.len() {
                params.add(
                    format!("{}.shared_U_mode[{k}]", m.atoms[sh.members[0]].label),
                    0.,
                    f64::NEG_INFINITY,
                    f64::INFINITY,
                )?;
            }
        }
        for (g, total) in &self.sums {
            let start = params.start.len();
            for &i in &g[1..] {
                params.add(
                    format!(
                        "occupancy_logit[{},{}]",
                        m.atoms[g[0]].label, m.atoms[i].label
                    ),
                    (sites[i].occ / sites[g[0]].occ).ln(),
                    -30.,
                    30.,
                )?;
            }
            map.sums.push(Simplex {
                raw: g.iter().map(|&i| sites[i].occupancy as usize).collect(),
                start,
                total: *total,
            });
        }
        Ok(Some(map))
    }
}

// Projectors in the Frobenius metric identify the intersection of the site
// invariant tensor spaces, even when equal U links inequivalent sites.
fn intersection(g: &[usize], sym: &[Option<Projection>]) -> Result<Vec<M>> {
    use nalgebra::{DMatrix, DVector};
    let mut normal = DMatrix::<f64>::zeros(6, 6);
    let vector = |m: M| {
        DVector::from_iterator(
            6,
            PAIRS
                .iter()
                .map(|&(i, j)| m[(i, j)] * if i == j { 1. } else { std::f64::consts::SQRT_2 }),
        )
    };
    for &i in g {
        if let Some(q) = &sym[i] {
            let a =
                DMatrix::from_columns(&q.adps.iter().map(|(_, v)| vector(*v)).collect::<Vec<_>>());
            let b = a
                .clone()
                .svd(true, true)
                .pseudo_inverse(1e-10)
                .map_err(anyhow::Error::msg)?;
            normal += DMatrix::identity(6, 6) - a * b;
        }
    }
    let eig = normal.symmetric_eigen();
    let mut bases = Vec::new();
    for (j, &ev) in eig.eigenvalues.iter().enumerate() {
        if ev.abs() < 1e-8 {
            let mut b = M::zeros();
            for (k, &(a, c)) in PAIRS.iter().enumerate() {
                b[(a, c)] =
                    eig.eigenvectors[(k, j)] / if a == c { 1. } else { std::f64::consts::SQRT_2 };
                b[(c, a)] = b[(a, c)];
            }
            bases.push(b)
        }
    }
    ensure!(!bases.is_empty(), "empty common ADP subspace");
    Ok(bases)
}
impl Links {
    pub fn expand(&self, plan: &Plan, x: &[f64]) -> Option<(Vec<f64>, Tangent)> {
        let mut map = Tangent {
            rows: self.inputs.clone(),
        };
        let mut vals = self.init.clone();
        for (v, row) in vals.iter_mut().zip(&map.rows) {
            for &(i, d) in row {
                *v += d * x[i]
            }
        }
        for g in &self.sums {
            let mut total = 1.;
            for (j, &r) in g.raw.iter().enumerate() {
                vals[r] = if j == 0 {
                    1.
                } else {
                    let t = x[g.start + j - 1].exp();
                    total += t;
                    t
                };
            }
            for &r in &g.raw {
                vals[r] *= g.total / total;
            }
            for (j, &r) in g.raw.iter().enumerate() {
                for (k, &s) in g.raw.iter().enumerate().skip(1) {
                    map.rows[r].push((
                        g.start + k - 1,
                        vals[r] * (f64::from(k == j) - vals[s] / g.total),
                    ))
                }
            }
        }
        for sh in &self.shared {
            let mut u = sh.initial;
            for (k, b) in sh.basis.iter().enumerate() {
                u += b * x[sh.first + k]
            }
            if !u.iter().all(|x| x.is_finite()) {
                return None;
            }
            let ev = u.symmetric_eigen().eigenvalues;
            if ev.min() < self.min || ev.max() > self.max {
                return None;
            }
            let l = u.cholesky()?.l();
            for &i in &sh.members {
                let j = plan.sites[i].adp as usize;
                if let Some(q) = &plan.projections[i] {
                    // Solve the small basis change in the site's independent coordinates.
                    let a =
                        nalgebra::DMatrix::from_fn(6, q.adps.len(), |r, k| q.adps[k].1[PAIRS[r]]);
                    let inv = a.svd(true, true).pseudo_inverse(1e-10).ok()?;
                    for r in 0..q.adps.len() {
                        let product = |v: M| {
                            PAIRS
                                .iter()
                                .enumerate()
                                .map(|(k, &ab)| inv[(r, k)] * v[ab])
                                .sum::<f64>()
                        };
                        vals[j + r] = product(u - q.u0);
                        for (k, b) in sh.basis.iter().enumerate() {
                            map.rows[j + r].push((sh.first + k, product(*b)))
                        }
                    }
                } else {
                    let inv = l.try_inverse()?;
                    let ch = [(0, 0), (1, 1), (2, 2), (1, 0), (2, 0), (2, 1)];
                    for (r, &ab) in ch.iter().enumerate() {
                        vals[j + r] = if r < 3 { l[ab].ln() } else { l[ab] }
                    }
                    for (k, b) in sh.basis.iter().enumerate() {
                        let mut e = inv * b * inv.transpose();
                        for r in 0..3 {
                            e[(r, r)] *= 0.5;
                            for c in r + 1..3 {
                                e[(r, c)] = 0.;
                            }
                        }
                        let dl = l * e;
                        for (r, &ab) in ch.iter().enumerate() {
                            map.rows[j + r]
                                .push((sh.first + k, if r < 3 { dl[ab] / l[ab] } else { dl[ab] }))
                        }
                    }
                }
            }
        }
        for body in &self.rigid {
            body.evaluate(plan, x, &mut vals, &mut map)?;
        }
        // A rider of a rigid-group site follows the *current* parent shift.
        // Its own bond or torsional degree of freedom acts in that frame.
        for &(parent, child) in &self.nested {
            for k in 0..3 {
                let src = plan.sites[parent].pos as usize + k;
                let dst = plan.sites[child].pos as usize + k;
                vals[dst] = vals[src];
                map.rows[dst] = map.rows[src].clone();
            }
        }
        for rotor in &self.rotors {
            rotor.evaluate(plan, x, &mut vals, &mut map)?;
        }
        for radial in &self.radial {
            radial.evaluate(plan, x, &mut vals, &mut map);
        }
        for v in &self.ratios {
            let mut parent = plan.sites[v.parent];
            let sym = plan.projections[v.parent].as_ref();
            if let Some(q) = sym {
                q.update(&mut parent, &vals)?
            } else {
                parent.update(&vals)
            }
            let trace = parent.tensor().trace();
            let u = v.factor * trace / 3.;
            if !(u > 0. && u.is_finite()) {
                return None;
            }
            let j = plan.sites[v.child].adp as usize;
            vals[j] = u.ln();
            let mut row = Vec::new();
            for (k, d) in u_modes(&parent, sym) {
                accumulate(&mut row, &map.rows[k], d.trace() / trace)
            }
            compact(&mut row);
            map.rows[j] = row;
        }
        Some((vals, map))
    }
}

// An additive distance variable, in angstroms, shared by all radii in
// one group. Each reference length is preserved up to the common shift.
// The inherited direction includes the complete moving-axis derivative.
#[derive(Clone)]
struct Radial {
    col: usize,
    parent: usize,
    children: Vec<(usize, V, f64)>,
}
impl Radial {
    fn new(m: &Model, g: &[usize]) -> Result<Self> {
        let mut children = Vec::new();
        for &i in &g[1..] {
            let d = m.c.nearest(m.atoms[i].p - m.atoms[g[0]].p).1;
            ensure!(d.norm() > 1e-5, "zero radius in variable-distance group");
            children.push((i, m.c.inv * d, d.norm()));
        }
        Ok(Self {
            parent: g[0],
            children,
            col: 0,
        })
    }
    fn evaluate(&self, plan: &Plan, x: &[f64], vals: &mut [f64], map: &mut Tangent) {
        let mut shift = V::zeros();
        let mut parent_rows: [Row; 3] = Default::default();
        for (j, d) in pos_modes(
            &plan.sites[self.parent],
            plan.projections[self.parent].as_ref(),
        ) {
            shift += d * vals[j];
            for k in 0..3 {
                accumulate(&mut parent_rows[k], &map.rows[j], d[k])
            }
        }
        for &(child, offset, len) in &self.children {
            let a = x[self.col] / len;
            for k in 0..3 {
                let pos = plan.sites[child].pos as usize + k;
                let w = offset[k] + vals[pos] - shift[k];
                vals[pos] += a * w;
                let row = &mut map.rows[pos];
                for term in row.iter_mut() {
                    term.1 *= 1. + a
                }
                accumulate(row, &parent_rows[k], -a);
                row.push((self.col, w / len));
                compact(row)
            }
        }
    }
}

// An azimuthal rotation about a moving heavy-atom bond. Carry the original
// cone into the new orientation by its minimum-angle rotation. The derivative
// includes the displacement of both ends of the axis in their actual images.
#[derive(Clone)]
struct Rotor {
    col: usize,
    parent: usize,
    anchor: usize,
    rotation: M,
    offset: V,
    a: M,
    inv: M,
    n0: V,
    children: Vec<(usize, V)>,
}
impl Rotor {
    fn new(m: &Model, g: &[usize], arg: &Value) -> Result<Self> {
        let parent = g[0];
        let (anchor, op, offset) = if let Some(label) = arg.as_str() {
            let j = m.atom_id(label)?;
            (
                j,
                Op::identity(),
                vec(m.c.nearest(m.atoms[j].p - m.atoms[parent].p).0),
            )
        } else {
            let j = m.atom_id(arg["label"].as_str().context("rotor needs an axis atom")?)?;
            let text = arg
                .get("symop")
                .map_or(Some("x,y,z"), Value::as_str)
                .context("invalid axis symmetry")?;
            ensure!(
                m.ops.contains(&Op::parse(text)?),
                "rotor operation absent from space group"
            );
            let shift: H = if let Some(t) = arg.get("translation") {
                serde_json::from_value(t.clone())?
            } else {
                [0; 3]
            };
            (j, Op::raw(text)?, vec(shift))
        };
        let p = m.atoms[parent].p;
        let axis = m.c.a * (op.apply(m.atoms[anchor].p) + offset - p);
        ensure!(
            (0.4..=4.5).contains(&axis.norm()),
            "rotor has no valid heavy-atom axis"
        );
        let n0 = axis.normalize();
        let mut children = Vec::new();
        for &i in &g[1..] {
            let offset = m.c.nearest(m.atoms[i].p - p).1;
            ensure!(
                offset.norm() < 2.5 && offset.cross(&n0).norm() > 1e-5,
                "invalid rotor radius or collinear rotor site"
            );
            children.push((i, offset))
        }
        Ok(Self {
            col: 0,
            parent,
            anchor,
            rotation: op.rot.cast(),
            offset: vec(op.t) / 24. + offset,
            a: m.c.a,
            inv: m.c.inv,
            n0,
            children,
        })
    }
    fn evaluate(&self, plan: &Plan, x: &[f64], vals: &mut [f64], map: &mut Tangent) -> Option<()> {
        let pos = |i: usize| -> Option<V> {
            let mut v = plan.sites[i];
            if let Some(q) = &plan.projections[i] {
                q.update(&mut v, vals)?
            } else {
                v.update(vals)
            }
            Some(V::from(v.xyz))
        };
        let axis = self.a * (self.rotation * pos(self.anchor)? + self.offset - pos(self.parent)?);
        let len = axis.norm();
        if len < 1e-6 {
            return None;
        }
        let n = axis / len;
        let u = self.n0;
        let k = u.cross(&n);
        let den = 1. + u.dot(&n);
        if den < 1e-8 {
            return None;
        }
        let align = |v: V| v + k.cross(&v) + k.cross(&k.cross(&v)) / den;
        let (sn, cs) = x[self.col].sin_cos();
        let mut dn = Vec::new();
        for (i, m) in [
            (self.parent, -self.a),
            (self.anchor, self.a * self.rotation),
        ] {
            for (j, dir) in pos_modes(&plan.sites[i], plan.projections[i].as_ref()) {
                let delta = m * dir;
                dn.push((j, (delta - n * n.dot(&delta)) / len))
            }
        }
        for &(i, initial) in &self.children {
            let v = initial * cs + u.cross(&initial) * sn + u * (u.dot(&initial) * (1. - cs));
            let shift = self.inv * (align(v) - initial);
            let dtheta = self.inv * align(u.cross(&v));
            let mut rows = std::array::from_fn::<_, 3, _>(|a| vec![(self.col, dtheta[a])]);
            let kv = k.cross(&v);
            for &(j, w) in &dn {
                let a = u.cross(&w);
                let av = a.cross(&v);
                let derivative = self.inv
                    * (av + (a.cross(&kv) + k.cross(&av)) / den
                        - k.cross(&kv) * (u.dot(&w) / (den * den)));
                for b in 0..3 {
                    accumulate(&mut rows[b], &map.rows[j], derivative[b])
                }
            }
            for (a, r) in rows.into_iter().enumerate() {
                let id = plan.sites[i].pos as usize + a;
                vals[id] += shift[a];
                map.rows[id].extend(r);
                compact(&mut map.rows[id]);
            }
        }
        Some(())
    }
}

// SO(3) exponential coordinates about an independently translated origin.
// Use the left Jacobian so each infinitesimal rotation acts on the current
// Cartesian offsets. A power series removes cancellation close to zero.
#[derive(Clone)]
struct Rigid {
    col: usize,
    origin: usize,
    inv: M,
    offsets: Vec<(usize, V)>,
    size: Option<usize>,
}
impl Rigid {
    fn new(m: &Model, g: &[usize], variable: bool) -> Result<Self> {
        let p = m.atoms[g[0]].p;
        let offsets = g[1..]
            .iter()
            .map(|&i| (i, m.c.nearest(m.atoms[i].p - p).1))
            .collect::<Vec<_>>();
        ensure!(
            offsets.iter().all(|(_, d)| d.norm() > 1e-6)
                && offsets
                    .iter()
                    .any(|(_, d)| d.cross(&offsets[0].1).norm() > 1e-6),
            "a rigid body needs three non-collinear sites"
        );
        Ok(Self {
            col: 0,
            origin: g[0],
            inv: m.c.inv,
            offsets,
            size: variable.then_some(0),
        })
    }
    fn evaluate(&self, plan: &Plan, x: &[f64], vals: &mut [f64], map: &mut Tangent) -> Option<()> {
        let a = V::from_column_slice(&x[self.col..self.col + 3]);
        let t = a.norm_squared();
        if !t.is_finite() {
            return None;
        }
        let (b, c) = if t < 1e-6 {
            (
                0.5 - t / 24. + t * t / 720.,
                1. / 6. - t / 120. + t * t / 5040.,
            )
        } else {
            let u = t.sqrt();
            ((1. - u.cos()) / t, (u - u.sin()) / (u * t))
        };
        let k = a.cross_matrix();
        let jac = M::identity() + k * b + k * k * c;
        let q = nalgebra::UnitQuaternion::from_scaled_axis(a);
        for &(i, d) in &self.offsets {
            let rotated = q * d;
            let v = rotated * self.size.map_or(1., |i| x[i]);
            let delta = self.inv * (v - d);
            let derivatives = -self.inv * v.cross_matrix() * jac;
            for axis in 0..3 {
                let pos = plan.sites[i].pos as usize + axis;
                vals[pos] += delta[axis];
                for j in 0..3 {
                    map.rows[pos].push((self.col + j, derivatives[(axis, j)]))
                }
                if let Some(j) = self.size {
                    map.rows[pos].push((j, (self.inv * rotated)[axis]))
                }
                compact(&mut map.rows[pos])
            }
        }
        Some(())
    }
}
