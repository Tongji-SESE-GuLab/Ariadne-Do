//! Solve (I−R)s ≡ t_target − t_input (mod 1) for a shared origin.
//! The input subgroup imposes exact constraints. Extra rotations obtain
//! their translations by fitting the ordered sites. Three independent rows
//! suffice, including for polar groups after completing the null space.
use super::*;
use std::collections::BTreeMap;

type Choices = BTreeMap<[H; 3], Vec<V>>;
pub(super) struct Operators {
    exact: Choices,
    all: Choices,
}
impl Operators {
    pub fn read(m: &Model, search: &Report, tol: f64) -> Self {
        let mut exact = Choices::new();
        for o in &m.ops {
            exact.entry(irows(o.rot)).or_default().push(vec(o.t) / 24.)
        }
        let mut all = exact.clone();
        for v in search
            .data
            .get("additional_symmetry")
            .and_then(Value::as_array)
            .into_iter()
            .flatten()
        {
            if let (Ok(rot), Ok(t)) = (
                serde_json::from_value::<[H; 3]>(v["rotation"].clone()),
                serde_json::from_value::<[f64; 3]>(v["translation"].clone()),
            ) {
                all.entry(rot).or_default().push(V::from(t))
            }
        }
        for v in search
            .data
            .get("inversion_candidates")
            .and_then(Value::as_array)
            .into_iter()
            .flatten()
        {
            if v["max_A"].as_f64().is_some_and(|e| e <= tol)
                && let Ok(t) =
                    serde_json::from_value::<[f64; 3]>(v["inversion_translation"].clone())
            {
                all.entry(irows(-IM::identity()))
                    .or_default()
                    .push(V::from(t))
            }
        }
        Self { all, exact }
    }
    /// A necessary condition only. Closure and the pointwise action on
    /// every image are checked at the fitted origin in subsequent passes.
    pub fn possible(&self, g: &SpaceGroup) -> bool {
        g.ops.iter().all(|op| self.all.contains_key(&irows(op.rot)))
    }
    pub fn candidates(&self, m: &Model, g: &SpaceGroup, tol: f64, manual: bool) -> Result<Vec<V>> {
        let mut target = Choices::new();
        for op in &g.ops {
            target
                .entry(irows(op.rot))
                .or_default()
                .push(vec(op.t) / 24.)
        }
        let up = g.ops.len() >= m.ops.len();
        let (smaller, bigger) = if up {
            (&self.exact, &target)
        } else {
            (&target, &self.exact)
        };
        if !smaller
            .iter()
            .all(|(r, t)| bigger.get(r).is_some_and(|v| v.len() >= t.len()))
        {
            return Ok(vec![]);
        }
        let mut rows = vec![];
        let id = IM::identity();
        for (key, trans) in &target {
            let rot = IM::from_fn(|i, j| key[i][j]);
            if rot == id {
                continue;
            }
            let fixed = self.exact.get(key);
            let optional = self.all.get(key);
            let n = fixed.or(optional).map_or(usize::MAX / 256, Vec::len);
            if n == 0 {
                return Ok(vec![]);
            }
            for i in 0..3 {
                let row = (id - rot).row(i).transpose();
                if row != nalgebra::Vector3::zeros() {
                    rows.push((
                        fixed.is_none(),
                        n * trans.len(),
                        row.dot(&row),
                        *key,
                        i,
                        row.cast::<f64>(),
                    ))
                }
            }
        }
        rows.sort_by_key(|item| (item.0, item.1, item.2));
        let mut basis = [V::zeros(); 3];
        let mut offsets = [vec![0.], vec![0.], vec![0.]];
        let mut used = 0;
        for (_, _, _, key, i, row) in rows {
            let keep = match used {
                0 => true,
                1 => basis[0].cross(&row).norm_squared() > 0.5,
                _ => basis[0].cross(&basis[1]).dot(&row).abs() > 0.5,
            };
            if !keep {
                continue;
            }
            let first = self.exact.get(&key);
            let mut estimates = first.or(self.all.get(&key)).cloned().unwrap_or_default();
            if estimates.is_empty() && manual {
                // A user-selected target can be tested even when an atom
                // immediately outside the seed search invalidated a trial.
                let rot = M::from_fn(|a, b| key[a][b] as f64);
                let mut classes = BTreeMap::<usize, Vec<usize>>::new();
                for j in 0..m.images.len() {
                    classes.entry(m.atom(j).e().z).or_default().push(j)
                }
                let anchors = classes
                    .values()
                    .min_by_key(|v| v.len())
                    .context("no anchor sites")?;
                let p = rot * m.images[anchors[0]].p;
                for &j in anchors {
                    estimates.push(wrap(m.images[j].p - p))
                }
            }
            if first.is_some() && up {
                estimates.truncate(1)
            }
            let d = row.abs().sum() * 0.5;
            let mut vals = Vec::<f64>::new();
            for t in estimates {
                for q in &target[&key] {
                    let delta = q[i] - t[i];
                    for n in (-(d + delta + 1e-8)).ceil() as i32..=(d - delta + 1e-8).floor() as i32
                    {
                        let y = delta + n as f64;
                        if !vals.iter().any(|&v| (v - y).abs() < 1e-8) {
                            vals.push(y)
                        }
                    }
                }
            }
            if vals.is_empty() {
                return Ok(vec![]);
            }
            vals.sort_by(|a, b| a.abs().total_cmp(&b.abs()));
            basis[used] = row;
            offsets[used] = vals;
            used += 1;
            if used == 3 {
                break;
            }
        }
        if used == 0 {
            return Ok(vec![V::zeros()]);
        }
        if used == 1 {
            basis[1] = if basis[0].x.abs() < 0.5 {
                V::x()
            } else if basis[0].y.abs() < 0.5 {
                V::y()
            } else {
                basis[0].cross(&V::z())
            }
        }
        if used < 3 {
            basis[2] = basis[0].cross(&basis[1])
        }
        let inverse = M::from_columns(&basis)
            .transpose()
            .try_inverse()
            .context("dependent origin equations")?;
        let count = offsets
            .iter()
            .fold(1usize, |n, v| n.saturating_mul(v.len()));
        ensure!(
            count <= 200000,
            "{count} origin branches, specify --shift in the target setting"
        );
        let mut candidates = Vec::new();
        let mut seen = HashSet::new();
        for &x in &offsets[0] {
            for &y in &offsets[1] {
                for &z in &offsets[2] {
                    let s = wrap(inverse * V::new(x, y, z))
                        .map(|x| if x > 1. - 1e-10 { 0. } else { x });
                    if !subgroup(&m.ops, &g.ops, s) {
                        continue;
                    }
                    // Origins with the same conjugated translations induce the
                    // very same permutation of the old positions.
                    let mut signature = vec![];
                    let mut valid = true;
                    for (key, trans) in &target {
                        let t = (M::identity() - M::from_fn(|i, j| key[i][j] as f64)) * s;
                        signature.push(ivec(t * 1e7).map(|u| u.rem_euclid(10_000_000)));
                        if !manual {
                            let Some(choices) = self.all.get(key) else {
                                valid = false;
                                break;
                            };
                            if trans.iter().any(|v| {
                                !choices.iter().any(|p| m.c.near(v - t - p, 2. * tol + 1e-6))
                            }) {
                                valid = false;
                                break;
                            }
                        }
                    }
                    if valid && seen.insert(signature) {
                        candidates.push(s)
                    }
                }
            }
        }
        candidates.sort_by(|a, b| m.c.nearest(*a).2.total_cmp(&m.c.nearest(*b).2));
        Ok(candidates)
    }
}
pub(super) fn subgroup(old: &[Op], new: &[Op], shift: V) -> bool {
    if !old
        .len()
        .max(new.len())
        .is_multiple_of(old.len().min(new.len()))
    {
        return false;
    }
    let same = |x: &Op, y: &Op| {
        x.rot == y.rot
            && ((vec(x.t) - vec(y.t)) / 24. + shift - x.rot.cast::<f64>() * shift)
                .iter()
                .all(|v| (v - v.round()).abs() < 1e-7)
    };
    if old.len() <= new.len() {
        old.iter().all(|x| new.iter().any(|y| same(x, y)))
    } else {
        new.iter().all(|y| old.iter().any(|x| same(x, y)))
    }
}
