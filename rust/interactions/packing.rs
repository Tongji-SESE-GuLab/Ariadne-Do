//! Packing codes use an affine operation and an *unwrapped* lattice
//! translation. A residue and its immediately bonded images are a local
//! description, while Graph::intra follows arbitrary periodic bond paths.
use super::*;
use std::collections::{BTreeMap, HashMap};

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct Placement {
    index: usize,
    t: H,
}
impl Placement {
    fn between(m: &Model, i: usize, j: usize, s: H) -> Self {
        debug_assert_eq!(i, m.origin[m.images[i].site]);
        let b = &m.images[j];
        Self {
            index: b.op,
            t: sub(add(b.shift, s), m.images[i].shift),
        }
    }
    fn outside(self) -> bool {
        self.t.iter().any(|v| !(-5..=4).contains(v))
    }
    fn json(self, m: &Model) -> Value {
        let [x, y, z] = self.t;
        json!({"operation_index":self.index+1,"symop":m.ops[self.index].xyz(),
            "translation":self.t,"code":(!self.outside()).then(||format!("{}_{}{}{}",self.index+1,x+5,y+5,z+5))})
    }
}

pub(super) struct Packing<'a> {
    m: &'a Model,
    ids: Vec<usize>,
    index: HashMap<Op, usize>,
    local: BTreeMap<usize, BTreeSet<Placement>>,
}
impl<'a> Packing<'a> {
    pub(super) fn new(m: &'a Model, g: &Graph) -> Self {
        let index = m
            .ops
            .iter()
            .enumerate()
            .map(|(k, &o)| (o, k))
            .collect::<HashMap<_, _>>();
        let mut minimum = vec![usize::MAX; g.size.len()];
        for (im, &c) in m.images.iter().zip(&g.component) {
            minimum[c] = minimum[c].min(im.site)
        }
        let ids = g.component.iter().map(|&c| minimum[c]).collect::<Vec<_>>();
        let mut local = BTreeMap::<usize, BTreeSet<Placement>>::new();
        for &i in &m.origin {
            if m.atom(i).occ <= 0. {
                continue;
            }
            let shell = local.entry(ids[i]).or_default();
            shell.insert(Placement::between(m, i, i, [0; 3]));
            for e in &g.adj[i] {
                shell.insert(Placement::between(m, i, e.to, e.s));
            }
            let a = m.atom(i);
            if a.mult < m.ops.len() {
                for (index, op) in m.ops.iter().enumerate() {
                    let d = a.p - op.apply(a.p);
                    let t = ivec(d);
                    if (m.c.a * (d - vec(t))).norm() < 0.002 {
                        shell.insert(Placement { index, t });
                    }
                }
            }
        }
        Self {
            m,
            ids,
            index,
            local,
        }
    }
    fn product(&self, a: Placement, b: Placement) -> Option<Placement> {
        let left = self.m.ops[a.index];
        let right = self.m.ops[b.index];
        let op = left.mul(&right);
        let unwrapped =
            left.rot * nalgebra::Vector3::from(right.t) + nalgebra::Vector3::from(left.t);
        let delta = left.rot * nalgebra::Vector3::from(b.t);
        let t = std::array::from_fn(|i| a.t[i] + delta[i] + (unwrapped[i] - op.t[i]) / 24);
        Some(Placement {
            index: *self.index.get(&op)?,
            t,
        })
    }
    pub(super) fn local(&self, i: usize, j: usize, s: H) -> bool {
        self.ids[i] == self.ids[j]
            && self
                .local
                .get(&self.ids[i])
                .is_some_and(|set| set.contains(&Placement::between(self.m, i, j, s)))
    }
    pub(super) fn analyze(&self, g: &Graph, bins: &Bins, r: &mut Report) -> bool {
        let m = self.m;
        let mut nearby = BTreeMap::<(usize, usize), BTreeSet<Placement>>::new();
        let mut hydrogen = BTreeMap::<(usize, usize), BTreeSet<Placement>>::new();
        let mut overflow = BTreeMap::<Placement, Vec<(Placement, Placement, &str)>>::new();
        for &i in &m.origin {
            let a = m.atom(i);
            if a.occ <= 0. {
                continue;
            }
            let from = self.ids[i];
            if self.local[&from].len() > 1 {
                let p = m.images[i].p;
                bins.neighbors(p, |j| {
                    let b = m.atom(j);
                    if b.occ <= 0. || a.exclusive(b) {
                        return;
                    }
                    let to = self.ids[j];
                    let cutoff = vdw(a) + vdw(b) + 0.20;
                    m.c.shifts(m.images[j].p - p, cutoff, |s, _, d| {
                        if d < 0.40 || self.local(i, j, s) || m.same_split_component(i, j, s) {
                            return;
                        }
                        nearby
                            .entry((from, to))
                            .or_default()
                            .insert(Placement::between(m, i, j, s));
                    });
                });
            }
            if a.h() {
                bonds(m, g, bins, i, |bond| {
                    if bond.weak {
                        return;
                    }
                    let e = bond.acceptor;
                    let to = self.ids[e.to];
                    if self.local(i, e.to, e.s) {
                        return;
                    }
                    let p = Placement::between(m, i, e.to, e.s);
                    hydrogen.entry((from, to)).or_default().insert(p);
                    // The accepting residue can be a neighbour of the donor
                    // as well as a donor towards a third molecule.
                    let inv = self.m.ops[p.index];
                    if let Some(&reverse) =
                        self.index.keys().find(|&op| op.mul(&inv) == Op::identity())
                    {
                        let rev = Placement {
                            index: self.index[&reverse],
                            t: [0; 3],
                        };
                        if let Some(result) = self.product(rev, p) {
                            hydrogen.entry((to, from)).or_default().insert(Placement {
                                t: result.t.map(|v| -v),
                                ..rev
                            });
                        }
                    }
                })
            }
        }
        let budget = std::cell::Cell::new(1_000_000usize);
        let mut test = |a: Placement, b: Placement, kind: &'static str| {
            if budget.get() == 0 {
                return None;
            }
            budget.set(budget.get() - 1);
            let out = self.product(a, b)?;
            if out.outside() {
                if overflow.len() >= 16384 {
                    budget.set(0);
                    return None;
                }
                let paths = overflow.entry(out).or_default();
                if paths.len() < 12 {
                    paths.push((a, b, kind))
                }
                return None;
            }
            Some(out)
        };
        'expand: for ((from, to), contacts) in &nearby {
            let mut next = BTreeSet::new();
            for &x in &self.local[from] {
                for &c in contacts {
                    if budget.get() == 0 {
                        break 'expand;
                    }
                    if let Some(v) = test(x, c, "neighbour shell") {
                        next.insert(v);
                    }
                }
            }
            for p in next {
                for &q in &self.local[to] {
                    if budget.get() == 0 {
                        break 'expand;
                    }
                    test(p, q, "bonded residue");
                }
            }
        }
        'hb: for (&(_, to), ops) in &hydrogen {
            for (_, more) in hydrogen.range((to, 0)..=(to, usize::MAX)) {
                for &p in ops {
                    for &q in more {
                        if budget.get() == 0 {
                            break 'hb;
                        }
                        test(p, q, "hydrogen-bond path");
                    }
                }
            }
        }
        if budget.get() == 0 {
            r.note("Packing-code expansion reached the combination limit. Explicit symmetry operations remain available.")
        }
        if !overflow.is_empty() {
            let entries=overflow.iter().take(128).map(|(product,paths)|
                json!({"result":product.json(m),"paths":paths.iter().map(|(a,b,origin)|json!({"left":a.json(m),"right":b.json(m),"source":origin})).collect::<Vec<_>>()})).collect::<Vec<_>>();
            r.plat(
                804,
                'G',
                format!(
                    "{} symmetry products outside single-digit packing translations",
                    overflow.len()
                ),
            );
            r.evidence(json!({"range":[-5,4],"count":overflow.len(),"examples":entries}));
        }
        overflow.keys().any(|p| {
            overflow[p]
                .iter()
                .any(|(_, _, label)| *label != "hydrogen-bond path")
        })
    }
}
