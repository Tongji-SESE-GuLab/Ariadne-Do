//! Independent residues, molecular coordinates and non-crystallographic
//! symmetry. A fragment includes the cell offsets accumulated along its bonds.
use crate::{
    graph::{Graph, add, sub},
    lattice::*,
    model::Model,
    report::Report,
};
use anyhow::{Result, ensure};
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone)]
pub struct Fragment {
    pub id: usize,
    pub component: usize,
    pub shift: H,
    pub sites: Vec<usize>,
    pub originals: Vec<usize>,
    pub cog: V,
    pub centroid: V,
    pub mass: f64,
    pub copies: usize,
    pub dimension: usize,
}
impl Fragment {
    pub fn offset(&self, g: &Graph, i: usize) -> H {
        add(g.offset[i], self.shift)
    }
    pub fn position(&self, m: &Model, g: &Graph, i: usize) -> V {
        m.images[i].p + vec(self.offset(g, i))
    }
    pub fn heavy(&self, m: &Model) -> Vec<usize> {
        self.sites
            .iter()
            .copied()
            .filter(|&i| !m.atom(i).h() && m.atom(i).occ > 0.49)
            .collect()
    }
    pub fn summary(&self, m: &Model, g: &Graph, coords: bool) -> Value {
        let mut counts = BTreeMap::<&str, f64>::new();
        let mut total = 0.;
        for &i in &self.sites {
            let a = m.atom(i);
            *counts.entry(&a.el).or_default() += a.occ;
            total += a.occ;
        }
        let mut v = json!({"id":self.id,"component":self.component+1,"dimension":self.dimension,
            "sites":self.sites.len(),"independent_labels":self.originals.len(),"equivalent_components":self.copies,
            "occupancy_sum":total,"formula_per_component":counts,"formula_mass_Da":self.mass,
            "cycle_translations":g.basis[self.component]});
        if self.dimension == 0 {
            v["center_of_mass"] = json!(self.cog.as_slice());
            v["centroid"] = json!(self.centroid.as_slice());
            v["shift_into_cell"] = json!(self.cog.map(|x| -x.floor() as i32).as_slice());
        }
        if coords {
            v["atoms"] = json!(
                self.sites
                    .iter()
                    .map(|&i| m.trace(i, self.offset(g, i)))
                    .collect::<Vec<_>>()
            );
        }
        v
    }
}
/// Collapse equivalent fragments by the multiset of their ASU parents, then
/// retain the image that reproduces the greatest number of input coordinates.
pub fn collect(m: &Model, g: &Graph) -> Vec<Fragment> {
    let mut all = vec![Vec::new(); g.size.len()];
    for (i, &cid) in g.component.iter().enumerate() {
        if m.atom(i).occ > 0. {
            all[cid].push(i)
        }
    }
    let mut selected = BTreeMap::<Vec<usize>, Fragment>::new();
    for (component, sites) in all.into_iter().enumerate() {
        if sites.is_empty() {
            continue;
        }
        let mut signature = sites.iter().map(|&i| m.images[i].site).collect::<Vec<_>>();
        signature.sort_unstable();
        let mut originals = Vec::new();
        let mut offsets = BTreeMap::<H, usize>::new();
        for &i in &sites {
            let j = m.images[i].site;
            if m.origin[j] == i {
                originals.push(j);
                let shift = sub(ivec(m.atoms[j].p - m.images[i].p), g.offset[i]);
                *offsets.entry(shift).or_default() += 1;
            }
        }
        let copies = if let Some(previous) = selected.get_mut(&signature) {
            previous.copies += 1;
            if previous.originals.len() >= originals.len() {
                continue;
            }
            previous.copies
        } else {
            1
        };
        let shift = offsets
            .into_iter()
            .max_by_key(|(k, n)| {
                (
                    *n,
                    std::cmp::Reverse(k.iter().map(|x| x.unsigned_abs()).sum::<u32>()),
                )
            })
            .map_or([0; 3], |v| v.0);
        let mut cog = V::zeros();
        let mut centroid = V::zeros();
        let mut mass = 0.;
        let mut total = 0.;
        for &i in &sites {
            let p = m.images[i].p + vec(add(g.offset[i], shift));
            let a = m.atom(i);
            let wt = a.occ * a.e().mass;
            cog += p * wt;
            centroid += p * a.occ;
            mass += wt;
            total += a.occ;
        }
        cog /= mass.max(1e-20);
        centroid /= total.max(1e-20);
        let f = Fragment {
            id: 0,
            component,
            shift,
            sites,
            originals,
            cog,
            centroid,
            mass,
            copies,
            dimension: g.basis[component].len(),
        };
        selected.insert(signature, f);
    }
    let mut out = selected.into_values().collect::<Vec<_>>();
    out.sort_by_key(|f| {
        let nonh = f.sites.iter().filter(|&&i| !m.atom(i).h()).count();
        let metal = f.sites.iter().any(|&i| m.atom(i).e().metal);
        (
            std::cmp::Reverse(f.dimension),
            std::cmp::Reverse(nonh),
            std::cmp::Reverse((f.mass * 1e4).round() as u64),
            !metal,
            f.originals.first().copied().unwrap_or(usize::MAX),
        )
    });
    for (i, f) in out.iter_mut().enumerate() {
        f.id = i + 1
    }
    out
}
pub fn analyze(m: &Model, g: &Graph, r: &mut Report, full: bool, alerts: bool) -> Vec<Fragment> {
    let fragments = collect(m, g);
    let largest = fragments.first().map(|f| f.heavy(m).len()).unwrap_or(0);
    let mut major = 0.;
    let mut affected = 0.;
    let mut minor = Vec::new();
    for f in &fragments {
        if alerts
            && f.dimension == 0
            && (g.dimension() == 0 || r.scientific() || r.era() < 201501)
            && f.cog.iter().any(|x| !(-0.10..=1.10).contains(x))
        {
            r.plat(
                790,
                if f.id == 1 { 'C' } else { 'G' },
                format!("Centre of mass outside unit cell, residue #{}", f.id),
            );
            r.evidence(f.summary(m, g, false))
        }
        let total = f.sites.iter().map(|&i| m.atom(i).occ).sum::<f64>();
        let count = total * f.copies as f64 / m.ops.len() as f64;
        let partial = f.sites.iter().any(|&i| m.atom(i).occ < 0.999);
        let singleton = f.sites.len() == 1 && !m.atom(f.sites[0]).h();
        let disordered_fragment = partial && (total - total.round()).abs() > 0.01;
        if alerts
            && f.dimension == 0
            && g.dimension() == 0
            && r.era() >= 201501
            && (count - count.round()).abs() > 0.01
            && (disordered_fragment || singleton || partial && f.sites.len() <= 3)
        {
            r.plat(
                304,
                'G',
                format!("Noninteger occupancy sum for residue #{} {count:.2}", f.id),
            );
            let mut evidence = f.summary(m, g, false);
            evidence["asymmetric_unit_occupancy_sum"] = json!(count);
            r.evidence(evidence)
        }
        let mut n = 0.;
        let mut d = 0.;
        let mut u_sum = 0.;
        let mut u_weight = 0.;
        for &i in &f.sites {
            let a = m.atom(i);
            if a.h() {
                continue;
            }
            n += a.occ;
            if a.occ < 0.999 || !matches!(a.group.as_str(), "" | "0") {
                d += a.occ
            }
            if let Some(u) = a.u {
                u_sum += u * a.occ;
                u_weight += a.occ
            }
        }
        if alerts && r.current() && u_weight > 0. && u_sum / u_weight > 0.1 {
            let avg = u_sum / u_weight;
            r.plat(
                260,
                crate::validation::grade(avg, [0.10, 0.30, 1.0]),
                format!(
                    "Large mean Ueq for residue #{} including {} {avg:.3} Å²",
                    f.id,
                    m.label(f.sites[0])
                ),
            );
            r.evidence(json!({"residue":f.id,"mean_Ueq_A2":avg,"non_H_occupancy_sum":u_weight}))
        }
        if f.id != 1 && f.dimension == 0 && n < largest as f64 && n <= 24. {
            if d > 0. {
                minor.push((f.id, n, d))
            }
        } else {
            major += n;
            affected += d
        }
    }
    if alerts && affected > 0. {
        r.plat(
            301,
            'G',
            format!("Main residue disorder {:.0}%", 100. * affected / major),
        );
        r.evidence(json!({"non_H_occupancy_sum":major,"disordered_occupancy_sum":affected,"percent":100.*affected/major}))
    }
    if alerts {
        for (id, n, d) in minor {
            r.plat(
                302,
                'G',
                format!("Minor residue #{} disorder {:.0}%", id, 100. * d / n),
            );
            r.evidence(json!({"residue":id,"non_H_occupancy_sum":n,"disordered_occupancy_sum":d,"percent":100.*d/n}))
        }
    }
    r.count("independent_components", fragments.len());
    r.count(
        "independent_molecules",
        fragments.iter().filter(|f| f.dimension == 0).count(),
    );
    if full {
        r.put(
            "residues",
            fragments
                .iter()
                .map(|f| f.summary(m, g, true))
                .collect::<Vec<_>>(),
        )
    }
    fragments
}
/// Graph matching combines atomic numbers, successive neighbour shells, and
/// coordinated Cartesian distances. Isomorphic molecular graphs may have more
/// than one mapping. Select the least-squares mapping of the full point set.
struct Points {
    vertices: Vec<usize>,
    xyz: Vec<V>,
    colors: Vec<usize>,
    bonds: Vec<BTreeSet<usize>>,
}
impl Points {
    fn of(m: &Model, g: &Graph, f: &Fragment) -> Self {
        let vertices = f.heavy(m);
        let mut bonds = Vec::new();
        let map = vertices
            .iter()
            .enumerate()
            .map(|(i, j)| (*j, i))
            .collect::<BTreeMap<_, _>>();
        for &i in &vertices {
            bonds.push(
                g.adj[i]
                    .iter()
                    .filter_map(|e| map.get(&e.to).copied())
                    .collect(),
            )
        }
        let xyz = vertices
            .iter()
            .map(|&i| m.c.a * f.position(m, g, i))
            .collect();
        let colors = vertices.iter().map(|&i| m.atom(i).e().z).collect();
        Self {
            vertices,
            xyz,
            colors,
            bonds,
        }
    }
    fn sorted(&self) -> Vec<usize> {
        let mut c = self.colors.clone();
        c.sort_unstable();
        c
    }
    fn refine(&self, classes: &mut BTreeMap<(usize, Vec<usize>), usize>) -> Vec<usize> {
        (0..self.xyz.len())
            .map(|i| {
                let mut nb = self.bonds[i]
                    .iter()
                    .map(|&n| self.colors[n])
                    .collect::<Vec<_>>();
                nb.sort_unstable();
                let next = classes.len();
                *classes.entry((self.colors[i], nb)).or_insert(next)
            })
            .collect()
    }
}
#[derive(Clone)]
pub struct RigidFit {
    pub rms: f64,
    pub max: f64,
    pub rotation: M,
    pub shift: V,
    pub differences: Vec<f64>,
    pub mapping: Vec<usize>,
}
pub fn align(a: &[V], b: &[V], pairs: &[usize], proper: bool) -> Option<RigidFit> {
    if a.len() != pairs.len() || a.len() < 3 {
        return None;
    }
    let n = a.len() as f64;
    let c = a.iter().copied().sum::<V>() / n;
    let z = pairs.iter().map(|&j| b[j]).sum::<V>() / n;
    let h = a
        .iter()
        .zip(pairs)
        .map(|(x, &j)| (x - c) * (b[j] - z).transpose())
        .sum::<M>();
    let svd = h.svd(true, true);
    if svd.singular_values[1] < 1e-9 {
        return None;
    }
    let (u, v) = (svd.u?, svd.v_t?.transpose());
    let det = (v * u.transpose()).determinant().signum();
    let sign = if proper { det } else { -det };
    let rotation = v * M::from_diagonal(&V::new(1., 1., sign)) * u.transpose();
    let shift = z - rotation * c;
    let differences = a
        .iter()
        .zip(pairs)
        .map(|(x, &i)| (rotation * x + shift - b[i]).norm())
        .collect::<Vec<_>>();
    let max = differences.iter().copied().fold(0., f64::max);
    let rms = (differences.iter().map(|d| d * d).sum::<f64>() / n).sqrt();
    Some(RigidFit {
        rms,
        max,
        rotation,
        shift,
        differences,
        mapping: pairs.to_vec(),
    })
}
struct Matcher<'a> {
    a: &'a Points,
    b: &'a Points,
    candidates: Vec<Vec<usize>>,
    order: Vec<usize>,
    used: Vec<bool>,
    pairs: Vec<usize>,
    best: [Option<RigidFit>; 2],
    visits: usize,
    solutions: usize,
    internal: bool,
    limit: f64,
}
impl Matcher<'_> {
    fn visit(&mut self, k: usize) {
        if self.visits >= 180_000 {
            return;
        }
        self.visits += 1;
        if k == self.pairs.len() {
            let same = self.internal && self.pairs.iter().enumerate().all(|(i, &j)| i == j);
            self.solutions += 1;
            for improper in [false, true] {
                if same && !improper {
                    continue;
                }
                if let Some(fit) = align(&self.a.xyz, &self.b.xyz, &self.pairs, !improper) {
                    let prev = &mut self.best[improper as usize];
                    if prev.as_ref().is_none_or(|p| fit.rms < p.rms) {
                        *prev = Some(fit)
                    }
                }
            }
            return;
        }
        let i = self.order[k];
        'candidate: for n in 0..self.candidates[i].len() {
            let j = self.candidates[i][n];
            if self.used[j] {
                continue;
            }
            for &p in &self.order[..k] {
                let q = self.pairs[p];
                if self.a.bonds[i].contains(&p) != self.b.bonds[j].contains(&q) {
                    continue 'candidate;
                }
                let delta = ((self.a.xyz[i] - self.a.xyz[p]).norm()
                    - (self.b.xyz[j] - self.b.xyz[q]).norm())
                .abs();
                if delta > self.limit {
                    continue 'candidate;
                }
            }
            self.pairs[i] = j;
            self.used[j] = true;
            self.visit(k + 1);
            self.used[j] = false;
            if self.visits >= 180_000 {
                break;
            }
        }
    }
}
fn match_fragments(
    m: &Model,
    g: &Graph,
    first: &Fragment,
    second: &Fragment,
    tol: f64,
) -> Option<Value> {
    let mut a = Points::of(m, g, first);
    let mut b = Points::of(m, g, second);
    let n = a.vertices.len();
    if n < 3 || n > 350 || a.sorted() != b.sorted() {
        return None;
    }
    for _ in 0..8 {
        let mut classes = BTreeMap::new();
        a.colors = a.refine(&mut classes);
        b.colors = b.refine(&mut classes);
        if a.sorted() != b.sorted() {
            return None;
        }
    }
    let candidates = a
        .colors
        .iter()
        .map(|color| {
            b.colors
                .iter()
                .enumerate()
                .filter_map(|(j, v)| (v == color).then_some(j))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let mut order = (0..n).collect::<Vec<_>>();
    order.sort_by_key(|&i| (candidates[i].len(), std::cmp::Reverse(a.bonds[i].len())));
    let internal = first.id == second.id;
    let mut q = Matcher {
        a: &a,
        b: &b,
        candidates,
        order,
        used: vec![false; n],
        pairs: vec![0; n],
        best: [None, None],
        visits: 0,
        solutions: 0,
        internal,
        limit: (4. * tol).max(1.),
    };
    q.visit(0);
    let mut fits = Vec::new();
    for f in q.best.into_iter().flatten() {
        let proper = f.rotation.determinant() > 0.;
        let r = m.c.inv * f.rotation * m.c.a;
        let t = m.c.inv * f.shift;
        let sym = m.ops.iter().position(|op| {
            (op.rot.cast::<f64>() - r).norm() < 1e-5 && m.c.near(t - vec(op.t) / 24., 0.002)
        });
        let cosine = ((if proper {
            f.rotation.trace()
        } else {
            -f.rotation.trace()
        }) - 1.)
            / 2.;
        let labels=a.vertices.iter().enumerate().map(|(i,&x)|json!({"a":m.trace(x,first.offset(g,x)),"b":m.trace(b.vertices[f.mapping[i]],second.offset(g,b.vertices[f.mapping[i]])),"deviation_A":f.differences[i]})).collect::<Vec<_>>();
        let classification = if sym.is_some() {
            "crystallographic"
        } else if f.rms > tol {
            "conformational difference"
        } else if internal {
            "molecular symmetry"
        } else if (f.rotation - M::identity()).norm() < 0.05 {
            "pseudotranslation"
        } else {
            "noncrystallographic symmetry"
        };
        if !internal || f.rms <= tol {
            fits.push(json!({"classification":classification,"proper_rotation":proper,"angle_deg":cosine.clamp(-1.,1.).acos().to_degrees(),
                "rmsd_A":f.rms,"max_A":f.max,"cartesian_rotation":rows(f.rotation),"translation_A":f.shift.as_slice(),
                "fractional_rotation":rows(r),"fractional_translation":t.as_slice(),"equivalent_space_group_operation":sym.map(|v|v+1),
                "correspondence":labels}))
        }
    }
    fits.sort_by(|x, y| {
        x["rmsd_A"]
            .as_f64()
            .unwrap()
            .total_cmp(&y["rmsd_A"].as_f64().unwrap())
    });
    (!fits.is_empty()).then(|| {
        json!({"from":first.id,"to":second.id,"internal":internal,"heavy_sites":n,
        "mappings":q.solutions,"search_complete":q.visits<180_000,"fits":fits})
    })
}
pub fn nonsym(
    m: &Model,
    g: &Graph,
    fragments: &[Fragment],
    tol: f64,
    r: &mut Report,
) -> Result<()> {
    let mut out = Vec::new();
    let candidates = fragments
        .iter()
        .filter(|f| f.dimension == 0 && (3..=350).contains(&f.heavy(m).len()))
        .collect::<Vec<_>>();
    ensure!(
        candidates.len() < 1500,
        "too many molecular fragments for pair search"
    );
    let mut comparisons = 0;
    'pairs: for (i, a) in candidates.iter().enumerate() {
        for b in &candidates[i..] {
            if a.heavy(m).len() != b.heavy(m).len() {
                continue;
            }
            comparisons += 1;
            if comparisons > 4000 {
                r.note("Noncrystallographic comparison stopped at 4000 fragment pairs");
                break 'pairs;
            }
            if let Some(v) = match_fragments(m, g, a, b, tol) {
                out.push(v)
            }
        }
    }
    r.count(
        "nonsym_pairs",
        out.iter().filter(|v| v["internal"] == false).count(),
    );
    r.count(
        "molecular_symmetries",
        out.iter().filter(|v| v["internal"] == true).count(),
    );
    r.put("molecular_fits", out);
    Ok(())
}
