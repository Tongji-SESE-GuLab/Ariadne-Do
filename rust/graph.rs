//! Periodic graph: image identities and signed translations are retained.
//! Network dimension is the rank of cycle translations in a component.
use crate::{cif::Block, lattice::*, model::*, report::Report};
use anyhow::{Result, ensure};
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet, VecDeque};

#[derive(Debug, Clone, Copy)]
pub struct Edge {
    pub to: usize,
    pub s: H,
    pub d: f64,
    pub delta: V,
}
impl Edge {
    pub fn reverse(&self, from: usize) -> Self {
        Self {
            to: from,
            s: self.s.map(|v| -v),
            d: self.d,
            delta: -self.delta,
        }
    }
}
pub fn add(a: H, b: H) -> H {
    std::array::from_fn(|i| a[i] + b[i])
}
pub fn sub(a: H, b: H) -> H {
    std::array::from_fn(|i| a[i] - b[i])
}
pub fn insert_vector(basis: &mut Vec<H>, v: H) {
    if v == [0; 3] || basis.len() >= 3 {
        return;
    }
    let independent = match basis.len() {
        0 => true,
        1 => vec(basis[0]).cross(&vec(v)).norm() > 1e-6,
        _ => vec(basis[0]).cross(&vec(basis[1])).dot(&vec(v)).abs() > 1e-6,
    };
    if independent {
        basis.push(v)
    }
}
/// Row Hermite form for subgroups of Z³. Keeping the integral period
/// distinguishes separate interpenetrating networks whose real spans coincide.
type Period = [i64; 3];
fn residue(basis: &[Period], mut h: Period) -> Period {
    for row in basis {
        let k = row.iter().position(|&q| q != 0).unwrap();
        let factor = h[k].div_euclid(row[k]);
        for t in k..3 {
            h[t] -= factor * row[t]
        }
    }
    h
}
fn period_insert(basis: &mut Vec<Period>, h: H) {
    if h == [0; 3] {
        return;
    }
    let mut v = residue(basis, h.map(i64::from));
    if v == [0; 3] {
        return;
    }
    let mut j = 0;
    for k in 0..3 {
        if v[k] == 0 {
            if j < basis.len() && basis[j][k] != 0 {
                j += 1
            }
            continue;
        }
        if j == basis.len() || basis[j][k] == 0 {
            if v[k] < 0 {
                v = v.map(|x| -x)
            }
            basis.insert(j, v);
            break;
        }
        let mut row = basis[j];
        while v[k] != 0 {
            let q = row[k] / v[k];
            let rem = std::array::from_fn(|a| row[a] - q * v[a]);
            row = v;
            v = rem;
        }
        if row[k] < 0 {
            row = row.map(|x| -x)
        }
        basis[j] = row;
        j += 1;
    }
    for i in (0..basis.len()).rev() {
        basis[i] = residue(&basis[i + 1..], basis[i])
    }
}
#[cfg(test)]
mod periods {
    use super::*;
    #[test]
    fn independent_translates() {
        let mut v = vec![];
        for h in [[2, 2, 0], [0, 4, 2], [0, 0, 2], [0, 6, 2], [3, 3, 2]] {
            period_insert(&mut v, h)
        }
        assert_eq!(v, [[1, 1, 0], [0, 2, 0], [0, 0, 2]]);
        assert_eq!(residue(&v, [3, 1, -2]), [0; 3]);
        assert_ne!(residue(&v, [1, 0, 0]), [0; 3]);
        let mut b = vec![];
        for h in [[0, 0, 3], [0, 2, -1], [-4, 0, 0], [0, 1, 0]] {
            period_insert(&mut b, h)
        }
        assert_eq!(b, [[4, 0, 0], [0, 1, 0], [0, 0, 1]]);
    }
}
pub struct Graph {
    pub adj: Vec<Vec<Edge>>,
    pub component: Vec<usize>,
    pub offset: Vec<H>,
    pub basis: Vec<Vec<Period>>,
    pub size: Vec<usize>,
}
/// Reciprocal cell heights bound every fractional projection of a Cartesian
/// sphere. One adjacent bin on each side suffices, even in triclinic cells.
/// Compact indexed linked lists avoid a hash lookup for each neighbour cell.
/// The sparse representation is used for tiny tolerances and vacuum cells.
pub struct Bins {
    dim: H,
    heads: Vec<u32>,
    sparse: HashMap<H, u32>,
    next: Vec<u32>,
}
impl Bins {
    pub fn new(m: &Model, r: f64) -> Self {
        Self::from_points(&m.c, r, m.images.iter().map(|im| im.p))
    }
    pub fn from_points(
        c: &Cell,
        r: f64,
        points: impl ExactSizeIterator<Item = V> + DoubleEndedIterator,
    ) -> Self {
        let dim: H =
            std::array::from_fn(|i| (1. / (r * c.recip[i] + 1e-10)).floor().clamp(1., 1e6) as i32);
        let n = points.len();
        let len = dim
            .into_iter()
            .map(|x| x as usize)
            .fold(1, usize::saturating_mul);
        let dense = len <= n.saturating_mul(48).clamp(4096, 8_000_000);
        let mut bins = Self {
            dim,
            heads: vec![0; if dense { len } else { 0 }],
            sparse: HashMap::new(),
            next: vec![0; n],
        };
        // Use one-based links so the zero-initialised head is empty. Insert
        // in reverse order to make image ties deterministic.
        for (j, p) in points.enumerate().rev() {
            let h = bins.index(p);
            let head = if dense {
                let k = bins.linear(h);
                &mut bins.heads[k]
            } else {
                bins.sparse.entry(h).or_default()
            };
            bins.next[j] = *head;
            *head = (j + 1) as u32;
        }
        bins
    }
    #[inline]
    fn linear(&self, h: H) -> usize {
        ((h[0] as usize * self.dim[1] as usize + h[1] as usize) * self.dim[2] as usize)
            + h[2] as usize
    }
    #[inline]
    fn index(&self, p: V) -> H {
        std::array::from_fn(|i| {
            let v = (p[i] * self.dim[i] as f64).floor() as i32;
            if (0..self.dim[i]).contains(&v) {
                v
            } else {
                v.rem_euclid(self.dim[i])
            }
        })
    }
    pub fn neighbors(&self, p: V, mut f: impl FnMut(usize)) {
        let h = self.index(p);
        let near = |a: usize| {
            let u = h[a];
            let n = self.dim[a];
            [
                if u == 0 { n - 1 } else { u - 1 },
                u,
                if u + 1 == n { 0 } else { u + 1 },
            ]
        };
        let (a, b, c) = (near(0), near(1), near(2));
        for &i in &a[..3.min(self.dim[0] as usize)] {
            for &j in &b[..3.min(self.dim[1] as usize)] {
                for &k in &c[..3.min(self.dim[2] as usize)] {
                    let key = [i, j, k];
                    let mut id = if self.heads.is_empty() {
                        self.sparse.get(&key).copied().unwrap_or(0)
                    } else {
                        self.heads[self.linear(key)]
                    };
                    while id != 0 {
                        let at = (id - 1) as usize;
                        f(at);
                        id = self.next[at]
                    }
                }
            }
        }
    }
}
/// Reconstruct only explicitly assigned metal–metal bonds, including their
/// symmetry orbit. A short metal separation alone is not a bond assignment.
fn metal_edges(m: &Model, b: &Block, adj: &mut [Vec<Edge>]) -> Result<()> {
    let mut lookup = Vec::<Vec<usize>>::new();
    let mut used = HashSet::new();
    for row in 0..b.col("geom_bond_distance").len() {
        let ends = ["1", "2"].map(|j| b.row(&format!("geom_bond_atom_site_label_{j}"), row));
        if !ends.iter().all(|label| {
            m.atom_id(label)
                .is_ok_and(|i| m.atoms[i].e().metal && m.atoms[i].occ > 0.)
        }) {
            continue;
        }
        let [Ok(left), Ok(right)] = [0, 1].map(|i| {
            crate::geometry::point(
                m,
                b,
                ends[i],
                b.row(&format!("geom_bond_site_symmetry_{}", i + 1), row),
            )
        }) else {
            continue;
        };
        if m.atoms[left.site].exclusive(&m.atoms[right.site]) {
            continue;
        }
        let length = (m.c.a * (left.frac - right.frac)).norm();
        let value = b.n("geom_bond_distance", row);
        let tol = (4. * crate::cif::su(b.row("geom_bond_distance", row)))
            .clamp(0.015, 0.08)
            .max(0.015);
        if !(1.2..=5.5).contains(&length) || !value.is_finite() || (length - value).abs() > tol {
            continue;
        }
        if lookup.is_empty() {
            lookup = vec![Vec::new(); m.atoms.len()];
            for (i, im) in m.images.iter().enumerate() {
                lookup[im.site].push(i)
            }
        }
        for op in &m.ops {
            let locate = |site: usize, q: V| {
                lookup[site].iter().find_map(|&i| {
                    let delta = q - m.images[i].p;
                    let shift = delta.map(f64::round);
                    ((m.c.a * (delta - shift)).norm() < 0.002)
                        .then(|| (i, shift.map(|v| v as i32).into()))
                })
            };
            let (Some((i, a)), Some((j, b))) = (
                locate(left.site, op.apply(left.frac)),
                locate(right.site, op.apply(right.frac)),
            ) else {
                continue;
            };
            let s = sub(b, a);
            let key = (i, j, s).min((j, i, s.map(|x| -x)));
            if !used.insert(key) {
                continue;
            }
            ensure!(used.len() < 500_000, "too many metal–metal links");
            let delta = m.c.a * (m.images[j].p + vec(s) - m.images[i].p);
            let e = Edge {
                to: j,
                s,
                d: delta.norm(),
                delta,
            };
            adj[i].push(e);
            adj[j].push(e.reverse(i));
        }
    }
    Ok(())
}
#[derive(Default)]
struct Radii {
    cov: BTreeMap<String, f64>,
    cut: BTreeMap<(usize, usize), f64>,
}
impl Radii {
    fn parse(path: &str, r: &mut Report) -> Result<Self> {
        let map: BTreeMap<String, f64> = serde_json::from_str(&crate::files::read(path)?)?;
        let mut out = Self::default();
        let valid = |s: &str| -> Result<String> {
            let s = s.trim();
            element(s, false)
                .filter(|v| s.eq_ignore_ascii_case(v))
                .ok_or_else(|| anyhow::anyhow!("unknown element {s}"))
        };
        for (key, &value) in &map {
            if let Some((a, b)) = key.split_once('-') {
                ensure!((0.0..=10.).contains(&value), "pair cutoff outside 0–10 Å");
                let i = ELEMENTS[&valid(a)?].z;
                let j = ELEMENTS[&valid(b)?].z;
                ensure!(
                    out.cut.insert((i.min(j), i.max(j)), value).is_none(),
                    "repeated element pair {key}"
                )
            } else {
                ensure!(
                    value > 0. && value <= 4.,
                    "covalent radii must be positive and no larger than 4 Å"
                );
                ensure!(
                    out.cov.insert(valid(key)?, value).is_none(),
                    "repeated element {key}"
                )
            }
        }
        r.put("bond_radii_A", map);
        Ok(out)
    }
    fn pair(&self, x: &Atom, y: &Atom) -> Option<f64> {
        let a = x.e().z;
        let b = y.e().z;
        self.cut.get(&(a.min(b), a.max(b))).copied()
    }
    fn cov(&self, x: &Atom) -> f64 {
        self.cov.get(&x.el).copied().unwrap_or_else(|| x.e().cov)
    }
}
/// Covalent radii in hundredths of Å, in atomic number order. Measured
/// from LIST RADII with one fully occupied site of each element, release
/// 230426. Zero denotes a missing radius. Only the validation graph uses
/// this contact convention. The analysis graph uses the user's radii.
pub(crate) fn validation_radius(x: &Atom) -> f64 {
    const PM: [u8; 99] = [
        0, 35, 0, 68, 35, 83, 68, 68, 68, 64, 0, 97, 110, 135, 120, 105, 104, 99, 0, 133, 99, 144,
        147, 133, 135, 135, 135, 123, 150, 152, 145, 126, 127, 121, 122, 121, 0, 147, 112, 178,
        156, 148, 147, 135, 150, 145, 150, 159, 169, 163, 165, 146, 149, 160, 140, 167, 134, 187,
        183, 182, 181, 180, 180, 199, 179, 176, 175, 174, 173, 172, 194, 172, 157, 143, 137, 160,
        150, 132, 150, 150, 170, 164, 197, 172, 168, 0, 0, 0, 190, 188, 179, 161, 175, 170, 153,
        175, 175, 175, 175,
    ];
    match PM.get(x.e().z) {
        None | Some(0) => x.e().cov,
        Some(&n) => n as f64 / 100.,
    }
}
pub fn list_radii(a: &crate::options::Args, r: &mut Report) -> Result<()> {
    if let Some(path) = &a.bond_radii {
        Radii::parse(path, r)?;
    }
    Ok(())
}
type BondKey = (usize, usize, H);
fn key(i: usize, j: usize, s: H) -> BondKey {
    (i, j, s).min((j, i, s.map(|x| -x)))
}
fn edit_edges(
    m: &Model,
    b: &Block,
    a: &crate::options::Args,
    adj: &mut [Vec<Edge>],
    r: &mut Report,
) -> Result<()> {
    if a.join.is_empty() && a.detach.is_empty() {
        return Ok(());
    }
    let mut sites = vec![Vec::new(); m.atoms.len()];
    for (i, im) in m.images.iter().enumerate() {
        sites[im.site].push(i)
    }
    let locate = |id: usize, p: V| -> Result<(usize, H)> {
        sites[id]
            .iter()
            .find_map(|&k| {
                let d = p - m.images[k].p;
                let s = ivec(d);
                ((m.c.a * (d - vec(s))).norm() < 0.0021).then_some((k, s))
            })
            .ok_or_else(|| anyhow::anyhow!("unable to find image of {}", m.atoms[id].label))
    };
    let mut seen = BTreeMap::new();
    let mut log = Vec::new();
    for (joining, pairs) in [(false, &a.detach), (true, &a.join)] {
        for raw in pairs {
            let labels = raw.split(',').map(str::trim).collect::<Vec<_>>();
            ensure!(
                labels.len() == 2,
                "specify a pair of labels per --join or --detach"
            );
            let p = crate::geometry::selected(m, b, &labels)?;
            let (x, y) = (&m.atoms[p[0].site], &m.atoms[p[1].site]);
            ensure!(
                !x.exclusive(y) && x.occ > 0. && y.occ > 0.,
                "incompatible or vacant sites in {raw}"
            );
            let length = (m.c.a * (p[0].frac - p[1].frac)).norm();
            ensure!(
                (0.1..=100.).contains(&length),
                "invalid bond {raw}, provide explicit symmetry images"
            );
            let mut orbit = BTreeSet::new();
            for op in &m.ops {
                let (i, u) = locate(p[0].site, op.apply(p[0].frac))?;
                let (j, v) = locate(p[1].site, op.apply(p[1].frac))?;
                orbit.insert(key(i, j, sub(v, u)));
            }
            let mut n = 0;
            for &(i, j, s) in &orbit {
                ensure!(
                    seen.insert((i, j, s), joining)
                        .is_none_or(|prev| prev == joining),
                    "conflicting bond edits for {raw}"
                );
                let exists = adj[i].iter().any(|e| e.to == j && e.s == s);
                if exists == joining {
                    continue;
                }
                if joining {
                    let delta = m.c.a * (m.images[j].p + vec(s) - m.images[i].p);
                    let edge = Edge {
                        to: j,
                        s,
                        delta,
                        d: delta.norm(),
                    };
                    adj[i].push(edge);
                    adj[j].push(edge.reverse(i))
                } else {
                    adj[i].retain(|e| e.to != j || e.s != s);
                    adj[j].retain(|e| e.to != i || e.s != s.map(|x| -x));
                }
                n += 1;
            }
            log.push(json!({"action":if joining{"join"}else{"detach"},"pair":labels,"distance_A":length,
                "orbit":orbit.len(),"changed_edges":n,"fractional":p.iter().map(|pt|pt.frac.as_slice()).collect::<Vec<_>>()}))
        }
    }
    r.put("connectivity_edits", log);
    Ok(())
}
impl Graph {
    #[cfg(test)]
    pub fn build(m: &Model, b: &Block) -> Result<Self> {
        Self::assemble(m, b, None, false, &mut Report::default())
    }
    pub fn configured(
        m: &Model,
        b: &Block,
        a: &crate::options::Args,
        r: &mut Report,
    ) -> Result<Self> {
        Self::assemble(m, b, Some(a), false, r)
    }
    pub fn compatibility(
        m: &Model,
        b: &Block,
        a: &crate::options::Args,
        r: &mut Report,
    ) -> Result<Self> {
        r.info("validation_connectivity","Rigid bond, Ueq, contact and expected bond counts use LIST RADII covalent radii with 0.40 Å margin. Cu–O/N neighbours have an extra 0.35 Å range. Other geometry uses the analysis graph.");
        Self::assemble(m, b, Some(a), true, r)
    }
    fn assemble(
        m: &Model,
        b: &Block,
        config: Option<&crate::options::Args>,
        compat: bool,
        r: &mut Report,
    ) -> Result<Self> {
        let radii = if let Some(p) = config.and_then(|a| a.bond_radii.as_ref()) {
            Radii::parse(p, r)?
        } else {
            Radii::default()
        };
        let n = m.images.len();
        ensure!(
            n <= 150_000 && m.c.recip.max() < 2.,
            "unreasonable periodic graph size or spacing"
        );
        let mut shells: BTreeMap<(usize, usize), Vec<f64>> = BTreeMap::new();
        let mut reported_mc = HashSet::new();
        let mut reported_mh = BTreeMap::new();
        for i in 0..b.col("geom_bond_distance").len() {
            let (Ok(mut u), Ok(mut v)) = (
                m.atom_id(b.row("geom_bond_atom_site_label_1", i)),
                m.atom_id(b.row("geom_bond_atom_site_label_2", i)),
            ) else {
                continue;
            };
            if m.atoms[v].e().metal {
                std::mem::swap(&mut u, &mut v)
            }
            let d = b.n("geom_bond_distance", i);
            if m.atoms[u].e().metal && m.atoms[v].el == "C" {
                reported_mc.insert((u, v));
            }
            if m.atoms[u].e().metal && m.atoms[v].h() && (0.6..=2.7).contains(&d) {
                reported_mh.entry((u, v)).or_insert_with(Vec::new).push(d);
            }
            if m.atoms[u].e().metal && !m.atoms[v].e().metal && (1.2..3.5).contains(&d) {
                shells.entry((u, m.atoms[v].e().z)).or_default().push(d)
            }
        }
        let mut adj = vec![Vec::new(); n];
        let reach = radii
            .cut
            .values()
            .copied()
            .fold(5.8_f64, f64::max)
            .max(2. * m.atoms.iter().map(|x| radii.cov(x)).fold(0., f64::max) + 0.45);
        let bins = Bins::new(m, reach);
        let mut edges = 0;
        for (i, a) in m.images.iter().enumerate() {
            let x = m.atom(i);
            if x.occ <= 0. {
                continue;
            }
            bins.neighbors(a.p, |j| {
                if j < i || edges >= 4_000_000 {
                    return;
                }
                let y = m.atom(j);
                let pair = radii.pair(x, y);
                if y.occ <= 0.
                    || x.exclusive(y)
                    || pair.is_none() && (x.h() && y.h() || x.e().metal && y.e().metal)
                {
                    return;
                }
                let metal = x.e().metal || y.e().metal;
                let mut cut = radii.cov(x) + radii.cov(y) + if metal { 0.45 } else { 0.34 };
                if compat {
                    let cu =
                        |a: &Atom, b: &Atom| a.el == "Cu" && matches!(b.el.as_str(), "N" | "O");
                    cut = validation_radius(x)
                        + validation_radius(y)
                        + 0.4
                        + if cu(x, y) || cu(y, x) { 0.35 } else { 0. };
                } else if metal {
                    let k = if x.e().metal {
                        (a.site, y.e().z)
                    } else {
                        (m.images[j].site, x.e().z)
                    };
                    if let Some(ds) = shells.get(&k) {
                        let mx = ds.iter().copied().fold(0f64, f64::max);
                        if ds.len() >= 3 {
                            cut = cut.min(mx + 0.16)
                        }
                        cut = cut.max(mx + 0.025)
                    }
                }
                let mh = if metal && (x.h() || y.h()) {
                    let pair = if x.h() {
                        (m.images[j].site, a.site)
                    } else {
                        (a.site, m.images[j].site)
                    };
                    reported_mh.get(&pair)
                } else {
                    None
                };
                if x.h() || y.h() {
                    cut = mh.map_or(cut.min(1.30), |ds| {
                        ds.iter().copied().fold(1.3, f64::max) + 0.03
                    })
                }
                if let Some(limit) = pair {
                    cut = limit
                }
                m.c.shifts(m.images[j].p - a.p, cut, |s, delta, d| {
                    if d < 0.40
                        || i == j && s <= [0; 3]
                        || pair.is_none()
                            && d > 1.30
                            && mh.is_some_and(|ds| ds.iter().all(|&x| (x - d).abs() > 0.03))
                    {
                        return;
                    }
                    // Negative PART excludes symmetry-generated connections.
                    // User pair overrides and explicit --join remain authoritative.
                    if pair.is_none() && m.split_images(i, j, s) {
                        return;
                    }
                    let edge = Edge { to: j, s, d, delta };
                    adj[i].push(edge);
                    adj[j].push(edge.reverse(i));
                    edges += 1
                })
            });
            ensure!(edges < 4_000_000, "too many periodic edges")
        }
        // In chelating carboxylates the central carbon lies inside the large
        // metal + covalent-radius cutoff. Remove that through-ligand edge when
        // the same physical donor makes the shorter M-X contact. Keep reported
        // M-C bonds, including their symmetry-generated copies.
        let mut rejected = HashSet::new();
        for (i, nb) in adj.iter().enumerate() {
            if !m.atom(i).e().metal {
                continue;
            }
            for e in nb {
                if radii.pair(m.atom(i), m.atom(e.to)).is_some()
                    || m.atom(e.to).el != "C"
                    || e.d < 2.36
                    || reported_mc.contains(&(m.images[i].site, m.images[e.to].site))
                {
                    continue;
                }
                let donors = adj[e.to]
                    .iter()
                    .filter(|y| matches!(m.atom(y.to).el.as_str(), "O" | "S" | "N") && y.d < 1.85)
                    .collect::<Vec<_>>();
                if donors.len() >= 2
                    && donors.iter().any(|f| {
                        nb.iter()
                            .any(|y| y.to == f.to && y.s == add(e.s, f.s) && y.d + 0.18 < e.d)
                    })
                {
                    rejected.insert((i, e.to, e.s));
                    rejected.insert((e.to, i, e.s.map(|x| -x)));
                }
            }
        }
        if !rejected.is_empty() {
            for (i, nb) in adj.iter_mut().enumerate() {
                nb.retain(|e| !rejected.contains(&(i, e.to, e.s)))
            }
        }
        if !compat {
            metal_edges(m, b, &mut adj)?;
        }
        if !radii.cut.is_empty() {
            for (i, ns) in adj.iter_mut().enumerate() {
                ns.retain(|e| {
                    radii
                        .pair(m.atom(i), m.atom(e.to))
                        .is_none_or(|cut| e.d <= cut + 1e-9)
                });
                ns.sort_by_key(|e| (e.to, e.s));
                ns.dedup_by_key(|e| (e.to, e.s))
            }
        }
        if let Some(a) = config {
            edit_edges(m, b, a, &mut adj, r)?
        }
        for list in &mut adj {
            list.sort_by(|a, b| {
                a.d.total_cmp(&b.d)
                    .then(a.to.cmp(&b.to))
                    .then(a.s.cmp(&b.s))
            })
        }
        Ok(Self::from_adj(adj))
    }
    pub fn from_adj(adj: Vec<Vec<Edge>>) -> Self {
        let n = adj.len();
        let mut component = vec![usize::MAX; n];
        let mut offset = vec![[0; 3]; n];
        let mut basis = Vec::new();
        let mut size = Vec::new();
        for start in 0..n {
            if component[start] != usize::MAX {
                continue;
            }
            let id = basis.len();
            component[start] = id;
            let mut queue = VecDeque::from([start]);
            let mut rank = Vec::new();
            let mut count = 0;
            while let Some(i) = queue.pop_front() {
                count += 1;
                for e in &adj[i] {
                    let pos = add(offset[i], e.s);
                    if component[e.to] == usize::MAX {
                        component[e.to] = id;
                        offset[e.to] = pos;
                        queue.push_back(e.to);
                    } else {
                        period_insert(&mut rank, sub(pos, offset[e.to]))
                    }
                }
            }
            basis.push(rank);
            size.push(count)
        }
        Self {
            adj,
            component,
            offset,
            basis,
            size,
        }
    }
    pub fn dimension(&self) -> usize {
        self.basis.iter().map(Vec::len).max().unwrap_or(0)
    }
    pub fn length(&self) -> usize {
        self.adj.iter().map(Vec::len).sum::<usize>() / 2
    }
    pub fn connected(&self, i: usize, j: usize, s: H) -> bool {
        self.adj[i].iter().any(|e| e.to == j && e.s == s)
    }
    pub fn instance(&self, i: usize, s: H) -> Period {
        residue(
            &self.basis[self.component[i]],
            sub(s, self.offset[i]).map(i64::from),
        )
    }
    pub fn intra(&self, i: usize, j: usize, s: H) -> bool {
        self.component[i] == self.component[j] && self.instance(i, [0; 3]) == self.instance(j, s)
    }
    pub fn metal_free(&self, m: &Model) -> Self {
        let adj = self
            .adj
            .iter()
            .enumerate()
            .map(|(i, all)| {
                all.iter()
                    .copied()
                    .filter(|e| !m.atom(i).e().metal && !m.atom(e.to).e().metal)
                    .collect()
            })
            .collect();
        Self::from_adj(adj)
    }
    pub fn summarize(&self, m: &Model, r: &mut Report, full: bool) {
        r.count("network_dimension", self.dimension());
        r.count("connected_components", self.basis.len());
        r.count("bonds_cell", self.length());
        if self.dimension() > 0 && r.era() >= 201101 {
            r.plat(
                4,
                'G',
                format!(
                    "Polymeric structure with maximum dimension {}",
                    self.dimension()
                ),
            )
        }
        let lig = self.metal_free(m);
        let mut metals = Vec::new();
        for (id, &i) in m.origin.iter().enumerate() {
            let x = &m.atoms[id];
            if !x.e().metal {
                continue;
            }
            let mut nb = Vec::new();
            let mut directions = Vec::new();
            let mut moieties = BTreeSet::new();
            let mut bvs = 0.;
            let mut all_o = true;
            let r0 = match x.el.as_str() {
                "Zn" => 1.704,
                "Cu" => 1.679,
                "Co" => 1.692,
                "Ni" => 1.654,
                "Cd" => 1.904,
                "Mn" => 1.790,
                "Fe" => 1.734,
                _ => 0.,
            };
            for e in &self.adj[i] {
                let y = m.atom(e.to);
                if y.h() {
                    continue;
                }
                directions.push(e.delta / e.d);
                let cid = lig.component[e.to];
                let image = lig.instance(e.to, e.s);
                if !y.e().metal {
                    moieties.insert((cid, image));
                }
                all_o &= y.el == "O";
                bvs += y.occ * ((r0 - e.d) / 0.37).exp();
                nb.push(json!({"site":m.trace(e.to,e.s),"distance_A":e.d,"occupancy":y.occ,"metal_bond":y.e().metal,
                    "ligand":(!y.e().metal).then_some(cid+1),"ligand_translation":(!y.e().metal).then_some(image),"ligand_dimension":(!y.e().metal).then_some(lig.basis[cid].len())}));
            }
            let mut ang = Vec::new();
            for (j, v) in directions.iter().enumerate() {
                for w in directions.iter().skip(j + 1) {
                    ang.push(angle(*v, *w))
                }
            }
            ang.sort_by(|a, b| b.total_cmp(a));
            let cn = nb.len();
            let tau = if cn == 5 {
                Some((ang[0] - ang[1]) / 60.)
            } else if cn == 4 {
                Some((360. - ang[0] - ang[1]) / 141.)
            } else {
                None
            };
            let bvs = (all_o && r0 > 0. && cn > 0).then_some(bvs);
            r.count(&format!("CN_{}", x.label), cn);
            if let Some(v) = bvs {
                r.metric(&format!("BVS_II_{}", x.label), v)
            }
            metals.push(json!({"atom":x.label,"coordination":cn,"ligand_instances":moieties.len(),"neighbors":nb,"angles_deg":ang,"tau":tau,"bvs_MII_O":bvs}));
        }
        if full {
            r.put("coordination", metals);
            let mut components = Vec::new();
            for (i, basis) in self.basis.iter().enumerate() {
                components.push(json!({"id":i+1,"size":self.size[i],"dimension":basis.len(),"cycle_vectors":basis}));
            }
            r.put("components", components);
            let mut fragments = BTreeMap::<usize, Vec<Value>>::new();
            for (i, im) in m.images.iter().enumerate() {
                if !m.atom(i).e().metal {
                    let cid = lig.component[i];
                    fragments.entry(cid).or_default().push(
                        json!({"site":m.trace(i,lig.offset[i]),"element":m.atoms[im.site].el}),
                    );
                }
            }
            let mut groups = Vec::new();
            for (cid, atoms) in fragments {
                groups.push(json!({"id":cid+1,"dimension":lig.basis[cid].len(),"size":atoms.len(),"atoms":atoms}));
            }
            r.put("ligands_and_guests", groups)
        }
    }
    pub fn heavy_population(&self, m: &Model) -> Vec<f64> {
        // Count simultaneous atoms. Three split orientations of one PF6
        // anion still contribute six fluorines to the physical residue.
        let mut heavy = vec![0.; self.basis.len()];
        for (i, &g) in self.component.iter().enumerate() {
            let a = m.atom(i);
            if !a.h() {
                heavy[g] += a.occ
            }
        }
        heavy
    }
    pub fn component_class(&self, m: &Model, heavy: &[f64]) -> Vec<bool> {
        let mut metal = vec![false; self.basis.len()];
        for (i, &g) in self.component.iter().enumerate() {
            let a = m.atom(i);
            if a.e().metal && a.occ > 0. {
                metal[g] = true
            }
        }
        let largest = heavy.iter().copied().fold(0., f64::max);
        let network = self.dimension() > 0;
        (0..metal.len())
            .map(|g| {
                self.basis[g].is_empty()
                    && !metal[g]
                    && largest >= 15.
                    && (heavy[g] < 10.
                        || network && heavy[g] <= 24. && heavy[g] * 2. <= largest + 0.01)
            })
            .collect()
    }
    /// Shortest closed periodic circuits. Require equal start and end images,
    /// so a path winding into the next cell is never reported as a ring.
    pub fn rings(&self, m: &Model, max_len: usize) -> Vec<Value> {
        let mut seen = HashSet::new();
        let mut rings = Vec::new();
        let mut budget = 1_000_000usize;
        for &start in &m.origin {
            if m.atom(start).h() {
                continue;
            }
            for e in &self.adj[start] {
                if m.atom(e.to).h() {
                    continue;
                }
                let mut q = VecDeque::from([vec![(start, [0; 3]), (e.to, e.s)]]);
                let mut visited = HashSet::from([(e.to, e.s)]);
                'bfs: while let Some(path) = q.pop_front() {
                    if budget == 0 {
                        return rings;
                    }
                    budget -= 1;
                    let &(last, h) = path.last().unwrap();
                    for edge in &self.adj[last] {
                        if m.atom(edge.to).h() {
                            continue;
                        }
                        let node = (edge.to, add(h, edge.s));
                        if node == (start, [0; 3]) && path.len() >= 3 {
                            let mut key = path.clone();
                            key.sort();
                            let base = key[0].1;
                            for v in &mut key {
                                v.1 = sub(v.1, base)
                            }
                            if seen.insert(key) {
                                let xyz: Vec<_> = path
                                    .iter()
                                    .map(|&(i, h)| m.c.a * (m.images[i].p + vec(h)))
                                    .collect();
                                let points =
                                    path.iter().map(|&(i, h)| m.trace(i, h)).collect::<Vec<_>>();
                                rings.push(json!({"size":points.len(),"sites":points,"geometry":crate::geometry::ring_stats(&xyz)}));
                            }
                            break 'bfs;
                        }
                        if path.len() < max_len && node != (start, [0; 3]) && visited.insert(node) {
                            let mut p = path.clone();
                            p.push(node);
                            q.push_back(p)
                        }
                    }
                }
            }
        }
        rings
    }
}

/// Canonical oriented bond under the space group and common translations.
/// Distinct but equal-length contacts between two ASU labels remain distinct
/// unless a group operation relates their two endpoints simultaneously.
pub fn bond_orbit(m: &Model, i: usize, e: &Edge) -> (usize, usize, [i64; 6]) {
    let a = &m.images[i];
    let b = &m.images[e.to];
    bond_orbit_at(m, a.site, a.p, b.site, b.p + vec(e.s))
}
pub(crate) fn bond_orbit_at(m: &Model, a: usize, p: V, b: usize, q: V) -> (usize, usize, [i64; 6]) {
    let mut key = [i64::MAX; 6];
    let mut reduce = |u: V, v: V| {
        for op in &m.ops {
            let start = op.apply(u);
            let d = op.rot.cast::<f64>() * (v - u);
            let k = std::array::from_fn(|j| {
                if j < 3 {
                    ((start[j] * 1e8).round() as i64).rem_euclid(100_000_000)
                } else {
                    (d[j - 3] * 1e8).round() as i64
                }
            });
            key = key.min(k)
        }
    };
    if a <= b {
        reduce(p, q)
    }
    if b <= a {
        reduce(q, p)
    }
    (a.min(b), a.max(b), key)
}

#[cfg(test)]
mod metal_tests {
    use super::*;
    #[test]
    fn translated_metal_link_is_unique_per_symmetry_orbit() {
        let text = "data_cluster
_cell_length_a 10
_cell_length_b 11
_cell_length_c 12
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_space_group_name_H-M_alt 'P -1'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Sn1 Sn .88 .31 .24
Sn2 Sn .18 .31 .24
loop_
_geom_bond_atom_site_label_1
_geom_bond_atom_site_label_2
_geom_bond_site_symmetry_2
_geom_bond_distance
Sn1 Sn2 1_655 3.000(4)
Sn2 Sn1 1_455 3.000(4)
";
        let b = crate::cif::parse(text).unwrap().remove(0);
        let m = Model::make(&b, &mut Report::default()).unwrap();
        let g = Graph::build(&m, &b).unwrap();
        assert_eq!(g.length(), 2);
        assert_eq!(g.dimension(), 0);
        assert!(
            g.adj
                .iter()
                .all(|row| row.len() == 1 && (row[0].d - 3.).abs() < 1e-8)
        );
        let mut r = Report::default();
        g.summarize(&m, &mut r, true);
        assert_eq!(r.data["coordination"][0]["ligand_instances"], 0);
        let b = crate::cif::parse(&text.replace("3.000(4)", "2.700(4)"))
            .unwrap()
            .remove(0);
        assert_eq!(Graph::build(&m, &b).unwrap().length(), 0)
    }
}
