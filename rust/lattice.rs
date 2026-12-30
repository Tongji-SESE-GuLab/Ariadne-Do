//! Direct and reciprocal metrics. Operations have integer rotations and
//! translations in twenty-fourths to avoid drift in closure and extinctions.
use crate::{cif::Block, report::Report};
use anyhow::{Context, Result, bail, ensure};
use nalgebra::{Matrix3, Vector3};
use serde::{Deserialize, Serialize};
use std::{
    collections::{BTreeMap, HashSet},
    sync::LazyLock,
};

pub type V = Vector3<f64>;
pub type M = Matrix3<f64>;
pub type H = [i32; 3];
pub type IM = Matrix3<i32>;
pub fn vec(h: H) -> V {
    V::new(h[0] as f64, h[1] as f64, h[2] as f64)
}
pub fn ivec(v: V) -> H {
    v.map(|x| x.round() as i32).into()
}
pub fn wrap(v: V) -> V {
    v.map(|v| v.rem_euclid(1.))
}
pub fn angle(a: V, b: V) -> f64 {
    (a.dot(&b) / (a.norm() * b.norm()))
        .clamp(-1., 1.)
        .acos()
        .to_degrees()
}
pub fn torsion(a: V, b: V, c: V, d: V) -> f64 {
    let axis = (c - b).normalize();
    let n1 = (b - a).cross(&axis);
    let n2 = axis.cross(&(d - c));
    if n1.norm() < 1e-10 || n2.norm() < 1e-10 {
        return f64::NAN;
    }
    axis.dot(&n1.cross(&n2)).atan2(n1.dot(&n2)).to_degrees()
}
pub fn det(m: IM) -> i32 {
    m.column(0).cross(&m.column(1)).dot(&m.column(2))
}
pub fn rows(m: M) -> [[f64; 3]; 3] {
    std::array::from_fn(|i| std::array::from_fn(|j| m[(i, j)]))
}
pub fn irows(m: IM) -> [H; 3] {
    std::array::from_fn(|i| std::array::from_fn(|j| m[(i, j)]))
}

#[derive(Debug, Deserialize)]
pub struct Element {
    pub z: usize,
    pub mass: f64,
    pub metal: bool,
    pub cov: f64,
    pub vdw: f64,
    pub it: Option<[f64; 9]>,
    pub disp: Vec<[f64; 3]>,
}
pub static ELEMENTS: LazyLock<BTreeMap<String, Element>> =
    LazyLock::new(|| serde_json::from_str(include_str!("../assets/elements.json")).unwrap());
pub fn element(s: &str, from_label: bool) -> Option<String> {
    let letters: String = s
        .trim()
        .trim_start_matches(|c: char| c.is_ascii_digit())
        .chars()
        .take_while(|x| x.is_ascii_alphabetic())
        .collect();
    if letters.is_empty() || (!from_label && letters.len() > 2) {
        return None;
    }
    let mut el = letters[..1].to_ascii_uppercase();
    if letters.len() > 1 {
        el.push_str(&letters[1..2].to_ascii_lowercase());
    }
    if !ELEMENTS.contains_key(&el) && from_label {
        el.truncate(1);
    }
    ELEMENTS.contains_key(&el).then_some(el)
}
pub const CELL_TAGS: [&str; 6] = [
    "cell_length_a",
    "cell_length_b",
    "cell_length_c",
    "cell_angle_alpha",
    "cell_angle_beta",
    "cell_angle_gamma",
];
#[derive(Debug, Clone)]
pub struct Cell {
    pub p: [f64; 6],
    pub a: M,
    pub inv: M,
    pub volume: f64,
    pub recip: V,
}
impl Cell {
    pub fn new(p: [f64; 6]) -> Result<Self> {
        ensure!(
            p.iter().all(|x| x.is_finite() && *x > 0. && *x < 1e6)
                && p[3..].iter().all(|x| *x < 180.),
            "missing or invalid cell parameters"
        );
        let [a, b, c, al, be, ga] = p;
        let (ca, cb, cg, sg) = (
            al.to_radians().cos(),
            be.to_radians().cos(),
            ga.to_radians().cos(),
            ga.to_radians().sin(),
        );
        let cy = (ca - cb * cg) / sg;
        let cz = (1. - cb * cb - cy * cy).sqrt();
        let a = M::new(a, b * cg, c * cb, 0., b * sg, c * cy, 0., 0., c * cz);
        let volume = a.determinant();
        ensure!(
            volume > 1e-6 && volume.is_finite(),
            "cell metric is not positive definite"
        );
        let inv = a.try_inverse().context("singular cell")?;
        let recip = V::from_fn(|i, _| inv.row(i).norm());
        ensure!(recip.max() < 1e5, "ill-conditioned cell");
        Ok(Self {
            p,
            a,
            inv,
            volume,
            recip,
        })
    }
    pub fn from_basis(a: M) -> Result<Self> {
        let [x, y, z] = std::array::from_fn(|i| a.column(i).into_owned());
        Self::new([
            x.norm(),
            y.norm(),
            z.norm(),
            angle(y, z),
            angle(x, z),
            angle(x, y),
        ])
    }
    pub fn get(b: &Block, r: &mut Report) -> Option<Self> {
        let p = CELL_TAGS.map(|k| b.num(k));
        for (i, x) in p.iter().enumerate() {
            if !x.is_finite() || *x <= 0. || (i >= 3 && *x >= 180.) || *x >= 1e6 {
                r.add(
                    'A',
                    "CELL.PARAM",
                    format!("Missing or invalid _{}", CELL_TAGS[i]),
                );
                return None;
            }
        }
        match Self::new(p) {
            Ok(c) => {
                r.metric("volume_A3", c.volume);
                r.put("cell", p);
                let v = b.num("cell_volume");
                if (v - c.volume).abs() > 0.05_f64.max(c.volume * 0.002) {
                    r.add(
                        'B',
                        "CELL.VOLUME",
                        format!("Reported {v:.4} vs calculated {:.4} A^3", c.volume),
                    );
                }
                Some(c)
            }
            Err(e) => {
                r.add('A', "CELL.METRIC", e.to_string());
                None
            }
        }
    }
    pub fn q(&self, h: H) -> V {
        self.inv.transpose() * vec(h)
    }
    pub fn d(&self, h: H) -> f64 {
        1. / self.q(h).norm()
    }
    pub fn metric_error(&self, m: M) -> f64 {
        let b = self.a * m;
        let del = b.transpose() * b - self.a.transpose() * self.a;
        let mut max: f64 = 0.;
        for i in 0..3 {
            for j in 0..3 {
                max = max.max(del[(i, j)].abs() / (self.p[i] * self.p[j]));
            }
        }
        max
    }
    /// Reciprocal-vector bounds include acute cells and self translations.
    pub fn shifts(&self, d: V, radius: f64, mut f: impl FnMut(H, V, f64)) {
        let bound = self.recip * radius;
        let lo: H = std::array::from_fn(|i| (-d[i] - bound[i] - 1e-9).ceil() as i32);
        let hi: H = std::array::from_fn(|i| (-d[i] + bound[i] + 1e-9).floor() as i32);
        if (0..3).any(|i| lo[i] > hi[i]) {
            return;
        }
        for i in lo[0]..=hi[0] {
            for j in lo[1]..=hi[1] {
                for k in lo[2]..=hi[2] {
                    let h = [i, j, k];
                    let x = self.a * (d + vec(h));
                    let n2 = x.norm_squared();
                    if n2 <= radius * radius + 1e-10 {
                        f(h, x, n2.sqrt())
                    }
                }
            }
        }
    }
    pub fn nearest(&self, d: V) -> (H, V, f64) {
        let h = ivec(-d);
        let v = self.a * (d + vec(h));
        let mut best = (h, v, v.norm());
        if (best.2 * self.recip.max()) < 40. {
            self.shifts(d, best.2, |s, x, n| {
                if n < best.2 - 1e-10 {
                    best = (s, x, n)
                }
            });
        }
        best
    }
    pub fn near(&self, d: V, r: f64) -> bool {
        let mut ok = false;
        if (0..3).any(|i| (d[i] - d[i].round()).abs() > r * self.recip[i] + 1e-12) {
            return false;
        }
        self.shifts(d, r, |_, _, _| ok = true);
        ok
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize)]
pub struct Op {
    pub rot: IM,
    pub t: H,
}
impl Op {
    pub fn identity() -> Self {
        Self {
            rot: IM::identity(),
            t: [0; 3],
        }
    }
    pub fn apply(&self, p: V) -> V {
        self.rot.cast::<f64>() * p + vec(self.t) / 24.
    }
    pub fn hkl(&self, h: H) -> H {
        (self.rot.transpose() * Vector3::from(h)).into()
    }
    pub fn phase24(&self, h: H) -> i32 {
        (h[0] * self.t[0] + h[1] * self.t[1] + h[2] * self.t[2]).rem_euclid(24)
    }
    pub fn mul(&self, b: &Self) -> Self {
        let t = self.rot * Vector3::from(b.t) + Vector3::from(self.t);
        Self {
            rot: self.rot * b.rot,
            t: t.map(|v| v.rem_euclid(24)).into(),
        }
    }
    pub fn xyz(&self) -> String {
        let mut fields = Vec::new();
        for i in 0..3 {
            let mut f = String::new();
            for (j, c) in ['x', 'y', 'z'].into_iter().enumerate() {
                let n = self.rot[(i, j)];
                if n == 0 {
                    continue;
                }
                if n < 0 {
                    f.push('-')
                } else if !f.is_empty() {
                    f.push('+')
                }
                if n.abs() > 1 {
                    f.push_str(&n.abs().to_string())
                }
                f.push(c)
            }
            if self.t[i] != 0 {
                let n = self.t[i];
                let g = (1..=24).rev().find(|a| n % a == 0 && 24 % a == 0).unwrap();
                f.push_str(&format!("+{}/{}", n / g, 24 / g))
            }
            fields.push(f)
        }
        fields.join(",")
    }
    pub fn parse(x: &str) -> Result<Self> {
        let mut op = Self::raw(x)?;
        op.t = op.t.map(|x| x.rem_euclid(24));
        Ok(op)
    }
    pub fn raw(x: &str) -> Result<Self> {
        let x = x
            .to_ascii_lowercase()
            .replace([' ', '\t'], "")
            .replace('−', "-");
        let parts: Vec<_> = x.split(',').collect();
        ensure!(parts.len() == 3, "expected three components");
        let mut rot = IM::zeros();
        let mut t = [0; 3];
        for (i, p) in parts.iter().enumerate() {
            let mut offset = 0.;
            let p = p.replace('-', "+-");
            for u in p.split('+').filter(|x| !x.is_empty()) {
                if let Some(j) = ["x", "y", "z"].iter().position(|c| u.ends_with(c)) {
                    let n = match &u[..u.len() - 1] {
                        "" => 1,
                        "-" => -1,
                        s => s.trim_end_matches('*').parse::<i32>()?,
                    };
                    ensure!(n.abs_diff(0) <= 4, "invalid rotation");
                    rot[(i, j)] += n;
                } else {
                    offset += match u.split_once('/') {
                        Some((a, b)) => a.parse::<f64>()? / b.parse::<f64>()?,
                        None => u.parse::<f64>()?,
                    };
                }
            }
            let val = offset * 24.;
            ensure!(
                val.abs() < 1e6 && (val - val.round()).abs() < 0.001,
                "invalid translation"
            );
            t[i] = val.round() as i32
        }
        ensure!(
            rot.iter().all(|v| v.abs() <= 4) && det(rot).abs() == 1,
            "non-unimodular operator"
        );
        Ok(Self { rot, t })
    }
}
#[derive(Debug, Deserialize)]
pub struct SpaceGroup {
    pub n: usize,
    pub ccp4: usize,
    pub asu: u8,
    pub basis24: [H; 3],
    pub hm: String,
    pub base: String,
    pub short: String,
    pub hall: String,
    pub reference: bool,
    pub system: String,
    pub point: String,
    pub laue: String,
    pub centering: String,
    pub centro: bool,
    pub sohncke: bool,
    #[serde(rename = "ops")]
    xyz: Vec<String>,
    #[serde(skip)]
    pub ops: Vec<Op>,
}
pub static GROUPS: LazyLock<Vec<SpaceGroup>> = LazyLock::new(|| {
    let mut table: Vec<SpaceGroup> =
        serde_json::from_str(include_str!("../assets/groups.json")).unwrap();
    for g in &mut table {
        g.ops = g
            .xyz
            .iter()
            .map(|x| Op::parse(x).expect("invalid bundled operator"))
            .collect();
    }
    table
});
fn norm(s: &str) -> String {
    s.to_ascii_lowercase()
        .replace([' ', '_'], "")
        .replace('−', "-")
}
pub fn find_group(s: &str) -> Option<&'static SpaceGroup> {
    let v = norm(s);
    if let Ok(n) = v.parse::<usize>() {
        return GROUPS.iter().find(|g| g.reference && g.n == n);
    }
    GROUPS.iter().find(|g| norm(&g.hm) == v).or_else(|| {
        GROUPS
            .iter()
            .find(|g| norm(&g.short) == v || norm(&g.base) == v)
    })
}
pub fn same_ops(actual: &[Op], other: &[Op]) -> bool {
    if actual.len() != other.len() {
        return false;
    }
    let set: HashSet<Op> = actual.iter().copied().collect();
    other.iter().all(|x| set.contains(x))
}
pub fn identify(ops: &[Op]) -> Option<&'static SpaceGroup> {
    GROUPS.iter().find(|g| same_ops(ops, &g.ops))
}
pub fn closure(ops: &[Op]) -> Result<Vec<Op>> {
    let mut set = HashSet::new();
    let mut list = vec![Op::identity()];
    set.insert(list[0]);
    let mut i = 0;
    while i < list.len() {
        for g in ops {
            let x = list[i].mul(g);
            if x.rot.iter().any(|v| v.abs() > 8) {
                bail!("noncrystallographic rotation group")
            }
            if set.insert(x) {
                list.push(x);
                ensure!(list.len() <= 384, "too many operations")
            }
        }
        i += 1
    }
    Ok(list)
}
pub fn symmetry(b: &Block, c: &Cell, r: &mut Report) -> Option<Vec<Op>> {
    let hm = b.first(&[
        "space_group_name_h-m_alt",
        "symmetry_space_group_name_h-m",
        "space_group_name_h-m_ref",
        "space_group_name_h-m",
    ]);
    let hall = b.first(&["space_group_name_hall", "symmetry_space_group_name_hall"]);
    let it = b.first(&["space_group_it_number", "symmetry_int_tables_number"]);
    let mut named = find_group(hm);
    if hm.starts_with('R')
        && !hm.contains(':')
        && (c.p[5] - 120.).abs() > 0.05
        && (c.p[3] - c.p[5]).abs() < 0.02
    {
        named = find_group(&format!("{hm}:R")).or(named)
    }
    if !hm.is_empty() && named.is_none() {
        r.add('B', "SYM.NAME", format!("Unrecognized H-M symbol {hm}"))
    }
    let byhall = GROUPS
        .iter()
        .find(|g| g.hall.split_whitespace().eq(hall.split_whitespace()));
    if !hall.is_empty() && byhall.is_none() {
        r.add('C', "SYM.HALL", format!("Unrecognized Hall symbol {hall}"))
    }
    if byhall.zip(named).is_some_and(|(a, b)| a.n != b.n) {
        r.add('A', "SYM.CONFLICT", "Hall and H-M symbols disagree")
    }
    let byit = find_group(it);
    if !it.is_empty() && byit.is_none() {
        r.add('A', "SYM.NUMBER", format!("Invalid IT number {it}"))
    }
    if byhall.or(named).zip(byit).is_some_and(|(a, b)| a.n != b.n) {
        r.add(
            'A',
            "SYM.CONFLICT",
            format!("IT number {it} disagrees with space group"),
        )
    }
    let mut sg = byhall.or(named).or(byit);
    let values = if b.has("space_group_symop_operation_xyz") {
        b.col("space_group_symop_operation_xyz")
    } else {
        b.col("symmetry_equiv_pos_as_xyz")
    };
    let mut ops = Vec::new();
    if !values.is_empty() {
        if values.len() > 384 {
            r.add('A', "SYM.SIZE", "Excessive symmetry list");
            return None;
        }
        let mut set = HashSet::new();
        for raw in values {
            let Ok(op) = Op::parse(raw) else {
                r.add('A', "SYM.OP", format!("Invalid operation {raw}"));
                return None;
            };
            if set.insert(op) {
                ops.push(op)
            } else {
                r.add('B', "SYM.DUPLICATE", raw)
            }
        }
        if !set.contains(&Op::identity()) {
            r.add('A', "SYM.IDENTITY", "Missing identity operation");
            return None;
        }
        for a in &ops {
            for d in &ops {
                if !set.contains(&a.mul(d)) {
                    r.add('A', "SYM.CLOSURE", "Operators do not form a closed group");
                    return None;
                }
            }
        }
        if !sg.is_some_and(|g| same_ops(&ops, &g.ops)) {
            let actual = identify(&ops);
            if let Some(reference) = sg {
                if actual.is_some_and(|g| g.n != reference.n) {
                    r.add(
                        'A',
                        "SYM.CONFLICT",
                        "Explicit operations disagree with reported space group",
                    )
                } else if actual.is_none() || hm.contains(':') || !hall.is_empty() {
                    r.add(
                        'B',
                        "SYM.SETTING",
                        "Verify origin and setting against explicit operations",
                    )
                }
            }
            sg = actual;
        }
    } else if let Some(g) = sg {
        ops = g.ops.clone();
        if byhall.is_none() && named.is_none() {
            r.add('C', "SYM.DEFAULT", "Using reference setting from IT number")
        }
    } else {
        r.add(
            'B',
            "SYM.MISSING",
            "No usable space group or symmetry operations",
        );
        return None;
    }
    if let Some(g) = sg {
        r.info("space_group", &g.hm);
        r.info("hall", &g.hall);
        r.info("crystal_system", &g.system);
        r.count("space_group_number", g.n)
    } else {
        r.info("space_group", "explicit")
    }
    r.count("operators", ops.len());
    let detailed = sg.is_some_and(|g| crate::validation::cell::metric(g, c, r));
    for op in &ops {
        if c.metric_error(op.rot.cast()) > 0.002 {
            if detailed {
                return None;
            }
            r.add(
                'A',
                "SYM.METRIC",
                format!("Cell metric incompatible with {}", op.xyz()),
            );
            return None;
        }
    }
    Some(ops)
}
pub fn extinct(ops: &[Op], h: H) -> bool {
    ops.iter().any(|op| op.hkl(h) == h && op.phase24(h) != 0)
}
pub fn canonical(ops: &[Op], h: H, friedel: bool) -> H {
    let mut best = h;
    for op in ops {
        let k = op.hkl(h);
        best = best.min(k);
        if friedel {
            best = best.min(k.map(|x| -x));
        }
    }
    best
}
/// Integral metric automorphisms with columns bounded by the reciprocal metric.
pub fn rotations(c: &Cell, tolerance: f64) -> Vec<IM> {
    let mut cols: [Vec<Vector3<i32>>; 3] = Default::default();
    for (a, out) in cols.iter_mut().enumerate() {
        let bounds: H =
            std::array::from_fn(|j| (c.recip[j] * c.p[a] * (1. + tolerance)).ceil().min(5.) as i32);
        for i in -bounds[0]..=bounds[0] {
            for j in -bounds[1]..=bounds[1] {
                for k in -bounds[2]..=bounds[2] {
                    let h = [i, j, k];
                    if ((c.a * vec(h)).norm_squared() / c.p[a].powi(2) - 1.).abs() <= tolerance {
                        out.push(h.into());
                    }
                }
            }
        }
    }
    let mut list = Vec::new();
    for &u in &cols[0] {
        for &v in &cols[1] {
            for &w in &cols[2] {
                let m = IM::from_columns(&[u, v, w]);
                if det(m).abs() == 1 && c.metric_error(m.cast()) <= tolerance {
                    list.push(m)
                }
            }
        }
    }
    list
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn groups() {
        assert_eq!(GROUPS.len(), 564);
        assert_eq!(find_group("Fm-3m").unwrap().ops.len(), 192);
        for g in GROUPS.iter() {
            for o in &g.ops {
                assert_eq!(*o, Op::parse(&o.xyz()).unwrap())
            }
        }
    }
    #[test]
    fn screw() {
        let g = find_group("P21/c").unwrap();
        assert!(extinct(&g.ops, [0, 1, 0]));
        assert!(!extinct(&g.ops, [0, 2, 0]));
    }
}
