//! Bond valence sums, polyhedron geometry and first-shell model comparison.
use crate::{
    graph::{Bins, Edge, Graph},
    lattice::*,
    model::Model,
    report::Report,
};
use anyhow::{Result, ensure};
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, BTreeSet},
    f64::consts::PI,
    sync::LazyLock,
};

#[derive(Clone, Copy)]
struct Param {
    ox: u8,
    r: f64,
    b: f64,
    source: &'static str,
    unchecked: bool,
}
type Table = BTreeMap<&'static str, BTreeMap<&'static str, Vec<Param>>>;
static BROWN: LazyLock<Table> = LazyLock::new(|| {
    let mut table = Table::new();
    // Read the numeric records directly, retaining the full original CIF with
    // its citation keys, copyright notice and audit history in the package.
    let body = include_str!("../assets/bvparm2011.cif");
    for line in body.split("_valence_param_details").nth(1).unwrap().lines() {
        let v = line.split_whitespace().collect::<Vec<_>>();
        if v.len() < 7 || v[0].starts_with('#') {
            continue;
        }
        let (Ok(ox), Ok(charge), Ok(r), Ok(b)) = (
            v[1].parse::<u8>(),
            v[3].parse::<i32>(),
            v[4].parse::<f64>(),
            v[5].parse::<f64>(),
        ) else {
            continue;
        };
        if ox == 0 || charge >= 0 || b <= 0. || r <= 0. {
            continue;
        }
        table
            .entry(v[0])
            .or_default()
            .entry(v[2])
            .or_default()
            .push(Param {
                ox,
                r,
                b,
                source: v[6],
                unchecked: line.contains("unchecked"),
            })
    }
    table
});
fn parameter(p: &[Param], ox: u8, legacy: bool) -> Option<&Param> {
    if legacy && let Some(v) = p.iter().find(|v| v.ox == ox) {
        return Some(v);
    }
    p.iter()
        .filter(|p| p.ox == ox || p.ox == 9)
        .min_by_key(|p| {
            (
                p.ox == 9,
                p.unchecked,
                match p.source {
                    "a" | "b" => 0,
                    "j" | "ah" | "ao" => 1,
                    _ => 2,
                },
                ((p.b - 0.37).abs() * 1000.) as u32,
            )
        })
}
fn ordered(m: &Model, i: usize) -> bool {
    let a = m.atom(i);
    (a.occ - 1.).abs() < 0.001 && matches!(a.group.as_str(), "" | "0")
}
fn roman(q: usize) -> &'static str {
    ["0", "I", "II", "III", "IV", "V", "VI", "VII", "VIII"][q.min(8)]
}
fn valences(m: &Model, g: &Graph, bins: &Bins, i: usize, r: &mut Report, alerts: bool) -> Value {
    let atom = m.atom(i);
    let Some(params) = BROWN.get(atom.el.as_str()) else {
        return json!({"atom":atom.label,"status":"missing parameters"});
    };
    let mut possibilities = params
        .values()
        .flatten()
        .filter(|p| p.ox < 9)
        .map(|p| p.ox)
        .collect::<BTreeSet<_>>();
    let mut contacts = Vec::<Edge>::new();
    let mut disorder = !ordered(m, i);
    bins.neighbors(m.images[i].p, |j| {
        if m.atom(j).h() || m.atom(j).occ == 0. || atom.exclusive(m.atom(j)) {
            return;
        }
        m.c.shifts(m.images[j].p - m.images[i].p, 4.0, |s, delta, d| {
            if d < 0.25 {
                return;
            }
            if d < 3.5 && !ordered(m, j) {
                disorder = true
            }
            if d < 2.4 || g.connected(i, j, s) || params.contains_key(m.atom(j).el.as_str()) {
                contacts.push(Edge { to: j, s, d, delta })
            }
        })
    });
    contacts.sort_by(|a, b| a.d.total_cmp(&b.d).then(a.to.cmp(&b.to)));
    let missing_donor = |e: &Edge| {
        // A listed metal–carbon separation in a chelate can be a geometric
        // contact rather than a valence-bearing M–C bond.
        e.d < 2.4 || g.connected(i, e.to, e.s) && e.d < 3.25 && m.atom(e.to).el != "C"
    };
    if possibilities.is_empty() {
        // A parameter with charge 9 has no specified oxidation state.
        // Keep the resulting charge-free sum in a single record.
        possibilities.insert(0);
    }
    // Bond valences for direct metal clusters need metal-metal terms.
    // Retain the ligand contributions without assigning a formal charge.
    let metal_bonds = g.adj[i]
        .iter()
        .filter(|e| {
            let y = m.atom(e.to);
            let ionic =
                |z: usize| matches!(z, 3 | 4 | 11 | 12 | 19 | 20 | 37 | 38 | 55 | 56 | 87 | 88);
            y.e().metal
                && !ionic(y.e().z)
                && !ionic(atom.e().z)
                && e.d < atom.e().cov + y.e().cov + 0.20
        })
        .map(|e| m.trace(e.to, e.s))
        .collect::<Vec<_>>();
    let mut trials = Vec::new();
    for ox in possibilities {
        let mut missing = BTreeSet::new();
        let mut bonds = Vec::new();
        let mut sum = 0.;
        let mut unchecked = false;
        let mut generic = false;
        let cut = 0.04 * ox as f64;
        for e in &contacts {
            let y = m.atom(e.to);
            if y.e().metal {
                continue;
            }
            let p = params
                .get(y.el.as_str())
                .and_then(|v| parameter(v, ox, !r.scientific() && alerts));
            let Some(p) = p else {
                if missing_donor(e) {
                    missing.insert(y.label.as_str());
                }
                continue;
            };
            let s = ((p.r - e.d) / p.b).exp();
            if s <= cut {
                continue;
            }
            sum += s * y.occ;
            unchecked |= p.unchecked;
            generic |= p.ox == 9;
            bonds.push(json!({"site":m.trace(e.to,e.s),"distance_A":e.d,"R0_A":p.r,"B_A":p.b,"parameter_charge":if p.ox==9{None}else{Some(p.ox)},
                "citation_key":p.source,"occupancy":y.occ,"valence":s,"contribution":s*y.occ}));
        }
        if bonds.is_empty() {
            continue;
        }
        let dev = (sum - ox as f64).abs();
        // An entry in the table labelled 9 carries no oxidation-state
        // information. Never let such an extrapolation beat a complete,
        // charge-specific parameter set when selecting the cation state.
        let complete =
            missing.is_empty() && !disorder && ox != 0 && !generic && metal_bonds.is_empty();
        let j = json!({"oxidation_state":if ox>0{Some(ox)}else{None},"sum":sum,"difference":if ox>0{Some(sum-ox as f64)}else{None},
            "unparameterized_neighbors":missing,"uncertain_parameters":unchecked,"uses_generic_parameters":generic,
            "complete":complete,"cutoff_vu":cut,"contributions":bonds});
        trials.push((complete, dev, ox, sum, bonds.len(), j));
    }
    trials.sort_by(|a, b| b.0.cmp(&a.0).then(a.1.total_cmp(&b.1)));
    let best = trials.first().filter(|v| v.0 && v.1 < 1.);
    if let Some((_, _, ox, sum, n, record)) = best {
        r.metric(&format!("bond_valence_{}", atom.label), *sum);
        let main_group = matches!(
            atom.e().z,
            3 | 4 | 11 | 12 | 19 | 20 | 37 | 38 | 55 | 56 | 87 | 88
        );
        if alerts && !main_group && !(atom.el == "Cu" && *n == 4) {
            r.plat(
                794,
                'G',
                format!(
                    "Tentative bond valence for {} ({}) {sum:.2}",
                    atom.label,
                    roman(*ox as usize)
                ),
            );
            r.evidence(json!({"atom":atom.label,"BVS":sum,"oxidation_state":ox,"contributing_bonds":n,
                "deviation":record["difference"],"parameter_set":"Brown bvparm2011",
                "selection":if r.scientific(){"prefer checked parameters"}else{"first matching charge, table order"},
                "unchecked_parameters":record["uncertain_parameters"]}))
        }
    }
    json!({"atom":atom.label,"element":atom.el,"disorder":disorder,"metal_bonds":metal_bonds,
           "oxidation_state":best.map(|x|x.2),"bond_valence_sum":best.map(|x|x.3),
           "candidates":trials.iter().map(|v|&v.5).collect::<Vec<_>>()})
}
fn ring(n: usize, z: f64, offset: f64) -> Vec<V> {
    (0..n)
        .map(|i| {
            let t = 2. * PI * (i as f64 + offset) / n as f64;
            V::new(t.cos(), t.sin(), z).normalize()
        })
        .collect()
}
fn bipyramid(n: usize) -> Vec<V> {
    let mut v = ring(n, 0., 0.);
    v.extend([V::z(), -V::z()]);
    v
}
fn prism(n: usize, z: f64, twist: f64) -> Vec<V> {
    let mut p = ring(n, z, 0.);
    p.extend(ring(n, -z, twist));
    p
}
fn capped(mut v: Vec<V>, caps: &[V]) -> Vec<V> {
    v.extend(caps);
    v
}
fn templates(n: usize) -> Vec<(&'static str, Vec<V>)> {
    let z = V::z();
    match n {
        2 => vec![("linear", vec![z, -z])],
        3 => vec![
            ("trigonal planar", ring(3, 0., 0.)),
            ("trigonal pyramidal", ring(3, 0.35355339, 0.)),
            ("T-shaped", vec![V::x(), z, -z]),
        ],
        4 => vec![
            ("tetrahedral", capped(ring(3, -1. / 8f64.sqrt(), 0.), &[z])),
            ("square planar", ring(4, 0., 0.)),
            (
                "seesaw",
                vec![z, -z, V::x(), V::new(-0.5, 3f64.sqrt() / 2., 0.)],
            ),
        ],
        5 => vec![
            ("trigonal bipyramidal", bipyramid(3)),
            ("square pyramidal", capped(ring(4, 0., 0.), &[z])),
        ],
        6 => vec![
            ("octahedral", bipyramid(4)),
            ("trigonal prismatic", prism(3, 3f64.sqrt() / 2., 0.)),
            ("pentagonal pyramidal", capped(ring(5, 0., 0.), &[z])),
        ],
        7 => vec![
            ("pentagonal bipyramidal", bipyramid(5)),
            (
                "capped octahedral",
                capped(bipyramid(4), &[V::repeat(1.).normalize()]),
            ),
            (
                "capped trigonal prismatic",
                capped(prism(3, 3f64.sqrt() / 2., 0.), &[-V::x()]),
            ),
        ],
        8 => vec![
            ("square antiprismatic", prism(4, 2f64.powf(-0.75), 0.5)),
            ("cubic", prism(4, 0.5f64.sqrt(), 0.)),
            ("hexagonal bipyramidal", bipyramid(6)),
            (
                "bicapped trigonal prismatic",
                capped(
                    prism(3, 3f64.sqrt() / 2., 0.),
                    &[-V::x(), V::new(0.5, 3f64.sqrt() / 2., 0.)],
                ),
            ),
        ],
        9 => vec![
            (
                "tricapped trigonal prismatic",
                capped(prism(3, 3f64.sqrt() / 2., 0.), &ring(3, 0., 0.5)),
            ),
            (
                "capped square antiprismatic",
                capped(prism(4, 2f64.powf(-0.75), 0.5), &[z]),
            ),
            ("heptagonal bipyramidal", bipyramid(7)),
        ],
        _ => vec![],
    }
}
/// RMS angle error over all permutations. Partial sums give a lower bound,
/// which prunes equivalent orderings of the same ideal coordination sphere.
fn shape_metric(p: &[V], q: &[V]) -> (f64, Vec<usize>) {
    let n = p.len();
    let gram = |v: &[V]| {
        (0..n)
            .map(|i| (0..n).map(|j| angle(v[i], v[j])).collect::<Vec<_>>())
            .collect::<Vec<_>>()
    };
    let (a, b) = (gram(p), gram(q));
    struct Search<'a> {
        a: &'a [Vec<f64>],
        b: &'a [Vec<f64>],
        best: f64,
        order: Vec<usize>,
    }
    impl Search<'_> {
        fn branch(&mut self, idx: usize, perm: &mut [usize], sum: f64) {
            if idx == perm.len() {
                self.best = sum;
                self.order.copy_from_slice(perm);
                return;
            }
            for j in idx..perm.len() {
                let mut s = sum;
                for k in 0..idx {
                    s += (self.a[idx][k] - self.b[perm[j]][perm[k]]).powi(2);
                    if s >= self.best {
                        break;
                    }
                }
                if s < self.best {
                    perm.swap(idx, j);
                    self.branch(idx + 1, perm, s);
                    perm.swap(idx, j);
                }
            }
        }
    }
    let mut fit = Search {
        a: &a,
        b: &b,
        best: f64::INFINITY,
        order: vec![0; n],
    };
    fit.branch(0, &mut (0..n).collect::<Vec<_>>(), 0.);
    ((2. * fit.best / (n * (n - 1)) as f64).sqrt(), fit.order)
}
/// A supporting plane may contain more than three vertices, e.g. cube faces.
/// Collect each face once and triangulate about its centre for area and volume.
pub fn hull(points: &[V]) -> Option<Value> {
    let n = points.len();
    if !(4..=30).contains(&n) {
        return None;
    }
    let centroid = points.iter().copied().sum::<V>() / n as f64;
    let mut faces = BTreeSet::new();
    let mut area = 0.;
    let mut volume = 0.;
    let mut data = Vec::new();
    let mut inside = true;
    for i in 0..n {
        for j in i + 1..n {
            for k in j + 1..n {
                let vec0 = (points[j] - points[i]).cross(&(points[k] - points[i]));
                if vec0.norm() < 1e-9 {
                    continue;
                }
                let mut normal = vec0.normalize();
                if normal.dot(&(points[i] - centroid)) < 0. {
                    normal = -normal
                }
                let mut vertices = Vec::new();
                for (l, x) in points.iter().enumerate() {
                    let d = normal.dot(&(x - points[i]));
                    if d > 1e-7 {
                        vertices.clear();
                        break;
                    }
                    if d.abs() < 1e-7 {
                        vertices.push(l)
                    }
                }
                if vertices.len() < 3 || !faces.insert(vertices.clone()) {
                    continue;
                }
                let center = vertices.iter().map(|&a| points[a]).sum::<V>() / vertices.len() as f64;
                if normal.dot(&center) < -1e-7 {
                    inside = false
                }
                let x = (points[i] - center).normalize();
                let y = normal.cross(&x);
                let theta = |j: usize| {
                    let z = points[j] - center;
                    z.dot(&y).atan2(z.dot(&x))
                };
                vertices.sort_by(|&a, &b| theta(a).total_cmp(&theta(b)));
                let mut surface = 0.;
                for m in 0..vertices.len() {
                    let a = points[vertices[m]] - center;
                    let b = points[vertices[(m + 1) % vertices.len()]] - center;
                    surface += a.cross(&b).norm() / 2.;
                }
                area += surface;
                volume += surface * normal.dot(&(center - centroid)) / 3.;
                data.push(json!({"vertices":vertices,"area_A2":surface,"normal":normal.as_slice()}))
            }
        }
    }
    (volume > 1e-8)
        .then(|| json!({"surface_A2":area,"volume_A3":volume,"faces":data,"center_inside":inside}))
}
fn polyhedron(m: &Model, g: &Graph, i: usize) -> Option<Value> {
    let edges = g.adj[i]
        .iter()
        .filter(|e| !m.atom(e.to).h())
        .collect::<Vec<_>>();
    let n = edges.len();
    if !(2..=30).contains(&n) {
        return None;
    }
    let sites = edges.iter().map(|e| m.trace(e.to, e.s)).collect::<Vec<_>>();
    let points = edges.iter().map(|e| e.delta).collect::<Vec<_>>();
    let mean = edges.iter().map(|e| e.d).sum::<f64>() / n as f64;
    let distortion = edges
        .iter()
        .map(|e| ((e.d - mean) / mean).powi(2))
        .sum::<f64>()
        / n as f64;
    let mut d = edges[0].d;
    for _ in 0..64 {
        let w = |x: f64| (1. - (x / d).powi(6)).exp();
        let next = edges.iter().map(|e| e.d * w(e.d)).sum::<f64>()
            / edges.iter().map(|e| w(e.d)).sum::<f64>();
        let change = (next - d).abs();
        d = next;
        if change < 1e-8 {
            break;
        }
    }
    let econ = edges
        .iter()
        .map(|e| (1. - (e.d / d).powi(6)).exp())
        .sum::<f64>();
    let mut shapes = templates(n)
        .into_iter()
        .map(|(name, refv)| {
            let (rms, map) = shape_metric(&points, &refv);
            (rms, name, map)
        })
        .collect::<Vec<_>>();
    shapes.sort_by(|a, b| a.0.total_cmp(&b.0));
    Some(
        json!({"atom":m.label(i),"coordination":n,"ordered":edges.iter().all(|e|ordered(m,e.to)),
        "sites":sites,"positions_relative_A":points.iter().map(|v|v.as_slice()).collect::<Vec<_>>(),"mean_distance_A":mean,
        "weighted_distance_A":d,"effective_coordination":econ,"relative_bond_variance":distortion,
        "centroid_offset_A":(points.iter().copied().sum::<V>()/n as f64).norm(),
        "nearest_template":shapes.first().map(|v|v.1),"hull":hull(&points),
        "templates":shapes.into_iter().map(|(v,name,order)|json!({"shape":name,"angle_rms_deg":v,"ideal_index_for_site":order})).collect::<Vec<_>>()}),
    )
}
pub fn run(
    m: &Model,
    g: &Graph,
    r: &mut Report,
    full: bool,
    alerts: bool,
    selection: Option<&str>,
) -> Result<()> {
    let selected = selection
        .map(|x| {
            x.split(',')
                .map(|v| m.atom_id(v.trim()))
                .collect::<Result<BTreeSet<_>>>()
        })
        .transpose()?;
    let chosen = |i: usize| {
        selected
            .as_ref()
            .map_or(m.atoms[i].e().metal, |set| set.contains(&i))
    };
    let bins = Bins::new(m, 4.0);
    let mut vv = Vec::new();
    let mut poly = Vec::new();
    let mut count = 0;
    for (idx, &i) in m.origin.iter().enumerate() {
        if !chosen(idx) {
            continue;
        }
        ensure!(
            g.adj[i].len() <= 512,
            "excessive number of neighbours at {}",
            m.label(i)
        );
        let v = valences(
            m,
            g,
            &bins,
            i,
            r,
            alerts && r.current() && m.atom(i).e().metal,
        );
        if v["oxidation_state"].is_number() {
            count += 1
        }
        if full {
            vv.push(v);
            if let Some(f) = polyhedron(m, g, i) {
                poly.push(f)
            }
        }
    }
    if count > 0 || selection.is_some() {
        r.count("assigned_bond_valences", count)
    }
    if !vv.is_empty() {
        r.info(
            "bond_valence_parameters",
            "I. D. Brown, bvparm2011. Individual citation keys in each record.",
        );
        r.put("bond_valences", vv);
        r.put("polyhedra", poly)
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn standard() {
        assert!(BROWN.len() > 75);
        assert_eq!(parameter(&BROWN["Zn"]["O"], 2, false).unwrap().r, 1.704);
        let oct = bipyramid(4);
        let v = hull(&oct).unwrap();
        assert!((v["volume_A3"].as_f64().unwrap() - 4. / 3.).abs() < 1e-7);
        assert_eq!(v["faces"].as_array().unwrap().len(), 8);
        let mut cube = prism(4, 0.5f64.sqrt(), 0.);
        let shape = hull(&cube).unwrap();
        assert_eq!(shape["faces"].as_array().unwrap().len(), 6);
        assert!((shape["volume_A3"].as_f64().unwrap() - 8. / 3f64.sqrt().powi(3)).abs() < 1e-7);
        cube.swap(3, 5);
        cube.swap(2, 7);
        assert!(shape_metric(&cube, &prism(4, 0.5f64.sqrt(), 0.)).0 < 1e-6)
    }
}
