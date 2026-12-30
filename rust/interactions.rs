//! Intermolecular contacts and periodic hydrogen bonds. All distances are
//! measured in a common Cartesian frame, with image IDs retained for export.
use crate::{
    graph::*,
    lattice::*,
    model::*,
    report::Report,
    uncertainty::{Point, Uncertainties},
    validation::grade,
};
use serde_json::{Value, json};
use std::collections::{BTreeSet, HashSet, VecDeque};

mod disorder;
mod packing;
pub(crate) mod protons;

fn donor_atom(a: &Atom) -> bool {
    matches!(a.el.as_str(), "O" | "N" | "F" | "S" | "Se")
}
fn halogen(a: &Atom) -> bool {
    matches!(a.el.as_str(), "F" | "Cl" | "Br" | "I")
}
fn polar(a: &Atom) -> bool {
    donor_atom(a) || halogen(a)
}
fn vdw(a: &Atom) -> f64 {
    (a.e().vdw * 1000.).round() / 1000.
}
fn hydrogen_count(m: &Model, g: &Graph, i: usize) -> usize {
    g.adj[i].iter().filter(|e| m.atom(e.to).h()).count()
}
fn part(a: &Atom) -> bool {
    !matches!(a.group.as_str(), "" | "0")
}

struct Hbond {
    donor: Edge,
    acceptor: Edge,
    da: f64,
    angle: f64,
    weak: bool,
    normalized: Option<f64>,
    ha: f64,
}

#[derive(Default)]
pub(crate) struct HydrogenSearch {
    ha: Option<f64>,
    da: Option<f64>,
    angle: Option<f64>,
    targets: std::collections::BTreeMap<String, f64>,
}
impl HydrogenSearch {
    pub(crate) fn from_args(a: &crate::options::Args) -> anyhow::Result<Self> {
        use anyhow::{Context, ensure};
        let mut params = Self {
            ha: a.hbond_ha,
            da: a.hbond_da,
            angle: a.hbond_angle,
            ..Default::default()
        };
        if let Some(spec) = &a.normalize_dh {
            for row in spec.split(',') {
                let (el, value) = row
                    .split_once('=')
                    .context("expected a donor and bond length such as O=0.983")?;
                let el = match el.trim().to_ascii_uppercase().as_str() {
                    "O" => "O",
                    "N" => "N",
                    "S" => "S",
                    "C" => "C",
                    "SE" => "Se",
                    "F" => "F",
                    _ => anyhow::bail!(
                        "D-H normalization needs a supported donor C, N, O, F, S or Se"
                    ),
                };
                let length = value.trim().parse::<f64>()?;
                ensure!(
                    (0.5..=2.).contains(&length),
                    "normalized D-H length must be 0.5 to 2 Å"
                );
                ensure!(
                    params.targets.insert(el.into(), length).is_none(),
                    "duplicate D-H target for {el}"
                )
            }
        }
        Ok(params)
    }
    fn search(&self, m: &Model, g: &Graph, bins: &Bins, h: usize, mut emit: impl FnMut(Hbond)) {
        let a = m.atom(h);
        if !a.h() || a.occ <= 0. {
            return;
        }
        for &donor in &g.adj[h] {
            let d = m.atom(donor.to);
            if (!donor_atom(d) && d.el != "C") || donor.d < 1e-8 {
                continue;
            }
            let normalized = self.targets.get(&d.el).copied();
            // Shift only the query point along the observed D-H vector.
            // Retain the original image indices for covariance and graph edges.
            let offset = donor.delta * (1. - normalized.unwrap_or(donor.d) / donor.d);
            let p = m.images[h].p + m.c.inv * offset;
            bins.neighbors(p, |j| {
                let z = m.atom(j);
                if !polar(z) || z.occ <= 0. || a.exclusive(z) || d.exclusive(z) {
                    return;
                }
                let cutoff = self.ha.unwrap_or_else(|| vdw(a) + vdw(z) - 0.12);
                m.c.shifts(m.images[j].p - p, cutoff, |s, v, ha| {
                    if ha < 0.4 || g.connected(h, j, s) || m.same_split_component(h, j, s) {
                        return;
                    }
                    let original = v + offset;
                    let da = (donor.delta - original).norm();
                    if da < 1.6 || da > self.da.unwrap_or_else(|| vdw(d) + vdw(z) + 0.5) {
                        return;
                    }
                    let dha = angle(donor.delta, v);
                    if dha >= self.angle.unwrap_or(100.) {
                        emit(Hbond {
                            donor,
                            acceptor: Edge {
                                to: j,
                                s,
                                d: original.norm(),
                                delta: original,
                            },
                            da,
                            angle: dha,
                            weak: d.el == "C",
                            normalized,
                            ha,
                        })
                    }
                });
            })
        }
    }
}
fn bonds(m: &Model, g: &Graph, bins: &Bins, h: usize, emit: impl FnMut(Hbond)) {
    HydrogenSearch::default().search(m, g, bins, h, emit)
}
fn hh(m: &Model, g: &Graph, i: usize, j: usize, s: H, d: f64, inter: bool, r: &mut Report) {
    let (a, b) = (m.atom(i), m.atom(j));
    if d >= 2.15 || (!r.scientific() && (d * 100.).round() >= 215.) || a.occ.max(b.occ) < 0.999 {
        return;
    }
    let (Some(x), Some(y)) = (g.adj[i].first(), g.adj[j].first()) else {
        return;
    };
    if g.adj[i]
        .iter()
        .any(|p| g.adj[j].iter().any(|q| p.to == q.to && p.s == add(s, q.s)))
    {
        return;
    }
    let polar_count = donor_atom(m.atom(x.to)) as usize + donor_atom(m.atom(y.to)) as usize;
    let offset = match polar_count {
        2 => 6,
        1 => 4,
        _ if hydrogen_count(m, g, x.to) == 3 || hydrogen_count(m, g, y.to) == 3 => 2,
        _ => 0,
    } + inter as usize;
    let lim = [
        [0.4, 0.5, 0.6],
        [0., 0.4, 0.6],
        [0.5, 0.6, 0.7],
        [0., 0.4, 0.5],
        [0.4, 0.5, 0.6],
        [0.1, 0.4, 0.5],
        [0.4, 0.5, 2.5],
        [0., 0.3, 0.6],
    ][offset];
    let short = ((2.4 - d) * 100.).round() / 100.;
    if short <= lim[0] && a.occ.min(b.occ) >= 0.999 {
        return;
    }
    let severity = if a.occ.min(b.occ) < 0.999 {
        'G'
    } else {
        grade(short, lim)
    };
    let where_ = if inter { "Inter" } else { "Intra" };
    r.plat(
        410 + offset,
        severity,
        format!(
            "Short {where_} H...H contact {} .. {} {d:.3} A",
            a.label, b.label
        ),
    );
    r.evidence(json!({"a":m.trace(i,[0;3]),"b":m.trace(j,s),"parents":[m.trace(x.to,x.s),m.trace(y.to,add(s,y.s))],
      "distance_A":d,"vdw_gap_A":-short,"same_fragment_image":!inter,"occupancies":[a.occ,b.occ]}))
}

fn heavy(m: &Model, g: &Graph, i: usize, j: usize, s: H, d: f64, has_h: bool, r: &mut Report) {
    let (a, b) = (m.atom(i), m.atom(j));
    // The compatibility profile groups tellurium with the metal
    // contacts. The native chalcogen-contact analysis keeps these pairs.
    if !r.scientific() && (a.el == "Te" || b.el == "Te") {
        return;
    }
    if part(a) && part(b) || a.occ.min(b.occ) < 0.05 && a.occ.max(b.occ) > 0.05 {
        return;
    }
    let short = vdw(a) + vdw(b) - d;
    if short <= 0. {
        return;
    }
    let (code, level, kind) = if polar(a) && polar(b) {
        if halogen(a) || halogen(b) {
            if short <= 0.10 || a.occ.max(b.occ) < 0.999 {
                return;
            }
            let (h, k) = if halogen(a) && (!halogen(b) || a.e().z >= b.e().z) {
                (i, j)
            } else {
                (j, i)
            };
            if hydrogen_count(m, g, k) > 0 {
                return;
            }
            let pair = (m.atom(h).el.as_str(), m.atom(k).el.as_str());
            let strong = match pair {
                ("I", "I") => 3.50,
                ("I", "Br" | "Cl" | "F") => 2.80,
                ("I", "N") => 2.65,
                ("I", "O") if g.adj[h].len() != 1 => 2.50,
                ("I", "O") if g.adj[k].len() == 1 => 2.70,
                ("I", "O") => 3.00,
                ("Br", "Br") => 3.35,
                ("Br", "N") => 2.75,
                ("Cl", "O") => 2.85,
                (_, _) if halogen(m.atom(k)) => 2.60,
                _ => f64::INFINITY,
            };
            let (code, lim, kind) = if halogen(m.atom(k)) {
                (434, [0.10, 0.45, 0.70], "halogen...halogen")
            } else {
                (431, [0.10, 0.30, 0.50], "halogen...acceptor")
            };
            (
                code,
                if d >= strong || a.occ.min(b.occ) < 0.999 {
                    'G'
                } else {
                    grade(short, lim)
                },
                kind,
            )
        } else {
            if d >= 2.9 || !has_h || hydrogen_count(m, g, i) + hydrogen_count(m, g, j) > 0 {
                return;
            }
            let tertiary = a.el == "N" && b.el == "N" && g.adj[i].len() == 4 && g.adj[j].len() == 4;
            (
                430,
                if tertiary {
                    'G'
                } else {
                    grade((short * 100.).round() / 100., [0., 0.19, 0.50])
                },
                "D...A",
            )
        }
    } else {
        if short <= 0.2 {
            return;
        }
        (
            if a.occ.max(b.occ) > 0.015 { 432 } else { 433 },
            'G',
            "X...Y",
        )
    };
    r.plat(
        code,
        level,
        format!(
            "Short Inter {kind} contact {} .. {} {d:.3} A",
            a.label, b.label
        ),
    );
    r.evidence(json!({"a":m.trace(i,[0;3]),"b":m.trace(j,s),"distance_A":d,"vdw_gap_A":-short,"occupancies":[a.occ,b.occ]}))
}

pub fn validate(
    m: &Model,
    g: &Graph,
    physical: &Graph,
    b: &crate::cif::Block,
    bridges: &[protons::Bridge],
    r: &mut Report,
) {
    let mut shared = HashSet::new();
    let mut hydrogens = HashSet::new();
    for item in bridges {
        hydrogens.insert(item.h);
        for (a, b) in [(item.a, item.b), (item.b, item.a)] {
            shared.insert((a.to, b.to, sub(b.s, a.s)));
        }
    }
    let coupled = disorder::coupled(m, b);
    let mut uncertain = Vec::new();
    let bins = Bins::new(
        m,
        (2. * m.atoms.iter().map(vdw).fold(0., f64::max) + 0.2).max(4.5),
    );
    let shell = packing::Packing::new(m, g);
    let cannot_encode = shell.analyze(g, &bins, r);
    let mut packing_review = Vec::new();
    if !r.scientific() {
        r.info("contact_connectivity","Asymmetric residue unit and directly bonded images. The contact table retains full periodic graph membership.");
    }
    let has_h = m.atoms.iter().any(Atom::h);
    for (id, &i) in m.origin.iter().enumerate() {
        let x = m.atom(i);
        if x.occ <= 0. || x.e().metal {
            continue;
        }
        if x.h()
            && x.occ >= 0.5
            && !hydrogens.contains(&i)
            && g.adj[i].len() == 1
            && let Some(p) = g.adj[i].first()
            && donor_atom(m.atom(p.to))
        {
            let mut found = false;
            bonds(m, g, &bins, i, |bond| {
                if m.atom(bond.acceptor.to).occ >= if r.current() { 0.05 } else { 0.50 }
                    && m.atom(bond.acceptor.to).occ + x.occ > 1. - 1e-5
                {
                    found = true
                }
            });
            if !found {
                let donor = m.atom(p.to);
                r.plat(
                    420,
                    if donor.el == "O" { 'B' } else { 'C' },
                    format!("D-H bond without acceptor {} -- {}", donor.label, x.label),
                );
                r.evidence(
                    json!({"donor":m.trace(p.to,p.s),"hydrogen":m.trace(i,[0;3]),"DH_A":p.d}),
                )
            }
        }
        let p = m.images[i].p;
        bins.neighbors(p, |j| {
            let y = m.atom(j);
            // Centre the smaller orbit first to retain all neighbours of a
            // special position, including equal distances with distinct ARUs.
            if y.occ <= 0.
                || y.e().metal
                || x.h() != y.h()
                || x.exclusive(y)
                || (x.mult, id) > (y.mult, m.images[j].site)
            {
                return;
            }
            let cutoff = if x.h() { 2.15 } else { vdw(x) + vdw(y) };
            m.c.shifts(m.images[j].p - p, cutoff, |s, _, d| {
                if d < 0.1
                    || g.connected(i, j, s)
                    || i == j && s < [0; 3]
                    || m.same_split_component(i, j, s)
                {
                    return;
                }
                let network =
                    !g.basis[g.component[i]].is_empty() || !g.basis[g.component[j]].is_empty();
                let local = shell.local(i, j, s);
                let current_network = !r.scientific() && r.current() && network;
                let inter = if current_network {
                    if x.h() {
                        !g.intra(i, j, s) && !local
                    } else {
                        !local
                    }
                } else {
                    !g.intra(i, j, s)
                };
                if x.h() {
                    hh(m, g, i, j, s, d, inter, r)
                } else if inter && !shared.contains(&(i, j, s)) {
                    // Conventional covalent radii can split a chelate.
                    // A verified common metal neighbour is evidence for
                    // an intramolecular X-M-X angle, not a missed donor.
                    if !r.scientific()
                        && !current_network
                        && physical.adj[i].iter().any(|v| {
                            m.atom(v.to).e().metal
                                && physical.adj[j]
                                    .iter()
                                    .any(|z| v.to == z.to && v.s == add(s, z.s))
                        })
                    {
                        return;
                    }
                    if let Some(&k) = coupled.get(&id)
                        && coupled.get(&m.images[j].site) == Some(&-k)
                    {
                        // Marginal occupancies p and 1-p alone do not determine
                        // simultaneous occupancy. Preserve the raw contact.
                        uncertain.push(json!({"a":m.trace(i,[0;3]),"b":m.trace(j,s),
                            "distance_A":d,"occupancies":[x.occ,y.occ],"fvar":k.abs(),
                            "joint_occupancy_bounds":[(x.occ+y.occ-1.).max(0.),x.occ.min(y.occ)]}));
                        // A single pair of coupled waters can still be in close
                        // contact. Require matching multi-atom alternatives.
                        let linked = |site: usize, v: i32| {
                            g.adj[site]
                                .iter()
                                .any(|e| coupled.get(&m.images[e.to].site) == Some(&v))
                        };
                        if !r.scientific() && linked(i, k) && linked(j, -k) {
                            return;
                        }
                    }
                    let prior = r.findings.len();
                    heavy(m, g, i, j, s, d, has_h, r);
                    if r.findings.len() != prior {
                        let f = r.findings.last_mut().unwrap();
                        f.evidence["same_periodic_fragment"] = json!(physical.intra(i, j, s));
                        f.evidence["within_bonded_residue_shell"] = json!(local);
                        f.evidence["covalent_path_length"] = json!(
                            closing_ring(
                                physical,
                                i,
                                Edge {
                                    to: j,
                                    s,
                                    d,
                                    delta: V::zeros()
                                }
                            )
                            .map(|n| n - 1)
                        );
                        // When the conventional packing table cannot be encoded,
                        // the standalone checker stops its contact screening.
                        // Retain every candidate with full signed translations.
                        if current_network
                            && cannot_encode
                            && matches!(f.code.as_str(), "PLAT430" | "PLAT432")
                        {
                            packing_review.push(r.findings.pop().unwrap())
                        }
                    }
                }
            })
        })
    }
    if !packing_review.is_empty() {
        r.note("Review the listed close contacts using their full symmetry operations. Some packing codes exceed the single-digit range of the reference program.");
        r.count("packing_contacts_for_review", packing_review.len());
        r.put("packing_contact_candidates", packing_review)
    }
    if !uncertain.is_empty() {
        r.note("Short contacts between sites controlled by complementary populations are recorded separately. Check whether both sites can be occupied together.");
        r.put("complementary_population_contacts", uncertain)
    }
}

/// Length of the shortest covalent return path in the physical crystal.
/// A path ending in another cell does not close a hydrogen-bonded ring.
fn closing_ring(g: &Graph, h: usize, a: Edge) -> Option<usize> {
    if !g.intra(h, a.to, a.s) {
        return None;
    }
    let mut q = VecDeque::from([(h, [0; 3], 0)]);
    let mut seen = HashSet::from([(h, [0; 3])]);
    while let Some((from, s, n)) = q.pop_front() {
        if n >= 31 || seen.len() > 8192 {
            break;
        }
        for e in &g.adj[from] {
            let next = (e.to, add(s, e.s));
            if next == (a.to, a.s) {
                return Some(n + 2);
            }
            if seen.insert(next) {
                q.push_back((next.0, next.1, n + 1))
            }
        }
    }
    None
}
fn network(m: &Model, adj: Vec<Vec<Edge>>) -> Value {
    let combined = Graph::from_adj(adj);
    let mut components = Vec::new();
    for (id, basis) in combined.basis.iter().enumerate() {
        let reps = m
            .origin
            .iter()
            .filter(|&&i| combined.component[i] == id)
            .map(|&i| m.label(i))
            .collect::<Vec<_>>();
        if !reps.is_empty() {
            components.push(json!({"id":id+1,"asu_sites":reps,"dimension":basis.len(),"translations":basis,"size_in_cell":combined.size[id]}))
        }
    }
    json!({"dimension":combined.dimension(),"components":components,"components_per_cell":combined.basis.len()})
}
pub fn list(
    m: &Model,
    g: &Graph,
    sigma: &Uncertainties,
    selected: Option<&BTreeSet<usize>>,
    args: &crate::options::Args,
    r: &mut Report,
) -> anyhow::Result<()> {
    let criteria = HydrogenSearch::from_args(args)?;
    let bins = Bins::new(m, criteria.ha.unwrap_or(3.3));
    let mut records = Vec::new();
    let mut strong = Vec::new();
    let mut weak = Vec::new();
    let mut classic = 0usize;
    for h in 0..m.images.len() {
        if !m.atom(h).h() {
            continue;
        }
        let site = m.images[h].site;
        criteria.search(m,g,&bins,h,|bond|{
            let Hbond{donor:d,acceptor:a,da,angle,weak:ch,normalized,ha}=bond;
            if m.atom(h).occ>=0.5&&m.atom(d.to).occ>=0.5&&m.atom(a.to).occ>=0.5{
                if ch{weak.push((h,a))}else{strong.push((h,a))}
            }
            if h!=m.origin[site]||selected.is_some_and(|sel|![h,d.to,a.to].iter().any(|&u|sel.contains(&m.images[u].site))){return}
            let query=[Point::neighbour(m,[0;3],&d),Point::image(m,h,[0;3]),Point::neighbour(m,[0;3],&a)];
            let su=sigma.propagate(&query,|w|{
                let h=if let Some(target)=normalized{
                    w[0]+(w[1]-w[0]).try_normalize(1e-9)?*target
                }else{w[1]};
                Some(vec![(w[2]-w[0]).norm(),crate::lattice::angle(w[0]-h,w[2]-h),(h-w[0]).norm(),(w[2]-h).norm()])
            },&[]);
            let intra=g.intra(h,a.to,a.s);
            if !ch{classic+=1}
            let mut entry=json!({"donor":m.trace(d.to,d.s),"hydrogen":m.label(h),"hydrogen_site":m.trace(h,[0;3]),"acceptor":m.trace(a.to,a.s),
                "DH_A":normalized.unwrap_or(d.d),"HA_A":ha,"DA_A":da,"DHA_deg":angle,"weak_CH":ch,"same_fragment_image":intra,
                "DA_su_A":su.as_ref().map(|s|s.total[0]),"DHA_su_deg":su.as_ref().map(|s|s.total[1]),"DH_su_A":su.as_ref().map(|s|s.total[2]),"HA_su_A":su.as_ref().map(|s|s.total[3]),
                "intramolecular_ring_size":closing_ring(g,h,a)});
            if let Some(target)=normalized{
                let fraction=m.images[h].p+m.c.inv*(d.delta*(1.-target/d.d));
                entry["observed"]=json!({"DH_A":d.d,"HA_A":a.d,"DHA_deg":crate::lattice::angle(d.delta,a.delta)});
                entry["normalized_H_fractional"]=json!(fraction.as_slice());
                entry["DH_su_A"]=Value::Null
            }
            records.push(entry);
        })
    }
    let mut graph = g.adj.clone();
    let mut links = HashSet::new();
    let mut extend = |adj: &mut Vec<Vec<Edge>>, edges: &[(usize, Edge)]| {
        for &(h, e) in edges {
            if !links.insert((h, e.to, e.s)) {
                continue;
            }
            adj[h].push(e);
            adj[e.to].push(e.reverse(h));
        }
    };
    for item in protons::bridges(m, g) {
        for e in [item.a, item.b] {
            if !g.connected(item.h, e.to, e.s) {
                strong.push((item.h, e))
            }
        }
    }
    extend(&mut graph, &strong);
    let conventional = network(m, graph.clone());
    extend(&mut graph, &weak);
    let all = network(m, graph);
    r.count("hydrogen_bonds", records.len());
    r.count("classical_hydrogen_bonds", classic);
    r.put("hydrogen_bonds", records);
    r.put("hydrogen_bond_network",json!({
        "criteria":{"maximum_HA_minus_vdw_A":criteria.ha.is_none().then_some(-0.12),
            "maximum_DA_minus_vdw_A":criteria.da.is_none().then_some(0.5),"maximum_HA_A":criteria.ha,"maximum_DA_A":criteria.da,
            "minimum_DHA_deg":criteria.angle.unwrap_or(100.),"normalize_DH_A":criteria.targets,"network_minimum_occupancy":0.5},
        "covalent_dimension":g.dimension(),"with_classical":conventional,"including_CH":all
    }));
    Ok(())
}
