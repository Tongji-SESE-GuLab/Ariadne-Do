//! Geometric stereochemistry from ordered or alternative molecular graphs. A branch key is
//! compared by successive spheres, grouping daughters under their parent.
//! Multiple bonds and ring closures create terminal duplicate nodes.
use crate::{
    graph::{Edge, Graph, add},
    lattice::*,
    model::Model,
    report::Report,
};
use serde_json::{Value, json};

mod disorder;
use disorder::View;

type Rank = Vec<Vec<Vec<u16>>>;
fn weight(m: &Model, i: usize) -> u16 {
    let a = m.atom(i);
    a.e().z as u16 * 24 + u16::from(a.el == "D")
}
fn order(m: &Model, g: &View, i: usize, e: &Edge) -> usize {
    let mut el = [m.atom(i).e().z, m.atom(e.to).e().z];
    el.sort();
    let n = g.neighbors(i).len().max(g.neighbors(e.to).len());
    let d = e.d;
    match el {
        [6, 6] if d < 1.25 && n <= 2 => 3,
        [6, 6] if d < 1.43 && n <= 3 => 2,
        [6, 7] if d < 1.21 && n <= 2 => 3,
        [6, 7] if d < 1.34 && n <= 3 => 2,
        [6, 8] if d < 1.31 && n <= 3 => 2,
        [7, 7] if d < 1.18 && n <= 2 => 3,
        [7, 7] if d < 1.32 && n <= 3 => 2,
        [7, 8] if d < 1.27 => 2,
        [8, 15 | 16] if d < 1.54 => 2,
        _ => 1,
    }
}
/// Bond-order duplicate nodes for the current sphere. Neighbouring
/// conjugated bonds are not separate full double bonds. For a tricoordinate
/// sp2 carbon, delocalisation contributes ONE duplicate, with the mean
/// atomic number of the possible partners. A nitrile contributes two.
/// Store Z in units of 1/24 to represent halves, thirds and quarters.
fn duplicates(m: &Model, g: &View, site: usize) -> Vec<u16> {
    let mut pi = Vec::new();
    let mut degree = 0usize;
    for e in g.neighbors(site).iter() {
        degree += 1;
        let count = order(m, g, site, e) - 1;
        if count == 0 {
            continue;
        }
        let z = m.atom(e.to).e().z;
        let terminal = matches!(z, 7 | 8 | 16) && g.neighbors(e.to).len() == 1;
        for _ in 0..count {
            pi.push((terminal, weight(m, e.to)))
        }
    }
    let valence: usize = match m.atom(site).e().z {
        6 | 14 | 32 => 4,
        7 if degree <= 2 => 3,
        8 => 2,
        _ => return pi.into_iter().map(|p| p.1).collect(),
    };
    let available = valence.saturating_sub(degree);
    if available == 0 {
        return Vec::new();
    }
    if pi.len() <= available {
        return pi.into_iter().map(|p| p.1).collect();
    }
    let terminal = pi.iter().filter(|p| p.0).count();
    if terminal >= available {
        pi.retain(|p| p.0)
    }
    let avg = (pi.iter().map(|p| u32::from(p.1)).sum::<u32>() / pi.len() as u32) as u16;
    vec![avg; available]
}
fn branch(
    m: &Model,
    g: &View,
    path: &mut Vec<(usize, H)>,
    depth: usize,
    budget: &mut usize,
) -> Option<Rank> {
    if *budget == 0 {
        return None;
    }
    *budget -= 1;
    let &(site, shift) = path.last()?;
    let mut rank = vec![vec![vec![weight(m, site)]]];
    if depth == 0 || m.atom(site).e().metal {
        return Some(rank);
    }
    let mut children = duplicates(m, g, site)
        .into_iter()
        .map(|v| vec![vec![vec![v]]])
        .collect::<Vec<Rank>>();
    for e in g.neighbors(site).iter() {
        let target = (e.to, add(shift, e.s));
        if path[path.len() - 2] == target {
            continue;
        }
        if path.contains(&target) {
            children.push(vec![vec![vec![weight(m, e.to)]]]);
        } else {
            path.push(target);
            children.push(branch(m, g, path, depth - 1, budget)?);
            path.pop();
        }
    }
    if !children.is_empty() {
        children.sort_by(|a, b| b.cmp(a));
        rank.push(vec![children.iter().map(|child| child[0][0][0]).collect()]);
        for level in 1..children.iter().map(Vec::len).max().unwrap_or(1) {
            rank.push(
                children
                    .iter()
                    .flat_map(|v| v.get(level).cloned().unwrap_or_else(|| vec![Vec::new()]))
                    .collect(),
            );
        }
    }
    Some(rank)
}
fn center(m: &Model, g: &View, i: usize, neighbors: &[Edge], component: usize) -> Option<Value> {
    let a = m.atom(i);
    let lone_pair = matches!(a.el.as_str(), "S" | "P" | "As" | "Se") && neighbors.len() == 3;
    if !(neighbors.len() == 4 || lone_pair)
        || !matches!(
            a.el.as_str(),
            "C" | "Si" | "Ge" | "N" | "P" | "As" | "S" | "Se" | "B" | "Sn"
        )
    {
        return None;
    }
    if neighbors.iter().any(|e| m.atom(e.to).e().metal) {
        return None;
    }
    if neighbors.iter().filter(|e| m.atom(e.to).el == "H").count() > 1 {
        return None;
    }
    let mut budget = 12000;
    let mut decision = None;
    for depth in 0..=10 {
        let mut priorities = Vec::new();
        for e in neighbors {
            let mut path = vec![(i, [0; 3]), (e.to, e.s)];
            let rank = branch(m, g, &mut path, depth, &mut budget)?;
            priorities.push((rank, e.delta, m.trace(e.to, e.s)))
        }
        if lone_pair {
            let v = -neighbors.iter().map(|e| e.delta.normalize()).sum::<V>();
            if v.norm() < 0.10 {
                return None;
            }
            priorities.push((
                vec![vec![vec![0]]],
                v.normalize(),
                json!({"atom":"lone pair"}),
            ))
        }
        priorities.sort_by(|a, b| b.0.cmp(&a.0));
        if priorities.windows(2).any(|p| p[0].0 == p[1].0) {
            continue;
        }
        let pos: [V; 4] = std::array::from_fn(|k| priorities[k].1);
        let signed = (pos[0] - pos[3])
            .cross(&(pos[1] - pos[3]))
            .dot(&(pos[2] - pos[3]));
        let [a1, a2, a3, a4] = pos.map(|v| v.normalize());
        let norm = (a1 - a4).cross(&(a2 - a4)).dot(&(a3 - a4));
        if norm.abs() < 0.50 {
            return None;
        }
        let descriptor = if norm < 0. { "R" } else { "S" };
        let spheres = priorities
            .iter()
            .map(|x| {
                x.0.iter()
                    .take(4)
                    .map(|s| {
                        s.iter()
                            .take(20)
                            .map(|n| n.iter().map(|&z| z as f64 / 24.).collect::<Vec<_>>())
                            .collect::<Vec<_>>()
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let atoms = priorities.into_iter().map(|x| x.2).collect::<Vec<_>>();
        decision = Some(
            json!({"atom":a.label,"descriptor":descriptor,"priority_order":atoms,
            "resolution_sphere":depth+1,"signed_six_volume_A3":if lone_pair{None}else{Some(signed)},
            "signed_normalized_volume":norm,"lone_pair":lone_pair,"component":component,
            "priority_spheres_Z":spheres,"priority_model":"atomic number, isotope D, valence-limited geometric bond orders, fractional duplicates for delocalized bonds, ring duplicates"}),
        );
        break;
    }
    decision
}
pub fn run(m: &Model, g: &Graph, r: &mut Report, full: bool, alerts: bool) {
    let mut centers = Vec::new();
    let sohncke = m.ops.iter().all(|op| det(op.rot) > 0);
    let centro = m.ops.iter().any(|op| op.rot == -IM::identity());
    let (code, condition) = if sohncke {
        (791, "Sohncke")
    } else if centro {
        (793, "centrosymmetric")
    } else {
        (792, "non-Sohncke, acentric")
    };
    let polymer = g.dimension() > 0;
    let states = disorder::States::new(m, g);
    let mut alternatives = Vec::new();
    let mut skipped = Vec::new();
    for &i in &m.origin {
        let result = states.resolve(i);
        if result.exhausted {
            skipped.push(m.label(i))
        }
        if let Some(versions) = result.alternatives {
            alternatives.push(versions)
        }
        let Some(value) = result.value else { continue };
        if alerts && (!r.current() || !polymer) {
            r.plat(
                code,
                'G',
                format!(
                    "Model chirality at {} ({condition}) {} Verify",
                    m.label(i),
                    value["descriptor"].as_str().unwrap()
                ),
            );
            r.evidence(value.clone())
        }
        centers.push(value);
    }
    r.count("stereocentres", centers.len());
    if !skipped.is_empty() {
        r.note("Stereochemical priority search exceeded 128 disorder states. Affected sites are listed in stereochemistry_unresolved.");
        r.put("stereochemistry_unresolved", skipped)
    }
    if !alternatives.is_empty() {
        r.count("stereocentres_with_alternatives", alternatives.len());
        r.put("stereocentre_alternatives", alternatives);
    }
    if full {
        r.info("stereochemistry", condition);
        r.put("stereocentres", centers)
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    use crate::cif;
    fn analyze(chiral: bool, reverse: bool) -> Report {
        let mut body="data_chiral\n_cell_length_a 20\n_cell_length_b 20\n_cell_length_c 20\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n_space_group_name_H-M_alt 'P 1'\nloop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\nC1 C .5 .5 .5\n".to_string();
        for (i, (mut t, d, v)) in [
            ("I", 2.12, [1., 1., 1.]),
            ("Br", 1.93, [1., -1., -1.]),
            ("Cl", 1.78, [-1., 1., -1.]),
            ("F", 1.38, [-1., -1., 1.]),
        ]
        .into_iter()
        .enumerate()
        {
            if !chiral && i == 3 {
                t = "Cl"
            }
            let mut p = V::from(v) * (d / 20. / 3f64.sqrt());
            if reverse {
                p.x = -p.x
            }
            body += &format!("{t}{i} {t} {} {} {}\n", 0.5 + p.x, 0.5 + p.y, 0.5 + p.z)
        }
        let b = cif::parse(&body).unwrap().remove(0);
        let mut r = Report::default();
        let m = Model::make(&b, &mut r).unwrap();
        let g = Graph::build(&m, &b).unwrap();
        run(&m, &g, &mut r, true, true);
        r
    }
    #[test]
    fn enantiomers_and_identical_groups() {
        let a = analyze(true, false);
        let b = analyze(true, true);
        assert_eq!(a.data["stereocentres"][0]["descriptor"], "S");
        assert_eq!(b.data["stereocentres"][0]["descriptor"], "R");
        assert_eq!(analyze(false, false).metrics["stereocentres"], 0.);
    }
}
