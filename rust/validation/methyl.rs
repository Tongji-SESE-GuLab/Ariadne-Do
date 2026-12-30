//! Methyl geometry from the periodic bond graph. Work in one Cartesian
//! frame, adding the second lattice shift to the first along the bond path.
use super::*;
use crate::graph::{Edge, add};
use serde_json::Value;

pub(super) fn inspect(
    m: &Model,
    g: &Graph,
    i: usize,
    r: &mut Report,
    rows: &mut Vec<Value>,
    full: bool,
) {
    if m.atom(i).el != "C" || g.adj[i].len() != 4 || m.atom(i).occ < 0.999 {
        return;
    }
    let (hydrogens, heavy): (Vec<&Edge>, Vec<&Edge>) =
        g.adj[i].iter().partition(|e| m.atom(e.to).h());
    let [axis] = heavy.as_slice() else { return };
    if m.atom(axis.to).e().metal || g.adj[i].iter().any(|e| m.atom(e.to).occ < 0.999) {
        return;
    }
    let name = m.label(i);
    let tetrahedral = (-1_f64 / 3.).acos().to_degrees();
    let mut angles = Vec::new();
    for (index, h) in hydrogens.iter().enumerate() {
        let mut check = |other: &Edge, code: usize, kind: &str, limits: [f64; 3]| {
            let theta = angle(h.delta, other.delta);
            let error = (theta - tetrahedral).abs();
            let flagged = r.scientific() && error > limits[0];
            if !flagged && !full {
                return;
            }
            let value = json!({"atom":name,"kind":kind,"angle_deg":theta,
                "expected_deg":tetrahedral,"a":m.trace(h.to,h.s),"b":m.trace(other.to,other.s),
                "absolute_deviation_deg":error});
            if flagged {
                r.plat(
                    code,
                    grade(error, limits),
                    format!("Methyl {name} {kind} angle {theta:.2} degrees"),
                );
                r.evidence(value.clone());
            }
            if full {
                angles.push(value)
            }
        };
        check(axis, 390, "X-C-H", [6.5, 9.5, 50.]);
        for partner in &hydrogens[..index] {
            check(partner, 391, "H-C-H", [7.5, 9.5, 50.])
        }
    }
    let mut trans = Value::Null;
    let mut sum = None;
    let x = axis.to;
    if matches!(m.atom(x).el.as_str(), "C" | "N") && g.adj[x].len() == 3 {
        let ends = g.adj[x]
            .iter()
            .filter(|e| e.to != i || add(e.s, axis.s) != [0; 3])
            .collect::<Vec<_>>();
        if let [u, v] = ends.as_slice() {
            let total =
                angle(u.delta, v.delta) + angle(u.delta, -axis.delta) + angle(-axis.delta, v.delta);
            sum = Some(total);
            if total > 350. && ends.iter().all(|e| m.atom(e.to).occ >= 0.999) {
                let mut best = 0.;
                for h in &hydrogens {
                    for e in &ends {
                        let phi = torsion(h.delta, V::zeros(), axis.delta, axis.delta + e.delta);
                        if phi.abs() > best {
                            best = phi.abs();
                            if full || best >= 179.5 {
                                trans = json!({"atom":name,"torsion_deg":phi,"departure_from_trans_deg":180.-best,
                                    "parent_angle_sum_deg":total,"parent":m.label(x),
                                    "sites":[m.trace(h.to,h.s),m.trace(i,[0;3]),m.trace(x,axis.s),m.trace(e.to,add(axis.s,e.s))]});
                            }
                        }
                    }
                }
                if best >= 179.5 {
                    r.plat(380,'G',format!("Check methyl orientation at {name} on trigonal {}. H-C-X-Y torsion {best:.2} degrees",m.label(x)));
                    r.evidence(trans.clone());
                }
            }
        }
    }
    if full {
        rows.push(
            json!({"atom":name,"parent":m.trace(x,axis.s),"angles":angles,
        "parent_angle_sum_deg":sum,"nearest_trans":trans}),
        )
    }
}
