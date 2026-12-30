//! Chordless planar carbon hexagons. Local paths are lifted to the
//! translation lattice so cells containing only half a ring are valid.
use super::*;
use crate::graph::{add, bond_orbit_at, sub};

type Node = (usize, H);

pub(super) fn inspect(m: &Model, g: &Graph, r: &mut Report, full: bool) {
    let eligible: Vec<_> = m
        .images
        .iter()
        .enumerate()
        .map(|(i, _)| {
            let a = m.atom(i);
            if a.el != "C" || a.occ < 0.999 {
                return false;
            }
            let nb = g.adj[i]
                .iter()
                .filter(|e| !m.atom(e.to).e().metal && m.atom(e.to).occ >= 0.999)
                .collect::<Vec<_>>();
            matches!(nb.len(), 2 | 3) && nb.iter().filter(|e| m.atom(e.to).el == "C").count() >= 2
        })
        .collect();
    let mut seen = BTreeSet::new();
    let mut records = vec![];
    let mut count = 0;
    let mut budget = 500_000usize;
    for &root in &m.origin {
        if !eligible[root] {
            continue;
        }
        let mut pending = vec![vec![(root, [0; 3])]];
        while let Some(path) = pending.pop() {
            if budget == 0 {
                r.note("Planar C6 search reached its path limit.");
                return;
            }
            budget -= 1;
            let &(i, t) = path.last().unwrap();
            if path.len() < 6 {
                for e in &g.adj[i] {
                    if !eligible[e.to] || m.images[e.to].site < m.images[root].site {
                        continue;
                    }
                    let node = (e.to, add(t, e.s));
                    if path.contains(&node) {
                        continue;
                    }
                    let mut next = path.clone();
                    next.push(node);
                    pending.push(next)
                }
                continue;
            }
            if !g.connected(i, root, sub([0; 3], t)) {
                continue;
            }
            let pairs = (0..6).flat_map(|i| (i + 1..6).map(move |j| (i, j)));
            if pairs
                .filter(|(i, j)| !matches!(j - i, 1 | 5))
                .any(|(a, b)| g.connected(path[a].0, path[b].0, sub(path[b].1, path[a].1)))
            {
                continue;
            }
            let frac = |&(k, h): &Node| m.images[k].p + vec(h);
            let mut edges = (0..6)
                .map(|idx| {
                    let a = &path[idx];
                    let b = &path[(idx + 1) % 6];
                    bond_orbit_at(m, m.images[a.0].site, frac(a), m.images[b.0].site, frac(b))
                })
                .collect::<Vec<_>>();
            edges.sort_unstable();
            if !seen.insert(edges) {
                continue;
            }
            let points = path.iter().map(|x| m.c.a * frac(x)).collect::<Vec<_>>();
            let lengths: [f64; 6] =
                std::array::from_fn(|j| (points[j] - points[(j + 1) % 6]).norm());
            let angles: [f64; 6] = std::array::from_fn(|j| {
                angle(
                    points[(j + 5) % 6] - points[j],
                    points[(j + 1) % 6] - points[j],
                )
            });
            if angles.iter().any(|v| !(100.0..=140.).contains(v)) {
                continue;
            }
            let Ok((_, _, plane)) = crate::geometry::plane(&points) else {
                continue;
            };
            if plane["max_abs_A"].as_f64().unwrap_or(1.) > 0.12 {
                continue;
            }
            let mean = lengths.iter().sum::<f64>() / 6.;
            if !(1.25..=1.49).contains(&mean) {
                continue;
            }
            let span = lengths.iter().copied().fold(f64::NEG_INFINITY, f64::max)
                - lengths.iter().copied().fold(f64::INFINITY, f64::min);
            let phenyl = path
                .iter()
                .filter(|(k, _)| {
                    g.adj[*k]
                        .iter()
                        .any(|e| m.atom(e.to).h() && m.atom(e.to).occ >= 0.999)
                })
                .count()
                >= 5;
            let offset = if phenyl { 0 } else { 3 };
            let diff = mean - 1.395;
            let limits = if !phenyl {
                [0.03, 0.06, 0.09]
            } else if diff > 0. {
                [0.01, 0.02, 0.03]
            } else {
                [0.02, 0.03, 0.04]
            };
            let distance = if r.scientific() {
                diff.abs()
            } else {
                (diff.abs() * 1000.).round() / 1000.
            };
            count += 1;
            if !full && distance <= limits[0] && span <= 0.15 {
                continue;
            }
            let labels = path.iter().map(|&(k, h)| m.trace(k, h)).collect::<Vec<_>>();
            let record = json!({"sites":labels,"phenyl":phenyl,"bonds_A":lengths,"angles_deg":angles,"plane":plane,
                "mean_A":mean,"range_A":span,"reference_A":1.395,"thresholds_A":limits});
            let start = m.label(root);
            let end = m.label(
                path.iter()
                    .max_by_key(|(k, _)| m.images[*k].site)
                    .unwrap()
                    .0,
            );
            if distance > limits[0] {
                let code = 330 + offset + usize::from(diff < 0.);
                let severity = if diff > 0. && !phenyl && !r.scientific() && distance <= limits[1] {
                    'G'
                } else {
                    grade(distance, limits)
                };
                r.plat(
                    code,
                    severity,
                    format!("Planar C6 mean C-C distance {start} -- {end} {mean:.5} Å"),
                );
                r.evidence(record.clone())
            }
            if span > 0.15 {
                r.plat(
                    332 + offset,
                    grade(span, [0.15, 0.25, 0.35]),
                    format!("Planar C6 C-C range {start} -- {end} {span:.5} Å"),
                );
                r.evidence(record.clone())
            }
            if full {
                records.push(record)
            }
        }
    }
    r.count("planar_C6_rings", count);
    if full {
        r.put("planar_C6_geometry", records)
    }
}
