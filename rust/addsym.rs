//! Test lattice automorphisms by one-to-one, element-preserving matches.
pub(crate) mod inversion;
pub(crate) mod symmetrize;
use crate::{graph::Bins, lattice::*, model::Model, report::Report};
use serde_json::json;
use std::collections::{BTreeMap, HashSet};
pub fn lattice_laws(c: &Cell, ops: &[Op], tol: f64) -> Vec<IM> {
    let mut found = Vec::new();
    let rotations = rotations(c, tol);
    for m in rotations {
        if det(m) < 0 || ops.iter().any(|o| o.rot == m || o.rot == -m) {
            continue;
        }
        // Take one representative of each left coset of the reciprocal Laue group.
        if found
            .iter()
            .any(|&g| ops.iter().any(|o| g * o.rot == m || g * o.rot == -m))
        {
            continue;
        }
        found.push(m)
    }
    found
}
fn match_site(
    i: usize,
    edges: &[Vec<(usize, f64)>],
    assign: &mut [usize],
    seen: &mut [bool],
) -> bool {
    for &(j, _) in &edges[i] {
        if seen[j] {
            continue;
        }
        seen[j] = true;
        if assign[j] == usize::MAX || match_site(assign[j], edges, assign, seen) {
            assign[j] = i;
            return true;
        }
    }
    false
}
fn assigned(edges: &[Vec<(usize, f64)>]) -> Option<Vec<usize>> {
    let mut a = vec![usize::MAX; edges.len()];
    let mut seen = vec![false; edges.len()];
    for (i, row) in edges.iter().enumerate() {
        if let Some(j) = row.iter().find(|(j, _)| a[*j] == usize::MAX) {
            a[j.0] = i;
            continue;
        }
        seen.fill(false);
        if !match_site(i, edges, &mut a, &mut seen) {
            return None;
        }
    }
    let mut res = vec![0; edges.len()];
    for (j, &i) in a.iter().enumerate() {
        res[i] = j
    }
    Some(res)
}
pub fn search(m: &Model, r: &mut Report, tol: f64, full: bool) {
    let rotations = rotations(&m.c, 0.008);
    let laws = lattice_laws(&m.c, &m.ops, 0.012);
    r.count("metric_twin_candidates", laws.len());
    r.count("lattice_automorphisms", rotations.len());
    if full {
        r.put("metric_rotations",rotations.iter().map(|&x|json!({"direct":irows(x),"reciprocal":irows(x.transpose()),"relative_metric_error":m.c.metric_error(x.cast())})).collect::<Vec<_>>());
        r.put(
            "metric_twin_laws",
            laws.iter()
                .map(|x| irows(x.transpose()))
                .collect::<Vec<_>>(),
        )
    }
    let mut by_el = BTreeMap::<usize, Vec<usize>>::new();
    let mut active = Vec::new();
    let mut pos = vec![usize::MAX; m.images.len()];
    for (i, _) in m.images.iter().enumerate() {
        let x = m.atom(i);
        if !x.h() && x.occ >= 0.99 {
            by_el.entry(x.e().z).or_default().push(i);
            pos[i] = active.len();
            active.push(i)
        }
    }
    let Some(seeds) = by_el.values().min_by_key(|x| x.len()) else {
        r.note("No fully occupied non-H sites for additional symmetry search");
        return;
    };
    let bins = Bins::new(m, tol);
    let mut accepted = Vec::new();
    let mut partial = Vec::new();
    let mut tested = 0;
    let mut inversion = false;
    let mut translation = false;
    let mut general = false;
    let mut suggested = HashSet::new();
    let mut budget = 4_000_000usize;
    'outer: for rot in rotations {
        let mut translations = Vec::new();
        let mat = rot.cast::<f64>();
        for &s in seeds {
            let mut t = wrap(m.images[s].p - mat * m.images[seeds[0]].p);
            if m.ops
                .iter()
                .any(|o| o.rot == rot && m.c.near(t - vec(o.t) / 24., tol))
                || translations.iter().any(|&v| m.c.near(t - v, tol))
            {
                continue;
            }
            translations.push(t);
            tested += 1;
            let mut edges = Vec::<Vec<(usize, f64)>>::new();
            let mut missing = 0usize;
            let mut misses = Vec::new();
            let max_missing = if full { active.len() / 10 } else { 0 };
            for &i in &active {
                if budget == 0 {
                    r.note("Additional symmetry search reached the site comparison budget");
                    break 'outer;
                }
                budget -= 1;
                let p = mat * m.images[i].p + t;
                let mut candidates = Vec::new();
                bins.neighbors(p, |j| {
                    if pos[j] == usize::MAX || m.atom(i).el != m.atom(j).el {
                        return;
                    }
                    let d = m.images[j].p - p;
                    m.c.shifts(d, tol, |_, _, distance| candidates.push((pos[j], distance)));
                });
                candidates.sort_by(|x, y| x.1.total_cmp(&y.1).then(x.0.cmp(&y.0)));
                if candidates.is_empty() {
                    missing += 1;
                    misses.push(m.label(i));
                    if missing > max_missing {
                        break;
                    }
                }
                edges.push(candidates)
            }
            if missing > 0 {
                if missing <= max_missing && partial.len() < 20 {
                    partial.push(json!({"rotation":irows(rot),"translation":t.as_slice(),"nonfit_sites":misses,"matched_fraction_upper_bound":1.-missing as f64/active.len() as f64}))
                }
                continue;
            }
            let Some(pair) = assigned(&edges) else {
                continue;
            };
            let mut delta = V::zeros();
            for (i, &j) in pair.iter().enumerate() {
                let err = m.images[active[j]].p - mat * m.images[active[i]].p - t;
                delta += err + vec(m.c.nearest(err).0);
            }
            let refined = wrap(t + delta / active.len() as f64);
            let distances = |trans: V| -> (f64, f64) {
                let (mut sum, mut mx) = (0., 0f64);
                for (i, &j) in pair.iter().enumerate() {
                    let d =
                        m.c.nearest(m.images[active[j]].p - mat * m.images[active[i]].p - trans)
                            .2;
                    sum += d * d;
                    mx = mx.max(d)
                }
                ((sum / active.len() as f64).sqrt(), mx)
            };
            if distances(refined).1 <= tol {
                t = refined
            }
            let (rms, max) = distances(t);
            let kind = if rot == IM::identity() {
                translation = true;
                "translation"
            } else if rot == -IM::identity() {
                inversion = true;
                "inversion"
            } else {
                general = true;
                "rotation"
            };
            let ticks = ivec(t * 24.);
            let mut name = None;
            if m.c.near(t - vec(ticks) / 24., 0.02) && suggested.len() < 12 && accepted.len() < 64 {
                let mut generators = m.ops.clone();
                generators.push(Op {
                    rot,
                    t: ticks.map(|k| k.rem_euclid(24)),
                });
                if let Ok(ext) = closure(&generators)
                    && let Some(sg) = identify(&ext)
                {
                    suggested.insert(sg.hm.clone());
                    name = Some(&sg.hm);
                }
            }
            accepted.push(json!({"kind":kind,"rotation":irows(rot),"translation":t.as_slice(),"rms_A":rms,"max_A":max,"matched":pair.len(),"candidate_group":name}));
            if accepted.len() >= 384 {
                r.note("Additional symmetry table truncated at 384 operations");
                break 'outer;
            }
        }
    }
    r.count("symmetry_candidates_tested", tested);
    r.count("additional_operations", accepted.len());
    if translation {
        r.plat(
            110,
            'B',
            "Additional translation fits ordered non-hydrogen sites",
        )
    }
    if inversion {
        r.plat(
            111,
            'B',
            "Possible inversion symmetry in ordered non-hydrogen sites",
        )
    }
    if general {
        r.plat(
            112,
            'C',
            "Additional metric rotation matches the ordered structure",
        )
    }
    let mut names = suggested.into_iter().collect::<Vec<_>>();
    names.sort();
    if !names.is_empty() {
        r.info("possible_space_group", names.join(" / "));
        r.plat(
            113,
            'G',
            format!("Candidate group extension: {}", names.join(", ")),
        )
    }
    if full || !accepted.is_empty() {
        r.put("additional_symmetry", accepted)
    }
    if full {
        r.put("partial_symmetry", partial)
    }
    inversion::search(m, r, &active, &pos, seeds, tol, full);
}
