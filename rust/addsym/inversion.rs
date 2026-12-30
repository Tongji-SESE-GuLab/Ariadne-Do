//! Inversion as a compatible index-two supergroup. With x' = x + u
//! translations transform by (I-R)u. Enumerate conventional origin choices
//! modulo translations, then fit polar origin directions to matched sites.
//! Test the added glide/screw absences independently against measured I.
use super::*;
use crate::reflection::Data;
use serde_json::Value;
use std::sync::{LazyLock, Mutex};

#[derive(Clone, Copy)]
struct Setting {
    sg: &'static SpaceGroup,
    u: V,
    t: V,
}
fn settings(ops: &[Op]) -> Vec<Setting> {
    // Cache only standard crystallographic settings, never input coordinates.
    static CACHE: LazyLock<Mutex<BTreeMap<String, Vec<Setting>>>> = LazyLock::new(Default::default);
    let Some(source) = identify(ops) else {
        return Vec::new();
    };
    if let Some(list) = CACHE.lock().unwrap().get(&source.hm) {
        return list.clone();
    }
    let mut out = vec![];
    let id = IM::identity();
    let axes: [i32; 3] = std::array::from_fn(|k| {
        if ops.iter().all(|op| op.rot.column(k) == id.column(k)) {
            1
        } else {
            24
        }
    });
    let cent = ops.iter().filter(|op| op.rot == id).collect::<Vec<_>>();
    let mut used = HashSet::new();
    for g in GROUPS
        .iter()
        .filter(|g| g.centro && g.ops.len() == ops.len() * 2)
    {
        if !ops.iter().all(|a| g.ops.iter().any(|b| a.rot == b.rot))
            || !cent.iter().all(|c| g.ops.contains(c))
        {
            continue;
        }
        let Some(neg) = g.ops.iter().find(|x| x.rot == -id) else {
            continue;
        };
        // Smaller rotations first allow most trials to fail after one test.
        let restricted = ops
            .iter()
            .filter(|op| op.rot != id)
            .map(|op| {
                let choices = g
                    .ops
                    .iter()
                    .filter(|x| x.rot == op.rot)
                    .map(|x| x.t)
                    .collect::<Vec<_>>();
                (id - op.rot, nalgebra::Vector3::from(op.t), choices)
            })
            .collect::<Vec<_>>();
        for i in 0..axes[0] {
            for j in 0..axes[1] {
                for k in 0..axes[2] {
                    let u = nalgebra::Vector3::new(i, j, k);
                    if restricted.iter().any(|(m, v, choices)| {
                        !choices.contains(&H::from((m * u + v).map(|q| q.rem_euclid(24))))
                    }) {
                        continue;
                    }
                    let t = nalgebra::Vector3::from(neg.t) - 2 * u;
                    let key = cent
                        .iter()
                        .map(|op| {
                            H::from((t + nalgebra::Vector3::from(op.t)).map(|q| q.rem_euclid(24)))
                        })
                        .min()
                        .unwrap();
                    if used.insert(key) {
                        out.push(Setting {
                            sg: g,
                            u: u.cast::<f64>() / 24.,
                            t: wrap(t.cast::<f64>() / 24.),
                        })
                    }
                }
            }
        }
    }
    CACHE.lock().unwrap().insert(source.hm.clone(), out.clone());
    out
}

fn matching(
    m: &Model,
    bins: &Bins,
    sites: &[usize],
    pos: &[usize],
    t: V,
    limit: f64,
) -> Option<Vec<usize>> {
    let mut assignments = Vec::with_capacity(sites.len());
    for &i in sites {
        let p = t - m.images[i].p;
        let mut options = Vec::new();
        bins.neighbors(p, |j| {
            if pos[j] == usize::MAX || m.atom(i).el != m.atom(j).el {
                return;
            }
            m.c.shifts(m.images[j].p - p, limit, |_, _, d| {
                options.push((pos[j], d))
            });
        });
        if options.is_empty() {
            return None;
        }
        options.sort_unstable_by(|a, b| a.1.total_cmp(&b.1).then(a.0.cmp(&b.0)));
        assignments.push(options);
    }
    let a = assigned(&assignments)?;
    // A center of order two must be an involution on the labeled sites.
    a.iter().enumerate().all(|(i, &j)| a[j] == i).then_some(a)
}
pub(super) fn search(
    m: &Model,
    r: &mut Report,
    sites: &[usize],
    pos: &[usize],
    seeds: &[usize],
    tol: f64,
    full: bool,
) {
    if m.ops.iter().any(|o| o.rot == -IM::identity()) || sites.len() < 2 || sites.len() > 8000 {
        return;
    }
    // A broad metric envelope tests pseudosymmetry. The independent
    // user tolerance remains the criterion for a close positional match.
    let envelope = tol.max(0.70);
    let origin = m.ops.iter().map(|o| o.rot.cast::<f64>()).sum::<M>() / m.ops.len() as f64;
    let polar = origin.norm() > 1e-5;
    let bins = Bins::new(m, if polar { envelope * 2. } else { envelope });
    let mut results = Vec::new();
    let mut tried = 0usize;
    let mut seen = Vec::<V>::new();
    let mut best = f64::INFINITY;
    let mut selected = String::new();
    let mut limit = 2_000_000usize;
    'settings: for setting in settings(&m.ops) {
        for &j in seeds.iter().take(if polar { seeds.len() } else { 1 }) {
            let mut t = setting.t;
            if polar {
                let diff = m.images[seeds[0]].p + m.images[j].p - t;
                t += origin * (diff + vec(m.c.nearest(diff).0));
            }
            if seen.iter().any(|&v| m.c.near(t - v, 1e-5)) {
                continue;
            }
            seen.push(t);
            tried += 1;
            if limit < sites.len() {
                r.note("Inversion candidate comparison budget reached");
                break 'settings;
            }
            limit -= sites.len();
            let Some(map) = matching(
                m,
                &bins,
                sites,
                pos,
                t,
                if polar { 2. * envelope } else { envelope },
            ) else {
                continue;
            };
            if polar {
                let mut mean = V::zeros();
                for (i, &j) in map.iter().enumerate() {
                    let delta = m.images[sites[i]].p + m.images[sites[j]].p - t;
                    mean += delta + vec(m.c.nearest(delta).0)
                }
                t += origin * mean / sites.len() as f64;
            }
            if results.iter().any(|(v, _)| m.c.near(t - *v, 1e-5)) {
                continue;
            }
            let mut peak = 0f64;
            let (mut sum, mut adp, mut close) = (0., 0., 0usize);
            let mut pairs = vec![];
            for (i, &j) in map.iter().enumerate() {
                let (l, k) = (sites[i], sites[j]);
                let (s, _, d) = m.c.nearest(m.images[l].p + m.images[k].p - t);
                sum += d * d;
                peak = peak.max(d);
                close += usize::from(d <= tol);
                adp += (m.images[l].u - m.images[k].u).norm_squared();
                if full && m.origin[m.images[l].site] == l {
                    pairs.push(json!({"site":m.label(l),"mate":m.trace(k,s),"deviation_A":d,"minimum_site_shift_A":0.5*d}));
                }
            }
            if peak > envelope + 1e-9 {
                continue;
            }
            let rms = (sum / sites.len() as f64).sqrt();
            if rms < best {
                selected = setting.sg.hm.clone();
                best = rms
            }
            let u = wrap(setting.u - (t - setting.t) * 0.5);
            let mut candidate = json!({"group":setting.sg.hm,"IT_number":setting.sg.n,"Hall":setting.sg.hall,
                "origin_shift_add_to_input":u.as_slice(),"inversion_translation":wrap(t).as_slice(),
                "inversion_centre_fractional":(wrap(t)*0.5).as_slice(),"max_A":peak,"rms_A":rms,
                "rms_tensor_difference_A2":(adp/sites.len()as f64).sqrt(),"matched":sites.len(),"within_tolerance":close,
                "tolerance_A":tol,"screen_A":envelope,"position_test":if peak<=tol{"close"}else{"pseudo"},
                "site_selection":"full-occupancy non-hydrogen sites, element-preserving bijection"});
            if full {
                candidate["pairs"] = json!(pairs)
            }
            results.push((t, candidate));
        }
    }
    r.count("inversion_settings_tested", tried);
    if results.is_empty() {
        return;
    }
    let mut candidates = results.into_iter().map(|(_, v)| v).collect::<Vec<_>>();
    candidates.sort_by(|a, b| {
        a["rms_A"]
            .as_f64()
            .unwrap()
            .total_cmp(&b["rms_A"].as_f64().unwrap())
    });
    let first = &candidates[0];
    let close = first["position_test"] == "close";
    // With very few sites a loose inversion is common by chance. Keep the
    // metric for review without diagnosing a higher group from that alone.
    if close || sites.len() / m.ops.len() >= 4 {
        let mut evidence = first.clone();
        evidence.as_object_mut().unwrap().remove("pairs");
        if !r.findings.iter().any(|x| x.code == "PLAT111") {
            r.plat(
                111,
                if close { 'B' } else { 'G' },
                format!(
                    "Inversion matches all {} ordered sites, RMS deviation {best:.4} A",
                    sites.len()
                ),
            );
            r.evidence(evidence.clone());
        }
        if !r.findings.iter().any(|x| x.code == "PLAT113") {
            r.plat(
                113,
                'G',
                format!("Test {} with the fitted origin shift", selected),
            );
            r.evidence(evidence);
        }
        r.info("inversion_supergroup", selected);
    }
    r.put("inversion_candidates", candidates);
}
pub(crate) fn reflections(m: &Model, data: &Data, r: &mut Report) {
    let Some(list) = r
        .data
        .get_mut("inversion_candidates")
        .and_then(Value::as_array_mut)
    else {
        return;
    };
    for candidate in list {
        let Some(g) = candidate["group"].as_str().and_then(find_group) else {
            continue;
        };
        candidate["extinction_test"] = extinction(&m.ops, g, data);
    }
}

pub(super) fn extinction(old: &[Op], g: &SpaceGroup, data: &Data) -> Value {
    let mut hits = Vec::new();
    let (mut n, mut count, mut total, mut unknown, mut ss, mut sum) =
        (0usize, 0usize, 0usize, 0usize, 0f64, 0f64);
    let mut group = Vec::new();
    for row in &data.rows {
        group.push(row.h);
        if data.hklf == 5 && row.batch < 0 {
            continue;
        }
        // A summed observation can reject an extinction only if every
        // indexed component must vanish in that candidate.
        let test = row.work()
            && group.iter().all(|&h| extinct(&g.ops, h))
            && group.iter().any(|&h| !extinct(old, h));
        group.clear();
        if !test {
            continue;
        }
        if !(row.sig > 0. && row.sig.is_finite()) {
            unknown += 1;
            continue;
        }
        let z = row.i / row.sig;
        n += 1;
        sum += z;
        ss += z * z;
        if z > 3. {
            count += 1;
            if z > 5. {
                total += 1
            }
            hits.push((z, row.h, row.row));
        }
    }
    hits.sort_unstable_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
    let strongest = hits
        .iter()
        .take(10)
        .map(|&(z, h, row)| json!({"hkl":h,"I_over_sigma":z,"row":row}))
        .collect::<Vec<_>>();
    json!({"source":data.source,"new_absences_measured":n,"above_3sigma":count,"above_5sigma":total,
            "missing_sigma":unknown,"mean_I_over_sigma":(n>0).then(||sum/n as f64),"rms_I_over_sigma":(n>0).then(||(ss/n as f64).sqrt()),
            "strongest":strongest,"status":if n==0{"no_discriminating_measurements"}else if total>0{"strong_violations"}else if count>0{"review_violations"}else{"no_observed_violations"}})
}
