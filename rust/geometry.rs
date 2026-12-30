use crate::uncertainty::{self, Point, Uncertainties};
use crate::{
    cif::{Block, su},
    graph::*,
    lattice::*,
    model::*,
    options::Args,
    report::Report,
};
use anyhow::{Context, Result, bail, ensure};
use serde_json::{Value, json};
use std::{
    collections::{BTreeSet, HashSet},
    f64::consts::PI,
};

mod assignment;
mod precision;
fn centroid(v: &[V]) -> V {
    v.iter().copied().sum::<V>() / v.len() as f64
}
pub fn plane(v: &[V]) -> Result<(V, V, Value)> {
    ensure!(v.len() >= 3, "a plane needs at least 3 atoms");
    let center = centroid(v);
    let cov = v
        .iter()
        .map(|p| (p - center) * (p - center).transpose())
        .sum::<M>();
    let eig = cov.symmetric_eigen();
    let mut order = [0, 1, 2];
    order.sort_by(|&i, &j| eig.eigenvalues[i].total_cmp(&eig.eigenvalues[j]));
    ensure!(
        eig.eigenvalues[order[1]] > 1e-10,
        "collinear points, plane undefined"
    );
    let mut normal = eig.eigenvectors.column(order[0]).into_owned();
    if normal[normal.iamax()] < 0. {
        normal = -normal
    }
    let dev = v
        .iter()
        .map(|p| normal.dot(&(p - center)))
        .collect::<Vec<_>>();
    let rms = (dev.iter().map(|v| v * v).sum::<f64>() / v.len() as f64).sqrt();
    Ok((
        center,
        normal,
        json!({"center_A":center.as_slice(),"normal":normal.as_slice(),"rms_A":rms,"offset_A":normal.dot(&center),"deviations_A":dev,"max_abs_A":dev.iter().map(|v|v.abs()).fold(0.0,f64::max)}),
    ))
}
pub fn line(points: &[V]) -> Result<(V, V, Value)> {
    ensure!(points.len() >= 2, "a line needs at least two sites");
    let center = centroid(points);
    let scatter = points
        .iter()
        .map(|v| (v - center) * (v - center).transpose())
        .sum::<M>();
    let eig = scatter.symmetric_eigen();
    let mut ids = [0, 1, 2];
    ids.sort_by(|&a, &b| eig.eigenvalues[b].total_cmp(&eig.eigenvalues[a]));
    ensure!(
        eig.eigenvalues[ids[0]] - eig.eigenvalues[ids[1]] > 1e-10,
        "no unique least-squares line"
    );
    let mut n = eig.eigenvectors.column(ids[0]).into_owned();
    if (points[points.len() - 1] - points[0]).dot(&n) < 0. {
        n = -n
    }
    let dev = points
        .iter()
        .map(|v| (v - center).cross(&n).norm())
        .collect::<Vec<_>>();
    let rms = (dev.iter().map(|d| d * d).sum::<f64>() / dev.len() as f64).sqrt();
    Ok((
        center,
        n,
        json!({"center_A":center.as_slice(),"direction":n.as_slice(),"rms_A":rms,"deviations_A":dev}),
    ))
}
pub fn ring_stats(points: &[V]) -> Value {
    let n = points.len();
    let nf = n as f64;
    let center = centroid(points);
    let mut p = V::zeros();
    let mut q = V::zeros();
    for (i, x) in points.iter().enumerate() {
        let phase = 2. * PI * i as f64 / nf;
        p += (x - center) * phase.sin();
        q += (x - center) * phase.cos();
    }
    let Some(normal) = p.cross(&q).try_normalize(1e-10) else {
        return json!({"plane":plane(points).ok().map(|x|x.2),"cremer_pople":null,"reason":"degenerate cyclic order"});
    };
    let z: Vec<_> = points.iter().map(|x| (x - center).dot(&normal)).collect();
    let mut modes = Vec::new();
    for m in 2..=(n - 1) / 2 {
        let (mut a, mut b) = (0., 0.);
        for (i, v) in z.iter().enumerate() {
            let phase = 2. * PI * (m * i) as f64 / nf;
            a += v * phase.cos();
            b -= v * phase.sin()
        }
        modes.push(json!({"m":m,"q_A":(2./nf).sqrt()*a.hypot(b),"phase_deg":(a.hypot(b)>1e-10).then(||b.atan2(a).to_degrees().rem_euclid(360.))}))
    }
    let even = (n % 2 == 0).then(|| {
        z.iter()
            .enumerate()
            .map(|(i, v)| if i % 2 == 0 { *v } else { -v })
            .sum::<f64>()
            / nf.sqrt()
    });
    let qtot = z.iter().map(|v| v * v).sum::<f64>().sqrt();
    let theta = if n == 6 && qtot > 1e-8 {
        Some((even.unwrap() / qtot).clamp(-1., 1.).acos().to_degrees())
    } else {
        None
    };
    json!({"plane":plane(points).ok().map(|x|x.2),"cremer_pople":{"Q_A":qtot,"modes":modes,"q_half_A":even,"theta_deg":theta}})
}
pub(crate) fn point(m: &Model, b: &Block, label: &str, sym: &str) -> Result<Point> {
    let site = m.atom_id(label)?;
    let a = &m.atoms[site];
    if matches!(sym, "" | "." | "?" | "-") {
        return Ok(Point {
            site,
            rotation: IM::identity(),
            frac: a.p,
        });
    }
    let (id, shift) = sym.split_once('_').unwrap_or((sym, "555"));
    ensure!(
        shift.len() == 3 && shift.bytes().all(|x| x.is_ascii_digit()),
        "bad symmetry code {sym}"
    );
    let ids = if b.has("space_group_symop_id") {
        b.col("space_group_symop_id")
    } else {
        b.col("symmetry_equiv_pos_site_id")
    };
    let k = if ids.is_empty() {
        id.parse::<usize>()?.checked_sub(1)
    } else {
        ids.iter().position(|x| x == id)
    }
    .context("unknown operation ID")?;
    // Geometry codes address the operator exactly as listed, including negative translations.
    let raw = if b.has("space_group_symop_operation_xyz") {
        b.row("space_group_symop_operation_xyz", k)
    } else {
        b.row("symmetry_equiv_pos_as_xyz", k)
    };
    let op = if raw.is_empty() {
        *m.ops.get(k).context("operation outside symmetry table")?
    } else {
        Op::raw(raw)?
    };
    Ok(Point {
        site,
        rotation: op.rot,
        frac: op.apply(a.p) + V::from_fn(|i, _| shift.as_bytes()[i] as f64 - 53.),
    })
}
pub fn selected(m: &Model, b: &Block, labels: &[&str]) -> Result<Vec<Point>> {
    let mut p: Vec<Point> = Vec::new();
    for &name in labels {
        let (label, sym) = name.split_once('@').unwrap_or((name, ""));
        let mut v = point(m, b, label, sym)?;
        if sym.is_empty()
            && let Some(prev) = p.last()
        {
            v.frac += vec(m.c.nearest(v.frac - prev.frac).0)
        }
        p.push(v)
    }
    Ok(p)
}
pub fn points(m: &Model, b: &Block, labels: &[&str]) -> Result<Vec<V>> {
    Ok(selected(m, b, labels)?
        .iter()
        .map(|q| m.c.a * q.frac)
        .collect())
}
pub fn measure(p: &[V]) -> f64 {
    match p {
        [a, b] => (a - b).norm(),
        [a, b, c] => angle(a - b, c - b),
        [a, b, c, d] => torsion(*a, *b, *c, *d),
        _ => f64::NAN,
    }
}
pub fn interactive(m: &Model, b: &Block, a: &Args, r: &mut Report) -> Result<()> {
    let labels = a.labels()?;
    let mut selection = selected(m, b, &labels)?;
    let p = selection.iter().map(|x| m.c.a * x.frac).collect::<Vec<_>>();
    let other = a
        .with
        .as_deref()
        .map(|x| x.split(',').map(str::trim).collect::<Vec<_>>());
    let su = Uncertainties::new(m, b);
    r.info(
        "uncertainties",
        if m.covariance.is_some() {
            uncertainty::CORRELATED
        } else {
            uncertainty::METHOD
        },
    );
    r.put(
        "selection",
        json!({"labels":labels,"cartesian_A":p.iter().map(|x|x.as_slice()).collect::<Vec<_>>() }),
    );
    match a.command.as_str() {
        "measure" => {
            ensure!((2..=4).contains(&p.len()), "select 2, 3 or 4 atoms");
            let v = measure(&p);
            ensure!(v.is_finite(), "geometry is undefined for these atoms");
            let field = match p.len() {
                2 => "distance_A",
                3 => "angle_deg",
                _ => "torsion_deg",
            };
            r.metric(field, v);
            if let Some(s) = su.geometry(&selection) {
                r.metric(&format!("{field}_su"), s.total[0]);
                r.put("uncertainty", s.json(&[field]))
            }
        }
        "plane" => {
            let (center, normal, stats) = plane(&p)?;
            r.put("plane", &stats);
            r.metric("plane_rms_A", stats["rms_A"].as_f64().unwrap());
            let mut other_normal = None;
            if let Some(l) = other {
                let right = selected(m, b, &l)?;
                let q = right.iter().map(|x| m.c.a * x.frac).collect::<Vec<_>>();
                r.put(
                    "plane_distances_A",
                    q.iter()
                        .map(|x| (x - center).dot(&normal))
                        .collect::<Vec<_>>(),
                );
                if q.len() >= 3 {
                    let (_, v, other) = plane(&q)?;
                    r.put("second_plane", other);
                    other_normal = Some(v);
                    r.metric(
                        "interplanar_angle_deg",
                        normal.dot(&v).abs().clamp(0., 1.).acos().to_degrees(),
                    )
                }
                selection.extend(right)
            }
            if selection.len() <= 512
                && let Some(est) = su.propagate(
                    &selection,
                    |all| {
                        let (u, v) = all.split_at(p.len());
                        let (c, mut n, s) = plane(u).ok()?;
                        if n.dot(&normal) < 0. {
                            n = -n
                        }
                        let mut row = vec![s["rms_A"].as_f64()?, n.x, n.y, n.z, n.dot(&c)];
                        row.extend(all.iter().map(|x| (x - c).dot(&n)));
                        if let Some(w) = other_normal {
                            let (_, mut normal2, _) = plane(v).ok()?;
                            if normal2.dot(&w) < 0. {
                                normal2 = -normal2
                            }
                            row.push(n.dot(&normal2).clamp(-1., 1.).acos().to_degrees())
                        }
                        Some(row)
                    },
                    &[],
                )
            {
                r.put("plane_su",json!({"rms_A":est.total[0],"normal":&est.total[1..4],"offset_A":est.total[4],
                "deviations_A":&est.total[5..5+p.len()],"plane_distances_A":&est.total[5+p.len()..5+selection.len()]}));
                if other_normal.is_some() {
                    r.metric("interplanar_angle_deg_su", *est.total.last().unwrap())
                }
            }
        }
        "line" => {
            let (c, n, s) = line(&p)?;
            r.put("line", s);
            if let Some(l) = other {
                let q = points(m, b, &l)?;
                r.put(
                    "line_distances_A",
                    q.iter()
                        .map(|v| (v - c).cross(&n).norm())
                        .collect::<Vec<_>>(),
                );
                if q.len() >= 2 {
                    let (d, t, second) = line(&q)?;
                    r.put("second_line", second);
                    let normal = n.cross(&t);
                    let gap = if normal.norm() < 1e-10 {
                        (d - c).cross(&n).norm()
                    } else {
                        (d - c).dot(&normal.normalize()).abs()
                    };
                    r.metric("line_separation_A", gap);
                    r.metric(
                        "line_angle_deg",
                        n.dot(&t).abs().clamp(0., 1.).acos().to_degrees(),
                    )
                }
            }
        }
        "centroid" | "ring" => {
            let c = centroid(&p);
            let mut mass = 0.;
            let mut cog = V::zeros();
            for (&v, x) in p.iter().zip(&selection) {
                let a = &m.atoms[x.site];
                let w = a.occ * a.e().mass;
                mass += w;
                cog += w * v
            }
            r.put(
                "centroid",
                json!({"cartesian_A":c.as_slice(),"fractional":(m.c.inv*c).as_slice(),
                "mass_Da":mass,"center_of_mass_A":if mass>0.{Some(cog/mass)}else{None}}),
            );
            if a.command == "ring" {
                ensure!(
                    p.len() >= 3,
                    "ring analysis requires three or more atoms in cyclic order"
                );
                let edges = (0..p.len())
                    .map(|i| (p[i] - p[(i + 1) % p.len()]).norm())
                    .collect::<Vec<_>>();
                r.put("ring", ring_stats(&p));
                r.put("ring_distances_A", &edges);
                if edges.iter().any(|d| *d > 2.5) {
                    r.note("Ring has a separation above 2.5 Å. Check the cyclic order and the selected images.")
                }
            }
            if let Some(l) = other {
                let q = selected(m, b, &l)?;
                let v = q.iter().map(|x| m.c.a * x.frac).collect::<Vec<_>>();
                r.metric("centroid_distance_A", (c - centroid(&v)).norm());
                selection.extend(q);
                if let Some(est) = su.propagate(
                    &selection,
                    |pts| {
                        Some(vec![
                            (centroid(&pts[..p.len()]) - centroid(&pts[p.len()..])).norm(),
                        ])
                    },
                    &[],
                ) {
                    r.metric("centroid_distance_A_su", est.total[0])
                }
                if p.len() >= 3 && v.len() >= 3 {
                    let (_, n, _) = plane(&p)?;
                    let (z, t, _) = plane(&v)?;
                    let delta = z - c;
                    let height = n.dot(&delta).abs();
                    r.metric("perpendicular_distance_A", height);
                    r.metric("slippage_A", n.cross(&delta).norm());
                    r.metric(
                        "interplanar_angle_deg",
                        n.dot(&t).abs().clamp(0., 1.).acos().to_degrees(),
                    )
                }
            }
        }
        "fit" => {
            let right = selected(m, b, &other.context("--with is required")?)?;
            let q = right.iter().map(|x| m.c.a * x.frac).collect::<Vec<_>>();
            ensure!(
                p.len() == q.len() && p.len() >= 3,
                "fit needs at least three pairs"
            );
            let pairs = (0..p.len()).collect::<Vec<_>>();
            let fit = crate::fragments::align(&p, &q, &pairs, true).context("collinear fit")?;
            r.metric("fit_rmsd_A", fit.rms);
            r.put("fit",json!({"rotation":rows(fit.rotation),"translation_A":fit.shift.as_slice(),"deviation_A":fit.differences}));
            selection.extend(right);
            if selection.len() <= 512
                && fit.rms > 1e-10
                && let Some(est) = su.propagate(
                    &selection,
                    |pts| {
                        let v = crate::fragments::align(
                            &pts[..p.len()],
                            &pts[p.len()..],
                            &pairs,
                            true,
                        )?;
                        Some(vec![v.rms, v.shift.x, v.shift.y, v.shift.z])
                    },
                    &[],
                )
            {
                r.metric("fit_rmsd_A_su", est.total[0]);
                r.put(
                    "uncertainty",
                    est.json(&["fit_rmsd_A", "tx_A", "ty_A", "tz_A"]),
                )
            }
        }
        _ => bail!("unknown geometry query"),
    }
    Ok(())
}
pub fn tables(m: &Model, b: &Block, g: &Graph, r: &mut Report, exp: bool) {
    // Keep both the rounded geometry-table uncertainties and estimates
    // propagated from coordinates, cell and any supplied covariance.
    let mut precision = precision::Reported::new();
    let sigma = Uncertainties::new(m, b);
    let mut review = std::collections::BTreeMap::<usize, Option<Value>>::new();
    // A near-centred proton is not represented by two ordinary covalent
    // bonds. Reuse the independent, unwrapped three-centre contact analysis.
    let shared_protons = r
        .data
        .get("shared_protons")
        .and_then(Value::as_array)
        .into_iter()
        .flatten()
        .filter_map(|v| v["h"]["atom"].as_str().map(str::to_ascii_uppercase))
        .collect::<BTreeSet<_>>();
    let mut bad_hbond = BTreeSet::new();
    let mut centroids = BTreeSet::new();
    let powder = b.columns.keys().any(|k| k.starts_with("pd_"));
    for (index, (table, suffix, labels)) in [
        ("bond", "_distance", "12"),
        ("angle", "", "123"),
        ("torsion", "", "1234"),
        ("contact", "_distance", "12"),
        ("hbond", "_distance_dh", "dh"),
        ("hbond", "_distance_ha", "ha"),
        ("hbond", "_distance_da", "da"),
        ("hbond", "_angle_dha", "dha"),
    ]
    .iter()
    .enumerate()
    {
        let t = format!("geom_{table}");
        let val = format!("{t}{suffix}");
        for (i, x) in b.col(&val).iter().enumerate() {
            if matches!(x.as_str(), "." | "?") {
                continue;
            }
            if index >= 4 {
                if bad_hbond.contains(&i) {
                    continue;
                }
                if let Some((j, label)) = ["d", "h", "a"]
                    .iter()
                    .enumerate()
                    .map(|(j, x)| (j, b.row(&format!("geom_hbond_atom_site_label_{x}"), i)))
                    .find(|(_, label)| !label.is_empty() && m.atom_id(label).is_err())
                {
                    bad_hbond.insert(i);
                    let centroid = j == 2 && label.to_ascii_uppercase().contains("CG");
                    if centroid
                        && label
                            .to_ascii_uppercase()
                            .strip_prefix("CG")
                            .is_some_and(|n| !n.is_empty() && n.bytes().all(|v| v.is_ascii_digit()))
                    {
                        r.note(format!("H-bond #{} refers to centroid {label}", i + 1));
                        continue;
                    }
                    if centroid && !centroids.insert(label.to_ascii_uppercase()) {
                        continue;
                    }
                    r.plat(
                        715 + j,
                        if centroid && r.era() >= 201801 {
                            'G'
                        } else {
                            'C'
                        },
                        format!(
                            "H-bond #{} unknown {} label {label}",
                            i + 1,
                            ["donor", "hydrogen", "acceptor"][j]
                        ),
                    );
                    r.evidence(json!({"row":i+1,"site":label,"centroid":centroid}));
                    continue;
                }
                if b.row("geom_hbond_atom_site_label_h", i).is_empty() {
                    if exp
                        && b.has("geom_hbond_atom_site_label_h")
                        && r.era() >= 202501
                        && bad_hbond.insert(i)
                    {
                        r.plat(
                            716,
                            'C',
                            format!("H-bond #{} missing hydrogen label", i + 1),
                        );
                        r.evidence(json!({"row":i+1,"donor":b.row("geom_hbond_atom_site_label_d",i),"acceptor":b.row("geom_hbond_atom_site_label_a",i),
                            "site":b.col("geom_hbond_atom_site_label_h").get(i)}))
                    }
                    continue;
                }
            }
            let mut p = Vec::new();
            let mut names = Vec::new();
            let mut selected = Vec::new();
            let mut invalid = false;
            for ch in labels.chars() {
                let name = b.row(&format!("{t}_atom_site_label_{ch}"), i);
                let sym = b.row(&format!("{t}_site_symmetry_{ch}"), i);
                names.push(name);
                match point(m, b, name, sym) {
                    Ok(pos) => {
                        selected.push(pos);
                        p.push(m.c.a * pos.frac)
                    }
                    Err(e) => {
                        r.plat(711 + index, 'C', format!("{table} #{} {name}: {e}", i + 1));
                        let tag = format!("{t}_site_symmetry_{ch}");
                        let mut ev = json!({"field":format!("_{tag}"),"cif_line":b.source_line(&tag,i),"row":i+1,"symmetry_code":sym,"atom":name});
                        if index >= 5
                            && ch == 'a'
                            && (review.len() < 128 || review.contains_key(&i))
                            && let Some(v) = review
                                .entry(i)
                                .or_insert_with(|| assignment::analyze(m, b, i, &sigma))
                        {
                            ev["assignment_row"] = v["row"].clone()
                        }
                        r.evidence(ev);
                        invalid = true;
                        break;
                    }
                }
            }
            if invalid {
                continue;
            }
            let obs = crate::cif::number(x);
            let actual = measure(&p);
            let sd = su(x);
            if exp && matches!(index, 0 | 3) && obs.is_finite() {
                let (mut first, mut second) =
                    (&m.atoms[selected[0].site], &m.atoms[selected[1].site]);
                if first.h() {
                    std::mem::swap(&mut first, &mut second)
                }
                let shared = r.era() >= 202001
                    && second.h()
                    && shared_protons.contains(&second.label.to_ascii_uppercase());
                // Legacy generic bond limits are inappropriate for long
                // coordination links between unlike metals.
                let historic = r.era() < 201301 && first.el == second.el;
                let test = if index == 3 {
                    Some((775, [4., 6., 99.]))
                } else if second.h() && (!shared || r.scientific()) {
                    match first.el.as_str() {
                        "C" => Some((770, [1.30, 1.5, 2.])),
                        "N" => Some((771, [1.30, 1.4, 1.5])),
                        "O" => Some((772, [1.30, 1.4, 1.5])),
                        _ => None,
                    }
                } else if first.el == "C" && second.el == "C" {
                    Some((773, [2., 2.5, 3.]))
                } else if historic || !first.e().metal && !second.e().metal {
                    Some((774, [3.5, 4., 99.]))
                } else if r.scientific() {
                    let threshold = 3.5f64.max(first.e().cov + second.e().cov + 0.6);
                    Some((774, [threshold, threshold + 0.5, 99.]))
                } else {
                    None
                };
                if let Some((code, limits)) = test
                    && obs > limits[0]
                {
                    r.plat(
                        code,
                        crate::validation::grade(obs, limits),
                        format!(
                            "Long reported {table} {} -- {} {obs:.4} A",
                            first.label, second.label
                        ),
                    );
                    r.evidence(json!({"labels":[first.label,second.label],"row":i+1,"field":format!("_{val}"),
                        "reported":obs,"computed":actual,"length_unit":"angstrom","thresholds":limits}))
                }
            }
            if exp && index == 4 && obs > 1.30 && obs.is_finite() {
                r.plat(
                    776,
                    crate::validation::grade(obs, [1.30, 1.50, 2.00]),
                    format!(
                        "Long reported D-H distance {} -- {} {obs:.4} A",
                        names[0], names[1]
                    ),
                );
                r.evidence(json!({"donor":names[0],"hydrogen":names[1],"row":i+1,
                    "reported":obs,"computed":actual,"field":"_geom_hbond_distance_DH"}))
            }
            let d = if p.len() == 2 {
                (obs - actual).abs()
            } else {
                ((obs - actual + 180.).rem_euclid(360.) - 180.).abs()
            };
            if p.len() == 4
                && (angle(p[0] - p[1], p[2] - p[1]) >= 170.
                    || angle(p[1] - p[2], p[3] - p[2]) >= 170.)
            {
                r.plat(
                    710,
                    'G',
                    format!("Near-linear torsion #{} {}", i + 1, names.join(" ")),
                );
                r.evidence(json!({"labels":names,"row":i+1}));
                continue;
            }
            if *table == "angle"
                && obs < 45.
                && m.atom_id(names[1]).is_ok_and(|k| !m.atoms[k].e().metal)
            {
                r.plat(
                    779,
                    'G',
                    format!(
                        "Small reported angle #{} {} {obs:.2} deg",
                        i + 1,
                        names.join(" ")
                    ),
                );
                r.evidence(json!({"labels":names,"computed":actual,"reported":obs,"row":i+1}));
                continue;
            }
            if p.len() >= 3
                && (!actual.is_finite() || p.windows(2).any(|z| (z[0] - z[1]).norm() < 1e-8))
            {
                r.add(
                    'C',
                    "GEO.DEGENERATE",
                    format!(
                        "{table} #{} {} has coincident sites or an undefined plane",
                        i + 1,
                        names.join(" ")
                    ),
                );
                r.evidence(json!({"table":table,"row":i+1,"labels":names,"reported":obs,"cartesian_A":p.iter().map(|v|v.as_slice()).collect::<Vec<_>>()}));
                continue;
            }
            // A constrained distance can be exact by construction. Inspect
            // positional flags before propagating the full covariance.
            if exp
                && r.era() >= 202501
                && !powder
                && obs.is_finite()
                && !sd.is_finite()
                && selected.iter().all(|p| {
                    let a = &m.atoms[p.site];
                    let flags = [
                        "atom_site_refinement_flags_posn",
                        "atom_site_refinement_flags",
                    ]
                    .map(|tag| b.row(tag, a.row));
                    (a.occ - 1.).abs() < 1e-6
                        && a.sigma.max() > 0.
                        && (!a.h()
                            || index >= 4
                                && !b
                                    .row("atom_site_calc_flag", a.row)
                                    .eq_ignore_ascii_case("calc"))
                        && !flags
                            .iter()
                            .any(|f| f.to_ascii_uppercase().contains(['G', 'R']))
                })
                && let Some(estimated) = sigma.geometry(&selected)
            {
                let u = estimated.total[0];
                // Suppress numerically planar torsions in the compatibility
                // table (shown to one decimal place). Scientific mode uses
                // the propagated uncertainty, including site correlations.
                let planar = actual.abs().min((180. - actual.abs()).abs());
                if u > 1e-7 && u.is_finite() && (index != 2 || r.scientific() || planar >= 0.04) {
                    r.plat(741+index,'C',format!("{table} #{} {} missing s.u. for {x}, calculated {actual:.5} with s.u. {u:.5}",i+1,names.join(" ")));
                    r.evidence(json!({"field":format!("_{val}"),"labels":names,"row":i+1,"computed":actual,"reported":obs,
                        "su_calculated":u,"units":if p.len()==2{"angstrom"}else{"degree"},"covariance":m.covariance.is_some()}));
                }
            }
            let unrefined_table = !r.scientific() && index >= 4 && !sd.is_finite();
            let factor = if p.len() == 2 { 100. } else { 1. };
            let rounded_delta = ((actual * factor).round() - obs * factor).abs();
            if !d.is_finite()
                || if unrefined_table {
                    rounded_delta >= 2. - 1e-7
                } else {
                    d > (if p.len() == 2 { 0.012_f64 } else { 1.2_f64 }).max(4. * sd)
                }
            {
                let estimated = sigma.geometry(&selected);
                let calculated = estimated.as_ref().map(|s| s.total[0]);
                let riding = selected
                    .iter()
                    .any(|s| m.atoms[s.site].h() && m.atoms[s.site].sigma.max() == 0.);
                let with_su = sd > 0. && !riding;
                let deviation = if with_su {
                    d / calculated.filter(|s| *s > 1e-10).unwrap_or(sd)
                } else if p.len() == 2 {
                    d * 100.
                } else {
                    d
                };
                let mut evidence = json!({"field":format!("_{val}"),"cif_line":b.source_line(&val,i),
                    "symmetry_codes":labels.chars().map(|ch|b.row(&format!("{t}_site_symmetry_{ch}"),i)).collect::<Vec<_>>(),
                    "fractional":selected.iter().map(|pt|pt.frac.as_slice()).collect::<Vec<_>>(),
                    "labels":names,"computed":actual,"reported":obs,"su":sd,"su_calculated":calculated,"row":i+1,"deviation":d,"riding_H":riding,"sigma_units":if with_su{Some(deviation)}else{None}});
                if index >= 5
                    && (review.len() < 128 || review.contains_key(&i))
                    && let Some(v) = review
                        .entry(i)
                        .or_insert_with(|| assignment::analyze(m, b, i, &sigma))
                {
                    evidence["assignment_row"] = v["row"].clone();
                    evidence["matching_images"] = v["matching_images"].clone();
                    evidence["symmetry_review"] = v["status"].clone()
                }
                r.plat(
                    if with_su { 701 + index } else { 721 + index },
                    if !d.is_finite() {
                        'A'
                    } else if unrefined_table {
                        'G'
                    } else {
                        crate::validation::grade(deviation, [1., 2., 3.])
                    },
                    format!(
                        "{table} #{} {} calculated {actual:.4} reported {x}",
                        i + 1,
                        names.join(" ")
                    ),
                );
                r.evidence(evidence.clone());
                if riding && sd > 0. && p.len() == 2 {
                    r.plat(
                        751 + index,
                        'C',
                        format!(
                            "Reported s.u. for distance to unrefined H in {table} #{}",
                            i + 1
                        ),
                    );
                    r.evidence(evidence)
                }
            }
            if index == 0 && sd > 0. && selected.iter().all(|pt| !m.atoms[pt.site].h()) {
                let x = m.atoms[selected[0].site].e().z;
                let y = m.atoms[selected[1].site].e().z;
                let propagated = sigma
                    .geometry(&selected)
                    .map(|s| s.total[0])
                    .filter(|&v| v > 0. && v.is_finite());
                precision
                    .entry((x.min(y), x.max(y)))
                    .or_default()
                    .push((sd, propagated));
            }
            if index >= 5 && obs > 0. {
                let accept = names.last().unwrap();
                let Ok(j) = m.atom_id(accept) else { continue };
                let Ok(k) = m.atom_id(names[0]) else { continue };
                let mut issue = None;
                if index == 5 {
                    let x = obs - m.atoms[k].e().vdw - m.atoms[j].e().vdw;
                    if x > -0.12 + 1e-6 {
                        issue = Some((
                            480,
                            if r.current() {
                                'G'
                            } else if x > 0.50 {
                                'A'
                            } else if x > 0.25 {
                                'B'
                            } else {
                                'C'
                            },
                            format!("Long H...A distance {} ... {} {obs:.2} A", names[0], accept),
                        ));
                    }
                }
                if index == 6 {
                    let delta = obs - m.atoms[k].e().vdw - m.atoms[j].e().vdw;
                    if delta > 0.5 {
                        issue = Some((
                            481,
                            if delta > 2. {
                                'A'
                            } else if delta > 1. {
                                'B'
                            } else {
                                'C'
                            },
                            format!("Long D...A distance {} ... {} {obs:.2} A", names[0], accept),
                        ));
                    }
                }
                if index == 7 {
                    if r.era() >= 202401
                        && !powder
                        && (obs - obs.round()).abs() > 0.001
                        && (!sd.is_finite() || sd == 0.)
                    {
                        r.plat(
                            484,
                            'G',
                            format!(
                                "Round D-H...A angle {} ... {} to {} degrees",
                                names[0],
                                accept,
                                obs.round()
                            ),
                        );
                        r.evidence(json!({"labels":names,"row":i+1,"reported_angle_deg":obs,"rounded_deg":obs.round()}))
                    }
                    if obs < 100. {
                        issue = Some((
                            482,
                            if obs < 80. {
                                'A'
                            } else if obs < 90. {
                                'B'
                            } else {
                                'C'
                            },
                            format!(
                                "Small D-H...A angle {} ... {} {obs:.2} deg",
                                names[0], accept
                            ),
                        ));
                    }
                }
                if let Some((code, level, message)) = issue {
                    r.plat(code, level, message);
                    r.evidence(json!({"labels":names,"row":i+1,"reported":obs,"computed":actual}))
                }
            }
        }
    }
    let candidates = review.into_values().flatten().collect::<Vec<_>>();
    if !candidates.is_empty() {
        r.put("symmetry_code_review", candidates)
    }
    precision::summarize(m, g, &sigma, &precision, exp, r);
}
pub fn list(m: &Model, b: &Block, g: &Graph, a: &Args, r: &mut Report) -> Result<()> {
    geometry_tables(m, b, g, a, r, false)
}
pub(crate) fn geometry_tables(
    m: &Model,
    b: &Block,
    g: &Graph,
    a: &Args,
    r: &mut Report,
    publication: bool,
) -> Result<()> {
    let sigma = Uncertainties::new(m, b);
    r.info(
        "uncertainties",
        if m.covariance.is_some() {
            uncertainty::CORRELATED
        } else {
            uncertainty::METHOD
        },
    );
    let mut bonds = vec![];
    let mut angles = vec![];
    let mut torsions = vec![];
    let mut contacts = vec![];
    let mut metal = vec![];
    let mut rdf = vec![0usize; (a.radius / 0.1).ceil() as usize + 1];
    let selected = if a.atoms.is_some() {
        Some(
            a.labels()?
                .iter()
                .map(|x| m.atom_id(x))
                .collect::<Result<BTreeSet<_>>>()?,
        )
    } else {
        None
    };
    let bins = (!publication).then(|| Bins::new(m, a.radius.max(5.)));
    let mut seen = HashSet::new();
    for (idx, &i) in m.origin.iter().enumerate() {
        if selected.as_ref().is_some_and(|ids| !ids.contains(&idx)) {
            continue;
        }
        let atom = m.atom(i);
        let p = m.images[i].p;
        let nb = &g.adj[i];
        for (k, e) in nb.iter().enumerate() {
            let n = m.atom(e.to);
            let paired = bond_orbit(m, i, e);
            if seen.insert(paired) {
                let ij = [Point::image(m, i, [0; 3]), Point::image(m, e.to, e.s)];
                bonds.push(json!({"a":atom.label,"a_site":m.trace(i,[0;3]),"b":m.trace(e.to,e.s),"distance_A":e.d,"su_A":sigma.geometry(&ij).map(|s|s.total[0])}));
                if !atom.h() && !n.h() {
                    for left in nb.iter().filter(|t| !(t.to == e.to && t.s == e.s)) {
                        for right in &g.adj[e.to] {
                            if right.to == i && add(e.s, right.s) == [0; 3] {
                                continue;
                            }
                            if left.to == right.to && left.s == add(e.s, right.s) {
                                continue;
                            }
                            if m.atom(left.to).exclusive(m.atom(right.to)) {
                                continue;
                            }
                            let t = torsion(left.delta, V::zeros(), e.delta, e.delta + right.delta);
                            if t.is_finite() && torsions.len() < 100000 {
                                let query = [
                                    Point::image(m, left.to, left.s),
                                    ij[0],
                                    ij[1],
                                    Point::neighbour(m, e.s, right),
                                ];
                                torsions.push(json!({"su_deg":sigma.geometry(&query).map(|s|s.total[0]),"labels":[m.label(left.to),atom.label,n.label,m.label(right.to)],"torsion_deg":t,
                                  "sites":[m.trace(left.to,left.s),m.trace(i,[0;3]),m.trace(e.to,e.s),m.trace(right.to,add(e.s,right.s))]}));
                            }
                        }
                    }
                }
            }
            for f in nb.iter().skip(k + 1) {
                if !n.exclusive(m.atom(f.to)) && angles.len() < 100000 {
                    let query = [
                        Point::image(m, e.to, e.s),
                        Point::image(m, i, [0; 3]),
                        Point::image(m, f.to, f.s),
                    ];
                    angles.push(json!({"su_deg":sigma.geometry(&query).map(|s|s.total[0]),"a":m.trace(e.to,e.s),"center":atom.label,"center_site":m.trace(i,[0;3]),"b":m.trace(f.to,f.s),"angle_deg":angle(e.delta,f.delta)}));
                }
            }
        }
        if publication {
            continue;
        }
        bins.as_ref().unwrap().neighbors(p,|j|{
            let y=m.atom(j);
            if atom.exclusive(y)||atom.occ<=0.||y.occ<=0.{return}
            m.c.shifts(m.images[j].p-p,a.radius.max(5.),|s,_,d|{
                if d<0.01{return}
                if d<=a.radius{rdf[(d/0.1).floor()as usize]+=1;}
                if atom.e().metal&&y.e().metal&&d<5.&&metal.len()<10000{metal.push(json!({"from":atom.label,"to":m.trace(j,s),"distance_A":d}))}
                if g.connected(i,j,s){return}
                let intra=g.intra(i,j,s);
                if d<=a.radius&&d<atom.e().vdw+y.e().vdw+0.2&&contacts.len()<50000{
                    contacts.push(json!({"from":atom.label,"to":m.trace(j,s),"distance_A":d,"vdw_gap_A":d-atom.e().vdw-y.e().vdw,"same_fragment_image":intra}))
                }
            })
        })
    }
    if publication {
        r.data.insert("bonds".into(), Value::Array(bonds));
        r.data.insert("angles".into(), Value::Array(angles));
        r.data.insert("torsions".into(), Value::Array(torsions));
        crate::interactions::list(m, g, &sigma, None, a, r)?;
        return Ok(());
    }
    let rings = g.rings(m, a.max_ring as usize);
    r.count("rings", rings.len());
    r.count("distinct_bonds", bonds.len());
    r.put("bonds", bonds);
    r.put("angles", angles);
    r.put("torsions", torsions);
    r.put("contacts", contacts);
    r.put("metal_contacts", metal);
    crate::interactions::list(m, g, &sigma, selected.as_ref(), a, r)?;
    r.put("rings", rings);
    r.put(
        "radial_counts",
        json!({"bin_width_A":0.1,"radius_A":a.radius,"centers":"selected ASU sites","counts":rdf}),
    );
    Ok(())
}
