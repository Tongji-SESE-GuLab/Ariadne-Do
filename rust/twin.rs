//! Twin orientation in reciprocal space. For B = A^-T a Cartesian
//! rotation R sends Miller columns to B^-1 R B h. Signed overlap groups
//! directly constrain this relation without using intensities or coordinates.
use crate::{
    cif::Block, diffraction::Calc, lattice::*, model::Model, reflection::Obs, report::Report,
};
use serde_json::{Value, json};
use std::collections::{BTreeMap, HashMap, HashSet};

fn axes(n: i32) -> impl Iterator<Item = H> {
    fn gcd(x: i32, y: i32) -> i32 {
        if y == 0 { x.abs() } else { gcd(y, x % y) }
    }
    (0..=n).flat_map(move |h| {
        (-n..=n).flat_map(move |k| {
            (-n..=n).filter_map(move |l| {
                let v = [h, k, l];
                (v > [0; 3] && gcd(gcd(h, k), l) == 1).then_some(v)
            })
        })
    })
}
fn approximate(u: V, basis: M) -> (H, f64) {
    axes(5)
        .map(|h| {
            let w = basis * vec(h);
            let a = u.dot(&w) / (u.norm() * w.norm());
            let angle = a.abs().min(1.).acos().to_degrees();
            (if a < 0. { h.map(|v| -v) } else { h }, angle)
        })
        .min_by(|x, y| x.1.total_cmp(&y.1))
        .unwrap()
}
fn axis_note(u: V, c: &Cell) -> Value {
    let (mut a, ea) = approximate(u, c.inv.transpose());
    let (mut b, eb) = approximate(u, c.a);
    if (if ea <= eb { a } else { b }) < [0; 3] {
        a = a.map(|i| -i);
        b = b.map(|i| -i)
    }
    json!({"reciprocal_hkl":a,"direct_uvw":b,"reciprocal_error_deg":ea,"direct_error_deg":eb,
        "obliquity_deg":angle(c.q(a),c.a*vec(b))})
}
fn matrix(b: &Block, id: u32) -> Option<M> {
    let i = b
        .col("twin_individual_id")
        .iter()
        .position(|v| v.parse::<u32>().ok() == Some(id))?;
    let a = M::from_fn(|j, k| {
        b.n(
            &format!("twin_individual_twin_matrix_{}{}", j + 1, k + 1),
            i,
        )
    });
    (a.iter().all(|v| v.is_finite()) && a.determinant().abs() > 1e-8).then_some(a)
}
struct Match {
    a: H,
    b: H,
    group: usize,
    rows: [usize; 2],
}
fn orientation(c: &Cell, from: u32, to: u32, pairs: &[Match], block: Option<&Block>) -> Value {
    let mut v = json!({"from_domain":from,"to_domain":to,"groups":pairs.len(),
        "convention":"h_to = M * h_from, column vectors","source":"HKLF5 overlap indices"});
    if pairs.len() < 3 {
        v["status"] = json!("too_few_pairs");
        return v;
    }
    let b = c.inv.transpose();
    let mut cross = M::zeros();
    let mut gram = M::zeros();
    for p in pairs {
        let x = b * vec(p.a);
        let y = b * vec(p.b);
        cross += y * x.transpose();
        gram += x * x.transpose();
    }
    let svd = cross.svd(true, true);
    let s = svd.singular_values;
    if s.min() < s.max() * 1e-8 || s.min() <= 0. {
        v["status"] = json!("insufficient_independent_directions");
        return v;
    }
    let unconstrained = cross * gram.try_inverse().unwrap_or_default();
    let orth = svd.u.unwrap() * svd.v_t.unwrap();
    let law = c.a.transpose() * orth * b;
    let raw = c.a.transpose() * unconstrained * b;
    let mut errors = Vec::with_capacity(pairs.len());
    let mut supported = 0;
    let mut rms = 0.;
    for p in pairs {
        let d = law * vec(p.a) - vec(p.b);
        let e = (b * d).norm();
        supported += usize::from(d.abs().max() <= 0.5 + 1e-10);
        errors.push((e, p));
        rms += e * e;
    }
    errors.sort_by(|a, b| a.0.total_cmp(&b.0));
    let support = supported as f64 / pairs.len() as f64;
    let proper = if orth.determinant() > 0. { orth } else { -orth };
    let a = ((proper.trace() - 1.) / 2.)
        .clamp(-1., 1.)
        .acos()
        .to_degrees();
    v["status"] = json!(if support >= 0.8 {
        "supported"
    } else {
        "inconsistent_indices"
    });
    v["orientation"] = json!(if orth.determinant() > 0. {
        "proper"
    } else {
        "inversion_times_rotation"
    });
    v["rotation_deg"] = json!(a);
    if a > 1e-6 {
        let eigen = (proper + proper.transpose()).symmetric_eigen();
        v["axis"] = axis_note(
            eigen
                .eigenvectors
                .column(eigen.eigenvalues.imax())
                .into_owned(),
            c,
        )
    }
    v["hkl_matrix"] = json!(rows(law));
    v["least_squares_hkl_matrix"] = json!(rows(raw));
    v["cartesian_matrix"] = json!(rows(orth));
    v["rounding_support"] = json!(support);
    v["within_half_index"] = json!(supported);
    v["rms_A_inverse"] = json!((rms / pairs.len() as f64).sqrt());
    v["p95_A_inverse"] = json!(errors[(errors.len() - 1) * 95 / 100].0);
    v["worst_matches"] = json!(
        errors
            .iter()
            .rev()
            .take(5)
            .map(|(e, p)| json!({
                "group":p.group,"rows":p.rows,"from":p.a,"to":p.b,"distance_A_inverse":e
            }))
            .collect::<Vec<_>>()
    );
    if let Some(block) = block
        && let Some(a) = matrix(block, from).and_then(|m| m.try_inverse())
        && let Some(d) = matrix(block, to)
    {
        v["reported_hkl_matrix"] = json!(rows(d * a));
        v["max_difference_reported"] = json!((d * a - law).abs().max());
    }
    v
}
pub fn overlaps(c: &Cell, obs: &[Obs], b: Option<&Block>, r: &mut Report) {
    let mut groups = BTreeMap::<(u32, u32), Vec<Match>>::new();
    let mut part = Vec::new();
    let mut skipped = 0;
    let mut count = 0usize;
    for x in obs {
        part.push(x);
        if x.batch < 0 {
            continue;
        }
        if part.len() > 1 && x.work() {
            part.sort_by_key(|x| x.batch.unsigned_abs());
            if part.len() > 32
                || part
                    .windows(2)
                    .any(|w| w[0].batch.unsigned_abs() == w[1].batch.unsigned_abs())
                || count.saturating_add(part.len() * (part.len() - 1) / 2) > 2_000_000
            {
                skipped += 1;
            } else {
                for (i, u) in part.iter().enumerate() {
                    for v in &part[i + 1..] {
                        groups
                            .entry((u.batch.unsigned_abs(), v.batch.unsigned_abs()))
                            .or_default()
                            .push(Match {
                                a: u.h,
                                b: v.h,
                                group: x.group,
                                rows: [u.row, v.row],
                            });
                        count += 1
                    }
                }
            }
        }
        part.clear();
    }
    if skipped > 0 {
        r.count("ambiguous_or_oversized_orientation_groups", skipped)
    }
    let fits = groups
        .iter()
        .map(|(&(from, to), pairs)| orientation(c, from, to, pairs, b))
        .collect::<Vec<_>>();
    r.count("orientation_pairs", fits.len());
    if !fits.is_empty() {
        r.put("observed_twin_laws", fits)
    }
}

// For a proposed twofold rotation, classify overlaps in fractional
// Miller space and fit nonnegative coefficients to the matched reflections.
// A screening fit is evaluated on the opposite half of the index families.
// Domain refinement subsequently uses the actual signed measurement groups.
#[derive(Clone, Copy)]
struct Power {
    iam: f64,
    file: Option<f64>,
}
impl Power {
    fn value(&self, file: bool) -> Option<f64> {
        if file { self.file } else { Some(self.iam) }
    }
}
struct Entry {
    h: H,
    family: H,
    y: f64,
    inv: f64,
    power: Power,
}
#[derive(Clone, Copy, Default)]
struct Equation {
    xx: f64,
    xz: f64,
    zz: f64,
    xy: f64,
    zy: f64,
    yy: f64,
    n: usize,
}
impl Equation {
    fn add(&mut self, x: f64, z: f64, y: f64, w: f64) {
        let (a, b, d) = (x * w, z * w, y * w);
        self.xx += a * a;
        self.xz += a * b;
        self.zz += b * b;
        self.xy += a * d;
        self.zy += b * d;
        self.yy += d * d;
        self.n += 1
    }
    fn fit(&self) -> Option<(f64, f64)> {
        let det = self.xx * self.zz - self.xz * self.xz;
        if self.n < 8 || det <= self.xx * self.zz * 1e-8 {
            return None;
        }
        let a = (self.xy * self.zz - self.zy * self.xz) / det;
        let b = (self.zy * self.xx - self.xy * self.xz) / det;
        (a > 0. && b > 0.).then_some((a, b))
    }
    fn sse(&self, a: f64, b: f64) -> f64 {
        (self.yy + a * a * self.xx + b * b * self.zz + 2. * a * b * self.xz
            - 2. * (a * self.xy + b * self.zy))
            .max(0.)
    }
    fn gain(&self, train: &Equation) -> Option<f64> {
        let (a, b) = train.fit()?;
        let base = self.sse(train.xy / train.xx, 0.);
        (base > 1e-10 * self.yy).then(|| 1. - self.sse(a, b) / base)
    }
}
fn half(h: H) -> usize {
    let mut x = 314159u64;
    for i in h {
        x = (x ^ (i as u32 as u64))
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1)
    }
    ((x ^ (x >> 23)) & 1) as usize
}
// Split whole connected components, including paths through a common
// partner. This keeps Friedel mates, repeats and reverse matches together.
fn folds(edges: &[(H, H)]) -> (Vec<usize>, [usize; 2]) {
    fn find(p: &mut HashMap<H, H>, h: H) -> H {
        let mut k = h;
        loop {
            let &mut next = p.entry(k).or_insert(k);
            if k == next {
                break;
            }
            let grand = p[&next];
            p.insert(k, grand);
            k = grand;
        }
        p.insert(h, k);
        k
    }
    let mut p = HashMap::new();
    for &(a, b) in edges {
        let i = find(&mut p, a);
        let j = find(&mut p, b);
        if i != j {
            p.insert(i.max(j), i.min(j));
        }
    }
    let ids = edges.iter().map(|&(a, _)| half(find(&mut p, a))).collect();
    let mut counts = [0; 2];
    for (&k, &v) in &p {
        if k == v {
            counts[half(k)] += 1
        }
    }
    (ids, counts)
}
fn nearest(law: M, h: H) -> Option<H> {
    let v = law * vec(h);
    let k = ivec(v);
    (k != [0; 3] && (v - vec(k)).norm_squared() <= 0.01 + 1e-12).then_some(k)
}
fn axis_candidates(c: &Cell, ops: &[Op], test: &[H]) -> Vec<(usize, M, V)> {
    let b = c.inv.transpose();
    let mut choices = Vec::new();
    let mut seen = HashSet::new();
    // Present the simplest reciprocal-axis representative first. A space-group
    // rotation can make a direct-axis twofold describe the very same partners.
    for basis in [b, c.a] {
        let mut low = axes(3).collect::<Vec<_>>();
        low.sort_by_key(|&h| h.into_iter().map(|i| i * i).sum::<i32>());
        for axis in low.into_iter().map(|h| basis * vec(h)) {
            let u = axis.normalize();
            let law = c.a.transpose() * (2. * u * u.transpose() - M::identity()) * b;
            if (law - law.map(f64::round)).abs().max() < 1e-6 {
                continue;
            }
            let encode =
                |m: M| -> [i64; 9] { std::array::from_fn(|j| (m[j] * 1e6).round() as i64) };
            if seen.contains(&encode(law)) {
                continue;
            }
            for op in ops {
                let eq = op.rot.transpose().cast::<f64>() * law;
                seen.insert(encode(eq));
                seen.insert(encode(-eq));
            }
            let hits = test.iter().filter(|&&h| nearest(law, h).is_some()).count();
            if hits >= 3 {
                choices.push((hits, law, u))
            }
        }
    }
    choices.sort_by_key(|v| std::cmp::Reverse(v.0));
    choices
}
fn screen_source(
    m: &Model,
    data: &[Entry],
    lookup: &HashMap<H, (H, Power)>,
    file: bool,
    full: bool,
    r: &mut Report,
) {
    let mut xy = 0.;
    let mut xx = 0.;
    let mut sum = 0.;
    for x in data {
        let Some(f) = x.power.value(file) else { return };
        xy += x.y.max(0.).sqrt() * f.sqrt();
        xx += f;
        sum += x.y.max(0.).sqrt()
    }
    if xx <= 0. || xy <= 0. {
        return;
    }
    let scale = (xy / xx).powi(2);
    let r0 = data
        .iter()
        .map(|x| (x.y.max(0.).sqrt() - (x.power.value(file).unwrap() * scale).sqrt()).abs())
        .sum::<f64>()
        / sum;
    if r0 < 1e-6 {
        return;
    }
    let mut test = data
        .iter()
        .filter_map(|e| {
            let f = scale * e.power.value(file)?;
            let z = (e.y - f) / (e.inv.recip() + 0.04 * f);
            (z > 2.).then_some((z, e.h))
        })
        .collect::<Vec<_>>();
    test.sort_by(|a, b| b.0.total_cmp(&a.0));
    let test = test.into_iter().take(80).map(|v| v.1).collect::<Vec<_>>();
    if test.len() < 8 {
        return;
    }
    let candidates = axis_candidates(&m.c, &m.ops, &test);
    let source = if file { "FCF" } else { "IAM" };
    let mut trials = Vec::new();
    for (hits, law, u) in candidates.into_iter().take(if full { 32 } else { 12 }) {
        let mut matched = Vec::new();
        let mut edges = Vec::new();
        let mut fit = Equation::default();
        let mut splits = [Equation::default(); 2];
        for (idx, entry) in data.iter().enumerate() {
            let Some(k) = nearest(law, entry.h) else {
                continue;
            };
            let Some(&(family, partner)) = lookup.get(&k).or_else(|| lookup.get(&k.map(|x| -x)))
            else {
                continue;
            };
            if family == entry.family {
                continue;
            }
            let Some(z) = partner.value(file) else {
                continue;
            };
            let x = entry.power.value(file).unwrap();
            let w = entry.inv;
            fit.add(x, z, entry.y, w);
            edges.push((entry.family, family));
            matched.push((idx, k, z));
        }
        if matched.len() < 20 {
            continue;
        }
        let Some((a, b)) = fit.fit() else { continue };
        let fraction = b / (a + b);
        if !(0.01..0.99).contains(&fraction) {
            continue;
        }
        let Some(gain) = fit.gain(&fit) else { continue };
        let (fold, components) = folds(&edges);
        for (&(i, _, z), part) in matched.iter().zip(fold) {
            let e = &data[i];
            splits[part].add(e.power.value(file).unwrap(), z, e.y, e.inv)
        }
        let cross = [splits[0].gain(&splits[1]), splits[1].gain(&splits[0])];
        let mut sum_alt = xx;
        let mut prod = xy;
        for &(i, _, z) in &matched {
            let x = data[i].power.value(file).unwrap();
            let extra = b / a * z;
            sum_alt += extra;
            prod += data[i].y.max(0.).sqrt() * ((x + extra).sqrt() - x.sqrt());
        }
        let k = prod / sum_alt;
        let mut alt = matched.iter().peekable();
        let mut total = 0.;
        for (i, e) in data.iter().enumerate() {
            let z = if alt.peek().is_some_and(|t| t.0 == i) {
                alt.next().unwrap().2
            } else {
                0.
            };
            total +=
                (e.y.max(0.).sqrt() - k * (e.power.value(file).unwrap() + b / a * z).sqrt()).abs();
        }
        let r1 = total / sum;
        let accept = matched.len() >= 50
            && r0 - r1 > 0.004
            && gain > 0.25
            && cross.iter().all(|g| g.is_some_and(|v| v > 0.1))
            && (0.04..=0.96).contains(&fraction);
        let score = (r0 - r1) * gain;
        let value = json!({"source":source,"type":"non-integral twofold","rotation_deg":180.,
            "axis":axis_note(u,&m.c),"hkl_matrix":rows(law),"convention":"h2 = M h1, column vectors",
            "overlaps":matched.len(),"radius_hkl":0.1,"top_matches":hits,"top_screened":test.len(),
            "fraction":fraction,"scale_1":a,"scale_2":b,"weighted_SSE_reduction":gain,
            "opposite_half_SSE_reduction":cross,"independent_components":components,"R1_before":r0,"R1_after":r1,"delta_R1":r1-r0,
            "supported":accept,"estimator":"two nonnegative coefficients, inverse variance, distinct matched partners",
            "example_pairs":matched.iter().take(4).map(|&(i,h,_)|[data[i].h,h]).collect::<Vec<_>>()});
        trials.push((accept, score, value))
    }
    trials.sort_by(|a, b| b.0.cmp(&a.0).then_with(|| b.1.total_cmp(&a.1)));
    if let Some((true, _, v)) = trials.first() {
        let frac = v["fraction"].as_f64().unwrap();
        let axis = v["axis"]["reciprocal_hkl"]
            .as_array()
            .unwrap()
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(" ");
        let code = if file { 930 } else { 931 };
        let level = if !r.scientific() || r.info.contains_key("refinement_twin") {
            'G'
        } else {
            'C'
        };
        if !r.findings.iter().any(|x| x.code == format!("PLAT{code}")) {
            r.plat(
                code,
                level,
                format!("{source} twofold candidate near ({axis}), estimated BASF {frac:.3}"),
            );
            r.evidence(v.clone());
        }
        r.put(&format!("noninteger_twin_{source}"), v);
        r.metric(&format!("twin_{source}_fraction"), frac);
    }
    if full {
        r.put(
            &format!("noninteger_trials_{source}"),
            trials.into_iter().map(|x| x.2).collect::<Vec<_>>(),
        )
    }
}
pub fn screen(m: &Model, calc: &Calc, r: &mut Report, full: bool) {
    if calc.obs.len() < 32 {
        return;
    }
    let mut data = Vec::new();
    let mut pool = HashMap::<H, (f64, f64, usize)>::new();
    for (o, f) in calc.obs.iter().zip(&calc.coeff) {
        if !o.work() || !(o.sig > 0. && o.sig.is_finite()) || extinct(&m.ops, o.h) {
            continue;
        }
        let h = canonical(&m.ops, o.h, false);
        let family = canonical(&m.ops, o.h, true);
        let power = Power {
            iam: f.norm_sqr(),
            file: o.fc2,
        };
        data.push(Entry {
            h: o.h,
            family,
            y: o.i,
            inv: o.sig.recip(),
            power,
        });
        if let Some(v) = o.fc2 {
            let x = pool.entry(h).or_default();
            let w = o.sig.powi(-2);
            x.0 += w * v;
            x.1 += w;
            x.2 += 1
        }
    }
    let mut lookup = HashMap::new();
    for e in &data {
        if lookup.contains_key(&e.h) {
            continue;
        }
        let key = canonical(&m.ops, e.h, false);
        let file = pool.get(&key).map(|v| v.0 / v.1);
        let power = Power {
            iam: e.power.iam,
            file,
        };
        for op in &m.ops {
            lookup.insert(op.hkl(e.h), (e.family, power));
        }
    }
    screen_source(m, &data, &lookup, false, full, r);
    if !pool.is_empty() {
        screen_source(m, &data, &lookup, true, full, r)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn connected_reflections_stay_together() {
        let [a, b, c, d, e] = [1, 2, 3, 4, 5].map(|i| [i, 1, 0]);
        let (ids, n) = folds(&[(a, c), (d, b), (c, d), (b, a), (a, e)]);
        assert_eq!(n.iter().sum::<usize>(), 1);
        assert!(ids.iter().all(|i| *i == half(a)))
    }
    #[test]
    fn match_signed_orientation_and_detect_rank_loss() {
        let cell = Cell::new([9., 10., 11., 90., 103., 90.]).unwrap();
        let x = [1, 2, 3];
        let mut pairs = vec![];
        for a in [x, [2, 1, 4], [5, 1, 2], [-2, 1, 2], [0, 0, 1]] {
            pairs.push(Match {
                a,
                b: a.map(|t| -t),
                group: 0,
                rows: [1, 2],
            })
        }
        let fit = orientation(&cell, 1, 2, &pairs, None);
        assert_eq!(fit["orientation"], "inversion_times_rotation");
        assert_eq!(fit["within_half_index"], pairs.len());
        assert!(fit["rms_A_inverse"].as_f64().unwrap() < 1e-13);
        for p in &mut pairs {
            p.a[2] = 0;
        }
        assert_eq!(
            orientation(&cell, 1, 2, &pairs, None)["status"],
            "insufficient_independent_directions"
        );
    }
}
