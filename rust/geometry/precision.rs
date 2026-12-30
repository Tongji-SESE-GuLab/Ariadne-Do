//! C-C precision in an ordered framework. The validation convention uses
//! independent marginal Cartesian errors and rounds each bond first. For
//! measurements the gradient instead acts on the shared fractional variables.
use super::*;
use std::collections::BTreeMap;

pub(super) type Reported = BTreeMap<(usize, usize), Vec<(f64, Option<f64>)>>;
#[derive(Default)]
struct Distances {
    legacy: Vec<f64>,
    propagated: Vec<f64>,
    partial: usize,
    ordered: usize,
    metals: usize,
}
fn rounded_su(x: f64) -> f64 {
    if x <= 0. || !x.is_finite() {
        return x;
    }
    let scale = 10f64.powf(x.log10().floor());
    let unit = if x < 1.95 * scale { scale / 10. } else { scale };
    (x / unit).round() * unit
}

pub(super) fn summarize(
    m: &Model,
    g: &Graph,
    sigma: &Uncertainties,
    reported: &Reported,
    exp: bool,
    r: &mut Report,
) {
    let mut by_pair = BTreeMap::<(usize, usize), Distances>::new();
    let mut seen = HashSet::new();
    for &i in &m.origin {
        let x = m.atom(i);
        if x.h() {
            continue;
        }
        for edge in &g.adj[i] {
            let j = edge.to;
            let y = m.atom(j);
            if y.h() || edge.d <= 0. || !seen.insert(bond_orbit(m, i, edge)) {
                continue;
            }
            let (z1, z2) = (x.e().z, y.e().z);
            let stat = by_pair.entry((z1.min(z2), z1.max(z2))).or_default();
            stat.metals = x.e().metal as usize + y.e().metal as usize;
            if x.occ.min(y.occ) < 0.999 {
                stat.partial += 1;
                continue;
            }
            stat.ordered += 1;
            let points = [Point::image(m, i, [0; 3]), Point::image(m, j, edge.s)];
            let estimate = sigma.geometry(&points);
            let cell_var = estimate.as_ref().map_or(0., |v| v.cell[0] * v.cell[0]);
            if let Some(v) = estimate
                .map(|v| v.total[0])
                .filter(|v| v.is_finite() && *v > 0.)
            {
                stat.propagated.push(v)
            }
            let dir = edge.delta / edge.d;
            let xyz = |p: Point| {
                let transform = m.c.a * p.rotation.cast::<f64>();
                let s = m.atoms[p.site].sigma;
                transform.component_mul(&transform) * s.component_mul(&s)
            };
            let var = dir
                .component_mul(&dir)
                .dot(&(xyz(points[0]) + xyz(points[1])));
            if var > 0. && var.is_finite() {
                stat.legacy.push(rounded_su((var + cell_var).sqrt()))
            }
        }
    }
    let ordered = by_pair
        .iter()
        .filter(|(_, s)| !s.propagated.is_empty() || !s.legacy.is_empty())
        .min_by_key(|(k, s)| (**k != (6, 6), s.metals, **k))
        .map(|(k, _)| *k);
    let pair = if r.scientific() {
        reported
            .get_key_value(&(6, 6))
            .or_else(|| reported.first_key_value())
            .map(|(k, _)| *k)
            .or(ordered)
    } else {
        ordered.or_else(|| reported.get_key_value(&(6, 6)).map(|(k, _)| *k))
    };
    let Some(pair) = pair else { return };
    let values = reported.get(&pair).map_or(&[][..], Vec::as_slice);
    let default = Distances::default();
    let stat = by_pair.get(&pair).unwrap_or(&default);
    let el = |z| {
        ELEMENTS
            .iter()
            .find(|(symbol, x)| x.z == z && symbol.as_str() != "D")
            .map(|(s, _)| s.as_str())
            .unwrap_or("?")
    };
    let label = format!("{}-{}", el(pair.0), el(pair.1));
    let mean = |v: &[f64]| (!v.is_empty()).then(|| v.iter().sum::<f64>() / v.len() as f64);
    let tabulated = mean(&values.iter().map(|x| x.0).collect::<Vec<_>>());
    let available = values.iter().filter_map(|x| x.1).count();
    let propagated = (available > 0 && available == values.len())
        .then(|| values.iter().filter_map(|x| x.1).sum::<f64>() / available as f64);
    let ordered_mean = mean(&stat.propagated);
    let conventional = mean(&stat.legacy);
    let mut choices = Vec::new();
    if !r.scientific() {
        choices.push((conventional, stat.legacy.len(), "ordered_cartesian_1_19"));
    }
    if m.covariance.is_some() {
        choices.push((propagated, available, "propagated_geometry_table"));
    }
    choices.push((tabulated, values.len(), "reported_geometry_table"));
    choices.push((
        ordered_mean,
        stat.propagated.len(),
        "propagated_ordered_bonds",
    ));
    let Some((avg, count, method)) = choices.into_iter().find_map(|(q, n, k)| Some((q?, n, k)))
    else {
        return;
    };
    if pair == (6, 6) {
        r.metric("bond_precision_CC_A", avg)
    }
    r.metric("bond_precision_A", avg);
    let details = json!({"element_pair":label,"count":count,"method":method,"mean_su_A":avg,
        "reported_mean_su_A":tabulated,"reported_count":values.len(),
        "propagated_mean_su_A":propagated,"propagated_count":available,"covariance":m.covariance.is_some(),
        "ordered_count":stat.ordered,"partially_occupied_count":stat.partial,
        "ordered_propagated_mean_su_A":ordered_mean,"ordered_conventional_mean_su_A":conventional});
    r.put("bond_precision", &details);
    let (code, thresholds) = match m.max_z() {
        0..=19 => (340, [0.004, 0.01, 0.05]),
        20..=39 => (341, [0.006, 0.015, 0.075]),
        _ => (342, [0.008, 0.02, 0.10]),
    };
    // PLAT340-342 refer to C-C. Retain the best available non-H pair as
    // a descriptive statistic for crystals without C-C bonds.
    if exp && pair == (6, 6) && avg > thresholds[0] + 1e-12 {
        r.plat(
            code,
            crate::validation::grade(avg - 1e-12, thresholds),
            format!("Mean {label} bond precision {avg:.5} A"),
        );
        r.evidence(details)
    }
}
