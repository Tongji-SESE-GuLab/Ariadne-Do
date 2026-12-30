//! Evaluate only NEW relationships imposed by the candidate group.
//! A Friedel pair is independent unless identified by an actual space
//! group operation. HKLF5 sums never enter a single-domain R_int.
use super::*;
use std::collections::BTreeSet;
type Weighted = (f64, f64);
pub(super) fn annotate(fit: &mut Fit, old: &[Op], d: &Data) {
    let g = fit.group;
    let extinction = super::super::inversion::extinction(old, g, d);
    let review = extinction["above_5sigma"].as_u64().unwrap_or(0) > 0;
    fit.summary["extinction_test"] = extinction;
    let mut original = BTreeMap::<H, Weighted>::new();
    let mut groups = BTreeMap::<H, Vec<(H, Weighted)>>::new();
    let mut roles = BTreeMap::<H, BTreeSet<&str>>::new();
    if d.hklf == 5 {
        fit.summary["equivalence_test"] =
            json!({"status":"HKLF5 mixed intensities, evaluate by joint refinement"});
        fit.summary["review_required"] = json!(review);
        return;
    }
    for row in &d.rows {
        if row.role() == "excluded" || extinct(&g.ops, row.h) {
            continue;
        }
        roles
            .entry(canonical(&g.ops, row.h, true))
            .or_default()
            .insert(row.role());
        if !row.work()
            || !(row.sig > 0. && row.sig.is_finite() && row.i.is_finite())
            || extinct(old, row.h)
        {
            continue;
        }
        let e = original.entry(canonical(old, row.h, false)).or_default();
        let w = row.sig.powi(-2);
        e.0 += row.i * w;
        e.1 += w;
    }
    for (h, (numer, w)) in original {
        let key = canonical(&g.ops, h, false);
        groups.entry(key).or_default().push((h, (numer / w, w)))
    }
    let (mut k, mut dof, mut observations, mut chi2, mut num, mut den) =
        (0usize, 0usize, 0usize, 0., 0., 0.);
    let mut outliers = vec![];
    for (orbit, values) in groups {
        if values.len() < 2 {
            continue;
        }
        k += 1;
        dof += values.len() - 1;
        observations += values.len();
        let sw = values.iter().map(|v| v.1.1).sum::<f64>();
        let mean = values.iter().map(|v| v.1.1 * v.1.0).sum::<f64>() / sw;
        let mut max_z = 0f64;
        for &(_, (i, w)) in &values {
            num += (i - mean).abs();
            den += i.abs();
            chi2 += (i - mean).powi(2) * w;
            let variance = w.recip() - sw.recip();
            if variance > 0. {
                max_z = max_z.max((i - mean).abs() / variance.sqrt())
            }
        }
        if max_z > 5. {
            outliers.push((max_z, orbit, values))
        }
    }
    outliers.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
    let conflicts = roles.values().filter(|v| v.len() > 1).count();
    let strongest=outliers.iter().take(10).map(|(z,h,values)|json!({"hkl":h,"max_studentized_residual":z,
        "source_families":values.iter().map(|(h,(i,w))|json!({"hkl":h,"I":i,"sigma":w.sqrt().recip()})).collect::<Vec<_>>()})).collect::<Vec<_>>();
    fit.summary["equivalence_test"] = json!({"status":if k==0{"no_discriminating_measurements"}else if !outliers.is_empty(){"review_violations"}else{"evaluated"},
        "method":"Inverse-variance means of distinct original signed space-group orbits in each new work orbit. R uses absolute intensity denominator.",
        "new_orbits":k,"source_orbits":observations,"R_abs":(den>0.).then(||num/den),"chi_square":chi2,"dof":dof,
        "reduced_chi_square":(dof>0).then(||chi2/dof as f64),"above_5sigma":outliers.len(),"strongest":strongest,
        "cross_role_Friedel_families":conflicts});
    fit.summary["review_required"] = json!(review || !outliers.is_empty() || conflicts > 0);
}
