//! Stratify the residual of a measured total once. An overlap has one
//! uncertainty even if it contains several indices from different domains.
use crate::lattice::Cell;
use anyhow::{Context, Result, ensure};
use serde_json::{Value, json};
use std::collections::BTreeMap;

pub(crate) struct Row<'a> {
    group: usize,
    hkl: [i32; 3],
    z: f64,
    signal: f64,
    d: f64,
    class: u32,
    role: &'a str,
}
fn median(v: &mut [f64]) -> f64 {
    let n = v.len();
    let k = n / 2;
    let (lo, m, _) = v.select_nth_unstable_by(k, f64::total_cmp);
    if n % 2 == 1 {
        *m
    } else {
        0.5 * (*m + lo.iter().copied().max_by(f64::total_cmp).unwrap())
    }
}
fn stats(rows: &[&Row], chi: f64) -> Value {
    let n = rows.len() as f64;
    let sum = rows.iter().map(|r| r.z).sum::<f64>();
    let ss = rows.iter().map(|r| r.z * r.z).sum::<f64>();
    let worst = rows
        .iter()
        .copied()
        .max_by(|a, b| {
            a.z.abs()
                .total_cmp(&b.z.abs())
                .then_with(|| b.group.cmp(&a.group))
        })
        .unwrap();
    let mut z = rows.iter().map(|r| r.z).collect::<Vec<_>>();
    let mid = median(&mut z);
    z.iter_mut().for_each(|x| *x = (*x - mid).abs());
    let mad = median(&mut z);
    json!({"n":rows.len(),"mean_z":sum/n,"rms_z":(ss/n).sqrt(),"median_z":mid,"mad_sigma":1.482602218505602*mad,
        "chi_squared":ss,"chi_squared_share":(chi>0.).then(||ss/chi),
        "abs_z_ge_3":rows.iter().filter(|r|r.z.abs()>=3.).count(),
        "abs_z_ge_5":rows.iter().filter(|r|r.z.abs()>=5.).count(),
        "worst_group":worst.group,"worst_z":worst.z,"worst_hkl":worst.hkl})
}

pub(crate) fn calculate(csv: &str, cell: &Cell) -> Result<Value> {
    let mut lines = csv.lines();
    let head = lines.next().context("missing observations header")?;
    let base = "observation,h,k,l,domain,contributions,Iobs,sigma,Icalc,z_sigma,role";
    ensure!(
        head == base || head == format!("{base},input_group,input_rows,component_Icalc"),
        "unrecognized observation columns"
    );
    let mut rows = Vec::new();
    for (i, line) in lines.enumerate() {
        let mut cols = line.split(',');
        let mut get = || cols.next().context("short observation row");
        let group = get()?.parse::<usize>()?;
        ensure!(group == i + 1, "unexpected group at CSV row {}", i + 2);
        let hkl = [get()?.parse()?, get()?.parse()?, get()?.parse()?];
        let domain = get()?.parse::<u32>()?;
        let parts = get()?;
        let obs = get()?.parse::<f64>()?;
        let sigma = get()?.parse::<f64>()?;
        let calc = get()?.parse::<f64>()?;
        let z = get()?.parse::<f64>()?;
        let role = get()?;
        let class = if parts.contains('|') { 0 } else { domain };
        ensure!(domain > 0, "invalid domain at observation {group}");
        rows.push(Row::new(
            group, hkl, obs, sigma, calc, z, role, class, cell,
        )?);
    }
    summarize(&rows)
}

impl<'a> Row<'a> {
    pub(crate) fn new(
        group: usize,
        hkl: [i32; 3],
        obs: f64,
        sigma: f64,
        calc: f64,
        z: f64,
        role: &'a str,
        class: u32,
        cell: &Cell,
    ) -> Result<Self> {
        let d = cell.d(hkl);
        ensure!(
            sigma > 0.
                && sigma.is_finite()
                && obs.is_finite()
                && calc >= 0.
                && calc.is_finite()
                && z.is_finite()
                && (z * z).is_finite()
                && d > 0.
                && d.is_finite(),
            "invalid observation {group}"
        );
        ensure!(
            (obs - calc - z * sigma).abs()
                <= 2e-9 * sigma + 2e-12 + 1e-12 * (obs.abs() + calc.abs()),
            "inconsistent residual for group {group}"
        );
        ensure!(
            matches!(role, "work" | "selection" | "audit" | "excluded"),
            "unknown role for group {group}"
        );
        Ok(Self {
            group,
            hkl,
            z,
            signal: calc / sigma,
            d,
            class,
            role,
        })
    }
}
pub(crate) fn summarize(rows: &[Row]) -> Result<Value> {
    ensure!(!rows.is_empty(), "empty observation table");
    let chi = rows.iter().map(|r| r.z * r.z).sum::<f64>();
    ensure!(chi.is_finite(), "nonfinite residual sum");
    let mut all = rows.iter().collect::<Vec<_>>();
    let summary = stats(&all, chi);
    let mut classes = BTreeMap::<u32, Vec<_>>::new();
    let mut roles = BTreeMap::<&str, Vec<_>>::new();
    let mut signals = vec![vec![]; 5];
    for r in rows {
        classes.entry(r.class).or_default().push(r);
        roles.entry(r.role).or_default().push(r);
        let k = [2., 10., 50., 200.].partition_point(|&s| s <= r.signal);
        signals[k].push(r);
    }
    let mut by_domain = Vec::new();
    for (k, subset) in classes {
        let mut v = stats(&subset, chi);
        v["class"] = if k == 0 {
            json!("overlap")
        } else {
            json!(format!("domain_{k}_alone"))
        };
        by_domain.push(v);
    }
    let by_role = roles
        .iter()
        .map(|(role, subset)| {
            let mut x = stats(subset, chi);
            x["role"] = json!(role);
            x
        })
        .collect::<Vec<_>>();
    let mut by_signal = Vec::new();
    for (i, subset) in signals.iter().enumerate() {
        if subset.is_empty() {
            continue;
        }
        let mut v = stats(subset, chi);
        v["Icalc_over_sigma"] = json!(["[0,2)", "[2,10)", "[10,50)", "[50,200)", "[200,inf)"][i]);
        by_signal.push(v);
    }
    // Equal-population shells, keeping exact ties at the same resolution together.
    all.sort_unstable_by(|a, b| b.d.total_cmp(&a.d).then(a.group.cmp(&b.group)));
    let mut by_resolution = vec![];
    let mut i = 0;
    let target = all.len().div_ceil(10).max(1);
    while i < all.len() {
        let mut j = (i + target).min(all.len());
        while j < all.len() && (all[j - 1].d - all[j].d).abs() <= all[j].d * 1e-12 {
            j += 1;
        }
        let mut v = stats(&all[i..j], chi);
        v["d_min_A"] = json!(all[j - 1].d);
        v["d_max_A"] = json!(all[i].d);
        by_resolution.push(v);
        i = j;
    }
    Ok(
        json!({"schema":"ariadne.residuals/1","source":"observations.csv",
        "definition":"z = (Iobs - Icalc) / sigma(Iobs). Each measured total contributes once. Overlap resolution uses the terminating index. MAD is scaled by 1.4826. RMS uses n observations.",
        "all":summary,"by_domain":by_domain,"by_resolution":by_resolution,"by_signal":by_signal,"by_role":by_role}),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn signed_totals_and_resolution_ties() {
        let cell = Cell::new([10., 10., 10., 90., 90., 90.]).unwrap();
        let csv = "observation,h,k,l,domain,contributions,Iobs,sigma,Icalc,z_sigma,role\n1,1,0,0,1,1 0 0@1,-2,2,4,-3,work\n2,0,1,0,2,1 0 0@1|0 1 0@2,15,1,10,5,audit\n";
        let v = calculate(csv, &cell).unwrap();
        assert_eq!(v["all"]["median_z"], 1.);
        assert_eq!(v["all"]["chi_squared"], 34.);
        assert_eq!(v["by_domain"][0]["n"], 1);
        assert_eq!(v["by_resolution"].as_array().unwrap().len(), 1);
        assert_eq!(v["by_role"].as_array().unwrap().len(), 2);
        assert_eq!(v["by_signal"][0]["Icalc_over_sigma"], "[2,10)");
        assert!(calculate(&csv.replace("10,5,audit", "10,4,audit"), &cell).is_err());
    }
}
