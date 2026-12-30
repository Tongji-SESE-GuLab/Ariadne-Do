//! Hold out whole intensity families, never individual contributions.
//! An overlap joins its indices, including all symmetry and Friedel mates.
//! Sampling is reproducible across input order, using only those indices.
use crate::{lattice::*, reflection::Obs, report::Report};
use anyhow::{Result, ensure};
use serde_json::json;
use std::collections::BTreeMap;

fn root(v: &mut [usize], mut i: usize) -> usize {
    while v[i] != i {
        v[i] = v[v[i]];
        i = v[i]
    }
    i
}
fn priority(h: H, seed: u64) -> u64 {
    // SplitMix64 permutation, one round per signed Miller index.
    h.into_iter().fold(seed, |x, k| {
        let mut z = x
            .wrapping_add(k as u32 as u64)
            .wrapping_add(0x9e3779b97f4a7c15);
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    })
}
/// Connected components of measured groups. A shared Miller family joins
/// complete observations, including all components of an overlap.
pub(crate) struct Families {
    parent: Vec<usize>,
    by_index: BTreeMap<H, usize>,
}
impl Families {
    pub fn new() -> Self {
        Self {
            parent: vec![],
            by_index: BTreeMap::new(),
        }
    }
    pub fn push(&mut self, ops: &[Op], indices: impl IntoIterator<Item = H>) {
        let i = self.parent.len();
        self.parent.push(i);
        for h in indices {
            let key = canonical(ops, h, true);
            if let Some(&prior) = self.by_index.get(&key) {
                let a = root(&mut self.parent, i);
                let b = root(&mut self.parent, prior);
                if a != b {
                    self.parent[a.max(b)] = a.min(b);
                }
            } else {
                self.by_index.insert(key, i);
            }
        }
    }
    /// A stable index for each component, regardless of measurement order.
    pub fn representatives(mut self) -> Vec<H> {
        let mut reps = vec![[i32::MAX; 3]; self.parent.len()];
        for (h, i) in self.by_index {
            let j = root(&mut self.parent, i);
            reps[j] = reps[j].min(h);
        }
        (0..self.parent.len())
            .map(|i| reps[root(&mut self.parent, i)])
            .collect()
    }
}
pub fn apply(
    rows: &mut [Obs],
    ops: &[Op],
    overlap: bool,
    requested: Option<f64>,
    selection: Option<f64>,
    seed: u64,
    r: &mut Report,
) -> Result<()> {
    if requested.is_none() && selection.is_none() && rows.iter().all(Obs::work) {
        return Ok(());
    }
    let mut families = Families::new();
    let mut begin = 0;
    let mut ranges = Vec::new();
    for (i, o) in rows.iter().enumerate() {
        if !overlap || o.batch > 0 {
            families.push(ops, rows[begin..=i].iter().map(|x| x.h));
            ranges.push(begin..i + 1);
            begin = i + 1;
        }
    }
    ensure!(begin == rows.len(), "incomplete overlap family");
    let labels = families.representatives();
    let mut roles = BTreeMap::<H, &'static str>::new();
    let (mut flagged, mut selected) = (0, 0);
    for (range, &h) in ranges.iter().zip(&labels) {
        let mut role = "work";
        for o in &rows[range.clone()] {
            if o.work() {
                continue;
            }
            ensure!(
                role == "work" || role == o.role(),
                "incompatible source roles in one overlap group"
            );
            role = o.role();
        }
        if role == "excluded" {
            continue;
        }
        flagged += usize::from(role == "audit");
        selected += usize::from(role == "selection");
        let entry = roles.entry(h).or_insert("work");
        if role != "work" {
            ensure!(
                *entry == "work" || *entry == role,
                "audit and selection overlap in the same family {h:?}"
            );
            *entry = role;
        }
    }
    let eligible = roles.len();
    if requested.is_some() || selection.is_some() {
        ensure!(
            requested.is_none() || flagged == 0,
            "free reflections already marked by source. Omit --holdout to use them"
        );
        ensure!(
            selection.is_none() || selected == 0,
            "selection set already marked by source. Omit --selection to use it"
        );
        let mut order = roles
            .iter()
            .filter(|(_, v)| **v == "work")
            .map(|(&k, _)| k)
            .collect::<Vec<_>>();
        order.sort_unstable_by_key(|&h| (priority(h, seed), h));
        let mut start = 0;
        for (ratio, role) in [(requested, "audit"), (selection, "selection")] {
            if let Some(f) = ratio {
                let n = ((eligible as f64 * f).round() as usize)
                    .max(1)
                    .min(eligible.saturating_sub(1));
                ensure!(
                    n > 0 && start + n < order.len(),
                    "partition requires independent work, selection and audit families for each requested set"
                );
                for &key in &order[start..start + n] {
                    roles.insert(key, role);
                }
                start += n;
            }
        }
    }
    let mut count = BTreeMap::new();
    for (range, &key) in ranges.iter().zip(&labels) {
        let group = &mut rows[range.clone()];
        let role = if group.iter().any(|o| o.role() == "excluded") {
            "excluded"
        } else {
            roles[&key]
        };
        let status = match role {
            "audit" => "f",
            "selection" => "selection",
            "excluded" => "x",
            _ => "",
        };
        if !status.is_empty() {
            for o in group {
                o.status = status.into();
            }
        }
        *count.entry(role).or_insert(0usize) += 1;
    }
    ensure!(
        count.contains_key("work"),
        "no independent working observations remain after grouping"
    );
    r.put("partition",json!({"method":"whole symmetry and Friedel orbits linked through every overlap",
        "source_free":flagged,"source_selection":selected,"requested_fraction":requested,"selection_fraction":selection,
        "seed":requested.or(selection).map(|_|seed),"eligible_families":eligible,
        "audit_families":roles.values().filter(|v|**v=="audit").count(),
        "selection_families":roles.values().filter(|v|**v=="selection").count(),"counts":count}));
    Ok(())
}
#[cfg(test)]
mod tests {
    use super::*;
    use crate::reflection::Data;
    #[test]
    fn linked_and_reordered() {
        let mut data = Data::hkl(
            "1 0 0 10 1 -1\n0 1 0 10 1 2\n0 -1 0 12 1 -1\n0 0 1 12 1 2\n-1 0 0 9 1 1\n2 0 0 4 1 2",
            "x",
            Some(5),
        )
        .unwrap()
        .rows;
        data[4].status = "f".into();
        let ops = [Op::identity()];
        apply(&mut data, &ops, true, None, None, 0, &mut Report::default()).unwrap();
        assert!(data[..5].iter().all(|o| o.role() == "audit") && data[5].work());
        let mut independent = Data::hkl(
            "1 0 0 1 1\n-1 0 0 100 1\n0 1 0 3 1\n0 0 1 5 1",
            "x",
            Some(4),
        )
        .unwrap()
        .rows;
        let mut other = independent.clone();
        other.reverse();
        for a in [&mut independent, &mut other] {
            apply(a, &ops, false, Some(0.4), None, 42, &mut Report::default()).unwrap()
        }
        assert_eq!(independent[0].role(), independent[1].role());
        assert!(
            independent
                .iter()
                .zip(other.iter().rev())
                .all(|(x, y)| x.role() == y.role())
        );
    }
}

/// Transfer membership, never intensities. Resolve all Friedel/symmetry mates
/// before fitting scales or estimating any other working-set parameters.
pub fn import(
    exp: &mut crate::xprep::Experiment,
    a: &crate::options::Args,
    r: &mut Report,
) -> Result<()> {
    let Some(file) = &a.free_from else {
        return Ok(());
    };
    let bytes = crate::files::bytes(file)?;
    let rows = if bytes.starts_with(b"MTZ ") {
        crate::mtz::read_flags(
            &bytes,
            &exp.cell,
            &exp.ops,
            a.flag_label.as_deref(),
            a.flag_value,
        )?
    } else {
        let text = std::str::from_utf8(&bytes)?;
        let mut lines = text
            .lines()
            .filter(|s| !s.starts_with('#') && !s.trim().is_empty());
        let head = lines
            .next()
            .ok_or_else(|| anyhow::anyhow!("missing flag CSV header"))?
            .split(',')
            .map(|s| s.trim().to_ascii_lowercase())
            .collect::<Vec<_>>();
        let index = |k: &str| {
            head.iter()
                .position(|v| v.eq_ignore_ascii_case(k))
                .ok_or_else(|| anyhow::anyhow!("missing {k} column in flag CSV"))
        };
        let cols = [index("h")?, index("k")?, index("l")?];
        let k = if let Some(s) = &a.flag_label {
            index(s)?
        } else {
            index("role")
                .or_else(|_| index("freer_flag"))
                .or_else(|_| index("free"))?
        };
        let mut rows = Vec::new();
        for (j, line) in lines.enumerate() {
            let f = line.split(',').map(str::trim).collect::<Vec<_>>();
            ensure!(
                f.len() == head.len(),
                "invalid CSV flag column count in row {}",
                j + 2
            );
            let h = [
                f[cols[0]].parse::<i32>()?,
                f[cols[1]].parse::<i32>()?,
                f[cols[2]].parse::<i32>()?,
            ];
            ensure!(
                h.iter().all(|x| x.unsigned_abs() <= 100000),
                "invalid Miller index"
            );
            let free = match f[k].to_ascii_lowercase().as_str() {
                "work" | "o" => false,
                "test" | "free" | "audit" | "f" => true,
                v => v.parse::<i32>()? == a.flag_value.unwrap_or(0),
            };
            rows.push((h, free));
        }
        let n = rows.iter().filter(|v| v.1).count();
        ensure!(
            a.flag_value.is_some() || head[k] == "role" || n * 2 <= rows.len(),
            "specify --flag-value. Flag zero would reserve most reflections"
        );
        rows
    };
    let mut flags = BTreeMap::new();
    for (h, free) in rows {
        let key = canonical(&exp.ops, h, true);
        ensure!(
            flags.insert(key, free).is_none_or(|v| v == free),
            "conflicting R-free flags in family {key:?}"
        );
    }
    let (mut used, mut matched) = (0, 0);
    for o in &mut exp.data.rows {
        if o.role() == "excluded" {
            continue;
        }
        let key = canonical(&exp.ops, o.h, true);
        let Some(&free) = flags.get(&key) else {
            continue;
        };
        matched += 1;
        ensure!(
            o.work() || (o.role() == "audit") == free,
            "source role conflicts with imported flag at row {}",
            o.row
        );
        if free {
            o.status = "f".to_string();
            used += 1;
        }
    }
    ensure!(used > 0, "no free observations match the measured data");
    r.put("flag_transfer",json!({"input":file,"basis":"after reindexing","families":flags.len(),"matched_rows":matched,
        "marked_rows":used,"unmatched_rows":exp.data.rows.len()-matched,"test_value":a.flag_value.unwrap_or(0)}));
    Ok(())
}
