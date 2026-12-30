//! Numerical reduction with recoverable original measurements. Filtering is
//! done by symmetry orbit before assigning a held-out family. The optional
//! significance limit is applied after averaging, to the working set only.
use crate::{
    cif::{Block, number},
    formats,
    lattice::*,
    options::Args,
    reflection::Obs,
    report::Report,
    xprep::{self, Experiment},
};
use anyhow::{Context, Result, ensure};
use serde::Serialize;
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Default)]
pub(crate) struct Selection {
    pub merge: u8,
    threshold: Option<f64>,
    two_theta: Option<f64>,
    lo: Option<f64>,
    hi: Option<f64>,
    omitted: Vec<H>,
    cards: Vec<Value>,
    pub inactive: bool,
    standard_omit: bool,
    pub unmatched: Vec<H>,
    pub skipped: Vec<Value>,
    excluded: usize,
}
#[derive(Serialize)]
pub(crate) struct Trace {
    pub schema: &'static str,
    pub treatment: Value,
    pub skipped: Vec<Value>,
    pub groups: Vec<SourceGroup>,
}
#[derive(Serialize)]
pub(crate) struct SourceGroup {
    sources: Vec<Reading>,
    mean: f64,
    sigma: f64,
    used_intensity: f64,
    role: &'static str,
}
#[derive(Clone, Copy, Serialize)]
pub(crate) struct Origin {
    pub dataset: usize,
    pub intensity: f64,
    pub sigma: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub source_line: Option<usize>,
}
impl Origin {
    pub fn new(d: &crate::reflection::Data, dataset: usize) -> Vec<Self> {
        let off = d
            .source_offset
            .or_else(|| d.format.starts_with("HKLF").then_some(0));
        d.rows
            .iter()
            .map(|o| Self {
                dataset,
                intensity: o.i,
                sigma: o.sig,
                source_line: off.and_then(|v| v.checked_add(o.row)),
            })
            .collect()
    }
}
#[derive(Serialize)]
struct Reading {
    #[serde(skip_serializing_if = "Option::is_none")]
    original: Option<crate::reflection::RawObservation>,
    #[serde(skip_serializing_if = "Option::is_none")]
    before_scaling: Option<Origin>,
    row: usize,
    hkl: H,
    intensity: f64,
    sigma: f64,
    batch: i32,
    #[serde(skip_serializing_if = "Option::is_none")]
    source_line: Option<usize>,
}
impl Reading {
    fn from(o: &Obs, offset: Option<usize>, origin: Option<&Origin>) -> Self {
        Self {
            original: o.original.as_deref().copied(),
            before_scaling: origin.copied(),
            row: o.row,
            hkl: o.h,
            intensity: o.i,
            sigma: o.sig,
            batch: o.batch,
            source_line: origin.map_or_else(
                || offset.and_then(|n| n.checked_add(o.row)),
                |v| v.source_line,
            ),
        }
    }
}
impl Selection {
    pub fn new(b: &Block, format: &str, hklf: u8, a: &Args) -> Result<Self> {
        let mut s = Selection::default();
        let listed = format.starts_with("LIST");
        if listed {
            s.inactive = true;
            return Ok(s);
        }
        let recip = a.shelx_reduction;
        let mut mode = if hklf == 5 { 0 } else { 2 };
        let base = b.value_lines.get("shelx_res_file").copied().unwrap_or(1) - 1;
        if recip {
            s.threshold = Some(-2.)
        }
        for (n, body) in formats::records(b.embedded("res")) {
            let mut it = body.split_whitespace();
            let head = it.next().unwrap().to_ascii_uppercase();
            if !matches!(head.as_str(), "MERG" | "SHEL" | "OMIT") {
                continue;
            }
            let fields = it.collect::<Vec<_>>();
            if head == "OMIT" && fields.first().is_some_and(|x| !number(x).is_finite()) {
                continue;
            }
            let vals = fields.iter().map(|v| number(v)).collect::<Vec<_>>();
            ensure!(
                vals.iter().all(|x| x.is_finite()),
                "invalid measurement parameters at line {}",
                n + base
            );
            match (head.as_str(), vals.as_slice()) {
                ("MERG", []) => mode = 2,
                ("MERG", [v]) if v.fract() == 0. && (0.0..=4.).contains(v) => mode = *v as u8,
                ("OMIT", [h, k, l]) => {
                    ensure!(
                        vals.iter().all(|v| v.abs() < 100001. && v.fract() == 0.),
                        "invalid OMIT indices"
                    );
                    s.omitted.push([*h as i32, *k as i32, *l as i32]);
                }
                ("OMIT", v) if v.len() <= 2 => {
                    let threshold = v.first().copied().unwrap_or(-2.);
                    if let Some(&t) = v.get(1) {
                        ensure!(t > 0. && t <= 180., "invalid OMIT 2theta");
                        s.two_theta = Some(t)
                    }
                    if recip {
                        s.threshold = Some(threshold)
                    }
                }
                ("SHEL", v) if v.len() <= 2 => {
                    s.hi = v.first().copied();
                    s.lo = v.get(1).copied();
                    ensure!(
                        s.hi.is_none_or(|d| d > 0.)
                            && s.lo.is_none_or(|d| d >= 0.)
                            && s.lo.unwrap_or(0.) <= s.hi.unwrap_or(f64::INFINITY),
                        "invalid SHEL interval"
                    );
                }
                _ => anyhow::bail!("invalid {head} at line {}", base + n),
            }
            s.cards.push(json!({"line":base+n,"record":body}));
        }
        if recip {
            ensure!(
                mode == 0 || hklf == 4,
                "MERG is inapplicable to measured HKLF5 overlap groups"
            );
            s.merge = mode;
        }
        s.standard_omit = mode != 0;
        if mode != 0 {
            s.omitted.sort();
            s.omitted.dedup();
        }
        Ok(s)
    }
}
pub(crate) fn screen(exp: &mut Experiment) -> Result<()> {
    let Some(s) = &mut exp.selection else {
        return Ok(());
    };
    if s.inactive {
        return Ok(());
    }
    let joint = exp.data.hklf == 5;
    let wl = exp.meta.wl.unwrap_or(0.);
    let limit = if let Some(t) = s.two_theta.filter(|&v| v < 180.) {
        ensure!(wl > 0., "OMIT 2theta requires wavelength");
        wl / (2. * (0.5 * t.to_radians()).sin())
    } else {
        0.
    };
    // OMIT h k l is expressed in the *output* setting. Standardize the
    // observations, never the instruction. Report unmatched instructions.
    let key = |h| {
        if s.standard_omit {
            standard(&exp.ops, h, s.merge >= 3)
        } else {
            h
        }
    };
    let omit = s.omitted.iter().copied().collect::<BTreeSet<_>>();
    let mut unmatched = omit.clone();
    let origins = std::mem::take(&mut exp.origins);
    let off = exp
        .data
        .source_offset
        .or_else(|| exp.data.format.starts_with("HKLF").then_some(0));
    let rows = std::mem::take(&mut exp.data.rows);
    let mut from = 0;
    for (i, o) in rows.iter().enumerate() {
        if joint && o.batch < 0 {
            continue;
        }
        let start = from;
        let group = &rows[start..=i];
        from = i + 1;
        let d = exp.cell.d(o.h);
        let reason = if group.iter().all(|x| extinct(&exp.ops, x.h)) {
            Some("systematic_absence")
        } else if !omit.is_empty() && omit.contains(&key(o.h)) {
            unmatched.remove(&key(o.h));
            Some("OMIT")
        } else if d + 1e-9 < limit {
            Some("two_theta")
        } else if d + 1e-9 < s.lo.unwrap_or(0.) || d > s.hi.unwrap_or(f64::INFINITY) + 1e-9 {
            Some("SHEL")
        } else {
            None
        };
        if let Some(why) = reason {
            if why == "systematic_absence" || !(o.sig > 0.) {
                s.skipped.push(json!({"reason":why,"readings":group.iter().enumerate().filter(|(_,v)|exp.twin_model.is_none()||v.batch>0).map(|(j,v)|Reading::from(v,off,origins.get(start+j))).collect::<Vec<_>>()}));
                continue;
            }
            if !origins.is_empty() {
                exp.origins.extend_from_slice(&origins[start..=i])
            }
            s.excluded += 1;
            for x in group {
                let mut y = x.clone();
                y.status = "x".into();
                exp.data.rows.push(y)
            }
        } else {
            exp.data.rows.extend_from_slice(group);
            if !origins.is_empty() {
                exp.origins.extend_from_slice(&origins[start..=i])
            }
        }
    }
    s.unmatched = unmatched.into_iter().collect();
    ensure!(
        !exp.data.rows.is_empty(),
        "no observations after measurement selection"
    );
    Ok(())
}
fn conventional(rows: &[Obs], indices: &[usize]) -> (f64, f64) {
    if indices.len() == 1 {
        let o = &rows[indices[0]];
        return (o.i, o.sig);
    }
    let (mut w, mut sum, mut precision) = (0., 0., 0.);
    for &i in indices {
        let o = &rows[i];
        let inv = o.sig.recip().powi(2);
        let k = inv * o.i.max(3. * o.sig);
        w += k;
        sum += o.i * k;
        precision += inv;
    }
    let y = sum / w;
    let n = indices.len() as f64;
    let deviation =
        indices.iter().map(|&i| (rows[i].i - y).abs()).sum::<f64>() / (n * (n - 1.).sqrt());
    (y, deviation.max(precision.sqrt().recip()))
}
fn standard(ops: &[Op], h: H, friedel: bool) -> H {
    let mut best = h;
    for op in ops {
        let z = op.hkl(h);
        for t in [z, z.map(|q| -q)]
            .into_iter()
            .take(1 + usize::from(friedel))
        {
            if (t[2], t[1], t[0]) > (best[2], best[1], best[0]) {
                best = t
            }
        }
    }
    best
}
pub(crate) fn prepared(
    exp: &Experiment,
    a: &Args,
    r: &mut Report,
) -> Result<(Vec<Obs>, Option<Trace>)> {
    if exp.selection.is_none()
        && !a.merge
        && !a.omit_absent
        && exp.origins.is_empty()
        && !exp.data.rows.iter().any(|o| o.original.is_some())
    {
        return Ok((xprep::exported(exp, a)?, None));
    }
    let default = Selection::default();
    let s = exp.selection.as_ref().unwrap_or(&default);
    // Generated HKLF4 components are not extra measurements. Partition
    // complete twin families first, average the *measured* hkl only, then
    // regenerate the other indices from that same representative.
    let generated = exp.twin_model.is_some();
    let joint = exp.data.hklf == 5 && !generated;
    let merge = s.merge >= 2 || a.merge;
    ensure!(
        !joint || !merge && !a.omit_absent,
        "keep HKLF5 groups intact"
    );
    let friedel = s.merge >= 3 || a.friedel == "merge";
    let rows = &exp.data.rows;
    let off = if !a.combine.is_empty() {
        None
    } else {
        exp.data
            .source_offset
            .or_else(|| exp.data.format.starts_with("HKLF").then_some(0))
    };
    let mut skipped = s.skipped.clone();
    if let Some(excluded) = r.data.get("rejections").and_then(Value::as_array) {
        for rejected in excluded {
            skipped.push(json!({"reason":"scale_outlier","readings":[rejected]}))
        }
    }
    ensure!(
        exp.origins.is_empty() || exp.origins.len() == rows.len(),
        "measurement lineage differs from observations"
    );
    let mut sets = BTreeMap::new();
    let mut groups = Vec::<Vec<usize>>::new();
    let mut first = 0;
    for (i, o) in rows.iter().enumerate() {
        if generated && o.batch < 0 {
            first = i + 1;
            continue;
        }
        if joint && o.batch < 0 {
            continue;
        }
        if a.omit_absent && extinct(&exp.ops, o.h) {
            skipped.push(json!({"reason":"systematic_absence","readings":[Reading::from(o,off,exp.origins.get(i))]}));
        } else if merge {
            let k = if s.merge >= 2 {
                standard(&exp.ops, o.h, friedel)
            } else {
                canonical(&exp.ops, o.h, friedel)
            };
            sets.entry((k, o.role())).or_insert_with(Vec::new).push(i);
        } else {
            groups.push((first..=i).collect())
        }
        first = i + 1;
    }
    ensure!(
        first == rows.len(),
        "unfinished overlap in measurement selection"
    );
    if merge {
        groups = sets.into_values().collect()
    }
    let mut changed = 0usize;
    let mut omitted = 0usize;
    let mut output = Vec::new();
    let mut history = Vec::with_capacity(groups.len());
    for (k, group) in groups.iter().enumerate() {
        let i = *group.last().context("empty measurement group")?;
        let mut o = rows[i].clone();
        if merge {
            ensure!(
                group
                    .iter()
                    .all(|&j| rows[j].sig > 0. && rows[j].sig.is_finite()),
                "nonpositive measured uncertainty in a merging orbit at row {}",
                o.row
            );
            let (y, sd) = if s.merge >= 2 {
                conventional(rows, group)
            } else {
                let (y, sd, _) = xprep::av(rows, group);
                (y, sd)
            };
            o.i = y;
            o.sig = sd;
            o.h = if s.merge >= 2 {
                standard(&exp.ops, o.h, friedel)
            } else {
                canonical(&exp.ops, o.h, friedel)
            };
            o.batch = 0;
            o.fc2 = None;
            o.phase = None;
            o.row = k + 1;
            o.group = k + 1;
        } else if s.merge == 1 {
            o.h = standard(&exp.ops, o.h, false)
        }
        let mean = o.i;
        // No held-out intensity affects filtering, reweighting, or training.
        if let Some(t) = s.threshold
            && o.work()
            && o.i < 0.5 * t * o.sig
        {
            if t > 0. {
                o.status = "x".into();
                omitted += 1
            } else {
                o.i = 0.5 * t * o.sig;
                changed += 1
            }
        }
        history.push(SourceGroup {
            sources: group
                .iter()
                .map(|&j| Reading::from(&rows[j], off, exp.origins.get(j)))
                .collect(),
            mean,
            sigma: o.sig,
            used_intensity: o.i,
            role: o.role(),
        });
        if joint {
            for &j in &group[..group.len() - 1] {
                let mut part = rows[j].clone();
                part.i = o.i;
                part.sig = o.sig;
                part.status = o.status.clone();
                output.push(part)
            }
        }
        output.push(o)
    }
    ensure!(
        !output.is_empty() && output.iter().any(Obs::work),
        "no working reflection after measurement controls"
    );
    if !s.unmatched.is_empty() {
        r.note(format!(
            "{} OMIT instructions did not match a measured output index. Verify the setting.",
            s.unmatched.len()
        ));
    }
    if let Some(twin) = exp.twin_model.as_ref() {
        let mut d = crate::reflection::Data {
            rows: output,
            hklf: 4,
            ..Default::default()
        };
        twin.expand(&mut d, r)?;
        output = d.rows;
    }
    let treatment = json!({"datasets":std::iter::once(&exp.data.source).chain(&a.combine).collect::<Vec<_>>(),
        "unmatched_omit_indices":s.unmatched,"format":exp.data.format,"records":s.cards,"already_listed":s.inactive,"merge":merge,
        "merg_record":if a.shelx_reduction&&!s.inactive{Some(s.merge)}else{None},"friedel_merge":friedel,"threshold":s.threshold,
        "threshold_replaced":changed,"threshold_excluded":omitted,"explicitly_excluded_before_merge":s.excluded,
        "skipped_groups":skipped.len(),"generated_twin_components":generated,
        "reflection_import":exp.data.import,
        "input_rows":history.iter().map(|g|g.sources.len()).sum::<usize>()+skipped.iter().filter_map(|x|x["readings"].as_array().map(Vec::len)).sum::<usize>(),
        "output_groups":history.len(),"method":if s.merge>=2{"bounded intensity weights max(I,3sigma)/sigma^2, larger of propagated sigma and mean absolute deviation divided by sqrt(n-1)"}else if merge{"inverse variance with external dispersion"}else{"source groups"}});
    r.put("measurement_treatment", &treatment);
    Ok((
        output,
        Some(Trace {
            schema: "ariadne.measurement-history/1",
            treatment,
            skipped,
            groups: history,
        }),
    ))
}
