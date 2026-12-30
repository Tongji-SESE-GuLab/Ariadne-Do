//! Reconcile occurrences without allowing a repeated code to consume
//! the wrong site. The six scores are independent multiset comparisons.
//! Diagnostic pairings use an ordered index, never an all-by-all search.
use super::{Finding, Report, score};
use serde_json::{Value, json};
use std::{cmp::Ordering, collections::BTreeMap};

fn count_by<'a, K: Ord, F: Fn(&'a Finding) -> K>(
    a: &'a [Finding],
    b: &'a [Finding],
    key: F,
    objects_only: bool,
) -> Value {
    let mut map = BTreeMap::<K, usize>::new();
    let included = |x: &&Finding| !objects_only || !x.object.is_empty();
    let (mut x, mut y) = (0, 0);
    for f in b.iter().filter(included) {
        *map.entry(key(f)).or_default() += 1;
        y += 1
    }
    let mut tp = 0;
    for f in a.iter().filter(included) {
        x += 1;
        if let Some(n) = map.get_mut(&key(f))
            && *n > 0
        {
            tp += 1;
            *n -= 1
        }
    }
    score(tp, x - tp, y - tp)
}
#[derive(Clone, Copy)]
struct Rank(f64);
impl PartialEq for Rank {
    fn eq(&self, v: &Self) -> bool {
        self.cmp(v) == Ordering::Equal
    }
}
impl Eq for Rank {}
impl PartialOrd for Rank {
    fn partial_cmp(&self, v: &Self) -> Option<Ordering> {
        Some(self.cmp(v))
    }
}
impl Ord for Rank {
    fn cmp(&self, v: &Self) -> Ordering {
        self.0.total_cmp(&v.0)
    }
}

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Key<'a> {
    code: &'a str,
    kind: &'a str,
    level: char,
    object: &'a str,
    message: &'a str,
    details: &'a [String],
}
const STAGES: [&str; 6] = [
    "identical",
    "typed_object",
    "same_object",
    "typed",
    "severity",
    "code",
];
fn key(f: &Finding, pass: usize) -> Option<Key<'_>> {
    if pass == 2 && f.object.is_empty() {
        return None;
    }
    Some(Key {
        code: &f.code,
        kind: if matches!(pass, 0 | 1 | 3) {
            &f.kind
        } else {
            ""
        },
        level: if matches!(pass, 0 | 1 | 3 | 4) {
            f.level
        } else {
            ' '
        },
        object: if pass < 3 { &f.object } else { "" },
        message: if pass == 0 { &f.message } else { "" },
        details: if pass == 0 { &f.details } else { &[] },
    })
}
fn rank(f: &Finding) -> Rank {
    Rank(f.quantity.as_ref().map_or(f64::INFINITY, |q| q.value))
}

fn pair(a: &[Finding], b: &[Finding]) -> (Vec<Option<(usize, usize)>>, Vec<bool>) {
    let mut free = vec![true; b.len()];
    let mut paired = vec![None; a.len()];
    let mut left = a.len().min(b.len());
    for pass in 0..STAGES.len() {
        if left == 0 {
            break;
        }
        let mut index: BTreeMap<Key<'_>, BTreeMap<Rank, Vec<usize>>> = BTreeMap::new();
        for (j, f) in b.iter().enumerate().rev() {
            if free[j]
                && let Some(k) = key(f, pass)
            {
                index
                    .entry(k)
                    .or_default()
                    .entry(rank(f))
                    .or_default()
                    .push(j)
            }
        }
        for (i, f) in a.iter().enumerate() {
            if paired[i].is_some() {
                continue;
            }
            let Some(k) = key(f, pass) else { continue };
            let Some(bucket) = index.get_mut(&k) else {
                continue;
            };
            let target = rank(f);
            let below = bucket.range(..=target).next_back().map(|(n, _)| *n);
            let above = bucket.range(target..).next().map(|(n, _)| *n);
            let value = match (below, above) {
                (Some(lo), Some(hi)) => {
                    if target.0 - lo.0 < hi.0 - target.0 {
                        lo
                    } else {
                        hi
                    }
                }
                (Some(q), None) | (None, Some(q)) => q,
                _ => continue,
            };
            let ids = bucket.get_mut(&value).unwrap();
            let j = ids.pop().unwrap();
            if ids.is_empty() {
                bucket.remove(&value);
            }
            free[j] = false;
            paired[i] = Some((j, pass));
            left -= 1;
            if left == 0 {
                break;
            }
        }
    }
    (paired, free)
}
fn quantity(a: &Finding, b: &Finding) -> Option<Value> {
    if a.object != b.object {
        return None;
    }
    let (x, y) = (a.quantity.as_ref()?, b.quantity.as_ref()?);
    if x.metric != y.metric || x.unit != y.unit {
        return None;
    }
    let delta = x.value - y.value;
    let tolerance = x.half_step + y.half_step;
    let epsilon = 4. * f64::EPSILON * x.value.abs().max(y.value.abs()).max(1.);
    Some(
        json!({"metric":x.metric,"unit":x.unit,"actual":x.value,"reference":y.value,"difference":delta,
        "rounding_tolerance":tolerance,"within_rounding":delta.abs()<=tolerance+epsilon}),
    )
}
type Hkl = [i32; 3];
fn indices(f: &Finding) -> Vec<Hkl> {
    let v = &f.evidence;
    let rows = v["hkl"].as_array().or_else(|| v["reflections"].as_array());
    rows.into_iter()
        .flatten()
        .filter_map(|r| {
            let x = if r.is_object() { &r["hkl"] } else { r };
            Some([
                i32::try_from(x[0].as_i64()?).ok()?,
                i32::try_from(x[1].as_i64()?).ok()?,
                i32::try_from(x[2].as_i64()?).ok()?,
            ])
        })
        .collect()
}
fn group(a: &Report, b: &Report) -> Option<&'static crate::lattice::SpaceGroup> {
    let sg = |r: &Report| {
        r.info
            .get("space_group")
            .and_then(|s| crate::lattice::find_group(s))
    };
    match (sg(a), sg(b)) {
        (Some(x), Some(y)) if !crate::lattice::same_ops(&x.ops, &y.ops) => None,
        (Some(x), _) | (_, Some(x)) => Some(x),
        _ => None,
    }
}
fn histogram(list: &[Hkl], key: &impl Fn(Hkl) -> Hkl) -> BTreeMap<Hkl, usize> {
    let mut out = BTreeMap::new();
    for &h in list {
        *out.entry(key(h)).or_default() += 1
    }
    out
}
fn extra(p: &BTreeMap<Hkl, usize>, q: &BTreeMap<Hkl, usize>) -> Vec<Hkl> {
    p.iter()
        .flat_map(|(h, &n)| std::iter::repeat_n(*h, n.saturating_sub(*q.get(h).unwrap_or(&0))))
        .take(24)
        .collect()
}
fn reflections(a: &Finding, b: &Finding, sg: Option<&crate::lattice::SpaceGroup>) -> Option<Value> {
    if !matches!(
        a.code.as_str(),
        "PLAT910"
            | "PLAT911"
            | "PLAT912"
            | "PLAT913"
            | "PLAT918"
            | "PLAT919"
            | "PLAT933"
            | "PLAT934"
    ) {
        return None;
    }
    let (x, y) = (indices(a), indices(b));
    if x.is_empty() || y.is_empty() {
        return None;
    }
    // The four missing-reflection checks enumerate the merged Laue ASU.
    // An OMIT card refers to an individual signed observation, as do
    // unmerged outliers. Do not collapse these to Friedel orbits.
    let orbit = matches!(
        a.code.as_str(),
        "PLAT910" | "PLAT911" | "PLAT912" | "PLAT913"
    );
    let literal = |h| h;
    let overlap = |p: &BTreeMap<Hkl, usize>, q: &BTreeMap<Hkl, usize>| {
        p.iter()
            .map(|(h, &v)| v.min(*q.get(h).unwrap_or(&0)))
            .sum::<usize>()
    };
    let signed = overlap(&histogram(&x, &literal), &histogram(&y, &literal));
    let space = sg.filter(|_| {
        orbit
            && x.iter()
                .chain(&y)
                .flatten()
                .all(|i| i.unsigned_abs() < 1_000_000)
    });
    let to_key = |h| space.map_or(h, |g| crate::lattice::canonical(&g.ops, h, true));
    let (p, q) = (histogram(&x, &to_key), histogram(&y, &to_key));
    let exact = overlap(&p, &q);
    let complete = |f: &Finding, n: usize| {
        f.quantity
            .as_ref()
            .is_some_and(|v| v.unit == "count" && v.value == n as f64)
    };
    let (cx, cy) = (complete(a, x.len()), complete(b, y.len()));
    let (fp, miss) = (x.len() - exact, y.len() - exact);
    Some(
        json!({"scope":if space.is_some(){"Laue orbits, Friedel merged"}else{"literal signed indices"},
        "space_group":space.map(|g|g.hm.as_str()),"matches":exact,"literal_matches":signed,
        "actual_listed":x.len(),"reference_listed":y.len(),"actual_only":fp,"reference_only":miss,
        "complete_lists":cx&&cy,"actual_complete":cx,"reference_complete":cy,
        "confirmed_difference":cx&&miss>0||cy&&fp>0,"actual_only_examples":extra(&p,&q),
        "reference_only_examples":extra(&q,&p) }),
    )
}
fn entry(i: usize, f: &Finding, side: &str) -> Value {
    let mut row = json!({"code":f.code});
    row[side] = json!(i + 1);
    row[format!("{side}_level")] = json!(f.level);
    row[format!("{side}_type")] = json!(f.kind);
    row[format!("{side}_subject")] = json!(f.subject);
    row[format!("{side}_object")] = json!(f.object);
    row[format!("{side}_section")] = json!(if f.section.is_empty() {
        "structure"
    } else {
        &f.section
    });
    if let Some(line) = f.line {
        row[format!("{side}_line")] = json!(line)
    }
    row
}
pub fn compare(a: &Report, b: &Report) -> Value {
    let (actual, reference) = (a.findings.as_slice(), b.findings.as_slice());
    let (paired, free) = pair(actual, reference);
    let sg = group(a, b);
    let mut entries = Vec::with_capacity(actual.len());
    let (mut checked, mut agree, mut same_object, mut index_lists, mut differences) =
        (0, 0, 0, 0, 0);
    let mut severity = BTreeMap::new();
    for level in crate::report::LEVELS {
        let x = actual.iter().filter(|f| f.level == level).count();
        let y = reference.iter().filter(|f| f.level == level).count();
        severity.insert(level, json!({"actual":x,"reference":y}));
    }
    for (i, f) in actual.iter().enumerate() {
        let mut row = entry(i, f, "actual");
        if let Some((j, pass)) = paired[i] {
            let g = &reference[j];
            let mut diff = Vec::new();
            row.as_object_mut()
                .unwrap()
                .extend(entry(j, g, "reference").as_object().unwrap().clone());
            row["matched_by"] = json!(STAGES[pass]);
            if f.level != g.level {
                diff.push("level")
            }
            if f.kind != g.kind {
                diff.push("type")
            }
            if f.section != g.section {
                diff.push("section")
            }
            if let (Some(left), Some(right)) = (
                super::identity::descriptor(f),
                super::identity::descriptor(g),
            ) {
                if left != right {
                    diff.push("hand")
                }
                row["chirality"] = json!({"actual":left,"reference":right});
            }
            if f.subject != g.subject {
                diff.push("subject")
            }
            if f.object != g.object {
                diff.push("object")
            } else if !f.object.is_empty() {
                same_object += 1
            }
            if let Some(v) = quantity(f, g) {
                checked += 1;
                if v["within_rounding"] == true {
                    agree += 1
                } else {
                    diff.push("value")
                }
                row["quantity"] = v
            }
            if let Some(v) = reflections(f, g, sg) {
                index_lists += 1;
                if v["confirmed_difference"] == true {
                    diff.push("listed_hkl")
                } else if v["actual_only"] != 0 || v["reference_only"] != 0 {
                    diff.push("partial_list")
                }
                row["reflections"] = v
            }
            if diff
                .iter()
                .any(|x| !matches!(*x, "subject" | "partial_list"))
            {
                differences += 1
            }
            if f.message != g.message || f.details != g.details {
                diff.push("text")
            }
            row["changes"] = json!(diff)
        } else {
            row["changes"] = json!(["actual_only"]);
            differences += 1
        }
        row["review"] = json!(
            row["changes"]
                .as_array()
                .unwrap()
                .iter()
                .any(|x| !matches!(x.as_str(), Some("text" | "subject" | "partial_list")))
        );
        entries.push(row)
    }
    for (j, g) in reference.iter().enumerate() {
        if !free[j] {
            continue;
        }
        let mut row = entry(j, g, "reference");
        row["changes"] = json!(["reference_only"]);
        row["review"] = json!(true);
        entries.push(row);
        differences += 1;
    }
    json!({"actual_file":a.file,"reference_file":b.file,"actual_engine":a.info.get("engine"),"reference_engine":b.info.get("engine"),
        "code":count_by(actual,reference,|f|f.code.as_str(),false),
        "severity":count_by(actual,reference,|f|(&f.code,f.level),false),
        "typed":count_by(actual,reference,|f|(&f.code,&f.kind,f.level),false),
        "subject":count_by(actual,reference,|f|(&f.code,&f.kind,f.level,&f.subject),false),
        "object":count_by(actual,reference,|f|(&f.code,&f.kind,f.level,&f.object),false),
        "identified":count_by(actual,reference,|f|(&f.code,&f.kind,f.level,&f.object),true),
        "counts":severity,"same_object_pairs":same_object,"listed_hkl_pairs":index_lists,"differences":differences,
        "quantities":{"comparable":checked,"within_rounding":agree,"outside_rounding":checked-agree,
            "criterion":"difference no larger than sum of half-steps at displayed precision, exact counts"},
        "entries":entries})
}
