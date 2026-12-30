//! Numeric translation of active SHELX records. No command interpreter.
//! Preserve the source line, translation and unsupported records with the job.
use crate::{
    cif::{Block, number},
    formats,
    graph::Graph,
    hydrogen::Controls,
    lattice::*,
    model::Model,
    options::Args,
    report::Report,
};
use anyhow::{Context, Result, bail, ensure};
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet, HashSet};

fn flag(b: &mut Block, i: usize, key: &str, value: bool) -> Result<()> {
    let tag = format!("ariadne_atom_site_refine_{key}");
    *b.columns
        .get_mut(&tag)
        .and_then(|v| v.get_mut(i))
        .context("missing refinement flags")? = u8::from(value).to_string();
    Ok(())
}
type Aliases = BTreeMap<String, usize>;

/// Resolve editorial renumbering only for a unique element-preserving
/// bijection at the recorded fractional positions, up to lattice translation.
/// Never assign just the missing labels, since names may have been permuted.
fn atom_aliases(m: &Model, text: &str) -> Result<(Aliases, Vec<Value>)> {
    let Ok(mut parsed) = formats::input("embedded.res", text) else {
        return Ok(Default::default());
    };
    let Some(source) = parsed
        .pop()
        .and_then(|v| Model::make(&v, &mut Report::default()))
    else {
        return Ok(Default::default());
    };
    if source.atoms.len() != m.atoms.len()
        || source
            .c
            .p
            .iter()
            .zip(m.c.p)
            .any(|(x, y)| (*x - y).abs() > 0.01)
    {
        return Ok(Default::default());
    }
    if source.atoms.iter().all(|s| {
        m.atom_id(&s.label)
            .is_ok_and(|i| m.atoms[i].el == s.el && m.c.near(s.p - m.atoms[i].p, 0.03))
    }) {
        return Ok(Default::default());
    }
    let mut index = Aliases::new();
    let mut taken = HashSet::new();
    let mut changed = Vec::new();
    let bins = crate::graph::Bins::new(m, 0.03);
    for atom in &source.atoms {
        let mut matches = Vec::new();
        bins.neighbors(wrap(atom.p), |j| {
            let k = m.images[j].site;
            if m.origin[k] != j || m.atoms[k].el != atom.el {
                return;
            }
            if m.c.near(atom.p - m.atoms[k].p, 0.03) {
                matches.push(k)
            }
        });
        if matches.len() > 1 {
            matches.retain(|&k| m.atoms[k].label.eq_ignore_ascii_case(&atom.label));
        }
        let [id] = matches.as_slice() else {
            return Ok(Default::default());
        };
        let id = *id;
        if !taken.insert(id) {
            return Ok(Default::default());
        }
        index.insert(atom.label.to_lowercase(), id);
        if !m.atoms[id].label.eq_ignore_ascii_case(&atom.label) {
            changed.push(
                json!({"record_label":atom.label,"model_label":m.atoms[id].label,"element":atom.el,
                "difference_A":m.c.nearest(atom.p-m.atoms[id].p).2}),
            )
        }
    }
    ensure!(
        index.len() == m.atoms.len(),
        "ambiguous SHELX site correspondence"
    );
    if changed.is_empty() {
        return Ok(Default::default());
    }
    Ok((index, changed))
}
fn site(m: &Model, name: &str, residue: &str, aliases: &Aliases) -> Result<usize> {
    let find = |label: &str| {
        if aliases.is_empty() {
            m.atom_id(label)
        } else {
            aliases
                .get(&label.to_ascii_lowercase())
                .copied()
                .with_context(|| format!("unmatched SHELX site {label}"))
        }
    };
    if !residue.is_empty()
        && let Ok(i) = find(&format!("{name}_{residue}"))
    {
        return Ok(i);
    }
    find(name)
}
fn labels(
    m: &Model,
    names: &[&str],
    residue: &str,
    eq: &BTreeMap<String, String>,
    order: &[usize],
    aliases: &Aliases,
) -> Result<Vec<Value>> {
    let mut out = Vec::new();
    let mut it = names.iter();
    while let Some(text) = it.next() {
        if *text == ">" || *text == "<" {
            let a = m.atom_id(
                out.last()
                    .and_then(Value::as_str)
                    .context("range needs initial label")?,
            )?;
            let end = it.next().context("range needs final label")?;
            let b = if end.eq_ignore_ascii_case("LAST") {
                *order.last().context("empty range")?
            } else {
                site(m, end, residue, aliases)?
            };
            let i = order
                .iter()
                .position(|x| *x == a)
                .context("unknown initial record")?;
            let j = order
                .iter()
                .position(|x| *x == b)
                .context("unknown final record")?;
            ensure!(
                *text == ">" && i < j || *text == "<" && j < i,
                "incorrect atom range"
            );
            for k in 1..=i.abs_diff(j) {
                let idx = if j < i { i - k } else { i + k };
                if !m.atoms[order[idx]].h() || idx == j {
                    out.push(json!(m.atoms[order[idx]].label));
                }
            }
        } else if let Some(symbol) = text.strip_prefix('$') {
            let el = element(symbol, false).context("invalid element selector")?;
            out.extend(
                order
                    .iter()
                    .filter(|&&i| m.atoms[i].el == el)
                    .map(|&i| json!(m.atoms[i].label)),
            );
        } else if let Some((name, e)) = text.split_once("_$") {
            let i = site(m, name, residue, aliases)?;
            let op = eq.get(&format!("${e}")).context("undefined EQIV")?;
            out.push(json!({"label":m.atoms[i].label,"symop":op}));
        } else {
            let i = site(m, text, residue, aliases)?;
            out.push(json!(m.atoms[i].label))
        }
    }
    Ok(out)
}
fn image(m: &Model, i: usize, e: &crate::graph::Edge) -> Value {
    let at = &m.images[e.to];
    let sym = m.ops[at.op];
    let central = &m.images[m.origin[i]];
    let shift: H = std::array::from_fn(|k| at.shift[k] + e.s[k] - central.shift[k]);
    json!({"label":m.atoms[at.site].label,"symop":sym.xyz(),"translation":shift})
}
pub(crate) fn axis(m: &Model, g: &Graph, i: usize) -> Option<Value> {
    let mut list = g.adj[m.origin[i]].iter().filter(|e| !m.atom(e.to).h());
    let first = list.next()?;
    // Substitutional disorder can give a single geometric axis several
    // scattering labels. Do not discard the axis if those images coincide.
    list.all(|e| (e.delta - first.delta).norm() < 1e-6)
        .then(|| image(m, i, first))
}
fn neighbour_index(m: &Model, g: &Graph, i: usize) -> Vec<usize> {
    g.adj[m.origin[i]]
        .iter()
        .map(|e| m.images[e.to].site)
        .filter(|&j| !m.atoms[j].h())
        .collect()
}
fn connect(
    m: &Model,
    g: &Graph,
    kind: &str,
    selected: &[usize],
    args: &[f64],
    defs: [f64; 5],
) -> Result<Vec<Value>> {
    let mut result = vec![];
    let s = if selected.is_empty() {
        (0..m.atoms.len())
            .filter(|&i| !m.atoms[i].h())
            .collect::<Vec<_>>()
    } else {
        selected.to_vec()
    };
    let use_sites = s.iter().copied().collect::<HashSet<_>>();
    let first = args.first().copied().unwrap_or(match kind {
        "RIGU" => 0.004,
        "DELU" => defs[2],
        "ISOR" => 0.1,
        _ => defs[3],
    });
    let second = args
        .get(1)
        .copied()
        .unwrap_or(if matches!(kind, "SIMU" | "ISOR") {
            first * 2.
        } else {
            first
        });
    ensure!(
        first >= 0. && second >= 0. && args.len() <= 2 + usize::from(kind == "SIMU"),
        "invalid displacement-restraint parameters"
    );
    let terminal = |i| neighbour_index(m, g, i).len() <= 1;
    let max = args
        .get(2)
        .copied()
        .unwrap_or(if kind == "SIMU" { 2.0 } else { f64::INFINITY });
    if kind == "ISOR" {
        for i in s {
            let sigma = if terminal(i) { second } else { first };
            if sigma > 0. && m.atoms[i].aniso.is_some() {
                result.push(json!({"type":"adp_isotropy","atoms":[m.atoms[i].label],"sigma":sigma}))
            }
        }
    } else {
        if kind == "SIMU" {
            ensure!(
                max > 0. && max <= 10. && s.len() <= 5000,
                "invalid pair cutoff or too many explicit ADP pairs"
            );
            for (n, &i) in s.iter().enumerate() {
                for &j in &s[n + 1..] {
                    // SIMU can couple overlapping PART sites across the disorder.
                    if i != j && m.c.near(m.atoms[i].p - m.atoms[j].p, max) {
                        let sigma = if terminal(i) || terminal(j) {
                            second
                        } else {
                            first
                        };
                        if sigma > 0. {
                            result.push(json!({"type":"adp_similarity","atoms":[m.atoms[i].label,m.atoms[j].label],"sigma":sigma}))
                        }
                    }
                }
            }
        } else {
            let mut pairs = BTreeMap::new();
            // Follow real graph images through both hops. A crossing of a
            // cell edge or a screw axis changes the U tensor of the partner.
            for &i in &s {
                let root = m.origin[i];
                for e in &g.adj[root] {
                    let j = m.images[e.to].site;
                    if !use_sites.contains(&j) || m.atoms[j].h() {
                        continue;
                    }
                    if i < j || (i == j && (e.to != root || e.s > [0; 3])) {
                        pairs.insert((i, e.to, e.s), first);
                    }
                    for other in &g.adj[e.to] {
                        let k = m.images[other.to].site;
                        let shift = crate::graph::add(e.s, other.s);
                        if i > k
                            || i == k && other.to == root && shift <= [0; 3]
                            || m.atoms[k].h()
                            || !use_sites.contains(&k)
                            || m.atoms[i].exclusive(&m.atoms[k])
                        {
                            continue;
                        }
                        pairs.entry((i, other.to, shift)).or_insert(second);
                    }
                }
            }
            for ((i, to, s), sigma) in pairs {
                let j = m.images[to].site;
                if sigma <= 0. || m.atoms[i].aniso.is_none() || m.atoms[j].aniso.is_none() {
                    continue;
                }
                let e = crate::graph::Edge {
                    to,
                    s,
                    d: 0.,
                    delta: V::zeros(),
                };
                let target = image(m, i, &e);
                result.push(
                    json!({"type":if kind=="DELU"{"rigid_bond"}else{"enhanced_rigid_bond"},
                   "atoms":[m.atoms[i].label,target],"sigma":sigma}),
                );
            }
        }
    }
    Ok(result)
}
fn translate(
    m: &Model,
    g: &Graph,
    kind: &str,
    items: Vec<Value>,
    args: &[f64],
    defs: [f64; 5],
    result: &mut Controls,
) -> Result<()> {
    let explicit = || {
        items
            .iter()
            .map(|v| m.atom_id(v.as_str().context("this record requires labels")?))
            .collect::<Result<Vec<_>>>()
    };
    match kind {
        "EXYZ" | "EADP" => {
            ensure!(args.is_empty() && items.len() >= 2, "invalid {kind} group");
            explicit()?;
            result
                .constraints
                .push(json!({"type":if kind=="EADP"{"equal_adp"}else{"equal_xyz"},"atoms":items}))
        }
        "DFIX" | "DANG" | "SADI" => {
            let similar = kind == "SADI";
            let offset = usize::from(!similar);
            ensure!(
                (offset..=offset + 1).contains(&args.len())
                    && items.len() >= 2
                    && items.len() % 2 == 0,
                "invalid {kind} pairs or parameters"
            );
            let sigma = args.get(offset).copied().unwrap_or(if kind == "DANG" {
                2. * defs[0]
            } else {
                defs[0]
            });
            ensure!(sigma > 0., "invalid {kind} standard uncertainty");
            if similar {
                ensure!(items.len() >= 4, "SADI needs at least two pairs");
                result.restraints.push(json!({"type":"similar_distance","pairs":items.chunks_exact(2).collect::<Vec<_>>(),"sigma":sigma}))
            } else {
                ensure!(
                    args[0] > 0. && args[0] < 10.,
                    "distance target must be an explicit positive length"
                );
                for pair in items.chunks_exact(2) {
                    result.restraints.push(
                        json!({"type":"distance","atoms":pair,"target":args[0],"sigma":sigma}),
                    )
                }
            }
        }
        "FLAT" => {
            ensure!(args.len() <= 1 && items.len() >= 4, "invalid FLAT group");
            result.restraints.push(json!({"type":"planarity","atoms":items,"sigma":args.first().copied().unwrap_or(defs[1])}))
        }
        "DELU" | "ISOR" | "SIMU" | "RIGU" => {
            result
                .restraints
                .extend(connect(m, g, kind, &explicit()?, args, defs)?)
        }
        "CHIV" => {
            ensure!(
                args.len() <= 2 && !items.is_empty(),
                "invalid CHIV specification"
            );
            let target = args.first().copied().unwrap_or(0.);
            let sigma = args.get(1).copied().unwrap_or(defs[1]);
            ensure!(
                target == 0.,
                "specify signed chiral_volume order explicitly in restraints.json"
            );
            for i in explicit()? {
                let mut atoms = vec![json!(m.atoms[i].label)];
                atoms.extend(
                    g.adj[m.origin[i]]
                        .iter()
                        .filter(|e| !m.atom(e.to).h())
                        .map(|e| image(m, i, e)),
                );
                ensure!(
                    atoms.len() == 4,
                    "CHIV needs three distinct heavy neighbours"
                );
                result.restraints.push(
                    json!({"type":"chiral_volume","atoms":atoms,"target":target,"sigma":sigma}),
                );
            }
        }
        _ => bail!("unhandled record"),
    }
    Ok(())
}
// For a repeated residue, compare the same 1-2 and 1-3 heavy-atom
// distances. Preserve the supplied atom order including ranges and labels.
fn same(
    m: &Model,
    g: &Graph,
    lists: Vec<Vec<Value>>,
    args: &[f64],
    defs: [f64; 5],
    ctl: &mut Controls,
) -> Result<()> {
    ensure!(
        args.len() <= 2 && args.iter().all(|v| *v >= 0.),
        "invalid SAME deviations"
    );
    let groups = lists
        .into_iter()
        .map(|v| {
            let mut ids = vec![];
            for item in v {
                let i = m.atom_id(item.as_str().context("SAME expects direct site labels")?)?;
                if !m.atoms[i].h() {
                    ids.push(i)
                }
            }
            Ok(ids)
        })
        .collect::<Result<Vec<_>>>()?;
    ensure!(
        groups.len() >= 2
            && groups[0].len() >= 2
            && groups.iter().all(|v| v.len() == groups[0].len()),
        "SAME needs matching heavy-atom lists"
    );
    let mut pairs = BTreeMap::new();
    for list in &groups {
        let index = list
            .iter()
            .enumerate()
            .map(|(k, &i)| (i, k))
            .collect::<BTreeMap<_, _>>();
        ensure!(index.len() == list.len(), "repeated atom in SAME");
        for (k, &i) in list.iter().enumerate() {
            let neighbours = neighbour_index(m, g, i)
                .into_iter()
                .filter_map(|j| index.get(&j).copied())
                .filter(|j| *j != k)
                .collect::<BTreeSet<_>>();
            for &j in &neighbours {
                pairs.insert((k.min(j), k.max(j)), 0usize);
                for &l in &neighbours {
                    if j < l {
                        pairs.entry((j, l)).or_insert(1);
                    }
                }
            }
        }
    }
    ensure!(!pairs.is_empty(), "SAME group contains no bonds");
    for ((k, l), sep) in pairs {
        if args.get(sep) == Some(&0.) {
            continue;
        }
        let distances = groups
            .iter()
            .map(|v| [&m.atoms[v[k]].label, &m.atoms[v[l]].label])
            .collect::<Vec<_>>();
        ctl.restraints.push(json!({"type":"similar_distance","pairs":distances,"sigma":args.get(sep).copied().unwrap_or(defs[0]*(sep+1)as f64)}));
    }
    Ok(())
}

fn residue_id(fields: &[&str]) -> String {
    fields
        .iter()
        .find(|x| x.parse::<i32>().is_ok() && **x != "0")
        .copied()
        .unwrap_or_default()
        .into()
}

pub(crate) fn translate_model(
    b: &mut Block,
    input: &Block,
    a: &Args,
    r: &mut Report,
) -> Result<Controls> {
    let m = Model::make(b, &mut Report::default()).context("missing model for SHELX controls")?;
    let g = Graph::configured(&m, b, a, r)?;
    let text = input.embedded("res");
    ensure!(
        !text.is_empty(),
        "supply a .res, .ins or CIF containing _shelx_res_file"
    );
    let rows = formats::records(text);
    let (aliases, relabelled) = atom_aliases(&m, text)?;
    if !relabelled.is_empty() {
        r.count("relabelled_sites", relabelled.len());
        r.note(format!(
            "Matched {} renumbered sites by element and coordinates. See shelx-translation.json.",
            relabelled.len()
        ))
    }
    let base = input
        .value_lines
        .get("shelx_res_file")
        .copied()
        .unwrap_or(1)
        - 1;
    let mut eq = BTreeMap::new();
    let mut order = vec![];
    let mut part = None;
    let mut res = String::new();
    let mut atom_at = BTreeMap::new();
    let mut fvar = Vec::new();
    let mut used = BTreeSet::new();
    let mut classes = BTreeMap::<String, Vec<String>>::new();
    let mut members = BTreeMap::<String, Vec<usize>>::new();
    let mut log = vec![];
    let mut review = vec![];
    let mut ctl = Controls::default();
    let mut occ = BTreeMap::<usize, Vec<(usize, f64)>>::new();
    for (line, body) in &rows {
        let mut iter = body.split_whitespace();
        let key = iter.next().unwrap();
        let fields = iter.collect::<Vec<_>>();
        match key.to_ascii_uppercase().as_str() {
            "FVAR" => fvar.extend(fields.iter().map(|s| number(s))),
            "PART" => {
                part = fields
                    .get(1)
                    .map(|s| number(s))
                    .filter(|&s| s != 0. && s.is_finite());
            }
            "RESI" | "RESD" => {
                res = residue_id(&fields);
                if !res.is_empty()
                    && let Some(class) = fields.iter().find(|s| s.parse::<i32>().is_err())
                {
                    let group = classes.entry(class.to_ascii_uppercase()).or_default();
                    if !group.contains(&res) {
                        group.push(res.clone())
                    }
                }
            }
            "EQIV" if fields.len() >= 2 => {
                eq.insert(fields[0].to_owned(), fields[1..].join(""));
            }
            _ => {
                if fields.len() < 6
                    || fields[0].parse::<usize>().is_err()
                    || fields[1..6].iter().any(|s| !number(s).is_finite())
                {
                    continue;
                }
                let Ok(i) = site(&m, key, &res, &aliases) else {
                    continue;
                };
                ensure!(used.insert(i), "ambiguous atom record {key}");
                order.push(i);
                members.entry(res.clone()).or_default().push(i);
                atom_at.insert(*line, i);
                let raw = part.unwrap_or_else(|| number(fields[4]));
                let f = (raw.abs() / 10.).floor() as usize;
                if f >= 2 {
                    let factor =
                        (raw.abs() - 10. * f as f64) * m.ops.len() as f64 / m.atoms[i].mult as f64;
                    occ.entry(f).or_default().push((i, factor.copysign(raw)));
                } else if f == 0 {
                    flag(b, i, "occupancy", true)?
                }
            }
        }
    }
    ensure!(
        order.len() == m.atoms.len(),
        "SHELX site labels and input model differ, {} of {} matched",
        order.len(),
        m.atoms.len()
    );
    for (f, group) in occ {
        let x = *fvar
            .get(f - 1)
            .with_context(|| format!("missing FVAR {f}"))?;
        let mut atoms = vec![];
        let mut factors = vec![];
        for (i, coef) in group {
            flag(b, i, "occupancy", true)?;
            atoms.push(&m.atoms[i].label);
            factors.push(coef)
        }
        ctl.constraints.push(
            json!({"type":"occupancy_variable","atoms":atoms,"fraction":x,"factors":factors}),
        );
        log.push(json!({"record":"FVAR","index":f,"atoms":atoms,"fraction":x}));
    }
    let mut defs = [0.02, 0.1, 0.01, 0.04, 1.];
    let mut afix = 0i32;
    let mut parent: Option<usize> = None;
    let mut linked = BTreeMap::<(usize, i32, String), Vec<usize>>::new();
    let mut rigid = Vec::<(bool, Vec<usize>)>::new();
    let mut in_body = false;
    res.clear();
    for (line, body) in &rows {
        let row = base + line;
        let mut iter = body.split_whitespace();
        let head = iter.next().unwrap().to_uppercase();
        let fields = iter.collect::<Vec<_>>();
        let record = head.split('_').next().unwrap();
        if let Some(&i) = atom_at.get(line) {
            let atom = &m.atoms[i];
            let xyz = fields[1..4]
                .iter()
                .map(|f| number(f).abs() < 10.)
                .collect::<Vec<_>>();
            if xyz.iter().all(|x| !*x) {
                flag(b, i, "xyz", false)?
            } else if !xyz.iter().all(|x| *x) {
                review
                    .push(json!({"line":row,"record":"partial coordinate flags","atom":atom.label}))
            }
            let mode = afix % 10;
            if mode == 1 {
                flag(b, i, "xyz", false)?
            }
            if mode == 1 || mode == 2 {
                flag(b, i, "u", false)?;
                flag(b, i, "occupancy", false)?
            }
            if in_body && matches!(mode, 5 | 6 | 9) {
                rigid
                    .last_mut()
                    .context("AFIX continuation without rigid body")?
                    .1
                    .push(i);
            }
            let u = number(fields[5]);
            if atom.h() {
                let fixed = matches!(mode, 1 | 2);
                let free_coord = mode != 1;
                let mode = if matches!(mode, 3 | 4 | 7 | 8) {
                    mode
                } else {
                    0
                };
                flag(
                    b,
                    i,
                    "xyz",
                    free_coord && (mode != 0 || xyz.iter().any(|x| *x)),
                )?;
                flag(b, i, "u", !fixed && u.abs() < 10.)?;
                if mode != 0 || !fixed && u < -0.5 && u > -10. {
                    let j = parent.context("missing hydrogen pivot")?;
                    if !m.c.near(atom.p - m.atoms[j].p, 1.55) {
                        ensure!(
                            mode == 0,
                            "riding hydrogen {} is not bonded to the preceding pivot {}",
                            atom.label,
                            m.atoms[j].label
                        );
                        review.push(json!({"line":row,"atom":atom.label,"u_parent":m.atoms[j].label,"reason":"negative U multiplier tied to a non-bonded preceding site as recorded"}));
                    }
                    let factor = if u < -0.5 && u > -10. { -u } else { 0. };
                    linked
                        .entry((j, mode, factor.to_string()))
                        .or_default()
                        .push(i);
                }
            } else {
                if u >= 10. && fields[5..].iter().take(6).all(|v| number(v).abs() >= 10.) {
                    flag(b, i, "u", false)?
                }
                parent = Some(i);
            }
            continue;
        }
        match record{
            "AFIX"=>{
                afix=fields.first().and_then(|v|v.parse::<i32>().ok()).unwrap_or(-1);
                if afix>0&&matches!(afix%10,6|9){in_body=true;rigid.push((afix%10==9,vec![]))}
                else if afix%10<=2{in_body=false}
                if afix<0||afix%10==5&&!in_body{review.push(json!({"line":row,"record":body,"reason":"invalid rigid group continuation"}))}
                if fields.len()>1&&fields[1..].iter().any(|v|number(v)!=0.){review.push(json!({"line":row,"record":body,"reason":"using supplied site distances, occupations and U values"}))}
            }
            "RESI"|"RESD"=>res=residue_id(&fields),
            "DEFS"=>{
                ensure!(fields.len()<=5,"too many DEFS fields");
                for (d,v)in defs.iter_mut().zip(&fields){
                    let z=number(v);ensure!(z>0.&&z.is_finite(),"invalid DEFS");
                    *d=z;
                }
                if defs[4]!=1.{review.push(json!({"line":row,"record":body,"reason":"native occupancy upper bound remains one"}));}
                log.push(json!({"line":row,"record":body,"esd":defs}));
            }
            "SAME"|"DFIX"|"DANG"|"SADI"|"FLAT"|"EXYZ"|"EADP"|"ISOR"|"DELU"|"SIMU"|"RIGU"|"CHIV"=>{
                let n=fields.iter().take_while(|s|number(s).is_finite()).count();
                let values=fields[..n].iter().map(|s|number(s)).collect::<Vec<_>>();
                let residue=head.split_once('_').map_or(res.as_str(),|(_,s)|s);
                let ids=if let Some(class)=classes.get(residue){class.clone()}else if residue=="*"{
                    members.keys().filter(|id|!id.is_empty()).cloned().collect()
                }else{vec![residue.to_string()]};
                ensure!(!ids.is_empty(),"line {row} {body}: empty residue selection");
                let (before,exact)=(ctl.restraints.len(),ctl.constraints.len());
                let mut same_groups=Vec::new();
                for id in ids{
                    let subset=if !id.is_empty(){members.get(&id).with_context(||format!("line {row}: unknown residue class or number {id}"))?}else{&order};
                    let targets=if n==fields.len()&&!id.is_empty(){subset.iter().map(|&i|json!(m.atoms[i].label)).collect()}
                    else{labels(&m,&fields[n..],&id,&eq,subset,&aliases).with_context(||format!("line {row} {body}"))?};
                    if record=="SAME"{same_groups.push(targets)}
                    else{translate(&m,&g,record,targets,&values,defs,&mut ctl).with_context(||format!("line {row} {body}"))?}
                }
                if record=="SAME"{
                    if same_groups.len()==1{
                        let count=same_groups[0].iter().filter_map(|v|m.atom_id(v.as_str()?).ok()).filter(|&i|!m.atoms[i].h()).count();
                        let reference=atom_at.range((line+1)..).map(|(_,&i)|i).filter(|&i|!m.atoms[i].h()).take(count).map(|i|json!(m.atoms[i].label)).collect();
                        ensure!(same_groups[0]!=reference,"SAME matches its own reference");
                        same_groups.insert(0,reference);
                    }
                    same(&m,&g,same_groups,&values,defs,&mut ctl).with_context(||format!("line {row} {body}"))?;
                }
                log.push(json!({"line":row,"record":body,"restraints":ctl.restraints.len()-before,"constraints":ctl.constraints.len()-exact}));
            }
            "SHEL"|"OMIT"|"MERG"=>{
                if record=="OMIT"&&fields.first().is_some_and(|v|!number(v).is_finite()){
                    review.push(json!({"line":row,"record":body,"reason":"atom omission for maps requires explicit selection"}));
                }else if !a.shelx_reduction&&(record=="MERG"||record=="OMIT"&&fields.len()<3){
                    review.push(json!({"line":row,"record":body,"reason":"source intensities retained, select shelx_reduction for MERG or a significance threshold"}));
                }else{log.push(json!({"line":row,"record":body,"effect":"measurement_treatment"}))}
            }
            "HFIX"|"SUMP"|"BUMP"|"NCSY"|"BLOC"|"FREE"|"BIND"|"ANIS"|"TWST"|"FRAG"=>{
                review.push(json!({"line":row,"record":body,"reason":"not applied by control translation"}));
            }
            "ABIN"=>log.push(json!({"line":row,"record":body,"effect":"partial complex structure factors"})),
            "TWIN" if r.data.contains_key("twin_model")=>log.push(json!({"line":row,"record":body,"effect":"full-overlap twin model","law_source":r.data["twin_model"]["source"]})),
            "TWIN" if a.twin_law.is_none()=>review.push(json!({"line":row,"record":body,"reason":"use twin_law=reported with fully overlapped HKLF4"})),
            "WGHT" if a.joint_weights.is_none()=>review.push(json!({"line":row,"record":body,"reason":"use joint_weights=reported to select this weighting"})),
            _=>{}
        }
    }
    for (variable, indices) in rigid {
        ensure!(
            indices.len() >= 3,
            "a rigid AFIX group needs at least three atoms"
        );
        let body = json!({"type":"rigid_body","refine_size":variable,"atoms":indices.iter().map(|&i|&m.atoms[i].label).collect::<Vec<_>>()});
        log.push(body.clone());
        ctl.constraints.push(body);
    }
    for ((j, mode, f), children) in linked {
        let mut labels = vec![m.atoms[j].label.clone()];
        labels.extend(children.iter().map(|&i| m.atoms[i].label.clone()));
        let factor = f.parse::<f64>()?;
        let mut record = if matches!(mode, 7 | 8) {
            json!({"type":if factor>0.{"rotor"}else{"rotor_xyz"},"atoms":labels,"axis":axis(&m,&g,j).with_context(||format!("could not identify the rotation axis at {}",labels[0]))?})
        } else {
            json!({"type":if mode==0{"uiso_ratio"}else if factor>0.{"riding"}else{"riding_xyz"},"atoms":labels})
        };
        if matches!(mode, 4 | 8) {
            record["refine_distance"] = json!(true)
        }
        if factor > 0. {
            record["factor"] = json!(factor)
        }
        log.push(record.clone());
        ctl.constraints.push(record)
    }
    r.count("shelx_control_review_count", review.len());
    r.put("shelx_translation",json!({"schema":"ariadne.shelx-controls/1","matched_sites":order.len(),"renamed_sites":relabelled,"translated":log,"review":review,"constraint_count":ctl.constraints.len(),"restraint_count":ctl.restraints.len()}));
    Ok(ctl)
}

/// Active EXTI or SWAT starts apply to the input observations. SHELXL
/// LIST files already have the empirical attenuation divided out.
pub(crate) fn response(
    ctl: &mut Controls,
    source: Option<&Block>,
    a: &Args,
    format: &str,
    r: &mut Report,
) -> Result<()> {
    let explicit = a
        .extinction
        .as_ref()
        .map(|s| ("extinction", s.as_str()))
        .or_else(|| a.swat.as_ref().map(|s| ("swat", s.as_str())));
    let mut archived = None;
    let mut records = Vec::new();
    if let Some(b) = source {
        if b.has("ariadne_refinement_response") {
            archived = Some(serde_json::from_str::<Value>(
                b.get("ariadne_refinement_response"),
            )?)
        }
        for (n, line) in formats::records(b.embedded("res")) {
            let mut it = line.split_whitespace();
            let kind = match it.next().unwrap_or("").to_ascii_uppercase().as_str() {
                "EXTI" => "extinction",
                "SWAT" => "swat",
                _ => continue,
            };
            records.push((
                kind,
                it.map(number).collect::<Vec<_>>(),
                b.value_lines.get("shelx_res_file").map_or(n, |k| k + n - 1),
            ));
        }
    }
    let listed = matches!(format, "LIST4" | "LIST5" | "LIST6" | "LIST8");
    if explicit.is_some_and(|(_, s)| s == "none") || explicit.is_none() && listed {
        if a.shelx_controls && !records.is_empty() || archived.is_some() || explicit.is_some() {
            let detail = json!({"applied":false,"input":format,"reason":if explicit.is_some(){"explicitly disabled"}else{"SHELXL LIST observations already on the corrected scale"}});
            if let Some(log) = r.data.get_mut("shelx_translation") {
                log["intensity_correction"] = detail.clone()
            }
            r.put("intensity_correction", detail);
        }
        return Ok(());
    }
    let historical = |kind: &str| -> Result<(Vec<f64>, String)> {
        if let Some(ref data) = archived
            && data["type"] == kind
        {
            return Ok((
                serde_json::from_value(data["values"].clone())?,
                "fitted model".to_owned(),
            ));
        }
        if let [(key, values, n)] = records.as_slice()
            && *key == kind
        {
            return Ok((values.clone(), format!("active record at line {n}")));
        }
        if kind == "extinction"
            && records.is_empty()
            && let Some(b) = source
        {
            let x = b.num("refine_ls_extinction_coef");
            let method = b.get("refine_ls_extinction_method").to_ascii_lowercase();
            if x.is_finite() && method.contains("shelx") {
                return Ok((vec![x], "_refine_ls_extinction_coef".to_owned()));
            }
        }
        bail!("no unambiguous {kind} parameter in model")
    };
    let (kind, values, refine, origin) = if let Some((k, text)) = explicit {
        let value = text.strip_prefix("fixed=").unwrap_or(text);
        let (v, why) = match value {
            "fit" => (vec![], "default start".into()),
            "reported" => historical(k)?,
            _ => (
                value
                    .split(',')
                    .map(|x| x.trim().parse::<f64>())
                    .collect::<Result<Vec<_>, _>>()?,
                "explicit controls".into(),
            ),
        };
        (k, v, !text.starts_with("fixed="), why)
    } else if let Some(data) = &archived {
        let kind = match data["type"].as_str() {
            Some("extinction") => "extinction",
            Some("swat") => "swat",
            _ => bail!("unknown embedded response"),
        };
        let (v, why) = historical(kind)?;
        (
            kind,
            v,
            data["refine"]
                .as_bool()
                .context("missing response selection")?,
            why,
        )
    } else if a.shelx_controls && !records.is_empty() {
        ensure!(records.len() == 1, "conflicting EXTI or SWAT records");
        let k = records[0].0;
        let (v, why) = historical(k)?;
        (k, v, true, why)
    } else {
        return Ok(());
    };
    let initial = if kind == "extinction" {
        let x = values.first().copied().unwrap_or(0.);
        ensure!(
            values.len() <= 1 && x.is_finite() && x >= 0.,
            "invalid EXTI starting coefficient"
        );
        json!(x)
    } else {
        let g = values.first().copied().unwrap_or(0.35);
        let u = values.get(1).copied().unwrap_or(2.);
        ensure!(
            values.len() <= 2 && (0.0..1.).contains(&g) && u > 0. && u.is_finite(),
            "invalid SWAT starting parameters"
        );
        json!([g, u])
    };
    if listed {
        r.note("Explicit correction selected for an already processed LIST dataset. Check its attenuation scale.")
    }
    let detail = json!({"applied":true,"type":kind,"start":initial,"refine":refine,"source":origin,"input":format});
    if let Some(log) = r.data.get_mut("shelx_translation") {
        log["intensity_correction"] = detail.clone()
    }
    r.put("intensity_correction", detail);
    ctl.response = Some((kind, initial, refine));
    Ok(())
}

pub(crate) fn solvent(
    clean: &mut Block,
    input: Option<&Block>,
    a: &Args,
    obs: &[crate::reflection::Obs],
    r: &mut Report,
) -> Result<()> {
    let empty = Block::default();
    let original = input.unwrap_or(&empty);
    if a.solvent_factors.is_none()
        && a.solvent_fit.is_none()
        && !a.shelx_controls
        && !original.has("ariadne_abin_scale")
    {
        return Ok(());
    }
    let (mut terms, active) = crate::diffraction::SolventTerms::controls(original)?;
    if !active && a.solvent_factors.is_none() && a.solvent_fit.is_none() {
        return Ok(());
    }
    let content = if let Some(path) = &a.solvent_factors {
        crate::files::read(path)?
    } else {
        original.embedded("fab").to_string()
    };
    ensure!(
        !content.trim().is_empty(),
        "ABIN requires an embedded table or --solvent-factors file.fab in the model setting"
    );
    if let Some(mode) = a.solvent_fit.as_deref() {
        terms.fitted = match mode {
            "scale" => 1,
            "scale-u" => 2,
            _ => 0,
        }
    }
    if original.has("shelx_res_file") && terms.fitted > 0 {
        let active = crate::formats::records(original.embedded("res"));
        let selectors = active
            .iter()
            .find_map(|(_, line)| {
                let mut x = line.split_whitespace();
                x.next()?.eq_ignore_ascii_case("ABIN").then(|| {
                    x.flat_map(str::parse::<i32>)
                        .map(i32::unsigned_abs)
                        .collect::<Vec<_>>()
                })
            })
            .unwrap_or_default();
        for (_, line) in &active {
            let mut f = line.split_whitespace();
            let key = f.next().unwrap_or("").to_ascii_uppercase();
            let v = f.collect::<Vec<_>>();
            let sof = if key == "PART" {
                v.get(1)
            } else if v.len() >= 6
                && v[0].parse::<usize>().is_ok()
                && v[1..6].iter().all(|s| number(s).is_finite())
                && !matches!(
                    key.as_str(),
                    "FVAR" | "CELL" | "ZERR" | "TWIN" | "UNIT" | "HKLF" | "REM" | "TITL" | "WGHT"
                )
            {
                v.get(4)
            } else {
                None
            };
            if let Some(s) = sof {
                let index = (number(s).abs() / 10.) as u32;
                ensure!(
                    index < 2 || !selectors.contains(&index),
                    "ABIN also shares occupancy variable {index}. Fix the partial-factor scale for a separate refinement."
                );
            }
        }
    }
    clean.set(
        "shelx_fab_file",
        content.replace("\r\n", "\n").replace('\r', "\n"),
    );
    crate::validation::refresh_embedded(clean, "fab");
    terms.store(clean);
    let info = json!({"source":a.solvent_factors.as_deref().unwrap_or("embedded FAB"),"scale":terms.scale,
        "U_A2":terms.displacement,"friedel":terms.friedel,"free_parameters":terms.fitted,
        "protected_observations_present":obs.iter().any(|o|!o.work())});
    if let Some(log) = r.data.get_mut("shelx_translation") {
        log["solvent_factors"] = info.clone()
    }
    r.put("solvent_factors", info);
    Ok(())
}
