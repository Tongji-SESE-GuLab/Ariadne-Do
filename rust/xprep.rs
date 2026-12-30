//! Reflection preparation. Signed intensities are kept through averaging.
//! HKLF5 rows are contributions and never enter independent-observation sums.
pub(crate) mod diagnostics;
pub(crate) mod series;
use crate::{
    cif::{Block, number},
    diffraction::enumerate,
    files,
    lattice::*,
    model::formula,
    options::Args,
    reduction,
    reflection::{Data, Obs, check_pair, hkl_text},
    report::Report,
};
use anyhow::{Context, Result, ensure};
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

#[derive(Default, Clone)]
pub struct Metadata {
    pub p: Option<[f64; 6]>,
    pub sg: Option<String>,
    pub wl: Option<f64>,
    pub sum: Option<String>,
    pub z: Option<f64>,
    pub hklf: Option<u8>,
    pub ops: Option<Vec<Op>>,
    pub basis: Option<M>,
    pub hkl_scale: Option<f64>,
}
fn parse_doubles(s: &str) -> Vec<f64> {
    s.split([',', ' ', ';', '\t'])
        .filter(|s| !s.is_empty())
        .map(number)
        .collect()
}
impl Metadata {
    pub fn update(&mut self, b: &Block) {
        let p = CELL_TAGS.map(|k| b.num(k));
        if p.iter().all(|x| x.is_finite()) {
            self.p = Some(p)
        }
        let sg = b.first(&[
            "space_group_name_h-m_alt",
            "symmetry_space_group_name_h-m",
            "space_group_name_h-m_ref",
            "space_group_it_number",
            "symmetry_int_tables_number",
        ]);
        if !sg.is_empty() {
            self.sg = Some(sg.into())
        }
        for k in [
            "space_group_symop_operation_xyz",
            "symmetry_equiv_pos_as_xyz",
        ] {
            if b.has(k) {
                if let Ok(v) = b
                    .col(k)
                    .iter()
                    .map(|x| Op::parse(x))
                    .collect::<Result<Vec<_>>>()
                {
                    self.ops = Some(v)
                }
                break;
            }
        }
        if let Some(g) = self.ops.as_deref().and_then(identify) {
            self.sg = Some(g.hm.clone())
        }
        if b.num("diffrn_radiation_wavelength") > 0. {
            self.wl = Some(b.num("diffrn_radiation_wavelength"))
        }
        if !b.get("chemical_formula_sum").is_empty() {
            self.sum = Some(b.get("chemical_formula_sum").into())
        }
        if b.num("cell_formula_units_z") > 0. {
            self.z = Some(b.num("cell_formula_units_z"))
        }
        if let Some(n) = b.embedded("res").lines().find_map(|l| {
            let mut w = l.split_whitespace();
            if w.next()?.eq_ignore_ascii_case("HKLF") {
                w.next()?.parse().ok()
            } else {
                None
            }
        }) {
            self.hklf = Some(n)
        }
    }
    pub fn load(path: &str) -> Result<Self> {
        let mut v = Self::default();
        let s = files::read(path)?;
        if s.trim_start().starts_with('{') {
            let x: Value = serde_json::from_str(&s)?;
            if x["cell"].is_object() && x["atoms"].is_array() {
                v.update(&crate::xl::input(path, &s)?);
                return Ok(v);
            }
            if let Some(cell) = x.get("cell") {
                v.p = Some(serde_json::from_value(cell.clone())?)
            }
            v.sg = x
                .get("sg")
                .or_else(|| x.get("space_group"))
                .and_then(Value::as_str)
                .map(str::to_string);
            v.sum = x["formula"].as_str().map(str::to_string);
            v.z = x["Z"].as_f64().or(x["z"].as_f64());
            v.wl = x["wavelength"].as_f64();
            if let Some(n) = x["hklf"].as_u64() {
                ensure!(matches!(n, 4 | 5), "invalid hklf in metadata");
                v.hklf = Some(n as u8)
            }
            if let Some(items) = x["symmetry_operations"].as_array() {
                let ops = items
                    .iter()
                    .map(|x| Op::parse(x.as_str().context("invalid symmetry operation")?))
                    .collect::<Result<Vec<_>>>()?;
                ensure!(
                    !ops.is_empty() && ops.len() <= 384 && same_ops(&ops, &closure(&ops)?),
                    "invalid symmetry metadata"
                );
                v.ops = Some(ops)
            }
            if let Some(s) = x.get("hkl_scale") {
                let f = s.as_f64().context("expected numeric hkl_scale")?;
                ensure!(f > 0. && f.is_finite(), "invalid hkl_scale");
                v.hkl_scale = Some(f)
            }
            if let Some(m) = x.get("basis") {
                let raw: [[f64; 3]; 3] = serde_json::from_value(m.clone())?;
                v.basis = Some(M::from_fn(|i, j| raw[i][j]))
            }
        } else if matches!(files::extension(path).as_str(), "res" | "ins" | "spf") {
            let block = crate::formats::input(path, &s)?.remove(0);
            v.update(&block);
            if let Some((n, h, k)) = crate::basis::shelx_card(&block)? {
                v.basis = Some(h);
                v.hkl_scale = Some(k);
                v.hklf = Some(n)
            }
        } else if s
            .lines()
            .any(|l| l.to_ascii_lowercase().starts_with("data_"))
        {
            let doc = crate::cif::parse(&s)?;
            let mut it = doc.iter().filter(|b| b.has("cell_length_a"));
            let b = it.next().context("metadata lacks a cell")?;
            v.update(b);
            if let Some((n, h, k)) = crate::basis::shelx_card(b)? {
                v.basis = Some(h);
                v.hkl_scale = Some(k);
                v.hklf = Some(n)
            }
            ensure!(it.next().is_none(), "ambiguous metadata CIF");
        } else {
            for l in s.lines() {
                let mut it = l.split_whitespace();
                let Some(k) = it.next() else { continue };
                let value = it.collect::<Vec<_>>().join(" ");
                let a = parse_doubles(&value);
                match k.to_ascii_uppercase().as_str() {
                    "CELL" if a.len() >= 6 => {
                        let shelx =
                            matches!(files::extension(path).as_str(), "ins" | "res" | "spf");
                        let i = if shelx && a.len() >= 7 {
                            v.wl = Some(a[0]);
                            1
                        } else {
                            0
                        };
                        v.p = Some(a[i..i + 6].try_into().unwrap())
                    }
                    "SPGR" | "SPACEGROUP" | "SG" => v.sg = Some(value),
                    "CHEM" | "FORMULA" => v.sum = Some(value),
                    "SOURCE" => v.wl = a.into_iter().find(|x| *x > 0. && *x < 5.),
                    "WAVELENGTH" | "WAVE" => v.wl = a.first().copied(),
                    "ZERR" | "Z" => v.z = a.first().copied(),
                    _ => {}
                }
            }
        }
        Ok(v)
    }
    pub fn overrides(&mut self, a: &Args) -> Result<()> {
        if let Some(s) = &a.cell {
            self.p = Some(
                parse_doubles(s)
                    .try_into()
                    .map_err(|_| anyhow::anyhow!("--cell requires six numbers"))?,
            )
        }
        if let Some(s) = &a.sg {
            self.sg = Some(s.clone());
            self.ops = None
        }
        if let Some(z) = a.z {
            self.z = Some(z)
        }
        if let Some(w) = a.wavelength {
            self.wl = Some(w)
        }
        if let Some(f) = &a.formula {
            self.sum = Some(f.clone())
        }
        if a.hklf.is_some() {
            self.hklf = a.hklf
        }
        Ok(())
    }
    pub fn json(&self) -> Value {
        json!({"cell":self.p,"sg":self.sg,"formula":self.sum,"Z":self.z,"wavelength":self.wl,"hklf":self.hklf.unwrap_or(4),"basis":rows(self.basis.unwrap_or_else(M::identity)),"symmetry_operations":self.ops.as_ref().map(|o|o.iter().map(Op::xyz).collect::<Vec<_>>())})
    }
    pub fn operations(&self) -> Result<Vec<Op>> {
        if let Some(x) = &self.ops {
            return Ok(x.clone());
        }
        if let Some(s) = &self.sg {
            return Ok(find_group(s)
                .with_context(|| format!("unknown group {s}"))?
                .ops
                .clone());
        }
        Ok(vec![Op::identity()])
    }
}
pub(crate) fn compatible_cell(c: &Cell, p: [f64; 6]) -> Result<()> {
    for (j, &v) in p.iter().enumerate() {
        ensure!(
            v.is_finite() && (c.p[j] - v).abs() <= if j < 3 { 0.005 * c.p[j] } else { 0.2 },
            "incompatible dataset cell for {}",
            CELL_TAGS[j]
        )
    }
    Ok(())
}
pub struct Experiment {
    pub(crate) origins: Vec<crate::measurements::Origin>,
    pub(crate) selection: Option<crate::measurements::Selection>,
    pub(crate) twin_model: Option<crate::mero::Model>,
    pub meta: Metadata,
    pub data: Data,
    pub cell: Cell,
    pub ops: Vec<Op>,
    pub change: Option<crate::basis::Change>,
    pub input_basis: M,
    pub input_scale: f64,
    pub input_ops: Vec<Op>,
    pub removed: usize,
}
impl Experiment {
    pub fn load(path: &str, a: &Args) -> Result<Self> {
        Self::with_reference(path, a, None)
    }
    pub fn with_reference(path: &str, a: &Args, reference: Option<&Experiment>) -> Result<Self> {
        let mut meta = if let Some(f) = &a.meta {
            Metadata::load(f)?
        } else {
            Metadata::default()
        };
        let mut base = None;
        let mut card = None;
        let mut twin_source = None;
        let mut selection = None;
        let mut reported = false;
        let mut data = if matches!(
            files::extension(path).as_str(),
            "cif" | "ins" | "res" | "spf" | "pdb"
        ) || a.hkl.is_some()
            || a.fcf.is_some()
        {
            let body = files::read(path)?;
            let mut blocks = crate::formats::input(path, &body)?;
            blocks.retain(|b| {
                a.block
                    .as_ref()
                    .is_none_or(|x| b.name.eq_ignore_ascii_case(x))
                    && (b.has("cell_length_a") || b.has("refln_index_h"))
            });
            ensure!(blocks.len() == 1, "select one experimental block");
            let block = blocks.remove(0);
            meta.update(&block);
            if a.hkl.is_some()
                || a.fcf.is_none()
                    && (!Data::has_measurements(&block)
                        || a.shelx_reduction && !block.embedded("hkl").is_empty())
            {
                card = crate::basis::shelx_card(&block)?
            }
            let pair = crate::engine::read_data(a, &block)?
                .context("provide --hkl, --fcf or embedded reflections")?;
            if meta.wl.is_none()
                && let Some(ref f) = pair.1
                && f.num("diffrn_radiation_wavelength") > 0.
            {
                meta.wl = Some(f.num("diffrn_radiation_wavelength"))
            }
            if a.shelx_controls || a.shelx_reduction {
                selection = Some(crate::measurements::Selection::new(
                    &block,
                    &pair.0.format,
                    pair.0.hklf,
                    a,
                )?);
            }
            if a.shelx_controls
                && pair.0.hklf == 4
                && a.twin_law.is_none()
                && pair.0.format.starts_with("HKLF")
            {
                let records = crate::formats::records(block.embedded("res"));
                let has = |tag: &str| {
                    records.iter().any(|(_, line)| {
                        line.split_whitespace()
                            .next()
                            .is_some_and(|k| k.eq_ignore_ascii_case(tag))
                    })
                };
                reported = has("TWIN") && has("BASF");
                ensure!(
                    !reported
                        || (!a.scale_batches
                            && a.combine.is_empty()
                            && a.reject_sigma.is_none()
                            && !a.merge
                            && !a.omit_absent),
                    "active TWIN and BASF require one HKLF4 experiment, use --shelx-reduction for symmetry merging"
                );
            }
            if a.twin_law.is_some() || reported {
                twin_source = Some(block)
            }
            base = pair.1;
            pair.0
        } else {
            let (d, b) = crate::exchange::load(path, a, a.hklf.or(meta.hklf))?;
            if let Some(ref f) = b {
                if let Some(p) = meta.p {
                    check_pair(&Cell::new(p)?, f)?
                }
                meta.update(f);
                base = b
            }
            d
        };
        let raw = data.format.starts_with("HKLF");
        let input_basis = card.map(|c| c.1).or(meta.basis).unwrap_or_else(M::identity);
        let input_scale = card.map(|c| c.2).or(meta.hkl_scale).unwrap_or(1.);
        if raw {
            if let Some((_, prior, k)) = card {
                if let Some(h) = meta.basis {
                    ensure!(
                        (prior - h).norm() < 1e-8 || h == M::identity(),
                        "conflicting HKLF and metadata observation bases"
                    )
                }
                if let Some(s) = meta.hkl_scale {
                    ensure!((k - s).abs() < 1e-8, "conflicting HKLF and metadata scales")
                }
            } else {
                crate::basis::raw_transform(&mut data, input_basis, input_scale)?
            }
        }
        meta.basis = None;
        meta.hkl_scale = None;
        if let Some(other) = reference {
            if let Some(p) = meta.p {
                compatible_cell(&other.cell, p)?;
            } else {
                meta.p = Some(other.cell.p)
            }
            if meta.sg.is_some() || meta.ops.is_some() {
                ensure!(
                    same_ops(&other.ops, &meta.operations()?),
                    "different space groups or settings in {path}"
                )
            } else {
                meta.sg = other.meta.sg.clone();
                meta.ops = Some(other.ops.clone())
            }
            if meta.wl.is_none() {
                meta.wl = a.wavelength
            }
            if let Some(z) = a.hklf {
                meta.hklf = Some(z)
            }
        } else {
            meta.overrides(a)?
        }
        let mut c = Cell::new(
            meta.p
                .context("supply --cell a,b,c,alpha,beta,gamma or --meta experiment.json")?,
        )?;
        if let Some(f) = base {
            check_pair(&c, &f)?
        }
        let mut ops = meta.operations()?;
        ensure!(
            ops.iter().all(|o| c.metric_error(o.rot.cast()) <= 0.01),
            "space group incompatible with cell"
        );
        let input_ops = ops.clone();
        let mut change = None;
        let mut removed = 0;
        if crate::basis::active(a) {
            let t = crate::basis::Change::new(&c, &ops, a)?;
            removed = t.observations(&mut data, &ops, a.omit_absent)?;
            c = t.cell.clone();
            ops = t.ops.clone();
            meta.p = Some(c.p);
            meta.ops = Some(ops.clone());
            meta.sg = identify(&ops).map(|x| x.hm.clone());
            meta.z = meta.z.map(|v| v * t.ratio);
            change = Some(t);
        }
        if a.d_min.is_some() || a.d_max.is_some() {
            let eligible = |o: &Obs| {
                let d = c.d(o.h);
                a.d_min.is_none_or(|x| d + 1e-10 >= x) && a.d_max.is_none_or(|x| d <= x + 1e-10)
            };
            if data.hklf == 5 {
                let excluded: HashSet<_> = data
                    .rows
                    .iter()
                    .filter(|o| !eligible(o))
                    .map(|o| o.group)
                    .collect();
                data.rows.retain(|o| !excluded.contains(&o.group));
            } else {
                data.rows.retain(eligible)
            }
            ensure!(
                !data.rows.is_empty(),
                "no observations within resolution range"
            )
        }
        meta.hklf = Some(data.hklf);
        let reported_args;
        let twin_args = if reported {
            reported_args = Args {
                twin_law: Some("reported".into()),
                ..a.clone()
            };
            &reported_args
        } else {
            a
        };
        let twin_model = crate::mero::Model::from_args(
            twin_args,
            twin_source.as_ref(),
            &c,
            &ops,
            change.as_ref(),
        )?;
        if twin_model.is_some() && selection.as_ref().is_some_and(|v| v.merge >= 3) {
            ensure!(
                !twin_model
                    .as_ref()
                    .is_some_and(|v| v.evidence["inversion_pair"] == true),
                "cannot determine inversion fractions after Friedel merging"
            )
        }
        ensure!(
            !a.shelx_reduction || selection.is_some(),
            "provide the original model and raw measurements for SHELX reduction"
        );
        if a.omit_absent
            && selection.is_none()
            && data.hklf != 5
            && matches!(
                a.command.as_str(),
                "inspect" | "refine" | "prepare" | "solve"
            )
        {
            selection = Some(crate::measurements::Selection::default())
        }
        Ok(Self {
            origins: vec![],
            selection,
            twin_model,
            meta,
            data,
            cell: c,
            ops,
            change,
            input_basis,
            input_scale,
            input_ops,
            removed,
        })
    }
}
type Sets = BTreeMap<H, Vec<usize>>;
pub(crate) fn group(obs: &[Obs], ops: &[Op], friedel: bool) -> Sets {
    let mut map = Sets::new();
    for (i, o) in obs.iter().enumerate() {
        map.entry(canonical(ops, o.h, friedel)).or_default().push(i)
    }
    map
}
pub(crate) fn av(obs: &[Obs], indices: &[usize]) -> (f64, f64, f64) {
    let (mut w, mut y) = (0., 0.);
    for &i in indices {
        let o = &obs[i];
        let wt = if o.sig > 0. { o.sig.powi(-2) } else { 1. };
        w += wt;
        y += wt * o.i
    }
    let mu = y / w;
    let chi = indices
        .iter()
        .map(|&i| {
            let o = &obs[i];
            if o.sig > 0. {
                ((o.i - mu) / o.sig).powi(2)
            } else {
                0.
            }
        })
        .sum::<f64>();
    let mswd = chi / (indices.len().saturating_sub(1).max(1)) as f64;
    (mu, (mswd.max(1.) / w).sqrt(), mswd)
}
pub fn merge(obs: &[Obs], ops: &[Op], friedel: bool) -> Result<Vec<Obs>> {
    ensure!(
        obs.iter().all(|o| o.sig.is_finite() && o.sig > 0.),
        "positive measured uncertainties are required for weighted merging"
    );
    let mut sets = BTreeMap::new();
    for (i, o) in obs.iter().enumerate() {
        sets.entry((canonical(ops, o.h, friedel), o.role()))
            .or_insert_with(Vec::new)
            .push(i)
    }
    Ok(sets
        .into_iter()
        .enumerate()
        .map(|(k, ((h, role), ids))| {
            let (i, sig, _) = av(obs, &ids);
            let status = match role {
                "audit" => "f",
                "excluded" => "x",
                "selection" => "selection",
                _ => "merged",
            };
            Obs {
                original: None,
                h,
                i,
                sig,
                fc2: None,
                phase: None,
                batch: 0,
                group: k + 1,
                row: k + 1,
                status: status.into(),
            }
        })
        .collect())
}
pub(crate) fn correlation(p: &[(f64, f64)]) -> Option<f64> {
    let n = p.len() as f64;
    if n < 2. {
        return None;
    }
    let x = p.iter().map(|a| a.0).sum::<f64>() / n;
    let y = p.iter().map(|a| a.1).sum::<f64>() / n;
    let (mut xy, mut xx, mut yy) = (0., 0., 0.);
    for (a, b) in p {
        xy += (a - x) * (b - y);
        xx += (a - x).powi(2);
        yy += (b - y).powi(2)
    }
    (xx * yy > 0.).then(|| xy / (xx * yy).sqrt())
}
#[derive(Default)]
struct Stats {
    n: usize,
    unique: usize,
    repeat: usize,
    expected: usize,
    observed: usize,
    sigsum: f64,
    sig_n: usize,
    raw: f64,
    den: f64,
    rmeas: f64,
    rpim: f64,
    halves: Vec<(f64, f64)>,
    r_sigma_num: f64,
    r_sigma_den: f64,
    strong: usize,
    mean_i: f64,
    sq_norm: f64,
    abs_norm: f64,
}
impl Stats {
    fn push(&mut self, obs: &[Obs], ids: &[usize], eligible: bool) {
        self.n += ids.len();
        self.unique += 1;
        if eligible {
            self.observed += 1
        }
        let (mu, sig, _) = av(obs, ids);
        if sig > 0. && ids.iter().all(|&i| obs[i].sig > 0.) {
            self.sigsum += mu / sig;
            self.sig_n += 1;
            self.r_sigma_num += sig;
            self.r_sigma_den += mu.abs();
            if mu > 2. * sig {
                self.strong += 1
            }
        }
        self.mean_i += mu;
        if ids.len() >= 2 {
            self.repeat += 1;
            let mean = ids.iter().map(|&i| obs[i].i).sum::<f64>() / ids.len() as f64;
            let mut raw = 0.;
            let mut den = 0.;
            let (mut p, mut q) = (Vec::new(), Vec::new());
            for (n, &i) in ids.iter().enumerate() {
                raw += (obs[i].i - mean).abs();
                den += obs[i].i.abs();
                if n % 2 == 0 { p.push(i) } else { q.push(i) }
            }
            self.halves.push((av(obs, &p).0, av(obs, &q).0));
            let n = ids.len() as f64;
            self.raw += raw;
            self.den += den;
            self.rmeas += raw * (n / (n - 1.)).sqrt();
            self.rpim += raw / (n - 1.).sqrt()
        }
    }
    fn json(&self) -> Value {
        let div = |x: f64, n: f64| if n > 0. { Some(x / n) } else { None };
        let cc = correlation(&self.halves);
        json!({"n":self.n,"unique":self.unique,"repeated_groups":self.repeat,"expected":self.expected,"seen_allowed":self.observed,
            "completeness":div(self.observed as f64,self.expected as f64),"redundancy":div(self.n as f64,self.unique as f64),"mean_I_over_sigma":div(self.sigsum,self.sig_n as f64),
            "observed_gt2sigma":self.strong,"Rint":div(self.raw,self.den),"Rmeas":div(self.rmeas,self.den),"Rpim":div(self.rpim,self.den),
            "Rsigma":div(self.r_sigma_num,self.r_sigma_den),"CC_half":cc,"CC_star":cc.filter(|x|*x>=0.).map(|x|(2.*x/(1.+x)).sqrt()),"half_pairs":self.halves.len(),
            "mean_I":div(self.mean_i,self.unique as f64),"mean_E4":div(self.sq_norm,self.observed as f64),"mean_abs_E2_minus_1":div(self.abs_norm,self.observed as f64)})
    }
}
fn resolution_stats(exp: &Experiment, a: &Args, r: &mut Report) -> Result<()> {
    let obs = &exp.data.rows;
    let ops = &exp.ops;
    let c = &exp.cell;
    let friedel = a.friedel == "merge";
    let sets = group(obs, ops, friedel);
    let max = obs.iter().map(|o| 1. / c.d(o.h)).fold(0., f64::max);
    let dmin = a.d_min.unwrap_or(1. / max);
    let dmax = a.d_max.unwrap_or(f64::INFINITY);
    let bins = diagnostics::Shells::new(a, dmin, dmax)?;
    let shell = |h| bins.index(c.d(h));
    let mut shells: Vec<Stats> = (0..bins.len()).map(|_| Stats::default()).collect();
    let mut all = Stats::default();
    let mut missing = Vec::new();
    for h in enumerate(c, ops, dmin * (1. - 1e-8), friedel)? {
        if c.d(h) > dmax + 1e-7 {
            continue;
        }
        shells[shell(h)].expected += 1;
        all.expected += 1;
        if !sets.contains_key(&h) {
            missing.push(h)
        }
    }
    let mut scaled = vec![Vec::new(); bins.len()];
    let mut outliers = Vec::new();
    let mut binned = Vec::new();
    for (&h, ids) in &sets {
        let valid = !extinct(ops, h);
        let k = shell(h);
        all.push(obs, ids, valid);
        shells[k].push(obs, ids, valid);
        let (mean, sigma, chi) = av(obs, ids);
        if valid {
            let epsilon = ops.iter().filter(|op| op.hkl(h) == h).count() as f64;
            scaled[k].push((h, mean / epsilon, sigma / epsilon));
        }
        if ids.len() >= 2 && chi > 4. {
            for &i in ids {
                let o = &obs[i];
                if o.sig > 0. && ((o.i - mean) / o.sig).abs() > 4. {
                    outliers.push(json!({"hkl":o.h,"row":o.row,"intensity":o.i,"mean":mean,"z":(o.i-mean)/o.sig,"group_chi2_reduced":chi}))
                }
            }
        }
    }
    let mut wilson = Vec::new();
    let mut l_values = Vec::new();
    let composition = exp.meta.sum.as_ref().and_then(|s| formula(s).ok());
    for (i, list) in scaled.iter().enumerate() {
        let low = 1. / bins.edge(i);
        let high = 1. / bins.edge(i + 1);
        let mu = list.iter().map(|x| x.1.max(0.)).sum::<f64>() / list.len() as f64;
        if mu > 0. {
            for &(_, value, _) in list {
                let z = value.max(0.) / mu;
                let v = (z - 1.).abs();
                all.sq_norm += z * z;
                all.abs_norm += v;
                shells[i].sq_norm += z * z;
                shells[i].abs_norm += v;
            }
            let s2 = (0.25 * (low + high)).powi(2);
            let f2 = composition
                .as_ref()
                .map(|atoms| {
                    atoms
                        .iter()
                        .map(|(el, n)| {
                            let sf = ELEMENTS[el]
                                .it
                                .map(|t| {
                                    t[8] + (0..4)
                                        .map(|j| t[j] * (-t[j + 4] * s2).exp())
                                        .sum::<f64>()
                                })
                                .unwrap_or(ELEMENTS[el].z as f64);
                            sf * sf * n
                        })
                        .sum::<f64>()
                })
                .unwrap_or(1.);
            if list.len() >= 15 && f2 > 0. {
                wilson.push((s2, (mu / f2).ln()))
            }
            let map: HashMap<_, _> = list.iter().map(|&(h, v, _)| (h, v)).collect();
            for &(h, x, _) in list {
                if x <= 0. {
                    continue;
                }
                for j in 0..3 {
                    let mut k = h;
                    k[j] += 2;
                    if let Some(&y) = map.get(&k)
                        && y > 0.
                    {
                        l_values.push((x - y).abs() / (x + y));
                        break;
                    }
                }
            }
        }
        let mut row = shells[i].json();
        bins.label(&mut row, i);
        binned.push(row)
    }
    let overall = all.json();
    for (k, v) in overall.as_object().unwrap() {
        if let Some(x) = v.as_f64() {
            r.metric(&format!("merge_{k}"), x)
        }
    }
    r.put("merging", overall);
    r.put("resolution_shells", binned);
    r.info("friedel", &a.friedel);
    r.count("missing_reflections", missing.len());
    r.put("missing_hkl", &missing[..missing.len().min(3000)]);
    r.put("merge_outliers", outliers);
    crate::amplitudes::anomalous(exp, &bins, dmin, dmax, r)?;
    diagnostics::compare(exp, a, &bins, r)?;
    if !l_values.is_empty() {
        r.metric(
            "L_mean_abs",
            l_values.iter().sum::<f64>() / l_values.len() as f64,
        );
        r.metric(
            "L_mean_squared",
            l_values.iter().map(|x| x * x).sum::<f64>() / l_values.len() as f64,
        );
        r.count("L_pairs", l_values.len())
    }
    if wilson.len() >= 3 {
        let n = wilson.len() as f64;
        let mx = wilson.iter().map(|x| x.0).sum::<f64>() / n;
        let my = wilson.iter().map(|x| x.1).sum::<f64>() / n;
        let slope = wilson.iter().map(|(x, y)| (x - mx) * (y - my)).sum::<f64>()
            / wilson.iter().map(|(x, _)| (x - mx).powi(2)).sum::<f64>();
        r.metric("wilson_B_A2", -0.5 * slope);
        r.metric("wilson_intercept", my - slope * mx);
        r.put("wilson", wilson);
        r.info(
            "wilson_normalization",
            if composition.is_some() {
                "IT92 composition"
            } else {
                "uncorrected mean intensities"
            },
        )
    }
    Ok(())
}

/// Symmetry tests use distinct HKLs first. Multiple observations of the same
/// index cannot on their own support a higher Laue class.
fn laue_key(ops: &[Op]) -> Vec<[H; 3]> {
    let mut s = BTreeSet::new();
    for o in ops {
        s.insert(irows(o.rot));
        s.insert(irows(-o.rot));
    }
    s.into_iter().collect()
}
fn laue_test(rows: &[Obs], key: &[[H; 3]]) -> (Value, f64) {
    let ops = key
        .iter()
        .map(|m| Op {
            rot: IM::from_fn(|i, j| m[i][j]),
            t: [0; 3],
        })
        .collect::<Vec<_>>();
    let mut stats = Stats::default();
    for ids in group(rows, &ops, false).values() {
        stats.push(rows, ids, true)
    }
    let mut v = stats.json();
    let n = stats.repeat;
    let r = if stats.den > 0. {
        stats.raw / stats.den
    } else {
        0.
    };
    let conf = n as f64 / (n as f64 + 20.);
    let cc = correlation(&stats.halves);
    // A descriptive score only. Comparable pairs and their agreement matter
    // more than the order of the nominal point group.
    let score = if key.len() == 2 {
        0.
    } else {
        conf * (1. - r / 0.18).clamp(-4., 1.) * ((key.len() as f64 / 2.).log2())
            + cc.map_or(0., |x| conf * (x - 0.90).min(0.) * 3.)
    };
    v["order"] = json!(key.len());
    v["rotations"] = json!(key);
    v["score"] = json!(score);
    (v, score)
}
pub(crate) fn metric_agreement(rows: &[Obs], ops: &[Op]) -> Value {
    // Compare only distinct Friedel families for lattice symmetry. A complete
    // set of anomalous pairs alone provides no evidence for rotational symmetry.
    let mut reduced = Vec::new();
    for (h, ids) in group(rows, &[Op::identity()], true) {
        let mut o = rows[ids[0]].clone();
        o.h = h;
        (o.i, o.sig, _) = av(rows, &ids);
        reduced.push(o);
    }
    let (mut v, _) = laue_test(&reduced, &laue_key(ops));
    let keys = ["Rint", "Rmeas", "CC_half", "repeated_groups", "unique", "n"];
    v.as_object_mut()
        .unwrap()
        .retain(|k, _| keys.contains(&k.as_str()));
    v
}
#[derive(Default)]
struct Absences {
    tested: usize,
    weak: usize,
    violations: usize,
    allowed_strong: usize,
    max_ratio: f64,
    ratios: f64,
    zones: [[usize; 4]; 8],
    examples: Vec<Value>,
    support: Vec<Value>,
}
impl Absences {
    fn inspect(rows: &[Obs], ops: &[Op]) -> Self {
        let mut a = Self::default();
        // An axial reflection forbidden by a glide plane is evidence for
        // that whole plane. Assign it once to the highest-dimensional
        // condition rather than retesting the same glide as a screw.
        let mut conditions = ops
            .iter()
            .filter(|op| op.t != [0; 3])
            .map(|op| {
                let u = op.rot - IM::identity();
                let rank = if u == IM::zeros() {
                    0
                } else if (0..3).all(|i| {
                    u.column(i)
                        .cross(&u.column((i + 1) % 3))
                        .iter()
                        .all(|v| *v == 0)
                }) {
                    1
                } else {
                    2
                };
                (rank, op)
            })
            .collect::<Vec<_>>();
        conditions.sort_by_key(|x| x.0);
        for x in rows {
            let Some(&(rank, _)) = conditions
                .iter()
                .find(|(_, op)| op.hkl(x.h) == x.h && op.phase24(x.h) != 0)
            else {
                if x.strong(3.) {
                    a.allowed_strong += 1
                }
                continue;
            };
            a.tested += 1;
            if x.sig <= 0. || !x.sig.is_finite() {
                continue;
            }
            let ratio = x.i / x.sig;
            let zone = rank;
            let z = &mut a.zones[zone];
            z[0] += 1;
            if ratio.abs() <= 2. {
                z[1] += 1
            }
            if ratio > 3. {
                z[2] += 1
            }
            if ratio > 10. {
                z[3] += 1
            }
            a.ratios += ratio;
            a.max_ratio = a.max_ratio.max(ratio);
            if ratio > 3. {
                a.violations += 1;
                if a.examples.len() < 6 {
                    a.examples.push(json!({"hkl":x.h,"I_over_sigma":ratio}))
                }
            } else if ratio.abs() <= 2. {
                a.weak += 1;
                if a.support.len() < 4 {
                    a.support.push(json!({"hkl":x.h,"I_over_sigma":ratio}))
                }
            }
        }
        a
    }
    fn score(&self) -> f64 {
        // Treat each axial, planar or general class separately. Downweight
        // isolated multiple-diffraction events while penalizing systematic
        // strong violations. The score is descriptive, not a probability.
        let mut sum = 0.;
        for [n, weak, strong, clear] in self.zones {
            if n == 0 {
                continue;
            }
            let size = n as f64;
            let contrast = (weak as f64 - 2. * strong as f64 - 1.5 * clear as f64) / (size + 4.);
            let evidence = 0.42 * size.ln_1p() * contrast;
            sum += if evidence < 0. {
                2. * evidence
            } else {
                evidence
            }
        }
        sum
    }
    fn json(&self) -> Value {
        json!({"tested_absences":self.tested,"weak_le2sigma":self.weak,"violations_gt3sigma":self.violations,"strong_allowed":self.allowed_strong,
            "mean_I_over_sigma":if self.tested>0{Some(self.ratios/self.tested as f64)}else{None},"max_I_over_sigma":self.max_ratio,
            "violation_examples":self.examples,"weak_examples":self.support,"absence_score":self.score()})
    }
}
/// Evaluate explicitly nominated settings against working intensities.
pub(crate) fn compare_settings(exp: &Experiment, candidates: &[String]) -> Result<Vec<Value>> {
    ensure!(
        exp.data.hklf == 4,
        "candidate settings need independent intensities"
    );
    let rows = exp
        .data
        .rows
        .iter()
        .filter(|o| o.work())
        .cloned()
        .collect::<Vec<_>>();
    ensure!(!rows.is_empty(), "candidate settings need working data");
    ensure!(
        candidates.len() <= 64,
        "at most 64 proposed settings per comparison"
    );
    let mut scores = Vec::new();
    let mut laue = HashMap::new();
    for name in candidates {
        let g = find_group(name).with_context(|| format!("unknown candidate setting {name}"))?;
        let err = g
            .ops
            .iter()
            .map(|op| exp.cell.metric_error(op.rot.cast()))
            .fold(0., f64::max);
        let mut item = json!({"symbol":g.hm,"candidate":name,"number":g.n,"operations":g.ops.len(),"metric_error":err,"isometry":err<1e-9});
        if err <= 0.01 {
            let k = laue_key(&g.ops);
            let (agreement, ls) = laue
                .entry(k.clone())
                .or_insert_with(|| laue_test(&rows, &k));
            let absent = Absences::inspect(&rows, &g.ops);
            item["absences"] = absent.json();
            item["laue"] = agreement.clone();
            item["score"] = json!(absent.score() + *ls);
        }
        scores.push(item)
    }
    scores.sort_by(|a, b| {
        b["score"]
            .as_f64()
            .unwrap_or(f64::NEG_INFINITY)
            .total_cmp(&a["score"].as_f64().unwrap_or(f64::NEG_INFINITY))
    });
    Ok(scores)
}
fn suggest(exp: &Experiment, a: &Args, r: &mut Report) -> Result<()> {
    let work;
    let raw = if exp.data.rows.iter().all(Obs::work) {
        &exp.data.rows
    } else {
        work = exp
            .data
            .rows
            .iter()
            .filter(|x| x.work())
            .cloned()
            .collect::<Vec<_>>();
        r.info("symmetry_evidence", "work only");
        &work
    };
    let obs: Vec<_> = group(raw, &[Op::identity()], false)
        .into_iter()
        .map(|(h, ids)| {
            let mut o = raw[ids[0]].clone();
            o.h = h;
            if ids.iter().all(|&i| raw[i].sig > 0.) {
                (o.i, o.sig, _) = av(raw, &ids)
            } else {
                o.i = ids.iter().map(|&i| raw[i].i).sum::<f64>() / ids.len() as f64;
                o.sig = f64::NAN
            }
            o
        })
        .collect();
    r.count("unique_unmerged_indices", obs.len());
    crate::bravais::describe(
        &exp.cell,
        crate::formats::centering(&exp.ops),
        a.lattice_strain,
        &obs,
        r,
    )?;
    let mut lattices = Vec::new();
    for code in 1..=7 {
        let ops = closure(&crate::formats::lattice_generators(-code)?)?;
        let a = Absences::inspect(&obs, &ops);
        let mut v = a.json();
        v["centering"] = json!(crate::formats::centering(&ops));
        lattices.push(v)
    }
    lattices.sort_by(|a, b| {
        b["absence_score"]
            .as_f64()
            .unwrap()
            .total_cmp(&a["absence_score"].as_f64().unwrap())
    });
    r.put("centering_tests", lattices);
    let mut laue = BTreeMap::new();
    let mut groups = Vec::new();
    let mut seen = BTreeSet::new();
    for g in GROUPS.iter() {
        let err = g
            .ops
            .iter()
            .map(|o| exp.cell.metric_error(o.rot.cast()))
            .fold(0., f64::max);
        if err > 0.006 {
            continue;
        }
        let key = laue_key(&g.ops);
        let (value, ls) = laue.entry(key.clone()).or_insert_with(|| {
            let (mut v, score) = laue_test(&obs, &key);
            v["laue"] = json!(g.laue);
            v["setting_example"] = json!(g.hm);
            (v, score)
        });
        let mut signature = g
            .ops
            .iter()
            .map(|o| (irows(o.rot), o.t))
            .collect::<Vec<_>>();
        signature.sort();
        if !seen.insert(signature) {
            continue;
        }
        let abs = Absences::inspect(&obs, &g.ops);
        let mut v = abs.json();
        let score = *ls + abs.score() - err * 100.;
        v["number"] = json!(g.n);
        v["hm"] = json!(g.hm);
        v["hall"] = json!(g.hall);
        v["point_group"] = json!(g.point);
        v["system"] = json!(g.system);
        v["centering"] = json!(g.centering);
        v["laue"] = json!(g.laue);
        v["centrosymmetric"] = json!(g.centro);
        v["sohncke"] = json!(g.sohncke);
        v["laue_Rint"] = value["Rint"].clone();
        v["laue_repeated"] = value["repeated_groups"].clone();
        v["laue_score"] = json!(*ls);
        v["metric_error"] = json!(err);
        v["score"] = json!(score);
        groups.push((score, g.reference, g.n, v))
    }
    groups.sort_by(|a, b| {
        b.0.total_cmp(&a.0)
            .then_with(|| b.1.cmp(&a.1))
            .then_with(|| a.2.cmp(&b.2))
    });
    let mut classes: Vec<_> = laue.into_values().collect();
    classes.sort_by(|a, b| b.1.total_cmp(&a.1));
    r.put(
        "laue_tests",
        classes.into_iter().map(|(j, _)| j).collect::<Vec<_>>(),
    );
    r.count("compatible_settings", groups.len());
    if let Some((top, _, _, _)) = groups.first() {
        let tied = groups
            .iter()
            .take_while(|(score, _, _, _)| top - score < 0.0001)
            .map(|v| v.3["hm"].as_str().unwrap())
            .collect::<Vec<_>>();
        r.info("ranked_settings", tied.join(" | "));
    }
    r.put(
        "space_group_candidates",
        groups.into_iter().map(|v| v.3).collect::<Vec<_>>(),
    );
    r.info("symmetry_ranking","Laue agreement of distinct indices and observed extinction evidence. Equal scores retain all settings.");
    let mut rules = Vec::new();
    for j in 0..3 {
        for axial in [false, true] {
            let mut sets = BTreeMap::<String, Vec<&Obs>>::new();
            for x in &obs {
                if (axial && (0..3).any(|i| i != j && x.h[i] != 0)) || (!axial && x.h[j] != 0) {
                    continue;
                }
                let labels = ["h", "k", "l"];
                for mask in 1..8 {
                    let selected = (0..3).filter(|&i| mask & (1 << i) != 0).collect::<Vec<_>>();
                    if axial && selected != [j] || !axial && selected.contains(&j) {
                        continue;
                    }
                    let sum = selected.iter().map(|&i| x.h[i]).sum::<i32>();
                    let symbol = selected
                        .iter()
                        .map(|&i| labels[i])
                        .collect::<Vec<_>>()
                        .join("+");
                    for &modulo in if axial {
                        &[2, 3, 4, 6][..]
                    } else {
                        &[2, 4][..]
                    } {
                        if sum % modulo != 0 {
                            sets.entry(format!("{symbol} = {modulo}n"))
                                .or_default()
                                .push(x)
                        }
                    }
                }
            }
            let zone = if axial {
                ["h00", "0k0", "00l"][j]
            } else {
                ["0kl", "h0l", "hk0"][j]
            };
            for (condition, s) in sets {
                let mut ratios = s
                    .iter()
                    .filter(|x| x.sig > 0.)
                    .map(|x| x.i / x.sig)
                    .collect::<Vec<_>>();
                ratios.sort_by(f64::total_cmp);
                rules.push(json!({"zone":zone,"condition":condition,"tested":s.len(),"violations_gt3sigma":ratios.iter().filter(|v|**v>3.).count(),
                    "mean_I_over_sigma":ratios.iter().sum::<f64>()/ratios.len()as f64,"max_I_over_sigma":ratios.last()}))
            }
        }
    }
    r.put("zonal_absences", rules);
    Ok(())
}
pub fn scale(exp: &mut Experiment, a: &Args, r: &mut Report) -> Result<()> {
    crate::absorption::prepare(exp, a, r)?;
    if let Some(ref twin) = exp.twin_model {
        twin.expand(&mut exp.data, r)?;
        exp.meta.hklf = Some(5);
    }
    if let Some(t) = &exp.change {
        t.describe(r);
        r.count("removed_absences", exp.removed);
        r.put("reindex", rows(t.h))
    }
    if exp.data.format.starts_with("HKLF") {
        if exp.input_basis != M::identity() {
            r.put("applied_input_basis", rows(exp.input_basis))
        }
        if exp.input_scale != 1. {
            r.metric("applied_input_scale", exp.input_scale)
        }
    }
    if a.scale_batches || !a.combine.is_empty() || a.reject_sigma.is_some() || a.normalize_sigmas {
        ensure!(
            exp.data.hklf == 4,
            "intensity scaling and rejection require independent observations"
        );
        exp.origins = crate::measurements::Origin::new(&exp.data, 0);
    }
    if a.combine.is_empty() {
        crate::measurements::screen(exp)?;
        crate::partition::import(exp, a, r)?;
        crate::partition::apply(
            &mut exp.data.rows,
            &exp.ops,
            exp.data.hklf == 5,
            a.holdout,
            a.selection,
            a.seed,
            r,
        )?;
        if !a.scale_batches && !a.normalize_sigmas && a.reject_sigma.is_none() {
            return Ok(());
        }
    }
    ensure!(
        exp.data.hklf == 4,
        "intensity scaling and rejection require independent observations"
    );
    let mut log = Vec::new();
    let friedel = a.friedel == "merge";

    let mut sources = Vec::new();
    for (set, path) in a.combine.iter().enumerate() {
        if let Some(spec) = series::descriptor(path)? {
            let mut other = spec.open(exp, a)?;
            exp.origins
                .extend(crate::measurements::Origin::new(&other.data, set + 1));
            sources.push(json!({"dataset":set+1,"source":spec,"cell":other.cell.p,"observations":other.data.rows.len(),"format":other.data.format}));
            exp.data.rows.append(&mut other.data.rows);
            continue;
        }
        let mut data = crate::exchange::load(path, a, None)?;
        if let Some(f) = &data.1 {
            let c = if let Some(t) = &exp.change {
                Cell::from_basis(exp.cell.a * t.x)?
            } else {
                exp.cell.clone()
            };
            check_pair(&c, f)?;
            let mut original = Metadata::default();
            original.update(f);
            if original.sg.is_some() || original.ops.is_some() {
                ensure!(
                    same_ops(&original.operations()?, &exp.input_ops),
                    "different symmetry setting in dataset {path}"
                )
            }
        }
        if data.0.format.starts_with("HKLF") {
            crate::basis::raw_transform(&mut data.0, exp.input_basis, exp.input_scale)?
        }
        if let Some(t) = &exp.change {
            t.observations(&mut data.0, &exp.input_ops, a.omit_absent)?;
        }
        ensure!(data.0.hklf == 4, "cannot combine HKLF5 overlap data");
        data.0.rows.retain(|o| {
            let d = exp.cell.d(o.h);
            a.d_min.is_none_or(|x| d >= x) && a.d_max.is_none_or(|x| d <= x)
        });
        sources.push(json!({"dataset":set+1,"source":{"path":path},"observations":data.0.rows.len(),"format":data.0.format}));
        exp.origins
            .extend(crate::measurements::Origin::new(&data.0, set + 1));
        let mut ext = data.0.rows;
        ensure!(
            !ext.is_empty(),
            "no observations in selected resolution range in {path}"
        );
        exp.data.rows.append(&mut ext)
    }
    if !a.combine.is_empty() {
        r.put("additional_datasets", sources);
        crate::measurements::screen(exp)?;
        crate::partition::import(exp, a, r)?;
        crate::partition::apply(
            &mut exp.data.rows,
            &exp.ops,
            false,
            a.holdout,
            a.selection,
            a.seed,
            r,
        )?;
    }
    let labels = exp
        .origins
        .iter()
        .map(|v| i32::try_from(v.dataset))
        .collect::<Result<Vec<_>, _>>()?;
    ensure!(
        labels.len() == exp.data.rows.len(),
        "dataset row identity lost"
    );
    // Selection may have dropped different numbers of rows in each file.
    // Rebuild intervals after it, then fit the batches within each dataset.
    for id in 0..=a.combine.len() {
        let lo = labels.partition_point(|&v| (v as usize) < id);
        let hi = labels.partition_point(|&v| (v as usize) <= id);
        ensure!(hi > lo, "no selected measurements in dataset {id}");
        if a.scale_batches {
            let source = id.checked_sub(1).map(|i| &a.combine[i]);
            let part = &mut exp.data.rows[lo..hi];
            let labs = part.iter().map(|x| x.batch).collect::<Vec<_>>();
            for mut item in crate::scaling::adjust(
                part,
                &labs,
                &exp.ops,
                &exp.cell,
                friedel,
                &a.scale_model,
                None,
            )? {
                if let Some(path) = source {
                    item["dataset"] = json!(series::display(path))
                }
                log.push(item)
            }
        }
    }
    if !a.combine.is_empty() {
        for mut row in crate::scaling::adjust(
            &mut exp.data.rows,
            &labels,
            &exp.ops,
            &exp.cell,
            friedel,
            &a.scale_model,
            Some(0),
        )?
        .into_iter()
        .skip(1)
        {
            let id = row["batch"].as_u64().unwrap() as usize;
            row["dataset"] = json!(series::display(&a.combine[id - 1]));
            row["scope"] = json!("dataset");
            log.push(row)
        }
    }
    if !log.is_empty() {
        r.put("scales", log)
    }
    if a.normalize_sigmas {
        let stats = crate::scaling::calibrate_sigma(&mut exp.data.rows, &exp.ops, friedel)?;
        r.metric("sigma_multiplier", stats["multiplier"].as_f64().unwrap());
        r.put("sigma_normalization", stats)
    }
    if let Some(cut) = a.reject_sigma {
        let mut rejected = crate::scaling::clip(&mut exp.data.rows, &exp.ops, friedel, cut)?;
        let mut drop = vec![false; exp.origins.len()];
        for rec in &mut rejected {
            let i = rec["index"].as_u64().context("missing rejected row")? as usize - 1;
            rec["before_scaling"] = json!(exp.origins[i]);
            drop[i] = true;
        }
        let mut i = 0;
        exp.origins.retain(|_| {
            let keep = !drop[i];
            i += 1;
            keep
        });
        r.count("rejected_observations", rejected.len());
        r.put("rejections", rejected)
    }
    Ok(())
}
pub fn exported(exp: &Experiment, a: &Args) -> Result<Vec<Obs>> {
    let rows = &exp.data.rows;
    if exp.data.hklf == 5 {
        ensure!(
            !a.merge && !a.omit_absent,
            "use complete ordered overlap groups for HKLF5"
        );
        return Ok(rows.clone());
    }
    let mut out = if a.merge_identical {
        merge(rows, &[Op::identity()], false)?
    } else if a.merge {
        merge(rows, &exp.ops, a.friedel == "merge")?
    } else {
        rows.clone()
    };
    if a.omit_absent {
        out.retain(|o| !extinct(&exp.ops, o.h))
    }
    ensure!(!out.is_empty(), "no reflections left after filtering");
    Ok(out)
}
pub fn run(path: &str, a: &Args) -> Result<Report> {
    let mut r = Report::new(path, "", "rust");
    r.info("command", &a.command);
    if a.command == "reduce" {
        // A reflection view must keep the same cell, header and selected
        // setting when the user switches from statistics to cell reduction.
        let ext = files::extension(path);
        let mut meta = if path == "-" && a.cell.is_some() {
            Metadata::default()
        } else if matches!(ext.as_str(), "mtz" | "xds" | "sca" | "hkl" | "fcf" | "csv")
            || a.reflection_format != "auto"
        {
            Experiment::load(path, a)?.meta
        } else if let Some(key) = &a.block {
            let body = files::read(path)?;
            let blocks = crate::formats::input(path, &body)?;
            let mut candidates = blocks
                .iter()
                .filter(|b| b.name.eq_ignore_ascii_case(key) && b.has("cell_length_a"));
            let mut v = Metadata::default();
            v.update(candidates.next().context("selected block lacks a cell")?);
            ensure!(candidates.next().is_none(), "ambiguous cell block");
            v
        } else {
            let mut v = Metadata::load(path)?;
            if let Some(f) = &a.meta {
                let fallback = Metadata::load(f)?;
                if let (Some(raw), Some(other)) = (v.p, fallback.p) {
                    compatible_cell(&Cell::new(raw)?, other)?
                }
                if v.p.is_none() {
                    v.p = fallback.p
                }
                if v.sg.is_none() && v.ops.is_none() {
                    v.sg = fallback.sg;
                    v.ops = fallback.ops
                }
            }
            v
        };
        meta.overrides(a)?;
        let c = Cell::new(meta.p.context("cell required")?)?;
        let ops = meta.operations()?;
        r.put("cell", c.p);
        r.put(
            "reduction",
            reduction::reduce(&c, crate::formats::centering(&ops))?,
        );
        crate::bravais::describe(
            &c,
            crate::formats::centering(&ops),
            a.lattice_strain,
            &[],
            &mut r,
        )?;
        return Ok(r);
    }
    let mut exp = Experiment::load(path, a)?;
    scale(&mut exp, a, &mut r)?;
    let c = &exp.cell;
    r.put("cell", c.p);
    r.metric("volume_A3", c.volume);
    let metadata = |exp: &Experiment| {
        let mut v = exp.meta.json();
        if let Some(label) = &a.dataset_name {
            v["dataset_name"] = json!(label)
        }
        v
    };
    r.put("experiment", metadata(&exp));
    diagnostics::composition(&exp, a, &mut r)?;
    ensure!(
        exp.data.hklf == 4 || !a.batch_stats && a.d_shells.is_none() && a.correlate.is_empty(),
        "per-batch, cross-file and resolution statistics require independent observations"
    );
    r.put(
        "reduction",
        reduction::reduce(c, crate::formats::centering(&exp.ops))?,
    );

    if let Some(sg) = identify(&exp.ops) {
        r.info("space_group", &sg.hm);
        r.info("laue", &sg.laue);
        r.info("centering", &sg.centering)
    }
    if exp.meta.sg.is_none() && exp.meta.ops.is_none() {
        r.note("P1 used for merging and completeness. Candidate settings listed separately.")
    }
    exp.data.diagnose(c, &exp.ops, &mut r, a.full);
    if exp.data.hklf == 4 {
        resolution_stats(&exp, a, &mut r)?;
        suggest(&exp, a, &mut r)?;
    } else {
        r.note("Each positive domain field terminates one observation. The preceding negative fields represent overlapping contributions.");
    }
    let fmt = a.output_format();
    let raw = fmt == "hkl";
    let interchange = matches!(
        fmt.as_str(),
        "mtz" | "xds" | "sca" | "csv" | "axl" | "ariadnexl"
    ) && a.table.is_none();
    if a.out_dir.is_some() || raw || a.merge || a.omit_absent || interchange {
        let mut all = exported(&exp, a)?;
        if a.expand_reflections {
            let original = all.len();
            let mut expanded = Vec::new();
            for o in all {
                let mut keys = BTreeSet::new();
                for op in &exp.ops {
                    let k = op.hkl(o.h);
                    if keys.insert(k) {
                        ensure!(
                            expanded.len() < 10_000_000,
                            "expanded reflection table exceeds 10 million records"
                        );
                        let mut q = o.clone();
                        q.h = k;
                        q.row = expanded.len() + 1;
                        q.group = q.row;
                        expanded.push(q)
                    }
                }
            }
            all = expanded;
            exp.ops = vec![Op::identity()];
            exp.meta.ops = Some(exp.ops.clone());
            exp.meta.sg = Some("P 1".to_string());
            r.put("expansion",json!({"original_independent":original,"P1_rows":all.len(),"synthetic_symmetry_copies":all.len()-original,"derived_setting":"P 1"}));
            r.note("The P1 export contains correlated symmetry copies of each merged observation. Input statistics refer to the measured data.");
        }
        let protected = all.iter().any(|o| !o.work());
        let working;
        let fit = if protected {
            working = all.iter().filter(|o| o.work()).cloned().collect::<Vec<_>>();
            ensure!(
                !working.is_empty(),
                "selection contains no working observations"
            );
            r.count("working_export_rows", working.len());
            if a.work_only {
                r.note("Explicit work-only export. The full partition is retained in the dataset bundle.")
            }
            ensure!(
                a.work_only || a.table.is_some() || !matches!(fmt.as_str(), "hkl" | "xds" | "sca"),
                "to retain reflection roles export CSV, MTZ or AriadneXL JSON. Use --work-only to write only the working intensities"
            );
            working.as_slice()
        } else {
            all.as_slice()
        };
        let out = if a.work_only { fit } else { &all };
        r.count("export_rows", out.len());
        let amplitudes = if a.amplitudes {
            Some(crate::amplitudes::convert(&exp, out, a, &mut r)?)
        } else {
            None
        };
        if interchange {
            match (&amplitudes, fmt.as_str()) {
                (Some(values), "csv") => r.put("content", &values.csv),
                (Some(values), "mtz") => crate::exchange::export(&exp, &values.f, &fmt, a, &mut r)?,
                _ => crate::exchange::export(&exp, out, &fmt, a, &mut r)?,
            }
        }
        if raw || a.out_dir.is_some() {
            let (s, k) = if a.cosines.is_some() {
                crate::absorption::transform_text(&exp, fit, a, &mut r)?
            } else {
                hkl_text(fit, exp.data.hklf == 5 || fit.iter().any(|x| x.batch != 0))?
            };
            r.metric("hkl_output_scale", k);
            if let Some(dir) = &a.out_dir {
                let temp = files::staging(dir)?;
                files::save(&temp.path().join("data.hkl"), &s)?;
                if let Some(v) = amplitudes {
                    files::save(&temp.path().join("amplitudes.csv"), v.csv)?;
                }
                files::save(
                    &temp.path().join("experiment.json"),
                    serde_json::to_vec_pretty(&metadata(&exp))?,
                )?;
                if protected {
                    files::save(
                        &temp.path().join("partition.json"),
                        serde_json::to_vec(
                            &json!({"schema":"ariadne.partition/1","observations":all}),
                        )?,
                    )?;
                    r.info("hkl_partition", "work only");
                }
                if exp.data.hklf == 4 && all.iter().all(|o| matches!(o.role(), "work" | "audit")) {
                    files::save(
                        &temp.path().join("reflections.json"),
                        crate::xl::reflection_text(&all)?,
                    )?;
                }
                files::save(
                    &temp.path().join("statistics.json"),
                    serde_json::to_vec_pretty(&r)?,
                )?;
                files::publish(temp, dir)?;
                r.info("output_dir", dir.display())
            }
            if raw {
                r.put("content", s)
            }
        } else if a.merge && !interchange {
            r.put("merged_hkl", out)
        }
    }
    Ok(r)
}
