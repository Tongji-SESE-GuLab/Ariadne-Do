//! Construct initial X-ray hydrogen positions using complete periodic
//! neighbourhoods. Never change a heavy-atom label or treat a missing H
//! as evidence of protonation. Record the model chosen for each site.
use crate::{
    cif::Block,
    diffraction, formats,
    fourier::Grid,
    graph::{Bins, Edge, Graph},
    lattice::*,
    model::{Model, formula},
    options::Args,
    reflection::{Data, Obs},
    report::Report,
};
use anyhow::{Context, Result, bail, ensure};
use serde_json::{Value, json};
use std::collections::{BTreeMap, HashSet};
use std::f64::consts::{FRAC_PI_3, TAU};

#[derive(Default)]
pub(crate) struct Controls {
    pub constraints: Vec<Value>,
    pub restraints: Vec<Value>,
    pub response: Option<(&'static str, Value, bool)>,
}
impl Controls {
    pub fn merge(&self, key: &str, items: &mut Value) -> Result<()> {
        if key == "options"
            && let Some((kind, initial, refine)) = &self.response
        {
            if items.is_null() {
                *items = json!({})
            }
            ensure!(
                items.is_object()
                    && ["swat", "extinction", "refine_correction"]
                        .iter()
                        .all(|&k| items.get(k).is_none()),
                "supply one source of intensity response options"
            );
            items[*kind] = initial.clone();
            items["refine_correction"] = json!(refine);
        }
        let add = match key {
            "constraints" => &self.constraints,
            "restraints" => &self.restraints,
            _ => return Ok(()),
        };
        if add.is_empty() {
            return Ok(());
        }
        if items.is_null() {
            *items = json!([])
        }
        let list = items
            .as_array_mut()
            .context("expected an array of controls")?;
        for v in add {
            if !list.contains(v) {
                list.push(v.clone())
            }
        }
        Ok(())
    }
}
struct Difference {
    grid: Grid,
    rho: Vec<f64>,
    rms: f64,
    n: usize,
}
impl Difference {
    fn make(m: &Model, b: &Block, obs: &[Obs], a: &Args) -> Result<Self> {
        let data = Data {
            rows: obs.iter().filter(|o| o.work()).cloned().collect(),
            hklf: 4,
            ..Data::default()
        };
        let calc = diffraction::calculate(m, b, &data, a, &mut Report::default())?;
        let g = Grid::diffraction(m, &calc, 0.16)?;
        let coef = calc
            .obs
            .iter()
            .zip(&calc.coeff)
            .map(|(o, &f)| {
                let amp = f.norm();
                if amp < 1e-10 {
                    f * 0.
                } else {
                    f * (o.fo() / (calc.scale * amp) - 1.)
                }
            })
            .collect::<Vec<_>>();
        let rho = g
            .synthesize(m, &calc, &coef, false)
            .iter()
            .map(|z| z.re)
            .collect::<Vec<_>>();
        let rms = (rho.iter().map(|v| v * v).sum::<f64>() / rho.len() as f64).sqrt();
        ensure!(
            rms > 1e-12 && rms.is_finite(),
            "difference map is featureless"
        );
        Ok(Self {
            grid: g,
            rho,
            rms,
            n: calc.obs.len(),
        })
    }
    fn value(&self, x: V) -> f64 {
        crate::contour::sample(&self.grid, &self.rho, x)
    }
}
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Kind {
    Ch,
    Ch2,
    Ch3,
    Vinyl,
    Aryl,
    Alkyne,
    Nh,
    Nh2,
    Amine,
    NH3,
    Oh,
    Water,
}
impl Kind {
    fn parse(s: &str) -> Result<Self> {
        Ok(match s.to_uppercase().as_str() {
            "CH" | "SP3" => Self::Ch,
            "CH2" => Self::Ch2,
            "CH3" => Self::Ch3,
            "VINYL" | "=CH2" => Self::Vinyl,
            "ARYL" | "ARH" | "SP2" => Self::Aryl,
            "ALKYNE" => Self::Alkyne,
            "NH" => Self::Nh,
            "NH2" => Self::Nh2,
            "AMINE" => Self::Amine,
            "NH3" => Self::NH3,
            "OH" => Self::Oh,
            "WATER" | "H2O" => Self::Water,
            _ => bail!("unknown hydrogen type {s}"),
        })
    }
    fn element(self) -> &'static str {
        match self {
            Self::Nh | Self::Nh2 | Self::Amine | Self::NH3 => "N",
            Self::Oh | Self::Water => "O",
            _ => "C",
        }
    }
    fn count(self) -> usize {
        match self {
            Self::Ch3 | Self::NH3 => 3,
            Self::Ch2 | Self::Nh2 | Self::Vinyl | Self::Amine | Self::Water => 2,
            _ => 1,
        }
    }
    fn heavy(self) -> usize {
        match self {
            Self::Ch => 3,
            Self::Ch2 | Self::Nh | Self::Aryl => 2,
            Self::Water => 0,
            _ => 1,
        }
    }
    fn factor(self) -> f64 {
        match self {
            Self::Ch3 | Self::NH3 | Self::Water | Self::Oh => 1.5,
            _ => 1.2,
        }
    }
    fn length(self, low: bool) -> f64 {
        let room = match self {
            Self::Ch => 0.98,
            Self::Ch2 => 0.97,
            Self::Ch3 => 0.96,
            Self::Alkyne | Self::Aryl | Self::Vinyl => 0.93,
            Self::NH3 => 0.89,
            Self::Amine => 0.90,
            Self::Nh | Self::Nh2 => 0.86,
            Self::Oh => 0.82,
            Self::Water => 0.84,
        };
        room + if low { 0.02 } else { 0. }
    }
    fn propose(m: &Model, el: &str, e: &[Edge]) -> Option<Self> {
        if e.iter().any(|s| m.atom(s.to).e().metal || s.d < 0.95) {
            return None;
        }
        let short = |t: &Edge| match m.atom(t.to).el.as_str() {
            "O" => t.d < 1.31,
            "N" => t.d < 1.39,
            "C" => t.d < 1.455,
            "S" => t.d < 1.69,
            _ => false,
        };
        let triple = |t: &Edge| match m.atom(t.to).el.as_str() {
            "N" => t.d < 1.21,
            "C" => t.d < 1.25,
            _ => false,
        };
        match (el, e) {
            ("C", [a, b, c]) => {
                let (x, y, z) = (
                    a.delta.normalize(),
                    b.delta.normalize(),
                    c.delta.normalize(),
                );
                (x.cross(&y).dot(&z).abs() > 0.32 && !e.iter().any(short)).then_some(Self::Ch)
            }
            ("C", [a, b]) => {
                let theta = angle(a.delta, b.delta);
                if theta > 155. || theta < 80. || e.iter().any(triple) {
                    return None;
                }
                if e.iter().any(short) || theta > 116. {
                    Some(Self::Aryl)
                } else {
                    Some(Self::Ch2)
                }
            }
            ("C", [a]) => {
                let other = &m.atom(a.to).el;
                if triple(a) {
                    return (other == "C").then_some(Self::Alkyne);
                }
                if short(a) && other == "C" && a.d < 1.39 {
                    return Some(Self::Vinyl);
                }
                if short(a) || a.d > 1.98 {
                    return None;
                }
                Some(Self::Ch3)
            }
            ("N", [a]) if m.atom(a.to).el == "C" && (1.26..1.45).contains(&a.d) => Some(Self::Nh2),
            ("N", [a, b]) if a.d.min(b.d) > 1.40 && angle(a.delta, b.delta) > 97. => Some(Self::Nh),
            ("O", [a]) if m.atom(a.to).el == "C" && (1.345..1.53).contains(&a.d) => Some(Self::Oh),
            _ => None,
        }
    }
}
fn perp(axis: V) -> V {
    let k = axis.iamin();
    let mut v = V::zeros();
    v[k] = 1.;
    (v - axis * axis[k]).normalize()
}
fn normal(v: V) -> Result<V> {
    v.try_normalize(1e-7).context("degenerate geometry")
}
fn at(axis: V, b: V, theta: f64, phi: f64) -> V {
    axis * theta.cos() + (b * phi.cos() + axis.cross(&b) * phi.sin()) * theta.sin()
}
struct Environment<'a> {
    m: &'a Model,
    g: &'a Graph,
    bins: Bins,
    map: Option<Difference>,
    added: Vec<(usize, V)>,
}
impl Environment<'_> {
    fn merit(&self, parent: usize, dir: V, length: f64, polar: bool) -> f64 {
        let m = self.m;
        let atom = &m.atoms[parent];
        let p = atom.p + m.c.inv * dir * length;
        let mut score = 0.;
        if let Some(map) = &self.map {
            let sample = |f: f64| map.value(atom.p + m.c.inv * dir * f);
            score +=
                ((sample(length) * 0.65 + sample(0.8 * length) * 0.35) / map.rms).clamp(-5., 5.);
        }
        self.bins.neighbors(wrap(p), |j| {
            let neighbour = m.atom(j);
            if atom.exclusive(neighbour) {
                return;
            }
            m.c.shifts(m.images[j].p - p, 2.8, |_, v, d| {
                if m.images[j].site == parent && d < 1.15 {
                    return;
                }
                let acceptor = polar && matches!(neighbour.el.as_str(), "O" | "N" | "F" | "S");
                let min = if neighbour.h() {
                    1.65
                } else if acceptor {
                    1.63
                } else {
                    1.95
                };
                score -= (min - d).max(0.).powi(2) * 35.;
                if acceptor && d > 1.45 && d < 2.55 {
                    score += ((v.dot(&dir) / d - 0.60).max(0.) * 4.).powi(2)
                        * (-((d - 1.93) / 0.52).powi(2)).exp();
                }
            })
        });
        for &(k, q) in &self.added {
            if k == parent || atom.exclusive(&m.atoms[k]) {
                continue;
            }
            if m.c.near(p - q, 1.6) {
                score -= (1.65 - m.c.nearest(p - q).2).max(0.).powi(2) * 35.
            }
        }
        score
    }
    fn directions(
        &self,
        i: usize,
        kind: Kind,
        edges: &[Edge],
        length: f64,
    ) -> Result<(Vec<V>, &'static str)> {
        let m = self.m;
        ensure!(
            edges.len() == kind.heavy() && kind.element() == m.atoms[i].el,
            "incompatible atom type or neighbour count"
        );
        let u = edges
            .iter()
            .map(|e| e.delta.normalize())
            .collect::<Vec<_>>();
        match kind {
            Kind::Ch | Kind::Nh | Kind::Aryl => {
                Ok((vec![normal(-u.iter().sum::<V>())?], "opposite bond sum"))
            }
            Kind::Ch2 => {
                let axis = normal(-u[0] - u[1])?;
                let n = normal(u[0].cross(&u[1]))?;
                // Symmetric tetrahedral completion with a fixed H-C-H angle.
                let a = axis * (1f64 / 3.).sqrt();
                let b = n * (2f64 / 3.).sqrt();
                Ok((vec![a + b, a - b], "tetrahedral pair"))
            }
            Kind::Alkyne => Ok((vec![-u[0]], "linear")),
            Kind::Nh2 | Kind::Vinyl => {
                let axis = -u[0];
                let e = edges[0];
                let b = self.g.adj[e.to]
                    .iter()
                    .filter(|n| !m.atom(n.to).h() && !m.atom(n.to).e().metal)
                    .map(|n| n.delta - axis * n.delta.dot(&axis))
                    .max_by(|a, b| a.norm_squared().total_cmp(&b.norm_squared()))
                    .context("missing heavy-atom plane")?;
                let lateral = normal(b)? * FRAC_PI_3.sin();
                Ok((
                    vec![axis * 0.5 + lateral, axis * 0.5 - lateral],
                    "conjugated neighbour plane",
                ))
            }
            Kind::Water => {
                ensure!(
                    self.map.is_some(),
                    "water orientation requires working structure factors"
                );
                let mut candidates = Vec::new();
                for j in 0..512 {
                    let z = 1. - (2. * j as f64 + 1.) / 512.;
                    let a = j as f64 * 2.399963229728653;
                    let x = (1. - z * z).sqrt();
                    let v = V::new(x * a.cos(), x * a.sin(), z);
                    candidates.push((self.merit(i, v, length, true), v));
                }
                candidates.sort_by(|a, b| b.0.total_cmp(&a.0));
                let mut best = (f64::NEG_INFINITY, vec![]);
                for (v, first) in &candidates[..20] {
                    for j in 0..72 {
                        let second = at(
                            *first,
                            perp(*first),
                            104.5f64.to_radians(),
                            TAU * j as f64 / 72.,
                        );
                        let score = *v + self.merit(i, second, length, true);
                        if score > best.0 {
                            best = (score, vec![*first, second])
                        }
                    }
                }
                Ok((best.1, "water orientation search on working Fo-Fc"))
            }
            _ => {
                let axis = u[0];
                let e = edges[0];
                let b = self.g.adj[e.to]
                    .iter()
                    .filter(|n| !m.atom(n.to).h())
                    .map(|n| n.delta - axis * n.delta.dot(&axis))
                    .max_by(|a, b| a.norm_squared().total_cmp(&b.norm_squared()))
                    .and_then(|v| v.try_normalize(1e-6))
                    .unwrap_or_else(|| perp(axis));
                let n = kind.count();
                let mut best = (f64::NEG_INFINITY, vec![]);
                let steps = if n == 3 { 24 } else { 72 };
                for j in 0..steps {
                    let phi = TAU * j as f64 / 72.;
                    let theta = if kind == Kind::Oh {
                        108.5f64.to_radians()
                    } else {
                        (-1f64 / 3.).acos()
                    };
                    let dirs = (0..n)
                        .map(|k| at(axis, b, theta, phi + TAU * k as f64 / 3.))
                        .collect::<Vec<_>>();
                    let mut score = dirs
                        .iter()
                        .map(|v| self.merit(i, *v, length, kind != Kind::Ch3))
                        .sum::<f64>();
                    if n == 3 {
                        score -= 0.25 * (3. * phi).cos()
                    }
                    if score > best.0 {
                        best = (score, dirs)
                    }
                }
                Ok((
                    best.1,
                    if self.map.is_some() {
                        "5 deg torsion scan, working Fo-Fc and contacts"
                    } else {
                        "5 deg torsion scan, contacts"
                    },
                ))
            }
        }
    }
}
fn label(parent: &str, n: usize, k: usize, taken: &mut HashSet<String>) -> String {
    let suffix = parent.trim_start_matches(|x: char| x.is_alphabetic());
    let suffix = if suffix.is_empty() { parent } else { suffix };
    let stem = if n > 1 {
        format!("H{suffix}{}", char::from(b'A' + k as u8))
    } else {
        format!("H{suffix}")
    };
    let mut trial = stem.clone();
    let mut j = 0;
    while !taken.insert(trial.to_lowercase()) {
        j += 1;
        trial = format!("{stem}_{j}")
    }
    trial
}
fn putflag(b: &mut Block, i: usize, xyz: bool, u: bool) -> Result<()> {
    for (key, val) in [("xyz", xyz), ("u", u)] {
        let k = format!("ariadne_atom_site_refine_{key}");
        *b.columns
            .get_mut(&k)
            .and_then(|v| v.get_mut(i))
            .context("missing hydrogen refinement flags")? = u8::from(val).to_string();
    }
    Ok(())
}
fn restrict(
    controls: &mut Controls,
    mode: &str,
    parent: &str,
    labels: &[String],
    length: f64,
    factor: f64,
    polar: bool,
) -> &'static str {
    let style = match mode {
        "independent" => "independent",
        "riding" => "riding",
        "restrained" => "restrained",
        _ if polar => "restrained",
        _ => "riding",
    };
    let atoms = std::iter::once(parent.to_owned())
        .chain(labels.iter().cloned())
        .collect::<Vec<_>>();
    if style != "independent" {
        controls.constraints.push(json!({"type":if style=="riding"{"riding"}else{"uiso_ratio"},"atoms":atoms,"factor":factor}));
    }
    if style == "restrained" {
        if labels.len() == 2 && polar {
            controls.restraints.push(json!({"type":"similar_distance","pairs":labels.iter().map(|h|[parent,h.as_str()]).collect::<Vec<_>>(),"sigma":0.02}));
        } else {
            for h in labels {
                controls.restraints.push(
                    json!({"type":"distance","atoms":[parent,h],"target":length,"sigma":0.02}),
                )
            }
        }
    }
    style
}
pub(crate) fn extend(
    b: &mut Block,
    a: &Args,
    obs: Option<(&[Obs], u8)>,
    r: &mut Report,
) -> Result<Controls> {
    let mut ctl = Controls::default();
    if a.hydrogen == "input" {
        return Ok(ctl);
    }
    let m = Model::make(b, &mut Report::default()).context("invalid model for H assignment")?;
    let g = Graph::configured(&m, b, a, r)?;
    let mut selected = BTreeMap::new();
    if let Some(t) = &a.h_sites {
        for field in t.split(',') {
            let (label, k) = field
                .split_once('=')
                .context("use --h-sites C1=CH3,N2=NH2,O1=OH")?;
            ensure!(
                selected
                    .insert(m.atom_id(label.trim())?, Kind::parse(k.trim())?)
                    .is_none(),
                "repeated hydrogen parent"
            )
        }
    }
    let cold =
        b.num("diffrn_ambient_temperature") < 160. || b.num("cell_measurement_temperature") < 160.;
    let mut remaining = formula(b.get("chemical_formula_sum"))
        .ok()
        .and_then(|counts| {
            let z = b.num("cell_formula_units_z");
            let n = *counts.get("H")?;
            (z > 0.).then_some(z * n - m.counts.get("H").copied().unwrap_or(0.))
        });
    let map = match obs {
        Some((rows, 4)) if rows.iter().any(Obs::work) => match Difference::make(&m, b, rows, a) {
            Ok(v) => {
                r.put(
                    "hydrogen_map",
                    json!({"selection":"work","n":v.n,"rms_e_A3":v.rms,"grid":v.grid.n}),
                );
                Some(v)
            }
            Err(e) => {
                r.note(format!("Hydrogen geometry only. Difference map: {e:#}"));
                None
            }
        },
        Some((_, 5)) => {
            r.note("HKLF5 hydrogen orientation uses geometry and packing");
            None
        }
        _ => None,
    };
    let mut env = Environment {
        m: &m,
        g: &g,
        bins: Bins::new(&m, 2.8),
        map,
        added: vec![],
    };
    let mut taken = m.ids.keys().cloned().collect::<HashSet<_>>();
    let mut records = vec![];
    let mut review = vec![];
    let mut count = 0;
    let mut chosen = Vec::new();
    for (i, atom) in m.atoms.iter().enumerate() {
        if !selected.is_empty() && !selected.contains_key(&i) {
            continue;
        }
        if !matches!(atom.el.as_str(), "C" | "N" | "O") {
            ensure!(
                !selected.contains_key(&i),
                "{} is not a supported parent",
                atom.label
            );
            continue;
        }
        let edges = &g.adj[m.origin[i]];
        let heavy = edges
            .iter()
            .copied()
            .filter(|e| !m.atom(e.to).h())
            .collect::<Vec<_>>();
        let hs = edges
            .iter()
            .filter(|e| m.atom(e.to).h())
            .map(|e| m.images[e.to].site)
            .collect::<Vec<_>>();
        let kind = selected
            .get(&i)
            .copied()
            .or_else(|| Kind::propose(&m, &atom.el, &heavy));
        let explicit = selected.contains_key(&i);
        if let Some(k) = kind
            && explicit
        {
            ensure!(
                atom.el == k.element() && heavy.len() == k.heavy(),
                "incompatible {}={k:?}, observed {} heavy neighbours",
                atom.label,
                heavy.len()
            );
        }
        if !hs.is_empty() {
            if hs.iter().any(|&j| {
                g.adj[m.origin[j]].len() != 1
                    || m.atoms[j].mult != atom.mult
                    || atom.mult != m.ops.len()
            }) {
                review.push(
                    json!({"parent":atom.label,"reason":"bridging or special-position hydrogen"}),
                );
                continue;
            }
            let labels = hs
                .iter()
                .map(|&k| m.atoms[k].label.clone())
                .collect::<Vec<_>>();
            let polar = atom.el != "C";
            let factor = if atom.el == "O" || hs.len() == 3 {
                1.5
            } else {
                1.2
            };
            let length = kind.map_or(if polar { 0.87 } else { 0.96 }, |k| k.length(cold));
            let style = restrict(
                &mut ctl,
                &a.hydrogen,
                &atom.label,
                &labels,
                length,
                factor,
                polar,
            );
            for j in &hs {
                putflag(b, *j, true, true)?
            }
            if let Some(k) = kind
                && k.count() != hs.len()
            {
                review.push(json!({"parent":atom.label,"reason":"partial or alternative input H assignment","expected":k.count(),"observed":hs.len()}))
            }
            records.push(json!({"parent":atom.label,"hydrogens":labels,"source":"input","style":style,"factor":(style!="independent").then_some(factor)}));
            continue;
        }
        if let Some(k) = kind {
            let ambiguous = matches!(k, Kind::Oh | Kind::Nh);
            if !explicit && ambiguous && remaining.is_none() {
                review.push(json!({"parent":atom.label,"reason":"confirm protonation","suggestion":format!("{k:?}")}));
                continue;
            }
            chosen.push((ambiguous, i, k, heavy));
        }
    }
    chosen.sort_by_key(|x| x.0);
    let mut next = m.atoms.len();
    for (_, i, k, heavy) in chosen {
        let atom = &m.atoms[i];
        let explicit = selected.contains_key(&i);
        let amount = k.count() as f64 * atom.occ * atom.mult as f64;
        if !explicit && remaining.is_some_and(|x| x + 0.02 < amount) {
            if remaining.is_some_and(|x| x > 0.02) {
                review.push(
                    json!({"parent":atom.label,"reason":"formula inventory would be exceeded"}),
                )
            }
            continue;
        }
        if atom.mult != m.ops.len()
            || !explicit
                && (atom.occ < 0.99
                    || !atom.group.is_empty()
                    || heavy
                        .iter()
                        .any(|e| !m.atom(e.to).group.is_empty() || m.atom(e.to).occ < 0.99))
        {
            review
                .push(json!({"parent":atom.label,"reason":"special site or unresolved disorder"}));
            continue;
        }
        let length = k.length(cold);
        let factor = k.factor();
        let (dirs, method) = match env.directions(i, k, &heavy, length) {
            Ok(v) => v,
            Err(e) if !explicit => {
                review.push(json!({"parent":atom.label,"reason":format!("{e:#}")}));
                continue;
            }
            Err(e) => return Err(e),
        };
        let mut labels = vec![];
        let mut evidence = vec![];
        let mut u = env.m.images[env.m.origin[i]].u.trace() / 3.;
        if u <= 0. {
            u = 0.05
        }
        let positions = dirs
            .iter()
            .map(|v| atom.p + m.c.inv * v * length)
            .collect::<Vec<_>>();
        if positions.iter().any(|&p| {
            let mut conflict = false;
            env.bins.neighbors(wrap(p), |j| {
                if !atom.exclusive(m.atom(j))
                    && m.images[j].site != i
                    && m.c
                        .near(m.images[j].p - p, if m.atom(j).h() { 1.25 } else { 1.08 })
                {
                    conflict = true
                }
            });
            conflict
                || m.ops
                    .iter()
                    .any(|op| *op != Op::identity() && m.c.near(op.apply(p) - p, 0.65))
        }) {
            review.push(json!({"parent":atom.label,"reason":"steric or symmetry collision"}));
            continue;
        }
        for (j, p) in positions.into_iter().enumerate() {
            let h = label(&atom.label, k.count(), j, &mut taken);
            formats::add_site(
                b,
                &h,
                "H",
                p,
                atom.occ,
                Some(u * factor),
                None,
                &atom.group,
                &atom.assembly,
            );
            for (field, value) in [
                ("refine_xyz", 1.),
                ("refine_u", 1.),
                ("refine_occupancy", 0.),
                ("f_prime", 0.),
                ("f_double_prime", 0.),
            ] {
                b.push(&format!("ariadne_atom_site_{field}"), value, 1)
            }
            evidence.push(json!({"atom":h,"fractional":p.as_slice(),"difference_e_A3":env.map.as_ref().map(|map|map.value(p)),"difference_sigma":env.map.as_ref().map(|map|map.value(p)/map.rms)}));
            labels.push(h);
            count += 1;
            for op in &m.ops {
                env.added.push((i, wrap(op.apply(p))))
            }
            putflag(b, next, true, true)?;
            next += 1;
        }
        let mut style = restrict(
            &mut ctl,
            &a.hydrogen,
            &atom.label,
            &labels,
            length,
            factor,
            k.element() != "C",
        );
        if a.hydrogen == "auto"
            && matches!(k, Kind::Ch3 | Kind::NH3 | Kind::Oh)
            && env.map.is_some()
            && let Some(axis) = crate::shelx_controls::axis(&m, &g, i)
        {
            style = "rotor";
            if let Some(c) = ctl.constraints.last_mut() {
                c["type"] = json!("rotor");
                c["axis"] = axis
            }
            if k == Kind::Oh {
                ctl.restraints.pop();
            }
            if k == Kind::NH3 {
                ctl.restraints.truncate(ctl.restraints.len() - 3)
            }
        }
        if matches!(k, Kind::Water) && style == "restrained" {
            ctl.restraints.pop();
            for h in &labels {
                ctl.restraints.push(
                    json!({"type":"distance","atoms":[atom.label,h],"target":length,"sigma":0.02}),
                )
            }
            ctl.restraints.push(json!({"type":"angle","atoms":[labels[0],atom.label,labels[1]],"target":104.5,"sigma":3.}));
        }
        records.push(json!({"parent":atom.label,"hydrogens":labels,"kind":format!("{k:?}"),"source":if explicit{"selected"}else{"periodic graph"},"method":method,"style":style,
            "initial_distance_A":length,"factor":(style!="independent").then_some(factor),"positions":evidence}));
        if let Some(n) = &mut remaining {
            *n -= amount
        }
    }
    if let Some(n) = remaining
        && n.abs() > 0.05
    {
        review.push(
            json!({"reason":"hydrogen inventory differs from formula","remaining_per_cell":n}),
        )
    }
    if !review.is_empty() {
        r.note(format!("Hydrogen assignments for review: {}", review.len()))
    }
    r.count("added_hydrogens", count);
    r.count("hydrogen_groups", records.len());
    r.count("hydrogen_review_count", review.len());
    r.put("hydrogen",json!({"mode":a.hydrogen,"new_hydrogen_sites":count,"groups":records,"review":review,"remaining_per_cell":remaining,
        "constraints":ctl.constraints,"restraints":ctl.restraints}));
    Ok(ctl)
}
pub(crate) fn run(b: &Block, m: &Model, a: &Args, r: &mut Report) -> Result<()> {
    let mut out = formats::model_block(b, m);
    let scattering = crate::scattering::Table::read(b)?;
    scattering.write(&mut out);
    scattering.describe(r);
    let wl = b.num("diffrn_radiation_wavelength");
    for atom in &m.atoms {
        let (fp, fpp, _) = scattering.dispersion(b, atom, wl);
        for (name, v) in [("f_prime", fp), ("f_double_prime", fpp)] {
            out.push(&format!("ariadne_atom_site_{name}"), v, 1)
        }
        for field in ["refine_xyz", "refine_u", "refine_occupancy"] {
            let key = format!("ariadne_atom_site_{field}");
            let old = b.row(&key, atom.row);
            let v = if old.is_empty() {
                if atom.h() || field == "refine_occupancy" {
                    "0"
                } else {
                    "1"
                }
            } else {
                old
            };
            out.push(&key, v, 1)
        }
    }
    let data = crate::engine::read_data(a, b)?;
    if let Some((_, Some(f))) = &data {
        crate::reflection::check_pair(&m.c, f)?
    }
    let ctrl = extend(
        &mut out,
        a,
        data.as_ref().map(|(d, _)| (d.rows.as_slice(), d.hklf)),
        r,
    )?;
    if !ctrl.constraints.is_empty() {
        out.set(
            "ariadne_refinement_constraints",
            serde_json::to_string_pretty(&ctrl.constraints)?,
        )
    }
    if !ctrl.restraints.is_empty() {
        out.set(
            "ariadne_refinement_restraints",
            serde_json::to_string_pretty(&ctrl.restraints)?,
        )
    }
    let full = Model::make(&out, &mut Report::default()).context("invalid hydrogen model")?;
    formats::export(&out, &full, a, r)
}

pub(crate) fn for_job(
    clean: &mut Block,
    source: Option<&Block>,
    a: &Args,
    obs: &[Obs],
    exp: &crate::xprep::Experiment,
    r: &mut Report,
) -> Result<Controls> {
    let mut result = structural(clean, source, a, obs, exp.data.hklf, r)?;
    crate::shelx_controls::solvent(clean, source, a, obs, r)?;
    crate::shelx_controls::response(&mut result, source, a, &exp.data.format, r)?;
    Ok(result)
}
fn structural(
    clean: &mut Block,
    source: Option<&Block>,
    a: &Args,
    obs: &[Obs],
    hklf: u8,
    r: &mut Report,
) -> Result<Controls> {
    if a.shelx_controls {
        return crate::shelx_controls::translate_model(
            clean,
            source.context("missing model for SHELX controls")?,
            a,
            r,
        );
    }
    let mut result = extend(clean, a, Some((obs, hklf)), r)?;
    if a.hydrogen == "input"
        && let Some(b) = source
    {
        for (key, items) in [
            ("constraints", &mut result.constraints),
            ("restraints", &mut result.restraints),
        ] {
            let tag = format!("ariadne_refinement_{key}");
            if b.has(&tag) {
                *items = serde_json::from_str(b.get(&tag))
                    .with_context(|| format!("invalid embedded {tag}"))?;
                r.info(&tag, format!("{} records from model", items.len()));
            }
        }
    }
    Ok(result)
}
