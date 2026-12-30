//! Freeze experiment geometry. Each observation retains its own weight and
//! signed HKLF5 component list, including repeated intensity measurements.
use super::{
    cpu, links, restraints,
    special::{self, Projection},
};
use crate::{cif::Block, lattice::*, model::Model, reflection::Obs};
use anyhow::{Context, Result, ensure};
use serde_json::Value;
use std::collections::HashMap;
use std::f64::consts::TAU;

pub const ABSENT: i32 = -1;
#[derive(Clone, Copy, Default, Debug, PartialEq)]
#[repr(C)]
pub struct Point {
    pub h: [f64; 3], // radians per fractional coordinate
    pub shift: f64,
    pub q: [f64; 3], // 2pi A^-1
    pub pad: f64,
}
#[derive(Clone, Copy, Default, Debug, PartialEq)]
#[repr(C)]
pub struct Site {
    pub xyz: [f64; 3],
    pub occ: f64,
    pub l: [f64; 6], // lower triangle 11 22 33 21 31 32, U = L L^T
    pub fp: f64,
    pub fpp: f64,
    pub element: i32,
    pub pos: i32,
    pub mask: i32,
    pub adp: i32,
    pub iso: i32,
    pub occupancy: i32,
    pub order: i32,  // site stabilizer order
    pub upload: i32, // beginning of the compact physical state for CUDA
}
impl Site {
    pub fn tensor(&self) -> M {
        let [a, b, c, d, e, f] = self.l;
        let l = M::new(a, 0., 0., d, b, 0., e, f, c);
        l * l.transpose()
    }
    pub fn update(&mut self, x: &[f64]) {
        if self.pos >= 0 {
            let mut i = self.pos as usize;
            for j in 0..3 {
                if self.mask & (1 << j) != 0 {
                    self.xyz[j] += x[i];
                    i += 1
                }
            }
        }
        if self.adp >= 0 {
            let v = &x[self.adp as usize..];
            if self.iso != 0 {
                self.l[..3].fill((0.5 * v[0]).exp());
            } else {
                self.l = [v[0].exp(), v[1].exp(), v[2].exp(), v[3], v[4], v[5]];
            }
        }
        if self.occupancy >= 0 {
            self.occ = x[self.occupancy as usize]
        }
    }
    fn active(&self) -> bool {
        self.pos >= 0 || self.adp >= 0 || self.occupancy >= 0
    }
}
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Component {
    pub id: i32,
    pub domain: i32,
    /// Signed coefficient of this intensity in the whitened mode, or 1 for HKLF.
    pub projection: f64,
}
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Group {
    pub start: i32,
    pub end: i32,
    pub weight: f64,
    pub observed: f64,
    pub argument: f64,
}
#[derive(Clone, Debug, Default)]
pub struct Params {
    pub names: Vec<String>,
    pub start: Vec<f64>,
    pub lo: Vec<f64>,
    pub hi: Vec<f64>,
}
impl Params {
    pub(super) fn add(&mut self, name: String, value: f64, lo: f64, hi: f64) -> Result<i32> {
        ensure!(
            value.is_finite() && value >= lo && value <= hi,
            "invalid starting parameter {name}: {value}"
        );
        let j = self.start.len();
        self.names.push(name);
        self.start.push(value);
        self.lo.push(lo);
        self.hi.push(hi);
        Ok(j as i32)
    }
}
pub struct Plan {
    pub(super) mask: super::mask::ModelTerms,
    pub(super) correction: super::correction::Correction,
    pub(super) links: Option<links::Links>,
    pub(super) restraints: restraints::Set,
    pub(super) exact: Value,
    pub params: Params,
    pub(super) weighting: Option<super::weighting::Specification>,
    pub(super) starts: Vec<super::profile::Start>,
    pub sites: Vec<Site>,
    pub active: Vec<usize>,
    pub points: Vec<Point>,
    pub nsym: usize,
    /// Number of operators before folding, for site multiplicities.
    pub operations: usize,
    pub centric: bool,
    pub forms: Vec<[f64; 2]>,
    pub nelem: usize,
    pub components: Vec<Component>,
    pub joint: bool,
    pub roles: Vec<&'static str>,
    pub inverse_sigmas: Vec<f64>,
    pub(super) projections: Vec<Option<Projection>>,
    pub groups: Vec<Group>,
    pub fixed: Vec<[f64; 2]>,
    pub initial_scale: f64,
    pub scale_col: i32,
    pub domain_col: i32,
    pub fractions: Vec<f64>,
    pub warnings: Vec<String>,
    pub max_eval: usize,
    pub ftol: f64,
    pub xtol: f64,
    pub gtol: f64,
    pub rcond: f64,
}
#[derive(Clone)]
pub struct State {
    pub solvent: [f64; 2],
    pub response: [f64; 2],
    pub(super) tangent: Option<links::Tangent>,
    pub sites: Vec<Site>,
    pub scale: f64,
    pub fractions: Vec<f64>,
}
fn flag(b: &Block, key: &str, i: usize) -> Result<bool> {
    let key = format!("ariadne_atom_site_refine_{key}");
    match b.row(&key, i).to_ascii_lowercase().as_str() {
        "1" | "yes" | "true" => Ok(true),
        "0" | "no" | "false" => Ok(false),
        _ => anyhow::bail!("unknown _{key} flag at site {}", i + 1),
    }
}
impl Plan {
    pub fn create(b: &Block, m: &Model, obs: &[Obs], request: &Value) -> Result<Self> {
        Self::projected(b, m, obs, request, &[])
    }
    pub fn projected(
        b: &Block,
        m: &Model,
        obs: &[Obs],
        request: &Value,
        projection: &[f64],
    ) -> Result<Self> {
        ensure!(
            projection.is_empty()
                || projection.len() == obs.len() && projection.iter().all(|x| x.is_finite()),
            "invalid component projection"
        );
        let opt = &request["options"];
        let option = |name: &str, default: f64| -> Result<f64> {
            if opt.get(name).is_none() {
                return Ok(default);
            }
            let v = opt[name]
                .as_f64()
                .with_context(|| format!("invalid {name} option"))?;
            ensure!(v > 0. && v.is_finite(), "expected positive {name}");
            Ok(v)
        };
        let exact = request["constraints"].clone();
        let constraints = links::Parsed::parse(m, &exact)?;
        let restraints = restraints::Set::parse(m, &request["restraints"])?;
        if let Some(o) = opt.as_object() {
            for (k, v) in o {
                let valid = match k.as_str() {
                    "ftol" | "xtol" | "gtol" | "covariance_rcond" | "max_nfev" | "u_max"
                    | "u_min" | "scale" | "extinction" | "swat" | "refine_correction" => true,
                    "refine_scale" => v.is_boolean(),
                    "verbose" => v.as_u64() == Some(0),
                    "jacobian" => v == "analytic",
                    "origin_gauge" => v == "auto" || v == "none",
                    "weight_a" | "weight_b" => v.as_f64() == Some(0.),
                    "covariance_scale" => v == "absolute",
                    _ => false,
                };
                if !valid {
                    return Err(super::RequiresXl(k.clone()).into());
                }
            }
        }
        let max_eval = opt
            .get("max_nfev")
            .map_or(Some(300), Value::as_u64)
            .context("invalid max_nfev")? as usize;
        let rcond = option("covariance_rcond", 1e-9)?;
        ensure!(
            max_eval > 0 && rcond < 1.,
            "invalid maximum iterations or rank threshold"
        );
        ensure!(
            opt["refine_scale"] != false || !opt["scale"].is_null(),
            "fixed scale needs an explicit value"
        );
        let nsym = m.ops.len();
        ensure!(
            m.ops
                .iter()
                .all(|op| m.c.metric_error(op.rot.cast()) < 1e-9),
            "symmetry operations are not isometries in the supplied metric"
        );
        ensure!(
            !obs.is_empty() && obs.len() < i32::MAX as usize,
            "invalid contribution count"
        );
        let joint = request["action"] != "refine";
        let nd = if joint {
            obs.iter()
                .map(|o| o.batch.unsigned_abs() as usize)
                .max()
                .unwrap_or(0)
        } else {
            1
        };
        ensure!((1..=2048).contains(&nd), "invalid domain count");
        ensure!(
            nd == 1 || request["phase_relation"] == "same_phase_supported",
            "confirm common phase"
        );
        if let Some(s) = request.get("phase_relation") {
            ensure!(
                s == "single_phase" || s == "same_phase_supported",
                "unsupported phase relation"
            )
        }
        let fractions = if let Some(f) = request.get("domain_fractions") {
            serde_json::from_value::<Vec<f64>>(f.clone())?
        } else {
            vec![1. / nd as f64; nd]
        };
        let free = request
            .get("refine_domain_fractions")
            .map_or(Some(false), Value::as_bool)
            .context("refine_domain_fractions must be boolean")?
            && nd > 1;
        ensure!(
            fractions.len() == nd
                && fractions
                    .iter()
                    .all(|f| f.is_finite() && *f >= 0. && (!free || *f > 0.))
                && (fractions.iter().sum::<f64>() - 1.).abs() < 1e-10,
            "invalid domain simplex"
        );
        let mut warnings = vec![];
        let mut params = Params::default();
        let scattering = crate::scattering::Table::read(b)?;
        let mut els = vec![];
        let mut sites = Vec::new();
        let all_xyz = (0..m.atoms.len())
            .map(|i| flag(b, "xyz", i).map(|f| f || constraints.ride.contains(&i)))
            .collect::<Result<Vec<_>>>()?;
        let anchor = (0..m.atoms.len())
            .find(|i| !constraints.ride.contains(i))
            .context("no independent site")?;
        let gauge = if all_xyz.iter().all(|&x| x) && opt["origin_gauge"] != "none" {
            special::origin(&m.ops)
        } else {
            M::zeros()
        };
        if gauge.norm() > 1e-8 {
            warnings.push(format!(
                "Continuous origin fixed by {} ({} modes)",
                m.atoms[anchor].label,
                gauge.trace().round() as usize
            ));
        }
        let mut projections = Vec::with_capacity(m.atoms.len());
        let umin = option("u_min", 1e-6)?;
        let umax = option("u_max", 2.)?;
        ensure!(umin < umax, "invalid ADP limits");
        for (i, a) in m.atoms.iter().enumerate() {
            let label = &a.label;
            let pin = if i == anchor { gauge } else { M::zeros() };
            let projection = (a.mult != nsym)
                .then(|| Projection::new(m, i, all_xyz[i], pin, umin, umax))
                .transpose()?;
            let order = projection.as_ref().map_or(1, |q| q.order);
            let xyz = projection.as_ref().map_or(a.p, |q| q.xyz);
            let mask = if !all_xyz[i] {
                0
            } else if let Some(q) = &projection {
                q.pos.iter().fold(0i32, |v, (j, _)| v | 1 << j)
            } else if pin.norm() < 1e-9 {
                7
            } else {
                special::directions(M::identity(), pin)
                    .iter()
                    .fold(0i32, |v, (j, _)| v | 1 << j)
            };
            // Sum over the full space group, dividing *all* scattering
            // terms by the stabilizer order, preserving the true occupancy.
            let mut coeff = scattering.normal(b, a)?;
            for j in [0, 1, 2, 3, 8] {
                coeff[j] /= order as f64
            }
            let fp = b.n("ariadne_atom_site_f_prime", i) / order as f64;
            let fpp = b.n("ariadne_atom_site_f_double_prime", i) / order as f64;
            let scatter = (coeff, fp, fpp);
            let element = if let Some(e) = els.iter().position(|s| s == &scatter) {
                e
            } else {
                els.push(scatter);
                els.len() - 1
            };
            let mut site = Site {
                xyz: xyz.into(),
                occ: a.occ,
                fp,
                fpp,
                l: [0.; 6],
                element: element as i32,
                pos: ABSENT,
                adp: ABSENT,
                mask,
                iso: i32::from(a.aniso.is_none()),
                occupancy: ABSENT,
                order: order as i32,
                upload: 0,
            };
            if let Some(q) = &projection
                && (q.correction > 1e-8 || q.tensor_correction > 1e-8)
            {
                warnings.push(format!("{label} projected onto its site symmetry, shift {:.6} A, change in U {:.6} A^2",q.correction,q.tensor_correction))
            }
            projections.push(projection);
            ensure!(
                site.fp.is_finite() && site.fpp.is_finite() && (0.0..=1.).contains(&a.occ),
                "invalid site scattering/occupancy at {label}"
            );
            if mask != 0 {
                site.pos = params.start.len() as i32;
                for j in 0..mask.count_ones() {
                    params.add(
                        format!("{label}.position_mode[{j}]"),
                        0.,
                        f64::NEG_INFINITY,
                        f64::INFINITY,
                    )?;
                }
            }
            sites.push(site)
        }
        for (i, (site, a)) in sites.iter_mut().zip(&m.atoms).enumerate() {
            let free = flag(b, "u", i)? || constraints.ratio.contains(&i);
            let label = &a.label;
            let mut u = projections[i]
                .as_ref()
                .map_or(m.images[m.origin[i]].u, |q| q.u0);
            if free {
                let eig = u.symmetric_eigen();
                if eig.eigenvalues.min() < umin {
                    u = eig.eigenvectors
                        * M::from_diagonal(&eig.eigenvalues.map(|x| x.max(umin)))
                        * eig.eigenvectors.transpose();
                    warnings.push(format!(
                        "Raised {label} initial ADP eigenvalues to {umin} A^2"
                    ));
                }
                site.adp = params.start.len() as i32;
            }
            if site.iso != 0 {
                let iso = u[(0, 0)];
                ensure!(iso >= 0., "negative fixed Uiso at {label}");
                site.l[..3].fill(iso.sqrt());
                if free {
                    params.add(format!("{label}.log_Uiso"), iso.ln(), umin.ln(), umax.ln())?;
                }
            } else {
                let l = u
                    .cholesky()
                    .with_context(|| format!("invalid ADP at {label}"))?
                    .l();
                site.l = [
                    l[(0, 0)],
                    l[(1, 1)],
                    l[(2, 2)],
                    l[(1, 0)],
                    l[(2, 0)],
                    l[(2, 1)],
                ];
                if free && let Some(q) = &mut projections[i] {
                    ensure!(
                        u.symmetric_eigen().eigenvalues.max() <= umax + 1e-12,
                        "initial U exceeds limit at {label}"
                    );
                    q.u0 = u;
                    for (index, (k, _)) in q.adps.iter().enumerate() {
                        site.mask |= 1 << (3 + k);
                        params.add(
                            format!("{label}.U_mode[{index}]"),
                            0.,
                            f64::NEG_INFINITY,
                            f64::INFINITY,
                        )?;
                    }
                } else if free {
                    for (j, s) in ["log_L11", "log_L22", "log_L33", "L21", "L31", "L32"]
                        .iter()
                        .enumerate()
                    {
                        let (x, lo, hi) = if j < 3 {
                            (site.l[j].ln(), 0.5 * umin.ln(), 0.5 * umax.ln())
                        } else {
                            (site.l[j], -umax.sqrt(), umax.sqrt())
                        };
                        params.add(format!("{label}.{s}"), x, lo, hi)?;
                    }
                }
            }
        }
        for (i, site) in sites.iter_mut().enumerate() {
            if flag(b, "occupancy", i)? {
                site.occupancy =
                    params.add(format!("{}.occupancy", m.atoms[i].label), site.occ, 0., 1.)?
            }
        }
        ensure!(
            opt["refine_scale"] == false
                || constraints.anchors_scale()
                || sites.iter().any(|s| s.occupancy < 0 && s.occ > 0.),
            "fix a nonzero occupancy or specify an occupancy sum when refining scale"
        );
        ensure!(params.start.len() <= 12000, "too many site derivatives");
        let links = constraints.build(m, &mut sites, &projections, &mut params, umin, umax)?;

        let wl = b.num("diffrn_radiation_wavelength");
        let mut roles = Vec::new();
        let mut inverse_sigmas = Vec::new();
        let mut groups = Vec::new();
        let mut components = Vec::with_capacity(obs.len());
        let mut start = 0;
        let mut keys = HashMap::new();
        let mut points = Vec::new();
        let mut forms = Vec::new();
        let mut unique = vec![];
        for o in obs {
            ensure!(
                (!joint || o.batch != 0) && o.h.iter().all(|k| k.unsigned_abs() < 1_000_000),
                "invalid Miller index or domain at row {}",
                o.row
            );
            // A Friedel mate is not merged unless related by an actual space-group operation.
            let key = canonical(&m.ops, o.h, false);
            let id = *keys.entry(key).or_insert_with(|| {
                unique.push(key);
                unique.len() as i32 - 1
            });
            let projection = projection.get(components.len()).copied().unwrap_or(1.);
            components.push(Component {
                id,
                domain: if joint { o.batch.abs() - 1 } else { 0 },
                projection,
            });
            if !joint || o.batch > 0 {
                ensure!(
                    o.i.is_finite() && o.sig.is_finite() && o.sig > 0.,
                    "invalid measurement"
                );
                let end = components.len() as i32;
                roles.push(o.role());
                inverse_sigmas.push(1. / o.sig);
                let weight = if o.work() { 1. / o.sig } else { 0. };
                groups.push(Group {
                    start,
                    end,
                    weight,
                    observed: o.i,
                    argument: 0.,
                });
                start = end
            }
        }
        ensure!(
            start as usize == obs.len() && !groups.is_empty(),
            "incomplete HKLF5 group"
        );
        let mut work = vec![false; unique.len()];
        if !b.embedded("fab").is_empty() {
            for g in &groups {
                if g.weight > 0. {
                    for part in &components[g.start as usize..g.end as usize] {
                        work[part.id as usize] = true
                    }
                }
            }
        }
        let mask = super::mask::ModelTerms::prepare(b, m, &mut params, &unique, &work)?;
        if let Some(count) = mask.evidence["missing_work"].as_u64()
            && count > 0
        {
            warnings.push(format!(
                "{count} independent working indices have no FAB term, zero used for these terms"
            ));
        }
        let correction = super::correction::Correction::setup(opt, &mut params)?;
        if correction.mode != 0 {
            for g in &mut groups {
                g.argument = correction.argument(&m.c, obs[g.end as usize - 1].h, wl)?;
            }
        }
        let n = unique.len();
        let nelem = els.len();
        let orbit = super::orbit::Orbit::new(&m.ops);
        let operations = nsym;
        let nsym = orbit.representatives.len();
        let centric = orbit.inversion.is_some();
        ensure!(
            n * (nsym * 8 + 2 * nelem) < 140_000_000,
            "reflection plan exceeds 1 GiB"
        );
        ensure!(
            groups.len().saturating_mul(params.start.len() + nd) < 180_000_000,
            "Jacobian exceeds the native workspace"
        );
        for h in unique {
            let s2 = m.c.q(h).norm_squared() * 0.25;
            let (center, [re, im]) = orbit.phase(h);
            for &(t, fp, fpp) in &els {
                let mut f = t[8];
                for j in 0..4 {
                    f += t[j] * (-t[j + 4] * s2).exp()
                }
                ensure!(
                    f.is_finite(),
                    "non-finite factor at sin(theta)^2/lambda^2 = {s2}"
                );
                let a = f + fp;
                forms.push([a * re - fpp * im, a * im + fpp * re]);
            }
            for op in &orbit.representatives {
                let k = op.hkl(h);
                points.push(Point {
                    h: (vec(k) * TAU).into(),
                    shift: TAU * (op.phase24(h) as f64 / 24.) - center,
                    q: (m.c.q(k) * TAU).into(),
                    pad: 0.,
                });
            }
        }
        let active = sites
            .iter()
            .enumerate()
            .filter_map(|(i, s)| s.active().then_some(i))
            .collect::<Vec<_>>();
        ensure!(
            n.saturating_mul(nsym).saturating_mul(active.len()) < 90_000_000,
            "atomic contributions exceed the native workspace"
        );
        ensure!(
            params.start.len() + nd <= 6000,
            "parameter matrix exceeds native workspace"
        );
        ensure!(roles.contains(&"work"), "no working observations");
        let mut offset = 0;
        for &i in &active {
            let s = &mut sites[i];
            s.upload = offset;
            if s.pos >= 0 {
                offset += if s.order > 1 {
                    3
                } else {
                    (s.mask & 7).count_ones() as i32
                };
            }
            if s.adp >= 0 {
                offset += if s.iso != 0 { 1 } else { 6 }
            }
            if s.occupancy >= 0 {
                offset += 1
            }
        }
        let mut plan = Self {
            mask,
            correction,
            links,
            restraints,
            exact,
            params,
            joint,
            roles,
            projections,
            inverse_sigmas,
            weighting: None,
            starts: Vec::new(),
            sites,
            active,
            points,
            nsym,
            operations,
            centric,
            forms,
            nelem,
            components,
            groups,
            fixed: vec![[0.; 2]; n],
            initial_scale: 1.,
            scale_col: ABSENT,
            domain_col: ABSENT,
            fractions,
            warnings,
            max_eval,
            ftol: option("ftol", 1e-9)?,
            xtol: option("xtol", 1e-9)?,
            gtol: option("gtol", 1e-8)?,
            rcond,
        };
        let frozen = plan
            .sites
            .iter()
            .filter(|s| !s.active())
            .copied()
            .collect::<Vec<_>>();
        if !frozen.is_empty() {
            plan.fixed = cpu::factors(&plan, &frozen);
        }
        if plan.mask.col < 0 {
            plan.mask.apply(plan.mask.initial, &mut plan.fixed);
            plan.mask.table = Vec::new();
        }
        plan.initial_scale = if !opt["scale"].is_null() {
            option("scale", 1.)?
        } else {
            let state = plan
                .try_state(&plan.params.start)
                .context("invalid initial constrained site values")?;
            let factors = cpu::state_factors(&plan, &state);
            let (mut num, mut den) = (0., 0.);
            for group in &plan.groups {
                let intensity = plan
                    .components(group)
                    .iter()
                    .map(|c| {
                        let [re, im] = factors[c.id as usize];
                        c.projection * plan.fractions[c.domain as usize] * (re * re + im * im)
                    })
                    .sum::<f64>();
                let intensity = intensity
                    * correction
                        .apply(state.response, group.argument, intensity)
                        .multiplier
                    * group.weight;
                num += intensity * group.weight * group.observed;
                den += intensity * intensity;
            }
            ensure!(
                den > 0. && den.is_finite(),
                "initial model has no observable scattering"
            );
            (num / den).max(1e-12)
        };
        if opt["refine_scale"] != false {
            plan.scale_col = plan.params.add(
                "log_intensity_scale".into(),
                plan.initial_scale.ln(),
                -30.,
                30.,
            )?
        }
        if free {
            plan.domain_col = plan.params.start.len() as i32;
            for i in 1..nd {
                plan.params.add(
                    format!("domain_logit[{i}]"),
                    (plan.fractions[i] / plan.fractions[0]).ln(),
                    -30.,
                    30.,
                )?;
            }
        }
        if plan.links.is_some() || !plan.restraints.items.is_empty() {
            let state = plan
                .try_state(&plan.params.start)
                .context("invalid initial constrained parameterization")?;
            plan.restraints.evaluate(&plan, &state)?;
        }
        plan.starts.push(super::profile::Start {
            label: "input".into(),
            x: plan.params.start.clone(),
        });
        Ok(plan)
    }
    pub fn local_cols(&self) -> usize {
        if self.mask.col >= 0 {
            self.mask.col as usize
        } else if self.correction.col >= 0 {
            self.correction.col as usize
        } else if self.scale_col >= 0 {
            self.scale_col as usize
        } else if self.domain_col >= 0 {
            self.domain_col as usize
        } else {
            self.p()
        }
    }
    pub fn n_work(&self) -> usize {
        self.roles.iter().filter(|&&v| v == "work").count()
    }
    pub fn components(&self, g: &Group) -> &[Component] {
        &self.components[g.start as usize..g.end as usize]
    }
    pub fn site_symmetry(&self, m: &Model) -> Vec<Value> {
        self.projections
            .iter()
            .enumerate()
            .filter_map(|(i, q)| {
                q.as_ref()
                    .map(|v| v.describe(&m.atoms[i].label, &self.sites[i], self.operations))
            })
            .collect()
    }
    pub fn state(&self, x: &[f64]) -> State {
        self.try_state(x)
            .expect("accepted state must satisfy site symmetry and positive ADPs")
    }
    pub fn try_state(&self, x: &[f64]) -> Option<State> {
        let expanded;
        let (raw, tangent) = if let Some(map) = &self.links {
            let (v, t) = map.expand(self, x)?;
            expanded = v;
            (expanded.as_slice(), Some(t))
        } else {
            (x, None)
        };
        let sites = self
            .active
            .iter()
            .map(|&i| {
                let mut s = self.sites[i];
                if let Some(q) = &self.projections[i] {
                    q.update(&mut s, raw)?
                } else {
                    s.update(raw)
                }
                Some(s)
            })
            .collect::<Option<Vec<_>>>()?;
        let scale = if self.scale_col >= 0 {
            x[self.scale_col as usize].exp()
        } else {
            self.initial_scale
        };
        let mut fractions = self.fractions.clone();
        if self.domain_col >= 0 {
            fractions[0] = 1.;
            for (f, v) in fractions[1..]
                .iter_mut()
                .zip(&x[self.domain_col as usize..])
            {
                *f = v.exp()
            }
            let sum = fractions.iter().sum::<f64>();
            for f in &mut fractions {
                *f /= sum;
            }
        }
        Some(State {
            sites,
            scale,
            fractions,
            tangent,
            solvent: self.mask.parameters(x),
            response: self.correction.values(x),
        })
    }
    pub fn p(&self) -> usize {
        self.params.start.len()
    }
    pub fn n(&self) -> usize {
        self.fixed.len()
    }
    pub fn threads(&self) -> usize {
        let work = self
            .n()
            .saturating_mul(self.nsym)
            .saturating_mul(self.sites.len());
        std::thread::available_parallelism()
            .map_or(1, usize::from)
            .min(8)
            .min(work.div_ceil(50_000).max(1))
    }
}
