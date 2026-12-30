//! F(h) = sum_j occ_j (f0_j + f'_j + i f''_j) exp(-2π² qᵀ U q) exp(+2πi h·x).
//! Keep the model, file and observed scales separate.
use crate::{
    cif::Block,
    lattice::*,
    model::*,
    options::Args,
    reflection::{Data, Obs},
    report::Report,
    validation::{grade, weights},
};
use anyhow::{Context, Result, ensure};
use rustfft::num_complex::Complex64;
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, HashMap, HashSet},
    f64::consts::{PI, TAU},
};
pub type C = Complex64;
pub struct Scatter<'a> {
    m: &'a Model,
    factors: Vec<([f64; 9], C)>,
    which: Vec<usize>,
    site_dispersion: Vec<C>,
    pub motif: crate::motif::Motif,
}
impl<'a> Scatter<'a> {
    pub fn new(m: &'a Model, b: &Block, wavelength: f64, r: &mut Report) -> Result<Self> {
        let table = crate::scattering::Table::read(b)?;
        let mut factors = Vec::new();
        let mut ids = HashMap::new();
        let mut sources = BTreeMap::new();
        let mut distinct = HashMap::new();
        let mut labels = vec![];
        let mut site_dispersion = vec![];
        let mut custom = BTreeMap::new();
        let mut normal = Vec::new();
        for atom in &m.atoms {
            let t = table.normal(b, atom)?;
            let (u, v, source) = table.dispersion(b, atom, wavelength);
            let z = C::new(u, v);
            let n = factors.len();
            let index = *ids.entry(t.map(f64::to_bits)).or_insert(n);
            if n == index {
                factors.push((t, z))
            }
            let name = b.row("atom_site_type_symbol", atom.row);
            sources
                .entry(if name.is_empty() {
                    atom.el.as_str()
                } else {
                    name
                })
                .or_insert_with(|| json!({"source":source,"real":u,"imaginary":v}));
            if z != factors[index].1 {
                custom.insert(&atom.label, json!({"real":u,"imaginary":v,"source":source}));
            }
            site_dispersion.push(z);
            normal.push(index);
            let n = distinct.len();
            labels.push(
                *distinct
                    .entry((index, u.to_bits(), v.to_bits()))
                    .or_insert(n),
            );
        }
        ensure!(
            factors.len() <= 256,
            "more than 256 distinct atomic scattering series"
        );
        table.describe(r);
        r.count(
            "dispersion_elements",
            sources
                .values()
                .filter(|v| v["real"] != 0. || v["imaginary"] != 0.)
                .count(),
        );
        r.put("dispersion", sources);
        r.info(
            "scattering_model",
            if table.custom() {
                "Explicit Cromer–Mann with IT92 defaults, harmonic displacement"
            } else {
                "IT92 neutral atoms, harmonic displacement"
            },
        );
        let zero = m.atoms.iter().filter(|x| x.u.is_none()).count();
        if zero > 0 {
            r.note(format!(
                "Zero displacement used for {zero} sites without ADP"
            ))
        }
        let which = m
            .images
            .iter()
            .map(|im| normal[im.site])
            .collect::<Vec<_>>();
        if !custom.is_empty() {
            r.put("site_dispersion", custom)
        }
        let classes = m
            .images
            .iter()
            .map(|im| labels[im.site])
            .collect::<Vec<_>>();
        let motif = crate::motif::Motif::new(m, &classes);
        Ok(Self {
            m,
            factors,
            which,
            motif,
            site_dispersion,
        })
    }
    pub fn fc(&self, h: H) -> C {
        let (normal, dispersion) = self.parts(h);
        normal + dispersion
    }
    pub fn describe(&self, r: &mut Report) {
        r.put("structure_factor_kernel",json!({"axial_repeats":self.motif.periods,"sites_summed":self.motif.sites.len(),"sites_in_cell":self.m.images.len(),"multiplicity":self.motif.multiplicity,"model":"Four-Gaussian X-ray factors + anomalous dispersion, Cartesian displacement tensors"}))
    }
    /// Each output owns a disjoint slice. Keep the summation order of
    /// atomic terms fixed regardless of the number of available CPUs.
    pub fn batch(&self, h: &[H]) -> Vec<(C, C)> {
        let mut values = vec![(C::default(), C::default()); h.len()];
        let work = h.len().saturating_mul(self.motif.sites.len());
        let n = if work < 180_000 || h.len() < 32 {
            1
        } else {
            std::thread::available_parallelism()
                .map_or(1, usize::from)
                .min(8)
                .min(work.div_ceil(90_000))
        };
        let calc = |src: &[H], dst: &mut [(C, C)]| {
            for (&k, val) in src.iter().zip(dst) {
                *val = self.parts(k)
            }
        };
        if n == 1 {
            calc(h, &mut values)
        } else {
            let size = h.len().div_ceil(n);
            std::thread::scope(|scope| {
                for (src, dst) in h.chunks(size).zip(values.chunks_mut(size)) {
                    scope.spawn(move || calc(src, dst));
                }
            });
        }
        values
    }
    fn parts(&self, h: H) -> (C, C) {
        if !self.motif.allowed(h) {
            return (C::default(), C::default());
        }
        let q = self.m.c.q(h);
        let st2 = q.norm_squared() * 0.25;
        let mut factors = [0.; 256];
        for (i, (t, _)) in self.factors.iter().enumerate() {
            let mut f = t[8];
            for j in 0..4 {
                f += t[j] * (-t[j + 4] * st2).exp()
            }
            factors[i] = f;
        }
        let h = vec(h);
        let mut total = C::default();
        let mut dispersion = C::default();
        for &i in &self.motif.sites {
            let im = &self.m.images[i];
            let x = &self.m.atoms[im.site];
            let a = x.occ * (-2. * PI * PI * q.dot(&(im.u * q))).clamp(-700., 10.).exp();
            let (sin, cos) = (TAU * h.dot(&im.p)).sin_cos();
            let atom = C::new(a * cos, a * sin);
            total += factors[self.which[i]] * atom;
            dispersion += self.site_dispersion[im.site] * atom
        }
        (
            total * self.motif.multiplicity,
            dispersion * self.motif.multiplicity,
        )
    }
}
#[derive(Debug)]
pub struct Calc {
    pub obs: Vec<Obs>,
    pub coeff: Vec<C>,
    pub normal: Vec<C>,
    pub scale: f64,
    pub absolute_scale: Option<f64>,
}
/// A solvent term transforms as F(h) at a symmetry-related index, with a
/// conjugation only for a Friedel mate. Resolve a single representative per
/// orbit so both full-sphere and ASU-only .fab tables work.
#[derive(Default)]
pub(crate) struct SolventTerms {
    factors: HashMap<H, C>,
    pub scale: f64,
    pub displacement: f64,
    pub friedel: bool,
    pub fitted: usize,
}
impl SolventTerms {
    fn key(ops: &[Op], h: H, friedel: bool) -> (H, C, bool) {
        let k = canonical(ops, h, friedel);
        let mut v = (k, C::new(1., 0.), false);
        for op in ops {
            let t = op.hkl(h);
            if t == k || friedel && t.map(|n| -n) == k {
                v.1 = C::from_polar(1., -TAU * op.phase24(h) as f64 / 24.);
                v.2 = t != k;
                break;
            }
        }
        v
    }
    pub fn bare(&self, m: &Model, h: H) -> Option<C> {
        if self.factors.is_empty() {
            return None;
        }
        let (k, phase, conj) = Self::key(&m.ops, h, self.friedel);
        let f = *self.factors.get(&k)?;
        let g = if conj { f.conj() } else { f };
        Some(g * phase.conj())
    }
    pub fn get(&self, m: &Model, h: H) -> Option<C> {
        Some(
            self.bare(m, h)?
                * self.scale
                * (-2. * PI * PI * self.displacement * m.c.q(h).norm_squared()).exp(),
        )
    }
    pub fn count(&self) -> usize {
        self.factors.len()
    }
    pub fn controls(b: &Block) -> Result<(Self, bool)> {
        let mut t = Self {
            scale: 1.,
            friedel: true,
            ..Self::default()
        };
        if b.has("ariadne_abin_scale") {
            t.scale = b.num("ariadne_abin_scale");
            t.displacement = b.num("ariadne_abin_u");
            t.fitted = b.get("ariadne_abin_fitted").parse()?;
            ensure!(
                t.fitted <= 2 && t.scale.is_finite() && t.displacement.is_finite(),
                "invalid embedded partial-factor model"
            );
            t.friedel = b.get("ariadne_abin_friedel") != "no";
            return Ok((t, true));
        }
        let mut vars = Vec::new();
        let mut abin = None;
        for (_, body) in crate::formats::records(b.embedded("res")) {
            let mut a = body.split_whitespace();
            match a.next().unwrap().to_ascii_uppercase().as_str() {
                "ABIN" => {
                    ensure!(abin.is_none(), "duplicate ABIN records");
                    abin = Some(a.map(str::parse::<i32>).collect::<Result<Vec<_>, _>>()?)
                }
                "FVAR" => vars.extend(a.map(crate::cif::number)),
                _ => {}
            }
        }
        let Some(fields) = abin else {
            return Ok((t, false));
        };
        ensure!(fields.len() <= 2, "ABIN expects up to two variable numbers");
        for (i, &k) in fields.iter().enumerate() {
            if i == 0 && k < 0 {
                t.friedel = false
            }
            let j = k.unsigned_abs() as usize;
            if j == 0 {
                continue;
            }
            ensure!(
                j >= 2
                    && i == t.fitted
                    && (i == 0 || k > 0 && j != fields[0].unsigned_abs() as usize),
                "ABIN requires distinct scale and displacement FVAR indices after the overall scale"
            );
            let v = *vars
                .get(j - 1)
                .with_context(|| format!("missing ABIN variable {j}"))?;
            if i == 0 {
                t.scale = v
            } else {
                t.displacement = v
            }
            t.fitted += 1;
        }
        ensure!(
            t.scale.is_finite() && t.displacement.is_finite(),
            "invalid ABIN model"
        );
        Ok((t, true))
    }
    pub fn store(&self, b: &mut Block) {
        b.set("ariadne_abin_scale", self.scale);
        b.set("ariadne_abin_U", self.displacement);
        b.set("ariadne_abin_fitted", self.fitted);
        b.set(
            "ariadne_abin_friedel",
            if self.friedel { "yes" } else { "no" },
        );
    }
    pub fn read(b: &Block, m: &Model) -> Result<Self> {
        let text = b.embedded("fab");
        if text.is_empty() {
            return Ok(Self::default());
        }
        let (mut terms, _) = Self::controls(b)?;
        for (i, l) in text.lines().enumerate() {
            let l = l.trim();
            if l.starts_with('_') || l.eq_ignore_ascii_case("loop_") {
                break;
            }
            if l.is_empty() && !terms.factors.is_empty() {
                break;
            }
            if l.is_empty() || l.starts_with(['#', '!']) {
                continue;
            }
            let mut a = l.split_whitespace();
            let mut h = [0i32; 3];
            for k in &mut h {
                *k = a
                    .next()
                    .and_then(|x| x.parse().ok())
                    .filter(|n: &i32| n.unsigned_abs() < 100001)
                    .with_context(|| format!("invalid FAB index, line {}", i + 1))?
            }
            if h == [0; 3] {
                break;
            }
            let mut next = || {
                a.next()
                    .and_then(|x| x.parse::<f64>().ok())
                    .filter(|x| x.is_finite())
                    .with_context(|| format!("invalid FAB coefficient, line {}", i + 1))
            };
            let f = C::new(next()?, next()?);
            if extinct(&m.ops, h) {
                continue;
            }
            let (k, phase, conj) = Self::key(&m.ops, h, terms.friedel);
            let f = f * phase;
            terms
                .factors
                .entry(k)
                .or_insert(if conj { f.conj() } else { f });
        }
        ensure!(!terms.factors.is_empty(), "empty embedded FAB loop");
        Ok(terms)
    }
}
pub fn weight(x: &Obs, fc2: f64, w: [f64; 2]) -> f64 {
    let p = (x.i.max(0.) + 2. * fc2) / 3.;
    let v = x.sig.powi(2) + (w[0] * p).powi(2) + w[1] * p;
    if v > 0. && x.sig > 0. { 1. / v } else { 0. }
}
pub fn enumerate(c: &Cell, ops: &[Op], resolution: f64, friedel: bool) -> Result<Vec<H>> {
    enumerate_subgrid(c, ops, resolution, friedel, [1; 3])
}
pub fn enumerate_subgrid(
    c: &Cell,
    ops: &[Op],
    resolution: f64,
    friedel: bool,
    step: H,
) -> Result<Vec<H>> {
    ensure!(
        resolution > 0. && resolution.is_finite(),
        "invalid resolution"
    );
    let size: H =
        std::array::from_fn(|j| ((c.p[j] / resolution + 1e-6) / step[j] as f64).floor() as i32);
    ensure!(
        size.iter().fold(1., |n, x| n * (2. * (*x as f64) + 1.)) < 45_000_000.,
        "reciprocal enumeration exceeds 45 million indices"
    );
    let mut out = Vec::new();
    let limit = 1. / resolution.powi(2) + 1e-10;
    for i in -size[0]..=size[0] {
        for j in -size[1]..=size[1] {
            for k in -size[2]..=size[2] {
                let h = [i * step[0], j * step[1], k * step[2]];
                if h == [0; 3] || friedel && h > [0; 3] || c.q(h).norm_squared() > limit {
                    continue;
                }
                if ops.iter().all(|op| {
                    let t = op.hkl(h);
                    t >= h && (!friedel || t.map(|v| -v) >= h) && (t != h || op.phase24(h) == 0)
                }) {
                    out.push(h)
                }
            }
        }
    }
    Ok(out)
}
fn coverage(
    m: &Model,
    b: &Block,
    obs: &[Obs],
    r: &mut Report,
    full: bool,
    wl: f64,
    scatter: &Scatter<'_>,
) -> Result<()> {
    let mut merged = HashSet::new();
    let mut separate = HashSet::new();
    let (mut min, mut max) = (f64::INFINITY, 0_f64);
    for o in obs {
        let s = 0.5 / m.c.d(o.h);
        min = min.min(s);
        max = max.max(s);
        merged.insert(canonical(&m.ops, o.h, true));
        separate.insert(canonical(&m.ops, o.h, false));
    }
    r.count("unique_Friedel_merged", merged.len());
    r.count("unique_Friedel_separate", separate.len());
    if r.info.get("mode").is_some_and(|s| s == "experiment") {
        crate::validation::data_ratio(b, m, merged.len() as f64, r)
    }
    let target = b.num("diffrn_reflns_theta_max").to_radians().sin() / wl;
    let min_stol = b.num("diffrn_reflns_theta_min").to_radians().sin() / wl;
    let actual_theta = (max * wl).asin().to_degrees();
    let theta_diff = (actual_theta - b.num("diffrn_reflns_theta_max")).abs();
    if theta_diff > 0.1 {
        r.plat(
            920,
            grade(theta_diff, [0.1, 0.5, 99.]),
            format!(
                "FCF theta(max) {actual_theta:.4} vs CIF {:.4} deg",
                b.num("diffrn_reflns_theta_max")
            ),
        )
    }
    let min = if min_stol.is_finite() { min_stol } else { min };
    let end = if target > 0. && target.is_finite() {
        target
    } else {
        max
    };
    let expected = enumerate(&m.c, &m.ops, 0.5 / end, true)?;
    let mut inner = 0;
    let mut missing: [Vec<H>; 3] = Default::default();
    let (mut measured, mut possible, mut pairs) = (0, 0, 0);
    let mut strongest = Vec::new();
    let mut hmax = [0; 3];
    let c = m.ops.iter().any(|o| o.rot == -IM::identity());
    for &h in &expected {
        for op in &m.ops {
            let k = op.hkl(h);
            for i in 0..3 {
                hmax[i] = hmax[i].max(k[i].abs())
            }
        }
        let s = 0.5 / m.c.d(h);
        if s <= 0.600001 && s >= min - 0.00001 {
            inner += 1
        }
        if !merged.contains(&h) {
            let i = if s < min - 0.00001 {
                0
            } else if s <= 0.600001 {
                1
            } else {
                2
            };
            let h = h.map(|x| -x);
            missing[i].push(h);
            if (s <= 0.600001 || full) && strongest.len() < 50000 {
                strongest.push((scatter.fc(h).norm_sqr(), h))
            }
        } else {
            measured += 1
        }
        if !c {
            let a = canonical(&m.ops, h, false);
            let b = canonical(&m.ops, h.map(|v| -v), false);
            if a != b {
                possible += 1;
                if separate.contains(&a) && separate.contains(&b) {
                    pairs += 1
                }
            }
        }
    }
    r.count("unique_expected_Friedel_merged", expected.len());
    r.count("unique_measured_in_range", measured);
    r.metric("observed_coverage", measured as f64 / expected.len() as f64);
    r.put("expected_max_hkl", hmax);
    // Measured limits refer to the acquisition setting. Deposited
    // merged indices can be any representative of the Laue orbit.
    // A rectangular box enclosing the measured set need only contain
    // *one* member of each orbit. Keep all three ranges auditable.
    let limits: [f64; 3] = std::array::from_fn(|i| {
        let axis = ["h", "k", "l"][i];
        b.num(&format!("diffrn_reflns_limit_{axis}_min"))
            .abs()
            .max(b.num(&format!("diffrn_reflns_limit_{axis}_max")).abs())
    });
    let mut raw = [0; 3];
    let mut expanded = [0; 3];
    let mut excluded = [0; 3];
    let mut outside = 0usize;
    let mut rotations = Vec::new();
    for op in &m.ops {
        if !rotations
            .iter()
            .any(|o: &&Op| o.rot == op.rot || o.rot == -op.rot)
        {
            rotations.push(op)
        }
    }
    for o in obs {
        let mut fits = false;
        let mut best = (f64::INFINITY, [0; 3]);
        for i in 0..3 {
            raw[i] = raw[i].max(o.h[i].abs())
        }
        for op in &rotations {
            let h = op.hkl(o.h).map(i32::abs);
            let mut excess = 0.;
            for i in 0..3 {
                expanded[i] = expanded[i].max(h[i]);
                excess += (h[i] as f64 - limits[i]).max(0.);
            }
            if excess == 0. {
                fits = true
            }
            if excess < best.0 {
                best = (excess, h)
            }
        }
        if !fits {
            outside += 1;
            for i in 0..3 {
                if best.1[i] as f64 > limits[i] {
                    excluded[i] = excluded[i].max(best.1[i])
                }
            }
        }
    }
    r.put(
        "index_limits",
        json!({"stored_abs_max":raw,"symmetry_abs_max":expanded,
        "reported_abs_max":limits,"orbits_outside_box":outside,"theoretical_abs_max":hmax}),
    );
    for (i, axis) in ["h", "k", "l"].iter().enumerate() {
        let obs_max = expanded[i];
        let missing_extent = (hmax[i] - obs_max).abs();
        if missing_extent > 1 {
            r.plat(956+i,'G',format!("Expected vs observed symmetry-expanded maximum |{axis}| differs by {missing_extent} units"));
            r.evidence(json!({"axis":axis,"difference":missing_extent,"theoretical":hmax[i],"stored":raw[i],"expanded":obs_max}))
        }
        let lim = limits[i];
        if !lim.is_finite() {
            continue;
        }
        let delta = (lim - hmax[i] as f64).abs();
        let diff = (lim - obs_max as f64).max(excluded[i] as f64 - lim);
        if delta > 1.0 {
            r.plat(
                950 + i,
                'G',
                format!("Expected max |{axis}| {} vs reported {lim}", hmax[i]),
            )
        }
        if diff > 1.0 || r.current() && diff > 0.5 {
            let shown = if excluded[i] > 0 {
                excluded[i]
            } else {
                obs_max
            };
            let level = if !r.scientific() || diff < 1.5 {
                'G'
            } else {
                'C'
            };
            r.plat(
                953 + i,
                level,
                format!("Equivalent FCF max |{axis}| {shown} vs reported {lim}"),
            );
            r.evidence(json!({"axis":axis,"difference":diff,"stored":raw[i],"expanded":expanded[i],"reported":lim,"outside_box":outside}))
        }
    }
    for (j, list) in missing.iter_mut().enumerate() {
        if list.is_empty() {
            continue;
        }
        list.sort_by(|a, b| m.c.d(*b).total_cmp(&m.c.d(*a)));
        let n = list.len();
        r.count(&format!("missing_{}", ["low", "standard", "outer"][j]), n);
        if j == 1 && n == 1 {
            continue;
        }
        let level = match j {
            0 if r.era() >= 201307 && n < 5 => 'G',
            0 => grade(n as f64, [0., 10., 50.]),
            1 if inner > 0 => grade(100. * n as f64 / inner as f64, [-1., 5., 999.]),
            2 if r.era() >= 201206 => 'G',
            _ => 'C',
        };
        r.plat(
            910 + j,
            level,
            format!(
                "{n} missing reflections {}",
                [
                    "below theta_min",
                    "through sin(theta)/lambda = 0.60 A^-1",
                    "above sin(theta)/lambda = 0.60 A^-1"
                ][j]
            ),
        );
        r.evidence(json!({"count":n,"hkl":&list[..n.min(if full{10000}else{20})]}))
    }
    let max_fc2 = obs.iter().filter_map(|x| x.fc2).fold(0., f64::max);
    if max_fc2 > 0. {
        let large = strongest
            .iter()
            .filter(|(q, h)| *q > max_fc2 && 0.5 / m.c.d(*h) <= 0.600001)
            .map(|x| x.1)
            .collect::<Vec<_>>();
        if !large.is_empty() {
            r.plat(
                913,
                if r.current() && large.len() <= 3 {
                    'G'
                } else {
                    'C'
                },
                format!(
                    "{} missing reflections above maximum Fc² of the measured set",
                    large.len()
                ),
            );
            r.evidence(json!({"hkl":large,"measured_max_Fc2":max_fc2}))
        }
    }
    if full {
        strongest.sort_by(|x, y| y.0.total_cmp(&x.0));
        r.put(
            "strong_missing",
            strongest
                .iter()
                .take(50)
                .map(|(v, h)| json!({"hkl":h,"Fc2":v,"d_A":m.c.d(*h)}))
                .collect::<Vec<_>>(),
        )
    }
    if possible > 0 {
        let coverage = pairs as f64 / possible as f64;
        r.metric("Bijvoet_pair_coverage", coverage);
        r.count("Bijvoet_pairs", pairs);
        // A terminating HKLF5 index labels a measured total. Complete
        // Friedel pairs cannot be inferred from its LIST 4 row alone.
        if r.info.get("refinement_hklf").is_some_and(|s| s == "5") {
            r.info(
                "Bijvoet_pair_scope",
                "terminating indices in the FCF, including overlaps",
            );
        } else if pairs == 0 {
            r.plat(914, 'C', "No Friedel pairs measured")
        } else if coverage < 0.8 {
            r.plat(
                915,
                grade(100. * (1. - coverage), [20., 50., 100.]),
                format!("Friedel pair coverage {:.1}%", coverage * 100.),
            )
        }
    }
    // Equal-volume shells on a fixed reciprocal scale make the cutoff
    // test independent of the resolution recorded in the CIF header.
    let mut shells = [[0usize; 3]; 20];
    let mut beyond = false;
    for o in obs {
        let stol = 0.5 / m.c.d(o.h);
        let idx = (10. * (stol * 1.5418).powi(3)).floor() as usize;
        if idx >= shells.len() {
            beyond = true;
            continue;
        }
        let row = &mut shells[idx];
        row[0] += 1;
        if r.scientific() {
            if o.sig > 0. && o.sig.is_finite() {
                row[1] += 1;
                if o.i >= 2. * o.sig {
                    row[2] += 1
                }
            }
        } else {
            let i = if o.i > 0. { o.i } else { 1. };
            let sigma = if o.sig > 0. { o.sig } else { i.sqrt() };
            row[1] += 1;
            if i / sigma >= 2. {
                row[2] += 1
            }
        }
    }
    let bounds = |i: usize| (i as f64 * 0.1).cbrt() / 1.5418;
    let mut max_fraction = 0_f64;
    let mut outer = None;
    let mut rows = Vec::new();
    for (i, &[n, usable, observed]) in shells.iter().enumerate() {
        if n == 0 {
            continue;
        }
        let fraction = observed as f64 / usable as f64;
        let detail = json!({"shell":i+1,"stol_min_Ainv":bounds(i),"stol_max_Ainv":bounds(i+1),
            "rows":n,"usable":usable,"I_over_sigma_ge_2":observed,"observed_fraction":opt(fraction)});
        if usable > 0 {
            max_fraction = max_fraction.max(fraction)
        }
        outer = Some((i + 1, fraction, detail.clone()));
        rows.push(detail)
    }
    if full {
        r.put("validation_shells", &rows)
    }
    if let Some((number, fraction, detail)) = outer {
        r.metric("outer_observed_fraction", fraction);
        r.metric("max_observed_fraction", max_fraction);
        if !beyond && number <= 8 && fraction > 0.30 {
            r.plat(
                909,
                'G',
                format!(
                    "Outer shell {number} has {:.1}% of measurements with I/σ(I) ≥ 2",
                    fraction * 100.
                ),
            );
            r.evidence(detail)
        }
        if !beyond && max_fraction < 0.75 && shells.iter().any(|s| s[1] > 0) {
            r.plat(
                908,
                'G',
                format!(
                    "Maximum shell fraction with I/σ(I) ≥ 2 is {:.1}%",
                    max_fraction * 100.
                ),
            );
            r.evidence(json!({"shells":rows,"fraction":max_fraction}))
        }
    }
    Ok(())
}
pub fn calculate(m: &Model, b: &Block, data: &Data, a: &Args, r: &mut Report) -> Result<Calc> {
    let source = data.single()?;
    let subset;
    let obs = if source.iter().any(|o| !o.work()) {
        subset = source
            .iter()
            .filter(|o| o.work())
            .cloned()
            .collect::<Vec<_>>();
        r.count(
            "reserved_or_excluded_reflections",
            source.len() - subset.len(),
        );
        subset.as_slice()
    } else {
        source
    };
    ensure!(!obs.is_empty(), "no working reflections");
    let wl = a
        .wavelength
        .unwrap_or_else(|| b.num("diffrn_radiation_wavelength"));
    let scatter = Scatter::new(m, b, wl, r)?;
    if a.full {
        scatter.describe(r)
    }
    let mut cache = HashMap::new();
    let mut indices = Vec::new();
    for o in obs {
        cache.entry(o.h).or_insert_with(|| {
            indices.push(o.h);
            indices.len() - 1
        });
    }
    let work = indices
        .iter()
        .filter(|&&h| scatter.motif.allowed(h))
        .count()
        .saturating_mul(scatter.motif.sites.len());
    ensure!(
        work < 800_000_000,
        "structure factor calculation exceeds operation budget"
    );
    let parts = scatter.batch(&indices);
    let solvent = if a.command == "squeeze" {
        SolventTerms::default()
    } else {
        SolventTerms::read(b, m)?
    };
    let mut corrected = 0usize;
    let (normal, coeff): (Vec<_>, Vec<_>) = obs
        .iter()
        .map(|o| {
            let (f, disp) = parts[cache[&o.h]];
            let sol = solvent.get(m, o.h);
            if sol.is_some() {
                corrected += 1
            }
            let f = f + sol.unwrap_or_default();
            (f, f + disp)
        })
        .unzip();
    if !solvent.factors.is_empty() {
        r.count("FAB_independent_terms", solvent.factors.len());
        r.count("FAB_corrected_rows", corrected);
        r.metric("ABIN_scale", solvent.scale);
        r.metric("ABIN_U_A2", solvent.displacement);
        if corrected < obs.len() {
            r.note(format!("{} rows had no FAB term", obs.len() - corrected))
        }
    }
    let (mut xy, mut xx, mut xf, mut ff) = (0., 0., 0., 0.);
    for (o, f) in obs.iter().zip(&coeff) {
        let fc = f.norm();
        xy += fc * o.fo();
        xx += f.norm_sqr();
        if let Some(v) = o.fc2 {
            xf += fc * v.sqrt();
            ff += f.norm_sqr()
        }
    }
    ensure!(
        xy > 1e-14 && xx > 1e-14,
        "no nonzero overlap of measured and model amplitudes"
    );
    let scale = xy / xx;
    let file_scale = if ff > 0. { xf / ff } else { scale };
    r.metric("Fc_scale_to_Fo", scale);
    r.metric("Fc_scale_to_file", file_scale);
    r.count("Fc_rows", obs.len());
    let scale = if file_scale > 0. && ff > 0. && a.mode == "experiment" {
        file_scale
    } else {
        scale
    };
    r.metric("Fc_working_scale", scale);
    let mut sums = [[0.; 2]; 3];
    let mut wr = [[0.; 3]; 2];
    let mut gt = 0;
    let w = weights(b);
    let mut outliers = Vec::new();
    let mut residuals = Vec::new();
    let mut beamstop = Vec::new();
    let mut deficit = Vec::new();
    let mut by_shell = [[0.; 3]; 10];
    let smax = obs.iter().map(|o| 0.5 / m.c.d(o.h)).fold(0., f64::max);
    let mut negative = 0;
    let mut strongneg = 0;
    let mut badsigma = 0;
    for (o, f) in obs.iter().zip(&coeff) {
        let fo = o.fo();
        let fmodel = scale * f.norm();
        let diff = (fo - fmodel).abs();
        let calc = fmodel * fmodel;
        let stol = 0.5 / m.c.d(o.h);
        let shell = ((10. * (stol / smax).powi(3)) as usize).min(9);
        by_shell[shell][0] += o.i;
        by_shell[shell][1] += calc;
        by_shell[shell][2] += 1.;
        sums[0][0] += diff;
        sums[0][1] += fo;
        if o.strong(2.) {
            sums[1][0] += diff;
            sums[1][1] += fo;
            gt += 1
        }
        if let Some(z) = o.fc2 {
            sums[2][0] += (z.sqrt() - file_scale * f.norm()).abs();
            sums[2][1] += z.sqrt()
        }
        if o.i < 0. {
            negative += 1;
            if o.sig > 0. && o.i < -2. * o.sig {
                strongneg += 1
            }
        }
        if !o.sig.is_finite() || o.sig <= 0. {
            badsigma += 1
        }
        let mut scores = [None; 2];
        for (j, v) in [Some(calc), o.fc2].into_iter().enumerate() {
            if let Some(fc2) = v
                && let Some(w) = w
            {
                let weight = weight(o, fc2, w);
                if weight > 0. {
                    let z = (o.i - fc2) * weight.sqrt();
                    wr[j][0] += z * z;
                    wr[j][1] += weight * o.i * o.i;
                    wr[j][2] += 1.;
                    scores[j] = Some(z)
                }
            }
        }
        let z = scores[1].or(scores[0]);
        let file_or_model = o.fc2.unwrap_or(calc);
        let source = if o.fc2.is_some() { "FCF" } else { "IAM" };
        let z_i = if o.sig > 0. && o.sig.is_finite() {
            opt((o.i - file_or_model) / o.sig)
        } else {
            None
        };
        let theta = if wl > 0. && stol * wl <= 1. {
            Some((stol * wl).asin().to_degrees())
        } else {
            None
        };
        let excluded = if matches!(o.status.as_str(), "x" | "X") {
            Some("excluded_by_source")
        } else if matches!(o.status.as_str(), "f" | "F") {
            Some("reserved_free_set")
        } else if z_i.is_none() {
            Some("invalid_sigma")
        } else if file_or_model <= 0. {
            Some("nonpositive_Fc2")
        } else {
            None
        };
        let eligible = excluded.is_none();
        let z_screen = if w.is_some() { z } else { z_i };
        let proof = || {
            json!({"hkl":o.h,"row":o.row,"Iobs":o.i,"sigma_I":opt(o.sig),"Icalc":file_or_model,
            "Fc2_source":source,"z":z,"z_unweighted":z_i,"z_IAM":scores[0],"theta_deg":theta,
            "weight":w.map(|params|weight(o,file_or_model,params)),"weights_ab":w,
            "status":o.status,"d_A":m.c.d(o.h)})
        };
        if eligible {
            if z_i.is_some_and(|v| v < -100.) {
                deficit.push(proof())
            }
            if theta.is_some_and(|t| t < 3.) && z_screen.is_some_and(|v| v < -10.) {
                beamstop.push(proof())
            }
            if z.is_some_and(|v| v.abs() > 10.) {
                outliers.push(proof())
            }
        }
        if a.full {
            residuals.push(
                json!({"hkl":o.h,"Fo2":o.i,"sigma":opt(o.sig),"Fc2_file":o.fc2,"Fc2_iam":calc,
                "phase_deg":f.arg().to_degrees(),"z_weighted":z,"z_unweighted":z_i,"d_A":m.c.d(o.h),
                "theta_deg":theta,"row":o.row,"status":o.status,"outlier_exclusion":excluded,
                "weight":w.map(|params|weight(o,file_or_model,params))}),
            );
        }
    }
    for (j, k) in ["Fc_R1_all", "Fc_R1_gt", "Fc_vs_file_R"].iter().enumerate() {
        r.metric(k, sums[j][0] / sums[j][1])
    }
    r.count("Fc_R1_gt_count", gt);
    let parameters = b.num("refine_ls_number_parameters");
    for (i, k) in ["Fc", "fcf"].iter().enumerate() {
        let [num, den, n] = wr[i];
        if den > 0. {
            r.metric(&format!("{k}_wR2"), (num / den).sqrt());
            if n > parameters {
                r.metric(&format!("{k}_GoF"), (num / (n - parameters)).sqrt())
            }
        }
    }
    if ff > 0. && parameters > 0. {
        let mut sum = 0.;
        let mut norm = 0.;
        let mut n = 0;
        for o in obs {
            if let Some(fc2) = o.fc2
                && o.sig.is_finite()
                && o.sig > 0.
                && !matches!(o.status.as_str(), "f" | "F" | "x" | "X")
            {
                sum += ((o.i - fc2) / o.sig).powi(2);
                norm += (o.i / o.sig).powi(2);
                n += 1;
            }
        }
        let dof = n as f64 - parameters;
        if dof > 0. {
            let raw = (sum / dof).sqrt();
            r.metric("fcf_GoF_sigma", raw);
            if norm > 0. {
                r.metric("fcf_wR2_sigma", (sum / norm).sqrt())
            }
            if r.current() && raw > 10. {
                r.plat(
                    939,
                    grade(raw, [10., 100., 500.]),
                    format!(
                        "Goodness of fit with the supplied intensity uncertainties alone {raw:.2}"
                    ),
                );
                r.evidence(json!({"source":"FCF","n":n,"parameters":parameters,"dof":dof,"sum_squared_standardized_residuals":sum,"GooF_sigma":raw,"GooF_weighted":r.metrics.get("fcf_GoF")}));
            }
        }
    }
    r.count("weighted_outliers", outliers.len());
    if !outliers.is_empty() {
        outliers.sort_by(|x, y| {
            y["z"]
                .as_f64()
                .unwrap()
                .abs()
                .total_cmp(&x["z"].as_f64().unwrap().abs())
        });
        let n = outliers.len();
        r.plat(
            934,
            grade(n as f64, [0., 1., 10.]),
            format!("{n} reflections with |Iobs-Icalc|/sigma(W) > 10"),
        );
        r.evidence(json!({"source":if ff>0.{"FCF"}else{"model"},"reflections":outliers}));
    }
    r.count("beamstop_candidates", beamstop.len());
    r.count("severe_intensity_deficits", deficit.len());
    if !beamstop.is_empty() {
        r.plat(
            919,
            if beamstop.len() > 999 { 'A' } else { 'B' },
            format!("{} possible beamstop losses at θ < 3°", beamstop.len()),
        );
        r.evidence(json!({"criterion":if w.is_some(){"z_weighted < -10 and theta < 3 deg"}else{"z_unweighted < -10 and theta < 3 deg"},"reflections":beamstop}))
    }
    if !deficit.is_empty() {
        r.plat(
            918,
            if deficit.len() > 999 { 'A' } else { 'C' },
            format!(
                "{} reflections with (Iobs − Icalc)/σ(Iobs) < −100",
                deficit.len()
            ),
        );
        r.evidence(json!({"criterion":"(Iobs - Icalc) / sigma(Iobs) < -100","reflections":deficit}))
    }
    if negative == 0 && obs.len() > 20 {
        r.plat(961, 'G', "No negative intensities")
    }
    if strongneg > 0 && (r.current() || strongneg as f64 > 0.02 * obs.len() as f64) {
        r.plat(
            960,
            if strongneg as f64 > 0.02 * obs.len() as f64 {
                'C'
            } else {
                'G'
            },
            format!("{strongneg} intensities below -2 sigma"),
        )
    }
    if badsigma > 0 {
        r.plat(
            962,
            'C',
            format!("{badsigma} missing or nonpositive uncertainties"),
        )
    }
    if !data.format.starts_with("HKLF") {
        for (name, key, code, limits) in [
            (
                "Fc_R1_gt",
                "refine_ls_R_factor_gt",
                926,
                [0.001, 0.005, 0.05],
            ),
            (
                "fcf_R1_2sigma",
                "refine_ls_R_factor_gt",
                921,
                [0.001, 0.005, 0.05],
            ),
            (
                "Fc_wR2",
                "refine_ls_wR_factor_ref",
                927,
                [0.001, 0.005, 0.05],
            ),
            (
                "fcf_wR2",
                "refine_ls_wR_factor_ref",
                922,
                [0.001, 0.005, 0.05],
            ),
            (
                "fcf_GoF",
                "refine_ls_goodness_of_fit_ref",
                923,
                [0.01, 0.50, 1.],
            ),
            (
                "Fc_GoF",
                "refine_ls_goodness_of_fit_ref",
                928,
                [0.10, 0.20, 2.],
            ),
        ] {
            if code >= 926
                && [
                    "solvent_mask",
                    "refinement_twin",
                    "inversion_twin",
                    "aspherical_scattering",
                ]
                .iter()
                .any(|k| r.info.contains_key(*k))
            {
                continue;
            }
            if let Some(&v) = r.metrics.get(name) {
                let d = (v - b.num(key)).abs();
                if d > limits[0] {
                    r.plat(
                        code,
                        grade(d, limits),
                        format!("{name} {v:.5} vs reported {}", b.get(key)),
                    );
                    r.evidence(
                        json!({"calculated":v,"reported":b.num(key),"difference":d,"tag":key}),
                    )
                }
            }
        }
        if r.current() && ff > 0. {
            let diff = b.num("reflns_number_gt") - gt as f64;
            if diff.abs() > 1. && diff.abs() <= 100. {
                r.plat(
                    992,
                    'G',
                    format!("CIF and FCF observed reflection counts differ by {diff:.0}"),
                )
            }
        }
    }
    for (i, &[num, den, _]) in by_shell.iter().enumerate() {
        r.metric(&format!("K_shell_{i}"), num / den)
    }
    if ff > 0. && obs.len() >= 100 {
        analysis_of_variance(obs, &m.c, w, parameters, r);
        if wr[1][2] > parameters && parameters > 0. && wr[1][1] > 0. {
            let df = wr[1][2] - parameters;
            let sigma_sum = obs
                .iter()
                .filter(|o| o.sig > 0. && o.fc2.is_some())
                .map(|o| (o.i / o.sig).powi(2))
                .sum::<f64>();
            let reference_count = if r.era() < 202501 { wr[1][2] } else { df };
            let predicted = (reference_count / sigma_sum).sqrt();
            let weighted = (reference_count / wr[1][1]).sqrt();
            let gap = (wr[1][0] / wr[1][1]).sqrt() / predicted;
            r.metric("wR2_expected_sigma", predicted);
            r.metric("wR2_expected_weighted", weighted);
            r.metric("R_factor_gap", gap);
            if r.era() >= 202401 && gap.is_finite() {
                r.plat(969,'G',format!("R-factor gap {gap:.3}, predicted wR2 = {predicted:.5} or weighted {weighted:.5}"));
                r.evidence(json!({"wR2_expected_sigma":predicted,"wR2_expected_weighted":weighted,"gap":gap,"numerator":reference_count,"sigma_sum":sigma_sum}))
            }
        }
    }
    if let Err(e) = coverage(m, b, obs, r, a.full, wl, &scatter) {
        r.note(format!("Coverage: {e}"))
    }
    if a.full {
        r.put("reflections", residuals)
    }
    let absolute_scale = if data.format == "LIST4" || data.format == "LIST6" {
        Some(data.f2_multiplier.unwrap_or(1.).sqrt())
    } else {
        None
    };
    let calculation = Calc {
        obs: obs.to_vec(),
        coeff,
        normal,
        scale,
        absolute_scale,
    };
    if a.command == "twin" || a.command == "analyze" || a.deep {
        twins(m, &calculation, r, a.full);
        crate::twin::screen(m, &calculation, r, a.full);
    }
    if a.command == "absolute" || a.command == "analyze" || a.deep {
        crate::bijvoet::analyze(m, b, &calculation, r, a.full, false)
    }
    Ok(calculation)
}

fn twins(m: &Model, calc: &Calc, r: &mut Report, full: bool) {
    let laws = crate::addsym::lattice_laws(&m.c, &m.ops, 0.035);
    let mut pool = BTreeMap::<H, (f64, f64, usize)>::new();
    for (x, f) in calc.obs.iter().zip(&calc.coeff) {
        if extinct(&m.ops, x.h) {
            continue;
        }
        let p = pool.entry(canonical(&m.ops, x.h, true)).or_default();
        p.0 += x.i;
        p.1 += f.norm_sqr();
        p.2 += 1
    }
    for x in pool.values_mut() {
        x.0 /= x.2 as f64;
        x.1 /= x.2 as f64
    }
    let mut models = Vec::<(f64, Value)>::new();
    for mat in laws {
        let reciprocal = mat.transpose();
        let mut pairs = Vec::new();
        let (mut aa, mut ab, mut bb, mut ay, mut by) = (0., 0., 0., 0., 0.);
        for (&h, &(y, x, _)) in &pool {
            let k = canonical(
                &m.ops,
                (reciprocal * nalgebra::Vector3::from(h)).into(),
                true,
            );
            if h == k {
                continue;
            }
            if let Some(&(_, z, _)) = pool.get(&k) {
                pairs.push((x, z, y));
                aa += x * x;
                ab += x * z;
                bb += z * z;
                ay += x * y;
                by += z * y
            }
        }
        let d = aa * bb - ab * ab;
        if pairs.len() < 10 || d <= aa * bb * 1e-10 || aa <= 0. || ay <= 0. {
            continue;
        }
        let (a, b) = ((ay * bb - by * ab) / d, (by * aa - ay * ab) / d);
        let beta = if a > 0. && b > 0. {
            b / (a + b)
        } else if a <= 0. && b > 0. {
            1.
        } else {
            0.
        };
        let (mut s0, mut s1, mut xy, mut xx) = (0., 0., 0., 0.);
        for &(x, z, y) in &pairs {
            let p = (1. - beta) * x + beta * z;
            xy += p * y;
            xx += p * p
        }
        if xx <= 0. {
            continue;
        }
        for &(x, z, y) in &pairs {
            s0 += (y - x * ay / aa).powi(2);
            s1 += (y - ((1. - beta) * x + beta * z) * xy / xx).powi(2)
        }
        if s0 <= 1e-15 {
            continue;
        }
        let gain = 1. - s1 / s0;
        let mat = irows(reciprocal);
        models.push((gain,json!({"hkl_matrix":mat,"fraction":beta,"sse_reduction":gain,"scale_single":ay/aa,"scale_twin":xy/xx,"pairs":pairs.len(),"metric_error":m.c.metric_error(mat_to_direct(mat)),"SHELX_TWIN":format!("TWIN {}",mat.iter().flatten().map(i32::to_string).collect::<Vec<_>>().join(" "))})));
    }
    models.sort_by(|u, v| v.0.total_cmp(&u.0));
    if let Some((gain, v)) = models.first() {
        let beta = v["fraction"].as_f64().unwrap();
        r.metric("twin_SSE_reduction", *gain);
        r.metric("twin_fraction_screen", beta);
        r.info("candidate_twin_law", v["SHELX_TWIN"].as_str().unwrap());
        if *gain > 0.25 && (0.08..=0.92).contains(&beta) && v["pairs"].as_u64().unwrap() >= 100 {
            r.plat(
                931,
                if r.scientific() { 'C' } else { 'G' },
                format!(
                    "Two-domain trial beta {beta:.3}, intensity SSE change {:.1}%",
                    gain * 100.
                ),
            );
            r.evidence(v.clone())
        }
    }
    if full {
        r.put(
            "twin_models",
            models.into_iter().map(|x| x.1).collect::<Vec<_>>(),
        )
    }
}
fn mat_to_direct(h: [H; 3]) -> M {
    M::from_fn(|i, j| h[j][i] as f64)
}
/// Equal-population analysis of variance in calculated amplitude and resolution.
/// Repetitions at a quantile boundary are kept in the same class.
fn analysis_of_variance(
    obs: &[Obs],
    c: &Cell,
    w: Option<[f64; 2]>,
    parameters: f64,
    r: &mut Report,
) {
    let mut rows = obs
        .iter()
        .filter_map(|o| {
            let fc = o.fc2?;
            let z2 = w.map_or_else(
                || {
                    if o.sig > 0. {
                        ((o.i - fc) / o.sig).powi(2)
                    } else {
                        0.
                    }
                },
                |w| weight(o, fc, w) * (o.i - fc).powi(2),
            );
            Some((fc, c.d(o.h), o.i, z2))
        })
        .collect::<Vec<_>>();
    if rows.len() < 100 {
        return;
    }
    let n = rows.len();
    let max = rows.iter().map(|t| t.0).fold(0., f64::max).sqrt();
    if max == 0. {
        return;
    }
    let mut statistics = vec![];
    for axis in ["Fc/Fc(max)", "d_A"] {
        let key = |x: &(f64, f64, f64, f64)| if axis == "d_A" { x.1 } else { x.0.sqrt() / max };
        rows.sort_by(|x, y| key(x).total_cmp(&key(y)));
        let mut start = 0;
        for i in 1..=10 {
            let mut end = (n * i).div_ceil(10);
            if end < n && end <= start {
                continue;
            }
            while end < n && (key(&rows[end]) - key(&rows[end - 1])).abs() < 1e-10 {
                end += 1
            }
            if end <= start {
                continue;
            }
            let chunk = &rows[start..end];
            let sum_fc = chunk.iter().map(|v| v.0).sum::<f64>();
            let k = chunk.iter().map(|v| v.2).sum::<f64>() / sum_fc;
            let dof = chunk.len() as f64 - parameters / 10.;
            let gof = (chunk.iter().map(|v| v.3).sum::<f64>() / dof).sqrt();
            let row = json!({"axis":axis,"class":i,"min":key(&rows[start]),"max":key(&rows[end-1]),"n":chunk.len(),"K":opt(k),"GoF":opt(gof)});
            if k.is_finite() && (k < 0. || k > if r.current() { 2. } else { 3. }) {
                r.plat(
                    if k < 0. { 905 } else { 906 },
                    'C',
                    format!("K = {k:.3} for {axis} class {i}"),
                );
                r.evidence(row.clone())
            }
            statistics.push(row);
            start = end;
        }
    }
    r.put("variance_groups", statistics);
}
