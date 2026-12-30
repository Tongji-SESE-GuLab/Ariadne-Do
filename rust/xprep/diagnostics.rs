//! Reflection comparisons retain the deposited intensities, reject mixed
//! settings and keep all measurements of a held-out orbit out of the scores.
use super::*;
pub(crate) struct Shells {
    edges: Vec<f64>,
}
impl Shells {
    pub fn new(a: &Args, dmin: f64, dmax: f64) -> Result<Self> {
        let (lo, hi) = (dmax.powi(-3), dmin.powi(-3));
        ensure!(
            lo.is_finite() && hi.is_finite() && hi >= lo,
            "invalid limits for resolution statistics"
        );
        let edges = if let Some(values) = &a.d_shells {
            let mut e = vec![lo];
            for x in values.split(',') {
                let d = x.trim().parse::<f64>()?;
                ensure!(
                    d.is_finite() && d > dmin && d < dmax && d.powi(-3) > *e.last().unwrap(),
                    "use decreasing interior d values, strictly between d_max and d_min"
                );
                e.push(d.powi(-3));
            }
            ensure!(e.len() <= 100, "use at most 100 resolution shells");
            e.push(hi);
            e
        } else {
            (0..=a.shells)
                .map(|i| lo + (hi - lo) * i as f64 / a.shells as f64)
                .collect()
        };
        Ok(Self { edges })
    }
    pub fn len(&self) -> usize {
        self.edges.len() - 1
    }
    pub fn index(&self, d: f64) -> usize {
        let q = d.powi(-3) * (1. + 1e-12);
        self.edges
            .partition_point(|x| *x <= q)
            .saturating_sub(1)
            .min(self.len() - 1)
    }
    pub fn edge(&self, i: usize) -> f64 {
        1. / self.edges[i].cbrt()
    }
    pub fn label(&self, v: &mut Value, i: usize) {
        v["shell"] = json!(i + 1);
        v["d_low_A"] = json!(self.edge(i));
        v["d_high_A"] = json!(self.edge(i + 1))
    }
}
pub fn composition(exp: &Experiment, a: &Args, r: &mut Report) -> Result<()> {
    let Some(sum) = &exp.meta.sum else {
        ensure!(
            a.density.is_none(),
            "a measured --density requires a formula"
        );
        return Ok(());
    };
    let atoms = match formula(sum) {
        Ok(s) => s,
        Err(e) if a.formula.is_some() || a.density.is_some() => {
            return Err(e.context("invalid composition for unit-cell contents"));
        }
        Err(_) => {
            r.note("No mass or electron count calculated for the supplied formula.");
            return Ok(());
        }
    };
    let mass = atoms
        .iter()
        .map(|(el, n)| n * ELEMENTS[el].mass)
        .sum::<f64>();
    let ne = atoms
        .iter()
        .map(|(el, n)| n * ELEMENTS[el].z as f64)
        .sum::<f64>();
    ensure!(
        mass > 0. && mass.is_finite() && ne.is_finite(),
        "invalid formula mass"
    );
    let density = mass / (0.602214076 * exp.cell.volume);
    let factors = exp.meta.wl.and_then(|wl| {
        let mut real = ne;
        let mut imag = 0.;
        for (el, n) in &atoms {
            let p = ELEMENTS[el]
                .disp
                .iter()
                .filter(|v| (v[0] - wl).abs() < 0.0002)
                .min_by(|v, w| (v[0] - wl).abs().total_cmp(&(w[0] - wl).abs()))?;
            real += n * p[1];
            imag += n * p[2]
        }
        Some((
            real.hypot(imag),
            2. * 2.8179403205e-5 * 1e7 * wl * imag / exp.cell.volume,
        ))
    });
    let mult = exp.ops.len();
    r.metric("formula_Mr", mass);
    r.metric("formula_electrons", ne);
    r.metric("density_per_formula_g_cm3", density);
    r.count("general_multiplicity", mult);
    r.put("formula_counts", &atoms);
    r.info("formula", sum);
    if factors.is_some() {
        r.info("mu_convention","Photoelectric attenuation from tabulated f'' at the input wavelength, optical theorem, mm^-1")
    }
    let summary = |z: f64| {
        json!({"Z":z,"Z_prime":z/mult as f64,"density_g_cm3":density*z,
        "delta_density":a.density.map(|v|density*z-v),"F000_neutral":ne*z,
        "F000_dispersion":factors.map(|(f,_)|f*z),"mu_photo_mm_inverse":factors.map(|(_,mu)|mu*z),
        "volume_per_formula_A3":exp.cell.volume/z,"cell_mass_Da":mass*z,
        "integral_counts":atoms.values().all(|v|((v*z).round()-v*z).abs()<0.001)})
    };
    if let Some(z) = exp.meta.z {
        ensure!(z.is_finite() && z > 0., "invalid formula-unit count");
        r.put("unit_cell_contents", summary(z));
        r.metric("Z", z);
        r.metric("Z_prime", z / mult as f64);
        r.metric("formula_density_g_cm3", density * z);
        r.metric("F000_neutral", ne * z);
        if let Some((f, mu)) = factors {
            r.metric("F000_dispersion", f * z);
            r.metric("mu_photo_mm_inverse", mu * z)
        }
    }
    let mut trial: BTreeSet<usize> = (1..=mult)
        .filter(|k| mult % k == 0)
        .chain([2 * mult, 3 * mult, 4 * mult])
        .collect();
    if let Some(d) = a.density {
        let z = d / density;
        ensure!(
            z.is_finite() && z <= 1e6,
            "invalid density or cell contents"
        );
        r.metric("Z_from_density", z);
        let center = z.round() as usize;
        trial.extend(center.saturating_sub(2).max(1)..=center + 2);
        r.metric("measured_density_g_cm3", d);
    }
    let mut choices = trial.into_iter().collect::<Vec<_>>();
    if let Some(d) = a.density {
        choices.sort_by(|&p, &q| {
            (density * p as f64 - d)
                .abs()
                .total_cmp(&(density * q as f64 - d).abs())
        })
    }
    r.info("Z_search","Divisors and small multiples of the general multiplicity. With measured density, include neighbours of Z = density × V × N_A / M and order by density residual. No change to the supplied Z.");
    r.put(
        "Z_candidates",
        choices
            .into_iter()
            .map(|n| summary(n as f64))
            .collect::<Vec<_>>(),
    );
    Ok(())
}
#[derive(Default)]
struct Pairs {
    n: usize,
    mx: f64,
    my: f64,
    xx: f64,
    xy: f64,
    yy: f64,
    raw: f64,
    den: f64,
    dd: f64,
    chi: f64,
    n_sig: usize,
}
impl Pairs {
    fn add(&mut self, (x, s): (f64, f64), (y, t): (f64, f64)) {
        self.n += 1;
        let n = self.n as f64;
        let dx = x - self.mx;
        let dy = y - self.my;
        self.mx += dx / n;
        self.my += dy / n;
        self.xx += dx * (x - self.mx);
        self.xy += dx * (y - self.my);
        self.yy += dy * (y - self.my);
        self.raw += (x - y).abs();
        self.den += x.abs() + y.abs();
        self.dd += (x - y).powi(2);
        if s > 0. && t > 0. {
            self.chi += ((x - y) / s.hypot(t)).powi(2);
            self.n_sig += 1
        }
    }
    fn values(&self) -> Value {
        let n = self.n as f64;
        let den = self.yy + n * self.my * self.my;
        json!({"common":self.n,"CC_I":(self.xx>0.&&self.yy>0.).then(||(self.xy/(self.xx*self.yy).sqrt()).clamp(-1.,1.)),
           "R_iso":(self.den>0.).then(||2.*self.raw/self.den),
           "rms_delta_I":(self.n>0).then(||(self.dd/n).sqrt()),
           "rms_delta_over_sigma":(self.n_sig>0).then(||(self.chi/self.n_sig as f64).sqrt()),
           "least_squares_right_to_left":(den>0.).then(||(self.xy+n*self.mx*self.my)/den)})
    }
}
type Table = BTreeMap<H, (f64, f64)>;
fn mean(obs: &[Obs], v: &[usize]) -> (f64, f64) {
    let (x, s, _) = av(obs, v);
    (
        x,
        if v.iter().all(|&i| obs[i].sig > 0.) {
            s
        } else {
            0.
        },
    )
}
fn collapse(obs: &[Obs], ops: &[Op], friedel: bool) -> Table {
    let mut out = BTreeMap::new();
    for (h, v) in group(obs, ops, friedel) {
        if extinct(ops, h) || v.iter().any(|&i| !obs[i].work()) {
            continue;
        }
        out.insert(h, mean(obs, &v));
    }
    out
}
pub fn compare(exp: &Experiment, a: &Args, bins: &Shells, r: &mut Report) -> Result<()> {
    let (c, ops, obs) = (&exp.cell, &exp.ops, &exp.data.rows);
    let friedel = a.friedel == "merge";
    if !a.correlate.is_empty() {
        let primary = collapse(obs, ops, friedel);
        let mut comparisons = Vec::new();
        let mut by_shell = Vec::new();
        for (i, path) in a.correlate.iter().enumerate() {
            let spec = series::descriptor(path)?.unwrap_or_else(|| series::Source {
                path: path.clone(),
                ..Default::default()
            });
            let mut second = spec.open(exp, a)?;
            // A free flag also protects sign mates and all equivalents.
            crate::partition::apply(
                &mut second.data.rows,
                &second.ops,
                false,
                None,
                None,
                a.seed,
                &mut Report::default(),
            )?;
            let values = collapse(&second.data.rows, &second.ops, friedel);
            let mut joint = Pairs::default();
            let mut split = (0..bins.len())
                .map(|_| Pairs::default())
                .collect::<Vec<_>>();
            for (&h, &v) in &primary {
                if let Some(&w) = values.get(&h) {
                    joint.add(v, w);
                    split[bins.index(c.d(h))].add(v, w)
                }
            }
            let mut row = joint.values();
            row["dataset"] = json!(i + 1);
            row["path"] = json!(&spec.path);
            if let Some(label) = &spec.label {
                row["label"] = json!(label)
            }
            if path.trim_start().starts_with('{') {
                row["source"] = json!(spec)
            }
            row["primary_only"] = json!(primary.len() - joint.n);
            row["other_only"] = json!(values.len() - joint.n);
            comparisons.push(row);
            for (k, s) in split.iter().enumerate() {
                let mut v = s.values();
                bins.label(&mut v, k);
                v["dataset"] = json!(i + 1);
                by_shell.push(v)
            }
        }
        r.info("dataset_comparison","Common allowed work families, inverse-variance merging. R_iso and RMS use the supplied scales. The least-squares scale is diagnostic only.");
        r.put("dataset_correlations", comparisons);
        r.put("dataset_shells", by_shell);
    }
    if !a.batch_stats {
        return Ok(());
    }
    let mut sets = BTreeMap::<(usize, i32), Sets>::new();
    for (i, o) in obs.iter().enumerate() {
        if !o.work() || extinct(ops, o.h) {
            continue;
        }
        let dataset = exp.origins.get(i).map_or(0, |v| v.dataset);
        sets.entry((dataset, o.batch))
            .or_default()
            .entry(canonical(ops, o.h, friedel))
            .or_default()
            .push(i)
    }
    let mut stats = Vec::new();
    let mut accum = BTreeMap::<H, Vec<(usize, (f64, f64))>>::new();
    let mut cross = BTreeMap::<(usize, usize), Pairs>::new();
    let full = sets.len() <= 96;
    for (k, ((dataset, batch), indices)) in sets.into_iter().enumerate() {
        let mut self_stats = Stats::default();
        let mut low = 0_f64;
        let mut high = f64::INFINITY;
        for (h, ids) in indices {
            let d = c.d(h);
            low = low.max(d);
            high = high.min(d);
            self_stats.push(obs, &ids, true);
            if full {
                let value = mean(obs, &ids);
                let previous = accum.entry(h).or_default();
                for &(j, v) in previous.iter() {
                    cross.entry((j, k)).or_default().add(v, value)
                }
                previous.push((k, value))
            }
        }
        let mut v = self_stats.json();
        for key in ["expected", "completeness", "mean_E4", "mean_abs_E2_minus_1"] {
            v.as_object_mut().unwrap().remove(key);
        }
        v["index"] = json!(k + 1);
        v["dataset"] = json!(dataset);
        v["batch"] = json!(batch);
        v["d_low_A"] = json!(low);
        v["d_high_A"] = json!(high);
        stats.push(v)
    }
    if full {
        let mut comparisons = Vec::new();
        for ((j, k), z) in cross {
            let mut v = z.values();
            v["left"] = json!(j + 1);
            v["right"] = json!(k + 1);
            comparisons.push(v)
        }
        r.put("batch_correlations", comparisons)
    } else {
        r.note("For more than 96 batches the pair matrix is omitted. Use --correlate for individual subsets.")
    }
    r.info("batch_sampling","Working symmetry families only. Batch-pair indices refer to the one-based rows of batch_statistics.");
    r.put("batch_statistics", stats);
    Ok(())
}
