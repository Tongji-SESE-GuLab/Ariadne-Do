//! Joint basis changes. G = H^T maps columns of the direct basis.
//! With h' = H h, x' = G^-1 x + s and A' = Q A G, Q orthogonal,
//! contractions h.x and q^T U_cart q are invariant up to the origin phase.
use crate::{
    cif::Block,
    files, formats,
    lattice::*,
    model::{Atom, Model, tensor},
    options::Args,
    reduction,
    reflection::{Data, check_pair, hkl_text},
    report::Report,
};
use anyhow::{Context, Result, bail, ensure};
use serde_json::json;
use std::collections::{BTreeSet, HashSet};

fn scalar(x: &str) -> Result<f64> {
    let q = if let Some((a, b)) = x.split_once('/') {
        a.parse::<f64>()? / b.parse::<f64>()?
    } else {
        x.parse()?
    };
    ensure!(
        q.is_finite() && q.abs() <= 100.,
        "non-finite or excessive basis parameter"
    );
    Ok(q)
}
pub(crate) fn values(s: &str) -> Result<Vec<f64>> {
    s.split([',', ';', ' ', '\t'])
        .filter(|v| !v.is_empty())
        .map(scalar)
        .collect()
}
pub fn integer_indices(h: M, k: H) -> Option<H> {
    let x = h * vec(k);
    x.iter()
        .all(|v| v.abs() <= 100000. && (v - v.round()).abs() < 1e-5)
        .then(|| ivec(x))
}
#[derive(Clone)]
pub struct Change {
    pub h: M,
    pub x: M,
    pub shift: V,
    pub cell: Cell,
    pub ops: Vec<Op>,
    pub ratio: f64,
    pub cart: M,
    pub expand: bool,
}
pub fn active(a: &Args) -> bool {
    a.reindex.is_some() || a.shift.is_some() || a.p1 || a.supercell.is_some()
}
fn transform_ops(ops: &[Op], x: M, s: V) -> Result<Vec<Op>> {
    let inv = x.try_inverse().context("singular basis change")?;
    let mut generators = Vec::new();
    let add = |r: M, t: V| -> Result<Op> {
        ensure!(
            r.iter()
                .all(|v| v.abs() < 4.01 && (v - v.round()).abs() < 1e-6),
            "basis does not preserve integer point operations. Use --p1 for a supercell"
        );
        let t = wrap(t) * 24.;
        ensure!(
            t.iter().all(|v| (v - v.round()).abs() < 1e-5),
            "operator translation not representable in twenty-fourths. Use --p1 for explicit sites"
        );
        Ok(Op {
            rot: r.map(|v| v.round() as i32),
            t: ivec(t).map(|v| v.rem_euclid(24)),
        })
    };
    for op in ops {
        let r = x * op.rot.cast::<f64>() * inv;
        generators.push(add(r, x * vec(op.t) / 24. + s - r * s)?);
    }
    for j in 0..3 {
        generators.push(add(M::identity(), x.column(j).into_owned())?)
    }
    closure(&generators)
}
impl Change {
    pub fn new(c: &Cell, ops: &[Op], a: &Args) -> Result<Self> {
        let h = if let Some(v) = &a.supercell {
            let nums = values(v)?;
            ensure!(
                nums.len() == 3
                    && nums
                        .iter()
                        .all(|v| (1.0..=100.).contains(v) && v.fract() == 0.),
                "--supercell requires three positive integers"
            );
            M::from_diagonal(&V::from_row_slice(&nums))
        } else if let Some(v) = &a.reindex {
            match v.to_ascii_lowercase().as_str() {
                "primitive" => reduction::primitive(formats::centering(ops)).transpose(),
                "niggli" => {
                    let p = reduction::primitive(formats::centering(ops));
                    let (_, u, _) = reduction::niggli(c.a * p)?;
                    (p * u).transpose()
                }
                "identity" => M::identity(),
                key if key.starts_with("bravais:") => {
                    crate::bravais::matrix(c, formats::centering(ops), a.lattice_strain, &key[8..])?
                }
                _ => {
                    let nums = values(v)?;
                    ensure!(
                        nums.len() == 9,
                        "provide the nine entries of h'=Hh, primitive or niggli"
                    );
                    M::from_row_slice(&nums)
                }
            }
        } else {
            M::identity()
        };
        let shift = if let Some(v) = &a.shift {
            let n = values(v)?;
            ensure!(n.len() == 3, "--shift needs three fractional coordinates");
            V::from_row_slice(&n)
        } else {
            V::zeros()
        };
        let ratio = h.determinant().abs();
        ensure!(
            (1e-6..=10000.).contains(&ratio),
            "singular or excessively large basis transformation"
        );
        let p = h.transpose();
        let x = p.try_inverse().context("singular transform")?;
        // Each new lattice vector must be a translation of the original lattice.
        for col in p.column_iter() {
            ensure!(
                ops.iter().any(|op| op.rot == IM::identity()
                    && (col - vec(op.t) / 24.)
                        .iter()
                        .all(|d| (d - d.round()).abs() < 1e-6)),
                "new cell contains a translation absent from the original lattice"
            );
        }
        let cell = Cell::from_basis(c.a * p)?;
        let cart = cell.a * x * c.inv;
        ensure!(
            (cart * cart.transpose() - M::identity()).norm() < 1e-7,
            "unstable Cartesian transform"
        );
        let expand = a.p1 || a.supercell.is_some();
        let newops = if expand {
            vec![Op::identity()]
        } else {
            transform_ops(ops, x, shift)?
        };
        if !expand {
            ensure!(
                (newops.len() as f64 - ops.len() as f64 * ratio).abs() < 1e-5,
                "invalid transformed symmetry multiplicity"
            )
        }
        Ok(Self {
            h,
            x,
            shift,
            cell,
            ops: newops,
            ratio,
            cart,
            expand,
        })
    }
    pub fn describe(&self, r: &mut Report) {
        r.put("transformation",json!({"hkl_left_matrix":rows(self.h),"direct_basis_right_matrix":rows(self.h.transpose()),
            "fractional_left_matrix":rows(self.x),"fractional_offset":self.shift.as_slice(),
            "cartesian_rotation":rows(self.cart),"volume_ratio":self.ratio,"handedness_reversed":self.h.determinant()<0.,
            "cell":self.cell.p,"P1_expansion":self.expand,"operations":self.ops.iter().map(Op::xyz).collect::<Vec<_>>(),
            "new_space_group":identify(&self.ops).map(|g|&g.hm)}));
        if self.h.determinant() < 0. {
            r.note("The basis transformation reverses the structural hand in a right-handed Cartesian frame.")
        }
        r.metric("new_volume_A3", self.cell.volume);
    }
    pub fn observations(&self, data: &mut Data, old: &[Op], omit_absent: bool) -> Result<usize> {
        ensure!(
            data.hklf != 5 || (self.ratio - 1.).abs() < 1e-6 && !omit_absent,
            "HKLF5 requires an invertible one-to-one basis change and intact overlaps"
        );
        let n = data.rows.len();
        if omit_absent {
            data.rows.retain(|x| !extinct(old, x.h))
        }
        for o in &mut data.rows {
            o.remember();
            let next=integer_indices(self.h,o.h).with_context(||format!("row {} {:?} transforms to non-integral or oversized indices. For centering absences use --omit-absent",o.row,o.h))?;
            if let Some(phase) = o.phase {
                o.phase = Some((phase + 360. * vec(next).dot(&self.shift)).rem_euclid(360.))
            }
            o.h = next;
        }
        ensure!(
            !data.rows.is_empty(),
            "no observations remain after basis change"
        );
        Ok(n - data.rows.len())
    }
    fn translations(&self) -> Result<Vec<V>> {
        // Enumerate classes of old integral translations modulo the new cell.
        let mut out = vec![V::zeros()];
        let mut seen = HashSet::from([[0; 3]]);
        let mut pos = 0;
        while pos < out.len() {
            for k in 0..3 {
                let next = wrap(out[pos] + self.x.column(k));
                let key = ivec(next * 1e8).map(|i| i.rem_euclid(100000000));
                if seen.insert(key) {
                    out.push(next)
                }
            }
            ensure!(out.len() <= 10000, "supercell expansion too large");
            pos += 1;
        }
        Ok(out)
    }
    pub fn model(&self, b: &Block, m: &Model) -> Result<Block> {
        let mut result = Block {
            name: b.name.clone(),
            ..Block::default()
        };
        let (esds, volume_esd) = cell_uncertainties(b, m, self);
        for ((k, v), sd) in CELL_TAGS.iter().zip(self.cell.p).zip(esds) {
            result.set(k, with_uncertainty(v, sd))
        }
        for k in [
            "chemical_formula_sum",
            "chemical_formula_weight",
            "chemical_formula_moiety",
            "diffrn_radiation_wavelength",
            "diffrn_radiation_probe",
            "diffrn_radiation_type",
            "cell_measurement_temperature",
            "diffrn_ambient_temperature",
            "exptl_crystal_density_diffrn",
        ] {
            if !b.get(k).is_empty() {
                result.set(k, b.get(k))
            }
        }
        result.set(
            "cell_volume",
            with_uncertainty(self.cell.volume, volume_esd),
        );
        for k in ["cell_formula_units_z", "exptl_crystal_F_000"] {
            if b.num(k).is_finite() {
                result.set(k, b.num(k) * self.ratio)
            }
        }
        formats::add_ops(&mut result, &self.ops);
        // Carry over scattering-factor records in their own loop.
        if b.has("atom_type_symbol") {
            for (k, col) in &b.columns {
                if k.starts_with("atom_type_") && b.same("atom_type_symbol", k) {
                    for x in col {
                        result.push(k, x, 4)
                    }
                }
            }
        }
        if !result.has("atom_type_scat_symbol") {
            crate::scattering::Table::read(b)?.write(&mut result)
        }
        let shifts = if self.expand {
            self.translations()?
        } else {
            vec![V::zeros()]
        };
        let mut labels = BTreeSet::new();
        let d = M::from_diagonal(&self.cell.recip.map(f64::recip)) * self.x;
        let mut counter = 0;
        ensure!(
            !self.expand || m.images.len() as f64 * self.ratio <= 150000.,
            "expanded structure exceeds 150000 sites"
        );
        for (idx, atom) in m.atoms.iter().enumerate() {
            let start = m.origin[idx];
            let end = if self.expand {
                m.origin.get(idx + 1).copied().unwrap_or(m.images.len())
            } else {
                start + 1
            };
            let mut seen = HashSet::new();
            for j in start..end {
                let im = &m.images[j];
                let op = m.ops[im.op];
                let pos = if self.expand { im.p } else { atom.p };
                let p = self.x * pos + self.shift;
                let basis = d * op.rot.cast::<f64>() * M::from_diagonal(&m.c.recip);
                let u = atom
                    .aniso
                    .map(|q| six(basis * tensor(q) * basis.transpose()));
                for v in &shifts {
                    let mut y = p + v;
                    if self.expand {
                        y = wrap(y).map(|x| if (1. - x).abs() < 1e-9 { 0. } else { x });
                        let ident = ivec(y * 1e8).map(|u| u.rem_euclid(100000000));
                        if !seen.insert(ident) {
                            continue;
                        }
                    }
                    let mut label = atom.label.clone();
                    while !labels.insert(label.to_ascii_lowercase()) {
                        counter += 1;
                        label = format!("{}_{counter}", atom.label)
                    }
                    let element = b.row("atom_site_type_symbol", atom.row);
                    formats::add_site(
                        &mut result,
                        &label,
                        if element.is_empty() {
                            &atom.el
                        } else {
                            element
                        },
                        y,
                        atom.occ,
                        atom.u,
                        u,
                        &atom.group,
                        &atom.assembly,
                    );
                    let position_map = self.x * op.rot.cast::<f64>();
                    propagate(&mut result, atom, y, position_map, basis, u);
                    for k in ["atom_site_occupancy", "atom_site_u_iso_or_equiv"] {
                        let raw = b.row(k, atom.row);
                        if crate::cif::su(raw) > 0. {
                            *result.columns.get_mut(k).unwrap().last_mut().unwrap() = raw.into();
                        }
                    }
                    for (key, values) in &b.columns {
                        if (key.starts_with("ariadne_atom_site_")
                            || matches!(
                                key.as_str(),
                                "atom_site_calc_flag"
                                    | "atom_site_refinement_flags"
                                    | "atom_site_refinement_flags_adp"
                                    | "atom_site_refinement_flags_posn"
                                    | "atom_site_refinement_flags_occupancy"
                            ))
                            && b.same("atom_site_label", key)
                        {
                            result.push(key, &values[atom.row], 1);
                        }
                    }
                }
            }
            if self.expand {
                ensure!(
                    (seen.len() as f64 - atom.mult as f64 * self.ratio).abs() < 1e-5,
                    "expansion multiplicity failed for {}",
                    atom.label
                )
            }
        }
        Ok(result)
    }
}
fn six(x: M) -> [f64; 6] {
    [
        x[(0, 0)],
        x[(1, 1)],
        x[(2, 2)],
        x[(0, 1)],
        x[(0, 2)],
        x[(1, 2)],
    ]
}
/// A cell standard uncertainty is a perturbation of the direct metric.
/// Symmetry-equivalent cell dimensions share one random variable. In the
/// absence of a covariance matrix other refined parameters are independent.
pub(crate) fn cell_modes(b: &Block, m: &Model) -> Vec<[f64; 6]> {
    let sd = CELL_TAGS.map(|k| crate::cif::su(b.get(k)));
    let mut modes = Vec::new();
    let mut assigned = [false; 6];
    for i in 0..6 {
        if assigned[i] || !sd[i].is_finite() || sd[i] <= 0. {
            continue;
        }
        let mut delta = [0.; 6];
        delta[i] = sd[i];
        assigned[i] = true;
        for j in 0..6 {
            if assigned[j] || j / 3 != i / 3 || (m.c.p[i] - m.c.p[j]).abs() > 1e-6 {
                continue;
            }
            let same = m.ops.iter().any(|op| {
                let axis = |k: usize, t: usize| {
                    op.rot[(t, k)].abs() == 1
                        && op.rot.column(k).iter().filter(|&&x| x != 0).count() == 1
                };
                if i < 3 {
                    return axis(i, j);
                }
                let (a, b) = ((i + 1) % 3, (i + 2) % 3);
                let (u, v) = ((j + 1) % 3, (j + 2) % 3);
                (axis(a, u) && axis(b, v) && op.rot[(u, a)] == op.rot[(v, b)])
                    || (axis(a, v) && axis(b, u) && op.rot[(v, a)] == op.rot[(u, b)])
            });
            if same {
                assigned[j] = true;
                delta[j] = sd[i]
            }
        }
        modes.push(delta)
    }
    modes
}
fn cell_uncertainties(b: &Block, m: &Model, t: &Change) -> ([f64; 6], f64) {
    let p = m.c.p;
    let mut var = [0.; 6];
    let mut var_v = 0.;
    let g = t.cell.a.transpose() * t.cell.a;
    for dp in cell_modes(b, m) {
        let mut dg = M::zeros();
        for j in 0..3 {
            dg[(j, j)] = 2. * p[j] * dp[j];
            let (k, l) = ((j + 1) % 3, (j + 2) % 3);
            let a = p[j + 3].to_radians();
            let v = (p[k] * dp[l] + p[l] * dp[k]) * a.cos()
                - p[k] * p[l] * a.sin() * dp[j + 3].to_radians();
            dg[(k, l)] = v;
            dg[(l, k)] = v;
        }
        let d = t.h * dg * t.h.transpose();
        for j in 0..3 {
            var[j] += (d[(j, j)] / (2. * t.cell.p[j])).powi(2);
            let (k, l) = ((j + 1) % 3, (j + 2) % 3);
            let cosine_delta = (d[(k, l)]
                - 0.5 * g[(k, l)] * (d[(k, k)] / g[(k, k)] + d[(l, l)] / g[(l, l)]))
                / (t.cell.p[k] * t.cell.p[l]);
            var[j + 3] += (cosine_delta / t.cell.p[j + 3].to_radians().sin())
                .to_degrees()
                .powi(2);
        }
        var_v += (0.5 * t.cell.volume * (t.cell.inv * t.cell.inv.transpose() * d).trace()).powi(2);
    }
    let measured = crate::cif::su(b.get("cell_volume"));
    (
        var.map(f64::sqrt),
        if measured > 0. {
            measured * t.ratio
        } else {
            var_v.sqrt()
        },
    )
}
pub(crate) fn with_uncertainty(x: f64, sd: f64) -> String {
    if !sd.is_finite() || sd < 1e-12 {
        return format!("{x:.12}");
    }
    let min = (2. - sd.log10().floor()).clamp(0., 12.) as usize;
    let places = (min..12)
        .find(|n| {
            let v = 10f64.powi(*n as i32);
            (x - (x * v).round() / v).abs() <= 1e-11
        })
        .unwrap_or(12);
    let units = (sd * 10f64.powi(places as i32)).round() as u64;
    if units == 0 {
        format!("{x:.12}")
    } else {
        format!("{x:.places$}({units})")
    }
}
fn propagate(b: &mut Block, a: &Atom, y: V, rot: M, u_map: M, u: Option<[f64; 6]>) {
    for (j, tag) in ["x", "y", "z"].iter().enumerate() {
        let ss = (0..3)
            .map(|k| (rot[(j, k)] * a.sigma[k]).powi(2))
            .sum::<f64>();
        if ss > 0. {
            *b.columns
                .get_mut(&format!("atom_site_fract_{tag}"))
                .unwrap()
                .last_mut()
                .unwrap() = with_uncertainty(y[j], ss.sqrt())
        }
    }
    if let Some(u) = u {
        let mut variance = [0.; 6];
        for k in 0..6 {
            let mut delta = [0.; 6];
            delta[k] = a.err[k];
            for (v, c) in variance
                .iter_mut()
                .zip(six(u_map * tensor(delta) * u_map.transpose()))
            {
                *v += c * c
            }
        }
        for (j, tag) in ["11", "22", "33", "12", "13", "23"].iter().enumerate() {
            if variance[j] > 0. {
                *b.columns
                    .get_mut(&format!("atom_site_aniso_u_{tag}"))
                    .unwrap()
                    .last_mut()
                    .unwrap() = with_uncertainty(u[j], variance[j].sqrt())
            }
        }
    }
}
/// The SHELXL input basis acts on measurements before the model basis change.
pub fn shelx_card(b: &Block) -> Result<Option<(u8, M, f64)>> {
    let text = b.first(&["shelx_res_file", "iucr_refine_instructions_details"]);
    for (_, line) in formats::records(text) {
        let mut words = line.split_whitespace();
        if !words.next().is_some_and(|s| s.eq_ignore_ascii_case("HKLF")) {
            continue;
        }
        let Some(raw) = words.next() else { continue };
        let Ok(n) = raw.parse::<u8>() else { continue };
        if !matches!(n, 4 | 5) {
            bail!("HKLF {n} requires a different observation format")
        }
        let rest = words.collect::<Vec<_>>();
        let scale = rest.first().map_or(1., |v| crate::cif::number(v));
        ensure!(scale.is_finite() && scale > 0., "invalid HKLF scale");
        let matrix = if rest.len() > 1 {
            ensure!(rest.len() >= 10, "incomplete HKLF index transformation");
            M::from_row_slice(
                &rest[1..10]
                    .iter()
                    .map(|s| scalar(s))
                    .collect::<Result<Vec<_>>>()?,
            )
        } else {
            M::identity()
        };
        ensure!(matrix.determinant().abs() > 1e-7, "singular HKLF transform");
        return Ok(Some((n, matrix, scale)));
    }
    Ok(None)
}
pub fn raw_transform(data: &mut Data, matrix: M, scale: f64) -> Result<()> {
    ensure!(
        matrix.iter().all(|v| v.is_finite() && v.abs() <= 100.)
            && matrix.determinant().abs() > 1e-7,
        "invalid observation basis"
    );
    if matrix == M::identity() && scale == 1. {
        return Ok(());
    }
    for o in &mut data.rows {
        o.remember();
        o.h = integer_indices(matrix, o.h).with_context(|| {
            format!(
                "measurement at row {} cannot be indexed in the model basis",
                o.row
            )
        })?;
        o.i *= scale;
        o.sig *= scale;
    }
    Ok(())
}
pub fn run(b: &Block, m: &Model, a: &Args, r: &mut Report) -> Result<()> {
    let t = Change::new(&m.c, &m.ops, a)?;
    t.describe(r);
    let block = t.model(b, m)?;
    let mut status = Report::default();
    let model = Model::make(&block, &mut status).context("invalid transformed structure")?;
    ensure!(
        model.counts.len() == m.counts.len()
            && m.counts.iter().all(|(k, v)| model
                .counts
                .get(k)
                .is_some_and(|q| (*q - v * t.ratio).abs() < 1e-4)),
        "transformed composition failed multiplicity check"
    );
    r.put("new_cell", model.c.p);
    if CELL_TAGS.iter().any(|k| crate::cif::su(block.get(k)) > 0.) {
        r.put(
            "new_cell_su",
            CELL_TAGS.map(|k| crate::model::opt(crate::cif::su(block.get(k)))),
        );
        r.info("uncertainty_model","First-order propagation. Equivalent cell axes correlated by symmetry, remaining parameters independent.");
    }
    r.count("new_asu_sites", model.atoms.len());
    r.count("new_cell_sites", model.images.len());
    r.put("new_cell_contents", &model.counts);
    let model_text = formats::block_text(&block)?;
    let mut measurements = None;
    if let Some((mut d, f)) = crate::engine::read_data(a, b)? {
        if let Some(f) = f {
            check_pair(&m.c, &f)?
        }
        let removed = t.observations(&mut d, &m.ops, a.omit_absent)?;
        r.count("removed_absences", removed);
        r.count("transformed_observations", d.nobs());
        measurements = Some(d)
    }
    if let Some(dir) = &a.out_dir {
        let tmp = files::staging(dir)?;
        files::save(&tmp.path().join("model.cif"), &model_text)?;
        if let Some(ref d) = measurements {
            let (s, scale) = hkl_text(&d.rows, d.hklf == 5 || d.rows.iter().any(|v| v.batch != 0))?;
            r.metric("hkl_output_scale", scale);
            files::save(&tmp.path().join("data.hkl"), s)?;
        }
        files::save(
            &tmp.path().join("transformation.json"),
            serde_json::to_vec_pretty(&r.data["transformation"])?,
        )?;
        files::publish(tmp, dir)?;
        r.info("output_dir", dir.display())
    }
    let fmt = a.output_format();
    if fmt == "hkl" {
        let d = measurements.context("provide --hkl or --fcf")?;
        let (s, scale) = hkl_text(&d.rows, d.hklf == 5 || d.rows.iter().any(|v| v.batch != 0))?;
        r.metric("hkl_output_scale", scale);
        r.put("content", s)
    } else if matches!(fmt.as_str(), "ins" | "res" | "spf" | "pdb" | "xyz") {
        formats::export(&block, &model, a, r)?
    } else {
        r.put("content", model_text)
    }
    Ok(())
}
