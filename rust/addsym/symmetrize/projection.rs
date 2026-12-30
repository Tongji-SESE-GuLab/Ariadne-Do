//! Reynolds projections of the metric, positions and Cartesian U tensors.
//! Every input image must occur in one orbit, including H and split sites.
//! If alternative assignments are geometrically indistinguishable the
//! projection is ambiguous, so this path reports the conflicting labels.
use super::*;
use crate::model::Atom;

pub(super) struct Metric {
    pub cell: Cell,
    pub rotation: M,
    pub strain: f64,
    pub cart_ops: Vec<M>,
}
impl Metric {
    pub fn new(c: &Cell, g: &SpaceGroup, limit: f64) -> Result<Self> {
        let gr = c.a.transpose() * c.a;
        let projected = g
            .ops
            .iter()
            .map(|o| {
                let r = o.rot.cast::<f64>();
                r.transpose() * gr * r
            })
            .sum::<M>()
            / g.ops.len() as f64;
        let ch = projected.cholesky().context("singular projected metric")?;
        let cell = Cell::from_basis(ch.l().transpose())?;
        let svd = (cell.a * c.inv).svd(true, true);
        let strain = (svd.singular_values - V::repeat(1.)).abs().max();
        ensure!(
            strain <= limit + 1e-10,
            "{} requires {:.5}% principal strain (limit {:.5}%)",
            g.hm,
            100. * strain,
            100. * limit
        );
        // Rotate tensors with the polar rotation. A small rounding change
        // of the lattice lengths must not scale a thermal ellipsoid.
        let rotation = svd.u.unwrap() * svd.v_t.unwrap();
        let cart_ops = g
            .ops
            .iter()
            .map(|op| cell.a * op.rot.cast::<f64>() * cell.inv)
            .collect();
        Ok(Self {
            cell,
            rotation,
            strain,
            cart_ops,
        })
    }
}

fn compatible(b: &Block, a: &Atom, d: &Atom) -> bool {
    if a.el != d.el
        || a.assembly != d.assembly
        || a.group != d.group
        || (a.occ - d.occ).abs() > 1e-6
        || a.aniso.is_some() != d.aniso.is_some()
        || a.u.is_some() != d.u.is_some()
    {
        return false;
    }
    if a.row == d.row {
        return true;
    }
    for k in [
        "atom_site_type_symbol",
        "ariadne_atom_site_f_prime",
        "ariadne_atom_site_f_double_prime",
        "ariadne_atom_site_refine_xyz",
        "ariadne_atom_site_refine_u",
        "ariadne_atom_site_refine_occupancy",
    ] {
        if !b.row(k, a.row).eq_ignore_ascii_case(b.row(k, d.row)) {
            return false;
        }
    }
    true
}

fn header(source: &Block, c: &Cell, g: &SpaceGroup) -> Result<Block> {
    let mut output = Block {
        name: source.name.clone(),
        ..Default::default()
    };
    for (k, v) in CELL_TAGS.iter().zip(c.p) {
        output.set(k, v)
    }
    output.set("cell_volume", c.volume);
    for k in [
        "chemical_formula_sum",
        "chemical_formula_weight",
        "chemical_formula_moiety",
        "cell_formula_units_z",
        "diffrn_radiation_wavelength",
        "diffrn_radiation_probe",
        "diffrn_radiation_type",
        "cell_measurement_temperature",
        "diffrn_ambient_temperature",
        "exptl_crystal_F_000",
    ] {
        if !source.get(k).is_empty() {
            output.set(k, source.get(k))
        }
    }
    output.set(
        "audit_creation_method",
        "Ariadne Do symmetry-projected trial model",
    );
    formats::add_ops(&mut output, &g.ops);
    if source.has("atom_type_symbol") {
        for (k, col) in &source.columns {
            if k.starts_with("atom_type_") && source.same("atom_type_symbol", k) {
                for x in col {
                    output.push(k, x, 4)
                }
            }
        }
    }
    if !output.has("atom_type_scat_symbol") {
        crate::scattering::Table::read(source)?.write(&mut output)
    }
    Ok(output)
}

pub(super) struct Fit {
    pub model: Block,
    pub summary: Value,
    pub orbits: Vec<Value>,
    pub rms: f64,
    pub strain: f64,
    pub group: &'static SpaceGroup,
}
struct Map {
    operation: usize,
    image: usize,
    delta: V,
}

pub(super) fn project(
    b: &Block,
    m: &Model,
    g: &'static SpaceGroup,
    shift: V,
    tol: f64,
    metric: &Metric,
    bins: &Bins,
    audit: bool,
) -> Result<Fit> {
    ensure!(
        origin::subgroup(&m.ops, &g.ops, shift),
        "origin shift does not map the input and target operations to nested groups"
    );
    let cell = &metric.cell;
    let mut output = if audit {
        header(b, cell, g)?
    } else {
        Block::default()
    };
    let n = m.images.len();
    let mut done = vec![false; n];
    let mut labels = HashSet::new();
    let mut max = 0f64;
    let mut rms = 0.;
    let mut count = 0usize;
    let mut special = 0usize;
    let mut tensor_sum = 0.;
    let mut nt = 0usize;
    let mut peak = 0f64;
    let mut orbits = vec![];
    // Representatives are selected in source order. This keeps a stable
    // label even for general positions split across a periodic boundary.
    for i in 0..n {
        if done[i] {
            continue;
        }
        let site = m.atom(i);
        let start = m.images[i].p + shift;
        let mut mapping = Vec::with_capacity(g.ops.len());
        let mut multiplicity = BTreeMap::new();
        let mut avg = V::zeros();
        let mut u = M::zeros();
        for (operation, op) in g.ops.iter().enumerate() {
            let expected = op.apply(start) - shift;
            let mut best = (usize::MAX, V::zeros(), f64::INFINITY);
            let mut second = f64::INFINITY;
            bins.neighbors(expected, |j| {
                if site.el != m.atom(j).el {
                    return;
                }
                let d = m.images[j].p - expected;
                if !cell.near(d, tol + 1e-8) || !compatible(b, site, m.atom(j)) {
                    return;
                }
                let (_, delta, distance) = cell.nearest(d);
                if distance < best.2 {
                    second = best.2;
                    best = (j, delta, distance)
                } else if distance < second {
                    second = distance
                }
            });
            let (j, delta, length) = best;
            ensure!(
                j < n,
                "{} → {} has no matching site within {:.5} Å of equal composition and displacement model",
                site.label,
                op.xyz(),
                tol
            );
            ensure!(
                second > length + 1e-7,
                "{} → {} has tied site assignments",
                site.label,
                op.xyz()
            );
            ensure!(
                !done[j],
                "{} → {} overlaps another orbit at {}",
                site.label,
                op.xyz(),
                m.label(j)
            );
            *multiplicity.entry(j).or_insert(0usize) += 1;
            let q = metric.cart_ops[operation];
            avg += q.transpose() * delta;
            let r = q.transpose() * metric.rotation;
            u += r * m.images[j].u * r.transpose();
            mapping.push(Map {
                operation,
                image: j,
                delta,
            });
            peak = peak.max(length);
        }
        let size = multiplicity.len();
        ensure!(
            multiplicity.values().all(|&v| v * size == g.ops.len()),
            "{} inconsistent orbit-stabilizer multiplicity",
            site.label
        );
        if size < g.ops.len() {
            special += 1
        }
        avg /= g.ops.len() as f64;
        u /= g.ops.len() as f64;
        u = (u + u.transpose()) * 0.5;
        let position = wrap(start + cell.inv * avg).map(|x| {
            if (1. - x).abs() < 1e-10 || x < 1e-10 {
                0.
            } else {
                x
            }
        });
        let mut sites = vec![];
        let mut generated = BTreeMap::new();
        for item in mapping {
            let j = item.image;
            let q = metric.cart_ops[item.operation];
            let diff = q * avg - item.delta;
            let dist = diff.norm();
            ensure!(
                dist <= tol + 1e-7,
                "{} requires a site shift of {dist:.5} Å",
                m.label(j)
            );
            let t = metric.rotation.transpose() * q;
            let u_diff = (t * u * t.transpose() - m.images[j].u).norm();
            if let Some(v) = generated.get(&j) {
                let err: V = diff - v;
                ensure!(
                    err.norm() < 1e-6,
                    "{}: inconsistent action at a special position",
                    site.label
                );
                continue;
            }
            generated.insert(j, diff);
            done[j] = true;
            max = max.max(dist);
            rms += dist * dist;
            if site.u.is_some() {
                nt += 1;
                tensor_sum += u_diff * u_diff
            }
            if audit {
                sites.push(json!({"input_atom":m.label(j),"input_image":j+1,"input_operation":m.ops[m.images[j].op].xyz(),
                    "target_operation":g.ops[item.operation].xyz(),"shift_A":dist,"cartesian_shift_A":diff.as_slice(),
                    "tensor_change_A2":site.u.map(|_|u_diff)}));
            }
        }
        count += 1;
        if audit {
            let mut label = site.label.clone();
            let mut counter = 1;
            while !labels.insert(label.to_ascii_lowercase()) {
                counter += 1;
                label = format!("{}_{counter}", site.label)
            }
            let adp = site.aniso.map(|_| {
                let t = M::from_diagonal(&cell.recip.map(f64::recip)) * cell.inv;
                let cif = t * u * t.transpose();
                crate::covariance::PAIRS.map(|ij| cif[ij])
            });
            let symbol = b.row("atom_site_type_symbol", site.row);
            formats::add_site(
                &mut output,
                &label,
                if symbol.is_empty() { &site.el } else { symbol },
                position,
                site.occ,
                site.u.map(|_| u.trace() / 3.),
                adp,
                &site.group,
                &site.assembly,
            );
            output.push("atom_site_site_symmetry_order", g.ops.len() / size, 1);
            for (k, v) in &b.columns {
                if k.starts_with("ariadne_atom_site_") && b.same("atom_site_label", k) {
                    output.push(k, &v[site.row], 1)
                }
            }
            orbits.push(json!({"label":label,"element":site.el,"multiplicity":size,"stabilizer_order":g.ops.len()/size,
                "frac":position.as_slice(),"U_cart_A2":site.u.map(|_|rows(u)),"members":sites}));
        }
    }
    ensure!(done.iter().all(|v| *v), "incomplete assignment");
    rms = (rms / n as f64).sqrt();
    let summary = json!({"group":g.hm,"IT_number":g.n,"hall":g.hall,"operations":g.ops.len(),
        "original_operations":m.ops.len(),"index":m.ops.len().max(g.ops.len())/m.ops.len().min(g.ops.len()),
        "input_asu_sites":m.atoms.len(),"asu_sites":count,"images":n,"special_sites":special,
        "origin_shift_add_to_input":shift.as_slice(),"cell":cell.p,"max_principal_strain":metric.strain,
        "max_operation_mismatch_A":peak,"rms_site_shift_A":rms,"max_site_shift_A":max,
        "rms_tensor_change_A2":(nt>0).then(||(tensor_sum/nt as f64).sqrt()),"tolerance_A":tol,
        "selection":"all input sites including hydrogen, occupancy, element, disorder and displacement-model preserving"});
    Ok(Fit {
        model: output,
        summary,
        orbits,
        rms,
        strain: metric.strain,
        group: g,
    })
}
