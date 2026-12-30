use crate::{
    cif::{Block, at, number, su},
    lattice::*,
    report::Report,
};
use anyhow::{Context, Result, ensure};
use serde_json::json;
use std::collections::{BTreeMap, BTreeSet, HashSet};
use std::f64::consts::PI;

#[derive(Clone, Debug)]
pub struct Atom {
    pub label: String,
    pub el: String,
    pub p: V,
    pub sigma: V,
    pub occ: f64,
    pub u: Option<f64>,
    pub assembly: String,
    pub group: String,
    pub mult: usize,
    pub aniso: Option<[f64; 6]>,
    pub err: [f64; 6],
    pub row: usize,
}
impl Atom {
    pub fn e(&self) -> &'static Element {
        &ELEMENTS[&self.el]
    }
    pub fn h(&self) -> bool {
        self.e().z == 1
    }
    /// A negative CIF disorder group describes a component disordered
    /// about a symmetry element. SHELXL uses negative PART numbers for it.
    pub fn symmetry_disorder(&self) -> bool {
        self.group.starts_with('-') && self.group.parse::<i32>().is_ok_and(|v| v < 0)
    }
    pub fn exclusive(&self, b: &Atom) -> bool {
        !matches!(self.group.as_str(), "" | "0")
            && !matches!(b.group.as_str(), "" | "0")
            && self.assembly == b.assembly
            && self.group != b.group
    }
    pub fn species(&self) -> serde_json::Value {
        json!({"label":self.label,"element":self.el,"fractional":self.p.as_slice(),"sigma":self.sigma.as_slice(),"occupancy":self.occ,"Ueq_A2":self.u,"Uij_A2":self.aniso,"disorder_assembly":self.assembly,"disorder_group":self.group,"multiplicity":self.mult})
    }
}
#[derive(Clone, Debug)]
pub struct Image {
    pub site: usize,
    pub op: usize,
    pub p: V,
    pub u: M,
    pub transform: M,
    pub shift: H,
}
impl Image {
    pub fn projected_error(&self, a: &Atom, n: V) -> f64 {
        let v = self.transform.transpose() * n;
        let weights = [
            v.x * v.x,
            v.y * v.y,
            v.z * v.z,
            2. * v.x * v.y,
            2. * v.x * v.z,
            2. * v.y * v.z,
        ];
        weights
            .iter()
            .zip(a.err)
            .filter(|(_, e)| e.is_finite())
            .map(|(w, e)| (w * e).powi(2))
            .sum::<f64>()
            .sqrt()
    }
}
pub struct Model {
    pub covariance: Option<std::sync::Arc<crate::covariance::Physical>>,
    pub c: Cell,
    pub ops: Vec<Op>,
    pub atoms: Vec<Atom>,
    pub images: Vec<Image>,
    pub origin: Vec<usize>,
    pub ids: BTreeMap<String, usize>,
    pub counts: BTreeMap<String, f64>,
}
pub fn tensor(t: [f64; 6]) -> M {
    M::new(t[0], t[3], t[4], t[3], t[1], t[5], t[4], t[5], t[2])
}
pub fn zero_if_nan(x: f64) -> f64 {
    if x.is_finite() { x } else { 0. }
}
pub fn opt(x: f64) -> Option<f64> {
    x.is_finite().then_some(x)
}
fn sites(b: &Block, c: &Cell, r: &mut Report) -> Vec<Atom> {
    let mut atoms = Vec::new();
    let labels = b.col("atom_site_label");
    let cart = !b.has("atom_site_fract_x") && b.has("atom_site_cartn_x");
    let coord =
        ["x", "y", "z"].map(|t| format!("atom_site_{}_{t}", if cart { "cartn" } else { "fract" }));
    if labels.is_empty() && coord.iter().all(|k| !b.has(k)) {
        r.plat_id(
            11,
            'A',
            "SITE.TABLE",
            "No atom sites in the structural data block",
        );
        r.evidence(json!({"field":"_atom_site_label","cif_line":(b.header_line>0).then_some(b.header_line)}));
        return atoms;
    }
    if labels.is_empty() || coord.iter().any(|k| !b.same("atom_site_label", k)) {
        r.add(
            'A',
            "SITE.TABLE",
            "Missing or unaligned atom labels and coordinates",
        );
        return atoms;
    }
    for col in [
        "atom_site_type_symbol",
        "atom_site_occupancy",
        "atom_site_u_iso_or_equiv",
        "atom_site_b_iso_or_equiv",
        "atom_site_disorder_group",
        "atom_site_disorder_assembly",
    ] {
        if b.has(col) && !b.same("atom_site_label", col) {
            r.add('A', "SITE.TABLE", format!("Unaligned _{col}"));
            return atoms;
        }
    }
    let mut seen = HashSet::with_capacity(labels.len());
    atoms.reserve(labels.len());
    let coord = coord.each_ref().map(|t| b.col(t));
    let [symbols, occupancies, iso_u, iso_b, assembly, group] = [
        "atom_site_type_symbol",
        "atom_site_occupancy",
        "atom_site_u_iso_or_equiv",
        "atom_site_b_iso_or_equiv",
        "atom_site_disorder_assembly",
        "atom_site_disorder_group",
    ]
    .map(|k| b.col(k));
    for (i, name) in labels.iter().enumerate() {
        if matches!(name.as_str(), "" | "?" | ".") || !seen.insert(name.to_ascii_lowercase()) {
            r.add(
                'A',
                "SITE.LABEL",
                format!("Duplicate or invalid label {name}"),
            );
            continue;
        }
        let symbol = at(symbols, i);
        let Some(el) = element(
            if symbol.is_empty() { name } else { symbol },
            symbol.is_empty(),
        ) else {
            r.add(
                'A',
                "SITE.ELEMENT",
                format!("{name}: unknown element {symbol}"),
            );
            continue;
        };
        let mut p = V::from_fn(|j, _| number(at(coord[j], i)));
        if cart {
            p = c.inv * p
        }
        if !p.iter().all(|x| x.is_finite() && x.abs() <= 1e6) {
            r.add('A', "SITE.COORD", format!("{name} invalid coordinates"));
            continue;
        }
        let sigma = V::from_fn(|j, _| zero_if_nan(su(at(coord[j], i))));
        let mut occ = if occupancies.is_empty() {
            1.
        } else {
            number(at(occupancies, i))
        };
        if !occ.is_finite() {
            r.add(
                'B',
                "OCC.UNKNOWN",
                format!("{name} occupancy unknown, unit occupancy used"),
            );
            occ = 1.
        }
        if occ > 1. + 1e-8 {
            r.plat_id(
                75,
                'A',
                "OCC.RANGE",
                format!("{name} occupancy {occ} exceeds unity"),
            );
            r.evidence(
                json!({"field":"_atom_site_occupancy","row":i+1,"atom":name,"occupancy":occ,
                "standard_uncertainty":opt(su(at(occupancies,i)))}),
            );
        } else if occ < 0. {
            r.add('A', "OCC.RANGE", format!("{name} occupancy {occ}"));
            r.evidence(
                json!({"field":"_atom_site_occupancy","row":i+1,"atom":name,"occupancy":occ}),
            )
        } else if occ == 0. {
            r.add('C', "OCC.ZERO", name)
        }
        let u = opt(number(at(iso_u, i))).or_else(|| opt(number(at(iso_b, i)) / (8. * PI * PI)));
        if let Some(x) = u {
            if x <= 0. {
                r.add('B', "ADP.NONPOS", format!("{name} U = {x:.5} A^2"));
                r.evidence(json!({"atom":name,"row":i+1,"field":if number(at(iso_u,i)).is_finite(){"_atom_site_u_iso_or_equiv"}else{"_atom_site_b_iso_or_equiv"},"U_A2":x}))
            } else if x > 0.2 && el != "H" && el != "D" {
                r.add('C', "ADP.LARGE", format!("{name} U = {x:.4} A^2"))
            }
        }
        atoms.push(Atom {
            label: name.clone(),
            el,
            p,
            sigma,
            occ,
            u,
            assembly: at(assembly, i).into(),
            group: at(group, i).into(),
            mult: 1,
            aniso: None,
            err: [0.; 6],
            row: i,
        });
    }
    r.count("sites_asu", atoms.len());
    atoms
}
fn anisotropic(
    b: &Block,
    c: &Cell,
    ids: &BTreeMap<String, usize>,
    atoms: &mut [Atom],
    r: &mut Report,
) {
    let mut seen = HashSet::new();
    let is_b = !b.has("atom_site_aniso_u_11") && b.has("atom_site_aniso_b_11");
    let factor = if is_b { 8. * PI * PI } else { 1. };
    let tags = ["11", "22", "33", "12", "13", "23"]
        .map(|k| format!("atom_site_aniso_{}_{k}", if is_b { "b" } else { "u" }));
    let key = "atom_site_aniso_label";
    if b.has(key) && tags.iter().any(|k| !b.same(key, k)) {
        r.add(
            'B',
            "ADP.INCOMPLETE",
            "Incomplete anisotropic displacement loop",
        );
        return;
    }
    let tags = tags.each_ref().map(|t| b.col(t));
    let transform = c.a * M::from_diagonal(&c.recip);
    for (i, label) in b.col(key).iter().enumerate() {
        let k = label.to_ascii_lowercase();
        if !seen.insert(k.clone()) {
            r.add('A', "ADP.DUPLICATE", label);
            continue;
        }
        let Some(&a) = ids.get(&k) else {
            r.add('B', "ADP.ORPHAN", label);
            continue;
        };
        let x = &mut atoms[a];
        let t = std::array::from_fn(|j| number(at(tags[j], i)) / factor);
        if !t.iter().all(|x| x.is_finite()) {
            r.add('B', "ADP.INCOMPLETE", format!("{label} incomplete Uij"));
            continue;
        }
        let u = transform * tensor(t) * transform.transpose();
        let eig = u.symmetric_eigen().eigenvalues;
        let ueq = u.trace() / 3.;
        if eig.min() <= 0. {
            r.add(
                'A',
                "ADP.NPD",
                format!("{label} minimum principal U = {:.6} A^2", eig.min()),
            );
            r.evidence(json!({"atom":label,"eigenvalues_A2":eig.as_slice()}));
        } else if eig.max() / eig.min() > 9. && !x.h() {
            let amplitude = (eig.max() / eig.min()).sqrt();
            r.add(
                crate::validation::grade(amplitude, [3., 4., 5.]),
                "ADP.RATIO",
                format!("{label} longest/shortest RMS displacement = {amplitude:.3}"),
            );
            r.evidence(
                json!({"atom":label,"amplitude_ratio":amplitude,"Umax_Umin":amplitude*amplitude}),
            )
        }
        if let Some(v) = x.u {
            let diff = (ueq - v).abs();
            let standard = diff > 0.002 + 1e-10;
            if standard || (r.scientific() && diff > 0.001_f64.max(ueq.abs() * 0.05)) {
                let msg = format!("{label} reported {v:.5} vs calculated {ueq:.5} A^2");
                if standard {
                    r.plat_id(
                        224,
                        crate::validation::grade(diff - 1e-10, [0.002, 0.003, 0.005]),
                        "ADP.UEQ",
                        msg,
                    );
                } else {
                    r.add('C', "ADP.UEQ", msg);
                }
                r.evidence(json!({"atom":label,"reported_A2":v,"calculated_A2":ueq,"absolute_difference_A2":diff,
                    "method":"trace(U_cartesian)/3","Uij_A2":t,"tensor_line":b.source_line(key,i)}));
            }
        }
        x.u = Some(ueq);
        x.aniso = Some(t);
        x.err = std::array::from_fn(|j| zero_if_nan(su(at(tags[j], i))) / factor);
    }
    for a in atoms {
        if a.aniso.is_none()
            && ["atom_site_adp_type", "atom_site_thermal_displace_type"]
                .iter()
                .any(|t| b.row(t, a.row).to_ascii_lowercase().ends_with("ani"))
        {
            r.add('B', "ADP.MISSING", &a.label)
        }
    }
    r.count("aniso_sites", seen.len());
}
impl Model {
    pub fn make(b: &Block, r: &mut Report) -> Option<Self> {
        let c = Cell::get(b, r)?;
        let ops = symmetry(b, &c, r);
        let mut atoms = sites(b, &c, r);
        let ids = atoms
            .iter()
            .enumerate()
            .map(|(i, a)| (a.label.to_ascii_lowercase(), i))
            .collect();
        anisotropic(b, &c, &ids, &mut atoms, r);
        // A reported Ueq is not a refined Uiso. Classify only after the
        // anisotropic loop has been matched by label.
        for f in r.findings.iter_mut().filter(|f| f.id == "ADP.NONPOS") {
            if let Some(x) = f.evidence["atom"]
                .as_str()
                .and_then(|name| ids.get(&name.to_ascii_lowercase()))
                .map(|&idx| &atoms[idx])
                && x.aniso.is_none()
                && x.u.is_some_and(|v| v < 0.)
                && !b
                    .row("atom_site_adp_type", x.row)
                    .to_ascii_lowercase()
                    .contains("ani")
            {
                f.code = "PLAT203".into();
                f.kind = crate::report::kind(&f.code);
                f.level = 'A';
                f.update_signature();
            }
        }
        let ops = ops?;
        if atoms.is_empty() {
            return None;
        }
        if c.recip.max() > 25. || atoms.len() * ops.len() > 2_000_000 {
            r.add(
                'B',
                "SITE.LIMIT",
                "Expansion exceeds capacity or cell too small",
            );
            return None;
        }
        let mut images: Vec<Image> = Vec::with_capacity(atoms.len());
        let mut origin = Vec::with_capacity(atoms.len());
        let mut counts = BTreeMap::new();
        let mut op_order = (0..ops.len()).collect::<Vec<_>>();
        op_order.sort_by_key(|&i| ops[i] != Op::identity());
        let order_col = b.col("atom_site_site_symmetry_order");
        let transform: Vec<_> = ops
            .iter()
            .map(|op| c.a * op.rot.cast::<f64>() * M::from_diagonal(&c.recip))
            .collect();
        for (i, x) in atoms.iter_mut().enumerate() {
            let start = images.len();
            origin.push(start);
            for &j in &op_order {
                let op = ops[j];
                let raw = op.apply(x.p);
                let pos = wrap(raw);
                if images[start..].iter().any(|im| c.near(im.p - pos, 0.002)) {
                    continue;
                }
                let transform = transform[j];
                let u = x.aniso.map_or_else(
                    || M::identity() * x.u.unwrap_or(0.),
                    |t| transform * tensor(t) * transform.transpose(),
                );
                images.push(Image {
                    site: i,
                    op: j,
                    p: pos,
                    u,
                    transform,
                    shift: ivec(pos - raw),
                });
            }
            x.mult = images.len() - start;
            let order = number(at(order_col, x.row));
            if order.is_finite() && (order * x.mult as f64 - ops.len() as f64).abs() > 0.01 {
                r.add('B', "SITE.ORDER", &x.label)
            }
            *counts.entry(x.el.clone()).or_default() += x.mult as f64 * x.occ;
        }
        // SHELXL-97 often exported orbit stabilizer order in this obsolete field.
        // Use that convention only if the entire column supports it.
        for key in [
            "atom_site_symmetry_multiplicity",
            "atom_site_site_symmetry_multiplicity",
        ] {
            if !b.has(key) {
                continue;
            }
            let legacy = key == "atom_site_symmetry_multiplicity"
                && !b.has("atom_site_site_symmetry_order")
                && atoms.len() >= 2
                && atoms
                    .iter()
                    .all(|x| (b.n(key, x.row) * x.mult as f64 - ops.len() as f64).abs() < 0.01)
                && atoms
                    .iter()
                    .any(|x| (b.n(key, x.row) - x.mult as f64).abs() > 0.01);
            if legacy {
                r.info(
                    "multiplicity_convention",
                    "legacy stabilizer order inferred",
                );
                continue;
            }
            for x in &atoms {
                let mult = b.n(key, x.row);
                if mult.is_finite() && (mult - x.mult as f64).abs() > 0.01 {
                    r.add(
                        'B',
                        "SITE.MULT",
                        format!("{} reported {mult}, calculated {}", x.label, x.mult),
                    )
                }
            }
        }
        r.count("sites_cell", images.len());
        let model = Self {
            c,
            ops,
            atoms,
            images,
            origin,
            ids,
            counts,
            covariance: None,
        };
        model.composition(b, r);
        model.short_contacts(r);
        Some(model)
    }
    pub fn atom(&self, im: usize) -> &Atom {
        &self.atoms[self.images[im].site]
    }
    pub fn label(&self, im: usize) -> &str {
        &self.atom(im).label
    }
    pub fn atom_id(&self, label: &str) -> Result<usize> {
        self.ids
            .get(&label.to_ascii_lowercase())
            .copied()
            .with_context(|| format!("unknown atom {label}"))
    }
    pub fn max_z(&self) -> usize {
        self.atoms.iter().map(|a| a.e().z).max().unwrap_or(0)
    }
    pub fn trace(&self, im: usize, s: H) -> serde_json::Value {
        let i = &self.images[im];
        let h: H = std::array::from_fn(|k| i.shift[k] + s[k]);
        json!({"atom":self.label(im),"symop":self.ops[i.op].xyz(),"operation_index":i.op+1,"translation":h,"fractional":(i.p+vec(s)).as_slice()})
    }
    /// Different images of a negative PART can overlap without coexisting.
    /// Test for one common affine operation, including whole-cell translations.
    /// A special position can have several equivalent operations.
    pub fn split_images(&self, i: usize, j: usize, s: H) -> bool {
        let (x, y) = (self.atom(i), self.atom(j));
        if !x.symmetry_disorder() && !y.symmetry_disorder() {
            return false;
        }
        let (a, b) = (&self.images[i], &self.images[j]);
        if a.op == b.op && a.shift == crate::graph::add(b.shift, s) {
            return false;
        }
        if x.mult == self.ops.len() && y.mult == self.ops.len() {
            return true;
        }
        !self.ops.iter().any(|op| {
            let shift = a.p - op.apply(x.p);
            let step = shift.map(f64::round);
            (self.c.a * (shift - step)).norm() < 0.002
                && (self.c.a * (b.p + vec(s) - op.apply(y.p) - step)).norm() < 0.002
        })
    }
    pub fn same_split_component(&self, i: usize, j: usize, s: H) -> bool {
        let (x, y) = (self.atom(i), self.atom(j));
        x.symmetry_disorder()
            && x.group == y.group
            && x.assembly == y.assembly
            && self.split_images(i, j, s)
    }
    pub fn short_contacts(&self, r: &mut Report) {
        let cov: Vec<_> = self.atoms.iter().map(|a| a.e().cov).collect();
        let max_cutoff = 0.45_f64.max(1.44 * cov.iter().copied().fold(0., f64::max));
        let bins = crate::graph::Bins::new(self, max_cutoff);
        // Bound actual local work, independent of the cell volume. A
        // primitive cell shorter than the cutoff can have several images.
        let repeats = self
            .c
            .recip
            .iter()
            .map(|q| (2. * q * max_cutoff + 1e-8).floor() as u64 + 1)
            .product::<u64>();
        let mut remaining = 500_000_000u64;
        let mut shared = BTreeSet::new();
        let mut closest = BTreeMap::<usize, (f64, usize, H)>::new();
        for (i, x) in self.atoms.iter().enumerate() {
            if x.occ <= 0. {
                continue;
            }
            let p = self.images[self.origin[i]].p;
            shared.clear();
            closest.clear();
            bins.neighbors(p, |j| {
                remaining = remaining.saturating_sub(repeats);
                if remaining == 0 {
                    return;
                }
                let im = &self.images[j];
                let y = &self.atoms[im.site];
                if y.occ <= 0. {
                    return;
                }
                if j == self.origin[i] && repeats == 1 {
                    return;
                }
                let cutoff = 0.45_f64.max(0.72 * (cov[i] + cov[im.site]));
                self.c.shifts(im.p - p, cutoff, |s, _, d| {
                    if self.same_split_component(self.origin[i], j, s) {
                        return;
                    }
                    if d < 0.002 {
                        if im.site != i {
                            shared.insert(im.site);
                            shared.insert(i);
                        }
                        return;
                    }
                    if im.site < i || x.exclusive(y) || d >= cutoff {
                        return;
                    }
                    // Lexicographic tie breaking preserves the original
                    // direct sum's order across bin and cell boundaries.
                    let v = (d, j, s);
                    if closest.get(&im.site).is_none_or(|old| v < *old) {
                        closest.insert(im.site, v);
                    }
                })
            });
            if remaining == 0 || r.findings.len() > 200_000 {
                r.error = true;
                r.add(
                    'A',
                    "SITE.LIMIT",
                    "Periodic contact scan exceeded local work or output capacity",
                );
                return;
            }
            if shared.len() > 1 && shared.first() == Some(&i) {
                let total: f64 = shared.iter().map(|&j| self.atoms[j].occ).sum();
                let names = shared
                    .iter()
                    .map(|&j| self.atoms[j].label.as_str())
                    .collect::<Vec<_>>()
                    .join(", ");
                let (l, k) = if total > 1.005 {
                    ('A', "OCC.OVERLAP")
                } else {
                    ('G', "OCC.SHARED")
                };
                r.add(
                    l,
                    k,
                    format!("{names} share a position, occupancy sum {total:.4}"),
                )
            }
            for &(d, j, s) in closest.values() {
                let y = self.atom(j);
                let level = if x.occ < 0.999 || y.occ < 0.999 {
                    'C'
                } else if d < 0.5 {
                    'A'
                } else {
                    'B'
                };
                r.add(
                    level,
                    "GEO.SHORT",
                    format!("{} -- {} = {d:.4} A", x.label, y.label),
                );
                r.evidence(json!({"distance_A":d,"a":self.trace(self.origin[i],[0;3]),"b":self.trace(j,s)}))
            }
        }
        r.info("contacts", "completed")
    }
    pub fn composition(&self, b: &Block, r: &mut Report) {
        let mass: f64 = self.counts.iter().map(|(k, v)| v * ELEMENTS[k].mass).sum();
        let electrons: f64 = self
            .counts
            .iter()
            .map(|(k, v)| v * ELEMENTS[k].z as f64)
            .sum();
        let rho = mass / (0.602214076 * self.c.volume);
        let z = b.num("cell_formula_units_z");
        let f = b.num("exptl_crystal_F_000");
        let dens = b.num("exptl_crystal_density_diffrn");
        r.metric("model_density_g_cm3", rho);
        r.metric("model_electrons", electrons);
        r.metric("Z", z);
        r.info(
            "cell_contents",
            self.counts
                .iter()
                .map(|(k, v)| format!("{k}{v}"))
                .collect::<Vec<_>>()
                .join(" "),
        );
        if (dens - rho).abs() > 0.01_f64.max(0.02 * rho) {
            r.add(
                'C',
                "CHEM.DENSITY",
                format!("Reported {dens:.4} vs model {rho:.4} g/cm3"),
            )
        }
        if (f - electrons).abs() > 2_f64.max(0.02 * electrons) {
            r.add(
                'C',
                "CHEM.F000",
                format!("F(000) reported {f:.2} vs neutral-atom {electrons:.2}"),
            )
        }
        if z <= 0. {
            r.add('A', "CHEM.Z", "Non-positive Z")
        }
        let sum = b.get("chemical_formula_sum");
        if sum.is_empty() {
            return;
        }
        r.info("formula", sum);
        let Ok(formula) = formula(sum) else {
            r.add('G', "CHEM.PARSE", format!("Unrecognized formula {sum}"));
            return;
        };
        let mw: f64 = formula.iter().map(|(k, v)| v * ELEMENTS[k].mass).sum();
        let mr = b.num("chemical_formula_weight");
        r.metric("formula_Mr", mw);
        if (mw - mr).abs() > 0.1_f64.max(mw * 0.002) {
            r.add(
                'B',
                "CHEM.MASS",
                format!("Reported {mr:.2} vs formula {mw:.2}"),
            )
        }
        if z > 0. {
            let mut diff = Vec::new();
            for k in self
                .counts
                .keys()
                .chain(formula.keys())
                .collect::<BTreeSet<_>>()
            {
                let obs = self.counts.get(k).copied().unwrap_or(0.) / z;
                let expected = formula.get(k).copied().unwrap_or(0.);
                if (obs - expected).abs() > 0.02_f64.max(0.005 * expected) {
                    diff.push(format!("{k} {obs:.3}/{expected:.3}"))
                }
            }
            if !diff.is_empty() {
                r.add(
                    'B',
                    "CHEM.SUM",
                    format!("Model per Z / formula: {}", diff.join(", ")),
                )
            }
        } else if z.is_nan() {
            r.add('G', "CHEM.NO_Z", "Missing Z")
        }
    }
}
/// Parse sum formulae, moieties, and bracketed solvent fragments. Never
/// compare only a partially parsed prefix.
pub fn formula(s: &str) -> Result<BTreeMap<String, f64>> {
    fn weight(s: &mut &str) -> Result<f64> {
        let len = s
            .bytes()
            .take_while(|x| x.is_ascii_digit() || *x == b'.')
            .count();
        if len == 0 {
            return Ok(1.);
        }
        let n = number(&s[..len]);
        *s = &s[len..];
        ensure!(n > 0. && n < 1e8, "invalid multiplier");
        Ok(n)
    }
    fn group(s: &mut &str, depth: usize) -> Result<BTreeMap<String, f64>> {
        ensure!(depth < 25, "formula nesting too deep");
        let mut out = BTreeMap::new();
        while !s.is_empty() && !s.starts_with([')', ']', ',']) {
            let mut sub = BTreeMap::new();
            if s.starts_with(['(', '[']) {
                let close = if s.starts_with('(') { ')' } else { ']' };
                *s = &s[1..];
                sub = group(s, depth + 1)?;
                ensure!(s.starts_with(close), "unbalanced formula");
                *s = &s[1..];
            } else {
                ensure!(s.as_bytes()[0].is_ascii_uppercase(), "element expected");
                let n = if s.as_bytes().get(1).is_some_and(|x| x.is_ascii_lowercase()) {
                    2
                } else {
                    1
                };
                let symbol = &s[..n];
                ensure!(ELEMENTS.contains_key(symbol), "unknown element {symbol}");
                *s = &s[n..];
                sub.insert(symbol.into(), 1.);
            }
            let factor = weight(s)?;
            for (k, v) in sub {
                *out.entry(k).or_insert(0.) += factor * v;
            }
        }
        ensure!(!out.is_empty(), "empty formula");
        Ok(out)
    }
    // Separated charge belongs to the preceding moiety, distinct from an atom count.
    static CHARGE: std::sync::LazyLock<regex::Regex> = std::sync::LazyLock::new(|| {
        regex::Regex::new(r"(?:\s+\d*[+-]|[+-])\s*([,)\]]|$)").unwrap()
    });
    let compact = CHARGE
        .replace_all(s, "$1")
        .replace([' ', '\n', '\t'], "")
        .replace('·', ",");
    let mut out = BTreeMap::new();
    for mut part in compact.split(',') {
        let scale = weight(&mut part)?;
        let map = group(&mut part, 0)?;
        ensure!(part.is_empty(), "trailing formula text");
        for (k, v) in map {
            *out.entry(k).or_insert(0.) += scale * v;
        }
    }
    Ok(out)
}
