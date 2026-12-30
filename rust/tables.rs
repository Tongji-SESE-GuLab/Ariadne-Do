//! Publication tables. Every geometry row refers to a concrete symmetry
//! image. Rounding is confined to displayed values. The geometry CIF
//! includes the operations in the same order as the generated image codes.
use crate::{
    cif::{self, Block},
    formats, geometry,
    graph::Graph,
    lattice::*,
    model::Model,
    options::Args,
    report::{Document, Report},
};
use anyhow::{Context, Result, bail, ensure};
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write,
};

pub fn item(s: &str) -> Option<&'static str> {
    Some(match s.trim().to_ascii_lowercase().as_str() {
        "radius" | "radii" => "radii",
        "cell" => "cell",
        "symm" | "symmetry" | "operators" => "symm",
        "atom" | "atoms" | "sites" => "atoms",
        "uij" | "adp" => "uij",
        "bond" | "bonds" => "bonds",
        "angle" | "angles" => "angles",
        "torsion" | "torsions" => "torsions",
        "hbonds" | "hydrogen_bonds" | "hbond" => "hbonds",
        "contacts" => "contacts",
        "all" => "all",
        _ => return None,
    })
}
#[derive(Default)]
struct Filter {
    include: BTreeSet<String>,
    exclude: BTreeSet<String>,
    atoms: BTreeSet<String>,
    hide: bool,
}
impl Filter {
    fn new(a: &Args, m: Option<&Model>) -> Result<Self> {
        let parts = |s: &Option<String>| -> Result<BTreeSet<String>> {
            let mut out = BTreeSet::new();
            for n in s.iter().flat_map(|x| x.split(',').map(str::trim)) {
                if n.eq_ignore_ascii_case("metals") {
                    out.extend(
                        ELEMENTS
                            .iter()
                            .filter(|(_, e)| e.metal)
                            .map(|(s, _)| s.clone()),
                    )
                } else {
                    out.insert(
                        element(n, false)
                            .filter(|e| n.eq_ignore_ascii_case(e))
                            .with_context(|| format!("unknown filter element {n}"))?,
                    );
                }
            }
            Ok(out)
        };
        let mut atoms = BTreeSet::new();
        if a.atoms.is_some() {
            let m = m.context("provide a model to filter atom labels")?;
            for label in a.labels()? {
                atoms.insert(m.atoms[m.atom_id(label)?].label.clone());
            }
        }
        Ok(Self {
            include: parts(&a.include)?,
            exclude: parts(&a.exclude)?,
            atoms,
            hide: a.hide_h,
        })
    }
    fn allow(&self, el: &str) -> bool {
        !self.exclude.contains(el) && !(self.hide && ELEMENTS[el].z == 1)
    }
    fn include(&self, el: &str) -> bool {
        self.include.is_empty() || self.include.contains(el)
    }
    fn sites(&self, m: &Model, labels: &[&str]) -> bool {
        let mut hit = false;
        for &s in labels {
            let Ok(id) = m.atom_id(s) else { return false };
            let atom = &m.atoms[id];
            if !self.allow(&atom.el) {
                return false;
            }
            if self.include(&atom.el) && (self.atoms.is_empty() || self.atoms.contains(s)) {
                hit = true
            }
        }
        hit
    }
}
fn radii_values(filter: &Filter, r: &Report) -> Vec<Value> {
    let custom = r.data.get("bond_radii_A");
    let mut table=ELEMENTS.iter().filter(|(el,_)|filter.include(el)&&filter.allow(el)).map(|(el,e)|{
        let radius=custom.and_then(|v|v.as_object()).and_then(|t|t.iter().find(|(key,_)|key.eq_ignore_ascii_case(el))).and_then(|(_,v)|v.as_f64()).unwrap_or(e.cov);
        json!({"Element":el,"Z":e.z,"Mass_Da":e.mass,"Covalent_A":radius,"vdW_A":e.vdw,"Metal":e.metal})
    }).collect::<Vec<_>>();
    table.sort_by_key(|v| v["Z"].as_u64());
    table
}
pub fn radii(a: &Args) -> Result<Report> {
    let mut r = Report::new("elements", "radii", "rust");
    r.info("command", &a.command);
    ensure!(
        a.join.is_empty() && a.detach.is_empty(),
        "provide a model for bond edits"
    );
    crate::graph::list_radii(a, &mut r)?;
    let values = radii_values(&Filter::new(a, None)?, &r);
    r.put("radii", values);
    r.put("table_order", ["radii"]);
    Ok(r)
}
const ALL: [&str; 10] = [
    "cell", "symm", "atoms", "uij", "bonds", "angles", "torsions", "hbonds", "contacts", "radii",
];
fn headings(k: &str) -> (&'static str, &'static [&'static str]) {
    match k {
        "radii" => (
            "Element properties",
            &["Element", "Z", "Mass_Da", "Covalent_A", "vdW_A", "Metal"],
        ),
        "cell" => (
            "Crystal data and refinement",
            &["Quantity", "Value", "Unit"],
        ),
        "symm" => ("Symmetry operations", &["ID", "Operation"]),
        "atoms" => (
            "Fractional coordinates and equivalent displacement parameters",
            &[
                "Site",
                "Element",
                "x",
                "y",
                "z",
                "Occupancy",
                "Ueq_A2",
                "Multiplicity",
            ],
        ),
        "uij" => (
            "Anisotropic displacement parameters (Å²)",
            &["Site", "U11", "U22", "U33", "U12", "U13", "U23"],
        ),
        "bonds" => ("Bond lengths (Å)", &["Atom1", "Atom2", "Distance"]),
        "angles" => ("Bond angles (°)", &["Atom1", "Atom2", "Atom3", "Angle"]),
        "torsions" => (
            "Torsion angles (°)",
            &["Atom1", "Atom2", "Atom3", "Atom4", "Torsion"],
        ),
        "hbonds" => (
            "Hydrogen bonds (Å, °)",
            &["D", "H", "A", "D_H", "H_A", "D_A", "D_H_A"],
        ),
        "contacts" => (
            "Nonbonded contacts (Å)",
            &["Atom1", "Atom2", "Distance", "vdW_gap", "Intra"],
        ),
        _ => unreachable!(),
    }
}
pub(crate) fn display(x: f64, s: f64, n: usize) -> String {
    if !x.is_finite() {
        return "?".into();
    }
    if !s.is_finite() || s <= 1e-11 {
        let y = if x.abs() < 0.5 * 10f64.powi(-(n as i32)) {
            0.
        } else {
            x
        };
        return format!("{y:.n$}");
    }
    let mut places = (1. - s.log10().floor()).clamp(0., 12.) as usize;
    if places > 0 && (s * 10f64.powi(places as i32)).round() >= 100. {
        places -= 1
    }
    let units = (s * 10f64.powi(places as i32)).round() as u64;
    let y = if x.abs() < 0.5 * 10f64.powi(-(places as i32)) {
        0.
    } else {
        x
    };
    format!("{y:.places$}({units})")
}
fn measured(row: &Value, key: &str, su: &str, n: usize) -> String {
    display(
        row[key].as_f64().unwrap_or(f64::NAN),
        row[su].as_f64().unwrap_or(0.),
        n,
    )
}
fn cell(m: &Model, b: &Block) -> Vec<Value> {
    let mut v = Vec::new();
    let mut add = |k: &str, x: &str, u: &str| {
        if !x.is_empty() {
            v.push(json!({"Quantity":k,"Value":x,"Unit":u}))
        }
    };
    add("Formula", b.get("chemical_formula_sum"), "");
    if let Some(sg) = identify(&m.ops) {
        add("Crystal system", &sg.system, "");
        add("Space group", &format!("{} (No. {})", sg.hm, sg.n), "");
    }
    for (i, k) in CELL_TAGS.into_iter().enumerate() {
        add(
            ["a", "b", "c", "α", "β", "γ"][i],
            b.get(k),
            if i < 3 { "Å" } else { "°" },
        )
    }
    add(
        "V",
        &display(m.c.volume, cif::su(b.get("cell_volume")), 3),
        "Å³",
    );
    let recip = m.c.inv.transpose();
    for (i, k) in ["a*", "b*", "c*"].iter().enumerate() {
        add(k, &format!("{:.8}", m.c.recip[i]), "Å⁻¹")
    }
    for (k, i, j) in [("α*", 1, 2), ("β*", 0, 2), ("γ*", 0, 1)] {
        add(
            k,
            &format!(
                "{:.5}",
                angle(recip.column(i).into_owned(), recip.column(j).into_owned())
            ),
            "°",
        )
    }
    for (k, name, unit, n) in [
        ("Z", "cell_formula_units_z", "", 0),
        ("Formula mass", "chemical_formula_weight", "Da", 3),
        ("Temperature", "diffrn_ambient_temperature", "K", 1),
        ("Wavelength", "diffrn_radiation_wavelength", "Å", 6),
        ("Density", "exptl_crystal_density_diffrn", "Mg m⁻³", 3),
        ("μ", "exptl_absorpt_coefficient_mu", "mm⁻¹", 3),
        ("F(000)", "exptl_crystal_f_000", "", 1),
        ("θ min", "diffrn_reflns_theta_min", "°", 2),
        ("θ max", "diffrn_reflns_theta_max", "°", 2),
        ("Measured", "diffrn_reflns_number", "", 0),
        ("Independent", "reflns_number_total", "", 0),
        ("Observed", "reflns_number_gt", "", 0),
        ("Rint", "diffrn_reflns_av_r_equivalents", "", 5),
        ("Data", "refine_ls_number_reflns", "", 0),
        ("Restraints", "refine_ls_number_restraints", "", 0),
        ("Parameters", "refine_ls_number_parameters", "", 0),
        ("R1 (observed)", "refine_ls_r_factor_gt", "", 5),
        ("R1 (all)", "refine_ls_r_factor_all", "", 5),
        ("wR2", "refine_ls_wr_factor_ref", "", 5),
        ("Goodness of fit", "refine_ls_goodness_of_fit_ref", "", 4),
        ("Flack x", "refine_ls_abs_structure_flack", "", 4),
        ("Δρ max", "refine_diff_density_max", "e Å⁻³", 3),
        ("Δρ min", "refine_diff_density_min", "e Å⁻³", 3),
    ] {
        if b.num(name).is_finite() {
            add(k, &display(b.num(name), cif::su(b.get(name)), n), unit)
        }
    }
    add(
        "Observed criterion",
        b.get("reflns_threshold_expression"),
        "",
    );
    v
}
fn base_table(m: &Model, b: &Block, k: &str, filter: &Filter, r: &Report) -> Vec<Value> {
    match k{
        "cell"=>cell(m,b),
        "symm"=>m.ops.iter().enumerate().map(|(i,op)|json!({"ID":i+1,"Operation":op.xyz()})).collect(),
        "radii"=>radii_values(filter,r),
        "atoms"=>m.atoms.iter().filter(|x|filter.sites(m,&[&x.label])).map(|x|{
            let val=|key:&str,n,precision|display(n,cif::su(b.row(key,x.row)),precision);
            json!({"Site":x.label,"Element":x.el,"x":val("atom_site_fract_x",x.p.x,6),
                "y":val("atom_site_fract_y",x.p.y,6),"z":val("atom_site_fract_z",x.p.z,6),
                "Occupancy":val("atom_site_occupancy",x.occ,4),
                "Ueq_A2":val("atom_site_u_iso_or_equiv",x.u.unwrap_or(f64::NAN),5),"Multiplicity":x.mult})
        }).collect(),
        "uij"=>{
            let ids=b.col("atom_site_aniso_label").iter().enumerate().map(|(i,s)|(s.to_ascii_lowercase(),i)).collect::<BTreeMap<_,_>>();
            m.atoms.iter().filter(|x|filter.sites(m,&[&x.label])).filter_map(|x|{
                let t=x.aniso?;
                let mut row=json!({"Site":x.label});
                for (j,suffix)in ["11","22","33","12","13","23"].iter().enumerate(){
                    let su=ids.get(&x.label.to_ascii_lowercase()).map(|&i|cif::su(b.row(&format!("atom_site_aniso_u_{suffix}"),i))).filter(|v|v.is_finite()).unwrap_or(x.err[j]);
                    row[format!("U{suffix}")]=json!(display(t[j],su,5));
                }
                Some(row)
            }).collect()
        }
        _=>unreachable!()
    }
}
// Use the central site's own cell for a whole row. A shift belongs to a
// symmetry operation and cannot be discarded by wrapping both endpoints.
fn references(m: &Model, sites: &[&Value], center: usize) -> Result<Vec<(String, String)>> {
    let shifts = sites
        .iter()
        .map(|s| serde_json::from_value::<H>(s["translation"].clone()))
        .collect::<Result<Vec<_>, _>>()?;
    let mut refshift = shifts[center];
    for k in 0..3 {
        let min = shifts.iter().map(|s| s[k] - 4).max().unwrap();
        let max = shifts.iter().map(|s| s[k] + 5).min().unwrap();
        ensure!(
            min <= max,
            "translation span cannot be encoded as a CIF symmetry code"
        );
        refshift[k] = refshift[k].clamp(min, max);
    }
    sites
        .iter()
        .zip(shifts)
        .map(|(s, t)| {
            let label = s["atom"]
                .as_str()
                .context("missing image label")?
                .to_string();
            let id = s["operation_index"]
                .as_u64()
                .context("missing symmetry operation")? as usize;
            let [i, j, k] = crate::graph::sub(t, refshift).map(|v| v + 5);
            let code = if m.ops[id - 1] == Op::identity() && [i, j, k] == [5; 3] {
                ".".into()
            } else {
                format!("{id}_{i}{j}{k}")
            };
            Ok((label, code))
        })
        .collect()
}
fn make_geometry(
    m: &Model,
    kind: &str,
    rows: &[Value],
    filter: &Filter,
    mut out: Option<&mut Block>,
    codes: &mut BTreeMap<String, String>,
) -> Result<Vec<Value>> {
    let mut tab = Vec::new();
    let headers = headings(kind).1;
    for entry in rows {
        let a;
        let ts;
        let (group, root, sites, center, measures) = match kind {
            "bonds" => (
                20,
                "geom_bond",
                vec![&entry["a_site"], &entry["b"]],
                0,
                vec![("distance", "distance_A", "su_A", 4)],
            ),
            "angles" => (
                21,
                "geom_angle",
                vec![&entry["a"], &entry["center_site"], &entry["b"]],
                1,
                vec![("", "angle_deg", "su_deg", 2)],
            ),
            "torsions" => {
                ts = entry["sites"]
                    .as_array()
                    .context("missing torsion images")?;
                (
                    22,
                    "geom_torsion",
                    ts.iter().collect(),
                    1,
                    vec![("", "torsion_deg", "su_deg", 2)],
                )
            }
            "hbonds" => (
                23,
                "geom_hbond",
                vec![&entry["donor"], &entry["hydrogen_site"], &entry["acceptor"]],
                1,
                vec![
                    ("distance_dh", "DH_A", "DH_su_A", 3),
                    ("distance_ha", "HA_A", "HA_su_A", 3),
                    ("distance_da", "DA_A", "DA_su_A", 3),
                    ("angle_dha", "DHA_deg", "DHA_su_deg", 1),
                ],
            ),
            "contacts" => {
                let i = m.atom_id(entry["from"].as_str().context("missing contact site")?)?;
                a = m.trace(m.origin[i], [0; 3]);
                (
                    24,
                    "geom_contact",
                    vec![&a, &entry["to"]],
                    0,
                    vec![("distance", "distance_A", "su_A", 4)],
                )
            }
            _ => unreachable!(),
        };
        let names = references(m, &sites, center)?;
        if !filter.sites(m, &names.iter().map(|s| s.0.as_str()).collect::<Vec<_>>()) {
            continue;
        }
        let mut row = json!({});
        for (j, (name, sym)) in names.iter().enumerate() {
            let index = if kind == "hbonds" {
                ["d", "h", "a"][j].into()
            } else {
                (j + 1).to_string()
            };
            if sym != "." {
                let (id, num) = sym.split_once('_').unwrap();
                let mut op = m.ops[id.parse::<usize>()? - 1];
                for (k, ch) in num.bytes().enumerate() {
                    op.t[k] += (ch as i32 - 53) * 24
                }
                let full = op.xyz().replace("+-", "-");
                codes.insert(sym.clone(), full);
            }
            row[headers[j]] = json!(if sym == "." {
                name.clone()
            } else {
                format!("{name} [{sym}]")
            });
            if let Some(x) = out.as_deref_mut() {
                x.push(&format!("{root}_atom_site_label_{index}"), name, group);
                x.push(&format!("{root}_site_symmetry_{index}"), sym, group);
            }
        }
        for (j, (tag, key, su, n)) in measures.iter().enumerate() {
            let v = measured(entry, key, su, *n);
            row[headers[sites.len() + j]] = json!(v);
            if let Some(x) = out.as_deref_mut() {
                let full = if tag.is_empty() {
                    root.to_string()
                } else {
                    format!("{root}_{tag}")
                };
                x.push(&full, &v, group);
            }
        }
        if kind == "contacts" {
            row["vdW_gap"] = json!(measured(entry, "vdw_gap_A", "", 3));
            row["Intra"] = entry["same_fragment_image"].clone()
        }
        tab.push(row)
    }
    Ok(tab)
}
/// Write only the covalent geometry and hydrogen bonds, without building
/// non-bonded contacts, radial histograms or ring tables for every fit.
pub(crate) fn publication_geometry(
    m: &Model,
    b: &Block,
    g: &Graph,
    a: &Args,
    out: &mut Block,
) -> Result<Value> {
    let mut geom = Report::default();
    geom.info("rules", "scientific");
    let mut params = a.clone();
    params.atoms = None;
    geometry::geometry_tables(m, b, g, &params, &mut geom, true)?;
    let mut codes = BTreeMap::new();
    let filter = Filter::default();
    let mut counts = json!({});
    for kind in ["bonds", "angles", "torsions", "hbonds"] {
        let key = if kind == "hbonds" {
            "hydrogen_bonds"
        } else {
            kind
        };
        let data = geom.data.remove(key).context("missing geometry output")?;
        let list = data.as_array().context("invalid geometry rows")?;
        let rows = make_geometry(m, kind, list, &filter, Some(out), &mut codes)?;
        counts[kind] = json!(rows.len());
    }
    Ok(counts)
}
pub fn run(m: &Model, b: &Block, a: &Args, r: &mut Report) -> Result<()> {
    let filter = Filter::new(a, Some(m))?;
    let mut order = Vec::new();
    for name in a
        .items
        .as_deref()
        .unwrap_or(if a.command == "table" {
            "cell,symm,atoms,uij,bonds,angles,torsions,hbonds"
        } else {
            "cell,symm,atoms"
        })
        .split(',')
    {
        let key = item(name).with_context(|| format!("unknown table {name}"))?;
        if key == "all" {
            order = ALL.to_vec();
            break;
        }
        if !order.contains(&key) {
            order.push(key)
        }
    }
    let mut annotated = b.clone();
    if let Some(cov) = &m.covariance {
        cov.annotate(&mut annotated, m)?
    }
    let mut geom = Report::default();
    geom.info("rules", "scientific");
    let need = order
        .iter()
        .any(|s| matches!(*s, "bonds" | "angles" | "torsions" | "hbonds" | "contacts"));
    if need {
        let g = Graph::configured(m, b, a, r)?;
        let mut params = a.clone();
        params.atoms = None;
        geometry::list(m, b, &g, &params, &mut geom)?;
        if let Some(method) = geom.info.get("uncertainties") {
            r.info("uncertainties", method)
        }
    } else {
        crate::graph::list_radii(a, r)?
    }
    let mut codes = BTreeMap::new();
    let mut output = if a.output_format() == "cif" {
        let mut x = formats::model_block(&annotated, m);
        // Preserve input coordinate and displacement precision, including
        // reported standard uncertainties, when labels map one to one.
        for k in [
            "fract_x",
            "fract_y",
            "fract_z",
            "occupancy",
            "u_iso_or_equiv",
        ] {
            let t = format!("atom_site_{k}");
            if annotated.same("atom_site_label", &t) && annotated.col(&t).len() == m.atoms.len() {
                x.columns.insert(t.clone(), annotated.col(&t).to_vec());
            }
        }
        for (i, label) in x.col("atom_site_aniso_label").to_vec().iter().enumerate() {
            if let Some(j) = annotated
                .col("atom_site_aniso_label")
                .iter()
                .position(|n| n.eq_ignore_ascii_case(label))
            {
                for k in ["11", "22", "33", "12", "13", "23"] {
                    let t = format!("atom_site_aniso_u_{k}");
                    if let Some(v) = annotated.col(&t).get(j) {
                        x.columns.get_mut(&t).unwrap()[i] = v.clone()
                    }
                }
            }
        }
        x.set(
            "audit_creation_method",
            format!("Ariadne Do {} geometry tables", crate::report::VERSION),
        );
        Some(x)
    } else {
        None
    };
    for &k in &order {
        let mut rows = if matches!(k, "cell" | "symm" | "atoms" | "uij" | "radii") {
            base_table(m, &annotated, k, &filter, r)
        } else {
            let key = if k == "hbonds" { "hydrogen_bonds" } else { k };
            let data = geom.data.remove(key).context("missing geometry result")?;
            make_geometry(
                m,
                k,
                data.as_array().context("invalid geometry result")?,
                &filter,
                output.as_mut(),
                &mut codes,
            )?
        };
        r.count(&format!("{k}_rows"), rows.len());
        r.data.insert(
            if k == "cell" {
                "cell_table".into()
            } else {
                k.into()
            },
            Value::Array(std::mem::take(&mut rows)),
        );
    }
    if let Some(block) = output {
        r.put("content", formats::block_text(&block)?);
        r.info("export_format", "cif")
    }
    if !codes.is_empty() {
        r.put("image_codes", codes)
    }
    r.put("table_order", order);
    Ok(())
}

fn text(x: &Value) -> String {
    x.as_str()
        .map(String::from)
        .unwrap_or_else(|| x.to_string())
}
fn html(s: &str) -> String {
    html_escape::encode_text(s).into_owned()
}
fn tex(s: &str) -> String {
    let mut out = String::new();
    for c in s.chars() {
        match c {
            '\\' => out.push_str(r"\textbackslash{}"),
            '&' | '%' | '$' | '#' | '_' | '{' | '}' => {
                out.push('\\');
                out.push(c)
            }
            '^' => out.push_str(r"\textasciicircum{}"),
            '~' => out.push_str(r"\textasciitilde{}"),
            'α' => out.push_str(r"$\alpha$"),
            'β' => out.push_str(r"$\beta$"),
            'γ' => out.push_str(r"$\gamma$"),
            'Δ' => out.push_str(r"$\Delta$"),
            'ρ' => out.push_str(r"$\rho$"),
            'μ' => out.push_str(r"$\mu$"),
            'Å' => out.push_str(r"\AA{}"),
            '²' => out.push_str(r"$^{2}$"),
            '³' => out.push_str(r"$^{3}$"),
            '°' => out.push_str(r"$^\circ$"),
            '⁻' => out.push_str(r"$^{-}$"),
            '¹' => out.push_str(r"$^{1}$"),
            '\r' | '\n' | '\t' => out.push(' '),
            _ => out.push(c),
        }
    }
    out
}
fn title(k: &str) -> &str {
    match k {
        "Mass_Da" => "Mass (Da)",
        "Covalent_A" => "Covalent (Å)",
        "vdW_A" => "vdW (Å)",
        "Ueq_A2" => "Ueq (Å²)",
        "D_H" => "D–H",
        "H_A" => "H···A",
        "D_A" => "D···A",
        "D_H_A" => "D–H···A",
        "vdW_gap" => "vdW gap",
        _ => k,
    }
}
fn pretty(s: &str, fmt: &str) -> String {
    match fmt {
        "html" | "htm" => html(s),
        "tex" | "latex" => tex(s),
        "markdown" | "md" => html(s)
            .replace('|', "&#124;")
            .replace('\n', "<br>")
            .replace('*', "\\*")
            .replace('_', "\\_"),
        _ => crate::report::clean(s),
    }
}
fn table(
    out: &mut String,
    name: &str,
    head: &[&str],
    rows: &[Vec<String>],
    fmt: &str,
) -> Result<()> {
    if rows.is_empty() {
        return Ok(());
    }
    let name = pretty(name, fmt);
    let head = head
        .iter()
        .map(|s| pretty(title(s), fmt))
        .collect::<Vec<_>>();
    match fmt {
        "html" | "htm" => {
            write!(out, "<section><table><caption>{name}</caption><thead><tr>")?;
            for h in &head {
                write!(out, "<th>{h}</th>")?
            }
            out.push_str("</tr></thead><tbody>");
            for row in rows {
                out.push_str("<tr>");
                for s in row {
                    write!(out, "<td>{}</td>", html(s))?
                }
                out.push_str("</tr>");
            }
            out.push_str("</tbody></table></section>");
        }
        "md" | "markdown" => {
            writeln!(
                out,
                "\n### {name}\n\n| {} |\n|{}|",
                head.join(" | "),
                vec![" --- "; head.len()].join("|")
            )?;
            for row in rows {
                writeln!(
                    out,
                    "| {} |",
                    row.iter()
                        .map(|v| pretty(v, fmt))
                        .collect::<Vec<_>>()
                        .join(" | ")
                )?
            }
        }
        "latex" | "tex" => {
            writeln!(
                out,
                "\n\\begin{{longtable}}{{l{}}}\n\\caption{{{name}}}\\\\\n\\toprule",
                "r".repeat(head.len() - 1)
            )?;
            writeln!(out, "{} \\\\\n\\midrule\\endhead", head.join(" & "))?;
            for row in rows {
                writeln!(
                    out,
                    "{} \\\\",
                    row.iter().map(|v| tex(v)).collect::<Vec<_>>().join(" & ")
                )?
            }
            out.push_str("\\bottomrule\n\\end{longtable}\n");
        }
        "txt" | "text" | "plain" => {
            writeln!(out, "\n{name}   [{}]", rows.len())?;
            let widths = (0..head.len())
                .map(|n| {
                    rows.iter()
                        .map(|row| row[n].chars().count())
                        .max()
                        .unwrap_or(0)
                        .max(head[n].chars().count())
                })
                .collect::<Vec<_>>();
            for row in std::iter::once(&head).chain(rows) {
                for (k, s) in row.iter().enumerate() {
                    write!(
                        out,
                        "{:<width$}  ",
                        crate::report::clean(s),
                        width = widths[k]
                    )?
                }
                out.push('\n')
            }
        }
        _ => bail!("unknown table format {fmt}"),
    }
    Ok(())
}
pub fn render(doc: &Document, fmt: &str) -> Result<String> {
    let mut buf = String::new();
    let web = matches!(fmt, "html" | "htm");
    let latex = matches!(fmt, "tex" | "latex");
    if web {
        buf.push_str(r#"<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Crystal data and geometry · Ariadne Do</title><style>
    @page{size:A4;margin:16mm}*{box-sizing:border-box}body{font:15px/1.45 system-ui,Arial;color:#1e243b;background:#f5f4fb;margin:0;font-variant-numeric:tabular-nums}
    main{max-width:1080px;margin:24px auto;padding:34px 48px;background:white}h1{font-size:28px;margin:0 0 12px}header{font-size:12px;letter-spacing:1.9px;color:#5146aa;font-weight:650;margin-bottom:14px}
    section{margin:24px 0;overflow:auto}caption{text-align:left;font-weight:640;font-size:18px;padding:0 0 10px;break-after:avoid;color:#403982}
    table{width:100%;border-collapse:collapse;font-size:14px;border-bottom:1px solid #9ca1c3}thead{display:table-header-group}
    th,td{padding:6px 9px;text-align:right;white-space:nowrap}th:first-child,td:first-child{text-align:left}
    th{font-weight:600;border-top:1.5px solid #434488;border-bottom:1px solid #9ca1c3}tr{break-inside:avoid}tbody tr:nth-child(2n){background:#f4f5fc}p{font-size:13px;color:#4b5271}
    @media(max-width:760px){main{margin:0;padding:18px}}
    @media print{main{margin:0;padding:0;break-before:page}main:first-of-type{break-before:auto}body{background:white}section{overflow:visible;margin:12pt 0}caption{font-size:11pt}table{font-size:8.5pt}th,td{padding:3pt;white-space:normal;overflow-wrap:anywhere}h1{font-size:16pt}p{font-size:8pt}}
    </style><body>"#)
    }
    if latex {
        buf.push_str("% Ariadne Do. Include the booktabs and longtable packages.\n\\begingroup\\small\\setlength{\\tabcolsep}{3pt}\n")
    }
    for r in &doc.reports {
        let h = pretty(&r.block, fmt);
        if web {
            write!(
                buf,
                "<main><header>ARIADNE DO &nbsp; / &nbsp; CRYSTALLOGRAPHY</header><h1>{h}</h1>"
            )?
        } else if latex {
            writeln!(buf, "\\section*{{{h}}}")?
        } else if matches!(fmt, "md" | "markdown") {
            writeln!(buf, "## {h}")?
        } else {
            writeln!(buf, "{h}")?
        }
        let order = r
            .data
            .get("table_order")
            .and_then(Value::as_array)
            .context("no table selection")?;
        for value in order {
            let key = value.as_str().unwrap();
            let (label, head) = headings(key);
            let entries = r.data[if key == "cell" { "cell_table" } else { key }]
                .as_array()
                .unwrap();
            let rows = entries
                .iter()
                .map(|row| head.iter().map(|&k| text(&row[k])).collect::<Vec<_>>())
                .collect::<Vec<_>>();
            table(&mut buf, label, head, &rows, fmt)?;
        }
        if let Some(codes) = r.data.get("image_codes").and_then(Value::as_object) {
            let rows = codes
                .iter()
                .map(|(k, v)| vec![k.clone(), text(v)])
                .collect::<Vec<_>>();
            table(
                &mut buf,
                "Symmetry codes for the tabulated images",
                &["Code", "Operation"],
                &rows,
                fmt,
            )?;
        }
        for note in [
            r.info
                .get("uncertainties")
                .map(|v| format!("Standard uncertainties in parentheses. {v}")),
            r.data
                .contains_key("connectivity_edits")
                .then(|| "Connectivity includes explicit user-defined bond orbits.".into()),
            r.data
                .contains_key("bond_radii_A")
                .then(|| "Connectivity uses custom radii or element-pair cutoffs.".into()),
        ]
        .into_iter()
        .flatten()
        {
            let text = pretty(&note, fmt);
            if web {
                write!(buf, "<p>{text}</p>")?
            } else {
                writeln!(buf, "\n{text}\n")?
            }
        }
        if web {
            buf.push_str("</main>")
        }
    }
    if web {
        buf.push_str("</body></html>")
    }
    if latex {
        buf.push_str("\\endgroup\n")
    }
    Ok(buf)
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn rounding() {
        assert_eq!(display(1.234567, 0.00482, 4), "1.2346(48)");
        assert_eq!(display(122.57192, 0.09991, 3), "122.57(10)");
        assert_eq!(display(-0.0001, 0., 3), "0.000")
    }
}
