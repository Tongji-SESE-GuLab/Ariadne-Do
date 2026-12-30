//! AriadneXL 0.8 structure v1 and independent Reflections interchange.
//! U tensors are Cartesian in JSON and crystallographic in CIF.
use crate::{
    cif::Block,
    exchange, files, formats,
    lattice::*,
    model::Model,
    reflection::{Data, Obs},
    report::Report,
};
use anyhow::{Context, Result, ensure};
use serde::Deserialize;
use serde_json::{Value, json};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Axes {
    a: f64,
    b: f64,
    c: f64,
    alpha: f64,
    beta: f64,
    gamma: f64,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Atom {
    label: String,
    element: String,
    frac: [f64; 3],
    #[serde(default = "one")]
    occupancy: f64,
    #[serde(default = "uiso")]
    u_iso: f64,
    u_aniso: Option<[[f64; 3]; 3]>,
    #[serde(default)]
    f_prime: f64,
    #[serde(default)]
    f_double_prime: f64,
    #[serde(default = "yes")]
    refine_xyz: bool,
    #[serde(default = "yes")]
    refine_u: bool,
    #[serde(default)]
    refine_occupancy: bool,
}
fn yes() -> bool {
    true
}
fn one() -> f64 {
    1.
}
fn uiso() -> f64 {
    0.02
}
fn mo() -> f64 {
    0.71073
}
fn version() -> u8 {
    1
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Structure {
    #[serde(default = "version")]
    schema_version: u8,
    cell: Axes,
    atoms: Vec<Atom>,
    spacegroup: Option<String>,
    #[serde(default = "mo")]
    wavelength: f64,
    sym_ops: Option<Vec<String>>,
}
pub fn looks_like_model(text: &str) -> bool {
    text.trim_start().starts_with('{')
        && serde_json::from_str::<Value>(text).is_ok_and(|v| {
            v["atoms"].is_array() && v["cell"].is_object()
                || v["structure"]["atoms"].is_array() && v["structure"]["cell"].is_object()
        })
}
pub fn input(path: &str, body: &str) -> Result<Block> {
    let mut v: Value = serde_json::from_str(body)?;
    if v.get("structure").is_some() && v.get("atoms").is_none() {
        v = v["structure"].take()
    }
    let model: Structure = serde_json::from_value(v).context("AriadneXL structure v1")?;
    ensure!(
        model.schema_version == 1 && !model.atoms.is_empty(),
        "expected non-empty AriadneXL structure schema 1"
    );
    let Axes {
        a,
        b,
        c,
        alpha,
        beta,
        gamma,
    } = model.cell;
    let cell = Cell::new([a, b, c, alpha, beta, gamma])?;
    ensure!(model.wavelength > 0., "invalid wavelength");
    let mut out = Block {
        name: formats::name(&files::base_name(path)),
        ..Block::default()
    };
    for (k, p) in CELL_TAGS.into_iter().zip(cell.p) {
        out.set(k, p)
    }
    out.set("diffrn_radiation_wavelength", model.wavelength);
    let sg = model.spacegroup.as_deref().unwrap_or("P 1");
    let ops = if let Some(list) = model.sym_ops {
        let ops = list
            .iter()
            .map(|s| Op::parse(s))
            .collect::<Result<Vec<_>>>()?;
        ensure!(
            !ops.is_empty() && ops.len() <= 384 && same_ops(&ops, &closure(&ops)?),
            "expected complete symmetry operations"
        );
        if let Some(g) = find_group(sg)
            && g.n != 1
            && let Some(actual) = identify(&ops)
        {
            ensure!(
                g.n == actual.n,
                "spacegroup conflicts with supplied sym_ops"
            )
        }
        ops
    } else {
        find_group(sg)
            .with_context(|| format!("unknown AriadneXL spacegroup {sg}"))?
            .ops
            .clone()
    };
    formats::add_ops(&mut out, &ops);
    let convert = (cell.a * M::from_diagonal(&cell.recip))
        .try_inverse()
        .context("invalid cell")?;
    let mut labels = std::collections::HashSet::new();
    for atom in model.atoms {
        let label = &atom.label;
        ensure!(
            !label.trim().is_empty()
                && labels.insert(label.to_ascii_lowercase())
                && !label.contains(['\n', '\r']),
            "invalid or repeated atom label {label:?}"
        );
        let el = element(&atom.element, false)
            .filter(|e| e.eq_ignore_ascii_case(&atom.element) && ELEMENTS[e].it.is_some())
            .context("expected a neutral element with IT92 parameters")?;
        ensure!(
            (0.0..=1.).contains(&atom.occupancy) && atom.u_iso >= 0.,
            "invalid site occupancy or isotropic U for {label}"
        );
        let mut u = atom.u_iso;
        let aniso = if let Some(a) = atom.u_aniso {
            let m = M::from_fn(|i, j| a[i][j]);
            ensure!(
                (m - m.transpose()).norm() <= 1e-12 + 1e-10 * m.norm()
                    && m.symmetric_eigen().eigenvalues.min() >= -1e-12,
                "invalid Cartesian U tensor for {label}"
            );
            u = m.trace() / 3.;
            let t = convert * ((m + m.transpose()) * 0.5) * convert.transpose();
            Some(crate::covariance::PAIRS.map(|ij| t[ij]))
        } else {
            None
        };
        formats::add_site(
            &mut out,
            label,
            &el,
            V::from(atom.frac),
            atom.occupancy,
            Some(u),
            aniso,
            "",
            "",
        );
        for (field, val) in [
            ("refine_xyz", atom.refine_xyz),
            ("refine_u", atom.refine_u),
            ("refine_occupancy", atom.refine_occupancy),
        ] {
            out.push(&format!("ariadne_atom_site_{field}"), u8::from(val), 1)
        }
        out.push("ariadne_atom_site_f_prime", atom.f_prime, 1);
        out.push("ariadne_atom_site_f_double_prime", atom.f_double_prime, 1);
    }
    Ok(out)
}
pub fn export(b: &Block, m: &Model, r: &mut Report) -> Result<String> {
    let [a, b0, c, alpha, beta, gamma] = m.c.p;
    let wavelength = b.num("diffrn_radiation_wavelength");
    ensure!(
        wavelength > 0.,
        "provide _diffrn_radiation_wavelength for AriadneXL export"
    );
    let sg = identify(&m.ops).map_or("P 1", |s| s.hm.as_str());
    let scattering = crate::scattering::Table::read(b)?;
    if scattering.custom() {
        r.note("Explicit Cromer–Mann coefficients are represented in the structure CIF. The AriadneXL v1 interchange includes the anomalous terms.")
    }
    let mut atoms = vec![];
    for (i, x) in m.atoms.iter().enumerate() {
        let key = |s: &str| format!("ariadne_atom_site_{s}");
        let flag = |s: &str, default: bool| -> Result<bool> {
            match b.row(&key(s), x.row).to_ascii_lowercase().as_str() {
                "" => Ok(default),
                "yes" | "true" | "1" => Ok(true),
                "no" | "false" | "0" => Ok(false),
                _ => anyhow::bail!("invalid refinement flag at {}", x.label),
            }
        };
        let (fp, fpp, _) = scattering.dispersion(b, x, wavelength);
        let u = x.aniso.map(|_| rows(m.images[m.origin[i]].u));
        atoms.push(json!({"label":x.label,"element":x.el,"frac":x.p.as_slice(),"u_iso":x.u.unwrap_or(0.05),
            "occupancy":x.occ,"u_aniso":u,"f_prime":fp,"f_double_prime":fpp,
            "refine_xyz":flag("refine_xyz",!x.h())?,"refine_u":flag("refine_u",!x.h())?,"refine_occupancy":flag("refine_occupancy",false)?}));
    }
    let missing = m.atoms.iter().filter(|x| x.u.is_none()).count();
    if missing > 0 {
        r.note(format!("Initialized {missing} sites with Uiso 0.05 A²"))
    }
    Ok(serde_json::to_string_pretty(
        &json!({"schema_version":1,"cell":{"a":a,"b":b0,"c":c,"alpha":alpha,"beta":beta,"gamma":gamma},
        "spacegroup":sg,"sym_ops":m.ops.iter().map(Op::xyz).collect::<Vec<_>>(),"wavelength":wavelength,"atoms":atoms}),
    )? + "\n")
}
pub fn site_dispersion(b: &Block, a: &crate::model::Atom, wl: f64) -> (f64, f64, &'static str) {
    let u = b.n("ariadne_atom_site_f_prime", a.row);
    let v = b.n("ariadne_atom_site_f_double_prime", a.row);
    if u.is_finite() && v.is_finite() {
        return (u, v, "AriadneXL site");
    }
    let name = b.row("atom_site_type_symbol", a.row);
    if let Some(i) = b
        .col("atom_type_symbol")
        .iter()
        .position(|v| v.eq_ignore_ascii_case(name))
    {
        let u = b.n("atom_type_scat_dispersion_real", i);
        let v = b.n("atom_type_scat_dispersion_imag", i);
        if u.is_finite() && v.is_finite() {
            return (u, v, "CIF");
        }
    }
    if let Some(d) = a.e().disp.iter().find(|d| (d[0] - wl).abs() < 0.0002) {
        return (d[1], d[2], "Cromer-Liberman tabulation");
    }
    (0., 0., "zero")
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Reflections {
    hkl: Vec<[f64; 3]>,
    intensity: Vec<f64>,
    sigma: Vec<f64>,
    batch: Option<Vec<f64>>,
    free_flags: Option<Vec<Value>>,
}
pub fn reflections(text: &str, path: &str) -> Result<Data> {
    let values: Reflections = serde_json::from_str(text).context("AriadneXL Reflections")?;
    let n = values.hkl.len();
    ensure!(
        n > 0
            && values.intensity.len() == n
            && values.sigma.len() == n
            && values.batch.as_ref().is_none_or(|b| b.len() == n)
            && values.free_flags.as_ref().is_none_or(|b| b.len() == n),
        "AriadneXL reflection array lengths differ or are empty"
    );
    let mut d = exchange::create(path, "AriadneXL");
    for (i, h) in values.hkl.iter().enumerate() {
        let batch = values.batch.as_ref().map_or(0., |b| b[i]);
        ensure!(
            h.iter().all(|v| v.fract() == 0. && v.abs() <= 100000.)
                && batch.fract() == 0.
                && batch.abs() <= i32::MAX as f64
                && values.sigma[i] > 0.,
            "invalid AriadneXL observation at row {}",
            i + 1
        );
        let free = if let Some(f) = &values.free_flags {
            f[i].as_bool()
                .or_else(|| match f[i].as_f64() {
                    Some(0.) => Some(false),
                    Some(1.) => Some(true),
                    _ => None,
                })
                .context("free_flags must be boolean or 0/1")?
        } else {
            false
        };
        exchange::push(
            &mut d,
            h.map(|v| v as i32),
            values.intensity[i],
            values.sigma[i],
            batch as i32,
            i + 1,
            if free { "f" } else { "" },
        )?;
    }
    Ok(d)
}
pub fn reflection_text(obs: &[Obs]) -> Result<String> {
    ensure!(
        !obs.is_empty()
            && obs
                .iter()
                .all(|x| x.sig > 0. && x.sig.is_finite() && matches!(x.role(), "work" | "audit")),
        "AriadneXL independent reflections require valid sigma and flags for work or audit. Use CSV for all roles"
    );
    let has_batch = obs.iter().any(|o| o.batch != 0);
    let flags = obs.iter().any(|o| !o.work());
    let object = json!({"hkl":obs.iter().map(|v|v.h).collect::<Vec<_>>(),
        "intensity":obs.iter().map(|v|v.i).collect::<Vec<_>>(),"sigma":obs.iter().map(|v|v.sig).collect::<Vec<_>>(),
        "batch":has_batch.then(||obs.iter().map(|x|x.batch).collect::<Vec<_>>()),
        "free_flags":flags.then(||obs.iter().map(|x|x.role()=="audit").collect::<Vec<_>>())});
    Ok(serde_json::to_string(&object)? + "\n")
}
