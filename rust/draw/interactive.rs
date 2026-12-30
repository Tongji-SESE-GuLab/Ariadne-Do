//! A local, self-contained scene. Every displayed image has physical
//! coordinates and an independently checked address for geometry queries.
use super::*;
use serde_json::Value;

pub(super) fn enabled(a: &Args) -> bool {
    matches!(a.output_format().as_str(), "html" | "htm" | "scene")
}

fn scene(m: &Model, b: &Block, r: &Report, a: &Args, mut camera: M, kind: &str) -> Value {
    // SVG uses y down. WebGL uses a right-handed Cartesian camera.
    if camera.determinant() < 0. {
        camera.row_mut(1).scale_mut(-1.);
    }
    let source = std::path::Path::new(&r.file);
    let relative = a
        .root
        .as_ref()
        .and_then(|p| source.strip_prefix(p).ok())
        .or_else(|| source.is_relative().then_some(source));
    let name = relative
        .and_then(|p| p.to_str())
        .or_else(|| source.file_name()?.to_str())
        .unwrap_or("structure.cif");
    json!({"schema":"ariadne.scene/1","kind":kind,"name":b.name,"input":name,
        "space_group":r.info.get("space_group").cloned().or_else(||identify(&m.ops).map(|s|s.hm.to_string())),
        "camera":rows(camera),"cell":m.c.p,
        "basis":rows(m.c.a.transpose()),"reciprocal_basis":rows(m.c.inv),
        "style":a.style,"labels":a.labels,"probability":a.probability,"packing":a.packing,
        "nodes":[],"bonds":[],"polyhedra":[]})
}

fn export(a: &Args, r: &mut Report, data: Value) -> Result<String> {
    let raw = serde_json::to_string(&data)?;
    let kind = if a.output_format() == "scene" {
        "scene"
    } else {
        "html"
    };
    r.info("export_format", kind);
    if kind == "scene" {
        return Ok(raw);
    }
    // No CIF value enters markup, JavaScript source, a URL or an attribute.
    let encoded = raw
        .replace('<', "\\u003c")
        .replace('>', "\\u003e")
        .replace('&', "\\u0026");
    let template = include_str!("../../assets/viewer.html")
        .replace(
            "<!-- RENDERER -->",
            include_str!("../../assets/viewer-gl.js"),
        )
        .replace("<!-- VIEWER -->", include_str!("../../assets/viewer.js"));
    let (head, foot) = template
        .split_once("<!-- SCENE -->")
        .context("viewer data slot missing")?;
    Ok(format!("{head}{encoded}{foot}"))
}

fn raw_operators(m: &Model, b: &Block) -> Result<Vec<(String, Op)>> {
    let (ops, ids) = if b.has("space_group_symop_operation_xyz") {
        ("space_group_symop_operation_xyz", "space_group_symop_id")
    } else {
        ("symmetry_equiv_pos_as_xyz", "symmetry_equiv_pos_site_id")
    };
    let n = if b.has(ops) {
        b.col(ops).len()
    } else {
        m.ops.len()
    };
    (0..n)
        .map(|k| {
            let op = if b.has(ops) {
                Op::raw(b.row(ops, k))?
            } else {
                m.ops[k]
            };
            let id = if b.has(ids) {
                b.row(ids, k).to_owned()
            } else {
                (k + 1).to_string()
            };
            Ok((id, op))
        })
        .collect()
}
fn selector(
    m: &Model,
    b: &Block,
    operations: &[(String, Op)],
    site: usize,
    frac: V,
) -> Option<String> {
    let at = &m.atoms[site];
    if at.label.contains([',', '@']) {
        return None;
    }
    for (id, op) in operations {
        let v = frac - op.apply(at.p);
        let shift = ivec(v);
        if (v - vec(shift)).norm() > 1e-7 || shift.iter().any(|s| !(-5..=4).contains(s)) {
            continue;
        }
        if id.is_empty() || id.contains(['@', ',', '_']) {
            continue;
        }
        let code = format!("{id}_{}{}{}", shift[0] + 5, shift[1] + 5, shift[2] + 5);
        if crate::geometry::point(m, b, &at.label, &code)
            .is_ok_and(|q| (q.frac - frac).norm() < 1e-7)
        {
            return Some(format!("{}@{code}", at.label));
        }
    }
    None
}

pub(super) fn structure(
    m: &Model,
    b: &Block,
    g: &Graph,
    a: &Args,
    r: &mut Report,
) -> Result<String> {
    ensure!(
        a.probability > 0. && a.probability < 100.,
        "ellipsoid probability must be in (0,100)"
    );
    ensure!(a.style != "newman", "use SVG for Newman projections");
    let mut sites = view_sites(m, g, a)?;
    let base = complete_shell(m, g, &mut sites)?;
    let view = if a.view == "auto" {
        choose_view(m, &sites)
    } else {
        let v = vector(&a.view)?;
        camera(
            if a.view.ends_with('*') {
                m.c.inv.transpose() * v
            } else {
                m.c.a * v
            },
            m.c.a.column(0).into_owned(),
        )
    };
    let mut data = scene(m, b, r, a, view, "direct");
    let ids = sites
        .iter()
        .enumerate()
        .map(|(idx, &s)| (s, idx))
        .collect::<BTreeMap<_, _>>();
    data["base_images"] = json!(base);
    let mut nodes = Vec::with_capacity(sites.len());
    let mut bonds = Vec::new();
    let mut hulls = Vec::new();
    let ops = raw_operators(m, b)?;
    let mut n_adp = 0usize;
    for (index, &(id, t)) in sites.iter().enumerate() {
        let image = &m.images[id];
        let at = m.atom(id);
        let pos = image.p + vec(t);
        let cart = m.c.a * pos;
        let mut node = m.trace(id, t);
        node["id"] = json!(index);
        node["coordination_image"] = json!(index >= base);
        node["p"] = json!(cart.as_slice());
        node["element"] = json!(at.el);
        node["color"] = json!(color(&at.el));
        node["radius"] = json!(if at.h() {
            0.115
        } else {
            (at.e().cov * 0.29).clamp(0.17, 0.48)
        });
        node["metal"] = json!(at.e().metal);
        node["occupancy"] = json!(at.occ);
        node["selector"] = json!(selector(m, b, &ops, image.site, pos));
        node["line"] = json!(b.source_line("atom_site_label", at.row));
        if !at.group.is_empty() {
            node["disorder"] = json!([at.assembly, at.group]);
        }
        if at.u.is_some() || at.aniso.is_some() {
            let e = image.u.symmetric_eigen();
            node["U_cart"] = json!(rows(image.u));
            if e.eigenvalues.min() > 0. {
                let q = e.eigenvectors * M::from_diagonal(&e.eigenvalues.map(f64::sqrt));
                node["axes"] = json!(rows(q.transpose()));
                n_adp += 1;
            } else {
                node["non_positive"] = json!(true)
            }
        }
        nodes.push(node);
        let mut indices = Vec::new();
        let mut vectors = Vec::new();
        for edge in &g.adj[id] {
            if let Some(&j) = ids.get(&(edge.to, add(t, edge.s))) {
                if j > index {
                    bonds.push(json!([index, j, edge.d]))
                }
                if at.e().metal && !m.atom(edge.to).h() {
                    indices.push(j);
                    vectors.push(edge.delta)
                }
            }
        }
        if index >= base || indices.len() < 4 {
            continue;
        }
        let incompatible = indices.iter().any(|&j| {
            indices
                .iter()
                .any(|&k| m.atom(sites[j].0).exclusive(m.atom(sites[k].0)))
        });
        if incompatible {
            nodes[index]["disordered_shell"] = json!(true);
            continue;
        }
        if let Some(mut hull) = crate::coordination::hull(&vectors) {
            hull["center"] = json!(index);
            hull["neighbors"] = json!(indices);
            hulls.push(hull)
        }
    }
    let display = if a.style == "polyhedra" {
        nodes.len()
    } else {
        base
    };
    r.count("additional_coordination_images", nodes.len() - base);
    r.count("displayed_images", display);
    r.count(
        "displayed_bonds",
        bonds
            .iter()
            .filter(|b| b[1].as_u64().is_some_and(|i| i < display as u64))
            .count(),
    );
    r.count("available_ellipsoids", n_adp);
    data["nodes"] = Value::Array(nodes);
    data["bonds"] = Value::Array(bonds);
    data["polyhedra"] = Value::Array(hulls);
    data["adp_quantile"] = json!(sphere(a.probability / 100.));
    export(a, r, data)
}

pub(super) fn reciprocal(
    m: &Model,
    b: &Block,
    a: &Args,
    r: &mut Report,
    source: Option<&crate::reflection::Data>,
) -> Result<String> {
    let v = if a.view == "auto" {
        V::z()
    } else {
        vector(&a.view)?
    };
    ensure!(
        v.iter().all(|x| x.fract() == 0.),
        "a reciprocal zone needs an integral direction"
    );
    let mut data = scene(
        m,
        b,
        r,
        a,
        camera(m.c.a * v, m.c.q([1, 0, 0])),
        "reciprocal",
    );
    let mut nodes = Vec::new();
    let mut largest = 0f64;
    let mut absences = 0;
    let mut add = |h: H,
                   intensity: f64,
                   sig: Option<f64>,
                   group: usize,
                   domain: u32,
                   line: Option<usize>,
                   width: usize|
     -> Result<()> {
        if h == [0; 3] {
            return Ok(());
        }
        let q = m.c.q(h);
        let d = q.norm().recip();
        if a.d_min.is_some_and(|x| d + 1e-10 < x) || a.d_max.is_some_and(|x| d > x + 1e-10) {
            return Ok(());
        }
        ensure!(
            nodes.len() < 250000,
            "restrict the resolution range to display at most 250000 spots"
        );
        ensure!(
            intensity.is_finite() && q.iter().all(|x| x.is_finite()),
            "nonfinite reflection"
        );
        let absent = extinct(&m.ops, h);
        absences += usize::from(absent);
        largest = largest.max(intensity.abs());
        let mut node = json!({"id":nodes.len(),"hkl":h,"group":group,"p":q.as_slice(),"I_total":intensity,"sigma":sig,
            "d_A":d,"domain":domain,"width":width,"line":line,"forbidden":absent});
        node["color"] = json!(if absent {
            "#c63c25"
        } else if intensity < 0. {
            "#b55c8e"
        } else if domain == 2 {
            "#367cce"
        } else if domain > 2 {
            "#ba7d15"
        } else {
            "#7251c5"
        });
        nodes.push(node);
        Ok(())
    };
    if let Some(d) = source {
        let overlap = d.hklf == 5;
        let mut start = 0;
        for (i, row) in d.rows.iter().enumerate() {
            if overlap && row.batch < 0 {
                continue;
            }
            if row.work() {
                for part in &d.rows[start..=i] {
                    add(
                        part.h,
                        row.i,
                        Some(row.sig),
                        row.group,
                        if overlap {
                            part.batch.unsigned_abs()
                        } else {
                            1
                        },
                        Some(part.row),
                        i + 1 - start,
                    )?;
                }
            }
            start = i + 1;
        }
        ensure!(start == d.rows.len(), "incomplete overlap group");
        data["origin"] = json!(if overlap {
            "HKLF5 · measured group totals"
        } else {
            "measured working intensities"
        });
        data["overlap"] = json!(overlap);
        r.info("reciprocal_source", &d.source);
    } else {
        let scatter = crate::diffraction::Scatter::new(
            m,
            b,
            a.wavelength.unwrap_or(b.num("diffrn_radiation_wavelength")),
            r,
        )?;
        for (j, h) in
            crate::diffraction::enumerate(&m.c, &[Op::identity()], a.d_min.unwrap_or(1.), false)?
                .into_iter()
                .enumerate()
        {
            if !extinct(&m.ops, h) {
                add(h, scatter.fc(h).norm_sqr(), None, j + 1, 1, None, 1)?
            }
        }
        data["origin"] = json!("calculated IT92 intensities");
        r.info("reciprocal_source", "calculated IT92 intensities");
    }
    ensure!(
        !nodes.is_empty(),
        "no working reflections in this resolution range"
    );
    r.count("reciprocal_spots", nodes.len());
    r.count("reciprocal_absences", absences);
    let base =
        m.c.inv
            .row_iter()
            .map(|v| v.norm())
            .fold(f64::INFINITY, f64::min);
    for node in &mut nodes {
        let i = node["I_total"].as_f64().unwrap_or(0.).abs();
        node["radius"] =
            json!(base * (0.065 + 0.26 * (i / largest.max(f64::MIN_POSITIVE)).powf(0.24)));
    }
    data["nodes"] = Value::Array(nodes);
    data["layer"] = json!(a.layer);
    data["zone"] = json!(ivec(v));
    export(a, r, data)
}
