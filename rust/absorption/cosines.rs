//! Beam direction cosines and HKL share a change of crystal setting. With
//! A' = Q A H^T and h' = H h, the physical direction transforms as Q u.
use super::*;
use std::fmt::Write;
fn spec(s: &str) -> Result<Cosines> {
    let mut fields = s.split(',').map(str::trim);
    let basis = fields.next().unwrap_or("");
    let order = fields.next().unwrap_or("paired");
    let first = fields.next().unwrap_or("source");
    ensure!(
        fields.next().is_none()
            && matches!(basis, "direct" | "reciprocal" | "cartesian")
            && matches!(order, "paired" | "vectors")
            && matches!(first, "source" | "incident"),
        "use direct, reciprocal or cartesian followed by paired or vectors, then source or incident"
    );
    Ok(Cosines {
        basis: basis.into(),
        order: order.into(),
        first: first.into(),
    })
}
pub(crate) fn transform_text(
    e: &Experiment,
    fit: &[Obs],
    a: &Args,
    r: &mut Report,
) -> Result<(String, f64)> {
    let original = a
        .cosines
        .as_deref()
        .context("input cosine convention required")?;
    let target = a.export_cosines.as_deref().unwrap_or(original);
    let from = spec(original)?;
    let to = spec(target)?;
    let old;
    let (cell, q) = if let Some(t) = &e.change {
        old = Cell::from_basis(e.cell.a * t.x)?;
        (&old, t.cart)
    } else {
        (&e.cell, M::identity())
    };
    ensure!(
        e.input_basis == M::identity(),
        "convert source direction cosines with --reindex before applying an HKLF matrix"
    );
    let convert = cosine_transform(&to, Some(&e.cell))?
        .try_inverse()
        .context("singular output cosine basis")?
        * q;
    let rays = read_cosines(&from, Some(cell), &e.data, true)?;
    let (raw, scale) = hkl_text(fit, true)?;
    let mut text = String::with_capacity(raw.len() + 48 * (fit.len() + 1));
    let mut records = raw.lines();
    let mut last = 0;
    let mut n = 0;
    for (o, ray) in e.data.rows.iter().zip(&rays) {
        if n >= fit.len() || o.row != fit[n].row {
            continue;
        }
        ensure!(
            o.row > last && o.h == fit[n].h,
            "unexpected row renumbering in beam table"
        );
        last = o.row;
        let first =
            convert * unit(V::from(ray.incident))? * if to.first == "incident" { 1. } else { -1. };
        let second = convert * unit(V::from(ray.diffracted))?;
        text.push_str(records.next().context("missing HKL record")?);
        for i in 0..6 {
            let k = if to.order == "paired" { i / 2 } else { i % 3 };
            let v = if (to.order == "paired" && i % 2 == 0) || (to.order == "vectors" && i < 3) {
                first[k]
            } else {
                second[k]
            };
            write!(text, "{:8.5}", v.clamp(-1., 1.))?
        }
        text.push('\n');
        n += 1
    }
    ensure!(
        n == fit.len(),
        "direction cosine table lost its observation correspondence"
    );
    text.push_str(records.next().context("missing zero terminator")?);
    for _ in 0..6 {
        text.push_str(" 0.00000")
    }
    text.push('\n');
    r.put(
        "direction_cosines",
        json!({"input":original,"output":target,"rows":n,"cartesian_transform":rows(q),
        "source_cell":cell.p,"target_cell":e.cell.p,"format":"3I4,2F8,I4,6F8.5"}),
    );
    Ok((text, scale))
}
