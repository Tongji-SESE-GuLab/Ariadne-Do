//! Fully overlapped HKLF4 twins. Construct a list of model contributions
//! per measured intensity, each one carrying its original observation row.
//! A generated index is a consequence of the supplied twin operation.
use crate::{
    basis, cif::Block, formats, lattice::*, options::Args, reflection::Data, report::Report,
};
use anyhow::{Context, Result, ensure};
use serde_json::{Value, json};

pub(crate) struct Model {
    pub laws: Vec<M>,
    pub fractions: Option<Vec<f64>>,
    pub evidence: Value,
}
fn matrix(text: &str) -> Result<M> {
    let text = text.trim().to_ascii_lowercase();
    if matches!(text.as_str(), "inversion" | "invert" | "flack") {
        return Ok(-M::identity());
    }
    if text.contains(['h', 'k', 'l', 'x', 'y', 'z']) {
        let op = Op::raw(&text.replace('h', "x").replace('k', "y").replace('l', "z"))?;
        ensure!(
            op.t == [0; 3],
            "Miller transformations cannot have translations"
        );
        return Ok(op.rot.cast());
    }
    let a = basis::values(&text)?;
    ensure!(
        a.len() == 9,
        "use a reciprocal twin matrix with nine entries or a mapping such as k,h,-l"
    );
    Ok(M::from_row_slice(&a))
}
fn reported(b: &Block) -> Result<(M, i32, Option<Vec<f64>>, String)> {
    let mut law = None;
    let mut fractions = Vec::<f64>::new();
    let mut record = 0;
    for (line, text) in formats::records(b.embedded("res")) {
        let mut w = text.split_whitespace();
        let key = w.next().unwrap_or_default().to_ascii_uppercase();
        if key == "TWIN" {
            ensure!(law.is_none(), "multiple TWIN records");
            let f = w
                .map(str::parse::<f64>)
                .collect::<std::result::Result<Vec<_>, _>>()?;
            ensure!(matches!(f.len(), 0 | 9 | 10), "invalid TWIN at line {line}");
            let n = if f.len() == 10 {
                ensure!(f[9].fract() == 0., "invalid component count");
                f[9] as i32
            } else {
                2
            };
            law = Some((
                if f.is_empty() {
                    -M::identity()
                } else {
                    M::from_row_slice(&f[..9])
                },
                n,
            ));
            record = line;
        } else if key == "BASF" {
            for field in w {
                fractions.push(field.parse()?)
            }
        }
    }
    let (mat, n) =
        law.context("no active TWIN card. Specify an explicit --twin-law if physically justified")?;
    let f = if fractions.is_empty() {
        None
    } else {
        ensure!(
            fractions.len() + 1 == n.unsigned_abs() as usize,
            "BASF and TWIN component counts differ"
        );
        fractions.insert(0, 1. - fractions.iter().sum::<f64>());
        ensure!(
            fractions.iter().all(|x| *x > 0. && *x < 1.),
            "invalid BASF fractions"
        );
        Some(fractions)
    };
    let line = b
        .value_lines
        .get("shelx_res_file")
        .map_or(record, |n| n + record - 1);
    Ok((mat, n, f, format!("active TWIN record, line {line}")))
}
impl Model {
    pub fn from_args(
        a: &Args,
        input: Option<&Block>,
        c: &Cell,
        ops: &[Op],
        change: Option<&basis::Change>,
    ) -> Result<Option<Self>> {
        let Some(law) = &a.twin_law else {
            return Ok(None);
        };
        let (mut generator, count, fractions, source) = if law == "reported" {
            reported(
                input
                    .context("use --twin-law reported with a model carrying SHELX TWIN records")?,
            )?
        } else {
            (
                matrix(law)?,
                a.twin_domains.unwrap_or(2),
                None,
                "explicit --twin-law".into(),
            )
        };
        ensure!(
            (2..=24).contains(&count.unsigned_abs())
                && (count > 0 || count <= -4 && count % 2 == 0),
            "specify 2 to 24 domains, negative even count includes inversion partners"
        );
        if let Some(t) = change
            && law == "reported"
        {
            generator = t.h * generator * t.h.try_inverse().context("singular basis")?;
        }
        let n = count.unsigned_abs() as usize;
        let m = if count > 0 { n } else { n / 2 };
        let mut laws = vec![M::identity()];
        for j in 1..m {
            laws.push(generator * laws[j - 1])
        }
        if count < 0 {
            for j in 0..m {
                laws.push(-laws[j])
            }
        }
        let mut error = 0f64;
        for i in 0..n {
            let law = laws[i];
            ensure!(
                (law.determinant().abs() - 1.).abs() <= 1e-7 && law.amax() <= 128.,
                "invalid volume or entries in twin law"
            );
            let r = c.inv.transpose() * law * c.a.transpose();
            error = error.max((r.transpose() * r - M::identity()).amax());
            ensure!(
                error < 0.015,
                "twin matrix does not preserve the reciprocal metric (deviation {error:.6}). Supply measured HKLF5 overlaps for non-merohedral domains"
            );
            for other in &laws[..i] {
                ensure!(
                    !ops.iter()
                        .any(|op| (op.rot.transpose().cast::<f64>() * other - law).amax() < 1e-7),
                    "twin law duplicates a symmetry-equivalent domain, fractions are not identifiable"
                )
            }
        }
        let evidence = json!({"source":source,"input_hklf":4,"type":"full_overlap","convention":"h_component = M * h_measured (Miller column vectors)",
            "generated_indices":true,"reciprocal_isometry_max_error":error,"matrices":laws.iter().copied().map(rows).collect::<Vec<_>>(),"reported_fractions":fractions,
            "inversion_pair":n==2&&(laws[1]+M::identity()).amax()<1e-10});
        Ok(Some(Self {
            laws,
            fractions,
            evidence,
        }))
    }
    pub fn expand(&self, data: &mut Data, r: &mut Report) -> Result<()> {
        ensure!(
            data.hklf == 4,
            "an HKLF5 observation list already specifies its individual components"
        );
        let n = self.laws.len();
        let size = n
            .checked_mul(data.rows.len())
            .filter(|x| *x <= 10_000_000)
            .context("too many expanded HKLF4 rows")?;
        let mut result = Vec::with_capacity(size);
        for (k, row) in data.rows.iter().enumerate() {
            // End each record on the actual measured hkl. All the rows of
            // this group refer to the same measured total and sigma.
            for t in (0..n).rev() {
                let mut v = row.clone();
                v.h = basis::integer_indices(self.laws[t], v.h).with_context(|| {
                    format!(
                        "TWIN gives non-integral indices for {:?}, use measured HKLF5 components",
                        row.h
                    )
                })?;
                v.batch = if t == 0 { 1 } else { -(t as i32 + 1) };
                v.fc2 = None;
                v.phase = None;
                v.group = k + 1;
                result.push(v);
            }
        }
        data.rows = result;
        data.hklf = 5;
        let mut record = self.evidence.clone();
        record["observations"] = json!(size / n);
        record["contributions"] = json!(size);
        r.put("twin_model", record);
        if self.evidence["reciprocal_isometry_max_error"]
            .as_f64()
            .unwrap_or(0.)
            > 1e-7
            && !r
                .notes
                .iter()
                .any(|s| s.starts_with("Approximate metric symmetry."))
        {
            r.note("Approximate metric symmetry. Complete overlap is a model assumption. Verify the integration masks.");
        }
        Ok(())
    }
}
