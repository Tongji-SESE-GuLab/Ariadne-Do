//! Independent reflection sources can have different MTZ columns, file
//! types, frames and symmetry settings. A source descriptor gives one input
//! its own calibration. Resolution and scale are compared in the final basis.
use super::*;
use clap::Parser;
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Source {
    pub path: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub label: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub meta: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub block: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub hkl: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub fcf: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cell: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub sg: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reflection_format: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub columns: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub dataset: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub free_column: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub free_value: Option<i32>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub batch_size: Option<u32>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reindex: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub d_min: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub d_max: Option<f64>,
}
impl Source {
    pub fn from_args(a: &Args, label: Option<String>) -> Self {
        Self {
            path: a.files[0].clone(),
            meta: a.meta.clone(),
            block: a.block.clone(),
            label,
            hkl: a.hkl.clone(),
            fcf: a.fcf.clone(),
            cell: a.cell.clone(),
            sg: a.sg.clone(),
            reflection_format: (a.reflection_format != "auto").then(|| a.reflection_format.clone()),
            columns: a.columns.clone(),
            dataset: a.dataset.clone(),
            free_column: a.free_column.clone(),
            free_value: a.free_value,
            batch_size: a.batch_size,
            reindex: a.reindex.clone(),
            d_min: a.d_min,
            d_max: a.d_max,
        }
    }
    pub fn args(&self) -> Result<Args> {
        ensure!(
            !self.path.is_empty()
                && self.path != "-"
                && self.label.as_ref().is_none_or(|l| !l.is_empty()
                    && l.chars().count() <= 80
                    && !l.chars().any(char::is_control)),
            "supply a dataset file and a nonempty label up to 80 characters"
        );
        let mut argv = vec!["ariadne-do".to_owned(), "xprep".to_owned()];
        for (k, v) in serde_json::to_value(self)?.as_object().unwrap() {
            if k == "label" || k == "path" {
                continue;
            }
            let value = v
                .as_str()
                .map(str::to_owned)
                .unwrap_or_else(|| v.to_string());
            argv.push(format!("--{}={value}", k.replace('_', "-")));
        }
        argv.extend(["--".to_string(), self.path.clone()]);
        let mut args = Args::try_parse_from(argv)?;
        args.normalize()?;
        Ok(args)
    }
    pub fn open(&self, reference: &Experiment, outer: &Args) -> Result<Experiment> {
        let options = self.args()?;
        let mut exp = if options.reindex.is_some() {
            // A basis change requires the original cell and symmetry.
            Experiment::load(&self.path, &options)?
        } else {
            if let Some(cell) = &options.cell {
                compatible_cell(
                    &reference.cell,
                    parse_doubles(cell)
                        .try_into()
                        .map_err(|_| anyhow::anyhow!("six cell constants required"))?,
                )?;
            }
            if let Some(s) = &options.sg {
                ensure!(
                    same_ops(
                        &find_group(s).context("unknown source group")?.ops,
                        &reference.ops
                    ),
                    "different symmetry setting for {}",
                    self.path
                );
            }
            Experiment::with_reference(&self.path, &options, Some(reference))?
        };
        compatible_cell(&reference.cell, exp.cell.p)?;
        ensure!(
            same_ops(&reference.ops, &exp.ops),
            "different symmetry setting for {}",
            self.path
        );
        ensure!(
            exp.data.hklf == 4 && exp.twin_model.is_none(),
            "independent HKLF4 observations are required in {}",
            self.path
        );
        exp.data.rows.retain(|x| {
            let d = reference.cell.d(x.h);
            outer.d_min.is_none_or(|v| d + 1e-10 >= v) && outer.d_max.is_none_or(|v| d <= v + 1e-10)
        });
        ensure!(
            !exp.data.rows.is_empty(),
            "no common resolution range for {}",
            self.path
        );
        Ok(exp)
    }
}

pub(crate) fn descriptor(path: &str) -> Result<Option<Source>> {
    if !path.trim_start().starts_with('{') {
        return Ok(None);
    }
    Ok(Some(
        serde_json::from_str(path).context("invalid reflection source description")?,
    ))
}
pub(crate) fn display(path: &str) -> String {
    match descriptor(path) {
        Ok(Some(s)) => s.label.unwrap_or(s.path),
        _ => path.to_owned(),
    }
}
