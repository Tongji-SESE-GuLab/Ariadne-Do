//! A portable refinement starts at the calibrated atom model and the exact
//! observed totals. Only measured columns are consumed, never saved answers.
use crate::{exchange, files, options::Args, reflection::Data, report::Report};
use anyhow::{Context, Result, bail, ensure};
use serde::Deserialize;
use serde_json::json;
use std::path::Path;

const SCHEMA: &str = "ariadne.refinement-replay/1";
pub(crate) const HEADER: &str = "observation,h,k,l,domain,contributions,Iobs,sigma,Icalc,z_sigma,role,input_group,input_rows,component_Icalc";
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Weights {
    a: f64,
    b: f64,
    units: String,
    cycles: usize,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Settings {
    pub schema: String,
    pub action: String,
    pub request: String,
    pub measurements: Option<String>,
    pub hklf: Option<u8>,
    strategy: String,
    start_fractions: Vec<String>,
    weights: Option<Weights>,
    post_check: String,
    rules: String,
}
impl Settings {
    pub fn apply(&self, opt: &mut Args) -> Result<()> {
        ensure!(
            self.schema == SCHEMA && self.action == "replay",
            "expected {SCHEMA}"
        );
        ensure!(
            self.request == "request.json",
            "expected a sibling request.json"
        );
        ensure!(
            self.measurements.as_deref() == Some("observations.csv")
                && matches!(self.hklf, Some(4 | 5))
                || self.measurements.is_none() && self.hklf.is_none() && self.weights.is_none(),
            "invalid replay measurement source"
        );
        ensure!(
            matches!(self.strategy.as_str(), "direct" | "profile" | "multistart")
                && self.start_fractions.len() <= 8
                && (self.start_fractions.is_empty() || self.strategy == "multistart"),
            "invalid replay starts"
        );
        ensure!(
            matches!(self.post_check.as_str(), "none" | "model" | "experiment")
                && matches!(self.rules.as_str(), "scientific" | "current" | "archive"),
            "invalid validation options"
        );
        if opt.strategy == "direct" {
            opt.strategy = self.strategy.clone();
            opt.start_fractions = self.start_fractions.clone()
        }
        if opt.post_check == "model" {
            opt.post_check = self.post_check.clone()
        }
        if opt.rules == "scientific" {
            opt.rules = self.rules.clone()
        }
        ensure!(
            opt.post_check != "none" || !opt.pdf && opt.reference.is_none(),
            "choose a post-check to compare or print"
        );
        if let Some(w) = &self.weights {
            ensure!(
                (1..=12).contains(&w.cycles)
                    && matches!(w.units.as_str(), "absolute" | "measured")
                    && w.a >= 0.
                    && w.b >= 0.
                    && w.a + w.b > 0.,
                "invalid replay weights"
            );
            opt.joint_weights = Some(format!("{},{}", w.a, w.b));
            opt.weight_units = Some(w.units.clone());
            opt.weight_cycles = Some(w.cycles);
        }
        Ok(())
    }
}
pub(crate) fn write(dir: &Path, a: &Args, hklf: Option<u8>, r: &Report) -> Result<()> {
    if r.error {
        return Ok(());
    }
    let Some(calc) = r.data.get("calculation") else {
        return Ok(());
    };
    if calc["engine"] != "Ariadne Do" {
        return Ok(());
    }
    let weight = &calc["summary"]["weighting"];
    let value = json!({"action":"replay","schema":SCHEMA,"request":"request.json","measurements":hklf.map(|_|"observations.csv"),"hklf":hklf,
        "weights":weight.is_object().then(||json!({"a":weight["a"],"b":weight["b"],"units":weight["units"],"cycles":weight["cycles"]})),
        "strategy":a.strategy,"start_fractions":a.start_fractions,"post_check":a.post_check,"rules":a.rules});
    files::save(&dir.join("replay.json"), serde_json::to_vec_pretty(&value)?)
}
pub(crate) fn data(text: &str, path: &str, hklf: Option<u8>) -> Result<Data> {
    let mut iter = text.lines();
    ensure!(iter.next() == Some(HEADER), "invalid observed totals table");
    let n = hklf.context("reopening a totals table requires explicit HKLF 4 or 5")?;
    ensure!(matches!(n, 4 | 5), "invalid totals type");
    let mut d = exchange::create(path, "Ariadne observed totals");
    d.hklf = n;
    for (i, line) in iter.enumerate() {
        let v = line.split(',').collect::<Vec<_>>();
        ensure!(
            v.len() == 14 && v[0].parse::<usize>()? == i + 1,
            "invalid observation at row {}",
            i + 2
        );
        let h = [v[1].parse::<i32>()?, v[2].parse()?, v[3].parse()?];
        let domain = v[4].parse::<i32>()?;
        let observed = v[6].parse::<f64>()?;
        let sigma = v[7].parse::<f64>()?;
        ensure!(
            sigma > 0. && sigma.is_finite(),
            "invalid sigma at observation {}",
            i + 1
        );
        let status = match v[10] {
            "work" => "",
            "audit" => "f",
            "selection" => "selection",
            "excluded" => "x",
            _ => bail!("unknown role for observation {}", i + 1),
        };
        let group = v[11].parse::<usize>()?;
        let rows = v[12]
            .split('|')
            .map(str::parse::<usize>)
            .collect::<Result<Vec<_>, _>>()?;
        let ids = v[5].split('|').collect::<Vec<_>>();
        ensure!(
            !ids.is_empty() && ids.len() == rows.len() && (n == 5 || ids.len() == 1),
            "invalid contribution count for observation {}",
            i + 1
        );
        for (j, id) in ids.iter().enumerate() {
            let (idx, k) = id.split_once('@').context("missing domain")?;
            let hkl: [i32; 3] = idx
                .split_whitespace()
                .map(str::parse::<i32>)
                .collect::<Result<Vec<_>, _>>()?
                .try_into()
                .map_err(|_| anyhow::anyhow!("expected h,k,l"))?;
            let k = k.parse::<i32>()?;
            let last = j + 1 == ids.len();
            ensure!(
                (1..=2048).contains(&k) && (n == 5 || k == 1) && (!last || h == hkl && k == domain),
                "invalid contribution at observation {}",
                i + 1
            );
            let signed = if n == 4 {
                0
            } else if last {
                k
            } else {
                -k
            };
            exchange::push(&mut d, hkl, observed, sigma, signed, rows[j], status)?;
            d.rows.last_mut().unwrap().group = group;
        }
    }
    ensure!(!d.rows.is_empty(), "no measured totals");
    Ok(d)
}
