//! Intensity correction per measured observation, after incoherent summation.
//! The weight, empirical extinction and diffuse-solvent laws are independent.
use super::plan::{ABSENT, Params};
use crate::lattice::*;
use anyhow::{Context, Result, ensure};
use serde_json::{Value, json};

#[derive(Clone, Copy, Debug)]
pub(super) struct Correction {
    pub mode: i32,
    pub col: i32,
    pub initial: [f64; 2],
}
#[derive(Clone, Copy, Debug)]
pub(super) struct Response {
    pub multiplier: f64,
    pub slope: f64,
    pub partial: [f64; 2],
}
impl Correction {
    pub fn setup(opt: &Value, params: &mut Params) -> Result<Self> {
        let refine = opt
            .get("refine_correction")
            .map_or(Some(true), Value::as_bool)
            .context("refine_correction must be boolean")?;
        let mut r = Self {
            mode: 0,
            col: ABSENT,
            initial: [0.; 2],
        };
        if let Some(v) = opt.get("extinction") {
            let x = v
                .as_f64()
                .context("extinction needs a numeric starting value")?;
            ensure!(x.is_finite() && x >= 0., "extinction must be nonnegative");
            r.mode = 1;
            r.initial[0] = x;
            if refine {
                r.col = params.add("extinction".into(), x, 0., f64::INFINITY)?
            }
        }
        if let Some(v) = opt.get("swat") {
            ensure!(r.mode == 0, "use one of extinction and SWAT");
            let [g, u]: [f64; 2] = serde_json::from_value(v.clone()).context("swat needs [g,U]")?;
            ensure!(
                (0.0..1.).contains(&g) && u > 0. && u.is_finite(),
                "require SWAT 0 <= g < 1 and U > 0"
            );
            r.mode = 2;
            r.initial = [g, u];
            if refine {
                r.col = params.add("swat.g".into(), g, 0., 1. - 1e-8)?;
                params.add("swat.U".into(), u, 1e-8, f64::INFINITY)?;
            }
        }
        ensure!(
            r.mode != 0 || opt.get("refine_correction").is_none(),
            "specify extinction or swat first"
        );
        Ok(r)
    }
    pub fn describe(self) -> Value {
        json!({"type":if self.mode==1{"extinction"}else{"swat"},"start":&self.initial[..self.mode as usize],
            "refine":self.col>=0,"applied_to":"sum of contributions at the measured index",
            "multiplier":if self.mode==1{"(1 + 0.001 x lambda^3 sum(Fc^2) / sin(2theta))^(-1/2)"}else{"(1 - g exp(-8 pi^2 U (sin(theta)/lambda)^2))^2"}})
    }
    pub fn argument(self, cell: &Cell, h: H, wl: f64) -> Result<f64> {
        if self.mode == 0 {
            return Ok(0.);
        }
        let inv = cell.q(h).norm();
        if self.mode == 2 {
            return Ok(-2. * std::f64::consts::PI.powi(2) * inv * inv);
        }
        let t = 0.5 * inv * wl;
        ensure!(
            t > 0. && t < 1.,
            "nonphysical Bragg angle for extinction at {h:?}, wavelength {wl}"
        );
        Ok(0.001 * wl.powi(3) / (2. * t * (1. - t * t).sqrt()))
    }
    pub fn values(self, x: &[f64]) -> [f64; 2] {
        if self.col < 0 {
            return self.initial;
        }
        let i = self.col as usize;
        [x[i], if self.mode == 2 { x[i + 1] } else { 0. }]
    }
    // d(PM)/dP and d(PM)/d(x, U) in absolute intensity units.
    #[inline]
    pub fn apply(self, [x, u]: [f64; 2], a: f64, p: f64) -> Response {
        match self.mode {
            1 => {
                let s = (1. + x * a * p).recip();
                let m = s.sqrt();
                Response {
                    multiplier: m,
                    slope: 0.5 * m * (1. + s),
                    partial: [-0.5 * a * p * p * s * m, 0.],
                }
            }
            2 => {
                let e = (u * a).exp();
                let t = 1. - x * e;
                let d = -2. * p * t * e;
                Response {
                    multiplier: t * t,
                    slope: t * t,
                    partial: [d, d * x * a],
                }
            }
            _ => Response {
                multiplier: 1.,
                slope: 1.,
                partial: [0., 0.],
            },
        }
    }
    #[inline]
    pub fn add(self, r: Response, scale: f64, row: &mut [f64]) {
        if self.col >= 0 {
            row[self.col as usize] += scale * r.partial[0];
            if self.mode == 2 {
                row[self.col as usize + 1] += scale * r.partial[1]
            }
        }
    }
}
