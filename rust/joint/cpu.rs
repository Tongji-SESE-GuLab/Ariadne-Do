//! Analytical forward and adjoint operators for an incoherent domain mixture.
//! A trial gradient is J^T r. It never needs a dense observation Jacobian.
use super::{Backend, Evaluation, Mode, dense, plan::*};
use anyhow::{Context, Result};
use nalgebra::DMatrix;
use serde_json::{Value, json};
use std::time::Instant;

#[inline(always)]
fn project(s: &Site, p: &Point) -> [f64; 3] {
    let [x, y, z] = p.q;
    [
        x * s.l[0] + y * s.l[3] + z * s.l[4],
        y * s.l[1] + z * s.l[5],
        z * s.l[2],
    ]
}
#[inline(always)]
fn term(s: &Site, p: &Point) -> (f64, f64, f64) {
    let [x, y, z] = project(s, p);
    let decay = (-0.5 * (x * x + y * y + z * z)).exp();
    let phase = p.h[0] * s.xyz[0] + p.h[1] * s.xyz[1] + p.h[2] * s.xyz[2] + p.shift;
    let (sin, cos) = phase.sin_cos();
    (decay, sin, cos)
}
/// For inversion pairs the derivative is the real cosine's negative
/// sine. Both components multiply the same complex anomalous form.
#[inline(always)]
fn combine<const CENTRIC: bool>(
    [re, im]: [f64; 2],
    dw: f64,
    sn: f64,
    cs: f64,
) -> ([f64; 2], [f64; 2]) {
    if CENTRIC {
        let u = dw * cs;
        ([re * u, im * u], [u, -dw * sn])
    } else {
        let (r, i) = (re * dw, im * dw);
        let value = [r * cs - i * sn, r * sn + i * cs];
        (value, value)
    }
}
#[inline(always)]
fn add_derivative<const CENTRIC: bool>(
    s: &Site,
    pt: &Point,
    [a, b]: [f64; 2],
    re: f64,
    im: f64,
    forms: &[[f64; 2]],
    d: &mut [f64],
) {
    // re,im include 2 * scale * the adjoint multiplier. Keep unoccupied
    // scattering amplitudes so dF/d(occ) is valid at zero occupancy.
    let (real, angular) = if CENTRIC {
        let [f, g] = forms[s.element as usize];
        let common = re * f + im * g;
        (common * a, common * b)
    } else {
        (re * a + im * b, im * a - re * b)
    };
    if s.pos >= 0 {
        let phase = s.occ * angular;
        let mut i = s.pos as usize;
        if s.mask == 7 {
            let out = &mut d[i..i + 3];
            for j in 0..3 {
                out[j] += phase * pt.h[j];
            }
        } else {
            for j in 0..3 {
                if s.mask & (1 << j) != 0 {
                    d[i] += phase * pt.h[j];
                    i += 1;
                }
            }
        }
    }
    if s.occupancy >= 0 {
        d[s.occupancy as usize] += real;
    }
    if s.adp >= 0 {
        let f = -real * s.occ;
        let [x, y, z] = project(s, pt);
        if s.iso != 0 {
            d[s.adp as usize] += 0.5 * f * (x * x + y * y + z * z);
        } else if s.order > 1 {
            let [h, k, l] = pt.q;
            let mut i = s.adp as usize;
            for (j, v) in [0.5 * h * h, 0.5 * k * k, 0.5 * l * l, h * k, h * l, k * l]
                .into_iter()
                .enumerate()
            {
                if s.mask & (1 << (j + 3)) != 0 {
                    d[i] += f * v;
                    i += 1;
                }
            }
        } else {
            let [h, k, l] = pt.q;
            let i = s.adp as usize;
            let u = &mut d[i..i + 6];
            u[0] += f * x * h * s.l[0];
            u[1] += f * y * k * s.l[1];
            u[2] += f * z * l * s.l[2];
            u[3] += f * x * k;
            u[4] += f * x * l;
            u[5] += f * y * l;
        }
    }
}
fn vector_api() -> Option<&'static str> {
    #[cfg(target_os = "macos")]
    {
        Some("Accelerate vForce")
    }
    #[cfg(ariadne_mvec)]
    {
        (std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("fma"))
            .then_some("glibc libmvec AVX2")
    }
    #[cfg(not(any(target_os = "macos", ariadne_mvec)))]
    {
        None
    }
}
fn vector_kernel(plan: &Plan, sites: usize) -> Option<&'static str> {
    if sites >= 8 && sites * plan.nsym <= 1024 && plan.n() >= 64 {
        vector_api()
    } else {
        None
    }
}
pub(super) fn forward(plan: &Plan, sites: &[Site], f: &mut [[f64; 2]], terms: &mut [[f64; 2]]) {
    #[cfg(any(target_os = "macos", ariadne_mvec))]
    if vector_kernel(plan, sites.len()).is_some() {
        return if plan.centric {
            vector::forward::<true>(plan, sites, f, terms)
        } else {
            vector::forward::<false>(plan, sites, f, terms)
        };
    }
    scalar_forward(plan, sites, f, terms)
}
pub(super) fn scalar_forward(
    plan: &Plan,
    sites: &[Site],
    f: &mut [[f64; 2]],
    terms: &mut [[f64; 2]],
) {
    if plan.centric {
        scalar::<true>(plan, sites, f, terms)
    } else {
        scalar::<false>(plan, sites, f, terms)
    }
}
fn scalar<const CENTRIC: bool>(
    plan: &Plan,
    sites: &[Site],
    f: &mut [[f64; 2]],
    terms: &mut [[f64; 2]],
) {
    let size = plan.n().div_ceil(plan.threads());
    let stride = sites.len() * plan.nsym;
    // For an intensity-only evaluation the scratch slice is one pair per h.
    let store = stride != 0 && terms.len() == plan.n() * stride;
    let pitch = if store { stride } else { 1 };
    std::thread::scope(|scope| {
        for (b, (block, buf)) in f
            .chunks_mut(size)
            .zip(terms.chunks_mut(size * pitch))
            .enumerate()
        {
            scope.spawn(move || {
                for (j, (out, tmp)) in block.iter_mut().zip(buf.chunks_mut(pitch)).enumerate() {
                    let id = b * size + j;
                    let [mut re, mut im] = plan.fixed[id];
                    let forms = &plan.forms[id * plan.nelem..(id + 1) * plan.nelem];
                    let mut t = 0;
                    for pt in &plan.points[id * plan.nsym..(id + 1) * plan.nsym] {
                        for s in sites {
                            let (dw, sn, cs) = term(s, pt);
                            let (v, stored) =
                                combine::<CENTRIC>(forms[s.element as usize], dw, sn, cs);
                            re += s.occ * v[0];
                            im += s.occ * v[1];
                            if store {
                                tmp[t] = stored;
                                t += 1;
                            }
                        }
                    }
                    *out = [re, im]
                }
            });
        }
    });
}
pub fn factors(plan: &Plan, sites: &[Site]) -> Vec<[f64; 2]> {
    let mut f = vec![[0.; 2]; plan.n()];
    forward(plan, sites, &mut f, &mut vec![[0.; 2]; plan.n()]);
    f
}
pub(super) fn state_factors(plan: &Plan, state: &State) -> Vec<[f64; 2]> {
    let mut f = factors(plan, &state.sites);
    plan.mask.apply(state.solvent, &mut f);
    f
}
pub struct Cpu {
    kernel: &'static str,
    pending: Option<(f64, f64)>,
    weights: Vec<f64>,
    mixed: bool,
    compact: Vec<f32>,
    f: Vec<[f64; 2]>,
    terms: Vec<[f64; 2]>,
    adj: Vec<f64>,
    res: Vec<f64>,
    jt: Vec<f64>,
    h: DMatrix<f64>,
    factor: Option<dense::Factor>,
    forward_ms: f64,
    derivative_ms: f64,
    normal_ms: f64,
    solve_ms: f64,
}
impl Cpu {
    pub fn new(plan: &Plan) -> Self {
        let size = plan.n();
        Self {
            kernel: vector_kernel(plan, plan.active.len()).unwrap_or("scalar"),
            pending: None,
            weights: plan.groups.iter().map(|g| g.weight).collect(),
            mixed: false,
            compact: vec![],
            f: vec![[0.; 2]; size],
            terms: vec![[0.; 2]; size * (plan.active.len() * plan.nsym).max(1)],
            adj: vec![0.; size],
            res: vec![0.; plan.groups.len()],
            jt: vec![],
            h: DMatrix::zeros(0, 0),
            factor: None,
            forward_ms: 0.,
            derivative_ms: 0.,
            normal_ms: 0.,
            solve_ms: 0.,
        }
    }
    pub fn set_weights(&mut self, w: &[f64]) {
        self.weights.copy_from_slice(w)
    }
    pub fn set_mixed(&mut self, v: bool) {
        self.mixed = v;
    }
    fn measure(&mut self, plan: &Plan, state: &State) -> Evaluation {
        let mut gradient = vec![0.; plan.p()];
        let mut f = 0.;
        self.adj.fill(0.);
        let update = self.pending.take();
        for (i, g) in plan.groups.iter().enumerate() {
            let mut estimate = 0.;
            for c in plan.components(g) {
                let [a, b] = self.f[c.id as usize];
                estimate += c.projection * state.fractions[c.domain as usize] * (a * a + b * b);
            }
            let resp = plan.correction.apply(state.response, g.argument, estimate);
            let unadjusted = estimate * state.scale;
            estimate = unadjusted * resp.multiplier;
            if let Some((a, b)) = update {
                self.weights[i] =
                    super::weighting::inverse_sigma(g.weight, g.observed, estimate, a, b);
            }
            let weight = self.weights[i];
            let r = (estimate - g.observed) * weight;
            self.res[i] = r;
            f += r * r;
            let u = r * weight;
            if plan.scale_col >= 0 {
                gradient[plan.scale_col as usize] += u * estimate;
            }
            plan.correction.add(resp, u * state.scale, &mut gradient);
            let u = u * resp.slope;
            for c in plan.components(g) {
                let j = c.id as usize;
                let k = c.domain as usize;
                let v = c.projection * u * state.scale * state.fractions[k];
                plan.mask.add(j, self.f[j], state.solvent, v, &mut gradient);
                self.adj[j] += v;
                if plan.domain_col >= 0 && k != 0 {
                    let [a, b] = self.f[j];
                    gradient[plan.domain_col as usize + k - 1] += v * (a * a + b * b);
                }
            }
            if plan.domain_col >= 0 {
                for (t, &q) in gradient[plan.domain_col as usize..]
                    .iter_mut()
                    .zip(&state.fractions[1..])
                {
                    *t -= u * q * unadjusted;
                }
            }
        }
        Evaluation {
            f,
            gradient,
            inverse_gradient: None,
        }
    }
    fn derivative(&mut self, plan: &Plan, state: &State, mode: Mode, eval: &mut Evaluation) {
        if plan.centric {
            self.differential::<true>(plan, state, mode, eval)
        } else {
            self.differential::<false>(plan, state, mode, eval)
        }
    }
    fn differential<const CENTRIC: bool>(
        &mut self,
        plan: &Plan,
        state: &State,
        mode: Mode,
        eval: &mut Evaluation,
    ) {
        let p = plan.p();
        if p == 0 {
            return;
        }
        let pitch = (plan.nsym * state.sites.len()).max(1);
        let tangent = state.tangent.as_ref();
        let raw_width = tangent.map_or(0, |t| t.rows.len());
        let grad = &mut eval.gradient;
        let terms = &self.terms;
        let factors = &self.f;
        if mode != Mode::Gradient {
            let mixed = self.mixed && mode == Mode::Refresh;
            let n = plan.groups.len();
            let size = n.div_ceil(plan.threads());
            let mut partial = vec![vec![0.; p]; n.div_ceil(size)];
            let res = &self.res;
            let weights = &self.weights;
            // One scratch row per worker. Accumulate the f64 gradient while
            // the row is still hot, before storing the trial metric matrix.
            let dwidth = if mixed { 1 } else { p };
            let swidth = if mixed { p } else { 1 };
            self.jt.resize(n * dwidth, 0.);
            self.compact.resize(n * swidth, 0.);
            std::thread::scope(|scope| {
                for (chunk, ((wide, narrow), sum)) in self
                    .jt
                    .chunks_mut(size * dwidth)
                    .zip(self.compact.chunks_mut(size * swidth))
                    .zip(&mut partial)
                    .enumerate()
                {
                    scope.spawn(move || {
                        let mut row = vec![0.; p];
                        let mut raw = vec![0.; raw_width];
                        for (ii, (row64, row32)) in wide
                            .chunks_mut(dwidth)
                            .zip(narrow.chunks_mut(swidth))
                            .enumerate()
                        {
                            let idx = chunk * size + ii;
                            let g = &plan.groups[idx];
                            row.fill(0.);
                            raw.fill(0.);
                            let mut total = 0.;
                            for c in plan.components(g) {
                                let j = c.id as usize;
                                let k = c.domain as usize;
                                let [a, b] = factors[j];
                                let forms = &plan.forms[j * plan.nelem..(j + 1) * plan.nelem];
                                let scale =
                                    c.projection * state.scale * state.fractions[k] * weights[idx];
                                plan.mask.add(j, [a, b], state.solvent, scale, &mut row);
                                let intensity = scale * (a * a + b * b);
                                total += intensity;
                                if plan.domain_col >= 0 && k != 0 {
                                    row[plan.domain_col as usize + k - 1] += intensity;
                                }
                                let mut t = j * pitch;
                                for pt in &plan.points[j * plan.nsym..(j + 1) * plan.nsym] {
                                    for s in &state.sites {
                                        add_derivative::<CENTRIC>(
                                            s,
                                            pt,
                                            terms[t],
                                            2. * scale * a,
                                            2. * scale * b,
                                            forms,
                                            if tangent.is_some() {
                                                &mut raw
                                            } else {
                                                &mut row
                                            },
                                        );
                                        t += 1;
                                    }
                                }
                            }
                            if let Some(t) = tangent {
                                t.add(&raw, &mut row);
                            }
                            if plan.domain_col >= 0 {
                                for (d, &v) in row[plan.domain_col as usize..]
                                    .iter_mut()
                                    .zip(&state.fractions[1..])
                                {
                                    *d -= v * total;
                                }
                            }
                            if plan.correction.mode != 0 && weights[idx] != 0. {
                                let k = state.scale * weights[idx];
                                let resp =
                                    plan.correction.apply(state.response, g.argument, total / k);
                                for v in &mut row {
                                    *v *= resp.slope
                                }
                                plan.correction.add(resp, k, &mut row);
                                total *= resp.multiplier;
                            }
                            if plan.scale_col >= 0 {
                                row[plan.scale_col as usize] = total;
                            }
                            let r = res[idx];
                            for (d, &x) in sum.iter_mut().zip(&row) {
                                *d += x * r
                            }
                            if mixed {
                                for (d, &x) in row32.iter_mut().zip(&row) {
                                    *d = x as f32;
                                }
                            } else {
                                row64.copy_from_slice(&row)
                            }
                        }
                    });
                }
            });
            grad.fill(0.);
            for g in &partial {
                for (x, &v) in grad.iter_mut().zip(g) {
                    *x += v
                }
            }
        } else if !state.sites.is_empty() {
            // Reverse pass after reducing the overlap residuals into unique hkl.
            let size = plan.n().div_ceil(plan.threads());
            let mut partial =
                vec![vec![0.; tangent.map_or(p, |_| raw_width)]; plan.n().div_ceil(size)];
            std::thread::scope(|scope| {
                for (b, (adj, out)) in self.adj.chunks(size).zip(&mut partial).enumerate() {
                    scope.spawn(move || {
                        for (i, &v) in adj.iter().enumerate() {
                            let j = b * size + i;
                            let [a, b] = factors[j];
                            let forms = &plan.forms[j * plan.nelem..(j + 1) * plan.nelem];
                            let mut t = j * pitch;
                            for pt in &plan.points[j * plan.nsym..(j + 1) * plan.nsym] {
                                for s in &state.sites {
                                    add_derivative::<CENTRIC>(
                                        s,
                                        pt,
                                        terms[t],
                                        2. * v * a,
                                        2. * v * b,
                                        forms,
                                        out,
                                    );
                                    t += 1;
                                }
                            }
                        }
                    });
                }
            });
            for g in &partial {
                if let Some(t) = tangent {
                    t.add(g, grad)
                } else {
                    for (x, &v) in grad.iter_mut().zip(g) {
                        *x += v
                    }
                }
            }
        }
    }
    pub fn jacobian(&mut self, plan: &Plan, state: &State) -> Vec<f64> {
        forward(plan, &state.sites, &mut self.f, &mut self.terms);
        plan.mask.apply(state.solvent, &mut self.f);
        let mut e = self.measure(plan, state);
        self.derivative(plan, state, Mode::Final, &mut e);
        std::mem::take(&mut self.jt)
    }
}
impl Backend for Cpu {
    fn freeze(&mut self, a: f64, b: f64) {
        self.pending = Some((a, b))
    }
    fn name(&self) -> &'static str {
        if self.mixed {
            "rust-cpu-mixed"
        } else {
            "rust-cpu"
        }
    }
    fn evaluate(&mut self, plan: &Plan, state: &State, mode: Mode) -> Result<Evaluation> {
        let now = Instant::now();
        forward(plan, &state.sites, &mut self.f, &mut self.terms);
        plan.mask.apply(state.solvent, &mut self.f);
        let mut e = self.measure(plan, state);
        self.forward_ms += now.elapsed().as_secs_f64() * 1e3;
        let now = Instant::now();
        self.derivative(plan, state, mode, &mut e);
        self.derivative_ms += now.elapsed().as_secs_f64() * 1e3;
        let extra = plan.restraints.evaluate(plan, state)?;
        extra.augment(&mut e);
        if mode != Mode::Gradient {
            let now = Instant::now();
            if mode == Mode::Refresh && plan.p() > 0 {
                let (mut h, damping) = if self.mixed {
                    (
                        dense::metric32(&self.compact, plan.p(), plan.groups.len()),
                        1e-5,
                    )
                } else {
                    (
                        dense::gram(&self.jt, plan.p(), plan.groups.len()),
                        super::DAMPING,
                    )
                };
                extra.normal(&mut h);
                self.factor = Some(dense::Factor::build(h, damping)?);
            } else {
                self.h = dense::gram(&self.jt, plan.p(), plan.groups.len());
            }
            self.normal_ms += now.elapsed().as_secs_f64() * 1e3;
        }
        Ok(e)
    }
    fn solve(&mut self, b: &mut [f64]) -> Result<()> {
        let now = Instant::now();
        self.factor
            .as_ref()
            .context("missing preconditioner")?
            .solve(b)?;
        self.solve_ms += now.elapsed().as_secs_f64() * 1e3;
        Ok(())
    }
    fn normal(&mut self) -> Result<DMatrix<f64>> {
        Ok(std::mem::replace(&mut self.h, DMatrix::zeros(0, 0)))
    }
    fn stats(&self) -> Value {
        json!({"transcendentals":self.kernel,"forward_ms":self.forward_ms,"derivatives_ms":self.derivative_ms,"normal_ms":self.normal_ms,"solve_ms":self.solve_ms,
              "preconditioner_product":if self.mixed{"FP32"}else{"FP64"},"arithmetic":"FP64","blas":if cfg!(target_os="macos"){"Accelerate"}else if cfg!(feature="blas"){"OpenBLAS"}else{"nalgebra"}})
    }
}

// Vectorize exp and sin/cos over a tile of images and reflections.
// Keep exactly the scalar summation order, including anomalous terms.
#[cfg(any(target_os = "macos", ariadne_mvec))]
mod vector {
    use super::*;
    const TILE: usize = 1024;
    #[cfg(ariadne_mvec)]
    unsafe extern "C" {
        fn ad_exp_sincos(
            x: *const f64,
            e: *const f64,
            s: *mut f64,
            c: *mut f64,
            y: *mut f64,
            n: usize,
        );
    }
    #[cfg(target_os = "macos")]
    #[link(name = "Accelerate", kind = "framework")]
    unsafe extern "C" {
        fn vvsincos(s: *mut f64, c: *mut f64, x: *const f64, n: *const i32);
        fn vvexp(y: *mut f64, x: *const f64, n: *const i32);
    }
    pub(super) fn forward<const CENTRIC: bool>(
        plan: &Plan,
        sites: &[Site],
        f: &mut [[f64; 2]],
        terms: &mut [[f64; 2]],
    ) {
        let stride = sites.len() * plan.nsym;
        let width = TILE / stride;
        let store = terms.len() == plan.n() * stride;
        let pitch = if store { stride } else { 1 };
        let size = plan.n().div_ceil(plan.threads());
        std::thread::scope(|scope| {
            for (b, (chunk, buf)) in f
                .chunks_mut(size)
                .zip(terms.chunks_mut(size * pitch))
                .enumerate()
            {
                scope.spawn(move || {
                    let (mut phase, mut exp, mut sn, mut cs, mut dw) =
                        ([0.; TILE], [0.; TILE], [0.; TILE], [0.; TILE], [0.; TILE]);
                    for (t, (outputs, tmp)) in chunk
                        .chunks_mut(width)
                        .zip(buf.chunks_mut(width * pitch))
                        .enumerate()
                    {
                        let first = b * size + t * width;
                        let points =
                            &plan.points[first * plan.nsym..(first + outputs.len()) * plan.nsym];
                        let used = outputs.len() * stride;
                        for ((pt, angle), arg) in points
                            .iter()
                            .zip(phase[..used].chunks_mut(sites.len()))
                            .zip(exp[..used].chunks_mut(sites.len()))
                        {
                            for ((s, p), e) in sites.iter().zip(angle).zip(arg) {
                                let [x, y, z] = project(s, pt);
                                *e = -0.5 * (x * x + y * y + z * z);
                                *p = pt.h[0] * s.xyz[0]
                                    + pt.h[1] * s.xyz[1]
                                    + pt.h[2] * s.xyz[2]
                                    + pt.shift;
                            }
                        }
                        // SAFETY: disjoint arrays holding >= used doubles, n in [1,TILE].
                        #[cfg(ariadne_mvec)]
                        unsafe {
                            ad_exp_sincos(
                                phase.as_ptr(),
                                exp.as_ptr(),
                                sn.as_mut_ptr(),
                                cs.as_mut_ptr(),
                                dw.as_mut_ptr(),
                                used,
                            );
                        }
                        #[cfg(target_os = "macos")]
                        unsafe {
                            vvsincos(
                                sn.as_mut_ptr(),
                                cs.as_mut_ptr(),
                                phase.as_ptr(),
                                &(used as i32),
                            );
                            vvexp(dw.as_mut_ptr(), exp.as_ptr(), &(used as i32));
                        }
                        let mut i = 0;
                        for (r, out) in outputs.iter_mut().enumerate() {
                            let h = first + r;
                            let forms = &plan.forms[h * plan.nelem..(h + 1) * plan.nelem];
                            let [mut re, mut im] = plan.fixed[h];
                            for _ in 0..plan.nsym {
                                for site in sites {
                                    let ([a, b], stored) = combine::<CENTRIC>(
                                        forms[site.element as usize],
                                        dw[i],
                                        sn[i],
                                        cs[i],
                                    );
                                    if store {
                                        tmp[i] = stored;
                                    }
                                    re += site.occ * a;
                                    im += site.occ * b;
                                    i += 1;
                                }
                            }
                            *out = [re, im];
                        }
                    }
                });
            }
        });
    }
}
