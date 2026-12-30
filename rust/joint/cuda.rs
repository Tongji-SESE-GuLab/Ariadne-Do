//! Small, synchronous Rust ownership boundary over one persistent CUDA stream.
//! The C++ owner completes or stages every borrowed input before returning.
use super::{Backend, Evaluation, Mode, plan::*};
use anyhow::{Result, ensure};
use nalgebra::DMatrix;
use serde_json::{Value, json};
use std::{
    ffi::{CStr, c_char, c_void},
    ptr::NonNull,
    time::Instant,
};

#[derive(PartialEq)]
#[repr(C)]
struct Layout {
    n: i32,
    sym: i32,
    elem: i32,
    atoms: i32,
    ng: i32,
    nc: i32,
    nd: i32,
    p: i32,
    scale_col: i32,
    domain_col: i32,
    raw: i32,
    restraints: i32,
    adjust: i32,
    law: i32,
    mask_col: i32,
    mask_n: i32,
    centric: i32,
}
#[derive(Clone, Copy, Default)]
#[repr(C)]
struct Span {
    start: i32,
    end: i32,
}
#[derive(Clone, Copy)]
#[repr(C)]
struct Entry {
    i: i32,
    j: i32,
    value: f64,
}
#[repr(C)]
struct Aux {
    spans: *const Span,
    chain: *const Entry,
    gradient: *const f64,
    chemical: *const Entry,
    entries: i32,
    nz: i32,
    response: [f64; 2],
    solvent: [f64; 2],
}
#[repr(C)]
struct Profile {
    setup_bytes: u64,
    upload_bytes: u64,
    download_bytes: u64,
    final_bytes: u64,
    evaluations: u64,
    solves: u64,
    waits: u64,
    allocated: u64,
    scatter_ms: f64,
    adjoint_ms: f64,
    gram_ms: f64,
    solve_ms: f64,
    transfer_ms: f64,
    device: i32,
    major: i32,
    minor: i32,
    reserved: i32,
    name: [c_char; 256],
}
const _: () = {
    assert!(size_of::<Layout>() == 68 && size_of::<super::mask::Entry>() == 24);
    assert!(size_of::<Span>() == 8 && size_of::<Entry>() == 16 && size_of::<Aux>() == 72);
    assert!(size_of::<Point>() == 64);
    assert!(size_of::<Site>() == 128);
    assert!(size_of::<Group>() == 32);
    assert!(size_of::<Component>() == 16);
    assert!(size_of::<Profile>() == 376);
};
unsafe extern "C" {
    fn ad_gpu_warm(err: *mut c_char) -> i32;
    fn ad_gpu_create(
        ctx: *mut *mut c_void,
        d: *const Layout,
        mixed: i32,
        points: *const Point,
        forms: *const [f64; 2],
        fixed: *const [f64; 2],
        mask: *const super::mask::Entry,
        parts: *const Component,
        groups: *const Group,
        sites: *const Site,
        err: *mut c_char,
    ) -> i32;
    fn ad_gpu_reset(
        ctx: *mut c_void,
        mixed: i32,
        groups: *const Group,
        sites: *const Site,
        fixed: *const [f64; 2],
        err: *mut c_char,
    ) -> i32;
    fn ad_gpu_destroy(ctx: *mut c_void);
    fn ad_gpu_freeze(ctx: *mut c_void, a: f64, b: f64);
    fn ad_gpu_eval(
        ctx: *mut c_void,
        sites: *const Site,
        scale: f64,
        fractions: *const f64,
        extra: *const Aux,
        mode: i32,
        damping: f64,
        gradient: *mut f64,
        objective: *mut f64,
        inv_gradient: *mut f64,
        err: *mut c_char,
    ) -> i32;
    fn ad_gpu_solve(ctx: *mut c_void, rhs: *mut f64, err: *mut c_char) -> i32;
    fn ad_gpu_final(ctx: *mut c_void, h: *mut f64, err: *mut c_char) -> i32;
    fn ad_gpu_stats(ctx: *mut c_void, stats: *mut Profile);
}
fn checked(f: impl FnOnce(*mut c_char) -> i32) -> Result<()> {
    let mut buf = [0 as c_char; 512];
    if f(buf.as_mut_ptr()) != 0 {
        // The C adapter writes at most 511 bytes and a NUL via snprintf.
        let msg = unsafe { CStr::from_ptr(buf.as_ptr()) };
        anyhow::bail!("CUDA: {}", msg.to_string_lossy());
    }
    Ok(())
}

pub(super) fn prewarm() -> Result<()> {
    // SAFETY: the C function receives only the checked error buffer.
    checked(|e| unsafe { ad_gpu_warm(e) })
}
pub(super) struct Gpu {
    ctx: NonNull<c_void>,
    dims: Layout,
    setup_ms: f64,
    mixed: bool,
    reused: bool,
    rebound: Vec<&'static str>,
    changed_precision: bool,
}
impl Drop for Gpu {
    fn drop(&mut self) {
        // Only this owner can destroy the initialized stream and buffers.
        unsafe { ad_gpu_destroy(self.ctx.as_ptr()) }
    }
}
impl Gpu {
    pub(super) fn new(plan: &Plan, mixed: bool) -> Result<Self> {
        let start = Instant::now();
        let dims = Layout {
            n: plan.n().try_into()?,
            sym: plan.nsym.try_into()?,
            elem: plan.nelem.try_into()?,
            atoms: plan.active.len().try_into()?,
            ng: plan.groups.len().try_into()?,
            nc: plan.components.len().try_into()?,
            nd: plan.fractions.len().try_into()?,
            p: plan.p().try_into()?,
            scale_col: plan.scale_col,
            domain_col: plan.domain_col,
            raw: plan.links.as_ref().map_or(0, |m| m.inputs.len() as i32),
            restraints: plan.restraints.n.try_into()?,
            adjust: plan.correction.col,
            law: plan.correction.mode,
            mask_col: plan.mask.col,
            mask_n: plan.mask.n.try_into()?,
            centric: i32::from(plan.centric),
        };
        ensure!(
            plan.mask.n == 0 || plan.mask.table.len() == plan.n(),
            "invalid CUDA solvent table"
        );
        ensure!(dims.p > 0, "CUDA requires at least one free parameter");
        ensure!(
            dims.atoms <= 65535
                && dims.ng < i32::MAX - 32
                && (plan.groups.len() + plan.restraints.n).div_ceil(32)
                    * 32
                    * (plan.p() + 1 + usize::try_from(dims.raw)?)
                    < i32::MAX as usize,
            "CUDA work array exceeds kernel indexing range"
        );
        let sites = plan
            .active
            .iter()
            .map(|&i| plan.sites[i])
            .collect::<Vec<_>>();
        let mut ptr = std::ptr::null_mut();
        // SAFETY: Plan owns the arrays for these validated dimensions. The
        // adapter finishes all initialization transfers before returning.
        checked(|err| unsafe {
            ad_gpu_create(
                &mut ptr,
                &dims,
                i32::from(mixed),
                plan.points.as_ptr(),
                plan.forms.as_ptr(),
                plan.fixed.as_ptr(),
                plan.mask.table.as_ptr(),
                plan.components.as_ptr(),
                plan.groups.as_ptr(),
                sites.as_ptr(),
                err,
            )
        })?;
        let ctx = NonNull::new(ptr).ok_or_else(|| anyhow::anyhow!("empty CUDA handle"))?;
        Ok(Self {
            ctx,
            dims,
            mixed,
            reused: false,
            rebound: vec![],
            changed_precision: false,
            setup_ms: start.elapsed().as_secs_f64() * 1000.,
        })
    }
}
impl Backend for Gpu {
    fn freeze(&mut self, a: f64, b: f64) {
        // SAFETY: the owner only sets two scalars used on the next launch.
        unsafe { ad_gpu_freeze(self.ctx.as_ptr(), a, b) }
    }
    fn name(&self) -> &'static str {
        if self.mixed {
            "cuda-mixed"
        } else {
            "cuda-fp64"
        }
    }
    fn evaluate(&mut self, plan: &Plan, state: &State, mode: Mode) -> Result<Evaluation> {
        ensure!(
            state.sites.len() == self.dims.atoms as usize
                && state.fractions.len() == self.dims.nd as usize
                && plan.p() == self.dims.p as usize,
            "CUDA state shape changed"
        );
        let mut result = Evaluation {
            f: 0.,
            gradient: vec![0.; plan.p()],
            inverse_gradient: (mode != Mode::Final).then(|| vec![0.; plan.p()]),
        };
        let extra = plan.restraints.evaluate(plan, state)?;
        let mut rows = Vec::new();
        let mut chain = Vec::new();
        let mut gradient = Vec::new();
        let mut chemical = Vec::new();
        if let Some(t) = &state.tangent {
            ensure!(
                t.rows.len() == self.dims.raw as usize,
                "invalid tangent size"
            );
            let n = plan.local_cols();
            rows.resize(n, Span::default());
            for v in &t.rows {
                for &(col, _) in v {
                    rows[col].end += 1;
                }
            }
            let mut ptr = 0;
            for r in &mut rows {
                let count = r.end;
                r.start = ptr;
                r.end = ptr;
                ptr += count;
            }
            chain.resize(
                ptr as usize,
                Entry {
                    i: 0,
                    j: 0,
                    value: 0.,
                },
            );
            for (i, v) in t.rows.iter().enumerate() {
                for &(col, value) in v {
                    let r = &mut rows[col];
                    chain[r.end as usize] = Entry {
                        i: i as i32,
                        j: col as i32,
                        value,
                    };
                    r.end += 1
                }
            }
        }
        if !extra.rows.is_empty() {
            gradient.resize(plan.p(), 0.);
            for (i, (r, row)) in extra.rows.iter().enumerate() {
                for &(j, value) in row {
                    gradient[j] += value * r;
                    if mode == Mode::Refresh {
                        chemical.push(Entry {
                            i: i as i32,
                            j: j as i32,
                            value,
                        })
                    }
                }
            }
        }
        let aux = Aux {
            response: state.response,
            solvent: state.solvent,
            spans: rows.as_ptr(),
            chain: chain.as_ptr(),
            gradient: gradient.as_ptr(),
            chemical: chemical.as_ptr(),
            entries: chain.len().try_into()?,
            nz: chemical.len().try_into()?,
        };
        let mode = match mode {
            Mode::Gradient => 0,
            Mode::Refresh => 1,
            Mode::Final => 2,
        };
        // SAFETY: input and output dimensions are checked above. Both
        // directions are copied through the owner's page-locked buffer.
        checked(|err| unsafe {
            ad_gpu_eval(
                self.ctx.as_ptr(),
                state.sites.as_ptr(),
                state.scale,
                state.fractions.as_ptr(),
                &aux,
                mode,
                if self.mixed { 1e-5 } else { super::DAMPING },
                result.gradient.as_mut_ptr(),
                &mut result.f,
                result
                    .inverse_gradient
                    .as_mut()
                    .map_or(std::ptr::null_mut(), Vec::as_mut_ptr),
                err,
            )
        })?;
        result.f += extra.cost;
        Ok(result)
    }
    fn solve(&mut self, b: &mut [f64]) -> Result<()> {
        ensure!(
            b.len() == self.dims.p as usize,
            "CUDA vector dimension mismatch"
        );
        // SAFETY: exactly p entries in the unique mutable slice.
        checked(|err| unsafe { ad_gpu_solve(self.ctx.as_ptr(), b.as_mut_ptr(), err) })
    }
    fn normal(&mut self) -> Result<DMatrix<f64>> {
        let n = self.dims.p as usize;
        let mut h = DMatrix::zeros(n, n);
        // SAFETY: the destination is n by n, column major. The C owner holds the packed lower triangle.
        checked(|err| unsafe { ad_gpu_final(self.ctx.as_ptr(), h.as_mut_ptr(), err) })?;
        Ok(h)
    }
    fn stats(&self) -> Value {
        let mut s = std::mem::MaybeUninit::uninit();
        // SAFETY: ad_gpu_stats writes a complete POD instance.
        let (p, name) = unsafe {
            ad_gpu_stats(self.ctx.as_ptr(), s.as_mut_ptr());
            let p = s.assume_init();
            let name = CStr::from_ptr(p.name.as_ptr())
                .to_string_lossy()
                .into_owned();
            (p, name)
        };
        json!({"device":name,"device_index":p.device,"compute_capability":format!("{}.{}",p.major,p.minor),
                "setup_ms":self.setup_ms,"forward_ms":p.scatter_ms,"derivatives_ms":p.adjoint_ms,
                "normal_ms":p.gram_ms,"solve_ms":p.solve_ms,"iteration_memcpy_ms":p.transfer_ms,
                "setup_h2d_bytes":p.setup_bytes,"iteration_h2d_bytes":p.upload_bytes,"iteration_d2h_bytes":p.download_bytes,
                "final_matrix_d2h_bytes":p.final_bytes,"final_matrix_in_last_wait":true,"device_buffer_bytes":p.allocated,
                "evaluations":p.evaluations,"solves":p.solves,"stream_waits":p.waits,
                "solvent_derivative_columns":self.dims.mask_n,"onsite_derivative_columns":self.dims.raw,"chemical_rows":self.dims.restraints,
                "jacobian_transfer_bytes":0,"prefetched_solves":p.evaluations.saturating_sub(1),"extra_solves":p.solves.saturating_sub(p.evaluations.saturating_sub(1)),"plan_reused":self.reused&&self.rebound.is_empty(),
                "buffers_reused":self.reused,"refreshed_tables":self.rebound,"precision_switched":self.changed_precision,"preconditioner_product":if self.mixed{"FP32"}else{"FP64"},"arithmetic":"FP64","blas":"cuBLAS + cuSOLVER"})
    }
}

// An MCP or TUI session owns at most one device plan on its current thread.
// Keep the reciprocal grid, radial functions and incidence graph resident.
// Table contents may change independently of the graph in a model search.
// A different site layout invalidates the compact upload map.
struct Session {
    gpu: Gpu,
    points: Vec<Point>,
    forms: Vec<[f64; 2]>,
    fixed: Vec<[f64; 2]>,
    mask: Vec<super::mask::Entry>,
    parts: Vec<Component>,
    groups: Vec<Group>,
    sites: Vec<Site>,
}
impl Session {
    fn compatible(&self, p: &Plan, sites: &[Site]) -> bool {
        let d = &self.gpu.dims;
        d.centric == i32::from(p.centric)
            && d.sym == p.nsym as i32
            && d.elem == p.nelem as i32
            && d.atoms == p.active.len() as i32
            && d.nd == p.fractions.len() as i32
            && d.raw == p.links.as_ref().map_or(0, |m| m.inputs.len() as i32)
            && d.restraints == p.restraints.n as i32
            && d.p == p.p() as i32
            && d.scale_col == p.scale_col
            && d.domain_col == p.domain_col
            && d.adjust == p.correction.col
            && d.law == p.correction.mode
            && d.mask_col == p.mask.col
            && d.mask_n == p.mask.n as i32
            && self.mask == p.mask.table
            && self.points == p.points
            && self.forms == p.forms
            && self.fixed.len() == p.fixed.len()
            && self.sites.iter().zip(sites).all(|(a, b)| {
                (a.upload, a.pos, a.mask, a.order, a.adp, a.iso, a.occupancy)
                    == (b.upload, b.pos, b.mask, b.order, b.adp, b.iso, b.occupancy)
            })
            && self.parts == p.components
            && self.groups.len() == p.groups.len()
            && self
                .groups
                .iter()
                .zip(&p.groups)
                .all(|(a, b)| (a.start, a.end) == (b.start, b.end))
    }
}
thread_local! {
    static SESSION:std::cell::RefCell<Option<Session>>=const{std::cell::RefCell::new(None)};
}
pub(super) fn fit(
    plan: &Plan,
    mode: &str,
    persistent: bool,
    start: Instant,
    timeout: std::time::Duration,
) -> Result<super::Fit> {
    let mixed = mode == "cuda-mixed";
    let mut old = if persistent {
        SESSION.with(|slot| slot.take())
    } else {
        None
    };
    let sites = if persistent {
        plan.active
            .iter()
            .map(|&i| plan.sites[i])
            .collect::<Vec<_>>()
    } else {
        vec![]
    };
    let mut gpu = if old.as_ref().is_some_and(|s| s.compatible(plan, &sites)) {
        let restart = Instant::now();
        let session = old.as_ref().unwrap();
        let g = &session.gpu;
        let mut changes = Vec::new();
        let mut groups = std::ptr::null();
        let mut atoms = std::ptr::null();
        let mut fixed = std::ptr::null();
        if session.groups != plan.groups {
            changes.push("groups");
            groups = plan.groups.as_ptr()
        }
        if session.sites != sites {
            changes.push("sites");
            atoms = sites.as_ptr()
        }
        if session.fixed != plan.fixed {
            changes.push("fixed");
            fixed = plan.fixed.as_ptr()
        }
        // SAFETY: shape and storage layout were verified above. All non-null
        // arrays are copied to owned, pinned storage before reset returns.
        checked(|e| unsafe {
            ad_gpu_reset(g.ctx.as_ptr(), i32::from(mixed), groups, atoms, fixed, e)
        })?;
        let mut g = old.take().unwrap().gpu;
        g.changed_precision = g.mixed != mixed;
        g.mixed = mixed;
        g.rebound = changes;
        g.reused = true;
        g.setup_ms = restart.elapsed().as_secs_f64() * 1000.;
        g
    } else {
        drop(old);
        Gpu::new(plan, mixed)?
    };
    let fit = super::optimize(plan, &mut gpu, start, timeout)?;
    if persistent
        && fit.statistics["operators"]["device_buffer_bytes"]
            .as_u64()
            .unwrap_or(u64::MAX)
            <= 256 * 1024 * 1024
    {
        SESSION.with(|slot| {
            slot.replace(Some(Session {
                gpu,
                points: plan.points.clone(),
                forms: plan.forms.clone(),
                fixed: plan.fixed.clone(),
                mask: plan.mask.table.clone(),
                parts: plan.components.clone(),
                groups: plan.groups.clone(),
                sites,
            }))
        });
    }
    Ok(fit)
}
