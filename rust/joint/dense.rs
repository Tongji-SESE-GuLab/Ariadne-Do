//! Linear algebra for the joint least-squares problem. The trial matrix is
//! positive definite after a relative diagonal shift. For inference, build a
//! fresh, undamped double precision matrix at the actual accepted parameters.
#[cfg(not(any(target_os = "macos", feature = "blas")))]
use anyhow::Context;
use anyhow::{Result, ensure};
use nalgebra::DMatrix;

#[cfg(any(target_os = "macos", feature = "blas"))]
mod fast {
    use std::ffi::{c_char, c_int};
    // BLAS & LAPACK LP64, column-major. J is stored as a column-major J^T.
    #[cfg_attr(target_os = "macos", link(name = "Accelerate", kind = "framework"))]
    #[cfg_attr(not(target_os = "macos"), link(name = "openblas"))]
    unsafe extern "C" {
        pub fn ssyrk_(
            uplo: *const c_char,
            trans: *const c_char,
            n: *const c_int,
            k: *const c_int,
            alpha: *const f32,
            a: *const f32,
            lda: *const c_int,
            beta: *const f32,
            c: *mut f32,
            ldc: *const c_int,
        );
        pub fn dsyrk_(
            uplo: *const c_char,
            trans: *const c_char,
            n: *const c_int,
            k: *const c_int,
            alpha: *const f64,
            a: *const f64,
            lda: *const c_int,
            beta: *const f64,
            c: *mut f64,
            ldc: *const c_int,
        );
        pub fn dpotrf_(
            uplo: *const c_char,
            n: *const c_int,
            a: *mut f64,
            lda: *const c_int,
            info: *mut c_int,
        );
        pub fn dpotri_(
            uplo: *const c_char,
            n: *const c_int,
            a: *mut f64,
            lda: *const c_int,
            info: *mut c_int,
        );
        pub fn dgelqf_(
            m: *const c_int,
            n: *const c_int,
            a: *mut f64,
            lda: *const c_int,
            tau: *mut f64,
            work: *mut f64,
            lwork: *const c_int,
            info: *mut c_int,
        );
        pub fn dgesvd_(
            jobu: *const c_char,
            jobvt: *const c_char,
            m: *const c_int,
            n: *const c_int,
            a: *mut f64,
            lda: *const c_int,
            s: *mut f64,
            u: *mut f64,
            ldu: *const c_int,
            vt: *mut f64,
            ldvt: *const c_int,
            work: *mut f64,
            lwork: *const c_int,
            info: *mut c_int,
        );
        pub fn dpotrs_(
            uplo: *const c_char,
            n: *const c_int,
            nrhs: *const c_int,
            a: *const f64,
            lda: *const c_int,
            b: *mut f64,
            ldb: *const c_int,
            info: *mut c_int,
        );
        pub fn dsyevd_(
            job: *const c_char,
            uplo: *const c_char,
            n: *const c_int,
            a: *mut f64,
            lda: *const c_int,
            w: *mut f64,
            work: *mut f64,
            lwork: *const c_int,
            iwork: *mut c_int,
            liwork: *const c_int,
            info: *mut c_int,
        );
    }
}

pub fn gram(jt: &[f64], p: usize, n: usize) -> DMatrix<f64> {
    assert_eq!(jt.len(), n * p);
    if p == 0 {
        return DMatrix::zeros(0, 0);
    }
    #[cfg(any(target_os = "macos", feature = "blas"))]
    {
        let mut h = DMatrix::zeros(p, p);
        let size = p as i32;
        // SAFETY: input is p by n and output is p by p, owned and disjoint.
        unsafe {
            fast::dsyrk_(
                c"L".as_ptr(),
                c"N".as_ptr(),
                &size,
                &(n as i32),
                &1.,
                jt.as_ptr(),
                &size,
                &0.,
                h.as_mut_ptr(),
                &size,
            )
        }
        for k in 0..p {
            for i in 0..k {
                h[(i, k)] = h[(k, i)];
            }
        }
        h
    }
    #[cfg(not(any(target_os = "macos", feature = "blas")))]
    {
        let j = nalgebra::DMatrixView::from_slice(jt, p, n);
        j * j.transpose()
    }
}

/// Lower precision product only for the trial metric. Retain the full
/// precision gradient and recompute the complete final matrix in f64.
pub fn metric32(jt: &[f32], p: usize, n: usize) -> DMatrix<f64> {
    assert_eq!(jt.len(), n * p);
    if p == 0 {
        return DMatrix::zeros(0, 0);
    }
    #[cfg(any(target_os = "macos", feature = "blas"))]
    let h = {
        let mut h = DMatrix::zeros(p, p);
        let size = p as i32;
        // SAFETY: input is p by n and output is a separate p by p buffer.
        unsafe {
            fast::ssyrk_(
                c"L".as_ptr(),
                c"N".as_ptr(),
                &size,
                &(n as i32),
                &1.,
                jt.as_ptr(),
                &size,
                &0.,
                h.as_mut_ptr(),
                &size,
            )
        }
        h
    };
    #[cfg(not(any(target_os = "macos", feature = "blas")))]
    let h = {
        let j = nalgebra::DMatrixView::from_slice(jt, p, n);
        j * j.transpose()
    };
    h.cast::<f64>()
}

pub struct Factor {
    #[cfg(any(target_os = "macos", feature = "blas"))]
    l: DMatrix<f64>,
    #[cfg(not(any(target_os = "macos", feature = "blas")))]
    l: nalgebra::linalg::Cholesky<f64, nalgebra::Dyn>,
}
impl Factor {
    pub fn build(mut a: DMatrix<f64>, damping: f64) -> Result<Self> {
        let p = a.nrows();
        assert_eq!(p, a.ncols());
        for i in 0..p {
            a[(i, i)] += damping * a[(i, i)].max(1.);
        }
        #[cfg(any(target_os = "macos", feature = "blas"))]
        {
            let mut info = 0;
            let n = p as i32;
            // SAFETY: a owns n*n doubles. Factorization only overwrites its lower half.
            unsafe { fast::dpotrf_(c"L".as_ptr(), &n, a.as_mut_ptr(), &n, &mut info) }
            ensure!(info == 0, "normal matrix Cholesky failed at {info}");
            Ok(Self { l: a })
        }
        #[cfg(not(any(target_os = "macos", feature = "blas")))]
        {
            Ok(Self {
                l: a.cholesky().context("normal matrix Cholesky failed")?,
            })
        }
    }
    pub fn solve(&self, b: &mut [f64]) -> Result<()> {
        #[cfg(any(target_os = "macos", feature = "blas"))]
        {
            assert_eq!(self.l.nrows(), b.len());
            let mut info = 0;
            let n = b.len() as i32;
            // SAFETY: L is the n by n lower factor above, b has exactly n entries.
            unsafe {
                fast::dpotrs_(
                    c"L".as_ptr(),
                    &n,
                    &1,
                    self.l.as_ptr(),
                    &n,
                    b.as_mut_ptr(),
                    &n,
                    &mut info,
                )
            }
            ensure!(info == 0, "normal matrix solve failed at {info}");
        }
        #[cfg(not(any(target_os = "macos", feature = "blas")))]
        {
            self.l
                .solve_mut(&mut nalgebra::DVectorViewMut::from_slice(b, b.len()));
        }
        Ok(())
    }
}

fn eigen(h: DMatrix<f64>) -> Result<(Vec<f64>, DMatrix<f64>)> {
    #[cfg(any(target_os = "macos", feature = "blas"))]
    {
        let mut a = h;
        let n = a.nrows() as i32;
        let mut w = vec![0.; n as usize];
        let lwork = 1 + 6 * n + 2 * n * n;
        let liwork = 3 + 5 * n;
        let mut work = vec![0.; lwork as usize];
        let mut iwork = vec![0; liwork as usize];
        let mut info = 0;
        // SAFETY: workspace follows the DSYEVD requirements for all vectors.
        unsafe {
            fast::dsyevd_(
                c"V".as_ptr(),
                c"L".as_ptr(),
                &n,
                a.as_mut_ptr(),
                &n,
                w.as_mut_ptr(),
                work.as_mut_ptr(),
                &lwork,
                iwork.as_mut_ptr(),
                &liwork,
                &mut info,
            )
        }
        ensure!(info == 0, "normal eigensolver failed at {info}");
        w.reverse();
        for j in 0..(n as usize / 2) {
            a.swap_columns(j, n as usize - j - 1)
        }
        Ok((w, a))
    }
    #[cfg(not(any(target_os = "macos", feature = "blas")))]
    {
        let decomp = h.symmetric_eigen();
        let mut order = (0..decomp.eigenvalues.len()).collect::<Vec<_>>();
        order.sort_by(|&i, &j| decomp.eigenvalues[j].total_cmp(&decomp.eigenvalues[i]));
        Ok((
            order.iter().map(|&j| decomp.eigenvalues[j]).collect(),
            decomp.eigenvectors.select_columns(order),
        ))
    }
}

/// J is stored transposed. In-place LQ of Jᵀ is QR of J, so only a
/// p-by-p triangular matrix needs a direct SVD even when n is very large.
/// Zero padding supplies the full null basis when n<p.
fn direct(j: Vec<f64>, n: usize, p: usize) -> Result<(Vec<f64>, DMatrix<f64>)> {
    ensure!(j.len() == n * p, "invalid Jacobian layout");
    #[cfg(any(target_os = "macos", feature = "blas"))]
    {
        let len = p.min(n);
        if len == 0 {
            return Ok((vec![0.; p], DMatrix::identity(p, p)));
        }
        let m = i32::try_from(p)?;
        let width = i32::try_from(n)?;
        let mut j = j;
        let mut tau = vec![0.; len];
        let mut info = 0;
        let mut work = vec![0.; p * 96];
        let lw = i32::try_from(work.len())?;
        // SAFETY: j has p rows and n columns, tau has min(p,n)
        // elements, and both LAPACK workspaces exceed their documented
        // minima (p and 5p respectively). All buffers are disjoint.
        unsafe {
            fast::dgelqf_(
                &m,
                &width,
                j.as_mut_ptr(),
                &m,
                tau.as_mut_ptr(),
                work.as_mut_ptr(),
                &lw,
                &mut info,
            )
        }
        ensure!(info == 0, "Jacobian orthogonal reduction failed at {info}");
        j.resize(p * p, 0.);
        for col in 0..len {
            j[col * p..col * p + col].fill(0.)
        }
        let mut s = vec![0.; p];
        let mut u = DMatrix::zeros(p, p);
        let mut unused = 0.;
        // SAFETY: square L, all p left vectors, unused right vectors.
        unsafe {
            fast::dgesvd_(
                c"A".as_ptr(),
                c"N".as_ptr(),
                &m,
                &m,
                j.as_mut_ptr(),
                &m,
                s.as_mut_ptr(),
                u.as_mut_ptr(),
                &m,
                &mut unused,
                &1,
                work.as_mut_ptr(),
                &lw,
                &mut info,
            )
        }
        ensure!(
            info == 0,
            "Jacobian singular-value decomposition failed at {info}"
        );
        Ok((s, u))
    }
    #[cfg(not(any(target_os = "macos", feature = "blas")))]
    {
        let mut a = DMatrix::zeros(n.max(p), p);
        a.rows_mut(0, n)
            .copy_from(&nalgebra::DMatrixView::from_slice(&j, p, n).transpose());
        let svd = a.qr().r().svd(false, true);
        Ok((
            svd.singular_values.as_slice().to_vec(),
            svd.v_t.context("missing SVD basis")?.transpose(),
        ))
    }
}

#[cfg(any(target_os = "macos", feature = "blas"))]
enum RankCheck {
    Full(Spectrum),
    Sensitive,
}
fn sensitive(w: &[f64], hi: f64, lo: f64, rcond: f64) -> bool {
    lo <= hi * 1e-9
        || w.iter()
            .any(|e| (*e - hi * rcond * rcond).abs() < 1e-11 * hi)
}

/// An undamped, well-conditioned full-rank normal matrix needs its
/// eigenvalues for reporting, but its inverse needs no eigenvectors.
/// Never use this route to infer rank near a singularity.
#[cfg(any(target_os = "macos", feature = "blas"))]
fn full_spectrum(h: &DMatrix<f64>, rcond: f64) -> Option<RankCheck> {
    let p = h.nrows();
    if p < 96 {
        return None;
    }
    let n = i32::try_from(p).ok()?;
    let mut a = h.clone();
    let mut w = vec![0.; p];
    let mut work = vec![0.; p * 96];
    let lw = i32::try_from(work.len()).ok()?;
    let mut iw = 0;
    let mut info = 0;
    // SAFETY: DSYEVD with JOBZ=N needs a single integer and 2*n+1
    // doubles of workspace. The input is square, owned and column-major.
    unsafe {
        fast::dsyevd_(
            c"N".as_ptr(),
            c"L".as_ptr(),
            &n,
            a.as_mut_ptr(),
            &n,
            w.as_mut_ptr(),
            work.as_mut_ptr(),
            &lw,
            &mut iw,
            &1,
            &mut info,
        )
    }
    if info != 0 || !w.iter().all(|v| v.is_finite()) || sensitive(&w, w[p - 1], w[0], rcond) {
        return Some(RankCheck::Sensitive);
    }
    // An intentional cutoff inside a well-resolved spectrum needs eigenvectors.
    if w[0] <= w[p - 1] * rcond * rcond {
        return None;
    }
    a.copy_from(h);
    // SAFETY: DPOTRF and DPOTRI use the same owned lower triangle,
    // with no regularisation, copying the other half only after success.
    unsafe {
        fast::dpotrf_(c"L".as_ptr(), &n, a.as_mut_ptr(), &n, &mut info);
        if info != 0 {
            return None;
        }
        fast::dpotri_(c"L".as_ptr(), &n, a.as_mut_ptr(), &n, &mut info);
    }
    if info != 0 {
        return None;
    }
    for col in 0..p {
        for row in 0..col {
            a[(row, col)] = a[(col, row)]
        }
    }
    if !a.iter().all(|v| v.is_finite()) {
        return None;
    }
    Some(RankCheck::Full(Spectrum {
        s: w.into_iter().rev().map(f64::sqrt).collect(),
        rank: p,
        nullspace: Vec::new(),
        pseudo: a,
        method: "eigenvalues_cholesky_inverse",
    }))
}

pub struct Spectrum {
    pub s: Vec<f64>,
    pub rank: usize,
    pub nullspace: Vec<Vec<f64>>,
    pub pseudo: DMatrix<f64>,
    pub method: &'static str,
}
pub fn spectrum(
    h: DMatrix<f64>,
    n: usize,
    rcond: f64,
    jacobian: impl FnOnce() -> Result<Vec<f64>>,
) -> Result<Spectrum> {
    let p = h.nrows();
    ensure!(
        p == h.ncols() && h.iter().all(|x| x.is_finite()),
        "invalid normal matrix"
    );
    if p == 0 {
        return Ok(Spectrum {
            s: vec![],
            rank: 0,
            nullspace: vec![],
            pseudo: h,
            method: "fixed",
        });
    }
    let reduced = n < p;
    #[cfg(any(target_os = "macos", feature = "blas"))]
    let reduced = if reduced {
        true
    } else {
        match full_spectrum(&h, rcond) {
            Some(RankCheck::Full(answer)) => return Ok(answer),
            Some(RankCheck::Sensitive) => true,
            None => false,
        }
    };
    // Squaring a condition number obscures small singular values. Rebuild J
    // directly once a sensitive spectrum or an underdetermined system is known.
    let resolved = if reduced {
        None
    } else {
        let (w, v) = eigen(h)?;
        (!sensitive(&w, w[0], w[p - 1], rcond)).then_some((w, v))
    };
    let (s, v, method) = if let Some((w, v)) = resolved {
        (w.into_iter().map(f64::sqrt).collect(), v, "symmetric_eigen")
    } else {
        let (s, v) = direct(jacobian()?, n, p)?;
        (s, v, "direct_qr_svd")
    };
    ensure!(s.iter().all(|x| x.is_finite()), "nonfinite singular values");
    let rank = s.iter().take_while(|&&x| x > rcond * s[0]).count().min(n);
    let nullspace = (rank..p).map(|i| v.column(i).as_slice().to_vec()).collect();
    let mut scaled = v.columns(0, rank).into_owned();
    for (j, &sv) in s[..rank].iter().enumerate() {
        scaled.column_mut(j).scale_mut(1. / sv);
    }
    let pseudo = if rank == 0 {
        DMatrix::zeros(p, p)
    } else {
        gram(scaled.as_slice(), p, rank)
    };
    ensure!(
        pseudo.iter().all(|x| x.is_finite()),
        "nonfinite parameter covariance"
    );
    Ok(Spectrum {
        s,
        rank,
        nullspace,
        pseudo,
        method,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn independent_rank_spectrum_and_inverse() {
        // A tridiagonal Toeplitz SPD matrix has exact analytic eigenvalues.
        let p = 128;
        let mut a = DMatrix::identity(p, p) * 3.;
        for k in 1..p {
            a[(k - 1, k)] = 1.;
            a[(k, k - 1)] = 1.;
        }
        let spec = spectrum(a.clone(), p * 2, 1e-9, || panic!("full rank")).unwrap();
        assert_eq!(spec.rank, p);
        assert!(spec.nullspace.is_empty());
        assert!((a * spec.pseudo - DMatrix::identity(p, p)).amax() < 2e-13);
        for (j, &s) in spec.s.iter().enumerate() {
            let t = std::f64::consts::PI * ((j + 1) as f64) / ((p + 1) as f64);
            assert!((s * s - 3. - 2. * t.cos()).abs() < 1e-12)
        }
    }
    #[test]
    fn rank_cutoff_keeps_all_indeterminate_directions() {
        let p = 100;
        for (last, threshold, method) in [
            (0.25, 0.5, "symmetric_eigen"),
            (0.25, 0.25, "direct_qr_svd"),
            (0., 1e-9, "direct_qr_svd"),
        ] {
            let mut j = DMatrix::identity(p, p);
            j[(p - 1, p - 1)] = last;
            let spec = spectrum(&j * j.transpose(), p, threshold, || {
                Ok(j.as_slice().to_vec())
            })
            .unwrap();
            assert_eq!(spec.rank, p - 1);
            assert_eq!(spec.method, method);
            assert_eq!(spec.nullspace.len(), 1);
            assert!((spec.nullspace[0][p - 1].abs() - 1.).abs() < 1e-14);
            assert_eq!(spec.pseudo[(p - 1, p - 1)], 0.);
        }
    }
    #[test]
    fn tall_wide_and_duplicate_jacobians() {
        for (p, n) in [(9, 1024), (14, 7), (5, 5), (4, 0)] {
            let j = DMatrix::from_fn(p, n, |k, i| (((1 + i) * (k % (p - 1) + 1)) as f64).sin());
            let (s, v) = direct(j.as_slice().to_vec(), n, p).unwrap();
            assert_eq!(s.len(), p);
            let d = DMatrix::from_diagonal(&nalgebra::DVector::from_iterator(
                p,
                s.iter().map(|v| v * v),
            ));
            let gram = &j * j.transpose();
            assert!((&v * d * v.transpose() - gram).amax() < 2e-11);
            assert!((v.transpose() * v - DMatrix::identity(p, p)).amax() < 1e-11);
            assert!(s.last().unwrap().abs() < 1e-10);
        }
    }
}
