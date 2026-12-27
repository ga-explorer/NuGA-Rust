//! Port of `nuga/kernels/linalg.py`.
use super::determinants::{frexp, ldexp};
use crate::error::{value_err, Result};
use crate::mat::{self, Mat, Vector};
use crate::rng::Rng;
use crate::tolerances::MACHINE_EPSILON;

pub use super::schur::{block_sizes as elementary_block_sizes, order_real_schur, real_schur};

/// One invariant plane of a skew matrix: orthonormal (u1, u2) and angle w > 0.
#[derive(Debug, Clone)]
pub struct SkewPlane {
    pub u1: Vector,
    pub u2: Vector,
    pub w: f64,
}

pub fn enforce_skew_symmetry(a: &Mat) -> Mat {
    (a - a.transpose()) * 0.5
}

const PADE_13: [f64; 14] = [
    1.0, 1.0 / 2.0, 3.0 / 25.0, 11.0 / 600.0, 11.0 / 5520.0, 3.0 / 18400.0, 1.0 / 96600.0, 1.0 / 1932000.0, 1.0 / 48944000.0, 1.0 / 1585785600.0,
    1.0 / 67395888000.0, 1.0 / 3953892096000.0, 1.0 / 355850288640000.0, 1.0 / 64764752532480000.0,
];
/// `exp(A)` by scaling, the Padé approximation of degree 13 and squaring.
///
/// It scales to the 1-norm 2 or less. [`mat::expm`] scales less and can lose three digits for norms between 3 and 20.
pub fn matrix_exponential(a: &Mat) -> Result<Mat> {
    let size = mat::l1_norm(a);
    if !size.is_finite() || !mat::all_finite(a) {
        return value_err("The matrix must be finite.");
    }
    let squarings = (frexp(size).1 - 1).max(0);
    let (x, one) = (a.map(|v| ldexp(v, -squarings)), mat::eye(a.nrows()));
    let square = &x * &x;
    let (mut even, mut odd) = (&one * PADE_13[12], &one * PADE_13[13]);
    for k in (0..=10).rev().step_by(2) {
        even = even * &square + &one * PADE_13[k];
        odd = odd * &square + &one * PADE_13[k + 1];
    }
    let odd = &x * odd;
    // This form of (V - U)⁻¹ (V + U) has smaller rounding errors, because the matrix of the system is near the identity.
    let mut result = one + mat::solve(&(even - &odd), &odd)? * 2.0;
    for _ in 0..squarings {
        result = &result * &result;
    }
    Ok(result)
}

/// The eigenvalues of a square matrix, as pairs of the real and the imaginary part.
pub fn eigenvalues(a: &Mat) -> Result<Vec<(f64, f64)>> {
    let t = real_schur(a)?.0;
    let (mut values, mut i) = (Vec::with_capacity(a.nrows()), 0);
    for size in elementary_block_sizes(&t) {
        if size == 1 {
            values.push((t[(i, i)], 0.0));
        } else {
            let im = t[(i, i + 1)].abs().sqrt() * t[(i + 1, i)].abs().sqrt();
            values.extend([(t[(i, i)], im), (t[(i + 1, i + 1)], -im)]);
        }
        i += size;
    }
    Ok(values)
}

pub fn skew_planes(skew: &Mat, frame: Option<&Mat>) -> Result<Vec<SkewPlane>> {
    let m = skew.nrows();
    let mut planes = Vec::new();
    if m < 2 {
        return Ok(planes);
    }
    let k = enforce_skew_symmetry(skew);
    let scale = mat::fro(&k);
    if !scale.is_finite() {
        return value_err("Matrix contains NaN or infinity.");
    }
    if scale == 0.0 {
        return Ok(planes);
    }
    let block_tol = 64.0 * MACHINE_EPSILON * scale;
    let (t, q) = if m == 2 { (k.clone(), mat::eye(2)) } else { real_schur(&k)? };
    let mut i = 0;
    while i < m {
        if i + 1 < m && t[(i + 1, i)].abs() > block_tol {
            let mut w = 0.5 * (t[(i, i + 1)] - t[(i + 1, i)]);
            let mut u1 = q.column(i).into_owned();
            let mut u2 = q.column(i + 1).into_owned();
            if let Some(f) = frame {
                u1 = f * u1;
                u2 = f * u2;
            }
            if w < 0.0 {
                std::mem::swap(&mut u1, &mut u2);
                w = -w;
            }
            if w > block_tol {
                planes.push(SkewPlane { u1, u2, w });
            }
            i += 2;
        } else {
            i += 1;
        }
    }
    Ok(planes)
}

pub fn exp_matrix_from_skew_planes(planes: &[SkewPlane], n: usize) -> Mat {
    let mut result = mat::eye(n);
    for p in planes {
        let sine = p.w.sin();
        let hs = (0.5 * p.w).sin();
        let damping = -2.0 * hs * hs;
        let ab = mat::outer(&p.u1, &p.u2);
        let ba = mat::outer(&p.u2, &p.u1);
        let aa = mat::outer(&p.u1, &p.u1);
        let bb = mat::outer(&p.u2, &p.u2);
        result += (ab - ba) * sine + (aa + bb) * damping;
    }
    result
}

pub fn exp_of_skew_symmetric(a: &Mat) -> Result<Mat> {
    let k = enforce_skew_symmetry(a);
    Ok(exp_matrix_from_skew_planes(&skew_planes(&k, None)?, k.nrows()))
}

pub use super::orthogonal::log_of_orthogonal;

pub fn symmetric_pseudo_inverse(g: &Mat, rank_tolerance: f64) -> Mat {
    let g = (g + g.transpose()) * 0.5;
    if g.is_empty() {
        return g;
    }
    let (w, v) = mat::eigh(&g);
    let wmax = w.iter().fold(0.0f64, |a, x| a.max(x.abs()));
    let cut = rank_tolerance * 1.0f64.max(wmax);
    let inv: Vector = Vector::from_iterator(w.len(), w.iter().map(|&x| if x.abs() > cut { 1.0 / if x == 0.0 { 1.0 } else { x } } else { 0.0 }));
    let out = mat::scale_cols(&v, &inv) * v.transpose();
    (&out + out.transpose()) * 0.5
}

pub fn null_space_basis(a: &Mat, rank_tolerance: f64) -> Mat {
    let n = a.ncols();
    if a.is_empty() {
        return mat::eye(n);
    }
    let svd = mat::svd_full(a);
    let s0 = svd.s.first().copied().unwrap_or(0.0);
    let cut = rank_tolerance * 1.0f64.max(s0);
    let rank = svd.s.iter().filter(|&&x| x > cut).count();
    svd.vt.rows(rank, n - rank).transpose()
}

pub fn orthonormal_frame(a: &Mat, rank_tolerance: Option<f64>) -> Mat {
    if a.ncols() == 0 {
        return a.clone();
    }
    let svd = mat::svd_thin(a);
    let tol = rank_tolerance.unwrap_or(MACHINE_EPSILON * a.nrows().max(a.ncols()) as f64);
    let s0 = svd.s.first().copied().unwrap_or(0.0);
    let rank = svd.s.iter().filter(|&&x| x > tol * s0).count();
    svd.u.columns(0, rank).into_owned()
}

/// Newton refinement of a Procrustes solution for frames with small residuals.
///
/// The SVD of the cross-covariance `B Aᵀ` loses accuracy in proportion to the square of the condition number of the
/// frame. A Newton step uses only the residual `E = B - R A` and removes that error: with `A = P Σ Kᵀ` the correction is
/// `exp(Ω) R`, where in the basis `R P` the skew matrix Ω has the entries `(F_ij σ_j - σ_i F_ji) / (σ_i² + σ_j²)` with
/// `F = (R P)ᵀ E K`. Frames with large residuals are returned unchanged.
fn refine_frame_isometry(isometry: Mat, frame_a: &Mat, frame_b: &Mat) -> Mat {
    let n = frame_a.nrows();
    if frame_a.ncols() == 0 {
        return isometry;
    }
    let svd = mat::svd_full(frame_a);
    let s0 = svd.s.first().copied().unwrap_or(0.0);
    let rank = svd.s.iter().filter(|&&x| x > 1e-12 * s0).count();
    if rank == 0 {
        return isometry;
    }
    let p = &svd.u;
    let sigma: Vec<f64> = (0..n).map(|i| if i < rank { svd.s[i] } else { 0.0 }).collect();
    let k = svd.vt.rows(0, rank).transpose();
    let mut result = isometry;
    for _ in 0..2 {
        let basis = &result * p;
        let mut f = Mat::zeros(n, n);
        f.columns_mut(0, rank).copy_from(&(basis.transpose() * ((frame_b - &result * frame_a) * &k)));
        // Valid only while the residual is small against the length of the frame in each direction.
        if !(0..rank).all(|j| f.column(j).norm() <= 1e-3 * sigma[j]) {
            return result;
        }
        let omega = Mat::from_fn(n, n, |i, j| {
            let total = sigma[i] * sigma[i] + sigma[j] * sigma[j];
            if total > 0.0 {
                (f[(i, j)] * sigma[j] - f[(j, i)] * sigma[i]) / total
            } else {
                0.0
            }
        });
        if !mat::all_finite(&omega) {
            return result;
        }
        let updated = (&basis + &basis * (&omega + &omega * &omega * 0.5)) * p.transpose();
        // One step back to the nearest orthogonal matrix.
        result = &updated + &updated * (mat::eye(n) - updated.transpose() * &updated) * 0.5;
        if mat::max_abs(&omega) <= 1e-9 {
            break;
        }
    }
    result
}

/// One step of inverse iteration, `v ← (AᵀA)⁻¹ v`, for the last right singular vector of `a`.
///
/// The SVD finds this vector with an absolute error, which can hide its small components if the columns of A have very
/// different lengths. The triangular solves with `A = QR` keep them.
pub fn refine_smallest_singular_vector(a: &Mat, v: &Vector) -> Vector {
    let k = a.ncols();
    if a.nrows() < k {
        return v.clone();
    }
    let (_, r) = mat::qr(a);
    if (0..k).any(|i| r[(i, i)] == 0.0) {
        return v.clone();
    }
    let x = r.transpose().solve_lower_triangular(v).and_then(|y| r.solve_upper_triangular(&y));
    let Some(mut x) = x else { return v.clone() };
    let mut norm = x.norm();
    if !(norm > 0.0) || !norm.is_finite() {
        let m = mat::vmax_abs(&x);
        if !(m > 0.0) || !m.is_finite() {
            return v.clone();
        }
        x /= m;
        norm = x.norm();
    }
    x / norm
}

/// Orthogonal `R` minimising `||R A - B||_F` (orthogonal Procrustes).
pub fn optimal_euclidean_frame_isometry(frame_a: &Mat, frame_b: &Mat) -> Mat {
    let svd = mat::svd_full(&(frame_b * frame_a.transpose()));
    refine_frame_isometry(&svd.u * &svd.vt, frame_a, frame_b)
}

/// Rotation `R` in SO(n) minimising `||R A - B||_F` (Kabsch).
pub fn optimal_euclidean_frame_rotation(frame_a: &Mat, frame_b: &Mat) -> Mat {
    let mut svd = mat::svd_full(&(frame_b * frame_a.transpose()));
    let r = &svd.u * &svd.vt;
    if mat::det(&r) < 0.0 {
        // Not the unconstrained minimum, so the refinement does not apply to it.
        let n = svd.u.ncols();
        svd.u.column_mut(n - 1).neg_mut();
        return &svd.u * &svd.vt;
    }
    refine_frame_isometry(r, frame_a, frame_b)
}

/// `X` with `Xᵀ M F = I` in span(F), or `None` when the frame is not independent enough.
///
/// `F = Q R` gives `X = L R⁻ᵀ` with `L = Q (QᵀMQ)⁻¹`, which `inverse_gram_product` computes (`L = Q` for M = I). The Gram
/// matrix of F itself would square its condition number.
pub fn reciprocal_frame(frame: &Mat, rank_tolerance: f64, inverse_gram_product: Option<&dyn Fn(&Mat) -> Option<Mat>>) -> Option<Mat> {
    let (n, k) = frame.shape();
    if k > n {
        return None;
    }
    if k == 0 {
        return Some(frame.clone());
    }
    let mut scaled = frame.clone();
    let mut exponents = Vec::with_capacity(k);
    for mut c in scaled.column_iter_mut() {
        let norm = c.norm();
        if !(norm > 0.0) || !norm.is_finite() {
            return None;
        }
        let e = frexp(norm).1;
        c.apply(|x| *x = ldexp(*x, -e));
        exponents.push(e);
    }
    let (q, r) = mat::qr(&scaled);
    if !(0..k).all(|i| r[(i, i)].abs() > rank_tolerance) {
        return None;
    }
    let left = match inverse_gram_product {
        None => q,
        Some(f) => f(&q)?,
    };
    // X Rᵀ = L, so R Xᵀ = Lᵀ.
    let mut x = r.solve_upper_triangular(&left.transpose())?.transpose();
    for (mut c, e) in x.column_iter_mut().zip(exponents) {
        c.apply(|x| *x = ldexp(*x, -e));
    }
    Some(x)
}

pub fn align_orthonormal_frame(source: &Mat, target: &Mat, zero_tolerance: f64) -> Result<(Mat, Mat)> {
    if source.shape() != target.shape() {
        return value_err("Frames must have the same shape.");
    }
    let n = source.nrows();
    if source.ncols() == 0 || mat::fro(&(target - source)) <= zero_tolerance * 1.0f64.max(mat::fro(source)) {
        return Ok((source.clone(), mat::eye(n)));
    }
    let s = optimal_euclidean_frame_isometry(source, target);
    Ok((&s * source, s))
}

pub fn random_skew_matrix(rng: &mut Rng, n: usize, lo: f64, hi: f64) -> Mat {
    let mut a = Mat::zeros(n, n);
    for i in 0..n {
        for j in (i + 1)..n {
            a[(i, j)] = rng.uniform(lo, hi);
        }
    }
    &a - a.transpose()
}

pub fn random_orthogonal_matrix(rng: &mut Rng, n: usize, k: Option<usize>) -> Mat {
    let k = k.unwrap_or(n);
    let z = Mat::from_fn(n, k, |_, _| 0.0).map(|_| rng.standard_normal());
    let (q, r) = mat::qr(&z);
    let d = Vector::from_iterator(q.ncols(), (0..q.ncols()).map(|i| {
        let x = r[(i, i)];
        if x == 0.0 {
            1.0
        } else {
            mat::sign(x)
        }
    }));
    mat::scale_cols(&q, &d)
}

pub fn random_vector(rng: &mut Rng, n: usize, scale: f64) -> Vector {
    loop {
        let v = Vector::from_iterator(n, (0..n).map(|_| rng.uniform(-1.0, 1.0)));
        let nv = v.norm();
        if nv != 0.0 {
            return v * (scale / nv);
        }
    }
}

pub fn principal_sine_noise_floor(space_dimensions: usize, angle_count: usize, large_basis_count: usize) -> f64 {
    8.0 * ((space_dimensions as f64).sqrt() + (angle_count as f64).sqrt()) * (large_basis_count as f64 + 1.0) * MACHINE_EPSILON
}

pub fn euclidean_principal_angles(qa: &Mat, qb: &Mat) -> Vec<f64> {
    let (small, large) = if qa.ncols() <= qb.ncols() { (qa, qb) } else { (qb, qa) };
    let k = small.ncols();
    if k == 0 {
        return vec![];
    }
    let n = small.nrows();
    let k_large = large.ncols();
    if k_large == 1 {
        let a = large.column(0);
        let b = small.column(0);
        let d = if a.dot(&b) >= 0.0 { b - a } else { b + a };
        return vec![2.0 * (1.0f64.min(d.norm() / 2.0)).asin()];
    }
    let c = large.transpose() * small;
    let s: Vec<f64> = mat::singular_values(&c).into_iter().map(|x| x.clamp(0.0, 1.0)).collect();
    let mut resid = small - large * &c;
    resid = &resid - large * (large.transpose() * &resid);
    let mut sin_vals: Vec<f64> = if resid.is_empty() { vec![] } else { mat::singular_values(&resid) };
    for x in sin_vals.iter_mut() {
        *x = x.clamp(0.0, 1.0);
    }
    sin_vals.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let noise = principal_sine_noise_floor(n, k, k_large);
    let mut angles = Vec::with_capacity(k);
    for i in 0..k {
        let si_ = s.get(i).copied().unwrap_or(0.0);
        if si_ * si_ < 0.5 {
            angles.push(si_.acos());
        } else {
            let mut si = sin_vals.get(i).copied().unwrap_or(0.0);
            if si <= noise {
                si = 0.0;
            }
            angles.push(si.asin());
        }
    }
    angles.sort_by(|a, b| a.partial_cmp(b).unwrap());
    angles
}

pub fn largest_principal_sine(qa: &Mat, qb: &Mat) -> f64 {
    if qa.ncols() == 1 && qb.ncols() == 1 {
        let a = qa.column(0);
        let b = qb.column(0);
        let dot = a.dot(&b);
        let d = if dot >= 0.0 { b - a } else { b + a };
        return 1.0f64.min(d.norm() * (0.5 * (1.0 + 1.0f64.min(dot.abs()))).sqrt());
    }
    let mut resid = qb - qa * (qa.transpose() * qb);
    resid = &resid - qa * (qa.transpose() * &resid);
    if resid.is_empty() {
        return 0.0;
    }
    let s1 = mat::norm2(&resid);
    let noise = principal_sine_noise_floor(qa.nrows(), qa.ncols().min(qb.ncols()), qa.ncols());
    if s1 <= noise {
        0.0
    } else {
        1.0f64.min(s1)
    }
}

pub fn optimal_euclidean_subspace_rotation(qa: &Mat, qb: &Mat) -> Mat {
    let n = qa.nrows();
    if qa.ncols() == 0 {
        return mat::eye(n);
    }
    let svd = mat::svd_thin(&(qa.transpose() * qb));
    let ua = qa * &svd.u;
    let vb = qb * svd.vt.transpose();
    let mut r = mat::eye(n);
    for j in 0..ua.ncols() {
        let a = ua.column(j).into_owned();
        let b = vb.column(j).into_owned();
        let c = a.dot(&b).clamp(-1.0, 1.0);
        let w = &b - &a * c;
        let sn = w.norm();
        if sn <= 1e-15 {
            continue;
        }
        let w = w / sn;
        r += (mat::outer(&a, &a) + mat::outer(&w, &w)) * (c - 1.0) + (mat::outer(&w, &a) - mat::outer(&a, &w)) * sn;
    }
    r
}

/// The rotation `R` that minimises `Σ wᵢ |R aᵢ - bᵢ|²`.
pub fn optimal_euclidean_frame_rotation_weighted(fa: &Mat, fb: &Mat, weights: Option<&Vector>) -> Mat {
    match weights {
        Some(w) => {
            let w = w.map(f64::sqrt);
            optimal_euclidean_frame_rotation(&mat::scale_cols(fa, &w), &mat::scale_cols(fb, &w))
        }
        None => optimal_euclidean_frame_rotation(fa, fb),
    }
}

/// The isometry `R` that minimises `Σ wᵢ |R aᵢ - bᵢ|²`.
pub fn optimal_euclidean_frame_isometry_weighted(fa: &Mat, fb: &Mat, weights: Option<&Vector>) -> Mat {
    match weights {
        Some(w) => {
            let w = w.map(f64::sqrt);
            optimal_euclidean_frame_isometry(&mat::scale_cols(fa, &w), &mat::scale_cols(fb, &w))
        }
        None => optimal_euclidean_frame_isometry(fa, fb),
    }
}

pub fn orthonormalize_columns(a: &Mat) -> Mat {
    if a.ncols() == 0 {
        return a.clone();
    }
    let (q, r) = mat::qr(a);
    let d = Vector::from_iterator(q.ncols(), (0..q.ncols()).map(|i| {
        let s = mat::sign(r[(i, i)]);
        if s == 0.0 {
            1.0
        } else {
            s
        }
    }));
    mat::scale_cols(&q, &d)
}

pub fn optimal_euclidean_subspace_rotation_of_frames(fa: &Mat, fb: &Mat) -> Mat {
    optimal_euclidean_subspace_rotation(&orthonormalize_columns(fa), &orthonormalize_columns(fb))
}
