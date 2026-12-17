//! Port of `nuga/kernels/linalg.py`.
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

pub fn log_of_orthogonal(r: &Mat) -> Result<Mat> {
    let n = r.nrows();
    if n == 0 {
        return Ok(Mat::zeros(0, 0));
    }
    let (t, q) = real_schur(r)?;
    let mut log_t = Mat::zeros(n, n);
    let mut minus_one = Vec::new();
    let mut i = 0;
    while i < n {
        if i + 1 < n && t[(i + 1, i)] != 0.0 {
            let c = 0.5 * (t[(i, i)] + t[(i + 1, i + 1)]);
            let s = 0.5 * (t[(i + 1, i)] - t[(i, i + 1)]);
            let theta = s.atan2(c);
            log_t[(i + 1, i)] = theta;
            log_t[(i, i + 1)] = -theta;
            i += 2;
        } else {
            if t[(i, i)] < 0.0 {
                minus_one.push(i);
            }
            i += 1;
        }
    }
    if minus_one.len() % 2 == 1 {
        return value_err("Matrix has an odd number of -1 eigenvalues: not in SO(n), no real logarithm.");
    }
    for pair in minus_one.chunks(2) {
        let (a, b) = (pair[0], pair[1]);
        log_t[(b, a)] = std::f64::consts::PI;
        log_t[(a, b)] = -std::f64::consts::PI;
    }
    let out = &q * log_t * q.transpose();
    Ok(enforce_skew_symmetry(&out))
}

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

pub fn optimal_euclidean_frame_isometry(frame_a: &Mat, frame_b: &Mat) -> Mat {
    let svd = mat::svd_full(&(frame_b * frame_a.transpose()));
    &svd.u * &svd.vt
}

pub fn optimal_euclidean_frame_rotation(frame_a: &Mat, frame_b: &Mat) -> Mat {
    let svd = mat::svd_full(&(frame_b * frame_a.transpose()));
    let n = svd.u.nrows();
    let mut d = Vector::from_element(n, 1.0);
    if mat::det(&(&svd.u * &svd.vt)) < 0.0 {
        d[n - 1] = -1.0;
    }
    mat::scale_cols(&svd.u, &d) * &svd.vt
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

pub fn optimal_euclidean_frame_rotation_weighted(fa: &Mat, fb: &Mat, weights: Option<&Vector>) -> Mat {
    match weights {
        Some(w) => optimal_euclidean_frame_rotation(&mat::scale_cols(fa, w), &mat::scale_cols(fb, w)),
        None => optimal_euclidean_frame_rotation(fa, fb),
    }
}

pub fn optimal_euclidean_frame_isometry_weighted(fa: &Mat, fb: &Mat, weights: Option<&Vector>) -> Mat {
    match weights {
        Some(w) => optimal_euclidean_frame_isometry(&mat::scale_cols(fa, w), &mat::scale_cols(fb, w)),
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
