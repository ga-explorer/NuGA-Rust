//! Dense matrix helpers: the NumPy / SciPy subset NuGApy relies on.
//!
//! `Mat` is a column-major `nalgebra::DMatrix<f64>`. Conversions to and from row-major
//! slices (the layout NumPy, TypeScript and the WASM boundary use) are provided here.
use crate::error::{runtime_err, value_err, Result};
use crate::tolerances::MACHINE_EPSILON;
use nalgebra::{DMatrix, DVector};

pub type Mat = DMatrix<f64>;
pub type Vector = DVector<f64>;

// ---------------------------------------------------------------- construction

pub fn eye(n: usize) -> Mat {
    Mat::identity(n, n)
}
pub fn zeros(r: usize, c: usize) -> Mat {
    Mat::zeros(r, c)
}
pub fn vzeros(n: usize) -> Vector {
    Vector::zeros(n)
}
pub fn from_row_slice(rows: usize, cols: usize, data: &[f64]) -> Mat {
    Mat::from_row_slice(rows, cols, data)
}
pub fn to_row_vec(m: &Mat) -> Vec<f64> {
    let mut out = Vec::with_capacity(m.nrows() * m.ncols());
    for i in 0..m.nrows() {
        for j in 0..m.ncols() {
            out.push(m[(i, j)]);
        }
    }
    out
}
pub fn from_rows(rows: &[Vec<f64>]) -> Mat {
    let r = rows.len();
    let c = if r > 0 { rows[0].len() } else { 0 };
    Mat::from_fn(r, c, |i, j| rows[i][j])
}
pub fn column_stack(cols: &[Vector], n: usize) -> Mat {
    let mut m = Mat::zeros(n, cols.len());
    for (j, c) in cols.iter().enumerate() {
        m.set_column(j, c);
    }
    m
}
pub fn hstack(blocks: &[&Mat], n: usize) -> Mat {
    let total: usize = blocks.iter().map(|b| b.ncols()).sum();
    let mut m = Mat::zeros(n, total);
    let mut c = 0;
    for b in blocks {
        for j in 0..b.ncols() {
            m.set_column(c, &b.column(j));
            c += 1;
        }
    }
    m
}
pub fn vstack(blocks: &[&Mat], ncols: usize) -> Mat {
    let total: usize = blocks.iter().map(|b| b.nrows()).sum();
    let mut m = Mat::zeros(total, ncols);
    let mut r = 0;
    for b in blocks {
        for i in 0..b.nrows() {
            m.set_row(r, &b.row(i));
            r += 1;
        }
    }
    m
}
pub fn outer(a: &Vector, b: &Vector) -> Mat {
    a * b.transpose()
}
pub fn diag(d: &Vector) -> Mat {
    Mat::from_diagonal(d)
}
pub fn col(m: &Mat, j: usize) -> Vector {
    m.column(j).into_owned()
}
pub fn cols(m: &Mat, idx: &[usize]) -> Mat {
    Mat::from_fn(m.nrows(), idx.len(), |i, j| m[(i, idx[j])])
}
pub fn col_range(m: &Mat, start: usize, end: usize) -> Mat {
    m.columns(start, end - start).into_owned()
}
pub fn row_range(m: &Mat, start: usize, end: usize) -> Mat {
    m.rows(start, end - start).into_owned()
}
/// Scale column j of `m` by `d[j]` (NumPy `m * d[None, :]`).
pub fn scale_cols(m: &Mat, d: &Vector) -> Mat {
    let mut out = m.clone();
    for j in 0..m.ncols() {
        let s = d[j];
        out.column_mut(j).iter_mut().for_each(|x| *x *= s);
    }
    out
}
/// Scale row i of `m` by `d[i]` (NumPy `d[:, None] * m`).
pub fn scale_rows(m: &Mat, d: &Vector) -> Mat {
    let mut out = m.clone();
    for i in 0..m.nrows() {
        let s = d[i];
        out.row_mut(i).iter_mut().for_each(|x| *x *= s);
    }
    out
}

// ---------------------------------------------------------------- norms

/// Frobenius norm (`np.linalg.norm` of a matrix, 2-norm of a vector).
pub fn fro(m: &Mat) -> f64 {
    m.norm()
}
pub fn vnorm(v: &Vector) -> f64 {
    v.norm()
}
pub fn max_abs(m: &Mat) -> f64 {
    m.iter().fold(0.0f64, |a, &x| if x.abs() > a || x.is_nan() { x.abs() } else { a })
}
pub fn vmax_abs(v: &Vector) -> f64 {
    v.iter().fold(0.0f64, |a, &x| if x.abs() > a || x.is_nan() { x.abs() } else { a })
}
pub fn all_finite(m: &Mat) -> bool {
    m.iter().all(|x| x.is_finite())
}
/// Maximum absolute column sum.
pub fn l1_norm(a: &Mat) -> f64 {
    if a.is_empty() {
        return 0.0;
    }
    (0..a.ncols()).map(|j| a.column(j).iter().map(|x| x.abs()).sum::<f64>()).fold(0.0, f64::max)
}
/// Maximum absolute row sum.
pub fn inf_norm(a: &Mat) -> f64 {
    if a.is_empty() {
        return 0.0;
    }
    (0..a.nrows()).map(|i| a.row(i).iter().map(|x| x.abs()).sum::<f64>()).fold(0.0, f64::max)
}
/// Spectral norm (largest singular value).
pub fn norm2(a: &Mat) -> f64 {
    if a.is_empty() {
        return 0.0;
    }
    singular_values(a).first().copied().unwrap_or(0.0)
}
pub fn tril(a: &Mat, k: isize) -> Mat {
    Mat::from_fn(a.nrows(), a.ncols(), |i, j| if (j as isize) - (i as isize) <= k { a[(i, j)] } else { 0.0 })
}
pub fn triu(a: &Mat, k: isize) -> Mat {
    Mat::from_fn(a.nrows(), a.ncols(), |i, j| if (j as isize) - (i as isize) >= k { a[(i, j)] } else { 0.0 })
}

// ---------------------------------------------------------------- SVD

pub struct Svd {
    /// m x m (full) or m x k (thin)
    pub u: Mat,
    /// descending, length k = min(m, n)
    pub s: Vec<f64>,
    /// n x n (full) or k x n (thin)
    pub vt: Mat,
}

fn svd_raw(a: &Mat) -> Svd {
    let (m, n) = a.shape();
    let k = m.min(n);
    if k == 0 {
        return Svd { u: Mat::zeros(m, 0), s: vec![], vt: Mat::zeros(0, n) };
    }
    // nalgebra handles wide matrices internally via the transpose.
    let svd = nalgebra::linalg::SVD::new(a.clone(), true, true);
    let mut u = svd.u.unwrap();
    let mut vt = svd.v_t.unwrap();
    let mut s: Vec<f64> = svd.singular_values.iter().copied().collect();
    // sort descending (nalgebra sorts already, but be defensive)
    let mut idx: Vec<usize> = (0..k).collect();
    idx.sort_by(|&i, &j| s[j].partial_cmp(&s[i]).unwrap_or(std::cmp::Ordering::Equal));
    if idx.iter().enumerate().any(|(a, &b)| a != b) {
        let u0 = u.clone();
        let v0 = vt.clone();
        let s0 = s.clone();
        for (new, &old) in idx.iter().enumerate() {
            u.set_column(new, &u0.column(old));
            vt.set_row(new, &v0.row(old));
            s[new] = s0[old];
        }
    }
    Svd { u, s, vt }
}

/// Thin SVD (`np.linalg.svd(a, full_matrices=False)`).
pub fn svd_thin(a: &Mat) -> Svd {
    svd_raw(a)
}

/// Thin SVD of a square matrix with an error of a few rounding errors of its norm.
///
/// The SVD of nalgebra can lose half of the digits, also for matrices of size 2 or 3. Its right singular vectors are only the
/// start here: one-sided Jacobi rotations then make the columns of `a V` orthogonal. The columns of u that belong to a zero
/// singular value are zero.
pub fn svd_accurate(a: &Mat) -> Svd {
    let n = a.ncols();
    let mut v = svd_raw(a).vt.transpose();
    let mut w = a * &v;
    let negligible = f64::EPSILON * w.norm();
    for _ in 0..30 {
        let mut rotated = false;
        for i in 0..n {
            for j in (i + 1)..n {
                let (p, q, r) = (w.column(i).norm_squared(), w.column(j).norm_squared(), w.column(i).dot(&w.column(j)));
                if r.abs() <= 4.0 * f64::EPSILON * (p * q).sqrt() || p.min(q).sqrt() <= negligible {
                    continue;
                }
                rotated = true;
                let zeta = (q - p) / (2.0 * r);
                let t = 1.0f64.copysign(zeta) / (zeta.abs() + zeta.hypot(1.0));
                let c = 1.0 / t.hypot(1.0);
                let s = c * t;
                for m in [&mut w, &mut v] {
                    for k in 0..m.nrows() {
                        let (x, y) = (m[(k, i)], m[(k, j)]);
                        m[(k, i)] = c * x - s * y;
                        m[(k, j)] = s * x + c * y;
                    }
                }
            }
        }
        if !rotated {
            break;
        }
    }
    let norms: Vec<f64> = w.column_iter().map(|c| c.norm()).collect();
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&i, &j| norms[j].total_cmp(&norms[i]));
    Svd {
        u: Mat::from_fn(a.nrows(), n, |i, j| if norms[order[j]] > 0.0 { w[(i, order[j])] / norms[order[j]] } else { 0.0 }),
        s: order.iter().map(|&j| norms[j]).collect(),
        vt: Mat::from_fn(n, n, |i, j| v[(j, order[i])]),
    }
}

/// Completes an orthonormal n x r frame to an n x n orthogonal matrix (first r columns kept).
pub fn complete_orthonormal(frame: &Mat) -> Mat {
    let n = frame.nrows();
    let r = frame.ncols();
    if r >= n {
        return frame.columns(0, n).into_owned();
    }
    // Project the identity onto the complement and orthonormalise greedily (twice for stability).
    let mut basis: Vec<Vector> = (0..r).map(|j| frame.column(j).into_owned()).collect();
    let mut candidates: Vec<(f64, usize)> = (0..n)
        .map(|i| {
            let mut e = Vector::zeros(n);
            e[i] = 1.0;
            for b in &basis {
                let d = b.dot(&e);
                e -= b * d;
            }
            (e.norm(), i)
        })
        .collect();
    candidates.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap());
    let mut ci = 0;
    while basis.len() < n {
        let mut best: Option<Vector> = None;
        let mut best_norm = -1.0;
        // pick the identity column with the largest residual
        for &(_, i) in candidates.iter().skip(ci) {
            let mut e = Vector::zeros(n);
            e[i] = 1.0;
            for _ in 0..2 {
                for b in &basis {
                    let d = b.dot(&e);
                    e -= b * d;
                }
            }
            let nn = e.norm();
            if nn > best_norm {
                best_norm = nn;
                best = Some(e);
            }
        }
        ci += 1;
        let e = best.unwrap();
        basis.push(e / best_norm);
    }
    column_stack(&basis, n)
}

/// An orthonormal basis of the complement of the span of orthonormal columns: the last columns of the product of the Householder reflections that take the first columns to the axes. All ports of the library use this basis, so
/// the coordinates of a change have the same meaning in them.
pub(crate) fn householder_complement(q: &Mat) -> Mat {
    let (n, k) = q.shape();
    let mut a = q.clone();
    let mut across = Mat::from_fn(n, n - k, |i, j| (i == j + k) as u8 as f64);
    let mut axes = vec![];
    for j in 0..k {
        let mut v = a.column(j).into_owned();
        v.rows_mut(0, j).fill(0.0);
        if v.rows(j + 1, n - j - 1).amax() == 0.0 {
            continue;
        }
        let size = v.norm();
        v[j] += size.copysign(v[j]);
        v /= v.norm();
        a = &a - &v * (v.transpose() * &a) * 2.0;
        axes.push(v);
    }
    for v in axes.iter().rev() {
        across = &across - v * (v.transpose() * &across) * 2.0;
    }
    across
}

/// Full SVD (`np.linalg.svd(a)`): u is m x m, vt is n x n.
pub fn svd_full(a: &Mat) -> Svd {
    let (m, n) = a.shape();
    let thin = svd_raw(a);
    let u = if thin.u.ncols() < m { complete_orthonormal(&thin.u) } else { thin.u };
    let vt = if thin.vt.nrows() < n { complete_orthonormal(&thin.vt.transpose()).transpose() } else { thin.vt };
    Svd { u, s: thin.s, vt }
}

/// Full SVD of a matrix of any shape with the accuracy of [`svd_accurate`]: u is m x m, vt is n x n.
pub fn svd_full_accurate(a: &Mat) -> Svd {
    if a.nrows() < a.ncols() {
        let t = svd_full_accurate(&a.transpose());
        return Svd { u: t.vt.transpose(), s: t.s, vt: t.u.transpose() };
    }
    let mut thin = svd_accurate(a);
    // The columns of u for negligible singular values are rounding errors, and not orthogonal to the others.
    let negligible = f64::EPSILON * thin.s.iter().map(|s| s * s).sum::<f64>().sqrt();
    let kept = thin.s.iter().filter(|s| **s > negligible).count();
    let u = thin.u.columns(0, kept).into_owned();
    thin.u = hstack(&[&u, &householder_complement(&u)], u.nrows());
    thin
}
/// The pseudo-inverse from [`svd_full_accurate`]. Singular values below `rcond` times the largest one count as zero.
pub fn pinv_accurate(a: &Mat, rcond: f64) -> Mat {
    let d = svd_full_accurate(a);
    let largest = d.s.first().copied().unwrap_or(0.0);
    let mut out = Mat::zeros(a.ncols(), a.nrows());
    for (j, s) in d.s.iter().enumerate().filter(|(_, s)| **s > rcond * largest) {
        out += d.vt.row(j).transpose() * d.u.column(j).transpose() / *s;
    }
    out
}

pub fn singular_values(a: &Mat) -> Vec<f64> {
    if a.is_empty() {
        return vec![];
    }
    let mut s: Vec<f64> = a.clone().singular_values().iter().copied().collect();
    s.sort_by(|a, b| b.partial_cmp(a).unwrap_or(std::cmp::Ordering::Equal));
    s
}

/// `np.linalg.pinv(a, rcond)`.
pub fn pinv(a: &Mat, rcond: f64) -> Mat {
    let (m, n) = a.shape();
    if m == 0 || n == 0 {
        return Mat::zeros(n, m);
    }
    let svd = svd_thin(a);
    let smax = svd.s.iter().copied().fold(0.0, f64::max);
    let cutoff = rcond * smax;
    let k = svd.s.len();
    let mut out = Mat::zeros(n, m);
    for t in 0..k {
        if svd.s[t] > cutoff {
            let inv = 1.0 / svd.s[t];
            let v = svd.vt.row(t).transpose();
            let u = svd.u.column(t);
            out += (v * inv) * u.transpose();
        }
    }
    out
}
pub fn pinv_default(a: &Mat) -> Mat {
    pinv(a, 1e-15)
}
/// 2-norm condition number.
pub fn cond(a: &Mat) -> f64 {
    let s = singular_values(a);
    if s.is_empty() {
        return 0.0;
    }
    let mn = *s.last().unwrap();
    if mn == 0.0 {
        f64::INFINITY
    } else {
        s[0] / mn
    }
}

// ---------------------------------------------------------------- symmetric eigen

/// `np.linalg.eigh`: ascending eigenvalues and matching eigenvector columns.
pub fn eigh(a: &Mat) -> (Vec<f64>, Mat) {
    let n = a.nrows();
    if n == 0 {
        return (vec![], Mat::zeros(0, 0));
    }
    let sym = (a + a.transpose()) * 0.5;
    let e = nalgebra::linalg::SymmetricEigen::new(sym);
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&i, &j| e.eigenvalues[i].partial_cmp(&e.eigenvalues[j]).unwrap_or(std::cmp::Ordering::Equal));
    let w: Vec<f64> = idx.iter().map(|&i| e.eigenvalues[i]).collect();
    let v = Mat::from_fn(n, n, |r, c| e.eigenvectors[(r, idx[c])]);
    (w, v)
}
pub fn eigvalsh(a: &Mat) -> Vec<f64> {
    eigh(a).0
}

// ---------------------------------------------------------------- QR / LU / det / solve

/// Reduced QR (`np.linalg.qr`): q is m x k, r is k x n with k = min(m, n).
pub fn qr(a: &Mat) -> (Mat, Mat) {
    let (m, n) = a.shape();
    if m == 0 || n == 0 {
        return (Mat::zeros(m, m.min(n)), Mat::zeros(m.min(n), n));
    }
    let q = nalgebra::linalg::QR::new(a.clone());
    (q.q(), q.r())
}

pub fn det(a: &Mat) -> f64 {
    if a.nrows() == 0 {
        return 1.0;
    }
    a.clone().lu().determinant()
}

/// (sign, log|det|) as `np.linalg.slogdet`.
pub fn slogdet(a: &Mat) -> (f64, f64) {
    let n = a.nrows();
    if n == 0 {
        return (1.0, 0.0);
    }
    let lu = a.clone().lu();
    let u = lu.u();
    let mut sign = if lu.p().determinant::<f64>() < 0.0 { -1.0 } else { 1.0 };
    let mut log = 0.0;
    for i in 0..n {
        let d = u[(i, i)];
        if d == 0.0 {
            return (0.0, f64::NEG_INFINITY);
        }
        if d < 0.0 {
            sign = -sign;
        }
        log += d.abs().ln();
    }
    (sign, log)
}

/// `np.linalg.solve(a, b)`.
pub fn solve(a: &Mat, b: &Mat) -> Result<Mat> {
    if a.nrows() != a.ncols() {
        return value_err("solve: matrix must be square");
    }
    let lu = a.clone().lu();
    match lu.solve(b) {
        Some(x) => Ok(x),
        None => Err(crate::NugaError::Value("Singular matrix".into())),
    }
}
pub fn solve_vec(a: &Mat, b: &Vector) -> Result<Vector> {
    let lu = a.clone().lu();
    lu.solve(b).ok_or_else(|| crate::NugaError::Value("Singular matrix".into()))
}
pub fn inv(a: &Mat) -> Result<Mat> {
    solve(a, &eye(a.nrows()))
}

/// LU factorisation with partial pivoting (`scipy.linalg.lu_factor`).
pub struct Lu {
    lu: nalgebra::linalg::LU<f64, nalgebra::Dyn, nalgebra::Dyn>,
}
impl Lu {
    pub fn new(a: &Mat) -> Self {
        Lu { lu: a.clone().lu() }
    }
    pub fn u_diag(&self) -> Vec<f64> {
        let u = self.lu.u();
        (0..u.nrows()).map(|i| u[(i, i)]).collect()
    }
    pub fn solve(&self, b: &Mat) -> Result<Mat> {
        self.lu.solve(b).ok_or_else(|| crate::NugaError::Value("Singular matrix".into()))
    }
}

/// Lower Cholesky factor (`np.linalg.cholesky`).
pub fn cholesky(a: &Mat) -> Result<Mat> {
    match nalgebra::linalg::Cholesky::new(a.clone()) {
        Some(c) => Ok(c.l()),
        None => Err(crate::NugaError::Value("Matrix is not positive definite".into())),
    }
}

// ---------------------------------------------------------------- matrix exponential

/// `scipy.linalg.expm`: Padé(13) scaling and squaring (Higham 2005), with the lower
/// order approximants for small norms.
pub fn expm(a: &Mat) -> Mat {
    let n = a.nrows();
    if n == 0 {
        return Mat::zeros(0, 0);
    }
    let ident = eye(n);
    let norm1 = l1_norm(a);
    const THETA: [(usize, f64); 4] = [(3, 1.495585217958292e-2), (5, 2.539398330063230e-1), (7, 9.504178996162932e-1), (9, 2.097847961257068e0)];
    let a2 = a * a;
    for &(m, theta) in THETA.iter() {
        if norm1 <= theta {
            let (u, v) = pade_uv(a, &a2, m, &ident);
            return pade_solve(&u, &v);
        }
    }
    let theta13 = 5.371920351148152;
    let mut s = 0i32;
    if norm1 > theta13 {
        s = ((norm1 / theta13).log2().ceil()) as i32;
        if s < 0 {
            s = 0;
        }
    }
    let scale = 2f64.powi(-s);
    let a_s = a * scale;
    let a2 = &a_s * &a_s;
    let a4 = &a2 * &a2;
    let a6 = &a4 * &a2;
    let b: [f64; 14] = [
        64764752532480000.0, 32382376266240000.0, 7771770303897600.0, 1187353796428800.0, 129060195264000.0,
        10559470521600.0, 670442572800.0, 33522128640.0, 1323241920.0, 40840800.0, 960960.0, 16380.0, 182.0, 1.0,
    ];
    let u_inner = &a6 * (&a6 * b[13] + &a4 * b[11] + &a2 * b[9]) + &a6 * b[7] + &a4 * b[5] + &a2 * b[3] + &ident * b[1];
    let u = &a_s * u_inner;
    let v = &a6 * (&a6 * b[12] + &a4 * b[10] + &a2 * b[8]) + &a6 * b[6] + &a4 * b[4] + &a2 * b[2] + &ident * b[0];
    let mut r = pade_solve(&u, &v);
    for _ in 0..s {
        r = &r * &r;
    }
    r
}

fn pade_uv(a: &Mat, a2: &Mat, m: usize, ident: &Mat) -> (Mat, Mat) {
    let b: &[f64] = match m {
        3 => &[120.0, 60.0, 12.0, 1.0],
        5 => &[30240.0, 15120.0, 3360.0, 420.0, 30.0, 1.0],
        7 => &[17297280.0, 8648640.0, 1995840.0, 277200.0, 25200.0, 1512.0, 56.0, 1.0],
        _ => &[17643225600.0, 8821612800.0, 2075673600.0, 302702400.0, 30270240.0, 2162160.0, 110880.0, 3960.0, 90.0, 1.0],
    };
    let mut u = ident * b[1];
    let mut v = ident * b[0];
    let mut p = ident.clone();
    let mut k = 1;
    while 2 * k <= m {
        p = &p * a2;
        u += &p * b[2 * k + 1];
        v += &p * b[2 * k];
        k += 1;
    }
    (a * u, v)
}

fn pade_solve(u: &Mat, v: &Mat) -> Mat {
    let p = v + u;
    let q = v - u;
    solve(&q, &p).unwrap_or_else(|_| pinv_default(&q) * p)
}

// ---------------------------------------------------------------- matrix logarithm

/// Real principal matrix logarithm (`scipy.linalg.logm` for matrices with no eigenvalues on
/// the closed negative real axis, and real Jordan pairs of -1 otherwise handled by the
/// caller). Inverse scaling and squaring with Denman–Beavers square roots and a
/// Gauss–Legendre partial-fraction Padé approximant.
pub fn logm(a: &Mat) -> Result<Mat> {
    let n = a.nrows();
    if n == 0 {
        return Ok(Mat::zeros(0, 0));
    }
    let ident = eye(n);
    let mut x = a.clone();
    let mut k = 0;
    while fro(&(&x - &ident)) > 0.25 {
        x = sqrtm_db(&x)?;
        k += 1;
        if k > 60 {
            return runtime_err("logm: square root iteration did not converge");
        }
    }
    // two extra roots to tighten the Padé error
    for _ in 0..2 {
        x = sqrtm_db(&x)?;
        k += 1;
    }
    let e = &x - &ident;
    // Gauss-Legendre nodes / weights on [0, 1], m = 10
    let nodes = [
        0.013046735741414128, 0.06746831665550773, 0.16029521585048778, 0.2833023029353764, 0.4255628305091844,
        0.5744371694908156, 0.7166976970646236, 0.8397047841495122, 0.9325316833444923, 0.9869532642585859,
    ];
    let weights = [
        0.033335672154344076, 0.07472567457529032, 0.10954318125799103, 0.13463335965499818, 0.1477621123573764,
        0.1477621123573764, 0.13463335965499818, 0.10954318125799103, 0.07472567457529032, 0.033335672154344076,
    ];
    let mut l = Mat::zeros(n, n);
    for (t, w) in nodes.iter().zip(weights.iter()) {
        let denom = &ident + &e * *t;
        let term = solve(&denom, &e)?;
        l += term * *w;
    }
    Ok(l * 2f64.powi(k))
}

/// Principal square root by the scaled product Denman–Beavers iteration.
pub fn sqrtm_db(a: &Mat) -> Result<Mat> {
    let n = a.nrows();
    let ident = eye(n);
    let mut m = a.clone();
    let mut y = a.clone();
    for _ in 0..100 {
        let (sign, logdet) = slogdet(&m);
        if sign == 0.0 {
            return runtime_err("sqrtm: singular matrix");
        }
        let g = (-logdet / (2.0 * n as f64)).exp();
        let minv = inv(&m)?;
        let m_next = (&ident * 2.0 + &m * (g * g) + &minv * (1.0 / (g * g))) * 0.25;
        let y_next = &y * ((&ident + &minv * (1.0 / (g * g))) * (0.5 * g));
        let _ = sign;
        let diff = fro(&(&m_next - &ident));
        y = y_next;
        m = m_next;
        if diff <= 1e-15 * (n as f64).sqrt() * 4.0 {
            break;
        }
    }
    Ok(y)
}

// ---------------------------------------------------------------- misc numerics

pub fn sign(x: f64) -> f64 {
    if x > 0.0 {
        1.0
    } else if x < 0.0 {
        -1.0
    } else if x.is_nan() {
        f64::NAN
    } else {
        0.0
    }
}

pub fn eps() -> f64 {
    MACHINE_EPSILON
}

/// Real cube root (`np.cbrt`).
pub fn cbrt(x: f64) -> f64 {
    x.cbrt()
}

/// Returns the matrix with every element passed through `f`.
pub fn map(m: &Mat, f: impl Fn(f64) -> f64) -> Mat {
    m.map(f)
}

/// Builds an n x 0 empty matrix.
pub fn empty_cols(n: usize) -> Mat {
    Mat::zeros(n, 0)
}

/// Upper-triangle skew normalisation helper: `np.triu(b, 1) - np.triu(b, 1).T`.
pub fn skew_from_upper(b: &Mat) -> Mat {
    let u = triu(b, 1);
    &u - u.transpose()
}

/// Check (rows, cols) and return an error with the Python message on mismatch.
pub fn check_shape(m: &Mat, rows: Option<usize>, cols: Option<usize>) -> Result<()> {
    if let Some(r) = rows {
        if m.nrows() != r {
            return value_err(format!("expected {r} rows, got {}", m.nrows()));
        }
    }
    if let Some(c) = cols {
        if m.ncols() != c {
            return value_err(format!("expected {c} columns, got {}", m.ncols()));
        }
    }
    Ok(())
}
