//! Port of `nuga/kernels/orthogonal.py`: canonical decomposition of an orthogonal matrix and the logarithms of
//! isometries that build on it.
//!
//! Every orthogonal matrix is a product of commuting rotations in mutually orthogonal planes and at most one hyperplane
//! reflection. A general eigen-solver is not suitable for finding them: for repeated eigenvalues it can return dependent
//! vectors, and it does not say how the eigenvalues -1 pair up into half turns. Only orthogonal transformations are used
//! here. The eigenvalues cos(θ) of the symmetric part split the space into three invariant subspaces. Near θ = 0 and
//! θ = π the planes come from the skew part, whose values sin(θ) are well-conditioned there. Between them, a plane is
//! spanned by an eigenvector x of the symmetric part and Q·x, and is then deflated.
use crate::error::{value_err, Result};
use crate::mat::{self, Mat, Vector};

/// The rotation takes the unit vector `u` towards the orthogonal unit vector `v` by an angle in (0, π].
#[derive(Debug, Clone)]
pub struct RotationPlane {
    pub u: Vector,
    pub v: Vector,
    pub cos: f64,
    pub sin: f64,
}

impl RotationPlane {
    pub fn angle(&self) -> f64 {
        self.sin.atan2(self.cos)
    }
    pub fn is_half_turn(&self) -> bool {
        self.cos < 0.0 && self.sin == 0.0
    }
}

/// True if `AᵀA = I` within `tolerance` for each entry.
pub fn is_near_orthogonal(a: &Mat, tolerance: f64) -> bool {
    a.is_square() && mat::max_abs(&(a.transpose() * a - mat::eye(a.nrows()))) <= tolerance
}

/// Middle of the widest gap of the cosines in `(lo, hi)`; it never separates the two equal cosines of one plane.
fn splitting_threshold(cosines: &[f64], lo: f64, hi: f64) -> f64 {
    let mut p = vec![lo];
    p.extend(cosines.iter().copied().filter(|&c| c > lo && c < hi));
    p.push(hi);
    p.sort_by(f64::total_cmp);
    let mut k = 0;
    for i in 1..p.len() - 1 {
        if p[i + 1] - p[i] > p[k + 1] - p[k] {
            k = i;
        }
    }
    0.5 * (p[k] + p[k + 1])
}

/// Tridiagonal `T = QᵀAQ` of a skew-symmetric matrix by Householder reflections. Returns `(T, Q)`.
fn skew_tridiagonal(a: &Mat) -> (Mat, Mat) {
    let n = a.nrows();
    let (mut t, mut q) = (a.clone(), mat::eye(n));
    for j in 0..n.saturating_sub(2) {
        let mut h = t.view((j + 1, j), (n - j - 1, 1)).column(0).into_owned();
        let norm = h.norm();
        if norm == 0.0 {
            continue;
        }
        h[0] += norm.copysign(h[0]);
        let beta = 2.0 / h.norm_squared();
        // H = I - β h hᵀ acts on the rows and columns j+1..n.
        let row = h.transpose() * t.rows(j + 1, n - j - 1);
        let mut rows = t.rows_mut(j + 1, n - j - 1);
        rows -= &h * row * beta;
        let col = t.columns(j + 1, n - j - 1) * &h;
        let mut cols = t.columns_mut(j + 1, n - j - 1);
        cols -= col * h.transpose() * beta;
        let qh = q.columns(j + 1, n - j - 1) * &h;
        let mut qc = q.columns_mut(j + 1, n - j - 1);
        qc -= qh * h.transpose() * beta;
    }
    (t, q)
}

/// Orthonormal pairs `(u, v)` with `A u = σ v`, `A v = -σ u` for the skew part `A`, and the remaining kernel vector for
/// odd sizes.
fn skew_canonical_planes(matrix: &Mat) -> (Vec<(Vector, Vector)>, Option<Vector>) {
    let n = matrix.nrows();
    let a = (matrix - matrix.transpose()) * 0.5;
    // A tridiagonal skew matrix maps the even coordinates to the odd ones by a bidiagonal matrix, whose singular vectors
    // span the invariant planes.
    let (t, q) = skew_tridiagonal(&a);
    let (even, odd) = ((n + 1) / 2, n / 2);
    if odd == 0 {
        return (vec![], Some(mat::col(&q, 0)));
    }
    let mut b = Mat::zeros(odd, even);
    for j in 0..odd {
        b[(j, j)] = 0.5 * (t[(2 * j + 1, 2 * j)] - t[(2 * j, 2 * j + 1)]);
        if j + 1 < even {
            b[(j, j + 1)] = 0.5 * (t[(2 * j + 1, 2 * j + 2)] - t[(2 * j + 2, 2 * j + 1)]);
        }
    }
    let svd = mat::svd_full(&b);
    let evens = mat::cols(&q, &(0..even).map(|j| 2 * j).collect::<Vec<_>>()) * svd.vt.transpose();
    let odds = mat::cols(&q, &(0..odd).map(|j| 2 * j + 1).collect::<Vec<_>>()) * &svd.u;
    let planes = (0..odd).map(|i| (mat::col(&evens, i), mat::col(&odds, i))).collect();
    (planes, if even > odd { Some(mat::col(&evens, odd)) } else { None })
}

/// The commuting rotation planes of an orthogonal matrix, and the normal of its reflection if the determinant is -1.
#[derive(Debug, Clone)]
pub struct OrthogonalMatrixDecomposition {
    pub dimensions: usize,
    pub planes: Vec<RotationPlane>,
    pub reflection_normal: Option<Vector>,
}

impl OrthogonalMatrixDecomposition {
    pub fn new(a: &Mat) -> Result<Self> {
        if !a.is_square() {
            return value_err("The matrix must be square.");
        }
        let n = a.nrows();
        let mut d = OrthogonalMatrixDecomposition { dimensions: n, planes: vec![], reflection_normal: None };
        if n == 0 {
            return Ok(d);
        }
        let (cosines, vectors) = mat::eigh(&((a + a.transpose()) * 0.5));
        let upper = splitting_threshold(&cosines, 0.2, 0.8);
        let lower = splitting_threshold(&cosines, -0.8, -0.2);
        let pick = |f: &dyn Fn(f64) -> bool| mat::cols(&vectors, &(0..n).filter(|&i| f(cosines[i])).collect::<Vec<_>>());
        d.add_outer(a, &pick(&|c| c >= upper), false);
        d.add_middle(a, pick(&|c| c < upper && c >= lower));
        d.add_outer(a, &pick(&|c| c < lower), true);
        Ok(d)
    }

    /// Adds the rotation in span(u, v), with its angle taken from the matrix itself.
    fn add_plane(&mut self, a: &Mat, u: Vector, v: Vector) {
        let (ru, rv) = (a * &u, a * &v);
        let c = 0.5 * (u.dot(&ru) + v.dot(&rv));
        let s = 0.5 * (v.dot(&ru) - u.dot(&rv));
        let norm = c.hypot(s);
        let (mut c, mut s) = (c / norm, s / norm);
        // Angles at the rounding error level are not distinguishable from 0 or π.
        if s.abs() <= 0.5e-16 * self.dimensions as f64 {
            if c > 0.0 {
                return;
            }
            (c, s) = (-1.0, 0.0);
        }
        self.planes.push(if s >= 0.0 { RotationPlane { u, v, cos: c, sin: s } } else { RotationPlane { u: v, v: u, cos: c, sin: -s } });
    }

    fn add_outer(&mut self, a: &Mat, basis: &Mat, is_lower: bool) {
        if basis.ncols() == 0 {
            return;
        }
        let (planes, kernel) = skew_canonical_planes(&(basis.transpose() * (a * basis)));
        for (u, v) in planes {
            self.add_plane(a, basis * u, basis * v);
        }
        if let (true, Some(k)) = (is_lower, kernel) {
            self.reflection_normal = Some(basis * k);
        }
    }

    fn add_middle(&mut self, a: &Mat, mut basis: Mat) {
        while basis.ncols() >= 2 {
            let r = basis.transpose() * (a * &basis);
            let u = mat::col(&mat::eigh(&((&r + r.transpose()) * 0.5)).1, 0);
            let mut v = &r * &u;
            for _ in 0..2 {
                v = &v - &u * v.dot(&u);
                v /= v.norm();
            }
            self.add_plane(a, &basis * &u, &basis * &v);
            if basis.ncols() == 2 {
                return;
            }
            let k = basis.ncols();
            basis = &basis * mat::col_range(&mat::complete_orthonormal(&mat::column_stack(&[u, v], k)), 2, k);
        }
    }

    /// The orthogonal matrix rebuilt from the planes and the reflection normal.
    pub fn to_matrix(&self) -> Mat {
        let mut m = mat::eye(self.dimensions);
        for p in &self.planes {
            m += (mat::outer(&p.u, &p.u) + mat::outer(&p.v, &p.v)) * (p.cos - 1.0) + (mat::outer(&p.v, &p.u) - mat::outer(&p.u, &p.v)) * p.sin;
        }
        if let Some(n) = &self.reflection_normal {
            m -= mat::outer(n, n) * 2.0;
        }
        m
    }

    /// `Σ θ (v uᵀ - u vᵀ)`. A reflection has no real logarithm.
    pub fn get_logarithm(&self) -> Result<Mat> {
        if self.reflection_normal.is_some() {
            return value_err(NO_LOGARITHM);
        }
        let mut m = Mat::zeros(self.dimensions, self.dimensions);
        for p in &self.planes {
            let x = mat::outer(&p.v, &p.u) * p.angle();
            m += &x - x.transpose();
        }
        Ok(m)
    }
}

const NO_LOGARITHM: &str = "Real logarithm does not exist for an orthogonal matrix with det = -1.";
const SMALL_LIMIT: f64 = 0.0625;

/// `log(M)` of an isometry close to the identity, or `None` if it is not close.
///
/// The metric-skew part `S = (M - M⁻¹)/2` equals `sinh(L)`, so `L = asinh(S)`. A logarithm of M itself has an error
/// relative to the norm of M, and this series one relative to the norm of L.
pub fn log_of_small_isometry(skew_part: &Mat, isometry: &Mat) -> Option<Mat> {
    let n = isometry.nrows();
    // sinh(L) is also small for angles near π, so the symmetric part must be close to the identity too.
    if !(mat::fro(skew_part) <= SMALL_LIMIT) || !(mat::fro(&(isometry - skew_part - mat::eye(n))) <= SMALL_LIMIT) {
        return None;
    }
    let mut asinh = vec![1.0];
    for m in 1..7 {
        let (last, k) = (asinh[m - 1], m as f64);
        asinh.push(-last * (2.0 * k - 1.0).powi(2) / (2.0 * k * (2.0 * k + 1.0)));
    }
    let square = skew_part * skew_part;
    let mut correction = Mat::zeros(n, n);
    for m in (1..asinh.len()).rev() {
        correction = &square * (correction + mat::eye(n) * asinh[m]);
    }
    Some(skew_part + skew_part * correction)
}

/// `log(M)` of an isometry of a 2D or 3D space with determinant 1, or `None` in all other cases.
///
/// Such an isometry moves only the vectors of one plane, so `S = (M - M⁻¹)/2` is a multiple of L and the factor is a
/// smooth function of half the trace of the map in the plane. The eigenvalues of a boost differ by `e^(2λ)`, which is the
/// error factor of a logarithm computed from them; S avoids it.
pub fn log_of_plane_isometry(skew_part: &Mat, isometry: &Mat) -> Option<Mat> {
    let n = isometry.nrows();
    if !(n == 2 || n == 3) || !mat::all_finite(skew_part) {
        return None;
    }
    let c = 0.5 * (isometry.trace() - (n as f64 - 2.0));
    // The plane is not defined by S near c = -1 (a half turn). Below -1 there is no real logarithm.
    if !(c > -0.9) || !(mat::det(isometry) > 0.0) {
        return None;
    }
    let factor = if c > 2.0 {
        c.acosh() / ((c - 1.0) * (c + 1.0)).sqrt()
    } else {
        let t2 = (c - 1.0) / (c + 1.0);
        let t = t2.abs().sqrt();
        let ratio = if t == 0.0 { 1.0 } else { (if t2 > 0.0 { t.atanh() } else { t.atan() }) / t };
        2.0 * ratio / (c + 1.0)
    };
    Some(skew_part * factor)
}

/// Principal logarithm of a rotation matrix, exactly skew-symmetric. An error for `det = -1`.
pub fn log_of_orthogonal(r: &Mat) -> Result<Mat> {
    let n = r.nrows();
    if n == 0 {
        return Ok(Mat::zeros(0, 0));
    }
    if mat::det(r) < 0.0 {
        return value_err(NO_LOGARITHM);
    }
    let skew = (r - r.transpose()) * 0.5;
    let log = match log_of_small_isometry(&skew, r) {
        Some(l) => l,
        None => OrthogonalMatrixDecomposition::new(r)?.get_logarithm()?,
    };
    Ok((&log - log.transpose()) * 0.5)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kernels::linalg::{exp_of_skew_symmetric, random_orthogonal_matrix, random_skew_matrix};
    use crate::rng::Rng;

    #[test]
    fn decomposition_rebuilds_the_matrix() {
        let mut rng = Rng::new(3);
        for n in 1..9 {
            for _ in 0..20 {
                let a = random_orthogonal_matrix(&mut rng, n, None);
                let d = OrthogonalMatrixDecomposition::new(&a).unwrap();
                assert!(mat::max_abs(&(d.to_matrix() - &a)) < 1e-13, "n = {n}");
                assert_eq!(d.reflection_normal.is_some(), mat::det(&a) < 0.0);
            }
        }
    }

    #[test]
    fn half_turns_and_repeated_angles_have_a_logarithm() {
        let mut rng = Rng::new(4);
        for angles in [vec![std::f64::consts::PI; 2], vec![std::f64::consts::PI - 1e-9, 1e-9, 1.0], vec![0.7; 3]] {
            let n = 2 * angles.len() + 1;
            let q = random_orthogonal_matrix(&mut rng, n, None);
            let mut l = Mat::zeros(n, n);
            for (i, a) in angles.iter().enumerate() {
                l[(2 * i + 1, 2 * i)] = *a;
                l[(2 * i, 2 * i + 1)] = -a;
            }
            let r = exp_of_skew_symmetric(&(&q * l * q.transpose())).unwrap();
            let back = exp_of_skew_symmetric(&log_of_orthogonal(&r).unwrap()).unwrap();
            assert!(mat::max_abs(&(back - r)) < 1e-14 * 20.0);
        }
        let small = random_skew_matrix(&mut rng, 5, -1e-9, 1e-9);
        let l = log_of_orthogonal(&exp_of_skew_symmetric(&small).unwrap()).unwrap();
        assert!(mat::max_abs(&(l - &small)) < 1e-15);
    }
}
