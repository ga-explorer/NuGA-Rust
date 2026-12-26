//! Covariances as blades, for the analysis of linear filters (port of `filtering/riccati.py`).
//!
//! The covariance P of n coordinates is the subspace of all vectors `(P y, y)` of a space with 2n dimensions. An exact state is the subspace
//! of the vectors `(0, y)`, and a completely unknown one is the subspace of the vectors `(x, 0)`. The principal angles to the first one have
//! the eigenvalues of P as tangents, so nothing special happens at 0 or infinity. One step of the filter is a linear relation between such
//! subspaces.
use super::covariance::{row_norms, Conditioning, Covariance, IntoCovariance};
use crate::error::{value_err, Result};
use crate::kernels::schur::sorted_real_schur;
use crate::mat::{self, Mat, Vector};
use crate::{Space, Subspace};

/// An orthonormal basis of the `rank` strongest directions of the columns.
fn span(columns: &Mat, rank: usize) -> Mat {
    let u = mat::svd_full_accurate(columns).u;
    mat::col_range(&u, 0, rank)
}
/// An orthonormal basis of the vectors that the matrix, whose size is about 1, maps to zero.
fn kernel(a: &Mat, tolerance: f64) -> Mat {
    if a.nrows() == 0 {
        return mat::eye(a.ncols());
    }
    let d = mat::svd_full_accurate(a);
    let rank = d.s.iter().filter(|s| **s > tolerance).count();
    mat::row_range(&d.vt, rank, a.ncols()).transpose()
}
/// The pairs (a, c) for which some b has (a, b) in the first relation and (b, c) in the second one.
fn follow(first: &Mat, second: &Mat) -> Mat {
    let k = first.ncols();
    let part = |m: &Mat, i: usize| mat::row_range(m, i * k, (i + 1) * k);
    let both = kernel(&mat::hstack(&[&part(first, 1), &-part(second, 0)], k), 1e-13);
    let images = [part(first, 0) * part(&both, 0), part(second, 1) * part(&both, 1)];
    span(&mat::vstack(&[&images[0], &images[1]], both.ncols()), k)
}

/// The blade of the vectors `(P y, y)` in the Euclidean space with 2n dimensions. The covariance can have unknown directions.
pub fn covariance_blade(p: &Covariance) -> Result<Subspace> {
    let (n, q) = (p.dimension(), p.unknown().ncols());
    let u = if q > 0 { mat::svd_full_accurate(p.unknown()).u } else { mat::eye(n) };
    let (d, y) = (mat::col_range(&u, 0, q), mat::col_range(&u, q, n));
    let top = mat::hstack(&[&(p.root() * (p.root().transpose() * &y)), &d], n);
    let bottom = mat::hstack(&[&y, &Mat::zeros(n, q)], n);
    Space::euclidean(2 * n)?.subspace(&span(&mat::vstack(&[&top, &bottom], n), n), 1.0, false)
}
/// The covariance of a blade, the inverse of [`covariance_blade`].
pub fn covariance_of_blade(blade: &Subspace) -> Result<Covariance> {
    covariance_of(blade.basis_matrix())
}
fn covariance_of(q: &Mat) -> Result<Covariance> {
    let n = q.ncols();
    if q.nrows() != 2 * n {
        return value_err("the blade needs the dimension n in a space with 2n dimensions");
    }
    let a = mat::row_range(q, 0, n);
    let d = mat::svd_full_accurate(&mat::row_range(q, n, 2 * n));
    let known = d.s.iter().filter(|s| **s > 1e-13).count();
    let v = d.vt.transpose();
    let unknown = &a * mat::col_range(&v, known, n);
    // For x = P y and y = B c, the matrix of P on the known directions is A Bᵀ in the basis of the singular vectors.
    let u = mat::col_range(&d.u, 0, known);
    let p = u.transpose() * a * mat::col_range(&v, 0, known);
    let p = Mat::from_fn(known, known, |i, j| p[(i, j)] / d.s[j]);
    let limit = 1e-6 * mat::max_abs(&p).max(1.0);
    let (values, vectors) = mat::eigh(&((&p + p.transpose()) * 0.5));
    if mat::max_abs(&(&p - p.transpose())) > limit || values.iter().any(|v| *v < -limit) {
        return value_err("the blade does not belong to a covariance");
    }
    Covariance::new(mat::scale_cols(&(u * vectors), &Vector::from_iterator(known, values.iter().map(|v| v.max(0.0).sqrt()))), unknown)
}

/// The invariant distance `√Σ log² λ` of two covariances, with the eigenvalues λ of `P₁⁻¹ P₂`.
///
/// It does not depend on the coordinates of the state. No step of a filter makes it larger. It is infinite if one of them is singular or has
/// unknown directions.
pub fn covariance_distance(a: &Covariance, b: &Covariance) -> Result<f64> {
    if a.dimension() != b.dimension() {
        return value_err("the covariances need the same dimension");
    }
    if !a.is_finite() || !b.is_finite() || b.whitening().is_err() {
        return Ok(f64::INFINITY);
    }
    let Ok(w) = a.whitening() else { return Ok(f64::INFINITY) };
    Ok(2.0 * mat::singular_values(&(w * b.root())).iter().map(|s| s.ln().powi(2)).sum::<f64>().sqrt())
}

/// The covariances of a filter after a long time.
#[derive(Debug, Clone)]
pub struct SteadyState {
    /// The covariance before a measurement. It solves the discrete algebraic Riccati equation.
    pub prediction: Covariance,
    /// The covariance after a measurement.
    pub estimate: Covariance,
    /// The matrix K with `x̂ + K (z - H x̂)` as the estimate.
    pub gain: Mat,
    /// The matrix `F (1 - K H)` of the prediction error. The filter forgets its start if all eigenvalues are inside the unit circle.
    pub closed_loop: Mat,
    /// True if the filter forgets its start.
    pub is_stable: bool,
}

/// A measurement and then a step in time as a linear relation between the blades of covariances.
///
/// The system is `x' = F x + w` and `z = H x + v`. Singular matrices are allowed. The methods are for analysis. To run a filter, use
/// `LinearKalmanFilter`.
#[derive(Debug, Clone)]
pub struct FilterStep {
    matrix: Mat,
    noise: Covariance,
    measurement_matrix: Mat,
    measurement_noise: Covariance,
    relation: Mat,
}
impl FilterStep {
    pub fn new(matrix: &Mat, noise: impl IntoCovariance, measurement_matrix: &Mat, measurement_noise: impl IntoCovariance) -> Result<Self> {
        let n = matrix.nrows();
        if matrix.ncols() != n || measurement_matrix.ncols() != n {
            return value_err("the matrix must be square, and the measurement matrix needs one column for each coordinate of the state");
        }
        let (q, r) = (noise.into_covariance(n)?, measurement_noise.into_covariance(measurement_matrix.nrows())?);
        if !q.is_finite() || !r.is_finite() {
            return value_err("the noise must have a finite covariance");
        }
        let mut s = Self { matrix: matrix.clone(), noise: q.fixed(), measurement_matrix: measurement_matrix.clone(), measurement_noise: r.fixed(), relation: Mat::zeros(0, 0) };
        s.relation = s.create(&vec![1.0; n]);
        Ok(s)
    }
    /// A step in time without a measurement.
    pub fn prediction(matrix: &Mat, noise: impl IntoCovariance) -> Result<Self> {
        Self::new(matrix, noise, &Mat::zeros(0, matrix.nrows()), ())
    }
    pub fn dimension(&self) -> usize {
        self.matrix.nrows()
    }
    /// The matrix F.
    pub fn matrix(&self) -> &Mat {
        &self.matrix
    }
    /// The covariance of w.
    pub fn noise(&self) -> &Covariance {
        &self.noise
    }
    /// The matrix H.
    pub fn measurement_matrix(&self) -> &Mat {
        &self.measurement_matrix
    }
    /// The covariance of v.
    pub fn measurement_noise(&self) -> &Covariance {
        &self.measurement_noise
    }

    /// An orthonormal basis of the pairs of a vector before and a vector after the step.
    fn create(&self, units: &[f64]) -> Mat {
        let n = self.dimension();
        let f = Mat::from_fn(n, n, |i, j| self.matrix[(i, j)] * units[j] / units[i]);
        let q = Mat::from_fn(n, self.noise.root().ncols(), |i, j| self.noise.root()[(i, j)] / units[i]);
        let mut h = Mat::from_fn(self.measurement_matrix.nrows(), n, |i, j| self.measurement_matrix[(i, j)] * units[j]);
        let mut r = self.measurement_noise.root().clone();
        for i in 0..h.nrows() {
            let size = h.row(i).norm().hypot(r.row(i).norm());
            if size > 0.0 {
                h.row_mut(i).unscale_mut(size);
                r.row_mut(i).unscale_mut(size);
            }
        }
        let (one, zero) = (mat::eye(n), Mat::zeros(n, n));
        let rows = |blocks: [[&Mat; 2]; 4]| {
            let rows: Vec<Mat> = blocks.iter().map(|b| mat::hstack(b, n)).collect();
            mat::vstack(&rows.iter().collect::<Vec<_>>(), rows[0].ncols())
        };
        // (x, Fᵀ y) to (F x + Q y, y)
        let prediction = rows([[&one, &zero], [&zero, &f.transpose()], [&f, &(&q * q.transpose())], [&zero, &one]]);
        if h.nrows() == 0 {
            return span(&prediction, 2 * n);
        }
        // (x, y) to (x, y + Hᵀ μ) with R μ = H x
        let joint = mat::hstack(&[&h, &-(&r * r.transpose())], h.nrows());
        let free = kernel(&joint, 1e-14 * mat::singular_values(&joint)[0]);
        let (x, mu) = (mat::row_range(&free, 0, n), mat::row_range(&free, n, free.nrows()));
        let update = rows([[&x, &zero], [&Mat::zeros(n, x.ncols()), &one], [&x, &zero], [&(h.transpose() * mu), &one]]);
        follow(&span(&update, 2 * n), &span(&prediction, 2 * n))
    }

    /// The blade of the covariance after `count` steps. The number of operations grows like the logarithm of `count`.
    pub fn apply(&self, blade: &Subspace, mut count: usize) -> Result<Subspace> {
        let n = self.dimension();
        let (mut q, mut relation) = (blade.basis_matrix().clone(), self.relation.clone());
        if q.shape() != (2 * n, n) {
            return value_err("the blade does not belong to a covariance of this state");
        }
        while count > 0 {
            if count & 1 == 1 {
                q = Self::image(&relation, &q);
            }
            count >>= 1;
            if count > 0 {
                relation = follow(&relation, &relation);
            }
        }
        Space::euclidean(2 * n)?.subspace(&q, 1.0, false)
    }
    fn image(relation: &Mat, q: &Mat) -> Mat {
        let n = q.ncols();
        // The part of the pairs whose first vector is in the subspace.
        let across = mat::col_range(&mat::svd_full_accurate(q).u, n, 2 * n);
        let c = kernel(&(across.transpose() * mat::row_range(relation, 0, 2 * n)), 1e-13);
        span(&(mat::row_range(relation, 2 * n, 4 * n) * c), n)
    }

    /// The covariances after a long time from an unknown start.
    ///
    /// The relation of a step is doubled until the number of steps has no influence any more. No matrix is inverted, so the method also works
    /// for a singular F and for exact measurements. Directions that no measurement shows stay unknown if they do not decay.
    pub fn steady_state(&self) -> Result<SteadyState> {
        let (n, lost) = (self.dimension(), self.lost_directions()?);
        if lost.ncols() > 0 {
            // These directions stay unknown, and they have no influence on the others.
            let rest = mat::col_range(&mat::svd_full_accurate(&lost).u, lost.ncols(), n);
            let mut p = Covariance::unknown_in(&lost);
            if rest.ncols() > 0 {
                let back = rest.transpose();
                let small = Self::new(&(&back * &self.matrix * &rest), self.noise.map(&back), &(&self.measurement_matrix * &rest), &self.measurement_noise)?;
                p = Covariance::new(rest * small.steady_state()?.prediction.root(), lost)?;
            }
            return self.result(p);
        }
        let mut units = vec![1.0; n];
        let mut p = Covariance::zero(n);
        for _ in 0..2 {
            let scaled = self.double(self.create(&units))?;
            let scale = Vector::from_column_slice(&units);
            p = Covariance::new(mat::scale_rows(scaled.root(), &scale), mat::scale_rows(scaled.unknown(), &scale))?;
            // The angles are most accurate for covariances near 1.
            units = p.deviations().iter().map(|d| if d.is_finite() && *d > 0.0 { *d } else { 1.0 }).collect();
        }
        for _ in 0..2 {
            // One step with square roots removes most rounding errors of the products.
            p = Conditioning::new(&p, &self.measurement_matrix, &self.measurement_noise)?.posterior.map(&self.matrix).plus(&self.noise);
        }
        for _ in 0..4 {
            let result = self.result(p.clone())?;
            if !result.is_stable {
                break;
            }
            // Newton's method: the covariance of a filter that always uses this gain, as a sum without subtractions.
            let mut step = result.closed_loop;
            let mut root = mat::hstack(&[self.noise.root(), &(&self.matrix * result.gain * self.measurement_noise.root())], n);
            for _ in 0..60 {
                let more = &step * &root;
                if row_norms(&more).iter().zip(&row_norms(&root)).all(|(a, b)| *a <= 1e-17 * b) {
                    break;
                }
                root = mat::qr(&mat::hstack(&[&root, &more], n).transpose()).1.transpose();
                step = &step * &step;
            }
            p = Covariance::from_root(root)?;
        }
        self.result(p)
    }
    fn result(&self, p: Covariance) -> Result<SteadyState> {
        let n = self.dimension();
        let c = Conditioning::new(&p, &self.measurement_matrix, &self.measurement_noise)?;
        let gain = c.gain();
        let closed_loop = &self.matrix * (mat::eye(n) - &gain * &self.measurement_matrix);
        let radius = if n > 0 { closed_loop.complex_eigenvalues().iter().map(|z| z.norm()).fold(0.0, f64::max) } else { 0.0 };
        Ok(SteadyState { is_stable: p.is_finite() && radius < 1.0 - 1e-9, prediction: p, estimate: c.posterior, gain, closed_loop })
    }
    fn double(&self, mut relation: Mat) -> Result<Covariance> {
        let n = self.dimension();
        // Every positive definite start has the same limit as an unknown one, and it also forgets directions that only decay.
        let start = mat::vstack(&[&mat::eye(n), &mat::eye(n)], n) * std::f64::consts::FRAC_1_SQRT_2;
        let (mut blade, mut change) = (Self::image(&relation, &start), f64::INFINITY);
        for _ in 0..60 {
            let last = std::mem::replace(&mut blade, Mat::zeros(0, 0));
            blade = Self::image(&relation, &last);
            let before = std::mem::replace(&mut change, (&blade - &last * (last.transpose() * &blade)).norm());
            // The changes decrease until only rounding errors are left.
            if change <= 1e-15 || change <= 1e-7 && change >= 0.4 * before {
                break;
            }
            relation = follow(&relation, &relation);
        }
        covariance_of(&blade)
    }
    /// The directions that no measurement shows and that do not decay.
    fn lost_directions(&self) -> Result<Mat> {
        let n = self.dimension();
        let basis = if self.measurement_matrix.nrows() == 0 {
            mat::eye(n)
        } else {
            observability(&self.matrix, &self.measurement_matrix, 1e-10)?.missing.map_or(Mat::zeros(n, 0), |b| b.basis_matrix().clone())
        };
        if basis.ncols() == 0 {
            return Ok(basis);
        }
        let (_, z, count) = sorted_real_schur(&(basis.transpose() * &self.matrix * &basis), |re, im| re.hypot(im) >= 1.0 - 1e-6)?;
        // The rounding errors of a zero would count as a small dependence on a coordinate.
        Ok((basis * mat::col_range(&z, 0, count)).map(|x| if x.abs() < 1e-15 { 0.0 } else { x }))
    }
}

/// The test of a linear system with principal angles.
#[derive(Debug, Clone)]
pub struct ObservabilityResult {
    /// The principal angles between the blade of the state and the blade of an unknown or an exact state, in growing order. A zero angle
    /// belongs to a missing direction.
    pub angles: Vec<f64>,
    /// The blade of the directions that are missing, or None.
    pub missing: Option<Subspace>,
}
impl ObservabilityResult {
    pub fn is_complete(&self) -> bool {
        self.missing.is_none()
    }
}

/// The directions of a state that no measurement shows. A usual tolerance is 1e-10.
///
/// n measurements with errors of variance 1 and without process noise turn the blade of an unknown first state by the angles of the result.
/// `missing` are the first states that make no difference to any measurement. The angles depend on the units.
pub fn observability(matrix: &Mat, measurement_matrix: &Mat, tolerance: f64) -> Result<ObservabilityResult> {
    let n = matrix.nrows();
    let mut rows = vec![measurement_matrix.clone()];
    for i in 1..n {
        rows.push(&rows[i - 1] * matrix);
    }
    let stack = |rows: &[Mat]| mat::vstack(&rows.iter().collect::<Vec<_>>(), n);
    // A large or small power of F does not change the kernel.
    let scaled: Vec<Mat> = rows.iter().map(|r| r / r.norm().max(1e-300)).collect();
    let d = mat::svd_full_accurate(&stack(&scaled));
    let largest = d.s.first().copied().unwrap_or(0.0).max(1e-300);
    let rank = d.s.iter().filter(|s| **s > tolerance * largest).count();
    let missing = if rank == n { None } else { Some(Space::euclidean(n)?.subspace(&mat::row_range(&d.vt, rank, n).transpose(), 1.0, false)?) };
    let values = mat::singular_values(&stack(&rows));
    let mut angles: Vec<f64> = (0..n).map(|i| if i < rank { values[i].powi(2).atan() } else { 0.0 }).collect();
    angles.sort_by(f64::total_cmp);
    Ok(ObservabilityResult { angles, missing })
}
/// The directions of a state that the noise `G w` never moves. A usual tolerance is 1e-10.
///
/// n steps with the noise turn the blade of an exact state by the angles of the result. `missing` is orthogonal to all states that the noise
/// can reach from zero.
pub fn reachability(matrix: &Mat, noise_matrix: &Mat, tolerance: f64) -> Result<ObservabilityResult> {
    observability(&matrix.transpose(), &noise_matrix.transpose(), tolerance)
}
