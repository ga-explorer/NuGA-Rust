//! Principal directions, stretches and rotations of a linear map between two spaces (port of `outermorphisms/decompositions.py`).
use super::outermorphism::{orthonormal_coordinates, Outermorphism};
use crate::error::{value_err, Result};
use crate::kernels::linalg::eigenvalues;
use crate::mat::{self, Mat, Vector};
use crate::{Bivector, Space, Subspace};

/// The singular value decomposition `f(v_i) = s_i u_i` of a map between two spaces with positive definite metrics.
///
/// The vectors v_i are orthonormal in the metric of the input space and the u_i in the one of the output space. The stretches s_i are in
/// descending order. The unit k-blades that grow most are the ones of the first k vectors, and their factor is `s_1 ⋯ s_k`.
#[derive(Debug, Clone)]
pub struct OutermorphismSvd {
    input_space: Space,
    output_space: Space,
    /// The stretches s_i, from the largest to the smallest one.
    pub singular_values: Vector,
    /// The matrix with the columns v_i.
    pub input_vectors: Mat,
    /// The matrix with the columns u_i.
    pub output_vectors: Mat,
    input_rows: Mat,
    output_rows: Mat,
}
impl OutermorphismSvd {
    pub(super) fn of(f: &Outermorphism) -> Result<Self> {
        let ((to_in, from_in), (to_out, from_out)) = (orthonormal_coordinates(f.input_space())?, orthonormal_coordinates(f.output_space())?);
        let mut d = mat::svd_full_accurate(&(&to_out * f.matrix() * &from_in));
        let k = d.s.len();
        d.u = mat::col_range(&d.u, 0, k);
        let v = mat::row_range(&d.vt, 0, k).transpose();
        // The signs of a pair (u, v) are arbitrary. The largest number in each v is positive here.
        let vectors = &from_in * &v;
        let sign = |c: usize| {
            let column = vectors.column(c);
            if column[(0..column.len()).fold(0, |b, i| if column[i].abs() > column[b].abs() { i } else { b })] < 0.0 { -1.0 } else { 1.0 }
        };
        let signs = Vector::from_fn(k, |c, _| sign(c));
        let (u, v) = (mat::scale_cols(&d.u, &signs), mat::scale_cols(&v, &signs));
        Ok(Self {
            input_space: f.input_space().clone(),
            output_space: f.output_space().clone(),
            singular_values: Vector::from_vec(d.s),
            input_vectors: mat::scale_cols(&vectors, &signs),
            output_vectors: from_out * &u,
            input_rows: v.transpose() * to_in,
            output_rows: u.transpose() * to_out,
        })
    }
    /// The number of stretches above the rank tolerance times the largest one.
    pub fn rank(&self) -> usize {
        let s = &self.singular_values;
        s.iter().filter(|x| **x > self.input_space.tolerances().rank * s[0]).count()
    }
    /// The largest stretch divided by the smallest one. It is infinite if a direction maps to 0.
    pub fn condition_number(&self) -> f64 {
        self.condition_number_of_grade(1).unwrap_or(f64::INFINITY)
    }
    /// The largest gain divided by the smallest one for k-blades. It is infinite if a k-blade maps to 0.
    pub fn condition_number_of_grade(&self, grade: usize) -> Result<f64> {
        self.check_grade(grade)?;
        let (s, n) = (&self.singular_values, self.singular_values.len());
        if grade > 0 && (n < self.input_vectors.nrows() || s[n - 1] == 0.0) {
            return Ok(f64::INFINITY);
        }
        // The common stretches cancel.
        let k = grade.min(n - grade);
        Ok((0..k).map(|i| s[i] / s[n - k + i]).product())
    }
    fn check_grade(&self, grade: usize) -> Result<()> {
        if grade > self.input_vectors.nrows() {
            return value_err("The grade must be between 0 and the dimension of the input space.");
        }
        Ok(())
    }
    /// The smallest factor for the volume of a k-blade. It is 0 if a k-blade maps to 0.
    pub fn smallest_gain(&self, grade: usize) -> Result<f64> {
        self.check_grade(grade)?;
        let s = &self.singular_values;
        let is_complete = grade == 0 || s.len() == self.input_vectors.nrows();
        Ok(if is_complete { s.iter().rev().take(grade).product() } else { 0.0 })
    }
    /// The largest factor for the volume of a k-blade: a length for `grade = 1`, an area for 2, and so on.
    pub fn largest_gain(&self, grade: usize) -> Result<f64> {
        self.check_grade(grade)?;
        Ok(if grade <= self.singular_values.len() { self.singular_values.iter().take(grade).product() } else { 0.0 })
    }
    fn check_count(&self, count: usize) -> Result<()> {
        if !(1..=self.singular_values.len()).contains(&count) {
            return value_err(format!("The number of dimensions must be between 1 and {}.", self.singular_values.len()));
        }
        Ok(())
    }
    /// The unit k-blade of the input space that grows most.
    pub fn input_subspace(&self, grade: usize) -> Result<Subspace> {
        self.check_count(grade)?;
        self.input_space.subspace(&mat::col_range(&self.input_vectors, 0, grade), 1.0, false)
    }
    /// The direction of the image of [`input_subspace`](Self::input_subspace), as a unit blade.
    pub fn output_subspace(&self, grade: usize) -> Result<Subspace> {
        self.check_count(grade)?;
        self.output_space.subspace(&mat::col_range(&self.output_vectors, 0, grade), 1.0, false)
    }
    /// The nearest map whose image has at most `rank` dimensions.
    pub fn truncate(&self, rank: usize) -> Result<Outermorphism> {
        self.check_count(rank)?;
        let s = self.singular_values.rows(0, rank).into_owned();
        let matrix = mat::scale_cols(&mat::col_range(&self.output_vectors, 0, rank), &s) * self.input_rows.rows(0, rank);
        Outermorphism::create(&self.input_space, Some(&self.output_space), matrix, None)
    }
    /// See [`Outermorphism::pseudoinverse`].
    pub fn pseudoinverse(&self, rank: Option<usize>) -> Result<Outermorphism> {
        if let Some(rank) = rank {
            self.check_count(rank)?;
        }
        let k = self.rank().min(rank.unwrap_or(usize::MAX));
        let s = Vector::from_fn(k, |i, _| 1.0 / self.singular_values[i]);
        let matrix = mat::scale_cols(&mat::col_range(&self.input_vectors, 0, k), &s) * self.output_rows.rows(0, k);
        Outermorphism::create(&self.output_space, Some(&self.input_space), matrix, None)
    }
    /// See [`Outermorphism::solve_least_squares`]. y has one vector in each column.
    pub(super) fn solve(&self, y: &Mat) -> Mat {
        let k = self.rank();
        let along = self.output_rows.rows(0, k) * y;
        mat::col_range(&self.input_vectors, 0, k) * Mat::from_fn(k, y.ncols(), |i, j| along[(i, j)] / self.singular_values[i])
    }
}

/// The parts of a map `f = isometry ∘ stretch`.
#[derive(Debug, Clone)]
pub struct PolarDecomposition {
    pub outermorphism: Outermorphism,
    /// The nearest map that keeps all inner products. If the output space is smaller, it keeps those of the vectors orthogonal to the kernel.
    /// It is a reflection or rotoreflection if the determinant is negative.
    pub isometry: Outermorphism,
    /// The self-adjoint operator of the input space that acts first.
    pub stretch: Outermorphism,
}
impl PolarDecomposition {
    /// The self-adjoint operator P of the output space with `f = P ∘ isometry`.
    pub fn output_stretch(&self) -> Result<Outermorphism> {
        self.outermorphism.compose(&self.isometry.adjoint()?)
    }
}

pub(super) fn polar_decomposition(f: &Outermorphism) -> Result<PolarDecomposition> {
    let (x, y) = (f.input_space(), f.output_space());
    let parts = |isometry, stretch| PolarDecomposition { outermorphism: f.clone(), isometry, stretch };
    if x.is_positive_definite() && y.is_positive_definite() {
        let d = f.singular_value_decomposition()?;
        let inverse = f.matrix().is_square().then(|| &d.input_vectors * &d.output_rows);
        return Ok(parts(
            Outermorphism::create(x, Some(y), &d.output_vectors * &d.input_rows, inverse)?,
            Outermorphism::operator(x, mat::scale_cols(&d.input_vectors, &d.singular_values) * &d.input_rows, None)?,
        ));
    }
    if x.is_degenerate() || y.is_degenerate() || !f.is_invertible() {
        return value_err("The polar decomposition needs positive definite metrics, or an invertible map and metrics that are not degenerate.");
    }
    let n = x.dimensions() as f64;
    let (metric_in, inverse_out) = (x.metric_matrix(), y.metric_matrix_inverse());
    let goal = 0.5 * (mat::slogdet(metric_in).1 + mat::slogdet(inverse_out).1);
    let mut w = f.matrix().clone();
    let (mut scaled, mut last) = (true, f64::INFINITY);
    for _ in 0..100 {
        // Newton's method. The average of W and its inverse adjoint converges to the isometry.
        let size = mat::slogdet(&w).1;
        let Some(inverse) = mat::inv(&w).ok().filter(|_| size.is_finite()) else { break };
        let factor = if scaled { ((goal - size) / n).exp() } else { 1.0 };
        let step = (&w * factor + inverse_out * inverse.transpose() * metric_in / factor) * 0.5;
        let change = (&step - &w).norm() / step.norm().max(1e-300);
        w = step;
        if !change.is_finite() {
            break;
        }
        if change <= 1e-15 * n || (change <= 1e-10 && change >= last) {
            let inverse = x.metric_matrix_inverse() * w.transpose() * y.metric_matrix();
            let stretch = Outermorphism::operator(x, &inverse * f.matrix(), None)?;
            let isometry = Outermorphism::create(x, Some(y), w, Some(inverse))?;
            if isometry.is_isometry() && eigenvalues(stretch.matrix())?.iter().all(|v| v.0 > 0.0) {
                return Ok(parts(isometry, stretch));
            }
            break;
        }
        // Near the solution the scaling only adds rounding errors.
        (scaled, last) = (scaled && change > 1e-2, change);
    }
    value_err("The map has no polar decomposition in this metric.")
}

/// The parts `f = boost ∘ rotation` of an isometry of a Lorentzian space for one observer.
#[derive(Debug, Clone)]
pub struct BoostAndRotation {
    /// The unit vector of the time axis of the observer.
    pub observer: Vector,
    pub boost: Outermorphism,
    /// The rotation or rotoreflection of the space of the observer, which acts first.
    pub rotation: Outermorphism,
    /// The angle φ of the boost. It is not negative.
    pub rapidity: f64,
    /// The velocity of the image of the observer in units of the speed of light. It is orthogonal to the observer and has the length `tanh φ`.
    pub velocity: Vector,
    /// The generator of the boost: `exp(bivector)` is the boost.
    pub bivector: Bivector,
}

pub(super) fn boost_and_rotation(f: &Outermorphism, space: &Space, observer: &Vector) -> Result<BoostAndRotation> {
    let ((p, q, r), square) = (space.signature(), space.inner_product(observer, observer)?);
    if r > 0 || !((q == 1 && square < 0.0) || (p == 1 && square > 0.0)) {
        return value_err("The observer must be a timelike vector of a space with one time dimension.");
    }
    if !f.is_isometry() {
        return value_err("The map is not an isometry.");
    }
    let u = observer / square.abs().sqrt();
    let v = f.map_vector(&u)?;
    if square.signum() * space.inner_product(&u, &v)? <= 0.0 {
        return value_err("The map reverses the time direction of the observer.");
    }
    let d = &v - &u;
    let rapidity = 2.0 * (0.5 * (-square.signum() * space.inner_product(&d, &d)?).max(0.0).sqrt()).asinh();
    // Two reflections, first in the hyperplane of u and then in the one of u + v, take u to v and keep all vectors orthogonal to both. The last column
    // acts first.
    let versor = space.similitude(&mat::column_stack(&[&u + &v, u.clone()], u.len()), 1.0)?;
    let boost = Outermorphism::from_similitude(&versor, None)?;
    let rotation = boost.inverse()?.compose(f)?;
    Ok(BoostAndRotation { velocity: v / rapidity.cosh() - &u, bivector: versor.get_logarithm_bivector()?, observer: u, boost, rotation, rapidity })
}
