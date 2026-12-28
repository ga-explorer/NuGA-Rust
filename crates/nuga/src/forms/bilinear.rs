//! Bilinear forms `b(x, y) = xᵀ B y` on a quadratic space (port of `forms/bilinear.py`).
use std::fmt;
use std::ops::Range;
use std::sync::{Arc, OnceLock};

use crate::error::{value_err, Result};
use crate::kernels::determinants::ldexp;
use crate::mat::{self, Mat, Vector};
use crate::outermorphisms::outermorphism::{orthonormal_coordinates, require_same_metric};
use crate::{Bivector, Outermorphism, Space, Subspace};

/// Powers of two d, so that the largest entries of the rows and columns of `d_i b_ij d_j` have about the size 1.
fn balance(b: &Mat) -> Vector {
    let (mut a, mut d) = (b.abs(), Vector::repeat(b.nrows(), 1.0));
    for _ in 0..8 {
        let step = Vector::from_fn(d.len(), |i, _| {
            let size = a.row(i).amax().max(a.column(i).amax());
            if size > 0.0 { ldexp(1.0, (-0.5 * size.log2()).round_ties_even() as i32) } else { 1.0 }
        });
        if step.iter().all(|s| *s == 1.0) {
            break;
        }
        a = scaled(&a, &step);
        d.component_mul_assign(&step);
    }
    d
}
/// The numbers `d_i b_ij d_j`.
fn scaled(b: &Mat, d: &Vector) -> Mat {
    Mat::from_fn(b.nrows(), b.ncols(), |i, j| d[i] * b[(i, j)] * d[j])
}
fn symmetric(b: &Mat) -> Mat {
    (b + b.transpose()) * 0.5
}

/// The singular values and the right vectors of `D B D`, where the diagonal D brings all rows and columns to the size 1.
#[derive(Debug)]
struct Factors {
    s: Vec<f64>,
    vt: Mat,
    d: Vector,
}
struct Inner {
    space: Space,
    matrix: Mat,
    factors: OnceLock<Factors>,
    signature: OnceLock<(usize, usize, usize)>,
}

/// A number `b(x, y) = xᵀ B y` for two vectors, linear in both, such as an inertia, a stiffness, a weight or a power.
///
/// A form belongs to a space, but its values do not depend on the metric. So it works in every space, including the degenerate ones of PGA. The metric
/// matters only for the conversions to operators and bivectors, and for the principal axes. The object cannot be changed, and a clone shares its data.
///
/// ```
/// use nuga::{forms::BilinearForm, mat::from_row_slice, Space};
/// // Two equal masses between three equal springs
/// let space = Space::euclidean(2)?;
/// let stiffness = BilinearForm::from_matrix(&space, &from_row_slice(2, 2, &[2.0, -1.0, -1.0, 2.0]))?;
/// let mass = BilinearForm::from_metric(&space)?;
/// let modes = stiffness.principal_axes(Some(&mass))?;
/// // The squares of the angular frequencies
/// assert!((modes.values[0] - 1.0).abs() < 1e-14 && (modes.values[1] - 3.0).abs() < 1e-14);
/// # Ok::<(), nuga::NugaError>(())
/// ```
#[derive(Clone)]
pub struct BilinearForm(Arc<Inner>);

impl fmt::Debug for BilinearForm {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "BilinearForm({:?}({}))", self.space().family(), self.matrix().nrows())
    }
}

impl BilinearForm {
    // ---------------------------------------------------------------------------------------------------- factories

    /// The form `xᵀ B y`. The numbers of B are `b(e_i, e_j)`.
    pub fn from_matrix(space: &Space, matrix: &Mat) -> Result<Self> {
        let n = space.dimensions();
        if space.is_grassmann() {
            return value_err("A bilinear form needs a quadratic space. Use a Euclidean space instead of a Grassmann space.");
        }
        if matrix.shape() != (n, n) || !mat::all_finite(matrix) {
            return value_err("Expected a finite square matrix of the dimension of the space.");
        }
        Ok(Self(Arc::new(Inner { space: space.clone(), matrix: matrix.clone(), factors: OnceLock::new(), signature: OnceLock::new() })))
    }
    /// The inner product of the space.
    pub fn from_metric(space: &Space) -> Result<Self> {
        Self::from_matrix(space, space.metric_matrix())
    }
    /// The form `⟨x, f(y)⟩` of an operator. It is symmetric if f is self-adjoint.
    pub fn from_operator(f: &Outermorphism) -> Result<Self> {
        if !f.is_operator() {
            return value_err("This needs an operator, which is a map from a space to itself.");
        }
        Self::from_matrix(f.input_space(), &f.input_space().get_metric_weighted_column_vectors(f.matrix()))
    }
    /// The skew form `⟨x, B·y⟩` of a bivector B.
    pub fn from_bivector(bivector: &Bivector) -> Result<Self> {
        Self::from_operator(&Outermorphism::from_bivector(bivector)?)
    }
    fn with(&self, matrix: Mat) -> Result<Self> {
        Self::from_matrix(self.space(), &matrix)
    }

    // --------------------------------------------------------------------------------------------- numbers and values

    pub fn space(&self) -> &Space {
        &self.0.space
    }
    /// The matrix B.
    pub fn matrix(&self) -> &Mat {
        &self.0.matrix
    }
    /// `b(x, y)`.
    pub fn evaluate(&self, x: &Vector, y: &Vector) -> Result<f64> {
        self.check_size(x.len())?;
        self.check_size(y.len())?;
        Ok(x.dot(&(self.matrix() * y)))
    }
    /// `b(x, x)`. Only the symmetric part contributes.
    pub fn quadratic(&self, x: &Vector) -> Result<f64> {
        self.evaluate(x, x)
    }
    /// The matrix of all `b(x_i, y_j)` for the columns of two matrices.
    pub fn evaluate_many(&self, x: &Mat, y: &Mat) -> Result<Mat> {
        self.check_size(x.nrows())?;
        self.check_size(y.nrows())?;
        Ok(x.transpose() * self.matrix() * y)
    }
    fn check_size(&self, size: usize) -> Result<()> {
        if size != self.matrix().nrows() {
            return value_err(format!("Expected vectors with {} coordinates.", self.matrix().nrows()));
        }
        Ok(())
    }
    /// The extension to blades of the same grade: the determinant of the numbers `b(x_i, y_j)` for `x_1 ∧ … ∧ x_k` and `y_1 ∧ … ∧ y_k`.
    ///
    /// It is 0 for different grades. For the metric it is `x · ỹ` with the reverse ỹ, so the value of two equal blades is the square of their volume.
    pub fn evaluate_blades(&self, x: &Subspace, y: &Subspace) -> Result<f64> {
        require_same_metric(self.space(), Some(x.base_space()))?;
        require_same_metric(self.space(), Some(y.base_space()))?;
        if x.subspace_dimensions() != y.subspace_dimensions() {
            return Ok(0.0);
        }
        let value = if x.subspace_dimensions() > 0 { mat::det(&self.evaluate_many(x.basis_matrix(), y.basis_matrix())?) } else { 1.0 };
        Ok(x.weight() * y.weight() * value)
    }
    /// The matrix of [`evaluate_blades`](Self::evaluate_blades) for the basis blades of a grade, in the order of ascending bit masks.
    pub fn compound_matrix(&self, grade: usize) -> Result<Mat> {
        Outermorphism::from_matrix(self.space(), self.matrix(), None)?.compound_matrix(grade)
    }

    // -------------------------------------------------------------------------------------------------- arithmetic

    pub fn add(&self, other: &Self) -> Result<Self> {
        require_same_metric(self.space(), Some(other.space()))?;
        self.with(self.matrix() + other.matrix())
    }
    pub fn sub(&self, other: &Self) -> Result<Self> {
        require_same_metric(self.space(), Some(other.space()))?;
        self.with(self.matrix() - other.matrix())
    }
    pub fn negative(&self) -> Result<Self> {
        self.times(-1.0)
    }
    pub fn times(&self, factor: f64) -> Result<Self> {
        self.with(self.matrix() * factor)
    }
    pub fn divide(&self, divisor: f64) -> Result<Self> {
        self.with(self.matrix() / divisor)
    }

    // --------------------------------------------------------------------------------------------- parts and properties

    /// The form `b(y, x)`.
    pub fn transpose(&self) -> Result<Self> {
        self.with(self.matrix().transpose())
    }
    /// The form `(b(x, y) + b(y, x))/2`.
    pub fn symmetric_part(&self) -> Result<Self> {
        self.with(symmetric(self.matrix()))
    }
    /// The form `(b(x, y) - b(y, x))/2`.
    pub fn skew_part(&self) -> Result<Self> {
        self.with((self.matrix() - self.matrix().transpose()) * 0.5)
    }
    fn is_small(&self, difference: &Mat) -> bool {
        difference.norm() <= self.space().tolerances().geometric * self.matrix().norm()
    }
    /// True if `b(x, y) = b(y, x)`.
    pub fn is_symmetric(&self) -> bool {
        self.is_small(&(self.matrix() - self.matrix().transpose()))
    }
    /// True if `b(x, x) = 0`.
    pub fn is_skew(&self) -> bool {
        self.is_small(&(self.matrix() + self.matrix().transpose()))
    }
    fn factors(&self) -> &Factors {
        self.0.factors.get_or_init(|| {
            let d = balance(self.matrix());
            let svd = mat::svd_full_accurate(&scaled(self.matrix(), &d));
            Factors { s: svd.s, vt: svd.vt, d }
        })
    }
    /// The rank of the matrix B. It does not depend on the units of the coordinates.
    pub fn rank(&self) -> usize {
        let s = &self.factors().s;
        s.iter().filter(|x| **x > self.space().tolerances().rank * s[0]).count()
    }
    /// True if there is a vector `x ≠ 0` with `b(x, y) = 0` for all y.
    pub fn is_degenerate(&self) -> bool {
        self.rank() < self.matrix().nrows()
    }
    /// The subspace of all x with `b(y, x) = 0` for all y, with weight 1. It is the scalar 1 if there is none.
    ///
    /// The radical of [`transpose`](Self::transpose) is the one of the first argument. Both are equal for symmetric and skew forms.
    pub fn radical(&self) -> Result<Subspace> {
        let (r, n, f) = (self.rank(), self.matrix().nrows(), self.factors());
        if r == n {
            return self.space().scalar(1.0);
        }
        let basis = Mat::from_fn(n, n - r, |i, j| f.d[i] * f.vt[(r + j, i)]);
        self.space().subspace(&mat::qr(&basis).0, 1.0, true)
    }
    /// The subspace of all y with `b(x, y) = 0` for all x of a subspace, with weight 1.
    pub fn orthogonal_complement(&self, subspace: &Subspace) -> Result<Subspace> {
        require_same_metric(self.space(), Some(subspace.base_space()))?;
        let mut rows = Mat::zeros(self.matrix().nrows(), self.matrix().ncols());
        rows.rows_mut(0, subspace.subspace_dimensions()).copy_from(&(subspace.basis_matrix().transpose() * self.matrix()));
        Outermorphism::from_matrix(self.space(), &rows, None)?.kernel()
    }
    /// The numbers of positive, negative and zero squares of the symmetric part. They are the same in every basis.
    pub fn signature(&self) -> (usize, usize, usize) {
        *self.0.signature.get_or_init(|| {
            let s = symmetric(self.matrix());
            let e = mat::eigvalsh(&scaled(&s, &balance(&s)));
            let limit = self.space().tolerances().rank * e.iter().fold(0.0f64, |m, x| m.max(x.abs()));
            let (p, q) = (e.iter().filter(|x| **x > limit).count(), e.iter().filter(|x| **x < -limit).count());
            (p, q, e.len() - p - q)
        })
    }
    /// True if `b(x, x) > 0` for all `x ≠ 0`.
    pub fn is_positive_definite(&self) -> bool {
        self.signature().0 == self.matrix().nrows()
    }
    /// True if `b(x, x) ≥ 0` for all x.
    pub fn is_positive_semidefinite(&self) -> bool {
        self.signature().1 == 0
    }
    /// True if `b(x, x)` takes both signs.
    pub fn is_indefinite(&self) -> bool {
        self.signature().0 > 0 && self.signature().1 > 0
    }

    // -------------------------------------------------------------------------------------------------------- maps

    /// The form `b(f(x), f(y))` on the input space of a map f.
    pub fn pull_back(&self, f: &Outermorphism) -> Result<Self> {
        require_same_metric(f.output_space(), Some(self.space()))?;
        Self::from_matrix(f.input_space(), &(f.matrix().transpose() * self.matrix() * f.matrix()))
    }
    /// The operator f with `b(x, y) = ⟨x, f(y)⟩`. The metric must not be degenerate.
    pub fn to_operator(&self) -> Result<Outermorphism> {
        if self.space().is_degenerate() {
            return value_err("The metric is degenerate, so the form belongs to no operator.");
        }
        Outermorphism::from_matrix(self.space(), &(self.space().metric_matrix_inverse() * self.matrix()), None)
    }
    /// The bivector B with `⟨x, B·y⟩` equal to the skew part. The metric must not be degenerate.
    pub fn to_bivector(&self) -> Result<Bivector> {
        self.to_operator()?.skew_bivector()
    }
    /// The space with the symmetric part as its metric.
    pub fn to_quadratic_space(&self) -> Result<Space> {
        Space::sylvester_from_metric(&symmetric(self.matrix()))
    }

    // ----------------------------------------------------------------------------------------------- principal axes

    /// The solutions of `b(x, v) = λ m(x, v)` for all x, where b is this symmetric form and m is the metric or a second form.
    ///
    /// m must be symmetric and positive definite. For a stiffness b and a mass m, the vectors are the modes of the vibration and the roots of λ are the
    /// angular frequencies.
    pub fn principal_axes(&self, relative_to: Option<&Self>) -> Result<PrincipalAxes> {
        if !self.is_symmetric() {
            return value_err("Only a symmetric form has principal axes. Use symmetric_part.");
        }
        let (to, back) = match relative_to {
            None => orthonormal_coordinates(self.space())?,
            Some(m) => {
                require_same_metric(self.space(), Some(m.space()))?;
                if !(m.is_symmetric() && m.is_positive_definite()) {
                    return value_err("The second form must be symmetric and positive definite.");
                }
                let m = symmetric(m.matrix());
                let d = m.diagonal().map(|x| 1.0 / x.sqrt());
                let upper = mat::cholesky(&scaled(&m, &d))?.transpose();
                let Some(inverse) = upper.solve_upper_triangular(&mat::eye(d.len())) else {
                    return value_err("The second form must be symmetric and positive definite.");
                };
                (mat::scale_cols(&upper, &d.map(|x| 1.0 / x)), mat::scale_rows(&inverse, &d))
            }
        };
        let (values, vectors) = mat::eigh(&(back.transpose() * self.matrix() * &back));
        Ok(PrincipalAxes { space: self.space().clone(), values, rows: vectors.transpose() * to, vectors: back * vectors })
    }
    /// The nearest symmetric form whose principal values are not below a limit.
    ///
    /// The principal values below the limit are raised to it. Distances are those of the metric or of the second form, as in
    /// [`principal_axes`](Self::principal_axes). A form that is not symmetric first loses its skew part.
    pub fn nearest_positive(&self, lower_limit: f64, relative_to: Option<&Self>) -> Result<Self> {
        let axes = self.symmetric_part()?.principal_axes(relative_to)?;
        axes.with_values(&axes.values.iter().map(|x| x.max(lower_limit)).collect::<Vec<_>>())
    }
}

/// The principal values λ and axes v of a symmetric form, `b(x, v_i) = λ_i m(x, v_i)` with `m(v_i, v_j) = δ_ij`.
#[derive(Debug, Clone)]
pub struct PrincipalAxes {
    space: Space,
    /// The numbers λ in ascending order.
    pub values: Vec<f64>,
    /// The axes, one in each column.
    pub vectors: Mat,
    rows: Mat,
}
impl PrincipalAxes {
    /// The outer product of some axes in a row, for example of those with equal values.
    pub fn subspace(&self, axes: Range<usize>) -> Result<Subspace> {
        if axes.is_empty() || axes.end > self.values.len() {
            return value_err("There are no such axes.");
        }
        self.space.subspace(&mat::col_range(&self.vectors, axes.start, axes.end), 1.0, false)
    }
    /// The form that has these axes.
    pub fn to_form(&self) -> Result<BilinearForm> {
        self.with_values(&self.values)
    }
    /// The form with the same axes and other values.
    pub fn with_values(&self, values: &[f64]) -> Result<BilinearForm> {
        if values.len() != self.values.len() {
            return value_err("Expected one value for each axis.");
        }
        BilinearForm::from_matrix(&self.space, &symmetric(&(self.rows.transpose() * mat::scale_rows(&self.rows, &Vector::from_column_slice(values)))))
    }
}
