//! Vector frames and subspaces of blades (port of `algebra/frames.py`).
use super::algebra::GeometricAlgebra;
use super::maps::{MapSequence, Outermorphism, Versor};
use super::multivector::Multivector;
use crate::error::{value_err, Result};
use crate::kernels::linalg as la;
use crate::kernels::utils as U;
use crate::mat::{self, Mat, Vector};

/// An ordered list of vectors of one algebra.
#[derive(Debug, Clone)]
pub struct VectorFrame {
    vectors: Vec<Multivector>,
}

impl VectorFrame {
    pub fn new(vectors: Vec<Multivector>) -> Result<Self> {
        let Some(first) = vectors.first() else { return value_err("a frame needs at least one vector") };
        if vectors.iter().any(|v| v.algebra() != first.algebra() || !v.is_k_vector(1)) {
            return value_err("a frame consists of vectors of one algebra");
        }
        Ok(VectorFrame { vectors })
    }
    /// One vector for each column.
    pub fn from_matrix(algebra: impl Into<GeometricAlgebra>, matrix: &Mat) -> Result<Self> {
        Self::new(algebra.into().vectors(matrix)?)
    }
    /// The frame of the first n basis vectors.
    pub fn basis(algebra: impl Into<GeometricAlgebra>, n: Option<usize>) -> Result<Self> {
        let algebra = algebra.into();
        Self::new((0..algebra.size(n)?).map(|i| algebra.vector_term(i, 1.0)).collect::<Result<_>>()?)
    }
    pub fn algebra(&self) -> &GeometricAlgebra {
        self.vectors[0].algebra()
    }
    pub fn vectors(&self) -> &[Multivector] {
        &self.vectors
    }
    pub fn len(&self) -> usize {
        self.vectors.len()
    }
    /// Always false: a frame has at least one vector.
    pub fn is_empty(&self) -> bool {
        self.vectors.is_empty()
    }
    fn span_dimension(&self) -> usize {
        self.vectors.iter().map(|v| v.span_dimension()).max().unwrap_or(0)
    }
    /// The vectors as columns.
    pub fn to_matrix(&self, n: Option<usize>) -> Result<Mat> {
        let n = n.or(self.algebra().dimension()).unwrap_or_else(|| self.span_dimension());
        let columns = self.vectors.iter().map(|v| v.to_vector(Some(n))).collect::<Result<Vec<_>>>()?;
        Ok(mat::column_stack(&columns, n))
    }
    /// Inner products in the metric of the algebra.
    pub fn gram_matrix(&self) -> Result<Mat> {
        let f = self.to_matrix(None)?;
        Ok(U::symmetrize(&(f.transpose() * self.algebra().metric_matrix(Some(f.nrows()))? * &f)))
    }
    /// Matrix of the Euclidean angles between the vectors, in radians.
    pub fn euclidean_angles(&self) -> Result<Mat> {
        let mut q = self.to_matrix(None)?;
        for mut c in q.column_iter_mut() {
            let norm = c.norm();
            c /= norm;
        }
        // 2·atan2(|a - b|, |a + b|) keeps small angles accurate.
        let k = q.ncols();
        Ok(Mat::from_fn(k, k, |i, j| 2.0 * (q.column(i) - q.column(j)).norm().atan2((q.column(i) + q.column(j)).norm())))
    }
    /// True if the vectors are orthogonal and square to ±1 in the metric.
    pub fn is_orthonormal(&self, tolerance: f64) -> Result<bool> {
        let g = self.gram_matrix()?;
        Ok((0..g.nrows()).all(|i| (0..g.ncols()).all(|j| (g[(i, j)].abs() - if i == j { 1.0 } else { 0.0 }).abs() <= tolerance)))
    }
    /// The outer product of the vectors; zero if they are dependent.
    pub fn blade(&self) -> Result<Multivector> {
        self.algebra().outer_product(&self.vectors)
    }
    /// Vectors `f^i` in the span of the frame with `f^i · f_j = δ_ij`.
    pub fn reciprocal(&self) -> Result<Self> {
        let f = self.to_matrix(None)?;
        let m = self.algebra().metric_matrix(Some(f.nrows()))?;
        let inverse_gram_product = |q: &Mat| {
            let (lam, v) = mat::eigh(&U::symmetrize(&(q.transpose() * &m * q)));
            let size = lam.iter().fold(mat::max_abs(&m), |s, x| s.max(x.abs()));
            if !lam.iter().all(|x| x.abs() > 1e-12 * size) {
                return None;
            }
            let inverse = Vector::from_iterator(lam.len(), lam.iter().map(|x| 1.0 / x));
            Some(mat::scale_cols(&(q * &v), &inverse) * v.transpose())
        };
        match la::reciprocal_frame(&f, 1e-12, Some(&inverse_gram_product)) {
            Some(x) => Self::from_matrix(self.algebra(), &x),
            None => value_err("the frame is dependent or spans a degenerate subspace"),
        }
    }
    /// The [`GramSchmidtFrame`] of the vectors.
    pub fn gram_schmidt(&self) -> Result<GramSchmidtFrame> {
        GramSchmidtFrame::new(self)
    }
    /// Rotors that take this orthonormal frame to another one, vector by vector.
    pub fn rotors_to(&self, target: &VectorFrame) -> Result<MapSequence> {
        Versor::rotors_from_frames(&self.vectors, &target.vectors)
    }
    /// True if the outer products of both frames have the same orientation.
    pub fn has_same_handedness(&self, other: &VectorFrame) -> Result<bool> {
        let (a, b) = (self.to_matrix(None)?, other.to_matrix(None)?);
        if a.nrows() != a.ncols() || b.nrows() != b.ncols() {
            return value_err("the handedness needs frames of the whole space");
        }
        Ok(mat::det(&a) * mat::det(&b) > 0.0)
    }
    /// The map that takes `e_i` to the i-th vector of the frame.
    pub fn outermorphism(&self) -> Result<Outermorphism> {
        Ok(Outermorphism::new(self.algebra(), &self.to_matrix(None)?))
    }
}

/// Euclidean orthonormal frame of a list of vectors, by a QR factorization with positive diagonal.
///
/// `direction_norms[i]` is the length of the part of vector i that is orthogonal to the vectors before it. For the
/// derivatives of a curve, the ratios of consecutive norms are the [`curvatures`](Self::curvatures), which also scale the
/// [`darboux_blades`](Self::darboux_blades).
#[derive(Debug, Clone)]
pub struct GramSchmidtFrame {
    pub direction_norms: Vector,
    pub unit_directions: VectorFrame,
}

impl GramSchmidtFrame {
    pub fn new(frame: &VectorFrame) -> Result<Self> {
        let (mut q, r) = mat::qr(&frame.to_matrix(Some(frame.len().max(frame.span_dimension())))?);
        for i in 0..frame.len() {
            if r[(i, i)] < 0.0 {
                q.column_mut(i).neg_mut();
            }
        }
        Ok(GramSchmidtFrame { direction_norms: r.diagonal().abs(), unit_directions: VectorFrame::from_matrix(frame.algebra(), &q)? })
    }
    /// The orthogonal vectors: the unit directions times their norms.
    pub fn directions(&self) -> Vec<Multivector> {
        self.unit_directions.vectors.iter().zip(self.direction_norms.iter()).map(|(u, &s)| u.times(s)).collect()
    }
    /// `|d_{i+1}| / |d_i|`.
    pub fn curvatures(&self) -> Vec<f64> {
        self.direction_norms.as_slice().windows(2).map(|d| d[1] / d[0]).collect()
    }
    /// `κ_i u_i ∧ u_{i+1}`.
    pub fn darboux_blades(&self) -> Result<Vec<Multivector>> {
        self.unit_directions.vectors.windows(2).zip(self.curvatures()).map(|(u, k)| Ok(u[0].op(&u[1])?.times(k))).collect()
    }
    /// The sum of the Darboux blades.
    pub fn darboux_bivector(&self) -> Result<Multivector> {
        self.darboux_blades()?.iter().try_fold(self.unit_directions.algebra().zero(), |sum, b| sum.add(b))
    }
}

/// The subspace spanned by a non-null blade A, with the operations of the metric of the algebra.
#[derive(Debug, Clone)]
pub struct BladeSubspace {
    blade: Multivector,
    blade_inverse: Multivector,
    grade: usize,
}

impl BladeSubspace {
    pub fn new(blade: &Multivector) -> Result<Self> {
        if !blade.is_homogeneous() || blade.is_zero() {
            return value_err("a subspace needs a non-zero blade");
        }
        if !(blade.norm_squared().abs() > 1e-14 * blade.enorm_squared()) {
            return value_err("the blade is null, so it has no inverse and no orthogonal projection");
        }
        Ok(BladeSubspace { blade: blade.clone(), blade_inverse: blade.versor_inverse()?, grade: blade.grades(0.0)[0] })
    }
    pub fn blade(&self) -> &Multivector {
        &self.blade
    }
    pub fn blade_inverse(&self) -> &Multivector {
        &self.blade_inverse
    }
    pub fn grade(&self) -> usize {
        self.grade
    }
    /// `(X ⌋ A⁻¹) ⌋ A`.
    pub fn project(&self, x: &Multivector) -> Result<Multivector> {
        x.lcp(&self.blade_inverse)?.lcp(&self.blade)
    }
    /// `X - project(X)`.
    pub fn reject(&self, x: &Multivector) -> Result<Multivector> {
        x.sub(&self.project(x)?)
    }
    /// `(-1)^(x(a+1)) A X A⁻¹` for each grade x: the reflection *in* the subspace, which keeps its vectors.
    pub fn reflect(&self, x: &Multivector) -> Result<Multivector> {
        if self.grade % 2 == 0 {
            return self.versor_product(x);
        }
        self.blade.gp(x)?.gp(&self.blade_inverse)
    }
    /// `A X̂ A⁻¹`.
    pub fn versor_product(&self, x: &Multivector) -> Result<Multivector> {
        self.blade.gp(&x.grade_involution())?.gp(&self.blade_inverse)
    }
    /// `X ⌋ A`.
    pub fn complement(&self, x: &Multivector) -> Result<Multivector> {
        x.lcp(&self.blade)
    }
    /// True if X lies in the algebra of the subspace, to a tolerance relative to the size of X.
    pub fn contains(&self, x: &Multivector, tolerance: f64) -> Result<bool> {
        Ok(self.reject(x)?.enorm() <= tolerance * x.enorm())
    }
}
