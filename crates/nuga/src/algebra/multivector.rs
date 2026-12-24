//! Sparse multivectors (port of `algebra/multivector.py`, C# `XGaFloat64Multivector` and its subclasses).
//!
//! A multivector stores the non-zero coefficients of basis blades (bit masks, see [`super::basis`]) in ascending order
//! of the blade. One type covers what the C# library splits by grade into scalars, vectors, bivectors, k-vectors and
//! graded multivectors.
//!
//! Products never drop small terms: an exact zero is removed, a tiny number is kept. Use
//! [`Multivector::drop_small_terms`] or [`Multivector::is_near_zero`] where rounding noise matters.
use super::algebra::{bit_length, GeometricAlgebra, Terms};
use super::basis::{self, Blade, Product};
use super::form::QuadraticForm;
use crate::error::{NugaError, Result};
use crate::kernels::utils as U;
use crate::mat::{self, Mat, Vector};
use crate::tolerances::MACHINE_EPSILON;

const MAX_DENSE: usize = 20;
const MAX_MATRIX: usize = 12;

fn value<T>(message: impl Into<String>) -> Result<T> {
    Err(NugaError::Value(message.into()))
}

pub(crate) fn check_dense(n: usize) -> Result<()> {
    if n > MAX_DENSE {
        return value(format!("an array of 2**{n} coefficients is too large"));
    }
    Ok(())
}

/// An immutable element of a [`GeometricAlgebra`]. Methods that combine two multivectors return an error if they belong
/// to different algebras.
#[derive(Clone)]
pub struct Multivector {
    algebra: GeometricAlgebra,
    terms: Terms,
}

impl PartialEq for Multivector {
    /// Exact comparison; see [`Multivector::isclose`] for one with tolerances.
    fn eq(&self, other: &Self) -> bool {
        self.algebra == other.algebra && self.terms == other.terms
    }
}
impl std::fmt::Debug for Multivector {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.repr())
    }
}
impl std::fmt::Display for Multivector {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.repr())
    }
}
impl std::ops::Neg for &Multivector {
    type Output = Multivector;
    fn neg(self) -> Multivector {
        self.times(-1.0)
    }
}

impl Multivector {
    // ------------------------------------------------------------------ factories

    /// From an array of `2ⁿ` coefficients indexed by the bit mask of the blade. The algebra can be given as a
    /// [`GeometricAlgebra`], a [`QuadraticForm`] or a [`crate::Space`], here and in the other factories.
    pub fn new(algebra: impl Into<GeometricAlgebra>, coefficients: &[f64]) -> Result<Self> {
        let algebra = algebra.into();
        let size = coefficients.len();
        if !size.is_power_of_two() {
            return value(format!("expected a one-dimensional array of 2**n coefficients, got shape ({size},)"));
        }
        if let Some(n) = algebra.dimension() {
            if n >= usize::BITS as usize || size != 1 << n {
                return value(format!("expected 2**{n} coefficients, got {size}"));
            }
        }
        Ok(algebra.wrap(coefficients.iter().enumerate().map(|(k, &v)| (k as Blade, v)).collect()))
    }

    /// From `(blade, coefficient)` pairs with bit-mask blades. Repeated blades are added.
    pub fn from_terms(algebra: impl Into<GeometricAlgebra>, terms: impl IntoIterator<Item = (Blade, f64)>) -> Result<Self> {
        let algebra = algebra.into();
        let mut t: Terms = terms.into_iter().collect();
        t.sort_by_key(|t| t.0);
        t.dedup_by(|b, a| {
            let same = a.0 == b.0;
            if same {
                a.1 += b.1;
            }
            same
        });
        t.retain(|t| t.1 != 0.0);
        if let Some(last) = bit_length(&t).checked_sub(1) {
            algebra.check_index(last)?;
        }
        Ok(algebra.wrap(t))
    }

    pub(crate) fn raw(algebra: GeometricAlgebra, terms: Terms) -> Self {
        Multivector { algebra, terms }
    }
    fn make(&self, terms: Terms) -> Self {
        self.algebra.wrap(terms)
    }

    /// The multivector 0 of an algebra.
    pub fn zero(algebra: impl Into<GeometricAlgebra>) -> Self {
        algebra.into().zero()
    }
    /// A scalar of an algebra.
    pub fn scalar(algebra: impl Into<GeometricAlgebra>, value: f64) -> Self {
        algebra.into().scalar(value)
    }
    /// The vector with the given coordinates.
    pub fn vector(algebra: impl Into<GeometricAlgebra>, coordinates: &[f64]) -> Result<Self> {
        let algebra = algebra.into();
        if let Some(n) = algebra.dimension() {
            if n != coordinates.len() {
                return value(format!("expected {n} coordinates, got shape ({},)", coordinates.len()));
            }
        }
        algebra.vector(coordinates)
    }
    /// `weight * e_{i1} ∧ e_{i2} ∧ ...` for indices in the order given.
    pub fn basis_blade(algebra: impl Into<GeometricAlgebra>, indices: &[usize], weight: f64) -> Result<Self> {
        algebra.into().blade_term(indices, weight)
    }
    /// `e_0 ∧ ... ∧ e_{n-1}`.
    pub fn pseudoscalar(algebra: impl Into<GeometricAlgebra>, n: Option<usize>) -> Result<Self> {
        algebra.into().pseudoscalar(n)
    }

    // ----------------------------------------------------------------- properties

    /// The algebra of this multivector.
    pub fn algebra(&self) -> &GeometricAlgebra {
        &self.algebra
    }
    /// The [`QuadraticForm`] of an algebra of fixed dimension.
    pub fn space(&self) -> Result<&QuadraticForm> {
        self.algebra.form()
    }
    /// The stored `(blade, coefficient)` pairs in ascending order of the bit mask. No coefficient is zero.
    pub fn terms(&self) -> &[(Blade, f64)] {
        &self.terms
    }
    /// `(basis indices, coefficient)` pairs, sorted by grade and blade.
    pub fn indexed_terms(&self) -> Vec<(Vec<usize>, f64)> {
        let mut t = self.terms.clone();
        t.sort_by_key(|t| (basis::grade_of(t.0), t.0));
        t.into_iter().map(|(b, v)| (basis::indices_of(b), v)).collect()
    }
    /// Number of stored terms.
    pub fn len(&self) -> usize {
        self.terms.len()
    }
    /// True if no term is stored, which means that the multivector is exactly zero.
    pub fn is_empty(&self) -> bool {
        self.terms.is_empty()
    }
    /// True if no term is stored. This test is exact.
    pub fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }
    fn blade_coefficient(&self, blade: Blade) -> f64 {
        self.terms.binary_search_by_key(&blade, |t| t.0).map_or(0.0, |i| self.terms[i].1)
    }
    /// Coefficient of `e_{i1} ∧ e_{i2} ∧ ...` for indices in any order; the empty list gives the scalar part.
    pub fn get(&self, indices: &[usize]) -> f64 {
        match basis::blade_of(indices) {
            Ok((sign, blade)) if sign != 0 => sign as f64 * self.blade_coefficient(blade),
            _ => 0.0,
        }
    }
    /// One more than the largest basis index in use (C# `VSpaceDimensions`).
    pub fn span_dimension(&self) -> usize {
        bit_length(&self.terms)
    }
    /// The coefficient of grade 0.
    pub fn scalar_part(&self) -> f64 {
        self.blade_coefficient(0)
    }
    /// Coordinates of the grade-1 part.
    pub fn vector_part(&self) -> Vector {
        let n = self.dense_size(None).expect("a stored multivector fits its algebra");
        self.to_vector(Some(n)).expect("the size was checked")
    }
    /// All `2ⁿ` coefficients, for an algebra of fixed dimension.
    pub fn coefficients(&self) -> Result<Vec<f64>> {
        self.to_array(None)
    }
    /// Grades with a coefficient whose magnitude exceeds `tol`.
    pub fn grades(&self, tol: f64) -> Vec<usize> {
        let mut g: Vec<usize> = self.terms.iter().filter(|t| t.1.abs() > tol).map(|t| basis::grade_of(t.0)).collect();
        g.sort_unstable();
        g.dedup();
        g
    }
    /// True if all terms have the given grade. Zero counts as every grade.
    pub fn is_k_vector(&self, grade: usize) -> bool {
        self.terms.iter().all(|t| basis::grade_of(t.0) == grade)
    }
    /// True if all terms have the same grade.
    pub fn is_homogeneous(&self) -> bool {
        self.terms.windows(2).all(|t| basis::grade_of(t[0].0) == basis::grade_of(t[1].0))
    }
    /// True if all grades are even.
    pub fn is_even(&self) -> bool {
        self.terms.iter().all(|t| basis::grade_of(t.0) % 2 == 0)
    }
    /// True if all grades are odd.
    pub fn is_odd(&self) -> bool {
        self.terms.iter().all(|t| basis::grade_of(t.0) % 2 == 1)
    }
    pub(crate) fn dense_size(&self, n: Option<usize>) -> Result<usize> {
        let used = self.span_dimension();
        let n = n.or(self.algebra.dimension()).unwrap_or(used);
        if n < used {
            return value(format!("the multivector uses basis index {}, so n = {n} is too small", used - 1));
        }
        Ok(n)
    }

    // ---------------------------------------------------------------- conversions

    /// All `2ⁿ` coefficients, indexed by the bit mask of the blade.
    pub fn to_array(&self, n: Option<usize>) -> Result<Vec<f64>> {
        let n = self.dense_size(n)?;
        check_dense(n)?;
        let mut c = vec![0.0; 1 << n];
        for &(k, v) in &self.terms {
            c[k as usize] = v;
        }
        Ok(c)
    }
    /// Coordinates of the grade-1 part.
    pub fn to_vector(&self, n: Option<usize>) -> Result<Vector> {
        let mut x = Vector::zeros(self.dense_size(n)?);
        for &(k, v) in &self.terms {
            if basis::grade_of(k) == 1 {
                x[k.trailing_zeros() as usize] = v;
            }
        }
        Ok(x)
    }
    /// The skew matrix C of the grade-2 part `Σ_{i<j} C[i, j] e_i ∧ e_j`, as in [`crate::bivectors`].
    pub fn to_skew_matrix(&self, n: Option<usize>) -> Result<Mat> {
        let n = self.dense_size(n)?;
        let mut c = Mat::zeros(n, n);
        for &(k, v) in &self.terms {
            if basis::grade_of(k) == 2 {
                let idx = basis::indices_of(k);
                c[(idx[0], idx[1])] = v;
                c[(idx[1], idx[0])] = -v;
            }
        }
        Ok(c)
    }
    /// The same coefficients on the outer-product basis of another algebra.
    pub fn in_algebra(&self, algebra: impl Into<GeometricAlgebra>) -> Result<Self> {
        Self::from_terms(algebra, self.terms.iter().copied())
    }

    // ------------------------------------------------------------- parts of terms

    /// Terms for which `predicate(blade, coefficient)` is true.
    pub fn part(&self, predicate: impl Fn(Blade, f64) -> bool) -> Self {
        self.make(self.terms.iter().copied().filter(|&(b, v)| predicate(b, v)).collect())
    }
    /// Grade projection `<X>_k`.
    pub fn grade(&self, k: usize) -> Self {
        self.part(|b, _| basis::grade_of(b) == k)
    }
    /// The terms of even grade.
    pub fn even_part(&self) -> Self {
        self.part(|b, _| basis::grade_of(b) % 2 == 0)
    }
    /// The terms of odd grade.
    pub fn odd_part(&self) -> Self {
        self.part(|b, _| basis::grade_of(b) % 2 == 1)
    }
    /// Remove terms with `|coefficient| <= tolerance` (absolute).
    pub fn drop_small_terms(&self, tolerance: f64) -> Self {
        self.part(|_, v| v.abs() > tolerance)
    }
    /// Every stored coefficient `c` replaced by `f(c)`.
    pub fn map_coefficients(&self, f: impl Fn(f64) -> f64) -> Self {
        self.make(self.terms.iter().map(|&(b, v)| (b, f(v))).collect())
    }

    // ---------------------------------------------------------------- involutions

    fn signed(&self, sign: impl Fn(usize) -> f64) -> Self {
        self.make(self.terms.iter().map(|&(b, v)| (b, sign(basis::grade_of(b)) * v)).collect())
    }
    /// Grade k is multiplied by `(-1)^(k(k-1)/2)`.
    pub fn reverse(&self) -> Self {
        self.signed(basis::reverse_sign)
    }
    /// Grade k is multiplied by `(-1)^k`.
    pub fn grade_involution(&self) -> Self {
        self.signed(basis::grade_involution_sign)
    }
    /// Grade k is multiplied by `(-1)^(k(k+1)/2)`.
    pub fn clifford_conjugate(&self) -> Self {
        self.signed(basis::clifford_conjugate_sign)
    }

    // --------------------------------------------------------------------- norms

    /// `X ∗ ~X` in the metric. It can be negative, or zero for a non-zero X.
    pub fn norm_squared(&self) -> f64 {
        self.product_terms(Product::Sp, &self.reverse(), false, None).scalar_part()
    }
    /// `sqrt(|X ∗ ~X|)`.
    pub fn norm(&self) -> f64 {
        self.norm_squared().abs().sqrt()
    }
    /// Sum of the squared coefficients. It does not depend on the metric.
    pub fn enorm_squared(&self) -> f64 {
        U::neumaier_sum(&self.terms.iter().map(|t| t.1 * t.1).collect::<Vec<_>>())
    }
    /// Euclidean norm of the coefficients.
    pub fn enorm(&self) -> f64 {
        U::safe_norm(&Vector::from_iterator(self.terms.len(), self.terms.iter().map(|t| t.1)))
    }
    /// `X / norm`; an error for a null or zero multivector.
    pub fn normalized(&self) -> Result<Self> {
        let n = self.norm();
        if !(n > 0.0) {
            return value("a null multivector has no normalized form");
        }
        Ok(self.divide(n))
    }
    /// `X / enorm`.
    pub fn enormalized(&self) -> Result<Self> {
        let n = self.enorm();
        if !(n > 0.0) {
            return value("the zero multivector has no normalized form");
        }
        Ok(self.divide(n))
    }

    // ------------------------------------------------------------------- products

    fn check_same_algebra(&self, other: &Self) -> Result<()> {
        if self.algebra != other.algebra {
            return value("multivectors belong to different algebras");
        }
        Ok(())
    }
    fn product_terms(&self, kind: Product, other: &Self, euclidean: bool, commuting: Option<bool>) -> Self {
        self.make(self.algebra.terms_product(kind, &self.terms, &other.terms, euclidean, commuting))
    }
    /// Any product by its kind. With `euclidean` all basis vectors are taken as orthonormal, whatever the metric.
    pub fn product(&self, kind: Product, other: &Self, euclidean: bool) -> Result<Self> {
        self.check_same_algebra(other)?;
        Ok(self.product_terms(kind, other, euclidean, None))
    }

    /// Geometric product.
    pub fn gp(&self, other: &Self) -> Result<Self> {
        self.product(Product::Gp, other, false)
    }
    /// Outer product `A ∧ B`.
    pub fn op(&self, other: &Self) -> Result<Self> {
        self.product(Product::Op, other, false)
    }
    /// Left contraction `A ⌋ B = Σ <A_r B_s>_{s-r}`.
    pub fn lcp(&self, other: &Self) -> Result<Self> {
        self.product(Product::Lcp, other, false)
    }
    /// Right contraction `A ⌊ B = Σ <A_r B_s>_{r-s}`.
    pub fn rcp(&self, other: &Self) -> Result<Self> {
        self.product(Product::Rcp, other, false)
    }
    /// Scalar product `A ∗ B = <A B>_0`.
    pub fn sp(&self, other: &Self) -> Result<f64> {
        Ok(self.product(Product::Sp, other, false)?.scalar_part())
    }
    /// Fat-dot product `Σ <A_r B_s>_{|r-s|}`.
    pub fn fdp(&self, other: &Self) -> Result<Self> {
        self.product(Product::Fdp, other, false)
    }
    /// Hestenes inner product: the fat-dot product without the scalar parts.
    pub fn hip(&self, other: &Self) -> Result<Self> {
        self.product(Product::Hip, other, false)
    }
    /// Commutator product `(AB - BA)/2`.
    pub fn cp(&self, other: &Self) -> Result<Self> {
        if !self.algebra.is_orthogonal() {
            return Ok(self.gp(other)?.sub(&other.gp(self)?)?.times(0.5));
        }
        self.check_same_algebra(other)?;
        Ok(self.product_terms(Product::Gp, other, false, Some(false)))
    }
    /// Anti-commutator product `(AB + BA)/2`.
    pub fn acp(&self, other: &Self) -> Result<Self> {
        if !self.algebra.is_orthogonal() {
            return Ok(self.gp(other)?.add(&other.gp(self)?)?.times(0.5));
        }
        self.check_same_algebra(other)?;
        Ok(self.product_terms(Product::Gp, other, false, Some(true)))
    }

    // The same products with all basis vectors orthonormal, whatever the metric of the algebra.

    /// Geometric product in the Euclidean metric.
    pub fn egp(&self, other: &Self) -> Result<Self> {
        self.product(Product::Gp, other, true)
    }
    /// Left contraction in the Euclidean metric.
    pub fn elcp(&self, other: &Self) -> Result<Self> {
        self.product(Product::Lcp, other, true)
    }
    /// Right contraction in the Euclidean metric.
    pub fn ercp(&self, other: &Self) -> Result<Self> {
        self.product(Product::Rcp, other, true)
    }
    /// Scalar product in the Euclidean metric.
    pub fn esp(&self, other: &Self) -> Result<f64> {
        Ok(self.product(Product::Sp, other, true)?.scalar_part())
    }
    /// Fat-dot product in the Euclidean metric.
    pub fn efdp(&self, other: &Self) -> Result<Self> {
        self.product(Product::Fdp, other, true)
    }
    /// Hestenes inner product in the Euclidean metric.
    pub fn ehip(&self, other: &Self) -> Result<Self> {
        self.product(Product::Hip, other, true)
    }
    /// Commutator product in the Euclidean metric.
    pub fn ecp(&self, other: &Self) -> Result<Self> {
        self.check_same_algebra(other)?;
        Ok(self.product_terms(Product::Gp, other, true, Some(false)))
    }
    /// Anti-commutator product in the Euclidean metric.
    pub fn eacp(&self, other: &Self) -> Result<Self> {
        self.check_same_algebra(other)?;
        Ok(self.product_terms(Product::Gp, other, true, Some(true)))
    }

    /// The same as [`gp`](Self::gp).
    pub fn geometric_product(&self, other: &Self) -> Result<Self> {
        self.gp(other)
    }
    /// The same as [`op`](Self::op).
    pub fn outer_product(&self, other: &Self) -> Result<Self> {
        self.op(other)
    }
    /// The same as [`lcp`](Self::lcp).
    pub fn left_contraction(&self, other: &Self) -> Result<Self> {
        self.lcp(other)
    }
    /// The same as [`rcp`](Self::rcp).
    pub fn right_contraction(&self, other: &Self) -> Result<Self> {
        self.rcp(other)
    }
    /// The same as [`sp`](Self::sp).
    pub fn scalar_product(&self, other: &Self) -> Result<f64> {
        self.sp(other)
    }
    /// The same as [`cp`](Self::cp).
    pub fn commutator(&self, other: &Self) -> Result<Self> {
        self.cp(other)
    }
    /// The same as [`acp`](Self::acp).
    pub fn anti_commutator(&self, other: &Self) -> Result<Self> {
        self.acp(other)
    }

    // --------------------------------------------------- inverses, powers, duals

    /// `~X / (X ~X)` for a versor or blade. Only the scalar part of `X ~X` is looked at.
    pub fn versor_inverse(&self) -> Result<Self> {
        let s = self.norm_squared();
        if s == 0.0 || !(1.0 / s).is_finite() {
            return value("a null multivector has no inverse");
        }
        Ok(self.reverse().divide(s))
    }
    /// `~X / |X|²` with the Euclidean coefficient norm. For a versor or blade of a Euclidean metric this is the inverse;
    /// in other metrics it is only a pseudo-inverse that always exists for `X ≠ 0`.
    pub fn hermitian_inverse(&self) -> Result<Self> {
        let s = self.enorm_squared();
        if s == 0.0 {
            return value("the zero multivector has no inverse");
        }
        Ok(self.reverse().divide(s))
    }
    /// Inverse of any invertible multivector, by solving `X Y = 1` as a linear system.
    ///
    /// Only the basis vectors in use enter the system, up to 12 of them.
    pub fn inverse_by_matrix(&self) -> Result<Self> {
        let idx = basis::indices_of(self.terms.iter().fold(0, |used, t| used | t.0));
        if self.is_zero() {
            return value("the zero multivector has no inverse");
        }
        if idx.len() > MAX_MATRIX {
            return value(format!("more than {MAX_MATRIX} basis vectors"));
        }
        let size = 1usize << idx.len();
        // The blades of the vectors in use are in ascending order, so a position can be found by bisection.
        let blades: Vec<Blade> = (0..size).map(|m| idx.iter().enumerate().filter(|(j, _)| m >> j & 1 == 1).fold(0, |b, (_, &i)| b | 1 << i)).collect();
        let mut a = Mat::zeros(size, size);
        for (j, &b) in blades.iter().enumerate() {
            for (k, v) in self.gp(&self.make(vec![(b, 1.0)]))?.terms {
                let Ok(position) = blades.binary_search(&k) else {
                    return value("the metric couples the basis vectors in use to others");
                };
                a[(position, j)] = v;
            }
        }
        let mut rhs = Vector::zeros(size);
        rhs[0] = 1.0;
        let s = mat::singular_values(&a);
        if !(s[size - 1] > 8.0 * size as f64 * MACHINE_EPSILON * s[0]) {
            return value("multivector is not invertible");
        }
        let mut y = mat::solve_vec(&a, &rhs)?;
        y += mat::solve_vec(&a, &(&rhs - &a * &y))?; // one step of iterative refinement
        let cut = MACHINE_EPSILON * y.norm();
        Ok(self.make(blades.into_iter().zip(y.iter().copied()).filter(|t| t.1.abs() > cut).collect()))
    }
    /// `Y` with `X Y = Y X = 1`. Uses [`versor_inverse`](Self::versor_inverse) when `X ~X` is a scalar, and
    /// [`inverse_by_matrix`](Self::inverse_by_matrix) otherwise. An error if X is not invertible.
    pub fn inverse(&self) -> Result<Self> {
        let p = self.gp(&self.reverse())?;
        let s = p.scalar_part();
        let size = self.enorm_squared().max(p.enorm());
        let rest = p.part(|b, _| b != 0).enorm();
        let is_null = !(s.abs() > 1e-12 * size);
        if is_null && (rest <= 1e-12 * s.abs() || rest <= 1e-12 * size) {
            return value("multivector is not invertible: it is null");
        }
        if rest <= 1e-12 * s.abs() {
            return Ok(self.reverse().divide(s));
        }
        self.inverse_by_matrix()
    }
    /// Integer power with the geometric product; negative powers use [`inverse`](Self::inverse).
    pub fn powi(&self, n: i32) -> Result<Self> {
        let mut base = if n >= 0 { self.clone() } else { self.inverse()? };
        let mut n = n.unsigned_abs();
        let mut result = self.algebra.scalar(1.0);
        while n > 0 {
            if n & 1 == 1 {
                result = result.gp(&base)?;
            }
            n >>= 1;
            if n > 0 {
                base = base.gp(&base)?;
            }
        }
        Ok(result)
    }
    /// `X ⌋ I⁻¹` with I the pseudoscalar of the first n basis vectors. Not defined for a degenerate metric.
    pub fn dual(&self, n: Option<usize>) -> Result<Self> {
        self.lcp(&self.algebra.pseudoscalar_inverse(n)?)
    }
    /// `X ⌋ I`, the inverse of [`dual`](Self::dual).
    pub fn undual(&self, n: Option<usize>) -> Result<Self> {
        self.lcp(&self.algebra.pseudoscalar(n)?)
    }
    /// The dual in the Euclidean metric. Defined for every metric of the algebra.
    pub fn edual(&self, n: Option<usize>) -> Result<Self> {
        self.elcp(&self.algebra.pseudoscalar(n)?.reverse())
    }
    /// The inverse of [`edual`](Self::edual).
    pub fn eundual(&self, n: Option<usize>) -> Result<Self> {
        self.elcp(&self.algebra.pseudoscalar(n)?)
    }

    // ------------------------------------------------------------------ functions

    /// `X²` if it is a scalar, else `None`.
    fn scalar_square(&self) -> Result<Option<f64>> {
        let square = self.gp(self)?;
        let rest = square.part(|b, _| b != 0).enorm();
        // Dropping the rest N of X² changes exp(X) by about N/2, so N is compared with the size of exp(X), which is at
        // least 1. Two nearly parallel vectors give a tiny blade whose square is mostly rounding error.
        Ok((rest <= 8.0 * MACHINE_EPSILON * self.enorm_squared().max(1.0)).then(|| square.scalar_part()))
    }
    /// `exp(X)` for the geometric product.
    ///
    /// A scalar part becomes a factor, a term with scalar square (such as a 2-blade) has a closed form, and everything
    /// else uses the Taylor series with scaling and squaring.
    pub fn exp(&self) -> Result<Self> {
        let factor = self.scalar_part().exp();
        let x = self.part(|b, _| b != 0);
        let Some(square) = x.scalar_square()? else {
            return Ok(x.exp_by_taylor(MACHINE_EPSILON)?.times(factor));
        };
        let a = square.abs().sqrt();
        let (c, f) = if square < 0.0 {
            (a.cos(), a.sin() / a)
        } else if square > 0.0 {
            (a.cosh(), a.sinh() / a)
        } else {
            (1.0, 1.0)
        };
        Ok(x.times(f).add_scalar(c).times(factor))
    }
    fn power_series(&self, first: usize, step: usize, ratio: impl Fn(f64) -> f64, tolerance: f64) -> Result<Self> {
        // The sum stops when a term is negligible against the partial sum, which also ends it for nilpotent arguments,
        // whose powers become exactly zero.
        let base = if step == 1 { self.clone() } else { self.gp(self)? };
        let mut power = if first == 0 { self.algebra.scalar(1.0) } else { self.clone() };
        let (mut c, mut total) = (1.0, power.clone());
        for n in 1..=300 {
            c *= ratio(n as f64);
            power = base.gp(&power)?;
            let term = power.times(c);
            total = total.add(&term)?;
            if term.enorm() <= tolerance * total.enorm().max(1.0) {
                return Ok(total);
            }
        }
        Err(NugaError::Runtime("the power series did not converge".into()))
    }
    /// `exp(X/2^s)^(2^s)` with `|X/2^s| <= 1/2`.
    pub fn exp_by_taylor(&self, tolerance: f64) -> Result<Self> {
        let m = self.enorm();
        if !m.is_finite() {
            return value("the exponential needs finite coefficients");
        }
        let s = if m > 0.5 { (2.0 * m).log2().ceil().max(0.0) as i32 } else { 0 };
        let mut r = self.times(0.5f64.powi(s)).power_series(0, 1, |n| 1.0 / n, tolerance * 1e-3)?;
        for _ in 0..s {
            r = r.gp(&r)?;
        }
        Ok(r)
    }
    /// `X - X³/3! + ...`.
    pub fn sin(&self) -> Result<Self> {
        self.power_series(1, 2, |n| -1.0 / (2.0 * n * (2.0 * n + 1.0)), MACHINE_EPSILON)
    }
    /// `1 - X²/2! + ...`.
    pub fn cos(&self) -> Result<Self> {
        self.power_series(0, 2, |n| -1.0 / ((2.0 * n - 1.0) * 2.0 * n), MACHINE_EPSILON)
    }
    /// `X + X³/3! + ...`.
    pub fn sinh(&self) -> Result<Self> {
        self.power_series(1, 2, |n| 1.0 / (2.0 * n * (2.0 * n + 1.0)), MACHINE_EPSILON)
    }
    /// `1 + X²/2! + ...`.
    pub fn cosh(&self) -> Result<Self> {
        self.power_series(0, 2, |n| 1.0 / ((2.0 * n - 1.0) * 2.0 * n), MACHINE_EPSILON)
    }

    // -------------------------------------------------------- products as matrices

    /// Matrix of `Y -> product(X, Y)` on arrays of [`to_array`](Self::to_array).
    pub fn left_product_matrix(&self, kind: Product, n: Option<usize>) -> Result<Mat> {
        self.product_matrix(n, |y| self.product(kind, y, false))
    }
    /// Matrix of `Y -> product(Y, X)`.
    pub fn right_product_matrix(&self, kind: Product, n: Option<usize>) -> Result<Mat> {
        self.product_matrix(n, |y| y.product(kind, self, false))
    }
    fn product_matrix(&self, n: Option<usize>, f: impl Fn(&Self) -> Result<Self>) -> Result<Mat> {
        let n = self.dense_size(n)?;
        if n > MAX_MATRIX {
            return value(format!("product matrices are limited to {MAX_MATRIX} basis vectors"));
        }
        let mut m = Mat::zeros(1 << n, 1 << n);
        for j in 0..1usize << n {
            m.column_mut(j).copy_from_slice(&f(&self.make(vec![(j as Blade, 1.0)]))?.to_array(Some(n))?);
        }
        Ok(m)
    }

    // ----------------------------------------------------------------- comparisons

    /// True if all coefficients are at most `tolerance` in magnitude (absolute).
    pub fn is_near_zero(&self, tolerance: f64) -> bool {
        self.terms.iter().all(|t| t.1.abs() <= tolerance)
    }
    /// True if every coefficient differs by at most `atol + rtol · |coefficient of other|`.
    pub fn isclose(&self, other: &Self, rtol: f64, atol: f64) -> bool {
        let close = |b: Blade| (self.blade_coefficient(b) - other.blade_coefficient(b)).abs() <= atol + rtol * other.blade_coefficient(b).abs();
        self.algebra == other.algebra && self.terms.iter().chain(&other.terms).all(|t| close(t.0))
    }
    /// True if both have the same algebra and the same coefficients. The same as `==`.
    pub fn exactly_equals(&self, other: &Self) -> bool {
        self == other
    }
    /// True if X is a k-vector that is the outer product of k vectors.
    pub fn is_blade(&self, tolerance: f64) -> bool {
        super::convert::blade_factors(self, tolerance).is_ok()
    }
    /// True if X has one parity, `X ~X` is a non-zero scalar, and X maps vectors to vectors.
    pub fn is_versor(&self, tolerance: f64) -> bool {
        if self.is_zero() || !(self.is_even() || self.is_odd()) {
            return false;
        }
        let limit = tolerance * self.enorm_squared();
        let right = self.reverse();
        let p = self.product_terms(Product::Gp, &right, false, None);
        if !(p.scalar_part().abs() > limit) || p.part(|b, _| b != 0).enorm() > limit {
            return false;
        }
        (0..self.span_dimension()).all(|i| {
            let y = self.product_terms(Product::Gp, &self.make(vec![(1 << i, 1.0)]), false, None).product_terms(Product::Gp, &right, false, None);
            y.part(|b, _| basis::grade_of(b) != 1).enorm() <= limit
        })
    }

    // ----------------------------------------------------------------- operators

    fn combine(&self, other: &Self, factor: f64) -> Result<Self> {
        self.check_same_algebra(other)?;
        let (a, b) = (&self.terms, &other.terms);
        let mut out = Vec::with_capacity(a.len() + b.len());
        let (mut i, mut j) = (0, 0);
        while i < a.len() || j < b.len() {
            if j == b.len() || (i < a.len() && a[i].0 < b[j].0) {
                out.push(a[i]);
                i += 1;
            } else if i == a.len() || b[j].0 < a[i].0 {
                out.push((b[j].0, factor * b[j].1));
                j += 1;
            } else {
                out.push((a[i].0, a[i].1 + factor * b[j].1));
                i += 1;
                j += 1;
            }
        }
        Ok(self.make(out))
    }
    /// `X + Y`.
    pub fn add(&self, other: &Self) -> Result<Self> {
        self.combine(other, 1.0)
    }
    /// `X - Y`.
    pub fn sub(&self, other: &Self) -> Result<Self> {
        self.combine(other, -1.0)
    }
    /// `X + s`.
    pub fn add_scalar(&self, s: f64) -> Self {
        self.add(&self.algebra.scalar(s)).expect("both operands have the same algebra")
    }
    /// `-X`.
    pub fn neg(&self) -> Self {
        self.times(-1.0)
    }
    /// `s X`.
    pub fn times(&self, s: f64) -> Self {
        self.map_coefficients(|v| v * s)
    }
    /// `X / s`.
    pub fn divide(&self, s: f64) -> Self {
        self.map_coefficients(|v| v / s)
    }

    // ------------------------------------------------------------------------ text

    /// `Multivector(1*e0 + 2*e01 …)` with Python's `%g` numbers.
    pub fn repr(&self) -> String {
        let terms: Vec<String> = self
            .indexed_terms()
            .iter()
            .map(|(idx, v)| {
                let number = crate::subspaces::fmt_g6(*v);
                if idx.is_empty() {
                    return number;
                }
                format!("{number}*{}", basis::blade_name(idx.iter().fold(0, |b, &i| b | 1 << i)))
            })
            .collect();
        format!("Multivector({})", if terms.is_empty() { "0".to_string() } else { terms.join(" + ") })
    }
    /// LaTeX text such as `2 + 3 \boldsymbol{e}_{0,2}`. `basis_subscripts` replaces the indices in the names.
    pub fn to_latex(&self, basis_subscripts: Option<&[&str]>) -> String {
        let mut text = String::new();
        for (idx, v) in self.indexed_terms() {
            let names: Vec<String> = idx
                .iter()
                .map(|&i| basis_subscripts.and_then(|s| s.get(i)).map_or_else(|| i.to_string(), |s| s.to_string()))
                .collect();
            if !text.is_empty() {
                text.push_str(if v < 0.0 { " - " } else { " + " });
            } else if v < 0.0 {
                text.push('-');
            }
            text.push_str(&crate::subspaces::fmt_g(v.abs(), 10, false));
            if !idx.is_empty() {
                text.push_str(&format!(r" \boldsymbol{{e}}_{{{}}}", names.join(",")));
            }
        }
        if text.is_empty() { "0".into() } else { text }
    }
}
