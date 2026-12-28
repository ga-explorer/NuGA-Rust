//! Alternating forms `ω(v_1, …, v_k)` (port of `forms/alternating.py`).
use super::BilinearForm;
use crate::algebra::{GeometricAlgebra, Multivector};
use crate::calculus::{outermorphism, MultivectorJet, Truncation};
use crate::error::{value_err, Result};
use crate::mat::{self, Mat};
use crate::{Outermorphism, Space};

/// A number `ω(v_1, …, v_k)` that is linear in k vectors and changes its sign when two of them change places.
///
/// A form of degree 1 is a linear form, and one of degree 0 is a number. The components are the values for the basis vectors, `ω_ij… = ω(e_i, e_j, …)`. They
/// are stored as the coefficients of a k-vector, but the values do not depend on a metric. So the forms work in every algebra, including the degenerate ones
/// of PGA. Only the methods for vectors, inner products and the Hodge dual need the metric.
///
/// ```
/// use nuga::{algebra::GeometricAlgebra, forms::AlternatingForm};
/// let ga = GeometricAlgebra::from_signature(3, 0, 0)?;
/// let area = AlternatingForm::coordinate(&ga, &[0, 1])?;            // dx ∧ dy
/// let (u, v) = (ga.vector(&[2.0, 0.0, 5.0])?, ga.vector(&[1.0, 3.0, 0.0])?);
/// assert_eq!(area.evaluate(&[&u, &v])?, 6.0);
/// assert_eq!(area.evaluate(&[&v, &u])?, -6.0);
/// # Ok::<(), nuga::NugaError>(())
/// ```
#[derive(Clone, Debug)]
pub struct AlternatingForm {
    degree: usize,
    components: Multivector,
}

impl AlternatingForm {
    /// The form with the coefficients of a k-vector as its components.
    pub fn new(components: Multivector, degree: usize) -> Result<Self> {
        if !components.is_k_vector(degree) {
            return value_err("the components of a form have one grade, its degree");
        }
        if components.algebra().dimension().is_some_and(|n| degree > n) {
            return value_err("the degree is between 0 and the dimension");
        }
        Ok(AlternatingForm { degree, components })
    }
    /// The linear form `v ↦ Σ c_i v^i`.
    pub fn linear(algebra: impl Into<GeometricAlgebra>, coefficients: &[f64]) -> Result<Self> {
        Self::new(algebra.into().vector(coefficients)?, 1)
    }
    /// The form with the given values `ω(e_i, e_j, …)`. For each set of basis vectors give one order.
    pub fn from_components(algebra: impl Into<GeometricAlgebra>, degree: usize, components: &[(&[usize], f64)]) -> Result<Self> {
        let algebra = algebra.into();
        let mut total = algebra.zero();
        for &(index, value) in components {
            if index.len() != degree || index.iter().enumerate().any(|(k, i)| index[..k].contains(i)) {
                return value_err(format!("expected {degree} different basis vectors, got {index:?}"));
            }
            total = total.add(&algebra.blade_term(index, value)?)?;
        }
        Self::new(total, degree)
    }
    /// `dx^i ∧ dx^j ∧ …`, which is 1 for the basis vectors `e_i, e_j, …`.
    pub fn coordinate(algebra: impl Into<GeometricAlgebra>, indices: &[usize]) -> Result<Self> {
        Self::from_components(algebra, indices.len(), &[(indices, 1.0)])
    }
    /// The signed volume of n vectors in the metric.
    pub fn volume(algebra: impl Into<GeometricAlgebra>) -> Result<Self> {
        let volume = volume_components(&algebra.into())?;
        let n = volume.algebra().dimension().unwrap_or(0);
        Self::new(volume, n)
    }
    /// The form with the inner products as its values. A vector a gives `v ↦ a·v`, and a blade `a ∧ b ∧ …` gives the determinant of the inner products.
    pub fn from_multivector(x: &Multivector, degree: usize) -> Result<Self> {
        Self::new(plain(x, lower)?, degree)
    }
    /// The skew part of a bilinear form.
    pub fn from_bilinear(form: &BilinearForm) -> Result<Self> {
        let b = form.matrix();
        Self::new(GeometricAlgebra::from_space(form.space()).bivector(&((b - b.transpose()) * 0.5))?, 2)
    }

    // ---------------------------------------------------------------------------------------------- values and products

    /// The number of vectors.
    pub fn degree(&self) -> usize {
        self.degree
    }
    /// The values for the basis vectors, as the coefficients of a k-vector.
    pub fn components(&self) -> &Multivector {
        &self.components
    }
    pub fn algebra(&self) -> &GeometricAlgebra {
        self.components.algebra()
    }
    /// The component `ω(e_i, e_j, …)`.
    pub fn get(&self, indices: &[usize]) -> f64 {
        self.components.get(indices)
    }
    /// `ω(v_1, …, v_k)`.
    pub fn evaluate(&self, vectors: &[&Multivector]) -> Result<f64> {
        if vectors.len() != self.degree {
            return value_err(format!("expected {} vectors", self.degree));
        }
        self.evaluate_blade(&self.algebra().outer_product(vectors.iter().copied())?)
    }
    /// The value for the vectors of a k-vector `v_1 ∧ … ∧ v_k`.
    pub fn evaluate_blade(&self, blade: &Multivector) -> Result<f64> {
        self.components.reverse().esp(blade)
    }
    /// `α ∧ β`. For two linear forms `(α ∧ β)(u, v) = α(u) β(v) − α(v) β(u)`.
    pub fn wedge(&self, other: &Self) -> Result<Self> {
        let degree = self.degree + other.degree;
        Self::new(self.components.op(&other.components)?, self.algebra().dimension().map_or(degree, |n| degree.min(n)))
    }
    /// `ι_v ω`, the form `(v_2, …, v_k) ↦ ω(v, v_2, …, v_k)`.
    pub fn interior(&self, vector: &Multivector) -> Result<Self> {
        if self.degree == 0 {
            return value_err("a form of degree 0 has no interior product");
        }
        Self::new(vector.elcp(&self.components)?, self.degree - 1)
    }
    /// `(f*ω)(v_1, …) = ω(f(v_1), …)` for the linear map with the given matrix, from the vectors of `algebra` to those of this form. It uses the transpose of
    /// the matrix, not the adjoint, so it works in degenerate metrics.
    pub fn pull_back_by_matrix(&self, matrix: &Mat, algebra: impl Into<GeometricAlgebra>) -> Result<Self> {
        let algebra = algebra.into();
        if self.algebra().dimension() != Some(matrix.nrows()) || algebra.dimension() != Some(matrix.ncols()) {
            return value_err("the matrix does not fit the two spaces");
        }
        let rows = algebra.vectors(&matrix.transpose())?;
        Self::new(plain(&self.components, |x| outermorphism(&constants(x, &rows), x))?, self.degree)
    }
    /// The pullback along an outermorphism into the space of this form.
    pub fn pull_back(&self, f: &Outermorphism) -> Result<Self> {
        self.pull_back_by_matrix(f.matrix(), f.input_space())
    }

    fn same_degree(&self, other: &Self) -> Result<()> {
        if self.degree == other.degree { Ok(()) } else { value_err("the forms have different degrees") }
    }
    pub fn add(&self, other: &Self) -> Result<Self> {
        self.same_degree(other)?;
        Self::new(self.components.add(&other.components)?, self.degree)
    }
    pub fn sub(&self, other: &Self) -> Result<Self> {
        self.same_degree(other)?;
        Self::new(self.components.sub(&other.components)?, self.degree)
    }
    pub fn times(&self, factor: f64) -> Self {
        AlternatingForm { degree: self.degree, components: self.components.times(factor) }
    }
    /// Whether the components are equal within a tolerance.
    pub fn isclose(&self, other: &Self, rtol: f64, atol: f64) -> bool {
        self.degree == other.degree && self.components.isclose(&other.components, rtol, atol)
    }

    // ----------------------------------------------------------------------------------------------------------- metric

    /// The k-vector whose inner products are the values of the form. For a linear form it is the vector a with `a·v = ω(v)`. A degenerate metric is an error.
    pub fn to_multivector(&self) -> Result<Multivector> {
        plain(&self.components, raise)
    }
    /// A form of degree 2 as a [`BilinearForm`] of a space.
    pub fn to_bilinear(&self, space: &Space) -> Result<BilinearForm> {
        if self.degree != 2 {
            return value_err("only a form of degree 2 is a bilinear form");
        }
        BilinearForm::from_matrix(space, &self.components.to_skew_matrix(Some(space.dimensions()))?)
    }
    /// `⟨α, β⟩`, the inner product of the k-vectors of both forms. For `dx^i ∧ dx^j ∧ …` in a Euclidean basis it is 1.
    pub fn inner_product(&self, other: &Self) -> Result<f64> {
        self.same_degree(other)?;
        self.evaluate_blade(&other.to_multivector()?)
    }
    /// The form `⋆ω` of degree n − k with `α ∧ ⋆ω = ⟨α, ω⟩ vol` for every α of degree k.
    pub fn hodge_dual(&self) -> Result<Self> {
        Self::new(plain(&self.components, hodge)?, self.algebra().dimension().unwrap_or(0) - self.degree)
    }
}

// ------------------------------------------------------------------- operations on components, which may carry derivatives

/// A function of jets for a multivector without derivatives.
fn plain(x: &Multivector, f: impl Fn(&MultivectorJet) -> Result<MultivectorJet>) -> Result<Multivector> {
    Ok(f(&MultivectorJet::constant(&Truncation::taylor(0), x))?.value().clone())
}
/// Multivectors as jets like x.
pub(super) fn constants(x: &MultivectorJet, multivectors: &[Multivector]) -> Vec<MultivectorJet> {
    multivectors.iter().map(|v| x.constant_like(v)).collect()
}
pub(super) fn volume_components(algebra: &GeometricAlgebra) -> Result<Multivector> {
    Ok(algebra.pseudoscalar(None)?.times(mat::det(&algebra.metric_matrix(None)?).abs().sqrt()))
}
pub(super) fn inverse_metric_rows(algebra: &GeometricAlgebra) -> Result<Vec<Multivector>> {
    let m = algebra.metric_matrix(None)?;
    let s = mat::singular_values(&m);
    if !(s[s.len() - 1] > 1e-12 * s[0]) {
        return value_err("this needs a metric that is not degenerate");
    }
    let i = mat::inv(&m)?;
    algebra.vectors(&((&i + i.transpose()) * 0.5))
}
/// The components of the form of a multivector.
pub(super) fn lower(x: &MultivectorJet) -> Result<MultivectorJet> {
    let rows = x.algebra().vectors(&x.algebra().metric_matrix(None)?)?;
    outermorphism(&constants(x, &rows), x)
}
/// The multivector of a form.
pub(super) fn raise(components: &MultivectorJet) -> Result<MultivectorJet> {
    outermorphism(&constants(components, &inverse_metric_rows(components.algebra())?), components)
}
pub(super) fn hodge(components: &MultivectorJet) -> Result<MultivectorJet> {
    raise(components)?.reverse().elcp(&volume_components(components.algebra())?)
}
