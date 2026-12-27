//! Conversions between multivectors and the subspaces, bivectors and similitudes of the quadratic spaces (port of
//! `algebra/convert.py`).
//!
//! A [`Subspace`] is a blade `w · q_1 ∧ ... ∧ q_k`, a [`Bivector`] is a grade-2 multivector, and a [`Similitude`] is a
//! scaling times a product of reflections, which is a versor. The quadratic spaces work with n×k matrices, so they are
//! the better choice for blades and orthogonal maps in large dimensions. Multivectors represent sums of blades of any
//! grade, which the matrices cannot.
use super::algebra::GeometricAlgebra;
use super::basis::{self, Blade};
use super::maps::{MultivectorMap, Versor};
use super::multivector::Multivector;
use crate::bivectors::Bivector;
use crate::error::{value_err, Result};
use crate::mat::{self, Mat};
use crate::similitudes::Similitude;
use crate::spaces::{factories::combinations, Space};
use crate::subspaces::Subspace;

/// n choose k, as a float.
fn comb(n: usize, k: usize) -> f64 {
    (0..k.min(n - k)).fold(1.0, |c, i| c * (n - i) as f64 / (i + 1) as f64)
}

/// `weight · b_1 ∧ ... ∧ b_k` for the columns of a matrix; the coefficients are its k×k minors.
pub fn blade_from_columns(algebra: impl Into<GeometricAlgebra>, basis: &Mat, weight: f64) -> Result<Multivector> {
    let algebra = algebra.into();
    let (n, k) = basis.shape();
    if k > n {
        return Ok(algebra.zero());
    }
    // For few columns the minors by determinants are exact to a few ulp and cheap. In high dimensions the incremental
    // wedge visits only non-zero terms.
    if k > 3 && comb(n, k) <= 5000.5 {
        return algebra.multivector_from_terms(combinations(n, k).iter().map(|rows| {
            let minor = Mat::from_fn(k, k, |i, j| basis[(rows[i], j)]);
            (rows.iter().fold(0, |b, &i| b | 1 << i), mat::det(&minor) * weight)
        }));
    }
    Ok(algebra.outer_product(&algebra.vectors(basis)?)?.times(weight))
}

/// `(c, B)` with `blade = c · b_1 ∧ ... ∧ b_k` for the columns of the n×k matrix B.
///
/// B has a k×k identity block in the rows of the largest coefficient c, and no entry above 1 in magnitude. An error if
/// the multivector is not a blade to within `tolerance` (relative).
pub fn blade_factors(blade: &Multivector, tolerance: f64) -> Result<(f64, Mat)> {
    if !blade.is_homogeneous() {
        return value_err("a blade has only one grade");
    }
    let n = blade.dense_size(None)?;
    let Some(&first) = blade.terms().first() else { return Ok((0.0, Mat::zeros(n, 0))) };
    let (pivot, c) = blade.terms().iter().fold(first, |best, &t| if t.1.abs() > best.1.abs() { t } else { best });
    let k = basis::grade_of(pivot);
    let mut b = Mat::zeros(n, k);
    for (j, i) in basis::iterate_indices(pivot).enumerate() {
        // Replacing column j of the pivot minor by row m of the blade gives the coordinate m of b_j.
        let rest: Blade = pivot ^ (1 << i);
        for m in 0..n {
            let bit: Blade = 1 << m;
            if rest & bit != 0 {
                continue;
            }
            if let Ok(p) = blade.terms().binary_search_by_key(&(rest | bit), |t| t.0) {
                let passed = basis::grade_of(basis::above(rest, m)) + basis::grade_of(basis::above(rest, i));
                let v = blade.terms()[p].1;
                b[(m, j)] = if passed % 2 == 1 { -v } else { v } / c;
            }
        }
    }
    if k > 1 {
        let error = blade_from_columns(blade.algebra(), &b, c)?.sub(blade)?;
        if error.enorm() > tolerance * blade.enorm() {
            return value_err("the k-vector is not a blade (an outer product of vectors)");
        }
    }
    Ok((c, b))
}

/// The blade of a subspace, in the algebra of its space.
pub fn from_subspace(subspace: &Subspace) -> Result<Multivector> {
    blade_from_columns(subspace.base_space(), subspace.basis_matrix(), subspace.weight())
}

/// The subspace of `space` for a blade given in the same coordinates.
pub fn to_subspace(blade: &Multivector, space: &Space) -> Result<Subspace> {
    check_metric(blade, space)?;
    let (c, b) = blade_factors(blade, 1e-10)?;
    if b.ncols() == 0 {
        return space.scalar(blade.scalar_part());
    }
    let mut columns = Mat::zeros(space.dimensions(), b.ncols());
    columns.rows_mut(0, b.nrows()).copy_from(&b);
    space.subspace(&columns, c, false)
}

/// The grade-2 multivector of a bivector, in the algebra of its space.
pub fn from_bivector(bivector: &Bivector) -> Result<Multivector> {
    GeometricAlgebra::from(bivector.base_space()).bivector(bivector.coefficients_matrix())
}

/// The bivector of `space` for a grade-2 multivector in the same coordinates.
pub fn to_bivector(bivector: &Multivector, space: &Space) -> Result<Bivector> {
    check_metric(bivector, space)?;
    if !bivector.is_k_vector(2) {
        return value_err("the multivector has terms that are not of grade 2");
    }
    space.bivector_from_coefficients_matrix(&bivector.to_skew_matrix(Some(space.dimensions()))?)
}

/// The versor `n_0 n_1 ...` of the reflection normals of a similitude. Its scaling factor is not part of a versor, so it
/// is ignored; see [`super::VersorKind::ScalingRotor`] for scaled rotors.
pub fn from_similitude(similitude: &Similitude) -> Result<Multivector> {
    let algebra = GeometricAlgebra::from(similitude.base_space());
    algebra.geometric_product(&algebra.vectors(similitude.reflection_vectors_matrix())?)
}

/// The similitude `x -> scaling_factor · V x̂ V⁻¹`.
pub fn to_similitude(versor: &Multivector, space: &Space, scaling_factor: f64) -> Result<Similitude> {
    check_metric(versor, space)?;
    space.similitude_from_isometry_matrix(&Versor::new(versor)?.to_matrix(Some(space.dimensions()))?, scaling_factor)
}

pub(crate) fn check_metric(x: &Multivector, space: &Space) -> Result<()> {
    let n = space.dimensions();
    if x.span_dimension() > n {
        return value_err(format!("the multivector uses basis vectors beyond the dimension {n} of the space"));
    }
    let metric = GeometricAlgebra::from(space).metric_matrix(None)?;
    if x.algebra().dimension().is_some_and(|d| d != n) || x.algebra().metric_matrix(Some(n))? != metric {
        return value_err("the algebra and the space have different metrics");
    }
    Ok(())
}
