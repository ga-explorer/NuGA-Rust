//! The sensitivity of the exponential and the logarithm of bivectors to errors of their arguments (port of
//! `calculus/spaces/sensitivity.py`).
//!
//! A condition number κ says how many digits a result can lose: a relative error e of the argument can cause a relative error κ·e of
//! the result. Errors are measured by the root of the sum of the squared matrix entries. The estimates need only a few derivatives
//! and adjoint derivatives, not the matrix of the derivative for all directions.
use super::matrix_functions::{exponential_rates, logarithm_rates, skew_part};
use crate::error::{value_err, Result};
use crate::mat::{self, Mat};
use crate::{Bivector, Similitude};

fn one(result: Result<Vec<Mat>>) -> Result<Mat> {
    Ok(result?.swap_remove(0))
}

/// The adjoint derivative of the exponential.
///
/// For each bivector rate C' (a skew-symmetric coefficient matrix) and each matrix Y the sum of the products of the entries of Y and
/// of the derivative of the matrix `exp(B)` along C' equals the sum for the result and C'. If Y is the gradient of a function by the
/// entries of `exp(B)`, the result is its gradient by the coefficient matrix of B.
pub fn exponential_adjoint(bivector: &Bivector, y: &Mat) -> Result<Mat> {
    let r = bivector.exp()?.get_isometry_matrix();
    let mr = bivector.base_space().metric_matrix() * r;
    one(exponential_rates(&bivector.generator_matrix().transpose(), &[skew_part(&(y * mr.transpose()))]))
}
/// The adjoint derivative of the logarithm.
///
/// For each angular velocity W of the similitude and each skew-symmetric matrix Y the sum of the products of the entries of Y and of
/// the rate of `get_logarithm_bivector()` equals the sum for the result and W. It is an error at a half turn, where the logarithm
/// jumps.
pub fn logarithm_adjoint(similitude: &Similitude, y: &Mat) -> Result<Mat> {
    let b = similitude.get_logarithm_bivector()?;
    one(logarithm_rates(&b.generator_matrix().transpose(), &[skew_part(y)]))
}

/// The root of the largest eigenvalue of a symmetric operator on the skew-symmetric matrices, by power iteration.
fn root_of_largest_eigenvalue(apply: impl Fn(&Mat) -> Result<Mat>, n: usize) -> Result<f64> {
    // The fractions of k² φ look random, and every language gives the same numbers.
    let mut x = skew_part(&Mat::from_fn(n, n, |i, j| {
        let k = (i * n + j + 1) as f64;
        (k * k * 0.6180339887498949).rem_euclid(1.0) - 0.5
    }));
    let (mut size, mut new) = (0.0, 0.0);
    for _ in 0..100 {
        x = apply(&(&x / x.norm()))?;
        new = x.norm();
        if !new.is_finite() || new == 0.0 {
            return Ok(new);
        }
        if (new - size).abs() <= 1e-4 * new {
            break;
        }
        size = new;
    }
    Ok(f64::sqrt(new))
}

/// An estimate of the relative condition number of `bivector.exp()`. It is a lower bound, in general within 1%.
pub fn exponential_condition(bivector: &Bivector) -> Result<f64> {
    let n = bivector.dimensions();
    let size = bivector.coefficients_matrix().norm();
    if n < 2 || size == 0.0 {
        return Ok(0.0);
    }
    let r = bivector.exp()?.get_isometry_matrix();
    let mr = bivector.base_space().metric_matrix() * &r;
    let g = &mr * mr.transpose();
    let (l, lt) = (bivector.generator_matrix(), bivector.generator_matrix().transpose());
    let largest = root_of_largest_eigenvalue(|c| {
        let w = one(exponential_rates(l, std::slice::from_ref(c)))?;
        one(exponential_rates(&lt, &[skew_part(&(w * &g))]))
    }, n)?;
    Ok(largest * size / r.norm())
}
/// An estimate of the relative condition number of `similitude.get_logarithm_bivector()` for errors that keep the similitude an
/// isometry times a number. It is a lower bound, in general within 1%.
///
/// It is infinite at a half turn, where the logarithm jumps, and at the identity, where the logarithm is zero.
pub fn logarithm_condition(similitude: &Similitude) -> Result<f64> {
    let bivector = similitude.get_logarithm_bivector()?;
    let n = similitude.space_dimensions();
    let size = bivector.coefficients_matrix().norm();
    if n < 2 {
        return Ok(0.0);
    }
    if size == 0.0 {
        return Ok(f64::INFINITY);
    }
    let space = similitude.base_space();
    if space.is_degenerate() {
        return value_err("the condition number of the logarithm needs a metric that is not degenerate");
    }
    let r = similitude.get_isometry_matrix();
    let mr = space.metric_matrix() * &r;
    // The squared size of the change W M R of the matrix is a quadratic form of W with the matrix G = M R Rᵀ M.
    let (lam, v) = mat::eigh(&(&mr * mr.transpose()));
    let (l, lt) = (bivector.generator_matrix(), bivector.generator_matrix().transpose());
    let largest = root_of_largest_eigenvalue(|w| {
        // The rates C = L⁻¹(W) of the logarithm, for the operator L⁻ᵀ G⁻¹ L⁻¹ with the same largest eigenvalue.
        let x = v.transpose() * one(logarithm_rates(&lt, std::slice::from_ref(w)))? * &v;
        let x = Mat::from_fn(n, n, |i, j| 2.0 * x[(i, j)] / (lam[i] + lam[j]));
        one(logarithm_rates(l, &[skew_part(&(&v * x * v.transpose()))]))
    }, n);
    Ok(largest.map_or(f64::INFINITY, |x| x * r.norm() / size))
}
