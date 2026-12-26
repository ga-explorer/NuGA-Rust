//! The derivatives of blades and similitudes in factored form (port of `calculus/spaces/rates.py`).
use std::ops::{Add, Div, Mul, Neg, Sub};

use crate::algebra::{blade_from_columns, GeometricAlgebra, Multivector};
use crate::error::{value_err, Result};
use crate::mat::{self, Mat};
use crate::{Bivector, Similitude, Subspace};

/// The derivative of a blade `w · q_1 ∧ … ∧ q_k` along a curve of blades.
///
/// [`relative_weight_rate`](Self::relative_weight_rate) is ρ = w'/w, and [`basis_rate`](Self::basis_rate) is an n×k matrix N with
/// `Qᵀ N = 0`. The derivative of the blade is `ρ w q_1 ∧ … ∧ q_k + w Σ_j q_1 ∧ … ∧ n_j ∧ … ∧ q_k`.
#[derive(Clone, Debug)]
pub struct QuadraticSubspaceRate {
    subspace: Subspace,
    rho: f64,
    n: Mat,
}

pub(crate) fn same_blade(a: &Subspace, b: &Subspace) -> bool {
    a.weight() == b.weight() && a.basis_matrix() == b.basis_matrix()
}
pub(crate) fn same_similitude(a: &Similitude, b: &Similitude) -> bool {
    a.scaling_factor() == b.scaling_factor() && a.reflection_vectors_matrix() == b.reflection_vectors_matrix()
}

impl QuadraticSubspaceRate {
    /// The part of `basis_rate` inside the span is a change of volume or of basis; the change of volume is added to ρ.
    pub fn new(subspace: &Subspace, relative_weight_rate: f64, basis_rate: Option<&Mat>) -> Result<Self> {
        let q = subspace.basis_matrix();
        let mut rate = Self { subspace: subspace.clone(), rho: relative_weight_rate, n: Mat::zeros(q.nrows(), q.ncols()) };
        if let Some(n) = basis_rate {
            if n.shape() != q.shape() {
                return value_err(format!("expected a basis rate of shape {:?}, got {:?}", q.shape(), n.shape()));
            }
            let inside = q.transpose() * n;
            rate.n = n - q * &inside;
            rate.rho += inside.trace();
        }
        Ok(rate)
    }
    pub(crate) fn wrap(subspace: &Subspace, rho: f64, n: Mat) -> Self {
        Self { subspace: subspace.clone(), rho, n }
    }
    /// The blade at which the rate was taken.
    pub fn subspace(&self) -> &Subspace {
        &self.subspace
    }
    pub fn relative_weight_rate(&self) -> f64 {
        self.rho
    }
    /// w', the derivative of the weight.
    pub fn weight_rate(&self) -> f64 {
        self.rho * self.subspace.weight()
    }
    pub fn basis_rate(&self) -> &Mat {
        &self.n
    }
    /// `ρ₁ρ₂ + tr(N₁ᵀN₂)`. It does not depend on the orthonormal basis of the blade.
    pub fn inner_product(&self, other: &Self) -> f64 {
        assert!(same_blade(&self.subspace, &other.subspace), "the rates belong to different blades");
        self.rho * other.rho + self.n.dot(&other.n)
    }
    pub fn norm(&self) -> f64 {
        self.rho.hypot(self.n.norm())
    }
    /// The k(n-k)+1 independent numbers: ρ, and N in an orthonormal basis of the orthogonal complement. The basis can differ
    /// between the languages.
    pub fn coordinates(&self) -> Vec<f64> {
        let mut out = vec![self.rho];
        out.extend_from_slice((complement_basis(self.subspace.basis_matrix()).transpose() * &self.n).as_slice());
        out
    }
    /// The rate with the given [`coordinates`](Self::coordinates).
    pub fn from_coordinates(subspace: &Subspace, coordinates: &[f64]) -> Result<Self> {
        let v = complement_basis(subspace.basis_matrix());
        let k = subspace.subspace_dimensions();
        if coordinates.len() != 1 + v.ncols() * k {
            return value_err(format!("expected {} coordinates", 1 + v.ncols() * k));
        }
        Ok(Self::wrap(subspace, coordinates[0], &v * Mat::from_column_slice(v.ncols(), k, &coordinates[1..])))
    }
    /// The turned basis and its velocity after the time t on the curve of [`move_by`](Self::move_by).
    pub(crate) fn turned(&self, t: f64) -> (Mat, Mat) {
        let d = mat::svd_full_accurate(&self.n);
        let v = d.vt.transpose();
        let start = self.subspace.basis_matrix() * &v;
        let k = start.ncols();
        let s = |j: usize| d.s.get(j).copied().unwrap_or(0.0);
        let u = |i: usize, j: usize| if j < d.u.ncols() { d.u[(i, j)] } else { 0.0 };
        let point = Mat::from_fn(start.nrows(), k, |i, j| start[(i, j)] * (s(j) * t).cos() + u(i, j) * (s(j) * t).sin());
        let speed = Mat::from_fn(start.nrows(), k, |i, j| s(j) * (u(i, j) * (s(j) * t).cos() - start[(i, j)] * (s(j) * t).sin()));
        (point * &d.vt, speed * &d.vt)
    }
    /// The blade after the time t on the curve that starts with this rate and turns the subspace uniformly.
    pub fn move_by(&self, t: f64) -> Result<Subspace> {
        let weight = self.subspace.weight() * (self.rho * t).exp();
        if self.n.is_empty() {
            return self.subspace.with_weight(weight);
        }
        self.subspace.space().subspace(&self.turned(t).0, weight, false)
    }
    /// The derivative as a k-vector of [`crate::algebra`].
    pub fn to_multivector(&self) -> Result<Multivector> {
        let algebra = GeometricAlgebra::from_space(self.subspace.space());
        let q = self.subspace.basis_matrix();
        let mut total = blade_from_columns(&algebra, q, self.weight_rate())?;
        for j in 0..q.ncols() {
            let mut b = q.clone();
            b.set_column(j, &self.n.column(j));
            total = total.add(&blade_from_columns(&algebra, &b, self.subspace.weight())?)?;
        }
        Ok(total)
    }
}

/// The derivative of a similitude `S = s·R` along a curve of similitudes: `S' = (σ + W M) S`.
///
/// [`relative_scale_rate`](Self::relative_scale_rate) is σ = s'/s, and [`bivector_rate`](Self::bivector_rate) the skew-symmetric
/// coefficient matrix W of the angular velocity. M is the metric matrix.
#[derive(Clone, Debug)]
pub struct QuadraticSimilitudeRate {
    similitude: Similitude,
    sigma: f64,
    w: Mat,
}
impl QuadraticSimilitudeRate {
    pub fn new(similitude: &Similitude, relative_scale_rate: f64, bivector_rate: Option<&Mat>) -> Result<Self> {
        let n = similitude.space_dimensions();
        let w = match bivector_rate {
            None => Mat::zeros(n, n),
            Some(w) => {
                if w.shape() != (n, n) {
                    return value_err(format!("expected a matrix of shape {:?}, got {:?}", (n, n), w.shape()));
                }
                if mat::max_abs(&(w + w.transpose())) > 1e-9 * mat::max_abs(w) {
                    return value_err("the bivector rate must be skew-symmetric");
                }
                (w - w.transpose()) * 0.5
            }
        };
        Ok(Self { similitude: similitude.clone(), sigma: relative_scale_rate, w })
    }
    pub(crate) fn wrap(similitude: &Similitude, sigma: f64, w: Mat) -> Self {
        Self { similitude: similitude.clone(), sigma, w }
    }
    /// The similitude at which the rate was taken.
    pub fn similitude(&self) -> &Similitude {
        &self.similitude
    }
    pub fn relative_scale_rate(&self) -> f64 {
        self.sigma
    }
    /// s', the derivative of the scaling factor.
    pub fn scale_rate(&self) -> f64 {
        self.sigma * self.similitude.scaling_factor()
    }
    pub fn bivector_rate(&self) -> &Mat {
        &self.w
    }
    /// The angular velocity as a bivector of the space.
    pub fn to_bivector(&self) -> Result<Bivector> {
        self.similitude.base_space().bivector(&self.w)
    }
    /// The derivative of `get_similarity_matrix()`.
    pub fn similarity_matrix_rate(&self) -> Result<Mat> {
        let s = self.similitude.get_similarity_matrix()?;
        Ok(&s * self.sigma + &self.w * (self.similitude.base_space().metric_matrix() * &s))
    }
    /// `σ₁σ₂ + Σ_{i<j} W₁[i,j] W₂[i,j]`.
    pub fn inner_product(&self, other: &Self) -> f64 {
        assert!(same_similitude(&self.similitude, &other.similitude), "the rates belong to different similitudes");
        self.sigma * other.sigma + 0.5 * self.w.dot(&other.w)
    }
    pub fn norm(&self) -> f64 {
        self.sigma.hypot(self.w.norm() * std::f64::consts::FRAC_1_SQRT_2)
    }
    /// The n(n-1)/2+1 independent numbers: σ, then `W[i, j]` for i < j.
    pub fn coordinates(&self) -> Vec<f64> {
        let mut out = vec![self.sigma];
        out.extend(skew_coordinates(&self.w));
        out
    }
    /// The rate with the given [`coordinates`](Self::coordinates).
    pub fn from_coordinates(similitude: &Similitude, coordinates: &[f64]) -> Result<Self> {
        let w = skew_from_coordinates(coordinates.get(1..).unwrap_or(&[]), similitude.space_dimensions())?;
        Ok(Self::wrap(similitude, coordinates[0], w))
    }
    /// `exp(t(σ + W M)) S`, the similitude after the time t.
    pub fn move_by(&self, t: f64) -> Result<Similitude> {
        let space = self.similitude.base_space();
        space.similitude_from_bivector(&space.bivector(&(&self.w * t))?, (self.sigma * t).exp())?.compose(&self.similitude)
    }
}

macro_rules! linear {
    ($type:ident, $base:ident, $same:ident, $a:ident, $b:ident, $message:literal) => {
        impl Add for &$type {
            type Output = $type;
            /// Panics if the rates belong to different points.
            fn add(self, other: &$type) -> $type {
                assert!($same(&self.$base, &other.$base), $message);
                $type { $base: self.$base.clone(), $a: self.$a + other.$a, $b: &self.$b + &other.$b }
            }
        }
        impl Sub for &$type {
            type Output = $type;
            fn sub(self, other: &$type) -> $type {
                self + &-other
            }
        }
        impl Mul<f64> for &$type {
            type Output = $type;
            fn mul(self, s: f64) -> $type {
                $type { $base: self.$base.clone(), $a: self.$a * s, $b: &self.$b * s }
            }
        }
        impl Div<f64> for &$type {
            type Output = $type;
            fn div(self, s: f64) -> $type {
                $type { $base: self.$base.clone(), $a: self.$a / s, $b: &self.$b / s }
            }
        }
        impl Neg for &$type {
            type Output = $type;
            fn neg(self) -> $type {
                self * -1.0
            }
        }
    };
}
linear!(QuadraticSubspaceRate, subspace, same_blade, rho, n, "the rates belong to different blades");
linear!(QuadraticSimilitudeRate, similitude, same_similitude, sigma, w, "the rates belong to different similitudes");

/// An orthonormal basis of the Euclidean complement of the span of orthonormal columns.
pub(crate) fn complement_basis(q: &Mat) -> Mat {
    let (n, k) = q.shape();
    mat::complete_orthonormal(q).columns(k, n - k).into_owned()
}
/// The entries above the diagonal, row by row.
pub(crate) fn skew_coordinates(w: &Mat) -> Vec<f64> {
    (0..w.nrows()).flat_map(|i| (i + 1..w.nrows()).map(move |j| (i, j))).map(|p| w[p]).collect()
}
/// The skew-symmetric matrix whose entries above the diagonal are given row by row.
pub(crate) fn skew_from_coordinates(c: &[f64], n: usize) -> Result<Mat> {
    let count = n * n.saturating_sub(1) / 2;
    if c.len() != count {
        return value_err(format!("expected {count} bivector coordinates, got {}", c.len()));
    }
    let mut m = Mat::zeros(n, n);
    let mut entries = c.iter();
    for i in 0..n {
        for j in i + 1..n {
            m[(i, j)] = *entries.next().unwrap();
            m[(j, i)] = -m[(i, j)];
        }
    }
    Ok(m)
}
