//! Coordinate converters between quadratic-space representations (port of `nuga/converters`).
//!
//! Python's converters accept "a subspace, a similitude or a plain vector" in one method and
//! dispatch with `isinstance`. Rust has one method per input type instead:
//! `*_vector`, `*_subspace`, `*_similitude`. The class checks become checks on the space family.
//!
//! Note on eigenvectors: three converters diagonalise the metric with `eigh`. LAPACK and
//! nalgebra may return eigenvectors with opposite signs (or a different basis inside a repeated
//! eigenvalue), so converted *coordinates* can differ from NuGApy's by such a choice while every
//! geometric quantity (metric, round trips, signature, inner products) agrees.
pub mod witt_metric;
pub use witt_metric::WittMetricConverter;

use crate::error::{NugaError, Result};
use crate::mat::{self, Mat, Vector};
use crate::spaces::{Kind, Space};
use crate::{Similitude, Subspace};

fn value(msg: &str) -> NugaError {
    NugaError::Value(msg.to_string())
}

fn is_sylvester(s: &Space) -> bool {
    matches!(s.kind(), Kind::Sylvester(_))
}
fn is_canonical_kind(s: &Space) -> bool {
    matches!(s.kind(), Kind::Canonical(_) | Kind::Euclidean)
}
fn is_euclidean_kind(s: &Space) -> bool {
    matches!(s.kind(), Kind::Euclidean)
}

/// `IsNumericallyDegenerate`: smallest singular value at or below `tolerance * max(1, largest)`.
fn is_numerically_degenerate(m: &Mat, tolerance: f64) -> bool {
    if m.nrows() != m.ncols() || m.is_empty() {
        return true;
    }
    let s = mat::singular_values(m);
    !(s[s.len() - 1] > tolerance * 1f64.max(s[0]))
}

// ------------------------------------------------------------------------------ bilinear
/// Linear change of coordinates between two spaces (`BilinearSpaceConverter`).
#[derive(Clone)]
pub struct BilinearSpaceConverter {
    pub source_space_base: Space,
    pub target_space_base: Space,
    pub forward_map: Mat,
    pub reverse_map: Mat,
    pub is_isometry: bool,
}

impl BilinearSpaceConverter {
    pub fn new(source: &Space, target: &Space, forward_map: &Mat) -> Result<Self> {
        let a = forward_map.clone();
        if source.dimensions() != a.ncols() || target.dimensions() != a.nrows() {
            return Err(value("Map dimensions must match the source and target space dimensions."));
        }
        if is_numerically_degenerate(&a, source.tolerances().rank) {
            return Err(value("The forward map must be strictly invertible."));
        }
        let reverse_map = mat::inv(&a)?;
        let m1 = source.get_metric_matrix();
        let m2 = target.get_metric_matrix();
        let diff = a.transpose() * &m2 * &a - m1;
        let is_isometry = diff.norm() < source.tolerances().geometric * (source.dimensions() as f64).sqrt();
        Ok(Self { source_space_base: source.clone(), target_space_base: target.clone(), forward_map: a, reverse_map, is_isometry })
    }
    pub fn to_target_vector(&self, v: &Vector) -> Vector {
        &self.forward_map * v
    }
    pub fn to_source_vector(&self, v: &Vector) -> Vector {
        &self.reverse_map * v
    }
    pub fn to_target_subspace(&self, s: &Subspace) -> Result<Subspace> {
        self.target_space_base.subspace(&(&self.forward_map * s.basis_matrix()), s.weight(), false)
    }
    pub fn to_source_subspace(&self, s: &Subspace) -> Result<Subspace> {
        self.source_space_base.subspace(&(&self.reverse_map * s.basis_matrix()), s.weight(), false)
    }
    pub fn map_transformation_to_target(&self, t: &Mat) -> Mat {
        &self.forward_map * t * &self.reverse_map
    }
    pub fn map_transformation_to_source(&self, t: &Mat) -> Mat {
        &self.reverse_map * t * &self.forward_map
    }
    pub fn to_target_symmetric_similarity(&self, source_map: &Similitude) -> Result<Similitude> {
        let target = self.map_transformation_to_target(&source_map.get_similarity_matrix()?);
        self.target_space_base.similitude_from_similarity_matrix(&target)
    }
}

// ------------------------------------------------------------- eigen-based converters
/// Shared state of the three `eigh`-based converters: forward = Vᵀ (possibly row-scaled),
/// reverse = V (possibly column-scaled).
#[derive(Clone)]
struct EigenMaps {
    forward: Mat,
    reverse: Mat,
}

impl EigenMaps {
    fn vec_fwd(&self, v: &Vector) -> Vector {
        &self.forward * v
    }
    fn vec_rev(&self, v: &Vector) -> Vector {
        &self.reverse * v
    }
}

macro_rules! eigen_converter_methods {
    ($ty:ident, $other:ident, $to_other:ident, $to_sym:ident, $other_check:expr, $assume:expr,
     $to_other_vec:ident, $to_sym_vec:ident, $to_other_sim:ident, $to_sym_sim:ident) => {
        impl $ty {
            pub fn $to_other_vec(&self, v: &Vector) -> Vector {
                self.maps.vec_fwd(v)
            }
            pub fn $to_sym_vec(&self, v: &Vector) -> Vector {
                self.maps.vec_rev(v)
            }
            /// Sylvester subspace → converted subspace.
            pub fn $to_other(&self, s: &Subspace) -> Result<Subspace> {
                if !is_sylvester(s.space()) {
                    return Err(value("Expected a subspace of a Sylvester space."));
                }
                self.$other.subspace(&(&self.maps.forward * s.basis_matrix()), s.weight(), $assume)
            }
            pub fn $to_sym(&self, s: &Subspace) -> Result<Subspace> {
                if !($other_check)(s.space()) {
                    return Err(value("Subspace does not belong to the converted space family."));
                }
                self.symmetric_space_base.subspace(&(&self.maps.reverse * s.basis_matrix()), s.weight(), $assume)
            }
            pub fn $to_other_sim(&self, s: &Similitude) -> Result<Similitude> {
                if !is_sylvester(s.space()) {
                    return Err(value("Expected a similitude of a Sylvester space."));
                }
                self.$other.similitude(&(&self.maps.forward * s.reflection_vectors_matrix()), s.scaling_factor())
            }
            pub fn $to_sym_sim(&self, s: &Similitude) -> Result<Similitude> {
                if !($other_check)(s.space()) {
                    return Err(value("Similitude does not belong to the converted space family."));
                }
                self.symmetric_space_base.similitude(&(&self.maps.reverse * s.reflection_vectors_matrix()), s.scaling_factor())
            }
        }
    };
}

/// Sylvester space ↔ its diagonal (canonical) equivalent; the metric eigenvalues must be −1, 0 or +1.
#[derive(Clone)]
pub struct SymmetricToDiagonalConverter {
    pub symmetric_space_base: Space,
    pub diagonal_space_base: Space,
    maps: EigenMaps,
}

impl SymmetricToDiagonalConverter {
    pub fn new(symmetric_space_base: &Space) -> Result<Self> {
        let (eigenvalues, v) = mat::eigh(&symmetric_space_base.get_metric_matrix());
        let tol = symmetric_space_base.tolerances().equivalence;
        let mut signs = vec![0.0; eigenvalues.len()];
        for (i, &lam) in eigenvalues.iter().enumerate() {
            if lam.abs() <= tol {
                continue;
            }
            if (lam.abs() - 1.0).abs() > tol {
                return Err(NugaError::Runtime(
                    "The metric eigenvalues must be -1, 0 or +1; use SymmetricToInertiaConverter for other metrics.".into(),
                ));
            }
            signs[i] = if lam > 0.0 { 1.0 } else { -1.0 };
        }
        let diagonal_space_base = Space::canonical_with(&signs, Some(symmetric_space_base.tolerances()))?;
        Ok(Self { symmetric_space_base: symmetric_space_base.clone(), diagonal_space_base, maps: EigenMaps { forward: v.transpose(), reverse: v } })
    }
}
eigen_converter_methods!(SymmetricToDiagonalConverter, diagonal_space_base, to_diagonal_subspace, to_symmetric_subspace,
    is_canonical_kind, true, to_diagonal_vector, to_symmetric_vector, to_diagonal_similitude, to_symmetric_similitude);

/// Positive-definite Sylvester space with unit eigenvalues ↔ Euclidean space.
#[derive(Clone)]
pub struct SymmetricToEuclideanConverter {
    pub symmetric_space_base: Space,
    pub euclidean_space_base: Space,
    maps: EigenMaps,
}

impl SymmetricToEuclideanConverter {
    pub fn new(symmetric_space_base: &Space) -> Result<Self> {
        let (eigenvalues, v) = mat::eigh(&symmetric_space_base.get_metric_matrix());
        let tol = symmetric_space_base.tolerances().equivalence;
        if !eigenvalues.iter().all(|x| (x - 1.0).abs() <= tol) {
            return Err(NugaError::Runtime("The metric is not Euclidean (all eigenvalues must be one).".into()));
        }
        let euclidean_space_base = Space::euclidean_with(symmetric_space_base.dimensions(), Some(symmetric_space_base.tolerances()))?;
        Ok(Self { symmetric_space_base: symmetric_space_base.clone(), euclidean_space_base, maps: EigenMaps { forward: v.transpose(), reverse: v } })
    }
}
eigen_converter_methods!(SymmetricToEuclideanConverter, euclidean_space_base, to_euclidean_subspace, to_symmetric_subspace,
    is_euclidean_kind, true, to_euclidean_vector, to_symmetric_vector, to_euclidean_similitude, to_symmetric_similitude);

/// Congruence from a Sylvester space to its inertia form diag(+1, −1, 0).
#[derive(Clone)]
pub struct SymmetricToInertiaConverter {
    pub symmetric_space_base: Space,
    pub inertia_space_base: Space,
    maps: EigenMaps,
}

impl SymmetricToInertiaConverter {
    pub fn new(symmetric_space_base: &Space) -> Result<Self> {
        Self::with_zero_tolerance(symmetric_space_base, 1e-12)
    }
    pub fn with_zero_tolerance(symmetric_space_base: &Space, zero_tolerance: f64) -> Result<Self> {
        let n = symmetric_space_base.dimensions();
        let (eigenvalues, v) = mat::eigh(&symmetric_space_base.get_metric_matrix());
        let mut d = vec![0.0; n];
        let mut s = vec![1.0; n];
        let mut s_inv = vec![1.0; n];
        for (i, &lam) in eigenvalues.iter().enumerate() {
            if lam.abs() <= zero_tolerance {
                continue;
            }
            d[i] = if lam > 0.0 { 1.0 } else { -1.0 };
            s[i] = 1.0 / lam.abs().sqrt();
            s_inv[i] = lam.abs().sqrt();
        }
        let inertia_space_base = Space::canonical_with(&d, Some(symmetric_space_base.tolerances()))?;
        let mut reverse = v.clone();
        for j in 0..n {
            if (s[j] - 1.0).abs() >= 1e-15 {
                reverse.column_mut(j).scale_mut(s[j]);
            }
        }
        let mut forward = v.transpose();
        for i in 0..n {
            if (s_inv[i] - 1.0).abs() >= 1e-15 {
                forward.row_mut(i).scale_mut(s_inv[i]);
            }
        }
        Ok(Self { symmetric_space_base: symmetric_space_base.clone(), inertia_space_base, maps: EigenMaps { forward, reverse } })
    }
}
eigen_converter_methods!(SymmetricToInertiaConverter, inertia_space_base, to_inertia_subspace, to_symmetric_subspace,
    is_canonical_kind, false, to_inertia_vector, to_symmetric_vector, to_inertia_similitude, to_symmetric_similitude);
