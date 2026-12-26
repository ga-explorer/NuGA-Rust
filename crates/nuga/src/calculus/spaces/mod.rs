//! Derivatives of functions of the vectors, bivectors, blades and similitudes of the quadratic spaces (port of
//! `nuga/calculus/spaces`).
//!
//! ```
//! use nuga::calculus::spaces::{gradient, SpaceVector};
//! use nuga::{Space, Vector};
//! let space = Space::euclidean(3)?;
//! let mirror = space.subspace(&nuga::mat::column_stack(&[Vector::from_vec(vec![1.0, 1.0, 0.0])], 3), 1.0, false)?;
//! let x = SpaceVector::new(&space, &[1.0, 2.0, 2.0])?;
//! // The gradient of the squared length of a projection
//! let g = gradient(|x| mirror_tangent(&mirror, x)?.norm_squared(), &x)?;
//! assert!((g - Vector::from_vec(vec![3.0, 3.0, 0.0])).norm() < 1e-12);
//! # use nuga::calculus::spaces::*;
//! fn mirror_tangent(mirror: &nuga::Subspace, x: &VectorTangent) -> nuga::Result<VectorTangent> {
//!     constant::<SubspaceTangent>(mirror, x.space(), x.count())?.project_vector(x)
//! }
//! # Ok::<(), nuga::NugaError>(())
//! ```
pub mod geodesics;
pub mod matrix_functions;
pub mod operators;
pub mod rates;
pub mod sensitivity;
pub mod tangents;

pub(crate) use geodesics::Coordinates;
pub(crate) use rates::complement_basis;
pub use geodesics::{geodesic_exponential, geodesic_logarithm, parallel_transport, sectional_curvature, tangent_bivector, tangent_bivector_of_rate, Turning};
pub use operators::{
    constant, curl, differential, divergence, finite_difference, gradient, gradient_with, jacobian, second_differential, second_differential_along,
    value_and_differential, Charted, DifferenceResult, Rate, RatedResult, SpaceVariable, SpaceVector,
};
pub use rates::{QuadraticSimilitudeRate, QuadraticSubspaceRate};
pub use sensitivity::{exponential_adjoint, exponential_condition, logarithm_adjoint, logarithm_condition};
pub use tangents::{BivectorTangent, IntoTangent, ScalarLike, SimilitudeTangent, SubspaceTangent, VectorTangent};
