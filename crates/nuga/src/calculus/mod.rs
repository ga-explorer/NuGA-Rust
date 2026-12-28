//! Geometric calculus: derivatives of functions of multivectors and of quadratic-space objects (port of `nuga/calculus`).
//!
//! Functions take [`MultivectorJet`] arguments, which carry their derivatives, so the results are exact up to rounding.
//!
//! ```
//! use nuga::algebra::GeometricAlgebra;
//! use nuga::calculus::{gradient, Variable};
//! let ga = GeometricAlgebra::from_signature(3, 0, 0)?;
//! let x = ga.vector(&[1.0, 2.0, 2.0])?;
//! let g = gradient(|x| x.norm(), &x, &Variable::all())?;        // x / |x|
//! assert!(g.isclose(&x.divide(3.0), 1e-12, 1e-14));
//! # Ok::<(), nuga::NugaError>(())
//! ```
pub mod integration;
pub mod manifolds;
pub mod multivector_jet;
pub mod operators;
pub mod scalar_jet;
pub mod spaces;
pub mod truncation;

pub use manifolds::{ImplicitManifold, ManifoldPoint, ParametricManifold, PrincipalCurvatures, VectorManifold};
pub use multivector_jet::{outermorphism, versor_map, IntoJet, MultivectorJet};
pub use operators::{
    adjoint, basis_and_reciprocals, curl, derivative, differential, divergence, gradient, higher_differential, jacobian, laplacian, mixed_differential,
    second_differential, simplicial_derivative, value_and_differential, value_and_differential_of_several, vector_derivative, Jacobian, JetResult,
    MultivectorResult, Pairing, Part, Point, Side, Variable,
};
pub use scalar_jet::ScalarJet;
pub use truncation::{Truncation, TruncationKind};
