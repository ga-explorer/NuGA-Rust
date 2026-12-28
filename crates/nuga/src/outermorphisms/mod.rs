//! Linear maps between quadratic spaces that act on vectors, blades, bivectors and multivectors (port of `nuga/outermorphisms`).
//!
//! - [`Outermorphism`] is the extension of a linear map, with `f(a ∧ b) = f(a) ∧ f(b)`.
//! - [`OutermorphismSvd`] and [`PolarDecomposition`] hold its principal directions, stretches and rotation.
//! - [`BoostAndRotation`] holds the parts of a Lorentz transformation for an observer.
//! - [`OuterDerivation`] is the generator of a linear flow, with `D(a ∧ b) = D(a) ∧ b + a ∧ D(b)`.
//!
//! [`crate::algebra::Outermorphism`] is a different type. It works on the multivectors of one algebra only.
pub mod decompositions;
pub mod derivation;
pub mod kind;
mod means;
pub mod outermorphism;

pub use decompositions::{BoostAndRotation, OutermorphismSvd, PolarDecomposition};
pub use derivation::OuterDerivation;
pub use kind::OutermorphismKind;
pub use outermorphism::{Mappable, Outermorphism};
