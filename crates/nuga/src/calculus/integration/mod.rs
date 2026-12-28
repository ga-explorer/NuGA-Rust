//! Integration over oriented curves, surfaces and solids (port of `nuga/calculus/integration`).
//!
//! ```
//! use nuga::algebra::GeometricAlgebra;
//! use nuga::calculus::integration::IntegrationDomain;
//! use nuga::calculus::MultivectorJet;
//! let ga = GeometricAlgebra::from_signature(3, 0, 0)?;
//! let e = ga.vectors(&nuga::mat::eye(3))?;
//! // The unit sphere with the angles from the pole and around the axis
//! let pi = std::f64::consts::PI;
//! let sphere = IntegrationDomain::from_parametrization(
//!     move |u| MultivectorJet::combination(&[u[0].sin() * u[1].cos(), u[0].sin() * u[1].sin(), u[0].cos()], &e), &[(0.0, pi), (0.0, 2.0 * pi)], &[false, true], false)?;
//! assert!((sphere.measure(12)? - 4.0 * pi).abs() < 1e-12);
//! // The cone from any point inside or outside is the ball.
//! let ball = sphere.cone(&ga.vector(&[0.0, 0.0, 5.0])?)?.moments(None, true, 12)?;
//! assert!((ball.mass - 4.0 / 3.0 * pi).abs() < 1e-11);
//! # Ok::<(), nuga::NugaError>(())
//! ```
pub mod domains;
pub mod quadrature;

pub use domains::{AdaptiveOptions, IntegralEstimate, IntegralValue, IntegrationDomain, Moments, Order};
pub use quadrature::QuadratureRule;
