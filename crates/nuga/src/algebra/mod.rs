//! Sparse geometric algebra with full multivectors (port of `nuga/algebra`, C# `NuGA.NET.GeometricAlgebra`).
//!
//! [`GeometricAlgebra`] is the entry point: a metric plus factories. [`Multivector`] is the element type.
//!
//! ```
//! use nuga::algebra::GeometricAlgebra;
//! let ga = GeometricAlgebra::euclidean();
//! let a = ga.vector(&[1.0, 2.0, 3.0])?;
//! let b = ga.vector_term(70, 2.5)?;
//! assert_eq!(a.op(&b)?.grades(0.0), [2]);
//! # Ok::<(), nuga::NugaError>(())
//! ```
//!
//! The other modules build on it: [`maps`] (outermorphisms, rotors, versors, projectors), [`frames`] (vector frames,
//! Gram-Schmidt, blade subspaces), [`conformal`] (conformal space), [`bivectors`] (numerical algorithms), and
//! [`convert`] (conversions to and from the subspaces, bivectors and similitudes of the quadratic spaces).
pub mod basis;
pub mod bivectors;
pub mod conformal;
pub mod convert;
pub mod form;
pub mod frames;
#[allow(clippy::module_inception)]
pub mod algebra;
pub mod maps;
pub mod multivector;

pub use algebra::GeometricAlgebra;
pub use basis::{blade_name, blade_of, grade_of, indices_of, Blade, Product, MAX_BASIS_VECTORS};
pub use bivectors::{align_bivectors_4d, clustering_index, exp_bivector_4d, invariant_planes, is_near_tridiagonal, tridiagonalize, BivectorPlane};
pub use conformal::ConformalSpace;
pub use convert::{blade_factors, blade_from_columns, from_bivector, from_similitude, from_subspace, to_bivector, to_similitude, to_subspace};
pub use form::{QuadraticForm, Signature};
pub use frames::{BladeSubspace, GramSchmidtFrame, VectorFrame};
pub use maps::{euclidean_unit_normal, householder_qr, rotation_half_angle_and_plane, LinearMap, MapSequence, MultivectorMap, Outermorphism, Projector, Reflector, Versor, VersorKind};
pub use multivector::Multivector;
