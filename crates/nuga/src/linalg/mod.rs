//! Rotations, reflections, scalings, quaternions and dual quaternions (port of `nuga/linalg`, C# `LinearAlgebra`).
//!
//! * [`maps`]: maps of ℝⁿ stored by planes and directions, and factorizations of matrices into them.
//! * [`quaternions`]: quaternions, dual quaternions, and points, lines and planes of 3-D space.
pub mod maps;
pub mod quaternions;

pub use crate::kernels::orthogonal::{is_near_orthogonal, OrthogonalMatrixDecomposition, RotationPlane};
pub use maps::{angle_between, half_angle, interpolate_orthonormal_frames, DirectedMap, DirectionalScaling, ElementaryMap, MapSequence, PlanarRotation};
pub use quaternions::{blend, DualNumber, DualQuaternion, Quaternion, ScrewParameters};
