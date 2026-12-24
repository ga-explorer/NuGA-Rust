//! Port of `nuga/geometry`: affine subspaces, PGA and CGA (canonical and Witt layouts).
pub mod affine;
pub mod cga;
pub mod cga_components;
pub mod pga;
pub mod rounds;
pub mod vectors;

pub use affine::AffineSubspace;
pub use cga::{CGaGeometricSpace, CanonicalCGaGeometricSpace, CenterAndSquaredRadius, CgaLayout, WeightAndCenter, WittCGaGeometricSpace};
pub use cga_components::CGaBladeComponents;
pub use pga::PGaGeometricSpace;
pub use vectors::{DualQuaternion, PolarAngle, Quaternion};

/// `CGaBladeEncoding`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum CGaBladeEncoding {
    OpnsOrIpns = 0,
    Vga = 1,
    Hga = 2,
    Pga = 3,
    Opns = 4,
    Ipns = 5,
}

/// `CGaBladeKind`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum CGaBladeKind {
    Undefined = 0,
    Direction = 1,
    Tangent = 2,
    Flat = 3,
    Round = 4,
}
