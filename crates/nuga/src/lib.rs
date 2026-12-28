//! NuGA: numerical geometric algebra over real quadratic spaces.
//!
//! This crate is a port of the Python library NuGApy (`nuga`). Module layout mirrors
//! the Python package one to one so that `PORT_MAP.toml` can track which Rust file
//! corresponds to which Python file.
pub mod error;
pub mod mat;
pub mod tolerances;
pub mod kernels;
pub mod rng;

pub use error::{NugaError, Result};
pub use mat::{Mat, Vector};
pub use tolerances::Tolerances;
pub mod spaces;
pub mod subspaces;
pub mod bivectors;
pub mod similitudes;
pub mod converters;
pub mod algebra;
#[allow(deprecated)]
pub mod clifford;
pub mod geometry;
pub mod linalg;
pub mod signals;
pub mod symmetry;
pub mod calculus;
pub mod outermorphisms;
pub mod forms;
pub mod estimation;
pub mod filtering;

pub use bivectors::Bivector;
pub use forms::BilinearForm;
pub use outermorphisms::{OuterDerivation, Outermorphism};
pub use similitudes::Similitude;
pub use spaces::Space;
pub use subspaces::Subspace;
#[cfg(feature = "harness")]
pub mod harness;
