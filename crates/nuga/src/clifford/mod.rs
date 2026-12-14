//! Dense Clifford algebra over a symmetric bilinear form (port of `nuga/clifford`).
pub mod form;
pub mod multivector;
pub use form::{QuadraticForm, Signature};
pub use multivector::{vectors, Multivector, MAX_DIMENSION};
