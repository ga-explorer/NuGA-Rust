//! Forms on quadratic spaces (port of `nuga/forms`).
//!
//! - [`BilinearForm`] is a number `b(x, y)` for two vectors, such as an inertia, a stiffness, a weight or a power.
//! - [`PrincipalAxes`] holds the principal values and axes of a symmetric form, relative to the metric or to a second form.
//! - [`AlternatingForm`] changes its sign with the order of its vectors. One of degree 1 is a linear form.
//! - [`DifferentialForm`] is an alternating form at every point, with its exterior derivative and its integral.
pub mod alternating;
pub mod bilinear;
pub mod differential;

pub use alternating::AlternatingForm;
pub use bilinear::{BilinearForm, PrincipalAxes};
pub use differential::DifferentialForm;
