//! Fits of geometric objects and transformations to data (port of `nuga/estimation`).
//!
//! - [`fit_flat`], [`fit_round`] and [`principal_subspace`] fit objects to points, with derivatives by the points.
//! - [`TransformationFit`] finds the motor, similarity or conformal map between measured objects.
//! - [`ProjectiveMapFit`] and [`fit_outermorphism`] fit linear maps, affine maps, homographies and cameras to points and lines.
//! - [`least_squares()`] is the method behind them, for unknowns that live in a group.
pub mod fitted_objects;
pub mod least_squares;
pub mod linear_maps;
pub mod transformations;

pub use fitted_objects::{fit_flat, fit_round, principal_subspace, FitPoints, FlatFit, RoundFit, SubspaceFit};
pub use least_squares::{least_squares, minimum_norm_solution, LeastSquaresOptions, LeastSquaresResult};
pub use linear_maps::{fit_outermorphism, MapFitData, MapFitOptions, MapFitResult, ProjectiveMapFit};
pub use transformations::{TransformationFit, TransformationFitResult};
