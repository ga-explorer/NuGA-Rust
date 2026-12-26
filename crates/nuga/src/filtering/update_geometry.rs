//! The update of the linear filter as a projection of vectors (port of `filtering/update_geometry.py`).
use super::covariance::{Covariance, IntoCovariance};
use crate::error::{value_err, Result};
use crate::mat::{self, Mat, Vector};
use crate::{Space, Subspace};

/// A linear measurement as vectors and a blade of a Euclidean space.
///
/// Each random number of the problem with variance 1 is an axis of the space: first those of the state, then those of the noise. A random
/// variable with mean 0 is a vector, and the covariance of two variables is their inner product. The measured variables span
/// `measurement_blade`. The best estimate of the state is the projection on this blade, the error of the estimate is the rejection, and
/// the weight of the blade is the root of the determinant of the innovation covariance.
///
/// This view is for teaching and for checks. `LinearKalmanFilter` gives the same numbers.
#[derive(Debug, Clone)]
pub struct UpdateGeometry {
    pub mean: Vector,
    pub space: Space,
    /// One row for each coordinate of the state.
    pub state_vectors: Mat,
    /// One row for each measured number.
    pub measurement_vectors: Mat,
    pub innovation: Vector,
    /// The outer product of the measurement vectors.
    pub measurement_blade: Subspace,
}
impl UpdateGeometry {
    pub fn new(mean: &Vector, covariance: impl IntoCovariance, measured: &[f64], matrix: &Mat, noise: impl IntoCovariance) -> Result<Self> {
        let (n, m) = (mean.len(), measured.len());
        if matrix.shape() != (m, n) {
            return value_err("the matrix needs one row for each measured number and one column for each coordinate of the state");
        }
        let (p, r) = (covariance.into_covariance(n)?, noise.into_covariance(m)?);
        if !p.is_finite() {
            return value_err("a state with unknown directions has no finite vectors");
        }
        let k = r.root().ncols();
        let space = Space::euclidean(p.root().ncols() + k)?;
        let measurement_vectors = mat::hstack(&[&(matrix * p.root()), r.root()], m);
        let measurement_blade = space.subspace(&measurement_vectors.transpose(), 1.0, false)?;
        if measurement_blade.is_zero() {
            return value_err("the measurements depend on each other, so their outer product is zero");
        }
        Ok(Self {
            state_vectors: mat::hstack(&[p.root(), &Mat::zeros(n, k)], n),
            innovation: Vector::from_column_slice(measured) - matrix * mean,
            mean: mean.clone(),
            space,
            measurement_vectors,
            measurement_blade,
        })
    }
    /// The vector y of the measurement blade whose inner products with the measurement vectors are the innovations. It has the most probable
    /// values of all random numbers, and `|y|²` is the normalised innovation squared.
    pub fn data_vector(&self) -> Result<Vector> {
        let q = self.measurement_blade.basis_matrix();
        Ok(q * mat::solve_vec(&(&self.measurement_vectors * q), &self.innovation)?)
    }
    /// The updated mean.
    pub fn estimate(&self) -> Result<Vector> {
        Ok(&self.mean + &self.state_vectors * self.data_vector()?)
    }
    /// The rejections of the state vectors from the measurement blade, as rows.
    pub fn error_vectors(&self) -> Mat {
        let q = self.measurement_blade.basis_matrix();
        &self.state_vectors - (&self.state_vectors * q) * q.transpose()
    }
    /// The updated covariance, the inner products of the error vectors.
    pub fn covariance(&self) -> Result<Covariance> {
        Covariance::from_root(self.error_vectors())
    }
    pub fn log_likelihood(&self) -> Result<f64> {
        let y = self.data_vector()?;
        let constant = self.innovation.len() as f64 * (2.0 * std::f64::consts::PI).ln();
        Ok(-0.5 * (y.norm_squared() + constant) - self.measurement_blade.weight().abs().ln())
    }
}
