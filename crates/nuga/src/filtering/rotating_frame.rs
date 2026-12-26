//! Filters for systems that are constant in a turning frame (port of `filtering/rotating_frame.py`).
use super::covariance::{Covariance, IntoCovariance};
use super::gaussian::Gaussian;
use super::linear::{LinearKalmanFilter, UpdateResult};
use super::riccati::{FilterStep, SteadyState};
use super::robust::OutlierRule;
use super::states::VectorStates;
use crate::error::{value_err, Result};
use crate::mat::{self, Mat, Vector};
use crate::symmetry::groups::quarter_turn_matrix;
use crate::symmetry::operators::{complex_linear_part, conjugate_linear_part};

/// The rotation of (Re z, Im z) by `e^{iφ}` for a number of complex numbers z, such as space vectors in a dq frame.
pub fn frame_rotation(angle: f64, copies: usize) -> Mat {
    let (s, c) = angle.sin_cos();
    mat::eye(2 * copies) * c + quarter_turn_matrix(copies) * s
}
/// The matrix of the multiplication by i on (Re z, Im z).
pub fn complex_structure(copies: usize) -> Mat {
    quarter_turn_matrix(copies)
}

/// A Kalman filter for a system whose matrices are constant in a frame that turns by the same rotation in each step.
///
/// In the frame, `x' = F x + c + w` and `z = H x + v` with constant matrices. The state in the frame that stands still is `Tᵏ x` and the measurement
/// is `Tₘᵏ z` in the step k. The filter works in the frame, so it needs no matrices that depend on time, and it has a steady state even if the system
/// seen from outside has none.
///
/// ```
/// use nuga::{filtering::{frame_rotation, FilterStep, RotatingFrameFilter}, mat};
/// // A phasor of 50 Hz with 1000 samples in a second. Its amplitude and phase change slowly.
/// let turn = frame_rotation(2.0 * std::f64::consts::PI * 0.05, 1);
/// let step = FilterStep::new(&mat::eye(2), 1e-6, &mat::eye(2), 0.01)?;
/// let mut filter = RotatingFrameFilter::new(&[0.0; 2], 10.0, step, &turn, &turn)?;
/// for k in 1..100 {
///     let angle = 2.0 * std::f64::consts::PI * 0.05 * k as f64;
///     filter.predict()?;
///     filter.update(&[angle.cos(), angle.sin()], None)?;
/// }
/// assert!((filter.frame_estimate().mean()[0] - 1.0).abs() < 1e-3);
/// # Ok::<(), nuga::NugaError>(())
/// ```
#[derive(Debug, Clone)]
pub struct RotatingFrameFilter {
    step: FilterStep,
    rotation: Mat,
    measurement_rotation: Mat,
    turn: Mat,
    measurement_turn: Mat,
    path: Option<Vec<Mat>>,
    count: usize,
    steady: Option<SteadyState>,
    filter: LinearKalmanFilter,
}
impl RotatingFrameFilter {
    /// `rotation` and `measurement_rotation` are the orthogonal matrices T and Tₘ, for example from [`frame_rotation`].
    pub fn new(mean: &[f64], covariance: impl IntoCovariance, step: FilterStep, rotation: &Mat, measurement_rotation: &Mat) -> Result<Self> {
        let (n, m) = (step.dimension(), step.measurement_matrix().nrows());
        for (t, k) in [(rotation, n), (measurement_rotation, m)] {
            if t.shape() != (k, k) || !(mat::max_abs(&(t * t.transpose() - mat::eye(k))) <= 1e-12) {
                return value_err("a rotation must be an orthogonal matrix with the size of the state or of the measurement");
            }
        }
        if mean.len() != n {
            return value_err("the mean needs one number for each coordinate");
        }
        Ok(Self {
            step,
            rotation: rotation.clone(),
            measurement_rotation: measurement_rotation.clone(),
            turn: mat::eye(n),
            measurement_turn: mat::eye(m),
            path: Some(vec![mat::eye(n)]),
            count: 0,
            steady: None,
            filter: LinearKalmanFilter::new(mean, covariance)?,
        })
    }
    /// The filter with the gain of the steady state from the beginning.
    ///
    /// Then only the mean changes, which is as cheap as a fixed controller, but the start is not optimal. This filter has no smoother.
    pub fn with_steady_gain(mut self) -> Result<Self> {
        let steady = self.step.steady_state()?;
        if !steady.is_stable {
            return value_err("the filter has no stable steady state");
        }
        self = self.without_history();
        self.filter.set_state(self.filter.mean().clone(), steady.estimate.clone());
        self.steady = Some(steady);
        Ok(self)
    }
    /// The filter without a record of its steps. It needs less memory, and it has no smoother.
    pub fn without_history(self) -> Self {
        Self { path: None, filter: self.filter.without_history(), ..self }
    }
    /// The system in the frame.
    pub fn step(&self) -> &FilterStep {
        &self.step
    }
    /// The covariances and the gain after a long time, in the frame.
    pub fn steady_state(&self) -> Result<SteadyState> {
        self.step.steady_state()
    }
    pub fn log_likelihood(&self) -> f64 {
        self.filter.log_likelihood()
    }

    /// One step in time.
    pub fn predict(&mut self) -> Result<()> {
        self.predict_with_offset(&vec![0.0; self.step.dimension()])
    }
    /// One step in time. `offset` is the vector c in the frame, for example a known input.
    pub fn predict_with_offset(&mut self, offset: &[f64]) -> Result<()> {
        let (s, f) = (&self.step, &mut self.filter);
        match &self.steady {
            None => f.predict_with_offset(s.matrix(), s.noise(), offset)?,
            Some(_) if offset.len() != s.dimension() => return value_err("the offset needs one number for each coordinate"),
            Some(steady) => {
                let mean = s.matrix() * f.mean() + Vector::from_column_slice(offset);
                f.set_state(mean, steady.prediction.clone());
            }
        }
        self.count += 1;
        self.turn = &self.rotation * &self.turn;
        self.measurement_turn = &self.measurement_rotation * &self.measurement_turn;
        if self.count % 64 == 0 {
            // One Newton step removes the rounding errors that would make the products lose their orthogonality.
            for t in [&mut self.turn, &mut self.measurement_turn] {
                *t = &*t * 1.5 - &*t * t.transpose() * &*t * 0.5;
            }
        }
        if let Some(path) = &mut self.path {
            path.push(self.turn.clone());
        }
        Ok(())
    }
    /// Uses a measurement in the frame that stands still. A value that is NaN is missing, which is not allowed with a steady gain.
    ///
    /// The innovation of the result belongs to the turning frame. `outliers` is as in [`LinearKalmanFilter::update`]. A robust loss gives all values a
    /// common weight. It changes the gain, so a filter with a steady gain has none.
    pub fn update(&mut self, measured: &[f64], outliers: impl Into<OutlierRule>) -> Result<UpdateResult> {
        let (s, f, outliers) = (&self.step, &mut self.filter, outliers.into());
        if self.steady.is_some() && matches!(outliers, OutlierRule::Robust(..)) {
            return value_err("a filter with a steady gain has no robust update");
        }
        if matches!(outliers, OutlierRule::Robust(_, Some(_))) {
            return value_err("the values belong to a turning frame, so they have a common weight");
        }
        if measured.len() != s.measurement_matrix().nrows() {
            return value_err("the matrix needs one row for each measured number");
        }
        let present: Vec<usize> = (0..measured.len()).filter(|i| !measured[*i].is_nan()).collect();
        if present.len() < measured.len() {
            if self.steady.is_some() {
                return value_err("a filter with a steady gain needs all values");
            }
            // The numbers that are present are combinations of the numbers in the frame.
            let rows = self.measurement_turn.select_rows(&present);
            let z: Vec<f64> = present.iter().map(|i| measured[*i]).collect();
            return f.update(&z, &(&rows * s.measurement_matrix()), s.measurement_noise().map(&rows), outliers);
        }
        let z = self.measurement_turn.tr_mul(&Vector::from_column_slice(measured));
        if let Some(steady) = &self.steady {
            f.set_state(f.mean().clone(), steady.prediction.clone());
            let result = f.update(z.as_slice(), s.measurement_matrix(), s.measurement_noise(), outliers)?;
            f.set_state(f.mean().clone(), if result.is_accepted { &steady.estimate } else { &steady.prediction }.clone());
            return Ok(result);
        }
        f.update(z.as_slice(), s.measurement_matrix(), s.measurement_noise(), outliers)
    }

    /// The estimate in the turning frame.
    pub fn frame_estimate(&self) -> Gaussian<VectorStates> {
        self.filter.estimate()
    }
    /// The estimate in the frame that stands still.
    pub fn estimate(&self) -> Gaussian<VectorStates> {
        turned(&self.filter.estimate(), &self.turn)
    }
    /// The rotation from the turning frame to the one that stands still, at the present step.
    pub fn frame(&self) -> &Mat {
        &self.turn
    }
    /// The estimates at the start and after each step in time, given all measurements up to now, in the frame that stands still.
    pub fn smooth(&self) -> Result<Vec<Gaussian<VectorStates>>> {
        let path = self.smooth_in_frame()?;
        Ok(path.iter().zip(self.path.as_ref().unwrap()).map(|(g, t)| turned(g, t)).collect())
    }
    /// As [`RotatingFrameFilter::smooth`], in the turning frame.
    pub fn smooth_in_frame(&self) -> Result<Vec<Gaussian<VectorStates>>> {
        self.filter.smooth()
    }
}
fn turned(g: &Gaussian<VectorStates>, t: &Mat) -> Gaussian<VectorStates> {
    let p = g.covariance();
    Gaussian::from_vector(t * g.mean(), Covariance::new(t * p.root(), t * p.unknown()).expect("a rotation keeps a covariance finite"))
}

/// The complex-linear part and the mirror part of a covariance in a turning frame (Theorem 5).
///
/// `structure` is the matrix of the multiplication by i, such as [`complex_structure`]. If the frame turns by `e^{iφ}` in each step, the first part is
/// the mean covariance in the frame that stands still. The mirror part turns there twice as fast as the frame. It is zero if a complex filter is
/// enough.
pub fn mirror_parts(covariance: &Mat, structure: &Mat) -> (Mat, Mat) {
    (complex_linear_part(covariance, structure), conjugate_linear_part(covariance, structure))
}
