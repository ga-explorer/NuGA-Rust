//! The linear Kalman filter and its smoother, with square roots (port of `filtering/linear.py`).
use super::consistency::chi_squared_quantile;
use super::covariance::{Conditioning, Covariance, IntoCovariance};
use super::gaussian::Gaussian;
use super::noise_estimation::{learner_for, NoiseLearner};
use super::robust::{solve_robust, OutlierRule, RobustLoss, RobustSolution};
use super::states::VectorStates;
use super::update_geometry::UpdateGeometry;
use crate::error::{value_err, Result};
use crate::mat::{Mat, Vector};

/// One step in time `x' = F x + c + w`, with the estimate before it.
#[derive(Debug, Clone)]
pub(crate) struct LinearStep {
    /// One column for each of the estimates with this covariance.
    pub mean: Mat,
    pub covariance: Covariance,
    pub matrix: Mat,
    pub offset: Mat,
    pub noise: Covariance,
}
fn column(x: &Vector) -> Mat {
    Mat::from_column_slice(x.len(), 1, x.as_slice())
}

/// The backward pass. The next state acts as an exact measurement of this state with the noise of the step.
pub(crate) fn smooth_backward(steps: &[LinearStep], last: (Mat, Covariance)) -> Result<Vec<(Mat, Covariance)>> {
    let mut result = vec![last];
    for s in steps.iter().rev() {
        let (next_mean, next_covariance) = result.last().unwrap();
        let c = Conditioning::new(&s.covariance, &s.matrix, &s.noise)?;
        let gain = c.gain();
        // The next state is in the range of the prediction, up to rounding errors.
        let e = next_mean - (&s.matrix * &s.mean + &s.offset);
        let smoothed = (&s.mean + &gain * e, next_covariance.map(&gain).plus(&c.posterior));
        result.push(smoothed);
    }
    result.reverse();
    Ok(result)
}

/// What a measurement said about the state.
#[derive(Debug, Clone, PartialEq)]
pub struct UpdateResult {
    /// The measured values minus their prediction.
    pub innovation: Vector,
    /// The innovation as independent numbers with variance 1.
    pub normalized_innovation: Vector,
    /// The logarithm of the density of the measurement. Directions that were unknown before add no infinite constant.
    pub log_likelihood: f64,
    /// False if the outlier test rejected the measurement.
    pub is_accepted: bool,
    /// False if the iterated update did not converge.
    pub is_converged: bool,
    /// With a robust loss, the weight of each group of numbers. A small weight belongs to a wrong measurement.
    pub weights: Option<Vec<f64>>,
}
impl UpdateResult {
    pub(crate) fn new(innovation: Vector, normalized_innovation: Vector, log_likelihood: f64) -> Self {
        Self { innovation, normalized_innovation, log_likelihood, is_accepted: true, is_converged: true, weights: None }
    }
    pub fn degrees_of_freedom(&self) -> usize {
        self.normalized_innovation.len()
    }
    /// For a correct filter, a sample of the χ² distribution with [`Self::degrees_of_freedom`].
    pub fn normalized_innovation_squared(&self) -> f64 {
        self.normalized_innovation.norm_squared()
    }
    pub(crate) fn is_outlier(&self, gate: Option<f64>) -> Result<bool> {
        Ok(match gate {
            Some(p) if self.degrees_of_freedom() > 0 => self.normalized_innovation_squared() > chi_squared_quantile(p, self.degrees_of_freedom())?,
            _ => false,
        })
    }
}

/// A solved update.
pub(crate) struct Conditioned {
    pub conditioning: Conditioning,
    /// The noise that it used.
    pub noise: Covariance,
    pub result: UpdateResult,
    /// The weights of a robust update.
    pub solution: Option<RobustSolution>,
}
/// The update for normal or robust measurements. `create` makes the conditioning for a noise.
pub(crate) fn condition(
    create: impl Fn(&Covariance) -> Result<Conditioning>, innovation: Vector, noise: Covariance, (loss, groups): (Option<RobustLoss>, Option<&[usize]>),
    is_finite: bool, size: Option<&Vector>, residual: Option<&Vector>,
) -> Result<Conditioned> {
    let (c, noise, solution) = match loss {
        Some(loss) if !innovation.is_empty() => {
            let (c, r, s) = solve_robust(create, &innovation, &noise, loss, groups, is_finite, residual)?;
            (c, r, Some(s))
        }
        _ => (create(&noise)?, noise, None),
    };
    let y = c.whiten(&innovation, size)?;
    let density = c.log_likelihood(&y) + solution.as_ref().map_or(0.0, |s| s.correction);
    let mut result = UpdateResult::new(innovation, y, density);
    if let Some(s) = &solution {
        (result.is_converged, result.weights) = (s.is_converged, Some(s.weights.clone()));
    }
    Ok(Conditioned { conditioning: c, noise, result, solution })
}

/// The Kalman filter for `x' = F x + c + w` and `z = H x + c + v`.
///
/// The covariances of the start and of the noises can be singular. A start with unknown directions needs no large numbers:
/// `Covariance::unknown_all(n)`. A noise can also be a [`super::NoiseEstimate`], which the filter then improves with each measurement.
///
/// ```
/// use nuga::filtering::{Covariance, LinearKalmanFilter};
/// use nuga::mat::from_row_slice;
/// let mut filter = LinearKalmanFilter::new(&[0.0, 0.0], Covariance::unknown_all(2))?;
/// for z in [0.1, 1.0, 2.1] {
///     filter.update(&[z], &from_row_slice(1, 2, &[1.0, 0.0]), 0.01, None)?;
///     filter.predict(&from_row_slice(2, 2, &[1.0, 1.0, 0.0, 1.0]), ())?;
/// }
/// assert!((filter.mean()[1] - 1.0).abs() < 1e-9);
/// # Ok::<(), nuga::NugaError>(())
/// ```
#[derive(Debug, Clone)]
pub struct LinearKalmanFilter {
    mean: Vector,
    covariance: Covariance,
    log_likelihood: f64,
    history: Option<Vec<LinearStep>>,
    learner: Option<NoiseLearner>,
}
impl LinearKalmanFilter {
    pub fn new(mean: &[f64], covariance: impl IntoCovariance) -> Result<Self> {
        let covariance = covariance.into_covariance(mean.len())?.fixed();
        Ok(Self { mean: Vector::from_column_slice(mean), covariance, log_likelihood: 0.0, history: Some(vec![]), learner: None })
    }
    /// The filter without a history for the smoother.
    pub fn without_history(mut self) -> Self {
        self.history = None;
        self
    }
    pub fn dimension(&self) -> usize {
        self.mean.len()
    }
    pub fn mean(&self) -> &Vector {
        &self.mean
    }
    pub fn covariance(&self) -> &Covariance {
        &self.covariance
    }
    /// The sum of the logarithms of the densities of all accepted measurements.
    pub fn log_likelihood(&self) -> f64 {
        self.log_likelihood
    }
    /// What the measurements say about the noises that are a [`super::NoiseEstimate`].
    pub fn noise_learner(&self) -> Option<&NoiseLearner> {
        self.learner.as_ref()
    }
    /// Changes the estimate without a record in the history.
    pub(super) fn set_state(&mut self, mean: Vector, covariance: Covariance) {
        (self.mean, self.covariance) = (mean, covariance);
    }
    pub(super) fn set_log_likelihood(&mut self, value: f64) {
        self.log_likelihood = value;
    }
    pub fn estimate(&self) -> Gaussian<VectorStates> {
        Gaussian::from_vector(self.mean.clone(), self.covariance.clone())
    }

    /// One step in time, `x' = F x + w`.
    pub fn predict(&mut self, matrix: &Mat, noise: impl IntoCovariance) -> Result<()> {
        self.predict_with_offset(matrix, noise, &vec![0.0; matrix.nrows()])
    }
    /// One step in time, `x' = F x + c + w`. For a noise `G w` use `Covariance::map`.
    pub fn predict_with_offset(&mut self, matrix: &Mat, noise: impl IntoCovariance, offset: &[f64]) -> Result<()> {
        if matrix.ncols() != self.dimension() || matrix.nrows() != offset.len() {
            return value_err("the matrix needs one column for each coordinate of the state, and one row for each number of the offset");
        }
        let q = noise.into_covariance(matrix.nrows())?;
        let c = Vector::from_column_slice(offset);
        let mean = matrix * &self.mean + &c;
        if let Some(learner) = learner_for(&mut self.learner, &q, self.mean.len()) {
            learner.predict(matrix, &q);
        }
        let q = q.fixed();
        let covariance = self.covariance.map(matrix).plus(&q);
        let (mean, covariance) = (std::mem::replace(&mut self.mean, mean), std::mem::replace(&mut self.covariance, covariance));
        if let Some(h) = &mut self.history {
            h.push(LinearStep { mean: column(&mean), covariance, matrix: matrix.clone(), offset: column(&c), noise: q });
        }
        Ok(())
    }

    /// The measurement `z = H x + v`. The values that are NaN are missing.
    ///
    /// `outliers` says what to do with wrong values: `None`, the probability of an outlier test such as `0.999`, or a [`RobustLoss`] that lowers
    /// their influence. With a loss, all numbers get a common weight. Use [`RobustLoss::for_each`] for smaller groups. The filter cannot recognise a
    /// wrong value before the state is known, and it does not change old weights. The smoother of [`super::KalmanFilter`] does.
    pub fn update(&mut self, measured: &[f64], matrix: &Mat, noise: impl IntoCovariance, outliers: impl Into<OutlierRule>) -> Result<UpdateResult> {
        self.update_near(measured, matrix, noise, outliers.into(), None)
    }
    /// The update with the weights that belong to a state, if one is given.
    pub(super) fn update_near(
        &mut self, measured: &[f64], matrix: &Mat, noise: impl IntoCovariance, outliers: OutlierRule, state: Option<&Vector>,
    ) -> Result<UpdateResult> {
        if matrix.shape() != (measured.len(), self.dimension()) {
            return value_err("the matrix needs one row for each measured number and one column for each coordinate of the state");
        }
        let mut r = noise.into_covariance(measured.len())?;
        let (loss, mut groups) = outliers.loss(measured.len())?;
        let (mut z, mut h) = (Vector::from_column_slice(measured), matrix.clone());
        let present: Vec<usize> = (0..z.len()).filter(|i| !z[*i].is_nan()).collect();
        if present.len() < z.len() {
            (z, h, r) = (z.select_rows(&present), h.select_rows(&present), r.rows(&present));
            groups = groups.map(|g| present.iter().map(|i| g[*i]).collect());
        }
        let (e, size) = (&z - &h * &self.mean, z.abs() + h.abs() * self.mean.abs());
        let residual = state.map(|x| &z - &h * x);
        let create = |r: &Covariance| Conditioning::new(&self.covariance, &h, r);
        let Conditioned { conditioning: c, noise: r, mut result, solution } =
            condition(create, e, r, (loss, groups.as_deref()), self.covariance.is_finite(), Some(&size), residual.as_ref())?;
        if result.is_outlier(outliers.gate())? {
            result.is_accepted = false;
            return Ok(result);
        }
        if let Some(learner) = learner_for(&mut self.learner, &r, self.mean.len()) {
            learner.update(&c, &h, &r, &result.innovation, solution.as_ref())?;
        }
        self.mean += c.shift(&result.innovation, &result.normalized_innovation);
        self.covariance = c.posterior;
        self.log_likelihood += result.log_likelihood;
        Ok(result)
    }

    /// The update with a measurement as a projection. It does not change the filter.
    pub fn as_blade(&self, measured: &[f64], matrix: &Mat, noise: impl IntoCovariance) -> Result<UpdateGeometry> {
        UpdateGeometry::new(&self.mean, &self.covariance, measured, matrix, noise)
    }

    /// The estimates at the start and after each step in time, given all measurements up to now.
    ///
    /// Robust measurements keep the weights that they had in the filter. The smoother of [`super::KalmanFilter`] finds new ones.
    pub fn smooth(&self) -> Result<Vec<Gaussian<VectorStates>>> {
        let Some(history) = &self.history else { return value_err("the filter was made without a history") };
        let path = smooth_backward(history, (column(&self.mean), self.covariance.clone()))?;
        Ok(path.into_iter().map(|(m, p)| Gaussian::from_vector(m.column(0).into_owned(), p)).collect())
    }
}
