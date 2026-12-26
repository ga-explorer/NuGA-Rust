//! Estimation of the noise covariances from the measurements, while a filter runs or from recorded data (port of
//! `filtering/noise_estimation.py`).
//!
//! The filter carries the derivatives of its mean and its covariance by the unknown noise. They give the derivative g of the logarithm of the
//! likelihood and Fisher's information J for each measurement. The running estimate takes the step `J⁻¹ g` with the information of all
//! measurements up to now, which is the recursive method of maximum likelihood. [`fit_noise`] repeats the filter over recorded data until the
//! likelihood is the largest one.
use std::sync::{Arc, Mutex, MutexGuard};

use super::covariance::{Conditioning, Covariance, IntoCovariance};
use super::covariance_symmetry::average_covariance;
use super::extended_poses::InertialFilter;
use super::kalman_filter::KalmanFilter;
use super::linear::LinearKalmanFilter;
use super::polyphase::PolyphaseTracker;
use super::robust::RobustSolution;
use super::states::StateSpace;
use crate::error::{value_err, Result};
use crate::mat::{self, Mat, Vector};
use crate::symmetry::SymmetryGroup;

/// The step after k measurements is `GAIN / k` times the one of a single measurement. With 1, a bad start would have an influence for a very long
/// time. With 2, the final standard deviation is 15 % larger than the smallest possible one.
const GAIN: f64 = 2.0;

/// What a [`NoiseEstimate`] can change.
#[derive(Debug, Clone, Copy)]
pub enum NoiseStructure<'a> {
    /// The whole matrix.
    Full,
    /// The variance of each coordinate, if the start is a diagonal matrix.
    Diagonal,
    /// One factor for the whole matrix.
    Scale,
    /// All matrices that commute with a group, if the start commutes with it.
    Symmetric(&'a dyn SymmetryGroup),
}

#[derive(Debug, Clone)]
struct State {
    /// The symmetric root, which keeps every structure.
    root: Mat,
    /// An orthonormal basis of the symmetric matrices X with which the covariance C (1 + X) C keeps its structure.
    basis: Vec<Mat>,
    information: Mat,
    memory: Option<f64>,
    is_fixed: bool,
}
impl State {
    /// The changes of the covariance for the coordinates of the structure.
    fn directions(&self) -> Vec<Mat> {
        self.basis.iter().map(|b| &self.root * b * &self.root).collect()
    }
    fn combination(&self, step: &[f64]) -> Mat {
        let n = self.root.nrows();
        self.basis.iter().zip(step).fold(Mat::zeros(n, n), |sum, (b, x)| sum + b * *x)
    }
    /// The smallest and the largest relative change of a variance.
    fn range_of(&self, step: &[f64]) -> (f64, f64) {
        let values = mat::eigvalsh(&self.combination(step));
        (values[0], values[values.len() - 1])
    }
    /// Changes the covariance to `C (1 + X) C`, and returns the matrix T of the new directions in terms of the old ones.
    fn change(&mut self, step: &[f64]) -> Result<Mat> {
        let n = self.root.nrows();
        let new = symmetric_root(&(&self.root * (mat::eye(n) + self.combination(step)) * &self.root))?;
        let turn = mat::solve(&self.root, &new)?;
        self.root = new;
        let turned: Vec<Mat> = self.basis.iter().map(|b| &turn * b * turn.transpose()).collect();
        Ok(Mat::from_fn(self.basis.len(), self.basis.len(), |a, b| self.basis[b].dot(&turned[a])))
    }
}
fn symmetric_root(matrix: &Mat) -> Result<Mat> {
    let n = matrix.nrows();
    let problem = || value_err("the noise must have a positive definite covariance");
    if n == 0 || matrix.ncols() != n || (0..n).any(|i| !(matrix[(i, i)] > 0.0)) {
        return problem();
    }
    let (values, vectors) = mat::eigh(&((matrix + matrix.transpose()) * 0.5));
    if !(values[0] > 1e-14 * values[n - 1]) {
        return problem();
    }
    Ok(mat::scale_cols(&vectors, &Vector::from_fn(n, |i, _| values[i].sqrt())) * vectors.transpose())
}

/// A noise covariance that a filter estimates. It takes the place of the covariance in the methods of the filters.
///
/// A clone is another name for the same estimate. The filters change it with each measurement.
///
/// The errors of n similar objects in one measurement, such as n markers, can share one estimate for a single object.
///
/// ```
/// use nuga::filtering::{fit_noise, LinearKalmanFilter, NoiseEstimate};
/// use nuga::Mat;
/// let noise = NoiseEstimate::new(1, 1.0)?;
/// let data = [0.3, -0.2, 0.1, -0.4, 0.2, 0.0, -0.1, 0.1];
/// let fit = fit_noise(
///     || {
///         let mut filter = LinearKalmanFilter::new(&[0.0], ())?;
///         for z in data {
///             filter.update(&[z], &Mat::identity(1, 1), &noise, None)?;
///         }
///         Ok(filter)
///     },
///     &[&noise],
/// )?;
/// // The state is known to be 0, so the best variance is the mean square.
/// assert!(fit.is_converged && (noise.matrix()[(0, 0)] - 0.045).abs() < 1e-6);
/// # Ok::<(), nuga::NugaError>(())
/// ```
#[derive(Clone)]
pub struct NoiseEstimate {
    state: Arc<Mutex<State>>,
    dimension: usize,
    parameters: usize,
}
impl NoiseEstimate {
    /// An estimate of the whole covariance matrix of a noise with so many numbers. `start` is a first guess, such as one variance or a matrix.
    pub fn new(dimension: usize, start: impl IntoCovariance) -> Result<Self> {
        Self::with_structure(dimension, start, NoiseStructure::Full)
    }
    /// An estimate that keeps a structure.
    pub fn with_structure(dimension: usize, start: impl IntoCovariance, structure: NoiseStructure) -> Result<Self> {
        let mut matrix = start.into_covariance(dimension)?.matrix()?;
        let basis = basis_of(structure, &mut matrix)?;
        let parameters = basis.len();
        let state = State { root: symmetric_root(&matrix)?, information: mat::eye(parameters) * 0.5, basis, memory: None, is_fixed: false };
        Ok(Self { state: Arc::new(Mutex::new(state)), dimension, parameters })
    }
    /// Sets how many samples the guess is worth. Without it, the guess is worth one.
    pub fn with_confidence(self, samples: f64) -> Result<Self> {
        if !(samples > 0.0) {
            return value_err("the confidence must be positive");
        }
        self.state().information = mat::eye(self.parameters) * (0.5 * samples);
        Ok(self)
    }
    /// Sets the number of measurements after which old ones are forgotten, for noise that changes slowly. Without it, the noise is constant and all
    /// measurements count.
    pub fn with_memory(self, measurements: f64) -> Result<Self> {
        if !(measurements >= 2.0) {
            return value_err("the memory must have at least two measurements");
        }
        self.state().memory = Some(measurements);
        Ok(self)
    }
    fn state(&self) -> MutexGuard<'_, State> {
        self.state.lock().unwrap_or_else(|e| e.into_inner())
    }
    pub fn dimension(&self) -> usize {
        self.dimension
    }
    /// The number of independent changes that the structure allows.
    pub fn parameter_count(&self) -> usize {
        self.parameters
    }
    /// The present estimate.
    pub fn matrix(&self) -> Mat {
        let s = self.state();
        &s.root * s.root.transpose()
    }
    /// Fisher's information about the relative changes of the covariance, in the coordinates of the structure.
    pub fn information(&self) -> Mat {
        self.state().information.clone()
    }
    /// The standard deviation of the error of each variance on the diagonal of [`Self::matrix`].
    pub fn variance_deviations(&self) -> Result<Vector> {
        let s = self.state();
        let directions = s.directions();
        let rows = Mat::from_fn(self.parameters, self.dimension, |a, i| directions[a][(i, i)]);
        let solved = mat::solve(&s.information, &rows)?;
        Ok(Vector::from_fn(self.dimension, |i, _| rows.column(i).dot(&solved.column(i)).max(0.0).sqrt()))
    }
    pub fn is_fixed(&self) -> bool {
        self.state().is_fixed
    }
    /// Chooses if the filters use the present value without changing it.
    pub fn set_fixed(&self, is_fixed: bool) {
        self.state().is_fixed = is_fixed;
    }
    /// The covariance of `G w` for a noise w with this covariance, for example the noise of an acceleration that changes a velocity and a position. It
    /// remembers this estimate.
    pub fn through(&self, matrix: &Mat) -> Result<MappedNoise> {
        if matrix.ncols() != self.dimension {
            return value_err("the matrix needs one column for each coordinate of the noise");
        }
        Ok(MappedNoise { estimate: self.clone(), matrix: matrix.clone() })
    }
    pub(crate) fn is(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.state, &other.state)
    }
    pub(crate) fn root(&self) -> Mat {
        self.state().root.clone()
    }
    fn mapped(&self, matrix: &Mat) -> Covariance {
        Covariance::with_source(matrix * self.root(), self.clone(), matrix.clone())
    }
}
impl PartialEq for NoiseEstimate {
    /// True for two names of the same estimate.
    fn eq(&self, other: &Self) -> bool {
        self.is(other)
    }
}
impl std::fmt::Debug for NoiseEstimate {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "NoiseEstimate({:?})", mat::to_row_vec(&self.matrix()))
    }
}
impl IntoCovariance for &NoiseEstimate {
    /// The covariance of independent copies of the noise with n numbers together.
    fn into_covariance(self, n: usize) -> Result<Covariance> {
        let d = self.dimension;
        if n % d != 0 {
            return value_err(format!("expected a covariance of {n} coordinates, not of {d}"));
        }
        let one = self.mapped(&mat::eye(d));
        Ok(if n == d { one } else { Covariance::join(&vec![&one; n / d]) })
    }
    fn object_dimension(&self) -> Option<usize> {
        Some(self.dimension)
    }
}

/// The noise `G w` for a noise w with an estimated covariance. The filters read the present value when they use it.
#[derive(Debug, Clone, PartialEq)]
pub struct MappedNoise {
    estimate: NoiseEstimate,
    matrix: Mat,
}
impl MappedNoise {
    pub fn estimate(&self) -> &NoiseEstimate {
        &self.estimate
    }
    pub fn dimension(&self) -> usize {
        self.matrix.nrows()
    }
}
impl IntoCovariance for &MappedNoise {
    fn into_covariance(self, n: usize) -> Result<Covariance> {
        self.estimate.mapped(&self.matrix).into_covariance(n)
    }
}

fn basis_of(structure: NoiseStructure, start: &mut Mat) -> Result<Vec<Mat>> {
    let n = start.nrows();
    let unit = |i: usize, j: usize, x: f64| {
        let mut m = Mat::zeros(n, n);
        (m[(i, j)], m[(j, i)]) = (x, x);
        m
    };
    let full = || (0..n).flat_map(|i| (0..=i).map(move |j| (i, j))).map(|(i, j)| unit(i, j, if i == j { 1.0 } else { 0.5f64.sqrt() }));
    match structure {
        NoiseStructure::Scale => Ok(vec![mat::eye(n) / (n as f64).sqrt()]),
        NoiseStructure::Full => Ok(full().collect()),
        NoiseStructure::Diagonal => {
            let d = Mat::from_diagonal(&start.diagonal());
            if mat::max_abs(&(&*start - &d)) > 1e-14 * mat::max_abs(&d) {
                return value_err("the start of a diagonal noise must be a diagonal matrix");
            }
            *start = d;
            Ok((0..n).map(|i| unit(i, i, 1.0)).collect())
        }
        NoiseStructure::Symmetric(group) => {
            if group.dimension() != n || mat::max_abs(&(average_covariance(&*start, group)?.matrix()? - &*start)) > 1e-9 * mat::max_abs(start) {
                return value_err("the start does not have the symmetry of the group");
            }
            let full: Vec<Mat> = full().collect();
            let means: Vec<Mat> = full.iter().map(|m| group.average(m)).collect::<Result<_>>()?;
            let projection = Mat::from_fn(full.len(), full.len(), |a, b| 0.5 * (means[a].dot(&full[b]) + means[b].dot(&full[a])));
            let (values, vectors) = mat::eigh(&projection);
            let combine = |k: usize| full.iter().enumerate().fold(Mat::zeros(n, n), |sum, (a, m)| sum + m * vectors[(a, k)]);
            Ok((0..full.len()).filter(|k| values[*k] > 0.5).map(combine).collect())
        }
    }
}

/// The derivatives of a filter by the noise estimates that it uses, and what they say about the noise.
#[derive(Debug, Clone)]
pub struct NoiseLearner {
    estimates: Vec<NoiseEstimate>,
    /// One row for each parameter.
    means: Mat,
    covariances: Vec<Mat>,
    information: Mat,
    count: usize,
    score: Vector,
    fisher: Mat,
}
impl NoiseLearner {
    fn new(dimension: usize) -> Self {
        let none = || Mat::zeros(0, 0);
        Self { estimates: vec![], means: Mat::zeros(0, dimension), covariances: vec![], information: none(), count: 0, score: Vector::zeros(0), fisher: none() }
    }
    /// The estimates that the filter used up to now.
    pub fn estimates(&self) -> &[NoiseEstimate] {
        &self.estimates
    }
    /// The number of measurements that changed the estimates.
    pub fn count(&self) -> usize {
        self.count
    }
    /// The derivative of the logarithm of the likelihood by the parameters of all estimates, if the noise is fixed.
    pub fn score(&self) -> &Vector {
        &self.score
    }
    /// The information of the measurements alone, if the noise is fixed.
    pub fn fisher(&self) -> &Mat {
        &self.fisher
    }
    /// The first parameter of an estimate.
    fn start_of(&self, estimate: &NoiseEstimate) -> usize {
        self.estimates.iter().take_while(|e| !e.is(estimate)).map(|e| e.parameters).sum()
    }
    /// The derivatives of a noise covariance by all parameters.
    fn changes(&mut self, noise: &Covariance) -> Vec<Mat> {
        for (e, _) in noise.sources() {
            if !self.estimates.iter().any(|x| x.is(e)) {
                self.estimates.push(e.clone());
                let (k, n) = (e.parameters, self.means.ncols());
                self.means = mat::vstack(&[&self.means, &Mat::zeros(k, n)], n);
                self.covariances.extend(std::iter::repeat_n(Mat::zeros(n, n), k));
                self.score = self.score.clone().resize_vertically(self.score.len() + k, 0.0);
                (self.information, self.fisher) = (extend(&self.information, &e.information()), extend(&self.fisher, &Mat::zeros(k, k)));
            }
        }
        let n = noise.dimension();
        let mut result = vec![Mat::zeros(n, n); self.covariances.len()];
        for (e, m) in noise.sources() {
            let start = self.start_of(e);
            for (i, d) in e.state().directions().iter().enumerate() {
                result[start + i] += m * d * m.transpose();
            }
        }
        result
    }

    /// The state gets other coordinates, and its dependence on the noise is forgotten.
    pub(crate) fn restart(&mut self, dimension: usize) {
        self.means = Mat::zeros(self.covariances.len(), dimension);
        self.covariances.iter_mut().for_each(|p| *p = Mat::zeros(dimension, dimension));
    }
    /// A linear change of the coordinates of the state.
    pub(crate) fn map(&mut self, matrix: &Mat) {
        self.means = &self.means * matrix.transpose();
        self.covariances.iter_mut().for_each(|p| *p = matrix * &*p * matrix.transpose());
    }
    pub(crate) fn predict(&mut self, matrix: &Mat, noise: &Covariance) {
        let added = self.changes(noise);
        self.map(matrix);
        self.covariances.iter_mut().zip(added).for_each(|(p, q)| *p += q);
    }
    /// The measurement with the derivative H, and the noise that was used.
    pub(crate) fn update(&mut self, c: &Conditioning, h: &Mat, noise: &Covariance, innovation: &Vector, solution: Option<&RobustSolution>) -> Result<()> {
        let added = self.changes(noise);
        let count = self.covariances.len();
        if count == 0 {
            return Ok(());
        }
        let (k, w) = (c.gain(), c.whitening_matrix());
        let y = &w * innovation;
        let shift = -&self.means * h.transpose();
        let moved = &shift * w.transpose();
        // Correct errors with weights below 1 would look too small.
        let of_noise = solution.filter(|s| s.shares.iter().any(|x| *x != 1.0)).map(|s| {
            let p = noise.root() * noise.root().transpose();
            &w * mat::scale_rows(&p, &s.shares.add_scalar(-1.0)) * w.transpose()
        });
        let spreads: Vec<Mat> = self.covariances.iter().zip(&added).map(|(p, q)| h * p * h.transpose() + q).collect();
        let whitened: Vec<Mat> = spreads.iter().map(|s| &w * s * w.transpose()).collect();
        let mut score = -&moved * &y;
        for a in 0..count {
            let mut trace = whitened[a].trace();
            if let Some(n) = &of_noise {
                trace += (&w * &added[a] * w.transpose()).dot(&n.transpose());
            }
            score[a] += 0.5 * ((&whitened[a] * &y).dot(&y) - trace);
        }
        let fisher = Mat::from_fn(count, count, |a, b| 0.5 * whitened[a].dot(&whitened[b])) + &moved * moved.transpose();
        // The state after the measurement.
        let rest = mat::eye(self.means.ncols()) - &k * h;
        self.means += &shift * k.transpose();
        for a in 0..count {
            let gain = &self.covariances[a] * h.transpose() * w.transpose() - &k * &spreads[a] * w.transpose();
            let mut row = self.means.row_mut(a);
            row += (gain * &y).transpose();
            self.covariances[a] = &rest * &self.covariances[a] * rest.transpose() + &k * &added[a] * k.transpose();
        }
        self.learn(score, fisher)
    }
    fn learn(&mut self, score: Vector, fisher: Mat) -> Result<()> {
        self.score += &score;
        self.fisher += &fisher;
        let of_each = |f: &dyn Fn(&NoiseEstimate) -> f64| Vector::from_vec(self.estimates.iter().flat_map(|e| vec![f(e); e.parameters]).collect());
        let is_free = of_each(&|e| if e.is_fixed() { 0.0 } else { 1.0 });
        let free: Vec<usize> = (0..score.len()).filter(|i| is_free[*i] > 0.0).collect();
        if free.is_empty() || fisher.iter().all(|x| *x == 0.0) {
            return Ok(());
        }
        self.count += 1;
        // The first information comes from a bad noise, so its influence decays.
        let first = 1.0 - (GAIN - 1.0) / (self.count as f64).max(2.0 * GAIN);
        let keep = of_each(&|e| e.state().memory.map_or(first, |m| first.min(1.0 - 1.0 / m)).sqrt());
        self.information = mat::scale_cols(&mat::scale_rows(&self.information, &keep), &keep) + fisher;
        let part = mat::solve_vec(&self.information.select_rows(&free).select_columns(&free), &score.select_rows(&free))?;
        let mut step = Vector::zeros(score.len());
        free.iter().zip(part.iter()).for_each(|(i, x)| step[*i] = *x);
        self.move_by(&step)
    }
    /// Changes all estimates. One step at most doubles or halves each variance.
    fn move_by(&mut self, step: &Vector) -> Result<()> {
        let mut turn = mat::eye(step.len());
        let spread = mat::inv(&self.information)?;
        let mut start = 0;
        for e in &self.estimates {
            let k = e.parameters;
            let mut s = e.state();
            if !s.is_fixed {
                let part = &step.as_slice()[start..start + k];
                let (low, high) = s.range_of(part);
                let size = high.max(-2.0 * low).max(1.0);
                let t = s.change(&part.iter().map(|x| x / size).collect::<Vec<_>>())?;
                turn.view_mut((start, start), (k, k)).copy_from(&t);
                s.information = mat::inv(&spread.view((start, start), (k, k)).into_owned())?;
            }
            start += k;
        }
        self.means = &turn * &self.means;
        let old = std::mem::take(&mut self.covariances);
        let n = self.means.ncols();
        self.covariances = turn.row_iter().map(|t| old.iter().zip(t.iter()).fold(Mat::zeros(n, n), |sum, (p, x)| sum + p * *x)).collect();
        Ok(())
    }
}
/// The present learner, or a new one when the first noise appears that a filter has to estimate.
pub(crate) fn learner_for<'a>(learner: &'a mut Option<NoiseLearner>, noise: &Covariance, dimension: usize) -> Option<&'a mut NoiseLearner> {
    if learner.is_none() && !noise.sources().is_empty() {
        *learner = Some(NoiseLearner::new(dimension));
    }
    learner.as_mut()
}
fn extend(matrix: &Mat, block: &Mat) -> Mat {
    super::covariance::block_diag(&[matrix, block])
}

/// A filter that can tell how probable its measurements are, for [`fit_noise`].
pub trait LikelihoodFilter {
    /// The logarithm of the likelihood of all measurements.
    fn log_likelihood(&self) -> f64;
    /// What the measurements say about the noises that are a [`NoiseEstimate`].
    fn noise_learner(&self) -> Option<&NoiseLearner>;
}
impl<S: StateSpace + 'static> LikelihoodFilter for KalmanFilter<S> {
    fn log_likelihood(&self) -> f64 {
        KalmanFilter::log_likelihood(self)
    }
    fn noise_learner(&self) -> Option<&NoiseLearner> {
        KalmanFilter::noise_learner(self)
    }
}
impl LikelihoodFilter for InertialFilter {
    fn log_likelihood(&self) -> f64 {
        InertialFilter::log_likelihood(self)
    }
    fn noise_learner(&self) -> Option<&NoiseLearner> {
        InertialFilter::noise_learner(self)
    }
}
impl LikelihoodFilter for PolyphaseTracker {
    fn log_likelihood(&self) -> f64 {
        PolyphaseTracker::log_likelihood(self)
    }
    fn noise_learner(&self) -> Option<&NoiseLearner> {
        PolyphaseTracker::noise_learner(self)
    }
}
impl LikelihoodFilter for LinearKalmanFilter {
    fn log_likelihood(&self) -> f64 {
        LinearKalmanFilter::log_likelihood(self)
    }
    fn noise_learner(&self) -> Option<&NoiseLearner> {
        LinearKalmanFilter::noise_learner(self)
    }
}

/// The result of [`fit_noise`].
#[derive(Debug, Clone)]
pub struct NoiseFit<F> {
    /// The largest logarithm of the likelihood.
    pub log_likelihood: f64,
    /// The filter with the final noise after all measurements, for example for its smoother.
    pub filter: F,
    pub iterations: usize,
    pub is_converged: bool,
}

/// Finds the noise with the largest likelihood for recorded data.
///
/// `run` makes a filter, gives it all the data, and returns it. The filter must use the `estimates`, which hold the result at the end. Their
/// information is then the one of the data, and [`NoiseEstimate::variance_deviations`] tells how well the data determine each variance.
///
/// For a linear filter, the derivatives are exact. For a nonlinear one, they leave out the change of the linearisation, so the result can differ
/// from the largest likelihood by a small part of its standard deviation.
pub fn fit_noise<F: LikelihoodFilter>(run: impl FnMut() -> Result<F>, estimates: &[&NoiseEstimate]) -> Result<NoiseFit<F>> {
    fit_noise_with(run, estimates, 50, 1e-6)
}
/// [`fit_noise`] with the largest number of steps, and with the size of the last step in standard deviations.
pub fn fit_noise_with<F: LikelihoodFilter>(
    mut run: impl FnMut() -> Result<F>, estimates: &[&NoiseEstimate], max_iterations: usize, tolerance: f64,
) -> Result<NoiseFit<F>> {
    let before: Vec<bool> = estimates.iter().map(|e| e.is_fixed()).collect();
    estimates.iter().for_each(|e| e.set_fixed(true));
    let result = fit(&mut run, estimates, max_iterations, tolerance);
    estimates.iter().zip(before).for_each(|(e, fixed)| e.set_fixed(fixed));
    result
}
fn fit<F: LikelihoodFilter>(run: &mut dyn FnMut() -> Result<F>, estimates: &[&NoiseEstimate], max_iterations: usize, tolerance: f64) -> Result<NoiseFit<F>> {
    let mut parts = vec![];
    let mut total = 0;
    for e in estimates {
        parts.push(total..total + e.parameters);
        total += e.parameters;
    }
    let block = |m: &Mat, r: &std::ops::Range<usize>| m.view((r.start, r.start), (r.len(), r.len())).into_owned();
    let mut now = run()?;
    let (mut iterations, mut is_converged) = (0, false);
    let fisher = loop {
        let learner = now.noise_learner().filter(|l| estimates.iter().all(|e| l.estimates.iter().any(|x| x.is(e))));
        let Some(learner) = learner else { return value_err("the filter does not use all of the estimates") };
        let rows: Vec<usize> = estimates.iter().flat_map(|e| (0..e.parameters).map(|i| learner.start_of(e) + i)).collect();
        let mut fisher = learner.fisher.select_rows(&rows).select_columns(&rows);
        // Directions that the data say almost nothing about get a small extra information.
        fisher += mat::eye(total) * (1e-9 * fisher.trace().max(1e-300));
        let score = learner.score.select_rows(&rows);
        let step = mat::solve_vec(&fisher, &score)?;
        let expected = step.dot(&score);
        for (e, part) in estimates.iter().zip(&parts) {
            e.state().information = block(&fisher, part);
        }
        if !(expected > tolerance * tolerance) {
            is_converged = true;
            break fisher;
        }
        if iterations == max_iterations {
            break fisher;
        }
        let ranges = estimates.iter().zip(&parts).map(|(e, r)| e.state().range_of(&step.as_slice()[r.clone()]));
        let size = ranges.fold(1.0f64, |size, (low, high)| size.max(high / 3.0).max(-low / 0.75));
        let roots: Vec<Mat> = estimates.iter().map(|e| e.state().root.clone()).collect();
        let (mut factor, mut found) = (1.0 / size, None);
        while factor > 1e-4 / size {
            for ((e, r), root) in estimates.iter().zip(&parts).zip(&roots) {
                let mut s = e.state();
                s.root = root.clone();
                s.change(&step.as_slice()[r.clone()].iter().map(|x| x * factor).collect::<Vec<_>>())?;
            }
            let trial = run()?;
            if trial.log_likelihood() >= now.log_likelihood() - 1e-12 * now.log_likelihood().abs() {
                found = Some(trial);
                break;
            }
            factor *= 0.5;
        }
        let Some(trial) = found else {
            estimates.iter().zip(roots).for_each(|(e, root)| e.state().root = root);
            is_converged = expected < 1e-4;
            break fisher;
        };
        let gain = trial.log_likelihood() - now.log_likelihood();
        now = trial;
        iterations += 1;
        // If a variance goes to zero, the steps do not become small, but the likelihood reaches its limit.
        if gain <= 1e-9 * now.log_likelihood().abs().max(1.0) {
            is_converged = true;
            break fisher;
        }
    };
    // The marginal information of each estimate, given that the others are uncertain too.
    let inverse = mat::inv(&fisher)?;
    for (e, part) in estimates.iter().zip(&parts) {
        e.state().information = mat::inv(&block(&inverse, part))?;
    }
    Ok(NoiseFit { log_likelihood: now.log_likelihood(), filter: now, iterations, is_converged })
}
