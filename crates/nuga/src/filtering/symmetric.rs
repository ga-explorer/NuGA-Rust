//! Linear filters for systems with a symmetry (port of `filtering/symmetric.py`).
//!
//! If the matrices of a system commute with a group, the filter commutes with it too. Each mode of the group then has its own small filter. A mode
//! that the space contains several times in the same way has several estimates, but only one covariance and gain.
//!
//! The coordinates of a mode that is not of real type are complex numbers z. This module writes them as (Re z, Im z), and a complex matrix M as
//! `[Re M, −Im M; Im M, Re M]`.
use super::covariance::{row_norms, Conditioning, Covariance, IntoCovariance};
use super::gaussian::Gaussian;
use super::linear::{smooth_backward, LinearKalmanFilter, LinearStep, UpdateResult};
use super::riccati::FilterStep;
use super::states::VectorStates;
use crate::error::{value_err, Result};
use crate::mat::{self, Mat, Vector};
use crate::symmetry::kernels::{realify, real_part, CMat};
use crate::symmetry::{Group, IntoModes, IrreducibleType, Mode, ModeDecomposition};

/// Orthonormal bases of subspaces that every matrix commuting with the group maps to themselves. Together they span the space, and they are as small
/// as possible.
pub fn invariant_subspaces(group: &Group) -> Result<Vec<Mat>> {
    Ok(ModeDecomposition::new(group.clone())?.modes().iter().flat_map(Mode::real_bases).collect())
}

/// `J a` for a matrix that has the real parts above the imaginary parts: the multiplication by i.
fn times_i(a: &Mat) -> Mat {
    let k = a.nrows() / 2;
    Mat::from_fn(2 * k, a.ncols(), |i, j| if i < k { -a[(i + k, j)] } else { a[(i - k, j)] })
}
fn rank_of(s: &[f64], limit: f64) -> usize {
    s.iter().filter(|x| **x > limit).count()
}

/// The independent numbers `y = T z` for each repetition of a mode, with `y = h x + v` and noise of variance 1.
#[derive(Debug, Clone)]
struct MeasurementPart {
    turns: Vec<Mat>,
    matrix: Mat,
}
#[derive(Debug, Clone)]
struct SplitMeasurement {
    parts: Vec<MeasurementPart>,
    /// The matrix of the numbers that say nothing about the state.
    rest: Mat,
    volume: f64,
}

/// The matrices of a linear system in the coordinates of the modes.
#[derive(Debug, Clone)]
struct SymmetricSystem {
    modes: ModeDecomposition,
    tolerance: f64,
    /// The matrices from the state to the real coordinates of each repetition of each mode.
    analysis: Vec<Vec<Mat>>,
}
impl SymmetricSystem {
    fn new(group: impl IntoModes, tolerance: f64) -> Result<Self> {
        let modes = group.into_modes()?;
        let analysis = modes.modes().iter().map(|m| m.real_bases().iter().map(Mat::transpose).collect()).collect();
        Ok(Self { modes, tolerance, analysis })
    }
    fn dimension(&self) -> usize {
        self.modes.group().dimension()
    }
    fn is_real(&self, mode: usize) -> bool {
        self.modes.modes()[mode].kind() == IrreducibleType::Real
    }
    fn real_form(&self, mode: usize, block: &CMat) -> Mat {
        if self.is_real(mode) { real_part(block) } else { realify(block) }
    }

    fn covariance(&self, p: &Covariance, name: &str) -> Result<Vec<Covariance>> {
        let n = self.dimension();
        let (mut result, mut total, mut count) = (vec![], Mat::zeros(n, n), 0);
        for (i, u) in self.analysis.iter().enumerate() {
            let k = u[0].nrows();
            let scale = (u.len() as f64 * if self.is_real(i) { 1.0 } else { 2.0 }).sqrt();
            let gather = |a: &Mat| {
                let parts: Vec<Mat> = u.iter().flat_map(|l| if self.is_real(i) { vec![l * a] } else { vec![l * a, times_i(&(l * a))] }).collect();
                mat::hstack(&parts.iter().collect::<Vec<_>>(), k)
            };
            let mut lost = Mat::zeros(k, 0);
            if !p.is_finite() {
                let d = mat::svd_full_accurate(&gather(p.unknown()));
                let rank = rank_of(&d.s, 1e-10 * row_norms(p.unknown()).max());
                // The length of the directions keeps the constant of the likelihood.
                lost = Mat::from_fn(k, rank, |r, c| d.u[(r, c)] * d.s[c] / scale);
                count += rank * u.len();
            }
            let part = Covariance::new(gather(p.root()) / scale, lost)?.map(&mat::eye(k));
            let square = part.root() * part.root().transpose();
            total = u.iter().fold(total, |sum, l| sum + l.transpose() * &square * l);
            result.push(part);
        }
        let full = p.root() * p.root().transpose();
        if mat::max_abs(&(total - &full)) > self.tolerance * mat::max_abs(&full) || count != p.unknown().ncols() {
            return value_err(format!("the covariance of the {name} does not have the symmetry. See average_covariance."));
        }
        Ok(result)
    }
    fn matrix(&self, a: &Mat, name: &str) -> Result<Vec<Mat>> {
        if a.shape() != (self.dimension(), self.dimension()) {
            return value_err(format!("{name} needs the size of the state"));
        }
        let blocks = self.modes.blocks(a);
        if mat::max_abs(&(a - self.modes.operator(&blocks))) > self.tolerance * mat::max_abs(a) {
            return value_err(format!("{name} does not commute with the group"));
        }
        Ok(blocks.iter().enumerate().map(|(i, b)| self.real_form(i, b)).collect())
    }
    fn measurement(&self, h: &Mat, noise: &Covariance) -> Result<SplitMeasurement> {
        // Independent numbers with variance 1. The parts that belong to different repetitions are orthogonal.
        let (m, w) = (h.nrows(), noise.whitening()?);
        let white = &w * h;
        self.matrix(&(white.transpose() * &white), "H' R⁻¹ H")?;
        let scale = mat::norm2(&white);
        let (mut parts, mut spans) = (vec![], vec![]);
        for (i, u) in self.analysis.iter().enumerate() {
            let factor = if self.is_real(i) { 1.0 } else { 2.0f64.sqrt() };
            // The real form of W Uᴴ. Its upper half is W Lᵀ.
            let seen = |l: &Mat| {
                let top = &white * l.transpose();
                if self.is_real(i) { top } else { mat::vstack(&[&top, &(&white * times_i(l).transpose())], l.nrows()) }
            };
            let d = mat::svd_full_accurate(&seen(&u[0]));
            let rank = rank_of(&d.s, 1e-10 * scale);
            let across = Mat::from_fn(u[0].nrows(), rank, |r, c| d.vt[(c, r)] * factor / d.s[c]);
            let axes: Vec<Mat> = u.iter().map(|l| &white * l.transpose() * &across).collect();
            let matrix = Mat::from_fn(rank, u[0].nrows(), |r, c| d.s[r] * d.vt[(r, c)] / factor);
            parts.push(MeasurementPart { turns: axes.iter().map(|a| a.transpose() * &w).collect(), matrix });
            spans.extend(axes);
        }
        let used = mat::hstack(&spans.iter().collect::<Vec<_>>(), m);
        let k = used.ncols();
        let rest = if k == 0 { mat::eye(m) } else { mat::col_range(&mat::svd_full_accurate(&used).u, k.min(m), m).transpose() };
        Ok(SplitMeasurement { parts, rest: rest * &w, volume: mat::slogdet(&w).1 })
    }
    fn vector(&self, x: &Vector) -> Vec<Mat> {
        self.analysis.iter().map(|u| mat::column_stack(&u.iter().map(|l| l * x).collect::<Vec<_>>(), u[0].nrows())).collect()
    }
    fn joined_vector(&self, parts: &[&Mat]) -> Vector {
        let zero = Vector::zeros(self.dimension());
        self.analysis.iter().zip(parts).fold(zero, |sum, (u, z)| u.iter().enumerate().fold(sum, |sum, (i, l)| sum + l.transpose() * z.column(i)))
    }
    /// The covariance of the whole state from the one of each mode.
    fn joined_covariance(&self, parts: &[&Covariance]) -> Result<Covariance> {
        let gather = |part: fn(&Covariance) -> &Mat| {
            let columns: Vec<Mat> = self.analysis.iter().zip(parts).flat_map(|(u, p)| u.iter().map(move |l| l.transpose() * part(p))).collect();
            mat::hstack(&columns.iter().collect::<Vec<_>>(), self.dimension())
        };
        Covariance::new(gather(Covariance::root), gather(Covariance::unknown))
    }
}

/// The steady state of the filter of one mode, in the coordinates of [`Mode::real_bases`].
#[derive(Debug, Clone)]
pub struct ModeSteadyState {
    pub mode: Mode,
    pub prediction: Covariance,
    pub estimate: Covariance,
    pub closed_loop: Mat,
}
/// The steady state of a filter with a symmetry, from [`symmetric_steady_state`]. The covariances, K H and `closed_loop = F (1 − K H)` belong to the
/// operator class.
#[derive(Debug, Clone)]
pub struct SymmetricSteadyState {
    pub prediction: Covariance,
    pub estimate: Covariance,
    pub gain: Mat,
    pub closed_loop: Mat,
    pub is_stable: bool,
    pub modes: Vec<ModeSteadyState>,
}
/// The result of [`FilterStep::steady_state`] for a system with a symmetry, with one small problem for each mode.
///
/// The matrices are the ones of [`FilterStep`]. It is an error if they do not have the symmetry. A usual tolerance is 1e-9.
pub fn symmetric_steady_state(
    group: impl IntoModes, matrix: &Mat, noise: impl IntoCovariance, measurement_matrix: &Mat, measurement_noise: impl IntoCovariance, tolerance: f64,
) -> Result<SymmetricSteadyState> {
    let system = SymmetricSystem::new(group, tolerance)?;
    let (n, h) = (system.dimension(), measurement_matrix);
    if h.ncols() != n {
        return value_err("the measurement matrix needs one column for each coordinate of the state");
    }
    let split = system.measurement(h, &measurement_noise.into_covariance(h.nrows())?)?;
    let (blocks, noises) = (system.matrix(matrix, "the matrix F")?, system.covariance(&noise.into_covariance(n)?, "noise")?);
    let (mut modes, mut gain, mut is_stable) = (vec![], Mat::zeros(n, h.nrows()), true);
    for (i, mode) in system.modes.modes().iter().enumerate() {
        let part = &split.parts[i];
        let small = FilterStep::new(&blocks[i], &noises[i], &part.matrix, 1.0)?.steady_state()?;
        for (l, t) in system.analysis[i].iter().zip(&part.turns) {
            gain += l.transpose() * &small.gain * t;
        }
        is_stable &= small.is_stable;
        modes.push(ModeSteadyState { mode: mode.clone(), prediction: small.prediction, estimate: small.estimate, closed_loop: small.closed_loop });
    }
    Ok(SymmetricSteadyState {
        prediction: system.joined_covariance(&modes.iter().map(|m| &m.prediction).collect::<Vec<_>>())?,
        estimate: system.joined_covariance(&modes.iter().map(|m| &m.estimate).collect::<Vec<_>>())?,
        closed_loop: matrix * (mat::eye(n) - &gain * h),
        gain,
        is_stable,
        modes,
    })
}

/// The filter of one mode: one covariance, and one column of estimates for each repetition.
#[derive(Debug, Clone)]
struct ModeFilter {
    mean: Mat,
    covariance: Covariance,
    log_likelihood: Vec<f64>,
}

/// The [`LinearKalmanFilter`] of a system with a symmetry, as one small filter for each mode.
///
/// The group acts on the state by orthogonal matrices. The start, F and the process noise must commute with it, and so must `H' R⁻¹ H` for each
/// measurement. It is an error if they do not. The result is the one of the full filter. The matrices are checked and split once. As long as the next
/// step has the same matrices, only the small filters have to work.
///
/// ```
/// use nuga::{filtering::SymmetricKalmanFilter, mat, symmetry::groups::cyclic_channel_shift};
/// // A balanced three-phase quantity that changes slowly
/// let mut filter = SymmetricKalmanFilter::new(cyclic_channel_shift(3)?, &[0.0; 3], 100.0)?;
/// for _ in 0..20 {
///     filter.predict(&mat::eye(3), 1e-3)?;
///     filter.update(&[1.0, -0.5, -0.5], &mat::eye(3), 0.1, None)?;
/// }
/// assert!((filter.mean()[0] - 1.0).abs() < 0.01);
/// # Ok::<(), nuga::NugaError>(())
/// ```
#[derive(Debug, Clone)]
pub struct SymmetricKalmanFilter {
    system: SymmetricSystem,
    log_likelihood: f64,
    filters: Vec<ModeFilter>,
    history: Option<Vec<Vec<LinearStep>>>,
    /// The last matrices with their parts.
    step: Option<(Mat, Covariance, Vec<Mat>, Vec<Covariance>)>,
    measurement: Option<(Mat, Covariance, SplitMeasurement)>,
}
impl SymmetricKalmanFilter {
    /// `group` is a [`Group`] or a [`ModeDecomposition`].
    pub fn new(group: impl IntoModes, mean: &[f64], covariance: impl IntoCovariance) -> Result<Self> {
        Self::with_tolerance(group, mean, covariance, 1e-9)
    }
    /// `tolerance` is the largest relative error of the symmetry of a matrix.
    pub fn with_tolerance(group: impl IntoModes, mean: &[f64], covariance: impl IntoCovariance, tolerance: f64) -> Result<Self> {
        let system = SymmetricSystem::new(group, tolerance)?;
        if mean.len() != system.dimension() {
            return value_err("the mean needs one number for each coordinate");
        }
        let start = system.covariance(&covariance.into_covariance(mean.len())?, "start")?;
        let means = system.vector(&Vector::from_column_slice(mean));
        let filters: Vec<ModeFilter> =
            means.into_iter().zip(start).map(|(z, covariance)| ModeFilter { log_likelihood: vec![0.0; z.ncols()], mean: z, covariance }).collect();
        Ok(Self { system, log_likelihood: 0.0, history: Some(vec![vec![]; filters.len()]), filters, step: None, measurement: None })
    }
    /// The filter without a record of its steps. It needs less memory, and it has no smoother.
    pub fn without_history(mut self) -> Self {
        self.history = None;
        self
    }
    pub fn dimension(&self) -> usize {
        self.system.dimension()
    }
    pub fn modes(&self) -> &ModeDecomposition {
        &self.system.modes
    }
    /// The estimate of the whole state.
    pub fn mean(&self) -> Vector {
        self.system.joined_vector(&self.filters.iter().map(|m| &m.mean).collect::<Vec<_>>())
    }
    /// The covariance of the whole state.
    pub fn covariance(&self) -> Covariance {
        self.system.joined_covariance(&self.mode_covariances()).expect("the parts are finite")
    }
    pub fn estimate(&self) -> Gaussian<VectorStates> {
        Gaussian::from_vector(self.mean(), self.covariance())
    }
    /// The sum of the logarithms of the densities of all measurements that were used.
    pub fn log_likelihood(&self) -> f64 {
        self.log_likelihood
    }
    pub(super) fn set_log_likelihood(&mut self, value: f64) {
        self.log_likelihood = value;
    }
    /// The covariance of each mode, in the coordinates of [`Mode::real_bases`]. It is the same for all repetitions of a mode.
    pub fn mode_covariances(&self) -> Vec<&Covariance> {
        self.filters.iter().map(|m| &m.covariance).collect()
    }
    /// Copies of the small filters, one for each repetition of each mode, in the coordinates of [`Mode::real_bases`]. They have no history.
    pub fn small_filters(&self) -> Result<Vec<LinearKalmanFilter>> {
        let mut result = vec![];
        for m in &self.filters {
            for (z, density) in m.mean.column_iter().zip(&m.log_likelihood) {
                let mut f = LinearKalmanFilter::new(z.into_owned().as_slice(), &m.covariance)?.without_history();
                f.set_log_likelihood(*density);
                result.push(f);
            }
        }
        Ok(result)
    }

    /// One step in time: `x' = F x + w`.
    pub fn predict(&mut self, matrix: &Mat, noise: impl IntoCovariance) -> Result<()> {
        self.predict_with_offset(matrix, noise, &vec![0.0; self.dimension()])
    }
    /// One step in time: `x' = F x + c + w`.
    pub fn predict_with_offset(&mut self, matrix: &Mat, noise: impl IntoCovariance, offset: &[f64]) -> Result<()> {
        if offset.len() != self.dimension() {
            return value_err("the offset needs one number for each coordinate");
        }
        self.prepare_step(matrix, noise)?;
        let (_, _, blocks, noises) = self.step.as_ref().unwrap();
        for (i, c) in self.system.vector(&Vector::from_column_slice(offset)).into_iter().enumerate() {
            let m = &mut self.filters[i];
            let mean = &blocks[i] * &m.mean + &c;
            let covariance = m.covariance.map(&blocks[i]).plus(&noises[i]);
            let (mean, covariance) = (std::mem::replace(&mut m.mean, mean), std::mem::replace(&mut m.covariance, covariance));
            if let Some(h) = &mut self.history {
                h[i].push(LinearStep { mean, covariance, matrix: blocks[i].clone(), offset: c, noise: noises[i].clone() });
            }
        }
        Ok(())
    }
    pub(super) fn prepare_step(&mut self, matrix: &Mat, noise: impl IntoCovariance) -> Result<()> {
        let q = known(noise.into_covariance(self.dimension())?)?;
        if !self.step.as_ref().is_some_and(|s| s.0 == *matrix && s.1 == q) {
            let (blocks, noises) = (self.system.matrix(matrix, "the matrix F")?, self.system.covariance(&q, "noise")?);
            self.step = Some((matrix.clone(), q, blocks, noises));
        }
        Ok(())
    }
    pub(super) fn prepare_measurement(&mut self, matrix: &Mat, noise: impl IntoCovariance) -> Result<()> {
        let r = known(noise.into_covariance(matrix.nrows())?)?;
        if !self.measurement.as_ref().is_some_and(|s| s.0 == *matrix && s.1 == r) {
            self.measurement = Some((matrix.clone(), r.clone(), self.system.measurement(matrix, &r)?));
        }
        Ok(())
    }

    /// The measurement `z = H x + v`. The noise must not have exact directions, and no value can be missing.
    ///
    /// `gate` is the probability of the outlier test, such as 0.999.
    pub fn update(&mut self, measured: &[f64], matrix: &Mat, noise: impl IntoCovariance, gate: Option<f64>) -> Result<UpdateResult> {
        if measured.iter().any(|z| z.is_nan()) {
            return value_err("a missing value breaks the symmetry");
        }
        if matrix.shape() != (measured.len(), self.dimension()) {
            return value_err("the matrix must fit the measured numbers and the state");
        }
        self.prepare_measurement(matrix, noise)?;
        let split = &self.measurement.as_ref().unwrap().2;
        let z = Vector::from_column_slice(measured);
        let (mut next, mut numbers, mut density) = (self.filters.clone(), vec![], split.volume);
        for (m, part) in next.iter_mut().zip(&split.parts) {
            let k = part.matrix.nrows();
            if k == 0 {
                continue;
            }
            let c = Conditioning::new(&m.covariance, &part.matrix, &Covariance::from_root(mat::eye(k))?)?;
            for (i, t) in part.turns.iter().enumerate() {
                let (y, x) = (t * &z, mat::col(&m.mean, i));
                let e = &y - &part.matrix * &x;
                let white = c.whiten(&e, Some(&(y.abs() + part.matrix.abs() * x.abs())))?;
                let d = c.log_likelihood(&white);
                m.mean.set_column(i, &(x + c.shift(&e, &white)));
                m.log_likelihood[i] += d;
                density += d;
                numbers.extend(white.iter().copied());
            }
            m.covariance = c.posterior;
        }
        // The part of the measurement that says nothing about the state.
        let y = &split.rest * &z;
        density -= 0.5 * (y.norm_squared() + y.len() as f64 * (2.0 * std::f64::consts::PI).ln());
        numbers.extend(y.iter().copied());
        let mut result = UpdateResult::new(&z - matrix * self.mean(), Vector::from_vec(numbers), density);
        if result.is_outlier(gate)? {
            result.is_accepted = false;
            return Ok(result);
        }
        self.filters = next;
        self.log_likelihood += density;
        Ok(result)
    }

    /// The estimates at the start and after each step in time, given all measurements up to now.
    pub fn smooth(&self) -> Result<Vec<Gaussian<VectorStates>>> {
        let Some(history) = &self.history else { return value_err("the filter was made without a history") };
        let paths =
            history.iter().zip(&self.filters).map(|(h, m)| smooth_backward(h, (m.mean.clone(), m.covariance.clone()))).collect::<Result<Vec<_>>>()?;
        let joined = |k: usize| {
            let mean = self.system.joined_vector(&paths.iter().map(|p| &p[k].0).collect::<Vec<_>>());
            Ok(Gaussian::from_vector(mean, self.system.joined_covariance(&paths.iter().map(|p| &p[k].1).collect::<Vec<_>>())?))
        };
        (0..paths[0].len()).map(joined).collect()
    }
}
fn known(noise: Covariance) -> Result<Covariance> {
    if !noise.sources().is_empty() {
        return value_err("this filter needs known noises. LinearKalmanFilter can estimate them.");
    }
    Ok(noise)
}
