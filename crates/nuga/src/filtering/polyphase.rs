//! A Kalman filter for the sequences and harmonics of polyphase signals (port of `filtering/polyphase.py`).
use super::covariance::{block_diag, Covariance, IntoCovariance};
use super::linear::{LinearKalmanFilter, UpdateResult};
use super::noise_estimation::NoiseLearner;
use super::robust::{OutlierRule, RobustLoss};
use super::symmetric::SymmetricKalmanFilter;
use crate::error::{value_err, Result};
use crate::mat::{self, Mat, Vector};
use crate::symmetry::kernels::{realify, unit_root};
use crate::symmetry::{CMat, Complex, FiniteMatrixGroup, ModeDecomposition};
use std::f64::consts::PI;
use std::sync::Arc;

/// With fewer states, one filter for all states is faster than one for each mode.
const MODE_DIMENSION: usize = 80;
const SYMMETRY_CHECK_STEPS: usize = 50;
const LAST_RESTART: usize = 1 << 14;
/// With a robust loss, the weights need more iterations, and wrong samples among the first ones can only be found with more data.
const ROBUST_ITERATIONS: usize = 20;
const ROBUST_SAMPLES: usize = 64;

/// One circle of a polyphase signal: `z e^{2πi k p / n}` in the phase p = 0 … n − 1, with a phasor z that turns at `harmonic · f`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PolyphaseComponent {
    /// The number k of the sequence. With the phase order abc of three phases, k = 0 is the zero sequence, k = 1 the negative and k = 2 the positive
    /// one, as in [`crate::symmetry::SequenceTransform::label`].
    pub sequence: i64,
    /// The frequency as a multiple of the frequency f of the tone.
    pub harmonic: f64,
    /// The index of the frequency f, from 0, if the signal has several independent ones.
    pub tone: usize,
}
impl PolyphaseComponent {
    /// A component of the first tone.
    pub fn new(sequence: i64, harmonic: f64) -> Self {
        Self { sequence, harmonic, tone: 0 }
    }
}

/// What a [`PolyphaseTracker`] assumes about a signal.
#[derive(Debug, Clone)]
pub struct PolyphaseModel {
    sampling_rate: f64,
    frequencies: Vec<f64>,
    phases: usize,
    components: Vec<PolyphaseComponent>,
    noise: Covariance,
    amplitude_noise: Vec<f64>,
    /// Replaces the amplitude noise.
    phasor_noise: Option<Covariance>,
    loss: Option<(RobustLoss, Option<usize>)>,
    frequency_deviation: Option<Vec<f64>>,
    frequency_noise: Vec<f64>,
    start: Option<(Vec<Complex>, Covariance)>,
}
impl PolyphaseModel {
    /// All sequences at the fundamental of each tone, with known frequencies.
    ///
    /// - `frequencies`: one for each tone. Tones that are closer than the resolution of a Fourier transform can be separated, if the number of
    ///   components is right.
    /// - `noise`: the covariance of one sample of all phases, or one variance. It can be a [`super::NoiseEstimate`]. If the frequencies are unknown, the
    ///   estimate changes only in [`super::fit_noise`].
    /// - `amplitude_noise`: how fast the phasors change, as the variance that Re z and Im z get in one second. A small value gives a smooth result, and
    ///   a large one follows sudden changes. If it is not known, choose the value with the largest log-likelihood.
    pub fn new(sampling_rate: f64, frequencies: &[f64], phases: usize, noise: impl IntoCovariance, amplitude_noise: f64) -> Result<Self> {
        if !(sampling_rate > 0.0) || frequencies.is_empty() || phases < 1 {
            return value_err("the model needs a positive sampling rate, a frequency and a phase");
        }
        let tones = 0..frequencies.len();
        let components: Vec<_> =
            tones.flat_map(|tone| (0..phases).map(move |k| PolyphaseComponent { sequence: k as i64, harmonic: 1.0, tone })).collect();
        Self {
            sampling_rate,
            frequencies: frequencies.to_vec(),
            phases,
            noise: checked_noise(noise.into_covariance(phases)?)?,
            amplitude_noise: vec![amplitude_noise],
            phasor_noise: None,
            loss: None,
            frequency_deviation: None,
            frequency_noise: vec![0.0],
            start: None,
            components: vec![],
        }
        .with_components(&components)
    }
    /// The sequences and harmonics of the signal.
    pub fn with_components(mut self, components: &[PolyphaseComponent]) -> Result<Self> {
        if components.is_empty() || components.iter().any(|c| c.tone >= self.frequencies.len()) {
            return value_err("a component has a tone without a frequency, or there are no components");
        }
        let key = |c: &PolyphaseComponent| (c.sequence.rem_euclid(self.phases as i64), c.harmonic, c.tone);
        if (0..components.len()).any(|i| components[..i].iter().any(|c| key(c) == key(&components[i]))) {
            return value_err("a component occurs twice");
        }
        self.components = components.to_vec();
        Ok(self)
    }
    /// One value of the amplitude noise for each component.
    pub fn with_amplitude_noise(self, amplitude_noise: &[f64]) -> Self {
        Self { amplitude_noise: amplitude_noise.to_vec(), phasor_noise: None, ..self }
    }
    /// The covariance that the numbers (Re z, Im z, …) of all components get in one second. It can be a [`super::NoiseEstimate`]. Choose the components
    /// first.
    pub fn with_phasor_noise(mut self, noise: impl IntoCovariance) -> Result<Self> {
        self.phasor_noise = Some(checked_noise(noise.into_covariance(2 * self.components.len())?)?);
        Ok(self)
    }
    /// A robust loss gives wrong samples a small weight. `group_size` is 1 to give each phase its own weight. Without it, a sample has one weight for
    /// all phases.
    pub fn with_loss(self, loss: RobustLoss, group_size: Option<usize>) -> Self {
        Self { loss: Some((loss, group_size)), ..self }
    }
    fn has_estimates(&self) -> bool {
        !self.noise.sources().is_empty() || self.phasor_noise.as_ref().is_some_and(|p| !p.sources().is_empty())
    }
    /// The frequencies are unknown, and belong to the state.
    ///
    /// `deviation` is the standard deviation of the first values, and `noise` the variance that they get in one second. Both are one number or one for
    /// each tone.
    pub fn with_unknown_frequency(self, deviation: &[f64], noise: &[f64]) -> Self {
        Self { frequency_deviation: Some(deviation.to_vec()), frequency_noise: noise.to_vec(), ..self }
    }
    /// The first phasors with the covariance of all numbers (Re z, Im z, …). Without them, the start is unknown.
    pub fn with_start(mut self, phasors: &[Complex], covariance: impl IntoCovariance) -> Result<Self> {
        if phasors.len() != self.components.len() {
            return value_err("the start needs one phasor for each component");
        }
        self.start = Some((phasors.to_vec(), covariance.into_covariance(2 * phasors.len())?));
        Ok(self)
    }
}

/// The tracker reads the present value of an estimate for each sample, so it must not be mixed with a known noise.
fn checked_noise(noise: Covariance) -> Result<Covariance> {
    if !noise.sources().is_empty() {
        let p = noise.matrix()?;
        if mat::max_abs(&(noise.refreshed().matrix()? - &p)) > 1e-12 * mat::max_abs(&p) {
            return value_err("a noise must be known or estimated, not a sum of both");
        }
    }
    Ok(noise)
}
fn present(noise: &Covariance) -> Covariance {
    if noise.sources().is_empty() { noise.clone() } else { noise.refreshed() }
}

/// The components of a signal at one time, with their covariance, from a [`PolyphaseTracker`]. All phasors are peak values of one phase.
#[derive(Debug, Clone)]
pub struct PolyphaseEstimate {
    /// The time since the first sample.
    pub time: f64,
    pub components: Vec<PolyphaseComponent>,
    pub phases: usize,
    /// The numbers Re z and Im z of each component, after the frequencies if these are unknown.
    pub mean: Vector,
    pub covariance: Covariance,
    nominal: Vec<f64>,
    unknown: usize,
}
impl PolyphaseEstimate {
    /// The complex phasor z of each component. The signal of the phase p is the sum of `Re(z e^{2πi k p / n})`.
    pub fn phasors(&self) -> Vec<Complex> {
        self.mean.as_slice()[self.unknown..].chunks(2).map(|z| Complex::new(z[0], z[1])).collect()
    }
    /// The phasors in frames that turn at the given or first frequency of each component since the first sample. They are constant for a steady signal
    /// of this frequency.
    pub fn synchronous_phasors(&self) -> Vec<Complex> {
        let turn = |c: &PolyphaseComponent| Complex::from_polar(1.0, -2.0 * PI * c.harmonic * self.nominal[c.tone] * self.time);
        self.phasors().iter().zip(&self.components).map(|(z, c)| z * turn(c)).collect()
    }
    /// The amplitude of each component.
    pub fn amplitudes(&self) -> Vec<f64> {
        self.phasors().iter().map(|z| z.norm()).collect()
    }
    /// The standard deviation of each amplitude, to first order. It is not useful for an amplitude that is not larger.
    pub fn amplitude_deviations(&self) -> Vec<f64> {
        let deviation = |(i, z): (usize, &Complex)| {
            let p = self.phasor_covariance(i);
            if !p.is_finite() {
                f64::INFINITY
            } else if z.norm() == 0.0 {
                mat::norm2(p.root())
            } else {
                p.map(&Mat::from_row_slice(1, 2, &[z.re / z.norm(), z.im / z.norm()])).deviations()[0]
            }
        };
        self.phasors().iter().enumerate().map(deviation).collect()
    }
    /// The covariance of (Re z, Im z) for one component.
    pub fn phasor_covariance(&self, component: usize) -> Covariance {
        let i = self.unknown + 2 * component;
        self.covariance.block(&[i, i + 1])
    }
    /// The frequency of each tone.
    pub fn frequencies(&self) -> Vec<f64> {
        if self.unknown > 0 { self.mean.as_slice()[..self.unknown].to_vec() } else { self.nominal.clone() }
    }
    /// The standard deviation of each frequency, zero for known ones.
    pub fn frequency_deviations(&self) -> Vec<f64> {
        if self.unknown > 0 { self.covariance.deviations().as_slice()[..self.unknown].to_vec() } else { vec![0.0; self.nominal.len()] }
    }
    /// The values of all phases without the noise.
    pub fn phase_values(&self) -> Vector {
        signal_matrix(&self.components, self.phases, self.unknown) * &self.mean
    }
    /// The phasor of each phase at one frequency, and the covariance of (Re, Im) of these n numbers.
    ///
    /// The phasors describe the ellipse of this frequency in the space of the phases, see [`super::UncertainEllipse`].
    pub fn phase_phasors(&self, harmonic: f64, tone: usize) -> (Vec<Complex>, Covariance) {
        let m = phase_matrix(&self.components, self.phases, self.unknown, |c| c.harmonic == harmonic && c.tone == tone);
        let v = &m * &self.mean;
        ((0..self.phases).map(|p| Complex::new(v[p], v[self.phases + p])).collect(), self.covariance.map(&m))
    }
}
/// The matrix from the state to the real and the imaginary parts of the phases, for the chosen components.
fn phase_matrix(components: &[PolyphaseComponent], n: usize, unknown: usize, is_used: impl Fn(&PolyphaseComponent) -> bool) -> Mat {
    let mut result = Mat::zeros(2 * n, unknown + 2 * components.len());
    for (i, c) in components.iter().enumerate().filter(|(_, c)| is_used(c)) {
        for p in 0..n {
            let (turn, j) = (unit_root(n, c.sequence * p as i64), unknown + 2 * i);
            (result[(p, j)], result[(p, j + 1)], result[(n + p, j)], result[(n + p, j + 1)]) = (turn.re, -turn.im, turn.im, turn.re);
        }
    }
    result
}
fn signal_matrix(components: &[PolyphaseComponent], n: usize, unknown: usize) -> Mat {
    mat::row_range(&phase_matrix(components, n, unknown, |_| true), 0, n)
}

#[derive(Debug, Clone)]
enum Filter {
    Linear(LinearKalmanFilter),
    Symmetric(Box<SymmetricKalmanFilter>),
}
/// Smoothed estimates with the filter that made them.
type Path = Vec<(Vector, Covariance)>;

/// Follows the phasors of chosen sequences and harmonics of a polyphase signal, sample by sample.
///
/// The phasors turn at known frequencies, and their amplitude and phase change slowly by random steps. If the frequencies are known, this is a linear
/// filter, and its result is the best estimate. Otherwise the frequencies belong to the state. The tracker then solves the problem again from the
/// start after 4, 8, 16, … samples, until the errors are so small that the model is almost linear.
///
/// ```
/// use nuga::filtering::{PolyphaseModel, PolyphaseTracker};
/// let mut tracker = PolyphaseTracker::new(PolyphaseModel::new(1000.0, &[50.0], 3, 1e-4, 1e-3)?)?;
/// for t in 0..20 {
///     let phase = |p: f64| 2.0 * (2.0 * std::f64::consts::PI * (0.05 * t as f64 - p / 3.0)).cos();
///     tracker.update(&[phase(0.0), phase(1.0), phase(2.0)], None)?;
/// }
/// let amplitudes = tracker.estimate().amplitudes();
/// assert!(amplitudes[0] < 1e-9 && amplitudes[1] < 1e-9 && (amplitudes[2] - 2.0).abs() < 1e-9);
/// # Ok::<(), nuga::NugaError>(())
/// ```
#[derive(Debug, Clone)]
pub struct PolyphaseTracker {
    model: PolyphaseModel,
    /// The number of frequencies in the state.
    unknown: usize,
    speeds: Vec<f64>,
    /// The noise of a step without an estimated part.
    known_step_noise: Covariance,
    matrix: Mat,
    start: (Vector, Covariance),
    keeps_history: bool,
    /// With unknown frequencies, the samples are needed until the linear model at the estimate is good enough.
    samples: Option<Vec<Vec<f64>>>,
    path: Option<Vec<Vector>>,
    next_restart: usize,
    count: usize,
    steps_without_modes: usize,
    is_complete: bool,
    transition: Option<Mat>,
    modes: Option<ModeDecomposition>,
    filter: Filter,
}
impl PolyphaseTracker {
    pub fn new(model: PolyphaseModel) -> Result<Self> {
        let (n, tones) = (model.components.len(), model.frequencies.len());
        let unknown = if model.frequency_deviation.is_some() { tones } else { 0 };
        let each = |x: &[f64], k: usize| match x.len() {
            1 => Ok(vec![x[0]; k]),
            l if l == k => Ok(x.to_vec()),
            _ => value_err(format!("expected one number or {k} numbers")),
        };
        if model.phasor_noise.as_ref().is_some_and(|p| p.dimension() != 2 * n) {
            return value_err("the noise of the phasors needs two numbers for each component");
        }
        let used = || model.noise.sources().iter().chain(model.phasor_noise.iter().flat_map(|p| p.sources()));
        if unknown > 0 && used().any(|(e, _)| !e.is_fixed()) {
            return value_err("with unknown frequencies, the noise can only be estimated by fit_noise");
        }
        let mut steps: Vec<f64> = each(&model.amplitude_noise, n)?.into_iter().flat_map(|q| [q, q]).collect();
        let (mut mean, mut p) = match &model.start {
            Some((z, p)) => (z.iter().flat_map(|z| [z.re, z.im]).collect(), p.clone()),
            None => (vec![0.0; 2 * n], Covariance::unknown_all(2 * n)),
        };
        if let Some(deviation) = &model.frequency_deviation {
            steps.splice(0..0, each(&model.frequency_noise, tones)?);
            mean.splice(0..0, model.frequencies.iter().copied());
            let root = block_diag(&[&mat::diag(&Vector::from_vec(each(deviation, tones)?)), p.root()]);
            p = Covariance::new(root, mat::vstack(&[&Mat::zeros(tones, p.unknown().ncols()), p.unknown()], p.unknown().ncols()))?;
        }
        if steps.iter().any(|q| !(*q >= 0.0)) {
            return value_err("a variance must not be negative");
        }
        let deviations: Vec<f64> = steps.iter().map(|q| (q / model.sampling_rate).sqrt()).collect();
        let is_known = unknown == 0;
        let mut t = Self {
            unknown,
            speeds: model.components.iter().map(|c| 2.0 * PI * c.harmonic / model.sampling_rate).collect(),
            known_step_noise: Covariance::from_deviations(&deviations)?,
            matrix: signal_matrix(&model.components, model.phases, unknown),
            keeps_history: true,
            samples: Some(vec![]),
            path: (!is_known).then(Vec::new),
            next_restart: if is_known { 0 } else { 4 },
            count: 0,
            steps_without_modes: 0,
            is_complete: true,
            transition: None,
            modes: None,
            filter: Filter::Linear(LinearKalmanFilter::new(&mean, &p)?),
            start: (Vector::from_vec(mean), p),
            model,
        };
        if is_known {
            t.transition = Some(t.linearize(&t.start.0).0);
            if t.start.0.len() >= MODE_DIMENSION && !t.model.has_estimates() && t.model.loss.is_none() {
                t.use_modes()?;
            }
        } else if let Filter::Linear(f) = t.filter {
            t.filter = Filter::Linear(f.without_history());
        }
        Ok(t)
    }
    /// The tracker without a record of its steps. It needs less memory, and it has no smoother.
    pub fn without_history(mut self) -> Self {
        self.keeps_history = false;
        if self.unknown == 0 {
            self.samples = None;
        }
        self.filter = match self.filter {
            Filter::Linear(f) => Filter::Linear(f.without_history()),
            Filter::Symmetric(f) => Filter::Symmetric(Box::new(f.without_history())),
        };
        self
    }
    pub fn model(&self) -> &PolyphaseModel {
        &self.model
    }
    /// The sum of the logarithms of the densities of all samples that were used.
    pub fn log_likelihood(&self) -> f64 {
        match &self.filter {
            Filter::Linear(f) => f.log_likelihood(),
            Filter::Symmetric(f) => f.log_likelihood(),
        }
    }
    /// What the samples say about the noises that are a [`super::NoiseEstimate`].
    pub fn noise_learner(&self) -> Option<&NoiseLearner> {
        match &self.filter {
            Filter::Linear(f) => f.noise_learner(),
            Filter::Symmetric(_) => None,
        }
    }
    /// True if the tracker uses one small filter for each mode of the shift of the phases. It does that for many components.
    pub fn uses_modes(&self) -> bool {
        matches!(self.filter, Filter::Symmetric(_))
    }
    fn state(&self) -> (Vector, Covariance) {
        match &self.filter {
            Filter::Linear(f) => (f.mean().clone(), f.covariance().clone()),
            Filter::Symmetric(f) => (f.mean(), f.covariance()),
        }
    }
    /// The components at the time of the last sample. The first sample has the time 0.
    pub fn estimate(&self) -> PolyphaseEstimate {
        let (mean, p) = self.state();
        self.estimate_at(self.count.saturating_sub(1), mean, p)
    }
    fn estimate_at(&self, step: usize, mean: Vector, covariance: Covariance) -> PolyphaseEstimate {
        let m = &self.model;
        let (time, nominal) = (step as f64 / m.sampling_rate, m.frequencies.clone());
        PolyphaseEstimate { time, components: m.components.clone(), phases: m.phases, mean, covariance, nominal, unknown: self.unknown }
    }

    // ------------------------------------------------------------------------------------------------------------- the model

    /// The matrix F and the vector c of `x' = F x + c` at a state.
    fn linearize(&self, x: &Vector) -> (Mat, Vector) {
        let (u, n) = (self.unknown, x.len());
        let (mut f, mut c) = (mat::eye(n), Vector::zeros(n));
        for (i, part) in self.model.components.iter().enumerate() {
            let (r, frequency) = (u + 2 * i, if u > 0 { x[part.tone] } else { self.model.frequencies[part.tone] });
            let (s, co) = (self.speeds[i] * frequency).sin_cos();
            (f[(r, r)], f[(r, r + 1)], f[(r + 1, r)], f[(r + 1, r + 1)]) = (co, -s, s, co);
            if u > 0 {
                let slope = [-self.speeds[i] * (s * x[r] + co * x[r + 1]), self.speeds[i] * (co * x[r] - s * x[r + 1])];
                for k in 0..2 {
                    f[(r + k, part.tone)] = slope[k];
                    c[r + k] = -slope[k] * frequency;
                }
            }
        }
        (f, c)
    }
    fn step_noise(&self) -> Covariance {
        let Some(p) = &self.model.phasor_noise else { return self.known_step_noise.clone() };
        let slow = self.known_step_noise.rows(&(0..self.unknown).collect::<Vec<_>>());
        Covariance::join(&[&slow, &present(p).scale_rows(&Vector::from_element(p.dimension(), self.model.sampling_rate.sqrt().recip()))])
    }
    /// One filter for each mode of the shift of the phases, if the noise has this symmetry.
    fn use_modes(&mut self) -> Result<()> {
        let n = self.model.phases;
        let turns: Vec<Mat> = self.model.components.iter().map(|c| realify(&CMat::from_element(1, 1, unit_root(n, c.sequence)))).collect();
        let group = FiniteMatrixGroup::new("shift of the phases", vec![block_diag(&turns.iter().collect::<Vec<_>>())])?;
        let modes = ModeDecomposition::new(Arc::new(group))?;
        let create = || {
            let mut f = SymmetricKalmanFilter::new(&modes, self.start.0.as_slice(), &self.start.1)?;
            f.prepare_step(self.transition.as_ref().unwrap(), &self.step_noise())?;
            f.prepare_measurement(&self.matrix, &self.model.noise)?;
            Ok::<_, crate::NugaError>(f)
        };
        if let Ok(f) = create() {
            self.filter = Filter::Symmetric(Box::new(f));
            self.modes = Some(modes);
        }
        Ok(())
    }

    // ------------------------------------------------------------------------------------------------------------- the filter

    /// Uses the next sample of all phases. The values that are NaN are missing.
    ///
    /// `gate` is the probability of the outlier test, such as 0.999. A rejected sample counts as missing.
    pub fn update(&mut self, sample: &[f64], gate: Option<f64>) -> Result<UpdateResult> {
        if sample.len() != self.model.phases {
            return value_err(format!("expected {} values", self.model.phases));
        }
        if gate.is_some() && self.model.loss.is_some() {
            return value_err("choose a gate or a robust loss, not both");
        }
        let is_missing = sample.iter().any(|z| z.is_nan());
        if self.uses_modes() {
            if is_missing {
                let ((mean, p), density) = (self.state(), self.log_likelihood());
                let mut f = LinearKalmanFilter::new(mean.as_slice(), &p)?.without_history();
                f.set_log_likelihood(density);
                (self.filter, self.is_complete) = (Filter::Linear(f), false);
            }
        } else if let (Some(modes), false) = (&self.modes, is_missing) {
            // The influence of a missing value decays, and the covariance gets its symmetry back.
            self.steps_without_modes += 1;
            if self.steps_without_modes % SYMMETRY_CHECK_STEPS == 0 {
                let ((mean, p), density) = (self.state(), self.log_likelihood());
                if let Ok(f) = SymmetricKalmanFilter::new(modes, mean.as_slice(), &p) {
                    let mut f = f.without_history();
                    f.set_log_likelihood(density);
                    (self.filter, self.is_complete) = (Filter::Symmetric(Box::new(f)), false);
                }
            }
        }
        if self.count > 0 {
            let q = self.step_noise();
            match (&mut self.filter, &self.transition) {
                (Filter::Linear(f), Some(t)) => f.predict(t, &q)?,
                (Filter::Symmetric(f), Some(t)) => f.predict(t, &q)?,
                (_, None) => {
                    let (t, c) = self.linearize(&self.state().0);
                    if let Filter::Linear(f) = &mut self.filter {
                        f.predict_with_offset(&t, &q, c.as_slice())?;
                    }
                }
            }
        }
        self.count += 1;
        let result = match &mut self.filter {
            Filter::Linear(f) => f.update(sample, &self.matrix, &present(&self.model.noise), self.model.loss.map_or(gate.into(), robust))?,
            Filter::Symmetric(f) => f.update(sample, &self.matrix, &self.model.noise, gate)?,
        };
        if let Some(samples) = &mut self.samples {
            samples.push(if result.is_accepted { sample.to_vec() } else { vec![f64::NAN; sample.len()] });
        }
        let mean = self.path.is_some().then(|| self.state().0);
        if let (Some(path), Some(mean)) = (&mut self.path, mean) {
            path.push(mean);
            if self.count == self.next_restart {
                self.restart()?;
            }
        }
        Ok(result)
    }
    /// Replaces the estimate by the most probable one.
    ///
    /// The first estimates are bad, because the phasors and the frequencies are both uncertain. The linear model at them can lead the filter to a wrong
    /// frequency. After 4, 8, 16, … samples, the phasors for the present frequencies are a good start for a new solution with all samples. This ends
    /// when the errors are so small that the model is almost linear.
    fn restart(&mut self) -> Result<()> {
        let start = means(&self.filter_path(Some(&vec![self.state().0; self.count]), true, None)?.0);
        let (path, f) = match self.model.loss {
            None => self.refine(start, 6, None)?,
            Some((RobustLoss::Huber(_), _)) => self.refine(start, ROBUST_ITERATIONS, None)?,
            // Huber's loss has one best path in the linear model. The result is a safe start for a loss that can have several.
            Some(_) => self.refine(means(&self.refine(start, ROBUST_ITERATIONS, Some(RobustLoss::huber()))?.0), ROBUST_ITERATIONS, None)?,
        };
        self.filter = Filter::Linear(f.without_history());
        self.path = Some(means(&path));
        let mut is_sure = self.count >= LAST_RESTART;
        if self.state().1.is_finite() && !is_sure && (self.model.loss.is_none() || self.count >= ROBUST_SAMPLES) {
            let now = self.estimate();
            let (mut sizes, mut errors) = (vec![0.0f64; self.unknown], vec![0.0f64; self.unknown]);
            for ((c, a), d) in self.model.components.iter().zip(now.amplitudes()).zip(now.amplitude_deviations()) {
                sizes[c.tone] += a * a;
                errors[c.tone] = errors[c.tone].max(d);
            }
            is_sure = errors.iter().zip(&sizes).all(|(e, s)| *e < 0.1 * s.sqrt());
        }
        self.next_restart = if is_sure { 0 } else { 2 * self.count };
        if is_sure && !self.keeps_history {
            (self.samples, self.path) = (None, None);
        }
        Ok(())
    }
    /// Uses many samples, the rows of a matrix, and returns the estimate after each of them.
    pub fn track(&mut self, samples: &Mat, gate: Option<f64>) -> Result<Vec<PolyphaseEstimate>> {
        let mut result = Vec::with_capacity(samples.nrows());
        for z in samples.row_iter() {
            self.update(&z.iter().copied().collect::<Vec<_>>(), gate)?;
            result.push(self.estimate());
        }
        Ok(result)
    }
    /// The estimates at the times of all samples, given all samples up to now.
    ///
    /// With unknown frequencies or a robust loss, the model is linearised again at the new path until the path is the most probable one.
    pub fn smooth(&self) -> Result<Vec<PolyphaseEstimate>> {
        if !self.keeps_history {
            return value_err("the tracker was made without a history");
        }
        if self.count == 0 {
            return Ok(vec![]);
        }
        let path = match (&self.path, &self.filter) {
            (Some(path), _) => self.refine(path.clone(), 11, None)?.0,
            (None, Filter::Linear(f)) if self.model.loss.is_some() => {
                let path: Vec<Vector> = f.smooth()?.into_iter().map(|g| g.mean().clone()).collect();
                self.refine(path, 11, None)?.0
            }
            (None, _) if !self.is_complete => self.filter_path(None, false, None)?.0,
            (None, Filter::Linear(f)) => f.smooth()?.into_iter().map(|g| (g.mean().clone(), g.covariance().clone())).collect(),
            (None, Filter::Symmetric(f)) => f.smooth()?.into_iter().map(|g| (g.mean().clone(), g.covariance().clone())).collect(),
        };
        Ok(path.into_iter().enumerate().map(|(k, (m, p))| self.estimate_at(k, m, p)).collect())
    }

    /// Linearises the model at the smoothed path again and again until the path does not change.
    fn refine(&self, mut path: Vec<Vector>, max_iterations: usize, loss: Option<RobustLoss>) -> Result<(Path, LinearKalmanFilter)> {
        let (mut estimates, mut f) = self.filter_path(Some(&path), false, loss)?;
        for i in 1..=max_iterations {
            let change = |x: &Vector, (m, p): &(Vector, Covariance)| (x - m).zip_map(&p.deviations(), |e, d| e / d.max(1e-300)).norm();
            if i == max_iterations || path.iter().zip(&estimates).map(|(x, e)| change(x, e)).fold(0.0, f64::max) < 1e-6 {
                break;
            }
            path = means(&estimates);
            (estimates, f) = self.filter_path(Some(&path), false, loss)?;
        }
        Ok((estimates, f))
    }
    /// The smoothed estimates of one filter for all states, linearised at a path if there is one, and this filter.
    ///
    /// With a robust loss, the weights are the ones at the path, except in the first run, which knows only the frequency. `loss` replaces the one of the
    /// model.
    fn filter_path(&self, path: Option<&[Vector]>, is_frequency_known: bool, loss: Option<RobustLoss>) -> Result<(Path, LinearKalmanFilter)> {
        let ((mut mean, mut p), mut noise, u) = (self.start.clone(), self.step_noise(), self.unknown);
        if let (Some(path), true) = (path, is_frequency_known) {
            mean.rows_mut(0, u).copy_from(&path[0].rows(0, u));
            let without = |a: &Mat| Mat::from_fn(a.nrows(), a.ncols(), |i, j| if i < u { 0.0 } else { a[(i, j)] });
            p = Covariance::new(without(p.root()), p.unknown().clone())?;
            noise = Covariance::from_root(without(noise.root()))?;
        }
        let mut f = LinearKalmanFilter::new(mean.as_slice(), &p)?;
        let outliers = self.model.loss.map_or(OutlierRule::Keep, |(own, size)| robust((loss.unwrap_or(own), size)));
        let known = path.filter(|_| !is_frequency_known && self.model.loss.is_some());
        let r = present(&self.model.noise);
        for (k, z) in self.samples.as_ref().unwrap().iter().enumerate() {
            if k > 0 {
                let (matrix, offset) = match (&self.transition, path) {
                    (Some(t), _) => (t.clone(), Vector::zeros(mean.len())),
                    (None, Some(path)) => self.linearize(&path[k - 1]),
                    (None, None) => unreachable!("a model with unknown frequencies has a path"),
                };
                f.predict_with_offset(&matrix, &noise, offset.as_slice())?;
            }
            f.update_near(z, &self.matrix, &r, outliers, known.map(|x| &x[k]))?;
        }
        Ok((f.smooth()?.into_iter().map(|g| (g.mean().clone(), g.covariance().clone())).collect(), f))
    }
}
fn robust((loss, group_size): (RobustLoss, Option<usize>)) -> OutlierRule {
    OutlierRule::Robust(loss, group_size)
}
fn means(path: &Path) -> Vec<Vector> {
    path.iter().map(|x| x.0.clone()).collect()
}
