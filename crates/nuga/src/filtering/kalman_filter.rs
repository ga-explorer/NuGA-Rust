//! The Kalman filter and the smoother for every kind of state (port of `filtering/filters.py`).
use std::rc::Rc;

use super::covariance::{compress, row_norms, solve_lower, Conditioning, Covariance, IntoCovariance};
use super::gaussian::{images, weighted_mean, Gaussian, SamplePoints};
use super::linear::{condition, Conditioned, LinearKalmanFilter, UpdateResult};
use super::noise_estimation::{learner_for, NoiseLearner};
use super::robust::{group_labels, GroupWhitening, OutlierRule, RobustLoss, RobustSolution};
use super::states::{ErrorSide, Numbers, StateSpace, VectorStates};
use crate::error::{value_err, Result};
use crate::mat::{self, Mat, Vector};

// ---------------------------------------------------------------------------------------------------------------- measurements

/// A measurement without the type of the measured value.
trait Measured<S: StateSpace> {
    fn covariance(&self) -> &Covariance;
    /// The measured value minus the predicted value, in the coordinates of the measured value.
    fn residual(&self, states: &S, x: &S::State) -> Result<Vector>;
    /// The residual and the derivative of the prediction by the coordinates of the state.
    fn linearize(&self, states: &S, x: &S::State) -> Result<(Vector, Mat)>;
    /// For sample points of the state: a root of the covariance of the predictions, the residual, and the noise in its coordinates.
    fn predict_points(&self, states: &S, points: &SamplePoints<S::State>) -> Result<(Mat, Vector, Covariance)>;
}
struct MeasuredState<S: StateSpace, T: StateSpace> {
    function: Box<dyn Fn(&S::Tangent) -> Result<T::Tangent>>,
    value: Gaussian<T>,
}
impl<S: StateSpace, T: StateSpace> Measured<S> for MeasuredState<S, T> {
    fn covariance(&self) -> &Covariance {
        self.value.covariance()
    }
    fn residual(&self, states: &S, x: &S::State) -> Result<Vector> {
        let to = self.value.states();
        let y = to.read_rates(&(self.function)(&states.with_rates(x, &Mat::zeros(states.dimension(), 0))?)?)?.0;
        Ok(-to.difference(self.value.mean(), &y)?)
    }
    fn linearize(&self, states: &S, x: &S::State) -> Result<(Vector, Mat)> {
        let (to, z) = (self.value.states(), self.value.mean());
        let (y, rates) = to.read_rates(&(self.function)(&states.with_rates(x, &mat::eye(states.dimension()))?)?)?;
        let d = to.difference(z, &y)?;
        let rates = if to.is_flat() { rates } else { mat::solve(&to.move_derivative_at(z, &d, &y)?, &rates)? };
        Ok((-d, rates))
    }
    fn predict_points(&self, states: &S, points: &SamplePoints<S::State>) -> Result<(Mat, Vector, Covariance)> {
        let (to, z) = (self.value.states(), self.value.mean());
        let (mean, roots) = weighted_mean(to, &images(states, to, points, &self.function)?, &points.weights)?;
        let r = to.difference(&mean, z)?;
        let noise = if to.is_flat() { self.covariance().clone() } else { self.covariance().map(&mat::inv(&to.move_derivative_at(&mean, &r, z)?)?) };
        Ok((roots, r, noise))
    }
}

/// A measured value of a function of the state.
///
/// The function gets the state as a tangent and returns the tangent of the measured value. For the update with sample points the tangents have no
/// directions. If the measured value is a versor or a blade, the curvature of its space is included, because the derivative of the difference is
/// exact.
pub struct StateMeasurement<S: StateSpace> {
    measured: Rc<dyn Measured<S>>,
    invariant_side: Option<ErrorSide>,
    /// The numbers belong to a basis that can jump from one state to the next, so there is no update with sample points.
    needs_rates: bool,
    /// The places of the numbers that are present, and the number of all, if some are missing.
    present: Option<Rc<(Vec<usize>, usize)>>,
    /// The group of each number that is present.
    groups: Option<Rc<Vec<usize>>>,
}
impl<S: StateSpace> Clone for StateMeasurement<S> {
    fn clone(&self) -> Self {
        Self { measured: self.measured.clone(), present: self.present.clone(), groups: self.groups.clone(), ..*self }
    }
}
impl<S: StateSpace + 'static> StateMeasurement<S> {
    /// A measured state of any kind.
    pub fn new<T: StateSpace + 'static>(function: impl Fn(&S::Tangent) -> Result<T::Tangent> + 'static, value: Gaussian<T>) -> Self {
        Self { measured: Rc::new(MeasuredState { function: Box::new(function), value }), invariant_side: None, needs_rates: false, present: None, groups: None }
    }
    /// Measured numbers. The values that are NaN are missing.
    pub fn numbers(function: impl Fn(&S::Tangent) -> Result<Numbers> + 'static, value: &[f64], noise: impl IntoCovariance) -> Result<Self> {
        let noise = noise.into_covariance(value.len())?;
        let present: Vec<usize> = (0..value.len()).filter(|i| !value[*i].is_nan()).collect();
        if present.len() == value.len() {
            return Ok(Self::new::<VectorStates>(function, Gaussian::vector(value, noise)?));
        }
        let values: Vec<f64> = present.iter().map(|i| value[*i]).collect();
        let measured = Gaussian::vector(&values, noise.rows(&present))?;
        let places = Rc::new((present.clone(), value.len()));
        Ok(Self { present: Some(places), ..Self::new::<VectorStates>(move |x| Ok(function(x)?.rows(&present)), measured) })
    }
    /// Every `size` numbers in a row belong to one object, such as the coordinates of one point. A robust loss gives them a common weight. Without
    /// this, all numbers belong together.
    pub fn with_group_size(self, size: usize) -> Result<Self> {
        let count = self.present.as_ref().map_or(self.dimension(), |p| p.1);
        self.with_groups(&group_labels(count, size)?)
    }
    /// A number for each measured number. Those with the same one belong to one object.
    pub fn with_groups(mut self, labels: &[usize]) -> Result<Self> {
        if labels.len() != self.present.as_ref().map_or(self.dimension(), |p| p.1) {
            return value_err("each measured number needs a group");
        }
        let rows = self.present.as_ref().map(|p| p.0.iter().map(|i| labels[*i]).collect());
        self.groups = Some(Rc::new(rows.unwrap_or_else(|| labels.to_vec())));
        Ok(self)
    }
    fn groups(&self) -> Option<&[usize]> {
        self.groups.as_ref().map(|g| g.as_slice())
    }
    /// States the side of the versor error for which the derivative of the measurement does not depend on the estimate.
    pub fn with_invariant_side(mut self, side: ErrorSide) -> Self {
        self.invariant_side = Some(side);
        self
    }
    pub(crate) fn without_points(mut self) -> Self {
        self.needs_rates = true;
        self
    }
    pub fn invariant_side(&self) -> Option<ErrorSide> {
        self.invariant_side
    }
    /// The number of measured numbers that are present, or the dimension of the measured state.
    pub fn dimension(&self) -> usize {
        self.measured.covariance().dimension()
    }
    /// The measured value minus the predicted value, in the coordinates of the measured value.
    pub fn residual(&self, states: &S, x: &S::State) -> Result<Vector> {
        self.measured.residual(states, x)
    }
}

// ------------------------------------------------------------------------------------------------------------------ the filter

/// How a measurement changes the estimate.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum UpdateMode {
    /// The measurement is linearised at the new estimate, so the estimate is the most probable state.
    #[default]
    Iterated,
    /// The measurement is linearised once, at the prediction.
    SingleStep,
    /// The invariant extended Kalman filter. The measurement is linearised once, with the versor error on the side where the derivative does not
    /// depend on the estimate, and the coordinates of the covariance stay as they are.
    Invariant,
    /// The function is evaluated at sample points. It needs no derivative.
    Unscented,
    /// The function is evaluated at the points of Gauss's rule with this number of points in each direction. This is more accurate for functions
    /// that are far from linear, but the number of points grows exponentially with the dimension of the state.
    Quadrature(usize),
}
impl UpdateMode {
    fn uses_points(self) -> bool {
        matches!(self, Self::Unscented | Self::Quadrature(_))
    }
}
impl std::str::FromStr for UpdateMode {
    type Err = crate::NugaError;
    fn from_str(s: &str) -> Result<Self> {
        Ok(match s {
            "iterated" => Self::Iterated,
            "single_step" => Self::SingleStep,
            "invariant" => Self::Invariant,
            "unscented" => Self::Unscented,
            "quadrature" => Self::Quadrature(5),
            _ => return value_err("the mode of an update must be one of iterated, single_step, invariant, unscented, quadrature"),
        })
    }
}

/// The next state, the derivative F, and the noise, for a state.
type Evaluate<S> = Rc<dyn Fn(&<S as StateSpace>::State) -> Result<(<S as StateSpace>::State, Mat, Covariance)>>;

enum StepKind<S: StateSpace> {
    Differentiable(Evaluate<S>),
    /// A common root (before, after) of the two states, and the noise.
    Points(Mat, Mat, Covariance),
}
impl<S: StateSpace> Clone for StepKind<S> {
    fn clone(&self) -> Self {
        match self {
            Self::Differentiable(f) => Self::Differentiable(f.clone()),
            Self::Points(a, b, c) => Self::Points(a.clone(), b.clone(), c.clone()),
        }
    }
}
/// One step in time.
#[derive(Clone)]
struct FilteredStep<S: StateSpace> {
    kind: StepKind<S>,
    before: Gaussian<S>,
    after: Gaussian<S>,
}

/// The Kalman filter for the states of a [`StateSpace`].
///
/// ```
/// use nuga::calculus::spaces::SimilitudeTangent;
/// use nuga::filtering::{Gaussian, KalmanFilter, MotorStates, Numbers, StateMeasurement};
/// use nuga::geometry::{GeometryCalculus, PGaGeometricSpace};
/// use nuga::Vector;
/// let space = PGaGeometricSpace::create(3)?;
/// let states = MotorStates::rigid(&space)?;
/// let start = Gaussian::new(states.clone(), space.translation(&[0.0; 3])?, states.covariance(1.0, 0.2, 0.0)?)?;
/// let mut filter = KalmanFilter::new(start);
/// // The motor moves the known point (1, 0, 0), and its image was measured.
/// let landmark = StateMeasurement::numbers(
///     move |x: &SimilitudeTangent| {
///         let image = x.map_subspace(&space.point(&[1.0, 0.0, 0.0], 1.0)?)?;
///         Ok(Numbers::from(&GeometryCalculus::new(&space, x.count()).decode_point(&image)?))
///     },
///     &[1.1, 0.4, 0.0],
///     0.01,
/// )?;
/// assert!(filter.update(&landmark)?.is_converged);
/// # Ok::<(), nuga::NugaError>(())
/// ```
#[derive(Clone)]
pub struct KalmanFilter<S: StateSpace> {
    estimate: Gaussian<S>,
    mode: UpdateMode,
    outliers: OutlierRule,
    log_likelihood: f64,
    keeps_history: bool,
    start: Gaussian<S>,
    steps: Vec<FilteredStep<S>>,
    measurements: Vec<Vec<(StateMeasurement<S>, Option<RobustLoss>)>>,
    has_plain_functions: bool,
    learner: Option<NoiseLearner>,
}
impl<S: StateSpace + 'static> KalmanFilter<S> {
    /// A filter from an uncertain first state, with the iterated update and without an outlier test.
    pub fn new(start: Gaussian<S>) -> Self {
        Self {
            estimate: start.clone(),
            mode: UpdateMode::Iterated,
            outliers: OutlierRule::Keep,
            log_likelihood: 0.0,
            keeps_history: true,
            start,
            steps: vec![],
            measurements: vec![vec![]],
            has_plain_functions: false,
            learner: None,
        }
    }
    /// Sets the mode of the updates.
    pub fn with_mode(mut self, mode: UpdateMode) -> Self {
        self.mode = mode;
        self
    }
    /// Sets the probability of the outlier test, such as 0.999.
    pub fn with_gate(mut self, gate: f64) -> Self {
        self.outliers = OutlierRule::Gate(gate);
        self
    }
    /// Sets a robust loss, which lowers the influence of wrong measurements. It replaces the outlier test.
    pub fn with_loss(mut self, loss: RobustLoss) -> Self {
        self.outliers = loss.into();
        self
    }
    /// A filter that keeps only the last state. It has no smoother.
    pub fn without_history(mut self) -> Self {
        self.keeps_history = false;
        self
    }
    /// Sets what the updates do with wrong measurements.
    pub fn with_outliers(mut self, rule: impl Into<OutlierRule>) -> Self {
        self.outliers = rule.into();
        self
    }
    pub fn outliers(&self) -> OutlierRule {
        self.outliers
    }
    pub fn estimate(&self) -> &Gaussian<S> {
        &self.estimate
    }
    pub fn mode(&self) -> UpdateMode {
        self.mode
    }
    /// The sum of the values of the accepted updates.
    pub fn log_likelihood(&self) -> f64 {
        self.log_likelihood
    }
    /// What the measurements say about the noises that are a [`super::NoiseEstimate`].
    pub fn noise_learner(&self) -> Option<&NoiseLearner> {
        self.learner.as_ref()
    }
    /// A new history from another start.
    pub(crate) fn restart(&mut self, start: Gaussian<S>) {
        let mut learner = self.learner.take();
        if let Some(l) = &mut learner {
            l.restart(start.dimension());
        }
        let new = Self { learner, mode: self.mode, outliers: self.outliers, keeps_history: self.keeps_history, log_likelihood: self.log_likelihood, ..Self::new(start) };
        *self = new;
    }

    // ------------------------------------------------------------------------------------------------------------ steps in time

    /// One step in time. The function gets the state as a tangent and returns the next state. The noise belongs to the coordinates of the next
    /// state.
    pub fn predict(&mut self, function: impl Fn(&S::Tangent) -> Result<S::Tangent> + 'static, noise: impl IntoCovariance) -> Result<()> {
        let q = noise.into_covariance(self.estimate.dimension())?;
        self.predict_with_noise(function, move |_| Ok(q.clone()))
    }
    /// As [`Self::predict`], with a noise that depends on the state.
    pub fn predict_with_noise(
        &mut self, function: impl Fn(&S::Tangent) -> Result<S::Tangent> + 'static, noise: impl Fn(&S::State) -> Result<Covariance> + 'static,
    ) -> Result<()> {
        let s = self.estimate.states().clone();
        self.predict_with(move |x| {
            let (y, f) = s.read_rates(&function(&s.with_rates(x, &mat::eye(s.dimension()))?)?)?;
            Ok((y, f, noise(x)?))
        })
    }
    /// One step in time with a derivative in closed form. The function returns the next state, the matrix of the change of the next state for a
    /// change of the state, and the covariance of the noise in the coordinates of the next state.
    pub fn predict_with(&mut self, evaluate: impl Fn(&S::State) -> Result<(S::State, Mat, Covariance)> + 'static) -> Result<()> {
        let g = &self.estimate;
        let (y, f, q) = evaluate(g.mean())?;
        let after = Gaussian::new(g.states().clone(), y, g.covariance().map(&f).plus(&q.fixed()))?;
        if let Some(learner) = learner_for(&mut self.learner, &q, f.ncols()) {
            learner.predict(&f, &q);
        }
        self.advance(StepKind::Differentiable(Rc::new(evaluate)), after);
        Ok(())
    }
    /// One step in time with sigma points. The function gets tangents without directions, and needs no derivative.
    pub fn predict_unscented(&mut self, function: impl Fn(&S::Tangent) -> Result<S::Tangent>, noise: impl IntoCovariance) -> Result<()> {
        let points = self.estimate.sigma_points(0.0)?;
        self.predict_points(points, function, noise)
    }
    /// One step in time with the points of Gauss's rule of an order.
    pub fn predict_quadrature(&mut self, function: impl Fn(&S::Tangent) -> Result<S::Tangent>, noise: impl IntoCovariance, order: usize) -> Result<()> {
        let points = self.estimate.quadrature_points(order)?;
        self.predict_points(points, function, noise)
    }
    fn predict_points(
        &mut self, points: SamplePoints<S::State>, function: impl Fn(&S::Tangent) -> Result<S::Tangent>, noise: impl IntoCovariance,
    ) -> Result<()> {
        let s = self.estimate.states().clone();
        let q = noise.into_covariance(s.dimension())?;
        let (mean, roots) = weighted_mean(&s, &images(&s, &s, &points, function)?, &points.weights)?;
        let after = Gaussian::new(s, mean, Covariance::from_root(compress(&roots))?.plus(&q.fixed()))?;
        let inputs = points.root();
        if let Some(learner) = learner_for(&mut self.learner, &q, inputs.nrows()) {
            learner.predict(&(&roots * mat::pinv(&inputs, 1e-15)), &q);
        }
        self.advance(StepKind::Points(inputs, roots, q.fixed()), after);
        Ok(())
    }
    fn advance(&mut self, kind: StepKind<S>, after: Gaussian<S>) {
        let before = std::mem::replace(&mut self.estimate, after.clone());
        if self.keeps_history {
            self.steps.push(FilteredStep { kind, before, after });
            self.measurements.push(vec![]);
        }
    }

    // -------------------------------------------------------------------------------------------------------------- measurements

    /// Uses a measurement in the mode of the filter.
    pub fn update(&mut self, measurement: &StateMeasurement<S>) -> Result<UpdateResult> {
        self.update_with(measurement, self.mode, self.outliers)
    }
    /// Uses a measurement with another mode or another treatment of wrong measurements: `None`, a probability of the outlier test, or a robust loss.
    pub fn update_with(&mut self, measurement: &StateMeasurement<S>, mode: UpdateMode, outliers: impl Into<OutlierRule>) -> Result<UpdateResult> {
        let outliers = outliers.into();
        let (loss, own) = outliers.loss(measurement.present.as_ref().map_or(measurement.dimension(), |p| p.1))?;
        let regrouped = own.map(|labels| measurement.clone().with_groups(&labels)).transpose()?;
        let measurement = regrouped.as_ref().unwrap_or(measurement);
        let noise = measurement.measured.covariance();
        let learns = self.learner.is_some() || !noise.sources().is_empty();
        let Updated { estimate, mut result, lesson } = updated(&self.estimate, measurement, mode, loss, learns)?;
        if result.is_outlier(outliers.gate())? {
            result.is_accepted = false;
            return Ok(result);
        }
        if let (Some(learner), Some(lesson)) = (learner_for(&mut self.learner, noise, estimate.dimension()), lesson) {
            lesson.teach(learner)?;
        }
        self.estimate = estimate;
        self.log_likelihood += result.log_likelihood;
        if self.keeps_history {
            self.measurements.last_mut().unwrap().push((measurement.clone(), loss));
            self.has_plain_functions |= mode.uses_points();
        }
        Ok(result)
    }

    // -------------------------------------------------------------------------------------------------------------- the smoother

    /// The estimates at the start and after each step in time, given all measurements up to now.
    ///
    /// A backward pass over the filter comes first. Then all steps and measurements are linearised again at the new path, until the path is the
    /// most probable one.
    pub fn smooth(&self) -> Result<Vec<Gaussian<S>>> {
        self.smooth_with(50, 1e-9)
    }
    /// The smoother with a number of iterations and a tolerance. Zero iterations keep the result of the backward pass.
    pub fn smooth_with(&self, max_iterations: usize, tolerance: f64) -> Result<Vec<Gaussian<S>>> {
        if !self.keeps_history {
            return value_err("the filter was made without a history");
        }
        let mut path = self.backward_pass()?;
        let evaluates: Option<Vec<&Evaluate<S>>> = self.steps.iter().map(|s| match &s.kind {
            StepKind::Differentiable(f) => Some(f),
            StepKind::Points(..) => None,
        }).collect();
        let Some(steps) = evaluates.filter(|_| !self.has_plain_functions) else { return Ok(path) };
        let s = self.estimate.states();
        let problem = SmoothingProblem { states: s, start: &self.start, steps, measurements: &self.measurements };
        let mut states: Vec<S::State> = path.iter().map(|g| g.mean().clone()).collect();
        for _ in 0..max_iterations {
            // The noise of a step can depend on the state, so each linearisation needs its own weights.
            let terms = problem.terms(&states)?;
            let factors: Vec<Units> = terms.iter().map(|t| t.units()).collect::<Result<_>>()?;
            let total = |terms: &[Term]| -> f64 { terms.iter().zip(&factors).map(|(t, w)| w.cost(&t.residual)).sum() };
            let cost = total(&terms);
            let changes = problem.solve_linearized(&states)?;
            let size = changes.iter().map(|(d, p)| d.component_div(&positive_sizes(p.root())).norm()).fold(0.0, f64::max);
            let mut factor = 1.0;
            loop {
                let trial = states.iter().zip(&changes).map(|(x, (d, _))| s.move_by(x, &(d * factor))).collect::<Result<Vec<_>>>();
                let trial_cost = finite(trial.and_then(|x| Ok(total(&problem.terms(&x)?))));
                if trial_cost <= cost * (1.0 + 1e-12) + 1e-12 || factor < 1e-6 {
                    break;
                }
                factor /= 2.0;
            }
            path = states.iter().zip(changes).map(|(x, (d, p))| Gaussian::new(s.clone(), x.clone(), p)?.moved(&(d * factor))).collect::<Result<_>>()?;
            states = path.iter().map(|g| g.mean().clone()).collect();
            if factor * size <= tolerance {
                break;
            }
        }
        Ok(path)
    }
    fn backward_pass(&self) -> Result<Vec<Gaussian<S>>> {
        let s = self.estimate.states();
        let mut result = vec![self.estimate.clone()];
        for step in self.steps.iter().rev() {
            let (now, later) = (&step.before, result.last().unwrap());
            let d = s.difference(step.after.mean(), later.mean())?;
            let back = later.covariance().map(&mat::inv(&s.move_derivative_at(step.after.mean(), &d, later.mean())?)?);
            let c = match &step.kind {
                StepKind::Differentiable(evaluate) => {
                    let (_, f, q) = evaluate(now.mean())?;
                    Conditioning::new(now.covariance(), &f, &q.fixed())?
                }
                StepKind::Points(here, there, q) => {
                    let n = s.dimension();
                    Conditioning::with_shared(&Covariance::from_root(here.clone())?, &Mat::zeros(n, n), q, Some(there))?
                }
            };
            let g = c.gain();
            result.push(Gaussian::new(s.clone(), now.mean().clone(), back.map(&g).plus(&c.posterior))?.moved(&(&g * d))?);
        }
        result.reverse();
        Ok(result)
    }
}
/// The value of a function, or ∞ if a step leaves its domain.
fn finite(x: Result<f64>) -> f64 {
    x.ok().filter(|x| !x.is_nan()).unwrap_or(f64::INFINITY)
}
fn positive_sizes(root: &Mat) -> Vector {
    row_norms(root).map(|x| if x > 0.0 { x } else { 1.0 })
}

/// A residual with its covariance, and the loss and the groups of a robust measurement.
struct Term {
    residual: Vector,
    covariance: Covariance,
    loss: Option<RobustLoss>,
    groups: Option<Rc<Vec<usize>>>,
}
/// What the cost of a residual needs. An exact condition gets a small deviation.
enum Units {
    Normal(Mat),
    Robust(RobustLoss, GroupWhitening),
}
impl Term {
    fn normal(residual: Vector, covariance: Covariance) -> Self {
        Self { residual, covariance, loss: None, groups: None }
    }
    fn units(&self) -> Result<Units> {
        let p = &self.covariance;
        Ok(match self.loss {
            Some(loss) => Units::Robust(loss, GroupWhitening::new(p, self.groups.as_ref().map(|g| g.as_slice()))?),
            None => Units::Normal(floored_factor(p, &(positive_sizes(p.root()) * 1e-6))),
        })
    }
}
impl Units {
    fn cost(&self, residual: &Vector) -> f64 {
        match self {
            Self::Normal(w) => (w * residual).norm_squared(),
            Self::Robust(loss, units) => loss.total(&units.squares(residual), units),
        }
    }
}

/// All steps and measurements of a filter as one least-squares problem.
struct SmoothingProblem<'a, S: StateSpace> {
    states: &'a S,
    start: &'a Gaussian<S>,
    steps: Vec<&'a Evaluate<S>>,
    measurements: &'a [Vec<(StateMeasurement<S>, Option<RobustLoss>)>],
}
impl<S: StateSpace + 'static> SmoothingProblem<'_, S> {
    fn terms(&self, path: &[S::State]) -> Result<Vec<Term>> {
        let s = self.states;
        let mut terms = vec![Term::normal(s.difference(self.start.mean(), &path[0])?, self.start.covariance().clone())];
        for (i, step) in self.steps.iter().enumerate() {
            let (image, _, q) = step(&path[i])?;
            terms.push(Term::normal(s.difference(&image, &path[i + 1])?, q));
        }
        for (x, group) in path.iter().zip(self.measurements) {
            for (m, loss) in group {
                let term = Term::normal(m.measured.residual(s, x)?, m.measured.covariance().clone());
                terms.push(Term { loss: loss.filter(|_| m.dimension() > 0), groups: m.groups.clone(), ..term });
            }
        }
        Ok(terms)
    }
    /// The change of each state in the problem that is linearised at the path, and its covariance there.
    fn solve_linearized(&self, path: &[S::State]) -> Result<Vec<(Vector, Covariance)>> {
        let s = self.states;
        let start = self.start.mean();
        let d = s.difference(start, &path[0])?;
        let j = s.move_derivative_at(start, &d, &path[0])?;
        let mut f = LinearKalmanFilter::new((-(&j * d)).as_slice(), self.start.covariance().map(&j))?;
        for (k, x) in path.iter().enumerate() {
            for (m, loss) in &self.measurements[k] {
                let (r, h) = m.measured.linearize(s, x)?;
                let mut noise = m.measured.covariance().fixed();
                if let (Some(loss), true) = (loss, m.dimension() > 0) {
                    let units = GroupWhitening::new(&noise, m.groups())?;
                    noise = units.divide(&noise, &loss.weights(&units.squares(&r), &units));
                }
                f.update(r.as_slice(), &h, noise, None)?;
            }
            let Some(step) = self.steps.get(k) else { break };
            let (image, matrix, q) = step(x)?;
            let d = s.difference(&image, &path[k + 1])?;
            let j = s.move_derivative_at(&image, &d, &path[k + 1])?;
            f.predict_with_offset(&(-(&j * s.start_derivative(&image, &d)? * matrix)), q.fixed().map(&j), (-(&j * d)).as_slice())?;
        }
        Ok(f.smooth()?.into_iter().map(|g| (g.mean().clone(), g.covariance().clone())).collect())
    }
}
/// A matrix W with `WᵀW = (P + diag(floor²))⁻¹`, without the unknown directions.
fn floored_factor(p: &Covariance, floor: &Vector) -> Mat {
    let n = p.dimension();
    let root = compress(&mat::hstack(&[p.root(), &mat::diag(floor)], n));
    let w = solve_lower(&root, &mat::eye(n));
    if p.is_finite() {
        return w;
    }
    let q = mat::qr(&(&w * p.unknown())).0;
    &w - &q * (q.transpose() * &w)
}

// ---------------------------------------------------------------------------------------------------------------- the updates

/// What a [`NoiseLearner`] needs to know about an update.
struct Lesson {
    before: Option<Mat>,
    conditioning: Conditioning,
    matrix: Mat,
    noise: Covariance,
    innovation: Vector,
    solution: Option<RobustSolution>,
    after: Vec<Mat>,
}
impl Lesson {
    fn teach(&self, learner: &mut NoiseLearner) -> Result<()> {
        self.before.iter().for_each(|m| learner.map(m));
        learner.update(&self.conditioning, &self.matrix, &self.noise, &self.innovation, self.solution.as_ref())?;
        self.after.iter().for_each(|m| learner.map(m));
        Ok(())
    }
}
struct Updated<S: StateSpace> {
    estimate: Gaussian<S>,
    result: UpdateResult,
    lesson: Option<Lesson>,
}

fn updated<S: StateSpace + 'static>(prior: &Gaussian<S>, m: &StateMeasurement<S>, mode: UpdateMode, loss: Option<RobustLoss>, learns: bool) -> Result<Updated<S>> {
    match mode {
        UpdateMode::Unscented => update_with_points(prior, m, prior.sigma_points(0.0)?, loss, learns),
        UpdateMode::Quadrature(order) => update_with_points(prior, m, prior.quadrature_points(order)?, loss, learns),
        UpdateMode::Invariant => {
            let (Some(wanted), Some(side)) = (m.invariant_side, prior.states().side()) else {
                return value_err("this measurement or this state has no invariant update");
            };
            if wanted == side {
                return update_once(prior, m, loss, false, learns);
            }
            let mut u = update_once(&on_side(prior, wanted)?, m, loss, false, learns)?;
            if let Some(lesson) = &mut u.lesson {
                lesson.before = Some(prior.states().on_side(prior.mean(), wanted)?.1);
                lesson.after.push(u.estimate.states().on_side(u.estimate.mean(), side)?.1);
            }
            u.estimate = on_side(&u.estimate, side)?;
            Ok(u)
        }
        UpdateMode::SingleStep => update_once(prior, m, loss, true, learns),
        UpdateMode::Iterated if prior.states().is_flat() && m.measured.covariance().dimension() == 0 => update_once(prior, m, loss, true, learns),
        UpdateMode::Iterated => update_iterated(prior, m, loss, learns),
    }
}
/// An uncertain versor with its error on a side.
fn on_side<S: StateSpace>(g: &Gaussian<S>, side: ErrorSide) -> Result<Gaussian<S>> {
    if g.states().side() == Some(side) {
        return Ok(g.clone());
    }
    let (states, matrix) = g.states().on_side(g.mean(), side)?;
    Gaussian::new(states, g.mean().clone(), g.covariance().map(&matrix))
}
fn update_once<S: StateSpace + 'static>(
    prior: &Gaussian<S>, m: &StateMeasurement<S>, loss: Option<RobustLoss>, moves_covariance: bool, learns: bool,
) -> Result<Updated<S>> {
    let (s, p) = (prior.states(), prior.covariance());
    let (r, h) = m.measured.linearize(s, prior.mean())?;
    let create = |q: &Covariance| Conditioning::new(p, &h, q);
    let u = condition(create, r, m.measured.covariance().clone(), (loss, m.groups()), p.is_finite(), None, None)?;
    finish(prior, u, h, moves_covariance, learns)
}
/// The estimate after a conditioning at the prediction.
fn finish<S: StateSpace>(prior: &Gaussian<S>, u: Conditioned, matrix: Mat, moves_covariance: bool, learns: bool) -> Result<Updated<S>> {
    let (s, x, Conditioned { conditioning, noise, result, solution }) = (prior.states(), prior.mean(), u);
    let change = conditioning.shift(&result.innovation, &result.normalized_innovation);
    let posterior = conditioning.posterior.clone();
    let estimate = if moves_covariance {
        Gaussian::new(s.clone(), x.clone(), posterior)?.moved(&change)?
    } else {
        Gaussian::new(s.clone(), s.move_by(x, &change)?, posterior)?
    };
    let mut lesson = None;
    if learns {
        let after = if moves_covariance { vec![s.move_derivative(x, &change)?] } else { vec![] };
        lesson = Some(Lesson { before: None, conditioning, matrix, noise, innovation: result.innovation.clone(), solution, after });
    }
    Ok(Updated { estimate, result, lesson })
}
/// Gauss-Newton steps from the prediction. A step that does not reduce the sum of the squares is halved.
fn update_iterated<S: StateSpace + 'static>(prior: &Gaussian<S>, m: &StateMeasurement<S>, loss: Option<RobustLoss>, learns: bool) -> Result<Updated<S>> {
    let (s, x, p, noise) = (prior.states(), prior.mean(), prior.covariance(), m.measured.covariance());
    let (mut r, mut h) = m.measured.linearize(s, x)?;
    let innovation = r.clone();
    let units = positive_sizes(&mat::hstack(&[p.root(), p.unknown()], p.dimension()));
    let size = positive_sizes(&mat::hstack(&[&(&h * p.root()), &(&h * p.unknown()), noise.root()], h.nrows()));
    // Exact parts get a small deviation in the sum of the squares. The steps use the true noise.
    let softened = noise.plus(&Covariance::from_deviations((&size * 1e-6).as_slice())?);
    let (w1, w2) = (floored_factor(p, &(&units * 1e-12)), floored_factor(noise, &(&size * 1e-6)));
    let robust = loss.filter(|_| noise.dimension() > 0).map(|l| Ok::<_, crate::NugaError>((l, GroupWhitening::new(noise, m.groups())?))).transpose()?;
    let cost_of = |change: &Vector, residual: &Vector| {
        let fit = robust.as_ref().map_or_else(|| (&w2 * residual).norm_squared(), |(loss, units)| loss.total(&units.squares(residual), units));
        (&w1 * change).norm_squared() + fit
    };
    let mut change = Vector::zeros(s.dimension());
    let mut cost = cost_of(&change, &r);
    let (mut changes, mut ways): (Vec<Vector>, Vec<Vector>) = (vec![], vec![]);
    let (mut last, mut is_converged) = (None, false);
    let mut weights = None;
    for k in 0..if robust.is_some() { 500 } else { 100 } {
        let mut used = noise.clone();
        if let Some((loss, units)) = &robust {
            // With unknown directions the first residual says nothing yet, so all groups start with the same weight.
            let now = if k > 0 || p.is_finite() { loss.weights(&units.squares(&r), units) } else { vec![1.0; units.rows.len()] };
            used = units.divide(noise, &now);
            weights = Some(now);
        }
        let mut c = Conditioning::new(p, &h, &used)?;
        let e = &r + &h * &change;
        let rounding = r.abs() + h.abs() * change.abs();
        let (y, contradiction) = match c.whiten(&e, Some(&rounding)) {
            Ok(y) => (y, None),
            // Exact conditions can contradict each other in the linear problem and agree at the solution.
            Err(problem) => {
                c = Conditioning::new(p, &h, &softened)?;
                (c.whiten(&e, Some(&rounding))?, Some(problem))
            }
        };
        let way = c.shift(&e, &y) - &change;
        last = Some((c, y, h.clone(), used, e));
        let length = way.component_div(&units).norm();
        if length <= 1e-9 {
            if let Some(problem) = contradiction {
                return Err(problem);
            }
            change += way;
            is_converged = true;
            break;
        }
        changes.push(change.component_div(&units));
        ways.push(way.component_div(&units));
        // Large residuals make the steps converge slowly or not at all. Then the last steps give a better one.
        let mut steps: Vec<Vector> = (0..20).map(|k| &way * 0.5f64.powi(k)).collect();
        let k = ways.len();
        if k > 1 && length > 0.1 * ways[k - 2].norm() {
            let first = k.saturating_sub(6);
            steps.insert(0, accelerated(&changes[first..], &ways[first..]).component_mul(&units));
        }
        let mut found = false;
        for step in steps {
            let trial = &change + step;
            let Ok((r2, h2)) = s.move_by(x, &trial).and_then(|y| m.measured.linearize(s, &y)) else { continue };
            let new_cost = cost_of(&trial, &r2);
            if new_cost.is_finite() && (new_cost <= cost * (1.0 + 1e-10) || length <= 1e-6) {
                h = h2 * s.move_derivative(x, &trial)?;
                (change, cost, r, found) = (trial, new_cost, r2, true);
                break;
            }
        }
        if !found {
            break;
        }
    }
    let (conditioning, y, matrix, used, e) = last.unwrap();
    let density = conditioning.log_likelihood(&y);
    let mut result = UpdateResult::new(innovation, y, density);
    let solution = robust.zip(weights).map(|((loss, units), w)| RobustSolution::new(loss, &units, w, &units.squares(&r), is_converged));
    if let Some(s) = &solution {
        result.log_likelihood += s.correction;
        result.weights = Some(s.weights.clone());
    }
    result.is_converged = is_converged;
    let estimate = Gaussian::new(s.clone(), x.clone(), conditioning.posterior.clone())?.moved(&change)?;
    let after = if learns { vec![s.move_derivative(x, &change)?] } else { vec![] };
    let lesson = learns.then(|| Lesson { before: None, conditioning, matrix, noise: used, innovation: e, solution, after });
    Ok(Updated { estimate, result, lesson })
}
/// The step to the point where the way to the next estimate is zero, if it is a linear function of the estimate.
fn accelerated(changes: &[Vector], ways: &[Vector]) -> Vector {
    let n = ways[0].len();
    let differences = |v: &[Vector]| mat::column_stack(&v.windows(2).map(|w| &w[1] - &w[0]).collect::<Vec<_>>(), n);
    let (last, d) = (ways.last().unwrap(), differences(ways));
    last - (differences(changes) + &d) * (mat::pinv(&d, 1e-10) * last)
}
fn update_with_points<S: StateSpace + 'static>(
    prior: &Gaussian<S>, m: &StateMeasurement<S>, points: SamplePoints<S::State>, loss: Option<RobustLoss>, learns: bool,
) -> Result<Updated<S>> {
    if m.needs_rates {
        return value_err("this measurement has no update with sample points");
    }
    let s = prior.states();
    let (roots, r, noise) = m.measured.predict_points(s, &points)?;
    let (here, zero) = (Covariance::from_root(points.root())?, Mat::zeros(r.len(), s.dimension()));
    let create = |q: &Covariance| Conditioning::with_shared(&here, &zero, q, Some(&roots));
    let u = condition(create, r, noise, (loss, m.groups()), true, None, None)?;
    let matrix = if learns { &roots * mat::pinv(here.root(), 1e-15) } else { zero };
    finish(prior, u, matrix, true, learns)
}

impl<S: StateSpace + 'static> Gaussian<S>
where
    S::Tangent: Clone,
{
    /// The combination of two independent estimates of the same state.
    pub fn fuse(&self, other: &Self) -> Result<Self> {
        let mut f = KalmanFilter::new(self.clone()).without_history();
        f.update(&StateMeasurement::new::<S>(|x: &S::Tangent| Ok(x.clone()), other.clone()))?;
        Ok(f.estimate)
    }
}
