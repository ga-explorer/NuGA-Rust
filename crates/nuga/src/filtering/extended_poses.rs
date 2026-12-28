//! Extended poses: a rotation and several vectors in one versor, and the filter for inertial sensors (port of `filtering/extended_poses.py`).
use super::covariance::{block_diag, Covariance, IntoCovariance};
use super::gaussian::Gaussian;
use super::kalman_filter::{KalmanFilter, StateMeasurement, UpdateMode};
use super::linear::UpdateResult;
use super::motors::{check_columns, noise_of_objects, unit_columns, Frame};
use super::noise_estimation::NoiseLearner;
use super::robust::{OutlierRule, RobustLoss};
use super::states::{ErrorSide, Numbers, StateSpace, VectorStates};
use super::versor_states::{VersorGroup, VersorStates};
use crate::calculus::spaces::SimilitudeTangent;
use crate::error::{value_err, Result};
use crate::geometry::motions::cross_matrix;
use crate::mat::{self, Mat, Vector};
use crate::{Similitude, Space};

/// The versors of a rotation and `count` vectors, in the space with the signature (3, 0, count).
///
/// An extended pose has a rotation R from the body to the world and vectors of the world. By convention the first vector is a velocity and the
/// second one is a position. The others are landmarks. The matrices `[R T; 0 1]` with the vectors as the columns of T multiply as the versors do.
/// The error of an inertial navigation follows a linear equation in this group.
///
/// The coordinates of a change are the rotation vector ω and then one vector for each vector of the state. For an error on the body side all of
/// them have components along the axes of the body.
#[derive(Debug, Clone)]
pub struct ExtendedPoseStates {
    count: usize,
    versors: VersorStates,
}
impl VersorGroup for ExtendedPoseStates {
    fn versors(&self) -> &VersorStates {
        &self.versors
    }
    fn with_error_side(&self, side: ErrorSide) -> Self {
        Self { count: self.count, versors: self.versors.with_error_side(side) }
    }
}
fn check_vector(x: &[f64]) -> Result<Vector> {
    if x.len() != 3 {
        return value_err("expected a vector with 3 numbers");
    }
    Ok(Vector::from_column_slice(x))
}
impl ExtendedPoseStates {
    pub fn new(count: usize) -> Result<Self> {
        if count < 1 {
            return value_err("an extended pose has at least one vector");
        }
        let n = 3 + count;
        let generator = |i: usize, j: usize| {
            let mut b = Mat::zeros(n, n);
            (b[(i, j)], b[(j, i)]) = (1.0, -1.0);
            b
        };
        let mut generators = vec![generator(2, 1), generator(0, 2), generator(1, 0)];
        generators.extend((0..count).flat_map(|k| (0..3).map(move |i| (i, 3 + k))).map(|(i, j)| generator(i, j)));
        Ok(Self { count, versors: VersorStates::build(&Space::canonical_from_signature(3, 0, count, None)?, generators)? })
    }
    /// The number of vectors.
    pub fn count(&self) -> usize {
        self.count
    }
    /// The coordinates of the vector with this index in a change. The first vector has the index 1.
    pub fn vector_range(&self, index: usize) -> Result<std::ops::Range<usize>> {
        if !(1..=self.count).contains(&index) {
            return value_err("there is no vector with this index");
        }
        Ok(3 * index..3 * index + 3)
    }
    /// Independent errors with one standard deviation for the angle in radians and one for each vector.
    pub fn covariance(&self, angular: f64, vectors: &[f64]) -> Result<Covariance> {
        if vectors.len() != self.count {
            return value_err(format!("expected {} deviations of vectors", self.count));
        }
        let sizes: Vec<f64> = std::iter::once(&angular).chain(vectors).flat_map(|x| [*x; 3]).collect();
        Covariance::from_deviations(&sizes)
    }
    /// The versor of a rotation matrix and the vectors, the columns of a matrix.
    pub fn encode(&self, rotation: &Mat, vectors: &Mat) -> Result<Similitude> {
        if rotation.shape() != (3, 3) || vectors.shape() != (3, self.count) {
            return value_err(format!("expected a rotation matrix and {} vectors", self.count));
        }
        // The vectors are linear functions of the points, so their matrix is the inverse transpose of [R T; 0 1].
        let mut m = mat::eye(3 + self.count);
        m.view_mut((0, 0), (3, 3)).copy_from(rotation);
        m.view_mut((3, 0), (self.count, 3)).copy_from(&-(vectors.transpose() * rotation));
        self.versors.space().similitude_from_isometry_matrix(&m, 1.0)
    }
    /// The rotation matrix of a versor, and a matrix with the vectors as columns.
    pub fn decode(&self, versor: &Similitude) -> (Mat, Mat) {
        let m = versor.get_isometry_matrix();
        let r = m.view((0, 0), (3, 3)).into_owned();
        let t = -(&r * m.view((3, 0), (self.count, 3)).transpose());
        (r, t)
    }
    /// The versor, and the coordinates of the rates on the body side.
    fn body_rates(&self, x: &SimilitudeTangent) -> Result<(Similitude, Mat)> {
        let (versor, rates) = self.read_rates(x)?;
        let rates = if self.side() == Some(ErrorSide::Body) { rates } else { self.adjoint_matrix(&versor.get_inverse()?)? * rates };
        Ok((versor, rates))
    }
    /// The state after a time with a constant angular velocity and a constant measured acceleration, both in the body.
    ///
    /// An acceleration sensor at rest measures the opposite of gravity. The result is exact. Returns the state, the derivative F by a change of x,
    /// and the derivative G by the six numbers of the sensor. F does not depend on x for an error on the body side, and neither does the law
    /// `δ' = F δ` depend on the size of δ.
    pub fn inertial_step(&self, x: &Similitude, angular_velocity: &[f64], acceleration: &[f64], time: f64, gravity: &[f64]) -> Result<(Similitude, Mat, Mat)> {
        self.inertial_step_with_slopes(x, (angular_velocity, acceleration), (&[0.0; 3], &[0.0; 3]), time, gravity)
    }
    /// [`inertial_step`](Self::inertial_step) for an angular velocity and an acceleration that change linearly around their given means.
    ///
    /// Both pairs hold the angular velocity and the acceleration, and `slopes` are their changes per second. The first commutator of the Magnus
    /// expansion corrects the result, and the error is of fifth order in the time. This is the coning and sculling correction of inertial navigation.
    /// G keeps the slopes fixed, as for a bias.
    pub fn inertial_step_with_slopes(
        &self, x: &Similitude, means: (&[f64], &[f64]), slopes: (&[f64], &[f64]), time: f64, gravity: &[f64],
    ) -> Result<(Similitude, Mat, Mat)> {
        if self.count < 2 {
            return value_err("an inertial step needs a velocity and a position");
        }
        let (w, a, g) = (check_vector(means.0)?, check_vector(means.1)?, check_vector(gravity)?);
        // The correction is t²/12 times the commutator of L with its slope.
        let (dw, da) = (check_vector(slopes.0)? * (time * time / 12.0), check_vector(slopes.1)? * (time * time / 12.0));
        let (wx, ax) = (cross_matrix(&dw), cross_matrix(&da));
        let mut by_sensor = mat::eye(9).columns(0, 6).into_owned();
        by_sensor.view_mut((0, 0), (3, 3)).copy_from(&(mat::eye(3) - &wx));
        by_sensor.view_mut((3, 3), (3, 3)).copy_from(&(mat::eye(3) - &wx));
        by_sensor.view_mut((3, 0), (3, 3)).copy_from(&-&ax);
        let (w, a, p) = (&w - &wx * &w, &a - &wx * &a - &ax * &w, -da);
        // The step is the matrix exp(L). It has the block [1 t; 0 1] below, which moves the position with the velocity.
        let mut step = Mat::zeros(5, 5);
        step.view_mut((0, 0), (3, 3)).copy_from(&cross_matrix(&w));
        step.view_mut((0, 3), (3, 1)).copy_from(&a);
        step.view_mut((0, 4), (3, 1)).copy_from(&p);
        step[(3, 4)] = 1.0;
        let step = mat::expm(&(step * time));
        let (r, t) = self.decode(x);
        let mut t2 = t.clone();
        t2.set_column(0, &(t.column(0) + &r * step.view((0, 3), (3, 1)) + &g * time));
        t2.set_column(1, &(t.column(1) + &r * step.view((0, 4), (3, 1)) + t.column(0) * time + &g * (0.5 * time * time)));
        let turn = step.view((0, 0), (3, 3)).into_owned();
        let y = self.encode(&(r * &turn), &t2)?;
        // The commutator with L on (ω, velocity, position)
        let mut l = mat::eye(3).kronecker(&cross_matrix(&w));
        l.view_mut((3, 0), (3, 3)).copy_from(&cross_matrix(&a));
        l.view_mut((6, 0), (3, 3)).copy_from(&cross_matrix(&p));
        l.view_mut((6, 3), (3, 3)).copy_from(&-mat::eye(3));
        let mut e = Mat::zeros(18, 18);
        e.view_mut((0, 0), (9, 9)).copy_from(&(l * -time));
        e.view_mut((0, 9), (9, 9)).copy_from(&mat::eye(9));
        let e = mat::expm(&e);
        let (first, back) = (e.view((0, 0), (9, 9)).into_owned(), turn.transpose());
        let f = block_diag(&std::iter::once(&first).chain(std::iter::repeat_n(&back, self.count - 2)).collect::<Vec<_>>());
        let mut b = Mat::zeros(self.dimension(), 6);
        b.view_mut((0, 0), (9, 6)).copy_from(&(e.view((0, 9), (9, 9)) * by_sensor * time));
        if self.side() == Some(ErrorSide::Body) {
            return Ok((y, f, b));
        }
        let up = self.adjoint_matrix(&y)?;
        let f = &up * f * self.adjoint_matrix(&x.get_inverse()?)?;
        Ok((y, f, up * b))
    }
}

/// State spaces with an extended pose: the pose alone, or a pair whose first part is one.
pub trait HasExtendedPose: StateSpace {
    fn poses(&self) -> &ExtendedPoseStates;
    #[doc(hidden)]
    fn pose_of(x: &Self::Tangent) -> &SimilitudeTangent;
}
impl HasExtendedPose for ExtendedPoseStates {
    fn poses(&self) -> &ExtendedPoseStates {
        self
    }
    fn pose_of(x: &SimilitudeTangent) -> &SimilitudeTangent {
        x
    }
}
impl<B: StateSpace> HasExtendedPose for (ExtendedPoseStates, B) {
    fn poses(&self) -> &ExtendedPoseStates {
        &self.0
    }
    fn pose_of(x: &Self::Tangent) -> &SimilitudeTangent {
        &x.0
    }
}

/// The ready measurements for an extended pose, alone or as the first part of a pair.
///
/// Several objects are the columns of a matrix. `noise` is the covariance of the numbers of one object, or of all numbers. A robust loss gives
/// each object its own weight.
#[derive(Debug, Clone)]
pub struct ExtendedPoseMeasurements<S: HasExtendedPose> {
    states: S,
}
impl<S: HasExtendedPose + 'static> ExtendedPoseMeasurements<S> {
    pub fn new(states: &S) -> Self {
        Self { states: states.clone() }
    }
    /// Measured numbers of an extended pose. `value` has one column for each object.
    ///
    /// `function(R, T)` returns the numbers and their derivative by the coordinates of a change on the body side: the rotation changes by `R [ω×]`,
    /// and a vector by `R u`.
    pub fn pose(
        &self, function: impl Fn(&Mat, &Mat) -> Result<(Vector, Mat)> + 'static, value: &Mat, noise: impl IntoCovariance + Clone,
    ) -> Result<StateMeasurement<S>> {
        let poses = self.states.poses().clone();
        let f = move |x: &S::Tangent| {
            let (versor, rates) = poses.body_rates(S::pose_of(x))?;
            let (r, t) = poses.decode(&versor);
            let (y, h) = function(&r, &t)?;
            Numbers::new(y, h * rates)
        };
        StateMeasurement::numbers(f, value.as_slice(), noise_of_objects(noise, value.nrows(), value.ncols())?)?.with_group_size(value.nrows())
    }
    /// A measured vector of an extended pose in the world: 1 is the velocity, 2 the position. `offset` is the place of the sensor in the body, such
    /// as the place of a satellite antenna for a measured position.
    pub fn vector(&self, index: usize, value: &[f64], noise: impl IntoCovariance + Clone, offset: [f64; 3]) -> Result<StateMeasurement<S>> {
        let block = self.states.poses().vector_range(index)?;
        let (n, offset) = (self.states.poses().dimension(), Vector::from_row_slice(&offset));
        let f = move |r: &Mat, t: &Mat| {
            let mut h = Mat::zeros(3, n);
            h.view_mut((0, 0), (3, 3)).copy_from(&-(r * cross_matrix(&offset)));
            h.view_mut((0, block.start), (3, 3)).copy_from(r);
            Ok((t.column(index - 1) + r * &offset, h))
        };
        let value = check_vector(value)?;
        Ok(self.pose(f, &Mat::from_column_slice(3, 1, value.as_slice()), noise)?.with_invariant_side(ErrorSide::Body))
    }
    /// Points or vectors of the world with the components of the body.
    ///
    /// `objects` makes them from the vectors of the state. For each object, `parts` has pairs of a factor and the index of a vector: the sum of them
    /// moves with the state.
    fn seen(
        &self, objects: impl Fn(&Mat) -> Mat + 'static, parts: impl Fn(usize) -> Vec<(f64, usize)> + 'static, value: &Mat, noise: impl IntoCovariance + Clone,
    ) -> Result<StateMeasurement<S>> {
        let n = self.states.poses().dimension();
        let f = move |r: &Mat, t: &Mat| {
            let y = r.transpose() * objects(t);
            let mut h = Mat::zeros(y.len(), n);
            for k in 0..y.ncols() {
                h.view_mut((3 * k, 0), (3, 3)).copy_from(&cross_matrix(&mat::col(&y, k)));
                for (factor, i) in parts(k) {
                    for j in 0..3 {
                        h[(3 * k + j, 3 * i + j)] += factor;
                    }
                }
            }
            Ok((Vector::from_column_slice(y.as_slice()), h))
        };
        Ok(self.pose(f, &check_columns(value, 3)?, noise)?.with_invariant_side(ErrorSide::World))
    }
    /// The measured velocity, with the components of the world or of the body.
    pub fn velocity(&self, value: &[f64], noise: impl IntoCovariance + Clone, seen_from: Frame) -> Result<StateMeasurement<S>> {
        if seen_from == Frame::World {
            return self.vector(1, value, noise, [0.0; 3]);
        }
        self.seen(|t| t.columns(0, 1).into_owned(), |_| vec![(1.0, 1)], &Mat::from_column_slice(value.len(), 1, value), noise)
    }
    /// The measured position in the world of a point of the body.
    pub fn position(&self, value: &[f64], noise: impl IntoCovariance + Clone, offset: [f64; 3]) -> Result<StateMeasurement<S>> {
        self.vector(2, value, noise, offset)
    }
    /// The positions of known points of the world as the body sees them. NaN means that a number is missing.
    pub fn points(&self, points: &Mat, measured: &Mat, noise: impl IntoCovariance + Clone) -> Result<StateMeasurement<S>> {
        let x = check_columns(points, 3)?;
        self.states.poses().vector_range(2)?;
        self.seen(move |t| from_position(&x, t), |_| vec![(-1.0, 2)], measured, noise)
    }
    /// Known directions of the world as the body sees them, such as the magnetic field. All are used as unit vectors.
    pub fn directions(&self, directions: &Mat, measured: &Mat, noise: impl IntoCovariance + Clone) -> Result<StateMeasurement<S>> {
        let x = unit_columns(directions, 3)?;
        self.seen(move |_| x.clone(), |_| vec![], &unit_columns(measured, 3)?, noise)
    }
    /// The positions of landmarks of the state as the body sees them. The first landmark has the index 1.
    pub fn landmarks(&self, indices: &[usize], measured: &Mat, noise: impl IntoCovariance + Clone) -> Result<StateMeasurement<S>> {
        if indices.iter().any(|i| *i < 1 || i + 2 > self.states.poses().count) {
            return value_err("there is no landmark with this index");
        }
        let (columns, vectors): (Vec<usize>, Vec<usize>) = indices.iter().map(|i| (i + 1, i + 2)).unzip();
        self.seen(move |t| from_position(&t.select_columns(&columns), t), move |k| vec![(1.0, vectors[k]), (-1.0, 2)], measured, noise)
    }
}
/// The vectors from the position of the body to points.
fn from_position(x: &Mat, t: &Mat) -> Mat {
    Mat::from_fn(3, x.ncols(), |i, j| x[(i, j)] - t[(i, 1)])
}

/// The parts of the estimate of an [`InertialFilter`].
#[derive(Debug, Clone, PartialEq)]
pub struct PoseParts {
    pub rotation: Mat,
    pub velocity: Vector,
    pub position: Vector,
    /// The landmarks as columns.
    pub landmarks: Mat,
    /// The biases of the angular velocity, then those of the acceleration.
    pub biases: Vector,
}
/// The state of an [`InertialFilter`]: an extended pose and six biases.
pub type InertialStates = (ExtendedPoseStates, VectorStates);
impl PoseParts {
    /// The parts of any estimate of an inertial filter, such as one of the smoother.
    pub fn new(estimate: &Gaussian<InertialStates>) -> Self {
        let (r, t) = estimate.states().0.decode(&estimate.mean().0);
        Self {
            rotation: r,
            velocity: mat::col(&t, 0),
            position: mat::col(&t, 1),
            landmarks: mat::col_range(&t, 2, t.ncols()),
            biases: estimate.mean().1.clone(),
        }
    }
}

/// The Kalman filter for a body with sensors for its angular velocity and its acceleration.
///
/// The state is an extended pose (velocity, position, landmarks) and the six biases of the sensor. A zero covariance of the biases means that they
/// are known. The error on the body side follows a linear law exactly if the biases are known. With unknown biases the law holds to first order.
///
/// ```
/// use nuga::filtering::{ExtendedPoseMeasurements, InertialFilter};
/// use nuga::mat::eye;
/// let mut filter = InertialFilter::new(&eye(3), &[0.0; 3], &[0.0; 3], 0.01, &[0.0; 6], 1e-4)?;
/// // The sensor at rest measures the opposite of gravity.
/// filter.predict(&[0.0; 3], &[0.0, 0.0, 9.80665], 0.1, 1e-4, 1e-8)?;
/// let position = ExtendedPoseMeasurements::new(filter.states()).position(&[0.02, 0.0, 0.0], 0.01, [0.0; 3])?;
/// filter.update(&position)?;
/// assert!(filter.parts().position[0] > 0.005);
/// # Ok::<(), nuga::NugaError>(())
/// ```
#[derive(Clone)]
pub struct InertialFilter {
    filter: KalmanFilter<InertialStates>,
    gravity: Vector,
    has_coning_correction: bool,
    /// The angular velocity, the acceleration and the time of the last step.
    last_step: Option<(Vector, Vector, f64)>,
}
impl InertialFilter {
    /// A filter with a velocity and a position. `covariance` belongs to the nine coordinates of [`ExtendedPoseStates`]: the rotation, the velocity and
    /// the position, each with components along the axes of the body. The first three biases belong to the angular velocity.
    pub fn new(
        rotation: &Mat, velocity: &[f64], position: &[f64], covariance: impl IntoCovariance, biases: &[f64], bias_covariance: impl IntoCovariance,
    ) -> Result<Self> {
        let s = ExtendedPoseStates::new(2)?;
        let x = s.encode(rotation, &mat::column_stack(&[check_vector(velocity)?, check_vector(position)?], 3))?;
        let p = Covariance::join(&[&covariance.into_covariance(9)?, &bias_covariance.into_covariance(6)?]);
        Self::from_estimate(Gaussian::new((s, VectorStates::new(6)), (x, Vector::from_column_slice(biases)), p)?)
    }
    /// A filter from an uncertain extended pose with its error on the body side, and six biases.
    pub fn from_estimate(start: Gaussian<InertialStates>) -> Result<Self> {
        let s = start.states();
        if s.0.count < 2 || s.0.side() != Some(ErrorSide::Body) || s.1.dimension() != 6 {
            return value_err("the state must be an extended pose with its error on the body side, and six biases");
        }
        let gravity = Vector::from_vec(vec![0.0, 0.0, -9.80665]);
        Ok(Self { filter: KalmanFilter::new(start), gravity, has_coning_correction: false, last_step: None })
    }
    pub fn with_gravity(mut self, gravity: [f64; 3]) -> Self {
        self.gravity = Vector::from_row_slice(&gravity);
        self
    }
    /// Takes into account that the angular velocity and the acceleration change during a step. Their slopes come from the difference to the step before,
    /// so this needs steps that follow each other without a gap.
    pub fn with_coning_correction(mut self) -> Self {
        self.has_coning_correction = true;
        self
    }
    /// Sets the mode of the updates.
    pub fn with_mode(mut self, mode: UpdateMode) -> Self {
        self.filter = self.filter.with_mode(mode);
        self
    }
    /// Sets the probability of the outlier test, such as 0.999.
    pub fn with_gate(mut self, gate: f64) -> Self {
        self.filter = self.filter.with_gate(gate);
        self
    }
    pub fn noise_learner(&self) -> Option<&NoiseLearner> {
        self.filter.noise_learner()
    }
    /// Sets what the updates do with wrong measurements.
    pub fn with_outliers(mut self, rule: impl Into<OutlierRule>) -> Self {
        self.filter = self.filter.with_outliers(rule);
        self
    }
    /// Sets a robust loss, which lowers the influence of wrong measurements. It replaces the outlier test.
    pub fn with_loss(mut self, loss: RobustLoss) -> Self {
        self.filter = self.filter.with_loss(loss);
        self
    }
    /// A filter that keeps only the last state. It has no smoother.
    pub fn without_history(mut self) -> Self {
        self.filter = self.filter.without_history();
        self
    }
    pub fn states(&self) -> &InertialStates {
        self.filter.estimate().states()
    }
    pub fn estimate(&self) -> &Gaussian<InertialStates> {
        self.filter.estimate()
    }
    pub fn log_likelihood(&self) -> f64 {
        self.filter.log_likelihood()
    }
    pub fn update(&mut self, measurement: &StateMeasurement<InertialStates>) -> Result<UpdateResult> {
        self.filter.update(measurement)
    }
    /// The estimates at the last start and after each step in time, given all measurements up to now.
    pub fn smooth(&self) -> Result<Vec<Gaussian<InertialStates>>> {
        self.filter.smooth()
    }
    pub fn parts(&self) -> PoseParts {
        PoseParts::new(self.estimate())
    }
    /// One vector with its covariance in the world: 1 is the velocity, 2 the position, then come the landmarks.
    pub fn vector(&self, index: usize) -> Result<Gaussian<VectorStates>> {
        let g = self.estimate();
        let block: Vec<usize> = g.states().0.vector_range(index)?.collect();
        let (r, t) = g.states().0.decode(&g.mean().0);
        Gaussian::vector(t.column(index - 1).as_slice(), g.covariance().block(&block).map(&r))
    }
    /// A step with the measured angular velocity and acceleration of the body.
    ///
    /// `noise` is the covariance of the six measured numbers, the means over the step. `bias_noise` is the covariance of the change of the biases in
    /// the step.
    pub fn predict(&mut self, angular_velocity: &[f64], acceleration: &[f64], time: f64, noise: impl IntoCovariance, bias_noise: impl IntoCovariance) -> Result<()> {
        let (q, change, s, g) = (noise.into_covariance(6)?, bias_noise.into_covariance(6)?, self.states().0.clone(), self.gravity.clone());
        let (w, a) = (check_vector(angular_velocity)?, check_vector(acceleration)?);
        let slope = |now: &Vector, before: &Vector, time0: f64| (now - before) * (2.0 / (time + time0));
        let slopes = match self.last_step.as_ref().filter(|_| self.has_coning_correction) {
            Some((w0, a0, time0)) => (slope(&w, w0, *time0), slope(&a, a0, *time0)),
            None => (Vector::zeros(3), Vector::zeros(3)),
        };
        self.last_step = Some((w.clone(), a.clone(), time));
        self.filter.predict_with(move |(x, bias)| {
            let (w, a) = (&w - bias.rows(0, 3), &a - bias.rows(3, 3));
            let (y, m, b) = s.inertial_step_with_slopes(x, (w.as_slice(), a.as_slice()), (slopes.0.as_slice(), slopes.1.as_slice()), time, g.as_slice())?;
            let n = s.dimension();
            let mut f = mat::eye(n + 6);
            f.view_mut((0, 0), (n, n)).copy_from(&m);
            f.view_mut((0, n), (n, 6)).copy_from(&-&b);
            Ok(((y, bias.clone()), f, Covariance::join(&[&q.map(&b), &change])))
        })
    }
    /// Adds a landmark that the body sees at a place for the first time. Returns its index.
    ///
    /// The smoother starts again here, because the state gets another dimension. `noise` can have unknown directions, such as the distance of a
    /// landmark that only has a direction.
    pub fn add_landmark(&mut self, seen: &[f64], noise: impl IntoCovariance) -> Result<usize> {
        let (p, seen) = (self.parts(), check_vector(seen)?);
        let mut rows = Mat::zeros(3, self.filter.estimate().dimension());
        rows.view_mut((0, 0), (3, 3)).copy_from(&-cross_matrix(&seen));
        rows.view_mut((0, 6), (3, 3)).copy_from(&mat::eye(3));
        self.add_vector(p.position + p.rotation * seen, rows, noise.into_covariance(3)?)
    }
    /// Adds a landmark with an independent estimate of its position in the world. Returns its index.
    pub fn add_known_landmark(&mut self, position: &[f64], covariance: impl IntoCovariance) -> Result<usize> {
        let p = covariance.into_covariance(3)?.map(&self.parts().rotation.transpose());
        self.add_vector(check_vector(position)?, Mat::zeros(3, self.estimate().dimension()), p)
    }
    fn add_vector(&mut self, position: Vector, rows: Mat, noise: Covariance) -> Result<usize> {
        let g = self.estimate();
        let (n, m) = (g.states().0.dimension(), g.dimension());
        let one = mat::eye(m);
        let turn = mat::vstack(&[&mat::row_range(&one, 0, n), &rows, &mat::row_range(&one, n, m)], m);
        let p = g.covariance().map(&turn).plus(&noise.fixed().map(&mat::eye(m + 3).columns(n, 3).into_owned()));
        let (r, t) = g.states().0.decode(&g.mean().0);
        let vectors = mat::hstack(&[&t, &Mat::from_column_slice(3, 1, position.as_slice())], 3);
        self.replace_vectors(&r, &vectors, p)?;
        Ok(self.states().0.count - 2)
    }
    /// Removes a landmark. The later ones get the next lower index. The smoother starts again here.
    pub fn remove_landmark(&mut self, index: usize) -> Result<()> {
        let g = self.estimate();
        if index < 1 || index + 2 > g.states().0.count {
            return value_err("there is no landmark with this index");
        }
        let gone = g.states().0.vector_range(index + 2)?;
        let rest: Vec<usize> = (0..g.dimension()).filter(|i| !gone.contains(i)).collect();
        let (r, t) = g.states().0.decode(&g.mean().0);
        let p = g.covariance().block(&rest);
        self.replace_vectors(&r, &t.remove_column(index + 1), p)
    }
    fn replace_vectors(&mut self, r: &Mat, t: &Mat, p: Covariance) -> Result<()> {
        let s = ExtendedPoseStates::new(t.ncols())?;
        let g = self.estimate();
        let start = Gaussian::new((s.clone(), g.states().1), (s.encode(r, t)?, g.mean().1.clone()), p)?;
        self.filter.restart(start);
        Ok(())
    }
}
