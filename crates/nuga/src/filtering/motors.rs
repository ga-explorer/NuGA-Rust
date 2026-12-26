//! The Kalman filter for the pose of a moving body, as a versor of PGA or CGA (port of `filtering/motors.py`).
use super::covariance::{Covariance, IntoCovariance};
use super::gaussian::Gaussian;
use super::kalman_filter::{KalmanFilter, StateMeasurement};
use super::states::{ErrorSide, Numbers, StateSpace};
use super::versor_states::{phi, MotorStates, VersorGroup};
use crate::calculus::spaces::SimilitudeTangent;
use crate::error::{value_err, Result};
use crate::geometry::motions::MotionModel;
use crate::geometry::RigidVelocity;
use crate::mat::{self, Mat, Vector};
use crate::Similitude;

/// The frame of a sensor or of a velocity.
pub use super::states::ErrorSide as Frame;

pub(super) fn check_columns(x: &Mat, n: usize) -> Result<Mat> {
    if x.nrows() != n {
        return value_err(format!("expected {n} numbers for each object"));
    }
    Ok(x.clone())
}
pub(super) fn unit_columns(x: &Mat, n: usize) -> Result<Mat> {
    let mut x = check_columns(x, n)?;
    for mut c in x.column_iter_mut() {
        let size = c.norm();
        if size == 0.0 {
            return value_err("a direction must not be zero");
        }
        c /= size;
    }
    Ok(x)
}
/// The covariance of all numbers from the one of the numbers of one object, or of all.
pub(super) fn noise_of_objects(noise: impl IntoCovariance + Clone, numbers: usize, count: usize) -> Result<Covariance> {
    // An estimate for one part of an object or for all objects can be repeated, but not across the objects.
    let fits = noise.object_dimension().is_none_or(|d| numbers % d == 0 || d == numbers * count);
    if let (true, Ok(all)) = (fits, noise.clone().into_covariance(numbers * count)) {
        return Ok(all);
    }
    let one = noise.into_covariance(numbers)?;
    Ok(Covariance::join(&vec![&one; count]))
}

/// A motion `x ↦ s R x + t` with the velocity field of the moved points in each direction.
struct MovingFrame {
    r: Mat,
    t: Vector,
    s: f64,
    fields: Vec<RigidVelocity>,
}
impl MovingFrame {
    fn new<G: MotionModel>(states: &MotorStates<G>, x: &SimilitudeTangent, frame: Frame) -> Result<Self> {
        let (versor, mut rates) = states.read_rates(x)?;
        let m = states.model().motion_of(&versor)?;
        if states.side() == Some(ErrorSide::Body) {
            rates = states.adjoint_matrix(&versor)? * rates;
        }
        let fields: Vec<RigidVelocity> = rates.column_iter().map(|d| states.velocity(&d.into_owned())).collect();
        let (r, t, s) = (m.rotation, m.translation, m.scaling_factor);
        if frame == Frame::World {
            return Ok(Self { r, t, s, fields });
        }
        // The velocity field of the inverse map
        let back = r.transpose();
        let fields = fields.iter().map(|f| RigidVelocity { linear: -(&back * f.at(&t)) / s, angular: -(&back * &f.angular * &r), scale: -f.scale }).collect();
        Ok(Self { t: -(&back * t) / s, r: back, s: 1.0 / s, fields })
    }
    /// Moved points, one in each column, and their rates.
    fn points(&self, x: &Mat) -> Rated {
        let mut y = &self.r * x * self.s;
        y.column_iter_mut().for_each(|mut c| c += &self.t);
        let rates = self.fields.iter().map(|f| self.velocities(f, &y)).collect();
        (y, rates)
    }
    fn velocities(&self, f: &RigidVelocity, y: &Mat) -> Mat {
        let mut v = &f.angular * y + y * f.scale;
        v.column_iter_mut().for_each(|mut c| c += &f.linear);
        v
    }
    fn directions(&self, d: &Mat) -> Rated {
        let y = &self.r * d;
        let rates = self.fields.iter().map(|f| &f.angular * &y).collect();
        (y, rates)
    }
}
/// The numbers of the objects as columns, and their rates in each direction.
type Rated = (Mat, Vec<Mat>);

fn dots(a: &Mat, b: &Mat) -> Vector {
    Vector::from_fn(a.ncols(), |j, _| a.column(j).dot(&b.column(j)))
}
/// A matrix with one more row.
fn with_row(a: &Mat, row: &Vector) -> Mat {
    mat::vstack(&[a, &Mat::from_row_slice(1, row.len(), row.as_slice())], a.ncols())
}

/// The ready measurements for a versor X that takes the coordinates of a body to those of the world.
///
/// `seen_from` says where the sensor is: a sensor on the body measures known objects of the world, and a sensor in the world measures known objects
/// of the body. The objects are the columns of matrices. `noise` is the covariance of the numbers of one object, or of all numbers, in the order
/// of the description. A robust loss gives each object its own weight.
///
/// ```
/// use nuga::filtering::{Frame, Gaussian, KalmanFilter, MotorMeasurements, MotorStates};
/// use nuga::geometry::PGaGeometricSpace;
/// use nuga::mat::from_row_slice;
/// let space = PGaGeometricSpace::create(2)?;
/// let states = MotorStates::rigid(&space)?;
/// let start = Gaussian::new(states.clone(), space.translation(&[0.0, 0.0])?, states.covariance(1.0, 0.3, 0.0)?)?;
/// let mut filter = KalmanFilter::new(start);
/// // The columns are two marks in the world, and their positions as the robot sees them
/// let marks = from_row_slice(2, 2, &[2.0, 0.0, 0.0, 3.0]);
/// let seen = from_row_slice(2, 2, &[1.5, -0.5, 0.1, 3.0]);
/// filter.update(&MotorMeasurements::new(&states).points(&marks, &seen, 0.01, Frame::Body)?)?;
/// let pose = space.decode_motion(filter.estimate().mean())?;
/// assert!((pose.translation[0] - 0.5).abs() < 0.05);
/// # Ok::<(), nuga::NugaError>(())
/// ```
#[derive(Debug, Clone)]
pub struct MotorMeasurements<G: MotionModel> {
    states: MotorStates<G>,
}
type Measurement<G> = StateMeasurement<MotorStates<G>>;
impl<G: MotionModel + 'static> MotorMeasurements<G> {
    pub fn new(states: &MotorStates<G>) -> Self {
        Self { states: states.clone() }
    }
    fn n(&self) -> usize {
        self.states.model().euclidean().dimensions()
    }
    fn measurement(
        &self, build: impl Fn(&MovingFrame) -> Rated + 'static, value: &Mat, noise: impl IntoCovariance + Clone, frame: Frame, has_side: bool,
    ) -> Result<Measurement<G>> {
        let states = self.states.clone();
        let f = move |x: &SimilitudeTangent| {
            let (y, dy) = build(&MovingFrame::new(&states, x, frame)?);
            let columns: Vec<Vector> = dy.iter().map(|d| Vector::from_column_slice(d.as_slice())).collect();
            Numbers::new(Vector::from_column_slice(y.as_slice()), mat::column_stack(&columns, y.len()))
        };
        let m = StateMeasurement::numbers(f, value.as_slice(), noise_of_objects(noise, value.nrows(), value.ncols())?)?.with_group_size(value.nrows())?;
        let other = if frame == Frame::Body { ErrorSide::World } else { ErrorSide::Body };
        Ok(if has_side { m.with_invariant_side(other) } else { m })
    }
    /// The measured positions of known points. NaN means that a number is missing.
    pub fn points(&self, points: &Mat, measured: &Mat, noise: impl IntoCovariance + Clone, seen_from: Frame) -> Result<Measurement<G>> {
        let x = check_columns(points, self.n())?;
        self.measurement(move |k| k.points(&x), &check_columns(measured, self.n())?, noise, seen_from, true)
    }
    /// The measured directions of known directions, such as the vertical or a star. All are used as unit vectors, so for small errors `noise` is the
    /// variance of the angle in radians.
    pub fn directions(&self, directions: &Mat, measured: &Mat, noise: impl IntoCovariance + Clone, seen_from: Frame) -> Result<Measurement<G>> {
        let d = unit_columns(directions, self.n())?;
        self.measurement(move |k| k.directions(&d), &unit_columns(measured, self.n())?, noise, seen_from, true)
    }
    /// The measured planes `n·x = δ` of known planes, as pairs of the normals and the distances δ. The numbers of an object are the unit normal and
    /// δ.
    pub fn planes(&self, planes: (&Mat, &[f64]), measured: (&Mat, &[f64]), noise: impl IntoCovariance + Clone, seen_from: Frame) -> Result<Measurement<G>> {
        let ((d, a), (z, b)) = (unit_planes(planes, self.n())?, unit_planes(measured, self.n())?);
        let build = move |k: &MovingFrame| {
            let (y, dy) = k.directions(&d);
            let distance = &a * k.s + y.transpose() * &k.t;
            // A plane moves along its normal with the velocity of its point δ n.
            let foot = mat::scale_cols(&y, &distance);
            let rates = k.fields.iter().zip(&dy).map(|(f, g)| with_row(g, &(dots(&k.velocities(f, &foot), &y) + dots(g, &foot)))).collect();
            (with_row(&y, &distance), rates)
        };
        self.measurement(build, &with_row(&z, &b), noise, seen_from, true)
    }
    /// The measured lines of known lines, as pairs of points and directions.
    ///
    /// The numbers of an object are the vector from the measured line to the point of the known line, and the difference of the unit directions. The
    /// point should be near the part of the line that the sensor sees.
    pub fn lines(&self, lines: (&Mat, &Mat), measured: (&Mat, &Mat), noise: impl IntoCovariance + Clone, seen_from: Frame) -> Result<Measurement<G>> {
        let n = self.n();
        let (x, d, p, e) = (check_columns(lines.0, n)?, unit_columns(lines.1, n)?, check_columns(measured.0, n)?, unit_columns(measured.1, n)?);
        let value = mat::vstack(&[&Mat::zeros(n, p.ncols()), &e], p.ncols());
        let build = move |k: &MovingFrame| {
            let across = |v: &Mat| v - mat::scale_cols(&e, &dots(v, &e));
            let ((y, dy), (u, du)) = (k.points(&x), k.directions(&d));
            let stacked = |a: &Mat, b: &Mat| mat::vstack(&[a, b], a.ncols());
            (stacked(&across(&(y - &p)), &u), dy.iter().zip(&du).map(|(a, b)| stacked(&across(a), b)).collect())
        };
        self.measurement(build, &value, noise, seen_from, true)
    }
    /// The measured spheres of known spheres, as pairs of centres and radii. The numbers of an object are the centre and the radius.
    pub fn spheres(&self, spheres: (&Mat, &[f64]), measured: (&Mat, &[f64]), noise: impl IntoCovariance + Clone, seen_from: Frame) -> Result<Measurement<G>> {
        let (x, radii) = (check_columns(spheres.0, self.n())?, Vector::from_column_slice(spheres.1));
        let build = move |k: &MovingFrame| {
            let ((y, dy), q) = (k.points(&x), &radii * k.s);
            let rates = k.fields.iter().zip(&dy).map(|(f, g)| with_row(g, &(&q * f.scale))).collect();
            (with_row(&y, &q), rates)
        };
        self.measurement(build, &with_row(&check_columns(measured.0, self.n())?, &Vector::from_column_slice(measured.1)), noise, seen_from, true)
    }
    /// Measured points that belong to known planes `n·x = δ`, such as the points of a laser scanner.
    ///
    /// `points_of` is the frame of the points, and the planes belong to the other one. The number of an object is the distance from the plane, and
    /// `noise` is its variance.
    pub fn points_on_planes(&self, points: &Mat, planes: (&Mat, &[f64]), noise: impl IntoCovariance + Clone, points_of: Frame) -> Result<Measurement<G>> {
        let (x, (d, a)) = (check_columns(points, self.n())?, unit_planes(planes, self.n())?);
        let count = x.ncols();
        let build = move |k: &MovingFrame| {
            let (y, dy) = k.points(&x);
            let row = |v: Vector| Mat::from_row_slice(1, v.len(), v.as_slice());
            (row(dots(&y, &d) - &a), dy.iter().map(|g| row(dots(g, &d))).collect())
        };
        self.measurement(build, &Mat::zeros(1, count), noise, if points_of == Frame::Body { Frame::World } else { Frame::Body }, false)
    }
    /// A measured pose with its own uncertainty.
    pub fn motor(&self, measured: &Gaussian<MotorStates<G>>) -> Measurement<G> {
        StateMeasurement::new::<MotorStates<G>>(|x: &SimilitudeTangent| Ok(x.clone()), measured.clone())
    }
}
fn unit_planes((normals, distances): (&Mat, &[f64]), n: usize) -> Result<(Mat, Vector)> {
    if distances.len() != normals.ncols() {
        return value_err("expected one distance for each plane");
    }
    Ok((unit_columns(normals, n)?, Vector::from_fn(distances.len(), |j, _| distances[j] / normals.column(j).norm())))
}

impl<G: MotionModel + 'static> KalmanFilter<MotorStates<G>> {
    /// A motion with a constant velocity: `X exp(t v + w)` for a velocity in the body, `exp(t v + w) X` in the world.
    ///
    /// `velocity` has the coordinates of [`MotorStates::change`]. `noise` is the covariance of w, the error of the whole step.
    pub fn predict_velocity(&mut self, velocity: &Vector, time: f64, noise: impl IntoCovariance, frame: Frame) -> Result<()> {
        let s = self.estimate().states().clone();
        let change = velocity * time;
        let a = s.commutator_matrix(&change);
        let q = noise.into_covariance(s.dimension())?.map(&phi(&if frame == Frame::Body { -a } else { a }));
        self.predict_step(s.change_versor(&change)?, q, frame, frame)
    }
    /// A measured motion M with its uncertainty: `X M` for a motion in the body, `M X` in the world.
    pub fn predict_motion(&mut self, motion: &Gaussian<MotorStates<G>>, frame: Frame) -> Result<()> {
        self.predict_step(motion.mean().clone(), motion.covariance().clone(), frame, motion.states().side().unwrap())
    }
    fn predict_step(&mut self, step: Similitude, q: Covariance, frame: Frame, side: ErrorSide) -> Result<()> {
        let s = self.estimate().states().clone();
        let is_body = s.side() == Some(ErrorSide::Body);
        let (one, back, ahead) = (mat::eye(s.dimension()), s.adjoint_matrix(&step.get_inverse()?)?, s.adjoint_matrix(&step)?);
        self.predict_with(move |x| {
            if frame == Frame::Body {
                let y = x.compose(&step)?;
                // A body-side error of the step is a body-side error of the result.
                let p = if side == ErrorSide::Body { q.clone() } else { q.map(&back) };
                return Ok(if is_body { (y, back.clone(), p) } else { (y.clone(), one.clone(), p.map(&s.adjoint_matrix(&y)?)) });
            }
            let y = step.compose(x)?;
            let p = if side == ErrorSide::World { q.clone() } else { q.map(&ahead) };
            Ok(if is_body { (y.clone(), one.clone(), p.map(&s.adjoint_matrix(&y.get_inverse()?)?)) } else { (y, ahead.clone(), p) })
        })
    }
}
