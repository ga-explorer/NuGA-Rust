//! Filters for moving subspaces and for circles and spheres (port of `filtering/tracking.py`).
use super::covariance::{block_diag, Covariance, IntoCovariance};
use super::gaussian::Gaussian;
use super::kalman_filter::{KalmanFilter, StateMeasurement};
use super::motors::check_columns;
use super::states::{ErrorSide, Numbers, StateSpace, VectorStates};
use super::subspace_states::{SubspaceMotionStates, SubspaceStates};
use super::versor_states::MotorStates;
use crate::calculus::spaces::{geodesic_exponential, parallel_transport, BivectorTangent, SubspaceTangent};
use crate::calculus::ScalarJet;
use crate::error::{value_err, Result};
use crate::geometry::motions::{row, MotionModel};
use crate::geometry::CGaGeometricSpace;
use crate::mat::{self, Mat, Vector};
use crate::{Space, Subspace};

/// State spaces with a subspace: the subspace alone, or with its velocity.
pub trait HasSubspace: StateSpace {
    fn subspaces(&self) -> &SubspaceStates;
    #[doc(hidden)]
    fn subspace_of(x: &Self::Tangent) -> &SubspaceTangent;
}
impl HasSubspace for SubspaceStates {
    fn subspaces(&self) -> &SubspaceStates {
        self
    }
    fn subspace_of(x: &SubspaceTangent) -> &SubspaceTangent {
        x
    }
}
impl HasSubspace for SubspaceMotionStates {
    fn subspaces(&self) -> &SubspaceStates {
        SubspaceMotionStates::subspaces(self)
    }
    fn subspace_of(x: &(SubspaceTangent, BivectorTangent)) -> &SubspaceTangent {
        &x.0
    }
}

/// The ready measurements for a subspace, alone or with its velocity.
#[derive(Debug, Clone)]
pub struct SubspaceMeasurements<S: HasSubspace> {
    states: S,
}
impl<S: HasSubspace + 'static> SubspaceMeasurements<S> {
    pub fn new(states: &S) -> Self {
        Self { states: states.clone() }
    }
    /// A measured subspace with the covariance of its angles. The orientation of the blade does not count.
    pub fn subspace(&self, blade: &Subspace, noise: impl IntoCovariance) -> Result<StateMeasurement<S>> {
        let s = self.states.subspaces().clone();
        let measured = Gaussian::new(s.clone(), blade.clone(), noise)?;
        let blade = blade.clone();
        Ok(StateMeasurement::new::<SubspaceStates>(move |x| s.aligned_tangent(S::subspace_of(x), &blade), measured))
    }
    /// Measured vectors, the columns of a matrix, that belong to the subspace.
    ///
    /// `variance` is the variance of the error of a vector along every unit direction of the space. The part of a vector along the subspace says
    /// nothing about it, so only the part across it is used. There is no update with sample points.
    pub fn vectors(&self, vectors: &Mat, variance: impl IntoCovariance) -> Result<StateMeasurement<S>> {
        let s = self.states.subspaces().clone();
        let mut v = check_columns(vectors, s.space().dimensions())?;
        if let Some((f, _)) = s.factor() {
            v = f * v;
        }
        let across_size = s.space().dimensions() - s.subspace_dimension();
        let numbers = across_size * v.ncols();
        let f = move |x: &S::Tangent| {
            let (blade, rates) = s.read_rates(S::subspace_of(x))?;
            let (q, across) = s.frame(&blade)?;
            // The complement turns against the subspace.
            let inside = q.transpose() * &v;
            let turned: Vec<Vector> = rates.column_iter().map(|d| flat(&-(s.step(&d.into_owned()) * &inside))).collect();
            Numbers::new(flat(&(across.transpose() * &v)), mat::column_stack(&turned, numbers))
        };
        Ok(StateMeasurement::numbers(f, &vec![0.0; numbers], variance)?.with_group_size(across_size)?.without_points())
    }
}
fn flat(m: &Mat) -> Vector {
    Vector::from_column_slice(m.as_slice())
}
impl KalmanFilter<SubspaceMotionStates> {
    /// One step in time: the subspace turns along a geodesic, and its velocity is transported along it.
    ///
    /// `acceleration` is the variance that each angular velocity gets in a unit of time from random accelerations.
    pub fn predict_turn(&mut self, time: f64, acceleration: f64) -> Result<()> {
        if !(time >= 0.0 && acceleration >= 0.0) {
            return value_err("the time and the variance must not be negative");
        }
        // The covariance of the integral of white noise and of its second integral
        let root = Mat::from_row_slice(2, 2, &[time / 3f64.sqrt(), 0.0, 3f64.sqrt() / 2.0, 0.5]) * (acceleration * time).sqrt();
        let noise = Covariance::from_root(root.kronecker(&mat::eye(self.estimate().dimension() / 2)))?;
        self.predict(move |(blade, velocity)| {
            let way = velocity.times(time)?;
            Ok((geodesic_exponential(blade, &way)?, parallel_transport(blade, &way, velocity)?))
        }, noise)
    }
}

// ----------------------------------------------------------------------------------------------------------------- round objects

/// A sphere, a circle or a pair of points: the sphere around a centre in a plane of any dimension.
#[derive(Debug, Clone)]
pub struct Round {
    pub center: Vector,
    /// The subspace of the directions of the plane, or nothing for a sphere of the whole space.
    pub direction: Option<Subspace>,
    pub radius: f64,
}
/// A round object with rates.
#[derive(Debug, Clone)]
pub struct RoundTangent {
    pub center: Numbers,
    pub direction: Option<SubspaceTangent>,
    pub radius: ScalarJet,
}

/// The directions of a plane, or nothing for the whole space.
#[derive(Debug, Clone)]
struct DirectionStates(Option<SubspaceStates>);
impl DirectionStates {
    fn both<'a, T, R>(&'a self, x: &'a Option<T>, none: R, f: impl FnOnce(&'a SubspaceStates, &'a T) -> Result<R>) -> Result<R> {
        match (&self.0, x) {
            (Some(s), Some(x)) => f(s, x),
            (None, _) => Ok(none),
            _ => value_err("the round object needs a direction"),
        }
    }
}
fn nothing() -> Mat {
    Mat::zeros(0, 0)
}
impl StateSpace for DirectionStates {
    type State = Option<Subspace>;
    type Tangent = (Option<SubspaceTangent>, usize);
    fn dimension(&self) -> usize {
        self.0.as_ref().map_or(0, |s| s.dimension())
    }
    fn check(&self, x: Option<Subspace>) -> Result<Option<Subspace>> {
        self.both(&x, None, |s, x| Ok(Some(s.check(x.clone())?)))
    }
    fn move_by(&self, x: &Option<Subspace>, change: &Vector) -> Result<Option<Subspace>> {
        self.both(x, None, |s, x| Ok(Some(s.move_by(x, change)?)))
    }
    fn difference(&self, x: &Option<Subspace>, y: &Option<Subspace>) -> Result<Vector> {
        self.both(x, Vector::zeros(0), |s, x| self.both(y, Vector::zeros(0), |_, y| s.difference(x, y)))
    }
    fn with_rates(&self, x: &Option<Subspace>, rates: &Mat) -> Result<Self::Tangent> {
        Ok((self.both(x, None, |s, x| Ok(Some(s.with_rates(x, rates)?)))?, rates.ncols()))
    }
    fn read_rates(&self, x: &Self::Tangent) -> Result<(Option<Subspace>, Mat)> {
        self.both(&x.0, (None, Mat::zeros(0, x.1)), |s, x| s.read_rates(x).map(|(x, r)| (Some(x), r)))
    }
    fn move_derivative(&self, x: &Option<Subspace>, change: &Vector) -> Result<Mat> {
        self.both(x, nothing(), |s, x| s.move_derivative(x, change))
    }
    fn move_derivative_at(&self, x: &Option<Subspace>, change: &Vector, end: &Option<Subspace>) -> Result<Mat> {
        self.both(x, nothing(), |s, x| self.both(end, nothing(), |_, end| s.move_derivative_at(x, change, end)))
    }
    fn start_derivative(&self, x: &Option<Subspace>, change: &Vector) -> Result<Mat> {
        self.both(x, nothing(), |s, x| s.start_derivative(x, change))
    }
}

/// The round objects of a conformal space.
///
/// `direction_dimension` is the dimension of the plane of the object: 2 for a circle, 3 for a sphere of the space with three dimensions. The
/// coordinates of a change are the change of the centre, the angles of the direction as in [`SubspaceStates`], and the change of the logarithm of
/// the radius.
#[derive(Clone)]
pub struct RoundStates {
    model: CGaGeometricSpace,
    n: usize,
    k: usize,
    parts: Parts,
}
type Parts = ((VectorStates, DirectionStates), VectorStates);
type Open = ((Vector, Option<Subspace>), Vector);
fn open(x: &Round) -> Open {
    ((x.center.clone(), x.direction.clone()), Vector::from_element(1, x.radius.ln()))
}
fn close(((center, direction), size): Open) -> Round {
    Round { center, direction, radius: size[0].exp() }
}
impl RoundStates {
    pub fn new(model: &CGaGeometricSpace, direction_dimension: usize) -> Result<Self> {
        let (n, k) = (MotionModel::euclidean(model).dimensions(), direction_dimension);
        if !(1..=n).contains(&k) {
            return value_err("the direction must have a dimension between 1 and the dimension of the space");
        }
        let direction = if k == n { None } else { Some(SubspaceStates::new(&Space::euclidean(n)?, k)?) };
        Ok(Self { model: model.clone(), n, k, parts: ((VectorStates::new(n), DirectionStates(direction)), VectorStates::new(1)) })
    }
    fn direction(&self) -> Option<&SubspaceStates> {
        self.parts.0 .1 .0.as_ref()
    }
    /// Orthonormal bases of the direction and of its complement.
    fn frame(&self, x: &Round) -> Result<(Mat, Mat)> {
        match (self.direction(), &x.direction) {
            (Some(s), Some(x)) => s.frame(x),
            _ => Ok((mat::eye(self.n), Mat::zeros(self.n, 0))),
        }
    }
    /// The round object of an outer-product blade of the conformal space.
    pub fn decode(&self, blade: &Subspace) -> Result<Round> {
        let r = self.model.decode_opns_round_center_and_squared_radius(blade)?;
        if !(r.squared_radius > 0.0) {
            return value_err("the blade is not a real round object");
        }
        let direction = self.direction().map(|_| self.model.decode_opns_round_vga_attitude(blade)).transpose()?;
        self.check(Round { center: r.center, direction, radius: r.squared_radius.sqrt() })
    }
}
impl StateSpace for RoundStates {
    type State = Round;
    type Tangent = RoundTangent;
    fn dimension(&self) -> usize {
        self.parts.dimension()
    }
    fn check(&self, x: Round) -> Result<Round> {
        if !(x.radius > 0.0) {
            return value_err("the radius must be positive");
        }
        let ((center, direction), _) = self.parts.check(open(&x))?;
        Ok(Round { center, direction, radius: x.radius })
    }
    fn move_by(&self, x: &Round, change: &Vector) -> Result<Round> {
        Ok(close(self.parts.move_by(&open(x), change)?))
    }
    fn difference(&self, x: &Round, y: &Round) -> Result<Vector> {
        self.parts.difference(&open(x), &open(y))
    }
    fn with_rates(&self, x: &Round, rates: &Mat) -> Result<RoundTangent> {
        let ((center, (direction, _)), _) = self.parts.with_rates(&open(x), rates)?;
        let radius = ScalarJet::from_rates(x.radius, &rates.row(rates.nrows() - 1).iter().map(|r| r * x.radius).collect::<Vec<_>>());
        Ok(RoundTangent { center, direction, radius })
    }
    fn read_rates(&self, x: &RoundTangent) -> Result<(Round, Mat)> {
        let count = x.center.count();
        let parts = ((x.center.clone(), (x.direction.clone(), count)), Numbers::from_jets(&[x.radius.ln()]));
        let (y, rates) = self.parts.read_rates(&parts)?;
        Ok((close(y), rates))
    }
    fn move_derivative(&self, x: &Round, change: &Vector) -> Result<Mat> {
        self.parts.move_derivative(&open(x), change)
    }
    fn move_derivative_at(&self, x: &Round, change: &Vector, end: &Round) -> Result<Mat> {
        self.parts.move_derivative_at(&open(x), change, &open(end))
    }
    fn start_derivative(&self, x: &Round, change: &Vector) -> Result<Mat> {
        self.parts.start_derivative(&open(x), change)
    }
}

/// The ready measurements for a round object.
#[derive(Clone)]
pub struct RoundMeasurements {
    states: RoundStates,
}
impl RoundMeasurements {
    pub fn new(states: &RoundStates) -> Self {
        Self { states: states.clone() }
    }
    /// A measured round object. The orientation of its direction does not count.
    pub fn round(&self, measured: &Gaussian<RoundStates>) -> StateMeasurement<RoundStates> {
        let (s, reference) = (self.states.direction().cloned(), measured.mean().direction.clone());
        let f = move |x: &RoundTangent| {
            let mut x = x.clone();
            if let (Some(s), Some(d), Some(reference)) = (&s, &x.direction, &reference) {
                x.direction = Some(s.aligned_tangent(d, reference)?);
            }
            Ok(x)
        };
        StateMeasurement::new::<RoundStates>(f, measured.clone())
    }
    /// Measured points of a round object, the columns of a matrix.
    ///
    /// `variance` is the variance of the error of a point along every unit direction. The numbers of a point are its distance from the plane and the
    /// difference of its distance from the centre and the radius. The place of the point along the object is not used. There is no update with sample
    /// points for circles.
    pub fn points(&self, points: &Mat, variance: impl IntoCovariance) -> Result<StateMeasurement<RoundStates>> {
        let s = self.states.clone();
        let p = check_columns(points, s.n)?;
        let c = s.n - s.k;
        let count = (c + 1) * p.ncols();
        let f = move |x: &RoundTangent| {
            let (x, rates) = s.read_rates(x)?;
            let (q, across) = s.frame(&x)?;
            let (mut y, mut h) = (Vector::zeros(count), Mat::zeros(count, s.dimension()));
            for i in 0..p.ncols() {
                let d = p.column(i) - &x.center;
                let (inside, outside) = (q.transpose() * &d, across.transpose() * &d);
                let size = inside.norm();
                if size == 0.0 {
                    return value_err("a point at the centre has no direction to the object");
                }
                let (first, last) = ((c + 1) * i, (c + 1) * i + c);
                let u = &inside / size;
                y.rows_mut(first, c).copy_from(&outside);
                y[last] = size - x.radius;
                h.view_mut((first, 0), (c, s.n)).copy_from(&-across.transpose());
                h.view_mut((last, 0), (1, s.n)).copy_from(&-(&q * &u).transpose());
                h.view_mut((first, s.n), (c, c * s.k)).copy_from(&-mat::eye(c).kronecker(&inside.transpose()));
                h.view_mut((last, s.n), (1, c * s.k)).copy_from(&outside.kronecker(&u).transpose());
                h[(last, s.dimension() - 1)] = -x.radius;
            }
            Numbers::new(y, h * rates)
        };
        let m = StateMeasurement::numbers(f, &vec![0.0; count], variance)?.with_group_size(c + 1)?;
        Ok(if c > 0 { m.without_points() } else { m })
    }
}
impl KalmanFilter<RoundStates> {
    /// The object moves with a rigid motion or a similarity with an uncertainty, a versor of PGA or CGA.
    ///
    /// `noise` is the covariance of more changes of the object, in the coordinates of [`RoundStates`].
    pub fn predict_round_motion<G: MotionModel + 'static>(&mut self, motion: &Gaussian<MotorStates<G>>, noise: impl IntoCovariance) -> Result<()> {
        let (s, m) = (self.estimate().states().clone(), motion.states());
        if m.model().euclidean().dimensions() != s.n {
            return value_err("the motion must belong to the space of the round object of the filter");
        }
        let step = m.model().motion_of(motion.mean())?;
        let (r, t, scale) = (step.rotation, step.translation, step.scaling_factor);
        let error = motion.with_side(ErrorSide::World)?.covariance().clone();
        let (more, fields) = (noise.into_covariance(s.dimension())?, m.fields().clone());
        self.predict_with(move |x| {
            let (q, across) = s.frame(x)?;
            let center = &r * &x.center * scale + &t;
            let direction = x.direction.as_ref().map(|d| d.space().subspace(&(&r * d.basis_matrix()), 1.0, false)).transpose()?;
            let y = Round { center: center.clone(), direction, radius: scale * x.radius };
            let (q2, across2) = s.frame(&y)?;
            let turned = (across2.transpose() * &r * &across).kronecker(&(q2.transpose() * &r * &q));
            let f = block_diag(&[&(&r * scale), &turned, &mat::eye(1)]);
            let mut g = Mat::zeros(s.dimension(), fields.count());
            for (i, w) in fields.angular.iter().enumerate() {
                g.view_mut((0, i), (s.n, 1)).copy_from(&(row(&fields.linear, i) + w * &center + &center * fields.scale[i]));
                let turn = (across2.transpose() * w * &q2).transpose();
                g.view_mut((s.n, i), (turn.len(), 1)).copy_from(&flat(&turn));
                g[(s.dimension() - 1, i)] = fields.scale[i];
            }
            Ok((y, f, error.map(&g).plus(&more)))
        })
    }
}
