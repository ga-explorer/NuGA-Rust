//! States that are versors of a space (port of `filtering/versor_states.py`).
use super::covariance::Covariance;
use super::states::{ErrorSide, StateSpace};
use crate::calculus::spaces::SimilitudeTangent;
use crate::error::{value_err, NugaError, Result};
use crate::geometry::motions::{cross_matrix, row, MotionModel, RigidVelocity, TransformationGroup, VelocityField};
use crate::mat::{self, Mat, Vector};
use crate::{Bivector, Similitude, Space};

/// State spaces whose states are versors. All of them have the methods of [`StateSpace`].
pub trait VersorGroup: Clone {
    /// The generators and their commutators.
    fn versors(&self) -> &VersorStates;
    /// The same versors with the error on a side.
    fn with_error_side(&self, side: ErrorSide) -> Self;

    /// The bivector `Σ δₖ Gₖ` of a change.
    fn change_bivector(&self, change: &Vector) -> Result<Bivector> {
        let g = self.versors();
        g.space.bivector(&g.combined(change.iter().copied()))
    }
    /// The numbers δ with `Σ δₖ Gₖ` equal to a bivector.
    fn change_coordinates(&self, bivector: &Bivector) -> Result<Vector> {
        Ok(mat::col(&self.versors().read(std::slice::from_ref(bivector.coefficients_matrix()), 0.0)?, 0))
    }
    /// The versor `exp(Σ δₖ Gₖ)` of a change.
    fn change_versor(&self, change: &Vector) -> Result<Similitude> {
        self.change_bivector(change)?.exp()
    }
    /// The coordinates of the logarithm of a versor, the inverse of [`Self::change_versor`].
    fn versor_change(&self, versor: &Similitude) -> Result<Vector> {
        self.versors().logarithm(versor, 1.0)
    }
    /// The matrix of `B ↦ X B X⁻¹` on the coordinates.
    fn adjoint_matrix(&self, versor: &Similitude) -> Result<Mat> {
        let (g, r) = (self.versors(), versor.get_isometry_matrix());
        g.read(&g.generators.iter().map(|c| &r * c * r.transpose()).collect::<Vec<_>>(), 0.0)
    }
    /// The matrix of `B ↦ [δ, B]` on the coordinates.
    fn commutator_matrix(&self, change: &Vector) -> Mat {
        let g = self.versors();
        let p = g.generators.len();
        g.structure.iter().zip(change.iter()).fold(Mat::zeros(p, p), |m, (s, d)| m + s * *d)
    }
}

/// The versors that are products of exponentials of some bivectors.
///
/// ```
/// use nuga::filtering::{Gaussian, StateSpace, VersorGroup, VersorStates};
/// use nuga::{Space, Vector};
/// let states = VersorStates::new(&Space::euclidean(3)?);
/// let turn = Vector::from_vec(vec![0.0, 0.0, 0.3]);
/// let start = Gaussian::new(states.clone(), states.change_versor(&turn)?, 0.01)?;
/// let there = states.move_by(start.mean(), &Vector::from_vec(vec![0.1, 0.0, 0.0]))?;
/// assert!((start.distance(&there)? - 1.0).abs() < 1e-12);
/// # Ok::<(), nuga::NugaError>(())
/// ```
#[derive(Debug, Clone)]
pub struct VersorStates {
    space: Space,
    side: ErrorSide,
    generators: Vec<Mat>,
    /// The maps of the generators as columns, and the inverse.
    maps: Mat,
    inverse: Mat,
    /// The matrix of `B ↦ [Gᵢ, B]` for each generator.
    structure: Vec<Mat>,
}
impl VersorStates {
    /// All versors that are exponentials of bivectors of a space, or products of them.
    pub fn new(space: &Space) -> Self {
        let n = space.dimensions();
        let mut c = vec![];
        for i in 0..n {
            for j in i + 1..n {
                let mut b = Mat::zeros(n, n);
                (b[(i, j)], b[(j, i)]) = (1.0, -1.0);
                c.push(b);
            }
        }
        Self::build(space, c).expect("the basis bivectors are closed under the commutator")
    }
    /// The versors of some generators. Their commutators must be combinations of them.
    pub fn from_generators(space: &Space, generators: &[Bivector]) -> Result<Self> {
        Self::build(space, generators.iter().map(|b| b.coefficients_matrix().clone()).collect())
    }
    pub(crate) fn build(space: &Space, generators: Vec<Mat>) -> Result<Self> {
        let (n, m, p) = (space.dimensions(), space.metric_matrix(), generators.len());
        // The product of two null vectors moves no vector. It can appear in a commutator, so the maps are compared.
        let maps = flattened(generators.iter().map(|b| b * m), n);
        let s = mat::singular_values(&maps);
        if s.iter().filter(|x| **x > s[0] * 1e-12).count() < p {
            return value_err("the generators must be independent");
        }
        let inverse = if p == 0 { Mat::zeros(0, n * n) } else { mat::pinv_default(&maps) };
        let mut states = Self { space: space.clone(), side: ErrorSide::Body, generators, maps, inverse, structure: vec![] };
        let c = &states.generators;
        let structure = c.iter().map(|a| states.read(&c.iter().map(|b| a * m * b - b * m * a).collect::<Vec<_>>(), 0.0)).collect::<Result<_>>()?;
        states.structure = structure;
        Ok(states)
    }
    pub fn space(&self) -> &Space {
        &self.space
    }
    /// The coefficient matrices of the generators.
    pub fn generators(&self) -> &[Mat] {
        &self.generators
    }
    fn combined(&self, d: impl Iterator<Item = f64>) -> Mat {
        let n = self.space.dimensions();
        self.generators.iter().zip(d).fold(Mat::zeros(n, n), |m, (c, x)| m + c * x)
    }
    /// The coordinates of bivectors, as columns.
    fn read(&self, bivectors: &[Mat], rounding: f64) -> Result<Mat> {
        let m = self.space.metric_matrix();
        let flat = flattened(bivectors.iter().map(|w| w * m), self.space.dimensions());
        let x = &self.inverse * &flat;
        if mat::max_abs(&(&self.maps * &x - &flat)) > 1e-8 * mat::max_abs(&flat) + rounding {
            return value_err("the bivector is not a combination of the generators");
        }
        Ok(x)
    }
    /// The coordinates of the logarithm. `size` is the size of the numbers in the factors of the versor.
    fn logarithm(&self, versor: &Similitude, size: f64) -> Result<Vector> {
        Ok(mat::col(&self.read(std::slice::from_ref(versor.get_logarithm_bivector()?.coefficients_matrix()), 1e-12 * size)?, 0))
    }
}
fn flattened(matrices: impl Iterator<Item = Mat>, n: usize) -> Mat {
    mat::column_stack(&matrices.map(|m| Vector::from_column_slice(m.as_slice())).collect::<Vec<_>>(), n * n)
}
impl VersorGroup for VersorStates {
    fn versors(&self) -> &VersorStates {
        self
    }
    fn with_error_side(&self, side: ErrorSide) -> Self {
        Self { side, ..self.clone() }
    }
}

/// `(exp(A) − 1) / A`
pub(super) fn phi(a: &Mat) -> Mat {
    let n = a.nrows();
    let mut m = Mat::zeros(2 * n, 2 * n);
    m.view_mut((0, 0), (n, n)).copy_from(a);
    m.view_mut((0, n), (n, n)).copy_from(&mat::eye(n));
    mat::expm(&m).view((0, n), (n, n)).into_owned()
}

impl<V: VersorGroup> StateSpace for V {
    type State = Similitude;
    type Tangent = SimilitudeTangent;
    fn dimension(&self) -> usize {
        self.versors().generators.len()
    }
    /// A product of many versors becomes a product of a few reflections again, so that a filter does not become slower with each step.
    fn check(&self, x: Similitude) -> Result<Similitude> {
        let space = &self.versors().space;
        if x.count() <= 6 * space.dimensions() { Ok(x) } else { space.similitude_from_isometry_matrix(&x.get_isometry_matrix(), 1.0) }
    }
    fn move_by(&self, x: &Similitude, change: &Vector) -> Result<Similitude> {
        let step = self.change_versor(change)?;
        if self.versors().side == ErrorSide::Body { x.compose(&step) } else { step.compose(x) }
    }
    fn difference(&self, x: &Similitude, y: &Similitude) -> Result<Vector> {
        let back = x.get_inverse()?;
        let g = self.versors();
        let product = if g.side == ErrorSide::Body { back.compose(y)? } else { y.compose(&back)? };
        // The rounding error of the product belongs to the size of its factors.
        g.logarithm(&product, mat::max_abs(&x.get_isometry_matrix()) * mat::max_abs(&y.get_isometry_matrix()))
    }
    fn with_rates(&self, x: &Similitude, rates: &Mat) -> Result<SimilitudeTangent> {
        let g = self.versors();
        let r = if g.side == ErrorSide::Body { self.adjoint_matrix(x)? * rates } else { rates.clone() };
        SimilitudeTangent::new(x, vec![0.0; r.ncols()], r.column_iter().map(|d| g.combined(d.iter().copied())).collect())
    }
    fn read_rates(&self, x: &SimilitudeTangent) -> Result<(Similitude, Mat)> {
        if x.scale_rates().iter().any(|s| *s != 0.0) {
            return value_err("the scaling factor of the versor changes");
        }
        let g = self.versors();
        let rates = g.read(x.bivector_rates(), 0.0)?;
        let rates = if g.side == ErrorSide::Body { self.adjoint_matrix(&x.value().get_inverse()?)? * rates } else { rates };
        Ok((x.value().clone(), rates))
    }
    fn move_derivative(&self, _: &Similitude, change: &Vector) -> Result<Mat> {
        let a = self.commutator_matrix(change);
        Ok(phi(&if self.versors().side == ErrorSide::Body { -a } else { a }))
    }
    fn start_derivative(&self, _: &Similitude, change: &Vector) -> Result<Mat> {
        let a = self.commutator_matrix(change);
        Ok(-mat::inv(&phi(&if self.versors().side == ErrorSide::Body { a } else { -a }))?)
    }
    fn on_side(&self, x: &Similitude, side: ErrorSide) -> Result<(Self, Mat)> {
        let matrix = if side == ErrorSide::World { self.adjoint_matrix(x)? } else { self.adjoint_matrix(&x.get_inverse()?)? };
        Ok((self.with_error_side(side), matrix))
    }
    fn side(&self) -> Option<ErrorSide> {
        Some(self.versors().side)
    }
}

/// The transformations of a group as versors of PGA or CGA.
///
/// A PGA space has the groups of translations, rotations about the origin and rigid motions. A conformal space has the similarities too. The
/// coordinates of a change are a velocity: first the vector a, then the entries (j, i) of Ω for the pairs i < j in the order (1,2), (1,3), …,
/// (2,3), …, and then λ for similarities. A point y moves with `a + Ω y + λ y`.
#[derive(Debug, Clone)]
pub struct MotorStates<G: MotionModel> {
    model: G,
    group: TransformationGroup,
    versors: VersorStates,
    fields: VelocityField,
}
impl<G: MotionModel> VersorGroup for MotorStates<G> {
    fn versors(&self) -> &VersorStates {
        &self.versors
    }
    fn with_error_side(&self, side: ErrorSide) -> Self {
        Self { versors: self.versors.with_error_side(side), ..self.clone() }
    }
}
impl<G: MotionModel> MotorStates<G> {
    pub fn new(model: &G, group: TransformationGroup) -> Result<Self> {
        if group == TransformationGroup::Conformal {
            return value_err("a filter needs translations, rotations, rigid motions or similarities");
        }
        if group == TransformationGroup::Similarity && !model.is_conformal() {
            return value_err("PGA versors are Euclidean motions. Use a conformal space for this group.");
        }
        let n = model.euclidean().dimensions();
        let fields = VelocityField::of_group(group, n);
        let still = model.motion(&crate::geometry::motions::EuclideanMotion::identity(n))?;
        let generators = model.with_velocity_field(&still, &fields)?.bivector_rates().to_vec();
        Ok(Self { model: model.clone(), group, versors: VersorStates::build(model.blade_space(), generators)?, fields })
    }
    /// The rigid motions.
    pub fn rigid(model: &G) -> Result<Self> {
        Self::new(model, TransformationGroup::Rigid)
    }
    pub fn model(&self) -> &G {
        &self.model
    }
    pub(super) fn fields(&self) -> &VelocityField {
        &self.fields
    }
    pub fn group(&self) -> TransformationGroup {
        self.group
    }
    /// The coordinates of a velocity. An error if the group does not have it.
    pub fn change(&self, velocity: &RigidVelocity) -> Result<Vector> {
        let (f, v) = (&self.fields, velocity);
        let d = Vector::from_fn(f.count(), |k, _| row(&f.linear, k).dot(&v.linear) + f.angular[k].dot(&v.angular) / 2.0 + f.scale[k] * v.scale);
        let c = self.velocity(&d);
        let near = |x: f64, y: f64| (x - y).abs() <= 1e-8 + 1e-5 * y.abs();
        let same = c.linear.iter().zip(v.linear.iter()).chain(c.angular.iter().zip(v.angular.iter())).all(|(x, y)| near(*x, *y)) && near(c.scale, v.scale);
        if same { Ok(d) } else { value_err("the group does not have this velocity") }
    }
    /// The coordinates of a velocity in three dimensions with the vector ω of the angular velocity.
    pub fn change_3d(&self, linear: [f64; 3], angular: [f64; 3]) -> Result<Vector> {
        if self.model.euclidean().dimensions() != 3 {
            return value_err("this quantity is defined in three dimensions only");
        }
        self.change(&RigidVelocity::new(Vector::from_row_slice(&linear), cross_matrix(&Vector::from_row_slice(&angular)), 0.0)?)
    }
    /// The velocity with these coordinates.
    pub fn velocity(&self, change: &Vector) -> RigidVelocity {
        let mut c = self.fields.combined(change);
        RigidVelocity { linear: row(&c.linear, 0), angular: c.angular.remove(0), scale: c.scale[0] }
    }
    /// Independent errors with one standard deviation for each part of the change: lengths, angles in radians, relative lengths.
    pub fn covariance(&self, linear: f64, angular: f64, scale: f64) -> Result<Covariance> {
        let f = &self.fields;
        let part = |x: bool, size: f64| if x { size } else { 0.0 };
        let deviations = (0..f.count()).map(|k| part(f.linear.row(k).amax() > 0.0, linear) + part(f.angular[k].amax() > 0.0, angular) + part(f.scale[k] != 0.0, scale));
        Covariance::from_deviations(&deviations.collect::<Vec<_>>())
    }
}

impl std::str::FromStr for ErrorSide {
    type Err = NugaError;
    fn from_str(s: &str) -> Result<Self> {
        match s {
            "body" => Ok(Self::Body),
            "world" => Ok(Self::World),
            _ => value_err("the side of an error is \"body\" or \"world\""),
        }
    }
}
