//! WASM bindings for Kalman filters (Rust module `nuga::filtering`, NuGApy `nuga.filtering`).
//!
//! Matrices cross as row-major arrays. An argument that is a covariance crosses as a `WNoise`: one variance for all numbers, a list of variances, or
//! a covariance. Lists of estimates come back as arrays of handles.
use js_sys::Function;
use nuga::calculus::spaces::{SimilitudeTangent, SubspaceTangent};
use nuga::error::value_err;
use nuga::filtering::{
    self, averaged_filter_report, circularity_coefficients, covariance_blade, covariance_distance, covariance_of_blade, ellipse::UncertainEllipse, frame_rotation,
    mirror_parts, observability, state_space_spectrum, symmetric_steady_state, wiener_filter, Covariance, ErrorSide, ExtendedPoseMeasurements, FilterStep, Frame,
    Gaussian, InertialFilter, IntoCovariance, KalmanFilter, LinearKalmanFilter, MotorMeasurements, MotorStates, Numbers, PolyphaseComponent, PolyphaseEstimate,
    PolyphaseModel, PolyphaseTracker, LikelihoodFilter, MappedNoise, NoiseEstimate, NoiseLearner, NoiseStructure, OutlierRule, RobustLoss, PoseSymmetry, RotatingFrameFilter, Round, RoundMeasurements, RoundStates, StateMeasurement, StateSpace, SteadyResponse,
    SteadyState, SubspaceMeasurements, SubspaceMotionStates, SubspaceStates, SymmetricKalmanFilter, UpdateGeometry, UpdateMode, VectorStates, VersorGroup, VersorStates,
};
use nuga::geometry::{CGaGeometricSpace, MotionModel, PGaGeometricSpace, RigidVelocity};
use nuga::rng::Rng;
use nuga::symmetry::Complex;
use nuga::{Mat, Similitude, Subspace, Vector};
use wasm_bindgen::prelude::*;

use crate::calculus::{call, returned};
use crate::symmetry::{complex_out, WModeDecomposition, WSymmetryGroup};
use crate::{je, mat, rows, sq, vecn, JsResult, WBivector, WCga, WComplexArray, WPga, WScalarJet, WSimilitude, WSimilitudeTangent, WSpace, WSubspace, WSubspaceTangent};

fn list(v: &Vector) -> Vec<f64> {
    v.as_slice().to_vec()
}
/// N packed points as the columns of a matrix.
fn columns(data: &[f64], n: usize) -> JsResult<Mat> {
    if n == 0 || data.len() % n != 0 {
        return Err(JsError::new(&format!("ValueError: expected {n} numbers for each object")));
    }
    Ok(Mat::from_column_slice(n, data.len() / n, data))
}
fn parse<T: std::str::FromStr<Err = nuga::NugaError>>(text: &str) -> JsResult<T> {
    text.parse().map_err(je)
}
fn mode_of(text: &str) -> JsResult<UpdateMode> {
    match text.strip_prefix("quadrature-").and_then(|n| n.parse().ok()) {
        Some(n) => Ok(UpdateMode::Quadrature(n)),
        None => parse(text),
    }
}
// ------------------------------------------------------------------------------------------------------------ covariances
/// A covariance, stored as a square root, and directions about which nothing is known.
#[wasm_bindgen]
#[derive(Clone)]
pub struct WCovariance {
    pub(crate) inner: Covariance,
}
fn cov(p: &Covariance) -> WCovariance {
    WCovariance { inner: p.clone() }
}
#[wasm_bindgen]
impl WCovariance {
    pub fn copy(&self) -> WCovariance {
        WCovariance { inner: self.inner.clone() }
    }
    #[wasm_bindgen(js_name = fromMatrix)]
    pub fn from_matrix(p: &[f64], n: usize) -> JsResult<WCovariance> {
        Ok(WCovariance { inner: Covariance::from_matrix(&sq(p, n)?).map_err(je)? })
    }
    #[wasm_bindgen(js_name = fromRoot)]
    pub fn from_root(root: &[f64], n: usize, k: usize) -> JsResult<WCovariance> {
        Ok(WCovariance { inner: Covariance::from_root(mat(root, n, k)?).map_err(je)? })
    }
    #[wasm_bindgen(js_name = fromDeviations)]
    pub fn from_deviations(deviations: &[f64]) -> JsResult<WCovariance> {
        Ok(WCovariance { inner: Covariance::from_deviations(deviations).map_err(je)? })
    }
    pub fn zero(n: usize) -> WCovariance {
        WCovariance { inner: Covariance::zero(n) }
    }
    /// Nothing is known.
    pub fn unknown(n: usize) -> WCovariance {
        WCovariance { inner: Covariance::unknown_all(n) }
    }
    /// Nothing is known in the directions of the columns, and the rest is exact.
    #[wasm_bindgen(js_name = unknownIn)]
    pub fn unknown_in(directions: &[f64], n: usize, k: usize) -> JsResult<WCovariance> {
        Ok(WCovariance { inner: Covariance::unknown_in(&mat(directions, n, k)?) })
    }
    #[wasm_bindgen(getter)]
    pub fn dimension(&self) -> usize {
        self.inner.dimension()
    }
    #[wasm_bindgen(js_name = isFinite)]
    pub fn is_finite(&self) -> bool {
        self.inner.is_finite()
    }
    pub fn matrix(&self) -> JsResult<Vec<f64>> {
        Ok(rows(&self.inner.matrix().map_err(je)?))
    }
    pub fn root(&self) -> Vec<f64> {
        rows(self.inner.root())
    }
    #[wasm_bindgen(js_name = unknownDirections)]
    pub fn unknown_directions(&self) -> Vec<f64> {
        rows(self.inner.unknown())
    }
    pub fn deviations(&self) -> Vec<f64> {
        list(&self.inner.deviations())
    }
    pub fn plus(&self, o: &WCovariance) -> WCovariance {
        WCovariance { inner: self.inner.plus(&o.inner) }
    }
    pub fn map(&self, f: &[f64], r: usize) -> JsResult<WCovariance> {
        Ok(WCovariance { inner: self.inner.map(&mat(f, r, self.inner.dimension())?) })
    }
    pub fn block(&self, indices: &[usize]) -> WCovariance {
        WCovariance { inner: self.inner.block(indices) }
    }
    #[wasm_bindgen(js_name = normalizedSquare)]
    pub fn normalized_square(&self, error: &[f64]) -> f64 {
        self.inner.normalized_square(&vecn(error))
    }
    /// The covariance as a Lagrangian blade.
    #[wasm_bindgen(js_name = toBlade)]
    pub fn to_blade(&self) -> JsResult<WSubspace> {
        Ok(WSubspace { inner: covariance_blade(&self.inner).map_err(je)? })
    }
    #[wasm_bindgen(js_name = fromBlade)]
    pub fn from_blade(blade: &WSubspace) -> JsResult<WCovariance> {
        Ok(WCovariance { inner: covariance_of_blade(&blade.inner).map_err(je)? })
    }
    /// The Riemannian distance of two covariances.
    pub fn distance(&self, o: &WCovariance) -> JsResult<f64> {
        covariance_distance(&self.inner, &o.inner).map_err(je)
    }
    /// The coefficients of Takagi's factorisation for a covariance of (Re z, Im z): zero for a proper signal.
    #[wasm_bindgen(js_name = circularityCoefficients)]
    pub fn circularity(&self) -> JsResult<Vec<f64>> {
        circularity_coefficients(&self.inner).map_err(je)
    }
    /// The blocks one after the other, for independent quantities.
    pub fn join(parts: Vec<WCovariance>) -> WCovariance {
        WCovariance { inner: Covariance::join(&parts.iter().map(|p| &p.inner).collect::<Vec<_>>()) }
    }
}

/// An argument that is a covariance.
#[wasm_bindgen]
#[derive(Clone)]
pub struct WNoise(Noise);
#[derive(Clone)]
enum Noise {
    Same(f64),
    Variances(Vec<f64>),
    Any(Covariance),
    Estimate(NoiseEstimate),
    Mapped(MappedNoise),
}
#[wasm_bindgen]
impl WNoise {
    pub fn same(variance: f64) -> WNoise {
        WNoise(Noise::Same(variance))
    }
    pub fn variances(variances: Vec<f64>) -> WNoise {
        WNoise(Noise::Variances(variances))
    }
    pub fn any(p: &WCovariance) -> WNoise {
        WNoise(Noise::Any(p.inner.clone()))
    }
    /// The noise that a filter estimates.
    pub fn estimate(e: &WNoiseEstimate) -> WNoise {
        WNoise(Noise::Estimate(e.inner.clone()))
    }
    /// The noise `G w` for an estimated noise w.
    pub fn mapped(e: &WNoiseEstimate, matrix: &[f64], rows: usize) -> JsResult<WNoise> {
        Ok(WNoise(Noise::Mapped(e.inner.through(&mat(matrix, rows, e.inner.dimension())?).map_err(je)?)))
    }
    /// The covariance for n numbers.
    pub fn sized(&self, n: usize) -> JsResult<WCovariance> {
        Ok(WCovariance { inner: self.into_covariance(n).map_err(je)? })
    }
}
impl IntoCovariance for &WNoise {
    fn into_covariance(self, n: usize) -> nuga::Result<Covariance> {
        match &self.0 {
            Noise::Same(v) => v.into_covariance(n),
            Noise::Variances(v) => v.as_slice().into_covariance(n),
            Noise::Any(p) => p.into_covariance(n),
            Noise::Estimate(e) => e.into_covariance(n),
            Noise::Mapped(e) => e.into_covariance(n),
        }
    }
    fn object_dimension(&self) -> Option<usize> {
        if let Noise::Estimate(e) = &self.0 { Some(e.dimension()) } else { None }
    }
}

/// A noise covariance that a filter estimates.
#[wasm_bindgen]
#[derive(Clone)]
pub struct WNoiseEstimate {
    inner: NoiseEstimate,
}
#[wasm_bindgen]
impl WNoiseEstimate {
    /// `structure` is `full`, `diagonal` or `scale`. A group replaces it.
    #[wasm_bindgen(constructor)]
    pub fn new(dimension: usize, start: &WNoise, structure: &str, group: Option<WSymmetryGroup>, confidence: f64, memory: Option<f64>) -> JsResult<WNoiseEstimate> {
        let structure = match (&group, structure) {
            (Some(g), _) => NoiseStructure::Symmetric(&*g.inner),
            (None, "full") => NoiseStructure::Full,
            (None, "diagonal") => NoiseStructure::Diagonal,
            (None, "scale") => NoiseStructure::Scale,
            _ => return Err(JsError::new("ValueError: the structure must be full, diagonal, scale or a group")),
        };
        let mut e = NoiseEstimate::with_structure(dimension, start, structure).and_then(|e| e.with_confidence(confidence)).map_err(je)?;
        if let Some(m) = memory {
            e = e.with_memory(m).map_err(je)?;
        }
        Ok(WNoiseEstimate { inner: e })
    }
    /// Another handle of the same estimate.
    pub fn same(&self) -> WNoiseEstimate {
        self.clone()
    }
    #[wasm_bindgen(getter)]
    pub fn dimension(&self) -> usize {
        self.inner.dimension()
    }
    pub fn matrix(&self) -> Vec<f64> {
        rows(&self.inner.matrix())
    }
    #[wasm_bindgen(js_name = varianceDeviations)]
    pub fn variance_deviations(&self) -> JsResult<Vec<f64>> {
        Ok(list(&self.inner.variance_deviations().map_err(je)?))
    }
    #[wasm_bindgen(getter, js_name = isFixed)]
    pub fn is_fixed(&self) -> bool {
        self.inner.is_fixed()
    }
    #[wasm_bindgen(js_name = setFixed)]
    pub fn set_fixed(&self, is_fixed: bool) {
        self.inner.set_fixed(is_fixed);
    }
}
/// The place where a filter leaves what `fitNoise` needs.
#[wasm_bindgen]
#[derive(Clone, Default)]
pub struct WFitReport {
    inner: std::rc::Rc<std::cell::RefCell<Option<Told>>>,
}
struct Told {
    log_likelihood: f64,
    learner: Option<NoiseLearner>,
    /// The number of the run.
    run: usize,
}
impl LikelihoodFilter for Told {
    fn log_likelihood(&self) -> f64 {
        self.log_likelihood
    }
    fn noise_learner(&self) -> Option<&NoiseLearner> {
        self.learner.as_ref()
    }
}
impl WFitReport {
    fn put(&self, f: &impl LikelihoodFilter) {
        *self.inner.borrow_mut() = Some(Told { log_likelihood: f.log_likelihood(), learner: f.noise_learner().cloned(), run: 0 });
    }
}
/// `run` gets a report, runs a filter, and lets it `tell` the report. The result is `[log-likelihood, number of the best run, iterations, is converged]`.
#[wasm_bindgen(js_name = fitNoise)]
pub fn fit_noise(run: &Function, estimates: Vec<WNoiseEstimate>, max_iterations: usize, tolerance: f64) -> JsResult<Vec<f64>> {
    let mut count = 0;
    let once = || {
        let report = WFitReport::default();
        call(run, report.clone())?;
        let mut told = report.inner.take().map_or_else(|| value_err("the function must return a filter"), Ok)?;
        told.run = count;
        count += 1;
        Ok(told)
    };
    let estimates: Vec<&NoiseEstimate> = estimates.iter().map(|e| &e.inner).collect();
    let fit = filtering::fit_noise_with(once, &estimates, max_iterations, tolerance).map_err(je)?;
    Ok(vec![fit.log_likelihood, fit.filter.run as f64, fit.iterations as f64, fit.is_converged as u8 as f64])
}
macro_rules! tells {
    ($($name:ident),*) => {$(
        #[wasm_bindgen]
        impl $name {
            pub fn tell(&self, report: &WFitReport) {
                report.put(&self.inner);
            }
        }
    )*};
}
tells!(WLinearKalmanFilter, WKalmanFilter, WPolyphaseTracker, WInertialFilter, WSubspaceMotionFilter, WRoundFilter);

/// What to do with wrong measurements: `[probability]` for an outlier test, `[1, threshold, group size]` for Huber's loss, or
/// `[2, degrees of freedom, group size]` for Student's t distribution. A threshold or size of 0 stands for the default.
fn rule_of(rule: Option<Vec<f64>>) -> JsResult<OutlierRule> {
    let Some(rule) = rule else { return Ok(OutlierRule::Keep) };
    let loss = match rule[..] {
        [gate] => return Ok(gate.into()),
        [1.0, 0.0, _] => RobustLoss::huber(),
        [1.0, k, _] => RobustLoss::huber_at(k).map_err(je)?,
        [2.0, v, _] => RobustLoss::student_t(v).map_err(je)?,
        _ => return Err(JsError::new("ValueError: unknown rule for wrong measurements")),
    };
    Ok(if rule[2] > 0.0 { loss.for_each(rule[2] as usize) } else { loss.into() })
}
/// `[weight, cost, log density]` of a group of numbers with a squared distance.
#[wasm_bindgen(js_name = robustLoss)]
pub fn robust_loss(rule: Vec<f64>, square: f64, size: usize) -> JsResult<Vec<f64>> {
    let OutlierRule::Robust(loss, _) = rule_of(Some(rule))? else { return Err(JsError::new("ValueError: expected a robust loss")) };
    Ok(vec![loss.weight(square, size), loss.cost(square, size), loss.log_density(square, size)])
}

/// The result of an update.
#[wasm_bindgen]
pub struct WUpdateResult {
    inner: filtering::UpdateResult,
}
#[wasm_bindgen]
impl WUpdateResult {
    pub fn innovation(&self) -> Vec<f64> {
        list(&self.inner.innovation)
    }
    #[wasm_bindgen(js_name = normalizedInnovation)]
    pub fn normalized_innovation(&self) -> Vec<f64> {
        list(&self.inner.normalized_innovation)
    }
    #[wasm_bindgen(js_name = normalizedInnovationSquared)]
    pub fn squared(&self) -> f64 {
        self.inner.normalized_innovation_squared()
    }
    #[wasm_bindgen(getter, js_name = logLikelihood)]
    pub fn log_likelihood(&self) -> f64 {
        self.inner.log_likelihood
    }
    #[wasm_bindgen(getter, js_name = isAccepted)]
    pub fn is_accepted(&self) -> bool {
        self.inner.is_accepted
    }
    #[wasm_bindgen(getter, js_name = isConverged)]
    pub fn is_converged(&self) -> bool {
        self.inner.is_converged
    }
    /// With a robust loss, the weight of each group.
    pub fn weights(&self) -> Option<Vec<f64>> {
        self.inner.weights.clone()
    }
}
fn updated(r: nuga::Result<filtering::UpdateResult>) -> JsResult<WUpdateResult> {
    Ok(WUpdateResult { inner: r.map_err(je)? })
}

// ------------------------------------------------------------------------------------------------- states of several kinds
#[derive(Clone)]
enum AnyStates {
    Vectors(VectorStates),
    Versors(VersorStates),
    Subspaces(SubspaceStates),
    Product(Vec<AnyStates>),
}
#[derive(Clone)]
enum AnyState {
    Vector(Vector),
    Versor(Similitude),
    Subspace(Subspace),
    Product(Vec<AnyState>),
}
#[derive(Clone)]
enum AnyTangent {
    Numbers(Numbers),
    Versor(SimilitudeTangent),
    Subspace(SubspaceTangent),
    Product(Vec<AnyTangent>),
}
use AnyStates as S;
fn wrong<T>() -> nuga::Result<T> {
    value_err("the state does not belong to these states")
}
impl AnyStates {
    fn offsets(parts: &[AnyStates]) -> Vec<(usize, usize)> {
        let mut at = 0;
        parts.iter().map(|p| (at, { at += p.dimension(); at })).collect()
    }
    fn each<X, T>(parts: &[AnyStates], x: &[X], f: impl Fn(&AnyStates, &X, (usize, usize)) -> nuga::Result<T>) -> nuga::Result<Vec<T>> {
        if parts.len() != x.len() {
            return wrong();
        }
        parts.iter().zip(x).zip(Self::offsets(parts)).map(|((p, x), r)| f(p, x, r)).collect()
    }
    fn blocks(&self, m: Vec<Mat>) -> Mat {
        let n = self.dimension();
        let (mut out, mut at) = (Mat::zeros(n, n), 0);
        for b in m {
            out.view_mut((at, at), b.shape()).copy_from(&b);
            at += b.nrows();
        }
        out
    }
}
fn part(d: &Vector, (a, b): (usize, usize)) -> Vector {
    d.rows(a, b - a).into_owned()
}
macro_rules! by_kind {
    ($self:ident, $x:ident, $s:ident, $v:ident => $e:expr, $wrap:expr, ($parts:ident, $xs:ident) => $p:expr) => {
        match ($self, $x) {
            (S::Vectors($s), AnyState::Vector($v)) => Ok($wrap(0, $e?)),
            (S::Versors($s), AnyState::Versor($v)) => Ok($wrap(1, $e?)),
            (S::Subspaces($s), AnyState::Subspace($v)) => Ok($wrap(2, $e?)),
            (S::Product($parts), AnyState::Product($xs)) => $p,
            _ => wrong(),
        }
    };
}
fn same<T>(_: i32, x: T) -> T {
    x
}
impl StateSpace for AnyStates {
    type State = AnyState;
    type Tangent = AnyTangent;
    fn dimension(&self) -> usize {
        match self {
            S::Vectors(s) => s.dimension(),
            S::Versors(s) => s.dimension(),
            S::Subspaces(s) => s.dimension(),
            S::Product(p) => p.iter().map(|s| s.dimension()).sum(),
        }
    }
    fn check(&self, x: AnyState) -> nuga::Result<AnyState> {
        Ok(match (self, x) {
            (S::Vectors(s), AnyState::Vector(x)) => AnyState::Vector(s.check(x)?),
            (S::Versors(s), AnyState::Versor(x)) => AnyState::Versor(s.check(x)?),
            (S::Subspaces(s), AnyState::Subspace(x)) => AnyState::Subspace(s.check(x)?),
            (S::Product(p), AnyState::Product(x)) => AnyState::Product(Self::each(p, &x, |s, x, _| s.check(x.clone()))?),
            _ => return wrong(),
        })
    }
    fn move_by(&self, x: &AnyState, d: &Vector) -> nuga::Result<AnyState> {
        Ok(match (self, x) {
            (S::Vectors(s), AnyState::Vector(x)) => AnyState::Vector(s.move_by(x, d)?),
            (S::Versors(s), AnyState::Versor(x)) => AnyState::Versor(s.move_by(x, d)?),
            (S::Subspaces(s), AnyState::Subspace(x)) => AnyState::Subspace(s.move_by(x, d)?),
            (S::Product(p), AnyState::Product(x)) => AnyState::Product(Self::each(p, x, |s, x, r| s.move_by(x, &part(d, r)))?),
            _ => return wrong(),
        })
    }
    fn difference(&self, x: &AnyState, y: &AnyState) -> nuga::Result<Vector> {
        match (self, x, y) {
            (S::Vectors(s), AnyState::Vector(x), AnyState::Vector(y)) => s.difference(x, y),
            (S::Versors(s), AnyState::Versor(x), AnyState::Versor(y)) => s.difference(x, y),
            (S::Subspaces(s), AnyState::Subspace(x), AnyState::Subspace(y)) => s.difference(x, y),
            (S::Product(p), AnyState::Product(x), AnyState::Product(y)) if x.len() == y.len() => {
                let pairs: Vec<_> = x.iter().zip(y).collect();
                let d = Self::each(p, &pairs, |s, (x, y), _| s.difference(x, y))?;
                Ok(Vector::from_vec(d.iter().flat_map(|v| v.iter().copied()).collect()))
            }
            _ => wrong(),
        }
    }
    fn with_rates(&self, x: &AnyState, m: &Mat) -> nuga::Result<AnyTangent> {
        Ok(match (self, x) {
            (S::Vectors(s), AnyState::Vector(x)) => AnyTangent::Numbers(s.with_rates(x, m)?),
            (S::Versors(s), AnyState::Versor(x)) => AnyTangent::Versor(s.with_rates(x, m)?),
            (S::Subspaces(s), AnyState::Subspace(x)) => AnyTangent::Subspace(s.with_rates(x, m)?),
            (S::Product(p), AnyState::Product(x)) => AnyTangent::Product(Self::each(p, x, |s, x, (a, b)| s.with_rates(x, &m.rows(a, b - a).into_owned()))?),
            _ => return wrong(),
        })
    }
    fn read_rates(&self, x: &AnyTangent) -> nuga::Result<(AnyState, Mat)> {
        Ok(match (self, x) {
            (S::Vectors(s), AnyTangent::Numbers(x)) => { let (x, m) = s.read_rates(x)?; (AnyState::Vector(x), m) }
            (S::Versors(s), AnyTangent::Versor(x)) => { let (x, m) = s.read_rates(x)?; (AnyState::Versor(x), m) }
            (S::Subspaces(s), AnyTangent::Subspace(x)) => { let (x, m) = s.read_rates(x)?; (AnyState::Subspace(x), m) }
            (S::Product(p), AnyTangent::Product(x)) => {
                let (x, m): (Vec<_>, Vec<_>) = Self::each(p, x, |s, x, _| s.read_rates(x))?.into_iter().unzip();
                let count = m.first().map_or(0, |m| m.ncols());
                if m.iter().any(|m| m.ncols() != count) {
                    return value_err("the states have rates for different numbers of directions");
                }
                (AnyState::Product(x), nuga::mat::vstack(&m.iter().collect::<Vec<_>>(), count))
            }
            _ => return wrong(),
        })
    }
    fn move_derivative(&self, x: &AnyState, d: &Vector) -> nuga::Result<Mat> {
        by_kind!(self, x, s, v => s.move_derivative(v, d), same, (p, x) => Ok(self.blocks(Self::each(p, x, |s, x, r| s.move_derivative(x, &part(d, r)))?)))
    }
    fn move_derivative_at(&self, x: &AnyState, d: &Vector, end: &AnyState) -> nuga::Result<Mat> {
        match (self, x, end) {
            (S::Subspaces(s), AnyState::Subspace(x), AnyState::Subspace(end)) => s.move_derivative_at(x, d, end),
            (S::Product(p), AnyState::Product(x), AnyState::Product(end)) if x.len() == end.len() => {
                let pairs: Vec<_> = x.iter().zip(end).collect();
                Ok(self.blocks(Self::each(p, &pairs, |s, (x, end), r| s.move_derivative_at(x, &part(d, r), end))?))
            }
            _ => self.move_derivative(x, d),
        }
    }
    fn start_derivative(&self, x: &AnyState, d: &Vector) -> nuga::Result<Mat> {
        by_kind!(self, x, s, v => s.start_derivative(v, d), same, (p, x) => Ok(self.blocks(Self::each(p, x, |s, x, r| s.start_derivative(x, &part(d, r)))?)))
    }
    fn is_flat(&self) -> bool {
        match self {
            S::Vectors(_) => true,
            S::Product(p) => p.iter().all(|s| s.is_flat()),
            _ => false,
        }
    }
    fn on_side(&self, x: &AnyState, side: ErrorSide) -> nuga::Result<(Self, Mat)> {
        match (self, x) {
            (S::Versors(s), AnyState::Versor(x)) => s.on_side(x, side).map(|(s, m)| (S::Versors(s), m)),
            _ => value_err("this operation needs an uncertain versor"),
        }
    }
    fn side(&self) -> Option<ErrorSide> {
        if let S::Versors(s) = self { s.side() } else { None }
    }
}

/// The states that a filter can estimate: vectors, versors, subspaces, or several of them together.
#[wasm_bindgen]
#[derive(Clone)]
pub struct WStates {
    inner: AnyStates,
}
#[wasm_bindgen]
impl WStates {
    pub fn vectors(n: usize) -> WStates {
        WStates { inner: S::Vectors(VectorStates::new(n)) }
    }
    /// The versors that are products of exponentials of some bivectors, or of all.
    pub fn versors(space: &WSpace, generators: Vec<WBivector>, world: bool) -> JsResult<WStates> {
        let s = if generators.is_empty() {
            VersorStates::new(&space.inner)
        } else {
            VersorStates::from_generators(&space.inner, &generators.into_iter().map(|b| b.inner).collect::<Vec<_>>()).map_err(je)?
        };
        Ok(WStates { inner: S::Versors(if world { s.with_error_side(ErrorSide::World) } else { s }) })
    }
    pub fn subspaces(space: &WSpace, dimension: usize) -> JsResult<WStates> {
        Ok(WStates { inner: S::Subspaces(SubspaceStates::new(&space.inner, dimension).map_err(je)?) })
    }
    pub fn product(parts: Vec<WStates>) -> WStates {
        WStates { inner: S::Product(parts.into_iter().map(|p| p.inner).collect()) }
    }
    pub fn copy(&self) -> WStates {
        self.clone()
    }
    #[wasm_bindgen(getter)]
    pub fn dimension(&self) -> usize {
        self.inner.dimension()
    }
    #[wasm_bindgen(js_name = moveBy)]
    pub fn move_by(&self, x: &WState, change: &[f64]) -> JsResult<WState> {
        Ok(WState { inner: self.inner.move_by(&x.inner, &vecn(change)).map_err(je)? })
    }
    pub fn difference(&self, x: &WState, y: &WState) -> JsResult<Vec<f64>> {
        Ok(list(&self.inner.difference(&x.inner, &y.inner).map_err(je)?))
    }
    #[wasm_bindgen(js_name = moveDerivative)]
    pub fn move_derivative(&self, x: &WState, change: &[f64]) -> JsResult<Vec<f64>> {
        Ok(rows(&self.inner.move_derivative(&x.inner, &vecn(change)).map_err(je)?))
    }
}
/// One state.
#[wasm_bindgen]
#[derive(Clone)]
pub struct WState {
    inner: AnyState,
}
#[wasm_bindgen]
impl WState {
    pub fn vector(x: &[f64]) -> WState {
        WState { inner: AnyState::Vector(vecn(x)) }
    }
    pub fn versor(x: &WSimilitude) -> WState {
        WState { inner: AnyState::Versor(x.inner.clone()) }
    }
    pub fn subspace(x: &WSubspace) -> WState {
        WState { inner: AnyState::Subspace(x.inner.clone()) }
    }
    pub fn product(parts: Vec<WState>) -> WState {
        WState { inner: AnyState::Product(parts.into_iter().map(|p| p.inner).collect()) }
    }
    /// `vector`, `versor`, `subspace` or `product`.
    #[wasm_bindgen(getter)]
    pub fn kind(&self) -> String {
        match &self.inner {
            AnyState::Vector(_) => "vector",
            AnyState::Versor(_) => "versor",
            AnyState::Subspace(_) => "subspace",
            AnyState::Product(_) => "product",
        }
        .to_string()
    }
    #[wasm_bindgen(js_name = toVector)]
    pub fn to_vector(&self) -> Option<Vec<f64>> {
        if let AnyState::Vector(x) = &self.inner { Some(list(x)) } else { None }
    }
    #[wasm_bindgen(js_name = toVersor)]
    pub fn to_versor(&self) -> Option<WSimilitude> {
        if let AnyState::Versor(x) = &self.inner { Some(WSimilitude { inner: x.clone() }) } else { None }
    }
    #[wasm_bindgen(js_name = toSubspace)]
    pub fn to_subspace(&self) -> Option<WSubspace> {
        if let AnyState::Subspace(x) = &self.inner { Some(WSubspace { inner: x.clone() }) } else { None }
    }
    pub fn parts(&self) -> Vec<WState> {
        if let AnyState::Product(x) = &self.inner { x.iter().map(|x| WState { inner: x.clone() }).collect() } else { vec![] }
    }
}
/// A state with its rates, as a function of a filter gets and returns it.
#[wasm_bindgen]
#[derive(Clone)]
pub struct WStateTangent {
    inner: AnyTangent,
}
#[wasm_bindgen]
impl WStateTangent {
    pub fn numbers(jets: Vec<WScalarJet>) -> WStateTangent {
        WStateTangent { inner: AnyTangent::Numbers(Numbers::from_jets(&jets.into_iter().map(|j| j.inner).collect::<Vec<_>>())) }
    }
    pub fn versor(x: &WSimilitudeTangent) -> WStateTangent {
        WStateTangent { inner: AnyTangent::Versor(x.inner.clone()) }
    }
    pub fn subspace(x: &WSubspaceTangent) -> WStateTangent {
        WStateTangent { inner: AnyTangent::Subspace(x.inner.clone()) }
    }
    pub fn product(parts: Vec<WStateTangent>) -> WStateTangent {
        WStateTangent { inner: AnyTangent::Product(parts.into_iter().map(|p| p.inner).collect()) }
    }
    #[wasm_bindgen(getter)]
    pub fn kind(&self) -> String {
        match &self.inner {
            AnyTangent::Numbers(_) => "vector",
            AnyTangent::Versor(_) => "versor",
            AnyTangent::Subspace(_) => "subspace",
            AnyTangent::Product(_) => "product",
        }
        .to_string()
    }
    /// The number of directions.
    #[wasm_bindgen(getter)]
    pub fn count(&self) -> usize {
        match &self.inner {
            AnyTangent::Numbers(x) => x.count(),
            AnyTangent::Versor(x) => x.count(),
            AnyTangent::Subspace(x) => x.count(),
            AnyTangent::Product(x) => x.first().map_or(0, |x| WStateTangent { inner: x.clone() }.count()),
        }
    }
    #[wasm_bindgen(js_name = toNumbers)]
    pub fn to_numbers(&self) -> Vec<WScalarJet> {
        if let AnyTangent::Numbers(x) = &self.inner { x.jets().into_iter().map(|inner| WScalarJet { inner }).collect() } else { vec![] }
    }
    #[wasm_bindgen(js_name = toVersor)]
    pub fn to_versor(&self) -> Option<WSimilitudeTangent> {
        if let AnyTangent::Versor(x) = &self.inner { Some(WSimilitudeTangent { inner: x.clone() }) } else { None }
    }
    #[wasm_bindgen(js_name = toSubspace)]
    pub fn to_subspace(&self) -> Option<WSubspaceTangent> {
        if let AnyTangent::Subspace(x) = &self.inner { Some(WSubspaceTangent { inner: x.clone() }) } else { None }
    }
    pub fn parts(&self) -> Vec<WStateTangent> {
        if let AnyTangent::Product(x) = &self.inner { x.iter().map(|x| WStateTangent { inner: x.clone() }).collect() } else { vec![] }
    }
}
/// The next state, its derivative and the noise, as a function for `predictWith` returns them.
#[wasm_bindgen]
pub struct WPrediction {
    state: AnyState,
    matrix: Vec<f64>,
    noise: WNoise,
}
#[wasm_bindgen]
impl WPrediction {
    #[wasm_bindgen(constructor)]
    pub fn new(state: &WState, matrix: Vec<f64>, noise: &WNoise) -> WPrediction {
        WPrediction { state: state.inner.clone(), matrix, noise: noise.clone() }
    }
}

/// A state with a covariance.
#[wasm_bindgen]
#[derive(Clone)]
pub struct WGaussian {
    inner: Gaussian<AnyStates>,
}
impl WGaussian {
    pub(crate) fn of_subspace(g: &Gaussian<SubspaceStates>) -> JsResult<WGaussian> {
        let states = S::Subspaces(g.states().clone());
        Ok(WGaussian { inner: Gaussian::new(states, AnyState::Subspace(g.mean().clone()), g.covariance()).map_err(je)? })
    }
}
#[wasm_bindgen]
impl WGaussian {
    #[wasm_bindgen(constructor)]
    pub fn new(states: &WStates, mean: &WState, covariance: &WNoise) -> JsResult<WGaussian> {
        Ok(WGaussian { inner: Gaussian::new(states.inner.clone(), mean.inner.clone(), covariance).map_err(je)? })
    }
    pub fn states(&self) -> WStates {
        WStates { inner: self.inner.states().clone() }
    }
    pub fn mean(&self) -> WState {
        WState { inner: self.inner.mean().clone() }
    }
    pub fn covariance(&self) -> WCovariance {
        cov(self.inner.covariance())
    }
    #[wasm_bindgen(js_name = normalizedErrorSquared)]
    pub fn normalized_error_squared(&self, x: &WState) -> JsResult<f64> {
        self.inner.normalized_error_squared(&x.inner).map_err(je)
    }
    pub fn sample(&self, seed: u32, count: usize) -> JsResult<Vec<WState>> {
        Ok(self.inner.sample(&mut Rng::new(seed as u64), count).map_err(je)?.into_iter().map(|inner| WState { inner }).collect())
    }
    /// The image under a function of tangents.
    pub fn map(&self, to: &WStates, f: &Function, noise: &WNoise) -> JsResult<WGaussian> {
        Ok(WGaussian { inner: self.inner.map(&to.inner, state_function(f), noise).map_err(je)? })
    }
    #[wasm_bindgen(js_name = mapUnscented)]
    pub fn map_unscented(&self, to: &WStates, f: &Function, noise: &WNoise) -> JsResult<WGaussian> {
        Ok(WGaussian { inner: self.inner.map_unscented(&to.inner, state_function(f), noise, 0.0).map_err(je)? })
    }
    #[wasm_bindgen(js_name = mapQuadrature)]
    pub fn map_quadrature(&self, to: &WStates, f: &Function, noise: &WNoise, order: usize) -> JsResult<WGaussian> {
        Ok(WGaussian { inner: self.inner.map_quadrature(&to.inner, state_function(f), noise, order).map_err(je)? })
    }
}
fn state_function(f: &Function) -> impl Fn(&AnyTangent) -> nuga::Result<AnyTangent> + 'static {
    let f = f.clone();
    move |x| Ok(returned::<WStateTangent>(call(&f, WStateTangent { inner: x.clone() })?, "a state")?.inner)
}

/// The Kalman filter for vectors, versors, subspaces and combinations of them.
#[wasm_bindgen]
pub struct WKalmanFilter {
    inner: KalmanFilter<AnyStates>,
}
#[wasm_bindgen]
impl WKalmanFilter {
    #[wasm_bindgen(constructor)]
    pub fn new(start: &WGaussian, mode: &str, outliers: Option<Vec<f64>>, history: bool) -> JsResult<WKalmanFilter> {
        Ok(WKalmanFilter { inner: set_up(start.inner.clone(), mode, outliers, history)? })
    }
    pub fn estimate(&self) -> WGaussian {
        WGaussian { inner: self.inner.estimate().clone() }
    }
    #[wasm_bindgen(getter, js_name = logLikelihood)]
    pub fn log_likelihood(&self) -> f64 {
        self.inner.log_likelihood()
    }
    pub fn predict(&mut self, f: &Function, noise: &WNoise) -> JsResult<()> {
        self.inner.predict(state_function(f), noise).map_err(je)
    }
    #[wasm_bindgen(js_name = predictUnscented)]
    pub fn predict_unscented(&mut self, f: &Function, noise: &WNoise) -> JsResult<()> {
        self.inner.predict_unscented(state_function(f), noise).map_err(je)
    }
    /// A step with a known derivative: the function gets a `WState` and returns a `WPrediction`.
    #[wasm_bindgen(js_name = predictWith)]
    pub fn predict_with(&mut self, f: &Function) -> JsResult<()> {
        let (f, n) = (f.clone(), self.inner.estimate().dimension());
        let g = move |x: &AnyState| {
            let p: WPrediction = returned(call(&f, WState { inner: x.clone() })?, "the next state, a matrix and a noise")?;
            if p.matrix.len() != n * n {
                return value_err("the derivative must be a square matrix with one row for each coordinate");
            }
            Ok((p.state, Mat::from_row_slice(n, n, &p.matrix), (&p.noise).into_covariance(n)?))
        };
        self.inner.predict_with(g).map_err(je)
    }
    /// Measured numbers. NaN means that a number is missing.
    #[wasm_bindgen(js_name = updateNumbers)]
    pub fn update_numbers(&mut self, f: &Function, value: &[f64], noise: &WNoise, side: Option<String>, mode: &str, outliers: Option<Vec<f64>>) -> JsResult<WUpdateResult> {
        let g = state_function(f);
        let h = move |x: &AnyTangent| match g(x)? {
            AnyTangent::Numbers(x) => Ok(x),
            _ => value_err("the function must return numbers"),
        };
        let m = StateMeasurement::numbers(h, value, noise).map_err(je)?;
        self.apply(m, side, mode, outliers)
    }
    /// A measured versor, subspace or combination.
    #[wasm_bindgen(js_name = updateState)]
    pub fn update_state(&mut self, f: &Function, value: &WGaussian, side: Option<String>, mode: &str, outliers: Option<Vec<f64>>) -> JsResult<WUpdateResult> {
        self.apply(StateMeasurement::new::<AnyStates>(state_function(f), value.inner.clone()), side, mode, outliers)
    }
    pub fn smooth(&self) -> JsResult<Vec<WGaussian>> {
        Ok(self.inner.smooth().map_err(je)?.into_iter().map(|inner| WGaussian { inner }).collect())
    }
}
impl WKalmanFilter {
    fn apply(&mut self, mut m: StateMeasurement<AnyStates>, side: Option<String>, mode: &str, outliers: Option<Vec<f64>>) -> JsResult<WUpdateResult> {
        if let Some(side) = side {
            m = m.with_invariant_side(parse(&side)?);
        }
        let mode = if mode.is_empty() { self.inner.mode() } else { mode_of(mode)? };
        let rule = if outliers.is_some() { rule_of(outliers)? } else { self.inner.outliers() };
        updated(self.inner.update_with(&m, mode, rule))
    }
}
fn set_up<S: StateSpace + 'static>(start: Gaussian<S>, mode: &str, outliers: Option<Vec<f64>>, history: bool) -> JsResult<KalmanFilter<S>> {
    let f = KalmanFilter::new(start).with_mode(mode_of(mode)?).with_outliers(rule_of(outliers)?);
    Ok(if history { f } else { f.without_history() })
}

// --------------------------------------------------------------------------------------------------------- linear filters
/// The mean and the covariance of a vector.
#[wasm_bindgen]
pub struct WVectorEstimate {
    mean: Vector,
    covariance: Covariance,
}
#[wasm_bindgen]
impl WVectorEstimate {
    pub fn mean(&self) -> Vec<f64> {
        list(&self.mean)
    }
    pub fn covariance(&self) -> WCovariance {
        cov(&self.covariance)
    }
}
fn estimate_of(g: &Gaussian<VectorStates>) -> WVectorEstimate {
    WVectorEstimate { mean: g.mean().clone(), covariance: g.covariance().clone() }
}
fn estimates_of(g: nuga::Result<Vec<Gaussian<VectorStates>>>) -> JsResult<Vec<WVectorEstimate>> {
    Ok(g.map_err(je)?.iter().map(estimate_of).collect())
}

#[wasm_bindgen]
#[derive(Clone)]
pub struct WLinearKalmanFilter {
    inner: LinearKalmanFilter,
}
#[wasm_bindgen]
impl WLinearKalmanFilter {
    #[wasm_bindgen(constructor)]
    pub fn new(mean: &[f64], covariance: &WNoise, history: bool) -> JsResult<WLinearKalmanFilter> {
        let f = LinearKalmanFilter::new(mean, covariance).map_err(je)?;
        Ok(WLinearKalmanFilter { inner: if history { f } else { f.without_history() } })
    }
    pub fn copy(&self) -> WLinearKalmanFilter {
        self.clone()
    }
    pub fn mean(&self) -> Vec<f64> {
        list(self.inner.mean())
    }
    pub fn covariance(&self) -> WCovariance {
        cov(self.inner.covariance())
    }
    #[wasm_bindgen(getter, js_name = logLikelihood)]
    pub fn log_likelihood(&self) -> f64 {
        self.inner.log_likelihood()
    }
    pub fn predict(&mut self, f: &[f64], noise: &WNoise, offset: Option<Vec<f64>>) -> JsResult<()> {
        let f = sq(f, self.inner.dimension())?;
        match offset {
            Some(b) => self.inner.predict_with_offset(&f, noise, &b),
            None => self.inner.predict(&f, noise),
        }
        .map_err(je)
    }
    pub fn update(&mut self, measured: &[f64], h: &[f64], noise: &WNoise, outliers: Option<Vec<f64>>) -> JsResult<WUpdateResult> {
        updated(self.inner.update(measured, &mat(h, measured.len(), self.inner.dimension())?, noise, rule_of(outliers)?))
    }
    pub fn smooth(&self) -> JsResult<Vec<WVectorEstimate>> {
        estimates_of(self.inner.smooth())
    }
}

/// One update as a projection in a space with one dimension for each source of uncertainty.
#[wasm_bindgen]
pub struct WUpdateGeometry {
    inner: UpdateGeometry,
}
#[wasm_bindgen]
impl WUpdateGeometry {
    #[wasm_bindgen(constructor)]
    pub fn new(mean: &[f64], covariance: &WNoise, measured: &[f64], h: &[f64], noise: &WNoise) -> JsResult<WUpdateGeometry> {
        Ok(WUpdateGeometry { inner: UpdateGeometry::new(&vecn(mean), covariance, measured, &mat(h, measured.len(), mean.len())?, noise).map_err(je)? })
    }
    /// The dimension of the space.
    #[wasm_bindgen(getter)]
    pub fn dimensions(&self) -> usize {
        self.inner.space.dimensions()
    }
    #[wasm_bindgen(js_name = stateVectors)]
    pub fn state_vectors(&self) -> Vec<f64> {
        rows(&self.inner.state_vectors)
    }
    #[wasm_bindgen(js_name = measurementVectors)]
    pub fn measurement_vectors(&self) -> Vec<f64> {
        rows(&self.inner.measurement_vectors)
    }
    #[wasm_bindgen(js_name = errorVectors)]
    pub fn error_vectors(&self) -> Vec<f64> {
        rows(&self.inner.error_vectors())
    }
    #[wasm_bindgen(js_name = dataVector)]
    pub fn data_vector(&self) -> JsResult<Vec<f64>> {
        Ok(list(&self.inner.data_vector().map_err(je)?))
    }
    #[wasm_bindgen(js_name = measurementBlade)]
    pub fn measurement_blade(&self) -> WSubspace {
        WSubspace { inner: self.inner.measurement_blade.clone() }
    }
    pub fn estimate(&self) -> JsResult<Vec<f64>> {
        Ok(list(&self.inner.estimate().map_err(je)?))
    }
    pub fn covariance(&self) -> JsResult<WCovariance> {
        Ok(cov(&self.inner.covariance().map_err(je)?))
    }
    #[wasm_bindgen(js_name = logLikelihood)]
    pub fn log_likelihood(&self) -> JsResult<f64> {
        self.inner.log_likelihood().map_err(je)
    }
}

/// One update and one prediction of a system that does not change, as a symplectic matrix.
#[wasm_bindgen]
#[derive(Clone)]
pub struct WFilterStep {
    inner: FilterStep,
}
#[wasm_bindgen]
impl WFilterStep {
    #[wasm_bindgen(constructor)]
    pub fn new(f: &[f64], n: usize, noise: &WNoise, h: &[f64], m: usize, measurement_noise: &WNoise) -> JsResult<WFilterStep> {
        Ok(WFilterStep { inner: FilterStep::new(&sq(f, n)?, noise, &mat(h, m, n)?, measurement_noise).map_err(je)? })
    }
    /// The blade of the covariance after some steps.
    pub fn apply(&self, blade: &WSubspace, count: usize) -> JsResult<WSubspace> {
        Ok(WSubspace { inner: self.inner.apply(&blade.inner, count).map_err(je)? })
    }
    #[wasm_bindgen(js_name = steadyState)]
    pub fn steady_state(&self) -> JsResult<WSteadyState> {
        Ok(WSteadyState::of(self.inner.steady_state().map_err(je)?))
    }
}
#[wasm_bindgen]
pub struct WSteadyState {
    prediction: Covariance,
    estimate: Covariance,
    gain: Mat,
    closed_loop: Mat,
    is_stable: bool,
    modes: usize,
}
impl WSteadyState {
    fn of(s: SteadyState) -> Self {
        Self { prediction: s.prediction, estimate: s.estimate, gain: s.gain, closed_loop: s.closed_loop, is_stable: s.is_stable, modes: 1 }
    }
}
#[wasm_bindgen]
impl WSteadyState {
    pub fn prediction(&self) -> WCovariance {
        cov(&self.prediction)
    }
    pub fn estimate(&self) -> WCovariance {
        cov(&self.estimate)
    }
    pub fn gain(&self) -> Vec<f64> {
        rows(&self.gain)
    }
    #[wasm_bindgen(js_name = closedLoop)]
    pub fn closed_loop(&self) -> Vec<f64> {
        rows(&self.closed_loop)
    }
    /// The absolute values of the eigenvalues of the closed loop.
    pub fn poles(&self) -> Vec<f64> {
        self.closed_loop.complex_eigenvalues().iter().map(|z| z.re.hypot(z.im)).collect()
    }
    #[wasm_bindgen(getter, js_name = isStable)]
    pub fn is_stable(&self) -> bool {
        self.is_stable
    }
    /// The number of small problems that were solved.
    #[wasm_bindgen(getter, js_name = modeCount)]
    pub fn mode_count(&self) -> usize {
        self.modes
    }
}
/// The principal angles that say how well a state is seen, in growing order. A zero belongs to a state that cannot be seen.
#[wasm_bindgen(js_name = observabilityAngles)]
pub fn observability_angles(f: &[f64], n: usize, h: &[f64], m: usize) -> JsResult<Vec<f64>> {
    Ok(observability(&sq(f, n)?, &mat(h, m, n)?, 1e-9).map_err(je)?.angles)
}
/// The transfer matrices of a steady filter: `filter`, `prediction` or `smoother`, at an angle in radians for each step.
#[wasm_bindgen]
pub struct WSteadyResponse {
    inner: SteadyResponse,
}
#[wasm_bindgen]
impl WSteadyResponse {
    #[wasm_bindgen(constructor)]
    pub fn new(step: &WFilterStep) -> JsResult<WSteadyResponse> {
        Ok(WSteadyResponse { inner: SteadyResponse::new(step.inner.clone()).map_err(je)? })
    }
    pub fn at(&self, kind: &str, angle: f64) -> JsResult<WComplexArray> {
        let m = match kind {
            "filter" => self.inner.filter(angle),
            "prediction" => self.inner.prediction(angle),
            "smoother" => self.inner.smoother(angle),
            _ => value_err("the response must be filter, prediction or smoother"),
        };
        Ok(complex_out(&m.map_err(je)?))
    }
}
/// The gain of Wiener's filter for a scalar signal `s' = a s + w` with the given noises, at the frequencies `2πk/T`, and the variance of its error.
#[wasm_bindgen(js_name = scalarWienerFilter)]
pub fn scalar_wiener_filter(a: f64, noise: f64, measurement_noise: f64, period: usize) -> JsResult<Vec<f64>> {
    let s = state_space_spectrum(&Mat::from_element(1, 1, a), noise, period, &nuga::mat::eye(1)).map_err(je)?;
    let r = vec![nuga::symmetry::CMat::from_element(1, 1, Complex::new(measurement_noise, 0.0)); period];
    let w = wiener_filter(&s, &r).map_err(je)?;
    let mut out: Vec<f64> = s.iter().map(|s| s[(0, 0)].re / (s[(0, 0)].re + measurement_noise)).collect();
    out.push(w.error_covariance()[(0, 0)]);
    Ok(out)
}

// -------------------------------------------------------------------------------------------- symmetric and rotating systems
/// The Kalman filter of a system with a symmetry, with one small filter for each mode.
#[wasm_bindgen]
pub struct WSymmetricKalmanFilter {
    inner: SymmetricKalmanFilter,
}
#[wasm_bindgen]
impl WSymmetricKalmanFilter {
    #[wasm_bindgen(constructor)]
    pub fn new(modes: &WModeDecomposition, mean: &[f64], covariance: &WNoise, history: bool) -> JsResult<WSymmetricKalmanFilter> {
        let f = SymmetricKalmanFilter::new(&modes.inner, mean, covariance).map_err(je)?;
        Ok(WSymmetricKalmanFilter { inner: if history { f } else { f.without_history() } })
    }
    pub fn mean(&self) -> Vec<f64> {
        list(&self.inner.mean())
    }
    pub fn covariance(&self) -> WCovariance {
        WCovariance { inner: self.inner.covariance() }
    }
    #[wasm_bindgen(js_name = modeCovariances)]
    pub fn mode_covariances(&self) -> Vec<WCovariance> {
        self.inner.mode_covariances().into_iter().map(cov).collect()
    }
    #[wasm_bindgen(getter, js_name = logLikelihood)]
    pub fn log_likelihood(&self) -> f64 {
        self.inner.log_likelihood()
    }
    pub fn predict(&mut self, f: &[f64], noise: &WNoise, offset: Option<Vec<f64>>) -> JsResult<()> {
        let f = sq(f, self.inner.dimension())?;
        match offset {
            Some(b) => self.inner.predict_with_offset(&f, noise, &b),
            None => self.inner.predict(&f, noise),
        }
        .map_err(je)
    }
    pub fn update(&mut self, measured: &[f64], h: &[f64], noise: &WNoise, gate: Option<f64>) -> JsResult<WUpdateResult> {
        updated(self.inner.update(measured, &mat(h, measured.len(), self.inner.dimension())?, noise, gate))
    }
    pub fn smooth(&self) -> JsResult<Vec<WVectorEstimate>> {
        estimates_of(self.inner.smooth())
    }
}
/// The steady state of a system with a symmetry, from one small problem for each mode.
#[wasm_bindgen(js_name = symmetricSteadyState)]
pub fn steady_state_by_modes(modes: &WModeDecomposition, f: &[f64], noise: &WNoise, h: &[f64], m: usize, measurement_noise: &WNoise) -> JsResult<WSteadyState> {
    let n = modes.inner.group().dimension();
    let s = symmetric_steady_state(&modes.inner, &sq(f, n)?, noise, &mat(h, m, n)?, measurement_noise, 1e-9).map_err(je)?;
    Ok(WSteadyState { modes: s.modes.len(), prediction: s.prediction, estimate: s.estimate, gain: s.gain, closed_loop: s.closed_loop, is_stable: s.is_stable })
}
/// Compares the filter with averaged noise with the best one.
#[wasm_bindgen]
pub struct WAveragedFilterReport {
    inner: filtering::AveragedFilterReport,
}
#[wasm_bindgen]
impl WAveragedFilterReport {
    #[wasm_bindgen(constructor)]
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        group: &WSymmetryGroup, measurement_group: &WSymmetryGroup, f: &[f64], noise: &WNoise, h: &[f64], measurement_noise: &WNoise,
    ) -> JsResult<WAveragedFilterReport> {
        let (n, m) = (group.inner.dimension(), measurement_group.inner.dimension());
        let r = averaged_filter_report(&*group.inner, &*measurement_group.inner, &sq(f, n)?, noise, &mat(h, m, n)?, measurement_noise);
        Ok(WAveragedFilterReport { inner: r.map_err(je)? })
    }
    pub fn averaged(&self) -> WCovariance {
        cov(&self.inner.averaged.prediction)
    }
    pub fn optimal(&self) -> WCovariance {
        cov(&self.inner.optimal.prediction)
    }
    pub fn actual(&self) -> WCovariance {
        cov(&self.inner.actual)
    }
    #[wasm_bindgen(getter)]
    pub fn loss(&self) -> f64 {
        self.inner.loss()
    }
}

/// The filter for a model that is constant in a rotating frame.
#[wasm_bindgen]
pub struct WRotatingFrameFilter {
    inner: RotatingFrameFilter,
}
#[wasm_bindgen]
impl WRotatingFrameFilter {
    #[wasm_bindgen(constructor)]
    pub fn new(mean: &[f64], covariance: &WNoise, step: &WFilterStep, rotation: &[f64], measurement_rotation: &[f64], steady: bool) -> JsResult<WRotatingFrameFilter> {
        let m = step.inner.measurement_matrix().nrows();
        let f = RotatingFrameFilter::new(mean, covariance, step.inner.clone(), &sq(rotation, mean.len())?, &sq(measurement_rotation, m)?).map_err(je)?;
        Ok(WRotatingFrameFilter { inner: if steady { f.with_steady_gain().map_err(je)? } else { f } })
    }
    pub fn predict(&mut self, offset: Option<Vec<f64>>) -> JsResult<()> {
        match offset {
            Some(b) => self.inner.predict_with_offset(&b),
            None => self.inner.predict(),
        }
        .map_err(je)
    }
    pub fn update(&mut self, measured: &[f64], outliers: Option<Vec<f64>>) -> JsResult<WUpdateResult> {
        updated(self.inner.update(measured, rule_of(outliers)?))
    }
    #[wasm_bindgen(js_name = frameEstimate)]
    pub fn frame_estimate(&self) -> WVectorEstimate {
        estimate_of(&self.inner.frame_estimate())
    }
    pub fn estimate(&self) -> WVectorEstimate {
        estimate_of(&self.inner.estimate())
    }
    #[wasm_bindgen(js_name = steadyState)]
    pub fn steady_state(&self) -> JsResult<WSteadyState> {
        Ok(WSteadyState::of(self.inner.steady_state().map_err(je)?))
    }
    pub fn smooth(&self) -> JsResult<Vec<WVectorEstimate>> {
        estimates_of(self.inner.smooth())
    }
}
/// The rotation of the pairs (Re, Im) of some complex numbers by an angle.
#[wasm_bindgen(js_name = frameRotation)]
pub fn rotation_of_frame(angle: f64, copies: usize) -> Vec<f64> {
    rows(&frame_rotation(angle, copies))
}
/// The part of a matrix that commutes with J, and then the part that reverses it.
#[wasm_bindgen(js_name = mirrorParts)]
pub fn parts_with_mirror(p: &[f64], n: usize) -> JsResult<Vec<f64>> {
    let (a, b) = mirror_parts(&sq(p, n)?, &filtering::complex_structure(n / 2));
    Ok([rows(&a), rows(&b)].concat())
}

// ------------------------------------------------------------------------------------------------------ polyphase signals
/// The estimate of the components of a polyphase signal.
#[wasm_bindgen]
pub struct WPolyphaseEstimate {
    inner: PolyphaseEstimate,
}
fn complex_list(z: &[Complex]) -> WComplexArray {
    WComplexArray::new(z.iter().map(|z| z.re).collect(), z.iter().map(|z| z.im).collect(), 1, z.len())
}
#[wasm_bindgen]
impl WPolyphaseEstimate {
    #[wasm_bindgen(getter)]
    pub fn time(&self) -> f64 {
        self.inner.time
    }
    pub fn phasors(&self) -> WComplexArray {
        complex_list(&self.inner.phasors())
    }
    #[wasm_bindgen(js_name = synchronousPhasors)]
    pub fn synchronous_phasors(&self) -> WComplexArray {
        complex_list(&self.inner.synchronous_phasors())
    }
    pub fn amplitudes(&self) -> Vec<f64> {
        self.inner.amplitudes()
    }
    #[wasm_bindgen(js_name = amplitudeDeviations)]
    pub fn amplitude_deviations(&self) -> Vec<f64> {
        self.inner.amplitude_deviations()
    }
    pub fn frequencies(&self) -> Vec<f64> {
        self.inner.frequencies()
    }
    #[wasm_bindgen(js_name = frequencyDeviations)]
    pub fn frequency_deviations(&self) -> Vec<f64> {
        self.inner.frequency_deviations()
    }
    #[wasm_bindgen(js_name = phaseValues)]
    pub fn phase_values(&self) -> Vec<f64> {
        list(&self.inner.phase_values())
    }
    /// The phasors of the phases at one frequency.
    #[wasm_bindgen(js_name = phasePhasors)]
    pub fn phase_phasors(&self, harmonic: f64, tone: usize) -> WComplexArray {
        complex_list(&self.inner.phase_phasors(harmonic, tone).0)
    }
    /// The path of the phases at one frequency as an uncertain ellipse.
    pub fn ellipse(&self, harmonic: f64, tone: usize) -> JsResult<WUncertainEllipse> {
        let (z, p) = self.inner.phase_phasors(harmonic, tone);
        Ok(WUncertainEllipse { inner: UncertainEllipse::new(&z, p).map_err(je)? })
    }
}
/// The filter for the sequences, harmonics and frequencies of a polyphase signal.
#[wasm_bindgen]
pub struct WPolyphaseTracker {
    inner: PolyphaseTracker,
}
#[wasm_bindgen]
impl WPolyphaseTracker {
    /// `components` has the sequence, the harmonic and the tone of each component, packed.
    #[wasm_bindgen(constructor)]
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        rate: f64, frequencies: &[f64], phases: usize, noise: &WNoise, components: &[f64], amplitude_noise: &[f64], frequency_deviation: Option<Vec<f64>>,
        frequency_noise: Option<Vec<f64>>, phasor_noise: Option<WNoise>, outliers: Option<Vec<f64>>, history: bool,
    ) -> JsResult<WPolyphaseTracker> {
        let mut m = PolyphaseModel::new(rate, frequencies, phases, noise, amplitude_noise.first().copied().unwrap_or(1.0)).map_err(je)?;
        if !components.is_empty() {
            let c: Vec<_> = components.chunks(3).map(|c| PolyphaseComponent { sequence: c[0] as i64, harmonic: c[1], tone: c[2] as usize }).collect();
            m = m.with_components(&c).map_err(je)?;
        }
        if amplitude_noise.len() > 1 {
            m = m.with_amplitude_noise(amplitude_noise);
        }
        if let (Some(d), Some(q)) = (frequency_deviation, frequency_noise) {
            m = m.with_unknown_frequency(&d, &q);
        }
        if let Some(q) = phasor_noise {
            m = m.with_phasor_noise(&q).map_err(je)?;
        }
        if let OutlierRule::Robust(loss, group_size) = rule_of(outliers)? {
            m = m.with_loss(loss, group_size);
        }
        let t = PolyphaseTracker::new(m).map_err(je)?;
        Ok(WPolyphaseTracker { inner: if history { t } else { t.without_history() } })
    }
    #[wasm_bindgen(getter, js_name = usesModes)]
    pub fn uses_modes(&self) -> bool {
        self.inner.uses_modes()
    }
    #[wasm_bindgen(getter, js_name = logLikelihood)]
    pub fn log_likelihood(&self) -> f64 {
        self.inner.log_likelihood()
    }
    /// One sample of all phases. NaN means that a phase is missing.
    pub fn update(&mut self, sample: &[f64], gate: Option<f64>) -> JsResult<WUpdateResult> {
        updated(self.inner.update(sample, gate))
    }
    pub fn estimate(&self) -> WPolyphaseEstimate {
        WPolyphaseEstimate { inner: self.inner.estimate() }
    }
    /// The estimates after each of T packed samples.
    pub fn track(&mut self, samples: &[f64], phases: usize, gate: Option<f64>) -> JsResult<Vec<WPolyphaseEstimate>> {
        let samples = mat(samples, samples.len() / phases.max(1), phases)?;
        Ok(self.inner.track(&samples, gate).map_err(je)?.into_iter().map(|inner| WPolyphaseEstimate { inner }).collect())
    }
    pub fn smooth(&self) -> JsResult<Vec<WPolyphaseEstimate>> {
        Ok(self.inner.smooth().map_err(je)?.into_iter().map(|inner| WPolyphaseEstimate { inner }).collect())
    }
}
/// The ellipse of an uncertain phasor vector.
#[wasm_bindgen]
pub struct WUncertainEllipse {
    inner: UncertainEllipse,
}
#[wasm_bindgen]
impl WUncertainEllipse {
    #[wasm_bindgen(constructor)]
    pub fn new(re: &[f64], im: &[f64], covariance: &WNoise) -> JsResult<WUncertainEllipse> {
        let z: Vec<Complex> = re.iter().zip(im).map(|(a, b)| Complex::new(*a, *b)).collect();
        Ok(WUncertainEllipse { inner: UncertainEllipse::new(&z, covariance).map_err(je)? })
    }
    #[wasm_bindgen(getter, js_name = semiMajor)]
    pub fn semi_major(&self) -> f64 {
        self.inner.semi_major
    }
    #[wasm_bindgen(getter, js_name = semiMinor)]
    pub fn semi_minor(&self) -> f64 {
        self.inner.semi_minor
    }
    #[wasm_bindgen(js_name = majorAxis)]
    pub fn major_axis(&self) -> Vec<f64> {
        list(&self.inner.major_axis)
    }
    #[wasm_bindgen(js_name = minorAxis)]
    pub fn minor_axis(&self) -> Vec<f64> {
        list(&self.inner.minor_axis)
    }
    #[wasm_bindgen(getter)]
    pub fn phase(&self) -> f64 {
        self.inner.phase
    }
    #[wasm_bindgen(js_name = axesCovariance)]
    pub fn axes_covariance(&self) -> WCovariance {
        cov(&self.inner.axes_covariance)
    }
    #[wasm_bindgen(getter, js_name = directionDeviation)]
    pub fn direction_deviation(&self) -> f64 {
        self.inner.direction_deviation
    }
    #[wasm_bindgen(getter, js_name = phaseDeviation)]
    pub fn phase_deviation(&self) -> f64 {
        self.inner.phase_deviation
    }
    #[wasm_bindgen(js_name = tiltDeviations)]
    pub fn tilt_deviations(&self) -> Vec<f64> {
        self.inner.tilt_deviations.to_vec()
    }
    #[wasm_bindgen(getter, js_name = hasAxes)]
    pub fn has_axes(&self) -> bool {
        self.inner.has_axes
    }
    #[wasm_bindgen(getter, js_name = hasPlane)]
    pub fn has_plane(&self) -> bool {
        self.inner.has_plane
    }
    /// The unit normal of the plane, for three phases.
    pub fn normal(&self) -> JsResult<Vec<f64>> {
        Ok(list(&self.inner.plane_normal().map_err(je)?))
    }
}

// ----------------------------------------------------------------------------------------------------------------- motors
enum Motors {
    Pga(KalmanFilter<MotorStates<PGaGeometricSpace>>),
    Cga(KalmanFilter<MotorStates<CGaGeometricSpace>>),
}
/// The motions of a group as versors of PGA or CGA.
#[wasm_bindgen]
#[derive(Clone)]
pub struct WMotorStates {
    inner: Models,
}
#[derive(Clone)]
enum Models {
    Pga(MotorStates<PGaGeometricSpace>),
    Cga(MotorStates<CGaGeometricSpace>),
}
macro_rules! model {
    ($self:ident, $s:ident => $e:expr) => {
        match &$self.inner {
            Models::Pga($s) => $e,
            Models::Cga($s) => $e,
        }
    };
}
#[wasm_bindgen]
impl WMotorStates {
    /// `group` is `translation`, `rotation`, `rigid`, or `similarity` for a conformal space. `world` puts the error on the side of the world.
    pub fn pga(space: &WPga, group: &str, world: bool) -> JsResult<WMotorStates> {
        let s = MotorStates::new(&space.inner, parse(group)?).map_err(je)?;
        Ok(WMotorStates { inner: Models::Pga(if world { s.with_error_side(ErrorSide::World) } else { s }) })
    }
    pub fn cga(space: &WCga, group: &str, world: bool) -> JsResult<WMotorStates> {
        let s = MotorStates::new(&space.inner, parse(group)?).map_err(je)?;
        Ok(WMotorStates { inner: Models::Cga(if world { s.with_error_side(ErrorSide::World) } else { s }) })
    }
    /// The same versors for a filter with other states or with a function of its own.
    #[wasm_bindgen(js_name = toStates)]
    pub fn to_states(&self) -> WStates {
        WStates { inner: S::Versors(model!(self, s => s.versors().clone())) }
    }
    #[wasm_bindgen(getter)]
    pub fn dimension(&self) -> usize {
        model!(self, s => s.dimension())
    }
    /// The dimension of the Euclidean space.
    #[wasm_bindgen(getter)]
    pub fn n(&self) -> usize {
        model!(self, s => s.model().euclidean().dimensions())
    }
    /// The versor of `x ↦ s R x + t`.
    pub fn encode(&self, rotation: &[f64], translation: &[f64], scale: f64) -> JsResult<WSimilitude> {
        let m = nuga::geometry::EuclideanMotion { rotation: sq(rotation, translation.len())?, translation: vecn(translation), scaling_factor: scale };
        Ok(WSimilitude { inner: model!(self, s => s.model().motion(&m)).map_err(je)? })
    }
    /// The entries of R by rows, then t, then s.
    pub fn decode(&self, versor: &WSimilitude) -> JsResult<Vec<f64>> {
        let m = model!(self, s => s.model().motion_of(&versor.inner)).map_err(je)?;
        let mut out = rows(&m.rotation);
        out.extend(m.translation.iter());
        out.push(m.scaling_factor);
        Ok(out)
    }
    /// The coordinates of a velocity `a + Ω x + λ x`. The matrix Ω is skew.
    pub fn change(&self, linear: &[f64], angular: &[f64], scale: f64) -> JsResult<Vec<f64>> {
        let v = RigidVelocity::new(vecn(linear), sq(angular, linear.len())?, scale).map_err(je)?;
        Ok(list(&model!(self, s => s.change(&v)).map_err(je)?))
    }
    /// Independent errors with one deviation for lengths, angles and relative lengths.
    pub fn covariance(&self, linear: f64, angular: f64, scale: f64) -> JsResult<WCovariance> {
        Ok(WCovariance { inner: model!(self, s => s.covariance(linear, angular, scale)).map_err(je)? })
    }
    #[wasm_bindgen(js_name = changeVersor)]
    pub fn change_versor(&self, change: &[f64]) -> JsResult<WSimilitude> {
        Ok(WSimilitude { inner: model!(self, s => s.change_versor(&vecn(change))).map_err(je)? })
    }
    #[wasm_bindgen(js_name = moveBy)]
    pub fn move_by(&self, x: &WSimilitude, change: &[f64]) -> JsResult<WSimilitude> {
        Ok(WSimilitude { inner: model!(self, s => s.move_by(&x.inner, &vecn(change))).map_err(je)? })
    }
    pub fn difference(&self, x: &WSimilitude, y: &WSimilitude) -> JsResult<Vec<f64>> {
        Ok(list(&model!(self, s => s.difference(&x.inner, &y.inner)).map_err(je)?))
    }
    /// The symmetries of a pose measured with markers, given as packed points.
    #[wasm_bindgen(js_name = poseSymmetry)]
    pub fn pose_symmetry(&self, markers: &[f64]) -> JsResult<WPoseSymmetry> {
        let points: Vec<Vector> = markers.chunks(self.n().max(1)).map(vecn).collect();
        Ok(WPoseSymmetry { inner: model!(self, s => PoseSymmetry::new(s, &points, None)).map_err(je)? })
    }
}
#[wasm_bindgen]
pub struct WPoseSymmetry {
    inner: PoseSymmetry,
}
#[wasm_bindgen]
impl WPoseSymmetry {
    /// The number of rotations and reflections that keep the markers.
    #[wasm_bindgen(getter)]
    pub fn order(&self) -> usize {
        self.inner.rotations.len()
    }
    #[wasm_bindgen(getter, js_name = modeCount)]
    pub fn mode_count(&self) -> usize {
        self.inner.modes.modes().len()
    }
    pub fn defect(&self, p: &WNoise) -> JsResult<f64> {
        self.inner.defect(p).map_err(je)
    }
    /// 1 for the entries of a covariance at the centre that can be different from zero.
    pub fn pattern(&self) -> Vec<u8> {
        self.inner.pattern.iter().flatten().map(|x| u8::from(*x)).collect()
    }
}

/// An estimated versor with its covariance.
#[wasm_bindgen]
pub struct WMotorEstimate {
    mean: Similitude,
    covariance: Covariance,
}
#[wasm_bindgen]
impl WMotorEstimate {
    pub fn mean(&self) -> WSimilitude {
        WSimilitude { inner: self.mean.clone() }
    }
    pub fn covariance(&self) -> WCovariance {
        cov(&self.covariance)
    }
}
/// The Kalman filter for a pose.
#[wasm_bindgen]
pub struct WMotorFilter {
    inner: Motors,
}
macro_rules! motors {
    ($self:ident, $f:ident => $e:expr) => {
        match &$self.inner {
            Motors::Pga($f) => $e,
            Motors::Cga($f) => $e,
        }
    };
}
macro_rules! motors_mut {
    ($self:ident, $f:ident => $e:expr) => {
        match &mut $self.inner {
            Motors::Pga($f) => $e,
            Motors::Cga($f) => $e,
        }
    };
}
fn motor_estimate<G: MotionModel>(g: &Gaussian<MotorStates<G>>) -> WMotorEstimate {
    WMotorEstimate { mean: g.mean().clone(), covariance: g.covariance().clone() }
}
#[wasm_bindgen]
impl WMotorFilter {
    #[wasm_bindgen(constructor)]
    pub fn new(states: &WMotorStates, mean: &WSimilitude, covariance: &WNoise, mode: &str, outliers: Option<Vec<f64>>, history: bool) -> JsResult<WMotorFilter> {
        Ok(WMotorFilter {
            inner: match &states.inner {
                Models::Pga(s) => Motors::Pga(set_up(Gaussian::new(s.clone(), mean.inner.clone(), covariance).map_err(je)?, mode, outliers, history)?),
                Models::Cga(s) => Motors::Cga(set_up(Gaussian::new(s.clone(), mean.inner.clone(), covariance).map_err(je)?, mode, outliers, history)?),
            },
        })
    }
    pub fn estimate(&self) -> WMotorEstimate {
        motors!(self, f => motor_estimate(f.estimate()))
    }
    #[wasm_bindgen(getter, js_name = logLikelihood)]
    pub fn log_likelihood(&self) -> f64 {
        motors!(self, f => f.log_likelihood())
    }
    #[wasm_bindgen(js_name = normalizedErrorSquared)]
    pub fn normalized_error_squared(&self, x: &WSimilitude) -> JsResult<f64> {
        motors!(self, f => f.estimate().normalized_error_squared(&x.inner)).map_err(je)
    }
    pub fn sample(&self, seed: u32, count: usize) -> JsResult<Vec<WSimilitude>> {
        let mut rng = Rng::new(seed as u64);
        Ok(motors!(self, f => f.estimate().sample(&mut rng, count)).map_err(je)?.into_iter().map(|inner| WSimilitude { inner }).collect())
    }
    /// A motion with a constant velocity. `frame` is `body` or `world`.
    #[wasm_bindgen(js_name = predictVelocity)]
    pub fn predict_velocity(&mut self, velocity: &[f64], time: f64, noise: &WNoise, frame: &str) -> JsResult<()> {
        let frame: Frame = parse(frame)?;
        motors_mut!(self, f => f.predict_velocity(&vecn(velocity), time, noise, frame)).map_err(je)
    }
    /// A measured motion with its covariance.
    #[wasm_bindgen(js_name = predictMotion)]
    pub fn predict_motion(&mut self, motion: &WSimilitude, covariance: &WNoise, frame: &str) -> JsResult<()> {
        let frame: Frame = parse(frame)?;
        motors_mut!(self, f => {
            let s = f.estimate().states().clone();
            f.predict_motion(&Gaussian::new(s, motion.inner.clone(), covariance).map_err(je)?, frame)
        })
        .map_err(je)
    }
    /// Known points and their measured positions, packed. `seen_from` says where the sensor is.
    #[wasm_bindgen(js_name = updatePoints)]
    pub fn update_points(&mut self, points: &[f64], measured: &[f64], noise: &WNoise, seen_from: &str) -> JsResult<WUpdateResult> {
        self.objects(points, measured, noise, seen_from, false)
    }
    #[wasm_bindgen(js_name = updateDirections)]
    pub fn update_directions(&mut self, directions: &[f64], measured: &[f64], noise: &WNoise, seen_from: &str) -> JsResult<WUpdateResult> {
        self.objects(directions, measured, noise, seen_from, true)
    }
    /// Known planes and their measured normals and distances.
    #[wasm_bindgen(js_name = updatePlanes)]
    pub fn update_planes(
        &mut self, normals: &[f64], distances: &[f64], measured_normals: &[f64], measured_distances: &[f64], noise: &WNoise, seen_from: &str,
    ) -> JsResult<WUpdateResult> {
        let frame: Frame = parse(seen_from)?;
        updated(motors_mut!(self, f => {
            let s = f.estimate().states();
            let n = s.model().euclidean().dimensions();
            let m = MotorMeasurements::new(s).planes((&columns(normals, n)?, distances), (&columns(measured_normals, n)?, measured_distances), noise, frame).map_err(je)?;
            f.update(&m)
        }))
    }
    /// Measured points that lie on known planes.
    #[wasm_bindgen(js_name = updatePointsOnPlanes)]
    pub fn update_points_on_planes(&mut self, points: &[f64], normals: &[f64], distances: &[f64], noise: &WNoise, points_of: &str) -> JsResult<WUpdateResult> {
        let frame: Frame = parse(points_of)?;
        updated(motors_mut!(self, f => {
            let s = f.estimate().states();
            let n = s.model().euclidean().dimensions();
            let m = MotorMeasurements::new(s).points_on_planes(&columns(points, n)?, (&columns(normals, n)?, distances), noise, frame).map_err(je)?;
            f.update(&m)
        }))
    }
    /// Known points and their images in a camera.
    #[wasm_bindgen(js_name = updateCameraPoints)]
    pub fn update_camera_points(
        &mut self, camera: &crate::WProjectiveMap, points: &[f64], measured: &[f64], noise: &WNoise, seen_from: &str,
    ) -> JsResult<WUpdateResult> {
        let frame: Frame = parse(seen_from)?;
        let q = camera.inner.matrix().nrows() - 1;
        updated(motors_mut!(self, f => {
            let s = f.estimate().states();
            let n = s.model().euclidean().dimensions();
            let m = MotorMeasurements::new(s).camera_points(&camera.inner, &columns(points, n)?, &columns(measured, q)?, noise, frame).map_err(je)?;
            f.update(&m)
        }))
    }
    /// Known lines, and two points of the image of each line in a camera.
    #[wasm_bindgen(js_name = updateCameraLines)]
    #[allow(clippy::too_many_arguments)]
    pub fn update_camera_lines(
        &mut self, camera: &crate::WProjectiveMap, points: &[f64], directions: &[f64], starts: &[f64], ends: &[f64], noise: &WNoise, seen_from: &str,
    ) -> JsResult<WUpdateResult> {
        let frame: Frame = parse(seen_from)?;
        updated(motors_mut!(self, f => {
            let s = f.estimate().states();
            let n = s.model().euclidean().dimensions();
            let lines = (&columns(points, n)?, &columns(directions, n)?);
            let seen = (&columns(starts, 2)?, &columns(ends, 2)?);
            let m = MotorMeasurements::new(s).camera_lines(&camera.inner, lines, seen, noise, frame).map_err(je)?;
            f.update(&m)
        }))
    }
    /// A measurement given by a function of the versor with its rates, which returns numbers.
    #[wasm_bindgen(js_name = updateNumbers)]
    pub fn update_numbers(&mut self, f: &Function, value: &[f64], noise: &WNoise) -> JsResult<WUpdateResult> {
        let g = f.clone();
        let h = move |x: &SimilitudeTangent| {
            match returned::<WStateTangent>(call(&g, WSimilitudeTangent { inner: x.clone() })?, "numbers")?.inner {
                AnyTangent::Numbers(x) => Ok(x),
                _ => value_err("the function must return numbers"),
            }
        };
        updated(motors_mut!(self, f => { let m = StateMeasurement::numbers(h, value, noise).map_err(je)?; f.update(&m) }))
    }
    pub fn smooth(&self) -> JsResult<Vec<WMotorEstimate>> {
        Ok(motors!(self, f => f.smooth().map_err(je)?.iter().map(motor_estimate).collect()))
    }
}
#[wasm_bindgen]
impl WMotorFilter {
    pub fn tell(&self, report: &WFitReport) {
        motors!(self, f => report.put(f));
    }
}
impl WMotorFilter {
    fn objects(&mut self, a: &[f64], b: &[f64], noise: &WNoise, frame: &str, directions: bool) -> JsResult<WUpdateResult> {
        let frame: Frame = parse(frame)?;
        updated(motors_mut!(self, f => {
            let s = f.estimate().states();
            let n = s.model().euclidean().dimensions();
            let (a, b, m) = (columns(a, n)?, columns(b, n)?, MotorMeasurements::new(s));
            let m = if directions { m.directions(&a, &b, noise, frame) } else { m.points(&a, &b, noise, frame) }.map_err(je)?;
            f.update(&m)
        }))
    }
}

/// The filter for a body with an inertial sensor: attitude, velocity, position, and the biases of the sensor.
#[wasm_bindgen]
pub struct WInertialFilter {
    inner: InertialFilter,
}
#[wasm_bindgen]
impl WInertialFilter {
    /// `covariance` belongs to the nine coordinates of attitude, velocity and position with components along the axes of the body.
    #[wasm_bindgen(constructor)]
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        rotation: &[f64], velocity: &[f64], position: &[f64], covariance: &WNoise, biases: &[f64], bias_covariance: &WNoise, gravity: &[f64], mode: &str,
        outliers: Option<Vec<f64>>, history: bool, coning: bool,
    ) -> JsResult<WInertialFilter> {
        let g = <[f64; 3]>::try_from(gravity).map_err(|_| JsError::new("ValueError: expected a 3-vector"))?;
        let mut f = InertialFilter::new(&sq(rotation, 3)?, velocity, position, covariance, biases, bias_covariance).map_err(je)?.with_gravity(g).with_mode(mode_of(mode)?);
        f = f.with_outliers(rule_of(outliers)?);
        f = if coning { f.with_coning_correction() } else { f };
        Ok(WInertialFilter { inner: if history { f } else { f.without_history() } })
    }
    /// A step with the measured angular velocity and acceleration.
    pub fn predict(&mut self, angular_velocity: &[f64], acceleration: &[f64], time: f64, noise: &WNoise, bias_noise: &WNoise) -> JsResult<()> {
        self.inner.predict(angular_velocity, acceleration, time, noise, bias_noise).map_err(je)
    }
    #[wasm_bindgen(js_name = updatePosition)]
    pub fn update_position(&mut self, value: &[f64], noise: &WNoise, offset: &[f64]) -> JsResult<WUpdateResult> {
        let o = <[f64; 3]>::try_from(offset).map_err(|_| JsError::new("ValueError: expected a 3-vector"))?;
        let m = ExtendedPoseMeasurements::new(self.inner.states()).position(value, noise, o).map_err(je)?;
        updated(self.inner.update(&m))
    }
    #[wasm_bindgen(js_name = updateVelocity)]
    pub fn update_velocity(&mut self, value: &[f64], noise: &WNoise, seen_from: &str) -> JsResult<WUpdateResult> {
        let m = ExtendedPoseMeasurements::new(self.inner.states()).velocity(value, noise, parse(seen_from)?).map_err(je)?;
        updated(self.inner.update(&m))
    }
    /// Known directions of the world as the body sees them, packed.
    #[wasm_bindgen(js_name = updateDirections)]
    pub fn update_directions(&mut self, directions: &[f64], measured: &[f64], noise: &WNoise) -> JsResult<WUpdateResult> {
        let m = ExtendedPoseMeasurements::new(self.inner.states()).directions(&columns(directions, 3)?, &columns(measured, 3)?, noise).map_err(je)?;
        updated(self.inner.update(&m))
    }
    #[wasm_bindgen(js_name = updatePoints)]
    pub fn update_points(&mut self, points: &[f64], measured: &[f64], noise: &WNoise) -> JsResult<WUpdateResult> {
        let m = ExtendedPoseMeasurements::new(self.inner.states()).points(&columns(points, 3)?, &columns(measured, 3)?, noise).map_err(je)?;
        updated(self.inner.update(&m))
    }
    #[wasm_bindgen(js_name = addLandmark)]
    pub fn add_landmark(&mut self, seen: &[f64], noise: &WNoise) -> JsResult<usize> {
        self.inner.add_landmark(seen, noise).map_err(je)
    }
    #[wasm_bindgen(js_name = updateLandmarks)]
    pub fn update_landmarks(&mut self, indices: &[usize], measured: &[f64], noise: &WNoise) -> JsResult<WUpdateResult> {
        let m = ExtendedPoseMeasurements::new(self.inner.states()).landmarks(indices, &columns(measured, 3)?, noise).map_err(je)?;
        updated(self.inner.update(&m))
    }
    /// The attitude by rows.
    pub fn rotation(&self) -> Vec<f64> {
        rows(&self.inner.parts().rotation)
    }
    pub fn velocity(&self) -> Vec<f64> {
        list(&self.inner.parts().velocity)
    }
    pub fn position(&self) -> Vec<f64> {
        list(&self.inner.parts().position)
    }
    pub fn biases(&self) -> Vec<f64> {
        list(&self.inner.parts().biases)
    }
    /// The landmarks, packed.
    pub fn landmarks(&self) -> Vec<f64> {
        self.inner.parts().landmarks.as_slice().to_vec()
    }
    pub fn covariance(&self) -> WCovariance {
        cov(self.inner.estimate().covariance())
    }
    /// The velocity (1) or the position (2) with its covariance in the world.
    pub fn vector(&self, index: usize) -> JsResult<WVectorEstimate> {
        Ok(estimate_of(&self.inner.vector(index).map_err(je)?))
    }
    #[wasm_bindgen(getter, js_name = logLikelihood)]
    pub fn log_likelihood(&self) -> f64 {
        self.inner.log_likelihood()
    }
}
/// One step of inertial navigation without a filter: `[R by rows, v, p]`. `slopes` are the changes per second of the six measured numbers.
#[wasm_bindgen(js_name = inertialStep)]
pub fn inertial_step(state: &[f64], angular_velocity: &[f64], acceleration: &[f64], time: f64, gravity: &[f64], slopes: &[f64]) -> JsResult<Vec<f64>> {
    if state.len() != 15 || slopes.len() != 6 {
        return Err(JsError::new("ValueError: expected 15 numbers and six slopes"));
    }
    let s = filtering::ExtendedPoseStates::new(2).map_err(je)?;
    let x = s.encode(&sq(&state[..9], 3)?, &columns(&state[9..], 3)?).map_err(je)?;
    let (r, t) = s.decode(&s.inertial_step_with_slopes(&x, (angular_velocity, acceleration), slopes.split_at(3), time, gravity).map_err(je)?.0);
    let mut out = rows(&r);
    out.extend(t.as_slice());
    Ok(out)
}

// --------------------------------------------------------------------------------------------- moving subspaces and circles
#[wasm_bindgen]
pub struct WSubspaceMotionEstimate {
    mean: (Subspace, nuga::Bivector),
    covariance: Covariance,
}
#[wasm_bindgen]
impl WSubspaceMotionEstimate {
    pub fn subspace(&self) -> WSubspace {
        WSubspace { inner: self.mean.0.clone() }
    }
    pub fn velocity(&self) -> WBivector {
        WBivector { inner: self.mean.1.clone() }
    }
    pub fn covariance(&self) -> WCovariance {
        cov(&self.covariance)
    }
}
/// The filter for a subspace that turns with an unknown velocity.
#[wasm_bindgen]
pub struct WSubspaceMotionFilter {
    inner: KalmanFilter<SubspaceMotionStates>,
}
fn moving(g: &Gaussian<SubspaceMotionStates>) -> WSubspaceMotionEstimate {
    WSubspaceMotionEstimate { mean: g.mean().clone(), covariance: g.covariance().clone() }
}
#[wasm_bindgen]
impl WSubspaceMotionFilter {
    /// The covariance belongs to the turn of the subspace, and then to its velocity.
    #[wasm_bindgen(constructor)]
    pub fn new(start: &WSubspace, velocity: &WBivector, covariance: &WNoise, mode: &str, outliers: Option<Vec<f64>>, history: bool) -> JsResult<WSubspaceMotionFilter> {
        let s = SubspaceMotionStates::new(start.inner.base_space(), start.inner.subspace_dimensions()).map_err(je)?;
        let g = Gaussian::new(s, (start.inner.clone(), velocity.inner.clone()), covariance).map_err(je)?;
        Ok(WSubspaceMotionFilter { inner: set_up(g, mode, outliers, history)? })
    }
    pub fn estimate(&self) -> WSubspaceMotionEstimate {
        moving(self.inner.estimate())
    }
    pub fn predict(&mut self, time: f64, acceleration: f64) -> JsResult<()> {
        self.inner.predict_turn(time, acceleration).map_err(je)
    }
    /// Measured vectors that lie in the subspace, packed.
    #[wasm_bindgen(js_name = updateVectors)]
    pub fn update_vectors(&mut self, vectors: &[f64], variance: &WNoise) -> JsResult<WUpdateResult> {
        let s = self.inner.estimate().states().clone();
        let m = SubspaceMeasurements::new(&s).vectors(&columns(vectors, s.subspaces().space().dimensions())?, variance).map_err(je)?;
        updated(self.inner.update(&m))
    }
    #[wasm_bindgen(js_name = updateSubspace)]
    pub fn update_subspace(&mut self, blade: &WSubspace, noise: &WNoise) -> JsResult<WUpdateResult> {
        let m = SubspaceMeasurements::new(self.inner.estimate().states()).subspace(&blade.inner, noise).map_err(je)?;
        updated(self.inner.update(&m))
    }
    pub fn smooth(&self) -> JsResult<Vec<WSubspaceMotionEstimate>> {
        Ok(self.inner.smooth().map_err(je)?.iter().map(moving).collect())
    }
}
/// The filter for a circle, a sphere or another round object.
#[wasm_bindgen]
pub struct WRoundFilter {
    inner: KalmanFilter<RoundStates>,
}
#[wasm_bindgen]
impl WRoundFilter {
    /// `direction` is the plane of a circle. It is missing for a sphere of the full dimension.
    #[wasm_bindgen(constructor)]
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        space: &WCga, dimension: usize, center: &[f64], direction: Option<WSubspace>, radius: f64, covariance: &WNoise, mode: &str, outliers: Option<Vec<f64>>, history: bool,
    ) -> JsResult<WRoundFilter> {
        let s = RoundStates::new(&space.inner, dimension).map_err(je)?;
        let x = Round { center: vecn(center), direction: direction.map(|d| d.inner), radius };
        Ok(WRoundFilter { inner: set_up(Gaussian::new(s, x, covariance).map_err(je)?, mode, outliers, history)? })
    }
    pub fn center(&self) -> Vec<f64> {
        list(&self.inner.estimate().mean().center)
    }
    pub fn direction(&self) -> Option<WSubspace> {
        self.inner.estimate().mean().direction.clone().map(|inner| WSubspace { inner })
    }
    pub fn radius(&self) -> f64 {
        self.inner.estimate().mean().radius
    }
    pub fn covariance(&self) -> WCovariance {
        cov(self.inner.estimate().covariance())
    }
    /// The object moves with an uncertain motion of a [`WMotorStates`].
    #[wasm_bindgen(js_name = predictMotion)]
    pub fn predict_motion(&mut self, states: &WMotorStates, motion: &WSimilitude, covariance: &WNoise) -> JsResult<()> {
        match &states.inner {
            Models::Pga(s) => self.inner.predict_round_motion(&Gaussian::new(s.clone(), motion.inner.clone(), covariance).map_err(je)?, ()),
            Models::Cga(s) => self.inner.predict_round_motion(&Gaussian::new(s.clone(), motion.inner.clone(), covariance).map_err(je)?, ()),
        }
        .map_err(je)
    }
    /// Measured points of the object, packed.
    #[wasm_bindgen(js_name = updatePoints)]
    pub fn update_points(&mut self, points: &[f64], variance: &WNoise) -> JsResult<WUpdateResult> {
        let g = self.inner.estimate();
        let m = RoundMeasurements::new(g.states()).points(&columns(points, g.mean().center.len())?, variance).map_err(je)?;
        updated(self.inner.update(&m))
    }
}

/// `[mean, lower limit, upper limit, p-value]` of a test of normalised squares.
#[wasm_bindgen(js_name = checkConsistency)]
pub fn check_consistency(squares: &[f64], degrees_of_freedom: usize, probability: f64) -> JsResult<Vec<f64>> {
    let c = filtering::check_consistency(squares, degrees_of_freedom, probability).map_err(je)?;
    Ok(vec![c.mean, c.lower, c.upper, c.p_value])
}
#[wasm_bindgen(js_name = chiSquaredQuantile)]
pub fn chi_squared_quantile(probability: f64, degrees_of_freedom: usize) -> JsResult<f64> {
    filtering::chi_squared_quantile(probability, degrees_of_freedom).map_err(je)
}
