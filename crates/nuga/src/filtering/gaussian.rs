//! Uncertain vectors, versors and subspaces (port of `filtering/gaussian.py`).
use super::covariance::{compress, Conditioning, Covariance, IntoCovariance};
use super::states::{ErrorSide, Numbers, StateSpace, VectorStates};
use crate::error::{value_err, Result};
use crate::mat::{self, Mat, Vector};
use crate::rng::Rng;
use crate::Similitude;

/// A state together with the covariance of its small changes.
///
/// The state is `states.move_by(mean, δ)` with a normal distribution of the coordinates δ. The operations keep the terms of first order in δ.
#[derive(Debug, Clone)]
pub struct Gaussian<S: StateSpace> {
    states: S,
    mean: S::State,
    covariance: Covariance,
}

/// Sample points of a distribution.
#[derive(Debug, Clone)]
pub struct SamplePoints<T> {
    pub states: Vec<T>,
    pub weights: Vector,
    /// The coordinates of the points, as columns.
    pub changes: Mat,
}
impl<T> SamplePoints<T> {
    /// A root of the covariance of the points.
    pub(crate) fn root(&self) -> Mat {
        mat::scale_cols(&self.changes, &self.weights.map(f64::sqrt))
    }
}

impl Gaussian<VectorStates> {
    /// An uncertain vector.
    pub fn vector(mean: &[f64], covariance: impl IntoCovariance) -> Result<Self> {
        Self::new(VectorStates::new(mean.len()), Vector::from_column_slice(mean), covariance)
    }
    pub(crate) fn from_vector(mean: Vector, covariance: Covariance) -> Self {
        Self { states: VectorStates::new(mean.len()), mean, covariance }
    }
}

impl<S: StateSpace> Gaussian<S> {
    pub fn new(states: S, mean: S::State, covariance: impl IntoCovariance) -> Result<Self> {
        let mean = states.check(mean)?;
        let covariance = covariance.into_covariance(states.dimension())?;
        Ok(Self { states, mean, covariance })
    }
    pub fn states(&self) -> &S {
        &self.states
    }
    pub fn mean(&self) -> &S::State {
        &self.mean
    }
    pub fn covariance(&self) -> &Covariance {
        &self.covariance
    }
    pub fn dimension(&self) -> usize {
        self.states.dimension()
    }

    // ------------------------------------------------------------------------------------------------- distances

    fn change_to(&self, state: &S::State) -> Result<Vector> {
        self.states.difference(&self.mean, &self.states.check(state.clone())?)
    }
    /// `δᵀ P⁻¹ δ` for the change δ from the mean to a state. For a correct covariance and the true state it is a sample of the χ²
    /// distribution with [`Self::dimension`] degrees of freedom.
    pub fn normalized_error_squared(&self, state: &S::State) -> Result<f64> {
        Ok(self.covariance.normalized_square(&self.change_to(state)?))
    }
    /// The distance of a state from the mean in standard deviations.
    pub fn distance(&self, state: &S::State) -> Result<f64> {
        Ok(self.normalized_error_squared(state)?.sqrt())
    }
    /// The logarithm of the density of the coordinates δ of a state.
    pub fn log_density(&self, state: &S::State) -> Result<f64> {
        let n = self.dimension();
        let c = Conditioning::new(&self.covariance, &mat::eye(n), &Covariance::zero(n))?;
        let d = self.change_to(state)?;
        Ok(c.log_likelihood(&c.whiten(&d, Some(&d.abs()))?))
    }

    // ------------------------------------------------------------------------------------------------------ maps

    /// The image under a function of tangents, a state of `to`. `noise` is the covariance of an independent error of the result.
    pub fn map<T: StateSpace>(&self, to: &T, function: impl Fn(&S::Tangent) -> Result<T::Tangent>, noise: impl IntoCovariance) -> Result<Gaussian<T>> {
        let (value, f) = to.read_rates(&function(&self.tangent()?)?)?;
        Gaussian::new(to.clone(), value, self.covariance.map(&f).plus(&noise.into_covariance(to.dimension())?))
    }
    /// The image under a function that returns numbers.
    pub fn map_numbers(&self, function: impl Fn(&S::Tangent) -> Result<Numbers>, noise: impl IntoCovariance) -> Result<Gaussian<VectorStates>> {
        let y = function(&self.tangent()?)?;
        let p = self.covariance.map(&y.rates).plus(&noise.into_covariance(y.value.len())?);
        Ok(Gaussian::from_vector(y.value, p))
    }
    fn tangent(&self) -> Result<S::Tangent> {
        self.states.with_rates(&self.mean, &mat::eye(self.dimension()))
    }
    /// The mean after a change. The covariance goes along with the exact derivative of the move.
    pub fn moved(&self, change: &Vector) -> Result<Self> {
        let mean = self.states.check(self.states.move_by(&self.mean, change)?)?;
        let covariance = self.covariance.map(&self.states.move_derivative_at(&self.mean, change, &mean)?);
        Ok(Self { states: self.states.clone(), mean, covariance })
    }

    // --------------------------------------------------------------------------------------------------- samples

    /// Random states.
    pub fn sample(&self, random: &mut Rng, count: usize) -> Result<Vec<S::State>> {
        self.check_finite("samples")?;
        let s = self.covariance.root();
        (0..count).map(|_| self.states.move_by(&self.mean, &(s * Vector::from_fn(s.ncols(), |_, _| random.standard_normal())))).collect()
    }
    fn check_finite(&self, name: &str) -> Result<()> {
        if !self.covariance.is_finite() {
            return value_err(format!("a state with unknown directions has no {name}"));
        }
        Ok(())
    }
    fn points(&self, changes: Mat, weights: Vector) -> Result<SamplePoints<S::State>> {
        let states = changes.column_iter().map(|d| self.states.move_by(&self.mean, &d.into_owned())).collect::<Result<_>>()?;
        Ok(SamplePoints { states, weights, changes })
    }

    /// States that have the mean and the covariance of this distribution.
    ///
    /// The points are `±√(n / (1 - w₀))` standard deviations away from the mean, which has the weight w₀. All weights are positive or zero,
    /// so each covariance that is computed from the points has a square root.
    pub fn sigma_points(&self, center_weight: f64) -> Result<SamplePoints<S::State>> {
        self.check_finite("sigma points")?;
        if !(0.0..1.0).contains(&center_weight) {
            return value_err("the weight of the centre must be at least 0 and less than 1");
        }
        let (n, s) = (self.dimension(), compress(self.covariance.root()));
        let k = s.ncols();
        if k == 0 {
            return self.points(Mat::zeros(n, 1), Vector::from_element(1, 1.0));
        }
        let steps = s * (k as f64 / (1.0 - center_weight)).sqrt();
        let mut changes = mat::hstack(&[&steps, &-&steps], n);
        let mut weights = vec![0.5 * (1.0 - center_weight) / k as f64; 2 * k];
        if center_weight > 0.0 {
            changes = mat::hstack(&[&Mat::zeros(n, 1), &changes], n);
            weights.insert(0, center_weight);
        }
        self.points(changes, Vector::from_vec(weights))
    }

    /// The points of Gauss's rule with `order` points in each direction.
    ///
    /// Means of polynomials in the coordinates are exact up to the degree `2 order − 1`. The number of points is `order` to the power of the
    /// dimension, so the rule is for a few dimensions. Order 2 is similar to [`Self::sigma_points`].
    ///
    /// The root of the covariance is symmetric. If the covariance has a symmetry that changes the order and the signs of the coordinates, such
    /// as the multiplication of complex numbers by i, then the points have it too.
    pub fn quadrature_points(&self, order: usize) -> Result<SamplePoints<S::State>> {
        self.check_finite("quadrature points")?;
        let n = self.dimension();
        let d = mat::svd_full(self.covariance.root());
        let largest = d.s.first().copied().unwrap_or(0.0);
        let k = d.s.iter().filter(|s| **s > 1e-14 * largest).count();
        let total = order.checked_pow(k as u32).unwrap_or(usize::MAX);
        if order < 1 || total > 1_000_000 {
            return value_err("the order must be positive, and the rule can have a million points at most");
        }
        let mut root = Mat::from_fn(n, k, |i, j| d.u[(i, j)] * d.s[j]);
        if k == n {
            root *= d.u.transpose();
        }
        let (x, w) = gauss_hermite(order);
        let digits = |i: usize, j: usize| i / order.pow((k - 1 - j) as u32) % order;
        let grid = Mat::from_fn(k, total, |j, i| x[digits(i, j)]);
        let weights = Vector::from_fn(total, |i, _| (0..k).map(|j| w[digits(i, j)]).product());
        self.points(root * grid, weights)
    }

    /// The image under a function of plain states, tangents without directions, from sigma points. The function needs no derivative.
    pub fn map_unscented<T: StateSpace>(
        &self, to: &T, function: impl Fn(&S::Tangent) -> Result<T::Tangent>, noise: impl IntoCovariance, center_weight: f64,
    ) -> Result<Gaussian<T>> {
        let points = self.sigma_points(center_weight)?;
        let (mean, deviations) = weighted_mean(to, &images(&self.states, to, &points, function)?, &points.weights)?;
        Gaussian::new(to.clone(), mean, Covariance::from_root(compress(&deviations))?.plus(&noise.into_covariance(to.dimension())?))
    }
    /// The image under a function of plain states, from [`Self::quadrature_points`].
    pub fn map_quadrature<T: StateSpace>(
        &self, to: &T, function: impl Fn(&S::Tangent) -> Result<T::Tangent>, noise: impl IntoCovariance, order: usize,
    ) -> Result<Gaussian<T>> {
        let part = self.best_linear_part(to, function, order)?;
        Gaussian::new(to.clone(), part.mean, part.covariance.plus(&noise.into_covariance(to.dimension())?))
    }
    /// The linear function of the coordinates that is nearest to a function in the mean square.
    ///
    /// For a memoryless amplifier with a Gaussian input, the matrix is Bussgang's gain, and the rest is the distortion. If the function commutes
    /// with the phase of complex numbers and the input has no preferred phase, the matrix does so exactly.
    pub fn best_linear_part<T: StateSpace>(&self, to: &T, function: impl Fn(&S::Tangent) -> Result<T::Tangent>, order: usize) -> Result<LinearPart<T>> {
        let points = self.quadrature_points(order)?;
        let (mean, deviations) = weighted_mean(to, &images(&self.states, to, &points, function)?, &points.weights)?;
        let d = mat::svd_thin(&points.root());
        let k = d.s.iter().filter(|s| **s > 1e-13 * d.s[0]).count();
        let v = mat::row_range(&d.vt, 0, k).transpose();
        let along = &deviations * &v;
        let gain = Mat::from_fn(along.nrows(), k, |i, j| along[(i, j)] / d.s[j]) * mat::col_range(&d.u, 0, k).transpose();
        // The part of the values that is orthogonal to all linear functions.
        let rest = &deviations - along * v.transpose();
        Ok(LinearPart { mean, gain, distortion: Covariance::from_root(compress(&rest))?, covariance: Covariance::from_root(compress(&deviations))? })
    }
}

/// The operations of uncertain versors.
impl<S: StateSpace<State = Similitude>> Gaussian<S> {
    /// The same uncertain versor with its error on the other side. The conversion is exact.
    pub fn with_side(&self, side: ErrorSide) -> Result<Self> {
        if self.states.side() == Some(side) {
            return Ok(self.clone());
        }
        let (states, matrix) = self.states.on_side(&self.mean, side)?;
        Ok(Self { states, mean: self.mean.clone(), covariance: self.covariance.map(&matrix) })
    }
    fn side(&self) -> Result<ErrorSide> {
        self.states.side().ok_or_else(|| crate::NugaError::Value("this operation needs an uncertain versor".into()))
    }
    /// The product `X₁ X₂` of two independent uncertain versors, which applies `first` = X₂ first.
    pub fn compose(&self, first: &Self) -> Result<Self> {
        let (a, b, side) = (self, first.with_side(self.side()?)?, self.side()?);
        // The adjoint matrix of a versor converts its error from the body side to the world side.
        let p = if side == ErrorSide::Body {
            a.covariance.map(&self.states.on_side(&b.mean.get_inverse()?, ErrorSide::World)?.1).plus(&b.covariance)
        } else {
            a.covariance.plus(&b.covariance.map(&self.states.on_side(&a.mean.get_inverse()?, ErrorSide::Body)?.1))
        };
        Self::new(self.states.clone(), a.mean.compose(&b.mean)?, p)
    }
    /// The inverse of an uncertain versor, with the error on the same side.
    pub fn inverse(&self) -> Result<Self> {
        let other = if self.side()? == ErrorSide::Body { ErrorSide::World } else { ErrorSide::Body };
        let matrix = self.states.on_side(&self.mean, other)?.1;
        Self::new(self.states.clone(), self.mean.get_inverse()?, self.covariance.map(&matrix))
    }
}

/// A function of an uncertain state as `move(mean, G δ + e)`, where e is not correlated with the coordinates δ.
#[derive(Debug, Clone)]
pub struct LinearPart<T: StateSpace> {
    /// The mean of the values.
    pub mean: T::State,
    /// The matrix G.
    pub gain: Mat,
    /// The covariance of e.
    pub distortion: Covariance,
    /// The covariance of the values, `G P Gᵀ` plus the one of e.
    pub covariance: Covariance,
}
impl<T: StateSpace> LinearPart<T> {
    /// The part of the total variance that the linear function explains, between 0 and 1.
    pub fn linear_share(&self) -> f64 {
        let total = self.covariance.root().norm_squared();
        if total > 0.0 { 1.0 - self.distortion.root().norm_squared() / total } else { 1.0 }
    }
}

/// The values of a function at sample points.
pub(crate) fn images<S: StateSpace, T: StateSpace>(
    states: &S, to: &T, points: &SamplePoints<S::State>, function: impl Fn(&S::Tangent) -> Result<T::Tangent>,
) -> Result<Vec<T::State>> {
    let none = Mat::zeros(states.dimension(), 0);
    points.states.iter().map(|x| Ok(to.read_rates(&function(&states.with_rates(x, &none)?)?)?.0)).collect()
}

/// The mean of states, and a root of their covariance with one column for each state.
pub(crate) fn weighted_mean<S: StateSpace>(states: &S, points: &[S::State], weights: &Vector) -> Result<(S::State, Mat)> {
    let mut mean = points[weights.imax()].clone();
    let mut changes = Mat::zeros(states.dimension(), points.len());
    for _ in 0..50 {
        for (j, y) in points.iter().enumerate() {
            changes.set_column(j, &states.difference(&mean, y)?);
        }
        let step = &changes * weights;
        if mat::vmax_abs(&step) <= 1e-13 * mat::max_abs(&changes) {
            break;
        }
        mean = states.move_by(&mean, &step)?;
        if states.is_flat() {
            changes.column_iter_mut().for_each(|mut c| c -= &step);
            break;
        }
    }
    Ok((mean, mat::scale_cols(&changes, &weights.map(f64::sqrt))))
}

/// The points and the weights of Gauss's rule for the normal distribution.
fn gauss_hermite(order: usize) -> (Vec<f64>, Vec<f64>) {
    let mut j = Mat::zeros(order, order);
    for i in 1..order {
        j[(i, i - 1)] = (i as f64).sqrt();
        j[(i - 1, i)] = j[(i, i - 1)];
    }
    let (values, _) = mat::eigh(&j);
    // The orthonormal polynomials at x: the last one is zero at the points, and the squares of the others give the weight.
    let polynomials = |x: f64| {
        let mut p = vec![1.0, x];
        for i in 1..order {
            p.push((x * p[i] - (i as f64).sqrt() * p[i - 1]) / ((i + 1) as f64).sqrt());
        }
        p
    };
    let points: Vec<f64> = values.iter().map(|x| {
        let p = polynomials(*x);
        x - p[order] / ((order as f64).sqrt() * p[order - 1])
    }).collect();
    let weights: Vec<f64> = points.iter().map(|x| 1.0 / polynomials(*x)[..order].iter().map(|p| p * p).sum::<f64>()).collect();
    let total: f64 = weights.iter().sum();
    (points, weights.iter().map(|w| w / total).collect())
}
