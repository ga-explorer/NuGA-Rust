//! Derivatives of functions of vectors, bivectors, blades and similitudes of the quadratic spaces (port of
//! `calculus/spaces/operators.py`).
//!
//! The functions given to these operators receive tangents ([`VectorTangent`], [`BivectorTangent`], [`SubspaceTangent`],
//! [`SimilitudeTangent`]), which have the methods of the library objects. The derivatives are exact up to rounding. The cost is
//! polynomial in the dimension.
//!
//! A variable is a [`SpaceVector`], a [`Bivector`], a [`Subspace`], a [`Similitude`], or a tuple of two or three of them.
use super::super::operators::Pairing;
use super::super::scalar_jet::ScalarJet;
use super::rates::{same_blade, same_similitude, skew_coordinates, skew_from_coordinates, QuadraticSimilitudeRate, QuadraticSubspaceRate};
use super::tangents::{BivectorTangent, IntoTangent, SimilitudeTangent, SubspaceTangent, VectorTangent};
use crate::error::{value_err, Result};
use crate::mat::{self, Mat, Vector};
use crate::{Bivector, Similitude, Space, Subspace};

/// A vector together with its space.
#[derive(Clone, Debug)]
pub struct SpaceVector {
    pub space: Space,
    pub value: Vector,
}
impl SpaceVector {
    pub fn new(space: &Space, value: &[f64]) -> Result<Self> {
        if value.len() != space.dimensions() {
            return value_err("the vector needs one entry per dimension");
        }
        Ok(Self { space: space.clone(), value: Vector::from_column_slice(value) })
    }
}

/// A derivative along one direction: a number, a vector, a bivector, or the rate of a blade or a similitude.
pub trait Rate: Clone {
    /// The independent numbers: the components of a vector, the coefficients of `e_i ∧ e_j` with i < j of a bivector, or the
    /// coordinates of the rate of a blade or a similitude.
    fn rate_coordinates(&self) -> Vec<f64>;
    /// `a·self + b·other`.
    fn combine(&self, a: f64, other: &Self, b: f64) -> Result<Self>;
}
impl Rate for f64 {
    fn rate_coordinates(&self) -> Vec<f64> {
        vec![*self]
    }
    fn combine(&self, a: f64, other: &Self, b: f64) -> Result<Self> {
        Ok(a * self + b * other)
    }
}
impl Rate for Vector {
    fn rate_coordinates(&self) -> Vec<f64> {
        self.as_slice().to_vec()
    }
    fn combine(&self, a: f64, other: &Self, b: f64) -> Result<Self> {
        Ok(self * a + other * b)
    }
}
impl Rate for Bivector {
    fn rate_coordinates(&self) -> Vec<f64> {
        skew_coordinates(self.coefficients_matrix())
    }
    fn combine(&self, a: f64, other: &Self, b: f64) -> Result<Self> {
        self.base_space().bivector(&(self.coefficients_matrix() * a + other.coefficients_matrix() * b))
    }
}
impl Rate for QuadraticSubspaceRate {
    fn rate_coordinates(&self) -> Vec<f64> {
        self.coordinates()
    }
    fn combine(&self, a: f64, other: &Self, b: f64) -> Result<Self> {
        if !same_blade(self.subspace(), other.subspace()) {
            return value_err("the rates belong to different blades");
        }
        Ok(&(self * a) + &(other * b))
    }
}
impl Rate for QuadraticSimilitudeRate {
    fn rate_coordinates(&self) -> Vec<f64> {
        self.coordinates()
    }
    fn combine(&self, a: f64, other: &Self, b: f64) -> Result<Self> {
        if !same_similitude(self.similitude(), other.similitude()) {
            return value_err("the rates belong to different similitudes");
        }
        Ok(&(self * a) + &(other * b))
    }
}
impl<R: Rate> Rate for Vec<R> {
    fn rate_coordinates(&self) -> Vec<f64> {
        self.iter().flat_map(R::rate_coordinates).collect()
    }
    fn combine(&self, a: f64, other: &Self, b: f64) -> Result<Self> {
        self.iter().zip(other).map(|(x, y)| x.combine(a, y, b)).collect()
    }
}

/// The result of a function whose derivatives are wanted.
pub trait RatedResult {
    type Value;
    type Rate: Rate;
    fn value_of(&self) -> Self::Value;
    /// The derivative along direction k, counted from 1.
    fn rate_of(&self, k: usize) -> Result<Self::Rate>;
}
macro_rules! rated {
    ($type:ident, $value:ty, $rate:ty, |$x:ident, $k:ident| $derivative:expr) => {
        impl RatedResult for $type {
            type Value = $value;
            type Rate = $rate;
            fn value_of(&self) -> $value {
                self.value().clone()
            }
            fn rate_of(&self, $k: usize) -> Result<$rate> {
                let $x = self;
                $derivative
            }
        }
    };
}
rated!(ScalarJet, f64, f64, |x, k| Ok(x.derivative(k)));
rated!(VectorTangent, Vector, Vector, |x, k| Ok(x.derivative(k)));
rated!(BivectorTangent, Bivector, Bivector, |x, k| x.derivative(k));
rated!(SubspaceTangent, Subspace, QuadraticSubspaceRate, |x, k| Ok(x.derivative(k)));
rated!(SimilitudeTangent, Similitude, QuadraticSimilitudeRate, |x, k| Ok(x.derivative(k)));
impl<R: RatedResult> RatedResult for Vec<R> {
    type Value = Vec<R::Value>;
    type Rate = Vec<R::Rate>;
    fn value_of(&self) -> Self::Value {
        self.iter().map(R::value_of).collect()
    }
    fn rate_of(&self, k: usize) -> Result<Self::Rate> {
        self.iter().map(|r| r.rate_of(k)).collect()
    }
}

/// An object with respect to which a function can be differentiated.
pub trait SpaceVariable: Clone {
    type Tangent;
    type Rate: Rate;
    /// The tangent of the object with its rates along several directions.
    fn tangent(&self, rates: &[Self::Rate]) -> Result<Self::Tangent>;
    /// The number of independent coordinates of the rates.
    fn rate_dimension(&self) -> usize;
    /// The inverse of [`Rate::rate_coordinates`].
    fn rate_from_coordinates(&self, coordinates: &[f64]) -> Result<Self::Rate>;
    /// The gradient for the derivatives along the coordinate directions.
    fn gradient_from(&self, derivatives: &[f64], pairing: Pairing) -> Result<Self::Rate>;
    /// The point after the time t on the standard curve with a given rate.
    fn move_along(&self, rate: &Self::Rate, t: f64) -> Result<Self>;
    /// The rate of the standard curve at the point y, which it reaches after the time t.
    fn velocity(&self, rate: &Self::Rate, y: &Self, t: f64) -> Result<Self::Rate>;
    /// A step along the curve that changes the variable by a moderate part of its size.
    fn step_for(&self, rate: &Self::Rate) -> f64;
}
fn inverse_metric(space: &Space, pairing: Pairing) -> Result<Mat> {
    match pairing {
        Pairing::Euclidean => Ok(mat::eye(space.dimensions())),
        Pairing::Metric if space.is_degenerate() => {
            value_err("a degenerate metric has no reciprocal vectors. Use differential() or jacobian(), or Pairing::Euclidean.")
        }
        Pairing::Metric => Ok(space.get_metric_matrix_inverse()),
    }
}
fn step(size: f64, speed: f64) -> f64 {
    if speed > 0.0 { 0.1 * size / speed } else { f64::INFINITY }
}
fn or_one(x: f64) -> f64 {
    if x == 0.0 { 1.0 } else { x }
}
impl SpaceVariable for SpaceVector {
    type Tangent = VectorTangent;
    type Rate = Vector;
    fn tangent(&self, rates: &[Vector]) -> Result<VectorTangent> {
        let n = self.value.len();
        if rates.iter().any(|r| r.len() != n) {
            return value_err("each rate needs one entry per dimension");
        }
        VectorTangent::new(&self.space, self.value.clone(), Mat::from_fn(rates.len(), n, |p, i| rates[p][i]))
    }
    fn rate_dimension(&self) -> usize {
        self.value.len()
    }
    fn rate_from_coordinates(&self, c: &[f64]) -> Result<Vector> {
        Ok(Vector::from_column_slice(c))
    }
    fn gradient_from(&self, c: &[f64], pairing: Pairing) -> Result<Vector> {
        Ok(inverse_metric(&self.space, pairing)? * Vector::from_column_slice(c))
    }
    fn move_along(&self, rate: &Vector, t: f64) -> Result<Self> {
        Ok(Self { space: self.space.clone(), value: &self.value + rate * t })
    }
    fn velocity(&self, rate: &Vector, _: &Self, _: f64) -> Result<Vector> {
        Ok(rate.clone())
    }
    fn step_for(&self, rate: &Vector) -> f64 {
        step(or_one(mat::vmax_abs(&self.value)), mat::vmax_abs(rate))
    }
}
impl SpaceVariable for Bivector {
    type Tangent = BivectorTangent;
    type Rate = Bivector;
    fn tangent(&self, rates: &[Bivector]) -> Result<BivectorTangent> {
        BivectorTangent::new(self, rates.iter().map(|r| r.coefficients_matrix().clone()).collect())
    }
    fn rate_dimension(&self) -> usize {
        self.dimensions() * self.dimensions().saturating_sub(1) / 2
    }
    fn rate_from_coordinates(&self, c: &[f64]) -> Result<Bivector> {
        self.base_space().bivector(&skew_from_coordinates(c, self.dimensions())?)
    }
    fn gradient_from(&self, c: &[f64], pairing: Pairing) -> Result<Bivector> {
        let inverse = inverse_metric(self.base_space(), pairing)?;
        // The reciprocal blade of e_i ∧ e_j is e^j ∧ e^i.
        self.base_space().bivector(&-(&inverse * skew_from_coordinates(c, self.dimensions())? * inverse.transpose()))
    }
    fn move_along(&self, rate: &Bivector, t: f64) -> Result<Self> {
        self.combine(1.0, rate, t)
    }
    fn velocity(&self, rate: &Bivector, _: &Self, _: f64) -> Result<Bivector> {
        Ok(rate.clone())
    }
    fn step_for(&self, rate: &Bivector) -> f64 {
        step(mat::max_abs(self.coefficients_matrix()).max(1.0), mat::max_abs(rate.coefficients_matrix()))
    }
}
impl SpaceVariable for Subspace {
    type Tangent = SubspaceTangent;
    type Rate = QuadraticSubspaceRate;
    fn tangent(&self, rates: &[QuadraticSubspaceRate]) -> Result<SubspaceTangent> {
        if rates.iter().any(|r| !same_blade(r.subspace(), self)) {
            return value_err("the rate belongs to a different blade");
        }
        SubspaceTangent::new(self, rates.iter().map(|r| r.relative_weight_rate()).collect(), rates.iter().map(|r| r.basis_rate().clone()).collect())
    }
    fn rate_dimension(&self) -> usize {
        self.subspace_dimensions() * (self.space_dimensions() - self.subspace_dimensions()) + 1
    }
    fn rate_from_coordinates(&self, c: &[f64]) -> Result<QuadraticSubspaceRate> {
        QuadraticSubspaceRate::from_coordinates(self, c)
    }
    fn gradient_from(&self, c: &[f64], _: Pairing) -> Result<QuadraticSubspaceRate> {
        self.rate_from_coordinates(c)
    }
    fn move_along(&self, rate: &QuadraticSubspaceRate, t: f64) -> Result<Self> {
        rate.move_by(t)
    }
    fn velocity(&self, rate: &QuadraticSubspaceRate, y: &Self, t: f64) -> Result<QuadraticSubspaceRate> {
        if rate.basis_rate().is_empty() {
            return QuadraticSubspaceRate::new(y, rate.relative_weight_rate(), None);
        }
        let (turned, speed) = rate.turned(t);
        // The columns of the basis of y have the same span as the columns of turned.
        QuadraticSubspaceRate::new(y, rate.relative_weight_rate(), Some(&(speed * (turned.transpose() * y.basis_matrix()))))
    }
    fn step_for(&self, rate: &QuadraticSubspaceRate) -> f64 {
        step(1.0, rate.norm())
    }
}
impl SpaceVariable for Similitude {
    type Tangent = SimilitudeTangent;
    type Rate = QuadraticSimilitudeRate;
    fn tangent(&self, rates: &[QuadraticSimilitudeRate]) -> Result<SimilitudeTangent> {
        if rates.iter().any(|r| !same_similitude(r.similitude(), self)) {
            return value_err("the rate belongs to a different similitude");
        }
        SimilitudeTangent::new(self, rates.iter().map(|r| r.relative_scale_rate()).collect(), rates.iter().map(|r| r.bivector_rate().clone()).collect())
    }
    fn rate_dimension(&self) -> usize {
        self.space_dimensions() * self.space_dimensions().saturating_sub(1) / 2 + 1
    }
    fn rate_from_coordinates(&self, c: &[f64]) -> Result<QuadraticSimilitudeRate> {
        QuadraticSimilitudeRate::from_coordinates(self, c)
    }
    fn gradient_from(&self, c: &[f64], _: Pairing) -> Result<QuadraticSimilitudeRate> {
        self.rate_from_coordinates(c)
    }
    fn move_along(&self, rate: &QuadraticSimilitudeRate, t: f64) -> Result<Self> {
        rate.move_by(t)
    }
    fn velocity(&self, rate: &QuadraticSimilitudeRate, y: &Self, _: f64) -> Result<QuadraticSimilitudeRate> {
        QuadraticSimilitudeRate::new(y, rate.relative_scale_rate(), Some(rate.bivector_rate()))
    }
    fn step_for(&self, rate: &QuadraticSimilitudeRate) -> f64 {
        step(1.0, rate.norm())
    }
}
macro_rules! tuple {
    ($($type:ident $i:tt),+) => {
        impl<$($type: Rate),+> Rate for ($($type,)+) {
            fn rate_coordinates(&self) -> Vec<f64> {
                let mut out = vec![];
                $(out.extend(self.$i.rate_coordinates());)+
                out
            }
            fn combine(&self, a: f64, other: &Self, b: f64) -> Result<Self> {
                Ok(($(self.$i.combine(a, &other.$i, b)?,)+))
            }
        }
        impl<$($type: RatedResult),+> RatedResult for ($($type,)+) {
            type Value = ($($type::Value,)+);
            type Rate = ($($type::Rate,)+);
            fn value_of(&self) -> Self::Value {
                ($(self.$i.value_of(),)+)
            }
            fn rate_of(&self, k: usize) -> Result<Self::Rate> {
                Ok(($(self.$i.rate_of(k)?,)+))
            }
        }
        impl<$($type: SpaceVariable),+> SpaceVariable for ($($type,)+) {
            type Tangent = ($($type::Tangent,)+);
            type Rate = ($($type::Rate,)+);
            fn tangent(&self, rates: &[Self::Rate]) -> Result<Self::Tangent> {
                Ok(($(self.$i.tangent(&rates.iter().map(|r| r.$i.clone()).collect::<Vec<_>>())?,)+))
            }
            fn rate_dimension(&self) -> usize {
                0 $(+ self.$i.rate_dimension())+
            }
            fn rate_from_coordinates(&self, c: &[f64]) -> Result<Self::Rate> {
                let mut rest = c;
                Ok(($({
                    let (part, tail) = rest.split_at(self.$i.rate_dimension());
                    rest = tail;
                    let _ = rest;
                    self.$i.rate_from_coordinates(part)?
                },)+))
            }
            fn gradient_from(&self, c: &[f64], pairing: Pairing) -> Result<Self::Rate> {
                let mut rest = c;
                Ok(($({
                    let (part, tail) = rest.split_at(self.$i.rate_dimension());
                    rest = tail;
                    let _ = rest;
                    self.$i.gradient_from(part, pairing)?
                },)+))
            }
            fn move_along(&self, rate: &Self::Rate, t: f64) -> Result<Self> {
                Ok(($(self.$i.move_along(&rate.$i, t)?,)+))
            }
            fn velocity(&self, rate: &Self::Rate, y: &Self, t: f64) -> Result<Self::Rate> {
                Ok(($(self.$i.velocity(&rate.$i, &y.$i, t)?,)+))
            }
            fn step_for(&self, rate: &Self::Rate) -> f64 {
                let mut h = f64::INFINITY;
                $(h = h.min(self.$i.step_for(&rate.$i));)+
                h
            }
        }
    };
}
tuple!(A 0, B 1);
tuple!(A 0, B 1, C 2);

/// A constant object as a tangent, for calling a method on it with a tangent as the argument. The space and the count are those of
/// any tangent of the same calculation.
pub fn constant<T>(x: impl IntoTangent<T>, space: &Space, count: usize) -> Result<T> {
    x.into_tangent(space, count)
}

/// The value of f at x, and its derivative along a rate of x.
pub fn value_and_differential<V: SpaceVariable, R: RatedResult>(f: impl Fn(&V::Tangent) -> Result<R>, x: &V, rate: &V::Rate) -> Result<(R::Value, R::Rate)> {
    let result = f(&x.tangent(std::slice::from_ref(rate))?)?;
    Ok((result.value_of(), result.rate_of(1)?))
}
/// The derivative of f at x along a rate of x: a number, a vector, a bivector, a [`QuadraticSubspaceRate`] or a
/// [`QuadraticSimilitudeRate`], according to what f returns.
pub fn differential<V: SpaceVariable, R: RatedResult>(f: impl Fn(&V::Tangent) -> Result<R>, x: &V, rate: &V::Rate) -> Result<R::Rate> {
    Ok(value_and_differential(f, x, rate)?.1)
}
fn along_all<V: SpaceVariable, R>(f: impl Fn(&V::Tangent) -> Result<R>, x: &V) -> Result<(R, usize)> {
    let p = x.rate_dimension();
    if p == 0 {
        return value_err("the variable has no directions");
    }
    let one = mat::eye(p);
    let rates = (0..p).map(|j| x.rate_from_coordinates(one.column(j).as_slice())).collect::<Result<Vec<_>>>()?;
    Ok((f(&x.tangent(&rates)?)?, p))
}
/// The matrix of the differential. Column j has the coordinates of the derivative along the rate whose coordinate j is 1 and whose
/// other coordinates are 0.
pub fn jacobian<V: SpaceVariable, R: RatedResult>(f: impl Fn(&V::Tangent) -> Result<R>, x: &V) -> Result<Mat> {
    let (result, p) = along_all(f, x)?;
    let columns = (1..=p).map(|k| Ok(Vector::from_vec(result.rate_of(k)?.rate_coordinates()))).collect::<Result<Vec<_>>>()?;
    Ok(mat::column_stack(&columns, columns[0].len()))
}
/// The gradient of a function with real values, with the reciprocal vectors of the metric.
///
/// For a vector it is the vector derivative `∂φ`, and for a bivector the derivative `∂φ` by a bivector as in
/// [`crate::calculus::derivative`]. For a blade or a similitude it is the rate G for which the derivative along every rate A is
/// `G.inner_product(A)`. This inner product is Euclidean, so G is the direction of steepest ascent for each metric.
pub fn gradient<V: SpaceVariable>(f: impl Fn(&V::Tangent) -> Result<ScalarJet>, x: &V) -> Result<V::Rate> {
    gradient_with(f, x, Pairing::Metric)
}
/// As [`gradient`], with the reciprocal vectors of the metric or of the Euclidean metric.
pub fn gradient_with<V: SpaceVariable>(f: impl Fn(&V::Tangent) -> Result<ScalarJet>, x: &V, pairing: Pairing) -> Result<V::Rate> {
    let (result, _) = along_all(f, x)?;
    x.gradient_from(&result.coefficients()[1..], pairing)
}
/// `∂·F` of a vector field.
pub fn divergence(f: impl Fn(&VectorTangent) -> Result<VectorTangent>, x: &SpaceVector) -> Result<f64> {
    Ok(along_all(f, x)?.0.rates().trace())
}
/// `∂∧F` of a vector field, as a bivector.
pub fn curl(f: impl Fn(&VectorTangent) -> Result<VectorTangent>, x: &SpaceVector, pairing: Pairing) -> Result<Bivector> {
    let a = inverse_metric(&x.space, pairing)? * along_all(f, x)?.0.rates();
    x.space.bivector(&(&a - a.transpose()))
}

// ------------------------------------------------------------------------------------------- differences along curves

/// A derivative from differences, with an estimate of its absolute error.
#[derive(Clone, Debug)]
pub struct DifferenceResult<T> {
    pub value: T,
    pub error: f64,
}

/// The derivative of g at zero by central differences and Ridders' extrapolation.
fn extrapolate(g: impl Fn(f64) -> Result<Vector>, step: f64) -> Result<(Vector, f64)> {
    const RATIO: f64 = 1.6;
    let square = RATIO * RATIO;
    let gap = |a: &Vector, b: &Vector| mat::vmax_abs(&(a - b));
    let (mut best, mut best_error) = (Vector::zeros(0), f64::INFINITY);
    let mut previous: Vec<Vector> = vec![];
    let mut h = step;
    for i in 0..8 {
        let mut row = vec![(g(h)? - g(-h)?) / (2.0 * h)];
        let mut factor = square;
        for j in 0..i {
            let next = (&row[j] * factor - &previous[j]) / (factor - 1.0);
            let error = gap(&next, &row[j]).max(gap(&next, &previous[j]));
            factor *= square;
            if error <= best_error {
                (best, best_error) = (next.clone(), error);
            }
            row.push(next);
        }
        if i > 0 && gap(&row[i], &previous[i - 1]) >= 2.0 * best_error {
            break;
        }
        previous = row;
        h /= RATIO;
    }
    Ok((best, best_error))
}

/// The second derivative of f along the curve through x with the rate a.
///
/// The curve is a straight line for vectors and bivectors, a uniform turn with an exponential weight for blades, and
/// `exp(t(σ + W M)) S` for similitudes. The function must return a number, a vector or a bivector. The first derivatives are exact,
/// and the second one comes from differences of them. `step` is the largest distance along the curve.
pub fn second_differential_along<V: SpaceVariable, R: RatedResult>(f: impl Fn(&V::Tangent) -> Result<R>, x: &V, a: &V::Rate, step: Option<f64>) -> Result<DifferenceResult<R::Rate>>
where
    R::Rate: Flat,
{
    let start = differential(&f, x, a)?;
    let h = step.unwrap_or_else(|| x.step_for(a));
    if h == f64::INFINITY {
        return Ok(DifferenceResult { value: start.combine(0.0, &start, 0.0)?, error: 0.0 });
    }
    let first = |t: f64| -> Result<Vector> {
        let y = x.move_along(a, t)?;
        let rate = x.velocity(a, &y, t)?;
        Ok(differential(&f, &y, &rate)?.flat())
    };
    let (d, error) = extrapolate(first, h)?;
    Ok(DifferenceResult { value: start.unflat(&d)?, error })
}
/// The symmetric second derivative of f in the rates a and b. See [`second_differential_along`].
pub fn second_differential<V: SpaceVariable, R: RatedResult>(f: impl Fn(&V::Tangent) -> Result<R>, x: &V, a: &V::Rate, b: &V::Rate, step: Option<f64>) -> Result<DifferenceResult<R::Rate>>
where
    R::Rate: Flat,
{
    let p = second_differential_along(&f, x, &a.combine(1.0, b, 1.0)?, step)?;
    let q = second_differential_along(&f, x, &a.combine(1.0, b, -1.0)?, step)?;
    Ok(DifferenceResult { value: p.value.combine(0.25, &q.value, -0.25)?, error: 0.25 * (p.error + q.error) })
}

/// A value of a linear space: a number, a vector or a bivector.
pub trait Flat: Sized {
    fn flat(&self) -> Vector;
    fn unflat(&self, x: &Vector) -> Result<Self>;
}
impl Flat for f64 {
    fn flat(&self) -> Vector {
        Vector::from_element(1, *self)
    }
    fn unflat(&self, x: &Vector) -> Result<Self> {
        Ok(x[0])
    }
}
impl Flat for Vector {
    fn flat(&self) -> Vector {
        self.clone()
    }
    fn unflat(&self, x: &Vector) -> Result<Self> {
        Ok(x.clone())
    }
}
impl Flat for Bivector {
    fn flat(&self) -> Vector {
        Vector::from_column_slice(self.coefficients_matrix().as_slice())
    }
    fn unflat(&self, x: &Vector) -> Result<Self> {
        let d = Mat::from_column_slice(self.dimensions(), self.dimensions(), x.as_slice());
        self.base_space().bivector(&((&d - d.transpose()) * 0.5))
    }
}

/// The result of an ordinary function: coordinates near a start, whose derivative at the start gives the rate.
pub trait Charted {
    type Rate;
    fn chart(&self, value: &Self) -> Result<Vector>;
    fn rate_from_chart(&self, d: &Vector) -> Result<Self::Rate>;
}
macro_rules! flat_chart {
    ($type:ty) => {
        impl Charted for $type {
            type Rate = $type;
            fn chart(&self, value: &Self) -> Result<Vector> {
                Ok(value.flat())
            }
            fn rate_from_chart(&self, d: &Vector) -> Result<Self> {
                self.unflat(d)
            }
        }
    };
}
flat_chart!(f64);
flat_chart!(Vector);
flat_chart!(Bivector);
fn with_first(x: f64, rest: &Mat) -> Vector {
    Vector::from_iterator(rest.len() + 1, std::iter::once(x).chain(rest.iter().copied()))
}
impl Charted for Subspace {
    type Rate = QuadraticSubspaceRate;
    fn chart(&self, value: &Self) -> Result<Vector> {
        let (q0, q) = (self.basis_matrix(), value.basis_matrix());
        if q.shape() != q0.shape() || self.weight() == 0.0 {
            return value_err("the grade of the result changes near the point, so it has no derivative");
        }
        if q.ncols() == 0 {
            return Ok(with_first(value.weight() / self.weight() - 1.0, q0));
        }
        let k = q0.transpose() * q;
        let graph = mat::solve(&k.transpose(), &q.transpose())?.transpose() - q0;
        Ok(with_first(value.weight() * mat::det(&k) / self.weight() - 1.0, &graph))
    }
    fn rate_from_chart(&self, d: &Vector) -> Result<QuadraticSubspaceRate> {
        let (n, k) = self.basis_matrix().shape();
        QuadraticSubspaceRate::new(self, d[0], Some(&Mat::from_column_slice(n, k, &d.as_slice()[1..])))
    }
}
impl Charted for Similitude {
    type Rate = QuadraticSimilitudeRate;
    fn chart(&self, value: &Self) -> Result<Vector> {
        let r = value.get_isometry_matrix() * self.get_inverse()?.get_isometry_matrix();
        Ok(with_first(value.scaling_factor() / self.scaling_factor() - 1.0, &(&r - mat::eye(r.nrows()))))
    }
    fn rate_from_chart(&self, d: &Vector) -> Result<QuadraticSimilitudeRate> {
        let n = self.space_dimensions();
        // Solve W M = H for a skew-symmetric W. In the eigenvectors of M each entry has two equations.
        let (lam, v) = mat::eigh(self.base_space().metric_matrix());
        let h = v.transpose() * Mat::from_column_slice(n, n, &d.as_slice()[1..]) * &v;
        let w = Mat::from_fn(n, n, |i, j| {
            let weight = lam[i] * lam[i] + lam[j] * lam[j];
            if weight > 0.0 { (h[(i, j)] * lam[j] - h[(j, i)] * lam[i]) / weight } else { 0.0 }
        });
        QuadraticSimilitudeRate::new(self, d[0], Some(&(&v * w * v.transpose())))
    }
}
/// The derivative of an ordinary function by finite differences, with an error estimate.
///
/// Use it for a function that cannot work on tangents. f receives and returns the objects of the library, vectors or numbers. The
/// result is less accurate than [`differential`], about 9 to 11 digits for a smooth function, and it is wrong without a warning if f
/// is not smooth between the points.
pub fn finite_difference<V: SpaceVariable, T: Charted>(f: impl Fn(&V) -> Result<T>, x: &V, rate: &V::Rate, step: Option<f64>) -> Result<DifferenceResult<T::Rate>> {
    let start = f(x)?;
    let h = step.unwrap_or_else(|| x.step_for(rate));
    let h = if h.is_finite() { h } else { 1.0 };
    let (d, error) = extrapolate(|t| start.chart(&f(&x.move_along(rate, t)?)?), h)?;
    Ok(DifferenceResult { value: start.rate_from_chart(&d)?, error })
}
