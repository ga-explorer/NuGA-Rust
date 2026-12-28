//! WASM bindings for geometric calculus (Rust module `nuga::calculus`, NuGApy `nuga.calculus`).
//!
//! A `WScalarJet` or `WMultivectorJet` is a value with its derivatives, and a tangent (`WVectorTangent`, …) is an object of a quadratic space
//! with its rates along some directions. The derivative operators for multivectors call a JavaScript function once with a jet. The operators for the
//! objects of a space need only the tangents, so the TypeScript package builds them from the methods `withRates` and `rate` of this module.
use js_sys::Function;
use nuga::calculus::spaces::{
    exponential_condition, geodesic_exponential, geodesic_logarithm, logarithm_condition, parallel_transport, sectional_curvature, BivectorTangent, IntoTangent,
    Rate, SimilitudeTangent, SpaceVariable, SpaceVector, SubspaceTangent, VectorTangent,
};
use nuga::calculus::{self, ManifoldPoint, MultivectorJet, Pairing, Part, Point, ScalarJet, Side, Variable, VectorManifold};
use nuga::error::value_err;
use nuga::geometry::{CGaGeometricSpace, GeometryCalculus, PGaGeometricSpace};
use wasm_bindgen::convert::TryFromJsValue;
use wasm_bindgen::prelude::*;

use crate::{je, mat, rows, vecn, JsResult, WBivector, WCga, WMultivector, WPga, WSimilitude, WSpace, WSubspace};

/// Calls a JavaScript function. An exception becomes an error of the library.
pub(crate) fn call(f: &Function, x: impl Into<JsValue>) -> nuga::Result<JsValue> {
    f.call1(&JsValue::NULL, &x.into()).or_else(|e| {
        let text = js_sys::Reflect::get(&e, &"message".into()).ok().and_then(|m| m.as_string());
        value_err(text.unwrap_or_else(|| format!("{e:?}")))
    })
}
pub(crate) fn returned<T: TryFromJsValue>(x: JsValue, what: &str) -> nuga::Result<T> {
    T::try_from_js_value(x).or_else(|_| value_err(format!("the function must return {what}")))
}

// ---------------------------------------------------------------------------------------------------------------- numbers
/// A number with its derivatives.
#[wasm_bindgen]
#[derive(Clone)]
pub struct WScalarJet {
    pub(crate) inner: ScalarJet,
}
macro_rules! functions {
    ($($js:literal $name:ident),* $(,)?) => {
        #[wasm_bindgen]
        impl WScalarJet {
            $(#[wasm_bindgen(js_name = $js)]
            pub fn $name(&self) -> WScalarJet {
                WScalarJet { inner: self.inner.$name() }
            })*
        }
    };
}
functions! {
    "recip" recip, "abs" abs, "exp" exp, "log" ln, "sqrt" sqrt, "sin" sin, "cos" cos, "tan" tan, "sinh" sinh, "cosh" cosh, "tanh" tanh,
    "asin" asin, "acos" acos, "atan" atan, "asinh" asinh, "acosh" acosh, "atanh" atanh,
}
#[wasm_bindgen]
impl WScalarJet {
    /// `value + rate t` up to an order in t.
    pub fn variable(value: f64, rate: f64, order: usize) -> WScalarJet {
        WScalarJet { inner: ScalarJet::variable(value, rate, order) }
    }
    /// A number with its first derivatives along several directions.
    #[wasm_bindgen(js_name = fromRates)]
    pub fn from_rates(value: f64, rates: &[f64]) -> WScalarJet {
        WScalarJet { inner: ScalarJet::from_rates(value, rates) }
    }
    pub fn copy(&self) -> WScalarJet {
        self.clone()
    }
    #[wasm_bindgen(getter)]
    pub fn value(&self) -> f64 {
        self.inner.value()
    }
    pub fn derivative(&self, k: usize) -> f64 {
        self.inner.derivative(k)
    }
    pub fn coefficients(&self) -> Vec<f64> {
        self.inner.coefficients().to_vec()
    }
    #[wasm_bindgen(js_name = constantLike)]
    pub fn constant_like(&self, value: f64) -> WScalarJet {
        WScalarJet { inner: self.inner.constant_like(value) }
    }
    pub fn add(&self, o: &WScalarJet) -> WScalarJet {
        WScalarJet { inner: &self.inner + &o.inner }
    }
    pub fn subtract(&self, o: &WScalarJet) -> WScalarJet {
        WScalarJet { inner: &self.inner - &o.inner }
    }
    pub fn times(&self, o: &WScalarJet) -> WScalarJet {
        WScalarJet { inner: &self.inner * &o.inner }
    }
    pub fn divide(&self, o: &WScalarJet) -> WScalarJet {
        WScalarJet { inner: &self.inner / &o.inner }
    }
    #[wasm_bindgen(js_name = addNumber)]
    pub fn add_number(&self, s: f64) -> WScalarJet {
        WScalarJet { inner: &self.inner + s }
    }
    #[wasm_bindgen(js_name = timesNumber)]
    pub fn times_number(&self, s: f64) -> WScalarJet {
        WScalarJet { inner: &self.inner * s }
    }
    pub fn pow(&self, p: f64) -> WScalarJet {
        WScalarJet { inner: if p.fract() == 0.0 && p.abs() < 1e6 { self.inner.powi(p as i32) } else { self.inner.powf(p) } }
    }
    pub fn atan2(&self, x: &WScalarJet) -> WScalarJet {
        WScalarJet { inner: self.inner.atan2(&x.inner) }
    }
}

// ----------------------------------------------------------------------------------------------------------- multivectors
/// A multivector with its derivatives.
#[wasm_bindgen]
#[derive(Clone)]
pub struct WMultivectorJet {
    pub(crate) inner: MultivectorJet,
}
pub(crate) fn jet(x: nuga::Result<MultivectorJet>) -> JsResult<WMultivectorJet> {
    Ok(WMultivectorJet { inner: x.map_err(je)? })
}
macro_rules! products {
    ($($js:literal $name:ident),* $(,)?) => {
        #[wasm_bindgen]
        impl WMultivectorJet {
            $(#[wasm_bindgen(js_name = $js)]
            pub fn $name(&self, o: &WMultivectorJet) -> JsResult<WMultivectorJet> {
                jet(self.inner.$name(&o.inner))
            })*
        }
    };
}
products! { "gp" gp, "op" op, "lc" lcp, "rc" rcp, "fdp" fdp, "hip" hip, "commutator" cp, "antiCommutator" acp, "add" add, "subtract" sub }
macro_rules! jet_functions {
    ($($js:literal $name:ident),* $(,)?) => {
        #[wasm_bindgen]
        impl WMultivectorJet {
            $(#[wasm_bindgen(js_name = $js)]
            pub fn $name(&self) -> JsResult<WMultivectorJet> {
                jet(self.inner.$name())
            })*
        }
    };
}
jet_functions! {
    "inverse" inverse, "versorInverse" versor_inverse, "normalized" normalized, "exp" exp, "sin" sin, "cos" cos, "sinh" sinh, "cosh" cosh,
}
#[wasm_bindgen]
impl WMultivectorJet {
    /// `value + direction t` up to an order in t.
    pub fn variable(value: &WMultivector, direction: &WMultivector, order: usize) -> JsResult<WMultivectorJet> {
        jet(MultivectorJet::variable(&value.inner, &direction.inner, order))
    }
    /// A number as a multivector of the algebra of `like`.
    #[wasm_bindgen(js_name = fromScalar)]
    pub fn from_scalar(like: &WMultivectorJet, x: &WScalarJet) -> WMultivectorJet {
        WMultivectorJet { inner: MultivectorJet::from_scalar_jet(like.inner.algebra().clone(), &x.inner) }
    }
    /// The multivector `x M`.
    #[wasm_bindgen(js_name = scaled)]
    pub fn scaled(x: &WScalarJet, m: &WMultivector) -> JsResult<WMultivectorJet> {
        jet(MultivectorJet::from_scalar_jet(m.inner.algebra().clone(), &x.inner).gp(&m.inner))
    }
    pub fn copy(&self) -> WMultivectorJet {
        self.clone()
    }
    pub fn value(&self) -> WMultivector {
        WMultivector { inner: self.inner.value().clone() }
    }
    pub fn derivative(&self, k: usize) -> WMultivector {
        WMultivector { inner: self.inner.derivative(k) }
    }
    #[wasm_bindgen(js_name = constantLike)]
    pub fn constant_like(&self, value: &WMultivector) -> WMultivectorJet {
        WMultivectorJet { inner: self.inner.constant_like(&value.inner) }
    }
    #[wasm_bindgen(js_name = scalarLike)]
    pub fn scalar_like(&self, value: f64) -> WMultivectorJet {
        WMultivectorJet { inner: self.inner.scalar_like(value) }
    }
    pub fn grade(&self, k: usize) -> WMultivectorJet {
        WMultivectorJet { inner: self.inner.grade(k) }
    }
    pub fn reverse(&self) -> WMultivectorJet {
        WMultivectorJet { inner: self.inner.reverse() }
    }
    #[wasm_bindgen(js_name = gradeInvolution)]
    pub fn grade_involution(&self) -> WMultivectorJet {
        WMultivectorJet { inner: self.inner.grade_involution() }
    }
    #[wasm_bindgen(js_name = cliffordConjugate)]
    pub fn clifford_conjugate(&self) -> WMultivectorJet {
        WMultivectorJet { inner: self.inner.clifford_conjugate() }
    }
    pub fn dual(&self) -> JsResult<WMultivectorJet> {
        jet(self.inner.dual(None))
    }
    pub fn undual(&self) -> JsResult<WMultivectorJet> {
        jet(self.inner.undual(None))
    }
    pub fn times(&self, s: f64) -> WMultivectorJet {
        WMultivectorJet { inner: self.inner.times(s) }
    }
    #[wasm_bindgen(js_name = timesJet)]
    pub fn times_jet(&self, s: &WScalarJet) -> JsResult<WMultivectorJet> {
        jet(self.inner.times_jet(&s.inner))
    }
    pub fn pow(&self, n: i32) -> JsResult<WMultivectorJet> {
        jet(self.inner.powi(n))
    }
    /// The coefficient of a basis blade, given by its indices from 0.
    pub fn get(&self, indices: &[usize]) -> WScalarJet {
        WScalarJet { inner: self.inner.get(indices) }
    }
    pub fn sp(&self, o: &WMultivectorJet) -> JsResult<WScalarJet> {
        Ok(WScalarJet { inner: self.inner.sp(&o.inner).map_err(je)? })
    }
    #[wasm_bindgen(js_name = normSquared)]
    pub fn norm_squared(&self) -> JsResult<WScalarJet> {
        Ok(WScalarJet { inner: self.inner.norm_squared().map_err(je)? })
    }
    pub fn norm(&self) -> JsResult<WScalarJet> {
        Ok(WScalarJet { inner: self.inner.norm().map_err(je)? })
    }
}

fn variable(grades: Option<Vec<usize>>, n: Option<usize>, within: Option<WMultivector>, euclidean: bool) -> Variable {
    Variable { grades, n, within: within.map(|w| w.inner), pairing: if euclidean { Pairing::Euclidean } else { Pairing::Metric } }
}
fn multivector_function(f: &Function) -> impl Fn(&MultivectorJet) -> nuga::Result<MultivectorJet> + '_ {
    |x| Ok(returned::<WMultivectorJet>(call(f, WMultivectorJet { inner: x.clone() })?, "a MultivectorJet")?.inner)
}
fn operate<P: Point<Derivative<MultivectorJet> = P>>(operator: &str, f: &Function, x: &P, v: &Variable) -> nuga::Result<P> {
    let g = multivector_function(f);
    match operator {
        "derivative" => calculus::derivative(g, x, v, Side::Left),
        "right-derivative" => calculus::derivative(g, x, v, Side::Right),
        "full" => calculus::vector_derivative(g, x, Part::Full, v),
        "divergence" => calculus::divergence(g, x, v),
        "curl" => calculus::curl(g, x, v),
        "laplacian" => calculus::laplacian(g, x, v),
        _ => value_err(format!("unknown operator {operator:?}")),
    }
}
/// A derivative of a function of a multivector. `operator` is one of `derivative`, `right-derivative`, `full`, `divergence`, `curl` and `laplacian`.
#[wasm_bindgen(js_name = calculusOperator)]
pub fn calculus_operator(
    operator: &str, f: &Function, x: &WMultivector, grades: Option<Vec<usize>>, n: Option<usize>, within: Option<WMultivector>, euclidean: bool,
) -> JsResult<WMultivector> {
    Ok(WMultivector { inner: operate(operator, f, &x.inner, &variable(grades, n, within, euclidean)).map_err(je)? })
}
/// The same at a point that carries derivatives, in the function of another operator.
#[wasm_bindgen(js_name = calculusOperatorOfJet)]
pub fn calculus_operator_of_jet(
    operator: &str, f: &Function, x: &WMultivectorJet, grades: Option<Vec<usize>>, n: Option<usize>, within: Option<WMultivector>, euclidean: bool,
) -> JsResult<WMultivectorJet> {
    jet(operate(operator, f, &x.inner, &variable(grades, n, within, euclidean)))
}
/// The derivative of the given order of `f(x + t a)` at t = 0.
#[wasm_bindgen(js_name = calculusDifferential)]
pub fn calculus_differential(f: &Function, x: &WMultivector, a: &WMultivector, order: usize) -> JsResult<WMultivector> {
    Ok(WMultivector { inner: calculus::higher_differential(multivector_function(f), &x.inner, &a.inner, order).map_err(je)? })
}
#[wasm_bindgen(js_name = calculusDifferentialOfJet)]
pub fn calculus_differential_of_jet(f: &Function, x: &WMultivectorJet, a: &WMultivectorJet, order: usize) -> JsResult<WMultivectorJet> {
    jet(calculus::higher_differential(multivector_function(f), &x.inner, &a.inner, order))
}
/// The adjoint of the differential of f at x, applied to b.
#[wasm_bindgen(js_name = calculusAdjoint)]
pub fn calculus_adjoint(f: &Function, x: &WMultivector, b: &WMultivector, grades: Option<Vec<usize>>, n: Option<usize>, euclidean: bool) -> JsResult<WMultivector> {
    Ok(WMultivector { inner: calculus::adjoint(multivector_function(f), &x.inner, &b.inner, &variable(grades, n, None, euclidean)).map_err(je)? })
}

// ---------------------------------------------------------------------------------------------------------------- surfaces
/// The tangent space and the curvature of a surface at one point.
#[wasm_bindgen]
pub struct WManifoldPoint {
    inner: ManifoldPoint,
}
#[wasm_bindgen]
impl WManifoldPoint {
    /// The point of a surface with coordinates. The function gets an array of `WScalarJet` and returns a `WMultivectorJet`.
    #[wasm_bindgen(js_name = fromParametrization)]
    pub fn from_parametrization(f: &Function, u: &[f64], n: Option<usize>) -> JsResult<WManifoldPoint> {
        let g = |u: &[ScalarJet]| {
            let items: js_sys::Array = u.iter().map(|x| JsValue::from(WScalarJet { inner: x.clone() })).collect();
            Ok(returned::<WMultivectorJet>(call(f, items)?, "a MultivectorJet")?.inner)
        };
        Ok(WManifoldPoint { inner: VectorManifold::from_parametrization(g, u.len(), n).map_err(je)?.at(u).map_err(je)? })
    }
    /// The point of a surface given by equations `f(x) = 0`. The function returns an array of `WScalarJet`.
    #[wasm_bindgen(js_name = fromEquations)]
    pub fn from_equations(f: &Function, x: &WMultivector, n: Option<usize>) -> JsResult<WManifoldPoint> {
        let g = |x: &MultivectorJet| {
            let items = js_sys::Array::from(&call(f, WMultivectorJet { inner: x.clone() })?);
            items.iter().map(|y| Ok(returned::<WScalarJet>(y, "an array of ScalarJet")?.inner)).collect()
        };
        Ok(WManifoldPoint { inner: VectorManifold::from_equations(g, n).at(&x.inner).map_err(je)? })
    }
    pub fn position(&self) -> WMultivector {
        WMultivector { inner: self.inner.position().clone() }
    }
    #[wasm_bindgen(js_name = tangentBlade)]
    pub fn tangent_blade(&self) -> WMultivector {
        WMultivector { inner: self.inner.tangent_blade().clone() }
    }
    pub fn normal(&self) -> JsResult<WMultivector> {
        Ok(WMultivector { inner: self.inner.normal().map_err(je)? })
    }
    #[wasm_bindgen(js_name = gramMatrix)]
    pub fn gram_matrix(&self) -> Vec<f64> {
        rows(self.inner.gram_matrix())
    }
    #[wasm_bindgen(js_name = principalCurvatures)]
    pub fn principal_curvatures(&self) -> JsResult<Vec<f64>> {
        Ok(self.inner.principal_curvatures(None).map_err(je)?.values)
    }
    #[wasm_bindgen(js_name = meanCurvature)]
    pub fn mean_curvature(&self) -> JsResult<f64> {
        self.inner.mean_curvature(None).map_err(je)
    }
    #[wasm_bindgen(js_name = scalarCurvature)]
    pub fn scalar_curvature(&self) -> f64 {
        self.inner.scalar_curvature()
    }
    #[wasm_bindgen(js_name = shapeOperator)]
    pub fn shape_operator(&self, a: &WMultivector) -> JsResult<WMultivector> {
        Ok(WMultivector { inner: self.inner.shape_operator(&a.inner, None).map_err(je)? })
    }
    #[wasm_bindgen(js_name = curvatureBivector)]
    pub fn curvature_bivector(&self, a: &WMultivector, b: &WMultivector) -> JsResult<WMultivector> {
        Ok(WMultivector { inner: self.inner.curvature_bivector(&a.inner, &b.inner).map_err(je)? })
    }
    /// The part of the derivative of a field along the surface that is in the surface: `full`, `inner` or `outer`.
    #[wasm_bindgen(js_name = vectorDerivative)]
    pub fn vector_derivative(&self, f: &Function, part: &str, covariant: bool) -> JsResult<WMultivector> {
        let part = match part {
            "full" => Part::Full,
            "inner" => Part::Inner,
            "outer" => Part::Outer,
            _ => return Err(JsError::new("ValueError: the part must be full, inner or outer")),
        };
        Ok(WMultivector { inner: self.inner.vector_derivative(multivector_function(f), part, covariant).map_err(je)? })
    }
    pub fn laplacian(&self, f: &Function) -> JsResult<WMultivector> {
        Ok(WMultivector { inner: self.inner.laplacian(multivector_function(f)).map_err(je)? })
    }
}

// --------------------------------------------------------------------------------------------- objects of a quadratic space
/// Packed coordinates of rates, `size` for each direction.
fn chunks(data: &[f64], size: usize) -> JsResult<Vec<&[f64]>> {
    if size == 0 || data.len() % size != 0 {
        return Err(JsError::new(&format!("ValueError: expected {size} coordinates for each direction")));
    }
    Ok(data.chunks(size).collect())
}
fn with_rates<V: SpaceVariable>(x: &V, rates: &[f64]) -> JsResult<V::Tangent> {
    let rates = chunks(rates, x.rate_dimension())?.iter().map(|c| x.rate_from_coordinates(c)).collect::<nuga::Result<Vec<_>>>().map_err(je)?;
    x.tangent(&rates).map_err(je)
}
fn pairing(euclidean: bool) -> Pairing {
    if euclidean { Pairing::Euclidean } else { Pairing::Metric }
}
fn gradient_of<V: SpaceVariable>(x: &V, derivatives: &[f64], euclidean: bool) -> JsResult<Vec<f64>> {
    Ok(x.gradient_from(derivatives, pairing(euclidean)).map_err(je)?.rate_coordinates())
}

/// A vector with its rates.
#[wasm_bindgen]
#[derive(Clone)]
pub struct WVectorTangent {
    pub(crate) inner: VectorTangent,
}
/// A bivector with its rates.
#[wasm_bindgen]
#[derive(Clone)]
pub struct WBivectorTangent {
    pub(crate) inner: BivectorTangent,
}
/// A blade with its rates.
#[wasm_bindgen]
#[derive(Clone)]
pub struct WSubspaceTangent {
    pub(crate) inner: SubspaceTangent,
}
/// A versor with its rates.
#[wasm_bindgen]
#[derive(Clone)]
pub struct WSimilitudeTangent {
    pub(crate) inner: SimilitudeTangent,
}
type Wv = WVectorTangent;
type Wb = WBivectorTangent;
type Ws = WSubspaceTangent;
type Wx = WSimilitudeTangent;
macro_rules! methods {
    ($class:ident: $($js:literal $name:ident($($arg:ident: $t:ty),*) -> $out:ident),* $(,)?) => {
        #[wasm_bindgen]
        impl $class {
            pub fn copy(&self) -> $class {
                self.clone()
            }
            /// The number of directions.
            #[wasm_bindgen(getter)]
            pub fn count(&self) -> usize {
                self.inner.count()
            }
            $(#[wasm_bindgen(js_name = $js)]
            pub fn $name(&self, $($arg: &$t),*) -> JsResult<$out> {
                Ok($out { inner: self.inner.$name($(&$arg.inner),*).map_err(je)? })
            })*
        }
    };
}
methods! { WVectorTangent:
    "add" add(o: Wv) -> Wv, "subtract" sub(o: Wv) -> Wv, "times" times(s: WScalarJet) -> Wv, "divide" divide(s: WScalarJet) -> Wv,
    "innerProduct" inner_product(o: Wv) -> WScalarJet, "dot" dot(o: Wv) -> WScalarJet, "norm" norm() -> WScalarJet, "normSquared" norm_squared() -> WScalarJet,
    "outerProduct" outer_product(o: Wv) -> Wb, "toSubspace" to_subspace() -> Ws,
}
methods! { WBivectorTangent:
    "add" add(o: Wb) -> Wb, "subtract" subtract(o: Wb) -> Wb, "times" times(s: WScalarJet) -> Wb, "divide" divide(s: WScalarJet) -> Wb,
    "commutator" commutator(o: Wb) -> Wb, "innerProduct" inner_product(o: Wb) -> WScalarJet, "exp" exp() -> Wx, "cayley" cayley() -> Wx,
    "leftContractionWithVector" left_contraction_with_vector(v: Wv) -> Wv, "rightContractionWithVector" right_contraction_with_vector(v: Wv) -> Wv,
    "mapUsingSimilitude" map_using_similitude(s: Wx) -> Wb,
}
methods! { WSubspaceTangent:
    "times" times(s: WScalarJet) -> Ws, "divide" divide(s: WScalarJet) -> Ws, "negative" negative() -> Ws, "withWeight" with_weight(s: WScalarJet) -> Ws,
    "gaReverse" ga_reverse() -> Ws, "gaInverse" ga_inverse() -> Ws, "innerProduct" inner_product(o: Ws) -> WScalarJet,
    "magnitudeSquared" magnitude_squared() -> WScalarJet, "magnitude" magnitude() -> WScalarJet, "divideByMagnitude" divide_by_magnitude() -> Ws,
    "squared" squared() -> WScalarJet, "toVector" to_vector() -> Wv, "toScalar" to_scalar() -> WScalarJet, "toBivector" to_bivector() -> Wb,
    "gaOp" ga_op(o: Ws) -> Ws, "outerProductWithVector" outer_product_with_vector(v: Wv) -> Ws, "leftContraction" left_contraction(o: Ws) -> Ws,
    "rightContraction" right_contraction(o: Ws) -> Ws, "vectorLeftContraction" vector_left_contraction(v: Wv) -> Ws, "gaDual" ga_dual() -> Ws,
    "gaUndual" ga_undual() -> Ws, "hodgeDual" hodge_dual() -> Ws, "hodgeUndual" hodge_undual() -> Ws, "mapUsingSimilitude" map_using_similitude(s: Wx) -> Ws,
    "projectVector" project_vector(v: Wv) -> Wv, "rejectVector" reject_vector(v: Wv) -> Wv, "reflectVector" reflect_vector(v: Wv) -> Wv,
    "projectSubspace" project_subspace(o: Ws) -> Ws, "rejectSubspace" reject_subspace(o: Ws) -> Ws, "reflectSubspace" reflect_subspace(o: Ws) -> Ws,
    "addSubspace" add_subspace(o: Ws) -> Ws, "join" join(o: Ws) -> Ws, "meet" meet(o: Ws) -> Ws,
    "geodesicDistance" get_geodesic_distance(o: Ws) -> WScalarJet, "slerp" slerp(target: Ws, t: WScalarJet) -> Ws,
}
methods! { WSimilitudeTangent:
    "compose" compose(o: Wx) -> Wx, "divide" divide(o: Wx) -> Wx, "inverse" get_inverse() -> Wx, "withScalingFactor" with_scaling_factor(s: WScalarJet) -> Wx,
    "mapSimilitude" map_similitude(t: Wx) -> Wx, "logarithm" get_logarithm_bivector() -> Wb, "mapVector" map_vector(v: Wv) -> Wv,
    "mapSubspace" map_subspace(s: Ws) -> Ws, "mapBivector" map_bivector(b: Wb) -> Wb,
}

#[wasm_bindgen]
impl WVectorTangent {
    /// `rates` has the components of each direction, one direction after the other.
    #[wasm_bindgen(js_name = withRates)]
    pub fn with_rates(space: &WSpace, value: &[f64], rates: &[f64]) -> JsResult<Wv> {
        Ok(Wv { inner: with_rates(&SpaceVector::new(&space.inner, value).map_err(je)?, rates)? })
    }
    pub fn constant(space: &WSpace, value: &[f64], count: usize) -> JsResult<Wv> {
        Ok(Wv { inner: VectorTangent::new(&space.inner, vecn(value), nuga::Mat::zeros(count, value.len())).map_err(je)? })
    }
    #[wasm_bindgen(js_name = gradientFrom)]
    pub fn gradient_from(space: &WSpace, value: &[f64], derivatives: &[f64], euclidean: bool) -> JsResult<Vec<f64>> {
        gradient_of(&SpaceVector::new(&space.inner, value).map_err(je)?, derivatives, euclidean)
    }
    pub fn value(&self) -> Vec<f64> {
        self.inner.value().as_slice().to_vec()
    }
    pub fn rate(&self, k: usize) -> Vec<f64> {
        self.inner.derivative(k).as_slice().to_vec()
    }
    pub fn component(&self, i: usize) -> WScalarJet {
        WScalarJet { inner: self.inner.get(i) }
    }
}
#[wasm_bindgen]
impl WBivectorTangent {
    #[wasm_bindgen(js_name = withRates)]
    pub fn with_rates(value: &WBivector, rates: &[f64]) -> JsResult<Wb> {
        Ok(Wb { inner: with_rates(&value.inner, rates)? })
    }
    pub fn constant(value: &WBivector, count: usize) -> JsResult<Wb> {
        let n = value.inner.dimensions();
        Ok(Wb { inner: BivectorTangent::new(&value.inner, vec![nuga::Mat::zeros(n, n); count]).map_err(je)? })
    }
    #[wasm_bindgen(js_name = gradientFrom)]
    pub fn gradient_from(value: &WBivector, derivatives: &[f64], euclidean: bool) -> JsResult<Vec<f64>> {
        gradient_of(&value.inner, derivatives, euclidean)
    }
    pub fn value(&self) -> WBivector {
        WBivector { inner: self.inner.value().clone() }
    }
    pub fn rate(&self, k: usize) -> JsResult<Vec<f64>> {
        Ok(self.inner.derivative(k).map_err(je)?.rate_coordinates())
    }
    pub fn coefficient(&self, i: usize, j: usize) -> WScalarJet {
        WScalarJet { inner: self.inner.coefficient(i, j) }
    }
    #[wasm_bindgen(js_name = normSquared)]
    pub fn norm_squared(&self) -> WScalarJet {
        WScalarJet { inner: self.inner.norm_squared() }
    }
}
#[wasm_bindgen]
impl WSubspaceTangent {
    /// The rate of a k-blade in n dimensions has `k (n − k) + 1` coordinates.
    #[wasm_bindgen(js_name = withRates)]
    pub fn with_rates(value: &WSubspace, rates: &[f64]) -> JsResult<Ws> {
        Ok(Ws { inner: with_rates(&value.inner, rates)? })
    }
    pub fn constant(value: &WSubspace, count: usize) -> JsResult<Ws> {
        Ok(Ws { inner: (&value.inner).into_tangent(value.inner.base_space(), count).map_err(je)? })
    }
    #[wasm_bindgen(js_name = rateDimension)]
    pub fn rate_dimension(value: &WSubspace) -> usize {
        value.inner.rate_dimension()
    }
    #[wasm_bindgen(js_name = gradientFrom)]
    pub fn gradient_from(value: &WSubspace, derivatives: &[f64]) -> JsResult<Vec<f64>> {
        gradient_of(&value.inner, derivatives, false)
    }
    pub fn value(&self) -> WSubspace {
        WSubspace { inner: self.inner.value().clone() }
    }
    pub fn rate(&self, k: usize) -> Vec<f64> {
        self.inner.derivative(k).coordinates()
    }
    pub fn weight(&self) -> WScalarJet {
        WScalarJet { inner: self.inner.weight() }
    }
}
#[wasm_bindgen]
impl WSimilitudeTangent {
    /// The rate of a versor in n dimensions has `n (n − 1) / 2 + 1` coordinates: the bivector of the motion and the scale.
    #[wasm_bindgen(js_name = withRates)]
    pub fn with_rates(value: &WSimilitude, rates: &[f64]) -> JsResult<Wx> {
        Ok(Wx { inner: with_rates(&value.inner, rates)? })
    }
    pub fn constant(value: &WSimilitude, count: usize) -> JsResult<Wx> {
        Ok(Wx { inner: (&value.inner).into_tangent(value.inner.base_space(), count).map_err(je)? })
    }
    #[wasm_bindgen(js_name = rateDimension)]
    pub fn rate_dimension(value: &WSimilitude) -> usize {
        value.inner.rate_dimension()
    }
    #[wasm_bindgen(js_name = gradientFrom)]
    pub fn gradient_from(value: &WSimilitude, derivatives: &[f64]) -> JsResult<Vec<f64>> {
        gradient_of(&value.inner, derivatives, false)
    }
    pub fn value(&self) -> WSimilitude {
        WSimilitude { inner: self.inner.value().clone() }
    }
    pub fn rate(&self, k: usize) -> Vec<f64> {
        self.inner.derivative(k).coordinates()
    }
    #[wasm_bindgen(js_name = scalingFactor)]
    pub fn scaling_factor(&self) -> WScalarJet {
        WScalarJet { inner: self.inner.scaling_factor() }
    }
}

/// The bivector of the shortest turn from one blade to another.
#[wasm_bindgen(js_name = geodesicLogarithm)]
pub fn geodesic_log(start: &WSubspace, target: &WSubspace) -> JsResult<WBivector> {
    Ok(WBivector { inner: geodesic_logarithm(&start.inner, &target.inner).map_err(je)? })
}
#[wasm_bindgen(js_name = geodesicExponential)]
pub fn geodesic_exp(start: &WSubspace, direction: &WBivector) -> JsResult<WSubspace> {
    Ok(WSubspace { inner: geodesic_exponential(&start.inner, &direction.inner).map_err(je)? })
}
#[wasm_bindgen(js_name = parallelTransport)]
pub fn transport(start: &WSubspace, direction: &WBivector, moved: &WBivector) -> JsResult<WBivector> {
    Ok(WBivector { inner: parallel_transport(&start.inner, &direction.inner, &moved.inner).map_err(je)? })
}
#[wasm_bindgen(js_name = sectionalCurvature)]
pub fn curvature_of_subspaces(start: &WSubspace, a: &WBivector, b: &WBivector) -> JsResult<f64> {
    sectional_curvature(&start.inner, &a.inner, &b.inner).map_err(je)
}
/// How strongly the exponential of a bivector enlarges small relative changes.
#[wasm_bindgen(js_name = exponentialCondition)]
pub fn condition_of_exponential(b: &WBivector) -> JsResult<f64> {
    exponential_condition(&b.inner).map_err(je)
}
#[wasm_bindgen(js_name = logarithmCondition)]
pub fn condition_of_logarithm(s: &WSimilitude) -> JsResult<f64> {
    logarithm_condition(&s.inner).map_err(je)
}

// ------------------------------------------------------------------------------------------------- calculus of PGA and CGA
enum Model {
    Pga(GeometryCalculus<PGaGeometricSpace>),
    Cga(GeometryCalculus<CGaGeometricSpace>),
}
/// The encoders and decoders of PGA and CGA for objects with rates.
#[wasm_bindgen]
pub struct WGeometryCalculus {
    inner: Model,
}
macro_rules! both {
    ($self:ident, $g:ident => $e:expr) => {
        match &$self.inner {
            Model::Pga($g) => $e,
            Model::Cga($g) => $e,
        }
        .map_err(je)?
    };
}
macro_rules! conformal {
    ($self:ident) => {
        match &$self.inner {
            Model::Cga(g) => g,
            _ => return Err(JsError::new("ValueError: this operation needs a conformal space")),
        }
    };
}
#[wasm_bindgen]
impl WGeometryCalculus {
    pub fn pga(space: &WPga, count: usize) -> WGeometryCalculus {
        WGeometryCalculus { inner: Model::Pga(GeometryCalculus::new(&space.inner, count)) }
    }
    pub fn cga(space: &WCga, count: usize) -> WGeometryCalculus {
        WGeometryCalculus { inner: Model::Cga(GeometryCalculus::new(&space.inner, count)) }
    }
    pub fn point(&self, x: &Wv) -> JsResult<Ws> {
        Ok(Ws { inner: both!(self, g => g.point(&x.inner, 1.0)) })
    }
    /// The position of a point.
    #[wasm_bindgen(js_name = decodePoint)]
    pub fn decode_point(&self, p: &Ws) -> JsResult<Wv> {
        Ok(Wv {
            inner: match &self.inner {
                Model::Pga(g) => g.decode_point(&p.inner),
                Model::Cga(g) => g.decode_opns_round(&p.inner).map(|x| x.0),
            }
            .map_err(je)?,
        })
    }
    pub fn translation(&self, a: &Wv) -> JsResult<Wx> {
        Ok(Wx { inner: both!(self, g => g.translation(&a.inner)) })
    }
    /// A versor of the rotations of the Euclidean space as a versor of the model.
    #[wasm_bindgen(js_name = euclideanRotation)]
    pub fn euclidean_rotation(&self, r: &Wx) -> JsResult<Wx> {
        Ok(Wx { inner: both!(self, g => g.euclidean_rotation(&r.inner)) })
    }
    #[wasm_bindgen(js_name = rotationAroundAxis3D)]
    pub fn rotation_around_axis(&self, point: &Wv, axis: &Wv, angle: &WScalarJet) -> JsResult<Wx> {
        Ok(Wx { inner: both!(self, g => g.euclidean_rotation_around_axis_3d(&point.inner, &axis.inner, &angle.inner)) })
    }
    #[wasm_bindgen(js_name = rotationAroundPoint2D)]
    pub fn rotation_around_point(&self, point: &Wv, angle: &WScalarJet) -> JsResult<Wx> {
        Ok(Wx { inner: both!(self, g => g.euclidean_rotation_around_point_2d(&point.inner, &angle.inner)) })
    }
    /// The dilation about a point.
    pub fn scaling(&self, center: &Wv, factor: &WScalarJet) -> JsResult<Wx> {
        Ok(Wx { inner: conformal!(self).scaling(&center.inner, &factor.inner).map_err(je)? })
    }
    /// The hyper-sphere as the dual vector `P(c) − r² ∞ / 2`.
    #[wasm_bindgen(js_name = ipnsHyperSphere)]
    pub fn ipns_hyper_sphere(&self, center: &Wv, squared_radius: &WScalarJet) -> JsResult<Ws> {
        Ok(Ws { inner: conformal!(self).ipns_hyper_sphere(&center.inner, &squared_radius.inner, 1.0).map_err(je)? })
    }
    /// The center of a dual sphere. Its squared radius is the result of `sphereSquaredRadius`.
    #[wasm_bindgen(js_name = sphereCenter)]
    pub fn sphere_center(&self, sphere: &Ws) -> JsResult<Wv> {
        Ok(Wv { inner: conformal!(self).decode_ipns_hyper_sphere(&sphere.inner).map_err(je)?.0 })
    }
    #[wasm_bindgen(js_name = sphereSquaredRadius)]
    pub fn sphere_squared_radius(&self, sphere: &Ws) -> JsResult<WScalarJet> {
        Ok(WScalarJet { inner: conformal!(self).decode_ipns_hyper_sphere(&sphere.inner).map_err(je)?.1 })
    }
    /// The center of a round blade.
    #[wasm_bindgen(js_name = roundCenter)]
    pub fn round_center(&self, round: &Ws) -> JsResult<Wv> {
        Ok(Wv { inner: conformal!(self).decode_opns_round(&round.inner).map_err(je)?.0 })
    }
    #[wasm_bindgen(js_name = roundSquaredRadius)]
    pub fn round_squared_radius(&self, round: &Ws) -> JsResult<WScalarJet> {
        Ok(WScalarJet { inner: conformal!(self).decode_opns_round(&round.inner).map_err(je)?.1 })
    }
    /// The distance of a point from a flat of a conformal space.
    #[wasm_bindgen(js_name = flatDistanceToPoint)]
    pub fn flat_distance(&self, flat: &Ws, point: &Wv) -> JsResult<WScalarJet> {
        Ok(WScalarJet { inner: conformal!(self).opns_flat_distance_to_point(&flat.inner, &point.inner).map_err(je)? })
    }
}

/// `M x + b` for a vector with rates.
#[wasm_bindgen(js_name = linearTangent)]
pub fn linear_tangent(space: &WSpace, m: &[f64], x: &Wv) -> JsResult<Wv> {
    let (r, c) = (space.inner.dimensions(), x.inner.value().len());
    let m = mat(m, r, c)?;
    Ok(Wv { inner: VectorTangent::new(&space.inner, &m * x.inner.value(), x.inner.rates() * m.transpose()).map_err(je)? })
}
