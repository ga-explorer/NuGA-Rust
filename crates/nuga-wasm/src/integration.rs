//! WASM bindings for integrals and for alternating and differential forms (Rust modules `nuga::calculus::integration` and `nuga::forms`).
//!
//! The library keeps the functions of parametrizations and of differential forms, and wants them to be `Send`. A JavaScript function is not, so it stays in a
//! table of this thread, and the library holds its number.
use std::cell::RefCell;

use js_sys::Function;
use nuga::calculus::integration::{AdaptiveOptions, IntegralEstimate, IntegralValue, IntegrationDomain, Moments, Order};
use nuga::calculus::{MultivectorJet, ScalarJet};
use nuga::error::value_err;
use nuga::forms::{AlternatingForm, DifferentialForm};
use nuga::algebra::Multivector;
use wasm_bindgen::prelude::*;

use crate::calculus::{call, jet, returned, WMultivectorJet, WScalarJet};
use crate::{je, mat, rows, JsResult, WAlgebra, WBilinearForm, WMultivector, WSpace};

thread_local! {
    static FUNCTIONS: RefCell<Vec<Option<Function>>> = const { RefCell::new(Vec::new()) };
}
/// The number of a JavaScript function in the table. The function leaves the table with this object.
struct Callback(usize);
impl Callback {
    fn new(f: &Function) -> Self {
        FUNCTIONS.with_borrow_mut(|table| {
            let free = table.iter().position(Option::is_none).unwrap_or_else(|| {
                table.push(None);
                table.len() - 1
            });
            table[free] = Some(f.clone());
            Callback(free)
        })
    }
    fn call(&self, x: impl Into<JsValue>) -> nuga::Result<MultivectorJet> {
        // The table must be free during the call, because the function may make other domains and forms.
        match FUNCTIONS.with_borrow(|table| table[self.0].clone()) {
            Some(f) => Ok(returned::<WMultivectorJet>(call(&f, x)?, "a MultivectorJet")?.inner),
            None => value_err("the function has been released"),
        }
    }
}
impl Drop for Callback {
    fn drop(&mut self) {
        let _ = FUNCTIONS.try_with(|table| table.borrow_mut()[self.0].take());
    }
}
fn field(f: &Function) -> impl Fn(&MultivectorJet) -> nuga::Result<MultivectorJet> + Send + Sync + 'static {
    let f = Callback::new(f);
    move |x| f.call(WMultivectorJet { inner: x.clone() })
}

fn order(list: &[usize]) -> Order {
    if list.len() == 1 { Order::All(list[0]) } else { Order::from(list) }
}
fn options(relative: f64, absolute: f64, list: &[usize], limit: usize) -> AdaptiveOptions {
    AdaptiveOptions { relative_tolerance: relative, absolute_tolerance: absolute, order: order(list), max_evaluations: limit }
}
fn multivectors(ga: &WAlgebra, coordinates: &[f64]) -> JsResult<Vec<Multivector>> {
    let n = ga.inner.dimension().ok_or_else(|| JsError::new("ValueError: the domain needs an algebra with a fixed dimension"))?;
    coordinates.chunks(n).map(|c| ga.inner.vector(c).map_err(je)).collect()
}

/// A result of a JavaScript function that can be integrated.
#[derive(Clone)]
enum Value {
    Number(f64),
    Multivector(Multivector),
}
impl Value {
    fn from_js(x: JsValue) -> nuga::Result<Self> {
        match x.as_f64() {
            Some(x) => Ok(Value::Number(x)),
            None => Ok(Value::Multivector(returned::<WMultivector>(x, "a number or a Multivector")?.inner)),
        }
    }
    fn to_js(&self) -> JsValue {
        match self {
            Value::Number(x) => (*x).into(),
            Value::Multivector(x) => WMultivector { inner: x.clone() }.into(),
        }
    }
}
impl IntegralValue for Value {
    fn plus(&self, other: &Self) -> nuga::Result<Self> {
        match (self, other) {
            (Value::Number(a), Value::Number(b)) => Ok(Value::Number(a + b)),
            (Value::Multivector(a), Value::Multivector(b)) => Ok(Value::Multivector(a.add(b)?)),
            _ => value_err("the function must return only numbers or only multivectors"),
        }
    }
    fn scaled(&self, s: f64) -> Self {
        match self {
            Value::Number(a) => Value::Number(a * s),
            Value::Multivector(a) => Value::Multivector(a.times(s)),
        }
    }
    fn size(&self) -> f64 {
        match self {
            Value::Number(a) => a.abs(),
            Value::Multivector(a) => a.enorm(),
        }
    }
}

/// An integral with an estimate of its error.
#[wasm_bindgen]
pub struct WIntegralEstimate {
    value: Value,
    #[wasm_bindgen(readonly)]
    pub error: f64,
    #[wasm_bindgen(readonly)]
    pub evaluations: usize,
    #[wasm_bindgen(readonly)]
    pub converged: bool,
}
#[wasm_bindgen]
impl WIntegralEstimate {
    /// A number or a `WMultivector`.
    pub fn value(&self) -> JsValue {
        self.value.to_js()
    }
}
impl From<IntegralEstimate<Value>> for WIntegralEstimate {
    fn from(e: IntegralEstimate<Value>) -> Self {
        WIntegralEstimate { value: e.value, error: e.error, evaluations: e.evaluations, converged: e.converged }
    }
}

// ---------------------------------------------------------------------------------------------------------------- domains
/// A sum of oriented curves, surfaces or solids.
#[wasm_bindgen]
pub struct WIntegrationDomain {
    inner: IntegrationDomain,
}
type Domain = WIntegrationDomain;
fn domain(d: nuga::Result<IntegrationDomain>) -> JsResult<Domain> {
    Ok(WIntegrationDomain { inner: d.map_err(je)? })
}
fn at(f: &Function) -> impl Fn(&Multivector) -> nuga::Result<Value> + '_ {
    |x| Value::from_js(call(f, WMultivector { inner: x.clone() })?)
}
fn directed(f: &Function) -> impl Fn(&Multivector, &Multivector) -> nuga::Result<Value> + '_ {
    |x, blade| {
        let pair = js_sys::Array::of2(&WMultivector { inner: x.clone() }.into(), &WMultivector { inner: blade.clone() }.into());
        Value::from_js(call(f, pair)?)
    }
}
#[wasm_bindgen]
impl WIntegrationDomain {
    /// The function gets an array of `WScalarJet` and returns a `WMultivectorJet`. `bounds` has two numbers for each coordinate.
    #[wasm_bindgen(js_name = fromParametrization)]
    pub fn from_parametrization(f: &Function, bounds: &[f64], periodic: Vec<u8>, is_simplex: bool) -> JsResult<Domain> {
        let f = Callback::new(f);
        let map = move |u: &[ScalarJet]| {
            let items: js_sys::Array = u.iter().map(|x| JsValue::from(WScalarJet { inner: x.clone() })).collect();
            f.call(items)
        };
        let bounds: Vec<_> = bounds.chunks(2).map(|b| (b[0], b[1])).collect();
        domain(IntegrationDomain::from_parametrization(map, &bounds, &periodic.iter().map(|&p| p != 0).collect::<Vec<_>>(), is_simplex))
    }
    /// The parallelepiped with a corner and edges. The first row of the coordinates is the corner.
    pub fn parallelepiped(ga: &WAlgebra, coordinates: &[f64]) -> JsResult<Domain> {
        let list = multivectors(ga, coordinates)?;
        domain(IntegrationDomain::parallelepiped(&list[0], &list[1..]))
    }
    /// One point in each row of `points`, and `size` numbers of points for each element.
    pub fn mesh(ga: &WAlgebra, points: &[f64], columns: usize, simplices: &[usize], size: usize) -> JsResult<Domain> {
        if columns == 0 || size == 0 {
            return Err(JsError::new("ValueError: the mesh has no points or no elements"));
        }
        let elements: Vec<&[usize]> = simplices.chunks(size).collect();
        domain(IntegrationDomain::mesh(ga.inner.clone(), &mat(points, points.len() / columns, columns)?, &elements))
    }
    #[wasm_bindgen(getter)]
    pub fn dimension(&self) -> usize {
        self.inner.dimension()
    }
    #[wasm_bindgen(getter)]
    pub fn count(&self) -> usize {
        self.inner.count()
    }
    pub fn add(&self, other: &WIntegrationDomain) -> JsResult<Domain> {
        domain(self.inner.add(&other.inner))
    }
    pub fn reversed(&self) -> Domain {
        WIntegrationDomain { inner: self.inner.reversed() }
    }
    pub fn boundary(&self) -> Option<Domain> {
        self.inner.boundary().map(|inner| WIntegrationDomain { inner })
    }
    pub fn cone(&self, apex: &WMultivector) -> JsResult<Domain> {
        domain(self.inner.cone(&apex.inner))
    }
    /// The function gets a position and returns a number or a `WMultivector`.
    pub fn integrate(&self, f: &Function, orders: &[usize]) -> JsResult<JsValue> {
        Ok(self.inner.integrate(at(f), order(orders)).map_err(je)?.to_js())
    }
    /// The function gets an array of the position and the directed measure.
    #[wasm_bindgen(js_name = integrateDirected)]
    pub fn integrate_directed(&self, f: &Function, orders: &[usize]) -> JsResult<JsValue> {
        Ok(self.inner.integrate_directed(directed(f), order(orders)).map_err(je)?.to_js())
    }
    #[wasm_bindgen(js_name = integrateAdaptive)]
    pub fn integrate_adaptive(&self, f: &Function, relative: f64, absolute: f64, orders: &[usize], limit: usize) -> JsResult<WIntegralEstimate> {
        Ok(self.inner.integrate_adaptive(at(f), &options(relative, absolute, orders, limit)).map_err(je)?.into())
    }
    #[wasm_bindgen(js_name = integrateDirectedAdaptive)]
    pub fn integrate_directed_adaptive(&self, f: &Function, relative: f64, absolute: f64, orders: &[usize], limit: usize) -> JsResult<WIntegralEstimate> {
        Ok(self.inner.integrate_directed_adaptive(directed(f), &options(relative, absolute, orders, limit)).map_err(je)?.into())
    }
    pub fn measure(&self, orders: &[usize]) -> JsResult<f64> {
        self.inner.measure(order(orders)).map_err(je)
    }
    #[wasm_bindgen(js_name = directedMeasure)]
    pub fn directed_measure(&self, orders: &[usize]) -> JsResult<WMultivector> {
        Ok(WMultivector { inner: self.inner.directed_measure(order(orders)).map_err(je)? })
    }
    pub fn moments(&self, density: Option<Function>, signed: bool, orders: &[usize]) -> JsResult<WMoments> {
        let inner = match density {
            None => self.inner.moments(None, signed, order(orders)),
            Some(f) => {
                let g = |x: &Multivector| match at(&f)(x)? {
                    Value::Number(x) => Ok(x),
                    Value::Multivector(_) => value_err("the density must be a number"),
                };
                self.inner.moments(Some(&g), signed, order(orders))
            }
        };
        Ok(WMoments { inner: inner.map_err(je)? })
    }
}
/// The mass, the centroid and the second moments of a domain.
#[wasm_bindgen]
pub struct WMoments {
    inner: Moments,
}
#[wasm_bindgen]
impl WMoments {
    #[wasm_bindgen(getter)]
    pub fn mass(&self) -> f64 {
        self.inner.mass
    }
    pub fn centroid(&self) -> WMultivector {
        WMultivector { inner: self.inner.centroid.clone() }
    }
    /// The matrix about a point, by default the centroid.
    #[wasm_bindgen(js_name = secondMoment)]
    pub fn second_moment(&self, point: Option<WMultivector>) -> JsResult<Vec<f64>> {
        Ok(match point {
            None => rows(&self.inner.second_moment),
            Some(p) => rows(&self.inner.second_moment_about(&p.inner).map_err(je)?),
        })
    }
    pub fn inertia(&self, space: &WSpace, point: Option<WMultivector>) -> JsResult<WBilinearForm> {
        Ok(WBilinearForm { inner: self.inner.inertia(&space.inner, point.as_ref().map(|p| &p.inner)).map_err(je)? })
    }
}

// ------------------------------------------------------------------------------------------------------------------ forms
/// An alternating form of k vectors.
#[wasm_bindgen]
pub struct WAlternatingForm {
    inner: AlternatingForm,
}
type Form = WAlternatingForm;
fn form(w: nuga::Result<AlternatingForm>) -> JsResult<Form> {
    Ok(WAlternatingForm { inner: w.map_err(je)? })
}
#[wasm_bindgen]
impl WAlternatingForm {
    #[wasm_bindgen(js_name = fromComponents)]
    pub fn from_components(components: &WMultivector, degree: usize) -> JsResult<Form> {
        form(AlternatingForm::new(components.inner.clone(), degree))
    }
    pub fn volume(ga: &WAlgebra) -> JsResult<Form> {
        form(AlternatingForm::volume(ga.inner.clone()))
    }
    #[wasm_bindgen(js_name = fromMultivector)]
    pub fn from_multivector(x: &WMultivector, degree: usize) -> JsResult<Form> {
        form(AlternatingForm::from_multivector(&x.inner, degree))
    }
    #[wasm_bindgen(js_name = fromBilinear)]
    pub fn from_bilinear(b: &WBilinearForm) -> JsResult<Form> {
        form(AlternatingForm::from_bilinear(&b.inner))
    }
    #[wasm_bindgen(getter)]
    pub fn degree(&self) -> usize {
        self.inner.degree()
    }
    pub fn components(&self) -> WMultivector {
        WMultivector { inner: self.inner.components().clone() }
    }
    pub fn get(&self, indices: &[usize]) -> f64 {
        self.inner.get(indices)
    }
    /// The coordinates of the vectors, one vector after the other.
    pub fn evaluate(&self, coordinates: &[f64]) -> JsResult<f64> {
        let list = multivectors(&WAlgebra { inner: self.inner.algebra().clone() }, coordinates)?;
        self.inner.evaluate(&list.iter().collect::<Vec<_>>()).map_err(je)
    }
    #[wasm_bindgen(js_name = evaluateBlade)]
    pub fn evaluate_blade(&self, blade: &WMultivector) -> JsResult<f64> {
        self.inner.evaluate_blade(&blade.inner).map_err(je)
    }
    pub fn wedge(&self, other: &WAlternatingForm) -> JsResult<Form> {
        form(self.inner.wedge(&other.inner))
    }
    pub fn interior(&self, vector: &WMultivector) -> JsResult<Form> {
        form(self.inner.interior(&vector.inner))
    }
    /// The pullback with a matrix by rows.
    #[wasm_bindgen(js_name = pullBack)]
    pub fn pull_back(&self, matrix: &[f64], ga: &WAlgebra) -> JsResult<Form> {
        let (m, n) = (self.inner.algebra().dimension().unwrap_or(0), ga.inner.dimension().unwrap_or(0));
        form(self.inner.pull_back_by_matrix(&mat(matrix, m, n)?, ga.inner.clone()))
    }
    pub fn add(&self, other: &WAlternatingForm) -> JsResult<Form> {
        form(self.inner.add(&other.inner))
    }
    pub fn times(&self, factor: f64) -> Form {
        WAlternatingForm { inner: self.inner.times(factor) }
    }
    #[wasm_bindgen(js_name = toMultivector)]
    pub fn to_multivector(&self) -> JsResult<WMultivector> {
        Ok(WMultivector { inner: self.inner.to_multivector().map_err(je)? })
    }
    #[wasm_bindgen(js_name = toBilinear)]
    pub fn to_bilinear(&self, space: &WSpace) -> JsResult<WBilinearForm> {
        Ok(WBilinearForm { inner: self.inner.to_bilinear(&space.inner).map_err(je)? })
    }
    #[wasm_bindgen(js_name = innerProduct)]
    pub fn inner_product(&self, other: &WAlternatingForm) -> JsResult<f64> {
        self.inner.inner_product(&other.inner).map_err(je)
    }
    #[wasm_bindgen(js_name = hodgeDual)]
    pub fn hodge_dual(&self) -> JsResult<Form> {
        form(self.inner.hodge_dual())
    }
}

/// An alternating form at every point.
#[wasm_bindgen]
pub struct WDifferentialForm {
    inner: DifferentialForm,
}
type Field = WDifferentialForm;
fn differential(w: nuga::Result<DifferentialForm>) -> JsResult<Field> {
    Ok(WDifferentialForm { inner: w.map_err(je)? })
}
#[wasm_bindgen]
impl WDifferentialForm {
    /// The functions of this class get a `WMultivectorJet` and return one.
    #[wasm_bindgen(js_name = fromFunction)]
    pub fn from_function(ga: &WAlgebra, degree: usize, f: &Function) -> JsResult<Field> {
        differential(DifferentialForm::new(ga.inner.clone(), degree, field(f)))
    }
    pub fn constant(form: &WAlternatingForm) -> JsResult<Field> {
        differential(DifferentialForm::constant(&form.inner))
    }
    #[wasm_bindgen(js_name = fromField)]
    pub fn from_field(ga: &WAlgebra, degree: usize, f: &Function) -> JsResult<Field> {
        differential(DifferentialForm::from_field(ga.inner.clone(), degree, field(f)))
    }
    pub fn flux(ga: &WAlgebra, f: &Function) -> JsResult<Field> {
        differential(DifferentialForm::flux(ga.inner.clone(), field(f)))
    }
    #[wasm_bindgen(getter)]
    pub fn degree(&self) -> usize {
        self.inner.degree()
    }
    pub fn algebra(&self) -> WAlgebra {
        WAlgebra { inner: self.inner.algebra().clone() }
    }
    pub fn at(&self, x: &WMultivector) -> JsResult<WAlternatingForm> {
        form(self.inner.at(&x.inner))
    }
    pub fn components(&self, x: &WMultivectorJet) -> JsResult<WMultivectorJet> {
        jet(self.inner.components(&x.inner))
    }
    /// The multivector field of the form, at a point with derivatives.
    pub fn field(&self, x: &WMultivectorJet) -> JsResult<WMultivectorJet> {
        jet(self.inner.to_field()(&x.inner))
    }
    pub fn add(&self, other: &WDifferentialForm) -> JsResult<Field> {
        differential(self.inner.add(&other.inner))
    }
    pub fn times(&self, factor: f64) -> Field {
        WDifferentialForm { inner: self.inner.times(factor) }
    }
    pub fn wedge(&self, other: &WDifferentialForm) -> Field {
        WDifferentialForm { inner: self.inner.wedge(&other.inner) }
    }
    pub fn interior(&self, f: &Function) -> JsResult<Field> {
        differential(self.inner.interior(field(f)))
    }
    #[wasm_bindgen(js_name = exteriorDerivative)]
    pub fn exterior_derivative(&self) -> JsResult<Field> {
        differential(self.inner.exterior_derivative())
    }
    pub fn codifferential(&self) -> JsResult<Field> {
        differential(self.inner.codifferential())
    }
    pub fn laplacian(&self) -> JsResult<Field> {
        differential(self.inner.laplacian())
    }
    #[wasm_bindgen(js_name = hodgeDual)]
    pub fn hodge_dual(&self) -> Field {
        WDifferentialForm { inner: self.inner.hodge_dual() }
    }
    #[wasm_bindgen(js_name = pullBack)]
    pub fn pull_back(&self, map: &Function, ga: &WAlgebra) -> JsResult<Field> {
        differential(self.inner.pull_back(field(map), ga.inner.clone()))
    }
    pub fn integrate(&self, domain: &WIntegrationDomain, orders: &[usize]) -> JsResult<f64> {
        self.inner.integrate(&domain.inner, order(orders)).map_err(je)
    }
    #[wasm_bindgen(js_name = integrateAdaptive)]
    pub fn integrate_adaptive(&self, domain: &WIntegrationDomain, relative: f64, absolute: f64, orders: &[usize], limit: usize) -> JsResult<WIntegralEstimate> {
        let e = self.inner.integrate_adaptive(&domain.inner, &options(relative, absolute, orders, limit)).map_err(je)?;
        Ok(WIntegralEstimate { value: Value::Number(e.value), error: e.error, evaluations: e.evaluations, converged: e.converged })
    }
    #[wasm_bindgen(js_name = isClosed)]
    pub fn is_closed(&self, coordinates: &[f64], tolerance: f64) -> JsResult<bool> {
        self.inner.is_closed(&multivectors(&self.algebra(), coordinates)?, tolerance).map_err(je)
    }
    pub fn potential(&self, center: &WMultivector, order: usize) -> JsResult<Field> {
        differential(self.inner.potential(&center.inner, order))
    }
}
