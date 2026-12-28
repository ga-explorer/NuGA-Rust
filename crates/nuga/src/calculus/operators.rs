//! Derivatives of functions of multivectors (port of `calculus/operators.py`).
//!
//! The definitions are those of Hestenes and Sobczyk, *Clifford Algebra to Geometric Calculus*, chapter 2, and of Hitzer,
//! *Multivector Differential Calculus* (2002). `A ∗ B` is the scalar part of `A B`.
//!
//! The functions given to these operators take [`MultivectorJet`] arguments and return a [`Result`] with a jet, a number that
//! carries derivatives ([`ScalarJet`]), or a tuple or vector of these. Constants inside the function are plain multivectors;
//! [`MultivectorJet::constant_like`] makes a constant result.
//!
//! The point is a multivector, or a jet inside another derivative. So `curl(|y| curl(&f, y, &v), &x, &v)` is an exact second derivative. Inside a
//! function pass the jet itself as the point, not its value, because the derivatives of the value are lost.
use std::cell::RefCell;

use super::multivector_jet::{IntoJet, MultivectorJet};
use super::scalar_jet::ScalarJet;
use super::truncation::Truncation;
use crate::algebra::{blade_factors, blade_of, indices_of, GeometricAlgebra, Multivector};
use crate::error::{value_err, Result};
use crate::mat::{self, Mat};

const MAX_BLADES: usize = 1 << 14;

/// The result of a function whose derivatives are wanted.
pub trait JetResult: Sized {
    /// The result without derivatives, which is also the type of each derivative.
    type Value;
    fn value_of(&self) -> Self::Value;
    fn derivative_of(&self, k: usize) -> Self::Value;
    /// Derivative k of the inner series of the truncation `whole`, a [`Truncation::product`].
    fn inner_derivative_of(&self, k: usize, whole: &Truncation) -> Result<Self>;
    /// Whether all derivatives are zero.
    fn is_constant(&self) -> bool;
}
macro_rules! jet_result {
    ($jet:ty, $value:ty, |$x:ident| $get:expr, |$c:ident| $is_zero:expr) => {
        impl JetResult for $jet {
            type Value = $value;
            fn value_of(&self) -> $value {
                let $x = self;
                $get
            }
            fn derivative_of(&self, k: usize) -> $value {
                self.derivative(k)
            }
            fn inner_derivative_of(&self, k: usize, whole: &Truncation) -> Result<Self> {
                if self.truncation() == whole {
                    self.inner_derivative(k)
                } else if k == 0 {
                    Ok(self.clone()) // it depends on the outer variables only
                } else {
                    Ok(self.times_zero())
                }
            }
            fn is_constant(&self) -> bool {
                self.coefficients()[1..].iter().all(|$c| $is_zero)
            }
        }
    };
}
jet_result!(MultivectorJet, Multivector, |x| x.value().clone(), |c| c.is_zero());
jet_result!(ScalarJet, f64, |x| x.value(), |c| *c == 0.0);
impl MultivectorJet {
    fn times_zero(&self) -> Self {
        self.scalar_like(0.0)
    }
}
impl ScalarJet {
    fn times_zero(&self) -> Self {
        self.constant_like(0.0)
    }
}
impl<R: JetResult> JetResult for Vec<R> {
    type Value = Vec<R::Value>;
    fn value_of(&self) -> Self::Value {
        self.iter().map(R::value_of).collect()
    }
    fn derivative_of(&self, k: usize) -> Self::Value {
        self.iter().map(|r| r.derivative_of(k)).collect()
    }
    fn inner_derivative_of(&self, k: usize, whole: &Truncation) -> Result<Self> {
        self.iter().map(|r| r.inner_derivative_of(k, whole)).collect()
    }
    fn is_constant(&self) -> bool {
        self.iter().all(R::is_constant)
    }
}
impl<A: JetResult, B: JetResult> JetResult for (A, B) {
    type Value = (A::Value, B::Value);
    fn value_of(&self) -> Self::Value {
        (self.0.value_of(), self.1.value_of())
    }
    fn derivative_of(&self, k: usize) -> Self::Value {
        (self.0.derivative_of(k), self.1.derivative_of(k))
    }
    fn inner_derivative_of(&self, k: usize, whole: &Truncation) -> Result<Self> {
        Ok((self.0.inner_derivative_of(k, whole)?, self.1.inner_derivative_of(k, whole)?))
    }
    fn is_constant(&self) -> bool {
        self.0.is_constant() && self.1.is_constant()
    }
}

/// Results that are multivectors or numbers, which the operators can multiply with blades.
pub trait MultivectorResult: JetResult + Clone {
    fn as_multivector(algebra: &GeometricAlgebra, value: Self::Value) -> Multivector;
    /// The scalar product with b.
    fn scalar_product(value: &Self::Value, b: &Multivector) -> Result<f64>;
    fn add(a: Self::Value, b: Self::Value) -> Result<Self::Value>;
    fn times(a: Self::Value, s: f64) -> Self::Value;
    /// The same operations for results that keep the derivatives of an outer operator.
    fn as_jet(algebra: &GeometricAlgebra, x: Self) -> MultivectorJet;
    fn scalar_product_of_jets(x: &Self, b: &MultivectorJet) -> Result<ScalarJet>;
    fn add_jets(a: Self, b: Self) -> Result<Self>;
    fn times_number(a: Self, s: f64) -> Self;
}
impl MultivectorResult for MultivectorJet {
    fn as_multivector(_: &GeometricAlgebra, value: Multivector) -> Multivector {
        value
    }
    fn scalar_product(value: &Multivector, b: &Multivector) -> Result<f64> {
        value.sp(b)
    }
    fn add(a: Multivector, b: Multivector) -> Result<Multivector> {
        a.add(&b)
    }
    fn times(a: Multivector, s: f64) -> Multivector {
        a.times(s)
    }
    fn as_jet(_: &GeometricAlgebra, x: Self) -> MultivectorJet {
        x
    }
    fn scalar_product_of_jets(x: &Self, b: &MultivectorJet) -> Result<ScalarJet> {
        x.sp(b)
    }
    fn add_jets(a: Self, b: Self) -> Result<Self> {
        a.add(&b)
    }
    fn times_number(a: Self, s: f64) -> Self {
        a.times(s)
    }
}
impl MultivectorResult for ScalarJet {
    fn as_multivector(algebra: &GeometricAlgebra, value: f64) -> Multivector {
        algebra.scalar(value)
    }
    fn scalar_product(value: &f64, b: &Multivector) -> Result<f64> {
        Ok(value * b.scalar_part())
    }
    fn add(a: f64, b: f64) -> Result<f64> {
        Ok(a + b)
    }
    fn times(a: f64, s: f64) -> f64 {
        a * s
    }
    fn as_jet(algebra: &GeometricAlgebra, x: Self) -> MultivectorJet {
        MultivectorJet::from_scalar_jet(algebra, &x)
    }
    fn scalar_product_of_jets(x: &Self, b: &MultivectorJet) -> Result<ScalarJet> {
        let t = x.truncation().common(b.truncation())?;
        Ok(x.embedded(&t)? * b.scalar_part())
    }
    fn add_jets(a: Self, b: Self) -> Result<Self> {
        let t = a.truncation().common(b.truncation())?;
        Ok(a.embedded(&t)? + b)
    }
    fn times_number(a: Self, s: f64) -> Self {
        a * s
    }
}

/// The point of a derivative: a [`Multivector`], or a [`MultivectorJet`] in the function of another derivative.
pub trait Point: IntoJet + Clone {
    /// A derivative of a function with the results R. For a jet it has derivatives as well.
    type Derivative<R: JetResult>;
    /// The derivatives of a function at this kind of point.
    #[doc(hidden)]
    fn part<R: JetResult>(r: &R, whole: &Truncation, k: usize) -> Result<Self::Derivative<R>>;
    #[doc(hidden)]
    fn from_result<R: MultivectorResult>(algebra: &GeometricAlgebra, d: Self::Derivative<R>) -> Self;
    /// The product of the reciprocal blade `up` with a derivative.
    #[doc(hidden)]
    fn multiply(up: &Multivector, d: &Self, product: BladeProduct) -> Result<Self>;
    #[doc(hidden)]
    fn paired<R: MultivectorResult>(up: &Multivector, d: &Self::Derivative<R>, b: &Self) -> Result<Self>;
    #[doc(hidden)]
    fn sum(a: Self, b: &Self) -> Result<Self>;
    #[doc(hidden)]
    fn zero_like(&self) -> Self;
    #[doc(hidden)]
    fn add_scaled<R: MultivectorResult>(total: Option<Self::Derivative<R>>, d: Self::Derivative<R>, s: f64) -> Result<Self::Derivative<R>>;
    #[doc(hidden)]
    fn divided(self, s: f64) -> Self;
    #[doc(hidden)]
    fn has_grade(&self, k: usize) -> bool;
    #[doc(hidden)]
    fn span(&self) -> usize;
}
/// The products of a reciprocal blade with a derivative.
#[doc(hidden)]
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum BladeProduct {
    Left,
    Right,
    Inner,
    Outer,
}
impl Point for Multivector {
    type Derivative<R: JetResult> = R::Value;
    fn part<R: JetResult>(r: &R, whole: &Truncation, k: usize) -> Result<R::Value> {
        if whole.parts().is_none() {
            return Ok(r.derivative_of(k));
        }
        let x = r.inner_derivative_of(k, whole)?;
        if !x.is_constant() {
            return value_err("the result depends on the variable of an outer derivative, whose derivatives would be lost. Pass the point as a jet.");
        }
        Ok(x.value_of())
    }
    fn from_result<R: MultivectorResult>(algebra: &GeometricAlgebra, d: R::Value) -> Self {
        R::as_multivector(algebra, d)
    }
    fn multiply(up: &Multivector, d: &Self, product: BladeProduct) -> Result<Self> {
        match product {
            BladeProduct::Left => up.gp(d),
            BladeProduct::Right => d.gp(up),
            BladeProduct::Inner => up.lcp(d),
            BladeProduct::Outer => up.op(d),
        }
    }
    fn paired<R: MultivectorResult>(up: &Multivector, d: &R::Value, b: &Self) -> Result<Self> {
        Ok(up.times(R::scalar_product(d, b)?))
    }
    fn sum(a: Self, b: &Self) -> Result<Self> {
        a.add(b)
    }
    fn zero_like(&self) -> Self {
        self.algebra().zero()
    }
    fn add_scaled<R: MultivectorResult>(total: Option<R::Value>, d: R::Value, s: f64) -> Result<R::Value> {
        let term = R::times(d, s);
        match total {
            None => Ok(term),
            Some(t) => R::add(t, term),
        }
    }
    fn divided(self, s: f64) -> Self {
        self.divide(s)
    }
    fn has_grade(&self, k: usize) -> bool {
        self.is_k_vector(k)
    }
    fn span(&self) -> usize {
        self.span_dimension()
    }
}
impl Point for MultivectorJet {
    type Derivative<R: JetResult> = R;
    fn part<R: JetResult>(r: &R, whole: &Truncation, k: usize) -> Result<R> {
        r.inner_derivative_of(k, whole)
    }
    fn from_result<R: MultivectorResult>(algebra: &GeometricAlgebra, d: R) -> Self {
        R::as_jet(algebra, d)
    }
    fn multiply(up: &Multivector, d: &Self, product: BladeProduct) -> Result<Self> {
        match product {
            BladeProduct::Left => d.constant_like(up).gp(d),
            BladeProduct::Right => d.gp(up),
            BladeProduct::Inner => d.constant_like(up).lcp(d),
            BladeProduct::Outer => d.constant_like(up).op(d),
        }
    }
    fn paired<R: MultivectorResult>(up: &Multivector, d: &R, b: &Self) -> Result<Self> {
        let s = R::scalar_product_of_jets(d, b)?;
        MultivectorJet::from_scalar_jet(up.algebra(), &s).gp(up)
    }
    fn sum(a: Self, b: &Self) -> Result<Self> {
        a.add(b)
    }
    fn zero_like(&self) -> Self {
        self.scalar_like(0.0)
    }
    fn add_scaled<R: MultivectorResult>(total: Option<R>, d: R, s: f64) -> Result<R> {
        let term = R::times_number(d, s);
        match total {
            None => Ok(term),
            Some(t) => R::add_jets(t, term),
        }
    }
    fn divided(self, s: f64) -> Self {
        self.divide(s)
    }
    fn has_grade(&self, k: usize) -> bool {
        self.is_k_vector(k)
    }
    fn span(&self) -> usize {
        self.span_dimension()
    }
}

thread_local! {
    /// The truncation of the innermost derivative that is computed now.
    static ACTIVE: RefCell<Option<Truncation>> = const { RefCell::new(None) };
}
struct Restore(Option<Truncation>);
impl Drop for Restore {
    fn drop(&mut self) {
        ACTIVE.with(|a| *a.borrow_mut() = self.0.take());
    }
}

/// The result of a function whose arguments carry derivatives in the variables of one operator.
pub(crate) struct Evaluation<R> {
    result: R,
    whole: Truncation,
}
impl<R: JetResult> Evaluation<R> {
    /// The function gets the jets `value + Σ t_k·term` with the coefficients k of a truncation. The values and the terms may carry derivatives.
    pub(crate) fn new<P: IntoJet>(f: impl FnOnce(&[MultivectorJet]) -> Result<R>, truncation: &Truncation, arguments: &[(&P, Vec<(usize, &dyn IntoJet)>)]) -> Result<Self> {
        // The function may contain the variable of an outer derivative. Its derivatives must not mix with the new ones, so the new series always goes
        // inside the series of the outer derivative.
        let saved = ACTIVE.with(|a| a.borrow().clone());
        let mut outer = saved.clone();
        for (x, terms) in arguments {
            for t in std::iter::once(x.jet_truncation()).chain(terms.iter().map(|t| t.1.jet_truncation())).flatten() {
                outer = Some(match outer {
                    None => t.clone(),
                    Some(o) => o.common(t)?,
                });
            }
        }
        let whole = match &outer {
            None => truncation.clone(),
            Some(o) => Truncation::product(o, truncation)?,
        };
        let base = outer.unwrap_or_else(|| Truncation::taylor(0));
        let step = truncation.size();
        let mut jets = Vec::with_capacity(arguments.len());
        for (x, terms) in arguments {
            let mut c = vec![x.plain_value().algebra().zero(); whole.size()];
            let mut place = |k: usize, v: &dyn IntoJet| -> Result<()> {
                for (i, part) in v.to_jet(&base)?.coefficients().iter().enumerate() {
                    c[k + i * step] = part.clone();
                }
                Ok(())
            };
            place(0, *x)?;
            for (k, v) in terms {
                place(*k, *v)?;
            }
            jets.push(MultivectorJet::new(&whole, c)?);
        }
        ACTIVE.with(|a| *a.borrow_mut() = Some(whole.clone()));
        let restore = Restore(saved);
        let result = f(&jets)?;
        drop(restore);
        Ok(Evaluation { result, whole })
    }
    /// Derivative k. If the point already had derivatives, the result has them too.
    pub(crate) fn derivative<P: Point>(&self, k: usize) -> Result<P::Derivative<R>> {
        P::part(&self.result, &self.whole, k)
    }
}

// ------------------------------------------------------------------------------------------------- differentials

/// `A ∗ ∂F(X)`, the derivative of F at X in the direction A.
pub fn differential<P: Point, R: JetResult>(f: impl Fn(&MultivectorJet) -> Result<R>, x: &P, a: &P) -> Result<P::Derivative<R>> {
    Ok(value_and_differential(f, x, a)?.1)
}
/// `(F(X), A ∗ ∂F(X))` from one evaluation of F.
pub fn value_and_differential<P: Point, R: JetResult>(f: impl Fn(&MultivectorJet) -> Result<R>, x: &P, a: &P) -> Result<(P::Derivative<R>, P::Derivative<R>)> {
    let r = Evaluation::new(|y| f(&y[0]), &Truncation::taylor(1), &[(x, vec![(1, a)])])?;
    Ok((r.derivative::<P>(0)?, r.derivative::<P>(1)?))
}
/// The value and the derivative of a function of several multivectors, each with its own direction.
pub fn value_and_differential_of_several<P: Point, R: JetResult>(
    f: impl Fn(&[MultivectorJet]) -> Result<R>, xs: &[P], directions: &[P],
) -> Result<(P::Derivative<R>, P::Derivative<R>)> {
    if xs.len() != directions.len() {
        return value_err("each argument needs a direction");
    }
    let arguments: Vec<_> = xs.iter().zip(directions).map(|(x, a)| (x, vec![(1, a as &dyn IntoJet)])).collect();
    let r = Evaluation::new(f, &Truncation::taylor(1), &arguments)?;
    Ok((r.derivative::<P>(0)?, r.derivative::<P>(1)?))
}
/// `(A ∗ ∂)^order F(X)`, the derivative of the given order along one direction.
pub fn higher_differential<P: Point, R: JetResult>(f: impl Fn(&MultivectorJet) -> Result<R>, x: &P, a: &P, order: usize) -> Result<P::Derivative<R>> {
    let terms: Vec<(usize, &dyn IntoJet)> = if order > 0 { vec![(1, a)] } else { vec![] };
    Evaluation::new(|y| f(&y[0]), &Truncation::taylor(order), &[(x, terms)])?.derivative::<P>(order)
}
/// `A_1∗∂ A_2∗∂ … F(X)` for different directions.
pub fn mixed_differential<P: Point, R: JetResult>(f: impl Fn(&MultivectorJet) -> Result<R>, x: &P, directions: &[P]) -> Result<P::Derivative<R>> {
    let truncation = Truncation::multilinear(directions.len())?;
    let terms = directions.iter().enumerate().map(|(i, d)| (1 << i, d as &dyn IntoJet)).collect();
    Evaluation::new(|y| f(&y[0]), &truncation, &[(x, terms)])?.derivative::<P>(truncation.size() - 1)
}
/// `F_AB(X) = B∗∂ A∗∂ F(X)`. It is symmetric in A and B.
pub fn second_differential<P: Point, R: JetResult>(f: impl Fn(&MultivectorJet) -> Result<R>, x: &P, a: &P, b: &P) -> Result<P::Derivative<R>> {
    mixed_differential(f, x, &[a.clone(), b.clone()])
}

// ------------------------------------------------------------------------------------ the multivector derivative

/// The metric that gives the reciprocal vectors of a derivative.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Pairing {
    /// The metric of the algebra. It must not be degenerate on the space of the variable.
    #[default]
    Metric,
    /// The Euclidean metric, which works for every algebra. The products still use the metric of the algebra.
    Euclidean,
}
/// The side of the reciprocal blades in [`derivative`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Side {
    #[default]
    Left,
    Right,
}
/// The part of the geometric product in [`vector_derivative`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Part {
    #[default]
    Full,
    /// `∂·F`, the left contraction.
    Inner,
    /// `∂∧F`.
    Outer,
}

/// The space of the variable of a derivative.
#[derive(Clone, Debug, Default)]
pub struct Variable {
    /// Only these grades; `None` means all.
    pub grades: Option<Vec<usize>>,
    /// Only the subspace of this blade.
    pub within: Option<Multivector>,
    /// The dimension, for an algebra without a fixed one.
    pub n: Option<usize>,
    pub pairing: Pairing,
}
impl Variable {
    /// Any multivector.
    pub fn all() -> Self {
        Self::default()
    }
    /// A k-vector.
    pub fn grade(k: usize) -> Self {
        Self::grades(&[k])
    }
    pub fn grades(ks: &[usize]) -> Self {
        Variable { grades: Some(ks.to_vec()), ..Self::default() }
    }
    pub fn within(mut self, blade: &Multivector) -> Self {
        self.within = Some(blade.clone());
        self
    }
    pub fn dimension(mut self, n: usize) -> Self {
        self.n = Some(n);
        self
    }
    pub fn pairing(mut self, pairing: Pairing) -> Self {
        self.pairing = pairing;
        self
    }
    fn vector(&self) -> Self {
        Variable { grades: Some(vec![1]), ..self.clone() }
    }
}

fn dimension<P: Point>(x: &P, n: Option<usize>) -> Result<usize> {
    let d = x.plain_value().algebra().dimension();
    let Some(n) = n.or(d) else { return value_err("the algebra has no fixed dimension; pass n") };
    if d.is_some_and(|d| n > d) || x.span() > n {
        return value_err(format!("the dimension {n} does not fit the multivector and its algebra"));
    }
    Ok(n)
}

fn gram(algebra: &GeometricAlgebra, frame: &Mat, pairing: Pairing) -> Result<Mat> {
    Ok(match pairing {
        Pairing::Euclidean => frame.transpose() * frame,
        Pairing::Metric => frame.transpose() * algebra.metric_matrix(Some(frame.nrows()))? * frame,
    })
}
/// Vectors a_i and their reciprocal vectors a^i, as columns.
fn frames(algebra: &GeometricAlgebra, n: usize, v: &Variable) -> Result<(Mat, Mat)> {
    let mut frame = match &v.within {
        None => mat::eye(n),
        Some(blade) => blade_factors(blade, 1e-10)?.1,
    };
    if frame.nrows() < n {
        frame = mat::vstack(&[&frame, &Mat::zeros(n - frame.nrows(), frame.ncols())], frame.ncols());
    }
    if frame.ncols() == 0 {
        return Ok((frame.clone(), frame));
    }
    let gram = gram(algebra, &frame, v.pairing)?;
    let s = mat::singular_values(&gram);
    if !(s[s.len() - 1] > 1e-12 * s[0]) {
        return value_err(
            "the derivative needs reciprocal vectors, which a degenerate metric does not have. Use differential() or jacobian(), or Pairing::Euclidean.",
        );
    }
    let reciprocal = mat::solve(&gram, &frame.transpose())?.transpose();
    Ok((frame, reciprocal))
}

fn grade_list(d: usize, v: &Variable) -> Vec<usize> {
    match &v.grades {
        None => (0..=d).collect(),
        Some(ks) => {
            let mut ks = ks.clone();
            ks.sort_unstable();
            ks.dedup();
            ks
        }
    }
}
/// The index lists of k different numbers below n in ascending order.
pub(crate) fn combinations(n: usize, k: usize) -> Vec<Vec<usize>> {
    let mut out = vec![vec![]];
    for step in 0..k {
        out = out.into_iter().flat_map(|c: Vec<usize>| {
            let first = c.last().map_or(0, |l| l + 1);
            (first..(n + step + 1).saturating_sub(k)).map(move |i| {
                let mut next = c.clone();
                next.push(i);
                next
            })
        }).collect();
    }
    if k > n { vec![] } else { out }
}

type BladePairs = Vec<(Multivector, Multivector)>;

fn blade_pairs(algebra: &GeometricAlgebra, n: usize, ks: &[usize], frame: &Mat, reciprocal: &Mat) -> Result<BladePairs> {
    let (lower, upper) = (algebra.vectors(frame)?, algebra.vectors(reciprocal)?);
    let mut out = vec![];
    for &k in ks {
        if k > n {
            return value_err(format!("there is no grade {k} in dimension {n}"));
        }
        for index in combinations(frame.ncols(), k) {
            let (mut low, mut up) = (algebra.scalar(1.0), algebra.scalar(1.0));
            for i in index {
                low = low.op(&lower[i])?;
                up = upper[i].op(&up)?;
            }
            out.push((low, up));
            if out.len() > MAX_BLADES {
                return value_err(format!("the variable has more than {MAX_BLADES} components; restrict its grades"));
            }
        }
    }
    Ok(out)
}

/// The basis blades `a_J` of the space of a multivector variable, each with its reciprocal blade `a^J`, so that `a^J ∗ a_K` is 1
/// for J = K and 0 otherwise.
pub fn basis_and_reciprocals(algebra: impl Into<GeometricAlgebra>, n: usize, variable: &Variable) -> Result<BladePairs> {
    let algebra = algebra.into();
    let (frame, reciprocal) = frames(&algebra, n, variable)?;
    blade_pairs(&algebra, n, &grade_list(frame.ncols(), variable), &frame, &reciprocal)
}

/// Basis blades and reciprocal blades for a sum over a basis, which does not depend on the choice of the basis.
///
/// If the metric is not diagonal and nearly degenerate, the reciprocal vectors are nearly parallel, and their outer products
/// lose digits. An orthogonal frame avoids this. `products` is the number of reciprocal blades that the sum multiplies.
fn summation_basis(algebra: &GeometricAlgebra, n: usize, variable: &Variable, products: usize) -> Result<BladePairs> {
    let (mut frame, mut reciprocal) = frames(algebra, n, variable)?;
    let ks = grade_list(frame.ncols(), variable);
    if ks.iter().copied().max().unwrap_or(0) * products > 1 {
        let g = gram(algebra, &frame, variable.pairing)?;
        if (0..g.nrows()).any(|i| (0..g.ncols()).any(|j| i != j && g[(i, j)] != 0.0)) {
            let (sizes, axes) = mat::eigh(&g);
            frame *= axes;
            reciprocal = Mat::from_fn(n, frame.ncols(), |i, j| frame[(i, j)] / sizes[j]);
        }
    }
    blade_pairs(algebra, n, &ks, &frame, &reciprocal)
}

/// The derivatives of F along several directions, from one evaluation.
pub(crate) fn directional<P: Point, R: JetResult>(f: impl Fn(&MultivectorJet) -> Result<R>, x: &P, directions: &[Multivector]) -> Result<Vec<P::Derivative<R>>> {
    if directions.is_empty() {
        return Ok(vec![]);
    }
    let terms = directions.iter().enumerate().map(|(i, d)| (i + 1, d as &dyn IntoJet)).collect();
    let r = Evaluation::new(|y| f(&y[0]), &Truncation::directions(directions.len()), &[(x, terms)])?;
    (1..=directions.len()).map(|k| r.derivative::<P>(k)).collect()
}

fn sum_over_basis<P: Point, R: MultivectorResult>(
    f: impl Fn(&MultivectorJet) -> Result<R>, x: &P, variable: &Variable, term: impl Fn(&Multivector, P::Derivative<R>) -> Result<P>,
) -> Result<P> {
    let basis = summation_basis(x.plain_value().algebra(), dimension(x, variable.n)?, variable, 1)?;
    let low: Vec<Multivector> = basis.iter().map(|b| b.0.clone()).collect();
    let mut total = x.zero_like();
    for ((_, up), d) in basis.iter().zip(directional(f, x, &low)?) {
        total = P::sum(total, &term(up, d)?)?;
    }
    Ok(total)
}

/// The multivector derivative `∂F(X) = Σ a^J (a_J ∗ ∂F)`.
///
/// The result depends on the space that X can vary in, see [`Variable`]. [`Side::Right`] puts the reciprocal blades to the right
/// of F, which is `Ḟ ∂̇`. A degenerate metric has no reciprocal vectors, which is an error; [`Pairing::Euclidean`] uses those of
/// the Euclidean metric instead.
pub fn derivative<P: Point, R: MultivectorResult>(f: impl Fn(&MultivectorJet) -> Result<R>, x: &P, variable: &Variable, side: Side) -> Result<P> {
    let product = if side == Side::Left { BladeProduct::Left } else { BladeProduct::Right };
    sum_over_basis(f, x, variable, |up, d| P::multiply(up, &P::from_result::<R>(up.algebra(), d), product))
}
/// `∂F(x)` for a vector variable, or its inner or outer part. The grades in `variable` are not used.
pub fn vector_derivative<P: Point, R: MultivectorResult>(f: impl Fn(&MultivectorJet) -> Result<R>, x: &P, part: Part, variable: &Variable) -> Result<P> {
    if !x.has_grade(1) {
        return value_err("x must be a vector");
    }
    let product = match part {
        Part::Full => BladeProduct::Left,
        Part::Inner => BladeProduct::Inner,
        Part::Outer => BladeProduct::Outer,
    };
    sum_over_basis(f, x, &variable.vector(), |up, d| P::multiply(up, &P::from_result::<R>(up.algebra(), d), product))
}
/// `∂φ(x)` of a function with real values and a vector variable.
pub fn gradient<P: Point>(f: impl Fn(&MultivectorJet) -> Result<ScalarJet>, x: &P, variable: &Variable) -> Result<P> {
    vector_derivative(f, x, Part::Full, variable)
}
/// `∂·F(x)`, by the left contraction. It lowers every grade by one.
pub fn divergence<P: Point, R: MultivectorResult>(f: impl Fn(&MultivectorJet) -> Result<R>, x: &P, variable: &Variable) -> Result<P> {
    vector_derivative(f, x, Part::Inner, variable)
}
/// `∂∧F(x)`. It raises every grade by one.
pub fn curl<P: Point, R: MultivectorResult>(f: impl Fn(&MultivectorJet) -> Result<R>, x: &P, variable: &Variable) -> Result<P> {
    vector_derivative(f, x, Part::Outer, variable)
}
/// `∂²F(x)` for a vector variable. It keeps the grades of F.
pub fn laplacian<P: Point, R: MultivectorResult>(f: impl Fn(&MultivectorJet) -> Result<R>, x: &P, variable: &Variable) -> Result<P::Derivative<R>> {
    if !x.has_grade(1) {
        return value_err("x must be a vector");
    }
    let algebra = x.plain_value().algebra();
    let (frame, reciprocal) = frames(algebra, dimension(x, variable.n)?, variable)?;
    // ∂² = Σ g^{ij} a_i·∂ a_j·∂. In the eigenvectors of g^{ij} only second derivatives along one direction are left.
    let (weights, vectors) = mat::eigh(&gram(algebra, &reciprocal, variable.pairing)?);
    let directions = frame * vectors;
    let mut total = None;
    for (j, w) in weights.iter().enumerate() {
        let u = algebra.vector(directions.column(j).as_slice())?;
        let r = Evaluation::new(|y| f(&y[0]), &Truncation::taylor(2), &[(x, vec![(1, &u as &dyn IntoJet)])])?;
        total = Some(P::add_scaled::<R>(total, r.derivative::<P>(2)?, *w)?);
    }
    total.map_or_else(|| value_err("the Laplacian needs at least one dimension"), Ok)
}
/// The adjoint `F̄(B) = ∂F ∗ B` of the differential, for which `B ∗ F(A) = F̄(B) ∗ A`.
pub fn adjoint<P: Point, R: MultivectorResult>(f: impl Fn(&MultivectorJet) -> Result<R>, x: &P, b: &P, variable: &Variable) -> Result<P> {
    sum_over_basis(f, x, variable, |up, d| P::paired::<R>(up, &d, b))
}

/// `(1/r!) ∂_r ∧ … ∧ ∂_1 F(a_1, …, a_r)` of a function of r vectors.
///
/// For `F = L(a_1 ∧ … ∧ a_r)` with a linear L, this is the derivative of L by an r-vector. The cost grows as n^r.
pub fn simplicial_derivative<P: Point, R: MultivectorResult>(f: impl Fn(&[MultivectorJet]) -> Result<R>, vectors: &[P], n: Option<usize>, pairing: Pairing) -> Result<P> {
    let r = vectors.len();
    if r == 0 {
        return value_err("the function needs at least one vector");
    }
    let algebra = vectors[0].plain_value().algebra();
    let n = dimension(&vectors[0], n)?;
    let basis = summation_basis(algebra, n, &Variable::grade(1).pairing(pairing), r)?;
    let truncation = Truncation::multilinear(r)?;
    let mut total = vectors[0].zero_like();
    let mut index = vec![0usize; r];
    'all: loop {
        if (0..r).all(|i| !index[..i].contains(&index[i])) {
            // Equal indices would give the outer product of equal reciprocal vectors, which is zero.
            let mut arguments = Vec::with_capacity(r);
            let mut up = algebra.scalar(1.0);
            for (i, &j) in index.iter().enumerate() {
                arguments.push((&vectors[i], vec![(1 << i, &basis[j].0 as &dyn IntoJet)]));
                up = basis[j].1.op(&up)?;
            }
            let d = Evaluation::new(&f, &truncation, &arguments)?.derivative::<P>(truncation.size() - 1)?;
            total = P::sum(total, &P::multiply(&up, &P::from_result::<R>(algebra, d), BladeProduct::Left)?)?;
        }
        for i in (0..r).rev() {
            index[i] += 1;
            if index[i] < n {
                continue 'all;
            }
            index[i] = 0;
        }
        break;
    }
    Ok(total.divided((1..=r).map(|i| i as f64).product()))
}

/// The matrix of a differential. `matrix[(i, j)]` is the coefficient of `output_blades[i]` in the derivative along
/// `input_blades[j]`. Blades are lists of basis indices.
#[derive(Clone, Debug)]
pub struct Jacobian {
    pub matrix: Mat,
    pub output_blades: Vec<Vec<usize>>,
    pub input_blades: Vec<Vec<usize>>,
}

/// The matrix of the differential in the basis blades of the given grades (`None`: all). It exists for every metric.
pub fn jacobian<R: MultivectorResult>(
    f: impl Fn(&MultivectorJet) -> Result<R>, x: &Multivector, grades: Option<&[usize]>, output_grades: Option<&[usize]>, n: Option<usize>,
) -> Result<Jacobian> {
    let n = dimension(x, n)?;
    let blades = |g: Option<&[usize]>| -> Vec<Vec<usize>> {
        let v = Variable { grades: g.map(<[usize]>::to_vec), ..Variable::default() };
        grade_list(n, &v).into_iter().flat_map(|k| combinations(n, k)).collect()
    };
    let (inputs, outputs) = (blades(grades), blades(output_grades));
    if inputs.len() > MAX_BLADES {
        return value_err(format!("the variable has more than {MAX_BLADES} components; restrict its grades"));
    }
    let directions = inputs.iter().map(|c| x.algebra().blade_term(c, 1.0)).collect::<Result<Vec<_>>>()?;
    let columns = directional(f, x, &directions)?;
    let position = outputs.iter().enumerate().map(|(i, c)| Ok((blade_of(c)?.1, i))).collect::<Result<std::collections::HashMap<_, _>>>()?;
    let mut m = Mat::zeros(outputs.len(), inputs.len());
    for (j, d) in columns.into_iter().enumerate() {
        for &(b, v) in R::as_multivector(x.algebra(), d).terms() {
            match position.get(&b) {
                Some(&i) => m[(i, j)] = v,
                None if output_grades.is_none() => return value_err(format!("the result has the blade {:?} outside dimension {n}", indices_of(b))),
                None => {}
            }
        }
    }
    Ok(Jacobian { matrix: m, output_blades: outputs, input_blades: inputs })
}
