//! Multivectors that carry their derivatives (port of `calculus/multivector_jet.py`).
use std::borrow::Cow;

use super::scalar_jet::ScalarJet;
use super::truncation::Truncation;
use crate::algebra::{indices_of, Blade, GeometricAlgebra, Multivector, Product};
use crate::error::{runtime_err, value_err, Result};
use crate::tolerances::MACHINE_EPSILON;

/// An immutable multivector with its derivatives, stored as the coefficients of a truncated series.
///
/// The methods are those of [`Multivector`]. The products follow the product rule `A∗∂(FG) = (A∗∂F)G + F(A∗∂G)`, with the
/// order of the factors kept. Results that are numbers are [`ScalarJet`] objects.
#[derive(Clone, Debug, PartialEq)]
pub struct MultivectorJet {
    truncation: Truncation,
    c: Vec<Multivector>,
}

/// Multivectors and jets, as factors of a product with a jet.
pub trait IntoJet {
    /// This object as a jet with the given truncation, which must begin with its own. The other derivatives are zero.
    fn to_jet(&self, truncation: &Truncation) -> Result<MultivectorJet>;
    /// The truncation of a jet.
    fn jet_truncation(&self) -> Option<&Truncation>;
    /// The value without derivatives.
    fn plain_value(&self) -> &Multivector;
}
impl IntoJet for Multivector {
    fn to_jet(&self, truncation: &Truncation) -> Result<MultivectorJet> {
        Ok(MultivectorJet::constant(truncation, self))
    }
    fn jet_truncation(&self) -> Option<&Truncation> {
        None
    }
    fn plain_value(&self) -> &Multivector {
        self
    }
}
impl IntoJet for MultivectorJet {
    fn to_jet(&self, truncation: &Truncation) -> Result<MultivectorJet> {
        if self.truncation == *truncation {
            return Ok(self.clone());
        }
        let stride = self.truncation.stride_in(truncation);
        if stride == 0 {
            return value_err("the jets have different truncations");
        }
        let mut c = vec![self.algebra().zero(); truncation.size()];
        for (i, v) in self.c.iter().enumerate() {
            c[i * stride] = v.clone();
        }
        Ok(MultivectorJet { truncation: truncation.clone(), c })
    }
    fn jet_truncation(&self) -> Option<&Truncation> {
        Some(&self.truncation)
    }
    fn plain_value(&self) -> &Multivector {
        &self.c[0]
    }
}

macro_rules! bilinear {
    ($($(#[$doc:meta])* $name:ident),* $(,)?) => {$(
        $(#[$doc])*
        pub fn $name(&self, other: &impl IntoJet) -> Result<Self> {
            self.bilinear(other, |a, b| a.$name(b))
        }
    )*};
}
macro_rules! linear {
    ($($name:ident),*) => {$(
        pub fn $name(&self) -> Self {
            self.wrapped(self.c.iter().map(|x| x.$name()).collect())
        }
    )*};
}

impl MultivectorJet {
    pub fn new(truncation: &Truncation, coefficients: Vec<Multivector>) -> Result<Self> {
        if coefficients.len() != truncation.size() {
            return value_err(format!("expected {} coefficients, got {}", truncation.size(), coefficients.len()));
        }
        if coefficients.iter().any(|x| x.algebra() != coefficients[0].algebra()) {
            return value_err("multivectors belong to different algebras");
        }
        Ok(MultivectorJet { truncation: truncation.clone(), c: coefficients })
    }
    /// A multivector whose derivatives are zero.
    pub fn constant(truncation: &Truncation, value: &Multivector) -> Self {
        let mut c = vec![value.algebra().zero(); truncation.size()];
        c[0] = value.clone();
        MultivectorJet { truncation: truncation.clone(), c }
    }
    /// `value + t·direction` up to the given order in t.
    pub fn variable(value: &Multivector, direction: &Multivector, order: usize) -> Result<Self> {
        let mut c = vec![value.algebra().zero(); order + 1];
        c[0] = value.clone();
        if order > 0 {
            c[1] = direction.clone();
        }
        Self::new(&Truncation::taylor(order), c)
    }
    /// `value + Σ t_i·directions[i]` to first order.
    pub fn from_directions(value: &Multivector, directions: &[Multivector]) -> Result<Self> {
        let mut c = vec![value.clone()];
        c.extend_from_slice(directions);
        Self::new(&Truncation::directions(directions.len()), c)
    }
    /// The jet of a number as a multivector of grade 0.
    pub fn from_scalar_jet(algebra: impl Into<GeometricAlgebra>, x: &ScalarJet) -> Self {
        let algebra = algebra.into();
        MultivectorJet { truncation: x.truncation().clone(), c: x.coefficients().iter().map(|&v| algebra.scalar(v)).collect() }
    }

    /// `Σ numbers[i]·multivectors[i]`, such as a point from its coordinates in a frame.
    pub fn combination(numbers: &[ScalarJet], multivectors: &[Multivector]) -> Result<Self> {
        if numbers.is_empty() || numbers.len() != multivectors.len() {
            return value_err("expected one multivector for each number");
        }
        let mut total: Option<Self> = None;
        for (x, a) in numbers.iter().zip(multivectors) {
            let term = MultivectorJet { truncation: x.truncation().clone(), c: x.coefficients().iter().map(|&v| a.times(v)).collect() };
            total = Some(match total {
                None => term,
                Some(t) => t.add(&term)?,
            });
        }
        Ok(total.unwrap())
    }

    fn wrapped(&self, c: Vec<Multivector>) -> Self {
        MultivectorJet { truncation: self.truncation.clone(), c }
    }
    pub fn truncation(&self) -> &Truncation {
        &self.truncation
    }
    pub fn coefficients(&self) -> &[Multivector] {
        &self.c
    }
    pub fn value(&self) -> &Multivector {
        &self.c[0]
    }
    pub fn algebra(&self) -> &GeometricAlgebra {
        self.c[0].algebra()
    }
    /// Derivative number k: the k-th derivative of a Taylor jet, or the derivative along direction k.
    pub fn derivative(&self, k: usize) -> Multivector {
        let factor = self.truncation.factors()[k];
        if factor == 1.0 { self.c[k].clone() } else { self.c[k].times(factor) }
    }
    /// Derivative k of the inner series of a [`Truncation::product`], as a series in the outer variables.
    pub fn inner_derivative(&self, k: usize) -> Result<Self> {
        let Some((outer, inner)) = self.truncation.parts() else { return value_err("the jet has no inner series") };
        let factor = inner.factors()[k];
        let c = self.c.iter().skip(k).step_by(inner.size()).map(|v| if factor == 1.0 { v.clone() } else { v.times(factor) }).collect();
        Ok(MultivectorJet { truncation: outer.clone(), c })
    }
    /// Whether the value and the derivatives have only this grade.
    pub fn is_k_vector(&self, grade: usize) -> bool {
        self.c.iter().all(|x| x.is_k_vector(grade))
    }
    /// The number of basis vectors that the value and the derivatives need.
    pub fn span_dimension(&self) -> usize {
        self.c.iter().map(Multivector::span_dimension).max().unwrap_or(0)
    }
    /// A multivector with zero derivatives and the truncation of this jet.
    pub fn constant_like(&self, value: &Multivector) -> Self {
        Self::constant(&self.truncation, value)
    }
    /// A number with zero derivatives, as a multivector with the truncation of this jet.
    pub fn scalar_like(&self, value: f64) -> Self {
        self.constant_like(&self.algebra().scalar(value))
    }
    /// The coefficient of one basis blade.
    pub fn get(&self, indices: &[usize]) -> ScalarJet {
        ScalarJet::wrap(&self.truncation, self.c.iter().map(|x| x.get(indices)).collect())
    }
    pub fn scalar_part(&self) -> ScalarJet {
        ScalarJet::wrap(&self.truncation, self.c.iter().map(|x| x.scalar_part()).collect())
    }

    // ---------------------------------------------------------------- linear maps

    /// The image under a fixed **linear** map. The map is applied to every coefficient, so the result is wrong for a function
    /// that is not linear.
    pub fn map(&self, linear: impl Fn(&Multivector) -> Result<Multivector>) -> Result<Self> {
        Ok(self.wrapped(self.c.iter().map(linear).collect::<Result<_>>()?))
    }
    pub fn grade(&self, k: usize) -> Self {
        self.wrapped(self.c.iter().map(|x| x.grade(k)).collect())
    }
    linear!(even_part, odd_part, reverse, grade_involution, clifford_conjugate, neg);
    pub fn dual(&self, n: Option<usize>) -> Result<Self> {
        self.map(|x| x.dual(n))
    }
    pub fn undual(&self, n: Option<usize>) -> Result<Self> {
        self.map(|x| x.undual(n))
    }
    pub fn edual(&self, n: Option<usize>) -> Result<Self> {
        self.map(|x| x.edual(n))
    }
    pub fn eundual(&self, n: Option<usize>) -> Result<Self> {
        self.map(|x| x.eundual(n))
    }

    // ------------------------------------------------------------------- products

    /// Both factors with the same truncation.
    fn aligned<'a>(&'a self, other: &impl IntoJet) -> Result<(Cow<'a, Self>, Self)> {
        match other.jet_truncation() {
            Some(t) if *t != self.truncation => {
                let t = self.truncation.common(t)?;
                Ok((Cow::Owned(self.to_jet(&t)?), other.to_jet(&t)?))
            }
            _ => Ok((Cow::Borrowed(self), other.to_jet(&self.truncation)?)),
        }
    }

    /// Any product that is linear in both factors, by the product rule.
    pub fn bilinear(&self, other: &impl IntoJet, product: impl Fn(&Multivector, &Multivector) -> Result<Multivector>) -> Result<Self> {
        let (this, o) = self.aligned(other)?;
        if o.algebra() != this.algebra() {
            return value_err("multivectors belong to different algebras");
        }
        let mut out = Vec::with_capacity(this.c.len());
        for pairs in this.truncation.pairs() {
            let mut terms = vec![];
            let mut single = None;
            for &(i, j) in pairs {
                if !this.c[i].is_zero() && !o.c[j].is_zero() {
                    if let Some(first) = single.replace(product(&this.c[i], &o.c[j])?) {
                        terms.extend(first.terms().iter().copied());
                    }
                }
            }
            out.push(match single {
                None => this.algebra().zero(),
                Some(last) if terms.is_empty() => last,
                Some(last) => {
                    terms.extend(last.terms().iter().copied());
                    this.algebra().multivector_from_terms(terms)?
                }
            });
        }
        Ok(this.wrapped(out))
    }
    fn scalar_bilinear(&self, other: &impl IntoJet, kind: Product, euclidean: bool) -> Result<ScalarJet> {
        let (this, o) = self.aligned(other)?;
        let c = this.truncation.pairs().iter().map(|pairs| pairs.iter().map(|&(i, j)| Ok(this.c[i].product(kind, &o.c[j], euclidean)?.scalar_part())).sum());
        Ok(ScalarJet::wrap(&this.truncation, c.collect::<Result<_>>()?))
    }
    bilinear!(
        /// Geometric product.
        gp,
        /// Outer product.
        op,
        /// Left contraction.
        lcp,
        /// Right contraction.
        rcp, fdp, hip, cp, acp, egp, elcp, ercp, efdp, ehip, ecp, eacp
    );
    /// Scalar product.
    pub fn sp(&self, other: &impl IntoJet) -> Result<ScalarJet> {
        self.scalar_bilinear(other, Product::Sp, false)
    }
    /// Scalar product in the Euclidean metric.
    pub fn esp(&self, other: &impl IntoJet) -> Result<ScalarJet> {
        self.scalar_bilinear(other, Product::Sp, true)
    }
    pub fn add(&self, other: &impl IntoJet) -> Result<Self> {
        let (this, o) = self.aligned(other)?;
        Ok(this.wrapped(this.c.iter().zip(&o.c).map(|(a, b)| a.add(b)).collect::<Result<_>>()?))
    }
    pub fn sub(&self, other: &impl IntoJet) -> Result<Self> {
        let (this, o) = self.aligned(other)?;
        Ok(this.wrapped(this.c.iter().zip(&o.c).map(|(a, b)| a.sub(b)).collect::<Result<_>>()?))
    }
    pub fn add_scalar(&self, s: f64) -> Self {
        let mut r = self.clone();
        r.c[0] = r.c[0].add_scalar(s);
        r
    }
    pub fn times(&self, s: f64) -> Self {
        self.wrapped(self.c.iter().map(|x| x.times(s)).collect())
    }
    pub fn divide(&self, s: f64) -> Self {
        self.wrapped(self.c.iter().map(|x| x.divide(s)).collect())
    }
    /// The product with a number that carries derivatives.
    pub fn times_jet(&self, s: &ScalarJet) -> Result<Self> {
        self.gp(&Self::from_scalar_jet(self.algebra(), s))
    }
    pub fn divide_jet(&self, s: &ScalarJet) -> Result<Self> {
        let mut r = self.times_jet(&s.recip())?;
        r.c[0] = self.c[0].divide(s.value());
        Ok(r)
    }

    // ---------------------------------------------------------------------- norms

    /// `X ∗ ~X` in the metric.
    pub fn norm_squared(&self) -> Result<ScalarJet> {
        self.sp(&self.reverse())
    }
    /// `sqrt(|X ∗ ~X|)`. It has no derivative at a null multivector, which is an error.
    pub fn norm(&self) -> Result<ScalarJet> {
        let s = self.norm_squared()?;
        if s.value() == 0.0 {
            return value_err("the norm has no derivative at a null multivector");
        }
        Ok(s.abs().sqrt())
    }
    /// The sum of the squared coefficients.
    pub fn enorm_squared(&self) -> Result<ScalarJet> {
        self.esp(&self.reverse())
    }
    /// The Euclidean norm of the coefficients.
    pub fn enorm(&self) -> Result<ScalarJet> {
        Ok(self.enorm_squared()?.sqrt())
    }
    pub fn normalized(&self) -> Result<Self> {
        self.divide_jet(&self.norm()?)
    }
    pub fn enormalized(&self) -> Result<Self> {
        self.divide_jet(&self.enorm()?)
    }

    // --------------------------------------------------------- inverses and powers

    /// `~X / (X ∗ ~X)`. This is the inverse only while X stays a versor or a blade; use [`inverse`](Self::inverse) if the
    /// derivatives point out of the set of versors.
    pub fn versor_inverse(&self) -> Result<Self> {
        let s = self.norm_squared()?;
        if s.value() == 0.0 {
            return value_err("a null multivector has no inverse of this kind");
        }
        self.reverse().divide_jet(&s)
    }
    pub fn hermitian_inverse(&self) -> Result<Self> {
        self.reverse().divide_jet(&self.enorm_squared()?)
    }
    /// The inverse Y of any invertible multivector, with the derivatives from `(XY)' = 0`.
    pub fn inverse(&self) -> Result<Self> {
        let y0 = self.c[0].inverse()?;
        let mut y = vec![y0.clone()];
        for pairs in &self.truncation.pairs()[1..] {
            let mut total = self.algebra().zero();
            for &(i, j) in pairs {
                if i > 0 && !self.c[i].is_zero() {
                    total = total.add(&self.c[i].gp(&y[j])?)?;
                }
            }
            y.push(y0.gp(&total)?.neg());
        }
        Ok(self.wrapped(y))
    }
    pub fn powi(&self, n: i32) -> Result<Self> {
        let mut base = if n >= 0 { self.clone() } else { self.inverse()? };
        let mut n = n.unsigned_abs();
        let mut result = self.scalar_like(1.0);
        while n > 0 {
            if n & 1 == 1 {
                result = result.gp(&base)?;
            }
            n >>= 1;
            if n > 0 {
                base = base.gp(&base)?;
            }
        }
        Ok(result)
    }

    // ------------------------------------------------------------------ functions

    /// The exponential for the geometric product. Its derivatives are right for arguments that do not commute with their
    /// derivatives.
    pub fn exp(&self) -> Result<Self> {
        let s = self.scalar_part();
        let x = self.sub(&Self::from_scalar_jet(self.algebra(), &s))?;
        let m = x.c[0].enorm();
        if !m.is_finite() {
            return value_err("the exponential needs finite coefficients");
        }
        let halvings = if m > 0.5 { (2.0 * m).log2().ceil().max(0.0) as i32 } else { 0 };
        let mut r = x.times(0.5f64.powi(halvings)).power_series(0, 1, |n| 1.0 / n)?;
        for _ in 0..halvings {
            r = r.gp(&r)?;
        }
        r = r.times_jet(&s.exp())?;
        r.c[0] = self.c[0].exp()?;
        Ok(r)
    }
    fn power_series(&self, first: usize, step: usize, ratio: impl Fn(f64) -> f64) -> Result<Self> {
        let base = if step == 1 { self.clone() } else { self.gp(self)? };
        let mut power = if first == 0 { self.scalar_like(1.0) } else { self.clone() };
        let mut c = 1.0;
        let mut total = power.clone();
        for n in 1..=300 {
            c *= ratio(n as f64);
            power = base.gp(&power)?;
            let term = power.times(c);
            total = total.add(&term)?;
            if term.c.iter().zip(&total.c).all(|(t, s)| t.enorm() <= 1e-3 * MACHINE_EPSILON * s.enorm()) {
                return Ok(total);
            }
        }
        runtime_err("the power series did not converge")
    }
    pub fn sin(&self) -> Result<Self> {
        self.power_series(1, 2, |n| -1.0 / (2.0 * n * (2.0 * n + 1.0)))
    }
    pub fn cos(&self) -> Result<Self> {
        self.power_series(0, 2, |n| -1.0 / ((2.0 * n - 1.0) * 2.0 * n))
    }
    pub fn sinh(&self) -> Result<Self> {
        self.power_series(1, 2, |n| 1.0 / (2.0 * n * (2.0 * n + 1.0)))
    }
    pub fn cosh(&self) -> Result<Self> {
        self.power_series(0, 2, |n| 1.0 / ((2.0 * n - 1.0) * 2.0 * n))
    }
}

/// `V X̂ V⁻¹` (`V X V⁻¹` for an even V), where both the versor and the multivector are jets. Use
/// [`MultivectorJet::constant_like`] for a factor that does not change.
pub fn versor_map(versor: &MultivectorJet, x: &MultivectorJet) -> Result<MultivectorJet> {
    if !(versor.value().is_even() || versor.value().is_odd()) {
        return value_err("a versor is even or odd");
    }
    let x = if versor.value().is_odd() { x.grade_involution() } else { x.clone() };
    versor.gp(&x)?.gp(&versor.versor_inverse()?)
}

/// The outermorphism that maps the basis vector i to `images[i]`, applied to x. This differentiates with respect to the linear
/// map as well. The images may belong to another algebra than x.
pub fn outermorphism(images: &[MultivectorJet], x: &MultivectorJet) -> Result<MultivectorJet> {
    fn image(images: &[MultivectorJet], cache: &mut std::collections::HashMap<Blade, MultivectorJet>, blade: Blade) -> Result<MultivectorJet> {
        if let Some(found) = cache.get(&blade) {
            return Ok(found.clone());
        }
        let top = 127 - blade.leading_zeros() as usize;
        let rest = blade ^ (1 << top);
        let made = if rest != 0 { image(images, cache, rest)?.op(&images[top])? } else { images[top].clone() };
        cache.insert(blade, made.clone());
        Ok(made)
    }
    let mut blades: Vec<Blade> = x.c.iter().flat_map(|c| c.terms().iter().map(|t| t.0)).collect();
    blades.sort_unstable();
    blades.dedup();
    if blades.iter().any(|b| 128 - b.leading_zeros() as usize > images.len()) {
        return value_err("x uses basis vectors without an image");
    }
    let mut cache = std::collections::HashMap::new();
    let mut total = images.first().unwrap_or(x).scalar_like(0.0);
    let algebra = total.algebra().clone();
    for b in blades {
        let c = x.get(&indices_of(b));
        let term = if b == 0 { MultivectorJet::from_scalar_jet(&algebra, &c) } else { image(images, &mut cache, b)?.times_jet(&c)? };
        total = total.add(&term)?;
    }
    Ok(total)
}
