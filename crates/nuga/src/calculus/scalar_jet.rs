//! Real numbers that carry their derivatives (port of `calculus/scalar_jet.py`).
use std::ops::{Add, Div, Mul, Neg, Sub};

use super::truncation::Truncation;
use crate::error::{value_err, Result};

/// An immutable number with its derivatives, stored as the coefficients of a truncated series.
///
/// [`value`](Self::value) is the number and [`derivative`](Self::derivative) its derivative k. The operators work between
/// jets and with `f64`. Two jets in one operation must have the same truncation, or one that begins with the other; the operators panic otherwise. Outside the
/// domain of a function the results are NaN or infinite, as for `f64`.
#[derive(Clone, Debug, PartialEq)]
pub struct ScalarJet {
    truncation: Truncation,
    c: Vec<f64>,
}

impl ScalarJet {
    pub fn new(truncation: &Truncation, coefficients: Vec<f64>) -> Result<Self> {
        if coefficients.len() != truncation.size() {
            return value_err(format!("expected {} coefficients, got {}", truncation.size(), coefficients.len()));
        }
        Ok(Self::wrap(truncation, coefficients))
    }
    pub(crate) fn wrap(truncation: &Truncation, c: Vec<f64>) -> Self {
        ScalarJet { truncation: truncation.clone(), c }
    }
    /// A number whose derivatives are zero.
    pub fn constant(truncation: &Truncation, value: f64) -> Self {
        let mut c = vec![0.0; truncation.size()];
        c[0] = value;
        Self::wrap(truncation, c)
    }
    /// `value + rate·t` up to the given order in t.
    pub fn variable(value: f64, rate: f64, order: usize) -> Self {
        let mut x = Self::constant(&Truncation::taylor(order), value);
        if order > 0 {
            x.c[1] = rate;
        }
        x
    }
    /// A number with its first derivatives along several directions.
    pub fn from_rates(value: f64, rates: &[f64]) -> Self {
        let mut c = vec![value];
        c.extend_from_slice(rates);
        Self::wrap(&Truncation::directions(rates.len()), c)
    }

    pub fn truncation(&self) -> &Truncation {
        &self.truncation
    }
    pub fn coefficients(&self) -> &[f64] {
        &self.c
    }
    pub fn value(&self) -> f64 {
        self.c[0]
    }
    /// Derivative number k: the k-th derivative of a Taylor jet, or the derivative along direction k.
    pub fn derivative(&self, k: usize) -> f64 {
        self.c[k] * self.truncation.factors()[k]
    }
    /// A constant with the truncation of this jet.
    pub fn constant_like(&self, value: f64) -> Self {
        Self::constant(&self.truncation, value)
    }

    /// Derivative k of the inner series of a [`Truncation::product`], as a series in the outer variables.
    pub fn inner_derivative(&self, k: usize) -> Result<Self> {
        let Some((outer, inner)) = self.truncation.parts() else { return value_err("the jet has no inner series") };
        Ok(Self::wrap(outer, self.c.iter().skip(k).step_by(inner.size()).map(|v| v * inner.factors()[k]).collect()))
    }
    /// The same number in a product that begins with its truncation. It does not depend on the other variables.
    pub(crate) fn embedded(&self, truncation: &Truncation) -> Result<Self> {
        let stride = self.truncation.stride_in(truncation);
        if stride == 0 {
            return value_err("the jets have different truncations");
        }
        let mut c = vec![0.0; truncation.size()];
        for (i, v) in self.c.iter().enumerate() {
            c[i * stride] = *v;
        }
        Ok(Self::wrap(truncation, c))
    }
    /// The result of an operation for both jets with the same truncation, if they have different ones.
    fn aligned(&self, other: &Self, f: impl Fn(&Self, &Self) -> Self) -> Option<Self> {
        if self.truncation == other.truncation {
            return None;
        }
        let both = self.truncation.common(&other.truncation).and_then(|t| Ok((self.embedded(&t)?, other.embedded(&t)?)));
        let (a, b) = both.expect("the jets have different truncations");
        Some(f(&a, &b))
    }
    fn zip(&self, other: &Self, f: fn(f64, f64) -> f64) -> Self {
        if let Some(r) = self.aligned(other, |a, b| a.zip(b, f)) {
            return r;
        }
        Self::wrap(&self.truncation, self.c.iter().zip(&other.c).map(|(a, b)| f(*a, *b)).collect())
    }
    fn scaled(&self, s: f64) -> Self {
        Self::wrap(&self.truncation, self.c.iter().map(|a| a * s).collect())
    }
    fn shifted(&self, s: f64) -> Self {
        let mut r = self.clone();
        r.c[0] += s;
        r
    }
    fn product(&self, other: &Self) -> Self {
        if let Some(r) = self.aligned(other, Self::product) {
            return r;
        }
        let c = self.truncation.pairs().iter().map(|p| p.iter().map(|&(i, j)| self.c[i] * other.c[j]).sum()).collect();
        Self::wrap(&self.truncation, c)
    }
    fn quotient(&self, other: &Self) -> Self {
        if let Some(r) = self.aligned(other, Self::quotient) {
            return r;
        }
        let mut q: Vec<f64> = Vec::with_capacity(self.c.len());
        for (k, pairs) in self.truncation.pairs().iter().enumerate() {
            let known: f64 = pairs.iter().filter(|p| p.1 != 0).map(|&(i, j)| q[i] * other.c[j]).sum();
            q.push((self.c[k] - known) / other.c[0]);
        }
        Self::wrap(&self.truncation, q)
    }

    /// `Σ series[k]·(x - value)^k`, the function whose Taylor coefficients at the value are given.
    fn compose(&self, series: &[f64]) -> Self {
        let mut nilpotent = self.clone();
        nilpotent.c[0] = 0.0;
        let mut result = self.constant_like(*series.last().unwrap());
        for &c in series[..series.len() - 1].iter().rev() {
            result = result.product(&nilpotent).shifted(c);
        }
        result.c[0] = series[0];
        result
    }
    /// The function with the given value whose derivative is known as a function.
    fn by_integration(&self, value: f64, derivative: impl Fn(&ScalarJet) -> ScalarJet) -> Self {
        let order = self.truncation.order();
        if order == 0 {
            return self.constant_like(value);
        }
        let d = derivative(&Self::variable(self.value(), 1.0, order - 1));
        let mut series = vec![value];
        series.extend((1..=order).map(|k| d.c[k - 1] / k as f64));
        self.compose(&series)
    }
    fn periodic(&self, cycle: &[f64]) -> Self {
        let mut factorial = 1.0;
        let series: Vec<f64> = (0..=self.truncation.order())
            .map(|k| {
                if k > 0 {
                    factorial *= k as f64;
                }
                cycle[k % cycle.len()] / factorial
            })
            .collect();
        self.compose(&series)
    }
    /// The solution of `y' = 1 + sign·y²`.
    fn riccati(&self, value: f64, sign: f64) -> Self {
        let mut c = vec![value];
        for k in 0..self.truncation.order() {
            let square: f64 = (0..=k).map(|i| c[i] * c[k - i]).sum();
            c.push((if k == 0 { 1.0 } else { 0.0 } + sign * square) / (k + 1) as f64);
        }
        self.compose(&c)
    }

    /// `x^p` for a real exponent.
    pub fn powf(&self, p: f64) -> Self {
        let x = self.value();
        let whole = p.fract() == 0.0;
        let mut binomial = 1.0;
        let series: Vec<f64> = (0..=self.truncation.order())
            .map(|k| {
                if k > 0 {
                    binomial *= (p - (k - 1) as f64) / k as f64;
                }
                if whole && p >= 0.0 && p < k as f64 {
                    0.0
                } else {
                    binomial * x.powf(p - k as f64)
                }
            })
            .collect();
        self.compose(&series)
    }
    pub fn powi(&self, n: i32) -> Self {
        self.powf(n as f64)
    }
    /// `x^p` for an exponent that is a jet.
    pub fn pow(&self, p: &Self) -> Self {
        p.product(&self.ln()).exp()
    }
    pub fn recip(&self) -> Self {
        self.constant_like(1.0).quotient(self)
    }
    /// The absolute value. It has no derivative at zero, where the derivatives are NaN.
    pub fn abs(&self) -> Self {
        if self.value() == 0.0 && self.c.iter().any(|c| *c != 0.0) {
            let mut r = self.scaled(f64::NAN);
            r.c[0] = 0.0;
            return r;
        }
        if self.value() < 0.0 { self.scaled(-1.0) } else { self.clone() }
    }
    pub fn exp(&self) -> Self {
        self.periodic(&[self.value().exp()])
    }
    /// The natural logarithm.
    pub fn ln(&self) -> Self {
        self.by_integration(self.value().ln(), |x| x.recip())
    }
    pub fn sqrt(&self) -> Self {
        self.powf(0.5)
    }
    pub fn sin(&self) -> Self {
        let (s, c) = self.value().sin_cos();
        self.periodic(&[s, c, -s, -c])
    }
    pub fn cos(&self) -> Self {
        let (s, c) = self.value().sin_cos();
        self.periodic(&[c, -s, -c, s])
    }
    pub fn tan(&self) -> Self {
        self.riccati(self.value().tan(), 1.0)
    }
    pub fn sinh(&self) -> Self {
        self.periodic(&[self.value().sinh(), self.value().cosh()])
    }
    pub fn cosh(&self) -> Self {
        self.periodic(&[self.value().cosh(), self.value().sinh()])
    }
    pub fn tanh(&self) -> Self {
        self.riccati(self.value().tanh(), -1.0)
    }
    pub fn asin(&self) -> Self {
        self.by_integration(self.value().asin(), |x| ((1.0 - x) * (1.0 + x)).powf(-0.5))
    }
    pub fn acos(&self) -> Self {
        self.by_integration(self.value().acos(), |x| -((1.0 - x) * (1.0 + x)).powf(-0.5))
    }
    pub fn atan(&self) -> Self {
        self.by_integration(self.value().atan(), |x| (1.0 + x * x).recip())
    }
    pub fn asinh(&self) -> Self {
        self.by_integration(self.value().asinh(), |x| (1.0 + x * x).powf(-0.5))
    }
    pub fn acosh(&self) -> Self {
        self.by_integration(self.value().acosh(), |x| ((x - 1.0) * (x + 1.0)).powf(-0.5))
    }
    pub fn atanh(&self) -> Self {
        self.by_integration(self.value().atanh(), |x| ((1.0 - x) * (1.0 + x)).recip())
    }
    /// The angle of the point (x, y), where this jet is y. The angle has no derivative at the origin, which gives NaN.
    pub fn atan2(&self, x: &Self) -> Self {
        let (y0, x0) = (self.value(), x.value());
        let size = x0.hypot(y0);
        let (c, s) = (x0 / size, y0 / size);
        // The rotation by -angle puts the point on the positive x axis, where only the tangent of a tiny angle is left.
        let mut turned = ((self * c - x * s) / (x * c + self * s)).atan();
        turned.c[0] = y0.atan2(x0);
        turned
    }
}

macro_rules! operator {
    ($trait:ident, $method:ident, |$a:ident, $b:ident| $jets:expr, |$x:ident, $s:ident| $right:expr, |$t:ident, $y:ident| $left:expr) => {
        impl $trait<&ScalarJet> for &ScalarJet {
            type Output = ScalarJet;
            fn $method(self, other: &ScalarJet) -> ScalarJet {
                let ($a, $b) = (self, other);
                $jets
            }
        }
        impl $trait<ScalarJet> for ScalarJet {
            type Output = ScalarJet;
            fn $method(self, other: ScalarJet) -> ScalarJet {
                (&self).$method(&other)
            }
        }
        impl $trait<&ScalarJet> for ScalarJet {
            type Output = ScalarJet;
            fn $method(self, other: &ScalarJet) -> ScalarJet {
                (&self).$method(other)
            }
        }
        impl $trait<ScalarJet> for &ScalarJet {
            type Output = ScalarJet;
            fn $method(self, other: ScalarJet) -> ScalarJet {
                self.$method(&other)
            }
        }
        impl $trait<f64> for &ScalarJet {
            type Output = ScalarJet;
            fn $method(self, $s: f64) -> ScalarJet {
                let $x = self;
                $right
            }
        }
        impl $trait<f64> for ScalarJet {
            type Output = ScalarJet;
            fn $method(self, s: f64) -> ScalarJet {
                (&self).$method(s)
            }
        }
        impl $trait<&ScalarJet> for f64 {
            type Output = ScalarJet;
            fn $method(self, $y: &ScalarJet) -> ScalarJet {
                let $t = self;
                $left
            }
        }
        impl $trait<ScalarJet> for f64 {
            type Output = ScalarJet;
            fn $method(self, y: ScalarJet) -> ScalarJet {
                self.$method(&y)
            }
        }
    };
}
operator!(Add, add, |a, b| a.zip(b, |x, y| x + y), |x, s| x.shifted(s), |s, y| y.shifted(s));
operator!(Sub, sub, |a, b| a.zip(b, |x, y| x - y), |x, s| x.shifted(-s), |s, y| y.scaled(-1.0).shifted(s));
operator!(Mul, mul, |a, b| a.product(b), |x, s| x.scaled(s), |s, y| y.scaled(s));
operator!(Div, div, |a, b| a.quotient(b), |x, s| ScalarJet::wrap(&x.truncation, x.c.iter().map(|a| a / s).collect()), |s, y| y.constant_like(s).quotient(y));

impl Neg for &ScalarJet {
    type Output = ScalarJet;
    fn neg(self) -> ScalarJet {
        self.scaled(-1.0)
    }
}
impl Neg for ScalarJet {
    type Output = ScalarJet;
    fn neg(self) -> ScalarJet {
        self.scaled(-1.0)
    }
}
impl PartialOrd for ScalarJet {
    /// Compares the values only.
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        self.value().partial_cmp(&other.value())
    }
}
