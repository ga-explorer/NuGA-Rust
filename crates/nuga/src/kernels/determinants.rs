//! Port of `nuga/kernels/determinants.py`: determinants and other products as a mantissa and a separate exponent.
//!
//! A product of many factors can leave the range of a double although the final result does not. Adding logarithms avoids
//! that, but loses digits: an error of `eps * |log x|` in the logarithm is a relative error of the same size in `x`. A
//! mantissa in [1, 2) with an integer exponent has neither problem.
use crate::error::{value_err, Result};
use crate::mat::Mat;

/// `(m, e)` with `x = m * 2^e` and `0.5 <= |m| < 1` for a finite, non-zero `x` (C `frexp`).
pub fn frexp(x: f64) -> (f64, i32) {
    if x == 0.0 || !x.is_finite() {
        return (x, 0);
    }
    let bits = x.to_bits();
    let e = ((bits >> 52) & 0x7ff) as i32;
    if e == 0 {
        // Subnormal: scale into the normal range first.
        let (m, e) = frexp(x * 18014398509481984.0); // 2^54
        return (m, e - 54);
    }
    (f64::from_bits((bits & !(0x7ff << 52)) | (1022 << 52)), e - 1022)
}

/// `m * 2^e`: ±inf on overflow, 0 on underflow (C `ldexp`).
pub fn ldexp(m: f64, e: i32) -> f64 {
    let mut e = e.clamp(-10000, 10000);
    let mut x = m;
    while e > 1000 {
        x *= 2f64.powi(1000);
        e -= 1000;
    }
    while e < -1000 {
        // One step below the normal range only, so that a subnormal result is rounded once.
        if e < -2100 {
            return 0.0 * m;
        }
        let step = 960.min(-e - 60);
        x *= 2f64.powi(-step);
        e += step;
    }
    x * 2f64.powi(e)
}

/// An immutable real number `mantissa * 2^exponent` with `1 <= |mantissa| < 2` (or 0).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DeterminantData {
    mantissa: f64,
    exponent: i64,
}

impl DeterminantData {
    pub const ONE: DeterminantData = DeterminantData { mantissa: 1.0, exponent: 0 };
    pub const ZERO: DeterminantData = DeterminantData { mantissa: 0.0, exponent: 0 };

    pub fn new(value: f64) -> Self {
        Self::with_exponent(value, 0)
    }

    /// The number `value * 2^exponent`.
    pub fn with_exponent(value: f64, exponent: i64) -> Self {
        if value == 0.0 {
            return Self::ZERO;
        }
        if !value.is_finite() {
            return DeterminantData { mantissa: value, exponent: 0 };
        }
        let (m, e) = frexp(value);
        DeterminantData { mantissa: 2.0 * m, exponent: exponent + e as i64 - 1 }
    }

    pub fn from_product(factors: impl IntoIterator<Item = f64>) -> Self {
        factors.into_iter().fold(Self::ONE, |p, f| p.times_f64(f))
    }

    /// Determinant by Gaussian elimination with partial pivoting; zero if a pivot column has no entry above
    /// `pivot_tolerance`. The determinant of an empty matrix is 1.
    pub fn from_square_matrix(matrix: &Mat, pivot_tolerance: f64) -> Self {
        let mut a = matrix.clone();
        let n = a.nrows();
        let mut result = Self::ONE;
        for col in 0..n {
            let mut p = col;
            for r in col + 1..n {
                if a[(r, col)].abs() > a[(p, col)].abs() {
                    p = r;
                }
            }
            if !(a[(p, col)].abs() > pivot_tolerance) {
                return Self::ZERO;
            }
            if p != col {
                a.swap_rows(p, col);
                result = result.neg();
            }
            let pivot = a[(col, col)];
            result = result.times_f64(pivot);
            for r in col + 1..n {
                let f = a[(r, col)] / pivot;
                for c in col + 1..n {
                    a[(r, c)] -= f * a[(col, c)];
                }
            }
        }
        result
    }

    pub fn mantissa(&self) -> f64 {
        self.mantissa
    }
    pub fn exponent(&self) -> i64 {
        self.exponent
    }
    pub fn sign(&self) -> i32 {
        (self.mantissa > 0.0) as i32 - (self.mantissa < 0.0) as i32
    }
    fn clamped(&self, e: i64) -> i32 {
        e.clamp(-10000, 10000) as i32
    }
    /// The number as a double: ±inf on overflow, 0 on underflow.
    pub fn value(&self) -> f64 {
        ldexp(self.mantissa, self.clamped(self.exponent))
    }
    /// `log|x|`, `-inf` for zero.
    pub fn log_abs(&self) -> f64 {
        if self.mantissa == 0.0 {
            f64::NEG_INFINITY
        } else if self.exponent.abs() < 1000 {
            self.value().abs().ln()
        } else {
            self.mantissa.abs().ln() + self.exponent as f64 * std::f64::consts::LN_2
        }
    }
    /// `sqrt(|x|)`, also when `x` itself overflows or underflows.
    pub fn sqrt_of_abs(&self) -> f64 {
        let m = self.mantissa.abs() * if self.exponent & 1 != 0 { 2.0 } else { 1.0 };
        ldexp(m.sqrt(), self.clamped(self.exponent >> 1))
    }
    /// `(sign, log|x|, x)`, the form in which Python unpacks it.
    pub fn to_tuple(&self) -> (i32, f64, f64) {
        (self.sign(), self.log_abs(), self.value())
    }

    pub fn times(&self, other: DeterminantData) -> Self {
        Self::with_exponent(self.mantissa * other.mantissa, self.exponent + other.exponent)
    }
    pub fn times_f64(&self, factor: f64) -> Self {
        self.times(Self::new(factor))
    }
    pub fn divide(&self, other: DeterminantData) -> Result<Self> {
        if other.mantissa == 0.0 {
            return value_err("Cannot divide by a zero determinant.");
        }
        Ok(Self::with_exponent(self.mantissa / other.mantissa, self.exponent - other.exponent))
    }
    pub fn abs(&self) -> Self {
        DeterminantData { mantissa: self.mantissa.abs(), exponent: self.exponent }
    }
    #[allow(clippy::should_implement_trait)]
    pub fn neg(&self) -> Self {
        DeterminantData { mantissa: -self.mantissa, exponent: self.exponent }
    }
}

/// Product of the values without overflow or underflow in between.
pub fn scaled_product(values: &[f64]) -> f64 {
    DeterminantData::from_product(values.iter().copied()).value()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn frexp_and_ldexp_round_trip() {
        for x in [1.0, -0.3, 1e300, 5e-324, 2.5e-310, f64::MAX, f64::MIN_POSITIVE] {
            let (m, e) = frexp(x);
            assert!((0.5..1.0).contains(&m.abs()));
            assert_eq!(ldexp(m, e), x);
        }
        assert_eq!(ldexp(1.0, 5000), f64::INFINITY);
        assert_eq!(ldexp(1.0, -5000), 0.0);
        assert_eq!(ldexp(0.75, -1074), 5e-324);
        assert_eq!(ldexp(1.0, -1074), 5e-324);
    }

    #[test]
    fn products_keep_their_digits_and_range() {
        let p = DeterminantData::from_product([1e200, 3.0, 1e200, 1e-200, 1e-200]);
        assert!((p.value() - 3.0).abs() < 4e-15);
        let big = DeterminantData::from_product([1e200, 1e200]);
        assert_eq!(big.value(), f64::INFINITY);
        assert!((big.sqrt_of_abs() / 1e200 - 1.0).abs() < 1e-15);
        assert!((big.log_abs() - 400.0 * 10f64.ln()).abs() < 1e-12);
        let m = Mat::from_row_slice(2, 2, &[0.0, 2.0, 3.0, 1.0]);
        assert_eq!(DeterminantData::from_square_matrix(&m, 0.0).value(), -6.0);
        assert!(big.divide(DeterminantData::ZERO).is_err());
    }
}
