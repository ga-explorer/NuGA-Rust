//! The rules for multiplying truncated power series (port of `calculus/truncation.py`).
//!
//! A jet stores a value and some of its derivatives as the coefficients of a truncated series. A [`Truncation`] lists the
//! coefficients that exist and says which pairs of them contribute to each coefficient of a product. The products, inverses
//! and functions of jets are written once, for all truncations:
//!
//! * [`Truncation::taylor`]: one direction, all orders up to m.
//! * [`Truncation::directions`]: first derivatives along p directions, which share the computation of the value.
//! * [`Truncation::multilinear`]: the mixed derivative along r different directions, such as the second differential.
use std::sync::Arc;

use crate::error::{value_err, Result};

/// The three kinds of truncated series.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TruncationKind {
    Taylor,
    Directions,
    Multilinear,
}

#[derive(Debug)]
struct Inner {
    kind: TruncationKind,
    count: usize,
    degrees: Vec<usize>,
    pairs: Vec<Vec<(usize, usize)>>,
    factors: Vec<f64>,
}

/// An immutable truncation rule. Copies share their data.
#[derive(Clone, Debug)]
pub struct Truncation(Arc<Inner>);

impl PartialEq for Truncation {
    fn eq(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.0, &other.0) || (self.0.kind == other.0.kind && self.0.count == other.0.count)
    }
}

impl Truncation {
    /// Coefficients of 1, t, t², …, t^order.
    pub fn taylor(order: usize) -> Self {
        let mut factors = vec![1.0];
        for k in 1..=order {
            factors.push(factors[k - 1] * k as f64);
        }
        Truncation(Arc::new(Inner {
            kind: TruncationKind::Taylor,
            count: order,
            degrees: (0..=order).collect(),
            pairs: (0..=order).map(|k| (0..=k).map(|i| (i, k - i)).collect()).collect(),
            factors,
        }))
    }
    /// Coefficients of 1, t_1, …, t_count, where every product t_i t_j is zero.
    pub fn directions(count: usize) -> Self {
        let mut degrees = vec![1; count + 1];
        degrees[0] = 0;
        let mut pairs = vec![vec![(0, 0)]];
        pairs.extend((1..=count).map(|k| vec![(0, k), (k, 0)]));
        Truncation(Arc::new(Inner { kind: TruncationKind::Directions, count, degrees, pairs, factors: vec![1.0; count + 1] }))
    }
    /// Coefficients of every product of different t_1, …, t_count, where t_i² = 0. The index of a coefficient is a bit mask.
    pub fn multilinear(count: usize) -> Result<Self> {
        if count > 12 {
            return value_err("the number of directions must be between 0 and 12");
        }
        let size = 1usize << count;
        Ok(Truncation(Arc::new(Inner {
            kind: TruncationKind::Multilinear,
            count,
            degrees: (0..size).map(|k| k.count_ones() as usize).collect(),
            pairs: (0..size).map(|k| (0..=k).filter(|i| i & k == *i).map(|i| (i, k ^ i)).collect()).collect(),
            factors: vec![1.0; size],
        })))
    }

    pub fn kind(&self) -> TruncationKind {
        self.0.kind
    }
    /// The order of a Taylor series, or the number of directions.
    pub fn count(&self) -> usize {
        self.0.count
    }
    /// The number of coefficients, with the value.
    pub fn size(&self) -> usize {
        self.0.degrees.len()
    }
    /// The highest total degree.
    pub fn order(&self) -> usize {
        self.0.degrees.iter().copied().max().unwrap_or(0)
    }
    /// The total degree of each coefficient. A product never needs a later coefficient.
    pub fn degrees(&self) -> &[usize] {
        &self.0.degrees
    }
    /// `pairs()[k]` holds the index pairs (i, j) with `t_i t_j = t_k`.
    pub fn pairs(&self) -> &[Vec<(usize, usize)>] {
        &self.0.pairs
    }
    /// Derivative k is `factors()[k]` times coefficient k.
    pub fn factors(&self) -> &[f64] {
        &self.0.factors
    }
}
