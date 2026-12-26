//! Robust loss functions: updates that wrong measurements cannot spoil (port of `filtering/robust.py`).
use std::f64::consts::PI;
use std::sync::OnceLock;

use super::consistency::{chi_squared_quantile, incomplete_gamma, log_gamma};
use super::covariance::{Conditioning, Covariance};
use crate::error::{value_err, Result};
use crate::mat::Vector;

/// The probability that one normal number is within 1.345 standard deviations.
const HUBER_PROBABILITY: f64 = 0.8213747654313257;

/// A distribution of the measurement errors with heavier tails than the normal one.
///
/// The numbers of a measurement form groups, such as the coordinates of one point. For a group of m numbers with the residual v and the noise R,
/// `s = vᵀ R⁻¹ v` is the squared distance in standard deviations. The update looks for the state with the largest probability, and it uses R/w
/// instead of R, with a weight w(s) that is small for a distant group. A gate keeps or drops a measurement. A loss lowers its influence
/// gradually.
///
/// ```
/// use nuga::filtering::{LinearKalmanFilter, RobustLoss};
/// use nuga::Mat;
/// let mut filter = LinearKalmanFilter::new(&[0.0], 1.0)?;
/// // Three sensors measure the same number, and the last one is wrong.
/// let result = filter.update(&[0.1, -0.1, 9.0], &Mat::from_element(3, 1, 1.0), 0.01, RobustLoss::student_t(4.0)?.for_each(1))?;
/// assert!(filter.mean()[0].abs() < 0.05 && result.weights.unwrap()[2] < 0.01);
/// # Ok::<(), nuga::NugaError>(())
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum RobustLoss {
    /// Normal errors up to a distance of this many standard deviations. A more distant group pulls with a constant force. There is one best state
    /// for a linear model.
    ///
    /// Without a threshold, 17.9 % of the correct groups are beyond it. For a single number, this is the common threshold 1.345, which loses 5 % of
    /// the accuracy if all errors are normal.
    Huber(Option<f64>),
    /// Errors with Student's t distribution. A very distant group has almost no influence.
    ///
    /// The number ν is the degrees of freedom. It is small for heavy tails, such as 4. R is the scale matrix of the distribution, and the
    /// covariance of the errors is larger by the factor ν / (ν − 2). There can be more than one best state, and the update finds the one near the
    /// prediction.
    StudentT(f64),
}
impl RobustLoss {
    /// Huber's loss with the default threshold.
    pub fn huber() -> Self {
        Self::Huber(None)
    }
    /// Huber's loss with a threshold in standard deviations.
    pub fn huber_at(threshold: f64) -> Result<Self> {
        Self::Huber(Some(threshold)).checked()
    }
    /// Student's t distribution with these degrees of freedom.
    pub fn student_t(degrees_of_freedom: f64) -> Result<Self> {
        Self::StudentT(degrees_of_freedom).checked()
    }
    fn checked(self) -> Result<Self> {
        match self {
            Self::Huber(Some(k)) if !(k > 0.0) => value_err("the threshold must be positive"),
            Self::StudentT(v) if !(v > 0.0) => value_err("the degrees of freedom must be positive"),
            _ => Ok(self),
        }
    }
    /// The loss with a common weight for every `size` numbers in a row. Use 1 for independent sensors.
    pub fn for_each(self, size: usize) -> OutlierRule {
        OutlierRule::Robust(self, Some(size))
    }

    /// The threshold of Huber's loss for a group with `size` numbers, or infinity for another loss.
    pub fn threshold_for(&self, size: usize) -> f64 {
        match self {
            Self::Huber(k) => k.unwrap_or_else(|| default_threshold(size)),
            Self::StudentT(_) => f64::INFINITY,
        }
    }
    /// The weight w(s) of a group with `size` numbers.
    pub fn weight(&self, square: f64, size: usize) -> f64 {
        match self {
            Self::Huber(_) => {
                let k = self.threshold_for(size);
                if square <= k * k { 1.0 } else { k / square.sqrt() }
            }
            Self::StudentT(v) => (v + size as f64) / (v + square),
        }
    }
    /// The loss ρ(s), which is s for normal errors. Its derivative is the weight.
    pub fn cost(&self, square: f64, size: usize) -> f64 {
        match self {
            Self::Huber(_) => {
                let k = self.threshold_for(size);
                if square <= k * k { square } else { 2.0 * k * square.sqrt() - k * k }
            }
            Self::StudentT(v) => (v + size as f64) * (square / v).ln_1p(),
        }
    }
    /// The logarithm of the density of the residual in units of its standard deviations.
    pub fn log_density(&self, square: f64, size: usize) -> f64 {
        let m = size as f64;
        match self {
            Self::Huber(_) => -0.5 * self.cost(square, size) - huber_log_integral(self.threshold_for(size), size),
            Self::StudentT(v) => log_gamma(0.5 * (v + m)) - log_gamma(0.5 * v) - 0.5 * m * (v * PI).ln() - 0.5 * self.cost(square, size),
        }
    }
    /// The mean of `w s / m` for errors that agree with R. The estimation of R divides by it.
    pub fn mean_share(&self, size: usize) -> f64 {
        let m = size as f64;
        match self {
            Self::Huber(_) => {
                let k = self.threshold_for(size);
                let beyond = (log_gamma(0.5 * (m + 1.0)) - log_gamma(0.5 * m)).exp() * 2f64.sqrt() * k / m;
                incomplete_gamma(0.5 * m + 1.0, 0.5 * k * k).0 + beyond * incomplete_gamma(0.5 * (m + 1.0), 0.5 * k * k).1
            }
            Self::StudentT(_) => 1.0,
        }
    }

    pub(crate) fn weights(&self, squares: &[f64], units: &GroupWhitening) -> Vec<f64> {
        squares.iter().zip(&units.rows).map(|(s, r)| self.weight(*s, r.len())).collect()
    }
    /// The sum of the losses of all groups.
    pub(crate) fn total(&self, squares: &[f64], units: &GroupWhitening) -> f64 {
        squares.iter().zip(&units.rows).map(|(s, r)| self.cost(*s, r.len())).sum()
    }
    /// The difference between the logarithm of the density and the one of normal errors with the noise R/w.
    fn correction(&self, squares: &[f64], weights: &[f64], units: &GroupWhitening) -> f64 {
        let one = |((s, w), r): ((&f64, &f64), &Vec<usize>)| {
            self.log_density(*s, r.len()) + 0.5 * w * s + 0.5 * r.len() as f64 * ((2.0 * PI).ln() - w.ln())
        };
        squares.iter().zip(weights).zip(&units.rows).map(one).sum()
    }
}
fn default_threshold(size: usize) -> f64 {
    static KNOWN: [OnceLock<f64>; 33] = [const { OnceLock::new() }; 33];
    let find = || chi_squared_quantile(HUBER_PROBABILITY, size).expect("the probability is valid").sqrt();
    KNOWN.get(size).map_or_else(find, |k| *k.get_or_init(find))
}
/// The logarithm of the integral of exp(−ρ/2) over all residuals in units of their standard deviations.
fn huber_log_integral(k: f64, size: usize) -> f64 {
    let m = size as f64;
    // The part outside of the threshold is an incomplete gamma function.
    let (mut term, mut sum) = (1.0, 1.0);
    for j in 1..size {
        term *= k * k / j as f64;
        sum += term;
    }
    let outside = 2f64.ln() + 0.5 * m * PI.ln() - log_gamma(0.5 * m) + log_gamma(m) - 0.5 * k * k - m * k.ln() + f64::ln(sum);
    let inside = 0.5 * m * (2.0 * PI).ln() + incomplete_gamma(0.5 * m, 0.5 * k * k).0.ln();
    let largest = inside.max(outside);
    largest + (inside.min(outside) - largest).exp().ln_1p()
}

/// What an update does with wrong measurements. `None`, a probability and a [`RobustLoss`] convert to it.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum OutlierRule {
    /// All measurements are used as they are.
    #[default]
    Keep,
    /// A measurement is rejected if a correct one would be nearer to its prediction with this probability, such as 0.999.
    Gate(f64),
    /// Distant groups get a small weight. Every so many numbers in a row are a group. Without a size, the groups of the measurement count, or all
    /// numbers belong together.
    Robust(RobustLoss, Option<usize>),
}
impl From<Option<f64>> for OutlierRule {
    fn from(gate: Option<f64>) -> Self {
        gate.map_or(Self::Keep, Self::Gate)
    }
}
impl From<f64> for OutlierRule {
    fn from(gate: f64) -> Self {
        Self::Gate(gate)
    }
}
impl From<RobustLoss> for OutlierRule {
    fn from(loss: RobustLoss) -> Self {
        Self::Robust(loss, None)
    }
}
impl OutlierRule {
    pub(crate) fn gate(self) -> Option<f64> {
        if let Self::Gate(p) = self { Some(p) } else { None }
    }
    /// The loss and the group of each number.
    pub(crate) fn loss(self, count: usize) -> Result<(Option<RobustLoss>, Option<Vec<usize>>)> {
        let Self::Robust(loss, size) = self else { return Ok((None, None)) };
        Ok((Some(loss.checked()?), size.map(|k| group_labels(count, k)).transpose()?))
    }
}
/// The group of each number if every `size` numbers in a row belong together.
pub(crate) fn group_labels(count: usize, size: usize) -> Result<Vec<usize>> {
    if size < 1 || count % size != 0 {
        return value_err("the size of the groups must divide the number of values");
    }
    Ok((0..count).map(|i| i / size).collect())
}

/// The units of the residuals of each group. The errors of different groups must be independent.
pub(crate) struct GroupWhitening {
    pub rows: Vec<Vec<usize>>,
    factors: Vec<crate::Mat>,
}
impl GroupWhitening {
    pub fn new(noise: &Covariance, groups: Option<&[usize]>) -> Result<Self> {
        let n = noise.dimension();
        let labels = groups.map_or_else(|| vec![0; n], <[usize]>::to_vec);
        if labels.len() != n {
            return value_err("each measured number needs a group");
        }
        let mut names = labels.clone();
        names.sort_unstable();
        names.dedup();
        let rows: Vec<Vec<usize>> = names.iter().map(|g| (0..n).filter(|i| labels[*i] == *g).collect()).collect();
        if rows.len() > 1 {
            let p = noise.root() * noise.root().transpose();
            for i in 0..n {
                if (0..i).any(|j| labels[i] != labels[j] && p[(i, j)].abs() > 1e-10 * (p[(i, i)] * p[(j, j)]).sqrt()) {
                    return value_err("the errors of different groups must be independent");
                }
            }
        }
        let factors = rows.iter().map(|r| Covariance::from_root(noise.root().select_rows(r))?.whitening()).collect::<Result<_>>();
        match factors {
            Ok(factors) => Ok(Self { rows, factors }),
            Err(_) => value_err("a robust loss needs a noise without exact directions"),
        }
    }
    /// The squared distance s of each group.
    pub fn squares(&self, residual: &Vector) -> Vec<f64> {
        self.factors.iter().zip(&self.rows).map(|(w, r)| (w * residual.select_rows(r)).norm_squared()).collect()
    }
    /// The noise R/w.
    pub fn divide(&self, noise: &Covariance, weights: &[f64]) -> Covariance {
        let mut factors = Vector::from_element(noise.dimension(), 1.0);
        for (r, w) in self.rows.iter().zip(weights) {
            r.iter().for_each(|i| factors[*i] = 1.0 / w.sqrt());
        }
        noise.scale_rows(&factors)
    }
}

/// The weights that agree with the solution of a robust update.
pub(crate) struct RobustSolution {
    pub weights: Vec<f64>,
    pub is_converged: bool,
    /// What the loss adds to the logarithm of the likelihood.
    pub correction: f64,
    /// The mean of `w s / m` for the group of each number.
    pub shares: Vector,
}
impl RobustSolution {
    pub fn new(loss: RobustLoss, units: &GroupWhitening, weights: Vec<f64>, squares: &[f64], is_converged: bool) -> Self {
        let mut shares = Vector::zeros(units.rows.iter().map(Vec::len).sum());
        for r in &units.rows {
            let share = loss.mean_share(r.len());
            r.iter().for_each(|i| shares[*i] = share);
        }
        Self { correction: loss.correction(squares, &weights, units), weights, is_converged, shares }
    }
}
/// Repeats the solution with new weights until they do not change. Each step reduces the cost. Returns the solution with the noise R/w.
///
/// With a residual that is already known from later measurements, the weights are the ones that belong to it.
pub(crate) fn solve_robust(
    condition: impl Fn(&Covariance) -> Result<Conditioning>, innovation: &Vector, noise: &Covariance, loss: RobustLoss, groups: Option<&[usize]>,
    is_finite: bool, residual: Option<&Vector>,
) -> Result<(Conditioning, Covariance, RobustSolution)> {
    let units = GroupWhitening::new(noise, groups)?;
    if let Some(known) = residual {
        let squares = units.squares(known);
        let weights = loss.weights(&squares, &units);
        let r = units.divide(noise, &weights);
        return Ok((condition(&r)?, r, RobustSolution::new(loss, &units, weights, &squares, true)));
    }
    // With unknown directions the innovation says nothing yet, so all groups start with the same weight.
    let mut weights = if is_finite { loss.weights(&units.squares(innovation), &units) } else { vec![1.0; units.rows.len()] };
    let mut k = 0;
    loop {
        let r = units.divide(noise, &weights);
        let c = condition(&r)?;
        // The expected error of the measurement, R S⁻¹ e.
        let rest = r.root() * r.root().tr_mul(&c.whitening_matrix().tr_mul(&c.whiten(innovation, None)?));
        let squares = units.squares(&rest);
        let new = loss.weights(&squares, &units);
        let change = new.iter().zip(&weights).map(|(a, b)| (a - b).abs() / a.max(*b)).fold(0.0, f64::max);
        k += 1;
        if change <= 1e-11 || k == 500 {
            return Ok((c, r, RobustSolution::new(loss, &units, weights, &squares, change <= 1e-11)));
        }
        weights = new;
    }
}
