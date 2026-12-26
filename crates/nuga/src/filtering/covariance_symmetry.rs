//! The symmetry of covariances: distances, a statistical test, estimation from samples, and filters with averaged noise (port of
//! `filtering/covariance_symmetry.py`).
use super::consistency::incomplete_gamma;
use super::covariance::{compress, row_norms, Covariance, IntoCovariance};
use super::riccati::{FilterStep, SteadyState};
use crate::error::{value_err, Result};
use crate::mat::{self, Mat, Vector};
use crate::rng::Rng;
use crate::symmetry::complex::{complex_of, csvd};
use crate::symmetry::kernels::commutator;
use crate::symmetry::{IntoModes, Mode, SymmetryGroup};

/// The mean of `g P gᵀ` over a group, the nearest covariance that has the symmetry.
pub fn average_covariance(covariance: impl IntoCovariance, group: &dyn SymmetryGroup) -> Result<Covariance> {
    Covariance::from_matrix(&group.average_of_checked(&covariance.into_covariance(group.dimension())?.matrix()?))
}

/// The parts of `‖P‖²` that the layers of a chain of symmetries explain. Their sum is 1.
///
/// Each group of the chain contains the one before it. The result has one number more than the chain. The first is the share that breaks even the
/// smallest symmetry. Number i is the share that has the symmetry i − 1 and breaks the symmetry i. The last one has all symmetries.
pub fn symmetry_shares(covariance: impl IntoCovariance, groups: &[&dyn SymmetryGroup]) -> Result<Vec<f64>> {
    let Some(first) = groups.first() else { return value_err("at least one group is needed") };
    let a = covariance.into_covariance(first.dimension())?.matrix()?;
    let total = a.norm_squared();
    if total == 0.0 {
        return value_err("the covariance is zero");
    }
    let mut parts = vec![a.clone()];
    for g in groups {
        parts.push(g.average(&a)?);
    }
    parts.push(&a * 0.0);
    Ok(parts.windows(2).map(|p| (&p[0] - &p[1]).norm_squared() / total).collect())
}

/// How far an uncertain phasor vector is from a proper one: n numbers between 0 and 1, largest first.
///
/// The covariance belongs to (Re z, Im z) of z in ℂⁿ. If all numbers are zero, the errors of z and `e^{iφ} z` have the same distribution, and a
/// complex filter loses nothing. The number 1 means that some complex combination of z is real.
pub fn circularity_coefficients(covariance: &Covariance) -> Result<Vec<f64>> {
    if covariance.dimension() % 2 == 1 {
        return value_err("the covariance needs an even number of coordinates");
    }
    let (n, root) = (covariance.dimension() / 2, covariance.root());
    // With whitened z = A u, the pseudo-covariance A⁻¹ E[z zᵀ] A⁻ᵀ has these singular values.
    let d = csvd(&complex_of(&mat::row_range(root, 0, n), &mat::row_range(root, n, 2 * n)));
    let limit = 1e-10 * d.s.first().copied().unwrap_or(0.0);
    let rank = d.s.iter().filter(|s| **s > limit).count();
    let white = d.v.columns(0, rank).adjoint();
    let mut result: Vec<f64> = if rank > 0 { csvd(&(&white * white.transpose())).s.iter().map(|s| s.clamp(0.0, 1.0)).collect() } else { vec![] };
    result.resize(n, 0.0);
    Ok(result)
}

/// The likelihood-ratio test of the statement that the distribution of some samples has a symmetry, from [`symmetry_test`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SymmetryTest {
    /// Twice the logarithm of the likelihood ratio, scaled so that its mean is right for few samples too.
    pub statistic: f64,
    /// The number of independent conditions that the symmetry puts on a covariance.
    pub degrees_of_freedom: usize,
    /// The probability of a value at least as large if the symmetry is true. A small one speaks against the symmetry.
    pub p_value: f64,
}

/// The samples minus their mean, and the number of independent ones.
fn centered(samples: &Mat, mean: Option<&Vector>) -> Result<(Mat, usize)> {
    let (count, n) = samples.shape();
    let center = match mean {
        Some(m) if m.len() == n => m.transpose(),
        Some(_) => return value_err("the mean needs one number for each coordinate"),
        None => samples.row_mean(),
    };
    Ok((Mat::from_fn(count, n, |i, j| samples[(i, j)] - center[j]), if mean.is_some() { count } else { count.saturating_sub(1) }))
}
/// The most likely covariance with a symmetry for normal samples, one in each row.
///
/// The mean of the samples is used if `mean` is not given. The symmetry reduces the error, so that fewer samples suffice.
pub fn estimate_symmetric_covariance(samples: &Mat, group: &dyn SymmetryGroup, mean: Option<&Vector>) -> Result<Covariance> {
    let (x, count) = centered(samples, mean)?;
    if count < 1 {
        return value_err("there are not enough samples");
    }
    average_covariance(Covariance::from_root(x.transpose() / (count as f64).sqrt())?, group)
}

/// Tests if the covariance of normal samples, one in each row, commutes with a group.
///
/// It needs more samples than coordinates. The p-value uses the χ² distribution.
pub fn symmetry_test(samples: &Mat, group: impl IntoModes, mean: Option<&Vector>) -> Result<SymmetryTest> {
    symmetry_test_with(samples, group, mean, 0, &mut Rng::new(0))
}
/// As [`symmetry_test`], with a p-value from a number of random data sets.
///
/// This is exact also for few samples, because the statistic has the same distribution for every covariance with the symmetry.
pub fn symmetry_test_with(samples: &Mat, group: impl IntoModes, mean: Option<&Vector>, simulations: usize, random: &mut Rng) -> Result<SymmetryTest> {
    let modes = group.into_modes()?;
    let n = modes.group().dimension();
    if samples.ncols() != n {
        return value_err(format!("the samples need {n} coordinates"));
    }
    let (x, count) = centered(samples, mean)?;
    if count < n {
        return value_err("the test needs more samples than coordinates");
    }
    let freedom = n * (n + 1) / 2 - modes.modes().iter().map(symmetric_block_dimension).sum::<usize>();
    if freedom == 0 {
        return Ok(SymmetryTest { statistic: 0.0, degrees_of_freedom: 0, p_value: 1.0 });
    }
    let ratio = |y: &Mat| {
        let s = y.tr_mul(y) / count as f64;
        count as f64 * (mat::slogdet(&modes.group().average_of_checked(&s)).1 - mat::slogdet(&s).1)
    };
    // The mean of the logarithm of the determinant of a Wishart matrix is known. This makes the mean of the statistic exact.
    let parts = modes.modes().iter().map(|m| m.irrep_dimension() as f64 * mean_log_determinant(m.multiplicity(), count * m.repetitions(), m.kind() as usize));
    let unit = freedom as f64 / (count as f64 * (parts.sum::<f64>() - mean_log_determinant(n, count, 1)));
    let statistic = ratio(&x) * unit;
    let p_value = if simulations == 0 {
        incomplete_gamma(0.5 * freedom as f64, 0.5 * statistic.max(0.0)).1
    } else {
        let larger = (0..simulations).filter(|_| ratio(&Mat::from_fn(count, n, |_, _| random.standard_normal())) * unit >= statistic).count();
        (1 + larger) as f64 / (simulations + 1) as f64
    };
    Ok(SymmetryTest { statistic, degrees_of_freedom: freedom, p_value })
}
/// The number of real parameters of a self-adjoint block.
fn symmetric_block_dimension(mode: &Mode) -> usize {
    let m = mode.multiplicity();
    m + mode.kind() as usize * m * (m - 1) / 2
}
/// The mean of log det of the sample covariance of `count` vectors with m entries in ℝ, ℂ or ℍ of the variance 1.
fn mean_log_determinant(m: usize, count: usize, d: usize) -> f64 {
    (0..m).map(|i| digamma(0.5 * (d * (count - i)) as f64)).sum::<f64>() - m as f64 * (0.5 * (d * count) as f64).ln()
}
/// The derivative of the logarithm of the gamma function, for positive numbers.
fn digamma(mut x: f64) -> f64 {
    let mut result = 0.0;
    while x < 10.0 {
        result -= 1.0 / x;
        x += 1.0;
    }
    let y = 1.0 / (x * x);
    let series = [1.0 / 12.0, 1.0 / 120.0, 1.0 / 252.0, 1.0 / 240.0, 1.0 / 132.0, 691.0 / 32760.0, 1.0 / 12.0].iter().rev().fold(0.0, |s, c| c - y * s);
    result + x.ln() - 0.5 / x - y * series
}

/// What a filter loses if it uses averaged noise covariances to get a symmetry, from [`averaged_filter_report`].
#[derive(Debug, Clone)]
pub struct AveragedFilterReport {
    /// The steady state that the filter with the averaged noise computes.
    pub averaged: SteadyState,
    /// The steady state of the filter with the true noise.
    pub optimal: SteadyState,
    /// The covariance of the prediction error that the averaged filter really has with the true noise. Its average over the group is
    /// `averaged.prediction`, so the total error that the filter reports is right.
    pub actual: Covariance,
}
impl AveragedFilterReport {
    /// The sum of the variances of the prediction error. The averaged filter reports the same number.
    pub fn total_variance(&self) -> f64 {
        self.actual.root().norm_squared()
    }
    /// The relative increase of the sum of the variances against the optimal filter.
    pub fn loss(&self) -> f64 {
        self.total_variance() / self.optimal.prediction.root().norm_squared() - 1.0
    }
}
/// Compares the filter with averaged noise covariances with the best one.
///
/// F must commute with the group. H must turn the action of `group` on the states into the one of `measurement_group` on the measurements, with the
/// generators in the same order. Only the noise can break the symmetry.
pub fn averaged_filter_report(
    group: &dyn SymmetryGroup, measurement_group: &dyn SymmetryGroup, matrix: &Mat, noise: impl IntoCovariance, measurement_matrix: &Mat,
    measurement_noise: impl IntoCovariance,
) -> Result<AveragedFilterReport> {
    let (g, k, f, h) = (group, measurement_group, matrix, measurement_matrix);
    let (q, r) = (noise.into_covariance(g.dimension())?, measurement_noise.into_covariance(k.dimension())?);
    if g.generators().len() != k.generators().len() {
        return value_err("the two groups need the same number of generators");
    }
    if f.shape() != (g.dimension(), g.dimension()) || h.shape() != (k.dimension(), g.dimension()) {
        return value_err("the matrices do not fit the groups");
    }
    let breaks = |difference: &Mat, a: &Mat| mat::max_abs(difference) > 1e-9 * mat::max_abs(a);
    if g.generators().iter().zip(k.generators()).any(|(x, y)| breaks(&commutator(f, x), f) || breaks(&(h * x - y * h), h)) {
        return value_err("F or H does not have the symmetry");
    }
    let averaged = FilterStep::new(f, average_covariance(&q, g)?, h, average_covariance(&r, k)?)?.steady_state()?;
    let optimal = FilterStep::new(f, &q, h, &r)?.steady_state()?;
    if !averaged.is_stable || !optimal.is_stable {
        return value_err("the filter has no stable steady state");
    }
    let root = mat::hstack(&[q.root(), &(f * &averaged.gain * r.root())], g.dimension());
    let actual = stationary_covariance(averaged.closed_loop.clone(), root)?;
    Ok(AveragedFilterReport { averaged, optimal, actual })
}
/// The covariance P with `P = A P Aᵀ + S Sᵀ` for a stable matrix A, as a sum with doubled steps.
fn stationary_covariance(mut step: Mat, mut root: Mat) -> Result<Covariance> {
    for _ in 0..60 {
        let more = &step * &root;
        if row_norms(&more).iter().zip(&row_norms(&root)).all(|(a, b)| *a <= 1e-17 * b) {
            break;
        }
        root = compress(&mat::hstack(&[&root, &more], step.nrows()));
        step = &step * &step;
    }
    Covariance::from_root(compress(&root))
}
