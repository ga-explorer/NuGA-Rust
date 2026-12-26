//! Tests that tell whether the covariance of a filter agrees with its errors (port of `filtering/consistency.py`).
use super::gaussian::Gaussian;
use super::states::StateSpace;
use crate::error::{value_err, Result};
use crate::rng::Rng;

/// The logarithm of the gamma function for x > 0, and the rest of Stirling's formula at x + n.
pub(crate) fn log_gamma(x: f64) -> f64 {
    let (mut x, mut product) = (x, 1.0);
    while x < 15.0 {
        product *= x;
        x += 1.0;
    }
    (x - 0.5) * x.ln() - x + 0.5 * (2.0 * std::f64::consts::PI).ln() + stirling_rest(x) - f64::ln(product)
}
fn stirling_rest(x: f64) -> f64 {
    let z = 1.0 / (x * x);
    (1.0 / 12.0 - z * (1.0 / 360.0 - z * (1.0 / 1260.0 - z * (1.0 / 1680.0 - z * (1.0 / 1188.0 - z * 691.0 / 360360.0))))) / x
}
/// `xᵃ e⁻ˣ / Γ(a)`
fn gamma_front(a: f64, x: f64) -> f64 {
    if a > 15.0 {
        // Without the cancellation of large logarithms.
        let u = (x - a) / a;
        (a * (u.ln_1p() - u) - stirling_rest(a)).exp() * (a / (2.0 * std::f64::consts::PI)).sqrt()
    } else {
        (a * x.ln() - x - log_gamma(a)).exp()
    }
}
/// The regularised lower and upper incomplete gamma functions P(a, x) and Q(a, x).
pub(crate) fn incomplete_gamma(a: f64, x: f64) -> (f64, f64) {
    if x <= 0.0 {
        return (0.0, 1.0);
    }
    if x < a + 1.0 {
        let (mut term, mut sum, mut n) = (1.0 / a, 1.0 / a, a);
        while term > 1e-17 * sum {
            n += 1.0;
            term *= x / n;
            sum += term;
        }
        let p = sum * gamma_front(a, x);
        (p, 1.0 - p)
    } else {
        let mut b = x + 1.0 - a;
        let (mut c, mut d) = (1e300, 1.0 / b);
        let mut h = d;
        for i in 1..100_000 {
            let k = -(i as f64) * (i as f64 - a);
            b += 2.0;
            d = 1.0 / (k * d + b);
            c = b + k / c;
            h *= d * c;
            if (d * c - 1.0).abs() < 1e-16 {
                break;
            }
        }
        let q = h * gamma_front(a, x);
        (1.0 - q, q)
    }
}

/// The number that a sample of the χ² distribution does not exceed with this probability.
pub fn chi_squared_quantile(probability: f64, degrees_of_freedom: usize) -> Result<f64> {
    if !(0.0..1.0).contains(&probability) {
        return value_err("the probability must be at least 0 and less than 1");
    }
    let a = 0.5 * degrees_of_freedom as f64;
    if probability == 0.0 || a == 0.0 {
        return Ok(0.0);
    }
    // Newton's method for the logarithm of x, inside an interval that always contains the solution.
    let (mut low, mut high) = (0.0f64, a.max(1.0));
    while incomplete_gamma(a, high).0 < probability {
        low = high;
        high *= 2.0;
    }
    let mut x = 0.5 * (low + high);
    for _ in 0..200 {
        let (p, q) = incomplete_gamma(a, x);
        let error = if probability < 0.5 { p - probability } else { (1.0 - probability) - q };
        if error > 0.0 { high = x } else { low = x }
        let step = error / gamma_front(a, x);
        let mut next = x * (-step.clamp(-2.0, 2.0)).exp();
        let done = (next - x).abs() <= 1e-15 * x;
        if !done && !(next > low && next < high) {
            next = if low > 0.0 { 0.5 * (low + high) } else { 0.1 * high };
        }
        x = next;
        if done {
            break;
        }
    }
    Ok(2.0 * x)
}

/// The test of normalised squared errors against the χ² distribution.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ConsistencyResult {
    /// The mean of the normalised squares divided by the degrees of freedom. A correct filter has a value near 1, and a filter that trusts
    /// its estimate too much has a larger one.
    pub mean: f64,
    /// The limits between which the mean of a correct filter is with the given probability.
    pub lower: f64,
    pub upper: f64,
    /// The probability that a correct filter has a mean at least as far from the centre of the distribution.
    pub p_value: f64,
}
impl ConsistencyResult {
    pub fn is_consistent(&self) -> bool {
        self.lower <= self.mean && self.mean <= self.upper
    }
}

/// The test of independent normalised squares, with the total number of their degrees of freedom.
///
/// The squares are normalised estimation errors of different runs, or normalised innovations, also of the same run. The errors of one run at
/// different times depend on each other, so they need [`simulate`], which tests each time alone.
pub fn check_consistency(normalized_squares: &[f64], total_degrees_of_freedom: usize, probability: f64) -> Result<ConsistencyResult> {
    let total = total_degrees_of_freedom;
    if total == 0 {
        return value_err("the test needs at least one degree of freedom");
    }
    let (s, t) = (normalized_squares.iter().sum::<f64>(), total as f64);
    let side = 0.5 * (1.0 - probability);
    let (below, above) = if s.is_finite() { incomplete_gamma(0.5 * t, 0.5 * s) } else { (1.0, 0.0) };
    Ok(ConsistencyResult {
        mean: s / t,
        lower: chi_squared_quantile(side, total)? / t,
        upper: chi_squared_quantile(1.0 - side, total)? / t,
        p_value: 2.0 * below.min(above),
    })
}

/// The normalised squared errors of many runs, with one row for each run and one column for each time.
#[derive(Debug, Clone)]
pub struct SimulationResult {
    pub normalized_errors: Vec<Vec<f64>>,
    pub degrees_of_freedom: usize,
}
impl SimulationResult {
    /// The test of the estimates of all runs at one time.
    pub fn at(&self, time: usize, probability: f64) -> Result<ConsistencyResult> {
        let column: Vec<f64> = self.normalized_errors.iter().map(|r| r[time]).collect();
        check_consistency(&column, column.len() * self.degrees_of_freedom, probability)
    }
    /// The mean normalised square at each time, divided by the degrees of freedom.
    pub fn means(&self) -> Vec<f64> {
        let size = (self.normalized_errors.len() * self.degrees_of_freedom) as f64;
        (0..self.normalized_errors.first().map_or(0, Vec::len)).map(|t| self.normalized_errors.iter().map(|r| r[t]).sum::<f64>() / size).collect()
    }
}

/// Runs a filter many times with random data.
///
/// `run(random)` makes the true states and the measurements, runs the filter, and returns pairs (estimate, true state), one for each time that
/// should be tested.
pub fn simulate<S: StateSpace>(count: usize, seed: u64, mut run: impl FnMut(&mut Rng) -> Result<Vec<(Gaussian<S>, S::State)>>) -> Result<SimulationResult> {
    let mut source = Rng::new(seed);
    let (mut rows, mut dimension) = (vec![], 0);
    for _ in 0..count {
        let pairs = run(&mut Rng::new(source.next_u64()))?;
        dimension = pairs.first().map_or(dimension, |p| p.0.dimension());
        rows.push(pairs.iter().map(|(g, x)| g.normalized_error_squared(x)).collect::<Result<Vec<_>>>()?);
    }
    Ok(SimulationResult { normalized_errors: rows, degrees_of_freedom: dimension })
}
