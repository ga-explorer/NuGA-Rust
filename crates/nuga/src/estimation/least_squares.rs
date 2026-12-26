//! The Levenberg-Marquardt method for unknowns that live in a group (port of `estimation/least_squares.py`).
use crate::error::Result;
use crate::mat::{self, Mat, Vector};

/// The best state that [`least_squares`] found.
#[derive(Debug, Clone)]
pub struct LeastSquaresResult<X> {
    pub state: X,
    pub residuals: Vector,
    pub iterations: usize,
    pub is_converged: bool,
}
impl<X> LeastSquaresResult<X> {
    /// The root of the sum of the squared residuals.
    pub fn error(&self) -> f64 {
        self.residuals.norm()
    }
}

/// When [`least_squares`] stops.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LeastSquaresOptions {
    pub max_iterations: usize,
    /// The method stops when the Jacobian can explain only this fraction of the residuals.
    pub tolerance: f64,
    /// The size of the numbers whose difference is a residual. Residuals of `1e-14 · size` count as zero.
    pub size: f64,
}
impl Default for LeastSquaresOptions {
    fn default() -> Self {
        Self { max_iterations: 100, tolerance: 1e-10, size: 0.0 }
    }
}

/// Minimises `½ |r(x)|²`.
///
/// `evaluate(x)` returns the residuals r and their Jacobian matrix for small steps d of `move_by(x, d)` from `d = 0`. `residuals(x)` returns
/// only r. An error in one of the functions at a trial point means that the step was too long.
///
/// ```
/// use nuga::estimation::{least_squares, LeastSquaresOptions};
/// use nuga::{mat, Vector};
/// // The angle whose cosine and sine are nearest to two numbers
/// let residuals = |x: &f64| Ok(Vector::from_vec(vec![x.cos() - 1.0, x.sin() - 1.0]));
/// let evaluate = |x: &f64| Ok((residuals(x)?, mat::from_row_slice(2, 1, &[-x.sin(), x.cos()])));
/// let r = least_squares(evaluate, residuals, |x, d| Ok(x + d[0]), 0.1, LeastSquaresOptions::default())?;
/// assert!((r.state - std::f64::consts::FRAC_PI_4).abs() < 1e-9);
/// # Ok::<(), nuga::NugaError>(())
/// ```
pub fn least_squares<X>(
    evaluate: impl Fn(&X) -> Result<(Vector, Mat)>, residuals: impl Fn(&X) -> Result<Vector>, move_by: impl Fn(&X, &Vector) -> Result<X>, start: X,
    options: LeastSquaresOptions,
) -> Result<LeastSquaresResult<X>> {
    let mut x = start;
    let (mut r, mut jacobian) = evaluate(&x)?;
    let mut error = r.norm();
    let size = options.size.max(error);
    let (mut damping, mut growth) = (1e-3, 4.0);
    let n = jacobian.ncols();
    let mut scales = vec![0.0f64; n];
    let mut iteration = 0;
    let is_converged = loop {
        if !(mat::vmax_abs(&r).is_finite() && r.iter().all(|x| x.is_finite()) && mat::all_finite(&jacobian)) {
            break false;
        }
        // The part of the residuals that a step can remove to first order.
        for (s, c) in scales.iter_mut().zip(jacobian.column_iter()) {
            *s = s.max(c.norm());
        }
        let units = Vector::from_iterator(n, scales.iter().map(|s| if *s > 0.0 { 1.0 / s } else { 1.0 }));
        let scaled = mat::scale_cols(&jacobian, &units);
        let reducible = (&scaled * minimum_norm_solution(&scaled, &-&r, 1e-13).0).norm();
        if reducible <= options.tolerance * error + 1e-14 * size {
            break true;
        }
        if iteration == options.max_iterations {
            break false;
        }
        let candidate = loop {
            let step = damped_step(&scaled, &r, damping);
            let trial = move_by(&x, &step.component_mul(&units)).and_then(|y| Ok((residuals(&y)?.norm(), y)));
            if let Ok((trial, y)) = trial {
                if trial < error {
                    let predicted = (&scaled * &step).norm_squared() / 2.0 + damping * step.norm_squared();
                    let gain = (error - trial) * (error + trial) / 2.0 / predicted;
                    damping = (damping * f64::max(0.1, 1.0 - (2.0 * gain - 1.0).powi(3))).max(1e-15);
                    growth = 4.0;
                    break Some(y);
                }
            }
            damping *= growth;
            growth *= 2.0;
            // No step reduces the error. A possible reduction below the rounding error of |r| means success.
            if damping > 1e15 {
                break None;
            }
        };
        let Some(y) = candidate else { break reducible <= 1e-7 * error || reducible * reducible <= 1e-15 * size * error };
        x = y;
        (r, jacobian) = evaluate(&x)?;
        error = r.norm();
        iteration += 1;
    };
    Ok(LeastSquaresResult { state: x, residuals: r, iterations: iteration, is_converged })
}
/// The least-squares solution of `J d = -r`, `√damping d = 0`.
fn damped_step(j: &Mat, r: &Vector, damping: f64) -> Vector {
    let (m, n) = j.shape();
    let (q, t) = mat::qr(&mat::vstack(&[j, &(mat::eye(n) * damping.sqrt())], n));
    let b = -(q.view((0, 0), (m, n)).transpose() * r);
    t.solve_upper_triangular(&b).unwrap_or_else(|| Vector::zeros(n))
}
/// The solution of least norm, and the rank for the relative tolerance.
pub fn minimum_norm_solution(a: &Mat, b: &Vector, tolerance: f64) -> (Vector, usize) {
    let d = mat::svd_thin(a);
    let limit = tolerance * d.s.iter().copied().fold(0.0, f64::max);
    let k = d.s.iter().filter(|s| **s > limit).count();
    let mut y = mat::col_range(&d.u, 0, k).transpose() * b;
    for (y, s) in y.iter_mut().zip(d.s.iter()) {
        *y /= s;
    }
    (mat::row_range(&d.vt, 0, k).transpose() * y, k)
}
