//! Derivatives of the matrix functions that the bivectors and the similitudes need (port of `calculus/spaces/matrix_functions.py`).
use nalgebra::{Complex, DMatrix};

use crate::error::{value_err, NugaError, Result};
use crate::mat::{self, Mat};

type CMat = DMatrix<Complex<f64>>;

/// B_k / k! of the series x / (exp(x) - 1).
const BERNOULLI: [f64; 17] = [
    1.0, -1.0 / 2.0, 1.0 / 12.0, 0.0, -1.0 / 720.0, 0.0, 1.0 / 30240.0, 0.0, -1.0 / 1209600.0, 0.0, 1.0 / 47900160.0, 0.0,
    -691.0 / 1307674368000.0, 0.0, 1.0 / 74724249600.0, 0.0, -3617.0 / 10670622842880000.0,
];

/// `(A - Aᵀ)/2`.
pub fn skew_part(a: &Mat) -> Mat {
    (a - a.transpose()) * 0.5
}

fn halvings(generator: &Mat, size: f64) -> Result<i32> {
    let norm = mat::inf_norm(generator);
    if !norm.is_finite() {
        return Err(NugaError::Overflow("the generator is not finite".into()));
    }
    Ok(if norm > 0.0 { ((norm / size).log2().floor() as i32 + 1).max(0) } else { 0 })
}

/// `∫₀¹ exp(s L) C' exp(s Lᵀ) ds` for each C' of `rates`.
///
/// For `L = C M` with a skew-symmetric C and a symmetric M, the derivative of `R = exp(C M)` along C' is `W M R` with this
/// skew-symmetric integral W. No inverse of M is needed.
pub fn exponential_rates(generator: &Mat, rates: &[Mat]) -> Result<Vec<Mat>> {
    if generator.nrows() == 0 {
        return Ok(rates.to_vec());
    }
    let steps = halvings(generator, 0.5)?;
    let h = 0.5f64.powi(steps);
    let step = generator * h;
    let first = mat::expm(&step);
    Ok(rates.iter().map(|rate| {
        let mut term = rate * h;
        let mut total = term.clone();
        for k in 2..30 {
            let product = &step * &term;
            term = (&product - product.transpose()) / k as f64; // the terms are skew-symmetric, so T Lᵀ = -(L T)ᵀ
            total += &term;
            if mat::max_abs(&term) <= 1e-18 * mat::max_abs(&total) {
                break;
            }
        }
        let mut factor = first.clone();
        for _ in 0..steps {
            total = &total + &factor * &total * factor.transpose(); // W(2h) = W(h) + exp(hL) W(h) exp(hL)ᵀ
            factor = &factor * &factor;
        }
        skew_part(&total)
    }).collect())
}

fn complex(a: &Mat) -> CMat {
    a.map(|x| Complex::new(x, 0.0))
}
fn complex_schur(a: &Mat) -> (CMat, CMat) {
    let (u, t) = complex(a).schur().unpack();
    (t.upper_triangle(), u)
}
/// The solution of `(A + s) x = b` for an upper triangular matrix A.
fn shifted_back_substitution(a: &CMat, s: Complex<f64>, b: &mut nalgebra::DVector<Complex<f64>>) {
    for i in (0..a.nrows()).rev() {
        let known = (i + 1..a.nrows()).fold(Complex::new(0.0, 0.0), |sum, j| sum + a[(i, j)] * b[j]);
        b[i] = (b[i] - known) / (a[(i, i)] + s);
    }
}

/// The inverse of [`exponential_rates`]: the rates C' of the logarithm for the rates W of `exp(L)`.
///
/// It is an error at a half turn, where the logarithm jumps from one branch to another.
pub fn logarithm_rates(generator: &Mat, rates: &[Mat]) -> Result<Vec<Mat>> {
    let n = generator.nrows();
    if n == 0 || rates.is_empty() {
        return Ok(rates.to_vec());
    }
    let (t, u) = complex_schur(generator);
    if (0..n).any(|i| (t[(i, i)].exp() + 1.0).norm() <= 1e-12 * n as f64) {
        return value_err("the logarithm has no derivative at a half turn");
    }
    let conj = u.map(|z| z.conj());
    let mut ys: Vec<CMat> = rates.iter().map(|w| u.adjoint() * complex(w) * &conj).collect();
    let mut h = 1.0;
    for _ in 0..halvings(generator, 0.25)? {
        // Solve W(2h) = W(h) + F W(h) Fᵀ with F = exp(hL) for W(h).
        h *= 0.5;
        let f = (&t * Complex::new(h, 0.0)).exp().upper_triangle();
        let g = (&t * Complex::new(-h, 0.0)).exp().upper_triangle();
        for y in &mut ys {
            let right = &g * &*y;
            for j in (0..n).rev() {
                let mut b = right.column(j).into_owned();
                for l in j + 1..n {
                    b -= y.column(l) * f[(j, l)];
                }
                shifted_back_substitution(&g, f[(j, j)], &mut b);
                y.set_column(j, &b);
            }
        }
    }
    let step = generator * h;
    Ok(ys.iter().map(|y| {
        let w = skew_part(&(&u * y * u.transpose()).map(|z| z.re));
        let (mut total, mut term) = (&w * BERNOULLI[0], w);
        for c in &BERNOULLI[1..] {
            let product = &step * &term;
            term = &product - product.transpose();
            total += &term * *c;
        }
        skew_part(&total) / h
    }).collect())
}

/// The Fréchet derivative of the principal logarithm at `exp(L)` for a change of `exp(L)`.
pub fn logarithm_derivative(generator: &Mat, change: &Mat) -> Result<Mat> {
    let n = generator.nrows();
    let (t, u) = complex_schur(generator);
    let mut y = u.adjoint() * complex(change) * &u;
    let mut h = 1.0;
    for _ in 0..halvings(generator, 0.25)? {
        // Solve E(2h) = F E(h) + E(h) F with F = exp(hL) for E(h).
        h *= 0.5;
        let f = (&t * Complex::new(h, 0.0)).exp().upper_triangle();
        for j in 0..n {
            let mut b = y.column(j).into_owned();
            for l in 0..j {
                b -= y.column(l) * f[(l, j)];
            }
            shifted_back_substitution(&f, f[(j, j)], &mut b);
            y.set_column(j, &b);
        }
    }
    let step = generator * h;
    let mut term = (&u * y * u.adjoint()).map(|z| z.re) * mat::expm(&-&step);
    let mut total = term.clone();
    for c in &BERNOULLI[1..] {
        term = &step * &term - &term * &step;
        total += &term * *c;
    }
    Ok(total / h)
}

/// `(adj K, det K)` of a square matrix. It works for a singular matrix as well.
pub fn adjugate_and_determinant(k: &Mat) -> Result<(Mat, f64)> {
    let m = k.nrows();
    if m == 0 {
        return Ok((Mat::zeros(0, 0), 1.0));
    }
    let d = mat::svd_full_accurate(k);
    if d.s[m - 1] > 1e-3 * d.s[0] {
        // The inverse has smaller rounding errors than the singular vectors here.
        let det = mat::det(k);
        return Ok((mat::inv(k)? * det, det));
    }
    let sign = (mat::det(&d.u) * mat::det(&d.vt)).signum();
    let others: Vec<f64> = (0..m).map(|i| (0..m).filter(|j| *j != i).map(|j| d.s[j]).product()).collect();
    let v = d.vt.transpose();
    let adjugate = Mat::from_fn(m, m, |i, j| sign * (0..m).map(|l| v[(i, l)] * others[l] * d.u[(j, l)]).sum::<f64>());
    Ok((adjugate, sign * d.s.iter().product::<f64>()))
}

/// `tr(A B)`.
pub fn trace_of_product(a: &Mat, b: &Mat) -> f64 {
    (0..a.nrows()).map(|i| (0..a.ncols()).map(|j| a[(i, j)] * b[(j, i)]).sum::<f64>()).sum()
}
