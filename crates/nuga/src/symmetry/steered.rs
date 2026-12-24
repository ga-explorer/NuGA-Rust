//! Steered (rotor) convolutions: (T_h x)(t) = Σ |x(τ)| Φ(x̂(τ)) h(t − τ) (Theorems 16–18; port of
//! `nuga/symmetry/steered.py`).
//!
//! A steering field Φ maps a unit vector u to a rotation with Φ(u)e₁ = u. The convolution is time-invariant and
//! positively homogeneous, but linear for every kernel only when Φ is a bilinear product, which exists for N = 1, 2, 4,
//! 8. Signals and kernels are T × N matrices.
use super::kernels::standard_normal;
use crate::error::{value_err, Result};
use crate::mat::{self, Mat, Vector};
use crate::rng::Rng;
use std::sync::Arc;

/// Maps a unit vector to a rotation matrix.
pub type SteeringField = Arc<dyn Fn(&Vector) -> Mat + Send + Sync>;

/// The rotation in the plane e₁ ∧ u that takes e₁ to the unit vector u.
///
/// At u = −e₁, where it is not defined, the half-turn in e₁ ∧ e₂ is returned.
pub fn minimal_rotor(u: &Vector) -> Mat {
    let n = u.len();
    let mut w = u.clone();
    w[0] = 0.0;
    let s = w.norm();
    let mut out = mat::eye(n);
    if s < 1e-15 {
        if u[0] <= 0.0 && n > 1 {
            (out[(0, 0)], out[(1, 1)]) = (-1.0, -1.0);
        }
        return out;
    }
    let v = w / s;
    out += mat::outer(&v, &v) * (u[0] - 1.0);
    out[(0, 0)] = u[0];
    for i in 1..n {
        out[(i, 0)] += s * v[i];
        out[(0, i)] -= s * v[i];
    }
    out
}

/// Product in ℝ, ℂ, ℍ, 𝕆, … for vectors of length 2ᵏ, with e₁ = 1.
pub fn cayley_dickson_product(a: &[f64], b: &[f64]) -> Result<Vec<f64>> {
    if a.len() != b.len() || !a.len().is_power_of_two() {
        return value_err("Lengths must be equal powers of two.");
    }
    Ok(cayley_dickson(a, b))
}
fn cayley_dickson(a: &[f64], b: &[f64]) -> Vec<f64> {
    if a.len() == 1 {
        return vec![a[0] * b[0]];
    }
    let conj = |v: &[f64]| -> Vec<f64> { v.iter().enumerate().map(|(i, x)| if i == 0 { *x } else { -x }).collect() };
    let ((a1, a2), (b1, b2)) = (a.split_at(a.len() / 2), b.split_at(b.len() / 2));
    let first = cayley_dickson(a1, b1).into_iter().zip(cayley_dickson(&conj(b2), a2)).map(|(x, y)| x - y);
    let second = cayley_dickson(b2, a1).into_iter().zip(cayley_dickson(a2, &conj(b1))).map(|(x, y)| x + y);
    first.chain(second).collect()
}

/// Hurwitz: only N = 1, 2, 4, 8.
pub fn linear_steering_exists(n: usize) -> bool {
    matches!(n, 1 | 2 | 4 | 8)
}

/// The matrix of v ↦ uv in ℝ, ℂ, ℍ or 𝕆; for a unit u it is a steering rotation.
pub fn left_multiplication(u: &Vector) -> Result<Mat> {
    let n = u.len();
    if !linear_steering_exists(n) {
        return value_err("Normed division algebras exist only for N = 1, 2, 4, 8 (Hurwitz).");
    }
    let columns: Vec<f64> = mat::eye(n).column_iter().flat_map(|e| cayley_dickson(u.as_slice(), e.as_slice())).collect();
    Ok(Mat::from_vec(n, n, columns))
}

/// A Haar-random rotation in SO(N).
pub fn random_rotation(n: usize, rng: &mut Rng) -> Mat {
    let (mut q, r) = mat::qr(&standard_normal(rng, n, n));
    for j in 0..n {
        if r[(j, j)] < 0.0 {
            q.column_mut(j).neg_mut();
        }
    }
    if mat::det(&q) < 0.0 {
        q.column_mut(0).neg_mut();
    }
    q
}

/// Φ(u)⁻¹ g⁻¹ Φ(gu), a rotation that fixes e₁.
pub fn stabilizer_factor(steering: &SteeringField, g: &Mat, u: &Vector) -> Mat {
    steering(u).transpose() * g.transpose() * steering(&(g * u))
}

/// T_h for a T × N kernel and a steering field (default: the minimal rotor of Dalal's rotor convolution).
#[derive(Clone)]
pub struct SteeredConvolution {
    kernel: Mat,
    steering: SteeringField,
}
impl std::fmt::Debug for SteeredConvolution {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "<SteeredConvolution {} × {}>", self.kernel.nrows(), self.kernel.ncols())
    }
}
impl SteeredConvolution {
    pub fn new(kernel: Mat) -> Result<Self> {
        Self::with_steering(kernel, Arc::new(minimal_rotor))
    }
    pub fn with_steering(kernel: Mat, steering: SteeringField) -> Result<Self> {
        if kernel.is_empty() {
            return value_err("The kernel must have shape (T, N).");
        }
        Ok(SteeredConvolution { kernel, steering })
    }
    pub fn kernel(&self) -> &Mat {
        &self.kernel
    }
    /// h₁ = ⟨e₁, h⟩, the scalar kernel of the linear part.
    pub fn aligned_kernel(&self) -> Vector {
        mat::col(&self.kernel, 0)
    }
    /// h − h₁e₁.
    pub fn perpendicular_kernel(&self) -> Mat {
        let mut k = self.kernel.clone();
        k.column_mut(0).fill(0.0);
        k
    }
    fn check(&self, x: &Mat) -> Result<()> {
        if x.shape() != self.kernel.shape() {
            return value_err(format!("Expected a signal of shape ({}, {}).", self.kernel.nrows(), self.kernel.ncols()));
        }
        Ok(())
    }
    /// `T_h x` for a T × N signal.
    pub fn apply(&self, x: &Mat) -> Result<Mat> {
        self.check(x)?;
        let period = x.nrows();
        let mut y = mat::zeros(period, x.ncols());
        for tau in 0..period {
            let u = x.row(tau).transpose();
            let r = u.norm();
            if r > 0.0 {
                let turned = &self.kernel * ((self.steering)(&(u / r)) * r).transpose();
                for t in 0..period {
                    let mut target = y.row_mut((t + tau) % period);
                    target += turned.row(t);
                }
            }
        }
        Ok(y)
    }
    /// h₁ ∗ x on every channel: the projection of T_h on the rotation-equivariant operators (Theorem 18).
    pub fn linear_part(&self, x: &Mat) -> Result<Mat> {
        self.check(x)?;
        let period = x.nrows();
        Ok(Mat::from_fn(period, period, |t, s| self.kernel[((t + period - s) % period, 0)]) * x)
    }
    /// T_{h⊥}x; T_h x = h₁ ∗ x + T_{h⊥}x exactly (Theorem 16(b)).
    pub fn nonlinear_part(&self, x: &Mat) -> Result<Mat> {
        SteeredConvolution { kernel: self.perpendicular_kernel(), steering: self.steering.clone() }.apply(x)
    }
    /// Monte Carlo average of g⁻¹T_h[gx]; it converges to [`Self::linear_part`] like samples^{−1/2}.
    pub fn haar_average(&self, x: &Mat, samples: usize, rng: &mut Rng) -> Result<Mat> {
        self.check(x)?;
        let mut total = mat::zeros(x.nrows(), x.ncols());
        for _ in 0..samples {
            let g = random_rotation(x.ncols(), rng);
            total += self.apply(&(x * g.transpose()))? * g;
        }
        Ok(total / samples as f64)
    }
    /// Best linear kernel h₁I + h⊥e₁ᵀ/(N−1) − e₁h⊥ᵀ of the minimal rotor for white Gaussian input, one N × N matrix per
    /// sample.
    pub fn wiener_kernel(&self) -> Result<Vec<Mat>> {
        let n = self.kernel.ncols();
        if n < 2 {
            return value_err("At least two channels are required.");
        }
        let tap = |row: usize| {
            let mut out = mat::eye(n) * self.kernel[(row, 0)];
            for i in 1..n {
                out[(i, 0)] += self.kernel[(row, i)] / (n - 1) as f64;
                out[(0, i)] -= self.kernel[(row, i)];
            }
            out
        };
        Ok((0..self.kernel.nrows()).map(tap).collect())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn steering_fields_take_the_first_axis_to_the_vector() {
        let mut rng = Rng::new(11);
        for n in [1, 2, 3, 4, 8] {
            let u = mat::col(&random_rotation(n, &mut rng), 0);
            let mut fields = vec![minimal_rotor(&u)];
            if linear_steering_exists(n) {
                fields.push(left_multiplication(&u).unwrap());
            }
            for r in fields {
                assert!((r.column(0) - &u).norm() < 1e-15 * 8.0);
                assert!((r.transpose() * &r - mat::eye(n)).norm() < 1e-14);
            }
        }
        assert!((minimal_rotor(&Vector::from_row_slice(&[-1.0, 0.0, 0.0])).column(0) + Vector::from_row_slice(&[1.0, 0.0, 0.0])).norm() == 0.0);
    }

    #[test]
    fn linear_and_nonlinear_parts() {
        let mut rng = Rng::new(12);
        let (h, x, z) = (standard_normal(&mut rng, 6, 4), standard_normal(&mut rng, 6, 4), standard_normal(&mut rng, 6, 4));
        let c = SteeredConvolution::new(h.clone()).unwrap();
        assert!((c.linear_part(&x).unwrap() + c.nonlinear_part(&x).unwrap() - c.apply(&x).unwrap()).norm() < 1e-13);
        // quaternion steering is linear for every kernel
        let q = SteeredConvolution::with_steering(h, Arc::new(|u| left_multiplication(u).unwrap())).unwrap();
        assert!((q.apply(&(&x + &z)).unwrap() - q.apply(&x).unwrap() - q.apply(&z).unwrap()).norm() < 1e-13);
        assert_eq!(c.wiener_kernel().unwrap().len(), 6);
    }
}
