//! Passivity, gain and stability on the symmetry classes (Theorems 19–21; port of `nuga/symmetry/passivity.py`).
//!
//! An operator A is passive when ⟨x, Ax⟩ ≥ 0 for every x. Projecting on a symmetry class never decreases
//! λ_min(½(A + Aᵀ)) and never increases the gain ‖A‖₂.
use super::groups::SymmetryGroup;
use super::kernels::{realify, CMat, CVector, Complex};
use super::operators::{mirror, CirculantOperator};
use super::transforms::dft_matrix;
use crate::error::{value_err, Result};
use crate::mat::{self, Mat};

/// ½(A + Aᵀ).
pub fn symmetric_part(a: &Mat) -> Mat {
    (a + a.transpose()) * 0.5
}
/// The passivity margin λ_min(½(A + Aᵀ)); negative when A is not passive.
pub fn min_symmetric_eigenvalue(a: &Mat) -> f64 {
    mat::eigvalsh(a).first().copied().unwrap_or(0.0)
}
/// True if the symmetric part of A is positive semidefinite.
pub fn is_passive(a: &Mat, tolerance: f64) -> bool {
    min_symmetric_eigenvalue(a) >= -tolerance
}
/// The L² gain ‖A‖₂.
pub fn gain(a: &Mat) -> f64 {
    mat::norm2(a)
}

/// Theorem 19(c): λ_min(sym A) ≥ margin − residual, with the margin of the projection of A.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PassivityCertificate {
    pub margin: f64,
    pub residual: f64,
    pub frobenius_residual: f64,
}
impl PassivityCertificate {
    /// The guaranteed lower bound margin − residual of λ_min(sym A).
    pub fn lower_bound(&self) -> f64 {
        self.margin - self.residual
    }
    /// A is strictly passive.
    pub fn certified(&self) -> bool {
        self.residual < self.margin
    }
    /// The cheaper sufficient condition ρ_G(A)‖A‖_F < margin.
    pub fn frobenius_certified(&self) -> bool {
        self.frobenius_residual < self.margin
    }
}
/// Passivity of A from the projection on the class of the group and the size of the rest (Theorem 19(c)).
pub fn certify_passivity(a: &Mat, group: &dyn SymmetryGroup) -> Result<PassivityCertificate> {
    let projected = group.average(a)?;
    let residual = a - &projected;
    Ok(PassivityCertificate { margin: min_symmetric_eigenvalue(&projected), residual: gain(&residual), frobenius_residual: mat::fro(&residual) })
}

/// The real operator on flattened signals (T, n) of a ℤₙ × ℤ_T convolution with transfer surface H(k, m).
///
/// It is passive exactly when Re H ≥ 0 everywhere (Theorem 19(a)).
pub fn operator_from_surface(h: &CMat) -> Result<Mat> {
    let (n, period) = h.shape();
    let w = dft_matrix(period).kronecker(&dft_matrix(n));
    let weighted = CMat::from_fn(n * period, n * period, |i, j| h[(i % n, i / n)] * w[(i, j)]);
    let a = w.ad_mul(&weighted);
    let largest = a.iter().map(|z| z.norm()).fold(1.0, f64::max);
    if a.iter().any(|z| z.im.abs() > 1e-9 * largest) {
        return value_err("The surface must satisfy H(−k, −m) = conj H(k, m) for a real operator.");
    }
    Ok(a.map(|z| z.re))
}
/// min Re H over the transfer surface.
pub fn min_real_part(surface: &CMat) -> f64 {
    surface.iter().map(|z| z.re).fold(f64::INFINITY, f64::min)
}
/// ½(H + conj H(−k, −m)), the surface of a real operator.
pub fn symmetrize_surface(h: &CMat) -> CMat {
    (h + mirror(h).conjugate()) * Complex::from(0.5)
}

/// A real 2 × 2 map split as rI + sJ plus a conjugate-linear part of size |b|: passive iff r ≥ |b| (Theorem 20(b)).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MemorylessPassivity {
    pub r: f64,
    pub s: f64,
    pub conjugate_magnitude: f64,
}
impl MemorylessPassivity {
    /// ρ_J of a passive memoryless map is at most 1/√2.
    pub const PASSIVE_RHO_BOUND: f64 = std::f64::consts::FRAC_1_SQRT_2;

    /// The split of a real 2 × 2 matrix.
    pub fn from_matrix(m: &Mat) -> Result<Self> {
        if m.shape() != (2, 2) {
            return value_err("A 2 × 2 map is required.");
        }
        Ok(MemorylessPassivity {
            r: (m[(0, 0)] + m[(1, 1)]) / 2.0,
            s: (m[(1, 0)] - m[(0, 1)]) / 2.0,
            conjugate_magnitude: (m[(0, 0)] - m[(1, 1)]).hypot(m[(0, 1)] + m[(1, 0)]) / 2.0,
        })
    }
    /// The split of `diag(d_gain, q_gain)`.
    pub fn from_dq_gains(d_gain: f64, q_gain: f64) -> Self {
        MemorylessPassivity { r: (d_gain + q_gain) / 2.0, s: 0.0, conjugate_magnitude: (d_gain - q_gain).abs() / 2.0 }
    }
    /// True iff `r ≥ |b|`.
    pub fn is_passive(&self) -> bool {
        self.r >= self.conjugate_magnitude - 1e-15
    }
    /// The conjugate-linear share of the map.
    pub fn rho_j(&self) -> f64 {
        let d = self.r.hypot(self.s).hypot(self.conjugate_magnitude);
        if d == 0.0 { 0.0 } else { self.conjugate_magnitude / d }
    }
}

/// Stability of a balanced (circulant) state matrix, one scalar test per sequence (Theorem 21).
///
/// Any perturbation with ‖Δ‖₂ < `margin` = −max Re μₖ, balanced or not, leaves the loop stable (Bauer–Fike).
#[derive(Debug, Clone)]
pub struct BalancedStability {
    pub state_matrix: CirculantOperator,
    pub margin: f64,
}
impl BalancedStability {
    pub fn new(first_column: CVector) -> Result<Self> {
        let state_matrix = CirculantOperator::new(first_column)?;
        let margin = -state_matrix.eigenvalues.iter().map(|z| z.re).fold(f64::NEG_INFINITY, f64::max);
        Ok(BalancedStability { state_matrix, margin })
    }
    /// The eigenvalues μₖ, one per sequence.
    pub fn sequence_eigenvalues(&self) -> &CVector {
        &self.state_matrix.eigenvalues
    }
    /// True if all eigenvalues have a negative real part.
    pub fn is_stable(&self) -> bool {
        self.margin > 0.0
    }
    /// True if the gain ‖Δ‖₂ of the perturbation is below the margin.
    pub fn certifies(&self, perturbation: &CMat) -> bool {
        gain(&realify(perturbation)) < self.margin
    }
    /// The largest real part of the eigenvalues of the perturbed matrix.
    pub fn spectral_abscissa(&self, perturbation: &CMat) -> Result<f64> {
        if perturbation.shape() != self.state_matrix.matrix.shape() {
            return value_err("The perturbation must have the size of the state matrix.");
        }
        // the realification has the eigenvalues of the complex matrix and their conjugates
        let m = realify(&(&self.state_matrix.matrix + perturbation));
        let largest = m.clone().complex_eigenvalues().iter().map(|z| z.re).fold(f64::NEG_INFINITY, f64::max);
        Ok(largest)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::Rng;
    use crate::symmetry::groups::cyclic_channel_shift;
    use crate::symmetry::kernels::standard_normal;

    #[test]
    fn projection_keeps_passivity() {
        let mut rng = Rng::new(13);
        let a = standard_normal(&mut rng, 4, 4) * 0.1 + mat::eye(4);
        let c = certify_passivity(&a, &*cyclic_channel_shift(4).unwrap()).unwrap();
        assert!(c.margin >= min_symmetric_eigenvalue(&a) - 1e-14);
        assert!(c.lower_bound() <= min_symmetric_eigenvalue(&a) + 1e-14);
        assert!(c.certified() && !c.frobenius_certified() | c.certified());
    }

    #[test]
    fn surfaces_and_stability() {
        let mut rng = Rng::new(14);
        let h = CMat::from_fn(3, 5, |_, _| Complex::new(rng.standard_normal(), rng.standard_normal()));
        assert!(operator_from_surface(&h).is_err());
        let h = symmetrize_surface(&h);
        let a = operator_from_surface(&h).unwrap();
        assert!((min_symmetric_eigenvalue(&a) - min_real_part(&h)).abs() < 1e-13);
        let loop_ = BalancedStability::new(CVector::from_vec([-2.0, 0.5, 0.3].map(Complex::from).to_vec())).unwrap();
        assert!(loop_.is_stable() && (loop_.margin - 1.2).abs() < 1e-14);
        let delta = CMat::from_fn(3, 3, |i, j| Complex::from(if i == j { 0.0 } else { 0.4 }));
        assert!(loop_.certifies(&delta) && loop_.spectral_abscissa(&delta).unwrap() < 0.0);
        assert!((loop_.spectral_abscissa(&CMat::zeros(3, 3)).unwrap() + 1.2).abs() < 1e-14);
        assert!(MemorylessPassivity::from_dq_gains(2.0, 0.0).is_passive() && !MemorylessPassivity::from_dq_gains(2.0, -0.1).is_passive());
    }
}
