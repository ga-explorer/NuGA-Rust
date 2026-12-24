//! Polarization: every Fourier coefficient of a vector signal is a pair of counter-rotating circles (port of
//! `nuga/symmetry/polarization.py`).
//!
//! Theorem 6: with an oriented orthonormal basis (p, q) of the plane of z and e± = (p ± jq)/√2, z = αe₊ + βe₋. The curves
//! Re(αe₊e^{jθ}) and Re(βe₋e^{jθ}) are circles of radii |α|/√2 and |β|/√2 that turn in opposite senses, and the ellipse
//! Re(z e^{jθ}) has semi-axes (|α| ± |β|)/√2.
use super::kernels::{bilinear_dot, unit_root, CVector, Complex};
use super::operators::is_self_conjugate_sequence;
use super::transforms::{harmonic_count, phasor, SequenceTransform};
use crate::error::{value_err, Result};
use crate::mat::{Mat, Vector};
use std::f64::consts::FRAC_1_SQRT_2;

// ---------------------------------------------------------------- isotropy

/// True when w·w = 0 (no conjugation), that is, when Re(w e^{jθ}) is a circle.
pub fn is_isotropic(w: &CVector, tolerance: f64) -> bool {
    bilinear_dot(w, w).norm() <= tolerance * w.norm_squared().max(f64::from_bits(1))
}
/// sₖ·sₖ, computed by summation. It is 1 when 2k ≡ 0 (mod n) and 0 otherwise (Theorem 10).
pub fn sequence_self_product(n: usize, k: usize) -> Complex {
    (0..n).map(|i| unit_root(n, (2 * k * i) as i64)).sum::<Complex>() / n as f64
}
/// max − min of ‖Re(w e^{jθ})‖ over equally spaced angles; zero for a circle.
pub fn radius_spread(w: &CVector, samples: usize) -> f64 {
    let radius = |k: usize| {
        let e = unit_root(samples, k as i64);
        w.map(|z| (e * z).re).norm()
    };
    let (lo, hi) = (0..samples).map(radius).fold((f64::INFINITY, 0.0f64), |(lo, hi), r| (lo.min(r), hi.max(r)));
    hi - lo
}

// ---------------------------------------------------------------- decomposition of one coefficient

/// The component c·e±, whose trajectory Re(c e± e^{jθ}) is a circle in the oriented plane (p, q).
#[derive(Debug, Clone, PartialEq)]
pub struct CircularComponent {
    pub coefficient: Complex,
    pub is_plus: bool,
    pub p: Vector,
    pub q: Vector,
}
impl CircularComponent {
    /// The isotropic unit vector e₊ or e₋ = (p ± jq)/√2.
    pub fn basis(&self) -> CVector {
        let s = if self.is_plus { FRAC_1_SQRT_2 } else { -FRAC_1_SQRT_2 };
        CVector::from_fn(self.p.len(), |i, _| Complex::new(self.p[i] * FRAC_1_SQRT_2, self.q[i] * s))
    }
    /// The component c·e± itself.
    pub fn phasor(&self) -> CVector {
        self.basis() * self.coefficient
    }
    /// The radius of the circle.
    pub fn radius(&self) -> f64 {
        self.coefficient.norm() * FRAC_1_SQRT_2
    }
    /// +1 when the point turns from p to q (e₋), −1 when it turns from p to −q (e₊).
    pub fn sense(&self) -> i32 {
        if self.is_plus { -1 } else { 1 }
    }
    /// The point Re(c e± e^{jθ}).
    pub fn evaluate(&self, theta: f64) -> Vector {
        let e = Complex::new(theta.cos(), theta.sin());
        self.phasor().map(|z| (z * e).re)
    }
}

/// The two circles of a coefficient. `out_of_plane_residual` is non-zero only for a prescribed plane.
#[derive(Debug, Clone, PartialEq)]
pub struct PolarizationResult {
    pub plus: CircularComponent,
    pub minus: CircularComponent,
    pub is_linear: bool,
    pub out_of_plane_residual: f64,
}
impl PolarizationResult {
    /// The larger semi-axis of the ellipse.
    pub fn semi_major(&self) -> f64 {
        self.plus.radius() + self.minus.radius()
    }
    /// The smaller semi-axis of the ellipse.
    pub fn semi_minor(&self) -> f64 {
        (self.plus.radius() - self.minus.radius()).abs()
    }
    /// |c₊|² + |c₋|², which equals ‖z‖² for a plane that contains z.
    pub fn energy(&self) -> f64 {
        self.plus.coefficient.norm_sqr() + self.minus.coefficient.norm_sqr()
    }
    /// The sum of the two components.
    pub fn reconstruct(&self) -> CVector {
        self.plus.phasor() + self.minus.phasor()
    }
}

/// Split z in a prescribed oriented orthonormal plane. This is linear in z.
pub fn polarization_in_plane(z: &CVector, p: &Vector, q: &Vector) -> Result<PolarizationResult> {
    if p.len() != z.len() || q.len() != z.len() {
        return value_err("The plane and the vector must have the same number of channels.");
    }
    let part = |is_plus| {
        let mut c = CircularComponent { coefficient: Complex::new(0.0, 0.0), is_plus, p: p.clone(), q: q.clone() };
        c.coefficient = c.basis().dotc(z);
        c
    };
    let (plus, minus) = (part(true), part(false));
    let (a, b) = (z.map(|c| c.re), z.map(|c| c.im));
    let (aa, bb, ab) = (a.dot(&a), b.dot(&b), a.dot(&b));
    let cross = (aa * bb - ab * ab).max(0.0).sqrt();
    let out_of_plane_residual = (z - plus.phasor() - minus.phasor()).norm();
    Ok(PolarizationResult { plus, minus, is_linear: cross <= 1e-12 * (aa + bb).max(1.0), out_of_plane_residual })
}

fn axis(n: usize, k: usize) -> Vector {
    Vector::from_fn(n, |i, _| if i == k { 1.0 } else { 0.0 })
}

pub const LINEAR_TOLERANCE: f64 = 1e-12;

/// Split z in its own plane span{Re z, Im z}, oriented by Re z ∧ Im z. Exact, but not additive in z.
pub fn polarization(z: &CVector, tolerance: f64) -> Result<PolarizationResult> {
    let n = z.len();
    if n < 2 {
        return value_err("Polarization needs a vector with at least two channels.");
    }
    let (a, b) = (z.map(|c| c.re), z.map(|c| c.im));
    let scale = a.norm().max(b.norm());
    if scale == 0.0 {
        return Ok(PolarizationResult { is_linear: true, ..polarization_in_plane(z, &axis(n, 0), &axis(n, 1))? });
    }
    let (lead, other) = if a.norm() >= tolerance * scale { (a, b) } else { (b, a) };
    let p = &lead / lead.norm();
    let mut r = &other - &p * p.dot(&other);
    let is_linear = r.norm() <= tolerance * scale;
    if is_linear {
        // any plane through p works: use the coordinate axis least aligned with p
        let k = (1..n).fold(0, |best, i| if p[i].abs() < p[best].abs() { i } else { best });
        r = axis(n, k);
        r -= &p * p[k];
    }
    let mut q = &r / r.norm();
    q -= &p * p.dot(&q); // one more step keeps q ⟂ p when z is almost linearly polarized
    let norm = q.norm();
    Ok(PolarizationResult { is_linear, ..polarization_in_plane(z, &p, &(q / norm))? })
}

// ---------------------------------------------------------------- the polarized harmonic spectrum

/// Planes fixed by the channel symmetry (a linear analysis) or adapted to each coefficient (not additive).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum PlaneMode {
    #[default]
    SymmetryFixed,
    SignalAdaptive,
}

/// One component Re(w e^{j2πmt/T}); `circle` is `None` for an oscillation along a line.
#[derive(Debug, Clone, PartialEq)]
pub struct SpectrumComponent {
    pub harmonic: usize,
    /// The sequence k in symmetry-fixed mode; `None` for the DC and Nyquist components.
    pub piece: Option<usize>,
    pub phasor: CVector,
    pub circle: Option<CircularComponent>,
}
impl SpectrumComponent {
    /// False for an oscillation along a line.
    pub fn is_circle(&self) -> bool {
        self.circle.is_some()
    }
    /// The circle radius, or the half-length of the line.
    pub fn size(&self) -> f64 {
        self.circle.as_ref().map_or_else(|| self.phasor.norm(), |c| c.radius())
    }
}

/// The oriented orthonormal plane √2(Re sₖ, Im sₖ) of the sequence pair (k, n − k), 0 < k < n/2.
pub fn sequence_plane(n: usize, k: usize) -> Result<(Vector, Vector)> {
    let s = SequenceTransform::new(n)?.balanced_set(k) * Complex::from(std::f64::consts::SQRT_2);
    Ok((s.map(|z| z.re), s.map(|z| z.im)))
}

/// The analysis time → channels → geometry of a real periodic signal; every step preserves energy.
///
/// In symmetry-fixed mode each harmonic is split into its n sequence components; the pair (k, n−k) is a pair of
/// counter-rotating circles in one plane, and the zero and alternating sequences are lines (Theorem 10).
#[derive(Debug, Clone)]
pub struct PolarizedHarmonicSpectrum {
    pub period: usize,
    pub channels: usize,
    pub mode: PlaneMode,
    pub components: Vec<SpectrumComponent>,
}
impl PolarizedHarmonicSpectrum {
    /// The spectrum of a real T × N signal.
    pub fn analyze(x: &Mat, mode: PlaneMode) -> Result<Self> {
        let (period, n) = x.shape();
        if period == 0 {
            return value_err("The signal must have at least one sample.");
        }
        let seq = SequenceTransform::new(n)?;
        let planes = (1..n.div_ceil(2)).map(|k| sequence_plane(n, k)).collect::<Result<Vec<_>>>()?;
        let half = Complex::from(0.5);
        let line = |harmonic| SpectrumComponent { harmonic, piece: None, phasor: phasor(x, harmonic) * half, circle: None };
        let mut components = vec![line(0)];
        for harmonic in 1..=harmonic_count(period) {
            let z = phasor(x, harmonic);
            if mode == PlaneMode::SignalAdaptive {
                let pol = polarization(&z, LINEAR_TOLERANCE)?;
                components.extend([pol.plus, pol.minus].map(|c| SpectrumComponent { harmonic, piece: Some(0), phasor: c.phasor(), circle: Some(c) }));
                continue;
            }
            for (k, &coefficient) in seq.analyze(&z).iter().enumerate() {
                let circle = (!is_self_conjugate_sequence(n, k)).then(|| {
                    let (p, q) = planes[k.min(n - k) - 1].clone();
                    CircularComponent { coefficient, is_plus: 2 * k < n, p, q }
                });
                components.push(SpectrumComponent { harmonic, piece: Some(k), phasor: seq.balanced_set(k) * coefficient, circle });
            }
        }
        if period % 2 == 0 {
            components.push(line(period / 2));
        }
        Ok(PolarizedHarmonicSpectrum { period, channels: n, mode, components })
    }
    /// The T × N signal.
    pub fn reconstruct(&self) -> Mat {
        let mut x = Mat::zeros(self.period, self.channels);
        for c in &self.components {
            for t in 0..self.period {
                let e = unit_root(self.period, (c.harmonic * t) as i64);
                for j in 0..self.channels {
                    x[(t, j)] += (e * c.phasor[j]).re;
                }
            }
        }
        x
    }
    /// Equal to ‖x‖².
    pub fn energy(&self) -> f64 {
        let t = self.period as f64;
        let weight = |m: usize| if m == 0 || 2 * m == self.period { t } else { t / 2.0 };
        self.components.iter().map(|c| weight(c.harmonic) * c.phasor.norm_squared()).sum()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::Rng;
    use crate::symmetry::kernels::standard_normal;

    #[test]
    fn circles_rebuild_the_ellipse() {
        let mut rng = Rng::new(8);
        for n in 2..6 {
            let z = CVector::from_fn(n, |_, _| Complex::new(rng.standard_normal(), rng.standard_normal()));
            let r = polarization(&z, 1e-12).unwrap();
            assert!((r.reconstruct() - &z).norm() < 1e-14 * 4.0 && r.out_of_plane_residual < 1e-14 * 4.0);
            assert!((r.energy() - z.norm_squared()).abs() < 1e-13);
            assert!(is_isotropic(&r.plus.phasor(), 1e-12) && radius_spread(&r.minus.phasor(), 721) < 1e-14 * 4.0);
        }
        let line = CVector::from_vec(vec![Complex::new(1.0, 2.0), Complex::new(2.0, 4.0)]);
        assert!(polarization(&line, 1e-12).unwrap().is_linear);
        assert!(polarization(&CVector::zeros(3), 1e-12).unwrap().is_linear);
    }

    #[test]
    fn spectra_keep_the_signal_and_its_energy() {
        let mut rng = Rng::new(9);
        for (t, n) in [(8, 3), (7, 4), (2, 2), (1, 3)] {
            let x = standard_normal(&mut rng, t, n);
            for mode in [PlaneMode::SymmetryFixed, PlaneMode::SignalAdaptive] {
                let s = PolarizedHarmonicSpectrum::analyze(&x, mode).unwrap();
                assert!((s.reconstruct() - &x).norm() < 1e-13);
                assert!((s.energy() - x.norm_squared()).abs() < 1e-12);
            }
        }
    }
}
