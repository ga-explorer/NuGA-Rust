//! Filters as functions of the frequency: Wiener filters, and the responses of steady Kalman filters and smoothers (port of `filtering/spectral.py`).
use super::covariance::{Conditioning, IntoCovariance};
use super::riccati::{FilterStep, SteadyState};
use crate::error::{value_err, Result};
use crate::mat::{self, Mat};
use crate::symmetry::complex::{ceye, cmax_abs, csolve};
use crate::symmetry::kernels::{fft_columns, imaginary_part, real_part, realify, to_complex, unrealify, CMat, Complex};
use crate::symmetry::{ConvolutionOperator, ModeDecomposition};

fn cis(angle: f64) -> Complex {
    Complex::from_polar(1.0, angle)
}

/// The best linear filter for a periodic signal in noise, if both have known spectra, from [`wiener_filter`].
#[derive(Debug, Clone)]
pub struct WienerFilter {
    /// The filter. It has the symmetry that both spectra have.
    pub operator: ConvolutionOperator,
    /// The spectrum of the error, one N × N matrix for each frequency.
    pub error_spectrum: Vec<CMat>,
}
impl WienerFilter {
    /// The covariance of the error at one time.
    pub fn error_covariance(&self) -> Mat {
        let n = self.operator.channels();
        self.error_spectrum.iter().fold(Mat::zeros(n, n), |sum, s| sum + real_part(s)) / self.error_spectrum.len() as f64
    }
}
fn checked_spectrum(s: &[CMat]) -> Result<Vec<CMat>> {
    let t = s.len();
    if t == 0 || s.iter().any(|a| a.shape() != (s[0].nrows(), s[0].nrows())) {
        return value_err("a spectrum needs one N × N matrix for each frequency");
    }
    let limit = 1e-9 * s.iter().map(cmax_abs).fold(0.0, f64::max);
    let mirror: Vec<CMat> = (0..t).map(|m| s[(t - m) % t].conjugate()).collect();
    if s.iter().zip(&mirror).any(|(a, b)| cmax_abs(&(a - a.adjoint())) > limit || cmax_abs(&(a - b)) > limit) {
        return value_err("the spectrum of a real signal is Hermitian, and it is conjugate at −m");
    }
    Ok(s.iter().zip(&mirror).map(|(a, b)| (a + b) * Complex::from(0.5)).collect())
}
/// The filter `S (S + N)⁻¹` for each frequency, which gives the least mean squared error for the signal.
///
/// The spectra have one N × N matrix for each of the T frequencies. The matrix m is the DFT `Σ R(s) e^{−2πi m s / T}` of the covariance
/// `R(s) = E[x(t + s) x(t)ᵀ]`. For a balanced signal, the filter multiplies each cell (sequence, harmonic) by one number between 0 and 1.
pub fn wiener_filter(signal_spectrum: &[CMat], noise_spectrum: &[CMat]) -> Result<WienerFilter> {
    let (s, v) = (checked_spectrum(signal_spectrum)?, checked_spectrum(noise_spectrum)?);
    let (t, n) = (s.len(), s[0].nrows());
    if v.len() != t || v[0].nrows() != n {
        return value_err("the spectra need the same size");
    }
    let w: Vec<CMat> = s.iter().zip(&v).map(|(a, b)| a * hermitian_pseudoinverse(&(a + b))).collect();
    let error_spectrum = s.iter().zip(&w).map(|(a, w)| a - w * a).collect();
    let taps = fft_columns(&CMat::from_fn(t, n * n, |m, k| w[m][(k / n, k % n)]), true);
    let taps = (0..t).map(|m| Mat::from_fn(n, n, |i, j| taps[(m, i * n + j)].re)).collect();
    Ok(WienerFilter { operator: ConvolutionOperator::new(taps)?, error_spectrum })
}
fn hermitian_pseudoinverse(a: &CMat) -> CMat {
    let (values, vectors) = mat::eigh(&realify(a));
    let limit = 1e-13 * values.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    let weights = mat::Vector::from_iterator(values.len(), values.iter().map(|v| if v.abs() > limit { 1.0 / v } else { 0.0 }));
    unrealify(&(mat::scale_cols(&vectors, &weights) * vectors.transpose()))
}
/// The spectrum of the signal `H x` of a stable system `x' = F x + w` at the frequencies m / T, one matrix for each of the T frequencies.
pub fn state_space_spectrum(matrix: &Mat, noise: impl IntoCovariance, period: usize, measurement_matrix: &Mat) -> Result<Vec<CMat>> {
    let (n, f, h) = (matrix.nrows(), to_complex(matrix), to_complex(measurement_matrix));
    let root = to_complex(noise.into_covariance(n)?.root());
    let at = |m: usize| {
        let a = &h * csolve(&(ceye(n) - &f * cis(-2.0 * std::f64::consts::PI * m as f64 / period as f64)), &root)?;
        Ok(&a * a.adjoint())
    };
    (0..period).map(at).collect()
}

/// The transfer matrices of a filter in its steady state.
///
/// The frequencies are angles in radians for each step. The input is the measurement z, and the output is the state.
#[derive(Debug, Clone)]
pub struct SteadyResponse {
    step: FilterStep,
    steady: SteadyState,
}
impl SteadyResponse {
    pub fn new(step: FilterStep) -> Result<Self> {
        let steady = step.steady_state()?;
        if !steady.is_stable {
            return value_err("the filter has no stable steady state");
        }
        Ok(Self { step, steady })
    }
    pub fn steady_state(&self) -> &SteadyState {
        &self.steady
    }
    /// From z to the estimate that uses the measurements up to the same time.
    pub fn filter(&self, angle: f64) -> Result<CMat> {
        let (k, n) = (&self.steady.gain, self.step.dimension());
        let a = (mat::eye(n) - k * self.step.measurement_matrix()) * self.step.matrix();
        csolve(&(ceye(n) - to_complex(&a) * cis(-angle)), &to_complex(k))
    }
    /// From z to the estimate of the state that uses the measurements before its time.
    pub fn prediction(&self, angle: f64) -> Result<CMat> {
        Ok(to_complex(self.step.matrix()) * self.filter(angle)? * cis(-angle))
    }
    /// From z to the estimate that uses all measurements before and after. For a stable F it is the Wiener filter.
    pub fn smoother(&self, angle: f64) -> Result<CMat> {
        let (f, n) = (self.step.matrix(), self.step.dimension());
        let g = Conditioning::new(&self.steady.estimate, f, self.step.noise())?.gain();
        csolve(&(ceye(n) - to_complex(&g) * cis(angle)), &(to_complex(&(mat::eye(n) - &g * f)) * self.filter(angle)?))
    }
    /// The blocks of `T H`, the response of the estimate to the true state, for each mode of a symmetry of the system.
    ///
    /// `response` is a result of the methods above. The block of a mode maps its [`crate::symmetry::Mode::mode_coordinates`] of the oscillating state
    /// to the ones of the estimate. Positive and negative frequencies together describe a complex mode, as positive and negative sequences do.
    pub fn mode_blocks(&self, response: &CMat, modes: &ModeDecomposition) -> Vec<CMat> {
        let t = response * to_complex(self.step.measurement_matrix());
        let i = Complex::new(0.0, 1.0);
        modes.modes().iter().map(|m| m.block(&real_part(&t)) + m.block(&imaginary_part(&t)) * i).collect()
    }
}
