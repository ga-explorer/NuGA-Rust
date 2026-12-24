//! Time–frequency analysis of vector signals: channel-uniform maps and instantaneous polarization (port of
//! `nuga/symmetry/time_frequency.py`).
//!
//! Theorem 14: a map applied to every channel alike commutes with every channel matrix, so symmetrical components can be
//! taken before or after windowing. Theorem 15: the polarization split of the analytic signal gives the instantaneous
//! ellipse. Signals are T × N matrices.
use super::kernels::{fft_columns, to_complex, CMat, CVector};
use super::polarization::{polarization, PolarizationResult, LINEAR_TOLERANCE};
use super::transforms::{dft, SequenceTransform};
use crate::error::{value_err, NugaError, Result};
use crate::mat::{Mat, Vector};
use std::f64::consts::PI;
use std::sync::Arc;

type LinearMap = Arc<dyn Fn(&CMat) -> CMat + Send + Sync>;

/// A linear map on scalar signals applied to every channel.
#[derive(Clone)]
pub struct ChannelUniformAnalysis {
    pub name: String,
    pub input_length: usize,
    map: LinearMap,
}
impl std::fmt::Debug for ChannelUniformAnalysis {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "<ChannelUniformAnalysis {}>", self.name)
    }
}
impl ChannelUniformAnalysis {
    /// `linear_map` takes a T × N matrix and returns a coefficients × N matrix, acting on every column alike.
    pub fn new(name: impl Into<String>, input_length: usize, linear_map: impl Fn(&CMat) -> CMat + Send + Sync + 'static) -> Self {
        ChannelUniformAnalysis { name: name.into(), input_length, map: Arc::new(linear_map) }
    }
    /// The map applied to every channel of a T × N signal.
    pub fn apply(&self, x: &CMat) -> Result<CMat> {
        if x.nrows() != self.input_length {
            return value_err(format!("Expected {} samples.", self.input_length));
        }
        Ok((self.map)(x))
    }
    /// [`Self::apply`] for a real signal.
    pub fn apply_real(&self, x: &Mat) -> Result<CMat> {
        self.apply(&to_complex(x))
    }
    /// max |W(g x) − g W(x)|, zero up to rounding for every channel matrix g.
    pub fn commutation_defect(&self, g: &CMat, x: &CMat) -> Result<f64> {
        let gt = g.transpose();
        Ok((self.apply(&(x * &gt))? - self.apply(x)? * gt).iter().map(|z| z.norm()).fold(0.0, f64::max))
    }
    /// Windowed unitary DFTs; coefficient index frame·L + bin.
    ///
    /// `circular` lets frames wrap around (then the STFT is a frame, see [`circular_stft_frame_bounds`]); otherwise only
    /// the frames that fit are kept.
    pub fn stft(window: &[f64], hop: usize, length: usize, circular: bool) -> Result<Self> {
        let size = window.len();
        if hop < 1 || size < 1 || size > length {
            return value_err("Need 1 ≤ hop and window length ≤ signal length.");
        }
        let frames = if circular { length / hop } else { (length - size) / hop + 1 };
        let window = window.to_vec();
        let run = move |x: &CMat| {
            let mut out = CMat::zeros(frames * size, x.ncols());
            for f in 0..frames {
                let part = CMat::from_fn(size, x.ncols(), |i, j| x[((f * hop + i) % length, j)] * window[i]);
                out.rows_mut(f * size, size).copy_from(&dft(&part));
            }
            out
        };
        Ok(Self::new(format!("STFT (L = {size}, hop {hop}{})", if circular { ", circular" } else { "" }), length, run))
    }
    /// The analytic map x ↦ x + jHx.
    pub fn analytic(length: usize) -> Self {
        Self::new("analytic map", length, analytic_signal)
    }
}

/// (A, B) with A‖x‖² ≤ ‖STFT x‖² ≤ B‖x‖²; A = B for a periodic Hann window with hop L/4.
pub fn circular_stft_frame_bounds(window: &[f64], hop: usize, length: usize) -> Result<(f64, f64)> {
    if hop < 1 || length < 1 {
        return value_err("The hop and the length must be positive.");
    }
    let mut total = vec![0.0; length];
    for f in 0..length / hop {
        for (i, w) in window.iter().enumerate() {
            total[(f * hop + i) % length] += w * w;
        }
    }
    Ok(total.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &x| (lo.min(x), hi.max(x))))
}
/// sin²(πn/L). (The symmetric Hann window has L − 1 in the denominator.)
pub fn periodic_hann(length: usize) -> Vec<f64> {
    (0..length).map(|i| (PI * i as f64 / length as f64).sin().powi(2)).collect()
}
/// The projectors sₖsₖᴴ.
pub fn sequence_projectors(n: usize) -> Result<Vec<CMat>> {
    let s = SequenceTransform::new(n)?;
    Ok((0..n).map(|k| s.balanced_set(k)).map(|v| &v * v.adjoint()).collect())
}
/// Energy per (piece, coefficient) of an analysis (coefficients × N); summed over pieces it is the tile energy.
pub fn piece_energies(analysis: &CMat, projectors: &[CMat]) -> Result<Mat> {
    let n = analysis.ncols();
    if projectors.iter().any(|p| p.shape() != (n, n)) {
        return value_err(format!("The projectors must have size {n} × {n}."));
    }
    let columns = analysis.transpose();
    let mut out = Mat::zeros(projectors.len(), analysis.nrows());
    for (i, p) in projectors.iter().enumerate() {
        for (j, v) in (p * &columns).column_iter().enumerate() {
            out[(i, j)] = v.norm_squared();
        }
    }
    Ok(out)
}

// ---------------------------------------------------------------- instantaneous polarization

/// x + jHx of every column (DC and Nyquist are kept once, so Re z = x for real x).
pub fn analytic_signal(x: &CMat) -> CMat {
    let t = x.nrows();
    let mut spectrum = fft_columns(x, false);
    for m in 0..t {
        let gain = if m == 0 || 2 * m == t { 1.0 } else if 2 * m < t { 2.0 } else { 0.0 };
        spectrum.row_mut(m).iter_mut().for_each(|z| *z *= gain);
    }
    fft_columns(&spectrum, true)
}
/// The coefficient vector at sample t.
fn sample(z: &CMat, t: usize) -> CVector {
    z.row(t).transpose()
}
/// The polarization split of the analytic signal at sample t.
pub fn instantaneous_polarization(z: &CMat, t: usize) -> Result<PolarizationResult> {
    if t >= z.nrows() {
        return Err(NugaError::Index(format!("The sample must be below {}.", z.nrows())));
    }
    polarization(&sample(z, t), LINEAR_TOLERANCE)
}
/// (‖Re w‖², ‖Im w‖², Re w · Im w).
fn gram(w: &CVector) -> (f64, f64, f64) {
    w.iter().fold((0.0, 0.0, 0.0), |g, z| (g.0 + z.re * z.re, g.1 + z.im * z.im, g.2 + z.re * z.im))
}
/// Semi-axes (major, minor) of the ellipse Re(w e^{jφ}).
pub fn semi_axes(w: &CVector) -> (f64, f64) {
    let (aa, bb, ab) = gram(w);
    let major = (0.5 * (aa + bb) + (0.5 * (aa - bb)).hypot(ab)).sqrt();
    // The product of the semi-axes is the area √(aa·bb − ab²), so the minor axis needs no cancelling difference.
    let area = (aa * bb - ab * ab).max(0.0).sqrt();
    (major, if major > 0.0 { area / major } else { 0.0 })
}
/// Unit major-axis direction of the ellipse (up to sign); zero for w = 0.
pub fn major_axis(w: &CVector) -> Vector {
    let (aa, bb, ab) = gram(w);
    let (s, c) = (0.5 * (2.0 * ab).atan2(aa - bb)).sin_cos();
    let axis = w.map(|z| c * z.re + s * z.im);
    let norm = axis.norm();
    if norm > 0.0 { axis / norm } else { axis }
}
/// q(t) = Sₙᴴ z(t) for every t, a T × n matrix.
pub fn instantaneous_symmetrical_components(z: &CMat) -> Result<CMat> {
    Ok(SequenceTransform::new(z.ncols())?.analyze_rows(z))
}
/// Turns of the major axis over the record, in the oriented plane (p, q), from a least-squares line through every
/// `step`-th sample.
pub fn major_axis_turns(z: &CMat, p: &Vector, q: &Vector, step: usize) -> Result<f64> {
    if p.len() != z.ncols() || q.len() != z.ncols() {
        return value_err("The plane and the signal must have the same number of channels.");
    }
    let times: Vec<usize> = (0..z.nrows()).step_by(step.max(1)).collect();
    if times.len() < 2 {
        return value_err("At least two samples are required.");
    }
    let mut angles: Vec<f64> = vec![];
    for &t in &times {
        let axis = major_axis(&sample(z, t));
        let angle = 2.0 * axis.dot(q).atan2(axis.dot(p));
        // unwrap: the step to the previous angle is taken in [−π, π]
        angles.push(angles.last().map_or(angle, |&last| angle - 2.0 * PI * ((angle - last) / (2.0 * PI)).round()));
    }
    let count = times.len() as f64;
    let (mean_t, mean_a) = (times.iter().sum::<usize>() as f64 / count, angles.iter().sum::<f64>() / count);
    let (sxy, sxx) = times.iter().zip(&angles).fold((0.0, 0.0), |(xy, xx), (&t, a)| {
        let d = t as f64 - mean_t;
        (xy + d * (a - mean_a), xx + d * d)
    });
    Ok(sxy / sxx / 2.0 * z.nrows() as f64 / (2.0 * PI))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::Rng;
    use crate::symmetry::kernels::standard_normal;

    #[test]
    fn channel_uniform_maps_commute_with_channel_matrices() {
        let mut rng = Rng::new(10);
        let x = to_complex(&standard_normal(&mut rng, 16, 3));
        let g = to_complex(&standard_normal(&mut rng, 3, 3));
        let window = periodic_hann(8);
        for w in [ChannelUniformAnalysis::stft(&window, 2, 16, true).unwrap(), ChannelUniformAnalysis::stft(&window, 4, 16, false).unwrap(), ChannelUniformAnalysis::analytic(16)] {
            assert!(w.commutation_defect(&g, &x).unwrap() < 1e-14 * 8.0, "{w:?}");
        }
        let (lo, hi) = circular_stft_frame_bounds(&window, 2, 16).unwrap();
        assert!((lo - hi).abs() < 1e-14);
        let stft = ChannelUniformAnalysis::stft(&window, 2, 16, true).unwrap().apply(&x).unwrap();
        assert!((stft.norm_squared() - lo * x.norm_squared()).abs() < 1e-12);
        let energies = piece_energies(&stft, &sequence_projectors(3).unwrap()).unwrap();
        assert!((energies.sum() - stft.norm_squared()).abs() < 1e-12);
    }

    #[test]
    fn a_turning_ellipse_is_followed() {
        let t = 256;
        let x = Mat::from_fn(t, 2, |k, j| {
            let (carrier, turn) = (2.0 * PI * 20.0 * k as f64 / t as f64, 2.0 * PI * 3.0 * k as f64 / t as f64);
            let (a, b) = (2.0 * carrier.cos(), 0.5 * carrier.sin());
            if j == 0 { a * turn.cos() - b * turn.sin() } else { a * turn.sin() + b * turn.cos() }
        });
        let z = analytic_signal(&to_complex(&x));
        assert!((z.map(|c| c.re) - &x).norm() < 1e-13);
        let (major, minor) = semi_axes(&sample(&z, 40));
        assert!((major - 2.0).abs() < 1e-12 && (minor - 0.5).abs() < 1e-12);
        let (p, q) = (Vector::from_row_slice(&[1.0, 0.0]), Vector::from_row_slice(&[0.0, 1.0]));
        assert!((major_axis_turns(&z, &p, &q, 4).unwrap() - 3.0).abs() < 1e-12);
        assert!((instantaneous_polarization(&z, 40).unwrap().semi_minor() - 0.5).abs() < 1e-12);
    }
}
