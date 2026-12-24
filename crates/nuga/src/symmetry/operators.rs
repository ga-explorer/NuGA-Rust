//! Operators of the symmetry classes and the distance of an operator from a class (port of
//! `nuga/symmetry/operators.py`).
//!
//! Theorem 2: the group average is the orthogonal (Frobenius) projection onto the operators that commute with the group,
//! so ρ_G(A) = ‖A − average(A)‖/‖A‖ is the relative distance of A from the class.
use super::groups::{twisted_shift_matrix, SymmetryGroup};
use super::kernels::{commutator, fft_columns, fft_vector, realify, standard_normal, to_complex, unit_root, CMat, CVector, Complex, I, ZERO};
use super::transforms::{dft_matrix, joint_dft, SequenceTransform};
use crate::error::{value_err, Result};
use crate::mat::{self, Mat};
use crate::rng::Rng;

// ---------------------------------------------------------------- equivariant projection

/// The best approximation of A among the operators that commute with the group.
pub fn project(a: &Mat, group: &dyn SymmetryGroup) -> Result<Mat> {
    group.average(a)
}
/// ρ_G(A) = ‖A − average(A)‖/‖A‖ ∈ [0, 1] (0 for A = 0).
pub fn rho(a: &Mat, group: &dyn SymmetryGroup) -> Result<f64> {
    let (norm, average) = (mat::fro(a), group.average(a)?);
    Ok(if norm == 0.0 { 0.0 } else { mat::fro(&(a - average)) / norm })
}

/// Squared distances to the class of a smaller group, of a larger group, and between the two projections.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NestedResidual {
    pub to_small: f64,
    pub to_large: f64,
    pub between: f64,
}
impl NestedResidual {
    /// |to_large − (to_small + between)|, zero by Theorem 2.
    pub fn pythagoras_defect(&self) -> f64 {
        (self.to_large - (self.to_small + self.between)).abs()
    }
}
/// The nested identity for groups G₁ ⊂ G₂: it splits a distance into one part per layer of symmetry.
pub fn nested_residual(a: &Mat, smaller: &dyn SymmetryGroup, larger: &dyn SymmetryGroup) -> Result<NestedResidual> {
    let (p1, p2) = (smaller.average(a)?, larger.average(a)?);
    Ok(NestedResidual { to_small: (a - &p1).norm_squared(), to_large: (a - &p2).norm_squared(), between: (p1 - p2).norm_squared() })
}
/// ½(A − JAJ), which commutes with the complex structure J.
pub fn complex_linear_part(a: &Mat, j: &Mat) -> Mat {
    (a - j * a * j) * 0.5
}
/// ½(A + JAJ), which anticommutes with J.
pub fn conjugate_linear_part(a: &Mat, j: &Mat) -> Mat {
    (a + j * a * j) * 0.5
}
/// ‖[A, J]‖/(2‖A‖), the conjugate-linear share of A.
pub fn rho_j(a: &Mat, j: &Mat) -> f64 {
    let norm = mat::fro(a);
    if norm == 0.0 { 0.0 } else { mat::fro(&commutator(a, j)) / (2.0 * norm) }
}

// ---------------------------------------------------------------- balanced operators at one frequency

/// A balanced phase-domain operator Z_ij = c_{(i−j) mod n}, with Z sₖ = λₖ sₖ for the balanced sets sₖ.
#[derive(Debug, Clone)]
pub struct CirculantOperator {
    pub first_column: CVector,
    pub matrix: CMat,
    pub eigenvalues: CVector,
    sequences: SequenceTransform,
}
impl CirculantOperator {
    pub fn new(first_column: CVector) -> Result<Self> {
        let n = first_column.len();
        let sequences = SequenceTransform::new(n)?;
        Ok(CirculantOperator {
            matrix: CMat::from_fn(n, n, |i, j| first_column[(i + n - j) % n]),
            eigenvalues: fft_vector(&first_column, false),
            first_column,
            sequences,
        })
    }
    /// A circulant with random complex entries; symmetric when `reciprocal` is true.
    pub fn random(n: usize, rng: &mut Rng, reciprocal: bool) -> Result<Self> {
        let mut c = CVector::from_fn(n, |_, _| Complex::new(rng.standard_normal(), rng.standard_normal()));
        if reciprocal {
            for k in 1..=n / 2 {
                c[n - k] = c[k];
            }
        }
        Self::new(c)
    }
    pub fn phases(&self) -> usize {
        self.first_column.len()
    }
    /// `Z u`.
    pub fn apply(&self, u: &CVector) -> CVector {
        &self.matrix * u
    }
    /// Sₙ diag(λ) Sₙᴴ u (Proposition 3.1).
    pub fn apply_via_sequences(&self, u: &CVector) -> CVector {
        self.sequences.synthesize(&self.eigenvalues.component_mul(&self.sequences.analyze(u)))
    }
    /// Σ Z(qₖsₖ): pass the physical balanced sets through Z and add.
    pub fn apply_via_balanced_sets(&self, u: &CVector) -> CVector {
        (0..self.phases()).fold(CVector::zeros(self.phases()), |sum, k| sum + &self.matrix * self.sequences.component(u, k))
    }
    /// A counterexample: weighting the balanced sets by the *phase* phasors gives diag(λ)u, not Zu.
    pub fn draft_route(&self, u: &CVector) -> CVector {
        self.sequences.analyze(&(&self.matrix * self.sequences.synthesize(u)))
    }
    /// Z = Zᵀ.
    pub fn is_reciprocal(&self, tolerance: f64) -> bool {
        (&self.matrix - self.matrix.transpose()).norm() <= tolerance * self.matrix.norm().max(1.0)
    }
    /// max |λₖ − λ_{n−k}|, zero for a reciprocal device (Theorem 9(d)).
    pub fn reciprocity_gap(&self) -> f64 {
        let n = self.phases();
        (1..n).map(|k| (self.eigenvalues[k] - self.eigenvalues[n - k]).norm()).fold(0.0, f64::max)
    }
}

// ---------------------------------------------------------------- convolutions

/// The periodic convolution y(t) = Σ h(s) x(t − s) with one real N × N tap h(s) per sample.
///
/// With taps that commute with a channel group Γ these are all operators that commute with Γ × {time shifts}
/// (Theorem 3). For circulant taps the 2-D DFT turns the operator into multiplication by a surface H(k, m).
#[derive(Debug, Clone)]
pub struct ConvolutionOperator {
    taps: Vec<Mat>,
}
impl ConvolutionOperator {
    pub fn new(taps: Vec<Mat>) -> Result<Self> {
        if taps.is_empty() || !taps[0].is_square() || taps.iter().any(|h| h.shape() != taps[0].shape()) {
            return value_err("Taps must have shape (T, N, N) with T ≥ 1.");
        }
        Ok(ConvolutionOperator { taps })
    }
    /// Balanced convolution from a kernel c[i, s] (n × T): tap s is the circulant with first column c[:, s].
    pub fn from_circulant_kernel(kernel: &Mat) -> Result<Self> {
        let n = kernel.nrows();
        Self::new((0..kernel.ncols()).map(|s| Mat::from_fn(n, n, |i, j| kernel[((i + n - j) % n, s)])).collect())
    }
    /// A convolution with random taps that commute with the channel group.
    pub fn random_equivariant(channel_group: &dyn SymmetryGroup, period: usize, rng: &mut Rng) -> Result<Self> {
        let n = channel_group.dimension();
        Self::new((0..period).map(|_| channel_group.average_of_checked(&standard_normal(rng, n, n))).collect())
    }
    pub fn taps(&self) -> &[Mat] {
        &self.taps
    }
    pub fn period(&self) -> usize {
        self.taps.len()
    }
    pub fn channels(&self) -> usize {
        self.taps[0].nrows()
    }
    /// Direct evaluation on a T × N signal.
    pub fn apply(&self, x: &Mat) -> Result<Mat> {
        let (t, n) = (self.period(), self.channels());
        if x.shape() != (t, n) {
            return value_err(format!("Expected a signal of shape ({t}, {n})."));
        }
        let columns = x.transpose();
        let mut y = mat::zeros(n, t);
        for (s, h) in self.taps.iter().enumerate() {
            let image = h * &columns;
            for k in 0..t {
                let mut target = y.column_mut((k + s) % t);
                target += image.column(k);
            }
        }
        Ok(y.transpose())
    }
    /// Ĥ(m) = Σ h(s) e^{−j2πms/T}, one N × N matrix per harmonic.
    pub fn transfer_matrices(&self) -> Vec<CMat> {
        let (t, n) = (self.period(), self.channels());
        let flat = fft_columns(&CMat::from_fn(t, n * n, |s, k| self.taps[s].as_slice()[k].into()), false);
        (0..t).map(|m| CMat::from_iterator(n, n, flat.row(m).iter().copied())).collect()
    }
    /// H(k, m) = sₖᴴ Ĥ(m) sₖ, an N × T matrix, for circulant taps: Y(k, m) = H(k, m) X(k, m).
    pub fn transfer_surface(&self) -> Result<CMat> {
        let s = SequenceTransform::new(self.channels())?;
        let transfer = self.transfer_matrices();
        Ok(CMat::from_fn(self.channels(), self.period(), |k, m| s.balanced_set(k).dotc(&(&transfer[m] * s.balanced_set(k)))))
    }
    /// The operator on flattened signals: block (t, t′) is h(t − t′).
    pub fn to_matrix(&self) -> Mat {
        let (t, n) = (self.period(), self.channels());
        Mat::from_fn(t * n, t * n, |i, j| self.taps[(i / n + t - j / n) % t][(i % n, j % n)])
    }
}

// ---------------------------------------------------------------- Hilbert transform

fn has_zero_mean(period: usize, m: usize) -> bool {
    m != 0 && 2 * m != period
}
fn hilbert_multiplier(period: usize, m: usize) -> Complex {
    if !has_zero_mean(period, m) {
        ZERO
    } else if 2 * m < period {
        -I
    } else {
        I
    }
}
/// The channel-wise periodic Hilbert transform (multiplier −j·sign m, zero at DC and Nyquist) of a real signal.
pub fn hilbert(x: &Mat) -> Mat {
    let mut spectrum = fft_columns(&to_complex(x), false);
    for m in 0..x.nrows() {
        spectrum.row_mut(m).iter_mut().for_each(|z| *z *= hilbert_multiplier(x.nrows(), m));
    }
    fft_columns(&spectrum, true).map(|z| z.re)
}
/// Re(Fᴴ diag(multiplier) F) ⊗ I.
fn multiplier_matrix(period: usize, channels: usize, multiplier: impl Fn(usize) -> Complex) -> Mat {
    let f = dft_matrix(period);
    let mut weighted = f.clone();
    for m in 0..period {
        weighted.row_mut(m).iter_mut().for_each(|z| *z *= multiplier(m));
    }
    f.ad_mul(&weighted).map(|z| z.re).kronecker(&mat::eye(channels))
}
/// The Hilbert transform on flattened signals. H² = −(zero-mean projector), and every time-invariant operator commutes
/// with H (Theorem 4).
pub fn hilbert_matrix(period: usize, channels: usize) -> Mat {
    multiplier_matrix(period, channels, |m| hilbert_multiplier(period, m))
}
/// The projector onto the signals without DC (and, for even T, Nyquist) component.
pub fn zero_mean_projector(period: usize, channels: usize) -> Mat {
    multiplier_matrix(period, channels, |m| if has_zero_mean(period, m) { Complex::new(1.0, 0.0) } else { ZERO })
}
/// ½(P₀AP₀ + HAH), the conjugate-linear part relative to H; zero for every time-invariant A.
pub fn conjugate_part_on_zero_mean(a: &Mat, period: usize, channels: usize) -> Result<Mat> {
    let d = period * channels;
    if a.shape() != (d, d) {
        return value_err(format!("The operator must have size {d} × {d}."));
    }
    let (h, p) = (hilbert_matrix(period, channels), zero_mean_projector(period, channels));
    Ok((&p * a * &p + &h * a * &h) * 0.5)
}

// ---------------------------------------------------------------- rotating-frame operators

/// A rotating-frame ("dq") operator on a complex periodic signal z(t) = x_α + j x_β.
///
/// In the frame z_dq = e^{−jω₀t} z it is z_dq ↦ a ∗ z_dq + b ∗ conj(z_dq), with ω₀ at bin `base_bin`. These are the
/// operators that commute with the twisted shifts (Theorem 5). Bin m is coupled only to itself and its mirror 2m₀ − m.
#[derive(Debug, Clone)]
pub struct RotatingFrameOperator {
    pub base_bin: usize,
    pub a: CVector,
    pub b: CVector,
    a_hat: CVector,
    b_hat: CVector,
}
impl RotatingFrameOperator {
    pub fn new(base_bin: i64, a: CVector, b: CVector) -> Result<Self> {
        if a.is_empty() || a.len() != b.len() {
            return value_err("Kernels a and b must be vectors of the same length.");
        }
        Ok(RotatingFrameOperator { base_bin: base_bin.rem_euclid(a.len() as i64) as usize, a_hat: fft_vector(&a, false), b_hat: fft_vector(&b, false), a, b })
    }
    /// Memoryless gains on the d and q axes.
    pub fn from_dq_gains(period: usize, base_bin: i64, d_gain: f64, q_gain: f64) -> Result<Self> {
        let impulse = |x: f64| CVector::from_fn(period, |i, _| Complex::from(if i == 0 { x } else { 0.0 }));
        Self::new(base_bin, impulse((d_gain + q_gain) / 2.0), impulse((d_gain - q_gain) / 2.0))
    }
    /// From the unscaled DFTs A(ν), B(ν) of the kernels.
    pub fn from_multipliers(base_bin: i64, a: &CVector, b: &CVector) -> Result<Self> {
        Self::new(base_bin, fft_vector(a, true), fft_vector(b, true))
    }
    pub fn period(&self) -> usize {
        self.a.len()
    }
    /// The operator on every column of z.
    pub fn apply(&self, z: &CMat) -> Result<CMat> {
        let t = self.period();
        if z.nrows() != t {
            return value_err(format!("Expected {t} samples."));
        }
        let frame = CVector::from_fn(t, |k, _| unit_root(t, (self.base_bin * k) as i64));
        let zdq = CMat::from_fn(t, z.ncols(), |k, j| frame[k].conj() * z[(k, j)]);
        let (direct, conjugate) = (fft_columns(&zdq, false), fft_columns(&zdq.conjugate(), false));
        let spectrum = CMat::from_fn(t, z.ncols(), |m, j| self.a_hat[m] * direct[(m, j)] + self.b_hat[m] * conjugate[(m, j)]);
        let y = fft_columns(&spectrum, true);
        Ok(CMat::from_fn(t, z.ncols(), |k, j| frame[k] * y[(k, j)]))
    }
    /// The operator on (Re z, Im z) ∈ ℝ²ᵀ.
    pub fn to_real_matrix(&self) -> Mat {
        let t = self.period();
        let input = CMat::from_fn(t, 2 * t, |i, j| if i == j { Complex::new(1.0, 0.0) } else if i + t == j { I } else { ZERO });
        let y = self.apply(&input).expect("the input has one row per sample");
        Mat::from_fn(2 * t, 2 * t, |i, j| if i < t { y[(i, j)].re } else { y[(i - t, j)].im })
    }
    fn bin(&self, m: i64) -> usize {
        m.rem_euclid(self.period() as i64) as usize
    }
    /// The bin 2·base_bin − m that is coupled to bin m.
    pub fn mirror_bin(&self, m: i64) -> usize {
        self.bin(2 * self.base_bin as i64 - m)
    }
    /// Gain of input bin m into bin m, and gain of conj X(m) into the mirror bin.
    pub fn frequency_response(&self, m: i64) -> (Complex, Complex) {
        let base = self.base_bin as i64;
        (self.a_hat[self.bin(m - base)], self.b_hat[self.bin(base - m)])
    }
    /// The conjugate-linear share |B|/√(|A|² + |B|²) of the mirror pair through bin m.
    pub fn pair_rho(&self, m: i64) -> f64 {
        let (direct, mirror) = self.frequency_response(m);
        let denominator = direct.norm().hypot(mirror.norm());
        if denominator == 0.0 { 0.0 } else { mirror.norm() / denominator }
    }
    /// M(ν) = [[A(ν), B(ν)], [conj B(−ν), conj A(−ν)]] (Theorem 20).
    pub fn augmented_block(&self, nu: i64) -> CMat {
        let (p, m) = (self.bin(nu), self.bin(-nu));
        CMat::from_row_slice(2, 2, &[self.a_hat[p], self.b_hat[p], self.b_hat[m].conj(), self.a_hat[m].conj()])
    }
    /// min over ν of λ_min(½(M + Mᴴ)); it equals λ_min of the symmetric part of [`Self::to_real_matrix`].
    pub fn min_augmented_hermitian_eigenvalue(&self) -> f64 {
        let smallest = |nu: usize| {
            let m = self.augmented_block(nu as i64);
            let (a, d) = (m[(0, 0)].re, m[(1, 1)].re);
            let off = (m[(0, 1)] + m[(1, 0)].conj()) * 0.5;
            0.5 * (a + d) - (0.5 * (a - d)).hypot(off.norm())
        };
        (0..self.period()).map(smallest).fold(f64::INFINITY, f64::min)
    }
    /// ⟨x, Lx⟩ ≥ 0 for every x (Theorem 20).
    pub fn is_passive(&self, tolerance: f64) -> bool {
        self.min_augmented_hermitian_eigenvalue() >= -tolerance
    }
    /// The realified twisted shift, which commutes with the operator.
    pub fn twisted_shift(&self, s: i64) -> Mat {
        realify(&twisted_shift_matrix(self.period(), self.base_bin as i64, s))
    }
}

// ---------------------------------------------------------------- several coupled circuits

/// The cn × cn phase impedance of c transposed n-phase circuits (index circuit·n + phase).
///
/// Block (a, b) has `self_terms[a, b]` on its diagonal and `mutual_terms[a, b]` elsewhere.
pub fn transposed_line(n: usize, self_terms: &CMat, mutual_terms: &CMat) -> Result<CMat> {
    if !self_terms.is_square() || self_terms.shape() != mutual_terms.shape() {
        return value_err("The self and mutual tables must both be c × c.");
    }
    let c = self_terms.nrows();
    Ok(CMat::from_fn(c * n, c * n, |i, j| if i % n == j % n { self_terms } else { mutual_terms }[(i / n, j / n)]))
}
/// I_c ⊗ Sₙ.
fn stacked_sequences(circuits: usize, n: usize) -> Result<CMat> {
    Ok(CMat::identity(circuits, circuits).kronecker(SequenceTransform::new(n)?.matrix()))
}
/// (I ⊗ Sₙ)ᴴ Z (I ⊗ Sₙ), index circuit·n + sequence.
pub fn sequence_domain(z: &CMat, n: usize) -> Result<CMat> {
    if !z.is_square() || n == 0 || z.nrows() % n != 0 {
        return value_err("Z must be square of size c·n.");
    }
    let s = stacked_sequences(z.nrows() / n, n)?;
    Ok(s.ad_mul(&(z * &s)))
}
/// The c × c network of every sequence (Proposition 12.1).
pub fn sequence_networks(z: &CMat, n: usize) -> Result<Vec<CMat>> {
    let zq = sequence_domain(z, n)?;
    let c = z.nrows() / n;
    Ok((0..n).map(|k| CMat::from_fn(c, c, |a, b| zq[(a * n + k, b * n + k)])).collect())
}
/// Inverse of [`sequence_networks`] for a matrix without coupling between sequences.
pub fn from_sequence_networks(networks: &[CMat]) -> Result<CMat> {
    let n = networks.len();
    let c = networks.first().map_or(0, |m| m.nrows());
    if networks.iter().any(|m| m.shape() != (c, c)) {
        return value_err("The networks must be square and of the same size.");
    }
    let s = stacked_sequences(c, n)?;
    let zq = CMat::from_fn(c * n, c * n, |i, j| if i % n == j % n { networks[i % n][(i / n, j / n)] } else { ZERO });
    Ok(&s * zq * s.adjoint())
}
/// Norm of the coupling between different sequences; zero when every n × n block is circulant.
pub fn off_sequence_coupling(z: &CMat, n: usize) -> Result<f64> {
    let mut zq = sequence_domain(z, n)?;
    for i in 0..zq.nrows() {
        for j in (i % n..zq.ncols()).step_by(n) {
            zq[(i, j)] = ZERO;
        }
    }
    Ok(zq.norm())
}
/// Zero-sequence network zs + (n−1)zm and the network zs − zm of all other sequences.
pub fn predicted_networks(n: usize, self_terms: &CMat, mutual_terms: &CMat) -> (CMat, CMat) {
    (self_terms + mutual_terms * Complex::from((n - 1) as f64), self_terms - mutual_terms)
}

// ---------------------------------------------------------------- invariants

/// |‖x‖² − Σ|X(k, m)|²| of the joint DFT (Theorem 9(a)).
pub fn parseval_defect(x: &Mat) -> f64 {
    (x.norm_squared() - joint_dft(x).norm_squared()).abs()
}
/// max |X(−k, −m) − conj X(k, m)| (Theorem 9(b)); zero for the spectrum of a real signal.
pub fn real_pairing_defect(spectrum: &CMat) -> f64 {
    (mirror(spectrum) - spectrum.conjugate()).iter().map(|z| z.norm()).fold(0.0, f64::max)
}
/// S(−k, −m).
pub(crate) fn mirror(s: &CMat) -> CMat {
    let (n, t) = s.shape();
    CMat::from_fn(n, t, |k, m| s[((n - k) % n, (t - m) % t)])
}
/// True for k = 0 and, for even n, k = n/2.
pub fn is_self_conjugate_sequence(n: usize, k: usize) -> bool {
    2 * k % n == 0
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::symmetry::groups::{channel_and_time, cyclic_channel_shift, cyclic_phase_shift, cyclic_phase_shift_with_quarter_turn, twisted_time_shift};
    use crate::symmetry::transforms::inverse_joint_dft;

    #[test]
    fn circulants() {
        let mut rng = Rng::new(4);
        for n in 2..7 {
            let z = CirculantOperator::random(n, &mut rng, n % 2 == 0).unwrap();
            let u = CVector::from_fn(n, |_, _| Complex::new(rng.standard_normal(), rng.standard_normal()));
            let y = z.apply(&u);
            assert!((z.apply_via_sequences(&u) - &y).norm() < 1e-13);
            assert!((z.apply_via_balanced_sets(&u) - &y).norm() < 1e-13);
            assert!((z.draft_route(&u) - z.eigenvalues.component_mul(&u)).norm() < 1e-13);
            assert_eq!(z.is_reciprocal(1e-12), z.reciprocity_gap() < 1e-12);
        }
    }

    #[test]
    fn convolutions_are_the_equivariant_operators() {
        let mut rng = Rng::new(5);
        let group = cyclic_channel_shift(3).unwrap();
        let h = ConvolutionOperator::random_equivariant(&*group, 4, &mut rng).unwrap();
        assert!(rho(&h.to_matrix(), &*channel_and_time(group, 4).unwrap()).unwrap() < 1e-14);
        let x = standard_normal(&mut rng, 4, 3);
        let y = h.apply(&x).unwrap();
        let flat = |m: &Mat| Mat::from_column_slice(12, 1, &mat::to_row_vec(m));
        assert!((h.to_matrix() * flat(&x) - flat(&y)).norm() < 1e-13);
        let product = h.transfer_surface().unwrap().component_mul(&joint_dft(&x));
        assert!((inverse_joint_dft(&product) - &y).norm() < 1e-13);
        assert!(mat::fro(&conjugate_part_on_zero_mean(&h.to_matrix(), 4, 3).unwrap()) < 1e-13);
        let hilbert_signal = hilbert_matrix(4, 3) * flat(&x);
        assert!((hilbert_signal - flat(&hilbert(&x))).norm() < 1e-14);
    }

    #[test]
    fn rotating_frames_commute_with_twisted_shifts() {
        let mut rng = Rng::new(6);
        let mut kernel = || CVector::from_fn(7, |_, _| Complex::new(rng.standard_normal(), rng.standard_normal()));
        let op = RotatingFrameOperator::new(2, kernel(), kernel()).unwrap();
        let m = op.to_real_matrix();
        assert!(rho(&m, &*twisted_time_shift(7, 2).unwrap()).unwrap() < 1e-14);
        let smallest = mat::eigvalsh(&((&m + m.transpose()) * 0.5))[0];
        assert!((smallest - op.min_augmented_hermitian_eigenvalue()).abs() < 1e-13);
        assert!(RotatingFrameOperator::from_dq_gains(5, 1, 2.0, 0.5).unwrap().is_passive(1e-12));
    }

    #[test]
    fn nested_distances_and_networks() {
        let mut rng = Rng::new(7);
        let a = standard_normal(&mut rng, 6, 6);
        let r = nested_residual(&a, &*cyclic_phase_shift(3).unwrap(), &*cyclic_phase_shift_with_quarter_turn(3).unwrap()).unwrap();
        assert!(r.pythagoras_defect() < 1e-13 * r.to_large);
        let mut table = || CMat::from_fn(2, 2, |_, _| Complex::new(rng.standard_normal(), rng.standard_normal()));
        let (zs, zm) = (table(), table());
        let z = transposed_line(3, &zs, &zm).unwrap();
        assert!(off_sequence_coupling(&z, 3).unwrap() < 1e-13);
        let networks = sequence_networks(&z, 3).unwrap();
        let (zero, other) = predicted_networks(3, &zs, &zm);
        assert!((&networks[0] - zero).norm() + (&networks[1] - other).norm() < 1e-13);
        assert!((from_sequence_networks(&networks).unwrap() - z).norm() < 1e-13);
    }
}
