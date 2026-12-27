//! Transforms attached to the cyclic symmetries: sequence, Clarke, joint and analytic transforms, and the DFT rotor
//! (port of `nuga/symmetry/transforms.py`).
//!
//! All DFTs are unitary (factor 1/√L), except the amplitude phasor of [`phasor`]. Signals are T × N matrices: time first,
//! as in [`crate::signals`]. Indices are 0-based; the sequence bin k carries sₖ = (α^{ik})ᵢ/√n, α = e^{j2π/n}.
use super::groups::reversal_matrix;
use super::kernels::{block, complex_rank, fft_columns, realify, to_complex, unit_root, unrealify, CMat, CVector, Complex, I, ONE, ZERO};
use crate::error::{value_err, Result};
use crate::mat::{self, Mat, Vector};
use crate::{Outermorphism, Space};
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4, PI};
use std::sync::OnceLock;

/// The unitary DFT matrix e^{−j2πmt/L}/√L.
pub fn dft_matrix(length: usize) -> CMat {
    let scale = 1.0 / (length as f64).sqrt();
    CMat::from_fn(length, length, |m, t| unit_root(length, -((m * t) as i64)) * scale)
}
/// Forward unitary DFT of every column (time is axis 0).
pub fn dft(x: &CMat) -> CMat {
    fft_columns(x, false) * Complex::from(1.0 / (x.nrows() as f64).sqrt())
}
/// Inverse unitary DFT of every column.
pub fn idft(x: &CMat) -> CMat {
    fft_columns(x, true) * Complex::from((x.nrows() as f64).sqrt())
}

// ---------------------------------------------------------------- symmetrical components

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum PhaseOrder {
    #[default]
    Abc,
    Acb,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SequenceLabel {
    Zero,
    Positive,
    Negative,
    Alternating,
    Higher,
}

/// Symmetrical components: Sₙ has columns sₖ; analysis q = Sₙᴴu, synthesis u = Sₙq.
///
/// Sₙ diagonalises every circulant (balanced) operator.
#[derive(Debug, Clone)]
pub struct SequenceTransform {
    matrix: CMat,
}
impl SequenceTransform {
    pub fn new(n: usize) -> Result<Self> {
        if n < 2 {
            return value_err("At least two phases are required.");
        }
        Ok(SequenceTransform { matrix: dft_matrix(n).conjugate() })
    }
    pub fn phases(&self) -> usize {
        self.matrix.nrows()
    }
    /// The unitary matrix Sₙ.
    pub fn matrix(&self) -> &CMat {
        &self.matrix
    }
    /// The balanced set sₖ, a unit vector.
    pub fn balanced_set(&self, k: usize) -> CVector {
        self.matrix.column(k % self.phases()).into_owned()
    }
    /// The sequence phasors of one vector.
    pub fn analyze(&self, u: &CVector) -> CVector {
        self.matrix.ad_mul(u)
    }
    /// The sequence phasors of every row of `u`.
    pub fn analyze_rows(&self, u: &CMat) -> CMat {
        u * self.matrix.conjugate()
    }
    /// `u = Sₙ q`.
    pub fn synthesize(&self, q: &CVector) -> CVector {
        &self.matrix * q
    }
    /// qₖsₖ, the projection of `u` on the k-th sequence.
    pub fn component(&self, u: &CVector, k: usize) -> CVector {
        let s = self.balanced_set(k);
        let q = s.dotc(u);
        s * q
    }
    /// Fortescue's classical analysis matrix α^{ik}/n = Sₙ/√n.
    pub fn fortescue_analysis_matrix(&self) -> CMat {
        &self.matrix * Complex::from(1.0 / (self.phases() as f64).sqrt())
    }
    /// Physical name of sₖ. In abc order phase b lags, so the positive sequence is k = n − 1, not k = 1.
    pub fn label(n: usize, k: usize, order: PhaseOrder) -> SequenceLabel {
        match k % n {
            0 => SequenceLabel::Zero,
            k if 2 * k == n => SequenceLabel::Alternating,
            k if k == positive_sequence_bin(n, order) => SequenceLabel::Positive,
            k if k == 1 || k == n - 1 => SequenceLabel::Negative,
            _ => SequenceLabel::Higher,
        }
    }
}

/// The index k of the positive sequence sₖ.
pub fn positive_sequence_bin(n: usize, order: PhaseOrder) -> usize {
    if order == PhaseOrder::Abc { n - 1 } else { 1 }
}

/// The real orthogonal (generalised Clarke) matrix Cₙ, rows [zero, cos₁, sin₁, cos₂, sin₂, …, alternating].
#[derive(Debug, Clone)]
pub struct ClarkeTransform {
    matrix: Mat,
}
impl ClarkeTransform {
    pub fn new(n: usize) -> Result<Self> {
        if n < 3 {
            return value_err("The Clarke transform needs n ≥ 3.");
        }
        let nf = n as f64;
        let matrix = Mat::from_fn(n, n, |row, i| {
            if row == 0 {
                1.0 / nf.sqrt()
            } else if n % 2 == 0 && row == n - 1 {
                (if i % 2 == 0 { 1.0 } else { -1.0 }) / nf.sqrt()
            } else {
                let w = unit_root(n, (row.div_ceil(2) * i) as i64) * (2.0 / nf).sqrt();
                if row % 2 == 1 { w.re } else { w.im }
            }
        });
        Ok(ClarkeTransform { matrix })
    }
    pub fn phases(&self) -> usize {
        self.matrix.nrows()
    }
    /// The number of planes (k, n − k).
    pub fn pair_count(&self) -> usize {
        (self.phases() - 1) / 2
    }
    pub fn matrix(&self) -> &Mat {
        &self.matrix
    }
    /// Z = Cₙu in the row order of [`Self::matrix`].
    pub fn analyze(&self, u: &CVector) -> CVector {
        to_complex(&self.matrix) * u
    }
    /// The reduced transform from the n channels to the planes of some sequence pairs k, or of all pairs if none is given.
    ///
    /// It is an outermorphism between Euclidean spaces with the two rows cosₖ, sinₖ for each pair, so it also maps bivectors, such as the
    /// voltage-current bivector u ∧ i. The rows are orthonormal. The components it leaves out are lost.
    pub fn get_plane_outermorphism(&self, pairs: &[usize]) -> Result<Outermorphism> {
        let all: Vec<usize> = (1..=self.pair_count()).collect();
        let pairs = if pairs.is_empty() { &all } else { pairs };
        if pairs.iter().enumerate().any(|(i, k)| !all.contains(k) || pairs[..i].contains(k)) {
            return value_err(format!("Expected different pairs from 1 to {}.", self.pair_count()));
        }
        let rows: Vec<usize> = pairs.iter().flat_map(|k| [2 * k - 1, 2 * k]).collect();
        let matrix = Mat::from_fn(rows.len(), self.phases(), |i, j| self.matrix[(rows[i], j)]);
        Outermorphism::from_matrix(&Space::euclidean(self.phases())?, &matrix, Some(&Space::euclidean(rows.len())?))
    }
}

/// A 2 × 2 block from the Clarke plane of pair `pair` into the phase plane of `sequence`.
#[derive(Debug, Clone)]
pub struct PlaneTransfer {
    pub sequence: usize,
    pub pair: usize,
    pub block: Mat,
    pub orientation_preserving: bool,
    pub weight: f64,
}

/// Theorem 8: q = Sₙᴴu through the constant real Clarke stage and a sparse map with entries 0, ±1, ±1/√2.
///
/// q₀ = Z₀, qₖ = (Z_{c,k} − jZ_{s,k})/√2, q_{n−k} = (Z_{c,k} + jZ_{s,k})/√2, and q_{n/2} = Z_alt for even n.
#[derive(Debug, Clone)]
pub struct SparseSequenceRealization {
    pub clarke: ClarkeTransform,
    pub complex_transfer: CMat,
    /// The realification of `complex_transfer`.
    pub transfer_matrix: Mat,
}
impl SparseSequenceRealization {
    pub fn new(n: usize) -> Result<Self> {
        let clarke = ClarkeTransform::new(n)?;
        let s = FRAC_1_SQRT_2;
        let mut m = CMat::zeros(n, n);
        m[(0, 0)] = ONE;
        for k in 1..=clarke.pair_count() {
            (m[(k, 2 * k - 1)], m[(k, 2 * k)]) = (Complex::new(s, 0.0), Complex::new(0.0, -s));
            (m[(n - k, 2 * k - 1)], m[(n - k, 2 * k)]) = (Complex::new(s, 0.0), Complex::new(0.0, s));
        }
        if n % 2 == 0 {
            m[(n / 2, n - 1)] = ONE;
        }
        Ok(SparseSequenceRealization { clarke, transfer_matrix: realify(&m), complex_transfer: m })
    }
    /// `q = Sₙᴴ u`.
    pub fn analyze(&self, u: &CVector) -> CVector {
        &self.complex_transfer * self.clarke.analyze(u)
    }
    /// For every pair k: an orientation-reversing block into k and an orientation-preserving one into n − k.
    pub fn plane_transfers(&self) -> Vec<PlaneTransfer> {
        let n = self.clarke.phases();
        let mut out = vec![];
        for pair in 1..=self.clarke.pair_count() {
            for sequence in [pair, n - pair] {
                let block = Mat::from_fn(2, 2, |i, j| self.transfer_matrix[(sequence + i * n, 2 * pair - 1 + j)]);
                let det = block[(0, 0)] * block[(1, 1)] - block[(0, 1)] * block[(1, 0)];
                out.push(PlaneTransfer { sequence, pair, block, orientation_preserving: det > 0.0, weight: det.abs().sqrt() });
            }
        }
        out
    }
}

// ---------------------------------------------------------------- signal transforms

/// X[k, m] over ℤₙ × ℤ_T (sequence × harmonic) of a real T × n signal (Theorem 3).
pub fn joint_dft(x: &Mat) -> CMat {
    dft(&dft(&to_complex(x)).transpose())
}
/// The real T × n signal of a spectrum with X(−k, −m) = conj X(k, m); the imaginary part is dropped.
pub fn inverse_joint_dft(spectrum: &CMat) -> Mat {
    idft(&idft(spectrum).transpose()).map(|z| z.re)
}
/// The number of positive harmonics that excludes DC and Nyquist.
pub fn harmonic_count(period: usize) -> usize {
    period.div_ceil(2).saturating_sub(1)
}
/// The amplitude phasor (2/T) Σ x(t) e^{−j2πmt/T}: x(t) = Σ Re(x̂(m) e^{j2πmt/T}).
pub fn phasor(x: &Mat, harmonic: usize) -> CVector {
    let t = x.nrows();
    let mut z = CVector::zeros(x.ncols());
    for k in 0..t {
        let e = unit_root(t, -((harmonic * k) as i64)) * (2.0 / t as f64);
        for j in 0..x.ncols() {
            z[j] += e * x[(k, j)];
        }
    }
    z
}
/// The phasors x̂(1), …, x̂(M) as rows. √(T/2)·‖x̂‖ = ‖x‖ for signals without DC and Nyquist (Corollary 4.1).
pub fn analytic_map(x: &Mat) -> CMat {
    let t = x.nrows();
    fft_columns(&to_complex(x), false).rows(1.min(t), harmonic_count(t)) * Complex::from(2.0 / t as f64)
}
/// The real signal without DC and Nyquist part of the phasors of [`analytic_map`].
pub fn inverse_analytic_map(phasors: &CMat, period: usize) -> Mat {
    let e = CMat::from_fn(period, phasors.nrows(), |t, m| unit_root(period, (t * (m + 1)) as i64));
    (e * phasors).map(|z| z.re)
}

// ---------------------------------------------------------------- the DFT as a rotor

/// The eigenvalues of the unitary DFT.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DftEigenvalue {
    One,
    MinusOne,
    MinusJ,
    J,
}
impl DftEigenvalue {
    pub const ALL: [Self; 4] = [Self::One, Self::MinusOne, Self::MinusJ, Self::J];

    pub fn value(self) -> Complex {
        match self {
            Self::One => ONE,
            Self::MinusOne => -ONE,
            Self::MinusJ => -I,
            Self::J => I,
        }
    }
    /// The rotation angle of the eigenspace: 0, π (or −π on the alternative branch), −π/2, π/2.
    pub fn angle(self, alternative_branch: bool) -> f64 {
        match self {
            Self::One => 0.0,
            Self::MinusOne if alternative_branch => -PI,
            Self::MinusOne => PI,
            Self::MinusJ => -FRAC_PI_2,
            Self::J => FRAC_PI_2,
        }
    }
    /// The eigenvalues of the Hartley and the reversal matrix on the eigenspace.
    fn signature(self) -> (f64, f64) {
        match self {
            Self::One => (1.0, 1.0),
            Self::MinusOne => (-1.0, 1.0),
            Self::MinusJ => (1.0, -1.0),
            Self::J => (-1.0, -1.0),
        }
    }
}

/// Eigenvalue multiplicities for 1, −1, −j, j.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DftMultiplicities {
    pub one: usize,
    pub minus_one: usize,
    pub minus_j: usize,
    pub j: usize,
}
impl DftMultiplicities {
    /// The McClellan–Parks multiplicities.
    pub fn predicted(n: usize) -> Self {
        DftMultiplicities { one: n / 4 + 1, minus_one: (n + 2) / 4, minus_j: (n + 1) / 4, j: n.saturating_sub(1) / 4 }
    }
    fn from_fn(f: impl Fn(DftEigenvalue) -> usize) -> Self {
        let [one, minus_one, minus_j, j] = DftEigenvalue::ALL.map(f);
        DftMultiplicities { one, minus_one, minus_j, j }
    }
}

/// [[0, −S], [S, 0]]: the realification of jS.
fn realify_imaginary(s: &Mat) -> Mat {
    let zero = mat::zeros(s.nrows(), s.ncols());
    block(&zero, &-s, s, &zero)
}

/// Theorem 11: the N-point DFT as exp(jK) with K = (π/4)(I + R − 2H), H the Hartley and R the reversal matrix.
///
/// The projectors onto the eigenspaces are ¼(I ± H)(I ± R), so no eigenvector is ever computed.
#[derive(Debug, Clone)]
pub struct DftCartanStructure {
    pub dft: CMat,
    pub hartley: Mat,
    pub reversal: Mat,
    pub logarithm: Mat,
    pub alternative_logarithm: Mat,
    projectors: [Mat; 4],
}
impl DftCartanStructure {
    pub fn new(n: usize) -> Result<Self> {
        if n < 2 {
            return value_err("N ≥ 2 is required.");
        }
        let hartley = Mat::from_fn(n, n, |i, k| {
            let w = unit_root(n, (i * k) as i64);
            (w.re + w.im) / (n as f64).sqrt()
        });
        let (reversal, eye) = (reversal_matrix(n), mat::eye(n));
        let projectors = DftEigenvalue::ALL.map(|e| {
            let (h, r) = e.signature();
            (&eye + &hartley * h) * (&eye + &reversal * r) * 0.25
        });
        Ok(DftCartanStructure {
            dft: dft_matrix(n),
            logarithm: (&eye + &reversal - &hartley * 2.0) * FRAC_PI_4,
            alternative_logarithm: (&hartley * &reversal * 2.0 - &eye - &reversal) * FRAC_PI_4,
            hartley,
            reversal,
            projectors,
        })
    }
    pub fn size(&self) -> usize {
        self.hartley.nrows()
    }
    /// The real symmetric spectral projector of one eigenvalue.
    pub fn projector(&self, eigenvalue: DftEigenvalue) -> &Mat {
        &self.projectors[eigenvalue as usize]
    }
    /// The multiplicity of one eigenvalue.
    pub fn multiplicity(&self, eigenvalue: DftEigenvalue) -> usize {
        self.projector(eigenvalue).trace().round() as usize
    }
    /// The multiplicities of all four eigenvalues.
    pub fn multiplicities(&self) -> DftMultiplicities {
        DftMultiplicities::from_fn(|e| self.multiplicity(e))
    }
    /// Real orthonormal eigenvectors as columns.
    pub fn real_eigenbasis(&self, eigenvalue: DftEigenvalue) -> Mat {
        let (values, vectors) = mat::eigh(self.projector(eigenvalue));
        mat::cols(&vectors, &(0..values.len()).filter(|&i| values[i] > 0.5).collect::<Vec<_>>())
    }
    /// The bivector Σ (P)_kl e_k ∧ ē_l as the skew matrix [[0, −P], [P, 0]].
    pub fn eigenblade(&self, eigenvalue: DftEigenvalue) -> Mat {
        realify_imaginary(self.projector(eigenvalue))
    }
    /// B = [[0, −K], [K, 0]], with exp(B) the realified DFT.
    pub fn generator(&self) -> Mat {
        realify_imaginary(&self.logarithm)
    }
    /// The fractional DFT Σ e^{jtθ} P, a one-parameter group with value I at 0 and F at 1.
    pub fn fractional_power(&self, t: f64, alternative_branch: bool) -> CMat {
        let n = self.size();
        DftEigenvalue::ALL.iter().fold(CMat::zeros(n, n), |sum, &e| {
            let (s, c) = (t * e.angle(alternative_branch)).sin_cos();
            sum + self.projector(e).map(|x| Complex::new(c * x, s * x))
        })
    }
    /// exp(tB), the realified fractional DFT.
    pub fn real_fractional_path(&self, t: f64, alternative_branch: bool) -> Mat {
        realify(&self.fractional_power(t, alternative_branch))
    }
    /// Corollary 11.1: (2m₁)² + (2m₋₁)² + 2(mⱼ + m₋ⱼ)².
    pub fn predicted_commutant_dimension(&self) -> usize {
        let m = self.multiplicities();
        4 * m.one.pow(2) + 4 * m.minus_one.pow(2) + 2 * (m.j + m.minus_j).pow(2)
    }
    /// Corollary 11.2: 8 when N ≡ 0 or 3 (mod 4), else 4.
    pub fn spin_lift_period(&self) -> usize {
        let m = self.multiplicities();
        if (m.j + m.minus_j) % 2 == 0 { 4 } else { 8 }
    }
    /// The period for size n, without computing the projectors.
    pub fn predicted_spin_lift_period(n: usize) -> usize {
        if matches!(n % 4, 0 | 3) { 8 } else { 4 }
    }
    /// Π cos(θᵢ/2), which vanishes because −1 is always an eigenvalue.
    pub fn spin_lift_scalar_part(&self) -> f64 {
        DftEigenvalue::ALL.iter().map(|&e| (e.angle(false) / 2.0).cos().powi(self.multiplicity(e) as i32)).product()
    }
}

/// Theorem 7: the realified DFT is a rotation of ℝ²ᴺ with fourth power I and angles 0, ±π/2, π.
#[derive(Debug, Clone)]
pub struct RealifiedDftRotor {
    pub complex_matrix: CMat,
    /// The realification of `complex_matrix`.
    pub matrix: Mat,
    cartan: OnceLock<DftCartanStructure>,
}
impl RealifiedDftRotor {
    pub fn new(n: usize) -> Result<Self> {
        if n < 2 {
            return value_err("N ≥ 2 is required.");
        }
        let complex_matrix = dft_matrix(n);
        Ok(RealifiedDftRotor { matrix: realify(&complex_matrix), complex_matrix, cartan: OnceLock::new() })
    }
    pub fn size(&self) -> usize {
        self.complex_matrix.nrows()
    }
    /// The [`DftCartanStructure`] of the same size.
    pub fn cartan(&self) -> &DftCartanStructure {
        self.cartan.get_or_init(|| DftCartanStructure::new(self.size()).expect("the size was checked"))
    }
    /// Computed numerically as N − rank(F − λI).
    pub fn eigenvalue_multiplicities(&self) -> DftMultiplicities {
        let n = self.size();
        DftMultiplicities::from_fn(|e| n - complex_rank(&(&self.complex_matrix - CMat::identity(n, n) * e.value()), 1e-9))
    }
    /// The skew matrix B with exp(B) the realified DFT.
    pub fn generator(&self) -> Mat {
        self.cartan().generator()
    }
    /// exp(tB): the phase frame at t = 0, the sequence frame at t = 1.
    pub fn fractional_path(&self, t: f64) -> Mat {
        self.cartan().real_fractional_path(t, false)
    }
    /// The order of the DFT in the spin group: 4 or 8.
    pub fn spin_lift_period(&self) -> usize {
        self.cartan().spin_lift_period()
    }
}

/// The 2m generators of Cl(2m, 0) as 2ᵐ × 2ᵐ complex matrices.
pub fn jordan_wigner_gammas(m: usize) -> Vec<CMat> {
    let x = CMat::from_row_slice(2, 2, &[ZERO, ONE, ONE, ZERO]);
    let y = CMat::from_row_slice(2, 2, &[ZERO, -I, I, ZERO]);
    let z = CMat::from_row_slice(2, 2, &[ONE, ZERO, ZERO, -ONE]);
    let eye = CMat::identity(2, 2);
    let mut gammas = vec![];
    for k in 0..m {
        for p in [&x, &y] {
            let factor = |q: usize| if q < k { &z } else if q == k { p } else { &eye };
            gammas.push((0..m).fold(CMat::identity(1, 1), |g, q| g.kronecker(factor(q))));
        }
    }
    gammas
}

/// Σ vₐγₐ.
fn combine(v: impl Iterator<Item = f64>, gammas: &[CMat]) -> CMat {
    let n = gammas[0].nrows();
    v.zip(gammas).fold(CMat::zeros(n, n), |sum, (x, g)| sum + g * Complex::from(x))
}

/// The spinor S = exp(¼ Σ B_ab γ_aγ_b) of the rotation exp(B), as a 2ᵐ × 2ᵐ matrix (for small m).
#[derive(Debug, Clone)]
pub struct SpinLift {
    pub generator: Mat,
    pub gammas: Vec<CMat>,
    pub spinor: CMat,
    pub rotation: Mat,
}
impl SpinLift {
    pub fn new(skew_generator: &Mat) -> Result<Self> {
        let n = skew_generator.nrows();
        if !skew_generator.is_square() || n % 2 == 1 || n == 0 {
            return value_err("The generator must be a square matrix of even size.");
        }
        if n > 20 {
            return value_err("The spinor matrices are only practical up to 20 dimensions.");
        }
        let gammas = jordan_wigner_gammas(n / 2);
        let size = gammas[0].nrows();
        let mut sum = CMat::zeros(size, size);
        for (a, g) in gammas.iter().enumerate() {
            sum += g * combine((0..n).map(|b| if a == b { 0.0 } else { skew_generator[(a, b)] }), &gammas);
        }
        let spinor = unrealify(&mat::expm(&realify(&(sum * Complex::from(0.25)))));
        Ok(SpinLift { generator: skew_generator.clone(), rotation: mat::expm(skew_generator), gammas, spinor })
    }
    /// γ(v) = Σ vₐγₐ.
    pub fn embed(&self, v: &Vector) -> CMat {
        combine(v.iter().copied(), &self.gammas)
    }
    /// max_b ‖S γ_b S⁻¹ − Σ Q_ab γₐ‖.
    pub fn vector_action_error(&self) -> Result<f64> {
        let Some(inverse) = self.spinor.clone().try_inverse() else {
            return value_err("The spinor is singular.");
        };
        let error = |(b, g): (usize, &CMat)| (&self.spinor * g * &inverse - self.embed(&mat::col(&self.rotation, b))).norm();
        Ok(self.gammas.iter().enumerate().map(error).fold(0.0, f64::max))
    }
    /// The scalar part of the spinor.
    pub fn scalar_part(&self) -> Complex {
        self.spinor.trace() / self.spinor.nrows() as f64
    }
    /// The smallest p ≤ `max_period` with Sᵖ = I.
    pub fn period(&self, max_period: usize, tolerance: f64) -> Option<usize> {
        let eye = CMat::identity(self.spinor.nrows(), self.spinor.nrows());
        let mut power = eye.clone();
        (1..=max_period).find(|_| {
            power = &power * &self.spinor;
            (&power - &eye).norm() < tolerance
        })
    }
    /// Theorem 11(d): the lift of the DFT rotor as a product over its invariant planes (equal up to sign).
    pub fn closed_product(cartan: &DftCartanStructure, gammas: &[CMat]) -> Result<CMat> {
        let n = cartan.size();
        if gammas.len() != 2 * n {
            return value_err("Two gamma matrices per sample are required.");
        }
        let eye = CMat::identity(gammas[0].nrows(), gammas[0].nrows());
        let s = Complex::from(FRAC_1_SQRT_2);
        let mut product = eye.clone();
        for e in [DftEigenvalue::MinusOne, DftEigenvalue::MinusJ, DftEigenvalue::J] {
            for v in cartan.real_eigenbasis(e).column_iter() {
                let blade = combine(v.iter().copied(), &gammas[..n]) * combine(v.iter().copied(), &gammas[n..]);
                product *= match e {
                    DftEigenvalue::MinusOne => -blade,
                    DftEigenvalue::J => (&eye - blade) * s,
                    _ => (&eye + blade) * s,
                };
            }
        }
        Ok(product)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::Rng;
    use crate::symmetry::commutant::basis_commuting_with;
    use crate::symmetry::kernels::standard_normal;

    #[test]
    fn sequence_transforms_agree() {
        let mut rng = Rng::new(2);
        for n in 3..8 {
            let u = CVector::from_fn(n, |_, _| Complex::new(rng.standard_normal(), rng.standard_normal()));
            let s = SequenceTransform::new(n).unwrap();
            let q = s.analyze(&u);
            assert!((s.synthesize(&q) - &u).norm() < 1e-14 * 4.0);
            let sparse = SparseSequenceRealization::new(n).unwrap();
            assert!((sparse.analyze(&u) - &q).norm() < 1e-14 * 4.0);
            assert!(sparse.plane_transfers().iter().all(|p| p.orientation_preserving == (p.sequence != p.pair)));
        }
        assert_eq!(SequenceTransform::label(3, 2, PhaseOrder::Abc), SequenceLabel::Positive);
        assert_eq!(SequenceTransform::label(3, 2, PhaseOrder::Acb), SequenceLabel::Negative);
    }

    #[test]
    fn signal_transforms_are_inverted() {
        let mut rng = Rng::new(3);
        for (t, n) in [(8, 3), (9, 4)] {
            let x = standard_normal(&mut rng, t, n);
            let spectrum = joint_dft(&x);
            assert_eq!(spectrum.shape(), (n, t));
            assert!((spectrum.norm() - x.norm()).abs() < 1e-13);
            assert!((inverse_joint_dft(&spectrum) - &x).norm() < 1e-13);
            let z = analytic_map(&x);
            assert!((z.row(1).transpose() - phasor(&x, 2)).norm() < 1e-14 * 4.0);
            assert!((analytic_map(&inverse_analytic_map(&z, t)) - z).norm() < 1e-13);
        }
    }

    #[test]
    fn the_dft_is_a_rotor() {
        for n in 2..9 {
            let rotor = RealifiedDftRotor::new(n).unwrap();
            let c = rotor.cartan();
            assert_eq!(rotor.eigenvalue_multiplicities(), DftMultiplicities::predicted(n));
            assert_eq!(c.multiplicities(), DftMultiplicities::predicted(n));
            assert!((mat::expm(&rotor.generator()) - &rotor.matrix).norm() < 1e-13);
            assert!((c.fractional_power(1.0, true) - &c.dft).norm() < 1e-13);
            assert_eq!(c.spin_lift_period(), DftCartanStructure::predicted_spin_lift_period(n));
            if n < 6 {
                assert_eq!(basis_commuting_with(&[rotor.matrix.clone()], 1e-10).unwrap().len(), c.predicted_commutant_dimension());
            }
            if n < 5 {
                let lift = SpinLift::new(&rotor.generator()).unwrap();
                assert!(lift.vector_action_error().unwrap() < 1e-12);
                assert_eq!(lift.period(16, 1e-9), Some(c.spin_lift_period()));
                let product = SpinLift::closed_product(c, &lift.gammas).unwrap();
                assert!((&product - &lift.spinor).norm().min((&product + &lift.spinor).norm()) < 1e-12);
            }
        }
    }
}
