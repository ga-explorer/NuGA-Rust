//! Causal passivity of state-space models, and the exact stability margin of loops that are not normal (port of `nuga/symmetry/causal.py`).
//!
//! Theorem 19 tests the passivity of a transfer function on the frequency axis. A causal device also needs all poles inside the stability region.
//! Theorem 21 has a margin for normal matrices, which this module extends to all matrices. Both tests look for the minimum of a function over all
//! frequencies. The frequencies where such a function has a given value are eigenvalues of a matrix, so no frequency grid is needed.
use super::complex::{cblocks, ceigenvalues, ceye, cmax_abs, cnorm2, csolve, csvd, hermitian_eigenvalues};
use super::kernels::{imaginary_part, real_part, to_complex, CMat, Complex};
use super::modes::{IntoModes, Mode};
use crate::error::{value_err, Result};
use crate::mat::{self, Mat};
use std::f64::consts::PI;

/// Poles that are closer to the unit circle than this belong to it.
const POLE_BOUNDARY: f64 = 1e-9;

fn cis(angle: f64) -> Complex {
    Complex::from_polar(1.0, angle)
}
fn real(x: f64) -> Complex {
    Complex::new(x, 0.0)
}
/// The angle in (−π, π].
fn principal(angle: f64) -> f64 {
    let a = angle - 2.0 * PI * (angle / (2.0 * PI)).round();
    if a <= -PI { a + 2.0 * PI } else { a }
}
fn argmin(values: &[f64]) -> usize {
    (0..values.len()).fold(0, |best, i| if values[i] < values[best] { i } else { best })
}

/// The minimum of a function on the unit circle, and its angle.
///
/// `crossings(level, start)` returns numbers z. The points of the circle where the function has the value `level` are among them, if it is larger at
/// `start`. If the function has the same value at all first points, it must be constant.
fn minimum_on_circle(
    value: impl Fn(Complex) -> Result<f64>, crossings: impl Fn(f64, Complex) -> Result<Vec<Complex>>, mut angles: Vec<f64>,
) -> Result<(f64, f64)> {
    let mut values = angles.iter().map(|a| value(cis(*a))).collect::<Result<Vec<f64>>>()?;
    let scale = values.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    for _ in 0..50 {
        let (best, top) = (argmin(&values), argmin(&values.iter().map(|v| -v).collect::<Vec<_>>()));
        if values[top] - values[best] <= 1e-13 * scale {
            break;
        }
        // The function is below the level between two crossings. Other eigenvalues do no harm.
        let roots = crossings(values[best], cis(angles[top]))?;
        let mut a: Vec<f64> = roots.iter().filter(|z| z.norm().is_finite() && z.norm() > 0.0).map(|z| z.arg()).collect();
        if a.is_empty() {
            break;
        }
        a.sort_by(f64::total_cmp);
        let k = a.len();
        let middles: Vec<f64> = (0..k).map(|i| 0.5 * (a[i] + if i + 1 < k { a[i + 1] } else { a[0] + 2.0 * PI })).collect();
        a.extend(middles);
        let found = a.iter().map(|x| value(cis(*x))).collect::<Result<Vec<f64>>>()?;
        let k = argmin(&found);
        let improvement = values[best] - found[k];
        if !(improvement > 0.0) {
            break;
        }
        angles.push(a[k]);
        values.push(found[k]);
        if improvement <= 1e-14 * scale {
            break;
        }
    }
    let best = argmin(&values);
    Ok((values[best], principal(angles[best])))
}
/// The finite numbers z for which `z E − F` is singular. It must be regular at `start`.
fn pencil_roots(e: &CMat, f: &CMat, start: Complex) -> Result<Vec<Complex>> {
    let values = ceigenvalues(&csolve(&(e * start - f), e)?)?;
    Ok(values.into_iter().filter(|mu| mu.norm() > 1e-300).map(|mu| start - real(1.0) / mu).collect())
}

// ------------------------------------------------------------------------------------------------------------------ passivity

/// The passivity of one mode.
#[derive(Debug, Clone)]
pub struct ModePassivity {
    /// The mode of the ports, or `None` for a test without a symmetry.
    pub mode: Option<Mode>,
    /// The smallest eigenvalue of the Hermitian part of the transfer block over all frequencies, or −∞ if a pole forbids passivity.
    pub margin: f64,
    /// Where the smallest value is, in radians for each unit of time, or for each step of a discrete model.
    pub frequency: f64,
    pub is_passive: bool,
}
/// The result of [`StateSpaceModel::passivity`], with one part for each mode.
#[derive(Debug, Clone)]
pub struct CausalPassivity {
    pub modes: Vec<ModePassivity>,
}
impl CausalPassivity {
    /// True if the device never gives back more energy than it got.
    pub fn is_passive(&self) -> bool {
        self.modes.iter().all(|m| m.is_passive)
    }
    /// The mode with the smallest margin.
    pub fn worst(&self) -> &ModePassivity {
        &self.modes[argmin(&self.modes.iter().map(|m| m.margin).collect::<Vec<_>>())]
    }
    /// The resistance that can be taken away from every port without losing passivity.
    pub fn margin(&self) -> f64 {
        self.worst().margin
    }
}

/// The system `x' = A x + B u`, `y = C x + D u`. For a discrete model, x' is the next state.
///
/// ```
/// use nuga::{mat, symmetry::StateSpaceModel};
/// // The impedance 1 + 1 / (s + 1), a resistor in series with a parallel RC element
/// let one = mat::eye(1);
/// let device = StateSpaceModel::new(&-&one, &one, &one, &one, false)?;
/// let result = device.passivity()?;
/// assert!(result.is_passive() && (result.margin() - 1.0).abs() < 1e-9);
/// # Ok::<(), nuga::NugaError>(())
/// ```
#[derive(Debug, Clone)]
pub struct StateSpaceModel {
    a: CMat,
    b: CMat,
    c: CMat,
    d: CMat,
    is_discrete: bool,
}
impl StateSpaceModel {
    pub fn new(a: &Mat, b: &Mat, c: &Mat, d: &Mat, is_discrete: bool) -> Result<Self> {
        Self::complex(to_complex(a), to_complex(b), to_complex(c), to_complex(d), is_discrete)
    }
    /// A model with complex matrices, such as one mode of a system with a symmetry.
    pub fn complex(a: CMat, b: CMat, c: CMat, d: CMat, is_discrete: bool) -> Result<Self> {
        let n = a.nrows();
        if a.ncols() != n || b.nrows() != n || c.ncols() != n || d.shape() != (c.nrows(), b.ncols()) {
            return value_err("the matrices do not fit together");
        }
        Ok(Self { a, b, c, d, is_discrete })
    }
    pub fn a(&self) -> &CMat {
        &self.a
    }
    pub fn b(&self) -> &CMat {
        &self.b
    }
    pub fn c(&self) -> &CMat {
        &self.c
    }
    pub fn d(&self) -> &CMat {
        &self.d
    }
    pub fn is_discrete(&self) -> bool {
        self.is_discrete
    }
    fn transfer(&self, z: Complex) -> Result<CMat> {
        Ok(&self.d + &self.c * csolve(&(ceye(self.a.nrows()) * z - &self.a), &self.b)?)
    }
    /// The transfer matrix at a frequency, in radians for each unit of time or for each step.
    pub fn response(&self, frequency: f64) -> Result<CMat> {
        if frequency.is_infinite() {
            return Ok(self.d.clone());
        }
        self.transfer(if self.is_discrete { cis(frequency) } else { Complex::new(0.0, frequency) })
    }
    fn bilinear(&self, rate: Option<f64>) -> Result<(Self, f64)> {
        if self.is_discrete {
            return Ok((self.clone(), 0.0));
        }
        let (n, i) = (self.a.nrows(), ceye(self.a.nrows()));
        let shifted = |rate: f64| &i * real(rate) - &self.a;
        let rate = match rate {
            Some(r) => r,
            None if n == 0 => 1.0,
            None => {
                let speeds: Vec<f64> = ceigenvalues(&self.a)?.iter().map(|z| z.norm()).collect();
                let largest = speeds.iter().copied().fold(0.0, f64::max);
                let speeds: Vec<f64> = speeds.into_iter().filter(|s| *s > 1e-9 * largest).collect();
                let mut rate = if speeds.is_empty() { 1.0 } else { (speeds.iter().map(|s| s.ln()).sum::<f64>() / speeds.len() as f64).exp() };
                // An unstable pole can be equal to the rate.
                loop {
                    let s = csvd(&shifted(rate)).s;
                    if s[n - 1] > 0.0 && s[0] <= 1e8 * (cnorm2(&self.a) / rate).max(1.0) * s[n - 1] {
                        break;
                    }
                    rate *= 1.1;
                }
                rate
            }
        };
        if n == 0 {
            return Ok((Self { is_discrete: true, ..self.clone() }, rate));
        }
        let (inverse, root) = (csolve(&shifted(rate), &i)?, real((2.0 * rate).sqrt()));
        let model = Self {
            a: &inverse * (&i * real(rate) + &self.a),
            b: &inverse * &self.b * root,
            c: &self.c * &inverse * root,
            d: &self.d + &self.c * &inverse * &self.b,
            is_discrete: true,
        };
        Ok((model, rate))
    }
    /// The discrete model with `s = rate · (z − 1) / (z + 1)`.
    ///
    /// This bilinear transform keeps passivity, the margin and the storage function. For steps of the time T, the rate is 2/T.
    pub fn discretized(&self, rate: f64) -> Result<Self> {
        if self.is_discrete {
            return value_err("the model is discrete already");
        }
        Ok(self.bilinear(Some(rate))?.0)
    }

    /// Tests if the model is passive.
    ///
    /// The model is passive if and only if its transfer matrix is positive real. That includes lossless parts, whose poles are on the boundary of the
    /// stability region: these poles must be simple, and their residues must be positive semidefinite. They have no influence on the margin.
    pub fn passivity(&self) -> Result<CausalPassivity> {
        self.passivity_with(1e-9)
    }
    /// As [`StateSpaceModel::passivity`], with a tolerance relative to the size of the transfer matrix.
    pub fn passivity_with(&self, tolerance: f64) -> Result<CausalPassivity> {
        self.parts_passivity(vec![(None, ceye(self.d.nrows()))], tolerance)
    }
    /// As [`StateSpaceModel::passivity`], with one small test for each mode of a symmetry of the ports. The transfer matrix must commute with it.
    pub fn mode_passivity(&self, group: impl IntoModes, tolerance: f64) -> Result<CausalPassivity> {
        let (modes, model) = (group.into_modes()?, self.bilinear(None)?.0);
        if self.d.shape() != (modes.group().dimension(), modes.group().dimension()) {
            return value_err("the group must act on the ports");
        }
        for z in [Complex::new(1.3, 0.4), Complex::new(-0.7, 1.1), Complex::new(0.2, -1.6)] {
            let h = model.transfer(z)?;
            let rest = |x: Mat| mat::max_abs(&(&x - modes.operator(&modes.blocks(&x))));
            if rest(real_part(&h)).max(rest(imaginary_part(&h))) > 1e-8 * cmax_abs(&h) {
                return value_err("the transfer matrix does not commute with the group");
            }
        }
        let parts = modes.modes().iter().map(|m| {
            let u = m.analysis().swap_remove(0);
            let size = u.row(0).norm();
            (Some(m.clone()), u / real(size))
        });
        self.parts_passivity(parts.collect(), tolerance)
    }
    fn parts_passivity(&self, parts: Vec<(Option<Mode>, CMat)>, tolerance: f64) -> Result<CausalPassivity> {
        if self.d.nrows() != self.d.ncols() {
            return value_err("a passive model needs as many outputs as inputs");
        }
        let (model, rate) = self.bilinear(None)?;
        let frequency = |a: f64| {
            if self.is_discrete {
                a
            } else if a.abs() > PI - 1e-12 {
                f64::INFINITY
            } else {
                rate * (0.5 * a).tan()
            }
        };
        let modes = parts.into_iter().map(|(mode, u)| {
            let small = Self { a: model.a.clone(), b: &model.b * u.adjoint(), c: &u * &model.c, d: &u * &model.d * u.adjoint(), is_discrete: true };
            let (margin, angle, scale) = small.without_hidden_states().passivity_margin()?;
            Ok(ModePassivity { mode, margin, frequency: frequency(angle), is_passive: margin >= -tolerance * scale })
        });
        Ok(CausalPassivity { modes: modes.collect::<Result<_>>()? })
    }
    /// The model without the states that the input does not reach or the output does not show.
    fn without_hidden_states(&self) -> Self {
        let v = reachable(&self.a, &self.b);
        let (a, b, c) = (v.adjoint() * &self.a * &v, v.adjoint() * &self.b, &self.c * &v);
        let w = reachable(&a.adjoint(), &c.adjoint());
        Self { a: w.adjoint() * a * &w, b: w.adjoint() * b, c: c * w, d: self.d.clone(), is_discrete: true }
    }
    /// The margin, its angle and the size of the transfer matrix, for a discrete model without hidden states.
    fn passivity_margin(self) -> Result<(f64, f64, f64)> {
        let Self { mut a, mut b, c, mut d, .. } = self;
        let (n, m) = b.shape();
        let poles = ceigenvalues(&a)?;
        let scale = (cnorm2(&d) + if n > 0 { cnorm2(&b) * cnorm2(&c) } else { 0.0 }).max(1e-300);
        if let Some(outer) = poles.iter().max_by(|x, y| x.norm().total_cmp(&y.norm())).filter(|z| z.norm() > 1.0 + POLE_BOUNDARY) {
            return Ok((f64::NEG_INFINITY, outer.arg(), scale));
        }
        // A lossless part K (z + λ)/(z − λ) with K = Kᴴ ≥ 0 has no influence on the Hermitian part.
        let mut edge: Vec<Complex> = poles.into_iter().filter(|p| p.norm() >= 1.0 - POLE_BOUNDARY).collect();
        while let Some(first) = edge.first().copied() {
            let (near, far): (Vec<_>, Vec<_>) = edge.iter().partition(|p| (**p - first).norm() < 1e-6);
            edge = far;
            let k = near.len();
            let sum = near.iter().sum::<Complex>();
            let pole = sum / sum.norm();
            let shifted = &a - ceye(n) * pole;
            let (f, g) = (csvd(&shifted), csvd(&shifted.adjoint()));
            let (right, left) = (f.v.columns(n - k, k).into_owned(), g.v.columns(n - k, k).into_owned());
            let link = left.adjoint() * &right;
            // A pole that is not simple has fewer eigenvectors.
            if f.s[n - k] > 1e-6 || csvd(&link).s[k - 1] < 1e-7 {
                return Ok((f64::NEG_INFINITY, pole.arg(), scale));
            }
            let projection = &right * csolve(&link, &left.adjoint())?;
            let residue = &c * &projection * &b * (pole.conj() * 0.5);
            if cmax_abs(&(&residue - residue.adjoint())) > 1e-7 * scale || hermitian_eigenvalues(&residue)[0] < -1e-7 * scale {
                return Ok((f64::NEG_INFINITY, pole.arg(), scale));
            }
            b -= &projection * &b;
            d -= residue;
            a -= projection * pole;
        }
        let i = ceye(n);
        let value = |z: Complex| Ok(hermitian_eigenvalues(&(&d + &c * csolve(&(&i * z - &a), &b)?))[0]);
        let zero = |r: usize, s: usize| CMat::zeros(r, s);
        let e = cblocks(&[&[&i, &zero(n, n + m)], &[&zero(n, n), &a.adjoint(), &c.adjoint()], &[&zero(m, 2 * n + m)]]);
        let crossings = |level: f64, start: Complex| {
            let rest = ceye(m) * real(2.0 * level) - (&d + d.adjoint());
            let f = cblocks(&[&[&a, &zero(n, n), &b], &[&zero(n, n), &i, &zero(n, m)], &[&-&c, &-b.adjoint(), &rest]]);
            pencil_roots(&e, &f, start)
        };
        let points = 2 * n * m + 3;
        let mut angles: Vec<f64> = (0..points).map(|i| 2.0 * PI * i as f64 / points as f64).collect();
        angles.extend(ceigenvalues(&a)?.iter().filter(|p| p.norm() > 0.0).map(|p| p.arg()));
        let (smallest, angle) = minimum_on_circle(value, crossings, angles)?;
        Ok((smallest, angle, scale))
    }

    /// The smallest matrix X for which `½ xᵀ X x` is a storage function: it never grows by more than the supplied `uᵀ y`.
    ///
    /// The Riccati equation is the one of a Kalman filter for the transposed system. The model must be real, strictly passive and stable.
    pub fn storage(&self) -> Result<Mat> {
        if [&self.a, &self.b, &self.c, &self.d].iter().any(|m| m.iter().any(|z| z.im != 0.0)) {
            return value_err("the storage function needs a real model");
        }
        let report = self.passivity_with(0.0)?;
        let model = self.bilinear(None)?.0;
        let (f, b, c, d) = (real_part(&model.a), real_part(&model.b), real_part(&model.c), real_part(&model.d));
        let radius = ceigenvalues(&model.a)?.iter().map(|z| z.norm()).fold(0.0, f64::max);
        if !(report.margin() > 0.0 && radius < 1.0 - POLE_BOUNDARY) {
            return value_err("the model is not strictly passive and stable");
        }
        let (n, r) = (f.nrows(), &d + d.transpose());
        // X = Fᵀ X (1 + G X)⁻¹ F + X₀, where each round doubles the number of steps.
        let mut f = &f - &b * mat::solve(&r, &c)?;
        let mut g = -&b * mat::solve(&r, &b.transpose())?;
        let mut x = c.transpose() * mat::solve(&r, &c)?;
        for _ in 0..60 {
            let middle = mat::eye(n) + &g * &x;
            let left = mat::solve(&middle, &f)?;
            let more = f.transpose() * &x * &left;
            g = &g + &f * mat::solve(&middle, &(&g * f.transpose()))?;
            g = (&g + g.transpose()) * 0.5;
            f = &f * left;
            x += (&more + more.transpose()) * 0.5;
            if mat::max_abs(&more) <= 1e-17 * mat::max_abs(&x) {
                break;
            }
        }
        Ok(x)
    }
}

/// An orthonormal basis of the smallest subspace that contains the columns of B and that A maps to itself.
fn reachable(a: &CMat, b: &CMat) -> CMat {
    let n = a.nrows();
    let mut basis = CMat::zeros(n, 0);
    if n == 0 {
        return basis;
    }
    let (scale, mut new) = (real(cnorm2(a).max(1e-300)), b / real(cnorm2(b).max(1e-300)));
    while new.ncols() > 0 && basis.ncols() < n {
        for _ in 0..2 {
            new = &new - &basis * (basis.adjoint() * &new);
        }
        let d = csvd(&new);
        let rank = d.s.iter().filter(|s| **s > 1e-11).count();
        let found = d.u.columns(0, rank).into_owned();
        basis = cblocks(&[&[&basis, &found]]);
        new = a * found / scale;
    }
    basis
}

// ------------------------------------------------------------------------------------------------------------------ stability

/// The stability of one mode.
#[derive(Debug, Clone)]
pub struct ModeMargin {
    /// The mode, or `None` for a test without a symmetry.
    pub mode: Option<Mode>,
    /// The size of the smallest complex perturbation of the block that moves an eigenvalue to the boundary of the stability region. Zero if the block
    /// is not stable.
    pub margin: f64,
    /// The frequency at which it does.
    pub frequency: f64,
    /// The distance of the eigenvalues from the boundary, which is the margin of a normal block (Theorem 21). Negative if the block is not stable.
    pub eigenvalue_margin: f64,
}

/// The unbalance margin of any state matrix, computed for each mode of its symmetry.
///
/// `x' = (A + Δ) x` is stable for every perturbation with `‖Δ‖₂ < margin`, balanced or not. A complex Δ of this size exists that makes it unstable,
/// see [`StabilityMargin::smallest_perturbation`]. For real perturbations the true margin can be larger. If A is normal, the result is the one of
/// [`super::BalancedStability`]. If not, the distance of the eigenvalues from the boundary is too large.
///
/// ```
/// use nuga::{mat, symmetry::StabilityMargin};
/// let loops = StabilityMargin::new(&mat::from_row_slice(2, 2, &[-1.0, 8.0, 0.0, -1.0]), false)?;
/// assert!(loops.margin() < 0.13 && loops.eigenvalue_margin() > 0.99);
/// # Ok::<(), nuga::NugaError>(())
/// ```
#[derive(Debug, Clone)]
pub struct StabilityMargin {
    matrix: CMat,
    is_discrete: bool,
    pub modes: Vec<ModeMargin>,
}
impl StabilityMargin {
    /// The margin without a symmetry. For `is_discrete`, x' is the next state.
    pub fn new(matrix: &Mat, is_discrete: bool) -> Result<Self> {
        Self::complex(to_complex(matrix), is_discrete)
    }
    /// The margin of a complex matrix, such as one block of a larger system.
    pub fn complex(matrix: CMat, is_discrete: bool) -> Result<Self> {
        let modes = vec![block_margin(None, &matrix, is_discrete)?];
        Ok(Self { matrix, is_discrete, modes })
    }
    /// One small problem for each mode of a group that commutes with the matrix. A usual tolerance is 1e-9.
    pub fn with_symmetry(matrix: &Mat, group: impl IntoModes, is_discrete: bool, tolerance: f64) -> Result<Self> {
        let modes = group.into_modes()?;
        let blocks = modes.blocks(matrix);
        if mat::max_abs(&(matrix - modes.operator(&blocks))) > tolerance * mat::max_abs(matrix) {
            return value_err("the matrix does not commute with the group");
        }
        let parts = modes.modes().iter().zip(&blocks).map(|(m, b)| block_margin(Some(m.clone()), b, is_discrete)).collect::<Result<_>>()?;
        Ok(Self { matrix: to_complex(matrix), is_discrete, modes: parts })
    }
    pub fn is_stable(&self) -> bool {
        self.modes.iter().all(|m| m.margin > 0.0)
    }
    /// The mode with the smallest margin.
    pub fn worst(&self) -> &ModeMargin {
        &self.modes[argmin(&self.modes.iter().map(|m| m.margin).collect::<Vec<_>>())]
    }
    pub fn margin(&self) -> f64 {
        self.worst().margin
    }
    /// The distance of the eigenvalues from the boundary of the stability region.
    pub fn eigenvalue_margin(&self) -> f64 {
        self.modes.iter().map(|m| m.eigenvalue_margin).fold(f64::INFINITY, f64::min)
    }
    /// True if the margin shows that the system with this perturbation is stable.
    pub fn certifies(&self, perturbation: &Mat) -> bool {
        mat::norm2(perturbation) < self.margin()
    }
    /// A complex matrix Δ with `‖Δ‖₂ = margin` for which A + Δ has an eigenvalue on the boundary.
    pub fn smallest_perturbation(&self) -> CMat {
        let (w, n) = (self.worst().frequency, self.matrix.nrows());
        let z = if self.is_discrete { cis(w) } else { Complex::new(0.0, w) };
        let d = csvd(&(ceye(n) * z - &self.matrix));
        d.u.column(n - 1) * d.v.column(n - 1).adjoint() * real(d.s[n - 1])
    }
}

fn block_margin(mode: Option<Mode>, a: &CMat, is_discrete: bool) -> Result<ModeMargin> {
    let n = a.nrows();
    if n == 0 || a.ncols() != n {
        return value_err("a state matrix must be square");
    }
    let poles = ceigenvalues(a)?;
    let distances: Vec<f64> = poles.iter().map(|z| if is_discrete { 1.0 - z.norm() } else { -z.re }).collect();
    let k = argmin(&distances);
    let eigenvalue_margin = distances[k];
    if eigenvalue_margin <= 0.0 {
        let frequency = if is_discrete { poles[k].arg() } else { poles[k].im };
        return Ok(ModeMargin { mode, margin: 0.0, frequency, eigenvalue_margin });
    }
    let smallest = |z: Complex| csvd(&(ceye(n) * z - a)).s[n - 1];
    if is_discrete {
        let (one, zero) = (ceye(n), CMat::zeros(n, n));
        let crossings = |level: f64, start: Complex| {
            let l = ceye(n) * real(level);
            pencil_roots(&cblocks(&[&[&one, &zero], &[&l, &a.adjoint()]]), &cblocks(&[&[a, &l], &[&zero, &one]]), start)
        };
        let points = 2 * n + 3;
        let mut angles: Vec<f64> = (0..points).map(|i| 2.0 * PI * i as f64 / points as f64).collect();
        angles.extend(poles.iter().map(|z| z.arg()));
        let (margin, frequency) = minimum_on_circle(|z| Ok(smallest(z)), crossings, angles)?;
        return Ok(ModeMargin { mode, margin, frequency, eigenvalue_margin });
    }
    // On the imaginary axis, the crossings are the imaginary eigenvalues of a Hamiltonian matrix.
    let lowest = |points: Vec<f64>| {
        let values: Vec<f64> = points.iter().map(|w| smallest(Complex::new(0.0, *w))).collect();
        let k = argmin(&values);
        (values[k], points[k])
    };
    let (mut best, mut frequency) = lowest(poles.iter().map(|z| z.im).chain([0.0]).collect());
    for _ in 0..50 {
        let l = ceye(n) * real(best);
        let mut w: Vec<f64> = ceigenvalues(&cblocks(&[&[a, &l], &[&-&l, &-a.adjoint()]]))?.iter().map(|z| z.im).collect();
        w.sort_by(f64::total_cmp);
        let middles: Vec<f64> = w.windows(2).map(|p| 0.5 * (p[0] + p[1])).collect();
        w.extend(middles);
        let (value, at) = lowest(w);
        let improvement = best - value;
        if improvement > 0.0 {
            (best, frequency) = (value, at);
        }
        if improvement <= 1e-14 * best {
            break;
        }
    }
    Ok(ModeMargin { mode, margin: best, frequency, eigenvalue_margin })
}

#[cfg(test)]
mod tests {
    use super::super::complex::complex_of;
    use super::*;

    #[test]
    fn the_perturbation_reaches_the_boundary() {
        let a = complex_of(&mat::from_row_slice(2, 2, &[-1.0, 5.0, 0.0, -2.0]), &mat::eye(2));
        for (matrix, is_discrete) in [(a.clone(), false), (a * real(0.1), true)] {
            let m = StabilityMargin::complex(matrix.clone(), is_discrete).unwrap();
            let moved = ceigenvalues(&(matrix + m.smallest_perturbation())).unwrap();
            let distance = |z: &Complex| if is_discrete { 1.0 - z.norm() } else { -z.re };
            assert!(moved.iter().map(distance).fold(f64::INFINITY, f64::min).abs() < 1e-7);
        }
    }
}
