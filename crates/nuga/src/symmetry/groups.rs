//! Symmetry groups: compact groups acting orthogonally on a real space (port of `nuga/symmetry/groups.py`).
//!
//! A group is described by two things. `generators` are matrices X such that an operator A commutes with the group
//! exactly when AX = XA for every X (group generators for finite groups, Lie-algebra generators for connected ones).
//! `average(A)` is the Haar average ∫ g A g⁻¹ dg, which Theorem 2 identifies with the orthogonal projection onto the
//! operators that commute with the group.
//!
//! Layouts: a phasor vector z ∈ ℂⁿ is embedded as (Re z, Im z) ∈ ℝ²ⁿ. A signal with T samples of N channels is a T × N
//! matrix flattened row by row (index t·N + i), so a channel matrix g acts as I_T ⊗ g and a time matrix τ as τ ⊗ I_N.
use super::kernels::{block, realify, to_realified as realify_vector, unit_root, CMat, CVector, Complex};
use crate::error::{value_err, Result};
use crate::mat::{self, Mat, Vector};
use std::collections::HashSet;
use std::fmt::Debug;
use std::sync::Arc;

/// J on ℝ²ⁿ: multiplication by j, (Re z, Im z) ↦ (−Im z, Re z). J² = −I.
pub fn quarter_turn_matrix(n: usize) -> Mat {
    let (zero, eye) = (mat::zeros(n, n), mat::eye(n));
    block(&zero, &-&eye, &eye, &zero)
}

/// K on ℝ²ⁿ: (Re z, Im z) ↦ (Re z, −Im z). It anticommutes with J.
pub fn conjugation_matrix(n: usize) -> Mat {
    Mat::from_fn(2 * n, 2 * n, |i, j| if i != j { 0.0 } else if i < n { 1.0 } else { -1.0 })
}

/// (P u)ᵢ = u_{i−1}: phase a → b → c → …
pub fn cyclic_shift_matrix(n: usize) -> Mat {
    Mat::from_fn(n, n, |i, j| if i == (j + 1) % n { 1.0 } else { 0.0 })
}

/// (R u)ᵢ = u_{−i mod n}: keep phase a and reverse the phase order.
pub fn reversal_matrix(n: usize) -> Mat {
    Mat::from_fn(n, n, |i, j| if (i + j) % n == 0 { 1.0 } else { 0.0 })
}

/// (Re z, Im z) of a phasor vector.
pub fn to_realified(z: &CVector) -> Vector {
    realify_vector(z)
}

/// Inverse of [`to_realified`].
pub fn from_realified(mu: &Vector) -> Result<CVector> {
    if mu.len() % 2 == 1 {
        return value_err("A realified vector must have even length.");
    }
    let n = mu.len() / 2;
    Ok(CVector::from_fn(n, |i, _| Complex::new(mu[i], mu[n + i])))
}

/// A compact group acting orthogonally on ℝᴰ.
pub trait SymmetryGroup: Debug + Send + Sync {
    fn name(&self) -> &str;
    /// The dimension D of the space.
    fn dimension(&self) -> usize;
    fn generators(&self) -> &[Mat];
    /// [`Self::average`] of a D × D matrix; the shape is not checked.
    fn average_of_checked(&self, a: &Mat) -> Mat;
    /// The Haar average ∫ g A g⁻¹ dg.
    fn average(&self, a: &Mat) -> Result<Mat> {
        let d = self.dimension();
        if a.shape() != (d, d) {
            return value_err(format!("The group acts on operators of size {d} × {d}."));
        }
        Ok(self.average_of_checked(a))
    }
}

/// A shared group of any kind.
pub type Group = Arc<dyn SymmetryGroup>;

/// A finite group of orthogonal matrices, closed under multiplication from its generators. Products are identified
/// after rounding to 1e-9.
#[derive(Debug, Clone)]
pub struct FiniteMatrixGroup {
    name: String,
    dimension: usize,
    generators: Vec<Mat>,
    elements: Vec<Mat>,
}

impl FiniteMatrixGroup {
    pub const MAX_ORDER: usize = 20000;

    pub fn new(name: impl Into<String>, generators: Vec<Mat>) -> Result<Self> {
        Self::with_max_order(name, generators, Self::MAX_ORDER)
    }
    /// Fails when the generated group has more than `max_order` elements.
    pub fn with_max_order(name: impl Into<String>, generators: Vec<Mat>, max_order: usize) -> Result<Self> {
        let name = name.into();
        let Some(first) = generators.first() else {
            return value_err("At least one generator is required.");
        };
        let dimension = first.nrows();
        if generators.iter().any(|g| g.shape() != (dimension, dimension)) {
            return value_err("The generators must be square matrices of the same size.");
        }
        let key = |m: &Mat| -> Vec<i64> { m.iter().map(|x| (x * 1e9).round() as i64).collect() };
        let mut elements = vec![mat::eye(dimension)];
        let mut keys = HashSet::from([key(&elements[0])]);
        let mut next = 0;
        while next < elements.len() {
            for x in &generators {
                let product = x * &elements[next];
                if keys.insert(key(&product)) {
                    elements.push(product);
                    if elements.len() > max_order {
                        return value_err(format!("Group '{name}' exceeds {max_order} elements."));
                    }
                }
            }
            next += 1;
        }
        Ok(FiniteMatrixGroup { name, dimension, generators, elements })
    }
    pub fn elements(&self) -> &[Mat] {
        &self.elements
    }
    /// The number of elements.
    pub fn order(&self) -> usize {
        self.elements.len()
    }
    /// (1/|G|) Σ tr(g)², which equals the dimension of the commutant.
    pub fn character_prediction(&self) -> f64 {
        self.elements.iter().map(|g| g.trace().powi(2)).sum::<f64>() / self.order() as f64
    }
}

impl SymmetryGroup for FiniteMatrixGroup {
    fn name(&self) -> &str {
        &self.name
    }
    fn dimension(&self) -> usize {
        self.dimension
    }
    fn generators(&self) -> &[Mat] {
        &self.generators
    }
    fn average_of_checked(&self, a: &Mat) -> Mat {
        let mut sum = mat::zeros(self.dimension, self.dimension);
        for g in &self.elements {
            sum += g * a * g.transpose();
        }
        sum / self.order() as f64
    }
}

/// U(1) = {exp(φJ)} for a complex structure J (J² = −I). Its average is the complex-linear part ½(A − JAJ).
#[derive(Debug, Clone)]
pub struct CircleGroup {
    name: String,
    j: [Mat; 1],
}
impl CircleGroup {
    pub fn new(name: impl Into<String>, j: Mat) -> Result<Self> {
        if !j.is_square() || !(mat::fro(&(&j * &j + mat::eye(j.nrows()))) <= 1e-9) {
            return value_err("J must satisfy J² = −I.");
        }
        Ok(CircleGroup { name: name.into(), j: [j] })
    }
    pub fn j(&self) -> &Mat {
        &self.j[0]
    }
}
impl SymmetryGroup for CircleGroup {
    fn name(&self) -> &str {
        &self.name
    }
    fn dimension(&self) -> usize {
        self.j[0].nrows()
    }
    fn generators(&self) -> &[Mat] {
        &self.j
    }
    fn average_of_checked(&self, a: &Mat) -> Mat {
        (a - &self.j[0] * a * &self.j[0]) * 0.5
    }
}

/// The generator of the rotations in the coordinate plane (i, j) of ℝⁿ.
fn plane_generator(n: usize, i: usize, j: usize) -> Mat {
    let mut x = mat::zeros(n, n);
    (x[(i, j)], x[(j, i)]) = (-1.0, 1.0);
    x
}

/// SO(N) on ℝᴺ. For N ≥ 3 only scalar multiples of I commute with it (Corollary 1.1).
#[derive(Debug, Clone)]
pub struct RotationGroup {
    name: String,
    n: usize,
    generators: Vec<Mat>,
}
impl RotationGroup {
    pub fn new(n: usize) -> Result<Self> {
        if n < 2 {
            return value_err("SO(N) needs N ≥ 2.");
        }
        let generators = (0..n).flat_map(|i| (i + 1..n).map(move |j| plane_generator(n, i, j))).collect();
        Ok(RotationGroup { name: format!("SO({n}) on ℝ^{n}"), n, generators })
    }
}
impl SymmetryGroup for RotationGroup {
    fn name(&self) -> &str {
        &self.name
    }
    fn dimension(&self) -> usize {
        self.n
    }
    fn generators(&self) -> &[Mat] {
        &self.generators
    }
    fn average_of_checked(&self, a: &Mat) -> Mat {
        if self.n >= 3 {
            return mat::eye(self.n) * (a.trace() / self.n as f64);
        }
        let j = &self.generators[0];
        (a - j * a * j) * 0.5
    }
}

/// SO(2)ᴹ acting on the M coordinate planes (e_{2p}, e_{2p+1}) of ℝ²ᴹ: totally orthogonal planes (Corollary 1.2).
#[derive(Debug, Clone)]
pub struct TorusGroup {
    name: String,
    planes: usize,
    generators: Vec<Mat>,
}
impl TorusGroup {
    pub fn new(planes: usize) -> Result<Self> {
        if planes < 1 {
            return value_err("At least one plane is required.");
        }
        let n = 2 * planes;
        let generators = (0..planes).map(|p| plane_generator(n, 2 * p, 2 * p + 1)).collect();
        Ok(TorusGroup { name: format!("SO(2)^{planes} (TOPs torus) on ℝ^{n}"), planes, generators })
    }
    pub fn planes(&self) -> usize {
        self.planes
    }
}
impl SymmetryGroup for TorusGroup {
    fn name(&self) -> &str {
        &self.name
    }
    fn dimension(&self) -> usize {
        2 * self.planes
    }
    fn generators(&self) -> &[Mat] {
        &self.generators
    }
    fn average_of_checked(&self, a: &Mat) -> Mat {
        let mut out = mat::zeros(a.nrows(), a.ncols());
        for i in (0..a.nrows()).step_by(2) {
            let k = i + 1;
            let diagonal = 0.5 * (a[(i, i)] + a[(k, k)]);
            let off = 0.5 * (a[(k, i)] - a[(i, k)]);
            (out[(i, i)], out[(k, k)], out[(k, i)], out[(i, k)]) = (diagonal, diagonal, off, -off);
        }
        out
    }
}

/// The group generated by two *commuting* symmetries of one space; averages compose.
#[derive(Debug, Clone)]
pub struct ProductGroup {
    name: String,
    first: Group,
    second: Group,
    generators: Vec<Mat>,
}
impl ProductGroup {
    /// `name` is `None` for "first × second".
    pub fn new(first: Group, second: Group, name: Option<String>) -> Result<Self> {
        if first.dimension() != second.dimension() {
            return value_err("Both groups must act on the same space.");
        }
        let generators = first.generators().iter().chain(second.generators()).cloned().collect();
        let name = name.unwrap_or_else(|| format!("{} × {}", first.name(), second.name()));
        Ok(ProductGroup { name, first, second, generators })
    }
}
impl SymmetryGroup for ProductGroup {
    fn name(&self) -> &str {
        &self.name
    }
    fn dimension(&self) -> usize {
        self.first.dimension()
    }
    fn generators(&self) -> &[Mat] {
        &self.generators
    }
    fn average_of_checked(&self, a: &Mat) -> Mat {
        self.first.average_of_checked(&self.second.average_of_checked(a))
    }
}

/// A channel group acting on signals as I_T ⊗ g (the same g on every sample).
#[derive(Debug, Clone)]
pub struct LiftedChannelGroup {
    name: String,
    channel_group: Group,
    period: usize,
    generators: Vec<Mat>,
}
impl LiftedChannelGroup {
    pub fn new(channel_group: Group, period: usize) -> Result<Self> {
        if period < 1 {
            return value_err("The period must be positive.");
        }
        let name = format!("{} lifted to signals (T = {period})", channel_group.name());
        let eye = mat::eye(period);
        let generators = channel_group.generators().iter().map(|x| eye.kronecker(x)).collect();
        Ok(LiftedChannelGroup { name, channel_group, period, generators })
    }
}
impl SymmetryGroup for LiftedChannelGroup {
    fn name(&self) -> &str {
        &self.name
    }
    fn dimension(&self) -> usize {
        self.period * self.channel_group.dimension()
    }
    fn generators(&self) -> &[Mat] {
        &self.generators
    }
    fn average_of_checked(&self, a: &Mat) -> Mat {
        let n = self.channel_group.dimension();
        let mut out = a.clone();
        for t in 0..self.period {
            for s in 0..self.period {
                let part = self.channel_group.average_of_checked(&a.view((t * n, s * n), (n, n)).into_owned());
                out.view_mut((t * n, s * n), (n, n)).copy_from(&part);
            }
        }
        out
    }
}

/// All permutations of the coordinates of ℝⁿ. For n ≥ 2, only the matrices `a I + b 1 1ᵀ` commute with them.
#[derive(Debug, Clone)]
pub struct PermutationGroup {
    name: String,
    n: usize,
    generators: Vec<Mat>,
}
impl PermutationGroup {
    pub fn new(n: usize) -> Result<Self> {
        if n < 2 {
            return value_err("At least two coordinates are needed.");
        }
        let mut swap = mat::eye(n);
        swap.swap_rows(0, 1);
        Ok(PermutationGroup { name: format!("S{n} on ℝ^{n}"), n, generators: vec![cyclic_shift_matrix(n), swap] })
    }
}
impl SymmetryGroup for PermutationGroup {
    fn name(&self) -> &str {
        &self.name
    }
    fn dimension(&self) -> usize {
        self.n
    }
    fn generators(&self) -> &[Mat] {
        &self.generators
    }
    fn average_of_checked(&self, a: &Mat) -> Mat {
        let n = self.n as f64;
        let (diagonal, others) = (a.trace() / n, (a.sum() - a.trace()) / (n * (n - 1.0)));
        Mat::from_fn(self.n, self.n, |i, j| if i == j { diagonal } else { others })
    }
}

// ---------------------------------------------------------------- channel symmetries

fn need(n: usize) -> Result<()> {
    if n < 1 {
        return value_err("The size must be positive.");
    }
    Ok(())
}

/// ℤₙ on ℝⁿ. Commutant: real circulants, dimension n.
pub fn cyclic_channel_shift(n: usize) -> Result<Group> {
    need(n)?;
    Ok(Arc::new(FiniteMatrixGroup::new(format!("ℤ{n} on ℝ^{n}"), vec![cyclic_shift_matrix(n)])?))
}
/// ℤₙ on the phasor space ℝ²ⁿ, without J. Commutant dimension 4n.
pub fn cyclic_phase_shift(n: usize) -> Result<Group> {
    need(n)?;
    Ok(Arc::new(FiniteMatrixGroup::new(format!("ℤ{n} on ℝ^{}", 2 * n), vec![mat::eye(2).kronecker(&cyclic_shift_matrix(n))])?))
}
/// U(1)_J on ℝ²ⁿ. Commutant: all complex-linear maps, dimension 2n².
pub fn quarter_turn(n: usize) -> Result<Group> {
    need(n)?;
    Ok(Arc::new(CircleGroup::new(format!("U(1)_J on ℝ^{}", 2 * n), quarter_turn_matrix(n))?))
}
/// ⟨K⟩ ≅ ℤ₂ on ℝ²ⁿ.
pub fn phasor_conjugation(n: usize) -> Result<Group> {
    need(n)?;
    Ok(Arc::new(FiniteMatrixGroup::new(format!("⟨K⟩ on ℝ^{}", 2 * n), vec![conjugation_matrix(n)])?))
}
/// ℤₙ × U(1)_J: balanced circuits, one complex gain per sequence (dimension 2n).
pub fn cyclic_phase_shift_with_quarter_turn(n: usize) -> Result<Group> {
    Ok(Arc::new(ProductGroup::new(cyclic_phase_shift(n)?, quarter_turn(n)?, Some(format!("ℤ{n} × U(1)_J on ℝ^{}", 2 * n)))?))
}
/// ℤₙ × U(1)_J × ⟨K⟩: the real circulant matrices, with conjugate gains for the sequences k and n − k (dimension n).
///
/// Built as the finite group ⟨P, J, K⟩; ⟨J⟩ ≅ ℤ₄ and U(1)_J have the same commutant and hence the same average.
pub fn cyclic_phase_shift_with_quarter_turn_and_conjugation(n: usize) -> Result<Group> {
    need(n)?;
    let generators = vec![mat::eye(2).kronecker(&cyclic_shift_matrix(n)), quarter_turn_matrix(n), conjugation_matrix(n)];
    Ok(Arc::new(FiniteMatrixGroup::new(format!("ℤ{n} × U(1)_J × ⟨K⟩ on ℝ^{}", 2 * n), generators)?))
}
/// All permutations of n phases: devices that treat every pair of phases in the same way.
pub fn phase_permutations(n: usize) -> Result<Group> {
    Ok(Arc::new(PermutationGroup::new(n)?))
}
/// Two three-phase windings a₁b₁c₁ and a₂b₂c₂ whose axes are 30° apart, on the six phase quantities.
///
/// A turn by 30° maps a₁ to a₂, and a₂ to −c₁, because the axis at 60° is opposite to the one at 240°. The group has 12 elements and three
/// planes: one for the fundamental and the harmonics 12k ± 1, one for the harmonics 12k ± 5, and one for the zero sequences and the harmonics
/// 12k ± 3. A reciprocal machine also has the reflection that keeps the axis of a₁.
pub fn dual_three_phase(reciprocal: bool) -> Result<Group> {
    let angles = [0i32, 120, 240, 30, 150, 270];
    let turn = |image: fn(i32) -> i32| {
        Mat::from_fn(6, 6, |i, j| match (angles[i] - image(angles[j])).rem_euclid(360) {
            0 => 1.0,
            180 => -1.0,
            _ => 0.0,
        })
    };
    let mut generators = vec![turn(|a| a + 30)];
    if reciprocal {
        generators.push(turn(|a| -a));
    }
    Ok(Arc::new(FiniteMatrixGroup::new(format!("dual three-phase windings{}", if reciprocal { " with reflection" } else { "" }), generators)?))
}
/// SO(n) on ℝⁿ.
pub fn special_orthogonal(n: usize) -> Result<Group> {
    Ok(Arc::new(RotationGroup::new(n)?))
}
/// The torus of rotations in the given number of coordinate planes.
pub fn tops_torus(planes: usize) -> Result<Group> {
    Ok(Arc::new(TorusGroup::new(planes)?))
}

// ---------------------------------------------------------------- time symmetries

/// Plain time shifts ℤ_T on signals; the commutant is the set of periodic convolutions (Theorem 3).
pub fn time_shift(period: usize, channels: usize) -> Result<Group> {
    need(period.min(channels))?;
    Ok(Arc::new(FiniteMatrixGroup::new(format!("ℤ{period} time shifts (N = {channels})"), vec![cyclic_shift_matrix(period).kronecker(&mat::eye(channels))])?))
}
/// Complex T × T matrix of (T_s z)(t) = e^{jω₀s} z(t − s), ω₀ = 2π·base_bin/T.
pub fn twisted_shift_matrix(period: usize, base_bin: i64, s: i64) -> CMat {
    let factor = unit_root(period, base_bin * s);
    let shift = s.rem_euclid(period as i64) as usize;
    CMat::from_fn(period, period, |i, j| if i == (j + shift) % period { factor } else { Complex::new(0.0, 0.0) })
}
/// Twisted shifts on a complex scalar signal, realified on ℝ²ᵀ: time shifts seen in a rotating frame.
pub fn twisted_time_shift(period: usize, base_bin: i64) -> Result<Group> {
    need(period)?;
    let name = format!("twisted shifts (ω₀ at bin {base_bin}) on ℂ^{period}");
    Ok(Arc::new(FiniteMatrixGroup::new(name, vec![realify(&twisted_shift_matrix(period, base_bin, 1))])?))
}
/// The plain time shift on (Re z, Im z) ∈ ℝ²ᵀ.
pub fn plain_shift_on_complex_signal(period: usize, s: i64) -> Mat {
    realify(&twisted_shift_matrix(period, 0, s))
}
/// The channel group acting on every sample of a signal of the given period.
pub fn lift_to_signals(channel_group: Group, period: usize) -> Result<Group> {
    Ok(Arc::new(LiftedChannelGroup::new(channel_group, period)?))
}
/// Γ × {time shifts}, the symmetry of Theorem 3.
pub fn channel_and_time(channel_group: Group, period: usize) -> Result<Group> {
    let name = format!("{} × ℤ{period}", channel_group.name());
    let shifts = time_shift(period, channel_group.dimension())?;
    Ok(Arc::new(ProductGroup::new(lift_to_signals(channel_group, period)?, shifts, Some(name))?))
}
