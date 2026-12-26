//! The decomposition of a space into the modes of any symmetry group, computed numerically (Theorem 1; port of `nuga/symmetry/modes.py`).
//!
//! A mode is one kind of irreducible piece of the space with all its copies. The bases of the copies are chosen so that the group acts by the same
//! matrix on each of them. An operator that commutes with the group is then one small matrix for each mode, with real, complex or quaternion
//! entries.
use super::commutant::{schur_prediction, IrreducibleType, IsotypicComponent};
use super::complex::complex_of;
use super::groups::Group;
use super::kernels::{commutator, imaginary_part, real_part, to_complex, CMat, Complex};
use crate::error::{value_err, Result};
use crate::mat::{self, Mat, Vector};
use crate::rng::Rng;
use std::cmp::Ordering;
use std::sync::Arc;
use IrreducibleType::{Complex as ComplexType, Quaternionic, Real};

/// All copies of one irreducible piece, from a [`ModeDecomposition`].
#[derive(Debug, Clone)]
pub struct Mode {
    kind: IrreducibleType,
    basis: Vec<Mat>,
}
impl Mode {
    /// The numbers that commute with the group on one piece.
    pub fn kind(&self) -> IrreducibleType {
        self.kind
    }
    /// The matrix i has the vector i of each copy as its columns.
    ///
    /// All vectors are orthonormal, and the group acts on i in the same way for every copy. For complex and quaternion modes the vectors i come in
    /// groups `v, Iv` or `v, Iv, Jv, Kv`.
    pub fn basis(&self) -> &[Mat] {
        &self.basis
    }
    /// The number m of copies of the irreducible piece.
    pub fn multiplicity(&self) -> usize {
        self.basis[0].ncols()
    }
    /// The real dimension of the irreducible piece.
    pub fn irrep_dimension(&self) -> usize {
        self.basis.len()
    }
    /// The number of rows of [`Mode::block`]: m, or 2m for a quaternion mode.
    pub fn block_size(&self) -> usize {
        self.multiplicity() * if self.kind == Quaternionic { 2 } else { 1 }
    }
    /// How often an operator of the class repeats its block.
    pub fn repetitions(&self) -> usize {
        self.irrep_dimension() / self.kind as usize
    }
    /// The mode as a term of Theorem 1.
    pub fn component(&self) -> IsotypicComponent {
        IsotypicComponent::new(format!("{} mode", format!("{:?}", self.kind).to_lowercase()), self.kind, self.irrep_dimension(), self.multiplicity())
    }
    /// The matrices Uᵢ of the coordinates `zᵢ = Uᵢ x`, one for each repetition.
    ///
    /// An operator of the class maps every zᵢ to `B zᵢ` with the same block B. For a real mode the matrices are real.
    pub fn analysis(&self) -> Vec<CMat> {
        self.real_bases().iter().map(|b| if self.kind == Real { to_complex(&b.transpose()) } else { joined(&b.transpose()) }).collect()
    }
    /// The real basis of each repetition. Operators of the class map its span to itself, and no smaller subspace exists.
    ///
    /// The coordinates in the basis are z for a real mode, and (Re z, Im z) otherwise.
    pub fn real_bases(&self) -> Vec<Mat> {
        let (e, n) = (&self.basis, self.basis[0].nrows());
        match self.kind {
            Real => e.clone(),
            ComplexType => e.chunks(2).map(|c| mat::hstack(&[&c[0], &c[1]], n)).collect(),
            // A quaternion x₀ + x₁i + x₂j + x₃k is z₁ + j z₂ with z₁ = x₀ + x₁i and z₂ = x₂ − x₃i.
            Quaternionic => e.chunks(4).map(|c| mat::hstack(&[&c[0], &c[2], &c[1], &-&c[3]], n)).collect(),
        }
    }
    /// The coordinates of a vector in the mode, one column for each repetition.
    pub fn mode_coordinates(&self, x: &Vector) -> CMat {
        let z = x.map(|v| Complex::new(v, 0.0));
        CMat::from_columns(&self.analysis().iter().map(|u| u * &z).collect::<Vec<_>>())
    }
    /// The part of a vector in the mode, from its [`Mode::mode_coordinates`].
    pub fn mode_vector(&self, z: &CMat) -> Vector {
        self.analysis().iter().enumerate().fold(Vector::zeros(self.basis[0].nrows()), |sum, (i, u)| sum + (u.adjoint() * z.column(i)).map(|x| x.re))
    }
    /// The transfer block of the nearest operator of the class. Its entries are real, complex, or 2 × 2 quaternion parts.
    pub fn block(&self, a: &Mat) -> CMat {
        let u = self.analysis();
        let (a, scale) = (to_complex(a), if self.kind == Real { 1.0 } else { 2.0 } * u.len() as f64);
        let b = u.iter().fold(CMat::zeros(self.block_size(), self.block_size()), |sum, v| sum + v * &a * v.adjoint()) / Complex::from(scale);
        if self.kind != Quaternionic {
            return b;
        }
        let k = self.multiplicity();
        let part = |i: usize, j: usize| b.view((i * k, j * k), (k, k)).into_owned();
        let half = Complex::from(0.5);
        quaternion_block(&((part(0, 0) + part(1, 1).conjugate()) * half), &((part(1, 0) - part(0, 1).conjugate()) * half))
    }
    /// The matrix over ℝ, ℂ or ℍ of the nearest operator of the class, as one real matrix for each of the parts 1, i, j and k.
    pub fn coefficients(&self, a: &Mat) -> Vec<Mat> {
        let (b, k) = (self.block(a), self.multiplicity());
        let p = b.view((0, 0), (k, k)).into_owned();
        match self.kind {
            Real => vec![real_part(&p)],
            ComplexType => vec![real_part(&p), imaginary_part(&p)],
            Quaternionic => {
                let q = b.view((k, 0), (k, k)).into_owned();
                vec![real_part(&p), imaginary_part(&p), real_part(&q), -imaginary_part(&q)]
            }
        }
    }
    /// The transfer block with the given matrix over ℝ, ℂ or ℍ, the inverse of [`Mode::coefficients`].
    pub fn block_of(&self, parts: &[Mat]) -> Result<CMat> {
        if parts.len() != self.kind as usize {
            return value_err(format!("the mode needs {} real matrices", self.kind as usize));
        }
        Ok(match self.kind {
            Real => to_complex(&parts[0]),
            ComplexType => complex_of(&parts[0], &parts[1]),
            Quaternionic => quaternion_block(&complex_of(&parts[0], &parts[1]), &complex_of(&parts[2], &-&parts[3])),
        })
    }
    /// The operator on the whole space with this block, and zero on the other modes.
    pub fn operator(&self, block: &CMat) -> Mat {
        let n = self.basis[0].nrows();
        self.analysis().iter().fold(Mat::zeros(n, n), |sum, u| sum + real_part(&(u.adjoint() * block * u)))
    }
    /// The orthogonal projection onto the mode.
    pub fn projector(&self) -> Mat {
        let n = self.basis[0].nrows();
        self.basis.iter().fold(Mat::zeros(n, n), |sum, e| sum + e * e.transpose())
    }
}
/// `Re + i Im` of a matrix that has both parts one below the other.
fn joined(a: &Mat) -> CMat {
    let k = a.nrows() / 2;
    complex_of(&mat::row_range(a, 0, k), &mat::row_range(a, k, 2 * k))
}
fn quaternion_block(p: &CMat, q: &CMat) -> CMat {
    super::complex::cblocks(&[&[p, &-q.conjugate()], &[q, &p.conjugate()]])
}

/// The modes of a symmetry group.
///
/// It works for every [`super::SymmetryGroup`], also for your own [`super::FiniteMatrixGroup`]. The order of the modes depends only on the group:
/// small pieces first, and pieces on which the generators have large traces first. The bases inside a mode are not unique.
///
/// ```
/// use nuga::symmetry::{groups::cyclic_channel_shift, ModeDecomposition};
/// let modes = ModeDecomposition::new(cyclic_channel_shift(3)?)?;
/// let sizes: Vec<_> = modes.modes().iter().map(|m| (m.kind() as usize, m.irrep_dimension(), m.multiplicity())).collect();
/// assert_eq!(sizes, [(1, 1, 1), (2, 2, 1)]);
/// # Ok::<(), nuga::NugaError>(())
/// ```
#[derive(Debug, Clone)]
pub struct ModeDecomposition {
    group: Group,
    modes: Arc<Vec<Mode>>,
}
impl ModeDecomposition {
    pub fn new(group: Group) -> Result<Self> {
        let (mut rng, n) = (Rng::new(1), group.dimension());
        let mut uniform = || Mat::from_fn(n, n, |_, _| rng.uniform(-1.0, 1.0));
        let symmetric = |a: &Mat| (a + a.transpose()) * 0.5;
        // The eigenspaces of a random symmetric operator of the class are irreducible, because equal eigenvalues are unlikely.
        let (mut best_cuts, mut best_gap, mut vectors) = (vec![], -1.0, mat::eye(n));
        for _ in 0..4 {
            let a = uniform();
            let (values, v) = mat::eigh(&symmetric(&group.average_of_checked(&(&a + a.transpose()))));
            let limit = 1e-9 * values.iter().fold(1.0f64, |m, x| m.max(x.abs()));
            let cuts: Vec<usize> = (1..n).filter(|i| values[*i] - values[*i - 1] > limit).collect();
            let gap = cuts.iter().map(|i| values[*i] - values[*i - 1]).fold(f64::INFINITY, f64::min);
            if (cuts.len(), gap).partial_cmp(&(best_cuts.len(), best_gap)) == Some(Ordering::Greater) {
                (best_cuts, best_gap, vectors) = (cuts, gap, v);
            }
        }
        // The same operator with the eigenvalues 0, 1, 2, … has larger gaps, and so more accurate eigenspaces.
        let labels = Vector::from_fn(n, |i, _| best_cuts.iter().filter(|c| **c <= i).count() as f64);
        let again = mat::scale_cols(&vectors, &labels) * vectors.transpose();
        let vectors = mat::eigh(&symmetric(&group.average_of_checked(&again))).1;
        let ends: Vec<usize> = [0].into_iter().chain(best_cuts).chain([n]).collect();
        let mut left: Vec<Mat> = ends.windows(2).map(|w| mat::col_range(&vectors, w[0], w[1])).collect();
        let tests: Vec<Mat> = (0..3).map(|_| group.average_of_checked(&uniform())).collect();
        let mut modes = vec![];
        while !left.is_empty() {
            let first = left.remove(0);
            let (mut copies, mut rest) = (vec![first.clone()], vec![]);
            for w in left {
                let links = tests.iter().filter(|_| w.shape() == first.shape()).map(|t| w.transpose() * t * &first);
                match links.max_by(|a, b| a.norm().total_cmp(&b.norm())).filter(|a| mat::norm2(a) > 1e-6) {
                    // A map between irreducible pieces that commutes with the group is a multiple of an orthogonal matrix.
                    Some(link) => {
                        let d = mat::svd_full_accurate(&link);
                        copies.push(w * d.u * d.vt);
                    }
                    None => rest.push(w),
                }
            }
            left = rest;
            modes.push(create(&group, &copies, &tests));
        }
        modes.sort_by_cached_key(|m| Order(order(&group, m)));
        let result = Self { group, modes: Arc::new(modes) };
        let link = result.group.generators().iter().map(|g| mat::max_abs(&commutator(&tests[0], g))).fold(0.0, f64::max);
        if !(result.defect(&tests[0]) <= 1e-9 && link <= 1e-9) {
            return value_err("the modes could not be separated. The average of the group does not fit its generators.");
        }
        Ok(result)
    }
    pub fn group(&self) -> &Group {
        &self.group
    }
    pub fn modes(&self) -> &[Mode] {
        &self.modes
    }
    /// The terms of Theorem 1, for [`schur_prediction`].
    pub fn components(&self) -> Vec<IsotypicComponent> {
        self.modes.iter().map(Mode::component).collect()
    }
    /// The dimension of the operator class, Σ m² dim 𝔻.
    pub fn class_dimension(&self) -> usize {
        schur_prediction(&self.components())
    }
    /// The transfer [`Mode::block`] of each mode, for the nearest operator of the class.
    pub fn blocks(&self, a: &Mat) -> Vec<CMat> {
        self.modes.iter().map(|m| m.block(a)).collect()
    }
    /// The operator with one block for each mode.
    pub fn operator(&self, blocks: &[CMat]) -> Mat {
        let n = self.group.dimension();
        self.modes.iter().zip(blocks).fold(Mat::zeros(n, n), |sum, (m, b)| sum + m.operator(b))
    }
    /// The largest entry of a matrix minus its nearest operator of the class, relative to the largest entry of the matrix.
    pub fn defect(&self, a: &Mat) -> f64 {
        let size = mat::max_abs(a);
        if size > 0.0 { mat::max_abs(&(a - self.operator(&self.blocks(a)))) / size } else { 0.0 }
    }
}

/// A group, or its modes if they are known already.
pub trait IntoModes {
    fn into_modes(self) -> Result<ModeDecomposition>;
}
impl IntoModes for Group {
    fn into_modes(self) -> Result<ModeDecomposition> {
        ModeDecomposition::new(self)
    }
}
impl IntoModes for &Group {
    fn into_modes(self) -> Result<ModeDecomposition> {
        ModeDecomposition::new(self.clone())
    }
}
impl IntoModes for ModeDecomposition {
    fn into_modes(self) -> Result<ModeDecomposition> {
        Ok(self)
    }
}
impl IntoModes for &ModeDecomposition {
    fn into_modes(self) -> Result<ModeDecomposition> {
        Ok(self.clone())
    }
}

/// The mode of some copies of one piece. `tests` are operators of the class.
fn create(group: &Group, copies: &[Mat], tests: &[Mat]) -> Mode {
    let first = &copies[0];
    let d = first.ncols();
    let mut units: Vec<Mat> = vec![];
    for t in tests {
        let mut x = first.transpose() * (t - t.transpose()) * first;
        for u in &units {
            x -= u * (u.dot(&x) / d as f64);
        }
        let size = x.norm() / (d as f64).sqrt();
        if size > 1e-6 {
            units.push(x / size);
        }
    }
    let kind = [Real, ComplexType, Quaternionic][units.len().min(2)];
    let mut turn = mat::eye(d);
    if kind != Real {
        let mut i = units[0].clone();
        let family = if kind == ComplexType {
            // The sign of i: the first generator that turns the piece turns it from v to Iv.
            let mut angles = group.generators().iter().map(|g| i.dot(&(first.transpose() * g * first)));
            if angles.find(|a| a.abs() > 1e-9 * d as f64).is_some_and(|a| a < 0.0) {
                i.neg_mut();
            }
            vec![mat::eye(d), i]
        } else {
            let k = &i * &units[1];
            vec![mat::eye(d), i, units[1].clone(), k]
        };
        let mut columns: Vec<Vector> = vec![];
        while columns.len() < d {
            let c = mat::column_stack(&columns, d);
            let free = mat::eye(d) - &c * c.transpose();
            let v = free.column(free.diagonal().imax()).normalize();
            columns.extend(family.iter().map(|f| f * &v));
        }
        turn = mat::column_stack(&columns, d);
    }
    let copies: Vec<Mat> = copies.iter().map(|w| w * &turn).collect();
    Mode { kind, basis: (0..d).map(|i| mat::column_stack(&copies.iter().map(|w| mat::col(w, i)).collect::<Vec<_>>(), first.nrows())).collect() }
}

fn order(group: &Group, m: &Mode) -> Vec<f64> {
    let piece = mat::column_stack(&m.basis.iter().map(|b| mat::col(b, 0)).collect::<Vec<_>>(), m.basis[0].nrows());
    let rounded = |x: f64| (x * 1e6).round() / 1e6 + 0.0;
    let mut key = vec![m.irrep_dimension() as f64];
    key.extend(group.generators().iter().map(|g| rounded(-(piece.transpose() * g * &piece).trace())));
    if m.kind == ComplexType {
        key.extend(group.generators().iter().map(|g| {
            let moved = g * &piece;
            rounded(-(0..m.irrep_dimension()).step_by(2).map(|i| piece.column(i + 1).dot(&moved.column(i))).sum::<f64>())
        }));
    }
    key
}
struct Order(Vec<f64>);
impl PartialEq for Order {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for Order {}
impl PartialOrd for Order {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Order {
    fn cmp(&self, other: &Self) -> Ordering {
        self.0.partial_cmp(&other.0).unwrap_or(Ordering::Equal)
    }
}
