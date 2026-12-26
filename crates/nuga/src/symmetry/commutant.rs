//! Commutants: the operators that commute with a symmetry, computed numerically and predicted by Theorem 1 (port of
//! `nuga/symmetry/commutant.py`).
//!
//! Theorem 1 (real Schur structure): if V = ⊕ Wᵢ^{mᵢ} with inequivalent real irreducibles Wᵢ of type 𝔻ᵢ ∈ {ℝ, ℂ, ℍ}, the
//! commutant is ⊕ M_{mᵢ}(𝔻ᵢ), of real dimension Σ mᵢ² dim 𝔻ᵢ.
use super::groups::{Group, SymmetryGroup};
use super::kernels::{commutation_constraint, commutator, frobenius_inner, null_space_of_symmetric_psd, standard_normal};
use crate::error::{value_err, Result};
use crate::mat::{self, Mat};
use crate::rng::Rng;
use std::sync::OnceLock;

pub const RELATIVE_TOLERANCE: f64 = 1e-10;

/// Type of a real irreducible representation; the value is the real dimension of its division algebra.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IrreducibleType {
    Real = 1,
    Complex = 2,
    Quaternionic = 4,
}

/// `multiplicity` copies of one irreducible of real dimension `irrep_dimension`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct IsotypicComponent {
    pub label: String,
    pub kind: IrreducibleType,
    pub irrep_dimension: usize,
    pub multiplicity: usize,
}
impl IsotypicComponent {
    pub fn new(label: impl Into<String>, kind: IrreducibleType, irrep_dimension: usize, multiplicity: usize) -> Self {
        IsotypicComponent { label: label.into(), kind, irrep_dimension, multiplicity }
    }
    /// m² · dim 𝔻: an equivariant operator acts on the block as an m × m matrix over 𝔻.
    pub fn transfer_dimension(&self) -> usize {
        self.multiplicity * self.multiplicity * self.kind as usize
    }
}

/// A Frobenius-orthonormal basis of the commutant.
pub fn commutant_basis(group: &dyn SymmetryGroup, relative_tolerance: f64) -> Result<Vec<Mat>> {
    basis_commuting_with(group.generators(), relative_tolerance)
}

/// A Frobenius-orthonormal basis of {A : AX = XA for every given X}.
///
/// The cost grows like D⁶ for D × D matrices, because the constraint acts on all D² entries.
pub fn basis_commuting_with(matrices: &[Mat], relative_tolerance: f64) -> Result<Vec<Mat>> {
    let Some(first) = matrices.first() else {
        return value_err("At least one matrix is required.");
    };
    let d = first.nrows();
    if d == 0 || matrices.iter().any(|x| x.shape() != (d, d)) {
        return value_err("The matrices must be square and of the same size.");
    }
    let mut gram = mat::zeros(d * d, d * d);
    for x in matrices {
        let c = commutation_constraint(x);
        gram += c.transpose() * c;
    }
    let null = null_space_of_symmetric_psd(&gram, relative_tolerance);
    Ok(null.column_iter().map(|v| Mat::from_iterator(d, d, v.iter().copied())).collect())
}

/// The dimension of the commutant.
pub fn commutant_dimension(group: &dyn SymmetryGroup, relative_tolerance: f64) -> Result<usize> {
    Ok(commutant_basis(group, relative_tolerance)?.len())
}

/// Σ ⟨B, A⟩ B for a Frobenius-orthonormal basis; by Theorem 2 this equals the group average.
pub fn project_onto_basis(a: &Mat, basis: &[Mat]) -> Mat {
    basis.iter().fold(mat::zeros(a.nrows(), a.ncols()), |sum, b| sum + b * frobenius_inner(b, a))
}

/// Σ mᵢ² dim 𝔻ᵢ.
pub fn schur_prediction(components: &[IsotypicComponent]) -> usize {
    components.iter().map(|c| c.transfer_dimension()).sum()
}

/// The type of an *irreducible* representation, from its commutant dimension.
pub fn classify_irreducible(group: &dyn SymmetryGroup) -> Result<IrreducibleType> {
    match commutant_dimension(group, RELATIVE_TOLERANCE)? {
        1 => Ok(IrreducibleType::Real),
        2 => Ok(IrreducibleType::Complex),
        4 => Ok(IrreducibleType::Quaternionic),
        d => value_err(format!("Commutant dimension {d}: the representation is not irreducible.")),
    }
}

/// The algebra of all real-linear operators that commute with a symmetry (the paper's class 𝒜(G)).
#[derive(Debug, Clone)]
pub struct OperatorClass {
    symmetry: Group,
    basis: OnceLock<Vec<Mat>>,
}
impl OperatorClass {
    pub fn new(symmetry: Group) -> Self {
        OperatorClass { symmetry, basis: OnceLock::new() }
    }
    pub fn symmetry(&self) -> &Group {
        &self.symmetry
    }
    /// A Frobenius-orthonormal basis, computed on first use.
    pub fn basis(&self) -> Result<&[Mat]> {
        if self.basis.get().is_none() {
            let _ = self.basis.set(commutant_basis(&*self.symmetry, RELATIVE_TOLERANCE)?);
        }
        Ok(self.basis.get().expect("the basis was set above"))
    }
    /// The number of free real parameters.
    pub fn dimension(&self) -> Result<usize> {
        Ok(self.basis()?.len())
    }
    /// True if the commutators of A with the generators vanish up to the relative tolerance.
    pub fn contains(&self, a: &Mat, tolerance: f64) -> bool {
        let d = self.symmetry.dimension();
        let scale = mat::fro(a).max(1.0);
        a.shape() == (d, d) && self.symmetry.generators().iter().all(|x| mat::fro(&commutator(a, x)) <= tolerance * scale * mat::fro(x).max(1.0))
    }
    /// The group average of a matrix with standard normal entries.
    pub fn random(&self, rng: &mut Rng) -> Mat {
        let d = self.symmetry.dimension();
        self.symmetry.average_of_checked(&standard_normal(rng, d, d))
    }
}

// ---------------------------------------------------------------- closed-form decompositions

use IrreducibleType::{Complex, Real};

/// ℤₙ on `copies` copies of ℝⁿ: zero sequence, alternating sequence (even n), and the planes (k, n−k).
pub fn cyclic_decomposition(n: usize, copies: usize) -> Vec<IsotypicComponent> {
    let mut parts = vec![IsotypicComponent::new("zero sequence", Real, 1, copies)];
    if n % 2 == 0 {
        parts.push(IsotypicComponent::new("alternating sequence", Real, 1, copies));
    }
    parts.extend((1..=(n - 1) / 2).map(|k| IsotypicComponent::new(format!("sequence pair ({k}, {})", n - k), Complex, 2, copies)));
    parts
}
/// U(1)_J on ℝ²ⁿ: n copies of ℂ.
pub fn quarter_turn_decomposition(n: usize) -> Vec<IsotypicComponent> {
    vec![IsotypicComponent::new("ℂ with J", Complex, 2, n)]
}
/// ℤₙ × U(1)_J: one complex character per sequence.
pub fn cyclic_with_quarter_turn_decomposition(n: usize) -> Vec<IsotypicComponent> {
    (0..n).map(|k| IsotypicComponent::new(format!("sequence {k}"), Complex, 2, 1)).collect()
}
/// ℤₙ × U(1)_J × ⟨K⟩: the operators are the real circulant matrices.
///
/// The conjugation maps the sequence k to n − k, so these two are one piece of complex type. The zero sequence and, for even n, the alternating
/// sequence are of real type.
pub fn cyclic_with_quarter_turn_and_conjugation_decomposition(n: usize) -> Vec<IsotypicComponent> {
    let mut parts = vec![IsotypicComponent::new("zero sequence", Real, 2, 1)];
    if n % 2 == 0 {
        parts.push(IsotypicComponent::new("alternating sequence", Real, 2, 1));
    }
    parts.extend((1..=(n - 1) / 2).map(|k| IsotypicComponent::new(format!("sequence pair ({k}, {})", n - k), Complex, 4, 1)));
    parts
}
/// SO(N) on ℝᴺ: one irreducible, of complex type only for N = 2.
pub fn special_orthogonal_decomposition(n: usize) -> Vec<IsotypicComponent> {
    vec![IsotypicComponent::new(format!("ℝ^{n}"), if n == 2 { Complex } else { Real }, n, 1)]
}
/// SO(2)ᴹ on ℝ²ᴹ: M inequivalent planes of complex type.
pub fn torus_decomposition(planes: usize) -> Vec<IsotypicComponent> {
    (0..planes).map(|p| IsotypicComponent::new(format!("plane {p}"), Complex, 2, 1)).collect()
}
