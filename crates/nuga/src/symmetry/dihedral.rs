//! Dihedral channel symmetry Dₙ = ⟨P, R⟩: cyclic phase shift P and phase-order reversal R (Theorem 12; port of
//! `nuga/symmetry/dihedral.py`).
//!
//! Each rotation plane is of complex type under ℤₙ but of real type under Dₙ, so on c copies of ℝⁿ the commutant is a sum
//! of full matrix algebras M_c(ℝ), one per piece. With the quarter-turn J the class is the balanced *reciprocal*
//! circuits. Copies are stacked: index copy·n + i.
use super::commutant::{IrreducibleType, IsotypicComponent};
use super::groups::{cyclic_shift_matrix, quarter_turn, reversal_matrix, FiniteMatrixGroup, Group, ProductGroup};
use super::transforms::ClarkeTransform;
use crate::error::{value_err, Result};
use crate::mat::{self, Mat};
use std::sync::Arc;

/// One isotypic piece of Dₙ on ℝⁿ; `basis` holds its one or two orthonormal vectors as rows.
#[derive(Debug, Clone)]
pub struct DihedralPiece {
    pub label: String,
    pub basis: Mat,
}
impl DihedralPiece {
    /// The orthogonal projector on the piece.
    pub fn projector(&self) -> Mat {
        self.basis.transpose() * &self.basis
    }
    /// The dimension of the piece, 1 or 2.
    pub fn dimension(&self) -> usize {
        self.basis.nrows()
    }
}

fn check(n: usize) -> Result<()> {
    if n < 3 {
        return value_err("Dₙ is used here for n ≥ 3.");
    }
    Ok(())
}

/// Dₙ on `copies` stacked copies of ℝⁿ, as I ⊗ g.
pub fn dihedral_on_copies(n: usize, copies: usize) -> Result<Group> {
    check(n)?;
    let eye = mat::eye(copies);
    let space = if copies == 1 { format!("ℝ^{n}") } else { format!("ℝ^{n} ⊗ ℝ^{copies}") };
    let generators = vec![eye.kronecker(&cyclic_shift_matrix(n)), eye.kronecker(&reversal_matrix(n))];
    Ok(Arc::new(FiniteMatrixGroup::new(format!("D{n} on {space}"), generators)?))
}
/// Dₙ on ℝⁿ. Commutant: symmetric circulants, dimension ⌊n/2⌋ + 1.
pub fn dihedral(n: usize) -> Result<Group> {
    dihedral_on_copies(n, 1)
}
/// Dₙ on the phasor space ℝ²ⁿ without J: dimension 4(⌊n/2⌋ + 1), not commutative.
pub fn dihedral_phase_shift(n: usize) -> Result<Group> {
    dihedral_on_copies(n, 2)
}
/// Dₙ × U(1)_J: balanced reciprocal circuits, dimension 2(⌊n/2⌋ + 1).
pub fn dihedral_phase_shift_with_quarter_turn(n: usize) -> Result<Group> {
    Ok(Arc::new(ProductGroup::new(dihedral_phase_shift(n)?, quarter_turn(n)?, Some(format!("D{n} × U(1)_J on ℝ^{}", 2 * n)))?))
}

/// The symmetry of c stacked n-phase circuits on ℂⁿ ⊗ ℂᶜ, index (Re | Im)·cn + circuit·n + phase.
///
/// Without reversal: ℤₙ × U(1)_J (untransposed circuits). `include_circuit_swaps` adds all permutations of identical
/// circuits.
pub fn dihedral_on_circuits(n: usize, circuits: usize, include_reversal: bool, include_circuit_swaps: bool) -> Result<Group> {
    check(n)?;
    if circuits < 1 {
        return value_err("At least one circuit is required.");
    }
    let copies = mat::eye(2 * circuits);
    let mut generators = vec![copies.kronecker(&cyclic_shift_matrix(n))];
    if include_reversal {
        generators.push(copies.kronecker(&reversal_matrix(n)));
    }
    let swaps = include_circuit_swaps && circuits > 1;
    if swaps {
        let on_circuits = |m: &Mat| mat::eye(2).kronecker(m).kronecker(&mat::eye(n));
        let mut transposition = mat::eye(circuits);
        transposition.swap_rows(0, 1);
        generators.push(on_circuits(&transposition));
        if circuits > 2 {
            generators.push(on_circuits(&cyclic_shift_matrix(circuits)));
        }
    }
    let name = format!("{}{n}{}", if include_reversal { "D" } else { "ℤ" }, if swaps { format!(" × S{circuits}") } else { String::new() });
    let finite = FiniteMatrixGroup::new(format!("{name} on {circuits} circuits"), generators)?;
    Ok(Arc::new(ProductGroup::new(Arc::new(finite), quarter_turn(circuits * n)?, Some(format!("{name} × U(1)_J on ℂ^{n} ⊗ ℂ^{circuits}")))?))
}

/// The pieces of ℝⁿ (rows of the Clarke matrix): zero sequence, planes (k, n−k), alternating sequence (even n).
pub fn dihedral_pieces(n: usize) -> Result<Vec<DihedralPiece>> {
    let clarke = ClarkeTransform::new(n)?;
    let rows = |start, end| mat::row_range(clarke.matrix(), start, end);
    let mut pieces = vec![DihedralPiece { label: "zero sequence".into(), basis: rows(0, 1) }];
    for k in 1..=(n - 1) / 2 {
        pieces.push(DihedralPiece { label: format!("plane of sequences ({k}, {})", n - k), basis: rows(2 * k - 1, 2 * k + 1) });
    }
    if n % 2 == 0 {
        pieces.push(DihedralPiece { label: "alternating sequence".into(), basis: rows(n - 1, n) });
    }
    Ok(pieces)
}
/// Dₙ on c copies of ℝⁿ: every piece is of real type with multiplicity c.
pub fn dihedral_decomposition(n: usize, copies: usize) -> Result<Vec<IsotypicComponent>> {
    Ok(dihedral_pieces(n)?.into_iter().map(|p| IsotypicComponent::new(p.label.clone(), IrreducibleType::Real, p.dimension(), copies)).collect())
}
/// Dₙ × U(1)_J on c circuits: every piece is one complex-type block of multiplicity c.
pub fn dihedral_circuit_decomposition(n: usize, circuits: usize) -> Result<Vec<IsotypicComponent>> {
    Ok(dihedral_pieces(n)?.into_iter().map(|p| IsotypicComponent::new(p.label.clone(), IrreducibleType::Complex, 2 * p.dimension(), circuits)).collect())
}
/// The c × c real matrix M_ρ of every piece of an equivariant operator A = Σ M_ρ ⊗ Π_ρ.
pub fn transfer_blocks(a: &Mat, n: usize, copies: usize) -> Result<Vec<Mat>> {
    if a.shape() != (n * copies, n * copies) {
        return value_err(format!("The operator must have size {0} × {0}.", n * copies));
    }
    let first_vector = |p: &DihedralPiece| mat::eye(copies).kronecker(&mat::row_range(&p.basis, 0, 1));
    Ok(dihedral_pieces(n)?.iter().map(first_vector).map(|v| &v * a * v.transpose()).collect())
}
/// A = Σ M_ρ ⊗ Π_ρ, the inverse of [`transfer_blocks`].
pub fn from_transfer_blocks(blocks: &[Mat], n: usize) -> Result<Mat> {
    let pieces = dihedral_pieces(n)?;
    if blocks.len() != pieces.len() {
        return value_err("One block per piece is required.");
    }
    let size = n * blocks[0].nrows();
    if blocks.iter().any(|b| b.shape() != blocks[0].shape() || !b.is_square()) {
        return value_err("The blocks must be square and of the same size.");
    }
    Ok(blocks.iter().zip(&pieces).fold(mat::zeros(size, size), |sum, (b, p)| sum + b.kronecker(&p.projector())))
}
