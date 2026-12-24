//! Basis blades and the sign rules of their products (port of `algebra/basis.py`).
//!
//! A basis blade `e_{i1} ∧ ... ∧ e_{ik}` with `i1 < ... < ik` is identified by the integer whose bits `i1, ..., ik` are
//! set. Python integers have no size limit; here a blade is a [`u128`], so basis indices go up to 127.
//!
//! All products are defined from the geometric product of basis blades A and B, by keeping one grade of the result:
//!
//! | product | meaning | kept when |
//! |---|---|---|
//! | `Gp` | geometric product | always |
//! | `Op` | outer product | A and B share no basis vector |
//! | `Lcp` | left contraction | A is a subset of B |
//! | `Rcp` | right contraction | B is a subset of A |
//! | `Sp` | scalar product | A = B |
//! | `Fdp` | fat-dot product | A ⊆ B or B ⊆ A |
//! | `Hip` | Hestenes inner product | the same, and neither is a scalar |
use crate::error::{NugaError, Result};

/// A basis blade as a bit mask of its basis vectors.
pub type Blade = u128;

/// The number of basis vectors that a [`Blade`] can hold.
pub const MAX_BASIS_VECTORS: usize = Blade::BITS as usize;

/// The products of multivectors.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Product {
    Gp,
    Op,
    Lcp,
    Rcp,
    Sp,
    Fdp,
    Hip,
}

impl Product {
    /// From the short Python name: `"gp"`, `"op"`, `"lcp"`, `"rcp"`, `"sp"`, `"fdp"` or `"hip"`.
    pub fn from_name(name: &str) -> Result<Product> {
        Ok(match name {
            "gp" => Product::Gp,
            "op" => Product::Op,
            "lcp" => Product::Lcp,
            "rcp" => Product::Rcp,
            "sp" => Product::Sp,
            "fdp" => Product::Fdp,
            "hip" => Product::Hip,
            _ => return Err(NugaError::Value(format!("unknown product '{name}'"))),
        })
    }
}

/// The number of basis vectors of a blade.
pub fn grade_of(blade: Blade) -> usize {
    blade.count_ones() as usize
}

/// The basis vector indices of a blade, in ascending order.
pub fn iterate_indices(mut blade: Blade) -> impl Iterator<Item = usize> {
    std::iter::from_fn(move || {
        if blade == 0 {
            return None;
        }
        let i = blade.trailing_zeros() as usize;
        blade &= blade - 1;
        Some(i)
    })
}

/// The basis vector indices of a blade, ascending.
pub fn indices_of(blade: Blade) -> Vec<usize> {
    iterate_indices(blade).collect()
}

/// The basis vectors of a blade above index `i`.
pub(crate) fn above(blade: Blade, i: usize) -> Blade {
    blade.checked_shr(i as u32 + 1).unwrap_or(0)
}

/// `(sign, blade)` of the wedge of basis vectors in the given order; sign 0 for a repeated index.
pub fn blade_of(indices: &[usize]) -> Result<(i32, Blade)> {
    let (mut blade, mut sign): (Blade, i32) = (0, 1);
    for &i in indices {
        if i >= MAX_BASIS_VECTORS {
            return Err(NugaError::Index(format!("basis index {i} is above the limit {}", MAX_BASIS_VECTORS - 1)));
        }
        let bit = 1 << i;
        if blade & bit != 0 {
            return Ok((0, 0));
        }
        if grade_of(above(blade, i)) % 2 == 1 {
            sign = -sign;
        }
        blade |= bit;
    }
    Ok((sign, blade))
}

/// `a>>1 ^ a>>2 ^ ...`. Sorting the indices of `e_A e_B` takes an odd number of swaps exactly when this mask and B share
/// an odd number of bits.
pub fn swap_parity_mask(a: Blade) -> Blade {
    let mut s = a >> 1;
    let mut shift = 1;
    while shift < Blade::BITS {
        s ^= s >> shift;
        shift <<= 1;
    }
    s
}

/// Sign of `e_A e_B = ± e_{A Δ B}` when all basis vectors square to +1.
pub fn euclidean_gp_sign(a: Blade, b: Blade) -> i32 {
    if grade_of(swap_parity_mask(a) & b) % 2 == 1 { -1 } else { 1 }
}

/// Sign of the wedge of two blades, 0 if they share a basis vector.
pub fn op_sign(a: Blade, b: Blade) -> i32 {
    if a & b != 0 { 0 } else { euclidean_gp_sign(a, b) }
}

/// `(-1)^(k(k-1)/2)`.
pub fn reverse_sign(grade: usize) -> f64 {
    if grade & 2 != 0 { -1.0 } else { 1.0 }
}

/// `(-1)^k`.
pub fn grade_involution_sign(grade: usize) -> f64 {
    if grade & 1 != 0 { -1.0 } else { 1.0 }
}

/// `(-1)^(k(k+1)/2)`.
pub fn clifford_conjugate_sign(grade: usize) -> f64 {
    if (grade + 1) & 2 != 0 { -1.0 } else { 1.0 }
}

/// Grade that a product keeps for operands of grades r and s, or `None` if the product is zero. Not for `Gp`.
pub(crate) fn product_grade(kind: Product, r: usize, s: usize) -> Option<usize> {
    match kind {
        Product::Gp => None,
        Product::Op => Some(r + s),
        Product::Lcp => s.checked_sub(r),
        Product::Rcp => r.checked_sub(s),
        Product::Sp => (r == s).then_some(0),
        Product::Fdp => Some(r.abs_diff(s)),
        Product::Hip => (r > 0 && s > 0).then(|| r.abs_diff(s)),
    }
}

/// `e013`; with an index above 9, `e(1,12)`.
pub fn blade_name(blade: Blade) -> String {
    let idx = indices_of(blade);
    let separator = if idx.last().is_some_and(|&i| i > 9) { "," } else { "" };
    let text = idx.iter().map(|i| i.to_string()).collect::<Vec<_>>().join(separator);
    if separator.is_empty() { format!("e{text}") } else { format!("e({text})") }
}
