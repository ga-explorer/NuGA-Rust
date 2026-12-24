//! SU(2) symmetry of dual-polarization signals: polarization-independent operators are quaternions (Theorem 13; port of
//! `nuga/symmetry/dual_polarization.py`).
//!
//! A Jones vector (Ex, Ey) is realified as (Re Ex, Re Ey, Im Ex, Im Ey). The commutant of SU(2) is spanned by I, the
//! common phase rotation i, the antilinear map 𝐣: (Ex, Ey) ↦ (−Ēy, Ēx) and 𝐤 = i𝐣. On m modes it is M_m(ℍ).
use super::commutant::{IrreducibleType, IsotypicComponent};
use super::groups::{quarter_turn, quarter_turn_matrix, FiniteMatrixGroup, Group, ProductGroup, SymmetryGroup};
use super::kernels::{frobenius_inner, realify, real_part, CMat, Complex, I, ONE, ZERO};
use super::operators::hilbert_matrix;
use crate::error::{value_err, Result};
use crate::mat::{self, Mat};
use crate::rng::Rng;
use std::sync::Arc;

/// The Pauli matrices σx, σy, σz.
pub fn pauli() -> [CMat; 3] {
    [CMat::from_row_slice(2, 2, &[ZERO, ONE, ONE, ZERO]), CMat::from_row_slice(2, 2, &[ZERO, -I, I, ZERO]), CMat::from_row_slice(2, 2, &[ONE, ZERO, ZERO, -ONE])]
}

/// The matrices of 1, i, 𝐣 and 𝐤 on ℝ⁴.
pub fn quaternion_basis() -> [Mat; 4] {
    let i = quarter_turn_matrix(2);
    #[rustfmt::skip]
    let j = Mat::from_row_slice(4, 4, &[
        0.0, -1.0, 0.0, 0.0,
        1.0, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0, 1.0,
        0.0, 0.0, -1.0, 0.0,
    ]);
    let k = &i * &j;
    [mat::eye(4), i, j, k]
}

/// The realification of I_m ⊗ g: the 2 × 2 complex matrix g on every mode.
pub fn on_modes(g: &CMat, modes: usize) -> Mat {
    realify(&CMat::identity(modes, modes).kronecker(g))
}

fn space_name(modes: usize) -> String {
    if modes == 1 { "ℝ⁴".into() } else { format!("ℝ⁴ ⊗ ℝ^{modes}") }
}

/// Q₈ = ⟨iσx, iσy⟩ on m modes.
pub fn quaternion_group(modes: usize) -> Result<FiniteMatrixGroup> {
    let generators = pauli()[..2].iter().map(|s| on_modes(&(s * I), modes)).collect();
    FiniteMatrixGroup::new(format!("Q8 on {}", space_name(modes)), generators)
}

/// SU(2) on m Jones vectors. Its average is that of the finite subgroup Q₈, which has the same commutant.
#[derive(Debug, Clone)]
pub struct SpecialUnitaryPolarizationGroup {
    name: String,
    modes: usize,
    generators: Vec<Mat>,
    q8: FiniteMatrixGroup,
}
impl SpecialUnitaryPolarizationGroup {
    pub fn new(modes: usize) -> Result<Self> {
        if modes < 1 {
            return value_err("At least one mode is required.");
        }
        let generators = pauli().iter().map(|s| on_modes(&(s * I), modes)).collect();
        Ok(SpecialUnitaryPolarizationGroup { name: format!("SU(2) on {}", space_name(modes)), modes, generators, q8: quaternion_group(modes)? })
    }
}
impl SymmetryGroup for SpecialUnitaryPolarizationGroup {
    fn name(&self) -> &str {
        &self.name
    }
    fn dimension(&self) -> usize {
        4 * self.modes
    }
    fn generators(&self) -> &[Mat] {
        &self.generators
    }
    fn average_of_checked(&self, a: &Mat) -> Mat {
        self.q8.average_of_checked(a)
    }
}

/// SU(2) on m modes; commutant M_m(ℍ), dimension 4m².
pub fn special_unitary(modes: usize) -> Result<Group> {
    Ok(Arc::new(SpecialUnitaryPolarizationGroup::new(modes)?))
}
/// U(2) = SU(2) × U(1) on m modes; commutant M_m(ℂ), dimension 2m².
pub fn unitary(modes: usize) -> Result<Group> {
    Ok(Arc::new(ProductGroup::new(special_unitary(modes)?, quarter_turn(2 * modes)?, Some(format!("U(2) on {}", space_name(modes))))?))
}
/// A Haar-random element of SU(2).
pub fn random_su2(rng: &mut Rng) -> CMat {
    let q: [f64; 4] = std::array::from_fn(|_| rng.standard_normal());
    let norm = q.iter().map(|x| x * x).sum::<f64>().sqrt();
    let [a, b, c, d] = q.map(|x| x / norm);
    CMat::from_row_slice(2, 2, &[Complex::new(a, b), Complex::new(-c, d), Complex::new(c, d), Complex::new(a, -b)])
}
/// The coefficients (a, b, c, d) of the SU(2) average a·I + b·i + c·𝐣 + d·𝐤 of a 4 × 4 operator.
pub fn to_quaternion(a: &Mat) -> Result<[f64; 4]> {
    if a.shape() != (4, 4) {
        return value_err("A 4 × 4 operator is required.");
    }
    Ok(quaternion_basis().map(|e| frobenius_inner(&e, a) / 4.0))
}
/// a·I + b·i + c·𝐣 + d·𝐤.
pub fn from_quaternion(q: [f64; 4]) -> Mat {
    quaternion_basis().iter().zip(q).fold(mat::zeros(4, 4), |sum, (e, x)| sum + e * x)
}
/// The su(2) generators on real two-channel signals, with i realised by the Hilbert transform.
///
/// Together with the time shift their commutant is the set of complex scalar filters (Theorem 13(c)).
pub fn passband_generators(period: usize) -> [Mat; 3] {
    let (h, [x, y, z]) = (hilbert_matrix(period, 1), pauli());
    [h.kronecker(&real_part(&x)), mat::eye(period).kronecker(&real_part(&(y * I))), h.kronecker(&real_part(&z))]
}
/// T + 1 for odd T.
pub fn predicted_time_invariant_class_dimension(period: usize) -> Result<usize> {
    if period % 2 == 0 {
        return value_err("Use an odd period (no Nyquist bin).");
    }
    Ok(period + 1)
}
/// The isotypic decomposition of `modes` copies of the Jones space.
pub fn su2_decomposition(modes: usize) -> Vec<IsotypicComponent> {
    vec![IsotypicComponent::new("Jones space ℂ²", IrreducibleType::Quaternionic, 4, modes)]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::symmetry::commutant::{classify_irreducible, commutant_dimension};
    use crate::symmetry::kernels::{commutator, standard_normal};

    #[test]
    fn quaternion_transfer_objects() {
        let mut rng = Rng::new(1);
        let su2 = special_unitary(1).unwrap();
        assert_eq!(classify_irreducible(&*su2).unwrap(), IrreducibleType::Quaternionic);
        assert_eq!(commutant_dimension(&*special_unitary(2).unwrap(), 1e-10).unwrap(), 16);
        assert_eq!(commutant_dimension(&*unitary(1).unwrap(), 1e-10).unwrap(), 2);
        let a = standard_normal(&mut rng, 4, 4);
        let average = su2.average(&a).unwrap();
        assert!(mat::fro(&(from_quaternion(to_quaternion(&a).unwrap()) - &average)) < 1e-14);
        let g = on_modes(&random_su2(&mut rng), 1);
        assert!(mat::fro(&commutator(&average, &g)) < 1e-14);
        
    }
}
