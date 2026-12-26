//! The ladder of operator classes: less symmetry means a larger class (Table 4 and Corollary 1.3; port of
//! `nuga/symmetry/ladder.py`).
use super::commutant::OperatorClass;
use super::dihedral::{dihedral_on_circuits, dihedral_phase_shift, dihedral_phase_shift_with_quarter_turn};
use super::groups::{self, Group};
use super::operators::rho;
use crate::error::{value_err, Result};
use crate::mat::Mat;
use crate::rng::Rng;

/// One row of the ladder: a symmetry and everything it fixes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SymmetryRung {
    pub symmetry: &'static str,
    pub operator_class: &'static str,
    pub transform: &'static str,
    pub transfer_object: &'static str,
    pub source: &'static str,
}

pub const LADDER_TABLE: [SymmetryRung; 12] = [
    SymmetryRung {
        symmetry: "SO(N), N ≥ 3, with time shifts",
        operator_class: "Scalar filters",
        transform: "Fourier transform",
        transfer_object: "One real-coefficient filter",
        source: "Dalal; Cor. 1.1",
    },
    SymmetryRung {
        symmetry: "SO(2)ᴹ (TOPs torus) + shifts",
        operator_class: "Per-plane complex filters",
        transform: "Per-plane FT",
        transfer_object: "M complex responses",
        source: "Dalal TOPs; Cor. 1.2",
    },
    SymmetryRung {
        symmetry: "SU(2) on dual-polarization ℝ⁴ + shifts",
        operator_class: "Quaternion filters; time-invariant part complex scalar",
        transform: "FT per polarization pair",
        transfer_object: "One quaternion per frequency",
        source: "Thm 13",
    },
    SymmetryRung {
        symmetry: "Dₙ × U(1)_J (one frequency)",
        operator_class: "Balanced reciprocal circuits",
        transform: "Generalized Clarke Cₙ",
        transfer_object: "⌊n/2⌋+1 complex gains, λₖ = λₙ₋ₖ",
        source: "Thm 12",
    },
    SymmetryRung {
        symmetry: "Dₙ × U(1)_J on c circuits",
        operator_class: "Coupled reciprocal circuits",
        transform: "Cₙ per circuit",
        transfer_object: "c × c complex matrix per piece",
        source: "Thm 12, Prop. 12.1",
    },
    SymmetryRung {
        symmetry: "ℤₙ × U(1)_J (one frequency)",
        operator_class: "Balanced circuits",
        transform: "DFT over phases (Thm 8 sparse form)",
        transfer_object: "n complex sequence gains",
        source: "Cor. 1.3",
    },
    SymmetryRung {
        symmetry: "ℤₙ only (one frequency)",
        operator_class: "Balanced, widely linear",
        transform: "Modal projectors + J-split",
        transfer_object: "Complex gains + conjugate k → −k blocks",
        source: "Montoya–Eid; Cor. 1.3, Thm 2",
    },
    SymmetryRung {
        symmetry: "ℤₙ × ℤ_T (periodic)",
        operator_class: "Balanced LTI periodic systems",
        transform: "2-D DFT",
        transfer_object: "Surface H(k, m)",
        source: "Thm 3; Thm 4",
    },
    SymmetryRung {
        symmetry: "ℤₙ × twisted shifts at ω₀",
        operator_class: "Balanced rotating-frame systems",
        transform: "2-D DFT + mirror pairing",
        transfer_object: "2 × 2 widely linear blocks on (ω, 2ω₀ − ω)",
        source: "Thm 5; passivity Thm 20",
    },
    SymmetryRung {
        symmetry: "ℤ_T₀ (period-T₀ shifts only)",
        operator_class: "LPTV systems",
        transform: "Harmonic transfer function",
        transfer_object: "Matrix of sidebands",
        source: "literature",
    },
    SymmetryRung {
        symmetry: "None (time shifts only)",
        operator_class: "All LTI multichannel systems",
        transform: "FT + polarization split",
        transfer_object: "Full matrix Ĥ(ω)",
        source: "Thm 3; Thm 6",
    },
    SymmetryRung {
        symmetry: "off the ladder",
        operator_class: "Steered (rotor) convolutions: nonlinear",
        transform: "none",
        transfer_object: "Linear part h₁ (Haar projection) + nonlinear part",
        source: "Thms 16–18",
    },
];

/// A computable rung on the phasor space ℝ²ⁿ with the predicted dimension of its class.
#[derive(Debug, Clone)]
pub struct PhasorRung {
    pub name: &'static str,
    pub group: Group,
    pub class_dimension: usize,
}

/// The steps with cyclic shifts, from the real circulant matrices to all complex linear maps:
/// ℤₙ × U(1)_J × ⟨K⟩ (n), ℤₙ × U(1)_J (2n), ℤₙ (4n), U(1)_J (2n²).
pub fn cyclic_rungs(n: usize) -> Result<Vec<PhasorRung>> {
    Ok(vec![
        PhasorRung { name: "real circulants", group: groups::cyclic_phase_shift_with_quarter_turn_and_conjugation(n)?, class_dimension: n },
        PhasorRung { name: "balanced circuits", group: groups::cyclic_phase_shift_with_quarter_turn(n)?, class_dimension: 2 * n },
        PhasorRung { name: "balanced widely linear", group: groups::cyclic_phase_shift(n)?, class_dimension: 4 * n },
        PhasorRung { name: "complex-linear", group: groups::quarter_turn(n)?, class_dimension: 2 * n * n },
    ])
}
/// The cyclic rungs with phase-order reversal added.
pub fn dihedral_rungs(n: usize) -> Result<Vec<PhasorRung>> {
    Ok(vec![
        PhasorRung { name: "balanced reciprocal circuits", group: dihedral_phase_shift_with_quarter_turn(n)?, class_dimension: 2 * (n / 2 + 1) },
        PhasorRung { name: "balanced reciprocal widely linear", group: dihedral_phase_shift(n)?, class_dimension: 4 * (n / 2 + 1) },
    ])
}
/// The ladder of c stacked n-phase circuits; dimensions 8, 16, 24 for n = 3, c = 2.
pub fn circuit_rungs(n: usize, circuits: usize) -> Result<Vec<PhasorRung>> {
    let (pieces, c2) = (n / 2 + 1, 2 * circuits * circuits);
    let mut rungs = vec![];
    if circuits == 2 {
        rungs.push(PhasorRung {
            name: "identical transposed circuits (sum/difference modes)",
            group: dihedral_on_circuits(n, 2, true, true)?,
            class_dimension: 4 * pieces,
        });
    }
    rungs.push(PhasorRung { name: "transposed circuits (coupled reciprocal)", group: dihedral_on_circuits(n, circuits, true, false)?, class_dimension: c2 * pieces });
    rungs.push(PhasorRung { name: "untransposed balanced circuits", group: dihedral_on_circuits(n, circuits, false, false)?, class_dimension: c2 * n });
    Ok(rungs)
}
/// ρ_G of a phasor operator (2n × 2n) for every rung (`None`: [`cyclic_rungs`]).
pub fn classify(a: &Mat, rungs: Option<Vec<PhasorRung>>) -> Result<Vec<(PhasorRung, f64)>> {
    if a.nrows() % 2 == 1 {
        return value_err("A phasor operator acts on ℝ²ⁿ.");
    }
    let rungs = rungs.map_or_else(|| cyclic_rungs(a.nrows() / 2), Ok)?;
    rungs.into_iter().map(|r| rho(a, &*r.group).map(|x| (r, x))).collect()
}

/// A signal model (filters, signals, shifts) given by one choice of symmetry on T × N signals.
///
/// The shifts are the generators of the symmetry and the filters are the operators that commute with it.
#[derive(Debug, Clone)]
pub struct SymmetrySignalModel {
    pub period: usize,
    pub channels: usize,
    pub filters: OperatorClass,
}
impl SymmetrySignalModel {
    pub fn new(symmetry: Group, period: usize, channels: usize) -> Result<Self> {
        if symmetry.dimension() != period * channels {
            return value_err("The symmetry must act on the signal space of dimension T·N.");
        }
        Ok(SymmetrySignalModel { period, channels, filters: OperatorClass::new(symmetry) })
    }
    /// ℤₙ × ℤ_T: balanced periodic polyphase signals. Its Fourier transform is [`super::joint_dft`], and the response of a
    /// filter is [`super::ConvolutionOperator::transfer_surface`].
    pub fn cyclic_periodic(channels: usize, period: usize) -> Result<Self> {
        Self::new(groups::channel_and_time(groups::cyclic_channel_shift(channels)?, period)?, period, channels)
    }
    pub fn symmetry(&self) -> &Group {
        self.filters.symmetry()
    }
    /// True if A commutes with the symmetry.
    pub fn is_filter(&self, a: &Mat, tolerance: f64) -> bool {
        self.filters.contains(a, tolerance)
    }
    /// The best approximation of A among the filters.
    pub fn nearest_filter(&self, a: &Mat) -> Result<Mat> {
        self.symmetry().average(a)
    }
    /// The relative distance of A from the filters.
    pub fn rho(&self, a: &Mat) -> Result<f64> {
        rho(a, &**self.symmetry())
    }
    /// A random operator that commutes with the symmetry.
    pub fn random_filter(&self, rng: &mut Rng) -> Mat {
        self.filters.random(rng)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::symmetry::commutant::{commutant_dimension, project_onto_basis};
    use crate::symmetry::dihedral::{from_transfer_blocks, transfer_blocks};
    use crate::symmetry::kernels::standard_normal;

    #[test]
    fn class_dimensions_match_the_predictions() {
        for n in [3, 4] {
            for rung in cyclic_rungs(n).unwrap().iter().chain(&dihedral_rungs(n).unwrap()) {
                assert_eq!(commutant_dimension(&*rung.group, 1e-10).unwrap(), rung.class_dimension, "{}", rung.name);
            }
        }
        let c = OperatorClass::new(circuit_rungs(3, 2).unwrap().remove(1).group);
        assert_eq!(c.dimension().unwrap(), 16);
    }

    #[test]
    fn averages_are_projections_on_the_commutant() {
        let mut rng = Rng::new(15);
        let model = SymmetrySignalModel::cyclic_periodic(3, 2).unwrap();
        let a = standard_normal(&mut rng, 6, 6);
        let nearest = model.nearest_filter(&a).unwrap();
        assert!((project_onto_basis(&a, model.filters.basis().unwrap()) - &nearest).norm() < 1e-13);
        assert!(model.is_filter(&nearest, 1e-10) && !model.is_filter(&a, 1e-10));
        assert!(model.rho(&model.random_filter(&mut rng)).unwrap() < 1e-14);
        let group = dihedral_phase_shift(5).unwrap();
        let b = OperatorClass::new(group).random(&mut rng);
        assert!((from_transfer_blocks(&transfer_blocks(&b, 5, 2).unwrap(), 5).unwrap() - b).norm() < 1e-13);
        let ranks: Vec<f64> = classify(&a, None).unwrap().into_iter().map(|r| r.1).collect();
        assert!(ranks[0] >= ranks[1] && ranks[1] >= ranks[2]);
    }
}
