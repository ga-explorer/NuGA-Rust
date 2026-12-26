//! Symmetry-indexed operators for vector-valued signals (port of `nuga/symmetry`, C# `SymmetryOperators`).
//!
//! Choose a symmetry group G. The operator class is everything real-linear that commutes with G; the transform is the
//! decomposition of the space into irreducible pieces of G; the transfer object is the operator on each piece; the
//! distance of an operator from the class is measured by group averaging.
//!
//! | module | contents |
//! |---|---|
//! | [`groups`] | finite groups, U(1), SO(N), tori, products; channel and time symmetries |
//! | [`commutant`] | commutants, Theorem 1 and [`OperatorClass`] |
//! | [`modes`] | the pieces of any group with matching bases: [`ModeDecomposition`] |
//! | [`dihedral`] | phase shift plus phase-order reversal, matrix-valued transfer blocks |
//! | [`dual_polarization`] | SU(2) on Jones vectors, quaternion-valued transfer objects |
//! | [`transforms`] | sequence, Clarke, joint and analytic transforms; the DFT as a rotor |
//! | [`operators`] | projections and distances, circulants, convolutions, Hilbert, rotating-frame, coupled circuits |
//! | [`polarization`] | the split of a Fourier coefficient into two circles; polarized harmonic spectrum |
//! | [`time_frequency`] | STFT and analytic signal per channel, instantaneous polarization |
//! | [`steered`] | steered (rotor) convolutions |
//! | [`passivity`] | passivity certificates and unbalance margins |
//! | [`causal`] | passivity of state-space models, and stability margins of loops that are not normal |
//! | [`ladder`] | the ladder of classes and [`SymmetrySignalModel`] |
//!
//! Theorem numbers refer to the paper *Symmetry-Indexed Operator Theory for Vector-Valued Signals* (v6). Signals are
//! T × N matrices, time first, as in [`crate::signals`]; phasor vectors z ∈ ℂⁿ are embedded as (Re z, Im z) ∈ ℝ²ⁿ.
pub mod causal;
pub mod commutant;
pub(crate) mod complex;
pub mod dihedral;
pub mod dual_polarization;
pub mod groups;
pub mod kernels;
pub mod ladder;
pub mod modes;
pub mod operators;
pub mod passivity;
pub mod polarization;
pub mod steered;
pub mod time_frequency;
pub mod transforms;

pub use causal::{CausalPassivity, ModeMargin, ModePassivity, StabilityMargin, StateSpaceModel};
pub use commutant::{basis_commuting_with, classify_irreducible, commutant_basis, commutant_dimension, project_onto_basis, schur_prediction, IrreducibleType, IsotypicComponent, OperatorClass};
pub use groups::{channel_and_time, CircleGroup, FiniteMatrixGroup, Group, PermutationGroup, ProductGroup, RotationGroup, SymmetryGroup, TorusGroup};
pub use kernels::{realify, CMat, CVector, Complex};
pub use ladder::{circuit_rungs, classify, cyclic_rungs, dihedral_rungs, PhasorRung, SymmetrySignalModel, LADDER_TABLE};
pub use modes::{IntoModes, Mode, ModeDecomposition};
pub use operators::{hilbert, nested_residual, project, rho, rho_j, CirculantOperator, ConvolutionOperator, RotatingFrameOperator};
pub use passivity::{certify_passivity, is_passive, BalancedStability, MemorylessPassivity};
pub use polarization::{polarization, polarization_in_plane, PlaneMode, PolarizedHarmonicSpectrum};
pub use steered::SteeredConvolution;
pub use time_frequency::{analytic_signal, ChannelUniformAnalysis};
pub use transforms::{analytic_map, inverse_joint_dft, joint_dft, ClarkeTransform, DftCartanStructure, RealifiedDftRotor, SequenceTransform, SparseSequenceRealization};
