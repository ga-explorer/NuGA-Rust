//! Kalman filters for vectors, versors, subspaces and round objects (port of `nuga/filtering`).
pub mod consistency;
pub(crate) mod covariance;
pub mod covariance_symmetry;
pub mod ellipse;
pub mod extended_poses;
pub mod gaussian;
pub mod kalman_filter;
pub mod linear;
pub mod motors;
pub mod noise_estimation;
pub mod polyphase;
pub mod pose_symmetry;
pub mod riccati;
pub mod robust;
pub mod rotating_frame;
pub mod spectral;
pub mod states;
pub mod subspace_states;
pub mod symmetric;
pub mod tracking;
pub mod update_geometry;
pub mod versor_states;

pub use consistency::{check_consistency, chi_squared_quantile, simulate, ConsistencyResult, SimulationResult};
pub use covariance::{Covariance, IntoCovariance};
pub use covariance_symmetry::{
    average_covariance, averaged_filter_report, circularity_coefficients, estimate_symmetric_covariance, symmetry_shares, symmetry_test, symmetry_test_with, AveragedFilterReport,
    SymmetryTest,
};
pub use ellipse::UncertainEllipse;
pub use extended_poses::{ExtendedPoseMeasurements, ExtendedPoseStates, HasExtendedPose, InertialFilter, InertialStates, PoseParts};
pub use gaussian::{Gaussian, LinearPart, SamplePoints};
pub use kalman_filter::{KalmanFilter, StateMeasurement, UpdateMode};
pub use linear::{LinearKalmanFilter, UpdateResult};
pub use motors::{CameraMatrix, Frame, MotorMeasurements};
pub use noise_estimation::{fit_noise, fit_noise_with, LikelihoodFilter, MappedNoise, NoiseEstimate, NoiseFit, NoiseLearner, NoiseStructure};
pub use polyphase::{PolyphaseComponent, PolyphaseEstimate, PolyphaseModel, PolyphaseTracker};
pub use pose_symmetry::{marker_symmetries, PoseSymmetry};
pub use riccati::{covariance_blade, covariance_distance, covariance_of_blade, observability, reachability, FilterStep, ObservabilityResult, SteadyState};
pub use robust::{OutlierRule, RobustLoss};
pub use rotating_frame::{complex_structure, frame_rotation, mirror_parts, RotatingFrameFilter};
pub use spectral::{state_space_spectrum, wiener_filter, SteadyResponse, WienerFilter};
pub use states::{ErrorSide, Numbers, StateSpace, VectorStates};
pub use subspace_states::{SubspaceMotionStates, SubspaceStates};
pub use symmetric::{invariant_subspaces, symmetric_steady_state, ModeSteadyState, SymmetricKalmanFilter, SymmetricSteadyState};
pub use tracking::{HasSubspace, Round, RoundMeasurements, RoundStates, RoundTangent, SubspaceMeasurements};
pub use update_geometry::UpdateGeometry;
pub use versor_states::{MotorStates, VersorGroup, VersorStates};
