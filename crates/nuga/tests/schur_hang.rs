//! Regression test for the real_schur() hang: a rotation in R^6 whose fixed subspace is the
//! identity plus rounding noise used to spin forever in nalgebra's QR iteration because
//! real_schur() passed max_niter = 0 (no limit). The decomposition must now terminate.
use nuga::kernels::linalg;
use nuga::kernels::schur;
use nuga::mat::Mat;

/// Isometry matrix of the original failing rotation (Space.rotation(plane, 0.4989…) in R^6,
/// two coordinates of the plane are zero, so the fixed subspace has dimension 4).
const ORIGINAL: [[f64; 6]; 6] = [
    [0.88471539604281446, -0.43626720166641203, 0.0, 0.0, 0.10541491106190699, -0.12584630817300302],
    [0.42120962074139195, 0.89600858173657949, 0.0, 0.0, 0.13729976465101534, -0.029997524499063507],
    [0.0, 0.0, 1.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, 0.0, 1.0, 0.0, 0.0],
    [-0.15842411121741642, -0.077069440950934875, 0.0, 0.0, 0.98410764633439518, -0.022231569505077285],
    [0.12150277521386264, -0.029997524499063507, 0.0, 0.0, 0.039605701341638905, 0.99134686793296245],
];

const EXPECTED_ANGLE: f64 = 0.4989421187575093;

fn original() -> Mat {
    Mat::from_row_slice(6, 6, &ORIGINAL.iter().flat_map(|r| r.iter().copied()).collect::<Vec<_>>())
}

#[test]
fn schur_terminates_on_stalled_rotation() {
    let a = original();
    // Before the fix this call never returned (90+ s, no error); it must now answer quickly.
    let (t, q) = schur::real_schur(&a).unwrap();
    let rec = &q * &t * q.transpose();
    assert!(nuga::mat::fro(&(rec - &a)) < 1e-13, "reconstruction failed");
}

#[test]
fn log_of_orthogonal_recovers_the_angle() {
    let a = original();
    let log = linalg::log_of_orthogonal(&a).unwrap();
    // The bivector logarithm of a one-plane rotation has one nonzero singular value pair:
    // the angle (each invariant plane contributes two equal singular values ±theta).
    let sv = nuga::mat::singular_values(&log);
    assert!(
        (sv[0] - EXPECTED_ANGLE).abs() < 1e-9,
        "primary singular value {} vs angle {EXPECTED_ANGLE}",
        sv[0]
    );
    assert!(sv[1] < 1e-9 + EXPECTED_ANGLE, "the pair is (theta, theta)");
    assert!(sv[2] < 1e-9, "the rest of the spectrum must be ~0, got {}", sv[2]);
}

#[test]
fn schur_ladder_never_errors_on_random_matrices() {
    // Random dense matrices converge on the first rung; the ladder must not reject them.
    let mut rng = nuga::rng::Rng::new(11);
    for n in 2..12 {
        for _ in 0..20 {
            let a = Mat::from_fn(n, n, |_, _| 0.0).map(|_| rng.standard_normal());
            let (t, q) = schur::real_schur(&a).unwrap();
            let rec = &q * &t * q.transpose();
            assert!(nuga::mat::fro(&(rec - &a)) < 1e-12 * nuga::mat::fro(&a).max(1.0), "n={n}");
        }
    }
}

/// The double-shift iteration makes no progress for cyclic permutations. Their eigenvalues are the roots of unity.
#[test]
fn cyclic_permutations_have_a_schur_form() {
    for n in 2..=9 {
        for step in 1..n {
            let a = Mat::from_fn(n, n, |i, j| if (i + step) % n == j { 1.0 } else { 0.0 });
            let (t, q) = schur::real_schur(&a).unwrap();
            assert!((&q * t * q.transpose() - &a).norm() < 1e-13 * n as f64, "{n} {step}");
            assert!((q.transpose() * &q - Mat::identity(n, n)).norm() < 1e-13 * n as f64, "{n} {step}");
        }
    }
}
