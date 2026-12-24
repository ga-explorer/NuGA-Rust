//! Number and accuracy of the reflections of a similitude that is built from an isometry matrix.
//!
//! The smallest number is `rank(A - I)` for a non-degenerate metric (Scherk's theorem), two more if the span of the normals
//! is totally isotropic, and one more for each dimension of `im(A - I)` in the radical. `test_reflection_count.py` of NuGApy
//! and `ReflectionCountTests` of NuGA.NET check the same cases.
use nuga::rng::Rng;
use nuga::{mat, Mat, Space, Vector};

fn signature_metric(p: usize, q: usize, r: usize) -> Mat {
    Mat::from_diagonal(&Vector::from_fn(p + q + r, |i, _| if i < p { 1.0 } else if i < p + q { -1.0 } else { 0.0 }))
}

fn canonical(p: usize, q: usize, r: usize) -> Space {
    Space::canonical(signature_metric(p, q, r).diagonal().as_slice()).unwrap()
}

fn reflection(normal: &Vector, metric: &Mat) -> Mat {
    let covector = metric * normal;
    mat::eye(normal.len()) - normal * covector.transpose() * (2.0 / covector.dot(normal))
}

fn random_reflection_product(rng: &mut Rng, metric: &Mat, count: usize) -> Mat {
    let n = metric.nrows();
    let mut product = mat::eye(n);
    let mut remaining = count;
    while remaining > 0 {
        let normal = Vector::from_fn(n, |_, _| rng.standard_normal());
        let covector = metric * &normal;
        if covector.dot(&normal).abs() < 0.25 * normal.norm() * covector.norm() {
            continue;
        }
        product *= reflection(&normal, metric);
        remaining -= 1;
    }
    product
}

/// The similitude has `count` reflections and reproduces the matrix up to its condition number.
fn check(space: &Space, isometry: &Mat, count: usize, limit: f64) {
    let similitude = space.similitude_from_isometry_matrix(isometry, 1.0).unwrap();
    let norm = mat::norm2(isometry).max(1.0);
    let error = (similitude.get_isometry_matrix() - isometry).norm();
    assert_eq!(similitude.reflection_vectors_matrix().ncols(), count, "{isometry}");
    assert!(error <= limit * f64::EPSILON * isometry.nrows() as f64 * norm * norm, "error {error:e} for {isometry}");
}

fn count_of(space: &Space, isometry: &Mat) -> usize {
    space.similitude_from_isometry_matrix(isometry, 1.0).unwrap().reflection_vectors_matrix().ncols()
}

#[test]
fn products_of_reflections_are_recovered_with_the_same_count() {
    let mut rng = Rng::new(11);
    for (p, q) in [(3, 0), (0, 4), (6, 0), (1, 1), (2, 1), (4, 1), (2, 2), (3, 3), (5, 2)] {
        let (space, metric, n) = (canonical(p, q, 0), signature_metric(p, q, 0), p + q);
        for count in 0..=n {
            for _ in 0..5 {
                check(&space, &random_reflection_product(&mut rng, &metric, count), count, 200.0);
            }
        }
        // More than n reflections are reduced to at most n, with the same parity.
        check(&space, &random_reflection_product(&mut rng, &metric, n + 1), n - 1, 2000.0);
        check(&space, &random_reflection_product(&mut rng, &metric, n + 4), n, 2000.0);
    }
}

#[test]
fn degenerate_metrics_need_at_most_n_reflections() {
    let mut rng = Rng::new(12);
    for (p, q, r) in [(2, 0, 1), (3, 0, 1), (1, 1, 1), (2, 1, 1), (2, 0, 2), (3, 1, 2)] {
        let (space, metric, n) = (canonical(p, q, r), signature_metric(p, q, r), p + q + r);
        for count in 0..n + 3 {
            for _ in 0..5 {
                let isometry = random_reflection_product(&mut rng, &metric, count);
                let actual = count_of(&space, &isometry);
                assert!(actual <= n.min(count) && actual % 2 == count % 2);
                check(&space, &isometry, actual, 2000.0);
            }
        }
    }
}

#[test]
fn every_space_kind_gives_the_smallest_count() {
    let mut rng = Rng::new(13);
    let frame = Mat::from_fn(5, 5, |_, _| rng.standard_normal()) + mat::eye(5) * 3.0;
    let sylvester_metric = frame.transpose() * signature_metric(3, 2, 0) * &frame;
    let spaces = [
        Space::grassmann(5).unwrap(),
        Space::euclidean(5).unwrap(),
        canonical(3, 2, 0),
        Space::witt(3, 2).unwrap(),
        Space::witt(4, 1).unwrap(),
        Space::sylvester_from_metric(&sylvester_metric).unwrap(),
    ];
    for space in &spaces {
        for count in 0..=5 {
            let isometry = random_reflection_product(&mut rng, &space.metric_matrix(), count);
            check(space, &isometry, count, 2000.0);
        }
    }
}

#[test]
fn motors_of_projective_geometric_algebra() {
    let space = canonical(3, 0, 1);
    let mut translation = mat::eye(4);
    (translation[(3, 0)], translation[(3, 1)], translation[(3, 2)]) = (0.5, -2.0, 1.0);
    check(&space, &translation, 2, 200.0);
    for angle in [1.0f64, 1e-4, 1e-8, 1e-12] {
        // A translation in the plane of the rotation only moves the axis. A translation along the axis gives a screw.
        let mut motor = mat::eye(4);
        (motor[(0, 0)], motor[(1, 1)]) = (angle.cos(), angle.cos());
        (motor[(1, 0)], motor[(0, 1)]) = (angle.sin(), -angle.sin());
        (motor[(3, 0)], motor[(3, 1)]) = (0.3, -1.0);
        check(&space, &motor, 2, 200.0);
        motor[(3, 2)] = 2.0;
        check(&space, &motor, 4, 200.0);
    }
}

#[test]
fn boosts_keep_their_accuracy() {
    let mut rng = Rng::new(14);
    let space = canonical(4, 1, 0);
    for rapidity in [1e-8f64, 1.0, 10.0] {
        let mut boost = mat::eye(5);
        (boost[(0, 0)], boost[(4, 4)]) = (rapidity.cosh(), rapidity.cosh());
        (boost[(0, 4)], boost[(4, 0)]) = (rapidity.sinh(), rapidity.sinh());
        check(&space, &boost, 2, 200.0);
        for _ in 0..10 {
            let mut rotation = mat::eye(5);
            rotation.view_mut((0, 0), (4, 4)).copy_from(&mat::qr(&Mat::from_fn(4, 4, |_, _| rng.standard_normal())).0);
            let isometry = &boost * rotation;
            let count = count_of(&space, &isometry);
            assert!(count <= 5);
            check(&space, &isometry, count, 200.0);
        }
    }
}

#[test]
fn two_more_reflections_for_an_isotropic_image() {
    // exp(u ∧ v) with orthogonal null vectors u and v: rank(A - I) = 2, but every vector of the image is null.
    let u = Vector::from_vec(vec![1.0, 0.0, 1.0, 0.0]);
    let v = Vector::from_vec(vec![0.0, 1.0, 0.0, 1.0]);
    let generator = (&u * v.transpose() - &v * u.transpose()) * signature_metric(2, 2, 0);
    check(&canonical(2, 2, 0), &(mat::eye(4) + generator * 0.7), 4, 200.0);
}

#[test]
fn null_translation_in_three_dimensions_needs_four_reflections() {
    // The only isometries that need more than n reflections.
    let mut translation = mat::eye(3);
    (translation[(2, 0)], translation[(2, 1)]) = (1.0, 1.0);
    check(&canonical(1, 1, 1), &translation, 4, 200.0);
}

#[test]
fn large_orthogonal_matrices() {
    let mut rng = Rng::new(15);
    for n in [30, 100] {
        let q = mat::qr(&Mat::from_fn(n, n, |_, _| rng.standard_normal())).0;
        let is_improper = mat::det(&q) < 0.0;
        check(&Space::euclidean(n).unwrap(), &q, if is_improper == (n % 2 == 1) { n } else { n - 1 }, 1.0);
    }
}

#[test]
fn matrices_without_a_factorisation_are_rejected() {
    let scaling = Mat::from_diagonal(&Vector::from_vec(vec![1.0, 1.0, 2.0]));
    assert!(canonical(2, 0, 1).similitude_from_isometry_matrix(&scaling, 1.0).is_err());

    // The rounding errors of this matrix are larger than its small eigenvalue, so no factorisation can reproduce it.
    let metric = signature_metric(2, 1, 0);
    let normal = |a, b| Vector::from_vec(vec![a, b, 1.0 - 1e-9]);
    let product = reflection(&normal(1.0, 0.0), &metric) * reflection(&normal(0.6, 0.8), &metric);
    assert!(canonical(2, 1, 0).similitude_from_isometry_matrix(&product, 1.0).is_err());
}

#[test]
fn accurate_svd_reconstructs_the_matrix() {
    let mut rng = Rng::new(16);
    for n in 1..8 {
        for trial in 0..300 {
            // Every third matrix is singular.
            let mut a = Mat::from_fn(n, n, |_, _| rng.standard_normal());
            if trial % 3 == 0 {
                a.column_mut(0).fill(0.0);
            }
            let svd = mat::svd_accurate(&a);
            let rebuilt = &svd.u * Mat::from_diagonal(&Vector::from_vec(svd.s.clone())) * &svd.vt;
            assert!((rebuilt - &a).norm() <= 50.0 * f64::EPSILON * a.norm());
            assert!((&svd.vt * svd.vt.transpose() - mat::eye(n)).norm() <= 100.0 * f64::EPSILON);
            assert!(svd.s.windows(2).all(|s| s[0] >= s[1]));
        }
    }
}
