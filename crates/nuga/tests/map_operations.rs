//! Equations, means, distances, observers, time-dependent flows and covariances of linear maps between spaces.
use nuga::estimation::{fit_outermorphism, MapFitData, MapFitOptions, ProjectiveMapFit};
use nuga::filtering::{ExtendedPoseStates, StateSpace, SubspaceStates, VersorGroup};
use nuga::geometry::PGaGeometricSpace;
use nuga::mat;
use nuga::rng::Rng;
use nuga::{Mat, OuterDerivation, Outermorphism, Space, Vector};

fn randn(rng: &mut Rng, m: usize, n: usize) -> Mat {
    Mat::from_fn(m, n, |_, _| rng.standard_normal())
}
fn vector(rng: &mut Rng, n: usize) -> Vector {
    mat::col(&randn(rng, n, 1), 0)
}
#[track_caller]
fn near(a: &Mat, b: &Mat, tolerance: f64) {
    let error = (a - b).norm();
    assert!(error <= tolerance * a.norm().max(b.norm()).max(1e-300), "{error:e}\n{a}{b}");
}
#[track_caller]
fn same(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-10 * a.abs().max(b.abs()).max(1e-3), "{a} {b}");
}
fn positive(rng: &mut Rng, n: usize, least: f64) -> Mat {
    let a = randn(rng, n, n);
    a.transpose() * &a + mat::eye(n) * least
}
fn definite(rng: &mut Rng, n: usize) -> Space {
    Space::sylvester_from_metric(&positive(rng, n, 1.0)).unwrap()
}
fn derivation(rng: &mut Rng, space: &Space, size: f64) -> OuterDerivation {
    OuterDerivation::from_matrix(space, &(randn(rng, space.dimensions(), space.dimensions()) * size)).unwrap()
}
fn turn(d: &OuterDerivation) -> Outermorphism {
    OuterDerivation::from_bivector(&d.skew_bivector().unwrap()).unwrap().exp(1.0).unwrap()
}

#[test]
fn linear_equations() {
    let mut rng = Rng::new(1);
    let e = Space::euclidean(5).unwrap();
    let stretches: Vec<f64> = (0..5).map(|i| 1e-2f64.powi(i)).collect();
    let f = Outermorphism::random_with_singular_values(&mut rng, &e, &stretches, None).unwrap();
    let (y, exact) = (vector(&mut rng, 5), vector(&mut rng, 5));
    let x = f.solve(&y).unwrap();
    // The residual is only a rounding error, although the condition number is 1e8.
    assert!((f.matrix() * &x - &y).amax() <= 100.0 * f64::EPSILON * (f.matrix().abs() * x.abs()).amax());
    assert!((f.solve(&f.map(&exact).unwrap()).unwrap() - &exact).norm() <= 1e-6 * exact.norm());
    let singular = Outermorphism::from_matrix(&e, &(randn(&mut rng, 5, 2) * randn(&mut rng, 2, 5)), None).unwrap();
    assert!(singular.solve(&y).is_err() && f.solve(&vector(&mut rng, 4)).is_err());
    assert!(Outermorphism::random_with_singular_values(&mut rng, &e, &[1.0, -1.0, 1.0, 1.0, 1.0], None).is_err());
    for (m, n, k) in [(6, 3, 3), (3, 6, 3), (5, 5, 3), (4, 4, 4)] {
        let (x, y) = (definite(&mut rng, n), definite(&mut rng, m));
        let f = Outermorphism::from_matrix(&x, &(randn(&mut rng, m, k) * randn(&mut rng, k, n)), Some(&y)).unwrap();
        let b = randn(&mut rng, m, 2);
        near(&f.solve_least_squares(&b).unwrap(), &f.pseudoinverse(None).unwrap().map(&b).unwrap(), 1e-9);
    }
}

#[test]
fn gains_distances_and_orders() {
    let mut rng = Rng::new(2);
    let (x, y) = (definite(&mut rng, 4), definite(&mut rng, 6));
    let f = Outermorphism::random_with_singular_values(&mut rng, &x, &[5.0, 3.0, 2.0, 0.5], Some(&y)).unwrap();
    let svd = f.singular_value_decomposition().unwrap();
    for (k, (gain, condition)) in [(1.0, 1.0), (0.5, 10.0), (1.0, 15.0), (3.0, 10.0), (15.0, 1.0)].into_iter().enumerate() {
        same(svd.smallest_gain(k).unwrap(), gain);
        same(f.condition_number_of_grade(k).unwrap(), condition);
    }
    assert!(svd.smallest_gain(5).is_err() && f.condition_number_of_grade(5).is_err());
    let g = f.adjoint().unwrap();
    assert_eq!(g.singular_value_decomposition().unwrap().smallest_gain(1).unwrap(), 0.0);
    assert!(g.condition_number_of_grade(2).unwrap().is_infinite() && g.distance_to_isometry().unwrap().is_infinite());
    let g = Outermorphism::random_with_singular_values(&mut rng, &x, &[4.0, 2.0, 1.0, 0.25], None).unwrap();
    same(g.distance_to_isometry().unwrap(), 3.0 * 2.0f64.ln());
    same(g.inverse().unwrap().distance_to_isometry().unwrap(), 3.0 * 2.0f64.ln());
    same(g.volume_preserving_part().unwrap().determinant().unwrap().abs(), 1.0);
    let e = Space::euclidean(4).unwrap();
    let shift = Outermorphism::from_matrix(&e, &Mat::from_fn(4, 4, |i, j| if (j + 1) % 4 == i { 1.0 } else { 0.0 }), None).unwrap();
    let change = Outermorphism::from_matrix(&e, &randn(&mut rng, 4, 4), Some(&Space::witt(3, 1).unwrap())).unwrap();
    assert_eq!((shift.get_order(120).unwrap(), shift.get_order(3).unwrap()), (Some(4), None));
    assert!(shift.conjugate_by(&change).unwrap().is_finite_order());
    // The only eigenvalue of a shear is 1, but its order is infinite.
    let shear = Outermorphism::from_matrix(&Space::euclidean(2).unwrap(), &mat::from_row_slice(2, 2, &[1.0, 1.0, 0.0, 1.0]), None).unwrap();
    assert!(!shear.is_finite_order());
}

#[test]
fn means() {
    let mut rng = Rng::new(3);
    let w = [1.0, 2.0, 0.5, 1.5];
    for space in [Space::witt(3, 1).unwrap(), Space::canonical_galilean(4).unwrap(), definite(&mut rng, 4)] {
        for is_versor in [false, true] {
            if is_versor && space.is_degenerate() {
                continue;
            }
            let mut draw = |size: f64| {
                let d = derivation(&mut rng, &space, size);
                if is_versor { Outermorphism::scaling(&space, 1.0 + size, None).unwrap().compose(&turn(&d)).unwrap() } else { d.exp(1.0).unwrap() }
            };
            let (maps, change) = ([(); 4].map(|_| draw(0.1)), draw(0.3));
            let mean = |maps: &[Outermorphism], w: &[f64]| Outermorphism::mean(&maps.iter().collect::<Vec<_>>(), Some(w)).unwrap();
            let m = mean(&maps, &w);
            let logs = maps.iter().zip(w).map(|(f, w)| m.inverse().unwrap().compose(f).unwrap().log().unwrap().matrix() * w);
            assert!(logs.fold(Mat::zeros(4, 4), |a, b| a + b).norm() < 1e-9);
            assert_eq!(m.is_similitude(), is_versor);
            let moved = |left: bool| maps.each_ref().map(|f| if left { change.compose(f) } else { f.compose(&change) }.unwrap());
            near(mean(&moved(true), &w).matrix(), change.compose(&m).unwrap().matrix(), 1e-9);
            near(mean(&moved(false), &w).matrix(), m.compose(&change).unwrap().matrix(), 1e-9);
            near(mean(&[maps[2].clone(), maps[0].clone()], &[1.0, 3.0]).matrix(), maps[0].interpolate(&maps[2], 0.25).unwrap().matrix(), 1e-9);
        }
        let one = Outermorphism::identity(&space, None).unwrap();
        let mirror = Outermorphism::from_matrix(&space, &Mat::from_diagonal(&Vector::from_vec(vec![-1.0, 1.0, 1.0, 1.0])), None).unwrap();
        assert!(Outermorphism::mean(&[&one, &mirror], None).is_err() && Outermorphism::mean(&[&one], Some(&w)).is_err());
        assert!(Outermorphism::mean(&[], None).is_err());
    }
}

#[test]
fn boosts_and_rotations() {
    for (space, time) in [(Space::canonical_from_signature(3, 1, 0, None).unwrap(), 3), (Space::canonical_from_signature(1, 3, 0, None).unwrap(), 0)] {
        let mut rng = Rng::new(4);
        let f = turn(&derivation(&mut rng, &space, 0.4));
        let axis = |k: usize| Vector::from_fn(4, |i, _| if i == k { 1.0 } else { 0.0 });
        let p = f.boost_and_rotation(&(axis(time) * 3.0 + vector(&mut rng, 4) * 0.3)).unwrap();
        let (u, sign, dot) = (&p.observer, space.metric_matrix()[(time, time)], |a: &Vector, b: &Vector| space.inner_product(a, b).unwrap());
        near(p.boost.compose(&p.rotation).unwrap().matrix(), f.matrix(), 1e-10);
        assert!((p.rotation.map(u).unwrap() - u).norm() < 1e-10 && (p.boost.map(u).unwrap() - f.map(u).unwrap()).norm() < 1e-10);
        near(OuterDerivation::from_bivector(&p.bivector).unwrap().exp(1.0).unwrap().matrix(), p.boost.matrix(), 1e-10);
        same(sign * dot(u, &f.map(u).unwrap()), p.rapidity.cosh());
        same(-sign * dot(&p.velocity, &p.velocity), p.rapidity.tanh().powi(2));
        assert_eq!(Outermorphism::identity(&space, None).unwrap().boost_and_rotation(&axis(time)).unwrap().rapidity, 0.0);
        assert!(f.boost_and_rotation(&axis((time + 1) % 4)).is_err());
        assert!(Outermorphism::scaling(&space, -1.0, None).unwrap().boost_and_rotation(&axis(time)).is_err());
    }
}

#[test]
fn time_dependent_flows() {
    let mut rng = Rng::new(5);
    let space = Space::canonical_galilean(3).unwrap();
    let [a, b, c] = [(); 3].map(|_| derivation(&mut rng, &space, 1.0));
    let rate = |t: f64| a.times((2.0 * t).sin())?.add(&b.times(t.cos())?)?.add(&c.times(t * t)?);
    let exact = OuterDerivation::magnus_exp(rate, 0.0, 1.0, 512).unwrap();
    let gap = |f: nuga::Result<Outermorphism>| (f.unwrap().matrix() - exact.matrix()).norm();
    let e = [16, 32, 64].map(|n| gap(OuterDerivation::magnus_exp(rate, 0.0, 1.0, n)));
    assert!(e[0] > 13.0 * e[1] && e[1] > 13.0 * e[2] && e[2] < 1e-4, "{e:?}");
    let samples = [32, 64].map(|n| {
        let times: Vec<f64> = (0..=n).map(|i| i as f64 / n as f64).collect();
        gap(OuterDerivation::magnus_exp_of_samples(&times, &times.iter().map(|t| rate(*t).unwrap()).collect::<Vec<_>>()))
    });
    assert!(samples[0] > 8.0 * samples[1], "{samples:?}");
    near(OuterDerivation::magnus_exp(|_| Ok(a.clone()), 1.0, 3.0, 1).unwrap().matrix(), a.exp(2.0).unwrap().matrix(), 1e-12);
    assert!(OuterDerivation::magnus_exp_of_samples(&[0.0, 0.0], &[a.clone(), b.clone()]).is_err() && OuterDerivation::magnus_exp(rate, 0.0, 1.0, 0).is_err());
}

#[test]
fn derivatives_of_an_inertial_step_with_slopes() {
    let mut rng = Rng::new(6);
    let s = ExtendedPoseStates::new(3).unwrap();
    let (n, h) = (s.dimension(), 1e-6);
    let x = s.change_versor(&(vector(&mut rng, n) * 0.5)).unwrap();
    let (sensor, slopes) = (vector(&mut rng, 6) * 2.0, vector(&mut rng, 6) * 10.0);
    let step = |dx: &Vector, du: &Vector| {
        let u = &sensor + du;
        let (start, u, d) = (s.move_by(&x, dx).unwrap(), u.as_slice(), slopes.as_slice());
        s.inertial_step_with_slopes(&start, (&u[..3], &u[3..]), (&d[..3], &d[3..]), 0.2, &[0.0, 0.0, -9.81]).unwrap()
    };
    let (y, f, g) = step(&Vector::zeros(n), &Vector::zeros(6));
    let unit = |size: usize, k: usize, h: f64| Vector::from_fn(size, |i, _| if i == k { h } else { 0.0 });
    let change = |k: usize, h: f64| if k < n { step(&unit(n, k, h), &Vector::zeros(6)) } else { step(&Vector::zeros(n), &unit(6, k - n, h)) };
    let columns: Vec<Vector> = (0..n + 6).map(|k| {
        (s.difference(&y, &change(k, h).0).unwrap() - s.difference(&y, &change(k, -h).0).unwrap()) / (2.0 * h)
    }).collect();
    near(&mat::hstack(&[&f, &g], n), &mat::column_stack(&columns, n), 1e-7);
}

#[test]
fn covariance_of_the_image_of_a_blade() {
    let mut rng = Rng::new(7);
    let (x, y) = (definite(&mut rng, 4), definite(&mut rng, 3));
    let (a, source, runs) = (randn(&mut rng, 3, 4), randn(&mut rng, 4, 30), 2000);
    let blade = x.subspace(&randn(&mut rng, 4, 2), 1.3, false).unwrap();
    let image = Outermorphism::from_matrix(&x, &a, Some(&y)).unwrap().map(&blade).unwrap();
    let (states, root) = (SubspaceStates::new(&x, 2).unwrap(), randn(&mut rng, 4, 4) * 0.004);
    let options = MapFitOptions { standard_deviation: Some(0.01), ..Default::default() };
    let mut squares = [0.0; 2];
    for _ in 0..runs {
        let fit = fit_outermorphism(&x, &source, &(&a * &source + randn(&mut rng, 3, 30) * 0.01), Some(&y), None, &options).unwrap();
        let seen = states.move_by(&blade, &(&root * vector(&mut rng, 4))).unwrap();
        squares[0] += fit.subspace_covariance(&blade, ()).unwrap().distance(&image).unwrap().powi(2);
        squares[1] += fit.subspace_covariance(&seen, &(&root * root.transpose())).unwrap().distance(&image).unwrap().powi(2);
    }
    // There are two numbers for each plane of the image.
    let means = squares.map(|s| s / (2 * runs) as f64);
    assert!(means.iter().all(|m| (0.9..1.1).contains(m)), "{means:?}");

    let (p, plane) = (PGaGeometricSpace::create(3).unwrap(), PGaGeometricSpace::create(2).unwrap());
    let calibration = mat::from_row_slice(3, 3, &[800.0, 0.0, 320.0, 0.0, 780.0, 240.0, 0.0, 0.0, 1.0]);
    let camera = p.pinhole_camera(&calibration, None, Some(&[0.0, 0.0, 7.0]), None).unwrap();
    let points = randn(&mut rng, 3, 20);
    let seen = camera.map_points(&points).unwrap() + randn(&mut rng, 2, 20) * 0.5;
    let fit = ProjectiveMapFit::new(&p, Some(&plane)).fit(&MapFitData::from_points(&points, &seen)).unwrap();
    let line = |x: &Mat| {
        let lifted = mat::vstack(&[&x.columns(0, 2).into_owned(), &Mat::from_element(1, 2, 1.0)], 2);
        Space::euclidean(x.nrows() + 1).unwrap().subspace(&lifted, 1.0, false).unwrap()
    };
    let distance = fit.subspace_covariance(&line(&points), ()).unwrap().distance(&line(&camera.map_points(&points).unwrap())).unwrap();
    assert!(distance < 5.0, "{distance}");
}
