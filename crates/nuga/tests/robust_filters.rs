//! Robust updates and the estimation of the noise: the values that all ports share, and the properties of the results.
use std::collections::BTreeMap;
use std::sync::Arc;

use nuga::filtering::*;
use nuga::geometry::PGaGeometricSpace;
use nuga::rng::Rng;
use nuga::symmetry::{groups::cyclic_shift_matrix, FiniteMatrixGroup, Group};
use nuga::{mat, Mat, Result, Vector};
use serde_json::Value;

type Values = BTreeMap<String, Mat>;
type Pose = MotorStates<PGaGeometricSpace>;

fn load(name: &str) -> (Values, Values) {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../fixtures/reference-values.json");
    let document: Value = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    let part = |key: &str| {
        let matrix = |v: &Value| Mat::from_fn(v.as_array().unwrap().len(), v[0].as_array().unwrap().len(), |i, j| v[i][j].as_f64().unwrap());
        document[name][key].as_object().unwrap().iter().map(|(k, v)| (k.clone(), matrix(v))).collect()
    };
    (part("Inputs"), part("Outputs"))
}
fn check(expected: &Values, results: &Values) {
    assert_eq!(expected.keys().collect::<Vec<_>>(), results.keys().collect::<Vec<_>>());
    for (name, e) in expected {
        let error = (&results[name] - e).amax();
        assert!(error <= 1e-10 * e.amax().max(1.0), "{name}: {error:e}");
    }
}
fn row(v: &[f64]) -> Mat {
    Mat::from_row_slice(1, v.len(), v)
}
fn line(m: &Mat, i: usize) -> Vec<f64> {
    m.row(i).iter().copied().collect()
}
fn close(a: &Mat, b: &Mat, tolerance: f64) {
    assert!((a - b).amax() <= tolerance, "{a} {b}");
}
fn losses() -> [(&'static str, RobustLoss); 2] {
    [("huber", RobustLoss::huber()), ("student", RobustLoss::student_t(3.0).unwrap())]
}
fn pose_states() -> Pose {
    MotorStates::rigid(&PGaGeometricSpace::create(3).unwrap()).unwrap()
}
fn translation(s: &Pose, g: &Gaussian<Pose>) -> Mat {
    row(s.model().decode_motion(g.mean()).unwrap().translation.as_slice())
}

#[test]
fn shared_robust_updates() -> Result<()> {
    let (inputs, expected) = load("filter-robust");
    let (h, r) = (&inputs["h"], &inputs["r"]);
    let (points, seen) = (inputs["points"].transpose(), inputs["seen"].transpose());
    let s = pose_states();
    let start = Gaussian::new(s.clone(), s.change_versor(&Vector::from_vec(line(&inputs["start"], 0)))?, 1.0)?;
    let step = Gaussian::new(s.clone(), start.mean().clone(), 1e-3)?;
    let mut results = Values::new();
    for (name, loss) in losses() {
        let mut save = |key: &str, value: Mat| results.insert(format!("{name}_{key}"), value);
        let mut numbers = vec![];
        for m in [1, 3, 4] {
            for x in [0.5, 20.0] {
                numbers.extend([loss.weight(x, m), loss.log_density(x, m)]);
            }
            numbers.push(loss.mean_share(m));
        }
        save("numbers", row(&numbers));
        for (kind, first) in [("known", Covariance::from_root(inputs["root"].clone())?), ("unknown", Covariance::unknown_all(3))] {
            let mut f = LinearKalmanFilter::new(&[0.0; 3], first)?;
            let result = f.update(&line(&inputs["z"], 0), h, r, loss.for_each(2))?;
            save(&format!("{kind}_mean"), row(f.mean().as_slice()));
            save(&format!("{kind}_covariance"), f.covariance().matrix()?);
            save(&format!("{kind}_weights"), row(&result.weights.unwrap()));
            save(&format!("{kind}_likelihood"), row(&[result.log_likelihood]));
        }
        let mut f = KalmanFilter::new(start.clone()).with_loss(loss);
        let measurement = MotorMeasurements::new(&s).points(&points, &seen, 0.01, Frame::Body)?;
        let update = f.update(&measurement)?;
        f.predict_motion(&step, Frame::Body)?;
        f.update(&measurement)?;
        save("rotation", s.model().decode_motion(f.estimate().mean())?.rotation);
        save("translation", translation(&s, f.estimate()));
        save("pose_covariance", f.estimate().covariance().matrix()?);
        save("pose_weights", row(&update.weights.unwrap()));
        save("pose_likelihood", row(&[f.log_likelihood()]));
        save("smooth", translation(&s, &f.smooth()?[0]));
    }
    check(&expected, &results);
    Ok(())
}
#[test]
fn shared_noise_estimation() -> Result<()> {
    let (inputs, expected) = load("noise-estimation");
    let (z, g) = (&inputs["z"], &inputs["g"]);
    let (points, seen) = (inputs["points"].transpose(), inputs["seen"].transpose());
    let one = mat::eye(2);
    let run = |q: &NoiseEstimate, r: &NoiseEstimate, loss: Option<RobustLoss>| {
        let mut f = LinearKalmanFilter::new(&[0.0; 2], Covariance::unknown_all(2))?;
        for k in 0..z.nrows() {
            f.predict(&(&one * 0.9), &q.through(g)?)?;
            f.update(&line(z, k), &one, r, loss.map_or(OutlierRule::Keep, |l| l.for_each(1)))?;
        }
        Ok(f)
    };
    let create = || {
        let q = NoiseEstimate::new(2, &Mat::from_row_slice(2, 2, &[0.3, 0.1, 0.1, 0.2]))?;
        Ok::<_, nuga::NugaError>((q, NoiseEstimate::with_structure(2, 0.5, NoiseStructure::Diagonal)?))
    };
    let mut results = Values::new();
    for (name, loss) in [("normal", None)].into_iter().chain(losses().map(|(n, l)| (n, Some(l)))) {
        let (q, r) = create()?;
        q.set_fixed(true);
        r.set_fixed(true);
        results.insert(format!("{name}_score"), row(run(&q, &r, loss)?.noise_learner().unwrap().score().as_slice()));
        let (q, r) = create()?;
        let f = run(&q, &r, loss)?;
        results.insert(format!("{name}_process"), q.matrix());
        results.insert(format!("{name}_sensor"), r.matrix());
        results.insert(format!("{name}_likelihood"), row(&[f.log_likelihood()]));
    }
    let (q, r) = create()?;
    let fit = fit_noise(|| run(&q, &r, None), &[&q, &r])?;
    let deviations = [q.variance_deviations()?.as_slice(), r.variance_deviations()?.as_slice()].concat();
    for (key, value) in [("process", q.matrix()), ("sensor", r.matrix()), ("likelihood", row(&[fit.log_likelihood])), ("deviations", row(&deviations))] {
        results.insert(format!("fit_{key}"), value);
    }
    let s = pose_states();
    let velocity = s.change_3d([0.1, 0.0, 0.0], [0.0; 3])?;
    for (name, mode) in [("iterated", UpdateMode::Iterated), ("invariant", UpdateMode::Invariant), ("unscented", UpdateMode::Unscented)] {
        let q = NoiseEstimate::with_structure(6, 0.01, NoiseStructure::Scale)?;
        let r = NoiseEstimate::with_structure(3, 0.01, NoiseStructure::Diagonal)?.with_confidence(2.0)?.with_memory(30.0)?;
        let mut f = KalmanFilter::new(Gaussian::new(s.clone(), s.change_versor(&Vector::zeros(6))?, 0.1)?).with_mode(mode);
        for k in 0..6 {
            f.predict_velocity(&velocity, 1.0, &q, Frame::Body)?;
            f.update(&MotorMeasurements::new(&s).points(&points, &(&points + seen.columns(4 * k, 4)), &r, Frame::Body)?)?;
        }
        results.insert(format!("{name}_process"), row(&[q.matrix()[(0, 0)]]));
        results.insert(format!("{name}_sensor"), row(r.matrix().diagonal().as_slice()));
        results.insert(format!("{name}_translation"), translation(&s, f.estimate()));
    }
    check(&expected, &results);
    Ok(())
}

#[test]
fn robust_updates_of_all_filters_agree() -> Result<()> {
    let mut rng = Rng::new(3);
    let mut normal = |n: usize, m: usize| Mat::from_fn(n, m, |_, _| rng.standard_normal());
    let (a, h) = (normal(3, 3), normal(6, 3));
    let r = mat::eye(3).kronecker(&Mat::from_row_slice(2, 2, &[0.04, 0.01, 0.01, 0.02]));
    let mut z = &h * Vector::from_vec(vec![0.2, -0.4, 0.7]) + mat::col(&normal(6, 1), 0) * 0.1;
    z[2] += 4.0;
    for loss in [RobustLoss::huber(), RobustLoss::huber_at(2.0)?, RobustLoss::student_t(4.0)?] {
        for prior in [Covariance::from_root(a.clone())?, Covariance::unknown_all(3)] {
            let mut f = LinearKalmanFilter::new(&[0.0; 3], &prior)?;
            let result = f.update(z.as_slice(), &h, &r, loss.for_each(2))?;
            let w = result.weights.clone().unwrap();
            assert!(result.is_converged && w[1] < w[0] && w[1] < w[2]);
            for mode in [UpdateMode::Iterated, UpdateMode::SingleStep, UpdateMode::Unscented] {
                if mode == UpdateMode::Unscented && !prior.is_finite() {
                    continue;
                }
                let h = h.clone();
                let m = StateMeasurement::numbers(move |x: &Numbers| Ok(x.linear(&h, &Vector::zeros(6))), z.as_slice(), &r)?.with_group_size(2)?;
                let mut g = KalmanFilter::new(Gaussian::vector(&[0.0; 3], &prior)?).with_mode(mode).with_loss(loss);
                let other = g.update(&m)?;
                assert!((g.estimate().mean() - f.mean()).amax() < 1e-8);
                close(&g.estimate().covariance().matrix()?, &f.covariance().matrix()?, 1e-8);
                assert!((other.log_likelihood - result.log_likelihood).abs() < 1e-7);
            }
        }
    }
    // A missing number does not move the others to another group.
    let mut lost = z.clone();
    lost[0] = f64::NAN;
    let mut f = LinearKalmanFilter::new(&[0.0; 3], 1.0)?;
    let w = f.update(lost.as_slice(), &h, &r, RobustLoss::huber().for_each(2))?.weights.unwrap();
    assert!(w.len() == 3 && w[1] < 0.5);
    let m = StateMeasurement::numbers(move |x: &Numbers| Ok(x.linear(&h, &Vector::zeros(6))), lost.as_slice(), &r)?.with_group_size(2)?;
    let mut g = KalmanFilter::new(Gaussian::vector(&[0.0; 3], 1.0)?).with_loss(RobustLoss::huber());
    g.update(&m)?;
    assert!((g.estimate().mean() - f.mean()).amax() < 1e-8);
    Ok(())
}

#[test]
fn derivatives_and_fit() -> Result<()> {
    let mut rng = Rng::new(1);
    let f_matrix = Mat::from_row_slice(3, 3, &[1.0, 0.1, 0.0, 0.0, 1.0, 0.1, 0.0, 0.0, 0.9]);
    let g = Mat::from_row_slice(3, 2, &[0.0, 0.0, 1.0, 0.2, 0.0, 1.0]);
    let h = Mat::from_row_slice(4, 3, &[1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0]);
    let (mut x, mut data) = (Vector::zeros(3), vec![]);
    for _ in 0..150 {
        x = &f_matrix * x + &g * Vector::from_vec(vec![0.3 * rng.standard_normal(), 0.5 * rng.standard_normal()]);
        data.push((&h * &x).map(|v| v + 0.2 * rng.standard_normal()));
    }
    data[3][1] = f64::NAN;
    data[9].fill(f64::NAN);
    let run = |q: &NoiseEstimate, r: &NoiseEstimate, count: usize| {
        let mut f = LinearKalmanFilter::new(&[0.0; 3], Covariance::unknown_all(3))?;
        for z in &data[..count] {
            f.predict(&f_matrix, &q.through(&g)?)?;
            // Two sensors share one estimate.
            f.update(z.as_slice(), &h, r, None)?;
        }
        Ok(f)
    };
    let (a, b) = (Mat::from_row_slice(2, 2, &[0.1, 0.02, 0.02, 0.2]), Mat::from_row_slice(2, 2, &[0.05, 0.0, 0.0, 0.03]));
    let fixed = |m: &Mat| {
        let e = NoiseEstimate::with_structure(2, m, NoiseStructure::Scale)?;
        e.set_fixed(true);
        Ok::<_, nuga::NugaError>(e)
    };
    // For one factor of the matrix, the parameter is √n times the relative change.
    let step = 1e-5;
    let score = run(&fixed(&a)?, &fixed(&b)?, 25)?.noise_learner().unwrap().score().clone();
    for i in 0..2 {
        let density = |d: f64| {
            let (p, q) = if i == 0 { (1.0 + d, 1.0) } else { (1.0, 1.0 + d) };
            run(&fixed(&(&a * p))?, &fixed(&(&b * q))?, 25).map(|f| f.log_likelihood())
        };
        let slope = (density(step / 2f64.sqrt())? - density(-step / 2f64.sqrt())?) / (2.0 * step);
        assert!((score[i] - slope).abs() < 1e-6 * score.amax(), "{} {slope}", score[i]);
    }
    let (q, r) = (NoiseEstimate::new(2, 1.0)?, NoiseEstimate::new(2, 1.0)?);
    let fit = fit_noise(|| run(&q, &r, 150), &[&q, &r])?;
    assert!(fit.is_converged && !q.is_fixed());
    for (e, truth) in [(&q, [0.09, 0.25]), (&r, [0.04, 0.04])] {
        let d = e.variance_deviations()?;
        assert!((0..2).all(|i| (e.matrix()[(i, i)] - truth[i]).abs() < 4.0 * d[i]));
    }
    Ok(())
}

#[test]
fn running_estimate_with_a_group() -> Result<()> {
    let mut rng = Rng::new(4);
    let ring = FiniteMatrixGroup::new("ring", vec![cyclic_shift_matrix(3)])?;
    let truth = Mat::from_element(3, 3, 0.2) + mat::eye(3) * 0.6;
    let root = mat::cholesky(&truth)?;
    let r = NoiseEstimate::with_structure(3, 3.0, NoiseStructure::Symmetric(&ring))?;
    assert_eq!(r.parameter_count(), 2);
    let mut f = LinearKalmanFilter::new(&[0.0; 3], 1.0)?.without_history();
    let mut x = Vector::zeros(3);
    for _ in 0..800 {
        let mut w = || Vector::from_fn(3, |_, _| rng.standard_normal());
        x = x * 0.9 + w() * 0.1;
        f.predict(&(mat::eye(3) * 0.9), 0.01)?;
        f.update((&x + &root * w()).as_slice(), &mat::eye(3), &r, None)?;
    }
    close(&r.matrix(), &truth, 0.16);
    close(&r.matrix(), &(cyclic_shift_matrix(3) * r.matrix() * cyclic_shift_matrix(3).transpose()), 1e-12);
    Ok(())
}

#[test]
fn robust_poses_and_their_smoother() -> Result<()> {
    let mut rng = Rng::new(0);
    let s = pose_states();
    let marks = Mat::from_column_slice(3, 4, &[3.0, 1.0, 2.0, -4.0, 2.0, 1.0, 1.0, -5.0, 3.0, 0.0, 4.0, -2.0]);
    let velocity = s.change_3d([0.3, 0.0, 0.05], [0.05, 0.02, 0.12])?;
    let mut x = s.model().translation(&[1.0, 2.0, 0.0])?;
    let start = Gaussian::new(s.clone(), x.clone(), 1e-2)?;
    let (mut robust, mut normal) = (KalmanFilter::new(start.clone()).with_loss(RobustLoss::student_t(4.0)?), KalmanFilter::new(start));
    let mut errors = [0.0; 2];
    for k in 0..12 {
        x = s.move_by(&s.move_by(&x, &velocity)?, &Vector::from_fn(6, |_, _| 0.02 * rng.standard_normal()))?;
        let m = s.model().decode_motion(&x)?;
        let mut z = Mat::from_fn(3, 4, |i, j| (m.rotation.transpose() * (marks.column(j) - &m.translation))[i] + 0.05 * rng.standard_normal());
        if k % 3 == 0 {
            z.column_mut(k % 4).iter_mut().for_each(|v| *v += 4.0);
        }
        let seen = MotorMeasurements::new(&s).points(&marks, &z, 0.0025, Frame::Body)?;
        for (i, f) in [&mut robust, &mut normal].into_iter().enumerate() {
            f.predict_velocity(&velocity, 1.0, 4e-4, Frame::Body)?;
            let result = f.update(&seen)?;
            assert!(result.is_converged);
            if i == 0 && k % 3 == 0 {
                assert!(result.weights.unwrap()[k % 4] < 0.1);
            }
            errors[i] += s.difference(f.estimate().mean(), &x)?.norm_squared();
        }
    }
    assert!(errors[0] < 0.1 * errors[1]);
    // More iterations do not change the smoothed path.
    let (a, b) = (robust.smooth()?, robust.smooth_with(200, 0.0)?);
    assert!(a.iter().zip(&b).all(|(a, b)| s.difference(a.mean(), b.mean()).unwrap().amax() < 1e-7));
    assert!(s.difference(b.last().unwrap().mean(), robust.estimate().mean())?.amax() < 0.05);
    Ok(())
}

#[test]
fn tracker_and_inertial_filter() -> Result<()> {
    let mut rng = Rng::new(2);
    let mut signal = |frequency: f64, deviation: f64, wrong: f64, count: usize| {
        Mat::from_fn(count, 3, |k, p| {
            let phase = 2.0 * std::f64::consts::PI * (frequency * k as f64 / 1000.0 - p as f64 / 3.0);
            let error = if rng.random() < wrong { 2.0 * rng.standard_normal() } else { 0.0 };
            phase.cos() + deviation * rng.standard_normal() + error
        })
    };
    let z = signal(50.3, 0.02, 0.05, 150);
    let model = PolyphaseModel::new(1000.0, &[50.0], 3, 4e-4, 1e-4)?.with_unknown_frequency(&[1.0], &[0.0]);
    let (mut errors, mut smooth) = (vec![], 0.0);
    for m in [model.clone(), model.with_loss(RobustLoss::student_t(4.0)?, Some(1))] {
        let mut f = PolyphaseTracker::new(m)?;
        f.track(&z, None)?;
        errors.push((f.estimate().frequencies()[0] - 50.3).abs());
        smooth = f.smooth()?[0].frequencies()[0];
    }
    assert!((smooth - 50.3).abs() < 0.02, "{smooth}");
    assert!(errors[1] < 0.02 && errors[1] < errors[0], "{errors:?}");

    let z = signal(50.2, 0.05, 0.0, 100);
    let r = NoiseEstimate::new(3, 0.1)?;
    let model = |r: &NoiseEstimate| PolyphaseModel::new(1000.0, &[50.0], 3, r, 1e-6);
    assert!(PolyphaseTracker::new(model(&r)?.with_unknown_frequency(&[1.0], &[0.0])).is_err());
    let run = || {
        let mut f = PolyphaseTracker::new(model(&r)?.with_unknown_frequency(&[1.0], &[0.0]))?;
        f.track(&z, None)?;
        Ok(f)
    };
    assert!(fit_noise(run, &[&r])?.is_converged);
    assert!((r.matrix()[(0, 0)] - 0.0025).abs() < 4.0 * r.variance_deviations()?[0]);
    // With a known frequency, the estimate changes with each sample.
    let (r, q) = (NoiseEstimate::with_structure(3, 0.1, NoiseStructure::Scale)?, NoiseEstimate::with_structure(6, 1.0, NoiseStructure::Scale)?);
    let mut f = PolyphaseTracker::new(PolyphaseModel::new(1000.0, &[50.2], 3, &r, 0.0)?.with_phasor_noise(&q)?)?;
    f.track(&z, None)?;
    assert!(r.matrix()[(0, 0)] < 0.01 && q.matrix()[(0, 0)] != 1.0 && f.noise_learner().unwrap().count() > 90);

    let (accelerations, positions) = (NoiseEstimate::with_structure(6, 1e-2, NoiseStructure::Scale)?, NoiseEstimate::with_structure(3, 1.0, NoiseStructure::Scale)?);
    let mut f = InertialFilter::new(&mat::eye(3), &[0.0; 3], &[0.0; 3], 1e-4, &[0.0; 6], ())?;
    for k in 0..40 {
        f.predict(&[0.0; 3], &[0.0, 0.0, 9.80665], 0.05, &accelerations, ())?;
        if k % 2 == 1 {
            let z: Vec<f64> = (0..3).map(|_| 0.1 * rng.standard_normal()).collect();
            f.update(&ExtendedPoseMeasurements::new(f.states()).position(&z, &positions, [0.0; 3])?)?;
        }
    }
    assert!(positions.matrix()[(0, 0)] < 0.2 && f.noise_learner().unwrap().count() == 20);
    f.add_landmark(&[1.0, 2.0, 3.0], 0.01)?;
    f.predict(&[0.0; 3], &[0.0, 0.0, 9.80665], 0.05, &accelerations, ())?;
    let seen = Mat::from_column_slice(3, 1, &[1.0, 2.0, 3.0]);
    f.update(&ExtendedPoseMeasurements::new(f.states()).landmarks(&[1], &seen, &positions)?)?;
    Ok(())
}

#[test]
fn wrong_use() -> Result<()> {
    let one = mat::eye(2);
    let mut f = LinearKalmanFilter::new(&[0.0; 2], 1.0)?;
    let huber = RobustLoss::huber();
    assert!(f.update(&[1.0, 2.0], &one, &Mat::from_row_slice(2, 2, &[1.0, 0.5, 0.5, 1.0]), huber.for_each(1)).is_err());
    assert!(f.update(&[1.0, 2.0], &one, (), huber).is_err());
    assert!(f.update(&[1.0, 2.0], &one, 1.0, huber.for_each(3)).is_err());
    assert!(RobustLoss::student_t(0.0).is_err() && RobustLoss::huber_at(-1.0).is_err());
    let step = FilterStep::new(&one, &one, &one, &one)?;
    let mut steady = RotatingFrameFilter::new(&[0.0; 2], &one, step, &one, &one)?.with_steady_gain()?;
    assert!(steady.update(&[1.0, 0.0], huber).is_err());
    let ring = FiniteMatrixGroup::new("ring", vec![cyclic_shift_matrix(3)])?;
    assert!(NoiseEstimate::new(1, 0.0).is_err() && NoiseEstimate::new(2, &Mat::from_element(2, 2, 1.0)).is_err());
    assert!(NoiseEstimate::with_structure(2, &Mat::from_row_slice(2, 2, &[1.0, 0.5, 0.5, 1.0]), NoiseStructure::Diagonal).is_err());
    assert!(NoiseEstimate::with_structure(3, &[1.0, 2.0, 3.0][..], NoiseStructure::Symmetric(&ring)).is_err());
    let e = NoiseEstimate::new(2, 1.0)?;
    assert!(e.clone().with_confidence(0.0).is_err() && e.clone().with_memory(1.0).is_err());
    assert!(LinearKalmanFilter::new(&[0.0; 3], 1.0)?.predict(&mat::eye(3), &e).is_err());
    assert!(fit_noise(|| LinearKalmanFilter::new(&[0.0], 1.0), &[&e]).is_err());
    let three = NoiseEstimate::new(3, 1.0)?;
    let mut symmetric = SymmetricKalmanFilter::new(Arc::new(ring) as Group, &[0.0; 3], 1.0)?;
    assert!(symmetric.predict(&mat::eye(3), &three).is_err());
    // An estimate for three numbers does not fit objects with two.
    let s = MotorStates::rigid(&PGaGeometricSpace::create(2)?)?;
    let marks = Mat::from_row_slice(2, 3, &[1.0, 2.0, 3.0, 0.0, 1.0, 0.0]);
    assert!(MotorMeasurements::new(&s).points(&marks, &marks, &three, Frame::Body).is_err());
    Ok(())
}
