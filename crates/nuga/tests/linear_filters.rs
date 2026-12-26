//! Covariances, the linear Kalman filter, steady states and consistency tests against NuGApy.
mod common;
use common::{replay, Case};
use nuga::filtering::*;
use nuga::mat;
use nuga::{Mat, Result, Vector};

fn columns(c: &Case, key: &str, n: usize) -> Mat {
    let m = c.matrix(key);
    if m.nrows() == 0 { Mat::zeros(n, 0) } else { m.transpose() }
}
fn projector(d: &Mat) -> Mat {
    let u = mat::svd_thin(d).u;
    if d.ncols() == 0 { Mat::zeros(d.nrows(), d.nrows()) } else { &u * u.transpose() }
}
fn square(root: &Mat) -> Mat {
    root * root.transpose()
}
fn finite(x: f64) -> f64 {
    if x.is_finite() { x } else { -1.0 }
}

fn run(c: &Case) {
    match c.name.as_str() {
        "covariance" => {
            let root = c.matrix("root");
            let n = root.nrows();
            let p = Covariance::new(root, columns(c, "unknown", n)).unwrap();
            let other = Covariance::new(c.matrix("other"), columns(c, "other_unknown", n)).unwrap();
            let (mapped, sum) = (p.map(&c.matrix("matrix")), p.plus(&other));
            c.check("deviations", p.deviations().map(finite), 1e-12);
            c.check("mapped_root", square(mapped.root()), 1e-12);
            c.check("mapped_unknown", projector(mapped.unknown()), 1e-12);
            c.check("sum_root", square(sum.root()), 1e-12);
            c.check("sum_unknown", projector(sum.unknown()), 1e-12);
            c.check("block", square(p.block(&[1, 0]).root()), 1e-12);
            c.check("joined", square(Covariance::join(&[&p, &other]).root()), 1e-12);
            c.check_result("whitening", p.whitening().map(|w| w.transpose() * w), 1e-10);
            if c.expects("square") {
                c.check("square", finite(p.normalized_square(&c.vector("error"))), 1e-10);
            }
        }
        "from_matrix" => c.check_result("result", Covariance::from_matrix(&c.matrix("matrix")).and_then(|p| p.matrix()), 1e-13),
        "quantile" => c.check_result("result", chi_squared_quantile(c.number("probability"), c.integer("freedom")), 1e-12),
        "consistency" => {
            let r = check_consistency(&c.list("squares"), c.integer("total"), 0.95);
            c.check_result("result", r.map(|r| Vector::from_vec(vec![r.mean, r.lower, r.upper, r.p_value])), 1e-11);
        }
        "conditioning" => {
            // One measurement through the public filter. The start is at zero, so the innovation is the measured value.
            let h = c.matrix("matrix");
            let (m, n) = h.shape();
            let prior = Covariance::new(c.matrix("root"), columns(c, "unknown", n)).unwrap();
            let noise = if c.list("noise").is_empty() { Mat::zeros(m, 0) } else { c.matrix("noise") };
            let mut f = LinearKalmanFilter::new(&vec![0.0; n], prior).unwrap();
            let r = f.update(&c.list("innovation"), &h, Covariance::from_root(noise.clone()).unwrap(), None).unwrap();
            c.check("square", r.normalized_innovation_squared(), 1e-9);
            c.check("freedom", r.degrees_of_freedom() as f64, 0.0);
            c.check("shift", f.mean().clone(), 1e-10);
            c.check("density", r.log_likelihood, 1e-10);
            c.check("posterior", square(f.covariance().root()), 1e-10);
            c.check("unknown", projector(f.covariance().unknown()), 1e-10);
            let mut gain = Mat::zeros(n, m);
            for j in 0..m {
                let mut f = LinearKalmanFilter::new(&vec![0.0; n], Covariance::new(c.matrix("root"), columns(c, "unknown", n)).unwrap()).unwrap();
                let unit: Vec<f64> = (0..m).map(|i| (i == j) as u8 as f64).collect();
                f.update(&unit, &h, Covariance::from_root(noise.clone()).unwrap(), None).unwrap();
                gain.set_column(j, f.mean());
            }
            c.check("gain", gain, 1e-10);
        }
        "filter" => {
            let (f, h) = (c.matrix("matrix"), c.matrix("measurement"));
            let start = if c.get("unknown").as_bool().unwrap() { Covariance::unknown_all(4) } else { Covariance::from_matrix(&c.matrix("start")).unwrap() };
            let mut k = LinearKalmanFilter::new(&[0.0; 4], start).unwrap();
            let (mut squares, mut freedoms, mut accepted) = (vec![], vec![], vec![]);
            for z in c.matrix("measured").row_iter() {
                let z: Vec<f64> = z.iter().map(|x| if *x == 1e99 { f64::NAN } else { *x }).collect();
                let u = k.update(&z, &h, &c.matrix("measurement_noise"), Some(0.999)).unwrap();
                squares.push(u.normalized_innovation_squared());
                freedoms.push(u.degrees_of_freedom() as f64);
                accepted.push(u.is_accepted as u8 as f64);
                k.predict_with_offset(&f, &c.matrix("noise"), &c.list("offset")).unwrap();
            }
            c.check("squares", Vector::from_vec(squares), 1e-8);
            c.check("freedoms", Vector::from_vec(freedoms), 0.0);
            c.check("accepted", Vector::from_vec(accepted), 0.0);
            c.check("mean", k.mean().clone(), 1e-10);
            c.check("covariance", k.covariance().matrix().unwrap(), 1e-10);
            c.check("density", k.log_likelihood(), 1e-9);
            let path = k.smooth().unwrap();
            c.check("path", path.iter().map(|g| g.mean().clone()).collect::<Vec<_>>(), 1e-9);
            c.check("path_covariance", path.iter().map(|g| g.covariance().matrix().unwrap()).collect::<Vec<_>>(), 1e-9);
        }
        "geometry" => {
            let k = LinearKalmanFilter::new(&c.list("mean"), &c.matrix("covariance")).unwrap();
            let u = k.as_blade(&c.list("measured"), &c.matrix("matrix"), &c.matrix("noise")).unwrap();
            c.check("data", u.data_vector().unwrap().norm_squared(), 1e-10);
            c.check("estimate", u.estimate().unwrap(), 1e-10);
            c.check("covariance", u.covariance().unwrap().matrix().unwrap(), 1e-10);
            c.check("density", u.log_likelihood().unwrap(), 1e-10);
            c.check("weight", u.measurement_blade.weight().abs(), 1e-10);
        }
        "steady" => {
            let (f, h) = (c.matrix("matrix"), c.matrix("measurement"));
            let n = f.nrows();
            let step = FilterStep::new(&f, &c.matrix("noise"), &h, &c.matrix("measurement_noise")).unwrap();
            let s = step.steady_state().unwrap();
            c.check("prediction", square(s.prediction.root()), 1e-9);
            c.check("unknown", projector(s.prediction.unknown()), 1e-9);
            c.check("gain", s.gain, 1e-9);
            c.check("stable", s.is_stable, 0.0);
            let o = observability(&f, &h, 1e-10).unwrap();
            c.check("observability", Vector::from_vec(o.angles.clone()), 1e-10);
            c.check("observable", o.is_complete(), 0.0);
            c.check("reachability", Vector::from_vec(reachability(&f, &c.matrix("reach"), 1e-10).unwrap().angles), 1e-10);
            if c.expects("five_steps") {
                let one = covariance_blade(&Covariance::from_matrix(&mat::eye(n)).unwrap()).unwrap();
                c.check_result("five_steps", step.apply(&one, 5).and_then(|b| covariance_of_blade(&b)?.matrix()), 1e-9);
            }
            if c.expects("distance") {
                c.check_result("distance", covariance_distance(&s.prediction, &Covariance::from_matrix(&mat::eye(n)).unwrap()), 1e-9);
            }
        }
        "points" => {
            let g = Gaussian::vector(&c.list("mean"), &c.matrix("covariance")).unwrap();
            let f = |x: &Numbers| -> Result<Numbers> {
                let (a, b) = (x.jet(0), x.jet(1));
                Ok(Numbers::from_jets(&[&a * &a * &a - &b, a.sin() * &b, (&b * 0.2).exp()]))
            };
            let part = g.best_linear_part(&VectorStates::new(3), f, c.integer("order")).unwrap();
            c.check("mean", part.mean.clone(), 1e-12);
            c.check("gain", part.gain.clone(), 1e-11);
            c.check("distortion", part.distortion.matrix().unwrap(), 1e-11);
            c.check("covariance", part.covariance.matrix().unwrap(), 1e-11);
            c.check("share", part.linear_share(), 1e-11);
            let u = g.map_unscented(&VectorStates::new(3), f, 0.1, 0.3).unwrap();
            c.check("unscented_mean", u.mean().clone(), 1e-10);
            c.check("unscented", u.covariance().matrix().unwrap(), 1e-10);
            c.check_result("density", g.log_density(&Vector::zeros(2)), 1e-11);
            c.check_result("distance", g.distance(&Vector::zeros(2)), 1e-11);
        }
        name => panic!("unknown case {name}"),
    }
}

#[test]
fn linear_filters_agree_with_nugapy() {
    replay("linear_filters", run);
}

#[test]
fn a_correct_filter_is_consistent() {
    let f = mat::from_row_slice(2, 2, &[1.0, 0.1, 0.0, 1.0]);
    let h = mat::from_row_slice(1, 2, &[1.0, 0.0]);
    let result = simulate(200, 5, |random| {
        let mut x = Vector::from_fn(2, |_, _| random.standard_normal());
        let mut k = LinearKalmanFilter::new(&[0.0, 0.0], 1.0)?;
        let mut pairs = vec![];
        for _ in 0..10 {
            k.update(&[x[0] + 0.2 * random.standard_normal()], &h, 0.04, None)?;
            k.predict(&f, [0.0, 0.01].as_slice())?;
            x = &f * &x + Vector::from_vec(vec![0.0, 0.1 * random.standard_normal()]);
            pairs.push((k.estimate(), x.clone()));
        }
        Ok(pairs)
    });
    assert!(result.unwrap().at(9, 0.999).unwrap().is_consistent());
}

#[test]
fn a_part_of_an_unknown_start_that_no_sensor_sees_yet() -> nuga::Result<()> {
    // Two pairs of equal sensors see the first two coordinates. The exact results come from a calculation with 60 digits.
    let f = Mat::from_row_slice(3, 3, &[1.0, 0.1, 0.0, 0.0, 1.0, 0.1, 0.0, 0.0, 0.9]);
    let h = Mat::from_row_slice(4, 3, &[1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0]);
    let mut filter = LinearKalmanFilter::new(&[0.0; 3], Covariance::unknown_all(3))?;
    for expected in [[0.025, 0.025, f64::INFINITY], [0.020840266223, 0.025, 12.2466306156]] {
        filter.predict(&f, 0.1)?;
        filter.update(&[0.0; 4], &h, 0.05, None)?;
        for (d, e) in filter.covariance().deviations().iter().zip(expected) {
            assert!(d * d == e || (d * d / e - 1.0).abs() < 1e-10, "{} {e}", d * d);
        }
    }
    Ok(())
}
