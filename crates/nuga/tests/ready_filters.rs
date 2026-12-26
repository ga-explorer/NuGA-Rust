//! The filters for motors, extended poses, moving subspaces and round objects, against NuGApy.
mod common;
use common::{flat, matrix, replay, Case, Plain};
use nuga::filtering::*;
use nuga::geometry::{CanonicalCGaGeometricSpace, MotionModel, PGaGeometricSpace, TransformationGroup, WittCGaGeometricSpace};
use nuga::{mat, Mat, Result, Space, Subspace, Vector};

impl Plain for Round {
    fn plain(&self) -> Vec<f64> {
        (&self.center, (self.direction.as_ref().map_or(vec![], |d| d.plain()), self.radius)).plain()
    }
}
fn covariance<S: StateSpace>(g: &Gaussian<S>) -> Mat {
    g.covariance().matrix().unwrap()
}
fn gaussian<S: StateSpace<State: Plain>>(g: &Gaussian<S>) -> Vec<f64> {
    (g.mean(), covariance(g)).plain()
}
fn path<S: StateSpace<State: Plain>>(p: Vec<Gaussian<S>>) -> Vec<f64> {
    p.iter().flat_map(gaussian).collect()
}
fn scalars(r: &UpdateResult) -> Vec<f64> {
    vec![r.normalized_innovation_squared(), r.log_likelihood, r.is_accepted as u8 as f64, r.is_converged as u8 as f64]
}
fn update_parts(r: &UpdateResult) -> Vec<f64> {
    (&r.innovation, scalars(r)).plain()
}
fn block(a: &Mat, b: &Mat) -> Mat {
    let mut m = Mat::zeros(a.nrows() + b.nrows(), a.ncols() + b.ncols());
    m.view_mut((0, 0), a.shape()).copy_from(a);
    m.view_mut(a.shape(), b.shape()).copy_from(b);
    m
}

fn motors<G: MotionModel + 'static>(c: &Case, g: &G) {
    let group: TransformationGroup = c.text("group").parse().unwrap();
    let side: ErrorSide = c.text("side").parse().unwrap();
    let s = MotorStates::new(g, group).unwrap().with_error_side(side);
    let k = s.dimension();
    let one = s.change_versor(&Vector::zeros(k)).unwrap();
    let (x, p, velocity) = (s.move_by(&one, &c.vector("x0")).unwrap(), c.matrix("p"), c.vector("velocity"));
    let start = Gaussian::new(s.clone(), x.clone(), &p).unwrap();
    let m = MotorMeasurements::new(&s);
    let (v, u, radii) = (c.matrix("v").transpose(), c.matrix("u").transpose(), c.list("radii"));
    let offsets: Vec<f64> = (0..v.ncols()).map(|j| v.column(j).dot(&u.column(j))).collect();
    let run = |y: &StateMeasurement<MotorStates<G>>, mode| -> Result<Vec<f64>> {
        let mut f = KalmanFilter::new(start.clone()).with_mode(mode);
        let mut out = update_parts(&f.update(y)?);
        out.extend(gaussian(f.estimate()));
        Ok(out)
    };
    for (name, frame) in [("body", Frame::Body), ("world", Frame::World)] {
        let z = c.get(name);
        let (points, directions, distances, q) = (matrix(&z["points"]).transpose(), matrix(&z["directions"]).transpose(), flat(&z["planes"]), matrix(&z["noise"]));
        let mut seen = points.clone();
        seen[(0, 1)] = f64::NAN;
        let (q1, q2) = (block(&q, &(mat::eye(1) * 0.01)), block(&q, &q));
        let other = if frame == Frame::Body { Frame::World } else { Frame::Body };
        let made = [
            ("points", m.points(&v, &seen, &q, frame)),
            ("directions", m.directions(&u, &directions, &q, frame)),
            ("planes", m.planes((&u, &offsets), (&directions, &distances), &q1, frame)),
            ("lines", m.lines((&v, &u), (&points, &directions), &q2, frame)),
            ("spheres", m.spheres((&v, &radii), (&points, &flat(&z["radii"])), &q1, frame)),
            ("on_planes", m.points_on_planes(&v, (&directions, &distances), 0.01, other)),
        ]
        .map(|(name, m)| (name, m.unwrap()));
        for (kind, y) in &made {
            c.check_result(&format!("{kind}_{name}"), run(y, UpdateMode::Iterated), 1e-7);
        }
        if group != TransformationGroup::Similarity {
            c.check(&format!("invariant_{name}"), made[..3].iter().flat_map(|(_, y)| run(y, UpdateMode::Invariant).unwrap()).collect::<Vec<_>>(), 1e-7);
        }
        let mut h = KalmanFilter::new(start.clone());
        h.predict_velocity(&velocity, 0.7, 0.01, frame).unwrap();
        for side in [side, if side == ErrorSide::Body { ErrorSide::World } else { ErrorSide::Body }] {
            let motion = Gaussian::new(s.with_error_side(side), s.change_versor(&velocity).unwrap(), &(&p * 0.1)).unwrap();
            h.predict_motion(&motion, frame).unwrap();
        }
        h.update(&made[0].1).unwrap();
        c.check(&format!("motion_{name}"), gaussian(h.estimate()), 1e-7);
        c.check_result(&format!("smooth_{name}"), h.smooth().map(path), 1e-7);
    }
    let truth = s.move_by(&x, &c.vector("d")).unwrap();
    c.check_result("motor", run(&m.motor(&Gaussian::new(s.clone(), truth, &(&p * 0.5)).unwrap()), UpdateMode::Iterated), 1e-7);
}

fn poses(c: &Case) {
    let s = ExtendedPoseStates::new(c.integer("count")).unwrap().with_error_side(c.text("side").parse().unwrap());
    let x = s.encode(&c.matrix("rotation"), &c.matrix("vectors").transpose()).unwrap();
    let (d, q, z, marks) = (c.vector("d"), c.matrix("noise"), c.matrix("z").transpose(), c.matrix("marks").transpose());
    let y = s.move_by(&x, &d).unwrap();
    let start = Gaussian::new(s.clone(), x.clone(), &c.matrix("p")).unwrap();
    let m = ExtendedPoseMeasurements::new(&s);
    // The vectors are the columns in the reference.
    let r = |key: &str, x: Result<Vec<f64>>| c.check_result(key, x, 1e-8);
    r("y", Ok(s.decode(&y).plain()));
    r("difference", s.difference(&x, &y).map(|x| x.plain()));
    r("adjoint", s.adjoint_matrix(&x).map(|x| x.plain()));
    r("commutator", Ok(s.commutator_matrix(&d).plain()));
    r("move_derivative", s.move_derivative(&x, &d).map(|x| x.plain()));
    r("start_derivative", s.start_derivative(&x, &d).map(|x| x.plain()));
    r("read_rates", s.with_rates(&x, &c.matrix("rates")).and_then(|t| s.read_rates(&t)).map(|x| x.1.plain()));
    let sizes: Vec<f64> = (1..=s.count()).map(|i| i as f64).collect();
    r("covariance_of", s.covariance(0.1, &sizes).and_then(|p| p.matrix()).map(|x| x.plain()));
    if c.expects("inertial_step") {
        let step = s.inertial_step(&x, &c.list("w"), &c.list("a"), 0.4, &c.list("gravity"));
        r("inertial_step", step.map(|(y, f, b)| (s.decode(&y), (f, b)).plain()));
    }
    let mut seen = z.clone();
    seen[(1, 0)] = f64::NAN;
    let col = |j: usize| z.column(j).iter().copied().collect::<Vec<f64>>();
    let offset = [z[(0, 1)], z[(1, 1)], z[(2, 1)]];
    let mut made = vec![
        ("velocity", m.velocity(&col(0), &q, Frame::World)),
        ("velocity_body", m.velocity(&col(0), &q, Frame::Body)),
        ("position", m.position(&col(0), &q, offset)),
        ("points", m.points(&marks, &seen, &q)),
        ("directions", m.directions(&marks, &z, &q)),
    ];
    if s.count() > 2 {
        made.push(("landmarks", m.landmarks(&[1], &z.columns(0, 1).into_owned(), &q)));
    }
    for (name, y) in made {
        if !c.expects(name) {
            continue;
        }
        let y = y.unwrap();
        let mut out = vec![];
        for mode in [UpdateMode::Iterated, UpdateMode::Invariant] {
            let mut f = KalmanFilter::new(start.clone()).with_mode(mode);
            out.extend(update_parts(&f.update(&y).unwrap()));
            out.extend((s.decode(f.estimate().mean()), covariance(f.estimate())).plain());
        }
        c.check(name, out, 1e-7);
    }
}

fn inertial(c: &Case) {
    let mut f = InertialFilter::new(&c.matrix("rotation"), &c.list("velocity"), &c.list("position"), &c.matrix("p"), &c.list("biases"), &c.matrix("bias_p")).unwrap();
    let state = |g: &Gaussian<InertialStates>| (g.states().0.decode(&g.mean().0), (&g.mean().1, covariance(g))).plain();
    let (sensors, noise, seen, fixes) = (c.matrix("sensors"), c.matrix("noise"), c.matrix("seen").transpose(), c.matrix("fixes"));
    let line = |m: &Mat, i: usize| m.row(i).iter().copied().collect::<Vec<f64>>();
    let step = |f: &mut InertialFilter, i: usize| f.predict(&line(&sensors, i)[..3], &line(&sensors, i)[3..], 0.1, &noise, 1e-6).unwrap();
    for i in 0..4 {
        step(&mut f, i);
        let m = ExtendedPoseMeasurements::new(f.states()).position(&line(&fixes, i), 0.01, [0.1, 0.0, 0.2]).unwrap();
        f.update(&m).unwrap();
    }
    let m = ExtendedPoseMeasurements::new(f.states()).directions(&c.matrix("field").transpose(), &c.matrix("field_seen").transpose(), 0.01).unwrap();
    f.update(&m).unwrap();
    c.check("estimate", state(f.estimate()), 1e-7);
    c.check_result("smooth", f.smooth().map(|p| p.iter().flat_map(state).collect::<Vec<_>>()), 1e-7);
    c.check_result("vector", f.vector(2).map(|g| gaussian(&g)), 1e-7);
    let index = vec![f.add_landmark(seen.column(0).as_slice(), 0.02).unwrap() as f64 - 1.0, f.add_known_landmark(seen.column(1).as_slice(), 0.03).unwrap() as f64 - 1.0];
    let m = ExtendedPoseMeasurements::new(f.states()).landmarks(&[1, 2], &seen, 0.01).unwrap();
    f.update(&m).unwrap();
    step(&mut f, 0);
    c.check("with_landmarks", (index, (state(f.estimate()), (f.parts().landmarks.transpose(), f.log_likelihood()))), 1e-7);
    f.remove_landmark(1).unwrap();
    let m = ExtendedPoseMeasurements::new(f.states()).landmarks(&[1], &seen.columns(1, 1).into_owned(), 0.01).unwrap();
    f.update(&m).unwrap();
    c.check("one_landmark", state(f.estimate()), 1e-7);
}

fn turning(c: &Case) {
    let (n, k) = (c.integer("n"), c.integer("k"));
    let e = if c.get("is_euclidean").as_bool().unwrap() { Space::euclidean(n) } else { Space::sylvester_from_metric(&c.matrix("metric")) }.unwrap();
    let s = SubspaceMotionStates::new(&e, k).unwrap();
    let (v, vectors) = (c.matrix("v").transpose(), c.matrix("vectors").transpose());
    let m = SubspaceMeasurements::new(&s);
    let blade = |v: &Mat| -> Subspace { e.subspace(v, 1.0, false).unwrap() };
    let mut f = KalmanFilter::new(Gaussian::new(s, (blade(&v), e.bivector(&c.matrix("w")).unwrap()), 0.04).unwrap());
    let mut steps = scalars(&f.update(&m.vectors(&mat::col_range(&vectors, 0, 2), 0.01).unwrap()).unwrap());
    f.predict_turn(0.5, 0.2).unwrap();
    let turned = -Mat::from_fn(n, k, |i, j| v[(i, k - 1 - j)]);
    steps.extend(scalars(&f.update(&m.subspace(&blade(&turned), 0.02).unwrap()).unwrap()));
    steps.extend(scalars(&f.update(&m.vectors(&mat::col_range(&vectors, 2, 4), 0.01).unwrap()).unwrap()));
    let part = |g: &Gaussian<SubspaceMotionStates>| (&g.mean().0, (g.mean().1.coefficients_matrix(), mat::eigvalsh(&covariance(g)))).plain();
    c.check("steps", steps, 1e-7);
    c.check("estimate", part(f.estimate()), 1e-7);
    c.check_result("smooth", f.smooth().map(|p| p.iter().flat_map(part).collect::<Vec<_>>()), 1e-7);
}

fn rounds(c: &Case) {
    let (n, k) = (c.integer("n"), c.integer("k"));
    let g = if c.text("model") == "witt" { WittCGaGeometricSpace::create(n) } else { CanonicalCGaGeometricSpace::create(n) }.unwrap();
    let (s, motors) = (RoundStates::new(&g, k).unwrap(), MotorStates::new(&g, TransformationGroup::Similarity).unwrap());
    let direction = Space::euclidean(n).unwrap().subspace(&c.matrix("direction").transpose(), 1.0, false).unwrap();
    let (center, change) = (c.vector("center"), c.vector("change"));
    let x = Round { center: center.clone(), direction: (k < n).then(|| direction.clone()), radius: 1.1 };
    let blade = g.opns_round(center.as_slice(), &direction, 1.21, 1.0).unwrap();
    c.check_result("decode", s.decode(&blade), 1e-7);
    let y = s.move_by(&x, &change).unwrap();
    c.check("moved", &y, 1e-7);
    c.check_result("difference", s.difference(&x, &y), 1e-7);
    let part = |g: &Gaussian<RoundStates>| (g.mean(), mat::eigvalsh(&covariance(g))).plain();
    let m = RoundMeasurements::new(&s);
    let mut f = KalmanFilter::new(Gaussian::new(s.clone(), x, &c.matrix("p")).unwrap());
    let r = f.update(&m.points(&mat::col_range(&c.matrix("points").transpose(), 0, 4), 0.01).unwrap()).unwrap();
    c.check("first", (scalars(&r), part(f.estimate())), 1e-7);
    f.predict_round_motion(&Gaussian::new(motors.clone(), motors.change_versor(&c.vector("step")).unwrap(), &c.matrix("step_p")).unwrap(), 1e-4).unwrap();
    let y = Gaussian::new(s.clone(), s.move_by(f.estimate().mean(), &change).unwrap(), 0.01).unwrap();
    let r = f.update(&m.round(&y)).unwrap();
    c.check("second", (scalars(&r), part(f.estimate())), 1e-7);
    c.check_result("smooth", f.smooth().map(|p| p.iter().flat_map(part).collect::<Vec<_>>()), 1e-7);
}

#[test]
fn ready_filters() {
    replay("ready_filters", |c| match c.text("kind") {
        "motors" => {
            let n = c.integer("n");
            match c.text("model") {
                "pga" => motors(c, &PGaGeometricSpace::create(n).unwrap()),
                "witt" => motors(c, &WittCGaGeometricSpace::create(n).unwrap()),
                _ => motors(c, &CanonicalCGaGeometricSpace::create(n).unwrap()),
            }
        }
        "poses" => poses(c),
        "inertial" => inertial(c),
        "turning" => turning(c),
        _ => rounds(c),
    });
}
