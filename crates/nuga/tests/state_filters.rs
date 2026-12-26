//! The state spaces, and the Kalman filter for versors, subspaces, products of states and nonlinear functions, against NuGApy.
mod common;
use std::rc::Rc;

use common::{matrix, replay, Case, Plain};
use nuga::calculus::spaces::{geodesic_exponential, parallel_transport, BivectorTangent, SimilitudeTangent, VectorTangent};
use nuga::filtering::*;
use nuga::geometry::{CGaGeometricSpace, CanonicalCGaGeometricSpace, WittCGaGeometricSpace, GeometryCalculus, MotionModel, PGaGeometricSpace, RigidVelocity, TransformationGroup};
use nuga::{mat, Mat, Result, Similitude, Space, Vector};

type Out<T> = Result<T>;
fn covariance<S: StateSpace>(g: &Gaussian<S>) -> Mat {
    g.covariance().matrix().unwrap()
}
fn gaussian<S: StateSpace>(g: &Gaussian<S>) -> Vec<f64>
where
    S::State: Plain,
{
    (g.mean(), covariance(g)).plain()
}
fn scalars(r: &UpdateResult) -> Vec<f64> {
    vec![r.normalized_innovation_squared(), r.log_likelihood, r.is_accepted as u8 as f64, r.is_converged as u8 as f64]
}
fn update_parts(r: &UpdateResult) -> Vec<f64> {
    (&r.innovation, scalars(r)).plain()
}
fn vectors(c: &Case, key: &str) -> Vec<Vector> {
    c.get(key).as_array().unwrap().iter().map(|v| Vector::from_vec(common::flat(v))).collect()
}
fn check(c: &Case, key: &str, tolerance: f64, f: impl FnOnce() -> Out<Vec<f64>>) {
    if c.expects(key) {
        c.check_result(key, f(), tolerance);
    }
}

/// The spaces of the motors, with the image of a point.
trait Model: MotionModel + 'static {
    fn image(&self, x: &SimilitudeTangent, u: &Vector) -> Out<VectorTangent>;
}
impl Model for PGaGeometricSpace {
    fn image(&self, x: &SimilitudeTangent, u: &Vector) -> Out<VectorTangent> {
        GeometryCalculus::new(self, x.count()).decode_point(&x.map_subspace(&self.point(u.as_slice(), 1.0)?)?)
    }
}
impl Model for CGaGeometricSpace {
    fn image(&self, x: &SimilitudeTangent, u: &Vector) -> Out<VectorTangent> {
        Ok(GeometryCalculus::new(self, x.count()).decode_ipns_hyper_sphere(&x.map_subspace(&self.point(u.as_slice(), 1.0)?)?)?.0)
    }
}

fn versors(c: &Case) {
    let n = c.integer("n");
    let group: TransformationGroup = c.text("group").parse().unwrap_or(TransformationGroup::Rigid);
    let side: ErrorSide = c.text("side").parse().unwrap();
    match c.text("model") {
        "euclidean" => {
            let e = Space::euclidean(n).unwrap();
            check_versors(c, &VersorStates::new(&e).with_error_side(side), &e.identity_similitude(1.0).unwrap());
        }
        "pga" => motors(c, &PGaGeometricSpace::create(n).unwrap(), group, side),
        "witt" => motors(c, &WittCGaGeometricSpace::create(n).unwrap(), group, side),
        _ => motors(c, &CanonicalCGaGeometricSpace::create(n).unwrap(), group, side),
    }
}
/// The state space itself. Returns the start of the filters.
fn check_versors<S: VersorGroup + 'static>(c: &Case, s: &S, one: &Similitude) -> (Similitude, Gaussian<S>) {
    let (d, d2, rates) = (c.vector("d"), c.vector("d2"), c.matrix("rates"));
    let x = s.move_by(one, &c.vector("x0")).unwrap();
    let y = s.move_by(&x, &d).unwrap();
    let a = Gaussian::new(s.clone(), x.clone(), &c.matrix("p")).unwrap();
    let b = Gaussian::new(s.clone(), s.move_by(&x, &d2).unwrap(), &c.matrix("p2")).unwrap();
    let other = if s.side() == Some(ErrorSide::Body) { ErrorSide::World } else { ErrorSide::Body };
    let r = |key: &str, f: &dyn Fn() -> Out<Vec<f64>>| check(c, key, if key == "fuse" { 1e-7 } else { 1e-9 }, f);
    r("x", &|| Ok(x.plain()));
    r("y", &|| Ok(y.plain()));
    r("difference", &|| Ok(s.difference(&x, &y)?.plain()));
    r("adjoint", &|| Ok(s.adjoint_matrix(&x)?.plain()));
    r("commutator", &|| Ok(s.commutator_matrix(&d).plain()));
    r("move_derivative", &|| Ok(s.move_derivative(&x, &d)?.plain()));
    r("start_derivative", &|| Ok(s.start_derivative(&x, &d)?.plain()));
    r("with_rates", &|| Ok(s.with_rates(&x, &rates)?.plain()));
    r("read_rates", &|| Ok(s.read_rates(&s.with_rates(&x, &rates)?)?.1.plain()));
    r("other_side", &|| Ok(gaussian(&a.with_side(other)?)));
    r("compose", &|| Ok(gaussian(&a.compose(&b)?)));
    r("inverse", &|| Ok(gaussian(&a.inverse()?)));
    r("fuse", &|| Ok(gaussian(&a.fuse(&b)?)));
    r("log_density", &|| Ok(vec![a.log_density(&y)?]));
    r("moved", &|| Ok(gaussian(&a.moved(&d)?)));
    (x, a)
}
fn motors<G: Model>(c: &Case, g: &G, group: TransformationGroup, side: ErrorSide) {
    let s = MotorStates::new(g, group).unwrap().with_error_side(side);
    let one = s.change_versor(&Vector::zeros(s.dimension())).unwrap();
    let (x, a) = check_versors(c, &s, &one);
    let (n, d) = (c.integer("n"), c.vector("d"));
    let (v, mut z, body) = (vectors(c, "v"), vectors(c, "z"), vectors(c, "body"));
    z[1][0] = f64::NAN;
    let (noise, q) = (c.matrix("noise"), c.matrix("q"));
    let known = group != TransformationGroup::Similarity;
    let seen = |i: usize, inverse: bool, value: &Vector, noise: &Mat| {
        let (g, u) = (g.clone(), v[i].clone());
        let f = move |t: &SimilitudeTangent| Ok(Numbers::from(&if inverse { g.image(&t.get_inverse()?, &u)? } else { g.image(t, &u)? }));
        let m = StateMeasurement::numbers(f, value.as_slice(), noise).unwrap();
        if known { m.with_invariant_side(if inverse { ErrorSide::Body } else { ErrorSide::World }) } else { m }
    };
    let landmark = |i: usize| seen(i, false, &z[i], &noise);
    let step = Rc::new(s.change_versor(&c.vector("d2")).unwrap());
    let moved = || {
        let step = step.clone();
        move |t: &SimilitudeTangent| t.compose(&*step)
    };
    let run = |mode: UpdateMode| -> Out<(KalmanFilter<_>, Vec<f64>)> {
        let mut f = KalmanFilter::new(a.clone()).with_mode(mode);
        let mut out = update_parts(&f.update(&seen(0, true, &body[0], &noise))?);
        out.extend(update_parts(&f.update(&landmark(1))?));
        f.predict(moved(), &q)?;
        out.extend(update_parts(&f.update_with(&landmark(2), mode, Some(0.999999))?));
        out.extend(gaussian(f.estimate()));
        out.push(f.log_likelihood());
        Ok((f, out))
    };
    for mode in ["iterated", "single_step", "invariant", "unscented", "quadrature"] {
        check(c, mode, 1e-7, || Ok(run(mode.parse()?)?.1));
    }
    let path = |p: Vec<Gaussian<MotorStates<G>>>| p.iter().flat_map(gaussian).collect::<Vec<f64>>();
    let f = run(UpdateMode::Iterated).unwrap().0;
    check(c, "smooth", 1e-7, || Ok(path(f.smooth()?)));
    check(c, "backward", 1e-7, || Ok(path(f.smooth_with(0, 1e-9)?)));
    check(c, "unscented_step", 1e-7, || {
        let mut f = KalmanFilter::new(a.clone());
        f.predict_unscented(moved(), &q)?;
        f.update(&landmark(0))?;
        Ok(path(f.smooth()?))
    });
    let at = |scale: f64, i: usize| {
        let x = s.with_rates(&s.move_by(&x, &(&d * scale)).unwrap(), &Mat::zeros(s.dimension(), 0)).unwrap();
        g.image(&x, &v[i]).unwrap().value().clone()
    };
    check(c, "unknown_start", 1e-6, || {
        let mut f = KalmanFilter::new(Gaussian::new(s.clone(), x.clone(), Covariance::unknown_all(s.dimension()))?);
        for i in [0, 2, 3] {
            f.update(&seen(i, false, &at(0.5, i), &noise))?;
        }
        Ok(gaussian(f.estimate()))
    });
    check(c, "exact", 1e-7, || {
        let mut f = KalmanFilter::new(a.clone());
        f.update(&seen(0, false, &at(0.1, 0), &Mat::zeros(n, n)))?;
        Ok(gaussian(f.estimate()))
    });
    check(c, "prior_fit", 1e-7, || {
        let pick = |x: &[Vector]| mat::column_stack(&[x[0].clone(), x[2].clone(), x[3].clone()], n);
        let fit = nuga::estimation::TransformationFit::new(g, group)?.with_prior(&a.with_side(ErrorSide::Body)?)?;
        let r = fit.points(&pick(&v), &pick(&z), Some(&[30.0; 3]), None)?;
        Ok((r.transformation, r.residuals).plain())
    });
    let linear = if group == TransformationGroup::Rotation { Vector::zeros(n) } else { Vector::from_fn(n, |i, _| (i + 1) as f64) };
    let mut angular = Mat::zeros(n, n);
    if group != TransformationGroup::Translation {
        for i in 1..n {
            angular[(i, i - 1)] = 1.0;
            angular[(i - 1, i)] = -1.0;
        }
    }
    let scale = if known { 0.0 } else { 0.3 };
    check(c, "change_of", 1e-9, || Ok(s.change(&RigidVelocity::new(linear, angular, scale)?)?.plain()));
    let u = s.velocity(&d);
    check(c, "velocity_of", 1e-9, || Ok((u.linear, (u.angular, u.scale)).plain()));
    let turns = if group == TransformationGroup::Translation { 0.0 } else { 0.2 };
    check(c, "covariance_of", 1e-9, || Ok(s.covariance(0.5, turns, 0.1)?.matrix()?.plain()));
}

fn spread<S: StateSpace>(g: &Gaussian<S>) -> Vec<f64> {
    mat::eigvalsh(&covariance(g))
}
fn subspaces(c: &Case) {
    let (n, k) = (c.integer("n"), c.integer("k"));
    let e = if c.get("is_euclidean").as_bool().unwrap() { Space::euclidean(n) } else { Space::sylvester_from_metric(&c.matrix("metric")) }.unwrap();
    let s = SubspaceStates::new(&e, k).unwrap();
    let u = c.vector("u");
    let b: Vec<_> = c.matrices("w").iter().map(|w| e.bivector(w).unwrap()).collect();
    let x = e.subspace(&c.matrix("v").transpose(), 1.0, false).unwrap();
    let y = s.aligned(&e.subspace(&c.matrix("v2").transpose(), 1.0, false).unwrap(), &x).unwrap();
    let start = Gaussian::new(s.clone(), x.clone(), 0.04).unwrap();
    let part = |g: &Gaussian<SubspaceStates>| (g.mean(), spread(g)).plain();
    let way = s.change_coordinates(&x, &b[0]).unwrap();
    check(c, "move", 1e-8, || Ok(s.move_by(&x, &way)?.plain()));
    check(c, "transported", 1e-8, || Ok(part(&start.moved(&way)?)));
    check(c, "distance", 1e-8, || Ok(vec![start.distance(&y)?]));
    let mut f = KalmanFilter::new(start);
    let near = |y| Gaussian::new(s.clone(), y, 0.02).unwrap();
    let mut steps = scalars(&f.update(&StateMeasurement::new::<SubspaceStates>(|x: &nuga::calculus::spaces::SubspaceTangent| Ok(x.clone()), near(y.clone()))).unwrap());
    let turn = b[1].exp().unwrap();
    f.predict(move |t| turn.with_rates(t.count())?.map_subspace(t), 0.01).unwrap();
    let along = move |t: &nuga::calculus::spaces::SubspaceTangent| {
        let v = t.project_vector(&u)?;
        Ok(Numbers::from_jets(&[v.inner_product(&u)?]))
    };
    steps.extend(scalars(&f.update(&StateMeasurement::numbers(along, &[c.number("number")], 0.01).unwrap()).unwrap()));
    check(c, "steps", 1e-7, || Ok(steps));
    check(c, "estimate", 1e-7, || Ok(part(f.estimate())));
    check(c, "smooth", 1e-7, || Ok(f.smooth()?.iter().flat_map(part).collect()));
    let ms = SubspaceMotionStates::new(&e, k).unwrap();
    let mut h = KalmanFilter::new(Gaussian::new(ms, (x.clone(), b[1].clone()), 0.05).unwrap());
    let target = s.move_by(&x, &(s.change_coordinates(&x, &b[1]).unwrap() * 0.5)).unwrap();
    h.predict(|(blade, v): &(_, BivectorTangent)| Ok((geodesic_exponential(blade, &v.times(0.5)?)?, parallel_transport(blade, &v.times(0.5)?, v)?)), 0.01).unwrap();
    let seen = near(s.aligned(&y, &target).unwrap());
    let s2 = s.clone();
    let m = StateMeasurement::new::<SubspaceStates>(move |t: &(nuga::calculus::spaces::SubspaceTangent, BivectorTangent)| s2.aligned_tangent(&t.0, &target), seen);
    let r = h.update(&m).unwrap();
    check(c, "motion_steps", 1e-7, || Ok(scalars(&r)));
    check(c, "motion", 1e-7, || Ok(h.smooth()?.iter().flat_map(|g| (&g.mean().0, (g.mean().1.coefficients_matrix(), spread(g))).plain()).collect()));
}
trait Constant {
    fn with_rates(&self, count: usize) -> Out<SimilitudeTangent>;
}
impl Constant for Similitude {
    fn with_rates(&self, count: usize) -> Out<SimilitudeTangent> {
        nuga::calculus::spaces::constant(self, self.space(), count)
    }
}

fn mixed(c: &Case) {
    let g = PGaGeometricSpace::create(2).unwrap();
    let states = (MotorStates::rigid(&g).unwrap(), VectorStates::new(2));
    let (marks, z) = (vectors(c, "marks"), vectors(c, "z"));
    let x = states.0.move_by(&g.translation(&[0.0, 0.0]).unwrap(), &c.vector("x0")).unwrap();
    let mut f = KalmanFilter::new(Gaussian::new(states, (x, c.vector("bias")), &c.matrix("p")).unwrap());
    let shifted = |i: usize, value: &Vector| {
        let (g, u) = (g.clone(), marks[i].clone());
        let f = move |t: &(SimilitudeTangent, Numbers)| {
            let y = Numbers::from(&g.image(&t.0, &u)?);
            Numbers::new(y.value + &t.1.value, y.rates + &t.1.rates)
        };
        StateMeasurement::numbers(f, value.as_slice(), 0.05).unwrap()
    };
    let mut steps: Vec<f64> = (0..3).flat_map(|i| update_parts(&f.update(&shifted(i, &z[i])).unwrap())).collect();
    f.predict(|t| Ok(t.clone()), 0.02).unwrap();
    steps.extend(update_parts(&f.update(&shifted(0, &z[1])).unwrap()));
    check(c, "product_steps", 1e-7, || Ok(steps));
    check(c, "product", 1e-7, || Ok(gaussian(f.estimate())));
    check(c, "product_smooth", 1e-7, || Ok(f.smooth()?.iter().flat_map(gaussian).collect()));

    let start = Gaussian::vector(&c.list("polar_start"), &c.matrix("polar_p")).unwrap();
    let polar = |t: &Numbers| Ok(Numbers::from_jets(&[(t.jet(0).powi(2) + t.jet(1).powi(2)).sqrt(), t.jet(1).atan2(&t.jet(0))]));
    let step = |t: &Numbers| {
        let (x, y, v) = (t.jet(0), t.jet(1), t.jet(2));
        Ok(Numbers::from_jets(&[x + &v * 0.5, y + &v * &v * 0.1, v * 0.9]))
    };
    let noise = || Covariance::from_matrix(&mat::diag(&Vector::from_vec(vec![0.01, 0.001]))).unwrap();
    for name in ["iterated", "single_step", "unscented", "quadrature"] {
        check(c, name, 1e-7, || {
            let mode = name.parse()?;
            let mut h = KalmanFilter::new(start.clone()).with_mode(mode);
            let seen = |x: f64, y: f64| StateMeasurement::numbers(polar, &[x, y], noise()).unwrap();
            let mut out = update_parts(&h.update(&seen(2.4, 0.6))?);
            h.predict(step, 0.01)?;
            out.extend(update_parts(&h.update_with(&seen(9.0, -2.0), mode, Some(0.999))?));
            out.extend(update_parts(&h.update(&seen(2.6, f64::NAN))?));
            out.extend(gaussian(h.estimate()));
            out.extend(h.smooth()?.iter().flat_map(gaussian));
            Ok(out)
        });
    }
    check(c, "quadrature_step", 1e-7, || {
        let mut h = KalmanFilter::new(start.clone());
        h.predict_quadrature(step, 0.01, 4)?;
        Ok(gaussian(h.estimate()))
    });
    let to = VectorStates::new(2);
    check(c, "map_gaussian", 1e-7, || Ok(gaussian(&start.map_numbers(polar, ())?)));
    check(c, "map_unscented", 1e-7, || Ok(gaussian(&start.map_unscented(&to, polar, (), 0.0)?)));
    check(c, "map_quadrature", 1e-7, || Ok(gaussian(&start.map_quadrature(&to, polar, (), 4)?)));
    let _ = matrix;
}

#[test]
fn state_filters() {
    replay("state_filters", |c| match c.text("kind") {
        "versors" => versors(c),
        "subspaces" => subspaces(c),
        _ => mixed(c),
    });
}
