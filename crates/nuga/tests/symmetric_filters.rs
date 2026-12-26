//! Modes of groups, causal passivity and margins, and the filters for symmetric systems and polyphase signals against NuGApy.
mod common;
use common::*;
use nuga::filtering::*;
use nuga::geometry::{CanonicalCGaGeometricSpace, MotionModel, PGaGeometricSpace, TransformationGroup};
use nuga::rng::Rng;
use nuga::symmetry::commutant::cyclic_with_quarter_turn_and_conjugation_decomposition;
use nuga::symmetry::groups::{dual_three_phase, phase_permutations, quarter_turn};
use nuga::symmetry::*;
use nuga::{mat, Mat, Vector};
use std::sync::Arc;

fn group_of(c: &Case) -> Group {
    Arc::new(FiniteMatrixGroup::new("G", c.matrices("generators")).unwrap())
}
fn sizes(modes: &ModeDecomposition) -> Vec<Vec<usize>> {
    modes.modes().iter().map(|m| vec![m.kind() as usize, m.irrep_dimension(), m.multiplicity()]).collect()
}
fn parts(a: &[Complex]) -> Vec<f64> {
    a.iter().map(|z| z.re).chain(a.iter().map(|z| z.im)).collect()
}
fn cparts(a: &CMat) -> (Mat, Mat) {
    (a.map(|z| z.re), a.map(|z| z.im))
}
fn stacks(a: &[CMat]) -> (Vec<Mat>, Vec<Mat>) {
    a.iter().map(cparts).unzip()
}
fn finite(x: f64) -> f64 {
    if x.is_finite() { x } else { 1e99f64.copysign(x) }
}
fn matrix_of(p: &Covariance) -> Mat {
    p.matrix().unwrap()
}
fn summary(g: &Gaussian<VectorStates>) -> (Vector, Mat) {
    (g.mean().clone(), matrix_of(g.covariance()))
}
fn row(a: &Mat, i: usize) -> Vec<f64> {
    a.row(i).iter().copied().collect()
}

fn modes(c: &Case) {
    let (g, a) = (group_of(c), c.matrix("a"));
    let m = ModeDecomposition::new(g.clone()).unwrap();
    c.check("kinds", sizes(&m), 0.0);
    c.check("dimension", m.class_dimension(), 0.0);
    c.check("projectors", m.modes().iter().map(Mode::projector).collect::<Vec<_>>(), 1e-10);
    c.check("nearest", m.operator(&m.blocks(&a)), 1e-10);
    c.check("average", g.average(&a).unwrap(), 1e-12);
    c.check("defect", m.defect(&a), 1e-10);
    c.check("traces", m.modes().iter().map(|x| parts(&[x.block(&a).trace()])).collect::<Vec<_>>(), 1e-10);
    c.check("subspaces", invariant_subspaces(&g).unwrap().iter().map(|b| b.ncols()).collect::<Vec<_>>(), 0.0);
    c.check("average_covariance", matrix_of(&average_covariance(&(&a * a.transpose()), &*g).unwrap()), 1e-12);
    for x in m.modes() {
        let (b, v) = (x.block(&a), mat::col(&a, 0));
        assert!((x.block_of(&x.coefficients(&a)).unwrap() - &b).norm() < 1e-12);
        assert!((x.block(&x.operator(&b)) - &b).norm() < 1e-12);
        assert!((x.mode_vector(&x.mode_coordinates(&v)) - x.projector() * &v).norm() < 1e-12);
        assert_eq!(b.shape(), (x.block_size(), x.block_size()));
    }
}
fn named(c: &Case) {
    let g = match c.text("group") {
        "permutations4" => phase_permutations(4),
        "dual" => dual_three_phase(false),
        "dual_reciprocal" => dual_three_phase(true),
        _ => quarter_turn(2),
    }
    .unwrap();
    let (m, a) = (ModeDecomposition::new(g.clone()).unwrap(), c.matrix("a"));
    c.check("kinds", sizes(&m), 0.0);
    c.check("average", g.average(&a).unwrap(), 1e-12);
    c.check("nearest", m.operator(&m.blocks(&a)), 1e-10);
    c.check("projectors", m.modes().iter().map(Mode::projector).collect::<Vec<_>>(), 1e-10);
}
fn conjugation(c: &Case) {
    let list = |n| cyclic_with_quarter_turn_and_conjugation_decomposition(n).iter().map(|x| vec![x.kind as usize, x.irrep_dimension, x.multiplicity]).collect::<Vec<_>>();
    c.check("parts", (3..7).map(list).collect::<Vec<_>>(), 0.0);
}

fn filter(c: &Case) {
    let (g, n) = (group_of(c), group_of(c).dimension());
    let [f, q, r, h, p, z] = ["f", "q", "r", "h", "p", "z"].map(|k| c.matrix(k));
    let start = if c.get("lost").as_bool().unwrap() { Covariance::unknown_all(n) } else { Covariance::from_matrix(&p).unwrap() };
    let mut k = SymmetricKalmanFilter::new(&g, &c.list("mean"), &start).unwrap();
    let mut results = vec![];
    for i in 0..4 {
        if i > 0 {
            k.predict_with_offset(&f, &q, &c.list("offset")).unwrap();
        }
        let u = k.update(&row(&z, i), &h, &r, (i == 2).then_some(0.5)).unwrap();
        results.push(((&u.innovation, (u.normalized_innovation_squared(), u.degrees_of_freedom())), (u.log_likelihood, u.is_accepted)).plain());
    }
    c.check("results", results, 1e-9);
    c.check("mean", k.mean(), 1e-10);
    c.check("covariance", matrix_of(&k.covariance()), 1e-10);
    c.check("log_likelihood", k.log_likelihood(), 1e-10);
    c.check("smooth", k.smooth().unwrap().iter().map(summary).collect::<Vec<_>>(), 1e-9);
    let s = symmetric_steady_state(&g, &f, &q, &h, &r, 1e-9).unwrap();
    c.check("steady", (vec![matrix_of(&s.prediction), matrix_of(&s.estimate), s.gain, s.closed_loop], s.is_stable), 1e-9);
    c.check_result("bad_noise", k.predict(&f, &mat::diag(&Vector::from_fn(n, |i, _| i as f64 + 1.0))).map(|_| 0.0), 0.0);
    c.check_result("bad_matrix", k.predict(&mat::triu(&Mat::from_element(n, n, 1.0), 0), &q).map(|_| 0.0), 0.0);
    c.check("filters", k.small_filters().unwrap().len(), 0.0);
}
fn covariances(c: &Case) {
    let g = c.matrices("generators");
    let shift: Group = Arc::new(FiniteMatrixGroup::new("shift", vec![g[0].clone()]).unwrap());
    let wide: Group = Arc::new(FiniteMatrixGroup::new("dihedral", g).unwrap());
    let [x, f, h, q, r, six] = ["x", "f", "h", "q", "r", "six"].map(|k| c.matrix(k));
    let test = |t: SymmetryTest| vec![t.statistic, t.degrees_of_freedom as f64, t.p_value];
    c.check("shares", symmetry_shares(&q, &[&*shift, &*wide]).unwrap(), 1e-12);
    c.check("circularity", circularity_coefficients(&Covariance::from_matrix(&six).unwrap()).unwrap(), 1e-10);
    c.check("estimate", matrix_of(&estimate_symmetric_covariance(&x, &*shift, None).unwrap()), 1e-12);
    c.check("test", test(symmetry_test(&x, &shift, None).unwrap()), 1e-10);
    c.check("test_mean", test(symmetry_test(&x, &wide, Some(&Vector::zeros(3))).unwrap()), 1e-10);
    let a = averaged_filter_report(&*shift, &*shift, &f, &q, &h, &r).unwrap();
    let matrices = vec![matrix_of(&a.actual), matrix_of(&a.averaged.prediction), matrix_of(&a.optimal.prediction)];
    c.check("report", (matrices, (a.total_variance(), a.loss())), 1e-10);
    c.check_result("few", symmetry_test(&mat::row_range(&x, 0, 3), &shift, None).map(test), 0.0);
    let p = symmetry_test_with(&x, &shift, None, 200, &mut Rng::new(1)).unwrap().p_value;
    assert!(p > 0.0 && p <= 1.0);
}

fn tracked(model: PolyphaseModel, x: &Mat, lost: &[(usize, usize)]) -> Vec<f64> {
    let (mut k, mut y) = (PolyphaseTracker::new(model).unwrap(), x.clone());
    for i in lost {
        y[*i] = f64::NAN;
    }
    let mut out: Vec<f64> = (0..y.nrows()).map(|i| k.update(&row(&y, i), None).unwrap().normalized_innovation_squared()).collect();
    let e = k.estimate();
    let (ph, q) = e.phase_phasors(1.0, 0);
    let (now, turned) = (parts(&e.phasors()), parts(&e.synchronous_phasors()));
    out.push(e.time);
    out.extend([now, turned, e.amplitudes(), e.amplitude_deviations(), e.frequencies(), e.frequency_deviations(), e.phase_values().plain(), parts(&ph)].concat());
    out.extend(matrix_of(&q).plain());
    out.push(k.log_likelihood());
    out.extend(k.smooth().unwrap().iter().step_by(8).flat_map(|s| (&s.mean, matrix_of(&s.covariance)).plain()));
    out
}
fn tracker(c: &Case) {
    let x = c.matrix("x");
    let components = |key: &str| -> Vec<PolyphaseComponent> {
        c.list(key).chunks(3).map(|p| PolyphaseComponent { sequence: p[0] as i64, harmonic: p[1], tone: p[2] as usize }).collect()
    };
    let model = |f: f64| PolyphaseModel::new(2000.0, &[f], 3, 4e-4, 0.01).unwrap();
    let lost: Vec<(usize, usize)> = c.list("gone").chunks(2).map(|p| (p[0] as usize, p[1] as usize)).collect();
    c.check("known", tracked(model(50.0), &x, &[]), 1e-8);
    c.check("missing", tracked(model(50.0).with_components(&components("components")).unwrap(), &x, &lost), 1e-8);
    let m = model(51.0).with_components(&components("components")).unwrap().with_unknown_frequency(&[2.0], &[0.1]);
    c.check("unknown", tracked(m, &mat::row_range(&x, 0, 20), &[(7, 1)]), 1e-6);
    let start: Vec<Complex> = c.list("start").chunks(2).map(|z| Complex::new(z[0], z[1])).collect();
    c.check("start", tracked(model(50.0).with_start(&start, 0.1).unwrap(), &mat::row_range(&x, 0, 10), &[]), 1e-9);
    let model = PolyphaseModel::new(2000.0, &[50.0], 5, 4e-4, 0.01).unwrap().with_components(&components("wide")).unwrap();
    let (mut k, mut y) = (PolyphaseTracker::new(model).unwrap(), c.matrix("x5"));
    y[(30, 2)] = f64::NAN;
    assert!(k.uses_modes());
    k.track(&y, None).unwrap();
    let e = k.estimate();
    c.check("modes", ((&e.mean, e.covariance.deviations()), (k.log_likelihood(), &k.smooth().unwrap()[3].mean)), 1e-8);
}

fn markers<G: MotionModel>(c: &Case, model: &G) {
    let markers: Vec<Vector> = c.matrix("markers").row_iter().map(|r| r.transpose()).collect();
    let kinds: Option<Vec<i64>> = c.has("kinds").then(|| c.list("kinds").iter().map(|k| *k as i64).collect());
    let group: TransformationGroup = c.text("group").parse().unwrap();
    let (y, p) = (PoseSymmetry::new(&MotorStates::new(model, group).unwrap(), &markers, kinds.as_deref()).unwrap(), c.matrix("p"));
    c.check("count", y.rotations.len(), 0.0);
    c.check("center", &y.center, 1e-13);
    c.check("to_center", &y.to_center, 1e-13);
    c.check("pattern", &y.pattern, 0.0);
    c.check("defect", y.defect(&p).unwrap(), 1e-10);
    c.check("average", matrix_of(&y.average(&p).unwrap()), 1e-10);
    let mut found = sizes(&y.modes);
    found.sort();
    c.check("kinds", found, 0.0);
    let middle = markers.iter().sum::<Vector>() / markers.len() as f64;
    let turns = marker_symmetries(&markers.iter().map(|m| m - &middle).collect::<Vec<_>>(), kinds.as_deref(), 1e-9).unwrap();
    c.check("sum", turns.iter().sum::<Mat>(), 1e-10);
}

fn frame(c: &Case) {
    let [f, q, r, h, z, p] = ["f", "q", "r", "h", "z", "p"].map(|k| c.matrix(k));
    let turn = frame_rotation(0.3, 1);
    let run = |is_steady: bool| {
        let mut k = RotatingFrameFilter::new(&c.list("mean"), &p, FilterStep::new(&f, &q, &h, &r).unwrap(), &turn, &turn).unwrap();
        if is_steady {
            k = k.with_steady_gain().unwrap();
        }
        let mut out = vec![];
        for i in 0..6 {
            k.predict_with_offset(&c.list("c")).unwrap();
            let mut y = row(&z, i);
            if !is_steady && i == 3 {
                y[0] = f64::NAN;
            }
            let u = k.update(&y, None).unwrap();
            out.extend((&u.innovation, u.log_likelihood).plain());
        }
        out.push(k.log_likelihood());
        out.extend((summary(&k.estimate()), (summary(&k.frame_estimate()), k.frame())).plain());
        if !is_steady {
            out.extend(k.smooth().unwrap().iter().flat_map(|g| summary(g).plain()));
        }
        out
    };
    c.check("optimal", run(false), 1e-10);
    c.check("steady", run(true), 1e-10);
    c.check("mirror", mirror_parts(&p, &complex_structure(p.nrows() / 2)), 1e-13);
}
fn spectra(c: &Case) {
    let [f, h, q, r] = ["f", "h", "q", "r"].map(|k| c.matrix(k));
    let period = c.integer("period");
    let s = state_space_spectrum(&f, &q, period, &h).unwrap();
    let w = wiener_filter(&s, &vec![r.map(|x| Complex::new(x, 0.0)); period]).unwrap();
    c.check("spectrum", stacks(&s), 1e-11);
    c.check("kernel", w.operator.taps(), 1e-10);
    c.check("error", stacks(&w.error_spectrum), 1e-10);
    c.check("error_covariance", w.error_covariance(), 1e-10);
    let response = SteadyResponse::new(FilterStep::new(&f, &q, &h, &r).unwrap()).unwrap();
    let angles = c.list("angles");
    let list = |run: &dyn Fn(f64) -> nuga::Result<CMat>| angles.iter().map(|a| run(*a).unwrap()).collect::<Vec<_>>();
    c.check("filter", stacks(&list(&|a| response.filter(a))), 1e-10);
    c.check("prediction", stacks(&list(&|a| response.prediction(a))), 1e-10);
    c.check("smoother", stacks(&list(&|a| response.smoother(a))), 1e-10);
    let modes = ModeDecomposition::new(group_of(c)).unwrap();
    let blocks: Vec<Vec<CMat>> = list(&|a| response.filter(a)).iter().map(|t| response.mode_blocks(t, &modes)).collect();
    let traces = (0..modes.modes().len()).map(|i| parts(&blocks.iter().map(|b| b[i].trace()).collect::<Vec<_>>()));
    c.check("blocks", traces.collect::<Vec<_>>(), 1e-10);
}
fn ellipse(c: &Case) {
    let z = c.matrix("z");
    let e = UncertainEllipse::new(&(0..z.ncols()).map(|i| Complex::new(z[(0, i)], z[(1, i)])).collect::<Vec<_>>(), &c.matrix("p")).unwrap();
    c.check("axes", (e.semi_major, e.semi_minor), 1e-12);
    c.check("axes_covariance", matrix_of(&e.axes_covariance), 1e-12);
    c.check("deviations", [e.phase_deviation, e.direction_deviation, e.tilt_deviations[0], e.tilt_deviations[1]].map(finite).to_vec(), 1e-10);
    c.check("flags", (e.has_axes, e.has_plane), 0.0);
    if c.expects("frame") {
        c.check("frame", (e.phase, (&e.major_axis, &e.minor_axis)), 1e-12);
    }
    if c.expects("sense") {
        c.check("sense", (e.turning_sense().unwrap() as f64, e.sense_probability()), 1e-12);
    }
    if c.expects("normal") {
        c.check("normal", (e.plane_normal().unwrap(), matrix_of(&e.normal_covariance().unwrap())), 1e-12);
    }
}

fn model_of(c: &Case) -> StateSpaceModel {
    let [a, b, h, d] = ["a", "b", "c", "d"].map(|k| c.matrix(k));
    StateSpaceModel::new(&a, &b, &h, &d, c.has("is_discrete") && c.get("is_discrete").as_bool().unwrap()).unwrap()
}
fn passive_parts(p: CausalPassivity) -> Vec<(f64, bool)> {
    p.modes.iter().map(|m| (finite(m.margin), m.is_passive)).collect()
}
fn passive(c: &Case) {
    let m = model_of(c);
    c.check("passivity", passive_parts(m.passivity().unwrap()), 1e-9);
    c.check("response", cparts(&m.response(0.7).unwrap()), 1e-12);
    c.check_result("storage", m.storage(), 1e-9);
    if c.expects("frequency") {
        c.check("frequency", finite(m.passivity().unwrap().worst().frequency.abs()), 1e-5);
    }
    if c.expects("discretized") {
        let d = m.discretized(3.0).unwrap();
        c.check("discretized", [d.a(), d.b(), d.c(), d.d()].map(|x| cparts(x).0).to_vec(), 1e-12);
    }
}
fn margin(c: &Case) {
    let (a, is_discrete) = (c.matrix("a"), c.get("is_discrete").as_bool().unwrap());
    let has_group = !c.get("generators").as_array().unwrap().is_empty();
    let m = if has_group { StabilityMargin::with_symmetry(&a, group_of(c), is_discrete, 1e-9) } else { StabilityMargin::new(&a, is_discrete) }.unwrap();
    c.check("modes", m.modes.iter().map(|x| (x.margin, x.eigenvalue_margin)).collect::<Vec<_>>(), 1e-9);
    c.check("margin", ((m.margin(), m.eigenvalue_margin()), m.is_stable()), 1e-9);
    let size = m.smallest_perturbation().map(|z| z.norm()).norm();
    c.check("size", if m.is_stable() { size } else { 0.0 }, 1e-9);
}

#[test]
fn symmetric_filters() {
    replay("symmetric_filters", |c| match c.text("kind") {
        "modes" => modes(c),
        "named" => named(c),
        "conjugation" => conjugation(c),
        "filter" => filter(c),
        "covariances" => covariances(c),
        "tracker" => tracker(c),
        "markers" if c.text("model") == "pga" => markers(c, &PGaGeometricSpace::create(c.integer("n")).unwrap()),
        "markers" => markers(c, &CanonicalCGaGeometricSpace::create(c.integer("n")).unwrap()),
        "frame" => frame(c),
        "spectra" => spectra(c),
        "ellipse" => ellipse(c),
        "passive" => passive(c),
        "passive_group" => {
            c.check("passivity", passive_parts(model_of(c).mode_passivity(group_of(c), 1e-9).unwrap()), 1e-9);
            c.check("full", passive_parts(model_of(c).passivity().unwrap()), 1e-9);
        }
        _ => margin(c),
    });
}
