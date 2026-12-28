//! Results that this crate, NuGApy and the C# library NuGA.NET must share.
//!
//! `fixtures/reference-values.json` is written by the C# test `NuGA.NET.Tests/CrossLanguage/ReferenceValueTests.cs` and
//! is the same file as in NuGApy. It holds the inputs and the C# results; every value is a list of rows. A complex value
//! has its real rows first, then its imaginary rows.
use nuga::algebra::{GeometricAlgebra, Multivector};
use nuga::calculus::{curl, divergence, gradient, integration::IntegrationDomain, vector_derivative, MultivectorJet, Part, ScalarJet, Variable};
use nuga::forms::DifferentialForm;
use nuga::geometry::cga::CanonicalCGaGeometricSpace;
use nuga::estimation::{fit_outermorphism, MapFitData, MapFitOptions, ProjectiveMapFit};
use nuga::filtering::{ExtendedPoseStates, Frame, Gaussian, InertialFilter, KalmanFilter, MotorMeasurements, MotorStates, RobustLoss, StateSpace, VersorGroup};
use nuga::geometry::PGaGeometricSpace;
use nuga::linalg::{DualQuaternion, Quaternion};
use nuga::mat::to_row_vec;
use nuga::symmetry::kernels::{to_complex, CMat, CVector, Complex};
use nuga::symmetry::{self as sym, dihedral, groups, steered, transforms, SymmetryGroup};
use nuga::{BilinearForm, Mat, OuterDerivation, Outermorphism, Space, Subspace, Vector};
use serde_json::Value;
use std::collections::BTreeMap;
use std::sync::Arc;

type Values = BTreeMap<String, Mat>;

fn load(name: &str) -> (Values, Values) {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../fixtures/reference-values.json");
    let document: Value = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    let part = |key: &str| {
        let matrix = |v: &Value| {
            let rows = v.as_array().unwrap();
            Mat::from_fn(rows.len(), rows[0].as_array().unwrap().len(), |i, j| rows[i][j].as_f64().unwrap())
        };
        document[name][key].as_object().unwrap().iter().map(|(k, v)| (k.clone(), matrix(v))).collect()
    };
    (part("Inputs"), part("Outputs"))
}

fn row(v: &[f64]) -> Mat {
    Mat::from_row_slice(1, v.len(), v)
}
fn scalar(x: f64) -> Mat {
    row(&[x])
}
fn quaternion(q: Quaternion) -> Mat {
    row(&q.to_array())
}
fn dual(q: DualQuaternion) -> Mat {
    Mat::from_row_slice(2, 4, &[q.real.to_array(), q.dual.to_array()].concat())
}
fn stacked(m: &CMat) -> Mat {
    Mat::from_fn(2 * m.nrows(), m.ncols(), |i, j| if i < m.nrows() { m[(i, j)].re } else { m[(i - m.nrows(), j)].im })
}
fn stacked_row(v: &CVector) -> Mat {
    stacked(&CMat::from_row_slice(1, v.len(), v.as_slice()))
}
fn projector(q: &Mat) -> Mat {
    q * q.transpose()
}
fn row3(m: &Mat) -> [f64; 3] {
    [m[0], m[1], m[2]]
}

fn check(expected: &Values, results: Vec<(&str, Mat)>) {
    check_within(expected, results, 1e-10);
}
fn check_within(expected: &Values, results: Vec<(&str, Mat)>, tolerance: f64) {
    let names: Vec<&str> = expected.keys().map(String::as_str).collect();
    let mut found: Vec<&str> = results.iter().map(|r| r.0).collect();
    found.sort_unstable();
    assert_eq!(names, found);
    for (name, actual) in results {
        let e = &expected[name];
        assert_eq!(actual.shape(), e.shape(), "{name}");
        let error = (&actual - e).amax();
        assert!(error <= tolerance * e.amax().max(1.0), "{name}: {error:e}");
    }
}

#[test]
fn quadratic_spaces() {
    for family in ["canonical", "euclidean", "witt", "degenerate", "sylvester"] {
        let (i, outputs) = load(&format!("space-{family}"));
        let [p, q, r] = row3(&i["signature"]).map(|x| x as usize);
        let space = match family {
            "euclidean" => Space::euclidean(p),
            "witt" => Space::witt(p, q),
            "sylvester" => Space::sylvester_from_metric(&i["metric"]),
            _ => Space::canonical_from_signature(p, q, r, None),
        }
        .unwrap();
        assert_eq!(space.signature(), (p, q, r));
        let x = Vector::from_vec(to_row_vec(&i["x"]));
        let plane = space.subspace(&i["a"], 1.5, false).unwrap();
        let bivector = space.bivector(&i["c"]).unwrap();
        let isometry = bivector.exp_as_matrix().unwrap();
        let similitude = space.similitude_from_bivector(&bivector, 2.0).unwrap();
        let outer = plane.ga_op(&space.subspace(&i["b"], 1.0, false).unwrap()).unwrap();
        let image = &isometry * &i["frame"];
        check(&outputs, vec![
            ("projection", row(plane.project_vector(&x).unwrap().as_slice())),
            ("plane_magnitude_squared", scalar(plane.magnitude_squared())),
            ("plane_matrix", plane.get_bivector_matrix().unwrap()),
            ("outer_projector", projector(outer.basis_matrix())),
            ("complement_projector", projector(plane.complement(1.0).unwrap().basis_matrix())),
            ("similarity", similitude.get_similarity_matrix().unwrap()),
            ("log", similitude.get_logarithm_bivector().unwrap().coefficients_matrix().clone()),
            ("frame_image", space.get_optimal_frame_isometry_matrix(&i["frame"], &image, None).unwrap() * &i["frame"]),
            ("exp", isometry),
        ]);
    }
}

#[test]
fn conformal_round() {
    let (i, outputs) = load("conformal-round");
    let cga = CanonicalCGaGeometricSpace::create(3).unwrap();
    let attitude = Space::euclidean(3).unwrap().subspace(&i["directions"], 1.0, false).unwrap();
    let blade = cga.opns_round(&row3(&i["center"]), &attitude, 1.3, 2.0).unwrap();
    let decoded = cga.decode_opns_round(&blade).unwrap();
    check(&outputs, vec![
        ("center", row(decoded.center.as_slice())),
        ("squared_radius", scalar(decoded.squared_radius)),
        ("magnitude_squared", scalar(blade.magnitude_squared())),
        ("attitude", cga.decode_opns_blade_cga_attitude(&blade).unwrap().get_bivector_matrix().unwrap()),
        ("point", row(cga.point(&row3(&i["point"]), 1.0).unwrap().to_vector().unwrap().as_slice())),
    ]);
}

#[test]
fn multivectors() {
    for name in ["canonical", "dense"] {
        let (i, outputs) = load(&format!("multivectors-{name}"));
        let ga = GeometricAlgebra::from_metric(&i["metric"]).unwrap();
        let [a, b] = ["a", "b"].map(|k| ga.multivector(&to_row_vec(&i[k])).unwrap());
        let dense = |m: nuga::Result<Multivector>| row(&m.unwrap().to_array(Some(4)).unwrap());
        check(&outputs, vec![
            ("gp", dense(a.gp(&b))), ("op", dense(a.op(&b))), ("lcp", dense(a.lcp(&b))), ("rcp", dense(a.rcp(&b))),
            ("fdp", dense(a.fdp(&b))), ("hip", dense(a.hip(&b))), ("cp", dense(a.cp(&b))), ("acp", dense(a.acp(&b))),
        ]);
    }
}

#[test]
fn quaternions() {
    let (i, outputs) = load("quaternions");
    let q = Quaternion::from_axis_angle(row3(&i["axis"]), 1.1).unwrap();
    let q2 = Quaternion::from_axis_angle(row3(&i["axis2"]), 2.3).unwrap();
    let v = row3(&i["v"]);
    check(&outputs, vec![
        ("q", quaternion(q)), ("product", quaternion(q * q2)), ("rotated", row(&q.rotate(v).unwrap())),
        ("first_then_second", row(&q.then(q2).rotate(v).unwrap())), ("slerp", quaternion(q.slerp(&q2, 0.3).unwrap())),
        ("yaw_pitch_roll", quaternion(Quaternion::from_yaw_pitch_roll(0.3, -0.5, 1.1))),
    ]);
    // the geometric spaces turn vectors as the quaternion does
    let cga = CanonicalCGaGeometricSpace::create(3).unwrap();
    let image = cga.euclidean_rotation_from_quaternion_3d(&q.into()).unwrap().map_vector(&cga.point(&v, 1.0).unwrap().to_vector().unwrap()).unwrap();
    assert!((row(&image.as_slice()[..3]) - &outputs["rotated"]).amax() < 1e-14);
}

#[test]
fn dual_quaternions() {
    let (i, outputs) = load("dual-quaternions");
    let [axis, axis2, v, t1, t2] = ["axis", "axis2", "v", "t1", "t2"].map(|k| row3(&i[k]));
    let m = DualQuaternion::motion(t1, Quaternion::from_axis_angle(axis, 1.1).unwrap()).unwrap();
    let m2 = DualQuaternion::motion(t2, Quaternion::from_axis_angle(axis2, 2.3).unwrap()).unwrap();
    let moment = Vector::from_row_slice(&v).cross(&Vector::from_row_slice(&t1));
    let line = DualQuaternion::line(v, [moment[0], moment[1], moment[2]]).unwrap();
    check(&outputs, vec![
        ("motion", dual(m)), ("product", dual(m * m2)), ("log", dual(m.log().unwrap())), ("power", dual(m.power(0.4).unwrap())),
        ("inverse", dual(m.inverse().unwrap())), ("sclerp", dual(m.sclerp(&m2, 0.3).unwrap())),
        ("point", row(&m.transform_position(v).unwrap())), ("vector", row(&m.transform_vector(v).unwrap())),
        ("line", dual(m.transform_line(&line))), ("plane", dual(m.transform_plane(&DualQuaternion::plane(axis, 0.7)))),
        ("screw", dual(DualQuaternion::screw(axis, 1.1, 0.5, t1).unwrap())),
    ]);
}

#[test]
fn symmetry_operators() {
    let (i, outputs) = load("symmetry");
    let complex = |m: &Mat| CVector::from_fn(m.ncols(), |j, _| Complex::new(m[(0, j)], m[(1, j)]));
    let (u, z, x, a) = (complex(&i["u"]), complex(&i["z"]), &i["samples"], &i["a"]);
    let n = u.len();
    let split = sym::polarization(&u, 1e-12).unwrap();
    // signals are time first here and channels first in C#
    let (kernel, signal) = (i["kernel"].transpose(), i["x"].transpose());
    let rotor = sym::SteeredConvolution::new(kernel.clone()).unwrap();
    let algebra = sym::SteeredConvolution::with_steering(kernel, Arc::new(|u| steered::left_multiplication(u).unwrap())).unwrap();
    let (cyclic, reversal) = (groups::cyclic_phase_shift(n).unwrap(), dihedral::dihedral_phase_shift(n).unwrap());
    let average = |g: &dyn SymmetryGroup| g.average(a).unwrap();
    let dimensions: Vec<f64> = [&cyclic, &reversal, &groups::cyclic_phase_shift_with_quarter_turn(n).unwrap(), &groups::quarter_turn(n).unwrap()]
        .map(|g| sym::commutant_dimension(&**g, 1e-10).unwrap() as f64)
        .to_vec();
    let frame = sym::RotatingFrameOperator::from_dq_gains(z.len(), 2, 1.5, -0.5).unwrap();
    let image = frame.apply(&CMat::from_column_slice(z.len(), 1, z.as_slice())).unwrap();
    check(&outputs, vec![
        ("sequences", stacked_row(&transforms::SequenceTransform::new(n).unwrap().analyze(&u))),
        ("clarke", stacked_row(&transforms::ClarkeTransform::new(n).unwrap().analyze(&u))),
        ("plus", stacked_row(&split.plus.phasor())),
        ("minus", stacked_row(&split.minus.phasor())),
        ("cyclic", average(&*cyclic)),
        ("dihedral", average(&*reversal)),
        ("dihedral_quarter_turn", average(&*dihedral::dihedral_phase_shift_with_quarter_turn(n).unwrap())),
        ("torus", average(&*groups::tops_torus(n).unwrap())),
        ("rotations", average(&*groups::special_orthogonal(2 * n).unwrap())),
        ("dimensions", row(&dimensions)),
        ("joint_dft", stacked(&sym::joint_dft(x))),
        ("analytic", stacked(&sym::analytic_signal(&to_complex(x)))),
        ("hilbert", sym::hilbert(x)),
        ("rotating_frame", stacked_row(&image.column(0).into_owned())),
        ("steered", rotor.apply(&signal).unwrap().transpose()),
        ("steered_algebra", algebra.apply(&signal).unwrap().transpose()),
    ]);

}

/// A 2-blade as its skew matrix, which does not depend on the basis.
fn blade_matrix(blade: &Subspace) -> Mat {
    let q = blade.basis_matrix();
    let x = q.column(0) * q.column(1).transpose() * blade.weight();
    &x - x.transpose()
}

#[test]
fn outermorphisms_between_spaces() {
    let (i, outputs) = load("outermorphism-map");
    let (space, output) = (Space::canonical_from_signature(3, 1, 0, None).unwrap(), Space::euclidean(3).unwrap());
    let f = Outermorphism::from_matrix(&space, &i["a"], Some(&output)).unwrap();
    check(&outputs, vec![
        ("vector", f.map(&i["x"].transpose()).unwrap().transpose()),
        ("blade", blade_matrix(&f.map(&space.subspace(&i["plane"], 1.5, false).unwrap()).unwrap())),
        ("bivector", f.map(&space.bivector(&i["c"]).unwrap()).unwrap().coefficients_matrix().clone()),
        ("adjoint", f.adjoint().unwrap().matrix().clone()),
        ("compound", f.compound_matrix(2).unwrap()),
        ("kernel", projector(f.kernel().unwrap().basis_matrix())),
        ("pull_back", projector(f.pull_back(&output.subspace(&i["target"], 1.0, false).unwrap()).unwrap().basis_matrix())),
    ]);
}

#[test]
fn outermorphism_operators() {
    let (i, outputs) = load("outermorphism-operator");
    let (space, x) = (Space::canonical_from_signature(3, 1, 0, None).unwrap(), Vector::from_vec(to_row_vec(&i["x"])));
    let (f, blade) = (Outermorphism::from_matrix(&space, &i["a"], None).unwrap(), space.subspace(&i["plane"], 1.0, false).unwrap());
    let similitude = space.similitude_from_bivector(&space.bivector(&i["c"]).unwrap(), 2.0).unwrap();
    let matrix = |f: nuga::Result<Outermorphism>| f.unwrap().matrix().clone();
    check(&outputs, vec![
        ("determinant", scalar(f.determinant().unwrap())),
        ("inverse", matrix(f.inverse())),
        ("power", matrix(f.power(3))),
        ("normal", row(f.map_hyperplane_normal(&x).unwrap().as_slice())),
        ("dual_blade", blade_matrix(&f.map_dual_subspace(&blade).unwrap())),
        ("hyperplane_reflection", matrix(Outermorphism::hyperplane_reflection(&space, x.as_slice(), None))),
        ("projection", matrix(Outermorphism::subspace_projection(&blade, None))),
        ("rejection", matrix(Outermorphism::subspace_rejection(&blade, None))),
        ("reflection", matrix(Outermorphism::subspace_reflection(&blade, None))),
        ("similitude", matrix(Outermorphism::from_similitude(&similitude, None))),
        ("coordinates", matrix(Outermorphism::change_of_coordinates(&space, &Space::witt(3, 1).unwrap()))),
    ]);
}

#[test]
fn projective_maps() {
    let (i, outputs) = load("outermorphism-projective");
    let (p, x, d) = (PGaGeometricSpace::create(3).unwrap(), row3(&i["x"]), row3(&i["d"]));
    let camera = p.pinhole_camera(&i["calibration"], None, Some(&row3(&i["translation"])), None).unwrap();
    let line = camera.output_space().decode_hyper_plane(&camera.map_flat(&p.line(&x, &d, 1.0).unwrap()).unwrap()).unwrap();
    let sign = line.normal[0].signum();
    check(&outputs, vec![
        ("homography", row(p.homography(&i["h"], None).unwrap().map_point(&x).unwrap().as_slice())),
        ("image", row(camera.map_point(&x).unwrap().as_slice())),
        ("depth", scalar(camera.depths(&i["x"].transpose()).unwrap()[0])),
        ("center", row(camera.center().unwrap().as_slice())),
        ("line_normal", row((&line.normal * sign).as_slice())),
        ("line_distance", scalar(line.origin_distance * sign)),
        ("clarke", transforms::ClarkeTransform::new(6).unwrap().get_plane_outermorphism(&[1]).unwrap().matrix().clone()),
    ]);
}

#[test]
fn cameras_in_filters() {
    let (i, outputs) = load("outermorphism-cameras");
    let [x, d, points, starts, ends] = ["x", "d", "points", "starts", "ends"].map(|k| i[k].transpose());
    let p = PGaGeometricSpace::create(3).unwrap();
    let states = MotorStates::rigid(&p).unwrap();
    let camera = p.pinhole_camera(&i["calibration"], None, Some(&[0.0, 0.0, 7.0]), None).unwrap();
    let start = p.translation(&[0.0; 3]).unwrap();
    let measurements = MotorMeasurements::new(&states);
    let seen_points = measurements.camera_points(&camera, &x, &points, 0.36, Frame::Body).unwrap();
    let seen_lines = measurements.camera_lines(&camera, (&x, &d), (&starts, &ends), 0.36, Frame::Body).unwrap();
    let mut results = vec![
        ("points_residual", row(seen_points.residual(&states, &start).unwrap().as_slice())),
        ("lines_residual", row(seen_lines.residual(&states, &start).unwrap().abs().as_slice())),
    ];
    let names = [
        (None, ["normal_rotation", "normal_translation", "normal_covariance"]),
        (Some(RobustLoss::huber()), ["huber_rotation", "huber_translation", "huber_covariance"]),
        (Some(RobustLoss::student_t(3.0).unwrap()), ["student_rotation", "student_translation", "student_covariance"]),
    ];
    for (loss, [rotation, translation, covariance]) in names {
        let mut f = KalmanFilter::new(Gaussian::new(states.clone(), start.clone(), 0.1).unwrap());
        if let Some(loss) = loss {
            f = f.with_loss(loss);
        }
        f.update(&seen_lines).unwrap();
        f.update(&seen_points).unwrap();
        let motion = p.decode_motion(f.estimate().mean()).unwrap();
        results.push((rotation, motion.rotation));
        results.push((translation, row(motion.translation.as_slice())));
        results.push((covariance, f.estimate().covariance().matrix().unwrap()));
    }
    assert_eq!(states.dimension(), 6);
    check(&outputs, results);
}

#[test]
fn outermorphism_functions() {
    let (i, outputs) = load("outermorphism-functions");
    let [x, y] = ["metric_in", "metric_out"].map(|k| Space::sylvester_from_metric(&i[k]).unwrap());
    let e = Space::euclidean(4).unwrap();
    let f = Outermorphism::from_matrix(&x, &i["a"], Some(&y)).unwrap();
    let g = Outermorphism::from_matrix(&e, &i["square"], Some(&x)).unwrap();
    let h = Outermorphism::from_matrix(&e, &i["square"], None).unwrap();
    let (svd, polar) = (f.singular_value_decomposition().unwrap(), g.polar_decomposition().unwrap());
    let blade = x.subspace(&i["plane"], 1.0, false).unwrap();
    let restriction = f.restrict(Some(&blade), None).unwrap().matrix().clone();
    let rotation = OuterDerivation::from_bivector(&h.skew_bivector().unwrap()).unwrap().exp(1.0).unwrap();
    let normal = i["a"].row(0).transpose();
    let maps = [
        f.clone(), h.clone(), rotation, Outermorphism::subspace_projection(&blade, None).unwrap(),
        Outermorphism::hyperplane_reflection(&e, normal.as_slice(), None).unwrap(), Outermorphism::scaling(&e, -2.0, None).unwrap(),
    ];
    let matrix = |f: nuga::Result<Outermorphism>| f.unwrap().matrix().clone();
    check(&outputs, vec![
        ("singular_values", row(svd.singular_values.as_slice())),
        ("principal_plane", projector(svd.input_subspace(2).unwrap().basis_matrix())),
        ("largest_gain", scalar(svd.largest_gain(2).unwrap())),
        ("isometry", polar.isometry.matrix().clone()),
        ("stretch", polar.stretch.matrix().clone()),
        ("output_stretch", matrix(polar.output_stretch())),
        ("pseudoinverse", matrix(f.pseudoinverse(None))),
        ("low_rank", matrix(f.low_rank_approximation(2))),
        ("condition_number", scalar(g.condition_number().unwrap())),
        ("volume_factor", scalar(f.volume_factor(Some(&blade)).unwrap())),
        ("restriction", &restriction * restriction.transpose()),
        ("adjugate", matrix(h.adjugate())),
        ("characteristic", row(&h.characteristic_coefficients().unwrap())),
        ("trace", scalar(h.trace().unwrap())),
        ("symmetric", matrix(h.symmetric_part())),
        ("nearest_similitude", h.nearest_similitude().unwrap().get_similarity_matrix().unwrap()),
        ("log_determinant", scalar(h.sign_and_log_determinant().unwrap().1)),
        ("kinds", row(&maps.map(|m| m.classify().bits() as f64))),
    ]);
}

#[test]
fn outermorphism_generators() {
    let (i, outputs) = load("outermorphism-generators");
    let space = Space::canonical_from_signature(3, 1, 0, None).unwrap();
    let [d, e] = ["a", "b"].map(|k| OuterDerivation::from_matrix(&space, &i[k]).unwrap());
    let f = d.exp(1.0).unwrap();
    let polar = f.polar_decomposition().unwrap();
    let matrix = |f: nuga::Result<Outermorphism>| f.unwrap().matrix().clone();
    check(&outputs, vec![
        ("exponential", f.matrix().clone()),
        ("long_exponential", matrix(d.exp(9.0))),
        ("logarithm", f.log().unwrap().matrix().clone()),
        ("fractional_power", matrix(f.fractional_power(0.3))),
        ("interpolation", matrix(f.interpolate(&e.exp(1.0).unwrap(), 0.25))),
        ("commutator", d.commutator(&e).unwrap().matrix().clone()),
        ("compound", d.compound_matrix(2).unwrap()),
        ("symmetric", d.symmetric_part().unwrap().matrix().clone()),
        ("skew", d.skew_bivector().unwrap().coefficients_matrix().clone()),
        ("flow", matrix(OuterDerivation::from_bivector(&d.skew_bivector().unwrap()).unwrap().exp(1.0))),
        ("bivector", d.map_bivector(&space.bivector(&i["c"]).unwrap()).unwrap().coefficients_matrix().clone()),
        ("isometry", polar.isometry.matrix().clone()),
        ("stretch", polar.stretch.matrix().clone()),
    ]);
}

#[test]
fn map_fits() {
    let (i, outputs) = load("outermorphism-fits");
    let (space, plane, e) = (PGaGeometricSpace::create(3).unwrap(), PGaGeometricSpace::create(2).unwrap(), Space::euclidean(3).unwrap());
    let columns = |k: &str| i[k].transpose();
    let (x, image, wrong, affine) = (columns("x"), columns("image"), columns("wrong"), columns("affine"));
    let (starts, ends, first, last) = (columns("starts"), columns("ends"), columns("first"), columns("last"));
    let camera = ProjectiveMapFit::new(&space, Some(&plane));
    let robust = |loss| camera.clone().with_options(MapFitOptions { loss: Some(loss), ..Default::default() });
    let points = |y| MapFitData::from_points(&x, y);
    let lines = points(&image).with_lines((&starts, &ends), (&first, &last));
    let fitted = camera.fit(&points(&image)).unwrap();
    let vectors = fit_outermorphism(&e, &x, &affine, None, None, &MapFitOptions::default()).unwrap();
    let results = [
        ("camera", fitted.clone()),
        ("lines", camera.fit(&lines).unwrap()),
        ("huber", robust(RobustLoss::huber()).fit(&points(&wrong)).unwrap()),
        ("student", robust(RobustLoss::student_t(3.0).unwrap()).fit(&points(&wrong)).unwrap()),
        ("affine", ProjectiveMapFit::affine(&space, None).fit(&points(&affine)).unwrap()),
    ];
    let mut actual: Vec<(String, Mat)> = vec![];
    let mut add = |name: &str, a: &Mat, sigma: f64, weights: &[f64], residuals: &Mat| {
        let last = a[(a.nrows() - 1, a.ncols() - 1)];
        actual.push((format!("{name}_matrix"), a / (a.norm() * last.signum())));
        actual.push((format!("{name}_sigma"), scalar(sigma)));
        actual.push((format!("{name}_weights"), row(weights)));
        actual.push((format!("{name}_residuals"), residuals.transpose()));
    };
    for (name, r) in &results {
        add(name, r.matrix(), r.standard_deviation, &r.weights, &r.residuals);
    }
    add("vectors", vectors.matrix(), vectors.standard_deviation, &vectors.weights, &vectors.residuals);
    let parts = fitted.map.camera_parameters().unwrap();
    let mut results: Vec<(&str, Mat)> = actual.iter().map(|(k, v)| (k.as_str(), v.clone())).collect();
    results.push(("camera_covariance", fitted.point_covariance(&[0.3, 0.2, -0.1]).unwrap()));
    results.push(("calibration", parts.calibration));
    results.push(("rotation", parts.rotation));
    results.push(("translation", row(parts.translation.as_slice())));
    // The iterations stop far below the noise, but above the rounding errors.
    check_within(&outputs, results, 1e-7);
}

#[test]
fn map_operations() {
    let (i, outputs) = load("outermorphism-operations");
    let [x, y] = ["metric_in", "metric_out"].map(|k| Space::sylvester_from_metric(&i[k]).unwrap());
    let space = Space::canonical_from_signature(3, 1, 0, None).unwrap();
    let (f, g) = (Outermorphism::from_matrix(&x, &i["a"], Some(&y)).unwrap(), Outermorphism::from_matrix(&space, &i["square"], None).unwrap());
    let [p, q, c] = ["p", "q", "c"].map(|k| OuterDerivation::from_matrix(&space, &i[k]).unwrap());
    let (weights, times) = (to_row_vec(&i["weights"]), to_row_vec(&i["times"]));
    let turn = |d: &OuterDerivation| OuterDerivation::from_bivector(&d.skew_bivector().unwrap()).unwrap().exp(1.0).unwrap();
    let rate = |t: f64| p.add(&q.times((3.0 * t).sin())?)?.add(&c.times(t * t)?);
    let matrix = |f: nuga::Result<Outermorphism>| f.unwrap().matrix().clone();
    let flows = [&p, &q, &c].map(|d| d.exp(1.0).unwrap());
    let turns = [turn(&p), Outermorphism::scaling(&space, 2.0, None).unwrap().compose(&turn(&q)).unwrap(), turn(&c)];
    let moving = turn(&p).boost_and_rotation(&Vector::from_vec(to_row_vec(&i["observer"]))).unwrap();
    let shift = Outermorphism::from_matrix(&space, &Mat::from_fn(4, 4, |i, j| if (i + 1) % 4 == j { 1.0 } else { 0.0 }), None).unwrap();
    let samples: Vec<_> = times.iter().map(|t| rate(*t).unwrap()).collect();
    check(&outputs, vec![
        ("solution", g.solve_many(&i["y"].rows(0, 4).into_owned()).unwrap()),
        ("least_squares", f.solve_least_squares(&i["y"]).unwrap()),
        ("smallest_gain", scalar(f.singular_value_decomposition().unwrap().smallest_gain(2).unwrap())),
        ("condition", scalar(f.condition_number_of_grade(2).unwrap())),
        ("distance", scalar(f.distance_to_isometry().unwrap())),
        ("volume_preserving", matrix(g.volume_preserving_part())),
        ("conjugate", matrix(flows[0].conjugate_by(&g))),
        ("order", scalar(shift.conjugate_by(&g).unwrap().get_order(120).unwrap().unwrap() as f64)),
        ("mean", matrix(Outermorphism::mean(&flows.each_ref(), Some(&weights)))),
        ("mean_similitude", matrix(Outermorphism::mean(&turns.each_ref(), Some(&weights)))),
        ("boost", moving.boost.matrix().clone()),
        ("rotation", moving.rotation.matrix().clone()),
        ("rapidity", scalar(moving.rapidity)),
        ("velocity", row(moving.velocity.as_slice())),
        ("boost_bivector", moving.bivector.coefficients_matrix().clone()),
        ("magnus", matrix(OuterDerivation::magnus_exp(rate, 0.2, 1.5, 3))),
        ("magnus_samples", matrix(OuterDerivation::magnus_exp_of_samples(&times, &samples))),
    ]);
}

#[test]
fn coning_correction() {
    let (i, outputs) = load("filter-coning");
    let s = ExtendedPoseStates::new(2).unwrap();
    let (r, t) = s.decode(&s.change_versor(&Vector::from_vec(to_row_vec(&i["change"]))).unwrap());
    let variances = [0.01, 0.01, 0.01, 0.04, 0.04, 0.04, 0.09, 0.09, 0.09];
    let start = InertialFilter::new(&r, t.column(0).as_slice(), t.column(1).as_slice(), &variances[..], &[0.01; 6], 1e-3);
    let mut f = start.unwrap().with_coning_correction();
    for k in 0..4 {
        f.predict(&row3_of(&i["w"], k), &row3_of(&i["a"], k), if k == 1 { 0.2 } else { 0.1 }, 1e-3, ()).unwrap();
    }
    let p = f.parts();
    check(&outputs, vec![
        ("rotation", p.rotation),
        ("velocity", row(p.velocity.as_slice())),
        ("position", row(p.position.as_slice())),
        ("covariance", f.estimate().covariance().matrix().unwrap()),
    ]);
}
fn row3_of(m: &Mat, k: usize) -> [f64; 3] {
    [m[(k, 0)], m[(k, 1)], m[(k, 2)]]
}

#[test]
fn covariance_of_the_image_of_a_plane() {
    let (i, outputs) = load("outermorphism-covariance");
    let [x, y] = ["metric_in", "metric_out"].map(|k| Space::sylvester_from_metric(&i[k]).unwrap());
    let fit = fit_outermorphism(&x, &i["source"].transpose(), &i["target"].transpose(), Some(&y), None, &MapFitOptions::default()).unwrap();
    let blade = x.subspace(&i["plane"], 1.0, false).unwrap();
    let (exact, uncertain) = (fit.subspace_covariance(&blade, ()).unwrap(), fit.subspace_covariance(&blade, 1e-4).unwrap());
    let others: Vec<Subspace> = (0..3).map(|k| y.subspace(&i["others"].columns(2 * k, 2).into_owned(), 1.0, false).unwrap()).collect();
    let distances = |g: &Gaussian<nuga::filtering::SubspaceStates>| row(&others.iter().map(|b| g.distance(b).unwrap()).collect::<Vec<_>>());
    let results = vec![("image", projector(exact.mean().basis_matrix())), ("exact", distances(&exact)), ("uncertain", distances(&uncertain))];
    check_within(&outputs, results, 1e-8);
}

#[test]
fn bilinear_forms() {
    let (i, outputs) = load("bilinear-form");
    let space = Space::sylvester_from_metric(&i["metric"]).unwrap();
    let form = |m: &Mat| BilinearForm::from_matrix(&space, m).unwrap();
    let (b, mass, [x, y]) = (form(&i["matrix"]), form(&i["mass"]), ["x", "y"].map(|k| Vector::from_vec(to_row_vec(&i[k]))));
    let (u, v) = (space.subspace(&i["u"], 1.0, false).unwrap(), space.subspace(&i["v"], 2.0, false).unwrap());
    let symmetric = b.symmetric_part().unwrap();
    let (axes, modes) = (symmetric.principal_axes(None).unwrap(), form(&i["stiffness"]).principal_axes(Some(&mass)).unwrap());
    let degenerate = form(&(&i["a"] * Mat::from_diagonal(&Vector::from_vec(vec![1.0, -2.0, 0.0])) * i["a"].transpose()));
    let f = Outermorphism::from_matrix(&Space::euclidean(3).unwrap(), &i["a"], Some(&space)).unwrap();
    let ((p, q, r), (p0, q0, r0)) = (symmetric.signature(), degenerate.signature());
    let plane = |s: nuga::Result<Subspace>| projector(s.unwrap().basis_matrix());
    let matrix = |b: nuga::Result<BilinearForm>| b.unwrap().matrix().clone();
    check(&outputs, vec![
        ("value", scalar(b.evaluate(&x, &y).unwrap())),
        ("quadratic", scalar(b.quadratic(&x).unwrap())),
        ("many", b.evaluate_many(&i["u"], &i["v"]).unwrap()),
        ("blades", scalar(b.evaluate_blades(&u, &v).unwrap())),
        ("compound", b.compound_matrix(2).unwrap()),
        ("pull_back", matrix(b.pull_back(&f))),
        ("operator", b.to_operator().unwrap().matrix().clone()),
        ("bivector", b.to_bivector().unwrap().coefficients_matrix().clone()),
        ("from_bivector", matrix(BilinearForm::from_bivector(&space.bivector(&i["c"]).unwrap()))),
        ("signatures", row(&[p, q, r, p0, q0, r0, degenerate.rank()].map(|n| n as f64))),
        ("radical", plane(degenerate.radical())),
        ("complement", plane(b.orthogonal_complement(&u))),
        ("principal_values", row(&axes.values)),
        ("principal_plane", plane(axes.subspace(1..3))),
        ("modes", row(&modes.values)),
        ("softest_mode", plane(modes.subspace(0..1))),
        ("nearest_positive", matrix(b.nearest_positive(0.0, None))),
        ("limited", matrix(b.nearest_positive(0.3, Some(&mass)))),
    ]);
}

#[test]
fn integration_and_forms() {
    fn dense(x: &Multivector) -> Mat {
        row(&(0..8).map(|mask| x.get(&(0..3).filter(|i| mask >> i & 1 == 1).collect::<Vec<_>>())).collect::<Vec<_>>())
    }
    let (i, outputs) = load("integration-and-forms");
    let (ga, space) = (GeometricAlgebra::from_diagonal(&[-1.0, 1.0, 1.0]).unwrap(), GeometricAlgebra::from_signature(3, 0, 0).unwrap());
    let c = ga.multivector_from_terms((0..8).map(|mask| (mask, i["c"][(0, mask as usize)]))).unwrap();
    let vector = |ga: &GeometricAlgebra, key: &str| ga.vector(&to_row_vec(&i[key])).unwrap();
    let (x, apex, columns) = (vector(&ga, "x"), vector(&ga, "corner"), ga.vectors(&i["frame"]).unwrap());
    let field = move |p: &MultivectorJet| p.gp(&c)?.gp(p)?.add(&p.constant_like(&c).times_jet(&p.get(&[0]).sin())?);
    let bend = {
        let (columns, apex) = (columns.clone(), apex.clone());
        move |u: &[ScalarJet]| {
            let numbers: Vec<ScalarJet> = (0..u.len()).map(|i| &u[i] + (&u[i] * &u[(i + 1) % u.len()]).sin() * 0.3).collect();
            MultivectorJet::combination(&numbers, &columns[..u.len()])?.add(&apex)
        }
    };
    let patch = |m: usize, simplex: bool| IntegrationDomain::from_parametrization(bend.clone(), &vec![(0.0, 1.0); m], &[], simplex).unwrap();
    let all = Variable::all();
    let mut results: Vec<(String, Mat)> = vec![];
    let mut put = |key: String, value: Mat| results.push((key, value));
    put("curl_curl".into(), dense(&curl(|p| curl(&field, p, &all), &x, &all).unwrap()));
    put("square".into(), dense(&vector_derivative(|p| vector_derivative(&field, p, Part::Full, &all), &x, Part::Full, &all).unwrap()));
    let phi = |q: &MultivectorJet| Ok(q.gp(q)?.scalar_part() * q.get(&[1]).cos());
    put("divergence_gradient".into(), scalar(divergence(|p| gradient(phi, p, &all), &x, &all).unwrap().scalar_part()));
    let plane = GeometricAlgebra::from_diagonal(&[-1.0, 1.0]).unwrap();
    for k in 0..=3 {
        let f = field.clone();
        let w = DifferentialForm::new(&ga, k, move |p| Ok(f(p)?.grade(k))).unwrap();
        let at = |w: &DifferentialForm| dense(w.at(&x).unwrap().components());
        put(format!("hodge_{k}"), at(&w.hodge_dual()));
        put(format!("laplacian_{k}"), at(&w.laplacian().unwrap()));
        let map = bend.clone();
        put(format!("pull_back_{k}"), if k > 2 {
            scalar(0.0)
        } else {
            dense(w.pull_back(move |q| map(&[q.get(&[0]), q.get(&[1])]), &plane).unwrap().at(&vector(&plane, "y")).unwrap().components())
        });
        if k > 0 {
            put(format!("codifferential_{k}"), at(&w.codifferential().unwrap()));
            put(format!("integral_{k}"), scalar(w.integrate(&patch(k, false), 6).unwrap()));
            put(format!("simplex_{k}"), scalar(w.integrate(&patch(k, true), 6).unwrap()));
            let corners = [&[apex.clone()], &columns[..k]].concat();
            put(format!("flat_{k}"), scalar(w.integrate(&IntegrationDomain::simplex(&corners).unwrap(), 6).unwrap()));
        }
        if k < 3 {
            let d = w.exterior_derivative().unwrap();
            put(format!("derivative_{k}"), at(&d));
            put(format!("boundary_{k}"), scalar(w.integrate(&patch(k + 1, false).boundary().unwrap(), 6).unwrap()));
            put(format!("potential_{k}"), at(&d.potential(&apex, 8).unwrap()));
        }
    }
    let mesh = IntegrationDomain::mesh(&space, &i["points"], &[[0, 1, 2], [0, 2, 3], [0, 3, 1], [1, 4, 2], [2, 4, 3], [3, 4, 1]]).unwrap();
    let direction = vector(&space, "density");
    let (solid, shell) = (mesh.cone(&vector(&space, "x")).unwrap().moments(None, true, 8).unwrap(), mesh.moments(None, false, 8).unwrap());
    let density = |p: &Multivector| Ok(1.0 + p.esp(&direction)?.powi(2));
    let weighted = mesh.moments(Some(&density), false, 4).unwrap();
    put("shell_mass".into(), scalar(shell.mass));
    put("shell_centroid".into(), dense(&shell.centroid));
    put("shell_second".into(), shell.second_moment);
    put("solid_mass".into(), scalar(solid.mass));
    put("solid_centroid".into(), dense(&solid.centroid));
    put("solid_inertia".into(), solid.inertia(&Space::euclidean(3).unwrap(), Some(&direction)).unwrap().matrix().clone());
    put("weighted_mass".into(), scalar(weighted.mass));
    put("weighted_second".into(), weighted.second_moment);
    put("measure".into(), scalar(patch(2, false).measure(6).unwrap()));
    put("directed_measure".into(), dense(&patch(2, false).directed_measure(6).unwrap()));
    let root = |p: &Multivector| Ok((p.get(&[0]) - apex.get(&[0])).abs().sqrt());
    put("adaptive".into(), scalar(patch(1, false).integrate_adaptive(root, &Default::default()).unwrap().value));
    check(&outputs, results.iter().map(|(k, v)| (k.as_str(), v.clone())).collect());
}
