//! Results that this crate, NuGApy and the C# library NuGA.NET must share.
//!
//! `fixtures/reference-values.json` is written by the C# test `NuGA.NET.Tests/CrossLanguage/ReferenceValueTests.cs` and
//! is the same file as in NuGApy. It holds the inputs and the C# results; every value is a list of rows. A complex value
//! has its real rows first, then its imaginary rows.
use nuga::algebra::{GeometricAlgebra, Multivector};
use nuga::geometry::cga::CanonicalCGaGeometricSpace;
use nuga::linalg::{DualQuaternion, Quaternion};
use nuga::mat::to_row_vec;
use nuga::symmetry::kernels::{to_complex, CMat, CVector, Complex};
use nuga::symmetry::{self as sym, dihedral, groups, steered, transforms, SymmetryGroup};
use nuga::{Mat, Space, Vector};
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
    let names: Vec<&str> = expected.keys().map(String::as_str).collect();
    let mut found: Vec<&str> = results.iter().map(|r| r.0).collect();
    found.sort_unstable();
    assert_eq!(names, found);
    for (name, actual) in results {
        let e = &expected[name];
        assert_eq!(actual.shape(), e.shape(), "{name}");
        let error = (&actual - e).amax();
        assert!(error <= 1e-10 * e.amax().max(1.0), "{name}: {error:e}");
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
