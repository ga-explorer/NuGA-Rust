//! Motions, decoders, and the calculus of the geometric spaces against NuGApy (fixtures/geometry_calculus.json).
mod common;
use common::{replay, Case, Plain};
use nuga::calculus::spaces::*;
use nuga::calculus::ScalarJet;
use nuga::geometry::*;
use nuga::{Mat, Result, Similitude, Vector};

fn field(f: Result<VelocityField>) -> Result<Vec<f64>> {
    let f = f?;
    Ok([f.linear.plain(), f.angular.plain(), f.scale.plain(), f.special.plain()].concat())
}
fn motion(m: Result<EuclideanMotion>) -> Result<((Mat, Vector), f64)> {
    let m = m?;
    Ok(((m.rotation, m.translation), m.scaling_factor))
}
fn velocity(v: &RigidVelocity) -> Vec<f64> {
    [v.linear.plain(), v.angular.plain(), v.scale.plain()].concat()
}
struct Inputs {
    v: Vec<Vector>,
    x: Vec<VectorTangent>,
    jets: Vec<ScalarJet>,
    plane: SubspaceTangent,
    line: SubspaceTangent,
}

fn motions<G: MotionModel>(c: &Case, g: &GeometryCalculus<G>, i: &Inputs) -> Result<SimilitudeTangent> {
    let (x, v, [d, s, t, _]) = (&i.x, &i.v, i.jets.as_slice()) else { unreachable!() };
    let turn = &x[3].outer_product(&x[4])?.exp()?;
    let fine = x[2].sub(x[1].times(x[2].dot(&x[1])? / x[1].dot(&x[1])?)?)?;
    let first = g.translation(&x[0])?.compose(g.euclidean_rotation(turn)?)?;
    let (a, b) = (x[1].divide(x[1].norm()?)?, x[2].divide(x[2].norm()?)?);
    let space = g.space();
    c.check_result("translation", g.translation(&x[0]), 1e-10);
    c.check_result("plane_reflection", g.hyper_plane_reflection(&x[1], d), 1e-10);
    c.check_result("point_reflection", g.point_reflection(&x[0]), 1e-10);
    c.check_result("rotation", g.euclidean_rotation(turn), 1e-10);
    c.check_result("motion", motion(space.motion_of(first.value())), 1e-10);
    c.check_result("field", field(space.velocity_field(&first)), 1e-10);
    c.check_result("glide", g.glide_reflection(&a, d, &fine), 1e-10);
    c.check_result("bad_glide", g.glide_reflection(&x[1], d, &x[2]), 1e-10);
    c.check_result("align", g.motor_to_align_planes(&a, d, &b, s), 1e-10);
    c.check_result("velocity", space.get_velocity(&first, 2, false).map(|q| (velocity(&q), (q.at(&v[3]), q.angular_speed()))), 1e-10);
    c.check_result("velocity_body", space.get_velocity(&first, 1, true).map(|q| velocity(&q)), 1e-10);
    match v[0].len() {
        2 => c.check_result("turn", g.euclidean_rotation_around_point_2d(&x[0], t), 1e-10),
        3 => {
            c.check_result("turn", g.euclidean_rotation_around_axis_3d(&x[0], &x[1], t), 1e-10);
            c.check_result("screw", g.screw_motion_3d(&x[0], &x[1], t, d), 1e-10);
            c.check_result("half_turn", g.line_reflection_3d(&x[0], &x[1]), 1e-10);
            let q = space.get_velocity(&first, 1, false)?;
            c.check("screw_axis", ((q.angular_velocity()?, q.pitch()?), q.axis_point()?), 1e-10);
        }
        _ => {}
    }
    Ok(first)
}

fn projective(c: &Case, i: &Inputs) -> Result<()> {
    let n = c.integer("n");
    let space = PGaGeometricSpace::create(n)?;
    let g = PGaCalculus::new(&space, 2);
    motions(c, &g, i)?;
    let (x, v, [d, s, _, w]) = (&i.x, &i.v, i.jets.as_slice()) else { unreachable!() };
    let flat = g.flat(&x[0], &i.plane, s)?;
    let f = flat.value();
    let zero = &Vector::zeros(n);
    c.check_result("point", g.point(&x[0], w), 1e-10);
    c.check_result("hyper_plane", g.hyper_plane(&x[1], d, w), 1e-10);
    c.check_result("direction", g.direction(&x[1], w), 1e-10);
    c.check("flat", &flat, 1e-10);
    c.check_result("line", g.line(&x[0], &x[1], w), 1e-10);
    c.check_result("from_points", g.flat_from_points(&x[0..3]), 1e-10);
    c.check_result("center", g.decode_center(&flat, &x[3]), 1e-9);
    c.check_result("center_point", g.decode_center(g.point(&x[0], w)?, zero), 1e-9);
    c.check_result("attitude", g.decode_attitude(&flat), 1e-9);
    c.check_result("decode_point", g.decode_point(g.point(&x[0], w)?), 1e-9);
    c.check_result("decode_direction", g.decode_direction(g.direction(&x[1], w)?), 1e-10);
    c.check_result("decode_plane", g.decode_hyper_plane(g.hyper_plane(&x[1], d, w)?).map(|(a, b, c)| (a, (b, c))), 1e-10);
    let ideal = space.direction(v[1].as_slice(), 1.0)?;
    c.check("ideal", vec![space.is_ideal(&ideal), space.is_ideal(f), space.is_ideal(&space.point(v[0].as_slice(), 1.0)?)], 0.0);
    c.check_result("no_center", space.decode_center(&ideal, None), 0.0);
    c.check_result("reflect_flat", space.reflection(f), 1e-9);
    c.check_result("reflect_line", space.reflection(&space.line(v[0].as_slice(), v[1].as_slice(), 1.0)?), 1e-9);
    c.check_result("reflect_ideal", space.reflection(&ideal), 0.0);
    c.check_result("plain_attitude", space.decode_attitude(f), 1e-9);
    c.check_result("plain_center", space.decode_center(f, Some(v[3].as_slice())), 1e-9);
    if n == 3 {
        let rates = Mat::from_rows(&(0..2).map(|k| (x[4].derivative(k + 1).cross(&v[1]) + v[4].cross(&x[1].derivative(k + 1))).transpose()).collect::<Vec<_>>());
        let m = VectorTangent::new(x[1].space(), v[4].cross(&v[1]), rates)?;
        c.check_result("plucker", g.line_from_plucker(&x[1], &m, w), 1e-10);
        c.check_result("decode_line", g.decode_line_3d(g.line(&x[0], &x[1], w)?).map(|(a, b, c)| (a, (b, c))), 1e-9);
    }
    Ok(())
}

fn conformal(c: &Case, i: &Inputs) -> Result<()> {
    let n = c.integer("n");
    let space = if c.text("model") == "witt" { WittCGaGeometricSpace::create(n)? } else { CanonicalCGaGeometricSpace::create(n)? };
    let g = CGaCalculus::new(&space, 2);
    let first = motions(c, &g, i)?;
    let (x, v, [d, s, t, w]) = (&i.x, &i.v, i.jets.as_slice()) else { unreachable!() };
    let turn = x[3].outer_product(&x[4])?.exp()?;
    let flat = g.opns_flat(&x[0], &i.plane, s)?;
    let circle = g.opns_round(&x[0], &i.plane, d, w)?;
    let pair = g.opns_round(&x[0], &i.line, s, w)?;
    c.check_result("transversion", g.transversion(&x[1]), 1e-10);
    c.check_result("scaling", g.scaling(&x[0], s), 1e-10);
    c.check_result("inversion", g.spherical_inversion(&x[0], s), 1e-8);
    c.check_result("similitude", g.euclidean_similitude(turn.with_scaling_factor(s)?), 1e-10);
    c.check_result("vectors_turn", g.euclidean_rotation_from_vectors(&x[1], &x[2], t), 1e-10);
    c.check_result("scale_field", field(space.velocity_field(&g.scaling(&x[0], s)?.compose(&first)?)), 1e-9);
    c.check_result("scale_motion", motion(space.decode_motion(&space.scaling(Some(v[0].as_slice()), 1.4)?.compose(first.value())?)), 1e-9);
    c.check_result("no_motion", motion(space.decode_motion(&space.transversion(v[1].as_slice())?)), 1e-9);
    c.check_result("point", g.point(&x[0], w), 1e-10);
    c.check_result("hyper_plane", g.ipns_hyper_plane(&x[1], d, w), 1e-10);
    c.check_result("sphere", g.ipns_hyper_sphere(&x[0], s, w), 1e-10);
    c.check_result("direction", g.opns_direction(&i.plane, s), 1e-10);
    c.check("flat", &flat, 1e-10);
    c.check("round", &circle, 1e-10);
    c.check("pair", &pair, 1e-10);
    c.check_result("flat_points", g.opns_flat_from_points(&x[1..4]), 1e-9);
    c.check_result("round_points", g.opns_round_from_points(&x[1..4]), 1e-9);
    c.check_result("pair_points", g.opns_round_from_points(&x[1..3]), 1e-9);
    c.check_result("flat_center", g.decode_opns_flat_center(&flat, &x[3]), 1e-9);
    c.check_result("flat_attitude", g.decode_opns_flat_attitude(&flat), 1e-9);
    c.check_result("round_center", g.decode_opns_round(&circle), 1e-9);
    c.check_result("round_attitude", g.decode_opns_round_attitude(&circle), 1e-9);
    c.check_result("decode_sphere", g.decode_ipns_hyper_sphere(g.ipns_hyper_sphere(&x[0], s, w)?), 1e-9);
    c.check_result("flat_distance", g.opns_flat_distance_to_point(g.opns_flat(&x[0], &i.line, s)?, &x[3]), 1e-9);
    c.check_result("round_distance", g.opns_round_distance_to_point(&circle, &x[3]), 1e-9);
    c.check_result("pair_distance", g.opns_round_distance_to_point(&pair, &x[3]), 1e-9);
    match n {
        2 => c.check_result("turn_origin", g.euclidean_rotation_2d(t), 1e-10),
        3 => c.check_result("turn_origin", g.euclidean_rotation_3d(&x[1], t), 1e-10),
        _ => {}
    }
    // The matrices on the null coordinates
    let null = space.null_matrix(first.value())?;
    let back: Similitude = space.from_null_matrix(&null)?;
    assert!((back.get_isometry_matrix() - first.value().get_isometry_matrix()).amax() < 1e-9 * null.amax());
    Ok(())
}

#[test]
fn geometry() {
    replay("geometry_calculus", |c| {
        let e = nuga::Space::euclidean(c.integer("n")).unwrap();
        let (vs, dvs, numbers, rates) = (c.matrix("v"), c.matrices("dv"), c.list("numbers"), c.matrix("number_rates"));
        let v: Vec<Vector> = (0..6).map(|i| vs.row(i).transpose()).collect();
        let x: Vec<VectorTangent> = (0..6).map(|i| VectorTangent::new(&e, v[i].clone(), dvs[i].clone()).unwrap()).collect();
        let jets: Vec<ScalarJet> = (0..4).map(|i| ScalarJet::from_rates(numbers[i], rates.row(i).transpose().as_slice())).collect();
        let plane = SubspaceTangent::from_vectors(&x[1..3], &jets[3]).unwrap();
        let line = x[1].to_subspace().unwrap();
        let i = Inputs { v, x, jets, plane, line };
        if c.text("model") == "pga" { projective(c, &i) } else { conformal(c, &i) }.unwrap();
    });
}
