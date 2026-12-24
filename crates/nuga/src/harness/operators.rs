//! Fixture cases for full multivectors, linear maps, quaternions, symmetry operators and the accuracy-critical space
//! functions (`operator_cases` of `tools/gen_fixtures.py`).
use super::{arr3, fnum, jf, jm, jv, matv, num, plucker, vecv, vs, wrap};
use crate::algebra::{self, bivectors, convert, maps, GeometricAlgebra, Multivector, MultivectorMap, Product, Versor};
use crate::geometry::cga::{CanonicalCGaGeometricSpace, WittCGaGeometricSpace};
use crate::linalg::{self, quaternions as quat, DirectedMap, DualQuaternion, PlanarRotation, Quaternion};
use crate::spaces::basis_specs::BasisSpecs;
use crate::symmetry::kernels::{to_complex, CMat, CVector, Complex};
use crate::symmetry::{self as sym, dihedral, dual_polarization, groups, operators, passivity, polarization, steered, time_frequency, transforms};
use crate::{Mat, Result, Space};
use serde_json::{Map, Value};

/// A JSON object from `key => value` pairs.
macro_rules! object {
    ($($key:expr => $value:expr),* $(,)?) => {{
        let mut m = Map::new();
        $(m.insert($key.to_string(), Value::from($value));)*
        Value::Object(m)
    }};
}

fn jz(z: Complex) -> Value {
    Value::Array(vec![fnum(z.re), fnum(z.im)])
}
fn jcv(v: &CVector) -> Value {
    Value::Array(v.iter().map(|&z| jz(z)).collect())
}
fn jcm(m: &CMat) -> Value {
    Value::Array(m.row_iter().map(|r| Value::Array(r.iter().map(|&z| jz(z)).collect())).collect())
}
fn list(values: impl IntoIterator<Item = Value>) -> Value {
    Value::Array(values.into_iter().collect())
}
fn sorted(mut v: Vec<f64>) -> Value {
    v.sort_by(f64::total_cmp);
    jf(&v)
}
/// A complex vector from `[[re, im], …]`.
fn cvec(v: &Value) -> CVector {
    let m = matv(v, 0);
    CVector::from_fn(m.nrows(), |i, _| Complex::new(m[(i, 0)], m[(i, 1)]))
}
fn jdq(q: &DualQuaternion) -> Value {
    list([jf(&q.real.to_array()), jf(&q.dual.to_array())])
}
fn jmv(m: Result<Multivector>, n: usize) -> Value {
    wrap(m.and_then(|m| m.to_array(Some(n))).map(|c| jf(&c)))
}

/// Evaluates one case, or returns `None` for an operation of another module.
pub(super) fn evaluate(op: &str, inp: &Value, space: &Space) -> Option<Result<Value>> {
    Some(match op {
        "subspace.hyper_plane" => hyper_plane(inp, space),
        "space.reciprocal_frame" => space.get_reciprocal_frame(&matv(&inp["frame"], space.dimensions())).map(|r| object! {"reciprocal" => jm(&r)}),
        "cga.far_round" => far_round(inp),
        "algebra.products" => products(inp),
        "algebra.functions" => functions(inp),
        "algebra.frames" => frames(inp),
        "algebra.bivectors" => planes(inp),
        "algebra.conformal" => conformal(inp),
        "specs.text" => text(inp),
        "linalg.maps" => directed_maps(inp),
        "linalg.quaternions" => quaternion(inp),
        "linalg.dual_quaternions" => dual_quaternion(inp),
        "symmetry.groups" => averages(inp),
        "symmetry.phasors" => phasors(inp),
        "symmetry.signals" => signals(inp),
        _ => return None,
    })
}

fn hyper_plane(inp: &Value, space: &Space) -> Result<Value> {
    let n = space.dimensions();
    let s = space.subspace(&matv(&inp["basis"], n), num(&inp["weight"]), false)?;
    let normal = vecv(&inp["normal"]);
    Ok(object! {
        "reflect" => plucker(&s.reflect_in_hyper_plane(&normal)?, n),
        "project" => plucker(&s.project_on_hyper_plane(&normal)?, n),
        "reciprocal" => wrap(s.get_reciprocal_subspace().map(|r| plucker(&r, n))),
    })
}

fn far_round(inp: &Value) -> Result<Value> {
    let cga = if inp["layout"].as_str() == Some("witt") { WittCGaGeometricSpace::create(3)? } else { CanonicalCGaGeometricSpace::create(3)? };
    let attitude = Space::euclidean(3)?.subspace(&matv(&inp["att"], 3), 1.0, false)?;
    let d = cga.decode_opns_round(&cga.opns_round(&vs(&inp["c"]), &attitude, num(&inp["r2"]), 1.0)?)?;
    let distance = num(&inp["distance"]);
    Ok(object! {"center" => jv(&(&d.center / distance)), "squared_radius" => fnum(d.squared_radius / distance)})
}

fn products(inp: &Value) -> Result<Value> {
    let metric = matv(&inp["metric"], 0);
    let n = metric.nrows();
    let ga = GeometricAlgebra::from_metric(&metric)?;
    let (a, b) = (ga.multivector(&vs(&inp["a"]))?, ga.multivector(&vs(&inp["b"]))?);
    Ok(object! {
        "gp" => jmv(a.gp(&b), n), "op" => jmv(a.op(&b), n), "lcp" => jmv(a.lcp(&b), n), "rcp" => jmv(a.rcp(&b), n),
        "fdp" => jmv(a.fdp(&b), n), "hip" => jmv(a.hip(&b), n), "cp" => jmv(a.cp(&b), n), "acp" => jmv(a.acp(&b), n),
        "egp" => jmv(a.egp(&b), n), "elcp" => jmv(a.elcp(&b), n), "ercp" => jmv(a.ercp(&b), n),
        "efdp" => jmv(a.efdp(&b), n), "ehip" => jmv(a.ehip(&b), n), "ecp" => jmv(a.ecp(&b), n), "eacp" => jmv(a.eacp(&b), n),
        "sp" => fnum(a.sp(&b)?), "esp" => fnum(a.esp(&b)?), "norm_squared" => fnum(a.norm_squared()), "enorm" => fnum(a.enorm()),
        "involution" => jmv(Ok(a.grade_involution()), n), "conjugate" => jmv(Ok(a.clifford_conjugate()), n),
        "even" => jmv(Ok(a.even_part()), n), "grade2" => jmv(Ok(a.grade(2)), n),
        "edual" => jmv(a.edual(Some(n)), n), "dual" => jmv(a.dual(Some(n)), n), "undual" => jmv(a.undual(Some(n)), n),
        "inverse" => jmv(a.inverse(), n), "power" => jmv(a.powi(3), n),
    })
}

fn functions(inp: &Value) -> Result<Value> {
    let metric = matv(&inp["metric"], 0);
    let n = metric.nrows();
    let ga = GeometricAlgebra::from_metric(&metric)?;
    let (b, x) = (ga.bivector(&matv(&inp["c"], n))?, ga.multivector(&vs(&inp["x"]))?);
    let (u, v) = (ga.vector(&vs(&inp["u"]))?, ga.vector(&vs(&inp["v"]))?);
    let f = algebra::Outermorphism::new(&ga, &matv(&inp["matrix"], n));
    Ok(object! {
        "exp" => jmv(b.exp(), n), "sin" => jmv(b.sin(), n), "cosh" => jmv(b.cosh(), n),
        "sandwich" => jmv(Versor::new(&u.gp(&v)?)?.apply(&x), n),
        "reflect" => jmv(algebra::Reflector::new(&u)?.apply(&x), n),
        "project" => jmv(algebra::BladeSubspace::new(&u.op(&v)?)?.project(&x), n),
        "outermorphism" => jmv(f.apply(&x), n), "determinant" => fnum(f.determinant(Some(n))?),
        "compound" => jm(&f.compound_matrix(2, Some(n))?),
        "left_matrix" => jm(&u.left_product_matrix(Product::Gp, Some(n))?),
        "right_matrix" => jm(&u.right_product_matrix(Product::Lcp, Some(n))?),
    })
}

fn frames(inp: &Value) -> Result<Value> {
    let ga = GeometricAlgebra::from_signature(4, 0, 0)?;
    let (frame, target) = (matv(&inp["frame"], 4), matv(&inp["target"], 4));
    let (f, g) = (algebra::VectorFrame::from_matrix(&ga, &frame)?, algebra::VectorFrame::from_matrix(&ga, &target)?);
    let x = ga.vector(&vs(&inp["x"]))?;
    let gs = f.gram_schmidt()?;
    let (q, qt) = (matv(&inp["q"], 4), matv(&inp["qt"], 4));
    let (qv, qtv) = (algebra::VectorFrame::from_matrix(&ga, &q)?, algebra::VectorFrame::from_matrix(&ga, &qt)?);
    let axes = qv.vectors();
    let normal = maps::euclidean_unit_normal(axes)?.to_vector(Some(4))?;
    Ok(object! {
        "gram" => jm(&f.gram_matrix()?), "angles" => jm(&f.euclidean_angles()?), "reciprocal" => jm(&f.reciprocal()?.to_matrix(Some(4))?),
        "curvatures" => jf(&gs.curvatures()), "darboux" => jm(&gs.darboux_bivector()?.to_skew_matrix(Some(4))?),
        "directions" => jm(&algebra::VectorFrame::new(gs.directions())?.to_matrix(Some(4))?),
        "frame_image" => jm(&(qv.rotors_to(&qtv)?.to_matrix(Some(4))? * &q)),
        "two_vectors" => jm(&Versor::rotor_from_two_vectors(&axes[0], &axes[1], &[])?.to_matrix(Some(4))?),
        "two_vectors_fixed" => jm(&Versor::rotor_from_two_vectors(&axes[0], &axes[1], &axes[2..])?.to_matrix(Some(4))?),
        "givens" => jm(&Versor::givens_rotor(&ga, 0, 2, num(&inp["angle"]))?.to_matrix(Some(4))?),
        "scaling_rotor" => jm(&Versor::scaling_rotor_from_two_vectors(&x, &g.vectors()[0], None)?.to_matrix(Some(4))?),
        "normal" => jv(&normal.abs()),
    })
}

fn planes(inp: &Value) -> Result<Value> {
    let ga = GeometricAlgebra::from_signature(4, 0, 0)?;
    let c = matv(&inp["c"], 4);
    let b = ga.bivector(&c)?;
    Ok(object! {
        "sizes" => sorted(bivectors::invariant_planes(&b)?.iter().map(|p| p.weight).collect()),
        "exp4" => jmv(bivectors::exp_bivector_4d(&b), 4), "index" => fnum(bivectors::clustering_index(&b)?),
        "from_bivector" => jmv(convert::from_bivector(&Space::euclidean(4)?.bivector(&c)?), 4),
    })
}

fn conformal(inp: &Value) -> Result<Value> {
    let points = super::rows(&inp["pts"]);
    let cs = algebra::ConformalSpace::new(3)?;
    let s = cs.sphere(points[0].as_slice(), num(&inp["r2"]))?;
    let through = cs.to_ipns(&cs.round_through(&points)?)?;
    let plane = cs.to_ipns(&cs.flat_through(&points[..3])?)?;
    let (p, q) = (cs.point(points[0].as_slice())?, cs.point(points[1].as_slice())?);
    Ok(object! {
        "distance" => fnum(cs.squared_distance(&p, &q)?), "point" => jmv(Ok(p), 5), "center" => jv(&cs.center(&s)?),
        "squared_radius" => fnum(cs.squared_radius(&s)?), "sphere" => jmv(Ok(s), 5),
        "through_center" => jv(&cs.center(&through)?), "through_radius" => fnum(cs.squared_radius(&through)?),
        "plane_distance" => fnum(cs.distance_from_origin(&plane)?.abs()),
    })
}

fn text(inp: &Value) -> Result<Value> {
    let n = num(&inp["n"]) as usize;
    let m = GeometricAlgebra::from_signature(n, 0, 0)?.multivector(&vs(&inp["x"]))?;
    let both = |s: BasisSpecs| -> Result<Value> { Ok(object! {"text" => s.to_text(&m, 1e-12)?, "latex" => s.to_latex(&m, 1e-12)?}) };
    Ok(object! {"cga" => both(BasisSpecs::cga(n, false)?)?, "orthogonal" => both(BasisSpecs::cga(n, true)?)?, "vga" => both(BasisSpecs::vga(n)?)?})
}

fn directed_maps(inp: &Value) -> Result<Value> {
    use linalg::MapSequence;
    let (a, b, x) = (vs(&inp["a"]), vs(&inp["b"]), vecv(&inp["x"]));
    let (m, q) = (matv(&inp["m"], 0), matv(&inp["q"], 0));
    let r = PlanarRotation::from_spanning_vectors(&a, &b, None)?;
    let [r1, r2] = r.reflections();
    let tolerance = MapSequence::TOLERANCE;
    Ok(object! {
        "angle" => fnum(linalg::angle_between(&a, &b)?), "rotation" => jm(&r.to_matrix()), "apply" => jv(&r.with_angle(1.2).apply(&x)),
        "project" => jv(&r.project(&x)), "reflections" => jm(&r1.then(&r2)?.to_matrix()),
        "scaling" => jm(&linalg::DirectionalScaling::new(&a, 2.5)?.to_matrix()),
        "scalings" => jm(&MapSequence::scalings(&m)?.to_matrix()), "symmetric" => jm(&MapSequence::scalings(&(&m + m.transpose()))?.to_matrix()),
        "angles" => sorted(linalg::OrthogonalMatrixDecomposition::new(&q)?.planes.iter().map(|p| p.angle()).collect()),
        "reflection_count" => MapSequence::reflections(&q, tolerance)?.len(), "swaps" => MapSequence::orthogonal(&q, tolerance)?.swaps_handedness(),
        "frame" => jm(&linalg::interpolate_orthonormal_frames(&matv(&inp["f1"], 0), &matv(&inp["f2"], 0), num(&inp["t"]))?),
    })
}

fn quaternion(inp: &Value) -> Result<Value> {
    let v3 = |k: &str| arr3(&vs(&inp[k]));
    let (a1, a2, v, h1, h2, t) = (v3("a1"), v3("a2"), v3("v"), num(&inp["h1"]), num(&inp["h2"]), num(&inp["t"]));
    let (q, r) = (Quaternion::from_axis_angle(a1, h1)?, Quaternion::from_axis_angle(a2, h2)?);
    let (angle, axis) = q.angle_and_axis();
    let jq = |q: Quaternion| jf(&q.to_array());
    let cga = CanonicalCGaGeometricSpace::create(3)?;
    Ok(object! {
        "q" => jq(q), "matrix" => jm(&q.to_matrix()?), "product" => jq(q * r), "inverse" => jq((q * 1.7).inverse()?), "rotate" => jf(&q.rotate(v)?),
        "angle" => fnum(angle), "axis" => jf(&axis), "vector" => jf(&q.to_rotation_vector()), "from_vector" => jq(Quaternion::from_rotation_vector(v)),
        "from_matrix" => jq(Quaternion::from_matrix(&q.to_matrix()?)?), "between" => jq(Quaternion::between(a1, a2)?),
        "lerp" => jq(q.lerp(&r, t)?), "slerp" => jq(q.slerp(&r, t)?), "ypr" => jq(Quaternion::from_yaw_pitch_roll(h1, h2, t)),
        "multivector" => jmv(Ok(q.to_multivector()), 3),
        "cga_rotation" => jm(&cga.euclidean_rotation_from_quaternion_3d(&q.into())?.get_isometry_matrix()),
    })
}

fn dual_quaternion(inp: &Value) -> Result<Value> {
    let v3 = |k: &str| arr3(&vs(&inp[k]));
    let (a1, a2, v, t1, t2, p) = (v3("a1"), v3("a2"), v3("v"), v3("t1"), v3("t2"), v3("p"));
    let (h1, h2, t) = (num(&inp["h1"]), num(&inp["h2"]), num(&inp["t"]));
    let (m, k) = (DualQuaternion::motion(t1, Quaternion::from_axis_angle(a1, h1)?)?, DualQuaternion::screw(a2, h2, 0.3, t2)?);
    let s = m.screw_parameters()?;
    let (line, plane, point) = (DualQuaternion::line_through(p, v)?, DualQuaternion::plane(a1, h2), DualQuaternion::point(t2, 1.5));
    let (line2, plane2) = (DualQuaternion::line_through(t1, t2)?, DualQuaternion::plane(a2, 0.4));
    let distances = [
        quat::distance_point_line(&point, &line)?,
        quat::distance_point_plane(&point, &plane)?,
        quat::distance_line_line(&line, &line2)?,
        quat::distance_line_line(&line, &line)?,
    ];
    Ok(object! {
        "motion" => jdq(&m), "screw" => jdq(&k), "matrix" => jm(&m.to_matrix()?), "log" => jdq(&m.log()?), "power" => jdq(&m.power(t)?),
        "sclerp" => jdq(&m.sclerp(&k, t)?), "lerp" => jdq(&m.lerp(&k, t)?), "inverse" => jdq(&m.inverse()?), "point" => jf(&m.transform_position(p)?),
        "from_matrix" => jdq(&DualQuaternion::from_matrix(&m.to_matrix()?)?),
        "parameters" => list([jf(&s.axis), jf(&[s.angle, s.pitch, s.distance]), jf(&s.point)]),
        "line" => jdq(&m.transform_line(&line)), "plane" => jdq(&m.transform_plane(&plane)), "weighted_point" => jdq(&m.transform_point(&point)),
        "reflect_point" => jdq(&plane.reflect_point(&point)?), "reflect_line" => jdq(&plane.reflect_line(&line)?), "reflect_plane" => jdq(&plane.reflect_plane(&plane2)?),
        "join" => jdq(&quat::join_line_point(&line, &point)), "meet_planes" => jdq(&quat::meet_planes(&plane, &plane2)?),
        "meet" => jf(&quat::meet_line_plane(&line, &plane)?.position()?), "perpendicular" => jdq(&quat::perpendicular_line(&point, &plane)?),
        "perpendicular_plane" => jdq(&quat::perpendicular_plane(&point, &line)), "closest" => jf(&quat::closest_point_to_origin(&line).position()?),
        "distances" => jf(&distances),
    })
}

fn averages(inp: &Value) -> Result<Value> {
    let (n, a, d) = (num(&inp["n"]) as usize, matv(&inp["a"], 0), matv(&inp["d"], 0));
    let (cyclic, cyclic_quarter, dihedral_group) = (groups::cyclic_phase_shift(n)?, groups::cyclic_phase_shift_with_quarter_turn(n)?, dihedral::dihedral_phase_shift(n)?);
    let named = [
        ("cyclic", cyclic.clone()),
        ("cyclic_quarter", cyclic_quarter.clone()),
        ("cyclic_conjugation", groups::cyclic_phase_shift_with_quarter_turn_and_conjugation(n)?),
        ("quarter", groups::quarter_turn(n)?),
        ("conjugation", groups::phasor_conjugation(n)?),
        ("torus", groups::tops_torus(n)?),
        ("rotations", groups::special_orthogonal(2 * n)?),
        ("dihedral", dihedral_group.clone()),
        ("dihedral_quarter", dihedral::dihedral_phase_shift_with_quarter_turn(n)?),
        ("twisted", groups::twisted_time_shift(n, 1)?),
        ("lifted", groups::channel_and_time(groups::cyclic_channel_shift(n)?, 2)?),
    ];
    let mut out = Map::new();
    for (key, g) in &named {
        out.insert(key.to_string(), object! {"name" => g.name(), "average" => jm(&g.average(&a)?), "rho" => fnum(operators::rho(&a, &**g)?)});
    }
    let nested = operators::nested_residual(&a, &*cyclic, &*cyclic_quarter)?;
    let certificate = passivity::certify_passivity(&a, &*cyclic)?;
    let rest = object! {
        "su2" => jm(&dual_polarization::special_unitary(1)?.average(&d)?), "u2" => jm(&dual_polarization::unitary(1)?.average(&d)?),
        "quaternion" => jf(&dual_polarization::to_quaternion(&d)?), "nested" => jf(&[nested.to_small, nested.to_large, nested.between]),
        "blocks" => list(dihedral::transfer_blocks(&dihedral_group.average(&a)?, n, 2)?.iter().map(jm)),
        "certificate" => jf(&[certificate.margin, certificate.residual, certificate.frobenius_residual]),
        "rho_j" => fnum(operators::rho_j(&a, &groups::quarter_turn_matrix(n))),
    };
    if let Value::Object(m) = rest {
        out.extend(m);
    }
    Ok(Value::Object(out))
}

fn label_name(label: transforms::SequenceLabel) -> &'static str {
    use transforms::SequenceLabel::*;
    match label {
        Zero => "zero",
        Positive => "positive",
        Negative => "negative",
        Alternating => "alternating",
        Higher => "higher",
    }
}

fn phasors(inp: &Value) -> Result<Value> {
    let (n, z) = (num(&inp["n"]) as usize, cvec(&inp["z"]));
    let p = polarization::polarization(&z, polarization::LINEAR_TOLERANCE)?;
    let (major, minor) = time_frequency::semi_axes(&z);
    let stability = passivity::BalancedStability::new(z.clone())?;
    let labels = (0..n).map(|k| label_name(transforms::SequenceTransform::label(n, k, Default::default())).into());
    Ok(object! {
        "sequences" => jcv(&transforms::SequenceTransform::new(n)?.analyze(&z)), "clarke" => jcv(&transforms::ClarkeTransform::new(n)?.analyze(&z)),
        "sparse" => jcv(&transforms::SparseSequenceRealization::new(n)?.analyze(&z)), "labels" => list(labels),
        "plus" => jcv(&p.plus.phasor()), "minus" => jcv(&p.minus.phasor()), "axes" => jf(&[p.semi_major(), p.semi_minor()]), "energy" => fnum(p.energy()),
        "semi_axes" => jf(&[major, minor]), "point" => jv(&p.plus.evaluate(0.7)), "circulant" => jcv(&operators::CirculantOperator::new(z.clone())?.eigenvalues),
        "stability" => fnum(stability.margin), "abscissa" => fnum(stability.spectral_abscissa(&(CMat::from_diagonal(&z) * Complex::from(0.1)))?),
    })
}

fn signals(inp: &Value) -> Result<Value> {
    use polarization::PlaneMode;
    let x = matv(&inp["x"], 0);
    let (period, _) = x.shape();
    let z = cvec(&inp["z"]);
    let z = CMat::from_column_slice(period, 1, z.as_slice());
    let window = vs(&inp["window"]);
    let (fixed, adaptive) = (sym::PolarizedHarmonicSpectrum::analyze(&x, PlaneMode::SymmetryFixed)?, sym::PolarizedHarmonicSpectrum::analyze(&x, PlaneMode::SignalAdaptive)?);
    let conv = operators::ConvolutionOperator::from_circulant_kernel(&matv(&inp["kernel"], 0))?;
    let frame = operators::RotatingFrameOperator::new(2, cvec(&inp["ka"]), cvec(&inp["kb"]))?;
    let h = steered::SteeredConvolution::new(Mat::from_fn(x.nrows(), x.ncols(), |i, j| x[(x.nrows() - 1 - i, j)]))?;
    let structure = transforms::DftCartanStructure::new(period)?;
    let surface = conv.transfer_surface()?;
    let m = structure.multiplicities();
    let bounds = time_frequency::circular_stft_frame_bounds(&window, 2, period)?;
    let analytic = time_frequency::analytic_signal(&to_complex(&x));
    let sizes = |s: &sym::PolarizedHarmonicSpectrum| list(s.components.iter().map(|c| fnum(c.size())));
    Ok(object! {
        "joint" => jcm(&transforms::joint_dft(&x)), "analytic_map" => jcm(&transforms::analytic_map(&x)), "phasor" => jcv(&transforms::phasor(&x, 1)),
        "analytic" => jcm(&analytic), "hilbert" => jm(&operators::hilbert(&x)), "hilbert_matrix" => jm(&operators::hilbert_matrix(period, 1)),
        "convolution" => jm(&conv.apply(&x)?), "surface" => jcm(&surface), "frame" => jcm(&frame.apply(&z)?), "frame_matrix" => jm(&frame.to_real_matrix()),
        "frame_margin" => fnum(frame.min_augmented_hermitian_eigenvalue()), "pair_rho" => fnum(frame.pair_rho(3)),
        "steered" => jm(&h.apply(&x)?), "linear_part" => jm(&h.linear_part(&x)?), "nonlinear_part" => jm(&h.nonlinear_part(&x)?),
        "wiener" => list(h.wiener_kernel()?.iter().map(jm)), "sizes" => sizes(&fixed), "adaptive" => sizes(&adaptive),
        "harmonics" => list(fixed.components.iter().map(|c| c.harmonic.into())), "energy" => fnum(fixed.energy()),
        "surface_operator" => jm(&passivity::operator_from_surface(&passivity::symmetrize_surface(&surface.map(|w| w + Complex::new(0.0, 0.1))))?),
        "fractional" => jcm(&structure.fractional_power(num(&inp["t"]), false)), "multiplicities" => list([m.one, m.minus_one, m.minus_j, m.j].map(Value::from)),
        "logarithm" => jm(&structure.logarithm), "stft" => jcm(&time_frequency::ChannelUniformAnalysis::stft(&window, 2, period, true)?.apply_real(&x)?),
        "bounds" => jf(&[bounds.0, bounds.1]), "components" => jcm(&time_frequency::instantaneous_symmetrical_components(&analytic)?),
    })
}
