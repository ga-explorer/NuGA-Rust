//! The calculus of vectors, bivectors, blades and similitudes against NuGApy (fixtures/calculus_spaces.json).
mod common;
use common::{replay, space, Case, Plain};
use nuga::calculus::spaces::*;
use nuga::calculus::{Pairing, ScalarJet};
use nuga::{Bivector, Result, Subspace, Vector};

/// A blade whose orientation is not defined, with the sign for which its first large coordinate is positive.
fn unsigned(x: SubspaceTangent) -> Result<SubspaceTangent> {
    let c = x.value().plain()[1..].to_vec();
    let largest = c.iter().fold(0.0f64, |m, c| m.max(c.abs()));
    if *c.iter().find(|c| c.abs() > 0.1 * largest).unwrap() > 0.0 { Ok(x) } else { x.negative() }
}

fn run(c: &Case) -> Result<()> {
    let sp = space(c.get("space"));
    let s = &sp;
    let (vs, dvs) = (c.matrix("v"), c.matrices("dv"));
    let v: Vec<Vector> = (0..8).map(|i| vs.row(i).transpose()).collect();
    let dv: Vec<Vector> = (0..8).map(|i| dvs[i].row(0).transpose()).collect();
    let x: Vec<VectorTangent> = (0..8).map(|i| VectorTangent::new(s, v[i].clone(), dvs[i].clone()).unwrap()).collect();
    let (cs, dcs, near) = (c.matrices("c"), c.matrices("dc"), c.matrix("near"));
    let b: Vec<BivectorTangent> = (0..2).map(|i| BivectorTangent::new(&s.bivector(&cs[i]).unwrap(), dcs[2 * i..2 * i + 2].to_vec()).unwrap()).collect();
    let jet = |k: &str| ScalarJet::from_rates(c.list(k)[0], &c.list(k)[1..]);
    let (js, jw, a) = (&jet("s"), &jet("w"), &c.matrix("a"));
    let aa = &SubspaceTangent::from_vectors(&x[0..2], jw)?;
    let bb = &SubspaceTangent::from_vectors(&x[2..4], js)?;
    let tt = &SubspaceTangent::from_vectors(&x[4..7], 1.5)?;
    let ns: Vec<VectorTangent> = (0..2).map(|i| VectorTangent::new(s, near.row(i).transpose(), dvs[i + 2].clone()).unwrap()).collect();
    let nn = &SubspaceTangent::from_vectors(&ns, jw)?;
    let ll = &x[7].to_subspace()?;
    let hh = &SimilitudeTangent::from_normals(&x[0..2], js)?;
    let ee = &b[0].exp()?;
    let ss = &ee.with_scaling_factor(js)?;
    let one = |i: usize| SubspaceTangent::from_vectors(&x[i..4], 1.0);
    macro_rules! r {
        ($($name:literal: $value:expr;)*) => { $(c.check_result($name, (|| $value)(), 1e-9);)* };
    }
    r! {
        "x_plus": x[0].add(&x[1]); "x_minus": x[0].sub(&v[1]); "x_times": x[0].times(js); "x_divide": x[0].divide(js);
        "x_inner": x[0].inner_product(&x[1]); "x_norm": x[0].norm(); "x_dot": x[0].dot(&x[1]);
        "x_wedge": x[0].outer_product(&x[1]); "x_map": x[0].map_using(a);
        "b_plus": b[0].add(&b[1]); "b_minus": b[0].subtract(&b[1]); "b_times": b[0].times(js); "b_map": b[0].map_using(a);
        "b_commutator": b[0].commutator(&b[1]); "b_inner": b[0].inner_product(&b[1]); "b_magnitude": Ok(b[0].magnitude());
        "b_apply": b[0].apply_matrix(&x[0]); "b_left": b[0].left_contraction_with_vector(&x[0]); "b_exp": Ok(ee.clone()); "b_cayley": b[0].cayley();
        "a": Ok(aa.clone()); "a_times": aa.times(js); "a_divide": aa.divide(js); "a_weight": aa.with_weight(js); "a_reverse": aa.ga_reverse();
        "t_involution": tt.ga_grade_involution(); "t_conjugate": tt.ga_clifford_conjugate(); "a_inverse": aa.ga_inverse();
        "a_inner": aa.inner_product(bb); "a_magnitude": aa.magnitude(); "a_unit": aa.divide_by_magnitude(); "a_squared": aa.squared();
        "l_vector": ll.to_vector(); "a_bivector": aa.to_bivector(); "a_op_l": aa.ga_op(ll); "a_op_x": aa.outer_product_with_vector(&x[5]);
        "a_op_b": aa.ga_op(bb); "a_op_t": aa.ga_op(tt); "l_lc_t": ll.left_contraction(tt); "a_lc_t": aa.left_contraction(tt);
        "a_lc_b": aa.left_contraction(bb); "t_lc_a": tt.left_contraction(aa); "t_rc_a": tt.right_contraction(aa);
        "t_rc_l": tt.right_contraction(ll); "a_fdp_t": aa.symmetric_inner_product(tt);
        "x_lc_t": tt.vector_left_contraction(&x[0]); "t_rc_x": tt.vector_right_contraction(&x[0]);
        "a_undual": aa.ga_undual(); "a_dual": aa.ga_dual(); "a_hodge": aa.hodge_dual(); "a_unhodge": aa.hodge_undual(); "a_complement": aa.complement(js);
        "a_map": aa.map_using(a); "project": aa.project_vector(&x[4]); "reject": aa.reject_vector(&x[4]); "reflect": aa.reflect_vector(&x[4]);
        "project_l": tt.project_subspace(aa); "reject_l": ll.reject_subspace(aa); "reflect_a": bb.reflect_subspace(aa);
        "reflect_oi": tt.opns_reflect_in_ipns_subspace(aa); "reflect_io": tt.ipns_reflect_in_opns_subspace(aa); "reflect_ii": tt.ipns_reflect_in_ipns_subspace(ll);
        "mirror": aa.reflect_in_hyper_plane(&x[5]); "flatten": aa.project_on_hyper_plane(&x[5]);
        "l_plus": ll.add_subspace(x[3].to_subspace()?); "t_minus": tt.subtract_subspace(SubspaceTangent::from_vectors(&x[1..4], jw)?);
        "a_plus_own": aa.add_subspace(aa.times(js)?); "a_plus_b": aa.add_subspace(nn);
        "join": unsigned(aa.join(ll)?); "meet": unsigned(tt.meet(one(1)?)?); "join_fails": aa.join(aa.value());
        "angles": aa.get_principal_angles(nn); "distance": aa.get_geodesic_distance(nn); "slerp": aa.slerp(nn, ScalarJet::from_rates(0.3, &[0.2, -1.0]));
        "mean": aa.get_karcher_mean(&[aa.clone(), nn.clone()], 200);
        "s": Ok(ss.clone()); "h": Ok(hh.clone()); "s_compose": ss.compose(hh); "s_inverse": ss.get_inverse(); "s_conjugate": ss.map_similitude(hh);
        "s_log": ss.get_logarithm_bivector(); "s_vector": ss.map_vector(&x[2]); "s_blade": hh.map_subspace(aa); "s_bivector": ss.map_bivector(&b[1]);
        "s_factor": Ok(ss.scaling_factor());
        "tangent": tangent_bivector(aa, &b[1]); "log": geodesic_logarithm(aa, nn); "exp": geodesic_exponential(aa, &b[1]);
        "transport": parallel_transport(aa, &b[0], &b[1]); "curvature": sectional_curvature(aa, &b[0], &b[1]);
        "curvature_plain": sectional_curvature(aa.value(), b[0].value(), b[1].value()); "log_plain": geodesic_logarithm(aa.value(), nn.value());
        "exp_adjoint": exponential_adjoint(b[0].value(), a); "log_adjoint": logarithm_adjoint(ee.value(), a);
        "exp_condition": exponential_condition(b[0].value()); "log_condition": logarithm_condition(ee.value());
    }
    if c.expects("planes") {
        let mut planes = b[0].get_invariant_subspaces()?;
        planes.sort_by(|p, q| q.value().abs_weight().total_cmp(&p.value().abs_weight()));
        let squares: Vec<ScalarJet> = planes.iter().map(|p| p.weight() * p.value().weight()).collect();
        c.check("planes", squares, 1e-10);
    }

    // operators
    let x0 = &SpaceVector::new(s, v[0].as_slice())?;
    let bv: &Bivector = b[0].value();
    let blade: &Subspace = aa.value();
    let sim = ss.value();
    let (ra, rs, rb) = (&aa.derivative(1), &ss.derivative(1), &s.bivector(&dcs[0])?);
    let turned = b[1].value().apply_matrix(&v[1])?;
    let fx = |x: &VectorTangent| x.times(x.norm_squared()?)?.add(constant::<VectorTangent>(&turned, x.space(), x.count())?.times(x.dot(&v[2])?)?);
    let fb = |q: &BivectorTangent| q.commutator(b[1].value())?.times(q.norm_squared());
    let phi = |t: &SubspaceTangent| Ok(t.inner_product(bb.value())? + t.magnitude_squared()?);
    let psi = |t: &SimilitudeTangent| t.map_vector(&v[1])?.dot(&v[2]);
    let two = |(t, y): &(SimilitudeTangent, VectorTangent)| t.map_vector(y)?.dot(&v[2]);
    let g = |q: &BivectorTangent| q.apply_matrix(&v[1])?.dot(&v[2]);
    let pair = (sim.clone(), x0.clone());
    r! {
        "d_x": differential(fx, x0, &dv[0]); "d_a": differential(phi, blade, ra); "d_s": differential(psi, sim, rs);
        "d_two": differential(two, &pair, &(rs.clone(), dv[0].clone()));
        "jac_x": jacobian(fx, x0); "jac_b": jacobian(fb, bv); "jac_s": jacobian(|t| t.map_vector(&v[1]), sim);
        "grad_x": gradient(|x| fx(x)?.dot(&v[3]), x0); "grad_b": gradient(g, bv); "grad_be": gradient_with(g, bv, Pairing::Euclidean);
        "grad_a": gradient(phi, blade); "grad_s": gradient(psi, sim); "grad_two": gradient(two, &pair);
        "div": divergence(fx, x0); "curl": curl(fx, x0, Pairing::Metric);
        "second_x": Ok(second_differential(fx, x0, &dv[0], &dvs[0].row(1).transpose(), None)?.value);
        "second_b": Ok(second_differential_along(|q| q.exp()?.map_vector(&v[1]), bv, rb, None)?.value);
        "second_a": Ok(second_differential_along(phi, blade, ra, None)?.value); "second_s": Ok(second_differential_along(psi, sim, rs, None)?.value);
        "fd_a": Ok(finite_difference(|t: &Subspace| t.map_using(a), blade, ra, None)?.value);
        "fd_s": Ok(finite_difference(|t: &nuga::Similitude| t.compose(hh.value()), sim, rs, None)?.value);
        "fd_x": Ok(finite_difference(|y: &SpaceVector| Ok(a * &y.value * y.value.norm_squared()), x0, &dv[0], None)?.value);
    }
    Ok(())
}

#[test]
fn calculus_of_spaces_like_nugapy() {
    replay("calculus_spaces", |c| run(c).unwrap());
}
