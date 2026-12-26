//! The calculus of multivectors and surfaces against NuGApy (fixtures/calculus.json).
mod common;
use common::{replay, Case};
use nuga::algebra::{GeometricAlgebra, Multivector};
use nuga::calculus::*;
use nuga::{Mat, Result};

fn scalar_jets(c: &Case) {
    let (x, y) = (c.number("x"), c.number("y"));
    let taylor = Truncation::taylor(4);
    let multi = Truncation::multilinear(3).unwrap();
    let jet = |t: &Truncation, v: &[f64]| ScalarJet::new(t, v.to_vec()).unwrap();
    let pairs = [
        ("taylor", jet(&taylor, &[x, 0.3, -0.2, 0.5, 0.1]), jet(&taylor, &[y, -0.4, 0.7, 0.2, -0.3])),
        ("directions", ScalarJet::from_rates(x, &[0.5, -1.0]), ScalarJet::from_rates(y, &[2.0, 0.25])),
        ("multilinear", jet(&multi, &[x, 1., 0.5, -0.2, 0.3, 0., 0.1, 0.7]), jet(&multi, &[y, 0.2, 1., 0.4, -0.6, 0.3, 0., 0.2])),
    ];
    for (name, a, b) in pairs {
        let r = [
            &a + &b, &a - 2.0, 3.0 - &a, &a * &b, &a / &b, 2.0 / &b, a.powi(3), a.powi(-2), a.powf(0.7), a.pow(&b), a.exp(), a.ln(), a.sqrt(), a.sin(), a.cos(), a.tan(),
            a.sinh(), a.cosh(), a.tanh(), a.asin(), a.acos(), a.atan(), a.asinh(), (&b + 1.0).acosh(), a.atanh(), a.atan2(&b), (-&a).abs(),
        ];
        c.check(name, r.iter().map(|q| q.coefficients().to_vec()).collect::<Vec<_>>(), 1e-13);
    }
}

fn operators(c: &Case) -> Result<()> {
    let metric = c.matrix("metric");
    let n = metric.nrows();
    let ga = GeometricAlgebra::from_metric(&metric)?;
    let m = |key: &str| ga.multivector(&c.list(key)).unwrap();
    let (x, a, b, k3, v, va, vb) = (m("X"), m("A"), m("B"), m("C"), m("v"), m("a"), m("b"));
    let e = |i: &[usize]| i.to_vec();
    let f = |x: &MultivectorJet| x.gp(&k3)?.gp(&x.reverse())?.add(&x.exp()?.times(0.5));
    let h = |x: &MultivectorJet| x.gp(x)?.gp(&k3)?.add(&x.op(&k3)?.lcp(x)?.times(2.0));
    let q = |x: &MultivectorJet| Ok(x.gp(x)?.scalar_part() + x.get(&e(&[0])) * x.get(&e(&[0, 1])));
    let k = |x: &MultivectorJet| x.times_jet(&x.sp(x)?)?.add(&x.op(&k3)?);
    let t = 1e-11;
    c.check("diff_f", differential(f, &x, &a)?, t);
    c.check("diff_h", differential(h, &x, &a)?, t);
    c.check("diff_q", differential(q, &x, &a)?, t);
    c.check("higher", higher_differential(f, &x, &a, 3)?, t);
    c.check("mixed", mixed_differential(h, &x, &[a.clone(), b.clone(), k3.clone()])?, t);
    c.check("second", second_differential(f, &x, &a, &b)?, t);
    c.check("inverse", differential(|x| x.inverse(), &x, &a)?, 1e-9);
    c.check("sin", differential(|x| x.sin(), &x, &a)?, t);
    c.check("cosh", second_differential(|x| x.cosh(), &x, &a, &b)?, t);
    c.check("power", differential(|x| x.powi(4), &x, &a)?, t);
    c.check("enorm", differential(|x| x.enorm(), &x, &a)?, t);
    c.check("dual", differential(|x| x.edual(None)?.gp(x), &x, &a)?, t);
    c.check("jacobian", jacobian(h, &x, Some(&[1, 2]), None, None)?.matrix, t);
    c.check("jacobian_part", jacobian(k, &v, Some(&[1]), Some(&[2]), None)?.matrix, t);
    let turned = |x: &MultivectorJet| {
        let mut images = vec![x.constant_like(&v).add(&x.grade(1))?, x.constant_like(&va)];
        images.resize(n, x.constant_like(&vb));
        outermorphism(&images, &x.constant_like(&k3))
    };
    c.check("outermorphism", differential(turned, &a, &b)?, t);
    let euclid = Variable::all().pairing(Pairing::Euclidean);
    c.check("derivative_e", derivative(h, &x, &euclid, Side::Left)?, t);
    let ops = |u: &[MultivectorJet]| u[0].op(&u[1])?.gp(&k3);
    c.check("simplicial_e", simplicial_derivative(ops, &[va.clone(), vb.clone()], None, Pairing::Euclidean)?, t);
    macro_rules! products {
        ($($name:ident),*) => {$(c.check(concat!("p_", stringify!($name)), differential(|x| x.$name(&x.reverse().gp(&k3)?), &x, &a)?, t);)*};
    }
    products!(gp, op, lcp, rcp, fdp, hip, cp, acp, egp, elcp, ercp, efdp, ehip, ecp, eacp);
    let all = Variable::all();
    if !c.expects("derivative") {
        assert!(derivative(h, &x, &all, Side::Left).is_err());
        return Ok(());
    }
    let t = 1e-10;
    c.check("derivative", derivative(h, &x, &all, Side::Left)?, t);
    c.check("derivative_1", derivative(h, &x, &Variable::grade(1), Side::Left)?, t);
    c.check("derivative_right", derivative(h, &x, &Variable::grades(&[0, 2]), Side::Right)?, t);
    c.check("within", derivative(h, &x, &Variable::grade(1).within(&va.op(&vb)?), Side::Left)?, t);
    c.check("vector_derivative", vector_derivative(k, &v, Part::Full, &all)?, t);
    c.check("gradient", gradient(q, &v, &all)?, t);
    c.check("divergence", divergence(k, &v, &all)?, t);
    c.check("curl", curl(k, &v, &all)?, t);
    c.check("laplacian", laplacian(k, &v, &all)?, t);
    c.check("laplacian_q", laplacian(q, &v, &all)?, t);
    c.check("adjoint", adjoint(h, &x, &b, &all)?, t);
    c.check("adjoint_q", adjoint(q, &x, &b, &all)?, t);
    c.check("simplicial", simplicial_derivative(ops, &[va.clone(), vb.clone()], None, Pairing::Metric)?, t);
    c.check("versor_map", differential(|x| versor_map(&x.exp()?, &x.constant_like(&k3)), &va.op(&vb)?, &v.op(&va)?)?, t);
    c.check("norm", differential(|x| x.norm(), &v, &va)?, t);
    Ok(())
}

fn surface(c: &Case) -> Result<()> {
    let at = c.list("at");
    let euclidean = matches!(c.name.as_str(), "surface_torus" | "surface_ellipsoid");
    let metric: &[f64] = if euclidean { &[1.0, 1.0, 1.0] } else { &[1.0, 1.0, 1.0, -1.0] };
    let ga = GeometricAlgebra::from_metric(&Mat::from_diagonal(&nuga::Vector::from_row_slice(metric)))?;
    let n = metric.len();
    let e: Vec<Multivector> = ga.vectors(&nuga::mat::eye(n))?;
    let sum = |c: Vec<ScalarJet>| {
        let mut total = MultivectorJet::from_scalar_jet(&ga, &(&c[0] * 0.0));
        for (s, v) in c.iter().zip(&e) {
            total = total.add(&MultivectorJet::from_scalar_jet(&ga, s).gp(v)?)?;
        }
        Ok(total)
    };
    let x = ga.vector(&at);
    let p = match c.name.as_str() {
        "surface_torus" => {
            let f = |u: &[ScalarJet]| {
                let r = 2.0 + 0.5 * u[1].cos();
                sum(vec![&r * u[0].cos(), &r * u[0].sin(), 0.5 * u[1].sin()])
            };
            VectorManifold::from_parametrization(f, 2, None)?.at(&at)?
        }
        "surface_surface4" => {
            let f = |u: &[ScalarJet]| sum(vec![u[1].cosh(), &u[0] * &u[1], u[0].sin(), 0.3 * &u[0] * &u[0]]);
            VectorManifold::from_parametrization(f, 2, None)?.at(&at)?
        }
        "surface_ellipsoid" => {
            let f = |x: &MultivectorJet| Ok(vec![x.get(&[0]).powi(2) + 2.0 * x.get(&[1]).powi(2) + 0.5 * x.get(&[2]).powi(2)]);
            VectorManifold::from_equations(f, None).at(&x?)?
        }
        "surface_hyper" => VectorManifold::from_equations(|x: &MultivectorJet| Ok(vec![x.sp(x)?]), None).at(&x?)?,
        _ => {
            let f = |x: &MultivectorJet| Ok(vec![x.sp(x)?, x.get(&[0]) * x.get(&[1]) + x.get(&[2])]);
            VectorManifold::from_equations(f, None).at(&x?)?
        }
    };
    let d = c.matrix("directions");
    let tangent = |i: usize| p.project(&ga.vector(d.row(i).transpose().as_slice())?);
    let (a, b) = (tangent(0)?, tangent(1)?);
    let fixed = ga.vector(&[1.0, 2.0, 0.5, 0.3][..n])?;
    let field = |x: &MultivectorJet| {
        let square = MultivectorJet::from_scalar_jet(x.algebra(), &x.get(&[0]).powi(2));
        x.times_jet(&x.get(&[1]))?.add(&x.op(&fixed)?)?.add(&square)
    };
    let scalar = |x: &MultivectorJet| Ok(x.get(&[0]) * x.get(&[1]) + x.get(&[n - 1]).sin());
    let t = 1e-11;
    c.check("a", &a, t);
    c.check("blade", p.tangent_blade(), t);
    c.check("second_form", p.second_fundamental_form(&a, &b)?, t);
    c.check("shape_bivector", p.shape_bivector(&a)?, t);
    c.check("mean_vector", p.mean_curvature_vector()?, t);
    c.check("curvature_bivector", p.curvature_bivector(&a, &b)?, t);
    c.check("sectional", p.sectional_curvature(&a, &b)?, t);
    c.check("ricci", p.ricci_curvature(&a, &b)?, t);
    c.check("scalar", p.scalar_curvature(), t);
    c.check("directional", p.directional_derivative(field, &a, false)?, t);
    c.check("covariant", p.directional_derivative(field, &a, true)?, t);
    c.check("vector_derivative", p.vector_derivative(field, Part::Full, false)?, t);
    c.check("gradient", p.gradient(scalar)?, t);
    c.check("divergence", p.divergence(field)?, t);
    c.check("curl", p.curl(field)?, t);
    c.check("laplacian_scalar", p.laplacian(scalar)?.scalar_part(), t);
    c.check("laplacian_vector", p.laplacian(|x| x.times(2.0).add(&x.times_jet(&x.sp(x)?)?))?, t);
    if c.expects("normal") {
        c.check("normal", p.normal()?, t);
        c.check("shape_operator", p.shape_operator(&a, None)?, t);
        c.check("mean", p.mean_curvature(None)?, t);
    }
    if c.expects("principal") {
        c.check("principal", p.principal_curvatures(None)?.values, t);
    }
    if c.expects("gram") {
        let g = |u: &[ScalarJet]| Ok(u[0].sin() * &u[1] + &u[0] * &u[0]);
        c.check("gram", p.gram_matrix().clone(), t);
        c.check("reciprocal", p.reciprocal_vectors()?, t);
        c.check("c_laplacian", p.laplacian_of_coordinates(g)?.scalar_part(), t);
        c.check("c_gradient", p.vector_derivative_of_coordinates(g, Part::Full, false)?, t);
    }
    Ok(())
}

#[test]
fn calculus_like_nugapy() {
    replay("calculus", |c| match c.name.as_str() {
        "scalar_jet" => scalar_jets(c),
        "operators" => operators(c).unwrap(),
        _ => surface(c).unwrap(),
    });
}
