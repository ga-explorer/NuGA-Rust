//! Derivatives of derivatives, integrals, and alternating and differential forms.
use std::f64::consts::PI;

use nuga::algebra::{GeometricAlgebra, Multivector};
use nuga::calculus::integration::{AdaptiveOptions, IntegrationDomain, QuadratureRule};
use nuga::calculus::*;
use nuga::forms::{AlternatingForm, DifferentialForm};
use nuga::mat::{self, Mat};
use nuga::rng::Rng;
use nuga::{BilinearForm, Outermorphism, Result, Space};

type R = Result<()>;

fn algebras() -> [GeometricAlgebra; 3] {
    let general = mat::from_row_slice(3, 3, &[-1.0, 0.3, 0.0, 0.3, 1.0, 0.2, 0.0, 0.2, 2.0]);
    [GeometricAlgebra::from_signature(3, 0, 0).unwrap(), GeometricAlgebra::from_metric(&general).unwrap(), GeometricAlgebra::from_diagonal(&[1.0, 1.0, 0.0]).unwrap()]
}
fn space() -> (GeometricAlgebra, [Multivector; 3]) {
    let ga = algebras()[0].clone();
    let e = [0, 1, 2].map(|i| ga.vector_term(i, 1.0).unwrap());
    (ga, e)
}
#[track_caller]
fn near(a: &Multivector, b: &Multivector, tolerance: f64) {
    let error = a.sub(b).unwrap().enorm();
    assert!(error <= tolerance * (1.0 + b.enorm()), "{error:e}");
}
#[track_caller]
fn same(a: f64, b: f64, tolerance: f64) {
    assert!((a - b).abs() <= tolerance * (1.0 + b.abs()), "{a} {b}");
}
fn vector(ga: &GeometricAlgebra, rng: &mut Rng) -> Multivector {
    ga.random_vector(rng, None).unwrap()
}
fn dot(v: &[f64], x: &MultivectorJet) -> ScalarJet {
    x.get(&[0]) * v[0] + x.get(&[1]) * v[1] + x.get(&[2]) * v[2]
}
fn draw_form(ga: &GeometricAlgebra, rng: &mut Rng, k: usize) -> DifferentialForm {
    let a: Vec<Multivector> = (0..3).map(|_| ga.random_k_vector(rng, k, None).unwrap()).collect();
    let v: Vec<Vec<f64>> = (0..2).map(|_| (0..3).map(|_| rng.standard_normal()).collect()).collect();
    DifferentialForm::new(ga, k, move |x| {
        let s = dot(&v[0], x);
        MultivectorJet::combination(&[&s * &s, dot(&v[1], x).sin()], &a[..2])?.add(&a[2])
    })
    .unwrap()
}
fn draw_map(ga: &GeometricAlgebra, rng: &mut Rng, m: usize) -> impl Fn(&[ScalarJet]) -> Result<MultivectorJet> + Clone + Send + Sync + 'static {
    let c: Vec<Multivector> = (0..=m).map(|_| vector(ga, rng)).collect();
    move |u| {
        let numbers: Vec<ScalarJet> = (0..m).map(|i| &u[i] + (&u[i] * &u[(i + 1) % m]).sin() * 0.3).collect();
        MultivectorJet::combination(&numbers, &c[..m])?.add(&c[m])
    }
}
fn sphere(radius: f64, center: &Multivector) -> IntegrationDomain {
    let (_, e) = space();
    let center = center.clone();
    let f = move |u: &[ScalarJet]| MultivectorJet::combination(&[u[0].sin() * u[1].cos(), u[0].sin() * u[1].sin(), u[0].cos()], &e)?.times(radius).add(&center);
    IntegrationDomain::from_parametrization(f, &[(0.0, PI), (0.0, 2.0 * PI)], &[false, true], false).unwrap()
}

#[test]
fn derivatives_of_derivatives() -> R {
    let mut rng = Rng::new(1);
    let all = Variable::all();
    for ga in &algebras()[..2] {
        let (a, b, x) = (ga.random_multivector(&mut rng, None)?, ga.random_multivector(&mut rng, None)?, vector(ga, &mut rng));
        let f = |y: &MultivectorJet| y.constant_like(&a).gp(y)?.gp(&b)?.gp(y)?.gp(y)?.add(&y.constant_like(&b).times_jet(&y.gp(y)?.scalar_part().sin())?);
        let phi = |y: &MultivectorJet| Ok(y.gp(y)?.scalar_part().powi(2));
        near(&curl(|y| curl(f, y, &all), &x, &all)?, &ga.zero(), 1e-10);
        near(&divergence(|y| divergence(f, y, &all), &x, &all)?, &ga.zero(), 1e-10);
        near(&vector_derivative(|y| vector_derivative(f, y, Part::Full, &all), &x, Part::Full, &all)?, &laplacian(f, &x, &all)?, 1e-10);
        near(&differential(|y| differential(f, y, &y.constant_like(&a)), &x, &b)?, &mixed_differential(f, &x, &[a.clone(), b.clone()])?, 1e-10);
        near(&differential(|y| higher_differential(f, y, &y.constant_like(&a), 2), &x, &a)?, &higher_differential(f, &x, &a, 3)?, 1e-10);
        same(divergence(|y| gradient(phi, y, &all), &x, &all)?.scalar_part(), laplacian(phi, &x, &all)?, 1e-10);
        // The variables of the inner and the outer derivative stay apart.
        let mixed = differential(|y| differential(|z| y.gp(z)?.gp(y), &y.constant_like(&a), &y.constant_like(&b)), &x, &a)?;
        near(&mixed, &a.gp(&b)?.gp(&x)?.add(&x.gp(&b)?.gp(&a)?)?, 1e-10);
        near(&differential(|y| differential(|z| z.gp(z), &y.constant_like(&x), y), &x, &a)?, &a.gp(&x)?.add(&x.gp(&a)?)?, 1e-10);
        // At a point that is not a jet the derivative by y would be lost, which is an error.
        assert!(differential(|y| y.add(&differential(|z| y.gp(z)?.gp(y), &a, &b)?), &x, &a).is_err());
        near(&differential(|y| y.add(&differential(|z| z.gp(z), &a, &b)?), &x, &a)?, &a, 1e-12);
        assert!(differential(|_| nuga::error::value_err::<MultivectorJet>("stop"), &x, &a).is_err());
        near(&differential(|z| z.gp(z), &a, &b)?, &a.gp(&b)?.add(&b.gp(&a)?)?, 1e-12);
    }
    Ok(())
}

#[test]
fn rules_are_exact_for_polynomials() -> R {
    for n in [1, 2, 5, 16, 101] {
        let r = QuadratureRule::gauss_legendre(n)?;
        for p in 0..(2 * n as i32).min(40) {
            same(r.nodes.iter().zip(&r.weights).map(|(x, w)| w * x[0].powi(p)).sum(), 1.0 / (p + 1) as f64, 1e-13);
        }
    }
    let r = QuadratureRule::simplex(3, 4)?;
    let factorial = |k: i32| (1..=k).map(f64::from).product::<f64>();
    for (p, q, s) in (0..6).flat_map(|p| (0..6 - p).flat_map(move |q| (0..6 - p - q).map(move |s| (p, q, s)))) {
        let sum: f64 = r.nodes.iter().zip(&r.weights).map(|(x, w)| w * x[0].powi(p) * x[1].powi(q) * x[2].powi(s)).sum();
        same(sum, factorial(p) * factorial(q) * factorial(s) / factorial(p + q + s + 3), 1e-14);
    }
    assert!(QuadratureRule::gauss_legendre(0).is_err());
    Ok(())
}

#[test]
fn known_sizes_and_moments() -> R {
    let (ga, e) = space();
    let ball = sphere(2.0, &e[0]);
    same(ball.measure(12)?, 16.0 * PI, 1e-11);
    near(&ball.directed_measure(8)?, &ga.zero(), 1e-12);
    let solid = ball.cone(&ga.vector(&[0.0, 0.0, 5.0])?)?.moments(None, true, 12)?;
    same(solid.mass, 32.0 * PI / 3.0, 1e-11);
    near(&solid.centroid, &e[0], 1e-11);
    same(solid.second_moment[(1, 1)], 32.0 * 4.0 * PI / 15.0, 1e-11);
    let axes = [e[0].clone(), e[1].clone()];
    let ring = IntegrationDomain::curve(move |t| Ok(MultivectorJet::combination(&[t.cos(), t.sin()], &axes)?.times(3.0)), 0.0, 2.0 * PI, true)?;
    assert!(ring.boundary().is_none());
    near(&ring.cone(&ga.zero())?.directed_measure(8)?, &e[0].op(&e[1])?.times(9.0 * PI), 1e-12);
    let brick = IntegrationDomain::parallelepiped(&e[0], &[e[0].times(2.0), e[1].times(3.0), e[0].add(&e[2].times(4.0))?])?;
    same(brick.measure(4)?, 24.0, 1e-13);
    assert_eq!(brick.boundary().unwrap().count(), 6);
    let plane = GeometricAlgebra::from_diagonal(&[1.0, -1.0])?;
    let time = IntegrationDomain::simplex(&[plane.zero(), plane.vector(&[5.0, 3.0])?])?;
    same(time.measure(4)?, 4.0, 1e-14);
    same(IntegrationDomain::polyline(&[ga.zero(), e[0].clone(), e[0].add(&e[1])?], true)?.measure(4)?, 2.0 + 2f64.sqrt(), 1e-14);

    let points = Mat::from_fn(8, 3, |i, j| (i >> (2 - j) & 1) as f64);
    let quads = [[0, 1, 3, 2], [4, 6, 7, 5], [0, 4, 5, 1], [2, 3, 7, 6], [0, 2, 6, 4], [1, 5, 7, 3]];
    let faces: Vec<[usize; 3]> = quads.iter().flat_map(|q| [[q[0], q[1], q[2]], [q[0], q[2], q[3]]]).collect();
    let cube = IntegrationDomain::mesh(&ga, &points, &faces)?;
    same(cube.measure(4)?, 6.0, 1e-14);
    assert!(cube.boundary().is_none());
    let m = cube.cone(&ga.vector(&[3.0, -1.0, 0.4])?)?.moments(None, true, 4)?;
    same(m.mass, 1.0, 1e-13);
    near(&m.centroid, &ga.vector(&[0.5, 0.5, 0.5])?, 1e-13);
    let e3 = Space::euclidean(3)?;
    assert!((m.inertia(&e3, None)?.matrix() - mat::eye(3) / 6.0).norm() < 1e-12);
    same(m.inertia(&e3, Some(&ga.zero()))?.matrix()[(0, 1)], -0.25, 1e-12);
    let open = IntegrationDomain::mesh(&ga, &points, &[[0, 1, 2], [1, 3, 2], [2, 3, 4]])?;
    let (exact, sampled) = (open.moments(None, false, 4)?, open.moments(Some(&|_| Ok(1.0)), false, 4)?);
    assert!((exact.second_moment - sampled.second_moment).norm() < 1e-14);
    let edge = open.boundary().unwrap();
    assert!(edge.count() == 5 && edge.boundary().is_none());
    assert!(IntegrationDomain::mesh(&ga, &points, &[[0, 1, 1]]).is_err() && open.moments(None, true, 4).is_err());
    Ok(())
}

#[test]
fn adaptive_integrals() -> R {
    let (ga, e) = space();
    let axis = [e[0].clone()];
    let line = IntegrationDomain::curve(move |t| MultivectorJet::combination(&[t.clone()], &axis), -1.0, 2.0, false)?;
    let options = AdaptiveOptions::default();
    let peak = line.integrate_adaptive(|x| Ok(1.0 / (1e-4 + x.get(&[0]).powi(2))), &options)?;
    let exact = 100.0 * (200f64.atan() + 100f64.atan());
    assert!(peak.converged && (peak.value - exact).abs() <= peak.error && peak.error <= 1e-10 * exact);
    let hard = AdaptiveOptions { relative_tolerance: 1e-15, max_evaluations: 500, ..options.clone() };
    let root = line.integrate_adaptive(|x| Ok(x.get(&[0]).abs().sqrt()), &hard)?;
    assert!(!root.converged && root.error > 0.0);
    let triangle = IntegrationDomain::simplex(&[ga.zero(), e[0].clone(), e[1].clone()])?;
    let part = triangle.integrate_directed_adaptive(|x, s| Ok((-10.0 * x.get(&[0])).exp() * s.get(&[0, 1])), &options)?;
    assert!(part.converged);
    same(part.value, (9.0 + (-10f64).exp()) / 100.0, 1e-11);
    assert!(line.integrate_adaptive(|_| Ok(f64::NAN), &options).is_err());
    Ok(())
}

#[test]
fn stokes_pullbacks_and_potentials() -> R {
    let mut rng = Rng::new(2);
    let plane = GeometricAlgebra::from_signature(2, 0, 0)?;
    for ga in &algebras() {
        for k in 0..=3 {
            let (w, z, x, center) = (draw_form(ga, &mut rng, k), draw_form(ga, &mut rng, 1), vector(ga, &mut rng), vector(ga, &mut rng));
            let at = |w: &DifferentialForm| w.at(&x).unwrap().components().clone();
            let d = w.exterior_derivative()?;
            near(&at(&d.exterior_derivative()?), &ga.zero(), 1e-11);
            if k == 3 {
                continue;
            }
            let (f, bounds) = (draw_map(ga, &mut rng, k + 1), vec![(0.0, 1.0); k + 1]);
            let corners: Vec<_> = (0..k + 2).map(|_| vector(ga, &mut rng)).collect();
            for domain in [
                IntegrationDomain::from_parametrization(f.clone(), &bounds, &[], false)?, IntegrationDomain::from_parametrization(f.clone(), &bounds, &[], true)?,
                IntegrationDomain::simplex(&corners)?,
            ] {
                let left = d.integrate(&domain, 9)?;
                same(left, w.integrate(&domain.boundary().unwrap(), 12)?, 1e-7);
                same(d.integrate(&domain.reversed(), 9)?, -left, 1e-12);
            }
            let sign = if k % 2 == 0 { 1.0 } else { -1.0 };
            near(&at(&w.wedge(&z).exterior_derivative()?), &at(&d.wedge(&z).add(&w.wedge(&z.exterior_derivative()?).times(sign))?), 1e-10);
            let points = [x.clone()];
            assert!(d.is_closed(&points, 1e-10)? && !w.is_closed(&points, 1e-10)?);
            near(&at(&d.potential(&center, 16)?.exterior_derivative()?), &at(&d), 1e-10);
            assert!(w.sub(&d.potential(&center, 16)?)?.is_closed(&points, 1e-9)?);
            let g = draw_map(ga, &mut rng, 2);
            let h = g.clone();
            let flat = move |y: &MultivectorJet| h(&[y.get(&[0]), y.get(&[1])]);
            let y = plane.vector(&[0.4, 0.7])?;
            let pulled = w.pull_back(flat.clone(), &plane)?;
            if k < 2 {
                near(pulled.exterior_derivative()?.at(&y)?.components(), d.pull_back(flat, &plane)?.at(&y)?.components(), 1e-10);
            } else {
                let square = IntegrationDomain::parallelepiped(&plane.zero(), &plane.vectors(&mat::eye(2))?)?;
                same(pulled.integrate(&square, 8)?, w.integrate(&IntegrationDomain::from_parametrization(g, &[(0.0, 1.0); 2], &[], false)?, 8)?, 1e-10);
            }
        }
    }
    Ok(())
}

#[test]
fn metric_operations_of_forms() -> R {
    let mut rng = Rng::new(3);
    let all = Variable::all();
    for (ga, s) in algebras().iter().zip([1.0, -1.0]) {
        let x = vector(ga, &mut rng);
        let volume = AlternatingForm::volume(ga)?;
        for k in 0..=3 {
            let mut draw = || AlternatingForm::new(ga.random_k_vector(&mut rng, k, None).unwrap(), k).unwrap();
            let (a, b) = (draw(), draw());
            near(a.wedge(&b.hodge_dual()?)?.components(), volume.times(a.inner_product(&b)?).components(), 1e-11);
            near(AlternatingForm::from_multivector(&a.to_multivector()?, k)?.components(), a.components(), 1e-11);
            let sign = |n: usize| if n % 2 == 0 { s } else { -s };
            near(a.hodge_dual()?.hodge_dual()?.components(), a.times(sign(k * (3 - k))).components(), 1e-11);
            let w = draw_form(ga, &mut rng, k);
            let at = |w: &DifferentialForm| w.at(&x).unwrap().components().clone();
            near(&at(&w.laplacian()?), &laplacian(|y| w.components(y), &x, &all)?, 1e-10);
            near(&at(&DifferentialForm::from_field(ga, k, w.to_field())?), &at(&w), 1e-11);
            if k > 0 {
                near(&at(&w.codifferential()?), &at(&w.hodge_dual().exterior_derivative()?.hodge_dual().times(sign(3 * (k + 1) + 1))), 1e-10);
            }
        }
        let c = ga.random_multivector(&mut rng, None)?;
        let field = move |y: &MultivectorJet| Ok(y.gp(&c)?.gp(y)?.grade(1));
        let div = divergence(&field, &x, &all)?;
        near(DifferentialForm::from_field(ga, 1, field.clone())?.codifferential()?.at(&x)?.components(), &div.neg(), 1e-10);
        near(DifferentialForm::flux(ga, field)?.exterior_derivative()?.at(&x)?.components(), volume.times(div.scalar_part()).components(), 1e-10);
    }
    Ok(())
}

#[test]
fn alternating_forms() -> R {
    let (mut rng, ga) = (Rng::new(4), algebras()[2].clone());
    let (u, v, w) = (vector(&ga, &mut rng), vector(&ga, &mut rng), AlternatingForm::new(ga.random_k_vector(&mut rng, 2, None)?, 2)?);
    let (a, b) = (AlternatingForm::linear(&ga, &[1.0, 2.0, 3.0])?, AlternatingForm::linear(&ga, &[-1.0, 0.5, 2.0])?);
    same(a.wedge(&b)?.evaluate(&[&u, &v])?, a.evaluate(&[&u])? * b.evaluate(&[&v])? - a.evaluate(&[&v])? * b.evaluate(&[&u])?, 1e-13);
    let value = w.evaluate(&[&u, &v])?;
    same(value, -w.evaluate(&[&v, &u])?, 1e-14);
    same(value, w.interior(&u)?.evaluate(&[&v])?, 1e-14);
    same(value, (0..9).map(|i| w.get(&[i / 3, i % 3]) * u.get(&[i / 3]) * v.get(&[i % 3])).sum(), 1e-14);
    let (m, plane) = (Mat::from_fn(3, 2, |_, _| rng.standard_normal()), Space::euclidean(2)?);
    let flat = GeometricAlgebra::from_space(&plane);
    let (p, q) = (flat.random_vector(&mut rng, None)?, flat.random_vector(&mut rng, None)?);
    let image = |p: &Multivector| ga.vector((&m * p.to_vector(Some(2)).unwrap()).as_slice()).unwrap();
    let expected = w.evaluate(&[&image(&p), &image(&q)])?;
    same(w.pull_back_by_matrix(&m, &flat)?.evaluate(&[&p, &q])?, expected, 1e-13);
    let f = Outermorphism::from_matrix(&plane, &m, Some(&Space::euclidean(3)?))?;
    same(w.pull_back(&f)?.evaluate(&[&p, &q])?, expected, 1e-13);
    assert!(a.to_multivector().is_err() && a.hodge_dual().is_err() && a.evaluate(&[&u, &v]).is_err() && a.add(&w).is_err());
    let e3 = Space::euclidean(3)?;
    let form = BilinearForm::from_matrix(&e3, &Mat::from_fn(3, 3, |_, _| rng.standard_normal()))?;
    assert!((AlternatingForm::from_bilinear(&form)?.to_bilinear(&e3)?.matrix() - form.skew_part()?.matrix()).norm() < 1e-14);
    Ok(())
}

#[test]
fn work_flux_and_electrodynamics() -> R {
    let (ga, e) = space();
    same(DifferentialForm::flux(&ga, |x| Ok(x.clone()))?.integrate(&sphere(2.0, &ga.zero()), 12)?, 32.0 * PI, 1e-11);
    let axes = e.clone();
    let path = IntegrationDomain::curve(move |t| MultivectorJet::combination(&[(t + 1.0) * t.cos(), (t + 1.0) * t.sin(), t * t], &axes), 0.0, 3.0, false)?;
    let work = DifferentialForm::from_field(&ga, 1, |x| x.times_jet(&-x.gp(x)?.scalar_part().powf(-1.5)))?;
    let end = 1.0 / 97f64.sqrt();
    same(work.integrate(&path, 40)?, end - 1.0, 1e-11);
    same(work.integrate_adaptive(&path, &AdaptiveOptions::default())?.value, end - 1.0, 1e-11);
    same(work.potential(&e[0], 40)?.at(&e[0].add(&e[1])?)?.components().scalar_part(), 0.5f64.sqrt() - 1.0, 1e-11);
    same(DifferentialForm::function(&ga, |x| Ok(x.get(&[2])))?.integrate(&path.boundary().unwrap(), 8)?, 9.0, 1e-12);
    // A plane wave: dF = 0 is Faraday's law, and δF = 0 the law without sources.
    let st = GeometricAlgebra::from_diagonal(&[-1.0, 1.0, 1.0, 1.0])?;
    let phase = |x: &MultivectorJet| (x.get(&[3]) - x.get(&[0])) * 2.0;
    let potential = DifferentialForm::from_functions(&st, 1, vec![(vec![1], Box::new(move |x| Ok(phase(x).sin()))), (vec![2], Box::new(move |x| Ok(phase(x).cos())))])?;
    let (f, p) = (potential.exterior_derivative()?, st.vector(&[0.3, 1.0, -2.0, 0.7])?);
    assert!(f.is_closed(&[p.clone()], 1e-10)? && f.at(&p)?.components().enorm() > 1.0 && f.codifferential()?.at(&p)?.components().enorm() < 1e-13);
    let edges = [st.vector(&[1.0, 0.2, 0.0, 0.1])?, st.vector(&[0.0, 1.0, 0.0, 1.0])?, st.vector(&[0.0, 0.0, 1.0, 0.5])?];
    let tube = IntegrationDomain::parallelepiped(&p, &edges)?;
    assert!(f.integrate(&tube.boundary().unwrap(), 10)?.abs() < 1e-12 && f.integrate(&tube, 4).is_err());
    Ok(())
}
