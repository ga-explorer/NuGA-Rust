//! Bilinear forms: identities in regular and degenerate metrics, rank and signature with units, principal axes and modes.
use nuga::mat;
use nuga::rng::Rng;
use nuga::{BilinearForm, Mat, Outermorphism, Space, Vector};

fn randn(rng: &mut Rng, m: usize, n: usize) -> Mat {
    Mat::from_fn(m, n, |_, _| rng.standard_normal())
}
fn vector(rng: &mut Rng, n: usize) -> Vector {
    mat::col(&randn(rng, n, 1), 0)
}
#[track_caller]
fn near(a: &Mat, b: &Mat, tolerance: f64) {
    let error = (a - b).norm();
    assert!(error <= tolerance * a.norm().max(b.norm()).max(1e-300), "{error:e}\n{a}{b}");
}
#[track_caller]
fn same(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-10 * a.abs().max(b.abs()).max(1e-3), "{a} {b}");
}
fn positive(rng: &mut Rng, n: usize, least: f64) -> Mat {
    let a = randn(rng, n, n);
    a.transpose() * &a + mat::eye(n) * least
}

#[test]
fn values_parts_and_maps() {
    let mut rng = Rng::new(1);
    let small = Space::euclidean(3).unwrap();
    for space in [Space::euclidean(4).unwrap(), Space::canonical_galilean(4).unwrap(), Space::witt(3, 1).unwrap()] {
        let form = |m: &Mat| BilinearForm::from_matrix(&space, m).unwrap();
        let (a, b, x, y) = (form(&randn(&mut rng, 4, 4)), form(&randn(&mut rng, 4, 4)), vector(&mut rng, 4), vector(&mut rng, 4));
        let value = |f: &BilinearForm, x: &Vector, y: &Vector| f.evaluate(x, y).unwrap();
        let (symmetric, skew) = (a.symmetric_part().unwrap(), a.skew_part().unwrap());
        same(value(&a.transpose().unwrap(), &x, &y), value(&a, &y, &x));
        same(a.quadratic(&x).unwrap(), value(&symmetric, &x, &x));
        let sum = a.times(2.0).unwrap().sub(&b.divide(4.0).unwrap()).unwrap().add(&a.negative().unwrap()).unwrap();
        same(value(&sum, &x, &y), value(&a, &x, &y) - value(&b, &x, &y) / 4.0);
        near(symmetric.add(&skew).unwrap().matrix(), a.matrix(), 1e-12);
        assert!(symmetric.is_symmetric() && skew.is_skew() && !a.is_symmetric() && !a.is_skew());
        same(value(&BilinearForm::from_metric(&space).unwrap(), &x, &y), space.inner_product(&x, &y).unwrap());

        let f = Outermorphism::from_matrix(&small, &randn(&mut rng, 4, 3), Some(&space)).unwrap();
        let p = a.pull_back(&f).unwrap();
        let (u, v) = (small.subspace(&randn(&mut rng, 3, 2), 1.5, false).unwrap(), small.subspace(&randn(&mut rng, 3, 2), 1.0, false).unwrap());
        let (fu, fv) = (f.map(&u).unwrap(), f.map(&v).unwrap());
        let (s, t) = (vector(&mut rng, 3), vector(&mut rng, 3));
        same(value(&p, &s, &t), value(&a, &f.map(&s).unwrap(), &f.map(&t).unwrap()));
        same(p.evaluate_blades(&u, &v).unwrap(), a.evaluate_blades(&fu, &fv).unwrap());
        same(BilinearForm::from_metric(&small).unwrap().evaluate_blades(&u, &u).unwrap(), u.magnitude().powi(2));
        assert_eq!(a.evaluate_blades(&fu, &space.subspace(&randn(&mut rng, 4, 1), 1.0, false).unwrap()).unwrap(), 0.0);
        let c = a.orthogonal_complement(&fu).unwrap();
        assert!(c.grade() == 2 && a.evaluate_many(fu.basis_matrix(), c.basis_matrix()).unwrap().norm() < 1e-12);
        if space.is_degenerate() {
            assert!(a.to_operator().is_err());
        } else {
            let g = a.to_operator().unwrap();
            same(space.inner_product(&x, &g.map(&y).unwrap()).unwrap(), value(&a, &x, &y));
            near(BilinearForm::from_operator(&g).unwrap().matrix(), a.matrix(), 1e-10);
            near(BilinearForm::from_bivector(&a.to_bivector().unwrap()).unwrap().matrix(), skew.matrix(), 1e-10);
        }
        same(a.to_quadratic_space().unwrap().inner_product(&x, &y).unwrap(), value(&symmetric, &x, &y));
        assert!(BilinearForm::from_matrix(&space, &randn(&mut rng, 3, 4)).is_err() && a.evaluate(&s, &y).is_err());
    }
}

#[test]
fn rank_and_signature_with_units() {
    let mut rng = Rng::new(2);
    let space = Space::euclidean(5).unwrap();
    let form = |m: &Mat| BilinearForm::from_matrix(&space, m).unwrap();
    for scale in [1.0, 1e6] {
        let units = Mat::from_diagonal(&Vector::from_vec(vec![1.0, scale, 1.0 / scale, 1.0, scale]));
        let p = randn(&mut rng, 5, 5);
        let b = form(&(&units * &p * Mat::from_diagonal(&Vector::from_vec(vec![2.0, 1.0, -3.0, 0.0, 0.0])) * p.transpose() * &units));
        assert!(b.signature() == (2, 1, 2) && b.rank() == 3 && b.is_degenerate() && b.is_indefinite());
        let n = b.radical().unwrap();
        assert!(n.grade() == 2 && (&units * b.matrix() * n.basis_matrix()).norm() < 1e-8 * (&units * b.matrix()).norm());
        let skew = form(&randn(&mut rng, 5, 5)).skew_part().unwrap();
        assert!(skew.rank() == 4 && skew.radical().unwrap().grade() == 1);
        let d = form(&(&units * positive(&mut rng, 5, 0.1) * &units));
        assert!(d.is_positive_definite() && d.is_positive_semidefinite() && !d.negative().unwrap().is_positive_semidefinite());
        assert!(d.radical().unwrap().grade() == 0 && form(&Mat::zeros(5, 5)).signature() == (0, 0, 5));
    }
}

#[test]
fn principal_axes_modes_and_the_nearest_positive_form() {
    let mut rng = Rng::new(3);
    let space = Space::sylvester_from_metric(&positive(&mut rng, 4, 0.1)).unwrap();
    let form = |m: &Mat| BilinearForm::from_matrix(&space, m).unwrap();
    let (k, m) = (form(&positive(&mut rng, 4, 0.1)), form(&positive(&mut rng, 4, 0.1)));
    for second in [None, Some(&m)] {
        let axes = k.principal_axes(second).unwrap();
        let metric = second.map_or(space.metric_matrix(), |m| m.matrix());
        near(&(axes.vectors.transpose() * metric * &axes.vectors), &mat::eye(4), 1e-10);
        near(&(axes.vectors.transpose() * k.matrix() * &axes.vectors), &Mat::from_diagonal(&Vector::from_vec(axes.values.clone())), 1e-10);
        near(axes.to_form().unwrap().matrix(), k.matrix(), 1e-10);
        assert!(axes.values.is_sorted() && axes.subspace(3..5).is_err() && axes.subspace(2..2).is_err());
    }
    let mut values = nuga::kernels::linalg::eigenvalues(&(mat::inv(m.matrix()).unwrap() * k.matrix())).unwrap();
    values.sort_by(|a, b| a.0.total_cmp(&b.0));
    values.iter().zip(k.principal_axes(Some(&m)).unwrap().values).for_each(|(a, b)| assert!((a.0 / b - 1.0).abs() < 1e-9));
    assert!(form(&randn(&mut rng, 4, 4)).principal_axes(None).is_err() && k.principal_axes(Some(&m.negative().unwrap())).is_err());
    assert!(BilinearForm::from_matrix(&Space::canonical_minkowski(4).unwrap(), k.matrix()).unwrap().principal_axes(None).is_err());

    let b = form(&randn(&mut rng, 4, 4));
    let root = mat::inv(&mat::cholesky(space.metric_matrix()).unwrap()).unwrap();
    let gap = |c: &BilinearForm| (&root * (c.matrix() - b.matrix()) * root.transpose()).norm();
    let best = b.nearest_positive(0.0, None).unwrap();
    assert!(best.is_positive_semidefinite());
    for _ in 0..100 {
        let a = randn(&mut rng, 4, 4) * (0.3 * rng.random());
        assert!(gap(&form(&(best.matrix() + &a + a.transpose())).nearest_positive(0.0, None).unwrap()) >= gap(&best) - 1e-12);
    }
    same(b.nearest_positive(0.5, None).unwrap().principal_axes(None).unwrap().values[0], 0.5);
    near(k.nearest_positive(0.0, None).unwrap().matrix(), k.matrix(), 1e-10);
}
