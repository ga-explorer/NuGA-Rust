//! Linear maps between spaces: identities in every kind of metric, decompositions, generators, cameras, and fits to simulated measurements.
use nuga::algebra::{from_bivector, from_subspace, GeometricAlgebra, Multivector};
use nuga::calculus::spaces::{BivectorTangent, SubspaceTangent, VectorTangent};
use nuga::estimation::*;
use nuga::filtering::*;
use nuga::geometry::{PGaGeometricSpace, PGaProjectiveMap};
use nuga::mat::{self, from_row_slice};
use nuga::outermorphisms::OutermorphismKind as Kind;
use nuga::rng::Rng;
use nuga::symmetry::transforms::ClarkeTransform;
use nuga::{Bivector, Mat, OuterDerivation, Outermorphism, Space, Subspace, Vector};

fn randn(rng: &mut Rng, m: usize, n: usize) -> Mat {
    Mat::from_fn(m, n, |_, _| rng.standard_normal())
}
fn vector(rng: &mut Rng, n: usize) -> Vector {
    randn(rng, n, 1).column(0).into_owned()
}
#[track_caller]
fn near(a: &Mat, b: &Mat, tolerance: f64) {
    let error = (a - b).norm();
    assert!(error <= tolerance * a.norm().max(b.norm()).max(1e-300), "{error:e}\n{a}{b}");
}
#[track_caller]
fn same(a: &Outermorphism, b: &Outermorphism) {
    near(a.matrix(), b.matrix(), 1e-10);
}
#[track_caller]
fn same_multivector(a: &Multivector, b: &Multivector, tolerance: f64) {
    let size = a.norm().max(b.norm()).max(a.enorm_squared().sqrt()).max(b.enorm_squared().sqrt());
    let error = a.sub(b).unwrap().enorm_squared().sqrt();
    assert!(error <= tolerance * size, "{error:e} of {size:e}");
}
fn definite(rng: &mut Rng, n: usize) -> Space {
    let a = randn(rng, n, n);
    Space::sylvester_from_metric(&(a.transpose() * &a + mat::eye(n))).unwrap()
}
fn spaces(seed: u64) -> Vec<Space> {
    let q = nuga::kernels::linalg::random_orthogonal_matrix(&mut Rng::new(seed), 4, None);
    let metric = mat::scale_cols(&q, &Vector::from_vec(vec![0.5, -1.0, 1.5, 2.0])) * q.transpose();
    vec![
        Space::euclidean(4).unwrap(),
        Space::canonical_semi_euclidean(2, 2).unwrap(),
        Space::canonical_galilean(4).unwrap(),
        Space::witt(3, 1).unwrap(),
        Space::sylvester_from_metric(&((&metric + metric.transpose()) * 0.5)).unwrap(),
    ]
}
fn random_blade(space: &Space, k: usize, rng: &mut Rng) -> Subspace {
    space.subspace(&randn(rng, space.dimensions(), k), rng.uniform(0.5, 2.0), false).unwrap()
}
fn random_bivector(space: &Space, rng: &mut Rng) -> Bivector {
    let a = randn(rng, space.dimensions(), space.dimensions());
    space.bivector(&(&a - a.transpose())).unwrap()
}
fn multi(x: &Subspace) -> Multivector {
    from_subspace(x).unwrap()
}
fn matrix(f: nuga::Result<Outermorphism>) -> Mat {
    f.unwrap().matrix().clone()
}

#[test]
fn maps_between_spaces() {
    let mut rng = Rng::new(3);
    for x in spaces(1) {
        for y in [Space::euclidean(3).unwrap(), Space::canonical_minkowski(5).unwrap(), spaces(2)[4].clone()] {
            let m = y.dimensions();
            for a in [randn(&mut rng, m, 4), randn(&mut rng, m, 2) * randn(&mut rng, 2, 4)] {
                let f = Outermorphism::from_matrix(&x, &a, Some(&y)).unwrap();
                let rank = a.rank(1e-9);
                assert_eq!((f.rank(), f.kernel().unwrap().grade(), f.image().unwrap().grade()), (rank, 4 - rank, rank));
                let (u, v) = (random_blade(&x, 1, &mut rng), random_blade(&x, 2, &mut rng));
                // The image of an outer product is the outer product of the images.
                if rank > 2 {
                    same_multivector(&multi(&f.map(&u.ga_op(&v).unwrap()).unwrap()), &multi(&f.map(&u).unwrap().ga_op(&f.map(&v).unwrap()).unwrap()), 1e-9);
                }
                same_multivector(&multi(&f.map(&v).unwrap()), &f.map(&multi(&v)).unwrap(), 1e-9);
                let b = random_bivector(&x, &mut rng);
                same_multivector(&from_bivector(&f.map(&b).unwrap()).unwrap(), &f.map(&from_bivector(&b).unwrap()).unwrap(), 1e-10);
                // Areas from the compound matrix
                let minors = |q: &Mat| {
                    let pairs: Vec<(usize, usize)> = (0..q.nrows()).flat_map(|j| (0..j).map(move |i| (i, j))).collect();
                    Mat::from_fn(pairs.len(), 1, |k, _| {
                        let (i, j) = pairs[k];
                        q[(i, 0)] * q[(j, 1)] - q[(i, 1)] * q[(j, 0)]
                    })
                };
                near(&(f.compound_matrix(2).unwrap() * minors(v.basis_matrix())), &minors(&(&a * v.basis_matrix())), 1e-9);
                if !x.is_degenerate() {
                    // f(X)·Y = X·f̄(Y)
                    let w = random_blade(&y, 2, &mut rng);
                    let other = v.inner_product(&f.adjoint().unwrap().map(&w).unwrap()).unwrap();
                    assert!((f.map(&v).unwrap().inner_product(&w).unwrap() - other).abs() < 1e-9 * other.abs().max(1.0));
                } else {
                    assert!(f.adjoint().is_err());
                }
                // All vectors of the pulled back plane land in the plane.
                let plane = random_blade(&y, m - 1, &mut rng);
                let images = &a * f.pull_back(&plane).unwrap().basis_matrix();
                assert!((&images - plane.basis_matrix() * (plane.basis_matrix().transpose() * &images)).norm() < 1e-9);
            }
        }
    }
}

#[test]
fn operators() {
    let mut rng = Rng::new(5);
    for x in spaces(4) {
        let mut derivation = || OuterDerivation::from_matrix(&x, &(randn(&mut rng, 4, 4) * 0.3)).unwrap();
        let (d, e) = (derivation(), derivation());
        let (f, g, one) = (d.exp(1.0).unwrap(), e.exp(1.0).unwrap(), Outermorphism::identity(&x, None).unwrap());
        same(&f.compose(&f.inverse().unwrap()).unwrap(), &one);
        same(&f.power(3).unwrap(), &f.compose(&f).unwrap().compose(&f).unwrap());
        same(&f.power(-2).unwrap(), &f.compose(&f).unwrap().inverse().unwrap());
        near(f.log().unwrap().matrix(), d.matrix(), 1e-10);
        same(&f.fractional_power(0.5).unwrap().power(2).unwrap(), &f);
        same(&f.interpolate(&g, 0.0).unwrap(), &f);
        same(&f.interpolate(&g, 1.0).unwrap(), &g);
        assert!((f.determinant().unwrap() / d.trace().unwrap().exp() - 1.0).abs() < 1e-12);
        let mixed = d.add(&e).unwrap().commutator(&d.sub(&e.times(2.0).unwrap()).unwrap()).unwrap();
        near(mixed.matrix(), d.commutator(&e).unwrap().times(-3.0).unwrap().matrix(), 1e-10);
        let traces: Vec<f64> = (0..=4).map(|k| f.compound_matrix(k).unwrap().trace()).collect();
        near(&from_row_slice(1, 5, &f.characteristic_coefficients().unwrap()), &from_row_slice(1, 5, &traces), 1e-10);
        near(&(matrix(f.adjugate()) * f.matrix()), &(mat::eye(4) * f.determinant().unwrap()), 1e-10);
        let singular = Outermorphism::from_matrix(&x, &(randn(&mut rng, 4, 3) * randn(&mut rng, 3, 4)), None).unwrap();
        assert_eq!(singular.adjugate().unwrap().rank(), 1);
        let volume = x.pseudoscalar(1.0).unwrap();
        same_multivector(&multi(&f.map(&volume).unwrap()), &multi(&volume).times(f.determinant().unwrap()), 1e-10);

        // The derivation is the rate of its flow.
        let h = 1e-5;
        let (ahead, behind) = (d.exp(h).unwrap(), d.exp(-h).unwrap());
        let (blade, b) = (random_blade(&x, 2, &mut rng), random_bivector(&x, &mut rng));
        near(&d.compound_matrix(2).unwrap(), &((ahead.compound_matrix(2).unwrap() - behind.compound_matrix(2).unwrap()) / (2.0 * h)), 1e-8);
        same_multivector(&d.map_multivector(&from_bivector(&b).unwrap()).unwrap(), &from_bivector(&d.map_bivector(&b).unwrap()).unwrap(), 1e-10);
        let rate = d.map_multivector(&multi(&blade)).unwrap();
        let numeric = ahead.map(&multi(&blade)).unwrap().sub(&behind.map(&multi(&blade)).unwrap()).unwrap().divide(2.0 * h);
        same_multivector(&rate, &numeric, 1e-8);
        let t = d.rate_of(&blade).unwrap();
        same_multivector(&t.derivative(1).to_multivector().unwrap(), &rate, 1e-10);
        // Tangents: the rates of an image are the images of the rates.
        let moved: SubspaceTangent = f.map(&t).unwrap();
        same_multivector(&moved.derivative(1).to_multivector().unwrap(), &f.map(&rate).unwrap(), 1e-9);
        let point = VectorTangent::new(&x, Vector::from_element(4, 1.0), mat::eye(4)).unwrap();
        near(f.map(&point).unwrap().rates(), &f.matrix().transpose(), 1e-14);
        let turning = BivectorTangent::new(&b, vec![b.coefficients_matrix().clone()]).unwrap();
        near(&f.map(&turning).unwrap().rates()[0], f.map(&b).unwrap().coefficients_matrix(), 1e-12);

        let n = vector(&mut rng, 4);
        let reflection = Outermorphism::hyperplane_reflection(&x, n.as_slice(), None).unwrap();
        let projection = Outermorphism::hyperplane_projection(&x, n.as_slice(), None).unwrap();
        assert!(reflection.classify().contains(Kind::INVOLUTION | Kind::SELF_ADJOINT | Kind::ISOMETRY | Kind::SIMILITUDE));
        assert!(!reflection.is_rotation() && !reflection.is_projection());
        assert!(projection.is_orthogonal_projection() && !projection.is_invertible());
        let classic = f.to_multivector_outermorphism().unwrap();
        near(Outermorphism::from_multivector_outermorphism(&classic, &x).unwrap().matrix(), f.matrix(), 1e-15);
        if x.is_degenerate() {
            continue;
        }
        let spin = OuterDerivation::from_bivector(&d.skew_bivector().unwrap()).unwrap();
        near(&(d.symmetric_part().unwrap().matrix() + spin.matrix()), d.matrix(), 1e-10);
        let turn = spin.exp(1.0).unwrap();
        assert!(spin.generates_isometries());
        assert_eq!(turn.classify().names(), [
            "injective", "surjective", "invertible", "automorphism", "orientation_preserving", "similarity", "isometry", "similitude", "rotation",
            "normal",
        ]);
        let double = Outermorphism::scaling(&x, 2.0, None).unwrap().compose(&turn).unwrap();
        near(&double.to_similitude().unwrap().get_similarity_matrix().unwrap(), &(turn.matrix() * 2.0), 1e-10);
        same_multivector(&multi(&turn.map_dual_subspace(&blade).unwrap()), &multi(&turn.map(&blade).unwrap()), 1e-10);
        let stretch = d.symmetric_part().unwrap().exp(1.0).unwrap();
        let polar = turn.compose(&stretch).unwrap().polar_decomposition().unwrap();
        near(polar.isometry.matrix(), turn.matrix(), 1e-9);
        near(polar.stretch.matrix(), stretch.matrix(), 1e-9);

        let embedding = Outermorphism::subspace_embedding(&blade).unwrap();
        assert!(embedding.is_isometry());
        let whole = embedding.input_space().pseudoscalar(blade.magnitude()).unwrap();
        same_multivector(&multi(&blade), &multi(&embedding.map(&whole).unwrap()), 1e-10);
        near(f.restrict(Some(&blade), None).unwrap().matrix(), &(f.matrix() * embedding.matrix()), 1e-12);
        assert!((turn.volume_factor(Some(&blade)).unwrap() - 1.0).abs() < 1e-10);
        assert!((stretch.volume_factor(None).unwrap() / stretch.determinant().unwrap() - 1.0).abs() < 1e-10);
        let p = Outermorphism::subspace_projection(&blade, None).unwrap();
        assert_eq!(p.classify(), Kind::PROJECTION | Kind::ORTHOGONAL_PROJECTION | Kind::SELF_ADJOINT | Kind::NORMAL);
        near(&(p.matrix() + matrix(Outermorphism::subspace_rejection(&blade, None))), &mat::eye(4), 1e-10);
        same(&Outermorphism::subspace_reflection(&blade, None).unwrap().power(2).unwrap(), &one);
    }
}

#[test]
fn decompositions() {
    for (m, n) in [(4, 4), (4, 6), (6, 4)] {
        let mut rng = Rng::new(m as u64 + 10 * n as u64);
        let (x, y, k) = (definite(&mut rng, n), definite(&mut rng, m), m.min(n));
        let map = |a: &Mat| Outermorphism::from_matrix(&x, a, Some(&y)).unwrap();
        let f = map(&randn(&mut rng, m, n));
        let d = f.singular_value_decomposition().unwrap();
        let s = &d.singular_values;
        near(&(f.matrix() * &d.input_vectors), &mat::scale_cols(&d.output_vectors, s), 1e-10);
        near(&(d.input_vectors.transpose() * x.metric_matrix() * &d.input_vectors), &mat::eye(k), 1e-10);
        near(&(d.output_vectors.transpose() * y.metric_matrix() * &d.output_vectors), &mat::eye(k), 1e-10);
        assert_eq!(f.condition_number().unwrap(), if n > m { f64::INFINITY } else { s[0] / s[k - 1] });
        let (plane, gain) = (d.input_subspace(2).unwrap(), d.largest_gain(2).unwrap());
        assert!((f.volume_factor(Some(&plane)).unwrap() / gain - 1.0).abs() < 1e-10);
        assert!(f.map(&plane).unwrap().is_same_span(&d.output_subspace(2).unwrap()));
        assert!((0..30).all(|_| f.volume_factor(Some(&random_blade(&x, 2, &mut rng))).unwrap() <= gain));
        let polar = f.polar_decomposition().unwrap();
        same(&polar.isometry.compose(&polar.stretch).unwrap(), &f);
        same(&polar.output_stretch().unwrap().compose(&polar.isometry).unwrap(), &f);
        assert!(polar.stretch.is_self_adjoint() && polar.output_stretch().unwrap().is_self_adjoint());
        assert_eq!(polar.isometry.is_isometry(), m >= n);
        for r in [2, k] {
            let g = map(&(randn(&mut rng, m, r) * randn(&mut rng, r, n)));
            let p = g.pseudoinverse(None).unwrap();
            let (gp, pg) = (g.compose(&p).unwrap(), p.compose(&g).unwrap());
            same(&gp.compose(&g).unwrap(), &g);
            same(&pg.compose(&p).unwrap(), &p);
            assert!(gp.is_orthogonal_projection() && pg.is_orthogonal_projection());
        }
        let low = f.low_rank_approximation(2).unwrap();
        assert_eq!(low.rank(), 2);
        assert!((map(&(f.matrix() - low.matrix())).norm().unwrap() / s[2] - 1.0).abs() < 1e-10);
        assert!(f.low_rank_approximation(k + 1).is_err());
    }
}

#[test]
fn special_cases() {
    let mut rng = Rng::new(6);
    let (e2, e3) = (Space::euclidean(2).unwrap(), Space::euclidean(3).unwrap());
    // The metric holds the weights of measurements.
    let (a, y) = (randn(&mut rng, 6, 2), vector(&mut rng, 6));
    let w = mat::diag(&Vector::from_fn(6, |_, _| rng.uniform(0.1, 1.1)));
    let weighted = Outermorphism::from_matrix(&e2, &a, Some(&Space::sylvester_from_metric(&w).unwrap())).unwrap();
    let expected = mat::solve_vec(&(a.transpose() * &w * &a), &(a.transpose() * &w * &y)).unwrap();
    assert!((weighted.pseudoinverse(None).unwrap().map(&y).unwrap() - expected).norm() < 1e-12);

    let minkowski = Space::canonical_minkowski(2).unwrap();
    let swap = Outermorphism::from_matrix(&minkowski, &from_row_slice(2, 2, &[0.0, 1.0, 1.0, 0.0]), None).unwrap();
    assert!(swap.polar_decomposition().is_err() && swap.singular_value_decomposition().is_err());
    assert!(Outermorphism::identity(&Space::canonical_galilean(3).unwrap(), None).unwrap().polar_decomposition().is_err());
    // A similitude between two families with the same metric
    let q = nuga::kernels::linalg::random_orthogonal_matrix(&mut rng, 3, None);
    let f = Outermorphism::from_matrix(&e3, &(&q * 2.0), Some(&Space::canonical_euclidean(3).unwrap())).unwrap();
    assert!(!f.is_operator() && f.is_automorphism() && f.is_similitude() && !f.is_isometry() && f.trace().is_err());
    near(&f.to_similitude().unwrap().get_similarity_matrix().unwrap(), &(q * 2.0), 1e-12);
    let change = Outermorphism::change_of_coordinates(&Space::canonical_minkowski(4).unwrap(), &Space::witt(3, 1).unwrap()).unwrap();
    assert!(change.is_isometry() && !change.is_automorphism() && !change.is_similitude());
    let shear = Outermorphism::from_matrix(&e2, &from_row_slice(2, 2, &[1.0, 1.0, 0.0, 1.0]), None).unwrap();
    assert!(shear.try_to_similitude().is_none() && shear.to_similitude().is_err());

    let diagonal = |d: [f64; 3]| Outermorphism::from_matrix(&e3, &mat::diag(&Vector::from_row_slice(&d)), None).unwrap();
    let half_turn = diagonal([-3.0, -3.0, 3.0]);
    same(&half_turn.log().unwrap().exp(1.0).unwrap(), &half_turn);
    for d in [[-1.0, -2.0, 1.0], [-1.0, 1.0, 1.0], [1.0, 1.0, 0.0]] {
        assert!(diagonal(d).log().is_err());
    }
    let (s, l) = Outermorphism::scaling(&e3, -1e200, None).unwrap().sign_and_log_determinant().unwrap();
    assert!(s == -1.0 && (l - 3.0 * 1e200f64.ln()).abs() < 1e-9);
    // A map that is nearly singular by its scaling keeps small lengths.
    assert!((diagonal([1.0, 1e-7, 1e-9]).volume_factor(None).unwrap() / 1e-16 - 1.0).abs() < 1e-12);

    let g = Outermorphism::from_matrix(&e2, &randn(&mut rng, 3, 2), Some(&e3)).unwrap();
    assert_eq!(Outermorphism::direct_sum(&[&g, &g], None, None).unwrap().matrix().shape(), (6, 4));
    let (z, p) = (Space::canonical(&[1.0, -1.0, 1.0, -1.0]).unwrap(), Outermorphism::identity(&minkowski, None).unwrap());
    let twice = if minkowski.metric_matrix()[(0, 0)] > 0.0 { z } else { Space::canonical(&[-1.0, 1.0, -1.0, 1.0]).unwrap() };
    assert!(Outermorphism::direct_sum(&[&p, &p], Some(&twice), Some(&twice)).unwrap().is_identity());
    assert!(Outermorphism::direct_sum(&[&p, &p], None, None).is_err());
    assert!(Outermorphism::from_matrix(&e2, &randn(&mut rng, 2, 3), Some(&e3)).is_err() && g.determinant().is_err());
    assert!(Outermorphism::from_matrix(&Space::grassmann(2).unwrap(), &mat::eye(2), None).is_err());
    let select = Outermorphism::coordinate_selection(&e3, &[2, 0], &e2).unwrap();
    assert_eq!(select.map(&Vector::from_vec(vec![1.0, 2.0, 3.0])).unwrap().as_slice(), [3.0, 1.0]);
    let embed = Outermorphism::coordinate_embedding(&e2, &[2, 0], &e3).unwrap();
    assert_eq!(embed.map(&Vector::from_vec(vec![1.0, 2.0])).unwrap().as_slice(), [2.0, 0.0, 1.0]);
    assert!(Outermorphism::coordinate_selection(&e3, &[3, 0], &e2).is_err() && Outermorphism::coordinate_embedding(&e2, &[1, 1], &e3).is_err());
    let frame = randn(&mut rng, 3, 3);
    let fitted = Outermorphism::from_frames(&e3, &frame, &(g.matrix().transpose() * &frame), Some(&e2)).unwrap();
    near(fitted.matrix(), &g.matrix().transpose(), 1e-10);
    // Multivectors in the algebra of another metric are refused.
    let other = GeometricAlgebra::from_signature(1, 1, 0).unwrap().scalar(1.0);
    assert!(shear.map(&other).is_err());
}

/// The logarithm is accurate for maps that turn, stretch and shear a lot.
#[test]
fn logarithms() {
    let mut rng = Rng::new(12);
    for n in [2, 3, 4, 6, 8] {
        let space = Space::euclidean(n).unwrap();
        for size in [0.01, 0.5, 2.0, 5.0] {
            for _ in 0..10 {
                let a = randn(&mut rng, n, n);
                let d = OuterDerivation::from_matrix(&space, &(&a * (size / a.norm()))).unwrap();
                let f = d.exp(1.0).unwrap();
                let Ok(l) = f.log() else { panic!("no logarithm for {}", d.matrix()) };
                let condition = f.condition_number().unwrap();
                // The eigenvalues of D can leave the principal strip only for large D.
                let turn = nuga::kernels::linalg::eigenvalues(d.matrix()).unwrap().iter().fold(0.0f64, |m, v| m.max(v.1.abs()));
                if turn < 3.0 {
                    let error = (l.matrix() - d.matrix()).norm() / size;
                    assert!(error * size.min(1.0) < 1e-14 * condition, "{n} {size} {error:e} {condition:e}");
                }
                near(l.exp(1.0).unwrap().matrix(), f.matrix(), 1e-11);
            }
        }
    }
}

fn calibration() -> Mat {
    from_row_slice(3, 3, &[800.0, 3.0, 320.0, 0.0, 780.0, 240.0, 0.0, 0.0, 1.0])
}
fn turn() -> Mat {
    let (s, c) = 0.4f64.sin_cos();
    from_row_slice(3, 3, &[c, 0.0, s, 0.0, 1.0, 0.0, -s, 0.0, c])
}
const OFFSET: [f64; 3] = [0.3, 0.1, 6.0];
fn example(name: &str) -> (PGaProjectiveMap, f64) {
    let space = |n| PGaGeometricSpace::create(n).unwrap();
    match name {
        "camera" => (space(3).pinhole_camera(&calibration(), Some(&turn()), Some(&OFFSET), None).unwrap(), 1.5),
        "homography" => (space(2).homography(&from_row_slice(3, 3, &[1.1, 0.1, 30.0, -0.05, 0.9, 10.0, 1e-3, -2e-3, 1.0]), None).unwrap(), 100.0),
        _ => {
            let linear = from_row_slice(3, 3, &[1.0, 0.2, 0.0, 0.1, -1.5, 0.3, 0.0, 0.4, 0.8]);
            (space(3).affine_map(Some(&linear), Some(&[1.0, 2.0, 3.0]), None).unwrap(), 2.0)
        }
    }
}

#[test]
fn projective_maps() {
    let mut rng = Rng::new(7);
    let (p3, p2) = (PGaGeometricSpace::create(3).unwrap(), PGaGeometricSpace::create(2).unwrap());
    let ((camera, _), (affine, _)) = (example("camera"), example("affine"));
    let (a, b) = (vector(&mut rng, 3), vector(&mut rng, 3));
    let h = calibration() * (turn() * &a + Vector::from_row_slice(&OFFSET));
    let (u, v) = (camera.map_point(a.as_slice()).unwrap(), camera.map_point(b.as_slice()).unwrap());
    let depth = camera.depths(&mat::column_stack(&[a.clone()], 3)).unwrap()[0];
    assert!((&u * h[2] - h.rows(0, 2)).norm() < 1e-10 * h.norm() && (depth - h[2]).abs() < 1e-12);
    assert!((turn() * camera.center().unwrap() + Vector::from_row_slice(&OFFSET)).norm() < 1e-12);
    let image = camera.map_flat(&p3.point(a.as_slice(), 1.0).unwrap()).unwrap();
    assert!(image.is_same_unoriented_subspace(&p2.point(u.as_slice(), depth).unwrap()));
    let line = p3.flat_from_points(&p3.euclidean_space_base, &[a.clone(), b.clone()]).unwrap();
    let image_line = p2.flat_from_points(&p2.euclidean_space_base, &[u, v]).unwrap();
    assert!(camera.map_flat(&line).unwrap().is_same_span(&image_line));
    let dual = |x: &Subspace| x.hodge_dual(1.0).unwrap();
    assert!(camera.map_dual_flat(&dual(&line)).unwrap().is_same_span(&dual(&image_line)));
    // The plane of an image line contains the line.
    let plane = p3.decode_hyper_plane(&camera.pull_back_flat(&camera.map_flat(&line).unwrap()).unwrap()).unwrap();
    let heights = [&a, &b, &camera.center().unwrap()].map(|x| plane.normal.dot(x));
    assert!(heights.iter().all(|x| (x.abs() - plane.origin_distance.abs()).abs() < 1e-9));
    let k = camera.camera_parameters().unwrap();
    near(&k.calibration, &calibration(), 1e-12);
    near(&k.rotation, &turn(), 1e-12);
    assert!((k.translation - Vector::from_row_slice(&OFFSET)).norm() < 1e-11);
    near(affine.linear_part().unwrap().matrix(), &affine.matrix().view((0, 0), (3, 3)).into_owned(), 1e-15);
    assert!(affine.try_to_motor().unwrap().is_none() && camera.linear_part().is_err());
    let motor = p3.translation(&OFFSET).unwrap().compose(&p3.euclidean_rotation(&turn()).unwrap()).unwrap();
    let map = p3.motor_map(&motor).unwrap();
    assert!((map.map_point(a.as_slice()).unwrap() - (turn() * &a + Vector::from_row_slice(&OFFSET))).norm() < 1e-12);
    near(&map.try_to_motor().unwrap().unwrap().get_similarity_matrix().unwrap(), &motor.get_similarity_matrix().unwrap(), 1e-12);
    let half = p3.affine_map(None, None, None).unwrap().interpolate(&map, 0.5).unwrap();
    assert!(half.is_affine());
    near(half.compose(&half).unwrap().matrix(), map.matrix(), 1e-10);
    near(affine.inverse().unwrap().compose(&affine).unwrap().matrix(), &mat::eye(4), 1e-10);
    // A flat with rates
    let d = OuterDerivation::from_matrix(&p3.galilean_space_base, &(randn(&mut rng, 4, 4) * 0.1)).unwrap();
    let step = 1e-5;
    let at = |t: f64| multi(&camera.map_flat(&d.exp(t).unwrap().map(&line).unwrap()).unwrap());
    let numeric = at(step).sub(&at(-step)).unwrap().divide(2.0 * step);
    let rate = camera.map_flat(&d.rate_of(&line).unwrap()).unwrap().derivative(1).to_multivector().unwrap();
    same_multivector(&rate, &numeric, 1e-7);
}

fn simulate(rng: &mut Rng, name: &str, count: usize, noise: f64, wrong: usize) -> (Mat, Mat) {
    let (f, size) = example(name);
    let x = Mat::from_fn(f.matrix().ncols() - 1, count, |_, _| rng.uniform(-size, size));
    let mut y = f.map_points(&x).unwrap();
    for (j, mut c) in y.column_iter_mut().enumerate() {
        c.iter_mut().for_each(|v| *v += noise * rng.standard_normal() + if j < wrong { rng.uniform(-60.0, 60.0) * noise } else { 0.0 });
    }
    (x, y)
}
fn fitter(name: &str, options: MapFitOptions) -> ProjectiveMapFit {
    let f = example(name).0;
    ProjectiveMapFit { is_affine: f.is_affine(), ..ProjectiveMapFit::new(f.input_space(), Some(f.output_space())) }.with_options(options)
}
fn unit(a: &Mat) -> Mat {
    a / a.norm()
}

#[test]
fn fits() {
    for name in ["camera", "homography", "affine"] {
        let mut rng = Rng::new(8);
        let (f, size) = example(name);
        let n = f.matrix().ncols() - 1;
        let (x, y) = simulate(&mut rng, name, 12, 0.0, 0);
        let exact = fitter(name, Default::default());
        let r = exact.fit(&MapFitData::from_points(&x, &y)).unwrap();
        assert!(r.is_converged);
        near(&unit(r.matrix()), &unit(f.matrix()), 1e-10);
        if name != "affine" {
            let (a, b) = (randn(&mut rng, n, 12) * (size / 2.0), randn(&mut rng, n, 12) * (size / 2.0));
            let (u, v) = (f.map_points(&a).unwrap(), f.map_points(&b).unwrap());
            let along = |t: f64| &u + (&v - &u) * t;
            let (first, last) = (along(-0.2), along(0.7));
            near(&unit(exact.fit(&MapFitData::default().with_lines((&a, &b), (&first, &last))).unwrap().matrix()), &unit(f.matrix()), 1e-9);
        }
        // The covariance agrees with the errors: the mean square per number is 1. With a loss it is an approximation.
        for loss in [None, Some(RobustLoss::student_t(4.0).unwrap())] {
            let (mut squares, mut sigma, runs) = (0.0, 0.0, 40);
            for _ in 0..runs {
                let (x, y) = simulate(&mut rng, name, 40, 0.01, if loss.is_some() { 12 } else { 0 });
                let r = fitter(name, MapFitOptions { loss, start_count: 60, ..Default::default() }).fit(&MapFitData::from_points(&x, &y)).unwrap();
                let point = vec![0.3 * size; n];
                let e = r.map.map_point(&point).unwrap() - f.map_point(&point).unwrap();
                squares += e.dot(&mat::solve_vec(&r.point_covariance(&point).unwrap(), &e).unwrap()) / e.len() as f64 / runs as f64;
                sigma += r.standard_deviation / runs as f64;
                assert!(loss.is_none() || r.weights[..12].iter().any(|w| *w < 0.5));
            }
            assert!(0.6 < squares && squares < 1.7 && 0.0065 < sigma && sigma < 0.0135, "{name} {squares} {sigma}");
        }
    }
}

#[test]
fn fits_of_linear_maps_and_errors() {
    let mut rng = Rng::new(9);
    let (x, y) = simulate(&mut rng, "homography", 4, 0.1, 0);
    let fit = fitter("homography", Default::default());
    let r = fit.fit(&MapFitData::from_points(&x, &y)).unwrap();
    assert!(r.error() < 1e-9 && r.standard_deviation.is_nan());
    assert!(fit.fit(&MapFitData::from_points(&x.columns(0, 3).into_owned(), &y.columns(0, 3).into_owned())).is_err());
    assert!(fit.fit(&MapFitData::from_points(&x, &y.columns(0, 3).into_owned())).is_err());
    let flat = mat::vstack(&[&randn(&mut rng, 2, 12), &Mat::from_element(1, 12, 1.0)], 12);
    let image = example("camera").0.map_points(&flat).unwrap();
    assert!(fitter("camera", Default::default()).fit(&MapFitData::from_points(&flat, &image)).is_err());
    let (e2, e3) = (Space::euclidean(2).unwrap(), Space::euclidean(3).unwrap());
    let x = randn(&mut rng, 3, 9);
    let y = randn(&mut rng, 2, 3) * &x + randn(&mut rng, 2, 9) * 0.01;
    let r = fit_outermorphism(&e3, &x, &y, Some(&e2), None, &Default::default()).unwrap();
    near(r.matrix(), &(&y * mat::pinv_default(&x)), 1e-10);
    let expected = mat::eye(2).kronecker(&mat::inv(&(&x * x.transpose())).unwrap()) * (r.error().powi(2) / 12.0);
    near(&r.covariance, &expected, 1e-9);
    assert!(fit_outermorphism(&e3, &x, &y, Some(&e2), Some(&[1.0; 8]), &Default::default()).is_err());
    let negative = MapFitOptions { standard_deviation: Some(-1.0), ..Default::default() };
    assert!(fit_outermorphism(&e3, &x, &y, Some(&e2), None, &negative).is_err());
}

#[test]
fn camera_measurements() {
    for frame in [Frame::Body, Frame::World] {
        let mut rng = Rng::new(10);
        let p = PGaGeometricSpace::create(3).unwrap();
        let states = MotorStates::rigid(&p).unwrap();
        let start = p.translation(&[0.0; 3]).unwrap();
        let pose = states.move_by(&start, &Vector::from_vec(vec![0.3, -0.2, 0.25, 0.4, -0.1, 0.2])).unwrap();
        let m = MotorMeasurements::new(&states);
        let motion = p.decode_motion(&pose).unwrap();
        let seen = |x: &Mat| {
            let motion = p.affine_map(Some(&motion.rotation), Some(motion.translation.as_slice()), None).unwrap();
            (if frame == Frame::Body { motion.inverse().unwrap() } else { motion }).map_points(x).unwrap()
        };
        let (x, d) = (Mat::from_fn(3, 8, |_, _| rng.uniform(-1.5, 1.5)), randn(&mut rng, 3, 8));
        let camera = p.pinhole_camera(&calibration(), Some(&turn()), Some(&[0.0, 0.0, 7.0]), None).unwrap();
        let image = |x: &Mat| camera.map_points(&seen(x)).unwrap();
        // Exact image points have no residual, wherever they are on the line.
        let exact = m.camera_lines(&camera, (&x, &d), (&image(&(&x + &d * 0.3)), &image(&(&x - &d * 0.2))), 1.0, frame).unwrap();
        assert!(exact.residual(&states, &pose).unwrap().amax() < 1e-8);
        let exact = m.camera_points(camera.matrix(), &x, &image(&x), 1.0, frame).unwrap();
        assert!(exact.residual(&states, &pose).unwrap().amax() < 1e-8);
        for loss in [None, Some(RobustLoss::huber())] {
            let mut noisy = |y: Mat| &y + randn(&mut rng, 2, 8) * 0.5;
            let (mut points, starts, ends) = (noisy(image(&x)), noisy(image(&x)), noisy(image(&(&x + &d))));
            let mut k = KalmanFilter::new(Gaussian::new(states.clone(), start.clone(), 0.5).unwrap());
            if let Some(loss) = loss {
                points.column_mut(0).add_scalar_mut(150.0); // a wrong match
                k = k.with_loss(loss);
            }
            k.update(&m.camera_points(&camera, &x, &points, 0.25, frame).unwrap()).unwrap();
            k.update(&m.camera_lines(&camera, (&x, &d), (&starts, &ends), 0.25, frame).unwrap()).unwrap();
            let error = states.difference(&pose, k.estimate().mean()).unwrap();
            let deviations = k.estimate().covariance().deviations();
            assert!(error.amax() < 0.02 && error.iter().zip(deviations.iter()).all(|(e, s)| e.abs() <= 5.0 * s), "{error}{deviations}");
        }
        assert!(m.camera_points(&mat::eye(3), &x, &image(&x), 1.0, frame).is_err());
    }
}

#[test]
fn reduced_clarke_transform() {
    for n in [3, 5, 6] {
        let (mut rng, clarke) = (Rng::new(n as u64), ClarkeTransform::new(n).unwrap());
        let (f, x) = (clarke.get_plane_outermorphism(&[]).unwrap(), Space::euclidean(n).unwrap());
        let (u, i) = (vector(&mut rng, n), vector(&mut rng, n));
        assert_eq!(f.rank(), 2 * clarke.pair_count());
        let (fu, fi) = (f.map(&u).unwrap(), f.map(&i).unwrap());
        let power = f.map(&x.bivector_from_outer_product(&u, &i).unwrap()).unwrap();
        near(power.coefficients_matrix(), &(&fu * fi.transpose() - &fi * fu.transpose()), 1e-10);
        assert_eq!(*clarke.get_plane_outermorphism(&[1]).unwrap().matrix(), clarke.matrix().rows(1, 2).into_owned());
        let covariance = Covariance::from_matrix(&(mat::eye(n) * 2.0)).unwrap().map_using(&f);
        near(&covariance.matrix().unwrap(), &(mat::eye(f.rank()) * 2.0), 1e-12);
        assert!(clarke.get_plane_outermorphism(&[1, 1]).is_err() && clarke.get_plane_outermorphism(&[0]).is_err());
    }
}
