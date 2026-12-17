use nuga::kernels::{linalg, schur};
use nuga::mat::{self, Mat};
use nuga::rng::Rng;

fn rand_mat(rng: &mut Rng, n: usize) -> Mat {
    Mat::from_fn(n, n, |_, _| 0.0).map(|_| rng.standard_normal())
}

#[test]
fn schur_reconstructs_and_reorders() {
    let mut rng = Rng::new(7);
    for n in 2..12 {
        for _ in 0..20 {
            let a = rand_mat(&mut rng, n);
            let (t, q) = schur::real_schur(&a).unwrap();
            let rec = &q * &t * q.transpose();
            assert!(mat::fro(&(rec - &a)) < 1e-12 * mat::fro(&a).max(1.0), "n={n}");
            // standard form
            let mut i = 0;
            while i < n {
                if i + 1 < n && t[(i + 1, i)] != 0.0 {
                    assert!((t[(i, i)] - t[(i + 1, i + 1)]).abs() < 1e-14 * mat::fro(&a));
                    assert!(t[(i, i + 1)] * t[(i + 1, i)] < 0.0);
                    i += 2;
                } else {
                    i += 1;
                }
            }
            // reorder: select blocks with real part > 0
            let mut sel = vec![false; n];
            for i in 0..n { sel[i] = t[(i, i)] > 0.0; }
            let (qs, ts, k) = schur::order_real_schur(&t, &q, &sel).unwrap();
            let rec = &qs * &ts * qs.transpose();
            assert!(mat::fro(&(rec - &a)) < 1e-11 * mat::fro(&a).max(1.0), "reorder n={n}");
            for i in 0..k { assert!(ts[(i, i)] > 0.0, "n={n} i={i} k={k}"); }
            for i in k..n { assert!(ts[(i, i)] <= 0.0); }
        }
    }
}

#[test]
fn expm_logm_roundtrip() {
    let mut rng = Rng::new(3);
    for n in 2..9 {
        let a = rand_mat(&mut rng, n) * 0.5;
        let e = mat::expm(&a);
        let l = mat::logm(&e).unwrap();
        assert!(mat::fro(&(&l - &a)) < 1e-10, "n={n} err={}", mat::fro(&(&l - &a)));
        let k = linalg::random_skew_matrix(&mut rng, n, -1.0, 1.0);
        let r1 = mat::expm(&k);
        let r2 = linalg::exp_of_skew_symmetric(&k).unwrap();
        assert!(mat::fro(&(&r1 - &r2)) < 1e-13);
        let lk = linalg::log_of_orthogonal(&r1).unwrap();
        assert!(mat::fro(&(&lk - &k)) < 1e-12, "log n={n}");
    }
}

#[test]
fn svd_full_shapes() {
    let mut rng = Rng::new(1);
    let a = Mat::from_fn(3, 5, |_, _| 0.0).map(|_| rng.standard_normal());
    let s = mat::svd_full(&a);
    assert_eq!(s.u.shape(), (3, 3));
    assert_eq!(s.vt.shape(), (5, 5));
    assert!(mat::fro(&(&s.vt * s.vt.transpose() - mat::eye(5))) < 1e-13);
    let ns = linalg::null_space_basis(&a, 1e-10);
    assert_eq!(ns.ncols(), 2);
    assert!(mat::fro(&(&a * ns)) < 1e-13);
}
