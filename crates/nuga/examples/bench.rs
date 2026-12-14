//! Native benchmark runner: `cargo run --release --example bench > bench/results/rust.json`.
//! Mirrors `bench/spec.json`; see also `tools/bench_python.py` and `packages/nuga/bench/bench.mjs`.
use nuga::rng::Rng;
use nuga::{Mat, Space, Vector};
use std::hint::black_box;
use std::time::Instant;

fn space(key: &str) -> Space {
    match key {
        "E3" => Space::euclidean(3),
        "E5" => Space::euclidean(5),
        "M5" => Space::canonical(&[1.0, 1.0, 1.0, 1.0, -1.0]),
        "E8" => Space::euclidean(8),
        "S6" => Space::canonical(&[1.0, 1.0, 1.0, -1.0, -1.0, -1.0]),
        _ => unreachable!(),
    }
    .unwrap()
}

/// Median ns/call over 15 samples of an adaptively sized batch (≈ 20 ms per sample).
fn time<F: FnMut()>(mut f: F) -> f64 {
    let mut iters = 1u64;
    loop {
        let t = Instant::now();
        for _ in 0..iters {
            f();
        }
        let el = t.elapsed().as_secs_f64();
        if el > 0.02 || iters > 1 << 24 {
            break;
        }
        iters *= 2;
    }
    let mut samples: Vec<f64> = (0..15)
        .map(|_| {
            let t = Instant::now();
            for _ in 0..iters {
                f();
            }
            t.elapsed().as_secs_f64() * 1e9 / iters as f64
        })
        .collect();
    samples.sort_by(|a, b| a.partial_cmp(b).unwrap());
    samples[samples.len() / 2]
}

fn randm(rng: &mut Rng, r: usize, c: usize) -> Mat {
    Mat::from_fn(r, c, |_, _| rng.standard_normal())
}

fn non_null(sp: &Space, rng: &mut Rng, k: usize) -> Mat {
    let n = sp.dimensions();
    let mut cols = vec![];
    while cols.len() < k {
        let v = Vector::from_fn(n, |_, _| rng.standard_normal());
        if sp.norm_squared(&v).unwrap().abs() > 0.1 * v.dot(&v) {
            cols.push(v);
        }
    }
    nuga::mat::column_stack(&cols, n)
}

fn main() {
    let mut rng = Rng::new(7);
    let mut out = vec![];
    for key in ["E3", "E5", "M5", "E8", "S6"] {
        let sp = space(key);
        let n = sp.dimensions();
        let k = (n / 2).max(1);
        let a = randm(&mut rng, n, k);
        let b = randm(&mut rng, n, k);
        let x = Vector::from_fn(n, |_, _| rng.standard_normal());
        let blade_a = sp.subspace(&a, 1.0, false).unwrap();
        let blade_b = sp.subspace(&b, 1.0, false).unwrap();
        let vec = sp.vector(&x, 1.0).unwrap();
        let c = {
            let m = randm(&mut rng, n, n) * 0.4;
            &m - m.transpose()
        };
        let biv = sp.bivector(&c).unwrap();
        let normals = non_null(&sp, &mut rng, 4.min(n));
        let sim = sp.similitude(&normals, 1.0).unwrap();
        let rotor = biv.exp_as_matrix().unwrap();
        let pts = randm(&mut rng, n, 10_000);
        let mut rec = |op: &str, ns: f64| out.push(format!("{{\"space\":\"{key}\",\"op\":\"{op}\",\"ns\":{ns:.1}}}"));
        rec("subspace", time(|| { black_box(sp.subspace(black_box(&a), 1.0, false).unwrap()); }));
        rec("outer_product", time(|| { black_box(vec.ga_op(black_box(&blade_a)).unwrap()); }));
        rec("left_contraction", time(|| { black_box(vec.left_contraction(black_box(&blade_a)).unwrap()); }));
        rec("dual", time(|| { black_box(blade_a.ga_dual(1.0).ok()); }));
        rec("project_vector", time(|| { black_box(blade_a.project_vector(black_box(&x)).unwrap()); }));
        rec("principal_angles", time(|| { black_box(blade_a.get_principal_angles(black_box(&blade_b)).unwrap()); }));
        rec("bivector_exp", time(|| { black_box(sp.bivector(black_box(&c)).unwrap().exp_as_matrix().unwrap()); }));
        rec("bivector_blades", time(|| { black_box(sp.bivector(black_box(&c)).unwrap().decompose_to_blades().unwrap()); }));
        rec("similitude_map_vector", time(|| { black_box(sim.map_vector(black_box(&x)).unwrap()); }));
        rec("similitude_from_isometry", time(|| { black_box(sp.similitude_from_isometry_matrix(black_box(&rotor), 1.0).unwrap()); }));
        rec("map_10k_points", time(|| { black_box(sim.map_column_vectors(black_box(&pts)).unwrap()); }));
        rec("map_10k_points_matrix", time(|| { black_box(sim.get_similarity_matrix().unwrap() * black_box(&pts)); }));
        let _ = nuga::error::take_warnings();
    }
    println!("{{\"runner\":\"rust-native\",\"results\":[{}]}}", out.join(","));
}
