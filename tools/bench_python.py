"""Python (NuGApy) benchmark runner mirroring bench/spec.json.

Usage: python tools/bench_python.py --nugapy <NuGApy/src> > bench/results/python.json
"""
import argparse, json, sys, time, warnings
import numpy as np


def timeit(f):
    iters = 1
    while True:
        t = time.perf_counter()
        for _ in range(iters):
            f()
        if time.perf_counter() - t > 0.02 or iters > 1 << 20:
            break
        iters *= 2
    samples = []
    for _ in range(7):
        t = time.perf_counter()
        for _ in range(iters):
            f()
        samples.append((time.perf_counter() - t) * 1e9 / iters)
    samples.sort()
    return samples[len(samples) // 2]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nugapy", required=True)
    args = ap.parse_args()
    sys.path.insert(0, args.nugapy)
    warnings.simplefilter("ignore")
    from nuga.spaces.canonical import CanonicalQuadraticSpace as C
    from nuga.spaces.euclidean import EuclideanQuadraticSpace as E
    spaces = {"E3": E.euclidean(3), "E5": E.euclidean(5), "M5": C.canonical(np.array([1., 1, 1, 1, -1])),
              "E8": E.euclidean(8), "S6": C.canonical(np.array([1., 1, 1, -1, -1, -1]))}
    rng = np.random.default_rng(7)
    out = []
    for key, sp in spaces.items():
        n = sp.dimensions
        k = max(1, n // 2)
        a, b = rng.standard_normal((n, k)), rng.standard_normal((n, k))
        x = rng.standard_normal(n)
        A, B, V = sp.subspace(a), sp.subspace(b), sp.vector(x)
        c = rng.standard_normal((n, n)) * 0.4
        c = c - c.T
        biv = sp.bivector(c)
        cols = []
        while len(cols) < min(4, n):
            v = rng.standard_normal(n)
            if abs(sp.norm_squared(v)) > 0.1 * v @ v:
                cols.append(v)
        sim = sp.similitude(np.column_stack(cols), 1.0)
        rotor = biv.exp_as_matrix()
        pts = rng.standard_normal((n, 10000))

        def dual():
            try:
                A.ga_dual()
            except RuntimeError:
                pass
        ops = {
            "subspace": lambda: sp.subspace(a),
            "outer_product": lambda: V.ga_op(A),
            "left_contraction": lambda: V.left_contraction(A),
            "dual": dual,
            "project_vector": lambda: A.project_vector(x),
            "principal_angles": lambda: A.get_principal_angles(B),
            "bivector_exp": lambda: sp.bivector(c).exp_as_matrix(),
            "bivector_blades": lambda: sp.bivector(c).decompose_to_blades(),
            "similitude_map_vector": lambda: sim.map_vector(x),
            "similitude_from_isometry": lambda: sp.similitude_from_isometry_matrix(rotor, 1.0),
            "map_10k_points": lambda: sim.map_column_vectors(pts),
            "map_10k_points_matrix": lambda: sim.get_similarity_matrix() @ pts,
        }
        for op, f in ops.items():
            out.append({"space": key, "op": op, "ns": round(timeit(f), 1)})
    import nuga
    print(json.dumps({"runner": "python", "nugapy": nuga.__version__, "numpy": np.__version__, "results": out}))


if __name__ == "__main__":
    main()
