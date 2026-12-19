"""Generate the Python ↔ Rust equivalence fixtures for `nuga.signals` (fixtures/signals.json).

Same case format as tools/gen_fixtures.py ({"id", "space", "op", "in", "out"}); replayed by
`cargo test --release --features harness -p nuga --test signals_equivalence` and by `checkEquivalence` in WASM.

Usage:  python tools/gen_signal_fixtures.py --nugapy <path-to-NuGApy/src> [--trials 3] [--out fixtures/signals.json]
"""
from __future__ import annotations

import argparse
import json
import sys

import numpy as np

sys.path.insert(0, __import__("os").path.dirname(__file__))
from gen_fixtures import enc, run  # noqa: E402


def cases(rng, trials):
    from nuga import signals as S
    from nuga.spaces.euclidean import EuclideanQuadraticSpace

    out = []

    def add(n, op, inputs, fn):
        res = run(fn)
        out.append({"id": f"{op}-{len(out)}", "space": {"family": "euclidean", "n": n}, "op": op, "in": enc(inputs), "out": enc(res)})

    def anti(a):
        return a if isinstance(a, str) else np.asarray(a, dtype=float)

    for n in (2, 3, 4, 5):
        for t in range(trials):
            T, L = int(rng.integers(5, 40)), int(rng.integers(3, 30))
            x = rng.standard_normal((T, n)) * rng.uniform(0.2, 3.0)
            x[0] = 0.0                                          # a zero sample
            x[1] = 0.0; x[1, t % n] = 1.5                       # aligned (reference 0) or along another axis
            x[2] = 0.0; x[2, 0] = -2.0                          # antipodal for reference 0
            x[3, :] = 0.0; x[3, 0] = -1.0; x[3, 1] = 1e-7       # near-antipodal
            ref = int(t % n)
            v = rng.standard_normal((T, n))
            h = rng.standard_normal((L, n))
            fallback = np.eye(n)[(ref + 1) % n] + 0.3 * np.eye(n)[ref]
            add(n, "signals.polar", {"x": x, "reference": ref},
                lambda: (lambda pd: {"magnitudes": pd.magnitudes, "cosines": pd.cosines, "sines": pd.sines,
                                     "angles": pd.angles, "plane_vectors": pd.plane_vectors,
                                     "status": pd.status.astype(int)})(S.polar_decomposition(x, ref)))
            for policy in ("skip", "raise", fallback.tolist()):
                a = anti(policy)
                add(n, "signals.matrices", {"x": x, "reference": ref, "antipodal": policy},
                    lambda: {"rotation": S.polar_rotation_matrices(x, ref, antipodal=a),
                             "similarity": S.polar_similarity_matrices(x, ref, antipodal=a)})
                add(n, "signals.normals", {"x": x, "reference": ref, "antipodal": policy},
                    lambda: (lambda r: {"normals": r[0], "scaling": r[1], "active": [bool(q) for q in r[2]]})(
                        S.polar_reflection_normals(x, ref, antipodal=a)))
                add(n, "signals.scale_rotate", {"x": x, "v": v, "reference": ref, "antipodal": policy},
                    lambda: {"y": S.scale_rotate_batch(x, v, ref, antipodal=a)})
                for method in ("direct", "fft"):
                    add(n, "signals.vv_convolve", {"x": x, "h": h, "dt": 0.05, "reference": ref, "method": method, "antipodal": policy},
                        lambda: (lambda r: {"y": r.y, "zero_count": r.zero_count, "antipodal_count": r.antipodal_count,
                                            "method": r.method})(S.vv_convolve(x, h, 0.05, ref, method=method, antipodal=a)))
            add(n, "signals.vv_convolve_at", {"x": x, "h": h, "dt": 0.05, "reference": ref, "indices": [0, T // 2, T - 1]},
                lambda: {"y": S.vv_convolve_at(x, h, 0.05, [0, T // 2, T - 1], ref)})
            k = int(rng.integers(1, 4))
            normals = rng.standard_normal((T, k, n))
            scaling = rng.uniform(0.5, 2.0, T)
            add(n, "signals.map_reflections", {"normals": normals, "scaling": scaling, "v": v},
                lambda: {"y": S.map_vectors_by_reflections_batch(normals, scaling, v)})
            sm = rng.standard_normal((T, n, n))
            for method in ("direct", "fft"):
                add(n, "signals.matrix_convolve", {"s": sm, "h": h, "dt": 0.1, "method": method},
                    lambda: {"y": S.matrix_sequence_convolve(sm, h, 0.1, method)})
            t0 = float(rng.uniform(-2, 2))
            om = rng.uniform(-8, 8, 7)
            q, _ = np.linalg.qr(rng.standard_normal((n, n)))
            planes = [[q[:, 2 * j], q[:, 2 * j + 1] if 2 * j + 1 < n else np.zeros(n)] for j in range((n + 1) // 2)]
            for pl in (None, np.asarray(planes)):
                add(n, "signals.planar_spectra", {"x": x, "dt": 0.1, "t0": t0, "omegas": om, "planes": pl},
                    lambda: (lambda z: {"re": z.real, "im": z.imag})(S.planar_spectra(x, 0.1, t0, om, pl)))
                add(n, "signals.planar_dft", {"x": x, "dt": 0.1, "t0": t0, "planes": pl},
                    lambda: (lambda r: {"omegas": r[0], "re": r[1].real, "im": r[1].imag,
                                        "inverse": S.planar_inverse_dft(r[1], 0.1, t0, pl, n=n)})(S.planar_spectra_dft(x, 0.1, t0, pl)))
            add(n, "signals.sandwich", {"x": x, "dt": 0.1, "t0": t0, "plane": planes[0], "omegas": om},
                lambda: {"f": S.sandwich_fourier_transform(x, 0.1, t0, planes[0], om)})
            if True:
                c = rng.standard_normal((n, n)); c = c - c.T
                E = EuclideanQuadraticSpace.euclidean(n)

                def inv(c=c, E=E):
                    pl, rates = S.invariant_planes(E.bivector(c))
                    order = np.argsort(np.abs(rates))
                    return {"rates": np.abs(rates[order]),
                            "projections": [np.outer(pl[i, 0], pl[i, 0]) + np.outer(pl[i, 1], pl[i, 1]) for i in order]}
                add(n, "signals.invariant_planes", {"c": c}, inv)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nugapy", required=True)
    ap.add_argument("--trials", type=int, default=3)
    ap.add_argument("--seed", type=int, default=20261220)
    ap.add_argument("--out", default="fixtures/signals.json")
    args = ap.parse_args()
    sys.path.insert(0, args.nugapy)
    import nuga

    rng = np.random.default_rng(args.seed)
    cs = cases(rng, args.trials)
    doc = {"nugapy_version": nuga.__version__, "numpy": np.__version__, "seed": args.seed, "cases": cs}
    with open(args.out, "w") as fh:
        json.dump(doc, fh, allow_nan=False)
    errors = sum(1 for c in cs if "error" in c["out"])
    print(f"wrote {len(cs)} cases ({errors} expected errors) to {args.out}")


if __name__ == "__main__":
    main()
