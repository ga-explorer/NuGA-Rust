"""Generate the Python ↔ Rust equivalence fixtures.

Runs NuGApy (the reference implementation) on seeded random inputs and records every
output in `fixtures/equivalence.json`. The Rust crate (`cargo test --test equivalence`),
the WASM build and the website's "Run the equivalence suite" page all replay this file
and compare against the recorded Python values.

Usage:  python tools/gen_fixtures.py --nugapy <path-to-NuGApy/src> [--trials 6] [--out fixtures/equivalence.json]

Each case is {"id", "space", "op", "in", "out"}. "out" is either a dict of named results
or {"error": "<ExceptionType>"} when Python raised. Matrices are row-major nested lists.
Results whose representation is not unique (orthonormal bases, eigenvectors) are recorded
through invariants: blade Plücker coordinates, projection matrices, Gram data, etc.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import sys
import warnings

import numpy as np


def enc(x):
    """JSON-safe encoding; non-finite floats become the strings "NaN", "Infinity", "-Infinity"."""
    if isinstance(x, dict):
        return {k: enc(v) for k, v in x.items()}
    if isinstance(x, np.ndarray):
        return enc(x.tolist())
    if isinstance(x, (list, tuple)):
        return [enc(v) for v in x]
    if isinstance(x, (bool, np.bool_)):
        return bool(x)
    if isinstance(x, (np.integer, int)):
        return int(x)
    if isinstance(x, (np.floating, float)):
        f = float(x)
        if math.isnan(f):
            return "NaN"
        if math.isinf(f):
            return "Infinity" if f > 0 else "-Infinity"
        return f
    if isinstance(x, complex):
        return [enc(x.real), enc(x.imag)]
    return x


def plucker(sub, n):
    """Dense Plücker vector of a blade over all index sets of its grade (basis invariant)."""
    k = sub.subspace_dimensions
    d = dict(sub.get_ga_basis_scalar_dictionary())
    return {"grade": k, "coords": [d.get(c, 0.0) for c in itertools.combinations(range(n), k)]}


def build_space(spec):
    from nuga.spaces.canonical import CanonicalQuadraticSpace
    from nuga.spaces.euclidean import EuclideanQuadraticSpace
    from nuga.spaces.grassmann import GrassmannSpace
    from nuga.spaces.sylvester import SylvesterQuadraticSpace
    from nuga.spaces.witt import WittQuadraticSpace

    f = spec["family"]
    if f == "grassmann":
        return GrassmannSpace.grassmann(spec["n"])
    if f == "euclidean":
        return EuclideanQuadraticSpace.euclidean(spec["n"])
    if f == "canonical":
        return CanonicalQuadraticSpace.canonical(np.array(spec["eta"], dtype=float))
    if f == "sylvester":
        return SylvesterQuadraticSpace.sylvester(np.array(spec["metric"], dtype=float))
    if f == "witt":
        return WittQuadraticSpace.witt(spec["p"], spec["q"])
    raise ValueError(f)


def space_specs(rng, trials):
    specs = []
    for n in (2, 3, 4, 5):
        specs.append({"family": "grassmann", "n": n})
        specs.append({"family": "euclidean", "n": n})
    for eta in ([1, 1, 1], [1, 1, -1], [1, -1, -1, 1], [1, 1, 1, 1, -1], [-1, -1, -1], [1, 1, 0], [1, -1, 1, -1, 1, -1]):
        specs.append({"family": "canonical", "eta": eta})
    for n in (3, 4):
        for _ in range(max(1, trials // 3)):
            a = rng.standard_normal((n, n))
            q, _ = np.linalg.qr(a)
            d = rng.choice([-1.0, 1.0], n) * rng.uniform(0.5, 2.0, n)
            m = q @ np.diag(d) @ q.T
            specs.append({"family": "sylvester", "metric": enc(0.5 * (m + m.T))})
    for p, q in ((2, 1), (3, 1), (2, 2), (4, 1)):
        specs.append({"family": "witt", "p": p, "q": q})
    return specs


def random_non_null(space, rng, n, count):
    out = []
    while len(out) < count:
        v = rng.standard_normal(n)
        ns = space.norm_squared(v) if hasattr(space, "norm_squared") else float(v @ v)
        if abs(ns) > 0.1 * float(v @ v):
            out.append(v)
    return np.column_stack(out) if out else np.zeros((n, 0))


def run(fn):
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return fn()
    except Exception as e:  # noqa: BLE001 - recorded as an expected error
        return {"error": type(e).__name__, "message": str(e)[:200]}


def cases_for_space(spec, rng, trials):
    space = build_space(spec)
    n = space.dimensions
    out = []

    def add(op, inputs, fn):
        res = run(fn)
        out.append({"id": f"{spec['family']}{n}-{op}-{len(out)}", "space": spec, "op": op, "in": enc(inputs), "out": enc(res)})

    for t in range(trials):
        u, v = rng.standard_normal(n), rng.standard_normal(n)
        add("space.inner_product", {"u": u, "v": v}, lambda: {"value": space.inner_product(u, v), "nsq_u": space.norm_squared(u)})
        if t == 0:
            add("space.inverse_pseudoscalar_weight", {}, lambda: {"value": space.inverse_pseudoscalar_weight()})

        # ---- subspaces
        for k in range(0, n + 1):
            b = rng.standard_normal((n, k))
            w = float(rng.uniform(0.5, 2.0) * rng.choice([-1, 1]))
            def blade_ops(b=b, w=w, k=k):
                s = space.subspace(b, w)
                r = {"blade": plucker(s, n), "magnitude_squared": s.magnitude_squared(), "squared": s.squared(),
                     "projection": s.get_projection_matrix(), "is_null": bool(getattr(s, "is_null", lambda: False)())}
                return r
            add("subspace.basic", {"basis": b, "weight": w}, blade_ops)
            x = rng.standard_normal(n)
            add("subspace.project", {"basis": b, "weight": w, "x": x},
                lambda b=b, w=w, x=x: {"project": space.subspace(b, w).project_vector(x), "reject": space.subspace(b, w).reject_vector(x)})
            add("subspace.dual", {"basis": b, "weight": w}, lambda b=b, w=w: {"dual": run(lambda: plucker(space.subspace(b, w).ga_dual(), n)), "undual": plucker(space.subspace(b, w).ga_undual(), n), "complement": plucker(space.subspace(b, w).complement(), n), "hodge": plucker(space.subspace(b, w).hodge_dual(), n)})
            add("subspace.text", {"basis": b, "weight": w}, lambda b=b, w=w: {"text": space.subspace(b, w).to_ga_text()})
        for ka, kb in ((1, 1), (1, 2), (2, 1), (2, 2), (1, 3), (2, 3), (3, 1)):
            if ka > n or kb > n:
                continue
            a, b = rng.standard_normal((n, ka)), rng.standard_normal((n, kb))
            wa, wb = float(rng.uniform(0.5, 2.0)), float(rng.uniform(-2.0, -0.5))
            def bin_ops(a=a, b=b, wa=wa, wb=wb):
                A, B = space.subspace(a, wa), space.subspace(b, wb)
                return {"op": plucker(A.ga_op(B), n), "lcp": plucker(A.left_contraction(B), n), "rcp": plucker(A.right_contraction(B), n),
                        "sp": A.inner_product(B), "join_proj": A.join(B).get_projection_matrix(), "meet_proj": A.meet(B).get_projection_matrix()}
            add("subspace.binary", {"a": a, "wa": wa, "b": b, "wb": wb}, bin_ops)
            if ka == kb:
                add("subspace.angles", {"a": a, "b": b}, lambda a=a, b=b: {"angles": sorted(space.subspace(a).get_principal_angles(space.subspace(b))),
                                                                       "gap": space.subspace(a).get_gap_distance(space.subspace(b)),
                                                                       "geodesic": space.subspace(a).get_geodesic_distance(space.subspace(b))})

        # ---- bivectors
        c = rng.standard_normal((n, n)) * 0.7
        c = c - c.T
        x = rng.standard_normal(n)
        def biv_ops(c=c, x=x):
            B = space.bivector(c) if hasattr(space, "bivector") else space.bivector_from_coefficients_matrix(c)
            return {"norm_squared": B.norm_squared(), "generator": B.generator_matrix, "exp": B.exp_as_matrix(),
                    "exp_sim": B.exp().get_isometry_matrix(), "apply": B.apply_exponential(0.7, x),
                    "project": B.project_vector(x), "pfaffian": B.pfaffian_value(), "simple": bool(B.is_simple_blade())}
        add("bivector.basic", {"c": c, "x": x}, biv_ops)
        add("bivector.blades", {"c": c}, lambda c=c: {"sum": sum((s.get_bivector_matrix() for s in space.bivector(c).decompose_to_blades()), np.zeros((n, n))),
                                                     "count": len(space.bivector(c).decompose_to_blades())})
        c2 = rng.standard_normal((n, n)) * 0.5
        c2 = c2 - c2.T
        add("bivector.binary", {"a": c, "b": c2}, lambda c=c, c2=c2: {"inner": space.bivector(c).inner_product(space.bivector(c2)),
                                                                     "commutator": space.bivector(c).commutator(space.bivector(c2)).coefficients_matrix,
                                                                     "bch": space.bivector(c * 0.3).bch_combinator(space.bivector(c2 * 0.3)).coefficients_matrix})

        # ---- similitudes
        kk = int(rng.integers(1, min(n, 4) + 1))
        normals = random_non_null(space, rng, n, kk)
        s = float(rng.uniform(0.5, 2.0))
        y = rng.standard_normal(n)
        sb = rng.standard_normal((n, 2))
        def sim_ops(normals=normals, s=s, y=y, sb=sb):
            S = space.similitude(normals, s)
            r = {"iso": S.get_isometry_matrix(), "map": S.map_vector(y), "inv_iso": S.get_inverse().get_isometry_matrix(),
                 "map_sub": plucker(S.map_subspace(space.subspace(sb)), n), "identity": bool(S.is_in_identity_component()),
                 "map_biv": S.map_bivector(space.bivector(c)).coefficients_matrix}
            return r
        add("similitude.basic", {"normals": normals, "s": s, "y": y, "sb": sb, "c": c}, sim_ops)
        add("similitude.log", {"c": c * 0.4}, lambda c=c: {"log_gen": space.bivector(c * 0.4).exp().get_logarithm_matrix()})
        add("space.from_isometry", {"c": c * 0.5}, lambda c=c: {"iso": space.similitude_from_isometry_matrix(space.bivector(c * 0.5).exp_as_matrix(), 1.0).get_isometry_matrix()})
    return out


# ---------------------------------------------------------------------------- extended modules
KIND_NAMES = {1: "Direction", 2: "Tangent", 3: "Flat", 4: "Round"}


def kind_name(k):
    return KIND_NAMES.get(int(getattr(k, "value", k)), "Undefined")


def decode_record(cga, comp, m):
    """Basis-invariant record of decoded CGA components."""
    return {"kind": kind_name(comp.kind), "center": comp.center, "squared_radius": comp.squared_radius,
            "attitude": plucker(comp.get_vga_attitude(), m), "weight": comp.get_weight()}


def extended_cases(rng, trials):
    from nuga.clifford import Multivector, QuadraticForm
    from nuga.converters.bilinear import BilinearSpaceConverter
    from nuga.converters.symmetric_to_diagonal import SymmetricToDiagonalConverter
    from nuga.converters.symmetric_to_euclidean import SymmetricToEuclideanConverter
    from nuga.converters.symmetric_to_inertia import SymmetricToInertiaConverter
    from nuga.converters.witt_metric import WittMetricConverter
    from nuga.geometry.affine import AffineSubspace
    from nuga.geometry.canonical_cga import CanonicalCGaGeometricSpace
    from nuga.geometry.pga import PGaGeometricSpace
    from nuga.geometry.witt_cga import WittCGaGeometricSpace
    from nuga.spaces.euclidean import EuclideanQuadraticSpace
    from nuga.spaces.sylvester import SylvesterQuadraticSpace

    out = []

    def add(spec, op, inputs, fn):
        res = run(fn)
        out.append({"id": f"{op}-{len(out)}", "space": spec, "op": op, "in": enc(inputs), "out": enc(res)})

    # ---- CGA (both layouts)
    for layout, cls in (("canonical", CanonicalCGaGeometricSpace), ("witt", WittCGaGeometricSpace)):
        for n in (2, 3, 4):
            spec = {"family": "euclidean", "n": n}
            cga = cls.create(n)
            E = EuclideanQuadraticSpace.euclidean(n)
            m = n + 2
            for t in range(trials):
                c = rng.standard_normal(n)
                r2 = float(rng.uniform(0.2, 3.0)) * (1.0 if t % 2 == 0 else -1.0)
                k = int(rng.integers(1, n + 1))
                att = rng.standard_normal((n, k))
                w = float(rng.uniform(0.5, 2.0) * rng.choice([-1, 1]))
                x = rng.standard_normal(n)
                inp = {"layout": layout, "c": c, "r2": r2, "att": att, "w": w, "x": x}

                def enc_ops(c=c, r2=r2, att=att, w=w, x=x):
                    A = E.subspace(att, w)
                    return {"point": plucker(cga.point(c), m), "sphere": plucker(cga.ipns_hyper_sphere(c, r2), m),
                            "opns_round": plucker(cga.opns_round(c, A, r2), m), "ipns_round": plucker(cga.ipns_round(c, A, r2), m),
                            "opns_flat": plucker(cga.opns_flat(c, A), m), "ipns_flat": plucker(cga.ipns_flat(c, A), m),
                            "opns_tangent": plucker(cga.opns_tangent(c, A), m), "opns_direction": plucker(cga.opns_direction(A), m)}
                add(spec, "cga.encode", inp, enc_ops)

                def dec_ops(c=c, r2=r2, att=att, w=w, x=x):
                    A = E.subspace(att, w)
                    r = {}
                    for name, blade, ipns in (("opns_round", cga.opns_round(c, A, r2), False), ("ipns_round", cga.ipns_round(c, A, r2), True),
                                              ("opns_flat", cga.opns_flat(c, A), False), ("ipns_flat", cga.ipns_flat(c, A), True),
                                              ("opns_tangent", cga.opns_tangent(c, A), False), ("ipns_tangent", cga.ipns_tangent(c, A), True),
                                              ("opns_direction", cga.opns_direction(A), False)):
                        dec = cga.decode_ipns_blade if ipns else cga.decode_opns_blade
                        r[name] = run(lambda: decode_record(cga, dec(blade), n))
                        r[name + "_kind"] = kind_name(cga.get_blade_kind(blade))
                        wfn = cga.decode_ipns_blade_weight if ipns else cga.decode_opns_blade_weight
                        r[name + "_weight"] = run(lambda: wfn(blade))
                    r["sphere"] = run(lambda: decode_record(cga, cga.decode_ipns_hyper_sphere(cga.ipns_hyper_sphere(c, r2)), n))
                    rb = cga.opns_round(c, A, r2)
                    r["round_distance"] = cga.opns_round_distance_to_point(rb, x)
                    r["flat_distance"] = cga.opns_flat_distance_to_point(cga.opns_flat(c, A), x)
                    r["ipns_round_distance"] = cga.ipns_round_distance_to_point(cga.ipns_round(c, A, r2), x)
                    r["flat_contains_center"] = bool(cga.opns_flat_contains_point(cga.opns_flat(c, A), c))
                    r["normalized_round"] = plucker(cga.normalize_opns_round(rb), m)
                    r["round_to_flat"] = plucker(cga.opns_round_to_flat(rb), m)
                    r["round_to_direction"] = plucker(cga.opns_round_to_direction(rb), m)
                    return r
                add(spec, "cga.decode", inp, dec_ops)

                a = rng.standard_normal(n)
                s = float(rng.uniform(0.5, 2.0))
                def versor_ops(a=a, s=s, c=c, x=x):
                    p = np.asarray(cga.point(x).to_vector(), dtype=float)
                    return {"translation": cga.translation(a).map_vector(p), "transversion": cga.transversion(a * 0.3).map_vector(p),
                            "scaling": cga.scaling(c, s).map_vector(p), "inversion": cga.spherical_inversion(c, abs(r2)).map_vector(p),
                            "origin_reflection": cga.origin_reflection().map_vector(p),
                            "point_reflection": cga.point_reflection(c).map_vector(p),
                            "hyper_plane_reflection": cga.hyper_plane_reflection(a, s).map_vector(p)}
                add(spec, "cga.versor", {"layout": layout, "a": a, "s": s, "c": c, "x": x, "r2": r2}, versor_ops)

    # ---- CGA supporting points (Halton + inverse normal CDF for k >= 4)
    for n in (4, 5):
        cga = CanonicalCGaGeometricSpace.create(n)
        E = EuclideanQuadraticSpace.euclidean(n)
        for cnt in (5, 7, 9):
            c = rng.standard_normal(n)
            att = rng.standard_normal((n, 4))
            r2 = float(rng.uniform(0.5, 2.0))
            def sup_ops(c=c, att=att, r2=r2, cnt=cnt):
                comp = cga.decode_opns_round(cga.opns_round(c, E.subspace(att), r2))
                pts = comp.get_supporting_points(cnt)
                d = np.column_stack([p - comp.center for p in pts])
                return {"gram": d.T @ d, "count": len(pts)}
            add({"family": "euclidean", "n": n}, "cga.support", {"layout": "canonical", "c": c, "att": att, "r2": r2, "count": cnt}, sup_ops)

    # ---- PGA
    for n in (2, 3):
        pga = PGaGeometricSpace.create(n)
        m = n + 1
        for t in range(trials):
            p, d, nn = rng.standard_normal(n), rng.standard_normal(n), rng.standard_normal(n)
            dist = float(rng.normal())
            x = rng.standard_normal(m)
            ang = float(rng.uniform(-3, 3))
            def pga_ops(p=p, d=d, nn=nn, dist=dist, x=x, ang=ang):
                r = {"point": plucker(pga.point(p), m), "hyper_plane": plucker(pga.hyper_plane(nn, dist), m),
                     "line": plucker(pga.line(p, d), m), "translation": pga.translation(d).map_vector(x),
                     "plane_reflection": pga.hyper_plane_reflection(nn, dist).map_vector(x),
                     "point_reflection": pga.point_reflection(p).map_vector(x)}
                if n == 3:
                    r["rotation"] = pga.euclidean_rotation_around_axis_3d(p, d, ang).map_vector(x)
                return r
            add({"family": "euclidean", "n": n}, "pga.basic", {"p": p, "d": d, "nn": nn, "dist": dist, "x": x, "ang": ang}, pga_ops)

    # ---- affine
    for n in (2, 3, 4):
        E = EuclideanQuadraticSpace.euclidean(n)
        for t in range(trials):
            k = int(rng.integers(1, n))
            pts = rng.standard_normal((k + 3, n))
            q = rng.standard_normal(n)
            def aff_ops(pts=pts, k=k, q=q):
                A = AffineSubspace.create_from_points(E, list(pts), k)
                return {"origin": A.origin, "project": A.project(q), "proj": A.linear_subspace_base.get_projection_matrix()}
            add({"family": "euclidean", "n": n}, "affine.basic", {"pts": pts, "k": k, "q": q}, aff_ops)

    # ---- clifford
    for p_, q_, r_ in ((3, 0, 0), (2, 1, 0), (1, 3, 0), (3, 0, 1), (2, 2, 0)):
        F = QuadraticForm.from_signature(p_, q_, r_)
        n = p_ + q_ + r_
        size = 1 << n
        for t in range(trials):
            a, b = rng.standard_normal(size), rng.standard_normal(size)
            u, v = rng.standard_normal(n), rng.standard_normal(n)
            def cl_ops(a=a, b=b, u=u, v=v):
                A, B = Multivector(F, a), Multivector(F, b)
                U, V = Multivector.vector(F, u), Multivector.vector(F, v)
                return {"gp": A.geometric_product(B).coefficients, "op": A.outer_product(B).coefficients,
                        "lc": A.left_contraction(B).coefficients, "rc": A.right_contraction(B).coefficients,
                        "rev": A.reverse().coefficients, "sp": A.scalar_product(B), "versor_inv": run(lambda: U.geometric_product(V).inverse().coefficients),
                        "signature": list(F.signature), "norm_uv": F.bilinear_form(u, v)}
            add({"family": "euclidean", "n": n}, "clifford.basic", {"pqr": [p_, q_, r_], "a": a, "b": b, "u": u, "v": v}, cl_ops)

    # ---- converters
    for n in (2, 3, 4):
        for t in range(trials):
            qm, _ = np.linalg.qr(rng.standard_normal((n, n)))
            signs = rng.choice([-1.0, 1.0], n)
            sym_unit = qm @ np.diag(signs) @ qm.T
            lam = rng.uniform(0.5, 3.0, n) * signs
            sym_any = qm @ np.diag(lam) @ qm.T
            u, v = rng.standard_normal(n), rng.standard_normal(n)
            def conv_ops(sym_unit=sym_unit, sym_any=sym_any, u=u, v=v):
                S1 = SylvesterQuadraticSpace.sylvester(sym_unit)
                S2 = SylvesterQuadraticSpace.sylvester(sym_any)
                D = SymmetricToDiagonalConverter(S1)
                I = SymmetricToInertiaConverter(S2)
                du, dv = D.to_diagonal(u), D.to_diagonal(v)
                iu, iv = I.to_inertia(u), I.to_inertia(v)
                return {"diag_signature": sorted(np.diag(D.diagonal_space_base.metric_matrix).tolist()),
                        "diag_inner": D.diagonal_space_base.inner_product(du, dv), "diag_round": D.to_symmetric(du),
                        "inertia_signature": sorted(np.diag(I.inertia_space_base.metric_matrix).tolist()),
                        "inertia_inner": I.inertia_space_base.inner_product(iu, iv), "inertia_round": I.to_symmetric(iu),
                        "sym_inner": S2.inner_product(u, v)}
            add({"family": "euclidean", "n": n}, "converters.eigen", {"sym_unit": sym_unit, "sym_any": sym_any, "u": u, "v": v}, conv_ops)
            qe, _ = np.linalg.qr(rng.standard_normal((n, n)))
            def euc_ops(qe=qe, u=u, v=v):
                S = SylvesterQuadraticSpace.sylvester(qe @ qe.T)
                C = SymmetricToEuclideanConverter(S)
                eu = C.to_euclidean(u)
                return {"norm": float(eu @ eu), "round": C.to_symmetric(eu)}
            add({"family": "euclidean", "n": n}, "converters.euclidean", {"q": qe, "u": u, "v": v}, euc_ops)
            fm = rng.standard_normal((n, n)) + 2 * np.eye(n)
            tmat = rng.standard_normal((n, n))
            def bil_ops(fm=fm, u=u, tmat=tmat):
                src = EuclideanQuadraticSpace.euclidean(n)
                h = (fm + fm.T) / 2
                tgt = SylvesterQuadraticSpace.sylvester(np.eye(n) + 0.1 * h @ h)
                C = BilinearSpaceConverter(src, tgt, fm)
                return {"to_target": C.to_target(u), "to_source": C.to_source(u), "is_isometry": bool(C.is_isometry),
                        "map_t": C.map_transformation_to_target(tmat), "map_s": C.map_transformation_to_source(tmat)}
            add({"family": "euclidean", "n": n}, "converters.bilinear", {"fm": fm, "u": u, "t": tmat}, bil_ops)
        for p_, q_ in ((n, 0), (n - 1, 1), (1, n - 1)):
            W = WittMetricConverter.witt(p_, q_)
            x = rng.standard_normal(p_ + q_)
            mm = rng.standard_normal((p_ + q_, p_ + q_))
            add({"family": "euclidean", "n": n}, "converters.witt", {"p": p_, "q": q_, "x": x, "m": mm},
                lambda W=W, x=x, mm=mm: {"w2m": W.witt_to_metric_vector(x), "m2w": W.metric_to_witt_vector(x),
                                         "w2q": W.witt_to_quadratic_vector(x), "q2w": W.quadratic_to_witt_vector(x),
                                         "w2m_mat": W.witt_to_metric_matrix(mm), "m2w_mat": W.metric_to_witt_matrix(mm)})
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nugapy", required=True, help="path that contains the `nuga` package (NuGApy/src)")
    ap.add_argument("--trials", type=int, default=4)
    ap.add_argument("--seed", type=int, default=20261213)
    ap.add_argument("--out", default="fixtures/equivalence.json")
    args = ap.parse_args()
    sys.path.insert(0, args.nugapy)
    import nuga

    rng = np.random.default_rng(args.seed)
    cases = []
    for spec in space_specs(rng, args.trials):
        cases.extend(cases_for_space(spec, rng, args.trials))
    cases.extend(extended_cases(rng, args.trials))
    doc = {"nugapy_version": nuga.__version__, "numpy": np.__version__, "seed": args.seed, "cases": cases}
    with open(args.out, "w") as fh:
        json.dump(doc, fh, allow_nan=False)
    errors = sum(1 for c in cases if "error" in c["out"])
    print(f"wrote {len(cases)} cases ({errors} expected errors) to {args.out}")


if __name__ == "__main__":
    main()
