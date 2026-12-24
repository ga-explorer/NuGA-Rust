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
    from nuga.algebra import Multivector, QuadraticForm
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


def operator_cases(rng, trials):
    """Full multivectors, linear maps, quaternions, symmetry operators and the accuracy-critical space functions."""
    from nuga import algebra, linalg, symmetry
    from nuga.algebra import bivectors, convert, maps
    from nuga.geometry.canonical_cga import CanonicalCGaGeometricSpace
    from nuga.geometry.witt_cga import WittCGaGeometricSpace
    from nuga.linalg import quaternions as quat
    from nuga.spaces.basis_specs import QuadraticSpaceBasisSpecs
    from nuga.spaces.euclidean import EuclideanQuadraticSpace
    from nuga.symmetry import dihedral, dual_polarization, groups, operators, passivity, polarization, steered, time_frequency, transforms

    out = []
    normal = rng.standard_normal

    def add(op, inputs, fn, spec=None):
        out.append({"id": f"{op}-{len(out)}", "space": spec or {"family": "euclidean", "n": 3}, "op": op, "in": enc(inputs), "out": enc(run(fn))})

    def cnormal(*shape):
        return normal(shape) + 1j * normal(shape)

    # ---- quadratic spaces: frames, hyperplanes, reciprocals, far rounds
    specs = [{"family": "grassmann", "n": 4}, {"family": "euclidean", "n": 4}, {"family": "canonical", "eta": [1, 1, 1, -1]},
             {"family": "canonical", "eta": [1, -1, 1, 0]}, {"family": "witt", "p": 3, "q": 1},
             {"family": "sylvester", "metric": [[2.0, 0.3, 0.0, 0.1], [0.3, 1.0, 0.2, 0.0], [0.0, 0.2, -1.5, 0.4], [0.1, 0.0, 0.4, 1.0]]}]
    for spec in specs:
        space = build_space(spec)
        n = space.dimensions
        for k in (1, 2, 3):
            b, nv, w = normal((n, k)), normal(n), float(rng.uniform(0.5, 2.0))

            def hyper(b=b, nv=nv, w=w):
                s = space.subspace(b, w)
                return {"reflect": plucker(s.reflect_in_hyper_plane(nv), n), "project": plucker(s.project_on_hyper_plane(nv), n),
                        "reciprocal": run(lambda: plucker(s.get_reciprocal_subspace(), n))}
            add("subspace.hyper_plane", {"basis": b, "weight": w, "normal": nv}, hyper, spec)
            if spec["family"] != "grassmann":
                add("space.reciprocal_frame", {"frame": b}, lambda b=b: {"reciprocal": space.get_reciprocal_frame(b)}, spec)
    for layout, cls in (("canonical", CanonicalCGaGeometricSpace), ("witt", WittCGaGeometricSpace)):
        cga = cls.create(3)
        for distance in (1.0, 1e3, 1e5):
            c, att, r2 = normal(3) * distance, normal((3, 2)), float(rng.uniform(0.5, 3.0))

            def far(c=c, att=att, r2=r2):
                d = cga.decode_opns_round(cga.opns_round(c, EuclideanQuadraticSpace.euclidean(3).subspace(att), r2))
                # the coordinates of the blade grow like distance², which limits the digits of the radius
                return {"center": d.center / distance, "squared_radius": d.squared_radius / distance}
            add("cga.far_round", {"layout": layout, "c": c, "att": att, "r2": r2, "distance": distance}, far)

    # ---- full multivectors
    metrics = [np.eye(3), np.diag([1.0, 1, -1]), np.diag([1.0, 1, 1, 0]), np.diag([1.0, 1, 1, 1, -1]),
               np.array([[2.0, 0.3, 0.1], [0.3, 1.0, -0.4], [0.1, -0.4, -1.5]])]
    for metric in metrics:
        ga, n = algebra.GeometricAlgebra.from_metric(metric), len(metric)
        size = 1 << n
        for _ in range(trials):
            a, b, u, v = normal(size), normal(size), normal(n), normal(n)

            def products(a=a, b=b):
                A, B = algebra.Multivector(ga, a), algebra.Multivector(ga, b)
                r = {name: getattr(A, name)(B).to_array(n) for name in
                     ("gp", "op", "lcp", "rcp", "fdp", "hip", "cp", "acp", "egp", "elcp", "ercp", "efdp", "ehip", "ecp", "eacp")}
                r |= {"sp": A.sp(B), "esp": A.esp(B), "norm_squared": A.norm_squared(), "enorm": A.enorm(),
                      "involution": A.grade_involution().to_array(n), "conjugate": A.clifford_conjugate().to_array(n),
                      "even": A.even_part().to_array(n), "grade2": A.grade(2).to_array(n), "edual": A.edual(n).to_array(n),
                      "dual": run(lambda: A.dual(n).to_array(n)), "undual": run(lambda: A.undual(n).to_array(n)),
                      "inverse": run(lambda: A.inverse().to_array(n)), "power": (A * A * A).to_array(n)}
                return r
            add("algebra.products", {"metric": metric, "a": a, "b": b}, products)
            c = normal((n, n)) * 0.5
            c = c - c.T
            matrix, x = normal((n, n)), normal(size)

            def functions(c=c, u=u, v=v, matrix=matrix, x=x):
                B, X = ga.bivector(c), algebra.Multivector(ga, x)
                U, V = ga.vector(*u), ga.vector(*v)
                f = algebra.Outermorphism(ga, matrix)
                r = {"exp": B.exp().to_array(n), "sin": B.sin().to_array(n), "cosh": B.cosh().to_array(n),
                     "sandwich": algebra.Versor(U * V)(X).to_array(n),
                     "reflect": algebra.Reflector(U)(X).to_array(n), "project": algebra.BladeSubspace(U ^ V).project(X).to_array(n),
                     "outermorphism": f(X).to_array(n), "determinant": f.determinant(n), "compound": f.compound_matrix(2, n),
                     "left_matrix": U.left_product_matrix("gp", n), "right_matrix": U.right_product_matrix("lcp", n)}
                return r
            add("algebra.functions", {"metric": metric, "c": c, "u": u, "v": v, "matrix": matrix, "x": x}, functions)

    ga3, ga4 = algebra.GeometricAlgebra.euclidean(3), algebra.GeometricAlgebra.euclidean(4)
    for _ in range(trials):
        frame, target, x, angle = normal((4, 3)), normal((4, 3)), normal(4), float(rng.uniform(-3, 3))

        q, qt = np.linalg.qr(frame)[0], np.linalg.qr(target)[0]

        def frames(frame=frame, target=target, x=x, angle=angle, q=q, qt=qt):
            F, G = algebra.VectorFrame.from_matrix(ga4, frame), algebra.VectorFrame.from_matrix(ga4, target)
            gs, X = F.gram_schmidt(), ga4.vector(*x)
            rotors = algebra.VectorFrame.from_matrix(ga4, q).rotors_to(algebra.VectorFrame.from_matrix(ga4, qt))
            two = algebra.Rotor.from_two_vectors(ga4.vector(*q[:, 0]), ga4.vector(*q[:, 1]))
            return {"gram": F.gram_matrix(), "angles": F.euclidean_angles(), "reciprocal": F.reciprocal().to_matrix(4),
                    "curvatures": gs.curvatures(), "darboux": gs.darboux_bivector().to_skew_matrix(4),
                    "directions": np.column_stack([d.to_vector(4) for d in gs.directions()]),
                    "frame_image": rotors.to_matrix(4) @ q, "two_vectors": two.to_matrix(4),
                    "two_vectors_fixed": algebra.Rotor.from_two_vectors(ga4.vector(*q[:, 0]), ga4.vector(*q[:, 1]), ga4.vector(*q[:, 2])).to_matrix(4),
                    "givens": algebra.Rotor.givens(ga4, 0, 2, angle).to_matrix(4),
                    "scaling_rotor": algebra.ScalingRotor.from_vectors_pair(X, G.vectors[0]).to_matrix(4),
                    "normal": abs(maps.euclidean_unit_normal([ga4.vector(*c) for c in q.T]).to_vector(4))}
        add("algebra.frames", {"frame": frame, "target": target, "q": q, "qt": qt, "x": x, "angle": angle}, frames)
        c, d = normal((4, 4)), normal((4, 4))
        c, d = c - c.T, d - d.T

        def planes(c=c, d=d):
            B, D = ga4.bivector(c), ga4.bivector(d)
            sizes = sorted(p.angle if hasattr(p, "angle") else p[-1] for p in bivectors.invariant_planes(B))
            return {"sizes": sizes, "exp4": bivectors.exp_bivector_4d(B).to_array(4), "index": bivectors.clustering_index(B),
                    "from_bivector": convert.from_bivector(EuclideanQuadraticSpace.euclidean(4).bivector(c)).to_array(4)}
        add("algebra.bivectors", {"c": c, "d": d}, planes)
        pts, r2 = normal((4, 3)), float(rng.uniform(0.5, 2.0))

        def conformal(pts=pts, r2=r2):
            cs = algebra.ConformalSpace(3)
            s = cs.sphere(pts[0], r2)
            through = cs.to_ipns(cs.round_through(*pts))
            plane = cs.to_ipns(cs.flat_through(*pts[:3]))
            return {"point": cs.point(pts[0]).to_array(5), "sphere": s.to_array(5), "center": cs.center(s), "squared_radius": cs.squared_radius(s),
                    "through_center": cs.center(through), "through_radius": cs.squared_radius(through),
                    "plane_distance": abs(cs.distance_from_origin(plane)), "distance": cs.squared_distance(cs.point(pts[0]), cs.point(pts[1]))}
        add("algebra.conformal", {"pts": pts, "r2": r2}, conformal)

    # ---- named bases
    for n in (5, 6):
        x, vector = normal(1 << n) * (rng.random(1 << n) < 0.2), normal(n)

        def text(x=x, n=n):
            r = {}
            for name, s in (("cga", QuadraticSpaceBasisSpecs.cga(n)), ("orthogonal", QuadraticSpaceBasisSpecs.cga(n, orthogonal=True)), ("vga", QuadraticSpaceBasisSpecs.vga(n))):
                m = algebra.GeometricAlgebra.euclidean(n).multivector(np.round(x, 3))
                r[name] = {"text": s.to_text(m, 1e-12), "latex": s.to_latex(m, 1e-12)}
            return r
        add("specs.text", {"n": n, "x": np.round(x, 3)}, text)

    # ---- maps of R^n
    for n in (2, 3, 4, 6):
        for _ in range(trials):
            a, b, x, m, t = normal(n), normal(n), normal(n), normal((n, n)), float(rng.uniform(0, 1))
            q, _ = np.linalg.qr(m)
            f1, f2 = np.linalg.qr(normal((n, n - 1)))[0], np.linalg.qr(normal((n, n - 1)))[0]

            def directed(a=a, b=b, x=x, m=m, q=q, t=t, f1=f1, f2=f2):
                r = linalg.PlanarRotation.from_spanning_vectors(a, b)
                return {"angle": linalg.angle_between(a, b), "rotation": r.to_matrix(), "apply": r.with_angle(1.2).apply(x), "project": r.project(x),
                        "reflections": r.reflections().to_matrix(), "scaling": linalg.DirectionalScaling(a, 2.5).to_matrix(),
                        "scalings": linalg.MapSequence.scalings(m).to_matrix(), "symmetric": linalg.MapSequence.scalings(m + m.T).to_matrix(),
                        "angles": sorted(p.angle for p in linalg.OrthogonalMatrixDecomposition(q).planes),
                        "reflection_count": len(linalg.MapSequence.reflections(q)), "swaps": bool(linalg.MapSequence.orthogonal(q).swaps_handedness),
                        "frame": linalg.interpolate_orthonormal_frames(f1, f2, t)}
            add("linalg.maps", {"a": a, "b": b, "x": x, "m": m, "q": q, "t": t, "f1": f1, "f2": f2}, directed)

    # ---- quaternions and dual quaternions
    def dq(q):
        return [q.real.to_array(), q.dual.to_array()]
    for _ in range(2 * trials):
        a1, a2, v, t1, t2, p = (normal(3) for _ in range(6))
        h1, h2, t = float(rng.uniform(-6, 6)), float(rng.uniform(-3, 3)), float(rng.uniform(0, 1))

        def quaternion(a1=a1, a2=a2, v=v, h1=h1, h2=h2, t=t):
            q, r = linalg.Quaternion.from_axis_angle(a1, h1), linalg.Quaternion.from_axis_angle(a2, h2)
            angle, axis = q.angle_and_axis()
            return {"q": q.to_array(), "matrix": q.to_matrix(), "product": (q * r).to_array(), "inverse": (q * 1.7).inverse().to_array(), "rotate": q.rotate(v),
                    "angle": angle, "axis": axis, "vector": q.to_rotation_vector(), "from_vector": linalg.Quaternion.from_rotation_vector(v).to_array(),
                    "from_matrix": linalg.Quaternion.from_matrix(q.to_matrix()).to_array(), "between": linalg.Quaternion.between(a1, a2).to_array(),
                    "lerp": q.lerp(r, t).to_array(), "slerp": q.slerp(r, t).to_array(), "ypr": linalg.Quaternion.from_yaw_pitch_roll(h1, h2, t).to_array(),
                    "multivector": q.to_multivector(ga3).to_array(3),
                    "cga_rotation": CanonicalCGaGeometricSpace.create(3).euclidean_rotation_from_quaternion_3d(q).get_isometry_matrix()}
        add("linalg.quaternions", {"a1": a1, "a2": a2, "v": v, "h1": h1, "h2": h2, "t": t}, quaternion)

        def dual(a1=a1, a2=a2, v=v, t1=t1, t2=t2, p=p, h1=h1, h2=h2, t=t):
            m, k = linalg.DualQuaternion.motion(t1, linalg.Quaternion.from_axis_angle(a1, h1)), linalg.DualQuaternion.screw(a2, h2, 0.3, t2)
            s = m.screw_parameters()
            line, plane, point = linalg.DualQuaternion.line_through(p, v), linalg.DualQuaternion.plane(a1, h2), linalg.DualQuaternion.point(t2, 1.5)
            line2 = linalg.DualQuaternion.line_through(t1, t2)
            return {"motion": dq(m), "screw": dq(k), "matrix": m.to_matrix(), "log": dq(m.log()), "power": dq(m.power(t)), "sclerp": dq(m.sclerp(k, t)),
                    "lerp": dq(m.lerp(k, t)), "inverse": dq(m.inverse()), "point": m.transform_points(p), "from_matrix": dq(linalg.DualQuaternion.from_matrix(m.to_matrix())),
                    "parameters": [s.axis, [s.angle, s.pitch, s.distance], s.point], "line": dq(m.transform_line(line)), "plane": dq(m.transform_plane(plane)),
                    "weighted_point": dq(m.transform_point(point)), "reflect_point": dq(plane.reflect_point(point)), "reflect_line": dq(plane.reflect_line(line)),
                    "reflect_plane": dq(plane.reflect_plane(linalg.DualQuaternion.plane(a2, 0.4))),
                    "join": dq(quat.join_line_point(line, point)), "meet_planes": dq(quat.meet_planes(plane, linalg.DualQuaternion.plane(a2, 0.4))),
                    "meet": quat.meet_line_plane(line, plane).position(), "perpendicular": dq(quat.perpendicular_line(point, plane)),
                    "perpendicular_plane": dq(quat.perpendicular_plane(point, line)), "closest": quat.closest_point_to_origin(line).position(),
                    "distances": [quat.distance_point_line(point, line), quat.distance_point_plane(point, plane), quat.distance_line_line(line, line2), quat.distance_line_line(line, line)]}
        add("linalg.dual_quaternions", {"a1": a1, "a2": a2, "v": v, "t1": t1, "t2": t2, "p": p, "h1": h1, "h2": h2, "t": t}, dual)

    # ---- symmetry operators
    for n in (3, 4, 5):
        for _ in range(trials):
            a, z, d = normal((2 * n, 2 * n)), cnormal(n), normal((4, 4))
            named = {"cyclic": groups.cyclic_phase_shift(n), "cyclic_quarter": groups.cyclic_phase_shift_with_quarter_turn(n),
                     "cyclic_conjugation": groups.cyclic_phase_shift_with_quarter_turn_and_conjugation(n), "quarter": groups.quarter_turn(n),
                     "conjugation": groups.phasor_conjugation(n), "torus": groups.tops_torus(n), "rotations": groups.special_orthogonal(2 * n),
                     "dihedral": dihedral.dihedral_phase_shift(n), "dihedral_quarter": dihedral.dihedral_phase_shift_with_quarter_turn(n),
                     "twisted": groups.twisted_time_shift(n, 1), "lifted": groups.channel_and_time(groups.cyclic_channel_shift(n), 2)}

            def averages(a=a, d=d, named=named, n=n):
                r = {k: {"name": g.name, "average": g.average(a), "rho": operators.rho(a, g)} for k, g in named.items()}
                r["su2"] = dual_polarization.special_unitary().average(d)
                r["u2"] = dual_polarization.unitary().average(d)
                r["quaternion"] = dual_polarization.to_quaternion(d)
                r["nested"] = [getattr(operators.nested_residual(a, named["cyclic"], named["cyclic_quarter"]), k) for k in ("to_small", "to_large", "between")]
                r["blocks"] = dihedral.transfer_blocks(named["dihedral"].average(a), n, 2)
                c = passivity.certify_passivity(a, named["cyclic"])
                r["certificate"] = [c.margin, c.residual, c.frobenius_residual]
                r["rho_j"] = operators.rho_j(a, groups.quarter_turn_matrix(n))
                return r
            add("symmetry.groups", {"n": n, "a": a, "d": d}, averages)

            def phasors(z=z, n=n):
                p = polarization.polarization(z)
                return {"sequences": transforms.SequenceTransform(n).analyze(z), "clarke": transforms.ClarkeTransform(n).analyze(z),
                        "sparse": transforms.SparseSequenceRealization(n).analyze(z), "labels": [transforms.SequenceTransform.label(n, k).value for k in range(n)],
                        "plus": p.plus.phasor, "minus": p.minus.phasor, "axes": [p.semi_major, p.semi_minor], "energy": p.energy,
                        "semi_axes": list(time_frequency.semi_axes(z)), "point": p.plus.evaluate(0.7),
                        "circulant": operators.CirculantOperator(z).eigenvalues, "stability": passivity.BalancedStability(z).margin,
                        "abscissa": passivity.BalancedStability(z).spectral_abscissa(np.diag(z) * 0.1)}
            add("symmetry.phasors", {"n": n, "z": z}, phasors)
    for period, n in ((8, 3), (9, 4), (12, 2)):
        for _ in range(trials):
            x, kernel, z, ka, kb = normal((period, n)), normal((n, period)), cnormal(period, 1), cnormal(period), cnormal(period)
            window = np.abs(normal(4)) + 0.1
            t = float(rng.uniform(0, 1))

            def signals(x=x, kernel=kernel, z=z, ka=ka, kb=kb, window=window, t=t, period=period, n=n):
                fixed, adaptive = (symmetry.PolarizedHarmonicSpectrum.analyze(x, m) for m in polarization.PlaneMode)
                conv, frame = operators.ConvolutionOperator.from_circulant_kernel(kernel), operators.RotatingFrameOperator(2, ka, kb)
                h, structure = steered.SteeredConvolution(x[::-1]), transforms.DftCartanStructure(period)
                surface = passivity.symmetrize_surface(conv.transfer_surface() + 0.1j)
                stft = time_frequency.ChannelUniformAnalysis.stft(window, 2, period)
                return {"joint": transforms.joint_dft(x), "analytic_map": transforms.analytic_map(x), "phasor": transforms.phasor(x, 1), "analytic": time_frequency.analytic_signal(x),
                        "hilbert": operators.hilbert(x), "hilbert_matrix": operators.hilbert_matrix(period), "convolution": conv.apply(x), "surface": conv.transfer_surface(),
                        "frame": frame.apply(z), "frame_matrix": frame.to_real_matrix(), "frame_margin": frame.min_augmented_hermitian_eigenvalue(), "pair_rho": frame.pair_rho(3),
                        "steered": h.apply(x), "linear_part": h.linear_part(x), "nonlinear_part": h.nonlinear_part(x), "wiener": h.wiener_kernel(),
                        "sizes": [c.size for c in fixed.components], "harmonics": [c.harmonic for c in fixed.components], "adaptive": [c.size for c in adaptive.components],
                        "energy": fixed.energy, "surface_operator": passivity.operator_from_surface(surface), "fractional": structure.fractional_power(t),
                        "multiplicities": list(structure.multiplicities), "logarithm": structure.logarithm, "stft": stft.apply(x),
                        "bounds": list(time_frequency.circular_stft_frame_bounds(window, 2, period)),
                        "components": time_frequency.instantaneous_symmetrical_components(time_frequency.analytic_signal(x))}
            add("symmetry.signals", {"x": x, "kernel": kernel, "z": z[:, 0], "ka": ka, "kb": kb, "window": window, "t": t}, signals)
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
    cases.extend(operator_cases(rng, args.trials))
    doc = {"nugapy_version": nuga.__version__, "numpy": np.__version__, "seed": args.seed, "cases": cases}
    with open(args.out, "w") as fh:
        json.dump(doc, fh, allow_nan=False)
    errors = sum(1 for c in cases if "error" in c["out"])
    print(f"wrote {len(cases)} cases ({errors} expected errors) to {args.out}")


if __name__ == "__main__":
    main()
