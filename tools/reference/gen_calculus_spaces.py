"""Reference results of the calculus of vectors, bivectors, blades and similitudes.

Blades, similitudes and their rates are written as multivectors and matrices, which do not depend on the stored bases.
"""
import numpy as np
from common_new import write
from nuga import CanonicalQuadraticSpace, EuclideanQuadraticSpace, SylvesterQuadraticSpace, WittQuadraticSpace
from nuga.algebra import from_subspace
from nuga.calculus import ScalarJet
from nuga.calculus import spaces as C

rng = np.random.default_rng(11)
P = 2  # directions


def plain(x):
    if isinstance(x, ScalarJet):
        return x.coefficients
    if isinstance(x, C.VectorTangent):
        return [x.value, x.rates]
    if isinstance(x, C.BivectorTangent):
        return [x.value.coefficients_matrix, x.rates]
    if isinstance(x, C.SubspaceTangent):
        n = x.space.dimensions
        return [x.value.subspace_dimensions, from_subspace(x.value).to_array(n), [x.derivative(k + 1).to_multivector().to_array(n) for k in range(x.count)]]
    if isinstance(x, C.SimilitudeTangent):
        return [x.value.get_similarity_matrix(), [x.derivative(k + 1).similarity_matrix_rate() for k in range(x.count)]]
    if isinstance(x, C.QuadraticSubspaceRate):
        return x.to_multivector().to_array(x.subspace.space_dimensions)
    if isinstance(x, C.QuadraticSimilitudeRate):
        return x.similarity_matrix_rate()
    if hasattr(x, "coefficients_matrix"):
        return x.coefficients_matrix
    if hasattr(x, "basis_matrix"):
        return [x.subspace_dimensions, from_subspace(x).to_array(x.space_dimensions)]
    if hasattr(x, "get_similarity_matrix"):
        return x.get_similarity_matrix()
    if isinstance(x, (list, tuple)):
        return [plain(v) for v in x]
    return x


def run(table):
    out = {}
    for name, f in table.items():
        try:
            out[name] = plain(f())
        except (ValueError, RuntimeError, ArithmeticError, NotImplementedError):
            out[name] = "error"
    return out


def unsigned(x):
    """A blade whose orientation is not defined, with the sign for which its first large coordinate is positive."""
    c = from_subspace(x.value).to_array(x.space.dimensions)
    first = c[np.argmax(np.abs(c) > 0.1 * np.max(np.abs(c)))]
    return x if first > 0 else -x


g = rng.normal(size=(4, 4))
spd = g @ g.T + np.eye(4)
o = np.linalg.qr(rng.normal(size=(4, 4)))[0]
SPACES = {
    "euclidean": ({"kind": "euclidean", "n": 4}, EuclideanQuadraticSpace.euclidean(4)),
    "minkowski": ({"kind": "signature", "signature": [3, 1, 0]}, CanonicalQuadraticSpace.from_signature(3, 1, 0)),
    "projective": ({"kind": "signature", "signature": [3, 0, 1]}, CanonicalQuadraticSpace.from_signature(3, 0, 1)),
    "witt": ({"kind": "witt", "signature": [3, 1]}, WittQuadraticSpace.witt(3, 1)),
    "definite": ({"kind": "metric", "metric": spd}, SylvesterQuadraticSpace.sylvester(spd)),
    "indefinite": ({"kind": "metric", "metric": o @ np.diag([2.0, 1, 0.5, -1.5]) @ o.T}, None),
}
SPACES["indefinite"] = (SPACES["indefinite"][0], SylvesterQuadraticSpace.sylvester(SPACES["indefinite"][0]["metric"]))

cases = []
for name, (description, space) in SPACES.items():
    n = 4
    definite = name in ("euclidean", "definite")
    v = rng.normal(size=(8, n)); dv = rng.normal(size=(8, P, n))
    c = rng.normal(size=(2, n, n)) * 0.3; c = c - c.transpose(0, 2, 1); dc = rng.normal(size=(2, P, n, n)); dc = dc - dc.transpose(0, 1, 3, 2)
    s = [1.3, 0.4, -0.2]; w = [0.8, 0.5, 0.3]
    a = rng.normal(size=(n, n))
    near = v[:2] + 0.3 * rng.normal(size=(2, n))
    inp = {"space": description, "v": v, "dv": dv, "c": c, "dc": dc, "s": s, "w": w, "a": a, "near": near}
    x = [C.VectorTangent(space, v[i], dv[i]) for i in range(8)]
    b = [C.BivectorTangent(space.bivector(c[i]), dc[i]) for i in range(2)]
    js, jw = ScalarJet.from_rates(s[0], s[1:]), ScalarJet.from_rates(w[0], w[1:])
    A = C.SubspaceTangent.from_vectors(x[0:2], jw)
    B = C.SubspaceTangent.from_vectors(x[2:4], js)
    T = C.SubspaceTangent.from_vectors(x[4:7], 1.5)
    N = C.SubspaceTangent.from_vectors([C.VectorTangent(space, near[i], dv[i + 2]) for i in range(2)], jw)
    L = x[7].to_subspace()
    H = C.SimilitudeTangent.from_normals(x[0:2], js)
    E = b[0].exp()
    S = E.with_scaling_factor(js)
    table = {
        "x_plus": lambda: x[0] + x[1], "x_minus": lambda: x[0] - v[1], "x_times": lambda: x[0] * js, "x_divide": lambda: x[0] / js,
        "x_inner": lambda: x[0].inner_product(x[1]), "x_norm": lambda: x[0].norm(), "x_dot": lambda: x[0].dot(x[1]),
        "x_wedge": lambda: x[0].outer_product(x[1]), "x_map": lambda: a @ x[0],
        "b_plus": lambda: b[0] + b[1], "b_minus": lambda: b[0] - b[1], "b_times": lambda: b[0] * js, "b_map": lambda: b[0].map_using(a),
        "b_commutator": lambda: b[0].commutator(b[1]), "b_inner": lambda: b[0].inner_product(b[1]), "b_magnitude": lambda: b[0].magnitude(),
        "b_apply": lambda: b[0].apply_matrix(x[0]), "b_left": lambda: b[0].left_contraction_with_vector(x[0]), "b_exp": lambda: E, "b_cayley": lambda: b[0].cayley(),
        "a": lambda: A, "a_times": lambda: A * js, "a_divide": lambda: A / js, "a_weight": lambda: A.with_weight(js), "a_reverse": lambda: A.ga_reverse(),
        "t_involution": lambda: T.ga_grade_involution(), "t_conjugate": lambda: T.ga_clifford_conjugate(), "a_inverse": lambda: A.ga_inverse(),
        "a_inner": lambda: A.inner_product(B), "a_magnitude": lambda: A.magnitude(), "a_unit": lambda: A.divide_by_magnitude(), "a_squared": lambda: A.squared(),
        "l_vector": lambda: L.to_vector(), "a_bivector": lambda: A.to_bivector(), "a_op_l": lambda: A.ga_op(L), "a_op_x": lambda: A.ga_op(x[5]),
        "a_op_b": lambda: A ^ B, "a_op_t": lambda: A ^ T, "l_lc_t": lambda: L.left_contraction(T), "a_lc_t": lambda: A.left_contraction(T), "a_lc_b": lambda: A.left_contraction(B),
        "t_lc_a": lambda: T.left_contraction(A), "t_rc_a": lambda: T.right_contraction(A), "t_rc_l": lambda: T.right_contraction(L), "a_fdp_t": lambda: A.symmetric_inner_product(T),
        "x_lc_t": lambda: T.vector_left_contraction(x[0]), "t_rc_x": lambda: T.vector_right_contraction(x[0]),
        "a_undual": lambda: A.ga_undual(), "a_dual": lambda: A.ga_dual(), "a_hodge": lambda: A.hodge_dual(), "a_unhodge": lambda: A.hodge_undual(), "a_complement": lambda: A.complement(js),
        "a_map": lambda: A.map_using(a), "project": lambda: A.project_vector(x[4]), "reject": lambda: A.reject_vector(x[4]), "reflect": lambda: A.reflect_vector(x[4]),
        "project_l": lambda: T.project_subspace(A), "reject_l": lambda: L.reject_subspace(A), "reflect_a": lambda: B.reflect_subspace(A),
        "reflect_oi": lambda: T.opns_reflect_in_ipns_subspace(A), "reflect_io": lambda: T.ipns_reflect_in_opns_subspace(A), "reflect_ii": lambda: T.ipns_reflect_in_ipns_subspace(L),
        "mirror": lambda: A.reflect_in_hyper_plane(x[5]), "flatten": lambda: A.project_on_hyper_plane(x[5]),
        "l_plus": lambda: L + x[3].to_subspace(), "t_minus": lambda: T - C.SubspaceTangent.from_vectors(x[1:4], jw), "a_plus_own": lambda: A + A * js,
        "a_plus_b": lambda: A + N,
        "join": lambda: unsigned(A.join(L)), "meet": lambda: unsigned(T.meet(C.SubspaceTangent.from_vectors(x[1:4], 1.0))), "join_fails": lambda: A.join(C.constant(A.value, A)),
        "angles": lambda: A.get_principal_angles(N), "distance": lambda: A.get_geodesic_distance(N), "slerp": lambda: A.slerp(N, ScalarJet.from_rates(0.3, [0.2, -1.0])),
        "mean": lambda: A.get_karcher_mean([A, N], 200),
        "s": lambda: S, "h": lambda: H, "s_compose": lambda: S.compose(H), "s_inverse": lambda: S.get_inverse(), "s_conjugate": lambda: S.map_similitude(H),
        "s_log": lambda: S.get_logarithm_bivector(), "s_vector": lambda: S.map_vector(x[2]), "s_blade": lambda: H.map_subspace(A), "s_bivector": lambda: S.map_bivector(b[1]),
        "s_factor": lambda: S.scaling_factor,
        "tangent": lambda: C.tangent_bivector(A, b[1]), "log": lambda: C.geodesic_logarithm(A, N), "exp": lambda: C.geodesic_exponential(A, b[1]),
        "transport": lambda: C.parallel_transport(A, b[0], b[1]), "curvature": lambda: C.sectional_curvature(A, b[0], b[1]),
        "curvature_plain": lambda: C.sectional_curvature(A.value, b[0].value, b[1].value), "log_plain": lambda: C.geodesic_logarithm(A.value, N.value),
        "exp_adjoint": lambda: C.exponential_adjoint(b[0].value, a), "log_adjoint": lambda: C.logarithm_adjoint(E.value, a),
        "exp_condition": lambda: C.exponential_condition(b[0].value), "log_condition": lambda: C.logarithm_condition(E.value),
    }
    if name == "euclidean":
        table["planes"] = lambda: [p.weight * p.weight.value for p in sorted(b[0].get_invariant_subspaces(), key=lambda p: -abs(p.weight.value))]
    out = run(table)

    # operators
    x0 = v[0]; bv = space.bivector(c[0]); blade = A.value; sim = S.value
    ra = A.derivative(1); rs = S.derivative(1); rb = space.bivector(dc[0][0])
    fx = lambda x: x * x.norm_squared() + C.constant(b[1].value.apply_matrix(v[1]), x) * x.dot(v[2])
    fb = lambda q: q.commutator(C.constant(b[1].value, q)) * q.norm_squared()
    phi = lambda t: t.inner_product(B.value) + t.magnitude_squared()
    psi = lambda t: t.map_vector(v[1]).dot(v[2])
    two = lambda t, y: t.map_vector(y).dot(v[2])
    out |= run({
        "d_x": lambda: C.differential(fx, x0, dv[0][0], space=space), "d_a": lambda: C.differential(phi, blade, ra), "d_s": lambda: C.differential(psi, sim, rs),
        "d_two": lambda: C.differential(two, (sim, x0), (rs, dv[0][0]), space=space),
        "jac_x": lambda: C.jacobian(fx, x0, space=space), "jac_b": lambda: C.jacobian(fb, bv), "jac_s": lambda: C.jacobian(lambda t: t.map_vector(v[1]), sim),
        "grad_x": lambda: C.gradient(lambda x: fx(x).dot(v[3]), x0, space=space), "grad_b": lambda: C.gradient(lambda q: q.apply_matrix(v[1]).dot(v[2]), bv),
        "grad_be": lambda: C.gradient(lambda q: q.apply_matrix(v[1]).dot(v[2]), bv, pairing="euclidean"),
        "grad_a": lambda: C.gradient(phi, blade), "grad_s": lambda: C.gradient(psi, sim), "grad_two": lambda: list(C.gradient(two, (sim, x0), space=space)),
        "div": lambda: C.divergence(fx, x0, space=space), "curl": lambda: C.curl(fx, x0, space=space),
        "second_x": lambda: C.second_differential(fx, x0, dv[0][0], dv[0][1], space=space).value, "second_b": lambda: C.second_differential(lambda q: q.exp().map_vector(v[1]), bv, rb).value,
        "second_a": lambda: C.second_differential(phi, blade, ra).value, "second_s": lambda: C.second_differential(psi, sim, rs).value,
        "fd_a": lambda: C.finite_difference(lambda t: t.map_using(a), blade, ra).value, "fd_s": lambda: C.finite_difference(lambda t: t.compose(H.value), sim, rs).value,
        "fd_x": lambda: C.finite_difference(lambda y: a @ y * float(y @ y), x0, dv[0][0]).value,
    })
    cases.append({"name": name, "in": inp, "out": out})
write("calculus_spaces", cases)
import collections
print({c["name"]: [k for k, v in c["out"].items() if isinstance(v, str)] for c in cases})
