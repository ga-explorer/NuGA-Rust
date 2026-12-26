"""Reference results of the calculus of multivectors and surfaces."""
import numpy as np
from common_new import write
from nuga.algebra import GeometricAlgebra, Multivector
from nuga.calculus import *
from nuga.calculus import scalar_jet as S

rng = np.random.default_rng(5)
cases = []


def case(name, inputs, outputs):
    cases.append({"name": name, "in": inputs, "out": outputs})


# numbers with derivatives: all functions at one point, with the coefficients of three truncations
for x, y in ((0.37, 0.81), (0.62, 1.7)):
    out = {}
    for label, a, b in (("taylor", ScalarJet(Truncation.taylor(4), [x, 0.3, -0.2, 0.5, 0.1]), ScalarJet(Truncation.taylor(4), [y, -0.4, 0.7, 0.2, -0.3])),
                        ("directions", ScalarJet.from_rates(x, [0.5, -1.0]), ScalarJet.from_rates(y, [2.0, 0.25])),
                        ("multilinear", ScalarJet(Truncation.multilinear(3), [x, 1, .5, -.2, .3, 0, .1, .7]), ScalarJet(Truncation.multilinear(3), [y, .2, 1, .4, -.6, .3, 0, .2]))):
        r = [a + b, a - 2.0, 3.0 - a, a * b, a / b, 2.0 / b, a ** 3, a ** -2, a ** 0.7, a ** b, S.exp(a), S.log(a), S.sqrt(a), S.sin(a), S.cos(a), S.tan(a),
             S.sinh(a), S.cosh(a), S.tanh(a), S.arcsin(a), S.arccos(a), S.arctan(a), S.arcsinh(a), S.arccosh(b + 1.0), S.arctanh(a), S.arctan2(a, b), abs(-a)]
        out[label] = [q.coefficients for q in r]
    case("scalar_jet", {"x": x, "y": y}, out)

g = rng.normal(size=(3, 3)); g = g @ g.T + np.eye(3)
metrics = {"euclidean": np.eye(3), "minkowski": np.diag([1.0, 1, 1, -1]), "general": g, "null": np.diag([1.0, 1, 0])}
for metric_name, metric in metrics.items():
    ga = GeometricAlgebra.from_metric(metric)
    n = len(metric)
    X, A, B, C = (ga.multivector(0.6 * rng.normal(size=1 << n)) for _ in range(4))
    v, a, b = (ga.vector(rng.normal(size=n)) for _ in range(3))
    inp = {"metric": metric, "X": X.to_array(n), "A": A.to_array(n), "B": B.to_array(n), "C": C.to_array(n), "v": v.to_array(n), "a": a.to_array(n), "b": b.to_array(n)}
    E = lambda m: m.to_array(n) if isinstance(m, Multivector) else m
    f = lambda x: x * C * x.reverse() + x.exp() * 0.5
    h = lambda x: x * x * C + x.op(C).lcp(x) * 2.0
    q = lambda x: (x * x).scalar_part + x[(0,)] * x[(0, 1)]
    k = lambda x: x.sp(x) * x + x.op(C)
    out = {"diff_f": E(differential(f, X, A)), "diff_h": E(differential(h, X, A)), "diff_q": differential(q, X, A),
           "higher": E(higher_differential(f, X, A, 3)), "mixed": E(mixed_differential(h, X, [A, B, C])), "second": E(second_differential(f, X, A, B)),
           "inverse": E(differential(lambda x: x.inverse(), X, A)), "sin": E(differential(lambda x: x.sin(), X, A)),
           "cosh": E(second_differential(lambda x: x.cosh(), X, A, B)), "power": E(differential(lambda x: x ** 4, X, A)),
           "enorm": differential(lambda x: x.enorm(), X, A), "dual": E(differential(lambda x: x.edual() * x, X, A)),
           "jacobian": jacobian(h, X, grades=[1, 2]).matrix, "jacobian_part": jacobian(k, v, grades=1, output_grades=2).matrix,
           "outermorphism": E(differential(lambda x: outermorphism([v.op(ga.scalar(1.0)) + x.grade(1), a, *([b] * (n - 2))], C), A, B)),
           "derivative_e": E(derivative(h, X, pairing="euclidean")), "simplicial_e": E(simplicial_derivative(lambda p, r: p.op(r) * C, [a, b], pairing="euclidean")),
           }
    for fn in ("gp", "op", "lcp", "rcp", "fdp", "hip", "cp", "acp", "egp", "elcp", "ercp", "efdp", "ehip", "ecp", "eacp"):
        out["p_" + fn] = E(differential(lambda x: getattr(x, fn)(x.reverse() * C), X, A))
    if metric_name != "null":
        out |= {"derivative": E(derivative(h, X)), "derivative_1": E(derivative(h, X, 1)), "derivative_right": E(derivative(h, X, [0, 2], side="right")),
                "within": E(derivative(h, X, 1, within=a.op(b))), "vector_derivative": E(vector_derivative(k, v)), "gradient": E(gradient(q, v)),
                "divergence": E(divergence(k, v)), "curl": E(curl(k, v)), "laplacian": E(laplacian(k, v)), "laplacian_q": laplacian(q, v),
                "adjoint": E(adjoint(h, X, B)), "adjoint_q": E(adjoint(q, X, B)), "simplicial": E(simplicial_derivative(lambda p, r: p.op(r) * C, [a, b])),
                "versor_map": E(differential(lambda x: versor_map((x.exp()), C), a.op(b), v.op(a)) ), "norm": differential(lambda x: x.norm(), v, a)}
    case("operators", inp, out)

# surfaces
def point_results(p, e, field, coordinate_field):
    ga, n = p.algebra, p.algebra.dimension
    E = lambda m: m.to_array(n) if isinstance(m, Multivector) else m
    # results that do not depend on the basis of the tangent space
    a, b, c = (p.project(ga.vector(w)) for w in e)
    scalar = lambda x: x[(0,)] * x[(1,)] + S.sin(x[(n - 1,)])
    out = {"a": E(a), "blade": E(p.tangent_blade), "second_form": E(p.second_fundamental_form(a, b)), "shape_bivector": E(p.shape_bivector(a)),
           "mean_vector": E(p.mean_curvature_vector), "curvature_bivector": E(p.curvature_bivector(a, b)), "sectional": p.sectional_curvature(a, b),
           "ricci": p.ricci_curvature(a, b), "scalar": p.scalar_curvature(), "directional": E(p.directional_derivative(field, a)),
           "covariant": E(p.directional_derivative(field, a, covariant=True)), "vector_derivative": E(p.vector_derivative(field)),
           "gradient": E(p.gradient(scalar)), "divergence": E(p.divergence(field)), "curl": E(p.curl(field)), "laplacian_scalar": p.laplacian(scalar),
           "laplacian_vector": E(p.laplacian(lambda x: p_field(x, p)))}
    if p.dimension == n - 1:
        out |= {"normal": E(p.normal), "shape_operator": E(p.shape_operator(a)), "mean": p.mean_curvature()}
        if np.linalg.eigvalsh(p.gram_matrix)[0] > 0:
            out["principal"] = p.principal_curvatures().values
    if coordinate_field is not None:
        out |= {"gram": p.gram_matrix, "reciprocal": [E(r) for r in p.reciprocal_vectors], "c_laplacian": p.laplacian(coordinate_field, of_coordinates=True),
                "c_gradient": E(p.gradient(coordinate_field, of_coordinates=True))}
    return out


def p_field(x, p):
    return x * 2.0 + x.scalar_product(x) * x


e3 = GeometricAlgebra.from_metric(np.eye(3)); u = [e3.vector(r) for r in np.eye(3)]
e4 = GeometricAlgebra.from_metric(np.diag([1.0, 1, 1, -1])); w = [e4.vector(r) for r in np.eye(4)]
field = lambda ga: (lambda x: x * x[(1,)] + x.op(ga.vector([1.0, 2.0, 0.5, 0.3][: ga.dimension])) + x[(0,)] ** 2)
torus = VectorManifold.from_parametrization(lambda s, t: (2 + 0.5 * S.cos(t)) * (S.cos(s) * u[0] + S.sin(s) * u[1]) + 0.5 * S.sin(t) * u[2], 2)
ellipsoid = VectorManifold.from_equations(lambda x: x[(0,)] ** 2 + 2.0 * x[(1,)] ** 2 + 0.5 * x[(2,)] ** 2)
hyper = VectorManifold.from_equations(lambda x: x.sp(x))
pair = VectorManifold.from_equations(lambda x: (x.sp(x), x[(0,)] * x[(1,)] + x[(2,)]))
surface4 = VectorManifold.from_parametrization(lambda s, t: S.cosh(t) * w[0] + s * t * w[1] + S.sin(s) * w[2] + 0.3 * s * s * w[3], 2)
direction = rng.normal(size=(3, 4))
for name, s, at in (("torus", torus, [0.3, 1.0]), ("ellipsoid", ellipsoid, [0.7, -0.4, 1.1]), ("hyper", hyper, [0.3, 0.5, -0.2, 1.4]), ("pair", pair, [0.7, 1.2, 0.4, 0.3]),
                    ("surface4", surface4, [0.4, 0.6])):
    ga = e3 if name in ("torus", "ellipsoid") else e4
    p = s.at(*at) if name in ("torus", "surface4") else s.at(ga.vector(at))
    d = direction[:, : ga.dimension]
    cf = (lambda s, t: S.sin(s) * t + s * s) if name in ("torus", "surface4") else None
    case("surface_" + name, {"at": at, "directions": d}, point_results(p, d, field(ga), cf))
write("calculus", cases)
