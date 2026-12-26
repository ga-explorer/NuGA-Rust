"""Reference results of the state spaces and the Kalman filter for versors, subspaces, products and nonlinear functions."""
import numpy as np

from common_new import write
from gen_geometry_calculus import plain
from nuga import EuclideanQuadraticSpace, SylvesterQuadraticSpace
from nuga.calculus.scalar_jet import arctan2
from nuga.calculus import spaces as C
from nuga.estimation import TransformationFit
from nuga.filtering import (Covariance, Gaussian, KalmanFilter, MotorStates, ProductStates, StateMeasurement, SubspaceMotionStates,
                            SubspaceStates, VectorStates, VersorStates)
from nuga.geometry import CanonicalCGaGeometricSpace, PGaGeometricSpace, WittCGaGeometricSpace

rng = np.random.default_rng(31)
cases = []


def tried(f):
    try:
        return f()
    except (ValueError, RuntimeError, ArithmeticError):
        return "error"


def root(n, size):
    a = rng.normal(size=(n, n)) * size
    return a @ a.T + 0.1 * size ** 2 * np.eye(n)


def gaussian(g):
    return [plain(g.mean), g.covariance.matrix]


def result(r):
    return [r.innovation, r.normalized_innovation_squared, r.log_likelihood, r.is_accepted, r.is_converged]


# ---- versors
kinds = {"pga": PGaGeometricSpace, "cga": CanonicalCGaGeometricSpace, "witt": WittCGaGeometricSpace}
for model, n, group, side in [("euclidean", 4, "all", "body"), ("pga", 2, "rigid", "world"), ("pga", 3, "rigid", "body"), ("pga", 3, "rotation", "body"),
                              ("pga", 3, "translation", "world"), ("cga", 3, "similarity", "body"), ("witt", 3, "rigid", "world")]:
    if model == "euclidean":
        s = VersorStates(EuclideanQuadraticSpace.euclidean(n), side=side)
        one = s.exp(np.zeros(s.dimension))
    else:
        g = kinds[model].create(n)
        s = MotorStates(g, group, side)
        one = g.translation(np.zeros(n))
    k = s.dimension
    x0, d, d2 = rng.normal(size=k) * 0.6, rng.normal(size=k) * 0.4, rng.normal(size=k) * 0.3
    p, p2, rates = root(k, 0.2), root(k, 0.1), rng.normal(size=(k, 2))
    x = s.move(one, x0)
    y = s.move(x, d)
    a, b = Gaussian(s, x, p), Gaussian(s, s.move(x, d2), p2)
    out = {
        "x": plain(x), "y": plain(y), "difference": s.difference(x, y), "adjoint": s.adjoint(x), "commutator": s.commutator_matrix(d),
        "move_derivative": s.move_derivative(x, d), "start_derivative": s.start_derivative(x, d), "with_rates": plain(s.with_rates(x, rates)),
        "read_rates": s.read_rates(s.with_rates(x, rates))[1], "other_side": gaussian(a.with_side("world" if side == "body" else "body")),
        "compose": gaussian(a.compose(b)), "inverse": gaussian(a.inverse()), "fuse": gaussian(a.fuse(b)), "log_density": a.log_density(y),
        "moved": gaussian(a.moved(d)),
    }
    data = {"kind": "versors", "model": model, "n": n, "group": group, "side": side, "x0": x0, "d": d, "d2": d2, "p": p, "p2": p2, "rates": rates}
    if model != "euclidean":
        v = rng.normal(size=(4, n))
        noise = root(n, 0.05)
        q = root(k, 0.03)

        def image(z, point):
            if model == "pga":
                return g.decode_point(z.map_subspace(g.point(point)))
            return g.decode_ipns_hyper_sphere_center_and_squared_radius(z.map_subspace(g.point(point)))[0]

        truth = s.move(x, 0.5 * d)
        z = np.array([np.asarray(image(truth, u)) for u in v]) + 0.05 * rng.normal(size=(4, n))
        z[1, 0] = np.nan
        body = np.array([np.asarray(image(truth.get_inverse(), u)) for u in v]) + 0.05 * rng.normal(size=(4, n))

        def landmark(i):
            return StateMeasurement.vector(lambda t: image(t, v[i]), z[i], noise, "world" if group != "similarity" else None)

        def seen(i):
            return StateMeasurement.vector(lambda t: image(t.get_inverse(), v[i]), body[i], noise, "body" if group != "similarity" else None)

        def run(mode):
            f = KalmanFilter(a, mode)
            r = [result(f.update(seen(0))), result(f.update(landmark(1)))]
            f.predict(lambda t: t.compose(s.exp(d2)), q)
            r.append(result(f.update(landmark(2), gate=0.999999)))
            return f, [r, gaussian(f.estimate), f.log_likelihood]

        for mode in ["iterated", "single step", "invariant", "unscented"] + (["quadrature"] if k <= 3 else []):
            out[mode.replace(" ", "_")] = tried(lambda: run(mode)[1])
        f = run("iterated")[0]
        out["smooth"] = [gaussian(e) for e in f.smooth()]
        out["backward"] = [gaussian(e) for e in f.smooth(0)]
        f = KalmanFilter(a)
        f.predict(lambda t: t.compose(s.exp(d2)), q, unscented=True)
        f.update(landmark(0))
        out["unscented_step"] = [gaussian(e) for e in f.smooth()]
        f = KalmanFilter(Gaussian(s, x, Covariance.unknown_in(k)))  # nothing known before
        if n == 3 and group == "rigid" or group == "translation":
            for i in (0, 2, 3):  # exact positions, because the filter does not converge for landmarks that contradict each other
                f.update(StateMeasurement.vector(lambda t: image(t, v[i]), np.asarray(image(truth, v[i])), noise))
            out["unknown_start"] = gaussian(f.estimate)
        out["exact"] = tried(lambda: gaussian((lambda f: (f.update(StateMeasurement.vector(lambda t: image(t, v[0]), np.asarray(image(s.move(x, 0.1 * d), v[0])), 0.0)),
                                                      f.estimate)[1])(KalmanFilter(a))))
        if group != "all":
            fit = TransformationFit(g, group, prior=a.with_side("body"))
            r = fit.points(v[[0, 2, 3]], z[[0, 2, 3]], [30.0, 30.0, 30.0])
            out["prior_fit"] = [plain(r.transformation), r.residuals]
            c = s.change_of(np.arange(1.0, n + 1) if group != "rotation" else None, None if group == "translation" else np.eye(n, k=-1) - np.eye(n, k=1),
                            0.3 if group == "similarity" else 0.0)
            w = s.velocity_of(d)
            out["change_of"], out["velocity_of"] = c, [w.linear, w.angular, w.scale]
            out["covariance_of"] = s.covariance_of(0.5, 0.2 if group != "translation" else 0.0, 0.1).matrix
        data |= {"v": v, "z": np.where(np.isnan(z), 0.0, z), "missing": [[1, 0]], "body": body, "noise": noise, "q": q}
    cases.append({"name": f"{model}{n}_{group}_{side}", "in": data, "out": out})

# ---- subspaces, where the coordinates belong to bases that each library chooses, so the results are blades, bivectors and invariants
for metric, n, k in [("euclidean", 3, 1), ("euclidean", 4, 2), ("euclidean", 5, 2), ("sylvester", 3, 2), ("sylvester", 4, 2)]:
    if metric == "euclidean":
        e, m = EuclideanQuadraticSpace.euclidean(n), np.eye(n)
    else:
        a = rng.normal(size=(n, n)) * 0.3 + np.eye(n)
        m = a @ a.T
        e = SylvesterQuadraticSpace.sylvester(m)
    s = SubspaceStates(e, k)
    v, w = rng.normal(size=(k, n)), rng.normal(size=(3, n, n)) * 0.2
    v2 = v + 0.25 * rng.normal(size=(k, n))
    w = w - np.swapaxes(w, 1, 2)
    x = e.subspace(v.T, 1.0)
    y = s.aligned(e.subspace(v2.T, 1.0), x)
    b = [e.bivector(u) for u in w]
    way = s.coordinates(x, b[0])

    def spread(g):
        return [plain(g.mean), np.linalg.eigvalsh(g.covariance.matrix)]

    f = KalmanFilter(Gaussian(s, x, 0.04))
    r = [result(f.update(StateMeasurement(lambda t: t, Gaussian(s, y, 0.02))))[1:]]
    turn = b[1].exp()
    f.predict(lambda t: C.SimilitudeTangent(turn, np.zeros(t.count), np.zeros((t.count, n, n))).map_subspace(t), 0.01)
    u = rng.normal(size=n)
    number = float(np.asarray(turn.map_subspace(y).project_vector(u)) @ m @ u) + 0.05
    r.append(result(f.update(StateMeasurement.vector(lambda t: t.project_vector(u).inner_product(u) if isinstance(t, C.SubspaceTangent) else
                                                     float(np.asarray(t.project_vector(u)) @ m @ u), [number], 0.01)))[1:])
    smooth = [spread(g) for g in f.smooth()]
    ms = SubspaceMotionStates(e, k)
    start = ms.check((x, b[1]))
    h = KalmanFilter(Gaussian(ms, start, 0.05))

    def glide(t):
        blade, velocity = t
        return C.geodesic_exponential(blade, velocity * 0.5), C.parallel_transport(blade, velocity * 0.5, velocity)

    target = s.move(x, s.coordinates(x, b[1]) * 0.5)
    y2 = s.aligned(y, target)
    h.predict(glide, 0.01)
    r2 = [result(h.update(StateMeasurement(lambda t: s.aligned(t[0], target), Gaussian(s, y2, 0.02))))[1:]]
    end = h.smooth()
    cases.append({"name": f"subspaces_{metric}{n}{k}", "in": {"kind": "subspaces", "metric": m, "is_euclidean": metric == "euclidean", "n": n, "k": k,
                  "v": v, "v2": v2, "w": w, "u": u, "number": number}, "out": {
        "move": plain(s.move(x, way)), "transported": spread(Gaussian(s, x, 0.04).moved(way)), "distance": Gaussian(s, x, 0.04).distance(y),
        "steps": r, "estimate": spread(f.estimate), "smooth": smooth, "motion_steps": r2,
        "motion": [[plain(g.mean[0]), np.asarray(g.mean[1].coefficients_matrix), np.linalg.eigvalsh(g.covariance.matrix)] for g in end],
    }})

# ---- numbers and products of states
states = ProductStates(MotorStates(PGaGeometricSpace.create(2), "rigid"), VectorStates(2))
g = states.parts[0].geometry
x0, p, z = rng.normal(size=3) * 0.5, root(5, 0.2), rng.normal(size=(3, 2))
bias = np.array([0.1, -0.2])
start = Gaussian(states, (states.parts[0].move(g.translation(np.zeros(2)), x0), bias), p)
f = KalmanFilter(start)
marks = rng.normal(size=(3, 2))


def shifted(i):
    return lambda t: g.decode_point(t[0].map_subspace(g.point(marks[i]))) + t[1]


r = [result(f.update(StateMeasurement.vector(shifted(i), z[i], 0.05))) for i in range(3)]
f.predict(lambda t: t, 0.02)
r.append(result(f.update(StateMeasurement.vector(shifted(0), z[1], 0.05))))
polar_start, polar_p = np.array([2.0, 1.0, 0.3]), root(3, 0.3)


def polar(t):
    if isinstance(t, C.VectorTangent):
        a, b, _ = t
        return [(a * a + b * b) ** 0.5, arctan2(b, a)]
    return np.array([np.hypot(t[0], t[1]), np.arctan2(t[1], t[0])])


def step(t):
    if isinstance(t, C.VectorTangent):
        a, b, c = t
        return C.VectorTangent.from_components(t.space, [a + c * 0.5, b + (c * c) * 0.1, c * 0.9])
    return np.array([t[0] + 0.5 * t[2], t[1] + 0.1 * t[2] ** 2, 0.9 * t[2]])


vectors = {}
for mode in ("iterated", "single step", "unscented", "quadrature"):
    h = KalmanFilter(Gaussian.vector(polar_start, polar_p), mode)
    rr = [result(h.update(StateMeasurement.vector(polar, [2.4, 0.6], [0.01, 0.001])))]
    h.predict(step, 0.01)
    rr.append(result(h.update(StateMeasurement.vector(polar, [9.0, -2.0], [0.01, 0.001]), gate=0.999)))
    rr.append(result(h.update(StateMeasurement.vector(polar, [2.6, float("nan")], [0.01, 0.001]))))
    vectors[mode.replace(" ", "_")] = [rr, gaussian(h.estimate), [gaussian(e) for e in h.smooth()]]
u = Gaussian.vector(polar_start, polar_p)
h = KalmanFilter(u)
h.predict(step, 0.01, quadrature_order=4)
vectors["quadrature_step"] = gaussian(h.estimate)
cases.append({"name": "numbers", "in": {"kind": "numbers", "x0": x0, "p": p, "z": z, "marks": marks, "bias": bias, "polar_start": polar_start,
              "polar_p": polar_p}, "out": {"product_steps": r, "product": [plain(f.estimate.mean[0]), f.estimate.mean[1], f.estimate.covariance.matrix],
              "product_smooth": [[plain(e.mean[0]), e.mean[1], e.covariance.matrix] for e in f.smooth()], **vectors,
              "map_gaussian": gaussian(u.map(polar)), "map_unscented": gaussian(u.map_unscented(polar)), "map_quadrature": gaussian(u.map_quadrature(polar, order=4))}})
if __name__ == "__main__":
    write("state_filters", cases)
    for c in cases:
        print(c["name"], [k for k, v in c["out"].items() if isinstance(v, str)])
