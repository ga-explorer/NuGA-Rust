"""Reference results of the filters for motors, extended poses, moving subspaces and round objects."""
import numpy as np
import scipy.linalg as sla

from common_new import write
from gen_geometry_calculus import plain
from nuga import EuclideanQuadraticSpace, SylvesterQuadraticSpace
from nuga.filtering import (Covariance, ExtendedPoseMeasurements, ExtendedPoseStates, Gaussian, InertialFilter, KalmanFilter, MotorFilter, MotorStates,
                            ProductStates, Round, RoundFilter, RoundStates, SubspaceMeasurements, SubspaceMotionFilter, SubspaceMotionStates, SubspaceStates,
                            VectorStates)
from nuga.geometry import CanonicalCGaGeometricSpace, PGaGeometricSpace, WittCGaGeometricSpace

rng = np.random.default_rng(47)
cases = []


def root(n, size):
    a = rng.normal(size=(n, n)) * size
    return a @ a.T + 0.1 * size ** 2 * np.eye(n)


def result(r):
    return [r.innovation, r.normalized_innovation_squared, r.log_likelihood, r.is_accepted, r.is_converged]


def mean_of(x):
    if isinstance(x, Round):
        return [x.center, [] if x.direction is None else plain(x.direction), x.radius]
    if isinstance(x, tuple):
        return [mean_of(y) for y in x]
    return x if isinstance(x, np.ndarray) else plain(x)


def gaussian(g):
    return [mean_of(g.mean), g.covariance.matrix]


def one_update(filter_type, start, mode, m, **options):
    f = filter_type(start, mode=mode, **options)
    r = f.update(m)
    return [result(r), gaussian(f.estimate)]


# ---- motors
kinds = {"pga": PGaGeometricSpace, "cga": CanonicalCGaGeometricSpace, "witt": WittCGaGeometricSpace}
for model, n, group, side in [("pga", 2, "rigid", "body"), ("pga", 3, "rigid", "world"), ("cga", 3, "similarity", "body"), ("witt", 3, "rigid", "body")]:
    g = kinds[model].create(n)
    s = MotorStates(g, group, side)
    k = s.dimension
    x0, d = rng.normal(size=k) * 0.5, rng.normal(size=k) * 0.1
    x = s.move(g.translation(np.zeros(n)), x0)
    truth = s.move(x, d)
    p = root(k, 0.1)
    start = Gaussian(s, x, p)
    v, u, u2 = (rng.normal(size=(3, n)) for _ in range(3))
    radii = rng.uniform(0.5, 1.5, 3)
    data = {"kind": "motors", "model": model, "n": n, "group": group, "side": side, "x0": x0, "d": d, "p": p, "v": v, "u": u, "radii": radii, "velocity": rng.normal(size=k) * 0.2}
    out = {}
    f = MotorFilter(start)
    for frame in ("body", "world"):
        r, t, a = s.decode(truth if frame == "world" else truth.get_inverse())
        err = lambda *shape: 0.02 * rng.normal(size=shape)
        point = a * v @ r.T + t
        way = u @ r.T
        q = root(n, 0.03)
        data[frame] = {"points": point + err(3, n), "directions": way + err(3, n), "planes": np.sum(point * way, axis=1) + err(3), "radii": a * radii + err(3), "noise": q}
        z = data[frame]
        z["missing"] = [1, 0]
        measured = np.array(z["points"])
        measured[1, 0] = np.nan
        m = f.measurements
        q1 = sla.block_diag(q, 0.01)
        q2 = sla.block_diag(q, q)
        made = {
            "points": m.points(v, measured, q, frame), "directions": m.directions(u, z["directions"], q, frame),
            "planes": m.planes(u, np.sum(v * u, axis=1), z["directions"], z["planes"], q1, frame),
            "lines": m.lines(v, u, z["points"], z["directions"], q2, frame), "spheres": m.spheres(v, radii, z["points"], z["radii"], q1, frame),
            "on_planes": m.points_on_planes(v, z["directions"], z["planes"], 0.01, "body" if frame == "world" else "world"),
        }
        for name, y in made.items():
            out[f"{name}_{frame}"] = one_update(MotorFilter, start, "iterated", y)
        if group != "similarity":
            out[f"invariant_{frame}"] = [one_update(MotorFilter, start, "invariant", made[name]) for name in ("points", "directions", "planes")]
        h = MotorFilter(start)
        h.predict_velocity(data["velocity"], 0.7, 0.01 * np.eye(k), frame)
        h.predict_motion(Gaussian(s, s.exp(data["velocity"]), p * 0.1), frame)
        h.predict_motion(Gaussian(MotorStates(g, group, "world" if side == "body" else "body"), s.exp(data["velocity"]), p * 0.1), frame)
        h.update(made["points"])
        out[f"motion_{frame}"] = gaussian(h.estimate)
        out[f"smooth_{frame}"] = [gaussian(e) for e in h.smooth()]
    out["motor"] = one_update(MotorFilter, start, "iterated", f.measurements.motor(Gaussian(s, truth, p * 0.5)))
    cases.append({"name": f"motors_{model}{n}_{group}", "in": data, "out": out})

# ---- extended poses
for side, count in [("body", 2), ("world", 3)]:
    s = ExtendedPoseStates(count, side)
    n = s.dimension
    rotation = sla.expm(np.array([[0, -0.3, 0.2], [0.3, 0, -0.5], [-0.2, 0.5, 0]]))
    vectors, d, p = rng.normal(size=(count, 3)), rng.normal(size=n) * 0.3, root(n, 0.1)
    x = s.encode(rotation, *vectors)
    y = s.move(x, d)
    w, a, gravity = rng.normal(size=3), rng.normal(size=3) * 3, np.array([0.1, 0.0, -9.8])
    data = {"kind": "poses", "side": side, "count": count, "rotation": rotation, "vectors": vectors, "d": d, "p": p, "w": w, "a": a, "gravity": gravity, "rates": rng.normal(size=(n, 2)),
            "marks": rng.normal(size=(2, 3)), "z": rng.normal(size=(2, 3)), "noise": root(3, 0.1)}
    out = {"y": list(s.decode(y)), "difference": s.difference(x, y), "adjoint": s.adjoint(x), "commutator": s.commutator_matrix(d), "move_derivative": s.move_derivative(x, d),
           "start_derivative": s.start_derivative(x, d), "read_rates": s.read_rates(s.with_rates(x, data["rates"]))[1], "covariance_of": s.covariance_of(0.1, *range(1, count + 1)).matrix}
    y2, f, b = s.inertial_step(x, w, a, 0.4, gravity)
    out["inertial_step"] = [list(s.decode(y2)), f, b]
    m = ExtendedPoseMeasurements(s)
    q = data["noise"]
    start = Gaussian(s, x, p)
    z = data["z"]
    seen = np.array(z)
    seen[0, 1] = np.nan
    made = {"velocity": m.velocity(z[0], q), "velocity_body": m.velocity(z[0], q, "body"), "position": m.position(z[0], q, z[1]), "points": m.points(data["marks"], seen, q),
            "directions": m.directions(data["marks"], z, q)}
    if count > 2:
        made["landmarks"] = m.landmarks([0], z[0], q)
    pose = lambda g: [list(s.decode(g.mean)), g.covariance.matrix]

    def step(measurement, mode):
        f = KalmanFilter(start, mode=mode)
        return [result(f.update(measurement)), pose(f.estimate)]
    for name, mm in made.items():
        out[name] = [step(mm, "iterated"), step(mm, "invariant")]
    cases.append({"name": f"poses_{side}", "in": data, "out": out})

rotation = sla.expm(np.array([[0, -0.1, 0.2], [0.1, 0, -0.4], [-0.2, 0.4, 0]]))
data = {"kind": "inertial", "rotation": rotation, "velocity": [1.0, 0.2, 0.0], "position": [0.5, -0.3, 1.0], "p": root(9, 0.1), "biases": rng.normal(size=6) * 0.05, "bias_p": root(6, 0.02),
        "sensors": np.hstack([rng.normal(size=(4, 3)) * 0.5, rng.normal(size=(4, 3)) + [0, 0, 9.8]]), "noise": root(6, 0.03), "fixes": rng.normal(size=(4, 3)) * 0.2 + [0.7, -0.2, 1.0],
        "seen": rng.normal(size=(2, 3)), "field": [[0.6, 0.0, 0.8]], "field_seen": [[0.5, 0.1, 0.8]]}
f = InertialFilter.create(rotation, data["velocity"], data["position"], data["p"], data["biases"], data["bias_p"])
state = lambda g: [*g.states.parts[0].decode(g.mean[0]), g.mean[1], g.covariance.matrix]
for i in range(4):
    f.predict_inertial(data["sensors"][i, :3], data["sensors"][i, 3:], 0.1, data["noise"], 1e-6)
    f.update(f.measurements.position(data["fixes"][i], 0.01, [0.1, 0.0, 0.2]))
f.update(f.measurements.directions(data["field"], data["field_seen"], 0.01))
out = {"estimate": state(f.estimate), "smooth": [state(g) for g in f.smooth()], "vector": gaussian(f.vector(1))}
index = [f.add_landmark(data["seen"][0], 0.02), f.add_known_landmark(data["seen"][1], 0.03)]
f.update(f.measurements.landmarks([0, 1], data["seen"], 0.01))
f.predict_inertial(data["sensors"][0, :3], data["sensors"][0, 3:], 0.1, data["noise"], 1e-6)
out["with_landmarks"] = [index, state(f.estimate), f.landmarks, f.log_likelihood]
f.remove_landmark(0)
f.update(f.measurements.landmarks(0, data["seen"][1], 0.01))
out["one_landmark"] = state(f.estimate)
cases.append({"name": "inertial", "in": data, "out": out})

# ---- subspaces that turn
for name, n, k, euclid in [("line3", 3, 1, True), ("plane4", 4, 2, True), ("metric3", 3, 2, False)]:
    metric = np.eye(n) if euclid else root(n, 0.7) + np.eye(n)
    e = EuclideanQuadraticSpace.euclidean(n) if euclid else SylvesterQuadraticSpace.sylvester(metric)
    s = SubspaceMotionStates(e, k)
    c = rng.normal(size=(n, n)) * 0.2
    v = rng.normal(size=(n, k))
    data = {"kind": "turning", "metric": metric, "is_euclidean": euclid, "n": n, "k": k, "v": v.T, "w": c - c.T, "vectors": (v @ rng.normal(size=(k, 4)) + 0.05 * rng.normal(size=(n, 4))).T}
    x = e.subspace(v, 1.0)
    f = SubspaceMotionFilter(Gaussian(s, (x, e.bivector(data["w"])), 0.04))
    steps = [result(f.update(f.measurements.vectors(data["vectors"][:2], 0.01)))]
    f.predict_motion(0.5, 0.2)
    steps.append(result(f.update(f.measurements.subspace(e.subspace(-v[:, ::-1], 1.0), 0.02))))
    steps.append(result(f.update(f.measurements.vectors(data["vectors"][2:], 0.01))))
    spread = lambda g: [plain(g.mean[0]), np.asarray(g.mean[1].coefficients_matrix), np.linalg.eigvalsh(g.covariance.matrix)]
    cases.append({"name": f"turning_{name}", "in": data, "out": {"steps": [r[1:] for r in steps], "estimate": spread(f.estimate), "smooth": [spread(g) for g in f.smooth()]}})

# ---- round objects
for model, n, k in [("cga", 2, 2), ("cga", 3, 2), ("witt", 3, 3)]:
    g = kinds[model].create(n)
    s = RoundStates(g, k)
    e = g.euclidean_space_base
    m = MotorStates(g, "similarity", "body")
    q = np.linalg.qr(rng.normal(size=(n, n)))[0]
    center, p = rng.normal(size=n), root(s.dimension, 0.1)
    t = rng.uniform(0, 6, 6)
    circle = np.stack([np.cos(t), np.sin(t), *([0.3 * np.cos(3 * t)] if k == 3 else [])])
    points = (center[:, None] + 1.2 * q[:, :k] @ circle + 0.03 * rng.normal(size=(n, 6))).T
    data = {"kind": "round", "model": model, "n": n, "k": k, "center": center, "direction": q[:, :k].T, "radius": 1.1, "p": p, "points": points, "change": rng.normal(size=s.dimension) * 0.1,
            "step": rng.normal(size=m.dimension) * 0.2, "step_p": root(m.dimension, 0.05)}
    x = Round(center, None if k == n else e.subspace(q[:, :k], 1.0), 1.1)
    start = Gaussian(s, x, p)
    f = RoundFilter(start)
    r1 = result(f.update(f.measurements.points(points[:4], 0.01)))
    first = gaussian(f.estimate)
    f.predict_motion(Gaussian(m, m.exp(data["step"]), data["step_p"]), 1e-4)
    y = s.move(f.mean, data["change"])
    r2 = result(f.update(f.measurements.round(Gaussian(s, y, 0.01))))
    spread = lambda g: [mean_of(g.mean), np.linalg.eigvalsh(g.covariance.matrix)]
    out = {"decode": mean_of(s.decode(g.opns_round(center, e.subspace(q[:, :k], 1.0), 1.21))), "moved": mean_of(s.move(x, data["change"])),
           "difference": s.difference(x, s.move(x, data["change"])), "first": [r1[1:], first[0], np.linalg.eigvalsh(first[1])], "second": [r2[1:], *spread(f.estimate)], "smooth": [spread(z) for z in f.smooth()]}
    cases.append({"name": f"round_{model}{n}{k}", "in": data, "out": out})

write("ready_filters", cases)
