"""Reference results for covariances, the linear filter, steady states and consistency tests."""
import numpy as np
from common_new import write

from nuga.filtering import (Covariance, FilterStep, Gaussian, LinearKalmanFilter, VectorStates, check_consistency, chi_squared_quantile,
                            covariance_blade, covariance_distance, covariance_of_blade, observability, reachability)
from nuga.filtering.covariance import Conditioning

g = np.random.default_rng(20260901)
cases = []


def add(name, inputs, out):
    cases.append({"name": name, "in": inputs, "out": out})


def attempt(f):
    try:
        return f()
    except ValueError:
        return "error"


def spd(n, rank=None):
    a = g.standard_normal((n, rank or n))
    return a @ a.T


def subspace_projector(d):
    if d.shape[1] == 0:
        return np.zeros((d.shape[0],) * 2)
    q = np.linalg.svd(d, full_matrices=False)[0]
    return q @ q.T


def finite(d):
    return [x if np.isfinite(x) else -1.0 for x in d]


for n, rank, q in [(3, 3, 0), (4, 2, 1), (4, 3, 2), (2, 0, 2), (5, 5, 1)]:
    p = Covariance(g.standard_normal((n, max(rank, 1))) * (rank > 0), g.standard_normal((n, q)) if q else None)
    f = g.standard_normal((3, n))
    other = Covariance(g.standard_normal((n, 2)), g.standard_normal((n, 1)) if q > 1 else None)
    e = g.standard_normal(n)
    mapped, total, block = p.map(f), p.plus(other), p.block([1, 0])
    out = {"deviations": finite(p.deviations), "mapped_root": mapped.root @ mapped.root.T, "mapped_unknown": subspace_projector(mapped.unknown),
           "sum_root": total.root @ total.root.T, "sum_unknown": subspace_projector(total.unknown), "block": block.root @ block.root.T,
           "joined": Covariance.join(p, other).root @ Covariance.join(p, other).root.T,
           "whitening": attempt(lambda: p.whitening.T @ p.whitening)}
    if rank == n and q == 0 or q:
        out["square"] = finite([p.normalized_square(e)])[0]
    add("covariance", {"root": p.root, "unknown": p.unknown.T if q else [], "matrix": f, "other": other.root,
                       "other_unknown": other.unknown.T if q > 1 else [], "error": e}, out)

for a in [spd(3), spd(4, 2), np.diag([1e8, 1.0, 1e-8]), np.diag([1.0, -1.0]), np.array([[1.0, 0.5], [0.2, 1.0]]), np.zeros((2, 2))]:
    add("from_matrix", {"matrix": a}, {"result": attempt(lambda: Covariance.from_matrix(a).matrix)})

for prob in (0.0, 1e-6, 0.025, 0.5, 0.95, 0.999, 0.999999):
    for k in (1, 2, 3, 10, 77, 500, 4000):
        add("quantile", {"probability": prob, "freedom": k}, {"result": chi_squared_quantile(prob, k)})
for k in (1, 3, 30):
    x = g.chisquare(k, 40)
    r = check_consistency(x, k)
    add("consistency", {"squares": x, "total": 40 * k}, {"result": [r.mean, r.lower, r.upper, r.p_value]})

# Conditioning with every kind of prior and noise
for n, m, q, noise_rank in [(3, 2, 0, 2), (4, 2, 1, 2), (4, 3, 2, 1), (3, 3, 3, 3), (3, 1, 0, 0), (4, 5, 2, 5)]:
    prior = Covariance(g.standard_normal((n, n)), g.standard_normal((n, q)) if q else None)
    noise = Covariance(g.standard_normal((m, noise_rank)))
    h = g.standard_normal((m, n))
    e = g.standard_normal(m)
    c = Conditioning(prior, h, noise)
    y = c.whiten(e)
    add("conditioning", {"root": prior.root, "unknown": prior.unknown.T if q else [], "matrix": h, "noise": noise.root if noise_rank else [], "innovation": e},
        {"square": float(y @ y), "freedom": c.degrees_of_freedom, "shift": c.shift(e, y), "gain": c.gain, "density": c.log_likelihood(y),
         "posterior": c.posterior.root @ c.posterior.root.T, "unknown": subspace_projector(c.posterior.unknown)})

# A whole filter with an unknown start, missing values, exact measurements and an outlier
for kind in ("ordinary", "unknown", "exact"):
    n, steps = 4, 8
    f = np.eye(n) + 0.3 * np.diag(np.ones(n - 1), 1)
    w = np.vstack([np.zeros((2, 2)), 0.1 * np.eye(2)])
    qm = np.diag([0.0, 0.0, 0.01, 0.01])
    h = np.array([[1.0, 0, 0, 0], [0, 0.5, 1.0, 0]])
    r = np.diag([0.04, 0.0 if kind == "exact" else 0.09])
    x = g.standard_normal(n)
    start = Covariance.unknown_in(n) if kind != "ordinary" else Covariance.of(spd(n), n)
    k = LinearKalmanFilter(np.zeros(n), start)
    zs, offset = [], g.standard_normal(n) * 0.1
    out = {"squares": [], "freedoms": [], "accepted": []}
    for i in range(steps):
        z = h @ x + np.sqrt(np.diag(r)) * g.standard_normal(2)
        if i == 3 and kind != "exact":
            z[1] = np.nan
        if i == 5 and kind == "ordinary":
            z = z + 30.0
        zs.append(z)
        u = k.update(z, h, r, gate=0.999)
        out["squares"].append(u.normalized_innovation_squared)
        out["freedoms"].append(u.degrees_of_freedom)
        out["accepted"].append(u.is_accepted)
        k.predict(f, qm, offset)
        x = f @ x + offset + w @ g.standard_normal(2)
    s = k.smooth()
    out |= {"mean": k.mean, "covariance": k.covariance.matrix, "density": k.log_likelihood, "path": [a.mean for a in s],
            "path_covariance": [a.covariance.matrix for a in s]}
    add("filter", {"start": spd(1) * 0 if kind != "ordinary" else start.matrix, "unknown": kind != "ordinary", "matrix": f, "noise": qm, "measurement": h,
                   "measurement_noise": r, "offset": offset, "measured": np.nan_to_num(np.array(zs), nan=1e99)}, out)

for n, m in [(3, 2), (4, 1)]:
    p, r, h, x, z = spd(n), spd(m), g.standard_normal((m, n)), g.standard_normal(n), g.standard_normal(m)
    u = LinearKalmanFilter(x, p).as_blade(z, h, r)
    add("geometry", {"mean": x, "covariance": p, "matrix": h, "noise": r, "measured": z},
        {"data": float(u.data_vector @ u.data_vector), "estimate": u.estimate, "covariance": u.covariance.matrix, "density": u.log_likelihood,
         "weight": abs(u.measurement_blade.weight)})

# Steady states
rotation = np.array([[np.cos(0.3), -np.sin(0.3)], [np.sin(0.3), np.cos(0.3)]])
systems = [
    (np.array([[1.0, 0.1], [0.0, 1.0]]), np.diag([0.0, 0.01]), [[1.0, 0.0]], [[0.25]]),
    (g.standard_normal((4, 4)), spd(4), g.standard_normal((2, 4)), spd(2)),
    (np.diag([0.5, 0.0, 0.9]), spd(3, 1), g.standard_normal((1, 3)), [[0.0]]),
    (np.diag([1.0, 0.5, 1.0]), np.diag([0.0, 0.1, 0.1]), [[0.0, 0.0, 1.0]], [[1.0]]),
    (np.block([[rotation, np.zeros((2, 1))], [np.ones((1, 2)), 0.7 * np.ones((1, 1))]]), 0.01 * np.eye(3), [[0.0, 0.0, 1.0]], [[1e-4]]),
]
for f, q, h, r in systems:
    f, h, r = np.array(f), np.array(h), np.array(r)
    step = FilterStep(f, q, h, r)
    s = step.steady_state()
    b = covariance_blade(np.eye(len(f)))
    moved = covariance_of_blade(step.apply(b, 5)) if not s.prediction.unknown.size else None
    out = {"prediction": s.prediction.root @ s.prediction.root.T, "unknown": subspace_projector(s.prediction.unknown), "gain": s.gain,
           "stable": s.is_stable, "observability": observability(f, h).angles, "observable": observability(f, h).is_complete,
           "reachability": reachability(f, np.linalg.cholesky(q + 1e-300 * np.eye(len(f)))).angles if np.linalg.matrix_rank(q) == len(f) else reachability(f, q).angles}
    if moved is not None:
        out["five_steps"] = moved.matrix
    if np.linalg.matrix_rank(q) == len(f):
        out["distance"] = covariance_distance(s.prediction, np.eye(len(f)))
    add("steady", {"matrix": f, "noise": q, "measurement": h, "measurement_noise": r,
                   "reach": np.linalg.cholesky(q + 1e-300 * np.eye(len(f))) if np.linalg.matrix_rank(q) == len(f) else q}, out)

# Sample points and linear parts
for order in (2, 3, 5):
    p = spd(2) * 0.3
    x = g.standard_normal(2)
    a = Gaussian.vector(x, p)

    def f(v):
        v = np.asarray(v, dtype=float)
        return np.array([v[0] ** 3 - v[1], np.sin(v[0]) * v[1], np.exp(0.2 * v[1])])
    part, u = a.best_linear_part(f, order=order), a.map_unscented(f, noise=0.1, center_weight=0.3)
    add("points", {"mean": x, "covariance": p, "order": order},
        {"mean": part.mean, "gain": part.gain, "distortion": part.distortion.matrix, "covariance": part.covariance.matrix, "share": part.linear_share,
         "unscented_mean": u.mean, "unscented": u.covariance.matrix, "density": a.log_density(np.zeros(2)), "distance": a.distance(np.zeros(2))})

write("linear_filters", cases)
