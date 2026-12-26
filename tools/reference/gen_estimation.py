"""Reference results of the estimation functions: fitted flats, rounds and subspaces, and fitted transformations."""
import numpy as np

from common_new import write
from gen_geometry_calculus import plain
from nuga import EuclideanQuadraticSpace
from nuga.calculus import spaces as C
from nuga.estimation import TransformationFit, fit_flat, fit_round, principal_subspace
from nuga.geometry import CanonicalCGaGeometricSpace, PGaGeometricSpace, WittCGaGeometricSpace

rng = np.random.default_rng(23)
cases = []


def tried(f):
    try:
        return plain(f())
    except (ValueError, RuntimeError, ArithmeticError):
        return "error"


# ---- objects
for n, k, m in [(2, 1, 7), (3, 1, 6), (3, 2, 9), (4, 2, 12), (4, 3, 15)]:
    e = EuclideanQuadraticSpace.euclidean(n)
    q = np.linalg.qr(rng.normal(size=(n, n)))[0]
    flat = rng.normal(size=(m, k)) @ q[:, :k].T * 2.0 + rng.normal(size=n) + 0.1 * rng.normal(size=(m, n))
    u = rng.normal(size=(m, k + 1))
    ring = 1.7 * u / np.linalg.norm(u, axis=1)[:, None] @ np.linalg.qr(rng.normal(size=(n, n)))[0][:, :k + 1].T + 3.0 + 0.05 * rng.normal(size=(m, n))
    dx, w = rng.normal(size=(m, 2, n)), rng.uniform(0.2, 2.0, m)

    def tangents(x):
        return [C.VectorTangent(e, x[i], dx[i]) for i in range(m)]

    def flat_parts(f):
        return [f.center, f.attitude, f.squared_error]

    def round_parts(f):
        return [f.center, f.attitude, f.radius, f.squared_error, f.is_converged]

    def space_parts(f):
        return [f.subspace, f.squared_error]

    cases.append({"name": f"objects{n}{k}", "in": {"kind": "objects", "n": n, "k": k, "flat": flat, "ring": ring, "dx": dx, "w": w}, "out": {
        "flat": tried(lambda: flat_parts(fit_flat(tangents(flat), k, w))),
        "flat_plain": tried(lambda: flat_parts(fit_flat(flat, k))),
        "subspace": tried(lambda: space_parts(principal_subspace(tangents(flat), k))),
        "round": tried(lambda: round_parts(fit_round(tangents(ring), k + 1, w))),
        "round_plain": tried(lambda: round_parts(fit_round(ring, k + 1))),
        "few": tried(lambda: round_parts(fit_round(ring[:k + 1], k + 1))),
        "isotropic": tried(lambda: space_parts(principal_subspace(np.eye(n), k))),
    }})

# ---- transformations
kinds = {"pga": PGaGeometricSpace, "cga": CanonicalCGaGeometricSpace, "witt": WittCGaGeometricSpace}
for model, n, group in [("pga", 2, "rigid"), ("pga", 3, "rigid"), ("pga", 3, "translation"), ("pga", 3, "rotation"), ("cga", 2, "similarity"),
                        ("cga", 3, "similarity"), ("cga", 3, "conformal"), ("cga", 2, "conformal"), ("witt", 3, "rigid"), ("witt", 3, "conformal"),
                        ("pga", 4, "rigid")]:
    e = EuclideanQuadraticSpace.euclidean(n)
    g = kinds[model].create(n)
    b = rng.normal(size=(n, n))
    r = np.asarray(e.bivector_from_coefficients_matrix(0.6 * (b - b.T)).exp().get_isometry_matrix())
    t, s = rng.normal(size=n), 1.0
    if group == "translation":
        r = np.eye(n)
    if group == "rotation":
        t = np.zeros(n)
    if group in ("similarity", "conformal"):
        s = 1.6
    m = 12
    x = rng.normal(size=(m, n)) + 0.5
    d = rng.normal(size=(m, n))
    d /= np.linalg.norm(d, axis=1)[:, None]
    y = s * x @ r.T + t + 0.02 * rng.normal(size=(m, n))
    if group == "conformal":  # a transversion on top
        c = 0.08 * rng.normal(size=n)
        y2 = np.sum(y * y, axis=1)[:, None]
        y = (y + y2 * c) / (1 + 2 * (y @ c)[:, None] + y2 * (c @ c))
    f = d @ r.T + 0.02 * rng.normal(size=(m, n))
    radii, w = rng.uniform(0.2, 1.0, m), rng.uniform(0.3, 2.0, m)
    images = s * radii + 0.01 * rng.normal(size=m)
    fit = TransformationFit(g, group)
    start = g.translation(t + 0.1 if group != "rotation" else np.zeros(n)) if group != "rotation" else g.euclidean_rotation(r)

    def parts(q):
        return [plain(q.transformation), q.residuals, q.is_converged]

    def moved(versor, p):
        image = versor.map_subspace(g.point(p))
        return g.decode_point(image) if model == "pga" else g.decode_ipns_hyper_sphere_center_and_squared_radius(image)[0]

    def residual(versor):
        return [moved(versor, x[i]) - y[i] for i in range(4)]

    out = {
        "points": tried(lambda: parts(fit.points(x, y, w))),
        "points_start": tried(lambda: parts(fit.points(x, y, start=start))),
        "to_planes": tried(lambda: parts(fit.points_to_planes(x, y, f, w))),
        "lines": tried(lambda: parts(fit.lines(x, d, y, f, w, 0.7))),
        "planes": tried(lambda: parts(fit.planes(x, d, y, f, w, 0.7))),
        "spheres": tried(lambda: parts(fit.spheres(x, radii, y, images, w))),
        "by_function": tried(lambda: parts(fit.function(residual, start=start))),
        "bad": tried(lambda: parts(fit.points(x, y[1:]))),
    }
    cases.append({"name": f"{model}{n}_{group}", "in": {"kind": "fit", "model": model, "n": n, "group": group, "x": x, "y": y, "d": d, "f": f,
                  "radii": radii, "images": images, "w": w, "start": plain(start)}, "out": out})
if __name__ == "__main__":
    write("estimation", cases)
    for c in cases:
        print(c["name"], [k for k, v in c["out"].items() if v == "error"], [k for k, v in c["out"].items() if v != "error" and v[-1] is False])
