"""Reference results of the modes of groups, causal passivity and margins, and the filters for symmetric systems and polyphase signals."""
import math

import numpy as np
import scipy.linalg as sla

from common_new import write
from nuga.filtering import (Covariance, FilterStep, MotorStates, PolyphaseTracker, PoseSymmetry, RotatingFrameFilter, SteadyResponse, SymmetricKalmanFilter,
                            UncertainEllipse, average_covariance, averaged_filter_report, circularity_coefficients, estimate_symmetric_covariance, frame_rotation,
                            invariant_subspaces, marker_symmetries, mirror_parts, state_space_spectrum, symmetric_steady_state, symmetry_shares, symmetry_test,
                            wiener_filter)
from nuga.geometry import CanonicalCGaGeometricSpace, PGaGeometricSpace
from nuga.symmetry import FiniteMatrixGroup, ModeDecomposition, StabilityMargin, StateSpaceModel, dual_three_phase, phase_permutations
from nuga.symmetry import groups as G
from nuga.symmetry.commutant import cyclic_with_quarter_turn_and_conjugation_decomposition

rng = np.random.default_rng(59)
cases = []


def tried(f):
    try:
        return f()
    except (ValueError, RuntimeError, ArithmeticError):
        return "error"


def root(n, size):
    a = rng.normal(size=(n, n)) * size
    return a @ a.T + 0.1 * size ** 2 * np.eye(n)


def finite(x):
    return x if math.isfinite(x) else (-1e99 if x < 0 else 1e99)


# the quaternion group on R^4 (left products), twice
units = np.zeros((2, 4, 4))
units[0][[1, 0, 3, 2], [0, 1, 2, 3]] = [1, -1, 1, -1]
units[1][[2, 3, 0, 1], [0, 1, 2, 3]] = [1, -1, -1, 1]
quaternions = [np.kron(np.eye(2), u) for u in units]
shift3 = np.roll(np.eye(3), 1, axis=0)
swap3 = np.eye(3)[[0, 2, 1]]
phasor = np.kron(np.eye(2), shift3)

# ---- modes
finite_groups = {
    "shift3": [shift3], "dihedral3_twice": [np.kron(np.eye(2), shift3), np.kron(np.eye(2), swap3)], "quaternions_twice": quaternions,
    "shift5": [np.roll(np.eye(5), 1, axis=0)], "phasors3": [phasor], "trivial": [np.eye(2)], "signs": [np.diag([1.0, -1.0, -1.0])],
}
for name, generators in finite_groups.items():
    group = FiniteMatrixGroup(name, generators)
    n = group.dimension
    a = rng.normal(size=(n, n))
    m = ModeDecomposition(group)
    out = {"kinds": [[int(x.type), x.irrep_dimension, x.multiplicity] for x in m], "dimension": m.dimension, "projectors": [x.projector for x in m], "nearest": m.operator(m.blocks(a)),
           "average": group.average(a), "defect": m.defect(a), "traces": [[complex(np.trace(x.block(a))).real, complex(np.trace(x.block(a))).imag] for x in m], "subspaces": [b.shape[1] for b in invariant_subspaces(group)],
           "average_covariance": average_covariance(a @ a.T, group).matrix}
    cases.append({"name": f"modes_{name}", "in": {"kind": "modes", "generators": generators, "a": a}, "out": out})
for name, group in {"permutations4": phase_permutations(4), "dual": dual_three_phase(), "dual_reciprocal": dual_three_phase(True), "circle": G.quarter_turn(2)}.items():
    a = rng.normal(size=(group.dimension,) * 2)
    m = ModeDecomposition(group)
    cases.append({"name": f"named_{name}", "in": {"kind": "named", "group": name, "a": a}, "out": {
        "kinds": [[int(x.type), x.irrep_dimension, x.multiplicity] for x in m], "average": group.average(a), "nearest": m.operator(m.blocks(a)), "projectors": [x.projector for x in m]}})
cases.append({"name": "conjugation", "in": {"kind": "conjugation"}, "out": {"parts": [[[int(c.type), c.irrep_dimension, c.multiplicity] for c in cyclic_with_quarter_turn_and_conjugation_decomposition(n)] for n in (3, 4, 5, 6)]}})

# ---- symmetric filters
for name, generators, lost in [("dihedral", finite_groups["dihedral3_twice"], False), ("phasors", [phasor], True), ("quaternions", quaternions, False)]:
    group = FiniteMatrixGroup(name, generators)
    n = group.dimension
    f = group.average(rng.normal(size=(n, n)))
    f = 0.9 * f / max(np.abs(np.linalg.eigvals(f)))
    q, r, p = (group.average(root(n, s)) for s in (0.3, 0.5, 0.8))
    h = group.average(rng.normal(size=(n, n)))
    z = rng.normal(size=(4, n))
    mean, offset = rng.normal(size=n), rng.normal(size=n) * 0.1
    data = {"kind": "filter", "generators": generators, "f": f, "q": q, "r": r, "h": h, "p": p, "z": z, "mean": mean, "offset": offset, "lost": lost}
    k = SymmetricKalmanFilter(group, mean, Covariance.unknown_in(n) if lost else p)
    results = []
    for i in range(4):
        if i:
            k.predict(f, q, offset)
        u = k.update(z[i], h, r, gate=0.5 if i == 2 else None)
        results.append([u.innovation, u.normalized_innovation_squared, u.degrees_of_freedom, u.log_likelihood, u.is_accepted])
    s = symmetric_steady_state(group, f, q, h, r)
    out = {"results": results, "mean": k.mean, "covariance": k.covariance.matrix, "log_likelihood": k.log_likelihood, "smooth": [[g.mean, g.covariance.matrix] for g in k.smooth()],
           "steady": [s.prediction.matrix, s.estimate.matrix, s.gain, s.closed_loop, s.is_stable], "bad_noise": tried(lambda: k.predict(f, np.diag(np.arange(1.0, n + 1)))), "bad_matrix": tried(lambda: k.predict(np.triu(np.ones((n, n))), q)),
           "filters": len(k.filters)}
    cases.append({"name": f"filter_{name}", "in": data, "out": out})

# ---- covariance symmetry
group = FiniteMatrixGroup("shift", [shift3])
wide = FiniteMatrixGroup("dihedral", [shift3, swap3])
x = rng.normal(size=(12, 3)) @ (np.eye(3) + 0.3 * rng.normal(size=(3, 3)))
f, h = group.average(rng.normal(size=(3, 3))) * 0.4, group.average(rng.normal(size=(3, 3)))
q, r = root(3, 0.4), root(3, 0.3)
six = root(6, 0.5)
t1, t2 = symmetry_test(x, group), symmetry_test(x, wide, [0.0, 0.0, 0.0])
rep = averaged_filter_report(group, group, f, q, h, r)
cases.append({"name": "covariance_symmetry", "in": {"kind": "covariances", "generators": [shift3, swap3], "x": x, "f": f, "h": h, "q": q, "r": r, "six": six}, "out": {
    "shares": symmetry_shares(q, [group, wide]), "circularity": circularity_coefficients(six), "estimate": estimate_symmetric_covariance(x, group).matrix, "test": list(t1), "test_mean": list(t2),
    "report": [rep.actual.matrix, rep.averaged.prediction.matrix, rep.optimal.prediction.matrix, rep.total_variance, rep.loss], "few": tried(lambda: symmetry_test(x[:3], group))}})

# ---- polyphase tracker
t = np.arange(40) / 2000.0
angles = 2 * np.pi * np.arange(3) / 3


def signal(f, parts):
    return sum((z * np.exp(1j * (2 * np.pi * f * m * t[:, None] + k * angles))).real for k, m, z in parts)


x = signal(50.0, [(2, 1, 1.0 + 0.2j), (1, 1, 0.1 - 0.05j), (0, 3, 0.05j)]) + 0.02 * rng.normal(size=(40, 3))
gone = [[4, 0], [11, 1], [11, 2]]
start_z = [[0.0, 0.0], [0.1, 0.0], [0.9, 0.1]]


def track(components, samples, lost, **options):
    k = PolyphaseTracker(2000.0, options.pop("frequency", 50.0), components, noise=options.pop("noise", 4e-4), amplitude_noise=options.pop("amplitude_noise", 0.01), **options)
    y = np.array(samples)
    for i, p in lost:
        y[i, p] = np.nan
    first = [k.update(z).normalized_innovation_squared for z in y]
    e = k.estimate
    ph, c = e.phase_phasors()
    cc = lambda v: [v.real, v.imag]
    return [[first, e.time, cc(e.phasors), cc(e.synchronous_phasors), e.amplitudes, e.amplitude_deviations, e.frequencies, e.frequency_deviations, e.signal, cc(ph), c.matrix, k.log_likelihood],
            [[s.mean, s.covariance.matrix] for s in k.smooth()][::8]]


harmonics = [[2, 1, 0], [1, 1, 0], [0, 3, 0]]
data = {"kind": "tracker", "x": x, "gone": gone, "components": harmonics, "start": start_z}
out = {"known": track(None, x, []), "missing": track(harmonics, x, gone), "unknown": track(harmonics, x[:20], [[7, 1]], frequency=51.0, frequency_deviation=2.0, frequency_noise=0.1),
       "start": track(None, x[:10], [], start=(np.array([complex(*z) for z in start_z]), 0.1))}
wide_components = [[k, m, 0] for m in range(1, 9) for k in range(5)]
a5 = 2 * np.pi * np.arange(5) / 5
x5 = sum((z * np.exp(1j * (2 * np.pi * 50.0 * m * t[:, None] + k * a5))).real for k, m, z in [(4, 1, 1.0), (1, 1, 0.1j), (2, 3, 0.2)]) + 0.02 * rng.normal(size=(40, 5))
data["x5"], data["wide"] = x5, wide_components
k = PolyphaseTracker(2000.0, 50.0, wide_components, noise=4e-4, amplitude_noise=0.01, phases=5)
y5 = np.array(x5)
y5[30, 2] = np.nan
for z in y5:
    k.update(z)
out["modes"] = [k.estimate.mean, k.estimate.covariance.deviations, k.log_likelihood, k.smooth()[3].mean]
cases.append({"name": "tracker", "in": data, "out": out})

# ---- poses with symmetric markers
square = np.array([[1, 0, 0], [0, 1, 0], [-1, 0, 0], [0, -1, 0]], dtype=float) + [0.3, 0.1, 0.5]
tetra = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], dtype=float)
for name, model, n, grp, markers, kinds in [("square", "pga", 3, "rigid", square, None), ("tetrahedron", "cga", 3, "similarity", tetra, None), ("triangle", "pga", 2, "rigid", [[0.0, 0], [2, 0], [1, math.sqrt(3)]], [0, 0, 1]),
                                            ("rotation", "pga", 3, "rotation", square - [0.3, 0.1, 0.5], [0, 1, 0, 1])]:
    g = (PGaGeometricSpace if model == "pga" else CanonicalCGaGeometricSpace).create(n)
    s = MotorStates(g, grp)
    y = PoseSymmetry(s, markers, kinds)
    p = root(s.dimension, 0.3)
    cases.append({"name": f"markers_{name}", "in": {"kind": "markers", "model": model, "n": n, "group": grp, "markers": markers, "kinds": kinds or [0] * len(markers), "p": p}, "out": {
        "count": len(y.rotations), "center": y.center, "to_center": y.to_center, "pattern": y.pattern.astype(int), "defect": y.defect(p), "average": y.average(p).matrix,
        "kinds": sorted([int(m.type), m.irrep_dimension, m.multiplicity] for m in y.modes), "sum": sum(marker_symmetries(np.asarray(markers) - np.mean(markers, axis=0), kinds))}})

# ---- rotating frames
f = 0.8 * frame_rotation(0.2) + 0.05 * rng.normal(size=(2, 2))
q, r, h = root(2, 0.2), root(2, 0.3), np.eye(2) + 0.1 * rng.normal(size=(2, 2))
z, c, mean, p = rng.normal(size=(6, 2)), rng.normal(size=2) * 0.1, rng.normal(size=2), root(2, 0.5)


def turning(steady, miss):
    k = RotatingFrameFilter(mean, p, f, q, h, r, frame_rotation(0.3), frame_rotation(0.3), uses_steady_gain=steady)
    list_ = []
    for i, y in enumerate(z):
        k.predict(c)
        y = np.array(y)
        if miss and i == 3:
            y[0] = np.nan
        u = k.update(y)
        list_.append([u.innovation, u.log_likelihood])
    e, g = k.estimate, k.frame_estimate
    res = [list_, k.log_likelihood, e.mean, e.covariance.matrix, g.mean, g.covariance.matrix, k.frame]
    return res if steady else [res, [[a.mean, a.covariance.matrix] for a in k.smooth()]]


cases.append({"name": "rotating_frame", "in": {"kind": "frame", "f": f, "q": q, "r": r, "h": h, "z": z, "c": c, "mean": mean, "p": p}, "out": {
    "optimal": turning(False, True), "steady": turning(True, False), "mirror": list(mirror_parts(p))}})

# ---- spectra
period = 8
f3, h3 = group.average(rng.normal(size=(3, 3))) * 0.3, group.average(rng.normal(size=(3, 3)))
q3, r3 = group.average(root(3, 0.4)), group.average(root(3, 0.5))
s1 = state_space_spectrum(f3, q3, period, h3)
s2 = np.repeat((r3 + 0j)[None], period, axis=0)
w = wiener_filter(s1, s2)
re = SteadyResponse(FilterStep(f3, q3, h3, r3))
at = np.array([0.3, -1.2])
c = lambda a: [np.real(a), np.imag(a)]
blocks = re.mode_blocks(re.filter(at), ModeDecomposition(group))
cases.append({"name": "spectra", "in": {"kind": "spectra", "generators": [shift3], "f": f3, "h": h3, "q": q3, "r": r3, "period": period, "angles": at}, "out": {
    "spectrum": c(s1), "kernel": w.operator.taps, "error": c(w.error_spectrum), "error_covariance": w.error_covariance, "filter": c(re.filter(at)), "prediction": c(re.prediction(at)), "smoother": c(re.smoother(at)),
    "blocks": [c(np.trace(b, axis1=1, axis2=2)) for b in blocks]}})

# ---- ellipses
for name, z, size in [("three", rng.normal(size=3) + 1j * rng.normal(size=3), 0.02), ("two", np.array([1.0 + 0.2j, 0.1 - 0.6j]), 0.03), ("line", np.array([1.0, 0.5, -0.2]) * np.exp(0.4j), 0.02), ("circle", np.array([1.0, -1.0j]), 0.02)]:
    n = len(z)
    p = root(2 * n, size)
    e = UncertainEllipse(z, p)
    out = {"axes": [e.semi_major, e.semi_minor], "axes_covariance": e.axes_covariance.matrix, "deviations": [finite(e.phase_deviation), finite(e.direction_deviation), *map(finite, e.tilt_deviations)],
           "flags": [e.has_axes, e.has_plane]}
    if name in ("three", "two"):
        out["frame"] = [e.phase, e.major_axis, e.minor_axis]
    if n == 2:
        out["sense"] = [e.sense, e.sense_probability]
    if name == "three":
        out["normal"] = [e.normal, e.normal_covariance.matrix]
    cases.append({"name": f"ellipse_{name}", "in": {"kind": "ellipse", "z": [z.real, z.imag], "p": p}, "out": out})

# ---- causal passivity
def passive(m, group=None):
    y = m.passivity(group)
    return [[finite(x.margin), x.is_passive] for x in y.modes]


a = np.array([[-1.0, 2.0], [-2.0, -0.5]])
models = {
    "filter": [a, [[1.0], [0.3]], [[1.0, 0.3]], [[0.2]], False], "not_passive": [a, [[1.0], [0.3]], [[1.0, -0.9]], [[0.1]], False], "lossless": [[[0.0, 2.0], [-2.0, 0.0]], [[1.0], [0.0]], [[1.0, 0.0]], [[0.3]], False],
    "unstable": [[[0.5]], [[1.0]], [[1.0]], [[1.0]], False], "double_pole": [[[0.0, 1.0], [0.0, 0.0]], [[0.0], [1.0]], [[1.0, 0.0]], [[1.0]], False],
    "discrete": [[[0.5, 0.3], [-0.3, 0.6]], [[0.4], [0.1]], [[0.4, 0.2]], [[0.5]], True],
}
for name, (ma, b, cc, d, is_discrete) in models.items():
    m = StateSpaceModel(ma, b, cc, d, is_discrete)
    y = m.passivity().worst
    out = {"passivity": passive(m), "response": c(m.response(0.7)), "storage": tried(m.storage)}
    if name in ("filter", "not_passive", "discrete"):
        out["frequency"] = finite(abs(y.frequency))
    if not is_discrete:
        out["discretized"] = [getattr(m.discretized(3.0), k) for k in "abcd"]
    cases.append({"name": f"passive_{name}", "in": {"kind": "passive", "a": ma, "b": b, "c": cc, "d": d, "is_discrete": is_discrete}, "out": out})
line_r, line_l = group.average(root(3, 0.5)) + np.eye(3), group.average(root(3, 0.3)) + np.eye(3)
li = np.linalg.inv(line_l)
m = StateSpaceModel(-li @ line_r, li, np.eye(3), 0.1 * np.eye(3))
cases.append({"name": "passive_phases", "in": {"kind": "passive_group", "generators": [shift3], "a": m.a, "b": m.b, "c": m.c, "d": m.d}, "out": {"passivity": passive(m, group), "full": passive(m)}})
for name, a, is_discrete, with_group in [("jordan", [[-1.0, 5.0], [0.0, -1.0]], False, False), ("discrete", 0.4 * rng.normal(size=(3, 3)), True, False), ("group", group.average(rng.normal(size=(3, 3))) - 4 * np.eye(3), False, True),
                                         ("unstable", [[1.0, 0.0], [0.0, -1.0]], False, False), ("random", rng.normal(size=(4, 4)) - 3 * np.eye(4), False, False)]:
    m = StabilityMargin(a, group if with_group else None, is_discrete)
    out = {"modes": [[x.margin, x.eigenvalue_margin] for x in m.modes], "margin": [m.margin, m.eigenvalue_margin, m.is_stable], "size": float(np.linalg.norm(m.smallest_perturbation(), 2)) if m.is_stable else 0.0}
    cases.append({"name": f"margin_{name}", "in": {"kind": "margin", "a": a, "is_discrete": is_discrete, "generators": [shift3] if with_group else []}, "out": out})

write("symmetric_filters", cases)
