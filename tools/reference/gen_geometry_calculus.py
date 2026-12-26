"""Reference results of the geometric spaces: motions, decoders, and versors, blades and decoders with rates."""
import sys

import numpy as np

sys.argv = [sys.argv[0]]
from common_new import write
from nuga import EuclideanQuadraticSpace
from nuga.algebra import from_subspace
from nuga.calculus import ScalarJet
from nuga.calculus import spaces as C
from nuga.geometry import CanonicalCGaGeometricSpace, PGaGeometricSpace, WittCGaGeometricSpace
from nuga.geometry._rates import cga_velocity_field, pga_velocity_field

rng = np.random.default_rng(17)
P = 2


def plain(x):
    if isinstance(x, ScalarJet):
        return x.coefficients
    if isinstance(x, C.VectorTangent):
        return [x.value, x.rates]
    if isinstance(x, C.SubspaceTangent):
        n = x.space.dimensions
        return [x.value.subspace_dimensions, from_subspace(x.value).to_array(n), [x.derivative(k + 1).to_multivector().to_array(n) for k in range(x.count)]]
    if isinstance(x, C.SimilitudeTangent):
        return [x.value.get_similarity_matrix(), [x.derivative(k + 1).similarity_matrix_rate() for k in range(x.count)]]
    if hasattr(x, "basis_matrix"):
        return [x.subspace_dimensions, from_subspace(x).to_array(x.space_dimensions)]
    if hasattr(x, "get_similarity_matrix"):
        return x.get_similarity_matrix()
    if isinstance(x, tuple) and hasattr(x, "rotation"):
        return [x.rotation, x.translation, x.scaling_factor]
    if isinstance(x, tuple) and hasattr(x, "special"):
        return [x.linear, x.angular, x.scale, x.special]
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


cases = []
for model, n, far in [("pga", 2, 1.0), ("pga", 3, 1.0), ("pga", 3, 1e4), ("cga", 2, 1.0), ("cga", 3, 1.0), ("cga", 3, 1e2), ("witt", 3, 1.0), ("cga", 4, 1.0), ("pga", 4, 1.0)]:
    e = EuclideanQuadraticSpace.euclidean(n)
    g = {"pga": PGaGeometricSpace, "cga": CanonicalCGaGeometricSpace, "witt": WittCGaGeometricSpace}[model].create(n)
    v, dv = rng.normal(size=(6, n)), rng.normal(size=(6, P, n))
    v[0] *= far
    num, dnum = np.array([0.7, 1.4, 0.9, 2.3]), rng.normal(size=(4, P))
    x = [C.VectorTangent(e, v[i], dv[i]) for i in range(6)]
    d, s, t, w = (ScalarJet.from_rates(num[i], dnum[i]) for i in range(4))
    one = ScalarJet.from_rates(1.0, np.zeros(P))
    plane = C.SubspaceTangent.from_vectors([x[1], x[2]], w)
    line = x[1].to_subspace()
    turn = C.VectorTangent(e, v[3], dv[3]).outer_product(x[4]).exp()
    fine = x[2] - x[1] * (x[2].dot(x[1]) / x[1].dot(x[1]))   # orthogonal to x1
    spin = C.SimilitudeTangent(turn.value, turn.scale_rates, turn.bivector_rates)
    first = g.translation(x[0]).compose(g.euclidean_rotation(spin))
    pga = model == "pga"
    field = pga_velocity_field if pga else cga_velocity_field
    pre = "" if pga else "pga_"
    zero = C.VectorTangent(e, np.zeros(n), np.zeros((P, n)))
    table = {
        "translation": lambda: g.translation(x[0]), "plane_reflection": lambda: g.hyper_plane_reflection(x[1], d),
        "point_reflection": lambda: g.point_reflection(x[0]), "rotation": lambda: g.euclidean_rotation(spin),
        "motion": lambda: g.decode_motion(first.value), "field": lambda: field(g, first),
        "glide": lambda: getattr(g, pre + "glide_reflection")(x[1] / x[1].norm(), d, fine),
        "velocity": lambda: (lambda q: [q.linear, q.angular, q.scale, q.at(v[3]), q.angular_speed])(g.get_velocity(first, 2)),
        "velocity_body": lambda: (lambda q: [q.linear, q.angular, q.scale])(g.get_velocity(first, 1, True)),
        "align": lambda: getattr(g, pre + "motor_to_align_planes")(x[1] / x[1].norm(), d, x[2] / x[2].norm(), s),
        "bad_glide": lambda: getattr(g, pre + "glide_reflection")(x[1], d, x[2]),
    }
    if n == 2:
        table["turn"] = lambda: g.euclidean_rotation_around_point_2d(x[0], t)
    if n == 3:
        table |= {
            "turn": lambda: g.euclidean_rotation_around_axis_3d(x[0], x[1], t), "screw": lambda: g.screw_motion_3d(x[0], x[1], t, d),
            "half_turn": lambda: getattr(g, pre + "line_reflection_3d")(x[0], x[1]),
            "screw_axis": lambda: (lambda q: [q.angular_velocity, q.pitch, q.axis_point])(g.get_velocity(first, 1)),
        }
    if pga:
        flat = g.flat(x[0], plane, s)
        table |= {
            "point": lambda: g.point(x[0], w), "hyper_plane": lambda: g.hyper_plane(x[1], d, w), "direction": lambda: g.direction(x[1], w),
            "flat": lambda: flat, "line": lambda: g.line(x[0], x[1], w), "from_points": lambda: g.flat_from_points(e, x[0], x[1], x[2]),
            "center": lambda: g.decode_center(flat, x[3]), "center_point": lambda: g.decode_center(g.point(x[0], w)),
            "attitude": lambda: g.decode_attitude(flat), "decode_point": lambda: g.decode_point(g.point(x[0], w)),
            "decode_direction": lambda: g.decode_direction(g.direction(x[1], w)),
            "decode_plane": lambda: list(g.decode_hyper_plane(g.hyper_plane(x[1], d, w))),
            "ideal": lambda: [g.is_ideal(g.direction(v[1])), g.is_ideal(flat.value), g.is_ideal(g.point(v[0]))],
            "no_center": lambda: g.decode_center(g.direction(v[1])),
            "reflect_flat": lambda: g.reflection(flat.value), "reflect_line": lambda: g.reflection(g.line(v[0], v[1])),
            "reflect_ideal": lambda: g.reflection(g.direction(v[1])),
            "plain_attitude": lambda: g.decode_attitude(flat.value), "plain_center": lambda: g.decode_center(flat.value, v[3]),
        }
        if n == 3:
            m = C.VectorTangent(e, np.cross(v[4], v[1]), np.cross(dv[4], v[1]) + np.cross(v[4], dv[1]))
            table |= {"plucker": lambda: g.line_from_plucker(x[1], m, w), "decode_line": lambda: list(g.decode_line_3d(g.line(x[0], x[1], w)))}
    else:
        flat = g.opns_flat(x[0], plane, s)
        circle = g.opns_round(x[0], plane, d, w)
        table |= {
            "transversion": lambda: g.transversion(x[1]), "scaling": lambda: g.scaling(x[0], s), "inversion": lambda: g.spherical_inversion(x[0], s),
            "similitude": lambda: g.euclidean_similitude(turn.with_scaling_factor(s)), "vectors_turn": lambda: g.euclidean_rotation_from_plane_angle(x[1], x[2], t),
            "scale_field": lambda: field(g, g.scaling(x[0], s).compose(first)), "scale_motion": lambda: g.decode_motion(g.scaling(v[0], 1.4).compose(first.value)),
            "no_motion": lambda: g.decode_motion(g.transversion(v[1])),
            "point": lambda: g.point(x[0], w), "hyper_plane": lambda: g.ipns_hyper_plane(x[1], d, w), "sphere": lambda: g.ipns_hyper_sphere(x[0], s, w),
            "direction": lambda: g.opns_direction(plane, s), "flat": lambda: flat, "round": lambda: circle, "pair": lambda: g.opns_round(x[0], line, s, w),
            "flat_points": lambda: g.opns_flat_from_points(e, x[1], x[2], x[3]), "round_points": lambda: g.opns_real_round(e, x[1], x[2], x[3]),
            "pair_points": lambda: g.opns_real_round(e, x[1], x[2]),
            "flat_center": lambda: g.decode_opns_flat_center(flat, x[3]), "flat_attitude": lambda: g.decode_opns_flat_vga_attitude(flat),
            "round_center": lambda: list(g.decode_opns_round_center_and_squared_radius(circle)), "round_attitude": lambda: g.decode_opns_round_vga_attitude(circle),
            "decode_sphere": lambda: list(g.decode_ipns_hyper_sphere_center_and_squared_radius(g.ipns_hyper_sphere(x[0], s, w))),
            "flat_distance": lambda: g.opns_flat_distance_to_point(g.opns_flat(x[0], line, s), x[3]),
            "round_distance": lambda: g.opns_round_distance_to_point(circle, x[3]), "pair_distance": lambda: g.opns_round_distance_to_point(g.opns_round(x[0], line, s, w), x[3]),
        }
        if n == 2:
            table["turn_origin"] = lambda: g.euclidean_rotation_2d(t)
        if n == 3:
            table["turn_origin"] = lambda: g.euclidean_rotation_3d(x[1], t)
    out = run(table)
    print(model, n, [k for k, r in out.items() if isinstance(r, str)])
    cases.append({"name": f"{model}{n}" + ("_far" if far > 1 else ""),
                  "in": {"model": model, "n": n, "v": v, "dv": dv, "numbers": num, "number_rates": dnum}, "out": out})
if __name__ == "__main__":
    write("geometry_calculus", cases)
