// Node tests for full multivectors, quaternions and matrix factorizations.
import { test } from "node:test";
import assert from "node:assert/strict";
import { readFile } from "node:fs/promises";
import {
  initNuga, BasisSpecs, Cga, ConformalSpace, DualQuaternion, GeometricAlgebra, interpolateOrthonormalFrames, MapSequence, Matrix,
  Multivector, Outermorphism, Quaternion, Space, VectorFrame, Versor,
} from "../dist/index.js";

await initNuga(await readFile(new URL("../wasm/nuga_wasm_bg.wasm", import.meta.url)));

const close = (a, b, tol = 1e-10) => {
  assert.equal(a.length, b.length);
  for (let i = 0; i < a.length; i++) assert.ok(Math.abs(a[i] - b[i]) <= tol, `index ${i}: ${a[i]} vs ${b[i]}`);
};
const near = (a, b, tol = 1e-10) => close([a], [b], tol);
const R3 = GeometricAlgebra.fromSignature(3);
const quarterTurnZ = [[0, -1, 0], [1, 0, 0], [0, 0, 1]];

test("open-dimensional algebra keeps sparse terms", () => {
  const ga = GeometricAlgebra.open(1);
  assert.equal(ga.dimension, undefined);
  const x = ga.fromTerms({ "": 2, "70,3": 1.5 });
  assert.deepEqual(x.terms, [[[], 2], [[3, 70], -1.5]]);
  close(x.grades(), [0, 2]);
  near(ga.vector([1]).gp(ga.vector([1])).scalarPart, -1);
  assert.throws(() => ga.blade([200]));
  assert.deepEqual(ga.fromTerms([[[0, 0], 1]]).terms, []); // e₁ ∧ e₁ = 0
});

test("products, duals and inverses", () => {
  const a = R3.randomMultivector(1);
  const b = R3.randomMultivector(2);
  const c = R3.randomMultivector(3);
  assert.ok(a.gp(b).gp(c).isClose(a.gp(b.gp(c))));
  assert.ok(a.commutator(b).add(a.antiCommutator(b)).isClose(a.gp(b)));
  assert.ok(a.gp(b).reverse().isClose(b.reverse().gp(a.reverse())));
  assert.ok(a.dual().undual().isClose(a));
  assert.ok(a.evenPart().add(a.oddPart()).isClose(a));
  assert.ok(a.product("lcp", b).isClose(a.lc(b)));
  assert.ok(a.gp(a.inverse()).isClose(R3.scalar(1), 1e-9, 1e-9));
  assert.throws(() => a.product("nope", b), /product/i);
});

test("a non-orthogonal metric", () => {
  const metric = [[2, 1], [1, -1]];
  const ga = GeometricAlgebra.fromMetric(metric);
  assert.equal(ga.isOrthogonal, false);
  near(ga.blade([0]).scalarProduct(ga.blade([1])), 1);
  near(ga.blade([0]).gp(ga.blade([0])).scalarPart, 2);
});

test("versors map vectors like their matrices", () => {
  const rotor = Versor.fromAngle(Math.PI / 2, R3.blade([1, 0]));
  assert.equal(rotor.kind, "rotor");
  close(rotor.mapVector([1, 0, 0]), [0, 1, 0]);
  close(rotor.toMatrix().data, quarterTurnZ.flat());
  close(rotor.inverse().mapVector([0, 1, 0]), [1, 0, 0]);
  close(Versor.fromMatrix(R3, quarterTurnZ).toMatrix().data, quarterTurnZ.flat());
  near(rotor.angleAndPlane().angle, Math.PI / 2);
  close(Versor.between(R3.vector([2, 0, 0]), R3.vector([0, 0, 3])).mapVector([1, 0, 0]), [0, 0, 1]);
  close(Versor.fromBivector(R3.blade([0, 1], 0.3)).toMatrix().data, Space.euclidean(3).bivector([[0, 0.3, 0], [-0.3, 0, 0], [0, 0, 0]]).exp().isometryMatrix().data);
});

test("outermorphisms, projections and reflections", () => {
  const f = Outermorphism.fromMatrix(R3, [[1, 2, 0], [0, 3, 1], [1, 0, 1]]);
  near(f.determinant(), 5);
  const [a, b] = [R3.vector([1, 2, 3]), R3.vector([-1, 0, 2])];
  assert.ok(f.apply(a.op(b)).isClose(f.apply(a).op(f.apply(b))));
  assert.equal(f.compoundMatrix(2).rows, 3);
  close(R3.blade([0, 1]).project(a).vectorPart(3), [1, 2, 0]);
  close(R3.blade([0]).reflect(a).vectorPart(3), [1, -2, -3]);
  close(Versor.from(R3.blade([0])).apply(a).vectorPart(3), [-1, 2, 3]);
});

test("conversions to and from subspaces, bivectors and similitudes", () => {
  const E = Space.euclidean(4);
  const s = E.subspaceFromVectors([[1, 2, 0, 1], [0, 1, 1, 0]], 3);
  const back = Multivector.fromSubspace(s).toSubspace(E);
  assert.ok(back.isSameSubspace(s));
  near(back.weight, s.weight);
  const b = E.randomBivector(4);
  close(Multivector.fromBivector(b).toBivector(E).coefficients.data, b.coefficients.data);
  const m = E.randomSimilitude(3, 5);
  close(Multivector.fromSimilitude(m).toSimilitude(E).isometryMatrix().data, m.isometryMatrix().data);
});

test("frames", () => {
  const f = VectorFrame.fromMatrix(R3, [[1, 1], [0, 2], [0, 1]]);
  assert.equal(f.length, 2);
  const r = f.reciprocal().toMatrix().data;
  const a = f.toMatrix().data;
  close([0, 1, 2, 3].map((k) => [0, 1, 2].reduce((t, i) => t + r[2 * i + (k >> 1)] * a[2 * i + (k & 1)], 0)), [1, 0, 0, 1]);
  close(f.gramSchmidt().gramMatrix().data, [1, 0, 0, 1]);
  close(Space.euclidean(3).reciprocalFrame(f.toMatrix()).data, r);
  // helix (cos t, sin t, t) at t = 0: curvature and torsion are 1/2
  const helix = VectorFrame.fromMatrix(R3, [[0, -1, 0], [1, 0, -1], [1, 0, 0]]);
  close(Array.from(helix.curvatures()).map(Math.abs).map((k) => k / Math.SQRT2), [0.5, 0.5]);
  assert.equal(helix.darbouxBlades().length, 2);
});

test("invariant planes of a bivector", () => {
  const B = GeometricAlgebra.fromSignature(4).fromTerms({ "0,1": 3, "2,3": 1 });
  const planes = B.invariantPlanes();
  close(planes.map((p) => Math.abs(p.weight)).sort(), [1, 3]);
});

test("conformal space", () => {
  const c = ConformalSpace.create(3);
  const s = c.sphere([1, 2, 3], 4);
  close(c.center(s), [1, 2, 3]);
  near(c.squaredRadius(s), 4);
  near(c.squaredDistance(c.point([0, 0, 0]), c.point([1, 2, 2])), 9);
  const circle = c.roundThrough([1, 0, 0], [0, 1, 0], [-1, 0, 0]);
  near(circle.op(c.point([0, -1, 0])).euclideanNorm(), 0);
  assert.ok(c.toOpns(c.toIpns(circle)).isClose(circle));
  assert.throws(() => c.roundThrough([1, 0, 0], [0, 1]));
});

test("basis specifications", () => {
  const text = BasisSpecs.vga(3).toText(R3.fromTerms({ "": 1, "0,1": -2 }));
  assert.match(text, /1/);
  assert.match(text, /2/);
  const point = Multivector.fromSubspace(Cga.canonical(2).point([1, 2]));
  assert.deepEqual(BasisSpecs.cga(4).displayTerms(point), [[[0], 1], [[1], 1], [[2], 2], [[3], 2.5]]);
});

test("quaternions use the convention of LinFloat64Quaternion", () => {
  const q = Quaternion.fromAxisAngle([0, 0, 1], Math.PI / 2);
  close(q.toArray(), [Math.SQRT1_2, 0, 0, -Math.SQRT1_2]);
  close(q.rotate([1, 0, 0, 0, 1, 0]), [0, 1, 0, -1, 0, 0]);
  close(q.toMatrix().data, quarterTurnZ.flat());
  close(Quaternion.fromMatrix(quarterTurnZ).toArray(), q.toArray());
  const { angle, axis } = q.angleAndAxis();
  near(angle, Math.PI / 2);
  close(axis, [0, 0, 1]);
  const p = Quaternion.fromAxisAngle([1, 0, 0], Math.PI / 2);
  close(q.then(p).rotate([1, 0, 0]), p.rotate(q.rotate([1, 0, 0])));
  close(Quaternion.identity().slerp(q, 0.5).toArray(), Quaternion.fromAxisAngle([0, 0, 1], Math.PI / 4).toArray());
  close(Quaternion.between([1, 0, 0], [0, 2, 0]).toArray(), q.toArray());
  assert.throws(() => q.rotate([1, 2]));
});

test("dual quaternions: motions, flats and distances", () => {
  const q = Quaternion.fromAxisAngle([0, 0, 1], Math.PI / 2);
  const m = DualQuaternion.motion([1, 2, 3], q);
  close(m.transformPositions([1, 0, 0, 0, 0, 0]), [1, 3, 3, 1, 2, 3]);
  close(m.toMatrix().data, [0, -1, 0, 1, 1, 0, 0, 2, 0, 0, 1, 3, 0, 0, 0, 1]);
  close(DualQuaternion.fromMatrix(m.toMatrix()).toArray(), m.toArray());
  close(m.log().exp().toArray(), m.toArray());
  close(m.power(0.5).multiply(m.power(0.5)).toArray(), m.toArray());
  close(m.multiply(m.inverse()).toArray(), [1, 0, 0, 0, 0, 0, 0, 0]);
  close(m.translation(), [1, 2, 3]);
  close(DualQuaternion.blend([m, m], [0.5, 0.5]).toArray(), m.toArray());
  const s = DualQuaternion.screw([0, 0, 1], 0.7, 2, [1, 1, 0]).screwParameters();
  near(s.angle, 0.7);
  near(s.pitch, 2);
  const line = DualQuaternion.lineThrough([0, 0, 0], [0, 0, 1]);
  near(DualQuaternion.point([3, 4, 9]).distanceTo(line, "point-line"), 5);
  close(line.meetLineWithPlane(DualQuaternion.plane([0, 0, 1], -2)).position(), [0, 0, 2]);
});

test("matrix factorizations", () => {
  const R = Space.euclidean(5).randomSimilitude(4, 9).isometryMatrix();
  for (const seq of [MapSequence.rotations(R), MapSequence.orthogonal(R), MapSequence.reflections(R)]) close(seq.toMatrix().data, R.data);
  assert.ok(MapSequence.rotations(R).maps().every((m) => m.type === "rotation" && m.u.length === 5 && m.v.length === 5));
  const A = [[2, 1], [0, 3]];
  const s = MapSequence.scalings(A);
  close(s.toMatrix().data, [2, 1, 0, 3]);
  near(s.maps().reduce((d, m) => d * m.factor, 1), 6);
  close(s.inverse().toMatrix().data, [1 / 2, -1 / 6, 0, 1 / 3]);
  const half = interpolateOrthonormalFrames([[1], [0]], [[0], [1]], 0.5);
  close(half.data, [Math.SQRT1_2, Math.SQRT1_2]);
});

test("similarity tests of a space", () => {
  const E = Space.euclidean(3);
  assert.equal(E.isIsometry(quarterTurnZ), true);
  const r = E.similarityRatio(new Matrix(3, 3, Float64Array.from(quarterTurnZ.flat(), (v) => 2 * v)));
  assert.equal(r.isSimilarity, true);
  near(r.squaredScale, 4);
  assert.equal(E.similarityRatio([[1, 1, 0], [0, 1, 0], [0, 0, 1]]).isSimilarity, false);
});
