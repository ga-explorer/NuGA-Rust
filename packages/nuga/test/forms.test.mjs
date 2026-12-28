// Node tests for derivatives of derivatives, integrals, and alternating and differential forms.
import { test } from "node:test";
import assert from "node:assert/strict";
import { readFile } from "node:fs/promises";
import {
  initNuga, AlternatingForm, BilinearForm, Calculus, DifferentialForm, GeometricAlgebra, IntegrationDomain, MultivectorJet, Space,
} from "../dist/index.js";

await initNuga(await readFile(new URL("../wasm/nuga_wasm_bg.wasm", import.meta.url)));
const near = (a, b, tol = 1e-10) => assert.ok(Math.abs(a - b) <= tol * (1 + Math.abs(b)), `${a} vs ${b}`);
const same = (a, b, tol = 1e-10) => assert.ok(a.subtract(b).euclideanNorm() <= tol * (1 + b.euclideanNorm()), `${a.toArray()} vs ${b.toArray()}`);
const ga = GeometricAlgebra.fromSignature(3);
const e = [0, 1, 2].map((i) => ga.blade([i]));
const zero = ga.scalar(0);
const sum = MultivectorJet.combination;
const TAU = 2 * Math.PI;
const sphere = (r) => IntegrationDomain.fromParametrization(
  ([t, p]) => sum([t.sin().mul(p.cos()).mul(r), t.sin().mul(p.sin()).mul(r), t.cos().mul(r)], e), [[0, Math.PI], [0, TAU]], { periodic: [false, true] });

test("derivatives of functions with derivatives", () => {
  const A = ga.multivector([0.3, -1, 0.2, 0.7, 1.1, -0.4, 0.6, 0.9]);
  const x = ga.vector([0.4, -1.2, 0.8]);
  const f = (y) => y.gp(A).gp(y).add(sum([y.get(0).sin()], [A]));
  same(Calculus.curl((y) => Calculus.curl(f, y), x), zero);
  same(Calculus.vectorDerivative((y) => Calculus.vectorDerivative(f, y), x), Calculus.laplacian(f, x));
  same(Calculus.divergence((y) => Calculus.gradient((z) => z.normSquared().pow(2), y), x), ga.scalar(20 * x.normSquared()));
  // The derivative by y must not mix with the derivative by z.
  same(Calculus.differential((y) => Calculus.differential((z) => y.gp(z).gp(y), y.constantLike(A), x), x, A), A.gp(x).gp(x).add(x.gp(x).gp(A)));
  assert.throws(() => Calculus.differential((y) => Calculus.differential((z) => y.gp(z), A, x), x, A), /Pass the point as a jet/);
});

test("sizes, moments and boundaries", () => {
  const s = sphere(2);
  near(s.measure([12, 1]), 16 * Math.PI, 1e-12);
  assert.ok(s.directedMeasure().euclideanNorm() < 1e-12);
  const m = s.cone(ga.vector([0, 0, 5])).moments({ signed: true, order: [3, 12, 2] });
  near(m.mass, 32 / 3 * Math.PI, 1e-12);
  near(m.inertia(Space.euclidean(3)).quadratic([0, 0, 1]), 0.4 * m.mass * 4, 1e-11);
  const corners = Array.from({ length: 8 }, (_, i) => [i >> 2, (i >> 1) & 1, i & 1]);
  const quads = [[0, 1, 3, 2], [4, 6, 7, 5], [0, 4, 5, 1], [2, 3, 7, 6], [0, 2, 6, 4], [1, 5, 7, 3]];
  const cube = IntegrationDomain.mesh(ga, corners, quads.flatMap(([a, b, c, d]) => [[a, b, c], [a, c, d]]));
  assert.equal(cube.boundary(), null);
  const inside = cube.cone(ga.vector([3, -1, 0.4])).moments({ signed: true });
  near(inside.mass, 1);
  same(inside.centroid, ga.vector([0.5, 0.5, 0.5]));
  near(inside.secondMoment(zero).get(0, 0), 1 / 3);
  near(cube.moments({ density: (x) => x.scalarProduct(e[0]) }).mass, 3);
  const path = IntegrationDomain.polyline([zero, e[0], e[0].add(e[1])]);
  assert.deepEqual([path.measure(), path.count, path.dimension], [2, 2, 1]);
  same(path.boundary().integrateDirected((x, d) => x.gp(d)), e[0].add(e[1]));
  near(IntegrationDomain.box(e[0], [e[0].times(2), e[1]]).sub(IntegrationDomain.simplex([zero, e[0], e[1]])).measure(), 2.5);
  const r = IntegrationDomain.curve((t) => sum([t], [e[0]]), 0, 1).integrateAdaptive((x) => Math.sqrt(x.vectorPart()[0]), { relativeTolerance: 1e-8 });
  assert.ok(r.converged && r.evaluations > 8);
  near(r.value, 2 / 3, 1e-8);
  assert.throws(() => path.integrate(() => { throw new Error("no value here"); }), /no value here/);
  assert.throws(() => IntegrationDomain.box(zero, [e[0]]).measure([1, 2]), /order/);
});

test("alternating forms", () => {
  const [a, b] = [AlternatingForm.linear(ga, [1, 2, 3]), AlternatingForm.linear(ga, [0, -1, 4])];
  const [u, v] = [[0.5, 1, 0], [2, 0, -1]];
  near(a.wedge(b).evaluate(u, v), a.evaluate(u) * b.evaluate(v) - a.evaluate(v) * b.evaluate(u));
  near(a.wedge(b).evaluate(ga.vector(u).op(ga.vector(v))), a.wedge(b).evaluate(u, v));
  near(a.wedge(b).interior(ga.vector(u)).evaluate(v), a.wedge(b).evaluate(u, v));
  const plane = GeometricAlgebra.fromSignature(2);
  near(a.pullBack([[1, 0], [2, 1], [0, 3]], plane).evaluate([1, 1]), a.evaluate([1, 3, 3]));
  same(a.wedge(b.hodgeDual()).components, AlternatingForm.volume(ga).times(a.innerProduct(b)).components);
  same(AlternatingForm.fromMultivector(a.toMultivector(), 1).components, a.components);
  near(AlternatingForm.coordinate(ga, 2, 0).get(0, 2), -1);
  const skew = AlternatingForm.fromBilinear(BilinearForm.fromMatrix(Space.euclidean(3), [[1, 2, 0], [0, 1, 0], [0, 0, 1]]));
  near(skew.toBilinear(Space.euclidean(3)).matrix.get(0, 1), 1);
  // In PGA the values and the pullback work, and the conversion to a vector does not exist.
  const line = AlternatingForm.linear(GeometricAlgebra.fromSignature(2, 0, 1), [1, 2, 3]);
  near(line.evaluate([1, 1, 1]), 6);
  assert.throws(() => line.toMultivector(), /degenerate/);
});

test("differential forms", () => {
  const w = DifferentialForm.fromComponents(ga, 1, [[[0], (x) => x.get(1).mul(x.get(2))], [[1], (x) => x.get(0).sin()], [[2], 2]]);
  const x = ga.vector([0.3, -0.7, 1.4]);
  const d = w.exteriorDerivative();
  near(d.at(x).get(0, 1), Math.cos(0.3) - 1.4);
  assert.ok(d.exteriorDerivative().at(x).components.euclideanNorm() < 1e-14);
  const patch = IntegrationDomain.fromParametrization(([s, t]) => sum([s, t.add(s.mul(s)), s.mul(t).sin()], e), [[0, 1], [0, 1]]);
  near(d.integrate(patch), w.integrate(patch.boundary()));
  near(d.integrate(patch.reversed()), -d.integrate(patch));
  assert.ok(d.isClosed([x]) && !w.isClosed([x]));
  same(d.potential(e[0]).exteriorDerivative().at(x).components, d.at(x).components);
  same(w.laplacian().at(x).components, Calculus.laplacian((y) => w.componentsAt(y), x));
  same(w.codifferential().at(x).components, Calculus.divergence(w.toField(), x).times(-1));
  same(w.wedge(w).at(x).components, zero);
  same(w.interior(e[0]).at(x).components, ga.scalar(-0.7 * 1.4));
  near(DifferentialForm.flux(ga, (x) => x).integrate(sphere(1), [12, 1]), 4 * Math.PI);
  // The work of a central field is the difference of the potential.
  const work = DifferentialForm.fromField(ga, 1, (x) => x.times(x.norm().pow(-3)).times(-1));
  const path = IntegrationDomain.curve((t) => sum([t.add(1).mul(t.cos()), t.add(1).mul(t.sin()), t.mul(t)], e), 0, 3);
  const r = work.integrateAdaptive(path);
  assert.ok(r.converged);
  near(r.value, 1 / Math.sqrt(97) - 1);
  // Polar coordinates: the pullback of dx ∧ dy is r dr ∧ dφ.
  const plane = GeometricAlgebra.fromSignature(2);
  const polar = (q) => sum([q.get(0).mul(q.get(1).cos()), q.get(0).mul(q.get(1).sin())], [plane.vector([1, 0]), plane.vector([0, 1])]);
  near(DifferentialForm.coordinate(plane, 0, 1).pullBack(polar, plane).at(plane.vector([3, 0.4])).get(0, 1), 3);
  assert.throws(() => w.integrate(patch), /degree/);
});
