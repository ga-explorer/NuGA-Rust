// Node tests for the derivatives of functions of multivectors and of the objects of a space.
import { test } from "node:test";
import assert from "node:assert/strict";
import { readFile } from "node:fs/promises";
import { initNuga, Calculus, Cga, GeometricAlgebra, GeometryCalculus, jets, ManifoldPoint, MultivectorJet, Pga, ScalarJet, Space, SpaceCalculus } from "../dist/index.js";

await initNuga(await readFile(new URL("../wasm/nuga_wasm_bg.wasm", import.meta.url)));
const close = (a, b, tol = 1e-10) => {
  assert.equal(a.length, b.length);
  for (let i = 0; i < a.length; i++) assert.ok(Math.abs(a[i] - b[i]) <= tol, `index ${i}: ${a[i]} vs ${b[i]}`);
};
const near = (a, b, tol) => close([a], [b], tol);

test("numbers with derivatives", () => {
  const x = ScalarJet.variable(0.7, 1, 3);
  const y = x.sin().mul(x.exp()).add(2);
  near(y.value, Math.sin(0.7) * Math.exp(0.7) + 2);
  near(y.derivative(1), Math.exp(0.7) * (Math.sin(0.7) + Math.cos(0.7)));
  near(y.derivative(2), 2 * Math.exp(0.7) * Math.cos(0.7));
  near(y.derivative(3), 2 * Math.exp(0.7) * (Math.cos(0.7) - Math.sin(0.7)));
  const [a, b] = [ScalarJet.fromRates(3, [1, 0]), ScalarJet.fromRates(4, [0, 1])];
  close(jets.atan2(b, a).rates, [-4 / 25, 3 / 25]);
  close(jets.div(1, a).rates, [-1 / 9, 0]);
  assert.equal(jets.sqrt(9), 3);
  near(jets.dot([a, b], [2, 3]).value, 18);
});

test("the vector derivative of functions of multivectors", () => {
  const ga = GeometricAlgebra.fromSignature(3);
  const x = ga.vector([1, 2, 2]);
  close(Calculus.gradient((x) => x.norm(), x).toArray(), x.times(1 / 3).toArray());
  // ∂x = n, ∂(1/|x|³ x) = 0, and the Laplacian of |x|² is 2n.
  near(Calculus.vectorDerivative((x) => x, x).toArray()[0], 3);
  close(Calculus.vectorDerivative((x) => x.times(x.norm().pow(-3)), x).toArray(), new Array(8).fill(0));
  near(Calculus.laplacian((x) => x.normSquared(), x).toArray()[0], 6);
  const A = ga.vector([0.2, -1, 0.5]);
  const d = Calculus.differential((x) => x.gp(x).gp(A), x, A);
  close(d.toArray(), A.gp(x).add(x.gp(A)).gp(A).toArray());
  const second = Calculus.differential((x) => x.gp(x), x, A, 2);
  close(second.toArray(), A.gp(A).times(2).toArray());
  close(Calculus.adjoint((x) => x.times(3), x, A).toArray(), A.times(3).toArray());
});

test("curvature of a torus", () => {
  const ga = GeometricAlgebra.fromSignature(3);
  const e = [0, 1, 2].map((i) => ga.blade([i]));
  const torus = ([u, v]) => {
    const r = v.cos().add(3);
    return MultivectorJet.combination([r.mul(u.cos()), r.mul(u.sin()), v.sin()], e);
  };
  const p = ManifoldPoint.fromParametrization(torus, [0.4, 0.9]);
  const k = Array.from(p.principalCurvatures(), Math.abs).sort((a, b) => a - b);
  close(k, [Math.cos(0.9) / (3 + Math.cos(0.9)), 1]);
  near(p.scalarCurvature() / 2, Math.cos(0.9) / (3 + Math.cos(0.9)));
});

test("derivatives of functions of vectors, blades and versors", () => {
  const s = Space.euclidean(3);
  const a = [0.3, -0.2, 0.9];
  const jac = SpaceCalculus.jacobian(s, (x) => x.normSquared(), [1, 2, 3]);
  close(jac.data, [2, 4, 6]);
  close(SpaceCalculus.gradient(s, (x) => x.innerProduct(a), [1, 2, 3]), a);
  const B = s.bivector([[0, 1, 0], [-1, 0, 0], [0, 0, 0]]);
  const V = SpaceCalculus.jacobian(s, (b) => b.exp().mapVector(a), B);
  assert.equal(V.rows, 3);
  assert.equal(V.cols, 3);
  // The gradient of the distance to a subspace points along the geodesic.
  const [U, W] = [s.subspace([[1], [0], [0]]), s.subspace([[1], [1], [0]])];
  const g = SpaceCalculus.gradient(s, (x) => x.geodesicDistance(W), U);
  near(Math.hypot(...g), 1);
  const log = SpaceCalculus.geodesicLogarithm(U, W);
  near(SpaceCalculus.geodesicExponential(U, log).geodesicDistance(W), 0, 1e-7);
});

test("points and motions with rates", () => {
  for (const space of [Pga.create(3), Cga.canonical(3)]) {
    const c = space instanceof Pga ? GeometryCalculus.pga(space, 1) : GeometryCalculus.cga(space, 1);
    const angle = ScalarJet.fromRates(0.5, [1]);
    const m = c.rotationAroundAxis3d([1, 0, 0], [0, 0, 1], angle);
    const p = c.decodePoint(m.mapSubspace(c.point([2, 0, 5])));
    close(p.value, [1 + Math.cos(0.5), Math.sin(0.5), 5]);
    close(p.derivative(), [-Math.sin(0.5), Math.cos(0.5), 0]);
  }
});
