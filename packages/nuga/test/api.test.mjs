// Node test for the TypeScript API (runs the same WebAssembly that ships to browsers).
import { test } from "node:test";
import assert from "node:assert/strict";
import { readFile } from "node:fs/promises";
import { initNuga, Space, Matrix, checkEquivalence } from "../dist/index.js";

await initNuga(await readFile(new URL("../wasm/nuga_wasm_bg.wasm", import.meta.url)));

const close = (a, b, tol = 1e-12) => {
  assert.equal(a.length, b.length);
  for (let i = 0; i < a.length; i++) assert.ok(Math.abs(a[i] - b[i]) <= tol, `index ${i}: ${a[i]} vs ${b[i]}`);
};

test("rotation in the xy-plane", () => {
  const R3 = Space.euclidean(3);
  const plane = R3.subspace([[1, 0], [0, 1], [0, 0]]);
  const rot = R3.rotation(plane, Math.PI / 2);
  close(rot.mapVector([1, 0, 0]), [0, 1, 0]);
  close(rot.mapVectors([1, 0, 0, 0, 1, 0, 0, 0, 1]), [0, 1, 0, -1, 0, 0, 0, 0, 1]);
  assert.ok(rot.isRotation());
});

test("blades, duals and text", () => {
  const R3 = Space.euclidean(3);
  const a = R3.vector([1, 0, 0]);
  const b = R3.vector([0, 2, 0]);
  const ab = a.op(b);
  assert.equal(ab.grade, 2);
  assert.equal(ab.toString(), "2 <1,2>");
  assert.equal(ab.dual().toString(), "2 <3>"); // matches NuGApy
  close(ab.projectVector([1, 1, 1]), [1, 1, 0]);
});

test("an isometry matrix gives the smallest number of reflections", () => {
  const G = Space.fromSignature(3, 0, 1);
  const translation = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0.5, -2, 1, 1]];
  const s = G.similitudeFromIsometryMatrix(translation);
  assert.equal(s.count, 2);
  close(s.isometryMatrix().data, translation.flat());
});

test("Minkowski boost via bivector exponential", () => {
  const M = Space.fromSignature(1, 1);
  const B = M.bivector([[0, 0.5], [-0.5, 0]]);
  const R = B.expMatrix();
  const v = [1, 0.3];
  const w = R.multiply(Matrix.fromColumns([v])).column(0);
  assert.ok(Math.abs(M.normSquared(v) - M.normSquared(w)) < 1e-12);
  const back = M.bivectorFromRotorMatrix(R);
  close(back.coefficients.data, B.coefficients.data, 1e-12);
});

test("Python equivalence fixtures replay through WebAssembly", async () => {
  const doc = await readFile(new URL("../../../fixtures/equivalence.json", import.meta.url), "utf8");
  const s = checkEquivalence(doc);
  assert.equal(s.passed, s.cases, JSON.stringify(s.failures.slice(0, 5)));
  console.log(`wasm equivalence: ${s.passed}/${s.cases}, median rel err ${s.median_rel_error}`);
});
