// Node tests for the CGA / PGA / Clifford parts of the TypeScript API.
import { test } from "node:test";
import assert from "node:assert/strict";
import { readFile } from "node:fs/promises";
import { initNuga, Cga, Pga, Multivector, AffineSubspace, WittConverter } from "../dist/index.js";

await initNuga(await readFile(new URL("../wasm/nuga_wasm_bg.wasm", import.meta.url)));

const close = (a, b, tol = 1e-10) => {
  assert.equal(a.length, b.length);
  for (let i = 0; i < a.length; i++) assert.ok(Math.abs(a[i] - b[i]) <= tol, `index ${i}: ${a[i]} vs ${b[i]}`);
};

for (const make of [Cga.canonical, Cga.witt]) {
  test(`circle encode/decode (${make.name})`, () => {
    const cga = make(3);
    const plane = cga.attitude([1, 0, 0], [0, 1, 0]);
    const circle = cga.opnsRound([1, 2, 3], plane, 4);
    assert.equal(cga.bladeKind(circle), "round");
    const c = cga.decodeOpns(circle);
    assert.equal(c.kind, "round");
    close(c.center, [1, 2, 3]);
    assert.ok(Math.abs(c.squaredRadius - 4) < 1e-10);
    const pts = c.supportingPoints(16);
    assert.equal(pts.length, 48);
    for (let i = 0; i < 16; i++) {
      const d = Math.hypot(pts[3 * i] - 1, pts[3 * i + 1] - 2, pts[3 * i + 2] - 3);
      assert.ok(Math.abs(d - 2) < 1e-10);
      assert.ok(cga.opnsRoundDistanceToPoint(circle, pts.subarray(3 * i, 3 * i + 3)) < 1e-9);
    }
  });

  test(`conformal maps on point batches (${make.name})`, () => {
    const cga = make(3);
    const pts = [1, 0, 0, 0, 2, 0, 0, 0, 3];
    close(cga.mapPoints(cga.translation([1, 1, 1]), pts), [2, 1, 1, 1, 3, 1, 1, 1, 4]);
    close(cga.mapPoints(cga.scaling(2), pts), [2, 0, 0, 0, 4, 0, 0, 0, 6]);
    // inversion in the unit sphere: p -> p / |p|^2
    close(cga.mapPoints(cga.sphericalInversion([0, 0, 0], 1), pts), [1, 0, 0, 0, 0.5, 0, 0, 0, 1 / 3]);
    close(cga.mapPoints(cga.rotationAroundAxis3d([0, 0, 0], [0, 0, 1], Math.PI / 2), [1, 0, 0]), [0, 1, 0]);
  });
}

test("PGA point and translation", () => {
  const pga = Pga.create(3);
  const p = pga.point([1, 2, 3]);
  assert.equal(p.grade, 3); // a point is the meet of 3 planes (same as NuGApy)
  const t = pga.translation([1, 0, 0]);
  assert.equal(t.spaceDimensions, 4);
});

test("Clifford algebra: e1 e2 e1 e2 = -1 in Cl(2,0)", () => {
  const e1 = Multivector.vector([2, 0], [1, 0]);
  const e2 = Multivector.vector([2, 0], [0, 1]);
  const b = e1.gp(e2);
  close(b.gp(b).coefficients, [-1, 0, 0, 0]);
  close(b.inverse().gp(b).coefficients, [1, 0, 0, 0]);
});

test("affine fit and Witt converter round trip", () => {
  const a = AffineSubspace.fromPoints(2, [0, 0, 1, 1, 2, 2], 1);
  close(a.project([2, 0]), [1, 1]);
  const w = WittConverter.create(2, 1);
  close(w.wittToMetricVector(w.metricToWittVector([1, 2, 3])), [1, 2, 3]);
});
