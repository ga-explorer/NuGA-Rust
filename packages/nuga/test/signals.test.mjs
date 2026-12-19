// Node tests for the Signals API (batched polar scale-rotations, VV convolution, planar transforms).
import { test } from "node:test";
import assert from "node:assert/strict";
import { readFile } from "node:fs/promises";
import { initNuga, Space, Signals, POLAR_ZERO, POLAR_ALIGNED, POLAR_ANTIPODAL, checkEquivalence } from "../dist/index.js";

await initNuga(await readFile(new URL("../wasm/nuga_wasm_bg.wasm", import.meta.url)));

let seed = 12345;
const rnd = () => ((seed = (seed * 1103515245 + 12345) % 2147483648) / 2147483648) * 2 - 1;
const randn = (m) => Float64Array.from({ length: m }, rnd);
const close = (a, b, tol) => {
  assert.equal(a.length, b.length);
  for (let i = 0; i < a.length; i++) assert.ok(Math.abs(a[i] - b[i]) <= tol, `index ${i}: ${a[i]} vs ${b[i]}`);
};

test("batched scale-rotation equals one NuGA similitude per sample", () => {
  for (const n of [2, 3, 5]) {
    const space = Space.euclidean(n);
    const T = 20, x = randn(T * n), v = randn(T * n);
    const batch = Signals.scaleRotateBatch(x, v, n);
    const pd = Signals.polarDecomposition(x, n);
    const sims = pd.similitudes(space);
    const one = new Float64Array(T * n);
    sims.forEach((s, k) => one.set(s.mapVector(v.subarray(k * n, (k + 1) * n)), k * n));
    close(batch, one, 1e-13);
    close(Signals.mapByReflectionsBatch(pd.reflectionNormals(), 2, pd.magnitudes(), v, n), one, 1e-13);
    sims.forEach((s) => s.dispose());
    pd.dispose();
  }
});

test("degenerate samples and policies", () => {
  const x = [0, 0, 0, 2, 0, 0, -3, 0, 0];
  const pd = Signals.polarDecomposition(x, 3);
  assert.deepEqual(Array.from(pd.status()), [POLAR_ZERO, POLAR_ALIGNED, POLAR_ANTIPODAL]);
  const y = Signals.scaleRotateBatch(x, [0.3, -0.2, 0.9], 3);
  close(y, [0, 0, 0, 0.6, -0.4, 1.8, 0, 0, 0], 1e-15);
  assert.throws(() => Signals.scaleRotateBatch(x, [0.3, -0.2, 0.9], 3, { antipodal: "raise" }), /ValueError/);
  const f = Signals.scaleRotateBatch(x, [0.3, -0.2, 0.9], 3, { antipodal: [0, 0, 1] });
  close(f.subarray(6), [-0.9, -0.6, -2.7], 1e-15);
});

test("VV convolution: direct = FFT = definition; N = 2 is complex convolution", () => {
  const n = 2, T = 200, L = 120, dt = 0.01, x = randn(T * n), h = randn(L * n);
  const a = Signals.vvConvolve(x, h, n, dt, { method: "direct" });
  const b = Signals.vvConvolve(x, h, n, dt);
  assert.equal(b.method, "fft");
  const ref = new Float64Array(T * n);
  for (let k = 0; k < T; k++)
    for (let j = Math.max(0, k - L + 1); j <= k; j++) {
      const [p, q, u, w] = [x[2 * j], x[2 * j + 1], h[2 * (k - j)], h[2 * (k - j) + 1]];
      ref[2 * k] += (p * u - q * w) * dt;
      ref[2 * k + 1] += (p * w + q * u) * dt;
    }
  close(a.y, ref, 1e-12);
  close(b.y, ref, 1e-12);
  close(Signals.vvConvolveAt(x, h, n, dt, [0, 99, 199]), [0, 99, 199].flatMap((k) => [ref[2 * k], ref[2 * k + 1]]), 1e-12);
});

test("planar DFT round trip and sandwich transform", () => {
  const n = 4, T = 64, x = randn(T * n);
  const sp = Signals.planarSpectraDft(x, n, 0.1, -1.7);
  const direct = Signals.planarSpectra(x, n, 0.1, -1.7, sp.omegas);
  close(direct.re, sp.re, 1e-11);
  close(Signals.planarInverseDft(sp.re, sp.im, T, 0.1, -1.7, n), x, 1e-12);
  const R4 = Space.euclidean(4);
  const u = [1, 0, 0, 0], w = [0, 0, 1, 0];
  const plane = R4.subspace([[1, 0], [0, 0], [0, 1], [0, 0]]);
  const F = Signals.sandwichFourierTransform(x, n, 0.1, 0, [...u, ...w], [0.7]);
  const ref = new Float64Array(n);
  for (let k = 0; k < T; k++) {
    const r = R4.rotation(plane, -0.7 * 0.1 * k);
    r.mapVector(x.subarray(k * n, (k + 1) * n)).forEach((v, i) => (ref[i] += v * 0.1));
    r.dispose();
  }
  close(F, ref, 1e-12);
});

test("replays the NuGApy signals fixtures", async () => {
  const doc = await readFile(new URL("../../../fixtures/signals.json", import.meta.url), "utf8");
  const s = checkEquivalence(doc);
  assert.equal(s.passed, s.cases, JSON.stringify(s.failures.slice(0, 3)));
});
