// Node tests for the symmetry-equivariant operators.
import { test } from "node:test";
import assert from "node:assert/strict";
import { readFile } from "node:fs/promises";
import { initNuga, HarmonicSpectrum, Matrix, RotatingFrameOperator, Symmetry, SymmetryGroup } from "../dist/index.js";

await initNuga(await readFile(new URL("../wasm/nuga_wasm_bg.wasm", import.meta.url)));

const close = (a, b, tol = 1e-10) => {
  assert.equal(a.length, b.length);
  for (let i = 0; i < a.length; i++) assert.ok(Math.abs(a[i] - b[i]) <= tol, `index ${i}: ${a[i]} vs ${b[i]}`);
};
const near = (a, b, tol = 1e-10) => close([a], [b], tol);
const T = 24;
const angle = (t, k, h = 1) => 2 * Math.PI * ((h * t) / T - k / 3);
const threePhase = Matrix.from(Array.from({ length: T }, (_, t) => [0, 1, 2].map((k) => Math.cos(angle(t, k)) + 0.3 * Math.sin(angle(t, -k, 5)))));
// A fixed "random" matrix.
const arbitrary = (n) => Array.from({ length: n }, (_, i) => Array.from({ length: n }, (_, j) => Math.sin(3 * i + 7 * j * j + 1)));

test("group average, rho and commutant", () => {
  const g = SymmetryGroup.named("cyclic-channel-shift", 4);
  assert.equal(g.dimension, 4);
  assert.equal(g.commutantDimension(), 4);
  const A = arbitrary(4);
  const C = g.average(A).toArray();
  for (let i = 0; i < 4; i++) for (let j = 0; j < 4; j++) near(C[i][j], C[(i + 1) % 4][(j + 1) % 4]);
  near(g.rho(C), 0);
  assert.ok(g.rho(A) > 0.1 && g.rho(A) <= 1);
  assert.equal(g.commutantBasis().length, 4);
  const same = SymmetryGroup.finite("shift", [[[0, 0, 0, 1], [1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0]]]);
  close(same.average(A).data, g.average(A).data);
  assert.throws(() => SymmetryGroup.named("nope", 3), /unknown symmetry group/);
});

test("Schur types and groups on signals", () => {
  assert.equal(SymmetryGroup.named("special-orthogonal", 3).irreducibleType(), "real");
  assert.equal(SymmetryGroup.named("quarter-turn", 1).irreducibleType(), "complex");
  assert.equal(SymmetryGroup.named("special-unitary", 1).irreducibleType(), "quaternionic");
  const g = SymmetryGroup.named("cyclic-channel-shift", 3);
  assert.equal(g.onSignals(4).commutantDimension(), 12);
  assert.equal(g.onSignals(2, false).commutantDimension(), 12);
});

test("passivity certificate", () => {
  const g = SymmetryGroup.named("cyclic-channel-shift", 3);
  const c = g.certifyPassivity([[2, 0.1, 0], [0, 2, 0], [0, 0, 2.1]]);
  assert.equal(c.certified, true);
  assert.ok(c.lowerBound < c.margin);
  assert.equal(g.certifyPassivity([[-1, 0, 0], [0, -1, 0], [0, 0, -1]]).certified, false);
});

test("sequence transform and joint DFT", () => {
  const balanced = { re: [0, 1, 2].map((k) => Math.cos(-2 * Math.PI * k / 3)), im: [0, 1, 2].map((k) => Math.sin(-2 * Math.PI * k / 3)) };
  const q = Symmetry.sequenceAnalysis(balanced);
  close([0, 1, 2].map((k) => Math.hypot(q.re[k], q.im[k])).sort((a, b) => a - b), [0, 0, Math.sqrt(3)]);
  const back = Symmetry.sequenceSynthesis(q);
  close(back.re, balanced.re);
  close(back.im, balanced.im);
  const s = Symmetry.jointDft(threePhase);
  assert.deepEqual([s.rows, s.cols], [3, T]);
  close(Symmetry.inverseJointDft(s).data, threePhase.data);
});

test("Hilbert transform and analytic signal", () => {
  const h = Symmetry.hilbert(threePhase);
  const z = Symmetry.analyticSignal(threePhase);
  close(z.re, threePhase.data);
  close(z.im, h.data);
  near(h.get(0, 1), Math.sin(angle(0, 1)) - 0.3 * Math.cos(angle(0, -1, 5)));
});

test("fractional DFT and short-time DFT", () => {
  const F = Symmetry.fractionalDft(5, 1);
  near(F.re[6], Math.cos(2 * Math.PI / 5) / Math.sqrt(5));
  near(F.im[6], -Math.sin(2 * Math.PI / 5) / Math.sqrt(5));
  close(Symmetry.fractionalDft(5, 0).re, Matrix.identity(5).data);
  const w = Symmetry.stft(threePhase, new Float64Array(8).fill(1), 8);
  assert.equal(w.cols, 3);
  const energy = (v) => v.reduce((a, b) => a + b * b, 0);
  near(energy(w.re) + energy(w.im), energy(threePhase.data));
});

test("polarization and harmonic spectrum", () => {
  const circle = Symmetry.polarization({ re: [1, 0, 0], im: [0, -1, 0] });
  near(circle.semiMajor, 1);
  near(circle.semiMinor, 1);
  near(Math.min(circle.plusRadius, circle.minusRadius), 0);
  assert.equal(Symmetry.polarization({ re: [1, 0, 0], im: [2, 0, 0] }).isLinear, true);
  for (const plane of ["symmetry", "signal"]) {
    const s = HarmonicSpectrum.analyze(threePhase, plane);
    close(s.reconstruct().data, threePhase.data);
    near(s.energy(), threePhase.data.reduce((a, b) => a + b * b, 0), 1e-9);
    const big = s.components().filter((c) => c.size > 1e-9);
    assert.deepEqual(big.map((c) => c.harmonic).sort(), [1, 5]);
    assert.ok(big.every((c) => c.kind === "circle"));
    if (plane === "symmetry") assert.equal(big[0].sense * big[1].sense, -1);
  }
});

test("steered convolution splits into linear and nonlinear parts", () => {
  const kernel = Matrix.from(Array.from({ length: T }, (_, t) => [Math.exp(-t), 0.2 * Math.exp(-t), 0]));
  const all = Symmetry.steeredConvolution(kernel, threePhase);
  const linear = Symmetry.steeredConvolution(kernel, threePhase, "linear");
  const rest = Symmetry.steeredConvolution(kernel, threePhase, "nonlinear");
  close(all.data, linear.data.map((v, i) => v + rest.data[i]));
});

test("rotating-frame operator", () => {
  const op = RotatingFrameOperator.fromDqGains(T, 2, 3, 3);
  const z = { re: Array.from({ length: T }, (_, t) => Math.cos(t)), im: Array.from({ length: T }, (_, t) => Math.sin(2 * t)) };
  close(op.apply(z).re, z.re.map((v) => 3 * v));
  assert.equal(op.mirrorBin(1), 3);
  near(op.pairRho(1), 0);
  near(op.passivityMargin(), 3);
  assert.ok(RotatingFrameOperator.fromDqGains(T, 2, -1, 1).passivityMargin() < 0);
});

test("symmetry ladder", () => {
  const rungs = Symmetry.classify(Matrix.identity(6));
  assert.ok(rungs.length >= 3);
  for (const r of rungs) near(r.rho, 0);
});
