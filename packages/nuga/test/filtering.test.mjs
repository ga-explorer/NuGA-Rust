// Node tests for the Kalman filters.
import { test } from "node:test";
import assert from "node:assert/strict";
import { readFile } from "node:fs/promises";
import {
  initNuga, AveragedFilterReport, Cga, Covariance, Filtering, FilterStep, fitNoise, Gaussian, InertialFilter, jets, KalmanFilter, LinearKalmanFilter, Matrix, ModeDecomposition, MotorFilter,
  MotorStates, NoiseEstimate, ObjectFit, Pga, PolyphaseTracker, RotatingFrameFilter, RoundFilter, Space, StabilityMargin, States, StateSpaceModel, SteadyResponse, SubspaceMotionFilter,
  SymmetricKalmanFilter, SymmetryGroup, TransformationFit, UpdateGeometry, uncertainEllipse,
} from "../dist/index.js";

await initNuga(await readFile(new URL("../wasm/nuga_wasm_bg.wasm", import.meta.url)));
const close = (a, b, tol = 1e-10) => {
  assert.equal(a.length, b.length);
  for (let i = 0; i < a.length; i++) assert.ok(Math.abs(a[i] - b[i]) <= tol, `index ${i}: ${a[i]} vs ${b[i]}`);
};
const near = (a, b, tol) => close([a], [b], tol);
/** Repeatable normal random numbers. */
const random = (seed) => {
  const u = () => ((seed = (Math.imul(seed, 1664525) + 1013904223) >>> 0) + 0.5) / 2 ** 32;
  return () => Math.sqrt(-2 * Math.log(u())) * Math.cos(2 * Math.PI * u());
};
const F = [[1, 0.1], [0, 1]];
const H = [[1, 0]];

test("covariances", () => {
  const p = Covariance.from([[4, 1], [1, 2]]);
  close(p.matrix.data, [4, 1, 1, 2]);
  close(p.map([[1, 1]]).matrix.data, [8]);
  close(Covariance.fromBlade(p.toBlade()).matrix.data, [4, 1, 1, 2]);
  near(p.normalizedSquare([1, 0]), 2 / 7);
  near(p.distance(p.map([[2, 0], [0, 2]])), Math.log(4) * Math.SQRT2);
  close(Covariance.join(p, Covariance.from(3)).block(0, 2).matrix.data, [4, 0, 0, 3]);
  assert.equal(Covariance.unknown(2).isFinite, false);
  assert.equal(Covariance.unknownIn([[1], [0]]).unknownDirections.cols, 1);
});

test("the linear filter, its geometry and the smoother", () => {
  const f = new LinearKalmanFilter([1, 0], [2, 1], { history: true });
  const g = new UpdateGeometry([1, 0], [2, 1], [1.6], H, 0.5);
  const r = f.update([1.6], [1, 0], 0.5);
  near(r.innovation[0], 0.6);
  close(f.mean, [1 + (0.6 * 2) / 2.5, 0]);
  close(g.estimate, f.mean);
  close(g.covariance.matrix.data, f.covariance.matrix.data);
  const E = g.errorVectors;
  close(E.multiply(E.transpose()).data, f.covariance.matrix.data);
  near(g.logLikelihood, r.logLikelihood);
  for (let k = 0; k < 5; k++) {
    f.predict(F, 0.01);
    f.update([1.5 + 0.1 * k], H, 0.5);
  }
  const s = f.smooth();
  assert.equal(s.length, 6);
  close(s[5].mean, f.mean);
  assert.ok(s[0].covariance.deviations[1] < 1);
  // Nothing known at the start.
  const u = new LinearKalmanFilter([0, 0], Covariance.unknown(2));
  u.update([3], H, 1);
  u.predict(F, 0);
  u.update([3.2], H, 1);
  close(u.mean, [3.2, 2], 1e-9);
});

test("the steady state", () => {
  const step = new FilterStep([[1]], 1, [[1]], 1);
  const s = step.steadyState();
  const golden = (1 + Math.sqrt(5)) / 2;
  near(s.prediction.matrix.data[0], golden);
  near(s.gain.data[0], golden / (golden + 1));
  near(s.closedLoop.data[0], 1 - golden / (golden + 1));
  assert.ok(s.isStable);
  close(Covariance.fromBlade(step.apply(Covariance.from(1).toBlade(), 60)).matrix.data, s.prediction.matrix.data);
  const r = new SteadyResponse(new FilterStep([[0.9]], 0.2, [[1]], 1));
  const w = Filtering.scalarWienerFilter(0.9, 0.2, 1, 16);
  for (let k = 0; k < 16; k++) near(r.at((2 * Math.PI * k) / 16, "smoother").re[0], w.gain[k]);
  const a = Filtering.observabilityAngles([[1, 0], [0, 2]], H);
  near(a[0], 0);
});

test("a filter with one small filter for each mode", () => {
  const modes = new ModeDecomposition(SymmetryGroup.named("dihedral", 6));
  assert.deepEqual(modes.modes.map((m) => m.type), modes.modes.map(() => "real"));
  assert.equal(modes.modes.reduce((n, m) => n + m.multiplicity * m.dimension, 0), 6);
  const ring = (a, b) => Array.from({ length: 6 }, (_, i) => Array.from({ length: 6 }, (_, j) => ((i - j + 6) % 6 === 0 ? a : [1, 5].includes((i - j + 6) % 6) ? b : 0)));
  const args = [ring(0.8, 0.05), ring(0.3, 0.1), ring(1, 0.2)];
  const [f, g] = [new SymmetricKalmanFilter(modes, new Array(6).fill(0), 1), new LinearKalmanFilter(new Array(6).fill(0), 1)];
  for (let k = 0; k < 4; k++) {
    const y = Array.from({ length: 6 }, (_, i) => Math.sin(i * k + 1));
    for (const x of [f, g]) {
      x.predict(args[0], args[1]);
      x.update(y, args[2], 0.4);
    }
  }
  close(f.mean, g.mean);
  close(f.covariance.matrix.data, g.covariance.matrix.data);
  near(f.logLikelihood, g.logLikelihood);
  assert.equal(f.modeCovariances().length, modes.count);
  const steady = Filtering.symmetricSteadyState(modes, args[0], args[1], args[2], 0.4);
  close(steady.gain.data, new FilterStep(args[0], args[1], args[2], 0.4).steadyState().gain.data);
  const group = SymmetryGroup.named("cyclic-channel-shift", 3);
  const eye = Matrix.identity(3);
  const report = new AveragedFilterReport(group, group, eye, 0.1, eye, [0.5, 1, 2]);
  assert.ok(report.loss > 0 && report.loss < 0.5);
  close([report.actual, report.averaged].map((c) => c.matrix.data.reduce((s, x, i) => s + (i % 4 ? 0 : x), 0)).map((x, _, a) => x / a[0]), [1, 1]);
});

test("filters for vectors, versors, subspaces and products", () => {
  // The numbers of a linear problem, by a function.
  const f = new KalmanFilter(new Gaussian(States.vectors(2), [1, 0], [2, 1]));
  const g = new LinearKalmanFilter([1, 0], [2, 1]);
  f.predict(([p, v]) => [jets.add(p, jets.mul(v, 0.1)), v], 0.01);
  g.predict(F, 0.01);
  f.updateNumbers(([p]) => p, [1.4], 0.5);
  g.update([1.4], H, 0.5);
  close(f.estimate.mean, g.mean);
  close(f.estimate.covariance.matrix.data, g.covariance.matrix.data);
  const q = new KalmanFilter(f.estimate);
  q.predictWith((x) => ({ state: [x[0] + 0.1 * x[1], x[1]], derivative: F, noise: 0.01 }));
  f.predict(([p, v]) => [p.add(v.mul(0.1)), v], 0.01, "unscented");
  close(q.estimate.covariance.matrix.data, f.estimate.covariance.matrix.data);
  // A range, with all modes.
  for (const mode of ["iterated", "single_step", "unscented", "quadrature-5"]) {
    const r = new KalmanFilter(new Gaussian(States.vectors(2), [3, 4], 0.1), { mode });
    r.updateNumbers(([x, y]) => jets.sqrt(x.mul(x).add(y.mul(y))), [5.2], 0.01);
    near(Math.hypot(...r.estimate.mean), 5.18, 0.02);
  }
  // An attitude with a drifting angle velocity as a product.
  const space = Space.euclidean(3);
  const states = States.product(States.versors(space), States.vectors(1));
  assert.equal(states.dimension, 4);
  const start = states.moveBy([space.identity(), [0]], [0.2, 0, 0, 1]);
  close(start[1], [1]);
  const h = new KalmanFilter(new Gaussian(states, start, 0.1));
  const target = start[0].mapVector([1, 0, 0]);
  h.updateNumbers(([r, b]) => [...r.mapVector([1, 0, 0]).components(), b[0]], [...target, 2], 0.01);
  near(h.estimate.mean[1][0], 1 + 0.1 / 0.11);
  close(h.estimate.mean[0].mapVector([1, 0, 0]), target, 1e-9);
  // A line that some vectors are close to.
  const lines = States.subspaces(space, 1);
  const l = new KalmanFilter(new Gaussian(lines, space.subspace([[1], [0], [0]]), 1));
  l.updateState((x) => x, new Gaussian(lines, space.subspace([[1], [0.2], [0]]), 1));
  near(l.estimate.mean.geodesicDistance(space.subspace([[1], [0], [0]])), Math.atan(0.2) / 2, 1e-9);
});

test("the pose filter", () => {
  const next = random(5);
  const c = 0.6;
  for (const states of [MotorStates.pga(Pga.create(3)), MotorStates.cga(Cga.canonical(3), "rigid", "world")]) {
    const truth = states.encode([[Math.cos(c), -Math.sin(c), 0], [Math.sin(c), Math.cos(c), 0], [0, 0, 1]], [1, -2, 0.5]);
    const markers = [[1, 0, 0], [0, 1, 0], [-1, 0, 0], [0, 0, 1]];
    const R = states.decode(truth).rotation.toArray();
    const seen = markers.map((p) => R.map((r, i) => r[0] * p[0] + r[1] * p[1] + r[2] * p[2] + [1, -2, 0.5][i] + 0.01 * next()));
    const f = new MotorFilter(states, states.encode(null, [0, 0, 0]), states.covariance(3, 1.5), { history: true });
    const u = f.updatePoints(markers, seen, 1e-4);
    assert.ok(u.isConverged && u.isAccepted);
    assert.ok(f.normalizedErrorSquared(truth) < 20);
    f.predictVelocity(states.change([1, 0, 0], [0, 0, 0.2]), 0.1, 1e-6);
    assert.equal(f.smooth().length, 2);
    const v = f.updateNumbers(() => [0], [0], 1);
    assert.ok(v.isAccepted);
    assert.equal(f.sample(1, 3).length, 3);
  }
  const flat = MotorStates.pga(Pga.create(2));
  const s = flat.poseSymmetry([[1, 0], [-1, 0], [0, 1], [0, -1]]);
  assert.equal(s.order, 8);
  assert.equal(s.pattern[0][1], false);
  near(s.defect([1, 1, 2]), 0);
});

test("inertial navigation", () => {
  let x = { rotation: Matrix.identity(3), velocity: [1, 0, 0], position: [0, 0, 0] };
  const f = new InertialFilter({ ...x, covariance: 1e-4 });
  for (let k = 0; k < 10; k++) {
    x = Filtering.inertialStep(x, [0, 0, 0.3], [0, 0, 9.81], 0.1);
    f.predict([0, 0, 0.3], [0, 0, 9.81], 0.1, 1e-8);
  }
  close(f.position, x.position);
  close(x.position, [1, 0, 0]);
  f.updatePosition([1.1, 0, 0], 1e-6);
  near(f.position[0], 1.1, 1e-3);
  const i = f.addLandmark([1, 2, 3], 0.01);
  f.updateLandmarks([i], [[1, 2, 3]], 0.01);
  assert.equal(f.landmarks.rows, 1);
});

test("turning subspaces and circles", () => {
  const s = Space.euclidean(2);
  const f = new SubspaceMotionFilter(s.subspace([[1], [0]]), s.bivector([[0, 0], [0, 0]]), [0.1, 4], { history: true });
  for (let k = 1; k <= 40; k++) {
    f.predict(0.05, 1e-4);
    f.updateVectors([[Math.cos(0.05 * k), Math.sin(0.05 * k)]], 1e-4);
  }
  near(Math.abs(f.estimate.velocity.coefficients.get(0, 1)), 1, 0.02);
  assert.equal(f.smooth().length, 41);
  const c = new RoundFilter(Cga.canonical(2), { center: [0.2, 0], radius: 1.5 }, 1);
  const points = Array.from({ length: 12 }, (_, k) => [1 + 2 * Math.cos(k), -1 + 2 * Math.sin(k)]);
  c.updatePoints(points, 1e-6);
  close(c.center, [1, -1], 1e-4);
  near(c.radius, 2, 1e-4);
  const fit = ObjectFit.round(points, 2, 2);
  close(fit.center, [1, -1]);
  near(fit.radius, 2);
});

test("polyphase signals", () => {
  const next = random(3);
  const w = 2 * Math.PI * 50.2;
  const t = new PolyphaseTracker(5000, 50, 3, 0.02 ** 2, { components: [{ sequence: 2 }, { sequence: 1 }], amplitudeNoise: 0.02, unknownFrequency: { deviation: 1, noise: 0.05 } });
  let e;
  for (let k = 0; k < 1500; k++) {
    const a = (w * k) / 5000;
    e = t.update([0, 1, 2].map((p) => Math.cos(a - (2 * Math.PI * p) / 3) + 0.2 * Math.cos(a + (2 * Math.PI * p) / 3) + 0.02 * next()));
  }
  assert.ok(e.isAccepted);
  near(t.estimate.frequencies[0], 50.2, 0.05);
  const ratio = t.estimate.amplitudes[1] / t.estimate.amplitudes[0];
  near(ratio, 0.2, 0.02);
  const el = t.estimate.ellipse();
  near(el.semiMinor / el.semiMajor, 0.8 / 1.2, 0.03);
  assert.equal(el.normal.length, 3);
  const line = uncertainEllipse({ re: [2, 0, 0], im: [0, 1, 0] }, 1e-4);
  near(line.semiMajor, 2);
  const r = new RotatingFrameFilter([0, 0], 1, new FilterStep(Matrix.identity(2), 0.1, Matrix.identity(2), 1), 0.3, 2);
  r.predict();
  r.update([1, 0]);
  close(r.estimate.mean, [1.1 / 2.1, 0]);
  const parts = Filtering.mirrorParts([[3, 0], [0, 1]]);
  close(parts.complexLinear.data, [2, 0, 0, 2]);
  close(parts.mirror.data, [1, 0, 0, -1]);
});

test("passivity, margins, tests and motions between points", () => {
  const m = new StateSpaceModel([[0.5]], [[1]], [[1]], [[1]]);
  const p = m.passivity();
  near(p.margin, 1 - 1 / 1.5);
  near(m.response(Math.PI).re[0], 1 - 1 / 1.5);
  assert.ok(p.isPassive);
  const margin = new StabilityMargin([[-1, 100], [0, -1]], false);
  assert.ok(margin.isStable && margin.margin < 0.02 && margin.eigenvalueMargin > 0.99);
  assert.ok(margin.certifies([[0.005, 0], [0, 0.005]]));
  const next = random(9);
  const modes = new ModeDecomposition(SymmetryGroup.named("cyclic-channel-shift", 3));
  const samples = Array.from({ length: 400 }, () => [next(), next(), next()]);
  assert.ok(modes.test(samples).pValue > 0.01);
  assert.ok(modes.test(samples.map(([a, b, c]) => [a, 1.5 * b, c])).pValue < 1e-6);
  near(modes.defect(modes.estimateCovariance(samples)), 0);
  new StabilityMargin([[-1, 0.1, 0.1], [0.1, -1, 0.1], [0.1, 0.1, -1]], false, modes);
  const space = Pga.create(2);
  const states = MotorStates.pga(space);
  const fit = TransformationFit.pga(space).points([[0, 0], [1, 0], [0, 1]], [[2, 1], [2, 2], [1, 1]]);
  near(fit.error, 0);
  close(states.decode(fit.transformation).translation, [2, 1]);
  const c = Filtering.checkConsistency([2.1, 1.7, 2.4, 1.9], 8);
  assert.ok(c.isConsistent);
  near(Filtering.chiSquaredQuantile(0.95, 2), -2 * Math.log(0.05));
});

const shared = JSON.parse(await readFile(new URL("../../../fixtures/reference-values.json", import.meta.url)));

test("robust updates", () => {
  const { h, z, r, points, seen, start } = shared["filter-robust"].Inputs;
  const out = shared["filter-robust"].Outputs;
  const pga = Pga.create(3);
  const s = MotorStates.pga(pga);
  for (const [name, loss] of [["huber", { kind: "huber" }], ["student", { kind: "student", degreesOfFreedom: 3 }]]) {
    const f = new LinearKalmanFilter([0, 0, 0], Covariance.unknown(3), { loss: { ...loss, groupSize: 2 } });
    const u = f.update(z[0], h, r);
    close(f.mean, out[`${name}_unknown_mean`][0]);
    close(u.weights, out[`${name}_unknown_weights`][0]);
    near(u.logLikelihood, out[`${name}_unknown_likelihood`][0][0]);
    const g = new MotorFilter(s, s.changeVersor(start[0]), 1, { loss });
    close(g.updatePoints(points, seen, 0.01, "body").weights, out[`${name}_pose_weights`][0]);
    // The same filter for any states, with a function of its own.
    const k = new KalmanFilter(new Gaussian(States.vectors(3), [0, 0, 0], Covariance.unknown(3)));
    const product = (x) => h.map((row) => row.slice(1).reduce((sum, a, i) => sum.add(x[i + 1].mul(a)), x[0].mul(row[0])));
    k.updateNumbers(product, z[0], r, { loss: { ...loss, groupSize: 2 } });
    close(k.estimate.mean, f.mean, 1e-8);
  }
  assert.throws(() => new LinearKalmanFilter([0], 1, { gate: 0.99, loss: { kind: "huber" } }), /not both/);
  assert.throws(() => new LinearKalmanFilter([0], 1).update([1], [1], 0, { kind: "huber" }), /exact/);
});

test("estimated noise", () => {
  const { z, g, points, seen } = shared["noise-estimation"].Inputs;
  const out = shared["noise-estimation"].Outputs;
  const create = () => [new NoiseEstimate(2, [[0.3, 0.1], [0.1, 0.2]]), new NoiseEstimate(2, 0.5, { structure: "diagonal" })];
  const run = (q, r) => {
    const f = new LinearKalmanFilter([0, 0], Covariance.unknown(2));
    for (const row of z) {
      f.predict([[0.9, 0], [0, 0.9]], q.through(g));
      f.update(row, [[1, 0], [0, 1]], r);
    }
    return f;
  };
  let [q, r] = create();
  near(run(q, r).logLikelihood, out.normal_likelihood[0][0], 1e-9);
  close(q.matrix.data, out.normal_process.flat());
  [q, r] = create();
  const fit = fitNoise(() => run(q, r), [q, r]);
  assert.ok(fit.isConverged && !q.isFixed);
  near(fit.filter.logLikelihood, out.fit_likelihood[0][0], 1e-9);
  close(r.matrix.data, out.fit_sensor.flat());
  close([...q.varianceDeviations, ...r.varianceDeviations], out.fit_deviations[0]);
  assert.throws(() => fitNoise(() => new LinearKalmanFilter([0], 1), [q]), /does not use/);

  const s = MotorStates.pga(Pga.create(3));
  const [steps, sensor] = [new NoiseEstimate(6, 0.01, { structure: "scale" }), new NoiseEstimate(3, 0.01, { structure: "diagonal", confidence: 2, memory: 30 })];
  const f = new MotorFilter(s, s.changeVersor([0, 0, 0, 0, 0, 0]), 0.1);
  for (let k = 0; k < 6; k++) {
    f.predictVelocity(s.change([0.1, 0, 0]), 1, steps);
    f.updatePoints(points, points.map((p, i) => p.map((x, j) => x + seen[4 * k + i][j])), sensor, "body");
  }
  close(f.pose.translation, out.iterated_translation[0]);
  const m = sensor.matrix.data;
  close([m[0], m[4], m[8]], out.iterated_sensor[0]);

  const ring = SymmetryGroup.finite("ring", [[[0, 0, 1], [1, 0, 0], [0, 1, 0]]]);
  const normal = random(5);
  const phases = new NoiseEstimate(3, 1, { structure: ring });
  const samples = Array.from({ length: 60 }, (_, k) => [0, 1, 2].map((p) => Math.cos(2 * Math.PI * (0.05 * k - p / 3)) + 0.05 * normal()));
  const wrong = samples.map((x, k) => (k % 7 === 3 ? [x[0] + 5, x[1], x[2]] : x));
  const options = { amplitudeNoise: new NoiseEstimate(6, 1e-3, { structure: "scale" }) };
  const t = new PolyphaseTracker(1000, 50, 3, phases, options);
  t.track(samples);
  assert.ok(phases.matrix.data[0] < 0.02);
  const errors = [undefined, { kind: "student", groupSize: 1 }].map((loss) => {
    const t = new PolyphaseTracker(1000, 50, 3, 0.0025, { amplitudeNoise: 1e-3, loss });
    t.track(wrong);
    return Math.abs(t.estimate.amplitudes[2] - 1);
  });
  assert.ok(errors[1] < 0.03 && errors[1] < errors[0]);
});
