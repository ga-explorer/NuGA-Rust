// Node tests for the linear and projective maps, against the results that NuGApy and NuGA.NET give too.
import { test } from "node:test";
import assert from "node:assert/strict";
import { readFile } from "node:fs/promises";
import {
  BilinearForm, Bivector, BivectorTangent, Covariance, Filtering, GeometricAlgebra, InertialFilter, initNuga, MapFit, Matrix, MotorFilter, MotorStates, OuterDerivation, Pga, ProjectiveMap, Space,
  SpaceOutermorphism, SubspaceTangent, VectorTangent,
} from "../dist/index.js";

await initNuga(await readFile(new URL("../wasm/nuga_wasm_bg.wasm", import.meta.url)));
const shared = JSON.parse(await readFile(new URL("../../../fixtures/reference-values.json", import.meta.url)));

const numbers = (m) => (typeof m === "number" ? [m] : m instanceof Matrix ? [...m.data] : Array.isArray(m) ? m.flat() : [...m]);
const close = (actual, expected, tolerance = 1e-10, name = "") => {
  const [a, b] = [numbers(actual), numbers(expected)];
  assert.equal(a.length, b.length, name);
  const scale = Math.max(1, ...b.map(Math.abs));
  a.forEach((x, i) => assert.ok(Math.abs(x - b[i]) <= tolerance * scale, `${name} index ${i}: ${x} vs ${b[i]}`));
};
/** Compares every output of an entry, so that none can be forgotten. */
const check = (name, actual, tolerance = 1e-10) => {
  const expected = shared[name].Outputs;
  assert.deepEqual(Object.keys(actual).sort(), Object.keys(expected).sort());
  for (const key in expected) close(actual[key], expected[key], tolerance, key);
};
const projector = (blade) => blade.basis.multiply(blade.basis.transpose());
/** Compares the spans in Euclidean coordinates, because a degenerate metric does not see all of them. */
const sameSpan = (a, b) => {
  const [p, q] = [a, b].map((s) => projector(Space.euclidean(s.spaceDimensions).subspace(s.basis)).data);
  return a.grade === b.grade && p.every((v, i) => Math.abs(v - q[i]) < 1e-9);
};
/** A 2-blade as its skew matrix, which does not depend on the basis. */
const bladeMatrix = (blade) => {
  const [q, w] = [blade.basis, blade.weight];
  return Array.from({ length: q.rows }, (_, i) => Array.from({ length: q.rows }, (_, j) => w * (q.get(i, 0) * q.get(j, 1) - q.get(j, 0) * q.get(i, 1))));
};
const columnsOf = (rows) => Matrix.from(rows);
const kinds = [
  "zero", "injective", "surjective", "invertible", "automorphism", "orientation_preserving", "similarity", "isometry", "similitude", "rotation", "scaling", "identity", "projection",
  "orthogonal_projection", "involution", "self_adjoint", "skew_adjoint", "normal",
];

test("maps between two spaces", () => {
  const { a, x, c, plane, target } = shared["outermorphism-map"].Inputs;
  const [space, output] = [Space.fromSignature(3, 1), Space.euclidean(3)];
  const f = SpaceOutermorphism.fromMatrix(space, a, output);
  check("outermorphism-map", {
    vector: f.map(x[0]), blade: bladeMatrix(f.map(space.subspace(columnsOf(plane), 1.5))), bivector: f.map(space.bivector(c)).coefficients,
    adjoint: f.adjoint().matrix, compound: f.compoundMatrix(2), kernel: projector(f.kernel()), pull_back: projector(f.pullBack(output.subspace(columnsOf(target)))),
  });
  assert.deepEqual([f.compoundMatrix(2).rows, f.compoundMatrix(2).cols, f.compoundMatrix(0).cols], [3, 6, 1]);
  assert.deepEqual([f.rank, f.matrix.rows, f.inputSpace.dimensions, f.outputSpace.family, f.isOperator()], [3, 3, 4, "euclidean", false]);
  assert.throws(() => f.determinant(), /space/);
  assert.throws(() => f.map([1, 2, 3]), /4 coordinates/);
  assert.throws(() => SpaceOutermorphism.fromMatrix(space, a), /4x4/);
});

test("operators", () => {
  const { a, x, c, plane } = shared["outermorphism-operator"].Inputs;
  const space = Space.fromSignature(3, 1);
  const [f, blade] = [SpaceOutermorphism.fromMatrix(space, a), space.subspace(columnsOf(plane))];
  const versor = space.bivector(c).exp().withScalingFactor(2);
  check("outermorphism-operator", {
    determinant: f.determinant(), inverse: f.inverse().matrix, power: f.power(3).matrix, normal: f.mapHyperplaneNormal(x[0]), dual_blade: bladeMatrix(f.mapDualSubspace(blade)),
    hyperplane_reflection: SpaceOutermorphism.hyperplaneReflection(space, x[0]).matrix, projection: SpaceOutermorphism.subspaceProjection(blade).matrix,
    rejection: SpaceOutermorphism.subspaceRejection(blade).matrix, reflection: SpaceOutermorphism.subspaceReflection(blade).matrix,
    similitude: SpaceOutermorphism.fromSimilitude(versor).matrix, coordinates: SpaceOutermorphism.changeOfCoordinates(space, Space.witt(3, 1)).matrix,
  });
  // Every kind of object gives the same image of a blade.
  const algebra = GeometricAlgebra.fromSpace(space);
  const [u, v] = [[1, 2, 0, 1], [0, 1, -1, 2]];
  const image = f.map(algebra.vector(u).op(algebra.vector(v)));
  close(image.coefficients, algebra.vector(f.map(u)).op(algebra.vector(f.map(v))).coefficients);
  // The rates of a moving vector, blade and bivector pass through the map.
  const [p, dp] = [[1, 2, 0, 1], [0.3, -1, 0.5, 2]];
  const moving = VectorTangent.withRates(space, p, [dp]);
  close(f.map(moving).derivative(), f.map(dp));
  assert.ok(moving.toSubspace() instanceof SubspaceTangent);
  close(f.map(moving.toSubspace()).weight().rates, f.map(moving).toSubspace().weight().rates);
  const turning = moving.outerProduct([0, 0, 1, 0]);
  assert.ok(turning instanceof BivectorTangent);
  close(f.map(turning).derivative(), f.map(moving).outerProduct(f.map([0, 0, 1, 0])).derivative());
});

test("decompositions, invariants and classification", () => {
  const { a, square, plane, metric_in, metric_out } = shared["outermorphism-functions"].Inputs;
  const [x, y, e] = [Space.sylvester(metric_in), Space.sylvester(metric_out), Space.euclidean(4)];
  const f = SpaceOutermorphism.fromMatrix(x, a, y);
  const g = SpaceOutermorphism.fromMatrix(e, square, x);
  const h = SpaceOutermorphism.fromMatrix(e, square);
  const [svd, polar, blade] = [f.singularValueDecomposition(), g.polarDecomposition(), x.subspace(columnsOf(plane))];
  const restriction = f.restrict(blade).matrix;
  const maps = [
    f, h, OuterDerivation.fromBivector(h.skewBivector()).exp(), SpaceOutermorphism.subspaceProjection(blade), SpaceOutermorphism.hyperplaneReflection(e, a[0]),
    SpaceOutermorphism.scaling(e, -2),
  ];
  check("outermorphism-functions", {
    singular_values: svd.singularValues, principal_plane: projector(svd.inputSubspace(2)), largest_gain: svd.largestGain(2), isometry: polar.isometry.matrix,
    stretch: polar.stretch.matrix, output_stretch: polar.outputStretch.matrix, pseudoinverse: f.pseudoinverse().matrix, low_rank: f.lowRankApproximation(2).matrix,
    condition_number: g.conditionNumber(), volume_factor: f.volumeFactor(blade), restriction: restriction.multiply(restriction.transpose()), adjugate: h.adjugate().matrix,
    characteristic: h.characteristicCoefficients(), trace: h.trace(), symmetric: h.symmetricPart().matrix, nearest_similitude: h.nearestSimilitude().similarityMatrix(),
    log_determinant: h.signAndLogDeterminant().log, kinds: maps.map((m) => [...m.classify()].reduce((bits, k) => bits + 2 ** kinds.indexOf(k), 0)),
  });
  // f(v_i) = s_i u_i
  svd.inputVectors.columns().forEach((v, i) => close(f.map(v), svd.outputVectors.column(i).map((u) => u * svd.singularValues[i])));
  close(svd.singularValues[0], f.norm());
  assert.equal(svd.rank, 3);
  assert.ok(sameSpan(svd.outputSubspace(2), f.map(svd.inputSubspace(2))));
  close(h.symmetricPart().matrix.data.map((s, i) => s + h.skewPart().matrix.data[i]), square);
  // Every property has a method with its name.
  for (const m of maps) {
    for (const k of kinds) {
      const method = "is" + k.split("_").map((w) => w[0].toUpperCase() + w.slice(1)).join("");
      assert.equal(m[method](), m.classify().has(k), method);
    }
  }
});

test("conversion to similitudes", () => {
  const [canonical, witt] = [Space.fromSignature(3, 1), Space.witt(3, 1)];
  const versor = canonical.randomSimilitude(3, 5).withScalingFactor(1.5);
  const f = SpaceOutermorphism.fromSimilitude(versor);
  assert.ok(f.isSimilitude());
  close(f.toSimilitude().similarityMatrix(), versor.similarityMatrix());
  close(f.similarityFactor, 1.5);
  // The spaces can belong to different families if they have the same metric.
  const g = SpaceOutermorphism.fromMatrix(canonical, f.matrix, Space.sylvester(canonical.metricMatrix));
  assert.ok(g.isSimilitude() && !g.isOperator());
  close(g.toSimilitude().similarityMatrix(), versor.similarityMatrix());
  // An isometry between two layouts is not a similitude of one space.
  const change = SpaceOutermorphism.changeOfCoordinates(canonical, witt);
  assert.ok(change.isIsometry() && !change.isSimilitude());
  assert.throws(() => change.toSimilitude(), /similitude/);
  const stretch = SpaceOutermorphism.fromMatrix(Space.euclidean(2), [[2, 0], [0, 1]]);
  assert.equal(stretch.similarityFactor, undefined);
  assert.throws(() => stretch.toSimilitude());
});

test("other factories and sums", () => {
  const e = Space.euclidean(3);
  const plane = e.subspace([[1, 0], [1, 1], [0, 1]]);
  const embedding = SpaceOutermorphism.subspaceEmbedding(plane);
  assert.ok(embedding.isIsometry() && sameSpan(embedding.image(), plane));
  close(embedding.compose(embedding.adjoint()).matrix, plane.projectionMatrix());
  const select = SpaceOutermorphism.coordinateSelection(e, [2, 0], Space.euclidean(2));
  close(select.map([1, 2, 3]), [3, 1]);
  close(select.transpose().matrix, SpaceOutermorphism.coordinateEmbedding(Space.euclidean(2), [2, 0], e).matrix);
  const frames = SpaceOutermorphism.fromFrames(e, [[1, 0, 0], [0, 2, 0], [0, 0, 1]], [[1, 1], [2, 0], [0, 3]], Space.euclidean(2));
  close(frames.matrix, [[1, 1, 0], [1, 0, 3]]);
  close(frames.mapVectors([[1, 0, 0], [0, 1, 0]]), [1, 1, 1, 0]);
  const sum = select.directSum(SpaceOutermorphism.scaling(Space.euclidean(1), 5));
  close(sum.map([1, 2, 3, 4]), [3, 1, 20]);
  const minkowski = Space.fromSignature(1, 1);
  const boost = OuterDerivation.fromBivector(minkowski.bivector([[0, 1], [-1, 0]])).exp(0.4);
  const both = boost.directSum(SpaceOutermorphism.identity(Space.euclidean(1)), Space.canonical([1, -1, 1]), Space.canonical([1, -1, 1]));
  assert.ok(both.isIsometry() && both.isRotation());
  const [values, turned] = [SpaceOutermorphism.fromMatrix(e, [[0, -2, 0], [2, 0, 0], [0, 0, 3]]).invariantEigenspaces(), e.subspace([[1, 0], [0, 1], [0, 0]])];
  assert.ok(values.some((s) => Math.abs(Math.abs(s.im) - 2) < 1e-12 && sameSpan(s.subspace, turned)));
  close(SpaceOutermorphism.hyperplaneProjection(e, [0, 0, 2]).matrix, [[1, 0, 0], [0, 1, 0], [0, 0, 0]]);
  close(Covariance.from([[4, 1, 0], [1, 2, 0], [0, 0, 1]]).map(select).matrix, [[1, 0], [0, 4]]);
});

test("generators and flows", () => {
  const { a, b, c, plane } = shared["outermorphism-generators"].Inputs;
  const space = Space.fromSignature(3, 1);
  const [d, e] = [OuterDerivation.fromMatrix(space, a), OuterDerivation.fromMatrix(space, b)];
  const f = d.exp();
  const polar = f.polarDecomposition();
  check("outermorphism-generators", {
    exponential: f.matrix, long_exponential: d.exp(9).matrix, logarithm: f.log().matrix, fractional_power: f.power(0.3).matrix, interpolation: f.interpolate(e.exp(), 0.25).matrix,
    commutator: d.commutator(e).matrix, compound: d.compoundMatrix(2), symmetric: d.symmetricPart().matrix, skew: d.skewBivector().coefficients,
    flow: OuterDerivation.fromBivector(d.skewBivector()).exp().matrix, bivector: d.mapBivector(space.bivector(c)).coefficients, isometry: polar.isometry.matrix,
    stretch: polar.stretch.matrix,
  });
  close(d.trace(), Math.log(f.determinant()));
  close(d.add(e).sub(e).times(2).matrix, d.times(2).matrix);
  assert.ok(OuterDerivation.fromBivector(d.skewBivector()).generatesIsometries() && !d.generatesIsometries());
  assert.ok(d.skewBivector() instanceof Bivector);
  // The rate of a blade is the derivative of its flow.
  const blade = space.subspace(columnsOf(plane));
  const h = 1e-5;
  const slope = (d.exp(h).map(blade).weight - d.exp(-h).map(blade).weight) / (2 * h);
  close(d.rateOf(blade).weight().derivative(), slope, 1e-8);
  // D(a ∧ b) = D(a) ∧ b + a ∧ D(b)
  const algebra = GeometricAlgebra.fromSpace(space);
  const [u, v] = [[1, 2, 0, 1], [0, 1, -1, 2]];
  const [U, V, DU, DV] = [u, v, d.mapVector(u), d.mapVector(v)].map((w) => algebra.vector(w));
  close(d.mapMultivector(U.op(V)).coefficients, DU.op(V).add(U.op(DV)).coefficients);
});

test("projective maps", () => {
  const { calibration, d, h, translation, x } = shared["outermorphism-projective"].Inputs;
  const p = Pga.create(3);
  const camera = ProjectiveMap.pinholeCamera(p, calibration, undefined, translation[0]);
  // The image of the line is a hyperplane of the image, whose blade is a vector (normal, distance).
  const image = camera.mapFlat(p.line(x[0], d[0]));
  const q = camera.outputSpace;
  const [u, v] = [camera.mapPoint(x[0]), camera.mapPoint(x[0].map((c, i) => c + 0.1 * d[0][i]))];
  const length = Math.hypot(u[0] - v[0], u[1] - v[1]) * Math.sign(v[1] - u[1]);
  const normal = [(v[1] - u[1]) / length, (u[0] - v[0]) / length];
  const distance = -(normal[0] * u[0] + normal[1] * u[1]); // the hyperplane n·x + d = 0
  assert.ok(sameSpan(image, q.hyperPlane(normal, distance)));
  check("outermorphism-projective", {
    homography: ProjectiveMap.homography(p, h).mapPoint(x[0]), image: u, depth: camera.depths(x), center: camera.center(), line_normal: normal, line_distance: distance,
    clarke: SpaceOutermorphism.clarkePlanes(6, 1).matrix,
  });
  assert.ok(!camera.isAffine);
  assert.ok(sameSpan(camera.pullBackFlat(q.point(u)), p.line(camera.center(), x[0].map((c, i) => c - camera.center()[i]))));
  assert.equal(SpaceOutermorphism.clarkePlanes(6).matrix.rows, 4);

  // Affine maps and motors.
  const motor = p.rotationAroundAxis3d([0.3, 0, 1], [1, 1, 0], 0.7);
  const rigid = ProjectiveMap.fromMotor(p, motor);
  assert.ok(rigid.isAffine);
  close(rigid.tryToMotor().isometryMatrix().data.map(Math.abs), motor.isometryMatrix().data.map(Math.abs));
  const stretch = ProjectiveMap.affine(p, [[2, 0, 0], [0, 1, 0], [0, 0, 1]], [1, 0, 0]);
  assert.equal(stretch.tryToMotor(), undefined);
  close(stretch.mapPoint([1, 2, 3]), [3, 2, 3]);
  close(stretch.compose(rigid).inverse().mapPoints(stretch.mapPoints(rigid.mapPoints(x))), x);
  close(stretch.linearPart().singularValueDecomposition().singularValues, [2, 1, 1]);
  close(rigid.interpolate(stretch, 1).matrix, stretch.matrix);
  const flat = ProjectiveMap.affine(p, [[1, 0, 0], [0, 1, 0]]);
  close(flat.mapPoint([1, 2, 3]), [1, 2]);
  close(ProjectiveMap.affine(p, undefined, [1, 1, 1]).mapPoint([1, 2, 3]), [2, 3, 4]);
});

test("cameras in the pose filter", () => {
  const { calibration, d, x, points, starts, ends } = shared["outermorphism-cameras"].Inputs;
  const expected = shared["outermorphism-cameras"].Outputs;
  const p = Pga.create(3);
  const states = MotorStates.pga(p);
  const camera = ProjectiveMap.pinholeCamera(p, calibration, undefined, [0, 0, 7]);
  const actual = {};
  for (const [name, loss] of [["normal", undefined], ["huber", { kind: "huber" }], ["student", { kind: "student", degreesOfFreedom: 3 }]]) {
    const f = new MotorFilter(states, p.translation([0, 0, 0]), 0.1, { loss });
    const lines = f.updateCameraLines(camera, { points: x, directions: d }, { starts, ends }, 0.36);
    actual[`${name}_first`] = lines.innovation;
    f.updateCameraPoints(camera, x, points, 0.36);
    actual[`${name}_rotation`] = f.pose.rotation;
    actual[`${name}_translation`] = f.pose.translation;
    actual[`${name}_covariance`] = f.estimate.covariance.matrix;
  }
  for (const key in expected) if (!key.endsWith("residual")) close(actual[key], expected[key], 1e-10, key);
  close(new MotorFilter(states, p.translation([0, 0, 0]), 0.1).updateCameraPoints(camera, x, points, 0.36).innovation, expected.points_residual);
  close([...actual.normal_first].map(Math.abs), expected.lines_residual);
});

test("fits of maps", () => {
  const i = shared["outermorphism-fits"].Inputs;
  const p = Pga.create(3);
  const data = { source: i.x, target: i.image };
  const lines = { sourceLines: { starts: i.starts, ends: i.ends }, targetLines: { starts: i.first, ends: i.last } };
  const fitted = MapFit.camera(p, data);
  const fits = {
    camera: fitted, lines: MapFit.camera(p, { ...data, ...lines }), huber: MapFit.camera(p, { ...data, target: i.wrong }, { loss: { kind: "huber" } }),
    student: MapFit.camera(p, { ...data, target: i.wrong }, { loss: { kind: "student", degreesOfFreedom: 3 } }), affine: MapFit.affine(p, { ...data, target: i.affine }),
    vectors: MapFit.linear(Space.euclidean(3), i.x, i.affine),
  };
  const actual = {};
  for (const [name, r] of Object.entries(fits)) {
    const m = r.map.matrix.data;
    const size = Math.hypot(...m) * Math.sign(m.at(-1));
    Object.assign(actual, { [`${name}_matrix`]: m.map((v) => v / size), [`${name}_sigma`]: r.standardDeviation, [`${name}_weights`]: r.weights, [`${name}_residuals`]: r.residuals });
    assert.ok(r.isConverged, name);
  }
  const parts = fitted.map.cameraParameters();
  Object.assign(actual, { camera_covariance: fitted.pointCovariance([0.3, 0.2, -0.1]), calibration: parts.calibration, rotation: parts.rotation, translation: parts.translation });
  check("outermorphism-fits", actual, 1e-7);
  assert.deepEqual([fitted.covariance.rows, fits.lines.lineResiduals.length], [12, 2 * i.starts.length]);
  assert.throws(() => MapFit.camera(p, { source: i.x.slice(0, 4), target: i.image.slice(0, 4) }));
});

test("equations, means, boosts and flows", () => {
  const i = shared["outermorphism-operations"].Inputs;
  const [x, y, space] = [Space.sylvester(i.metric_in), Space.sylvester(i.metric_out), Space.fromSignature(3, 1)];
  const [f, g] = [SpaceOutermorphism.fromMatrix(x, i.a, y), SpaceOutermorphism.fromMatrix(space, i.square)];
  const [p, q, c] = [i.p, i.q, i.c].map((m) => OuterDerivation.fromMatrix(space, m));
  const turn = (d) => OuterDerivation.fromBivector(d.skewBivector()).exp();
  const rate = (t) => p.add(q.times(Math.sin(3 * t))).add(c.times(t * t));
  const transposed = (rows) => Matrix.from(rows).transpose();
  const unpacked = (data, n) => new Matrix(data.length / n, n, data).transpose();
  const Y = transposed(i.y);
  const flows = [p, q, c].map((d) => d.exp());
  const turns = [turn(p), SpaceOutermorphism.scaling(space, 2).compose(turn(q)), turn(c)];
  const moving = turn(p).boostAndRotation(i.observer.flat());
  const shift = SpaceOutermorphism.fromMatrix(space, [[0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1], [1, 0, 0, 0]]);
  const square = transposed(i.y.slice(0, 4));
  check("outermorphism-operations", {
    solution: unpacked(g.solveMany(square.data), 4), least_squares: unpacked(f.solveLeastSquares(Y.data), x.dimensions),
    smallest_gain: f.singularValueDecomposition().smallestGain(2), condition: f.conditionNumber(2), distance: f.distanceToIsometry(),
    volume_preserving: g.volumePreservingPart().matrix, conjugate: flows[0].conjugateBy(g).matrix, order: shift.conjugateBy(g).getOrder(),
    mean: SpaceOutermorphism.mean(flows, i.weights.flat()).matrix, mean_similitude: SpaceOutermorphism.mean(turns, i.weights.flat()).matrix,
    boost: moving.boost.matrix, rotation: moving.rotation.matrix, rapidity: moving.rapidity, velocity: moving.velocity, boost_bivector: moving.bivector.coefficients,
    magnus: OuterDerivation.magnusExp(rate, 0.2, 1.5, 3).matrix, magnus_samples: OuterDerivation.magnusExpOfSamples(i.times.flat(), i.times.flat().map(rate)).matrix,
  });
  close(g.solve(g.map([1, 2, 3, 4])), [1, 2, 3, 4], 1e-9);
  assert.throws(() => g.solve([1, 2, 3]), /4 coordinates/);
  assert.deepEqual([shift.isFiniteOrder(), shift.getOrder(3), g.isFiniteOrder(), f.isFiniteOrder()], [true, undefined, false, false]);
  const e = Space.euclidean(4);
  close(SpaceOutermorphism.randomWithSingularValues(1, e, [1, 5, 2, 0.5]).singularValueDecomposition().singularValues, [5, 2, 1, 0.5]);
  assert.throws(() => SpaceOutermorphism.mean([]), /map/);
  // An error in the function of the time arrives here.
  assert.throws(() => OuterDerivation.magnusExp(() => { throw new Error("no data"); }, 0, 1, 2), /no data/);
});

test("coning correction", () => {
  const i = shared["filter-coning"].Inputs;
  const zero = [0, 0, 0];
  // The filter agrees with single steps that get the slopes of the measured numbers.
  let state = { rotation: [[1, 0, 0], [0, 1, 0], [0, 0, 1]], velocity: [1, 2, 3], position: zero };
  const options = { ...state, covariance: 0.01 };
  const [filter, plain] = [new InertialFilter({ ...options, coningCorrection: true }), new InertialFilter(options)];
  let last;
  for (let k = 0; k < 4; k++) {
    const [w, a, time] = [i.w[k], i.a[k], 0.1];
    const slopes = last ? [...w, ...a].map((x, j) => (x - last[j]) / time) : [...zero, ...zero];
    state = Filtering.inertialStep(state, w, a, time, undefined, slopes);
    for (const f of [filter, plain]) f.predict(w, a, time, 1e-3);
    last = [...w, ...a];
  }
  close(filter.rotation, state.rotation, 1e-12);
  close(filter.position, state.position, 1e-12);
  assert.ok(filter.rotation.data.some((v, k) => Math.abs(v - plain.rotation.data[k]) > 1e-4));
});

test("the covariance of the image of a plane", () => {
  const i = shared["outermorphism-covariance"].Inputs;
  const [x, y] = [Space.sylvester(i.metric_in), Space.sylvester(i.metric_out)];
  const fit = MapFit.linear(x, i.source, i.target, {}, y);
  const blade = x.subspace(i.plane);
  const [exact, uncertain] = [fit.subspaceCovariance(blade), fit.subspaceCovariance(blade, 1e-4)];
  const others = [0, 1, 2].map((k) => y.subspace(i.others.map((r) => r.slice(2 * k, 2 * k + 2))));
  const distances = (g) => others.map((b) => Math.sqrt(g.normalizedErrorSquared(b)));
  check("outermorphism-covariance", { image: projector(exact.mean), exact: distances(exact), uncertain: distances(uncertain) }, 1e-8);
  assert.equal(exact.states.dimension, exact.covariance.dimension);
});

test("bilinear forms", () => {
  const i = shared["bilinear-form"].Inputs;
  const space = Space.sylvester(i.metric);
  const form = (m) => BilinearForm.fromMatrix(space, m);
  const [b, mass, a] = [form(i.matrix), form(i.mass), Matrix.from(i.a)];
  const [u, v, symmetric] = [space.subspace(i.u), space.subspace(i.v, 2), b.symmetricPart()];
  const [axes, modes] = [symmetric.principalAxes(), form(i.stiffness).principalAxes(mass)];
  const degenerate = form(a.multiply(Matrix.from([[1, 0, 0], [0, -2, 0], [0, 0, 0]])).multiply(a.transpose()));
  check("bilinear-form", {
    value: b.evaluate(i.x.flat(), i.y.flat()), quadratic: b.quadratic(i.x.flat()), many: b.evaluateMany(i.u, i.v), blades: b.evaluateBlades(u, v), compound: b.compoundMatrix(2),
    pull_back: b.pullBack(SpaceOutermorphism.fromMatrix(Space.euclidean(3), i.a, space)).matrix, operator: b.toOperator().matrix, bivector: b.toBivector().coefficients,
    from_bivector: BilinearForm.fromBivector(space.bivector(i.c)).matrix, signatures: [...symmetric.signature(), ...degenerate.signature(), degenerate.rank],
    radical: projector(degenerate.radical()), complement: projector(b.orthogonalComplement(u)), principal_values: axes.values,
    principal_plane: projector(axes.subspace(1, 3)), modes: modes.values, softest_mode: projector(modes.subspace(0)),
    nearest_positive: b.nearestPositive().matrix, limited: b.nearestPositive(0.3, mass).matrix,
  });
  close(b.sub(b.skewPart()).matrix, symmetric.matrix);
  close(axes.toForm().matrix, symmetric.matrix);
  close(b.transpose().evaluate(i.x.flat(), i.y.flat()), b.evaluate(i.y.flat(), i.x.flat()));
  close(BilinearForm.fromOperator(b.toOperator()).matrix, b.matrix);
  close(BilinearForm.fromMetric(space).matrix, space.metricMatrix);
  close(symmetric.toQuadraticSpace().metricMatrix, symmetric.matrix);
  assert.deepEqual([mass.isPositiveDefinite(), mass.isPositiveSemidefinite(), degenerate.isIndefinite(), degenerate.isDegenerate()], [true, true, true, true]);
  assert.deepEqual([symmetric.isSymmetric(), b.skewPart().isSkew(), b.isSymmetric(), b.space.dimensions], [true, true, false, 4]);
  assert.throws(() => form([[1, 0], [0, 1]]), /4x4/);
  assert.throws(() => b.principalAxes(), /symmetric/);
});
