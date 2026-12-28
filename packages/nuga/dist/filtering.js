/** Kalman filters for vectors, versors, subspaces, poses, circles and polyphase signals (Rust module `nuga::filtering`). */
import * as W from "../wasm/nuga_wasm.js";
import { ScalarJet, SimilitudeTangent, SubspaceTangent } from "./calculus.js";
import { Bivector, plainComplex, Similitude, Subspace } from "./core.js";
import { f64, Handle, mat, Matrix } from "./internal.js";
import { packed } from "./modes.js";
/** @internal */
export const noiseOf = (c) => {
    if (typeof c === "number")
        return W.WNoise.same(c);
    if (c instanceof Covariance)
        return W.WNoise.any(c.raw);
    if (c instanceof NoiseEstimate)
        return W.WNoise.estimate(c.raw);
    if (c instanceof MappedNoise)
        return W.WNoise.mapped(c.estimate.raw, c.matrix.data, c.matrix.rows);
    if (c instanceof Matrix || "rows" in c || (Array.isArray(c) && Array.isArray(c[0])))
        return W.WNoise.any(Covariance.from(c).raw);
    return W.WNoise.variances(f64(c));
};
/** A covariance, stored as a square root, together with the directions about which nothing is known. */
export class Covariance extends Handle {
    /** For one variance for all numbers, give the dimension. */
    static from(c, dimension) {
        if (c instanceof Covariance)
            return c;
        if (typeof c === "number")
            return new Covariance(noiseOf(c).sized(dimension ?? 1));
        if (c instanceof NoiseEstimate || c instanceof MappedNoise)
            return new Covariance(noiseOf(c).sized(dimension ?? c.dimension));
        if (!(c instanceof Matrix) && !("rows" in c) && !(Array.isArray(c) && Array.isArray(c[0]))) {
            return new Covariance(W.WNoise.variances(f64(c)).sized(c.length));
        }
        const m = Matrix.from(c);
        return new Covariance(W.WCovariance.fromMatrix(m.data, m.rows));
    }
    static fromDeviations(deviations) {
        return new Covariance(W.WCovariance.fromDeviations(f64(deviations)));
    }
    /** The covariance `S Sᵀ`. */
    static fromRoot(root) {
        const s = Matrix.from(root);
        return new Covariance(W.WCovariance.fromRoot(s.data, s.rows, s.cols));
    }
    static zero(n) {
        return new Covariance(W.WCovariance.zero(n));
    }
    /** Nothing is known: no large number stands for the missing information. */
    static unknown(n) {
        return new Covariance(W.WCovariance.unknown(n));
    }
    /** Nothing is known in the directions of the columns, and the rest is exact. */
    static unknownIn(directions) {
        const d = Matrix.from(directions);
        return new Covariance(W.WCovariance.unknownIn(d.data, d.rows, d.cols));
    }
    /** The covariance of independent quantities, one block after the other. */
    static join(...parts) {
        return new Covariance(W.WCovariance.join(parts.map((p) => p.raw.copy())));
    }
    static fromBlade(blade) {
        return new Covariance(W.WCovariance.fromBlade(blade.raw));
    }
    get dimension() {
        return this.raw.dimension;
    }
    /** False if nothing is known in some direction. */
    get isFinite() {
        return this.raw.isFinite();
    }
    get matrix() {
        return mat(this.raw.matrix(), this.dimension, this.dimension);
    }
    get root() {
        const s = this.raw.root();
        return mat(s, this.dimension, s.length / this.dimension);
    }
    /** Columns that span the directions about which nothing is known. */
    get unknownDirections() {
        const s = this.raw.unknownDirections();
        return mat(s, this.dimension, s.length / this.dimension);
    }
    get deviations() {
        return this.raw.deviations();
    }
    plus(o) {
        return new Covariance(this.raw.plus(Covariance.from(o, this.dimension).raw));
    }
    /** `F P Fᵀ`, for a matrix or an outermorphism F. */
    map(f) {
        const m = "outputSpace" in f ? f.matrix : Matrix.from(f);
        return new Covariance(this.raw.map(m.data, m.rows));
    }
    block(...indices) {
        return new Covariance(this.raw.block(Uint32Array.from(indices)));
    }
    /** `eᵀ P⁻¹ e`. */
    normalizedSquare(error) {
        return this.raw.normalizedSquare(f64(error));
    }
    /** The Riemannian distance, which does not depend on the units. */
    distance(o) {
        return this.raw.distance(Covariance.from(o, this.dimension).raw);
    }
    /** The covariance as a Lagrangian blade of a space with twice the dimension. */
    toBlade() {
        return new Subspace(this.raw.toBlade());
    }
    /** For a covariance of (Re z, Im z): zeros for a proper signal, and at most 1. */
    circularityCoefficients() {
        return this.raw.circularityCoefficients();
    }
}
const codeOf = (o) => {
    if (o === undefined)
        return undefined;
    if (typeof o === "number")
        return Float64Array.of(o);
    return o.kind === "huber" ? Float64Array.of(1, o.threshold ?? 0, o.groupSize ?? 0) : Float64Array.of(2, o.degreesOfFreedom ?? 4, o.groupSize ?? 0);
};
/** @internal */
export const lossCode = (loss) => codeOf(loss);
const ruleOf = (o) => {
    if (o.gate !== undefined && o.loss)
        throw new Error("choose a gate or a robust loss, not both");
    return codeOf(o.gate ?? o.loss);
};
/**
 * A noise covariance that a filter estimates. It takes the place of the covariance in the methods of the filters, which change it with each
 * measurement. Several objects in one measurement can share one estimate for a single object.
 */
export class NoiseEstimate extends Handle {
    constructor(dimension, start, options = {}) {
        const s = options.structure ?? "full";
        const isName = typeof s === "string";
        super(new W.WNoiseEstimate(dimension, noiseOf(start), isName ? s : "", isName ? undefined : s.raw.copy(), options.confidence ?? 1, options.memory));
    }
    get dimension() {
        return this.raw.dimension;
    }
    /** The present estimate. */
    get matrix() {
        return mat(this.raw.matrix(), this.dimension, this.dimension);
    }
    /** The standard deviation of the error of each variance on the diagonal of the matrix. */
    get varianceDeviations() {
        return this.raw.varianceDeviations();
    }
    /** True to use the present value without changing it. */
    get isFixed() {
        return this.raw.isFixed;
    }
    set isFixed(value) {
        this.raw.setFixed(value);
    }
    /** The noise `G w` for a noise w with this covariance, such as an acceleration that changes a velocity and a position. */
    through(matrix) {
        return new MappedNoise(this, Matrix.from(matrix));
    }
}
/** The noise `G w` for a noise w with an estimated covariance. */
export class MappedNoise {
    constructor(estimate, matrix) {
        this.estimate = estimate;
        this.matrix = matrix;
        if (matrix.cols !== estimate.dimension)
            throw new Error("the matrix needs one column for each coordinate of the noise");
    }
    get dimension() {
        return this.matrix.rows;
    }
}
/**
 * Finds the noise with the largest likelihood for recorded data.
 *
 * `run` makes a filter, gives it all the data, and returns it. The filter must use the estimates, which hold the result at the end. The tolerance is
 * the size of the last step in standard deviations.
 */
export const fitNoise = (run, estimates, options = {}) => {
    const filters = [];
    const once = (report) => {
        const f = run();
        f.raw.tell(report);
        filters.push(f);
    };
    const [logLikelihood, best, iterations, converged] = W.fitNoise(once, estimates.map((e) => e.raw.same()), options.maxIterations ?? 50, options.tolerance ?? 1e-6);
    return { logLikelihood, filter: filters[best], iterations, isConverged: converged === 1 };
};
const updated = (r) => {
    const out = {
        innovation: r.innovation(),
        normalizedInnovation: r.normalizedInnovation(),
        normalizedInnovationSquared: r.normalizedInnovationSquared(),
        logLikelihood: r.logLikelihood,
        isAccepted: r.isAccepted,
        isConverged: r.isConverged,
        weights: r.weights(),
    };
    r.free();
    return out;
};
const estimateOf = (e) => ({ mean: e.mean(), covariance: new Covariance(e.covariance()) });
const matrixFor = (h, cols) => {
    if (Array.isArray(h) && typeof h[0] === "number")
        return f64(h);
    if (h instanceof Float64Array)
        return h;
    const m = Matrix.from(h);
    if (m.cols !== cols)
        throw new Error(`expected a matrix with ${cols} columns, got ${m.cols}`);
    return m.data;
};
/** The Kalman filter `x' = F x + b + w`, `y = H x + v` with square roots of the covariances. */
export class LinearKalmanFilter extends Handle {
    constructor(mean, covariance, options = {}) {
        super(new W.WLinearKalmanFilter(f64(mean), noiseOf(covariance), options.history ?? false));
        ruleOf(options);
        this.outliers = options.gate ?? options.loss;
    }
    get mean() {
        return this.raw.mean();
    }
    get covariance() {
        return new Covariance(this.raw.covariance());
    }
    get logLikelihood() {
        return this.raw.logLikelihood;
    }
    predict(f, noise, offset) {
        this.raw.predict(Matrix.from(f).data, noiseOf(noise), offset && f64(offset));
    }
    /** NaN in the measured numbers means that a number is missing. H can be one row. */
    update(measured, h, noise, outliers = this.outliers) {
        return updated(this.raw.update(f64(measured), matrixFor(h, this.raw.mean().length), noiseOf(noise), codeOf(outliers)));
    }
    smooth() {
        return this.raw.smooth().map(estimateOf);
    }
}
/** The Kalman filter of a system with a symmetry, with one small filter for each mode. */
export class SymmetricKalmanFilter extends Handle {
    constructor(modes, mean, covariance, options = {}) {
        super(new W.WSymmetricKalmanFilter(modes.raw, f64(mean), noiseOf(covariance), options.history ?? false));
        this.modes = modes;
    }
    get mean() {
        return this.raw.mean();
    }
    get covariance() {
        return new Covariance(this.raw.covariance());
    }
    /** The covariances that the filter computes, one for each mode. */
    modeCovariances() {
        return this.raw.modeCovariances().map((c) => new Covariance(c));
    }
    get logLikelihood() {
        return this.raw.logLikelihood;
    }
    predict(f, noise, offset) {
        this.raw.predict(Matrix.from(f).data, noiseOf(noise), offset && f64(offset));
    }
    update(measured, h, noise, gate) {
        return updated(this.raw.update(f64(measured), Matrix.from(h).data, noiseOf(noise), gate));
    }
    smooth() {
        return this.raw.smooth().map(estimateOf);
    }
}
/** One update as a projection in a space with one dimension for each source of uncertainty. */
export class UpdateGeometry extends Handle {
    constructor(mean, covariance, measured, h, noise) {
        super(new W.WUpdateGeometry(f64(mean), noiseOf(covariance), f64(measured), matrixFor(h, mean.length), noiseOf(noise)));
        this.sizes = [mean.length, measured.length];
    }
    get dimensions() {
        return this.raw.dimensions;
    }
    /** One row for each state. */
    get stateVectors() {
        return mat(this.raw.stateVectors(), this.sizes[0], this.dimensions);
    }
    /** One row for each measured number. */
    get measurementVectors() {
        return mat(this.raw.measurementVectors(), this.sizes[1], this.dimensions);
    }
    /** What the measurement leaves of the state vectors. Their scalar products are the new covariance. */
    get errorVectors() {
        return mat(this.raw.errorVectors(), this.sizes[0], this.dimensions);
    }
    get dataVector() {
        return this.raw.dataVector();
    }
    get measurementBlade() {
        return new Subspace(this.raw.measurementBlade());
    }
    get estimate() {
        return this.raw.estimate();
    }
    get covariance() {
        return new Covariance(this.raw.covariance());
    }
    get logLikelihood() {
        return this.raw.logLikelihood();
    }
}
const steadyOf = (s) => {
    const closed = s.closedLoop();
    const n = Math.round(Math.sqrt(closed.length));
    const gain = s.gain();
    return {
        prediction: new Covariance(s.prediction()),
        estimate: new Covariance(s.estimate()),
        gain: mat(gain, n, gain.length / n),
        closedLoop: mat(closed, n, n),
        poles: s.poles(),
        isStable: s.isStable,
        modeCount: s.modeCount,
    };
};
/** One update and one prediction of a system that does not change, as a symplectic matrix. */
export class FilterStep extends Handle {
    constructor(f, noise, h, measurementNoise) {
        const [F, H] = [Matrix.from(f), Matrix.from(h)];
        super(new W.WFilterStep(F.data, F.rows, noiseOf(noise), H.data, H.rows, noiseOf(measurementNoise)));
    }
    /** The blade of the covariance after some steps. */
    apply(blade, count = 1) {
        return new Subspace(this.raw.apply(blade.raw, count));
    }
    steadyState() {
        return steadyOf(this.raw.steadyState());
    }
}
/** The transfer matrices of a steady filter at an angle in radians for each step. */
export class SteadyResponse extends Handle {
    constructor(step) {
        super(new W.WSteadyResponse(step.raw));
    }
    at(angle, kind = "filter") {
        return plainComplex(this.raw.at(kind, angle));
    }
}
/** Compares the filter for averaged noise, which has the symmetry, with the best filter. */
export class AveragedFilterReport extends Handle {
    constructor(group, measurementGroup, f, noise, h, measurementNoise) {
        super(new W.WAveragedFilterReport(group.raw, measurementGroup.raw, Matrix.from(f).data, noiseOf(noise), Matrix.from(h).data, noiseOf(measurementNoise)));
    }
    /** The covariance that the symmetric filter reports. */
    get averaged() {
        return new Covariance(this.raw.averaged());
    }
    /** The covariance of its true error. */
    get actual() {
        return new Covariance(this.raw.actual());
    }
    get optimal() {
        return new Covariance(this.raw.optimal());
    }
    /** The ratio of the total variances of the two filters, minus 1. */
    get loss() {
        return this.raw.loss;
    }
}
/** The filter for a model that is constant in a rotating frame. */
export class RotatingFrameFilter extends Handle {
    /** The step is in the frame, which turns by `angle` in each step. States and measurements are pairs (Re, Im) of complex numbers. */
    constructor(mean, covariance, step, angle, measurements, options = {}) {
        super(new W.WRotatingFrameFilter(f64(mean), noiseOf(covariance), step.raw, W.frameRotation(angle, mean.length / 2), W.frameRotation(angle, measurements / 2), options.steady ?? false));
    }
    /** The estimate in the fixed frame. */
    get estimate() {
        return estimateOf(this.raw.estimate());
    }
    get frameEstimate() {
        return estimateOf(this.raw.frameEstimate());
    }
    predict(offset) {
        this.raw.predict(offset && f64(offset));
    }
    update(measured, outliers) {
        return updated(this.raw.update(f64(measured), codeOf(outliers)));
    }
    smooth() {
        return this.raw.smooth().map(estimateOf);
    }
    steadyState() {
        return steadyOf(this.raw.steadyState());
    }
}
export const Filtering = {
    /** The principal angles that say how well a state is seen, in growing order. A zero belongs to a state that cannot be seen. */
    observabilityAngles(f, h) {
        const [F, H] = [Matrix.from(f), Matrix.from(h)];
        return W.observabilityAngles(F.data, F.rows, H.data, H.rows);
    },
    /** The steady state of a system with a symmetry, from one small problem for each mode. */
    symmetricSteadyState(modes, f, noise, h, measurementNoise) {
        const H = Matrix.from(h);
        return steadyOf(W.symmetricSteadyState(modes.raw, Matrix.from(f).data, noiseOf(noise), H.data, H.rows, noiseOf(measurementNoise)));
    },
    /** Wiener's filter for `s' = a s + w` in noise: the gain at the frequencies `2πk/period`, and the variance of the error. */
    scalarWienerFilter(a, noise, measurementNoise, period) {
        const r = W.scalarWienerFilter(a, noise, measurementNoise, period);
        return { gain: r.slice(0, period), variance: r[period] };
    },
    /** The part of a matrix on pairs (Re, Im) that commutes with J, and the part that reverses it. */
    mirrorParts(p) {
        const m = Matrix.from(p);
        const r = W.mirrorParts(m.data, m.rows);
        const half = m.rows * m.rows;
        return { complexLinear: mat(r.slice(0, half), m.rows, m.rows), mirror: mat(r.slice(half), m.rows, m.rows) };
    },
    frameRotation(angle, copies = 1) {
        return mat(W.frameRotation(angle, copies), 2 * copies, 2 * copies);
    },
    /**
     * The sum of independent normalised squares divided by their total number of degrees of freedom, with the limits for a filter whose covariance is
     * right.
     */
    checkConsistency(squares, totalDegreesOfFreedom, probability = 0.95) {
        const [mean, lower, upper, pValue] = W.checkConsistency(f64(squares), totalDegreesOfFreedom, probability);
        return { mean, lower, upper, pValue, isConsistent: mean >= lower && mean <= upper };
    },
    chiSquaredQuantile(probability, degreesOfFreedom) {
        return W.chiSquaredQuantile(probability, degreesOfFreedom);
    },
    /** One step of inertial navigation without a filter. `slopes` are the changes per second of the angular velocity and of the acceleration. */
    inertialStep(state, angularVelocity, acceleration, time, gravity = [0, 0, -9.81], slopes = [0, 0, 0, 0, 0, 0]) {
        const x = Float64Array.from([...Matrix.from(state.rotation).data, ...Array.from(state.velocity), ...Array.from(state.position)]);
        const y = W.inertialStep(x, f64(angularVelocity), f64(acceleration), time, f64(gravity), f64(slopes));
        return { rotation: mat(y.slice(0, 9), 3, 3), velocity: y.slice(9, 12), position: y.slice(12, 15) };
    },
};
const isNumbers = (x) => x.length === 0 || typeof x[0] === "number" || x[0] instanceof ScalarJet;
const stateIn = (x) => {
    if (x instanceof Similitude)
        return W.WState.versor(x.raw);
    if (x instanceof Subspace)
        return W.WState.subspace(x.raw);
    return isNumbers(x) ? W.WState.vector(f64(x)) : W.WState.product(x.map(stateIn));
};
const stateOut = (x) => {
    if (x.kind === "vector")
        return x.toVector();
    if (x.kind === "versor")
        return new Similitude(x.toVersor());
    return x.kind === "subspace" ? new Subspace(x.toSubspace()) : x.parts().map(stateOut);
};
const tangentIn = (x, layout) => {
    if (x.kind === "vector")
        return x.toNumbers().map((s) => new ScalarJet(s));
    if (x.kind === "versor")
        return new SimilitudeTangent(x.toVersor(), layout);
    if (x.kind === "subspace")
        return new SubspaceTangent(x.toSubspace(), layout);
    return x.parts().map((p, i) => tangentIn(p, layout[i]));
};
const tangentOut = (y, count) => {
    if (y instanceof SimilitudeTangent)
        return W.WStateTangent.versor(y.raw);
    if (y instanceof SubspaceTangent)
        return W.WStateTangent.subspace(y.raw);
    if (typeof y === "number" || y instanceof ScalarJet)
        y = [y];
    if (!isNumbers(y))
        return W.WStateTangent.product(y.map((p) => tangentOut(p, count)));
    const numbers = y.map((s) => (typeof s === "number" ? W.WScalarJet.fromRates(s, new Float64Array(count)) : s.raw.copy()));
    return W.WStateTangent.numbers(numbers);
};
const stateFunction = (f, layout) => (x) => tangentOut(f(tangentIn(x, layout)), x.count);
/** The states that a filter estimates, with the coordinates of a change of the state. */
export class States extends Handle {
    constructor(raw, /** @internal */ layout) {
        super(raw);
        this.layout = layout;
    }
    static vectors(n) {
        return new States(W.WStates.vectors(n), null);
    }
    /** The versors that are products of exponentials of some bivectors, or of all. `side` says in which frame an error is given. */
    static versors(space, generators = [], side = "body") {
        return new States(W.WStates.versors(space.raw, generators.map((b) => b.raw.copy()), side === "world"), space);
    }
    static subspaces(space, dimension) {
        return new States(W.WStates.subspaces(space.raw, dimension), space);
    }
    static product(...parts) {
        return new States(W.WStates.product(parts.map((p) => p.raw.copy())), parts.map((p) => p.layout));
    }
    /** @internal */
    static of(raw, layout) {
        return new States(raw, layout);
    }
    /** The number of coordinates of a change. */
    get dimension() {
        return this.raw.dimension;
    }
    moveBy(x, change) {
        return stateOut(this.raw.moveBy(stateIn(x), f64(change)));
    }
    /** The change that moves x to y. */
    difference(x, y) {
        return this.raw.difference(stateIn(x), stateIn(y));
    }
}
/** A state with its covariance. */
export class Gaussian extends Handle {
    constructor(states, mean, covariance) {
        super(new W.WGaussian(states.raw, stateIn(mean), noiseOf(covariance)));
        this.states = states;
    }
    /** @internal */
    static of(states, raw) {
        const g = Object.create(Gaussian.prototype);
        return Object.assign(g, { h: raw, states });
    }
    get mean() {
        return stateOut(this.raw.mean());
    }
    get covariance() {
        return new Covariance(this.raw.covariance());
    }
    /** `eᵀ P⁻¹ e` of the difference to a state. */
    normalizedErrorSquared(x) {
        return this.raw.normalizedErrorSquared(stateIn(x));
    }
    sample(seed, count) {
        return this.raw.sample(seed, count).map(stateOut);
    }
    /** The image under a function, by its derivative, by sigma points, or by Gauss quadrature of an order. */
    map(to, f, noise = 0, method = "derivative") {
        const g = stateFunction(f, this.states.layout);
        const q = noiseOf(noise);
        if (typeof method === "number")
            return Gaussian.of(to, this.raw.mapQuadrature(to.raw, g, q, method));
        return Gaussian.of(to, method === "unscented" ? this.raw.mapUnscented(to.raw, g, q) : this.raw.map(to.raw, g, q));
    }
}
/** The Kalman filter for vectors, versors, subspaces and combinations of them. The derivatives of the functions are computed. */
export class KalmanFilter extends Handle {
    constructor(start, options = {}) {
        super(new W.WKalmanFilter(start.raw, options.mode ?? "iterated", ruleOf(options), options.history ?? false));
        this.states = start.states;
    }
    get estimate() {
        return Gaussian.of(this.states, this.raw.estimate());
    }
    get logLikelihood() {
        return this.raw.logLikelihood;
    }
    predict(f, noise, method = "derivative") {
        const g = stateFunction(f, this.states.layout);
        if (method === "unscented")
            this.raw.predictUnscented(g, noiseOf(noise));
        else
            this.raw.predict(g, noiseOf(noise));
    }
    /** A step with a known derivative. */
    predictWith(f) {
        this.raw.predictWith((x) => {
            const p = f(stateOut(x));
            return new W.WPrediction(stateIn(p.state), Matrix.from(p.derivative).data, noiseOf(p.noise));
        });
    }
    /** Measured numbers. NaN means that a number is missing. */
    updateNumbers(f, value, noise, options = {}) {
        return updated(this.raw.updateNumbers(stateFunction(f, this.states.layout), f64(value), noiseOf(noise), options.side, options.mode ?? "", ruleOf(options)));
    }
    /** A measured versor, subspace or combination with its covariance. */
    updateState(f, value, options = {}) {
        return updated(this.raw.updateState(stateFunction(f, this.states.layout), value.raw, options.side, options.mode ?? "", ruleOf(options)));
    }
    smooth() {
        return this.raw.smooth().map((g) => Gaussian.of(this.states, g));
    }
}
const ellipseOf = (e) => ({
    semiMajor: e.semiMajor,
    semiMinor: e.semiMinor,
    majorAxis: e.majorAxis(),
    minorAxis: e.minorAxis(),
    phase: e.phase,
    axesCovariance: new Covariance(e.axesCovariance()),
    directionDeviation: e.directionDeviation,
    phaseDeviation: e.phaseDeviation,
    tiltDeviations: e.tiltDeviations(),
    hasAxes: e.hasAxes,
    hasPlane: e.hasPlane,
    normal: e.majorAxis().length === 3 && e.hasPlane ? e.normal() : null,
});
/** The ellipse of an uncertain phasor vector. The covariance belongs to (Re z, Im z). */
export const uncertainEllipse = (z, covariance) => ellipseOf(new W.WUncertainEllipse(f64(z.re), f64(z.im), noiseOf(covariance)));
export class PolyphaseEstimate extends Handle {
    get time() {
        return this.raw.time;
    }
    /** The phasors of the components at this time. */
    get phasors() {
        return plainComplex(this.raw.phasors());
    }
    /** The phasors in the frames that turn with the components. */
    get synchronousPhasors() {
        return plainComplex(this.raw.synchronousPhasors());
    }
    get amplitudes() {
        return this.raw.amplitudes();
    }
    get amplitudeDeviations() {
        return this.raw.amplitudeDeviations();
    }
    get frequencies() {
        return this.raw.frequencies();
    }
    get frequencyDeviations() {
        return this.raw.frequencyDeviations();
    }
    get phaseValues() {
        return this.raw.phaseValues();
    }
    phasePhasors(harmonic = 1, tone = 0) {
        return plainComplex(this.raw.phasePhasors(harmonic, tone));
    }
    /** The path of the phases at one frequency. */
    ellipse(harmonic = 1, tone = 0) {
        return ellipseOf(this.raw.ellipse(harmonic, tone));
    }
}
/** The filter for the sequences, harmonics and frequencies of a polyphase signal. */
export class PolyphaseTracker extends Handle {
    constructor(rate, frequencies, phases, noise, options = {}) {
        const tones = typeof frequencies === "number" ? [frequencies] : Array.from(frequencies);
        const each = (x) => (typeof x === "number" ? new Float64Array(tones.length).fill(x) : f64(x));
        const c = (options.components ?? []).flatMap((c) => [c.sequence, c.harmonic ?? 1, c.tone ?? 0]);
        const q = options.amplitudeNoise ?? 1;
        const u = options.unknownFrequency;
        super(new W.WPolyphaseTracker(rate, f64(tones), phases, noiseOf(noise), f64(c), q instanceof NoiseEstimate ? Float64Array.of(1) : typeof q === "number" ? Float64Array.of(q) : f64(q), u && each(u.deviation), u && each(u.noise), q instanceof NoiseEstimate ? noiseOf(q) : undefined, codeOf(options.loss), options.history ?? false));
        this.phases = phases;
    }
    get usesModes() {
        return this.raw.usesModes;
    }
    get logLikelihood() {
        return this.raw.logLikelihood;
    }
    get estimate() {
        return new PolyphaseEstimate(this.raw.estimate());
    }
    /** One sample of all phases. NaN means that a phase is missing. */
    update(sample, gate) {
        return updated(this.raw.update(f64(sample), gate));
    }
    /** The estimates after each of T samples, given as rows. */
    track(samples, gate) {
        return this.raw.track(samples instanceof Matrix ? samples.data : packed(samples), this.phases, gate).map((e) => new PolyphaseEstimate(e));
    }
    smooth() {
        return this.raw.smooth().map((e) => new PolyphaseEstimate(e));
    }
}
const skew = (w, n) => {
    if (w === undefined)
        return new Float64Array(n * n);
    if (typeof w === "number")
        return Float64Array.of(0, -w, w, 0);
    if (w instanceof Matrix || "rows" in w || (Array.isArray(w) && Array.isArray(w[0])))
        return Matrix.from(w).data;
    const v = w;
    return v.length === 1 ? Float64Array.of(0, -v[0], v[0], 0) : Float64Array.of(0, -v[2], v[1], v[2], 0, -v[0], -v[1], v[0], 0);
};
/** The motions of a group as versors of PGA or CGA, with coordinates of their errors in the frame of the body or of the world. */
export class MotorStates extends Handle {
    constructor(raw, space) {
        super(raw);
        this.space = space;
    }
    static pga(space, group = "rigid", side = "body") {
        return new MotorStates(W.WMotorStates.pga(space.raw, group, side === "world"), space.galileanSpace());
    }
    static cga(space, group = "rigid", side = "body") {
        return new MotorStates(W.WMotorStates.cga(space.raw, group, side === "world"), space.minkowskiSpace());
    }
    get dimension() {
        return this.raw.dimension;
    }
    /** The dimension of the Euclidean space. */
    get n() {
        return this.raw.n;
    }
    /** The versor of `x ↦ s R x + t`. */
    encode(rotation, translation, scale = 1) {
        const n = this.n;
        const r = rotation === null ? Matrix.identity(n) : typeof rotation === "number" ? new Matrix(2, 2, f64([Math.cos(rotation), -Math.sin(rotation), Math.sin(rotation), Math.cos(rotation)])) : Matrix.from(rotation);
        return new Similitude(this.raw.encode(r.data, f64(translation), scale));
    }
    decode(versor) {
        const n = this.n;
        const x = this.raw.decode(versor.raw);
        return { rotation: mat(x.slice(0, n * n), n, n), translation: x.slice(n * n, n * n + n), scale: x[n * n + n] };
    }
    /** The coordinates of a velocity or of a small motion. */
    change(linear, angular, scale = 0) {
        return this.raw.change(f64(linear), skew(angular, this.n), scale);
    }
    /** Independent errors with one deviation for lengths, for angles and for relative lengths. */
    covariance(linear, angular, scale = 0) {
        return new Covariance(this.raw.covariance(linear, angular, scale));
    }
    changeVersor(change) {
        return new Similitude(this.raw.changeVersor(f64(change)));
    }
    moveBy(x, change) {
        return new Similitude(this.raw.moveBy(x.raw, f64(change)));
    }
    difference(x, y) {
        return this.raw.difference(x.raw, y.raw);
    }
    /** The same versors for a {@link KalmanFilter} with other states or with functions of its own. */
    toStates() {
        return States.of(this.raw.toStates(), this.space);
    }
    /** @internal */
    get versorSpace() {
        return this.space;
    }
    /** Which errors of a pose are uncorrelated because of the symmetry of the markers. */
    poseSymmetry(markers) {
        const s = this.raw.poseSymmetry(packed(markers));
        const p = s.pattern();
        const d = Math.round(Math.sqrt(p.length));
        return {
            order: s.order,
            modeCount: s.modeCount,
            pattern: Array.from({ length: d }, (_, i) => Array.from(p.slice(i * d, (i + 1) * d), (x) => x === 1)),
            defect: (c) => s.defect(noiseOf(c)),
        };
    }
}
const motorOf = (e) => ({ mean: new Similitude(e.mean()), covariance: new Covariance(e.covariance()) });
/** The Kalman filter for a pose. */
export class MotorFilter extends Handle {
    constructor(states, mean, covariance, options = {}) {
        super(new W.WMotorFilter(states.raw, mean.raw, noiseOf(covariance), options.mode ?? "iterated", ruleOf(options), options.history ?? false));
        this.states = states;
    }
    get estimate() {
        return motorOf(this.raw.estimate());
    }
    /** The estimated pose as a rotation matrix, a translation and a scale. */
    get pose() {
        return this.states.decode(this.estimate.mean);
    }
    get logLikelihood() {
        return this.raw.logLikelihood;
    }
    /** A motion with a constant velocity, given in coordinates of {@link MotorStates.change}. The noise is that of the step. */
    predictVelocity(velocity, time, noise, frame = "body") {
        this.raw.predictVelocity(f64(velocity), time, noiseOf(noise), frame);
    }
    /** A measured motion with its covariance. */
    predictMotion(motion, covariance, frame = "body") {
        this.raw.predictMotion(motion.raw, noiseOf(covariance), frame);
    }
    /** Known points of the body and their measured positions in the world, or with `seenFrom: "body"` the reverse. */
    updatePoints(points, measured, noise, seenFrom = "world") {
        return updated(this.raw.updatePoints(packed(points), packed(measured), noiseOf(noise), seenFrom));
    }
    updateDirections(directions, measured, noise, seenFrom = "world") {
        return updated(this.raw.updateDirections(packed(directions), packed(measured), noiseOf(noise), seenFrom));
    }
    updatePlanes(normals, distances, measuredNormals, measuredDistances, noise, seenFrom = "world") {
        return updated(this.raw.updatePlanes(packed(normals), f64(distances), packed(measuredNormals), f64(measuredDistances), noiseOf(noise), seenFrom));
    }
    /** Measured points that lie on known planes. */
    updatePointsOnPlanes(points, normals, distances, noise, pointsOf = "body") {
        return updated(this.raw.updatePointsOnPlanes(packed(points), packed(normals), f64(distances), noiseOf(noise), pointsOf));
    }
    /**
     * The images of known points in a camera, which takes the coordinates of the sensor frame to the image. Leave out points behind the camera. With
     * `seenFrom: "body"` the camera is on the body and the points belong to the world.
     */
    updateCameraPoints(camera, points, measured, noise, seenFrom = "body") {
        return updated(this.raw.updateCameraPoints(camera.raw, packed(points), packed(measured), noiseOf(noise), seenFrom));
    }
    /**
     * The images of known lines in a camera. A measured line is given by two of its points, which need not be the images of special points of the known
     * line. The noise is the one of the distances of these two points from the image of the known line.
     */
    updateCameraLines(camera, lines, measured, noise, seenFrom = "body") {
        return updated(this.raw.updateCameraLines(camera.raw, packed(lines.points), packed(lines.directions), packed(measured.starts), packed(measured.ends), noiseOf(noise), seenFrom));
    }
    /** A measurement given by a function of the versor with its rates, which returns numbers. */
    updateNumbers(f, value, noise) {
        const g = (x) => tangentOut(f(new SimilitudeTangent(x, this.states.versorSpace)), x.count);
        return updated(this.raw.updateNumbers(g, f64(value), noiseOf(noise)));
    }
    normalizedErrorSquared(x) {
        return this.raw.normalizedErrorSquared(x.raw);
    }
    sample(seed, count) {
        return this.raw.sample(seed, count).map((s) => new Similitude(s));
    }
    smooth() {
        return this.raw.smooth().map(motorOf);
    }
}
/** The filter for a body with an inertial sensor: attitude, velocity, position, and the biases of the sensor. */
export class InertialFilter extends Handle {
    constructor(start, options = {}) {
        super(new W.WInertialFilter(Matrix.from(start.rotation).data, f64(start.velocity), f64(start.position), noiseOf(start.covariance), f64(start.biases ?? [0, 0, 0, 0, 0, 0]), noiseOf(start.biasCovariance ?? 0), f64(start.gravity ?? [0, 0, -9.81]), options.mode ?? "iterated", ruleOf(options), options.history ?? false, start.coningCorrection ?? false));
    }
    get rotation() {
        return mat(this.raw.rotation(), 3, 3);
    }
    get velocity() {
        return this.raw.velocity();
    }
    get position() {
        return this.raw.position();
    }
    get biases() {
        return this.raw.biases();
    }
    get landmarks() {
        const p = this.raw.landmarks();
        return mat(p, p.length / 3, 3);
    }
    get covariance() {
        return new Covariance(this.raw.covariance());
    }
    /** The position with its covariance along the axes of the world. */
    get positionEstimate() {
        return estimateOf(this.raw.vector(2));
    }
    get velocityEstimate() {
        return estimateOf(this.raw.vector(1));
    }
    get logLikelihood() {
        return this.raw.logLikelihood;
    }
    /** A step with the measured angular velocity and acceleration, and the noise of both and of the biases in this step. */
    predict(angularVelocity, acceleration, time, noise, biasNoise = 0) {
        this.raw.predict(f64(angularVelocity), f64(acceleration), time, noiseOf(noise), noiseOf(biasNoise));
    }
    /** The measured position of the body, or of a point of the body. */
    updatePosition(value, noise, offset = [0, 0, 0]) {
        return updated(this.raw.updatePosition(f64(value), noiseOf(noise), f64(offset)));
    }
    updateVelocity(value, noise, seenFrom = "world") {
        return updated(this.raw.updateVelocity(f64(value), noiseOf(noise), seenFrom));
    }
    /** Known directions of the world, as the body sees them. */
    updateDirections(directions, measured, noise) {
        return updated(this.raw.updateDirections(packed(directions), packed(measured), noiseOf(noise)));
    }
    /** Known points of the world, as the body sees them. */
    updatePoints(points, measured, noise) {
        return updated(this.raw.updatePoints(packed(points), packed(measured), noiseOf(noise)));
    }
    /** Adds an unknown point of the world that the body sees, and gives its index. */
    addLandmark(seen, noise) {
        return this.raw.addLandmark(f64(seen), noiseOf(noise));
    }
    updateLandmarks(indices, measured, noise) {
        return updated(this.raw.updateLandmarks(Uint32Array.from(indices), packed(measured), noiseOf(noise)));
    }
}
const motionOf = (e) => ({
    subspace: new Subspace(e.subspace()),
    velocity: new Bivector(e.velocity()),
    covariance: new Covariance(e.covariance()),
});
/** The filter for a subspace that turns with an unknown velocity. */
export class SubspaceMotionFilter extends Handle {
    /** The covariance belongs to the turn of the subspace, and then to its velocity. */
    constructor(start, velocity, covariance, options = {}) {
        super(new W.WSubspaceMotionFilter(start.raw, velocity.raw, noiseOf(covariance), options.mode ?? "iterated", ruleOf(options), options.history ?? false));
    }
    get estimate() {
        return motionOf(this.raw.estimate());
    }
    /** `acceleration` is the spectral density of a random change of the velocity. */
    predict(time, acceleration) {
        this.raw.predict(time, acceleration);
    }
    /** Measured vectors that lie in the subspace. */
    updateVectors(vectors, variance) {
        return updated(this.raw.updateVectors(packed(vectors), noiseOf(variance)));
    }
    updateSubspace(blade, noise) {
        return updated(this.raw.updateSubspace(blade.raw, noiseOf(noise)));
    }
    smooth() {
        return this.raw.smooth().map(motionOf);
    }
}
/** The filter for a circle, a sphere or another round object of CGA. */
export class RoundFilter extends Handle {
    /** `direction` is the plane of a circle in space. Leave it out for a circle in the plane and a sphere in space. */
    constructor(space, start, covariance, options = {}) {
        const d = start.direction;
        super(new W.WRoundFilter(space.raw, d ? d.grade : start.center.length, f64(start.center), d && d.raw.copy(), start.radius, noiseOf(covariance), options.mode ?? "iterated", ruleOf(options), options.history ?? false));
    }
    get center() {
        return this.raw.center();
    }
    get radius() {
        return this.raw.radius();
    }
    get direction() {
        const d = this.raw.direction();
        return d ? new Subspace(d) : null;
    }
    get covariance() {
        return new Covariance(this.raw.covariance());
    }
    predictMotion(states, motion, covariance) {
        this.raw.predictMotion(states.raw, motion.raw, noiseOf(covariance));
    }
    /** Measured points of the object. */
    updatePoints(points, variance) {
        return updated(this.raw.updatePoints(packed(points), noiseOf(variance)));
    }
}
