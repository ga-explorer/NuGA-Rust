/** Kalman filters for vectors, versors, subspaces, poses, circles and polyphase signals (Rust module `nuga::filtering`). */
import * as W from "../wasm/nuga_wasm.js";
import { ScalarJet, SimilitudeTangent, SubspaceTangent, type NumberLike } from "./calculus.js";
import { Bivector, plainComplex, Similitude, Space, Subspace, type Cga, type ComplexArray, type ComplexLike, type Pga, type SymmetryGroup } from "./core.js";
import { f64, Handle, mat, Matrix, type MatrixLike, type VectorLike } from "./internal.js";
import { ModeDecomposition, packed, type PointsLike } from "./modes.js";
import type { ProjectiveMap, SpaceOutermorphism } from "./outermorphisms.js";

// ------------------------------------------------------------------------------------------------------------ covariances
/** A covariance, or the variance of each number, or one variance for all numbers, or a noise that the filter estimates. */
export type CovarianceLike = number | VectorLike | MatrixLike | Covariance | NoiseEstimate | MappedNoise;
/** @internal */
export const noiseOf = (c: CovarianceLike): W.WNoise => {
  if (typeof c === "number") return W.WNoise.same(c);
  if (c instanceof Covariance) return W.WNoise.any(c.raw);
  if (c instanceof NoiseEstimate) return W.WNoise.estimate(c.raw);
  if (c instanceof MappedNoise) return W.WNoise.mapped(c.estimate.raw, c.matrix.data, c.matrix.rows);
  if (c instanceof Matrix || "rows" in c || (Array.isArray(c) && Array.isArray(c[0]))) return W.WNoise.any(Covariance.from(c).raw);
  return W.WNoise.variances(f64(c as VectorLike));
};

/** A covariance, stored as a square root, together with the directions about which nothing is known. */
export class Covariance extends Handle<W.WCovariance> {
  /** For one variance for all numbers, give the dimension. */
  static from(c: CovarianceLike, dimension?: number): Covariance {
    if (c instanceof Covariance) return c;
    if (typeof c === "number") return new Covariance(noiseOf(c).sized(dimension ?? 1));
    if (c instanceof NoiseEstimate || c instanceof MappedNoise) return new Covariance(noiseOf(c).sized(dimension ?? c.dimension));
    if (!(c instanceof Matrix) && !("rows" in c) && !(Array.isArray(c) && Array.isArray(c[0]))) {
      return new Covariance(W.WNoise.variances(f64(c as VectorLike)).sized((c as VectorLike).length));
    }
    const m = Matrix.from(c as MatrixLike);
    return new Covariance(W.WCovariance.fromMatrix(m.data, m.rows));
  }
  static fromDeviations(deviations: VectorLike): Covariance {
    return new Covariance(W.WCovariance.fromDeviations(f64(deviations)));
  }
  /** The covariance `S Sᵀ`. */
  static fromRoot(root: MatrixLike): Covariance {
    const s = Matrix.from(root);
    return new Covariance(W.WCovariance.fromRoot(s.data, s.rows, s.cols));
  }
  static zero(n: number): Covariance {
    return new Covariance(W.WCovariance.zero(n));
  }
  /** Nothing is known: no large number stands for the missing information. */
  static unknown(n: number): Covariance {
    return new Covariance(W.WCovariance.unknown(n));
  }
  /** Nothing is known in the directions of the columns, and the rest is exact. */
  static unknownIn(directions: MatrixLike): Covariance {
    const d = Matrix.from(directions);
    return new Covariance(W.WCovariance.unknownIn(d.data, d.rows, d.cols));
  }
  /** The covariance of independent quantities, one block after the other. */
  static join(...parts: Covariance[]): Covariance {
    return new Covariance(W.WCovariance.join(parts.map((p) => p.raw.copy())));
  }
  static fromBlade(blade: Subspace): Covariance {
    return new Covariance(W.WCovariance.fromBlade(blade.raw));
  }
  get dimension(): number {
    return this.raw.dimension;
  }
  /** False if nothing is known in some direction. */
  get isFinite(): boolean {
    return this.raw.isFinite();
  }
  get matrix(): Matrix {
    return mat(this.raw.matrix(), this.dimension, this.dimension);
  }
  get root(): Matrix {
    const s = this.raw.root();
    return mat(s, this.dimension, s.length / this.dimension);
  }
  /** Columns that span the directions about which nothing is known. */
  get unknownDirections(): Matrix {
    const s = this.raw.unknownDirections();
    return mat(s, this.dimension, s.length / this.dimension);
  }
  get deviations(): Float64Array {
    return this.raw.deviations();
  }
  plus(o: CovarianceLike): Covariance {
    return new Covariance(this.raw.plus(Covariance.from(o, this.dimension).raw));
  }
  /** `F P Fᵀ`, for a matrix or an outermorphism F. */
  map(f: MatrixLike | SpaceOutermorphism): Covariance {
    const m = "outputSpace" in f ? f.matrix : Matrix.from(f);
    return new Covariance(this.raw.map(m.data, m.rows));
  }
  block(...indices: number[]): Covariance {
    return new Covariance(this.raw.block(Uint32Array.from(indices)));
  }
  /** `eᵀ P⁻¹ e`. */
  normalizedSquare(error: VectorLike): number {
    return this.raw.normalizedSquare(f64(error));
  }
  /** The Riemannian distance, which does not depend on the units. */
  distance(o: CovarianceLike): number {
    return this.raw.distance(Covariance.from(o, this.dimension).raw);
  }
  /** The covariance as a Lagrangian blade of a space with twice the dimension. */
  toBlade(): Subspace {
    return new Subspace(this.raw.toBlade());
  }
  /** For a covariance of (Re z, Im z): zeros for a proper signal, and at most 1. */
  circularityCoefficients(): Float64Array {
    return this.raw.circularityCoefficients();
  }
}

// ------------------------------------------------------------------------------------------------------------- robust losses
/**
 * A distribution of the errors with heavier tails than the normal one. It gives distant groups of numbers a small weight.
 *
 * With Huber's loss, a group that is more than `threshold` standard deviations away pulls with a constant force. Student's t distribution leaves
 * almost no influence to a very distant group. `groupSize` numbers in a row get a common weight, or all numbers of an object if it is not given.
 */
export type RobustLoss = { kind: "huber"; threshold?: number; groupSize?: number } | { kind: "student"; degreesOfFreedom?: number; groupSize?: number };
/** The probability of an outlier test, such as 0.999, or a robust loss. */
export type Outliers = number | RobustLoss;
const codeOf = (o: Outliers | undefined): Float64Array | undefined => {
  if (o === undefined) return undefined;
  if (typeof o === "number") return Float64Array.of(o);
  return o.kind === "huber" ? Float64Array.of(1, o.threshold ?? 0, o.groupSize ?? 0) : Float64Array.of(2, o.degreesOfFreedom ?? 4, o.groupSize ?? 0);
};
/** @internal */
export const lossCode = (loss: RobustLoss | undefined): Float64Array | undefined => codeOf(loss);
const ruleOf = (o: { gate?: number; loss?: RobustLoss }): Float64Array | undefined => {
  if (o.gate !== undefined && o.loss) throw new Error("choose a gate or a robust loss, not both");
  return codeOf(o.gate ?? o.loss);
};

// ----------------------------------------------------------------------------------------------------- estimation of the noise
export interface NoiseEstimateOptions {
  /** What can change: the whole matrix, the variance of each number, one factor, or all matrices with the symmetry of a group. */
  structure?: "full" | "diagonal" | "scale" | SymmetryGroup;
  /** The number of samples that the first guess is worth. The default is 1. */
  confidence?: number;
  /** The number of measurements after which old ones are forgotten, for a noise that changes slowly. */
  memory?: number;
}
/**
 * A noise covariance that a filter estimates. It takes the place of the covariance in the methods of the filters, which change it with each
 * measurement. Several objects in one measurement can share one estimate for a single object.
 */
export class NoiseEstimate extends Handle<W.WNoiseEstimate> {
  constructor(dimension: number, start: CovarianceLike, options: NoiseEstimateOptions = {}) {
    const s = options.structure ?? "full";
    const isName = typeof s === "string";
    super(new W.WNoiseEstimate(dimension, noiseOf(start), isName ? s : "", isName ? undefined : s.raw.copy(), options.confidence ?? 1, options.memory));
  }
  get dimension(): number {
    return this.raw.dimension;
  }
  /** The present estimate. */
  get matrix(): Matrix {
    return mat(this.raw.matrix(), this.dimension, this.dimension);
  }
  /** The standard deviation of the error of each variance on the diagonal of the matrix. */
  get varianceDeviations(): Float64Array {
    return this.raw.varianceDeviations();
  }
  /** True to use the present value without changing it. */
  get isFixed(): boolean {
    return this.raw.isFixed;
  }
  set isFixed(value: boolean) {
    this.raw.setFixed(value);
  }
  /** The noise `G w` for a noise w with this covariance, such as an acceleration that changes a velocity and a position. */
  through(matrix: MatrixLike): MappedNoise {
    return new MappedNoise(this, Matrix.from(matrix));
  }
}
/** The noise `G w` for a noise w with an estimated covariance. */
export class MappedNoise {
  constructor(readonly estimate: NoiseEstimate, readonly matrix: Matrix) {
    if (matrix.cols !== estimate.dimension) throw new Error("the matrix needs one column for each coordinate of the noise");
  }
  get dimension(): number {
    return this.matrix.rows;
  }
}
/** A filter that can say how probable its measurements are. */
export interface LikelihoodFilter {
  /** @internal */
  readonly raw: { tell(report: W.WFitReport): void };
}
export interface NoiseFit<F> {
  /** The largest logarithm of the likelihood. */
  logLikelihood: number;
  /** The filter with the final noise after all measurements. */
  filter: F;
  iterations: number;
  isConverged: boolean;
}
/**
 * Finds the noise with the largest likelihood for recorded data.
 *
 * `run` makes a filter, gives it all the data, and returns it. The filter must use the estimates, which hold the result at the end. The tolerance is
 * the size of the last step in standard deviations.
 */
export const fitNoise = <F extends LikelihoodFilter>(run: () => F, estimates: NoiseEstimate[], options: { maxIterations?: number; tolerance?: number } = {}): NoiseFit<F> => {
  const filters: F[] = [];
  const once = (report: W.WFitReport) => {
    const f = run();
    f.raw.tell(report);
    filters.push(f);
  };
  const [logLikelihood, best, iterations, converged] = W.fitNoise(once, estimates.map((e) => e.raw.same()), options.maxIterations ?? 50, options.tolerance ?? 1e-6);
  return { logLikelihood, filter: filters[best], iterations, isConverged: converged === 1 };
};

export interface UpdateResult {
  innovation: Float64Array;
  normalizedInnovation: Float64Array;
  normalizedInnovationSquared: number;
  logLikelihood: number;
  /** False if the gate refused the measurement. */
  isAccepted: boolean;
  isConverged: boolean;
  /** With a robust loss, the weight of each group of numbers. A small weight belongs to a wrong measurement. */
  weights?: Float64Array;
}
const updated = (r: W.WUpdateResult): UpdateResult => {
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

export interface FilterOptions {
  /** Keep what {@link KalmanFilter.smooth} needs. The default is false. */
  history?: boolean;
  /** Refuse a measurement that is less probable than `1 − gate` of the correct ones, for example 0.999. */
  gate?: number;
  /** Lower the influence of wrong measurements, in place of a gate. */
  loss?: RobustLoss;
}
export type UpdateMode = "iterated" | "single_step" | "invariant" | "unscented" | "quadrature" | `quadrature-${number}`;
export interface StateFilterOptions extends FilterOptions {
  mode?: UpdateMode;
}

// -------------------------------------------------------------------------------------------------------- linear filters
export interface VectorEstimate {
  mean: Float64Array;
  covariance: Covariance;
}
const estimateOf = (e: W.WVectorEstimate): VectorEstimate => ({ mean: e.mean(), covariance: new Covariance(e.covariance()) });
const matrixFor = (h: MatrixLike | VectorLike, cols: number): Float64Array => {
  if (Array.isArray(h) && typeof h[0] === "number") return f64(h as unknown as number[]);
  if (h instanceof Float64Array) return h;
  const m = Matrix.from(h as MatrixLike);
  if (m.cols !== cols) throw new Error(`expected a matrix with ${cols} columns, got ${m.cols}`);
  return m.data;
};

/** The Kalman filter `x' = F x + b + w`, `y = H x + v` with square roots of the covariances. */
export class LinearKalmanFilter extends Handle<W.WLinearKalmanFilter> {
  private readonly outliers?: Outliers;
  constructor(mean: VectorLike, covariance: CovarianceLike, options: FilterOptions = {}) {
    super(new W.WLinearKalmanFilter(f64(mean), noiseOf(covariance), options.history ?? false));
    ruleOf(options);
    this.outliers = options.gate ?? options.loss;
  }
  get mean(): Float64Array {
    return this.raw.mean();
  }
  get covariance(): Covariance {
    return new Covariance(this.raw.covariance());
  }
  get logLikelihood(): number {
    return this.raw.logLikelihood;
  }
  predict(f: MatrixLike, noise: CovarianceLike, offset?: VectorLike): void {
    this.raw.predict(Matrix.from(f).data, noiseOf(noise), offset && f64(offset));
  }
  /** NaN in the measured numbers means that a number is missing. H can be one row. */
  update(measured: VectorLike, h: MatrixLike | VectorLike, noise: CovarianceLike, outliers = this.outliers): UpdateResult {
    return updated(this.raw.update(f64(measured), matrixFor(h, this.raw.mean().length), noiseOf(noise), codeOf(outliers)));
  }
  smooth(): VectorEstimate[] {
    return this.raw.smooth().map(estimateOf);
  }
}

/** The Kalman filter of a system with a symmetry, with one small filter for each mode. */
export class SymmetricKalmanFilter extends Handle<W.WSymmetricKalmanFilter> {
  constructor(readonly modes: ModeDecomposition, mean: VectorLike, covariance: CovarianceLike, options: FilterOptions = {}) {
    super(new W.WSymmetricKalmanFilter(modes.raw, f64(mean), noiseOf(covariance), options.history ?? false));
  }
  get mean(): Float64Array {
    return this.raw.mean();
  }
  get covariance(): Covariance {
    return new Covariance(this.raw.covariance());
  }
  /** The covariances that the filter computes, one for each mode. */
  modeCovariances(): Covariance[] {
    return this.raw.modeCovariances().map((c) => new Covariance(c));
  }
  get logLikelihood(): number {
    return this.raw.logLikelihood;
  }
  predict(f: MatrixLike, noise: CovarianceLike, offset?: VectorLike): void {
    this.raw.predict(Matrix.from(f).data, noiseOf(noise), offset && f64(offset));
  }
  update(measured: VectorLike, h: MatrixLike, noise: CovarianceLike, gate?: number): UpdateResult {
    return updated(this.raw.update(f64(measured), Matrix.from(h).data, noiseOf(noise), gate));
  }
  smooth(): VectorEstimate[] {
    return this.raw.smooth().map(estimateOf);
  }
}

/** One update as a projection in a space with one dimension for each source of uncertainty. */
export class UpdateGeometry extends Handle<W.WUpdateGeometry> {
  private readonly sizes: [number, number];
  constructor(mean: VectorLike, covariance: CovarianceLike, measured: VectorLike, h: MatrixLike | VectorLike, noise: CovarianceLike) {
    super(new W.WUpdateGeometry(f64(mean), noiseOf(covariance), f64(measured), matrixFor(h, mean.length), noiseOf(noise)));
    this.sizes = [mean.length, measured.length];
  }
  get dimensions(): number {
    return this.raw.dimensions;
  }
  /** One row for each state. */
  get stateVectors(): Matrix {
    return mat(this.raw.stateVectors(), this.sizes[0], this.dimensions);
  }
  /** One row for each measured number. */
  get measurementVectors(): Matrix {
    return mat(this.raw.measurementVectors(), this.sizes[1], this.dimensions);
  }
  /** What the measurement leaves of the state vectors. Their scalar products are the new covariance. */
  get errorVectors(): Matrix {
    return mat(this.raw.errorVectors(), this.sizes[0], this.dimensions);
  }
  get dataVector(): Float64Array {
    return this.raw.dataVector();
  }
  get measurementBlade(): Subspace {
    return new Subspace(this.raw.measurementBlade());
  }
  get estimate(): Float64Array {
    return this.raw.estimate();
  }
  get covariance(): Covariance {
    return new Covariance(this.raw.covariance());
  }
  get logLikelihood(): number {
    return this.raw.logLikelihood();
  }
}

export interface SteadyState {
  /** The covariance after a prediction. */
  prediction: Covariance;
  /** The covariance after an update. */
  estimate: Covariance;
  gain: Matrix;
  /** `F (1 − K H)`. */
  closedLoop: Matrix;
  /** The absolute values of the eigenvalues of the closed loop. */
  poles: Float64Array;
  isStable: boolean;
  /** The number of small problems that were solved. */
  modeCount: number;
}
const steadyOf = (s: W.WSteadyState): SteadyState => {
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
export class FilterStep extends Handle<W.WFilterStep> {
  constructor(f: MatrixLike, noise: CovarianceLike, h: MatrixLike, measurementNoise: CovarianceLike) {
    const [F, H] = [Matrix.from(f), Matrix.from(h)];
    super(new W.WFilterStep(F.data, F.rows, noiseOf(noise), H.data, H.rows, noiseOf(measurementNoise)));
  }
  /** The blade of the covariance after some steps. */
  apply(blade: Subspace, count = 1): Subspace {
    return new Subspace(this.raw.apply(blade.raw, count));
  }
  steadyState(): SteadyState {
    return steadyOf(this.raw.steadyState());
  }
}

/** The transfer matrices of a steady filter at an angle in radians for each step. */
export class SteadyResponse extends Handle<W.WSteadyResponse> {
  constructor(step: FilterStep) {
    super(new W.WSteadyResponse(step.raw));
  }
  at(angle: number, kind: "filter" | "prediction" | "smoother" = "filter"): ComplexArray {
    return plainComplex(this.raw.at(kind, angle));
  }
}

/** Compares the filter for averaged noise, which has the symmetry, with the best filter. */
export class AveragedFilterReport extends Handle<W.WAveragedFilterReport> {
  constructor(group: SymmetryGroup, measurementGroup: SymmetryGroup, f: MatrixLike, noise: CovarianceLike, h: MatrixLike, measurementNoise: CovarianceLike) {
    super(new W.WAveragedFilterReport(group.raw, measurementGroup.raw, Matrix.from(f).data, noiseOf(noise), Matrix.from(h).data, noiseOf(measurementNoise)));
  }
  /** The covariance that the symmetric filter reports. */
  get averaged(): Covariance {
    return new Covariance(this.raw.averaged());
  }
  /** The covariance of its true error. */
  get actual(): Covariance {
    return new Covariance(this.raw.actual());
  }
  get optimal(): Covariance {
    return new Covariance(this.raw.optimal());
  }
  /** The ratio of the total variances of the two filters, minus 1. */
  get loss(): number {
    return this.raw.loss;
  }
}

/** The filter for a model that is constant in a rotating frame. */
export class RotatingFrameFilter extends Handle<W.WRotatingFrameFilter> {
  /** The step is in the frame, which turns by `angle` in each step. States and measurements are pairs (Re, Im) of complex numbers. */
  constructor(mean: VectorLike, covariance: CovarianceLike, step: FilterStep, angle: number, measurements: number, options: { steady?: boolean } = {}) {
    super(new W.WRotatingFrameFilter(f64(mean), noiseOf(covariance), step.raw, W.frameRotation(angle, mean.length / 2), W.frameRotation(angle, measurements / 2), options.steady ?? false));
  }
  /** The estimate in the fixed frame. */
  get estimate(): VectorEstimate {
    return estimateOf(this.raw.estimate());
  }
  get frameEstimate(): VectorEstimate {
    return estimateOf(this.raw.frameEstimate());
  }
  predict(offset?: VectorLike): void {
    this.raw.predict(offset && f64(offset));
  }
  update(measured: VectorLike, outliers?: Outliers): UpdateResult {
    return updated(this.raw.update(f64(measured), codeOf(outliers)));
  }
  smooth(): VectorEstimate[] {
    return this.raw.smooth().map(estimateOf);
  }
  steadyState(): SteadyState {
    return steadyOf(this.raw.steadyState());
  }
}

export const Filtering = {
  /** The principal angles that say how well a state is seen, in growing order. A zero belongs to a state that cannot be seen. */
  observabilityAngles(f: MatrixLike, h: MatrixLike): Float64Array {
    const [F, H] = [Matrix.from(f), Matrix.from(h)];
    return W.observabilityAngles(F.data, F.rows, H.data, H.rows);
  },
  /** The steady state of a system with a symmetry, from one small problem for each mode. */
  symmetricSteadyState(modes: ModeDecomposition, f: MatrixLike, noise: CovarianceLike, h: MatrixLike, measurementNoise: CovarianceLike): SteadyState {
    const H = Matrix.from(h);
    return steadyOf(W.symmetricSteadyState(modes.raw, Matrix.from(f).data, noiseOf(noise), H.data, H.rows, noiseOf(measurementNoise)));
  },
  /** Wiener's filter for `s' = a s + w` in noise: the gain at the frequencies `2πk/period`, and the variance of the error. */
  scalarWienerFilter(a: number, noise: number, measurementNoise: number, period: number): { gain: Float64Array; variance: number } {
    const r = W.scalarWienerFilter(a, noise, measurementNoise, period);
    return { gain: r.slice(0, period), variance: r[period] };
  },
  /** The part of a matrix on pairs (Re, Im) that commutes with J, and the part that reverses it. */
  mirrorParts(p: MatrixLike): { complexLinear: Matrix; mirror: Matrix } {
    const m = Matrix.from(p);
    const r = W.mirrorParts(m.data, m.rows);
    const half = m.rows * m.rows;
    return { complexLinear: mat(r.slice(0, half), m.rows, m.rows), mirror: mat(r.slice(half), m.rows, m.rows) };
  },
  frameRotation(angle: number, copies = 1): Matrix {
    return mat(W.frameRotation(angle, copies), 2 * copies, 2 * copies);
  },
  /**
   * The sum of independent normalised squares divided by their total number of degrees of freedom, with the limits for a filter whose covariance is
   * right.
   */
  checkConsistency(squares: VectorLike, totalDegreesOfFreedom: number, probability = 0.95): { mean: number; lower: number; upper: number; pValue: number; isConsistent: boolean } {
    const [mean, lower, upper, pValue] = W.checkConsistency(f64(squares), totalDegreesOfFreedom, probability);
    return { mean, lower, upper, pValue, isConsistent: mean >= lower && mean <= upper };
  },
  chiSquaredQuantile(probability: number, degreesOfFreedom: number): number {
    return W.chiSquaredQuantile(probability, degreesOfFreedom);
  },
  /** One step of inertial navigation without a filter. `slopes` are the changes per second of the angular velocity and of the acceleration. */
  inertialStep(
    state: Navigation, angularVelocity: VectorLike, acceleration: VectorLike, time: number, gravity: VectorLike = [0, 0, -9.81], slopes: VectorLike = [0, 0, 0, 0, 0, 0],
  ): Navigation {
    const x = Float64Array.from([...Matrix.from(state.rotation).data, ...Array.from(state.velocity), ...Array.from(state.position)]);
    const y = W.inertialStep(x, f64(angularVelocity), f64(acceleration), time, f64(gravity), f64(slopes));
    return { rotation: mat(y.slice(0, 9), 3, 3), velocity: y.slice(9, 12), position: y.slice(12, 15) };
  },
};
export interface Navigation {
  rotation: MatrixLike;
  velocity: VectorLike;
  position: VectorLike;
}

// ------------------------------------------------------------------------------------------------ states of several kinds
/** A vector, a versor, a subspace, or an array of states. */
export type StateValue = VectorLike | Similitude | Subspace | StateValue[];
/** What a function of a state gets: an array of numbers with rates, a versor or subspace with rates, or an array of these. */
export type StateTangent = ScalarJet[] | SimilitudeTangent | SubspaceTangent | StateTangent[];
export type StateTangentResult = NumberLike | NumberLike[] | SimilitudeTangent | SubspaceTangent | StateTangentResult[];
// eslint-disable-next-line @typescript-eslint/no-explicit-any
export type StateFunction = (x: any) => StateTangentResult;

const isNumbers = (x: ArrayLike<unknown>): boolean => x.length === 0 || typeof x[0] === "number" || x[0] instanceof ScalarJet;
const stateIn = (x: StateValue): W.WState => {
  if (x instanceof Similitude) return W.WState.versor(x.raw);
  if (x instanceof Subspace) return W.WState.subspace(x.raw);
  return isNumbers(x as VectorLike) ? W.WState.vector(f64(x as VectorLike)) : W.WState.product((x as StateValue[]).map(stateIn));
};
const stateOut = (x: W.WState): StateValue => {
  if (x.kind === "vector") return x.toVector()!;
  if (x.kind === "versor") return new Similitude(x.toVersor()!);
  return x.kind === "subspace" ? new Subspace(x.toSubspace()!) : x.parts().map(stateOut);
};
type Layout = Space | null | Layout[];
const tangentIn = (x: W.WStateTangent, layout: Layout): StateTangent => {
  if (x.kind === "vector") return x.toNumbers().map((s) => new ScalarJet(s));
  if (x.kind === "versor") return new SimilitudeTangent(x.toVersor()!, layout as Space);
  if (x.kind === "subspace") return new SubspaceTangent(x.toSubspace()!, layout as Space);
  return x.parts().map((p, i) => tangentIn(p, (layout as Layout[])[i]));
};
const tangentOut = (y: StateTangentResult, count: number): W.WStateTangent => {
  if (y instanceof SimilitudeTangent) return W.WStateTangent.versor(y.raw);
  if (y instanceof SubspaceTangent) return W.WStateTangent.subspace(y.raw);
  if (typeof y === "number" || y instanceof ScalarJet) y = [y];
  if (!isNumbers(y)) return W.WStateTangent.product((y as StateTangentResult[]).map((p) => tangentOut(p, count)));
  const numbers = (y as NumberLike[]).map((s) => (typeof s === "number" ? W.WScalarJet.fromRates(s, new Float64Array(count)) : s.raw.copy()));
  return W.WStateTangent.numbers(numbers);
};
const stateFunction = (f: StateFunction, layout: Layout) => (x: W.WStateTangent) => tangentOut(f(tangentIn(x, layout)), x.count);

/** The states that a filter estimates, with the coordinates of a change of the state. */
export class States extends Handle<W.WStates> {
  private constructor(raw: W.WStates, /** @internal */ readonly layout: Layout) {
    super(raw);
  }
  static vectors(n: number): States {
    return new States(W.WStates.vectors(n), null);
  }
  /** The versors that are products of exponentials of some bivectors, or of all. `side` says in which frame an error is given. */
  static versors(space: Space, generators: Bivector[] = [], side: "body" | "world" = "body"): States {
    return new States(W.WStates.versors(space.raw, generators.map((b) => b.raw.copy()), side === "world"), space);
  }
  static subspaces(space: Space, dimension: number): States {
    return new States(W.WStates.subspaces(space.raw, dimension), space);
  }
  static product(...parts: States[]): States {
    return new States(W.WStates.product(parts.map((p) => p.raw.copy())), parts.map((p) => p.layout));
  }
  /** @internal */
  static of(raw: W.WStates, layout: Layout): States {
    return new States(raw, layout);
  }
  /** The number of coordinates of a change. */
  get dimension(): number {
    return this.raw.dimension;
  }
  moveBy(x: StateValue, change: VectorLike): StateValue {
    return stateOut(this.raw.moveBy(stateIn(x), f64(change)));
  }
  /** The change that moves x to y. */
  difference(x: StateValue, y: StateValue): Float64Array {
    return this.raw.difference(stateIn(x), stateIn(y));
  }
}

/** A state with its covariance. */
export class Gaussian extends Handle<W.WGaussian> {
  constructor(readonly states: States, mean: StateValue, covariance: CovarianceLike) {
    super(new W.WGaussian(states.raw, stateIn(mean), noiseOf(covariance)));
  }
  /** @internal */
  static of(states: States, raw: W.WGaussian): Gaussian {
    const g = Object.create(Gaussian.prototype) as Gaussian;
    return Object.assign(g, { h: raw, states });
  }
  get mean(): StateValue {
    return stateOut(this.raw.mean());
  }
  get covariance(): Covariance {
    return new Covariance(this.raw.covariance());
  }
  /** `eᵀ P⁻¹ e` of the difference to a state. */
  normalizedErrorSquared(x: StateValue): number {
    return this.raw.normalizedErrorSquared(stateIn(x));
  }
  sample(seed: number, count: number): StateValue[] {
    return this.raw.sample(seed, count).map(stateOut);
  }
  /** The image under a function, by its derivative, by sigma points, or by Gauss quadrature of an order. */
  map(to: States, f: StateFunction, noise: CovarianceLike = 0, method: "derivative" | "unscented" | number = "derivative"): Gaussian {
    const g = stateFunction(f, this.states.layout);
    const q = noiseOf(noise);
    if (typeof method === "number") return Gaussian.of(to, this.raw.mapQuadrature(to.raw, g, q, method));
    return Gaussian.of(to, method === "unscented" ? this.raw.mapUnscented(to.raw, g, q) : this.raw.map(to.raw, g, q));
  }
}

export interface MeasurementOptions {
  /** For the mode "invariant": the side of the versor on which the measurement is a linear function of the error. */
  side?: "body" | "world";
  mode?: UpdateMode;
  gate?: number;
  /** A robust loss in place of a gate. Its `groupSize` says how many numbers in a row belong to one object. */
  loss?: RobustLoss;
}

/** The Kalman filter for vectors, versors, subspaces and combinations of them. The derivatives of the functions are computed. */
export class KalmanFilter extends Handle<W.WKalmanFilter> {
  readonly states: States;
  constructor(start: Gaussian, options: StateFilterOptions = {}) {
    super(new W.WKalmanFilter(start.raw, options.mode ?? "iterated", ruleOf(options), options.history ?? false));
    this.states = start.states;
  }
  get estimate(): Gaussian {
    return Gaussian.of(this.states, this.raw.estimate());
  }
  get logLikelihood(): number {
    return this.raw.logLikelihood;
  }
  predict(f: StateFunction, noise: CovarianceLike, method: "derivative" | "unscented" = "derivative"): void {
    const g = stateFunction(f, this.states.layout);
    if (method === "unscented") this.raw.predictUnscented(g, noiseOf(noise));
    else this.raw.predict(g, noiseOf(noise));
  }
  /** A step with a known derivative. */
  predictWith(f: (x: StateValue) => { state: StateValue; derivative: MatrixLike; noise: CovarianceLike }): void {
    this.raw.predictWith((x: W.WState) => {
      const p = f(stateOut(x));
      return new W.WPrediction(stateIn(p.state), Matrix.from(p.derivative).data, noiseOf(p.noise));
    });
  }
  /** Measured numbers. NaN means that a number is missing. */
  updateNumbers(f: StateFunction, value: VectorLike, noise: CovarianceLike, options: MeasurementOptions = {}): UpdateResult {
    return updated(this.raw.updateNumbers(stateFunction(f, this.states.layout), f64(value), noiseOf(noise), options.side, options.mode ?? "", ruleOf(options)));
  }
  /** A measured versor, subspace or combination with its covariance. */
  updateState(f: StateFunction, value: Gaussian, options: MeasurementOptions = {}): UpdateResult {
    return updated(this.raw.updateState(stateFunction(f, this.states.layout), value.raw, options.side, options.mode ?? "", ruleOf(options)));
  }
  smooth(): Gaussian[] {
    return this.raw.smooth().map((g) => Gaussian.of(this.states, g));
  }
}

// ------------------------------------------------------------------------------------------------------ polyphase signals
/**
 * One circle of a polyphase signal: `z e^{2πi k p / n}` in the phase p = 0 … n − 1, with a phasor z that turns at `harmonic · f`. With the phase
 * order abc of three phases, the sequence k = 0 is the zero sequence, k = 1 the negative and k = 2 the positive one.
 */
export interface PolyphaseComponent {
  sequence: number;
  harmonic?: number;
  /** The index of the base frequency. */
  tone?: number;
}
export interface PolyphaseOptions {
  /** The default is all sequences of the first harmonic of every tone. */
  components?: PolyphaseComponent[];
  /** The deviation of the change of an amplitude in one second, for all components or for each. */
  amplitudeNoise?: number | VectorLike | NoiseEstimate;
  /** Makes the frequencies states: the deviation at the start, and of the change in one second. */
  unknownFrequency?: { deviation: number | VectorLike; noise: number | VectorLike };
  /** A robust loss gives wrong samples a small weight. With `groupSize: 1`, each phase has its own weight. */
  loss?: RobustLoss;
  history?: boolean;
}
export interface Ellipse {
  semiMajor: number;
  /** Negative if the phasor turns in the opposite direction. */
  semiMinor: number;
  majorAxis: Float64Array;
  minorAxis: Float64Array;
  phase: number;
  axesCovariance: Covariance;
  directionDeviation: number;
  phaseDeviation: number;
  tiltDeviations: Float64Array;
  hasAxes: boolean;
  hasPlane: boolean;
  normal: Float64Array | null;
}
const ellipseOf = (e: W.WUncertainEllipse): Ellipse => ({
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
export const uncertainEllipse = (z: ComplexLike, covariance: CovarianceLike): Ellipse =>
  ellipseOf(new W.WUncertainEllipse(f64(z.re), f64(z.im), noiseOf(covariance)));

export class PolyphaseEstimate extends Handle<W.WPolyphaseEstimate> {
  get time(): number {
    return this.raw.time;
  }
  /** The phasors of the components at this time. */
  get phasors(): ComplexArray {
    return plainComplex(this.raw.phasors());
  }
  /** The phasors in the frames that turn with the components. */
  get synchronousPhasors(): ComplexArray {
    return plainComplex(this.raw.synchronousPhasors());
  }
  get amplitudes(): Float64Array {
    return this.raw.amplitudes();
  }
  get amplitudeDeviations(): Float64Array {
    return this.raw.amplitudeDeviations();
  }
  get frequencies(): Float64Array {
    return this.raw.frequencies();
  }
  get frequencyDeviations(): Float64Array {
    return this.raw.frequencyDeviations();
  }
  get phaseValues(): Float64Array {
    return this.raw.phaseValues();
  }
  phasePhasors(harmonic = 1, tone = 0): ComplexArray {
    return plainComplex(this.raw.phasePhasors(harmonic, tone));
  }
  /** The path of the phases at one frequency. */
  ellipse(harmonic = 1, tone = 0): Ellipse {
    return ellipseOf(this.raw.ellipse(harmonic, tone));
  }
}

/** The filter for the sequences, harmonics and frequencies of a polyphase signal. */
export class PolyphaseTracker extends Handle<W.WPolyphaseTracker> {
  constructor(rate: number, frequencies: number | VectorLike, readonly phases: number, noise: CovarianceLike, options: PolyphaseOptions = {}) {
    const tones = typeof frequencies === "number" ? [frequencies] : Array.from(frequencies);
    const each = (x: number | VectorLike) => (typeof x === "number" ? new Float64Array(tones.length).fill(x) : f64(x));
    const c = (options.components ?? []).flatMap((c) => [c.sequence, c.harmonic ?? 1, c.tone ?? 0]);
    const q = options.amplitudeNoise ?? 1;
    const u = options.unknownFrequency;
    super(
      new W.WPolyphaseTracker(rate, f64(tones), phases, noiseOf(noise), f64(c), q instanceof NoiseEstimate ? Float64Array.of(1) : typeof q === "number" ? Float64Array.of(q) : f64(q), u && each(u.deviation), u && each(u.noise),
        q instanceof NoiseEstimate ? noiseOf(q) : undefined, codeOf(options.loss), options.history ?? false),
    );
  }
  get usesModes(): boolean {
    return this.raw.usesModes;
  }
  get logLikelihood(): number {
    return this.raw.logLikelihood;
  }
  get estimate(): PolyphaseEstimate {
    return new PolyphaseEstimate(this.raw.estimate());
  }
  /** One sample of all phases. NaN means that a phase is missing. */
  update(sample: VectorLike, gate?: number): UpdateResult {
    return updated(this.raw.update(f64(sample), gate));
  }
  /** The estimates after each of T samples, given as rows. */
  track(samples: PointsLike | Matrix, gate?: number): PolyphaseEstimate[] {
    return this.raw.track(samples instanceof Matrix ? samples.data : packed(samples), this.phases, gate).map((e) => new PolyphaseEstimate(e));
  }
  smooth(): PolyphaseEstimate[] {
    return this.raw.smooth().map((e) => new PolyphaseEstimate(e));
  }
}

// ----------------------------------------------------------------------------------------------------------------- motors
export type MotionGroup = "translation" | "rotation" | "rigid" | "similarity";
export interface EuclideanMotion {
  rotation: Matrix;
  translation: Float64Array;
  scale: number;
}
/** An angular velocity: a number in the plane, a vector in three dimensions, or a skew matrix. */
export type AngularVelocity = number | VectorLike | MatrixLike;
const skew = (w: AngularVelocity | undefined, n: number): Float64Array => {
  if (w === undefined) return new Float64Array(n * n);
  if (typeof w === "number") return Float64Array.of(0, -w, w, 0);
  if (w instanceof Matrix || "rows" in w || (Array.isArray(w) && Array.isArray(w[0]))) return Matrix.from(w as MatrixLike).data;
  const v = w as VectorLike;
  return v.length === 1 ? Float64Array.of(0, -v[0], v[0], 0) : Float64Array.of(0, -v[2], v[1], v[2], 0, -v[0], -v[1], v[0], 0);
};

/** The motions of a group as versors of PGA or CGA, with coordinates of their errors in the frame of the body or of the world. */
export class MotorStates extends Handle<W.WMotorStates> {
  private constructor(raw: W.WMotorStates, private readonly space: Space) {
    super(raw);
  }
  static pga(space: Pga, group: MotionGroup = "rigid", side: "body" | "world" = "body"): MotorStates {
    return new MotorStates(W.WMotorStates.pga(space.raw, group, side === "world"), space.galileanSpace());
  }
  static cga(space: Cga, group: MotionGroup = "rigid", side: "body" | "world" = "body"): MotorStates {
    return new MotorStates(W.WMotorStates.cga(space.raw, group, side === "world"), space.minkowskiSpace());
  }
  get dimension(): number {
    return this.raw.dimension;
  }
  /** The dimension of the Euclidean space. */
  get n(): number {
    return this.raw.n;
  }
  /** The versor of `x ↦ s R x + t`. */
  encode(rotation: MatrixLike | number | null, translation: VectorLike, scale = 1): Similitude {
    const n = this.n;
    const r = rotation === null ? Matrix.identity(n) : typeof rotation === "number" ? new Matrix(2, 2, f64([Math.cos(rotation), -Math.sin(rotation), Math.sin(rotation), Math.cos(rotation)])) : Matrix.from(rotation);
    return new Similitude(this.raw.encode(r.data, f64(translation), scale));
  }
  decode(versor: Similitude): EuclideanMotion {
    const n = this.n;
    const x = this.raw.decode(versor.raw);
    return { rotation: mat(x.slice(0, n * n), n, n), translation: x.slice(n * n, n * n + n), scale: x[n * n + n] };
  }
  /** The coordinates of a velocity or of a small motion. */
  change(linear: VectorLike, angular?: AngularVelocity, scale = 0): Float64Array {
    return this.raw.change(f64(linear), skew(angular, this.n), scale);
  }
  /** Independent errors with one deviation for lengths, for angles and for relative lengths. */
  covariance(linear: number, angular: number, scale = 0): Covariance {
    return new Covariance(this.raw.covariance(linear, angular, scale));
  }
  changeVersor(change: VectorLike): Similitude {
    return new Similitude(this.raw.changeVersor(f64(change)));
  }
  moveBy(x: Similitude, change: VectorLike): Similitude {
    return new Similitude(this.raw.moveBy(x.raw, f64(change)));
  }
  difference(x: Similitude, y: Similitude): Float64Array {
    return this.raw.difference(x.raw, y.raw);
  }
  /** The same versors for a {@link KalmanFilter} with other states or with functions of its own. */
  toStates(): States {
    return States.of(this.raw.toStates(), this.space);
  }
  /** @internal */
  get versorSpace(): Space {
    return this.space;
  }
  /** Which errors of a pose are uncorrelated because of the symmetry of the markers. */
  poseSymmetry(markers: PointsLike): { order: number; modeCount: number; pattern: boolean[][]; defect: (covariance: CovarianceLike) => number } {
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

export interface MotorEstimate {
  mean: Similitude;
  covariance: Covariance;
}
const motorOf = (e: W.WMotorEstimate): MotorEstimate => ({ mean: new Similitude(e.mean()), covariance: new Covariance(e.covariance()) });

/** The Kalman filter for a pose. */
export class MotorFilter extends Handle<W.WMotorFilter> {
  constructor(readonly states: MotorStates, mean: Similitude, covariance: CovarianceLike, options: StateFilterOptions = {}) {
    super(new W.WMotorFilter(states.raw, mean.raw, noiseOf(covariance), options.mode ?? "iterated", ruleOf(options), options.history ?? false));
  }
  get estimate(): MotorEstimate {
    return motorOf(this.raw.estimate());
  }
  /** The estimated pose as a rotation matrix, a translation and a scale. */
  get pose(): EuclideanMotion {
    return this.states.decode(this.estimate.mean);
  }
  get logLikelihood(): number {
    return this.raw.logLikelihood;
  }
  /** A motion with a constant velocity, given in coordinates of {@link MotorStates.change}. The noise is that of the step. */
  predictVelocity(velocity: VectorLike, time: number, noise: CovarianceLike, frame: "body" | "world" = "body"): void {
    this.raw.predictVelocity(f64(velocity), time, noiseOf(noise), frame);
  }
  /** A measured motion with its covariance. */
  predictMotion(motion: Similitude, covariance: CovarianceLike, frame: "body" | "world" = "body"): void {
    this.raw.predictMotion(motion.raw, noiseOf(covariance), frame);
  }
  /** Known points of the body and their measured positions in the world, or with `seenFrom: "body"` the reverse. */
  updatePoints(points: PointsLike, measured: PointsLike, noise: CovarianceLike, seenFrom: "body" | "world" = "world"): UpdateResult {
    return updated(this.raw.updatePoints(packed(points), packed(measured), noiseOf(noise), seenFrom));
  }
  updateDirections(directions: PointsLike, measured: PointsLike, noise: CovarianceLike, seenFrom: "body" | "world" = "world"): UpdateResult {
    return updated(this.raw.updateDirections(packed(directions), packed(measured), noiseOf(noise), seenFrom));
  }
  updatePlanes(normals: PointsLike, distances: VectorLike, measuredNormals: PointsLike, measuredDistances: VectorLike, noise: CovarianceLike, seenFrom: "body" | "world" = "world"): UpdateResult {
    return updated(this.raw.updatePlanes(packed(normals), f64(distances), packed(measuredNormals), f64(measuredDistances), noiseOf(noise), seenFrom));
  }
  /** Measured points that lie on known planes. */
  updatePointsOnPlanes(points: PointsLike, normals: PointsLike, distances: VectorLike, noise: CovarianceLike, pointsOf: "body" | "world" = "body"): UpdateResult {
    return updated(this.raw.updatePointsOnPlanes(packed(points), packed(normals), f64(distances), noiseOf(noise), pointsOf));
  }
  /**
   * The images of known points in a camera, which takes the coordinates of the sensor frame to the image. Leave out points behind the camera. With
   * `seenFrom: "body"` the camera is on the body and the points belong to the world.
   */
  updateCameraPoints(camera: ProjectiveMap, points: PointsLike, measured: PointsLike, noise: CovarianceLike, seenFrom: "body" | "world" = "body"): UpdateResult {
    return updated(this.raw.updateCameraPoints(camera.raw, packed(points), packed(measured), noiseOf(noise), seenFrom));
  }
  /**
   * The images of known lines in a camera. A measured line is given by two of its points, which need not be the images of special points of the known
   * line. The noise is the one of the distances of these two points from the image of the known line.
   */
  updateCameraLines(
    camera: ProjectiveMap, lines: { points: PointsLike; directions: PointsLike }, measured: { starts: PointsLike; ends: PointsLike }, noise: CovarianceLike,
    seenFrom: "body" | "world" = "body",
  ): UpdateResult {
    return updated(
      this.raw.updateCameraLines(
        camera.raw, packed(lines.points), packed(lines.directions), packed(measured.starts), packed(measured.ends), noiseOf(noise), seenFrom,
      ),
    );
  }
  /** A measurement given by a function of the versor with its rates, which returns numbers. */
  updateNumbers(f: (versor: SimilitudeTangent) => NumberLike | NumberLike[], value: VectorLike, noise: CovarianceLike): UpdateResult {
    const g = (x: W.WSimilitudeTangent) => tangentOut(f(new SimilitudeTangent(x, this.states.versorSpace)), x.count);
    return updated(this.raw.updateNumbers(g, f64(value), noiseOf(noise)));
  }
  normalizedErrorSquared(x: Similitude): number {
    return this.raw.normalizedErrorSquared(x.raw);
  }
  sample(seed: number, count: number): Similitude[] {
    return this.raw.sample(seed, count).map((s) => new Similitude(s));
  }
  smooth(): MotorEstimate[] {
    return this.raw.smooth().map(motorOf);
  }
}

export interface InertialStart extends Navigation {
  /** For the attitude, velocity and position, with components along the axes of the body. */
  covariance: CovarianceLike;
  /** The biases of the angular velocity and of the acceleration. */
  biases?: VectorLike;
  biasCovariance?: CovarianceLike;
  gravity?: VectorLike;
  /**
   * Takes into account that the angular velocity and the acceleration change during a step (the coning and sculling of inertial navigation). Their slopes
   * come from the difference to the step before, so this needs steps that follow each other without a gap.
   */
  coningCorrection?: boolean;
}
/** The filter for a body with an inertial sensor: attitude, velocity, position, and the biases of the sensor. */
export class InertialFilter extends Handle<W.WInertialFilter> {
  constructor(start: InertialStart, options: StateFilterOptions = {}) {
    super(
      new W.WInertialFilter(
        Matrix.from(start.rotation).data, f64(start.velocity), f64(start.position), noiseOf(start.covariance), f64(start.biases ?? [0, 0, 0, 0, 0, 0]), noiseOf(start.biasCovariance ?? 0),
        f64(start.gravity ?? [0, 0, -9.81]), options.mode ?? "iterated", ruleOf(options), options.history ?? false, start.coningCorrection ?? false,
      ),
    );
  }
  get rotation(): Matrix {
    return mat(this.raw.rotation(), 3, 3);
  }
  get velocity(): Float64Array {
    return this.raw.velocity();
  }
  get position(): Float64Array {
    return this.raw.position();
  }
  get biases(): Float64Array {
    return this.raw.biases();
  }
  get landmarks(): Matrix {
    const p = this.raw.landmarks();
    return mat(p, p.length / 3, 3);
  }
  get covariance(): Covariance {
    return new Covariance(this.raw.covariance());
  }
  /** The position with its covariance along the axes of the world. */
  get positionEstimate(): VectorEstimate {
    return estimateOf(this.raw.vector(2));
  }
  get velocityEstimate(): VectorEstimate {
    return estimateOf(this.raw.vector(1));
  }
  get logLikelihood(): number {
    return this.raw.logLikelihood;
  }
  /** A step with the measured angular velocity and acceleration, and the noise of both and of the biases in this step. */
  predict(angularVelocity: VectorLike, acceleration: VectorLike, time: number, noise: CovarianceLike, biasNoise: CovarianceLike = 0): void {
    this.raw.predict(f64(angularVelocity), f64(acceleration), time, noiseOf(noise), noiseOf(biasNoise));
  }
  /** The measured position of the body, or of a point of the body. */
  updatePosition(value: VectorLike, noise: CovarianceLike, offset: VectorLike = [0, 0, 0]): UpdateResult {
    return updated(this.raw.updatePosition(f64(value), noiseOf(noise), f64(offset)));
  }
  updateVelocity(value: VectorLike, noise: CovarianceLike, seenFrom: "body" | "world" = "world"): UpdateResult {
    return updated(this.raw.updateVelocity(f64(value), noiseOf(noise), seenFrom));
  }
  /** Known directions of the world, as the body sees them. */
  updateDirections(directions: PointsLike, measured: PointsLike, noise: CovarianceLike): UpdateResult {
    return updated(this.raw.updateDirections(packed(directions), packed(measured), noiseOf(noise)));
  }
  /** Known points of the world, as the body sees them. */
  updatePoints(points: PointsLike, measured: PointsLike, noise: CovarianceLike): UpdateResult {
    return updated(this.raw.updatePoints(packed(points), packed(measured), noiseOf(noise)));
  }
  /** Adds an unknown point of the world that the body sees, and gives its index. */
  addLandmark(seen: VectorLike, noise: CovarianceLike): number {
    return this.raw.addLandmark(f64(seen), noiseOf(noise));
  }
  updateLandmarks(indices: number[], measured: PointsLike, noise: CovarianceLike): UpdateResult {
    return updated(this.raw.updateLandmarks(Uint32Array.from(indices), packed(measured), noiseOf(noise)));
  }
}

export interface SubspaceMotionEstimate {
  subspace: Subspace;
  velocity: Bivector;
  covariance: Covariance;
}
const motionOf = (e: W.WSubspaceMotionEstimate): SubspaceMotionEstimate => ({
  subspace: new Subspace(e.subspace()),
  velocity: new Bivector(e.velocity()),
  covariance: new Covariance(e.covariance()),
});
/** The filter for a subspace that turns with an unknown velocity. */
export class SubspaceMotionFilter extends Handle<W.WSubspaceMotionFilter> {
  /** The covariance belongs to the turn of the subspace, and then to its velocity. */
  constructor(start: Subspace, velocity: Bivector, covariance: CovarianceLike, options: StateFilterOptions = {}) {
    super(new W.WSubspaceMotionFilter(start.raw, velocity.raw, noiseOf(covariance), options.mode ?? "iterated", ruleOf(options), options.history ?? false));
  }
  get estimate(): SubspaceMotionEstimate {
    return motionOf(this.raw.estimate());
  }
  /** `acceleration` is the spectral density of a random change of the velocity. */
  predict(time: number, acceleration: number): void {
    this.raw.predict(time, acceleration);
  }
  /** Measured vectors that lie in the subspace. */
  updateVectors(vectors: PointsLike, variance: CovarianceLike): UpdateResult {
    return updated(this.raw.updateVectors(packed(vectors), noiseOf(variance)));
  }
  updateSubspace(blade: Subspace, noise: CovarianceLike): UpdateResult {
    return updated(this.raw.updateSubspace(blade.raw, noiseOf(noise)));
  }
  smooth(): SubspaceMotionEstimate[] {
    return this.raw.smooth().map(motionOf);
  }
}

/** The filter for a circle, a sphere or another round object of CGA. */
export class RoundFilter extends Handle<W.WRoundFilter> {
  /** `direction` is the plane of a circle in space. Leave it out for a circle in the plane and a sphere in space. */
  constructor(space: Cga, start: { center: VectorLike; radius: number; direction?: Subspace }, covariance: CovarianceLike, options: StateFilterOptions = {}) {
    const d = start.direction;
    super(
      new W.WRoundFilter(
        space.raw, d ? d.grade : start.center.length, f64(start.center), d && d.raw.copy(), start.radius, noiseOf(covariance), options.mode ?? "iterated", ruleOf(options),
        options.history ?? false,
      ),
    );
  }
  get center(): Float64Array {
    return this.raw.center();
  }
  get radius(): number {
    return this.raw.radius();
  }
  get direction(): Subspace | null {
    const d = this.raw.direction();
    return d ? new Subspace(d) : null;
  }
  get covariance(): Covariance {
    return new Covariance(this.raw.covariance());
  }
  predictMotion(states: MotorStates, motion: Similitude, covariance: CovarianceLike): void {
    this.raw.predictMotion(states.raw, motion.raw, noiseOf(covariance));
  }
  /** Measured points of the object. */
  updatePoints(points: PointsLike, variance: CovarianceLike): UpdateResult {
    return updated(this.raw.updatePoints(packed(points), noiseOf(variance)));
  }
}
