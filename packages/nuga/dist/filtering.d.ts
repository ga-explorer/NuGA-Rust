/** Kalman filters for vectors, versors, subspaces, poses, circles and polyphase signals (Rust module `nuga::filtering`). */
import * as W from "../wasm/nuga_wasm.js";
import { ScalarJet, SimilitudeTangent, SubspaceTangent, type NumberLike } from "./calculus.js";
import { Bivector, Similitude, Space, Subspace, type Cga, type ComplexArray, type ComplexLike, type Pga, type SymmetryGroup } from "./core.js";
import { Handle, Matrix, type MatrixLike, type VectorLike } from "./internal.js";
import { ModeDecomposition, type PointsLike } from "./modes.js";
import type { ProjectiveMap, SpaceOutermorphism } from "./outermorphisms.js";
/** A covariance, or the variance of each number, or one variance for all numbers, or a noise that the filter estimates. */
export type CovarianceLike = number | VectorLike | MatrixLike | Covariance | NoiseEstimate | MappedNoise;
/** @internal */
export declare const noiseOf: (c: CovarianceLike) => W.WNoise;
/** A covariance, stored as a square root, together with the directions about which nothing is known. */
export declare class Covariance extends Handle<W.WCovariance> {
    /** For one variance for all numbers, give the dimension. */
    static from(c: CovarianceLike, dimension?: number): Covariance;
    static fromDeviations(deviations: VectorLike): Covariance;
    /** The covariance `S Sᵀ`. */
    static fromRoot(root: MatrixLike): Covariance;
    static zero(n: number): Covariance;
    /** Nothing is known: no large number stands for the missing information. */
    static unknown(n: number): Covariance;
    /** Nothing is known in the directions of the columns, and the rest is exact. */
    static unknownIn(directions: MatrixLike): Covariance;
    /** The covariance of independent quantities, one block after the other. */
    static join(...parts: Covariance[]): Covariance;
    static fromBlade(blade: Subspace): Covariance;
    get dimension(): number;
    /** False if nothing is known in some direction. */
    get isFinite(): boolean;
    get matrix(): Matrix;
    get root(): Matrix;
    /** Columns that span the directions about which nothing is known. */
    get unknownDirections(): Matrix;
    get deviations(): Float64Array;
    plus(o: CovarianceLike): Covariance;
    /** `F P Fᵀ`, for a matrix or an outermorphism F. */
    map(f: MatrixLike | SpaceOutermorphism): Covariance;
    block(...indices: number[]): Covariance;
    /** `eᵀ P⁻¹ e`. */
    normalizedSquare(error: VectorLike): number;
    /** The Riemannian distance, which does not depend on the units. */
    distance(o: CovarianceLike): number;
    /** The covariance as a Lagrangian blade of a space with twice the dimension. */
    toBlade(): Subspace;
    /** For a covariance of (Re z, Im z): zeros for a proper signal, and at most 1. */
    circularityCoefficients(): Float64Array;
}
/**
 * A distribution of the errors with heavier tails than the normal one. It gives distant groups of numbers a small weight.
 *
 * With Huber's loss, a group that is more than `threshold` standard deviations away pulls with a constant force. Student's t distribution leaves
 * almost no influence to a very distant group. `groupSize` numbers in a row get a common weight, or all numbers of an object if it is not given.
 */
export type RobustLoss = {
    kind: "huber";
    threshold?: number;
    groupSize?: number;
} | {
    kind: "student";
    degreesOfFreedom?: number;
    groupSize?: number;
};
/** The probability of an outlier test, such as 0.999, or a robust loss. */
export type Outliers = number | RobustLoss;
/** @internal */
export declare const lossCode: (loss: RobustLoss | undefined) => Float64Array | undefined;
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
export declare class NoiseEstimate extends Handle<W.WNoiseEstimate> {
    constructor(dimension: number, start: CovarianceLike, options?: NoiseEstimateOptions);
    get dimension(): number;
    /** The present estimate. */
    get matrix(): Matrix;
    /** The standard deviation of the error of each variance on the diagonal of the matrix. */
    get varianceDeviations(): Float64Array;
    /** True to use the present value without changing it. */
    get isFixed(): boolean;
    set isFixed(value: boolean);
    /** The noise `G w` for a noise w with this covariance, such as an acceleration that changes a velocity and a position. */
    through(matrix: MatrixLike): MappedNoise;
}
/** The noise `G w` for a noise w with an estimated covariance. */
export declare class MappedNoise {
    readonly estimate: NoiseEstimate;
    readonly matrix: Matrix;
    constructor(estimate: NoiseEstimate, matrix: Matrix);
    get dimension(): number;
}
/** A filter that can say how probable its measurements are. */
export interface LikelihoodFilter {
    /** @internal */
    readonly raw: {
        tell(report: W.WFitReport): void;
    };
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
export declare const fitNoise: <F extends LikelihoodFilter>(run: () => F, estimates: NoiseEstimate[], options?: {
    maxIterations?: number;
    tolerance?: number;
}) => NoiseFit<F>;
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
export interface VectorEstimate {
    mean: Float64Array;
    covariance: Covariance;
}
/** The Kalman filter `x' = F x + b + w`, `y = H x + v` with square roots of the covariances. */
export declare class LinearKalmanFilter extends Handle<W.WLinearKalmanFilter> {
    private readonly outliers?;
    constructor(mean: VectorLike, covariance: CovarianceLike, options?: FilterOptions);
    get mean(): Float64Array;
    get covariance(): Covariance;
    get logLikelihood(): number;
    predict(f: MatrixLike, noise: CovarianceLike, offset?: VectorLike): void;
    /** NaN in the measured numbers means that a number is missing. H can be one row. */
    update(measured: VectorLike, h: MatrixLike | VectorLike, noise: CovarianceLike, outliers?: Outliers | undefined): UpdateResult;
    smooth(): VectorEstimate[];
}
/** The Kalman filter of a system with a symmetry, with one small filter for each mode. */
export declare class SymmetricKalmanFilter extends Handle<W.WSymmetricKalmanFilter> {
    readonly modes: ModeDecomposition;
    constructor(modes: ModeDecomposition, mean: VectorLike, covariance: CovarianceLike, options?: FilterOptions);
    get mean(): Float64Array;
    get covariance(): Covariance;
    /** The covariances that the filter computes, one for each mode. */
    modeCovariances(): Covariance[];
    get logLikelihood(): number;
    predict(f: MatrixLike, noise: CovarianceLike, offset?: VectorLike): void;
    update(measured: VectorLike, h: MatrixLike, noise: CovarianceLike, gate?: number): UpdateResult;
    smooth(): VectorEstimate[];
}
/** One update as a projection in a space with one dimension for each source of uncertainty. */
export declare class UpdateGeometry extends Handle<W.WUpdateGeometry> {
    private readonly sizes;
    constructor(mean: VectorLike, covariance: CovarianceLike, measured: VectorLike, h: MatrixLike | VectorLike, noise: CovarianceLike);
    get dimensions(): number;
    /** One row for each state. */
    get stateVectors(): Matrix;
    /** One row for each measured number. */
    get measurementVectors(): Matrix;
    /** What the measurement leaves of the state vectors. Their scalar products are the new covariance. */
    get errorVectors(): Matrix;
    get dataVector(): Float64Array;
    get measurementBlade(): Subspace;
    get estimate(): Float64Array;
    get covariance(): Covariance;
    get logLikelihood(): number;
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
/** One update and one prediction of a system that does not change, as a symplectic matrix. */
export declare class FilterStep extends Handle<W.WFilterStep> {
    constructor(f: MatrixLike, noise: CovarianceLike, h: MatrixLike, measurementNoise: CovarianceLike);
    /** The blade of the covariance after some steps. */
    apply(blade: Subspace, count?: number): Subspace;
    steadyState(): SteadyState;
}
/** The transfer matrices of a steady filter at an angle in radians for each step. */
export declare class SteadyResponse extends Handle<W.WSteadyResponse> {
    constructor(step: FilterStep);
    at(angle: number, kind?: "filter" | "prediction" | "smoother"): ComplexArray;
}
/** Compares the filter for averaged noise, which has the symmetry, with the best filter. */
export declare class AveragedFilterReport extends Handle<W.WAveragedFilterReport> {
    constructor(group: SymmetryGroup, measurementGroup: SymmetryGroup, f: MatrixLike, noise: CovarianceLike, h: MatrixLike, measurementNoise: CovarianceLike);
    /** The covariance that the symmetric filter reports. */
    get averaged(): Covariance;
    /** The covariance of its true error. */
    get actual(): Covariance;
    get optimal(): Covariance;
    /** The ratio of the total variances of the two filters, minus 1. */
    get loss(): number;
}
/** The filter for a model that is constant in a rotating frame. */
export declare class RotatingFrameFilter extends Handle<W.WRotatingFrameFilter> {
    /** The step is in the frame, which turns by `angle` in each step. States and measurements are pairs (Re, Im) of complex numbers. */
    constructor(mean: VectorLike, covariance: CovarianceLike, step: FilterStep, angle: number, measurements: number, options?: {
        steady?: boolean;
    });
    /** The estimate in the fixed frame. */
    get estimate(): VectorEstimate;
    get frameEstimate(): VectorEstimate;
    predict(offset?: VectorLike): void;
    update(measured: VectorLike, outliers?: Outliers): UpdateResult;
    smooth(): VectorEstimate[];
    steadyState(): SteadyState;
}
export declare const Filtering: {
    /** The principal angles that say how well a state is seen, in growing order. A zero belongs to a state that cannot be seen. */
    observabilityAngles(f: MatrixLike, h: MatrixLike): Float64Array;
    /** The steady state of a system with a symmetry, from one small problem for each mode. */
    symmetricSteadyState(modes: ModeDecomposition, f: MatrixLike, noise: CovarianceLike, h: MatrixLike, measurementNoise: CovarianceLike): SteadyState;
    /** Wiener's filter for `s' = a s + w` in noise: the gain at the frequencies `2πk/period`, and the variance of the error. */
    scalarWienerFilter(a: number, noise: number, measurementNoise: number, period: number): {
        gain: Float64Array;
        variance: number;
    };
    /** The part of a matrix on pairs (Re, Im) that commutes with J, and the part that reverses it. */
    mirrorParts(p: MatrixLike): {
        complexLinear: Matrix;
        mirror: Matrix;
    };
    frameRotation(angle: number, copies?: number): Matrix;
    /**
     * The sum of independent normalised squares divided by their total number of degrees of freedom, with the limits for a filter whose covariance is
     * right.
     */
    checkConsistency(squares: VectorLike, totalDegreesOfFreedom: number, probability?: number): {
        mean: number;
        lower: number;
        upper: number;
        pValue: number;
        isConsistent: boolean;
    };
    chiSquaredQuantile(probability: number, degreesOfFreedom: number): number;
    /** One step of inertial navigation without a filter. `slopes` are the changes per second of the angular velocity and of the acceleration. */
    inertialStep(state: Navigation, angularVelocity: VectorLike, acceleration: VectorLike, time: number, gravity?: VectorLike, slopes?: VectorLike): Navigation;
};
export interface Navigation {
    rotation: MatrixLike;
    velocity: VectorLike;
    position: VectorLike;
}
/** A vector, a versor, a subspace, or an array of states. */
export type StateValue = VectorLike | Similitude | Subspace | StateValue[];
/** What a function of a state gets: an array of numbers with rates, a versor or subspace with rates, or an array of these. */
export type StateTangent = ScalarJet[] | SimilitudeTangent | SubspaceTangent | StateTangent[];
export type StateTangentResult = NumberLike | NumberLike[] | SimilitudeTangent | SubspaceTangent | StateTangentResult[];
export type StateFunction = (x: any) => StateTangentResult;
type Layout = Space | null | Layout[];
/** The states that a filter estimates, with the coordinates of a change of the state. */
export declare class States extends Handle<W.WStates> {
    readonly layout: Layout;
    private constructor();
    static vectors(n: number): States;
    /** The versors that are products of exponentials of some bivectors, or of all. `side` says in which frame an error is given. */
    static versors(space: Space, generators?: Bivector[], side?: "body" | "world"): States;
    static subspaces(space: Space, dimension: number): States;
    static product(...parts: States[]): States;
    /** @internal */
    static of(raw: W.WStates, layout: Layout): States;
    /** The number of coordinates of a change. */
    get dimension(): number;
    moveBy(x: StateValue, change: VectorLike): StateValue;
    /** The change that moves x to y. */
    difference(x: StateValue, y: StateValue): Float64Array;
}
/** A state with its covariance. */
export declare class Gaussian extends Handle<W.WGaussian> {
    readonly states: States;
    constructor(states: States, mean: StateValue, covariance: CovarianceLike);
    /** @internal */
    static of(states: States, raw: W.WGaussian): Gaussian;
    get mean(): StateValue;
    get covariance(): Covariance;
    /** `eᵀ P⁻¹ e` of the difference to a state. */
    normalizedErrorSquared(x: StateValue): number;
    sample(seed: number, count: number): StateValue[];
    /** The image under a function, by its derivative, by sigma points, or by Gauss quadrature of an order. */
    map(to: States, f: StateFunction, noise?: CovarianceLike, method?: "derivative" | "unscented" | number): Gaussian;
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
export declare class KalmanFilter extends Handle<W.WKalmanFilter> {
    readonly states: States;
    constructor(start: Gaussian, options?: StateFilterOptions);
    get estimate(): Gaussian;
    get logLikelihood(): number;
    predict(f: StateFunction, noise: CovarianceLike, method?: "derivative" | "unscented"): void;
    /** A step with a known derivative. */
    predictWith(f: (x: StateValue) => {
        state: StateValue;
        derivative: MatrixLike;
        noise: CovarianceLike;
    }): void;
    /** Measured numbers. NaN means that a number is missing. */
    updateNumbers(f: StateFunction, value: VectorLike, noise: CovarianceLike, options?: MeasurementOptions): UpdateResult;
    /** A measured versor, subspace or combination with its covariance. */
    updateState(f: StateFunction, value: Gaussian, options?: MeasurementOptions): UpdateResult;
    smooth(): Gaussian[];
}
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
    unknownFrequency?: {
        deviation: number | VectorLike;
        noise: number | VectorLike;
    };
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
/** The ellipse of an uncertain phasor vector. The covariance belongs to (Re z, Im z). */
export declare const uncertainEllipse: (z: ComplexLike, covariance: CovarianceLike) => Ellipse;
export declare class PolyphaseEstimate extends Handle<W.WPolyphaseEstimate> {
    get time(): number;
    /** The phasors of the components at this time. */
    get phasors(): ComplexArray;
    /** The phasors in the frames that turn with the components. */
    get synchronousPhasors(): ComplexArray;
    get amplitudes(): Float64Array;
    get amplitudeDeviations(): Float64Array;
    get frequencies(): Float64Array;
    get frequencyDeviations(): Float64Array;
    get phaseValues(): Float64Array;
    phasePhasors(harmonic?: number, tone?: number): ComplexArray;
    /** The path of the phases at one frequency. */
    ellipse(harmonic?: number, tone?: number): Ellipse;
}
/** The filter for the sequences, harmonics and frequencies of a polyphase signal. */
export declare class PolyphaseTracker extends Handle<W.WPolyphaseTracker> {
    readonly phases: number;
    constructor(rate: number, frequencies: number | VectorLike, phases: number, noise: CovarianceLike, options?: PolyphaseOptions);
    get usesModes(): boolean;
    get logLikelihood(): number;
    get estimate(): PolyphaseEstimate;
    /** One sample of all phases. NaN means that a phase is missing. */
    update(sample: VectorLike, gate?: number): UpdateResult;
    /** The estimates after each of T samples, given as rows. */
    track(samples: PointsLike | Matrix, gate?: number): PolyphaseEstimate[];
    smooth(): PolyphaseEstimate[];
}
export type MotionGroup = "translation" | "rotation" | "rigid" | "similarity";
export interface EuclideanMotion {
    rotation: Matrix;
    translation: Float64Array;
    scale: number;
}
/** An angular velocity: a number in the plane, a vector in three dimensions, or a skew matrix. */
export type AngularVelocity = number | VectorLike | MatrixLike;
/** The motions of a group as versors of PGA or CGA, with coordinates of their errors in the frame of the body or of the world. */
export declare class MotorStates extends Handle<W.WMotorStates> {
    private readonly space;
    private constructor();
    static pga(space: Pga, group?: MotionGroup, side?: "body" | "world"): MotorStates;
    static cga(space: Cga, group?: MotionGroup, side?: "body" | "world"): MotorStates;
    get dimension(): number;
    /** The dimension of the Euclidean space. */
    get n(): number;
    /** The versor of `x ↦ s R x + t`. */
    encode(rotation: MatrixLike | number | null, translation: VectorLike, scale?: number): Similitude;
    decode(versor: Similitude): EuclideanMotion;
    /** The coordinates of a velocity or of a small motion. */
    change(linear: VectorLike, angular?: AngularVelocity, scale?: number): Float64Array;
    /** Independent errors with one deviation for lengths, for angles and for relative lengths. */
    covariance(linear: number, angular: number, scale?: number): Covariance;
    changeVersor(change: VectorLike): Similitude;
    moveBy(x: Similitude, change: VectorLike): Similitude;
    difference(x: Similitude, y: Similitude): Float64Array;
    /** The same versors for a {@link KalmanFilter} with other states or with functions of its own. */
    toStates(): States;
    /** @internal */
    get versorSpace(): Space;
    /** Which errors of a pose are uncorrelated because of the symmetry of the markers. */
    poseSymmetry(markers: PointsLike): {
        order: number;
        modeCount: number;
        pattern: boolean[][];
        defect: (covariance: CovarianceLike) => number;
    };
}
export interface MotorEstimate {
    mean: Similitude;
    covariance: Covariance;
}
/** The Kalman filter for a pose. */
export declare class MotorFilter extends Handle<W.WMotorFilter> {
    readonly states: MotorStates;
    constructor(states: MotorStates, mean: Similitude, covariance: CovarianceLike, options?: StateFilterOptions);
    get estimate(): MotorEstimate;
    /** The estimated pose as a rotation matrix, a translation and a scale. */
    get pose(): EuclideanMotion;
    get logLikelihood(): number;
    /** A motion with a constant velocity, given in coordinates of {@link MotorStates.change}. The noise is that of the step. */
    predictVelocity(velocity: VectorLike, time: number, noise: CovarianceLike, frame?: "body" | "world"): void;
    /** A measured motion with its covariance. */
    predictMotion(motion: Similitude, covariance: CovarianceLike, frame?: "body" | "world"): void;
    /** Known points of the body and their measured positions in the world, or with `seenFrom: "body"` the reverse. */
    updatePoints(points: PointsLike, measured: PointsLike, noise: CovarianceLike, seenFrom?: "body" | "world"): UpdateResult;
    updateDirections(directions: PointsLike, measured: PointsLike, noise: CovarianceLike, seenFrom?: "body" | "world"): UpdateResult;
    updatePlanes(normals: PointsLike, distances: VectorLike, measuredNormals: PointsLike, measuredDistances: VectorLike, noise: CovarianceLike, seenFrom?: "body" | "world"): UpdateResult;
    /** Measured points that lie on known planes. */
    updatePointsOnPlanes(points: PointsLike, normals: PointsLike, distances: VectorLike, noise: CovarianceLike, pointsOf?: "body" | "world"): UpdateResult;
    /**
     * The images of known points in a camera, which takes the coordinates of the sensor frame to the image. Leave out points behind the camera. With
     * `seenFrom: "body"` the camera is on the body and the points belong to the world.
     */
    updateCameraPoints(camera: ProjectiveMap, points: PointsLike, measured: PointsLike, noise: CovarianceLike, seenFrom?: "body" | "world"): UpdateResult;
    /**
     * The images of known lines in a camera. A measured line is given by two of its points, which need not be the images of special points of the known
     * line. The noise is the one of the distances of these two points from the image of the known line.
     */
    updateCameraLines(camera: ProjectiveMap, lines: {
        points: PointsLike;
        directions: PointsLike;
    }, measured: {
        starts: PointsLike;
        ends: PointsLike;
    }, noise: CovarianceLike, seenFrom?: "body" | "world"): UpdateResult;
    /** A measurement given by a function of the versor with its rates, which returns numbers. */
    updateNumbers(f: (versor: SimilitudeTangent) => NumberLike | NumberLike[], value: VectorLike, noise: CovarianceLike): UpdateResult;
    normalizedErrorSquared(x: Similitude): number;
    sample(seed: number, count: number): Similitude[];
    smooth(): MotorEstimate[];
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
export declare class InertialFilter extends Handle<W.WInertialFilter> {
    constructor(start: InertialStart, options?: StateFilterOptions);
    get rotation(): Matrix;
    get velocity(): Float64Array;
    get position(): Float64Array;
    get biases(): Float64Array;
    get landmarks(): Matrix;
    get covariance(): Covariance;
    /** The position with its covariance along the axes of the world. */
    get positionEstimate(): VectorEstimate;
    get velocityEstimate(): VectorEstimate;
    get logLikelihood(): number;
    /** A step with the measured angular velocity and acceleration, and the noise of both and of the biases in this step. */
    predict(angularVelocity: VectorLike, acceleration: VectorLike, time: number, noise: CovarianceLike, biasNoise?: CovarianceLike): void;
    /** The measured position of the body, or of a point of the body. */
    updatePosition(value: VectorLike, noise: CovarianceLike, offset?: VectorLike): UpdateResult;
    updateVelocity(value: VectorLike, noise: CovarianceLike, seenFrom?: "body" | "world"): UpdateResult;
    /** Known directions of the world, as the body sees them. */
    updateDirections(directions: PointsLike, measured: PointsLike, noise: CovarianceLike): UpdateResult;
    /** Known points of the world, as the body sees them. */
    updatePoints(points: PointsLike, measured: PointsLike, noise: CovarianceLike): UpdateResult;
    /** Adds an unknown point of the world that the body sees, and gives its index. */
    addLandmark(seen: VectorLike, noise: CovarianceLike): number;
    updateLandmarks(indices: number[], measured: PointsLike, noise: CovarianceLike): UpdateResult;
}
export interface SubspaceMotionEstimate {
    subspace: Subspace;
    velocity: Bivector;
    covariance: Covariance;
}
/** The filter for a subspace that turns with an unknown velocity. */
export declare class SubspaceMotionFilter extends Handle<W.WSubspaceMotionFilter> {
    /** The covariance belongs to the turn of the subspace, and then to its velocity. */
    constructor(start: Subspace, velocity: Bivector, covariance: CovarianceLike, options?: StateFilterOptions);
    get estimate(): SubspaceMotionEstimate;
    /** `acceleration` is the spectral density of a random change of the velocity. */
    predict(time: number, acceleration: number): void;
    /** Measured vectors that lie in the subspace. */
    updateVectors(vectors: PointsLike, variance: CovarianceLike): UpdateResult;
    updateSubspace(blade: Subspace, noise: CovarianceLike): UpdateResult;
    smooth(): SubspaceMotionEstimate[];
}
/** The filter for a circle, a sphere or another round object of CGA. */
export declare class RoundFilter extends Handle<W.WRoundFilter> {
    /** `direction` is the plane of a circle in space. Leave it out for a circle in the plane and a sphere in space. */
    constructor(space: Cga, start: {
        center: VectorLike;
        radius: number;
        direction?: Subspace;
    }, covariance: CovarianceLike, options?: StateFilterOptions);
    get center(): Float64Array;
    get radius(): number;
    get direction(): Subspace | null;
    get covariance(): Covariance;
    predictMotion(states: MotorStates, motion: Similitude, covariance: CovarianceLike): void;
    /** Measured points of the object. */
    updatePoints(points: PointsLike, variance: CovarianceLike): UpdateResult;
}
export {};
