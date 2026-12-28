/** Linear maps between spaces, affine maps, homographies and cameras of PGA, and their fits to measured points and lines. */
import * as W from "../wasm/nuga_wasm.js";
import { BivectorTangent, SubspaceTangent, VectorTangent } from "./calculus.js";
import { Bivector, Multivector, Pga, Similitude, Space, Subspace } from "./core.js";
import { Gaussian, type CovarianceLike, type RobustLoss } from "./filtering.js";
import { Handle, Matrix, type MatrixLike, type VectorLike } from "./internal.js";
import { type PointsLike } from "./modes.js";
/** The properties that {@link SpaceOutermorphism.classify} finds. The methods with the same names explain them. */
export type OutermorphismKind = "zero" | "injective" | "surjective" | "invertible" | "automorphism" | "orientation_preserving" | "similarity" | "isometry" | "similitude" | "rotation" | "scaling" | "identity" | "projection" | "orthogonal_projection" | "involution" | "self_adjoint" | "skew_adjoint" | "normal";
/** An object that a {@link SpaceOutermorphism} maps: a packed or plain vector is a `VectorLike`. */
export type Mappable = VectorLike | Subspace | Bivector | Multivector | VectorTangent | SubspaceTangent | BivectorTangent;
/**
 * The extension `f(a ∧ b) = f(a) ∧ f(b)` of a linear map `x ↦ A x` from one space to another.
 *
 * {@link map} maps vectors, blades, bivectors, multivectors and objects with rates, and `g.compose(f)` is the map "first f, then g". A blade whose
 * image has a smaller dimension maps to the zero blade. {@link Outermorphism} is a different class, which works on the multivectors of one algebra.
 *
 * ```ts
 * const f = SpaceOutermorphism.fromMatrix(Space.euclidean(3), [[2, 0, 0], [0, 3, 0]], Space.euclidean(2));
 * f.map(Space.euclidean(3).subspace([[1, 0], [0, 1], [0, 0]])).weight;   // 6
 * ```
 */
export declare class SpaceOutermorphism extends Handle<W.WSpaceOutermorphism> {
    /** The map with a given matrix. Without an output space it maps the space to itself. */
    static fromMatrix(input: Space, matrix: MatrixLike, output?: Space): SpaceOutermorphism;
    /** The map that takes some vectors to others, in the sense of least squares. */
    static fromFrames(input: Space, source: PointsLike, target: PointsLike, output?: Space): SpaceOutermorphism;
    static identity(space: Space, output?: Space): SpaceOutermorphism;
    /** `x ↦ factor · x`. A blade of grade k is multiplied by `factorᵏ`. */
    static scaling(space: Space, factor: number, output?: Space): SpaceOutermorphism;
    /** The output coordinate i is the input coordinate `indices[i]`. */
    static coordinateSelection(input: Space, indices: number[], output: Space): SpaceOutermorphism;
    /** The input coordinate i becomes the output coordinate `indices[i]`. The other ones are 0. */
    static coordinateEmbedding(input: Space, indices: number[], output: Space): SpaceOutermorphism;
    static fromSimilitude(similitude: Similitude): SpaceOutermorphism;
    /** The skew-adjoint operator `x ↦ B·x`. */
    static fromBivector(bivector: Bivector): SpaceOutermorphism;
    /** The reflection `x - 2 (x·n)/(n·n) n` in the hyperplane with the normal n. */
    static hyperplaneReflection(space: Space, normal: VectorLike): SpaceOutermorphism;
    /** The projection on the hyperplane with the normal n. */
    static hyperplaneProjection(space: Space, normal: VectorLike): SpaceOutermorphism;
    static subspaceProjection(subspace: Subspace): SpaceOutermorphism;
    static subspaceRejection(subspace: Subspace): SpaceOutermorphism;
    /** The reflection in a subspace. It keeps the vectors of the subspace. */
    static subspaceReflection(subspace: Subspace): SpaceOutermorphism;
    /**
     * A random map with given stretches, from the largest to the smallest one or in any other order. The other `n - k` stretches are 0. Both metrics must be
     * positive definite. The same seed gives the same map.
     */
    static randomWithSingularValues(seed: number, input: Space, singularValues: VectorLike, output?: Space): SpaceOutermorphism;
    /**
     * The mean m of some invertible maps of a space, with `Σ wᵢ log(m⁻¹ fᵢ) = 0`. The mean of similitudes is a similitude.
     *
     * A change of coordinates and a map before or after all maps move the mean with them. The maps must be near enough to each other. If they are not, the
     * method throws.
     */
    static mean(maps: SpaceOutermorphism[], weights?: VectorLike): SpaceOutermorphism;
    /** An isometry from a small space with the dimension and the signature of a subspace, whose image is the subspace. */
    static subspaceEmbedding(subspace: Subspace): SpaceOutermorphism;
    /** An isometry between two spaces with the same signature, such as the canonical and the Witt layout of CGA. */
    static changeOfCoordinates(input: Space, output: Space): SpaceOutermorphism;
    /** The reduced Clarke transform from n channels to the planes of some pairs k from 1, or of all pairs if none is given. */
    static clarkePlanes(n: number, ...pairs: number[]): SpaceOutermorphism;
    get inputSpace(): Space;
    get outputSpace(): Space;
    get matrix(): Matrix;
    get rank(): number;
    /** The subspace that maps to 0. It is the scalar 1 if there is none. */
    kernel(): Subspace;
    /** The subspace of all images. */
    image(): Subspace;
    /** All properties of the map in one step. The last six in the list of {@link OutermorphismKind} are only found for a map from a space to itself. */
    classify(): Set<OutermorphismKind>;
    /** True if the map goes from a space to itself. */
    isOperator(): boolean;
    isInjective(): boolean;
    isSurjective(): boolean;
    isInvertible(): boolean;
    /** True if the map keeps all inner products. The spaces can have different dimensions. */
    isIsometry(): boolean;
    /** True if the map keeps all inner products up to a common positive factor. */
    isSimilarity(): boolean;
    /** The factor of the lengths of a similarity, or undefined. */
    get similarityFactor(): number | undefined;
    /** True if the map is invertible and both spaces have the same metric. */
    isAutomorphism(): boolean;
    /** True if {@link toSimilitude} works. */
    isSimilitude(): boolean;
    /** True for an isometry of a space with the determinant 1. */
    isRotation(): boolean;
    isOrientationPreserving(): boolean;
    isZero(): boolean;
    isScaling(): boolean;
    isIdentity(): boolean;
    isProjection(): boolean;
    isOrthogonalProjection(): boolean;
    isInvolution(): boolean;
    isSelfAdjoint(): boolean;
    isSkewAdjoint(): boolean;
    /** True if the map commutes with its adjoint. */
    isNormal(): boolean;
    /** The smallest `k ≤ maxOrder` for which k applications of the map give the identity, or undefined. */
    getOrder(maxOrder?: number): number | undefined;
    /** True if some number of applications, up to 120, gives the identity. */
    isFiniteOrder(): boolean;
    /** The similitude with the same matrix. It throws if there is none. Both spaces need the same metric matrix, but not the same family. */
    toSimilitude(): Similitude;
    /** The similitude with the smallest error over an orthonormal basis. */
    nearestSimilitude(): Similitude;
    determinant(): number;
    /** The sign of the determinant and the logarithm of its absolute value, which cannot overflow. */
    signAndLogDeterminant(): {
        sign: number;
        log: number;
    };
    /** The map with the matrix `adj(A)`, which also exists for a singular map. */
    adjugate(): SpaceOutermorphism;
    /** The factor of the metric volume in a subspace, or in the whole input space. */
    volumeFactor(subspace?: Subspace): number;
    trace(): number;
    /** The traces of the map on the k-vectors for `k = 0, …, n`: 1, the trace, …, the determinant. */
    characteristicCoefficients(): Float64Array;
    /** The self-adjoint part. */
    symmetricPart(): SpaceOutermorphism;
    /** The part `x ↦ B·x`. */
    skewPart(): SpaceOutermorphism;
    /** The bivector B of {@link skewPart}. */
    skewBivector(): Bivector;
    /** The matrix of the map on k-vectors, with the basis blades in the order of ascending bit masks. */
    compoundMatrix(grade: number): Matrix;
    /** The subspaces that the map keeps, by eigenvalue. A complex pair has one real subspace. */
    invariantEigenspaces(): {
        re: number;
        im: number;
        subspace: Subspace;
    }[];
    /** The principal directions and stretches. Both metrics must be positive definite. */
    singularValueDecomposition(): OutermorphismSvd;
    /**
     * The parts `f = isometry ∘ stretch = outputStretch ∘ isometry`. They exist for every map between spaces with positive definite metrics. For other
     * metrics the map must be invertible, and the parts need not exist: the method throws then.
     */
    polarDecomposition(): {
        isometry: SpaceOutermorphism;
        stretch: SpaceOutermorphism;
        outputStretch: SpaceOutermorphism;
    };
    /** The largest factor by which the map stretches a vector. */
    norm(): number;
    /** The ratio of the largest and the smallest gain for k-blades. It is 1 for the full grade, and infinite for a singular map. */
    conditionNumber(grade?: number): number;
    /** The norm of the logarithms of the stretches. It is 0 for an isometry, infinite for a singular map, and equal for a map and its inverse. */
    distanceToIsometry(): number;
    /** The map `f / |det f|^(1/n)`, which keeps the size of volumes (the isochoric part). */
    volumePreservingPart(): SpaceOutermorphism;
    /**
     * The parts `f = boost ∘ rotation` of a Lorentz transformation for an observer with a timelike velocity u. The rotation keeps u, and the boost acts in the
     * plane of u and `f(u)`. The transformation must keep the direction of time.
     */
    boostAndRotation(observer: VectorLike): BoostAndRotation;
    /** The nearest map whose image has at most `rank` dimensions. */
    lowRankApproximation(rank: number): SpaceOutermorphism;
    /** The map that takes y to the shortest x for which `f(x)` is as near as possible to y. `rank` keeps only the largest stretches. */
    pseudoinverse(rank?: number): SpaceOutermorphism;
    /** The map limited to a subspace of the input space, of the output space or of both, in coordinates of {@link subspaceEmbedding}. */
    restrict(input?: Subspace, output?: Subspace): SpaceOutermorphism;
    /** The map `(x, y) ↦ (f(x), g(y))`. The spaces are needed if they are not Euclidean. */
    directSum(other: SpaceOutermorphism, input?: Space, output?: Space): SpaceOutermorphism;
    /** The image of a vector, a blade, a bivector, a multivector or an object with rates. */
    map<T extends Mappable>(x: T): T extends VectorLike ? Float64Array : T;
    /** The x with `f(x) = y`. It is more accurate than the map {@link inverse}, above all in the residual. */
    solve(y: VectorLike): Float64Array;
    /** The solutions for many vectors in one packed array. */
    solveMany(vectors: PointsLike): Float64Array;
    /** The shortest x for which `f(x)` is as near as possible to y, for one vector or for many in one packed array. */
    solveLeastSquares(y: PointsLike): Float64Array;
    /** The images of many vectors in one packed array. */
    mapVectors(vectors: PointsLike): Float64Array;
    /** The normal of the image of a hyperplane. */
    mapHyperplaneNormal(normal: VectorLike): Float64Array;
    /** The dual blade of the image of a subspace that is given by its dual blade (IPNS). */
    mapDualSubspace(dual: Subspace): Subspace;
    /** The subspace of all x whose image lies in a given subspace of the output space. */
    pullBack(subspace: Subspace): Subspace;
    /** The map "first `first`, then this one". */
    compose(first: SpaceOutermorphism): SpaceOutermorphism;
    /** The map `c ∘ f ∘ c⁻¹`: the same operator after a change of coordinates c. */
    conjugateBy(change: SpaceOutermorphism): SpaceOutermorphism;
    inverse(): SpaceOutermorphism;
    /** The map with the matrix `Aᵀ`. It uses no metric. */
    transpose(): SpaceOutermorphism;
    /** The map `f̄` with `f(X)·Y = X·f̄(Y)`. The metric of the input space must not be degenerate. */
    adjoint(): SpaceOutermorphism;
    inverseTranspose(): SpaceOutermorphism;
    inverseAdjoint(): SpaceOutermorphism;
    /** The map applied `exponent` times. A negative exponent needs an inverse. */
    power(exponent: number): SpaceOutermorphism;
    /** The map `exp(p log f)`. */
    fractionalPower(exponent: number): SpaceOutermorphism;
    /** The derivation D with `exp(D) = f`. It throws if a real eigenvalue is negative or 0, except for a rotation by 180°. */
    log(): OuterDerivation;
    /** The map `f exp(t log(f⁻¹ g))`, which is this one at `t = 0` and the other one at `t = 1`. */
    interpolate(other: SpaceOutermorphism, t: number): SpaceOutermorphism;
}
/** The parts of a Lorentz transformation for an observer. */
export interface BoostAndRotation {
    /** The velocity u of the observer, as a unit vector. */
    observer: Float64Array;
    /** The motion in the plane of u and `f(u)`. */
    boost: SpaceOutermorphism;
    /** The rotation of the space of the observer. */
    rotation: SpaceOutermorphism;
    rapidity: number;
    /** The velocity of the boost relative to the observer, orthogonal to u. Its length is `tanh(rapidity)`, with the speed of light 1. */
    velocity: Float64Array;
    /** The bivector whose exponential is the boost. */
    bivector: Bivector;
}
/** The singular value decomposition `f(v_i) = s_i u_i`, with vectors that are orthonormal in the metrics of the two spaces. */
export declare class OutermorphismSvd extends Handle<W.WOutermorphismSvd> {
    /** The stretches, from the largest to the smallest one. */
    readonly singularValues: Float64Array;
    /** The columns are the vectors v_i of the input space. */
    readonly inputVectors: Matrix;
    /** The columns are the vectors u_i of the output space. */
    readonly outputVectors: Matrix;
    /** @internal */
    constructor(raw: W.WOutermorphismSvd, rows: number, cols: number);
    get rank(): number;
    /** The largest factor for the volume of a k-blade: a length for 1, an area for 2, and so on. */
    largestGain(grade?: number): number;
    /** The smallest factor for the volume of a k-blade. It is 0 if some k-blade maps to 0. */
    smallestGain(grade?: number): number;
    /** The unit k-blade of the input space that grows most. */
    inputSubspace(grade: number): Subspace;
    /** The direction of the image of {@link inputSubspace}. */
    outputSubspace(grade: number): Subspace;
}
/**
 * The extension `D(a ∧ b) = D(a) ∧ b + a ∧ D(b)` of a linear operator: the velocity of a flow. If vectors move by `x' = D x`, every blade, bivector
 * and multivector X moves by `X' = D(X)`, and {@link exp} moves them by a time.
 */
export declare class OuterDerivation extends Handle<W.WOuterDerivation> {
    static fromMatrix(space: Space, matrix: MatrixLike): OuterDerivation;
    /** The derivation `x ↦ B·x`, whose flow is a rotation. */
    static fromBivector(bivector: Bivector): OuterDerivation;
    /**
     * The flow from `start` to `end` of a derivation that depends on the time, by the Magnus expansion with an error of fourth order in the size of the
     * steps. `f' = D(t) f` keeps its properties in every step: if all D(t) generate isometries, the flow is an isometry.
     */
    static magnusExp(rate: (time: number) => OuterDerivation, start: number, end: number, steps: number): SpaceOutermorphism;
    /** The flow for a derivation that is known at some times. Between them it is a cubic polynomial through the four nearest samples. */
    static magnusExpOfSamples(times: VectorLike, samples: OuterDerivation[]): SpaceOutermorphism;
    get space(): Space;
    get matrix(): Matrix;
    /** The outermorphism of the same operator. It has the same effect on vectors but not on other objects. */
    toOutermorphism(): SpaceOutermorphism;
    mapVector(vector: VectorLike): Float64Array;
    mapBivector(bivector: Bivector): Bivector;
    mapMultivector(multivector: Multivector): Multivector;
    /** A blade with its rate `D(B)`. */
    rateOf(subspace: Subspace): SubspaceTangent;
    /** The flow `exp(t D)`, which moves every object by the time t. */
    exp(time?: number): SpaceOutermorphism;
    /** The derivation `D E - E D`. */
    commutator(other: OuterDerivation): OuterDerivation;
    add(other: OuterDerivation): OuterDerivation;
    sub(other: OuterDerivation): OuterDerivation;
    times(factor: number): OuterDerivation;
    /** The relative rate of the volume. */
    trace(): number;
    /** The self-adjoint part, which changes lengths and angles (the rate of strain). */
    symmetricPart(): OuterDerivation;
    /** The bivector of the skew-adjoint part, which is the angular velocity. */
    skewBivector(): Bivector;
    /** True if the flow keeps all inner products. */
    generatesIsometries(): boolean;
    compoundMatrix(grade: number): Matrix;
}
/** The parts of a camera `(u, 1) ∝ K (R x + t)`. */
export interface CameraParameters {
    /** The upper triangular matrix K, with a positive diagonal and the last number 1. */
    calibration: Matrix;
    rotation: Matrix;
    translation: Float64Array;
}
/**
 * A map of points between two Euclidean spaces that takes flats to flats: an affine map, a homography or a pinhole camera.
 *
 * The matrix maps the homogeneous coordinates (x, 1) of a point. {@link mapFlat} maps the blades of {@link Pga}, whose vectors are planes, and
 * {@link mapDualFlat} the dual blades, whose vectors are points.
 *
 * ```ts
 * const camera = ProjectiveMap.pinholeCamera(Pga.create(3), [[800, 0, 320], [0, 800, 240], [0, 0, 1]], undefined, [0, 0, 4]);
 * camera.mapPoint([0.5, -0.25, 1]);   // Float64Array [400, 200]
 * ```
 */
export declare class ProjectiveMap extends Handle<W.WProjectiveMap> {
    /** The map `x ↦ L x + t`. L need not be invertible or square. */
    static affine(space: Pga, linear?: MatrixLike, translation?: VectorLike, output?: Pga): ProjectiveMap;
    /** The map of a motor, which can be combined with a camera or an affine map. */
    static fromMotor(space: Pga, motor: Similitude): ProjectiveMap;
    /** The map `(x, 1) ↦ H (x, 1)` of homogeneous coordinates, for an invertible matrix H. */
    static homography(space: Pga, matrix: MatrixLike, output?: Pga): ProjectiveMap;
    /** The camera `(u, 1) ∝ K (R x + t)`. R and t take the coordinates of the world to those of the camera, which looks along its last axis. */
    static pinholeCamera(space: Pga, calibration: MatrixLike, rotation?: MatrixLike, translation?: VectorLike): ProjectiveMap;
    get inputSpace(): Pga;
    get outputSpace(): Pga;
    get matrix(): Matrix;
    /** The map of the dual form, whose vectors are homogeneous points. */
    get outermorphism(): SpaceOutermorphism;
    /** True if finite points have finite images. */
    get isAffine(): boolean;
    mapPoint(point: VectorLike): Float64Array;
    /** The images of many points in one packed array. */
    mapPoints(points: PointsLike): Float64Array;
    /** The last homogeneous coordinate of the image of each point. A camera sees a point if its depth is positive. */
    depths(points: PointsLike): Float64Array;
    /** The image of a point, line or other flat, whose vectors are planes. */
    mapFlat(flat: Subspace): Subspace;
    mapFlat(flat: SubspaceTangent): SubspaceTangent;
    /** The image of a flat in the dual form, whose vectors are points. */
    mapDualFlat(flat: Subspace): Subspace;
    /** All points whose image lies in a flat: the line of sight of an image point, or the plane of an image line. */
    pullBackFlat(flat: Subspace): Subspace;
    pullBackDualFlat(flat: Subspace): Subspace;
    /** The centre of a camera. */
    center(): Float64Array;
    /** The matrix L of an affine map, as a map between the Euclidean spaces. Its stretches and its polar decomposition exist. */
    linearPart(): SpaceOutermorphism;
    /** The calibration, rotation and translation of a camera, for example of a fitted one. */
    cameraParameters(): CameraParameters;
    /** The motor with the same effect on points, or undefined if the map is not a rigid motion or reflection. */
    tryToMotor(): Similitude | undefined;
    /** The affine map between this one at `t = 0` and another one at `t = 1`. */
    interpolate(other: ProjectiveMap, t: number): ProjectiveMap;
    /** The map "first `first`, then this one". */
    compose(first: ProjectiveMap): ProjectiveMap;
    inverse(): ProjectiveMap;
}
export interface MapFitOptions {
    /** One positive weight for each point. */
    weights?: VectorLike;
    /** Limits the influence of wrong measurements. The fit then starts from many small sets of the data and takes the best one. */
    loss?: RobustLoss;
    /** The standard deviation of a measured number with the weight 1. If it is not given, the fit estimates it from the residuals. */
    standardDeviation?: number;
    startCount?: number;
    maxIterations?: number;
    tolerance?: number;
}
/** A fitted map and its uncertainty. */
export interface MapFitResult<M> {
    map: M;
    /** The covariance of the numbers of the matrix, row by row. */
    covariance: Matrix;
    /** The differences between the images and the targets, packed. */
    residuals: Float64Array;
    /** The distances of the two measured points of each line from the image of the source line, packed. */
    lineResiduals: Float64Array;
    /** The weights of the robust loss, first for the points and then for the lines. A wrong measurement has a weight near 0. */
    weights: Float64Array;
    /** The given standard deviation of a measured number, or the one that the residuals show. */
    standardDeviation: number;
    /** The root of the sum of the squared residuals. */
    error: number;
    isConverged: boolean;
    iterations: number;
    /** The covariance of the image of an exact point, because of the uncertainty of the map. */
    pointCovariance(point: VectorLike): Matrix;
    /**
     * The image of a blade with its covariance in the coordinates of `States.subspaces`, because of the uncertainty of the map and of the blade.
     * `covariance` belongs to the same coordinates of the given blade. For a map of points, the blades are those of homogeneous points.
     */
    subspaceCovariance(subspace: Subspace, covariance?: CovarianceLike): Gaussian;
}
/** Points, lines with two points each, or both. The measured points of a line need not be the images of the given ones. */
export interface MapFitData {
    source?: PointsLike;
    target?: PointsLike;
    /** Two points of each line. */
    sourceLines?: {
        starts: PointsLike;
        ends: PointsLike;
    };
    targetLines?: {
        starts: PointsLike;
        ends: PointsLike;
    };
    lineWeights?: VectorLike;
}
/** Least-squares fits of linear maps, affine maps, homographies and cameras. The errors are distances in the output space. */
export declare const MapFit: {
    /** The linear map that takes some vectors to others. */
    linear(input: Space, source: PointsLike, target: PointsLike, options?: MapFitOptions, output?: Space): MapFitResult<SpaceOutermorphism>;
    /** The homography between two spaces with the same dimension, or the camera if the output space has one dimension less. */
    projective(input: Pga, data: MapFitData, options?: MapFitOptions, output?: Pga): MapFitResult<ProjectiveMap>;
    /** The camera that maps a space to one with one dimension less. */
    camera(input: Pga, data: MapFitData, options?: MapFitOptions): MapFitResult<ProjectiveMap>;
    /** The affine map between any two spaces. */
    affine(input: Pga, data: MapFitData, options?: MapFitOptions, output?: Pga): MapFitResult<ProjectiveMap>;
};
