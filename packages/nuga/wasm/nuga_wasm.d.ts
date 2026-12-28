/* tslint:disable */
/* eslint-disable */

/**
 * Affine subspace (origin + linear span) fitted to points by PCA.
 */
export class WAffine {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    distanceToPoint(p: Float64Array | number[]): number;
    /**
     * Fit a `k`-dimensional affine subspace to N points (row-major N×n).
     */
    static fromPoints(n: number, points: Float64Array | number[], k: number): WAffine;
    linearSubspace(): WSubspace;
    origin(): Float64Array;
    project(p: Float64Array | number[]): Float64Array;
}

/**
 * A geometric algebra: a fixed quadratic form, or an open-dimensional diagonal metric.
 */
export class WAlgebra {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    /**
     * Σ_{i<j} B_ij e_i ∧ e_j of a skew n×n matrix.
     */
    bivector(matrix: Float64Array | number[], n: number): WMultivector;
    bladeTerm(indices: Uint32Array | number[], value: number): WMultivector;
    dimension(): number | undefined;
    static fromMetric(metric: Float64Array | number[], n: number): WAlgebra;
    static fromSignature(p: number, q: number, r: number): WAlgebra;
    static fromSpace(space: WSpace): WAlgebra;
    /**
     * Sum of `[k, i_1..i_k, c, ...]` groups; indices in any order, repeated blades are added.
     */
    fromTerms(terms: Float64Array | number[]): WMultivector;
    /**
     * v_1 v_2 … v_k of `k` packed vectors (k×n).
     */
    geometricProductOfVectors(vectors: Float64Array | number[], n: number): WMultivector;
    isOrthogonal(): boolean;
    metricMatrix(n?: number | null): Float64Array;
    /**
     * Dense coefficients, blade e_I at index bitmask(I).
     */
    multivector(coefficients: Float64Array | number[]): WMultivector;
    /**
     * Open-dimensional algebra whose first `q` basis vectors square to −1, the next `r` to 0 and all others to +1.
     */
    static open(q: number, r: number): WAlgebra;
    /**
     * v_1 ∧ … ∧ v_k of `k` packed vectors (k×n).
     */
    outerProductOfVectors(vectors: Float64Array | number[], n: number): WMultivector;
    pseudoscalar(n?: number | null): WMultivector;
    randomBlade(seed: bigint, grade: number, n?: number | null): WMultivector;
    randomMultivector(seed: bigint, n?: number | null): WMultivector;
    scalar(value: number): WMultivector;
    vector(coordinates: Float64Array | number[]): WMultivector;
}

/**
 * An alternating form of k vectors.
 */
export class WAlternatingForm {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    add(other: WAlternatingForm): WAlternatingForm;
    components(): WMultivector;
    evaluateBlade(blade: WMultivector): number;
    /**
     * The coordinates of the vectors, one vector after the other.
     */
    evaluate(coordinates: Float64Array | number[]): number;
    static fromBilinear(b: WBilinearForm): WAlternatingForm;
    static fromComponents(components: WMultivector, degree: number): WAlternatingForm;
    static fromMultivector(x: WMultivector, degree: number): WAlternatingForm;
    get(indices: Uint32Array | number[]): number;
    hodgeDual(): WAlternatingForm;
    innerProduct(other: WAlternatingForm): number;
    interior(vector: WMultivector): WAlternatingForm;
    /**
     * The pullback with a matrix by rows.
     */
    pullBack(matrix: Float64Array | number[], ga: WAlgebra): WAlternatingForm;
    times(factor: number): WAlternatingForm;
    toBilinear(space: WSpace): WBilinearForm;
    toMultivector(): WMultivector;
    static volume(ga: WAlgebra): WAlternatingForm;
    wedge(other: WAlternatingForm): WAlternatingForm;
    readonly degree: number;
}

/**
 * Compares the filter with averaged noise with the best one.
 */
export class WAveragedFilterReport {
    free(): void;
    [Symbol.dispose](): void;
    actual(): WCovariance;
    averaged(): WCovariance;
    constructor(group: WSymmetryGroup, measurement_group: WSymmetryGroup, f: Float64Array | number[], noise: WNoise, h: Float64Array | number[], measurement_noise: WNoise);
    optimal(): WCovariance;
    readonly loss: number;
}

/**
 * The basis in which multivectors of a vector or conformal space are printed.
 */
export class WBasisSpecs {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    static cga(n: number, orthogonal: boolean): WBasisSpecs;
    displayTerms(x: WMultivector, tolerance: number): Float64Array;
    toLatex(x: WMultivector, tolerance: number): string;
    toText(x: WMultivector, tolerance: number): string;
    static vga(n: number): WBasisSpecs;
}

/**
 * The form `b(x, y) = xᵀ B y` on a space.
 */
export class WBilinearForm {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    add(other: WBilinearForm): WBilinearForm;
    compoundMatrix(grade: number): Float64Array;
    evaluateBlades(x: WSubspace, y: WSubspace): number;
    /**
     * The values for all pairs of the columns of two matrices, which cross by rows.
     */
    evaluateMany(x: Float64Array | number[], y: Float64Array | number[]): Float64Array;
    evaluate(x: Float64Array | number[], y: Float64Array | number[]): number;
    static fromBivector(b: WBivector): WBilinearForm;
    static fromMatrix(space: WSpace, matrix: Float64Array | number[]): WBilinearForm;
    static fromMetric(space: WSpace): WBilinearForm;
    static fromOperator(f: WSpaceOutermorphism): WBilinearForm;
    isIndefinite(): boolean;
    isPositiveDefinite(): boolean;
    isPositiveSemidefinite(): boolean;
    isSkew(): boolean;
    isSymmetric(): boolean;
    matrix(): Float64Array;
    nearestPositiveRelativeTo(lower_limit: number, second: WBilinearForm): WBilinearForm;
    nearestPositive(lower_limit: number): WBilinearForm;
    orthogonalComplement(subspace: WSubspace): WSubspace;
    principalAxesRelativeTo(second: WBilinearForm): WPrincipalAxes;
    principalAxes(): WPrincipalAxes;
    pullBack(f: WSpaceOutermorphism): WBilinearForm;
    radical(): WSubspace;
    signature(): Uint32Array;
    skewPart(): WBilinearForm;
    space(): WSpace;
    symmetricPart(): WBilinearForm;
    times(factor: number): WBilinearForm;
    toBivector(): WBivector;
    toOperator(): WSpaceOutermorphism;
    toQuadraticSpace(): WSpace;
    transpose(): WBilinearForm;
    readonly rank: number;
}

export class WBivector {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    add(o: WBivector): WBivector;
    /**
     * exp(t·B) applied to N points (row-major N×n): computes the rotor once.
     */
    applyExponentialBatch(t: number, points: Float64Array | number[]): Float64Array;
    applyExponential(t: number, v: Float64Array | number[]): Float64Array;
    bchCombinator(o: WBivector): WBivector;
    cayleyRotor(): Float64Array;
    coefficientsMatrix(): Float64Array;
    commutator(o: WBivector): WBivector;
    copy(): WBivector;
    decomposeToBlades(): Array<any>;
    expMatrix(): Float64Array;
    exp(): WSimilitude;
    generatorMatrix(): Float64Array;
    innerProduct(o: WBivector): number;
    isSimpleBlade(): boolean;
    magnitude(): number;
    mapUsing(m: Float64Array | number[]): WBivector;
    normSquared(): number;
    normalized(): WBivector;
    pfaffian(): number;
    projectVector(v: Float64Array | number[]): Float64Array;
    slerp(o: WBivector, t: number): WBivector;
    subtract(o: WBivector): WBivector;
    times(s: number): WBivector;
    readonly dimensions: number;
}

/**
 * A bivector with its rates.
 */
export class WBivectorTangent {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    add(o: WBivectorTangent): WBivectorTangent;
    cayley(): WSimilitudeTangent;
    coefficient(i: number, j: number): WScalarJet;
    commutator(o: WBivectorTangent): WBivectorTangent;
    static constant(value: WBivector, count: number): WBivectorTangent;
    copy(): WBivectorTangent;
    divide(s: WScalarJet): WBivectorTangent;
    exp(): WSimilitudeTangent;
    static gradientFrom(value: WBivector, derivatives: Float64Array | number[], euclidean: boolean): Float64Array;
    innerProduct(o: WBivectorTangent): WScalarJet;
    leftContractionWithVector(v: WVectorTangent): WVectorTangent;
    mapUsingSimilitude(s: WSimilitudeTangent): WBivectorTangent;
    normSquared(): WScalarJet;
    rate(k: number): Float64Array;
    rightContractionWithVector(v: WVectorTangent): WVectorTangent;
    subtract(o: WBivectorTangent): WBivectorTangent;
    times(s: WScalarJet): WBivectorTangent;
    value(): WBivector;
    static withRates(value: WBivector, rates: Float64Array | number[]): WBivectorTangent;
    /**
     * The number of directions.
     */
    readonly count: number;
}

/**
 * The parts of a Lorentz transformation for an observer.
 */
export class WBoostAndRotation {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    bivector(): WBivector;
    boost(): WSpaceOutermorphism;
    observer(): Float64Array;
    rotation(): WSpaceOutermorphism;
    velocity(): Float64Array;
    readonly rapidity: number;
}

/**
 * Conformal geometric algebra over R^n (canonical or Witt basis layout).
 */
export class WCga {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    bladeKind(b: WSubspace): string;
    static canonical(n: number): WCga;
    decodeIpns(b: WSubspace): WCgaComponents;
    decodeOpns(b: WSubspace): WCgaComponents;
    ei(weight: number): WSubspace;
    eo(weight: number): WSubspace;
    euclideanSpace(): WSpace;
    hyperPlaneReflection(normal: Float64Array | number[], origin_distance: number): WSimilitude;
    ipnsContainsPoint(b: WSubspace, p: Float64Array | number[]): boolean;
    ipnsDirection(attitude: WSubspace, weight: number): WSubspace;
    ipnsFlat(center: Float64Array | number[], attitude: WSubspace, weight: number): WSubspace;
    ipnsHyperPlane(normal: Float64Array | number[], distance: number, weight: number): WSubspace;
    ipnsHyperSphere(center: Float64Array | number[], squared_radius: number, weight: number): WSubspace;
    ipnsRound(center: Float64Array | number[], attitude: WSubspace, squared_radius: number, weight: number): WSubspace;
    ipnsTangent(center: Float64Array | number[], attitude: WSubspace, weight: number): WSubspace;
    loxodromic(a: Float64Array | number[], b: Float64Array | number[], factor: number): WSimilitude;
    /**
     * Map N Euclidean points (row-major N×n) through a CGA versor: embed as conformal points,
     * apply, and dehomogenise. Points sent to infinity come back as NaN.
     */
    mapPoints(versor: WSimilitude, points: Float64Array | number[]): Float64Array;
    minkowskiSpace(): WSpace;
    normalizeBlade(b: WSubspace): WSubspace;
    opnsDirection(attitude: WSubspace, weight: number): WSubspace;
    opnsFlatDistanceToPoint(b: WSubspace, p: Float64Array | number[]): number;
    opnsFlat(center: Float64Array | number[], attitude: WSubspace, weight: number): WSubspace;
    opnsRoundDistanceToPoint(b: WSubspace, p: Float64Array | number[]): number;
    opnsRound(center: Float64Array | number[], attitude: WSubspace, squared_radius: number, weight: number): WSubspace;
    opnsTangent(center: Float64Array | number[], attitude: WSubspace, weight: number): WSubspace;
    pointReflection(p: Float64Array | number[]): WSimilitude;
    point(p: Float64Array | number[], weight: number): WSubspace;
    repr(): string;
    rotationAroundAxis3d(point: Float64Array | number[], axis: Float64Array | number[], angle: number): WSimilitude;
    /**
     * Uniform scaling by `s` about `center` (pass an empty array for the origin).
     */
    scaling(center: Float64Array | number[], s: number): WSimilitude;
    screwMotion3d(point: Float64Array | number[], axis: Float64Array | number[], angle: number, distance: number): WSimilitude;
    sphericalInversion(center: Float64Array | number[], squared_radius: number): WSimilitude;
    translation(t: Float64Array | number[]): WSimilitude;
    transversion(t: Float64Array | number[]): WSimilitude;
    static witt(n: number): WCga;
    readonly euclideanDimensions: number;
    readonly layout: string;
}

/**
 * Euclidean decomposition of a CGA blade.
 */
export class WCgaComponents {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    pointPairEndpoints(): Float64Array;
    /**
     * `count` points on the carrier (row-major count×n), for drawing circles, spheres, lines.
     */
    supportingPoints(count: number, radius?: number | null): Float64Array;
    toString(): string;
    vgaAttitude(normalize: boolean): WSubspace;
    vgaNormal(normalize: boolean): WSubspace;
    readonly center: Float64Array;
    readonly kind: string;
    readonly signedRadius: number;
    readonly squaredRadius: number;
    readonly weight: number;
}

/**
 * Complex result: `re` and `im` each `rows·cols` (plane-major), plus `omegas` for the DFT grid.
 */
export class WComplexArray {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    im(): Float64Array;
    omegas(): Float64Array;
    re(): Float64Array;
    readonly cols: number;
    readonly rows: number;
}

/**
 * Conformal space of ℝⁿ as full multivectors.
 */
export class WConformalSpace {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    center(sphere: WMultivector): Float64Array;
    static create(n: number): WConformalSpace;
    distanceFromOrigin(hyperplane: WMultivector): number;
    flatThrough(points: Float64Array | number[], n: number): WMultivector;
    hyperplane(normal: Float64Array | number[], distance: number): WMultivector;
    normal(hyperplane: WMultivector): Float64Array;
    point(position: Float64Array | number[]): WMultivector;
    roundThrough(points: Float64Array | number[], n: number): WMultivector;
    sphere(center: Float64Array | number[], squared_radius: number): WMultivector;
    squaredDistance(a: WMultivector, b: WMultivector): number;
    squaredRadius(sphere: WMultivector): number;
    toIpns(opns: WMultivector): WMultivector;
    toOpns(ipns: WMultivector): WMultivector;
}

/**
 * A covariance, stored as a square root, and directions about which nothing is known.
 */
export class WCovariance {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    block(indices: Uint32Array | number[]): WCovariance;
    /**
     * The coefficients of Takagi's factorisation for a covariance of (Re z, Im z): zero for a proper signal.
     */
    circularityCoefficients(): Float64Array;
    copy(): WCovariance;
    deviations(): Float64Array;
    /**
     * The Riemannian distance of two covariances.
     */
    distance(o: WCovariance): number;
    static fromBlade(blade: WSubspace): WCovariance;
    static fromDeviations(deviations: Float64Array | number[]): WCovariance;
    static fromMatrix(p: Float64Array | number[], n: number): WCovariance;
    static fromRoot(root: Float64Array | number[], n: number, k: number): WCovariance;
    isFinite(): boolean;
    /**
     * The blocks one after the other, for independent quantities.
     */
    static join(parts: WCovariance[]): WCovariance;
    map(f: Float64Array | number[], r: number): WCovariance;
    matrix(): Float64Array;
    normalizedSquare(error: Float64Array | number[]): number;
    plus(o: WCovariance): WCovariance;
    root(): Float64Array;
    /**
     * The covariance as a Lagrangian blade.
     */
    toBlade(): WSubspace;
    unknownDirections(): Float64Array;
    /**
     * Nothing is known in the directions of the columns, and the rest is exact.
     */
    static unknownIn(directions: Float64Array | number[], n: number, k: number): WCovariance;
    /**
     * Nothing is known.
     */
    static unknown(n: number): WCovariance;
    static zero(n: number): WCovariance;
    readonly dimension: number;
}

/**
 * An alternating form at every point.
 */
export class WDifferentialForm {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    add(other: WDifferentialForm): WDifferentialForm;
    algebra(): WAlgebra;
    at(x: WMultivector): WAlternatingForm;
    codifferential(): WDifferentialForm;
    components(x: WMultivectorJet): WMultivectorJet;
    static constant(form: WAlternatingForm): WDifferentialForm;
    exteriorDerivative(): WDifferentialForm;
    /**
     * The multivector field of the form, at a point with derivatives.
     */
    field(x: WMultivectorJet): WMultivectorJet;
    static flux(ga: WAlgebra, f: Function): WDifferentialForm;
    static fromField(ga: WAlgebra, degree: number, f: Function): WDifferentialForm;
    /**
     * The functions of this class get a `WMultivectorJet` and return one.
     */
    static fromFunction(ga: WAlgebra, degree: number, f: Function): WDifferentialForm;
    hodgeDual(): WDifferentialForm;
    integrateAdaptive(domain: WIntegrationDomain, relative: number, absolute: number, orders: Uint32Array | number[], limit: number): WIntegralEstimate;
    integrate(domain: WIntegrationDomain, orders: Uint32Array | number[]): number;
    interior(f: Function): WDifferentialForm;
    isClosed(coordinates: Float64Array | number[], tolerance: number): boolean;
    laplacian(): WDifferentialForm;
    potential(center: WMultivector, order: number): WDifferentialForm;
    pullBack(map: Function, ga: WAlgebra): WDifferentialForm;
    times(factor: number): WDifferentialForm;
    wedge(other: WDifferentialForm): WDifferentialForm;
    readonly degree: number;
}

/**
 * One update and one prediction of a system that does not change, as a symplectic matrix.
 */
export class WFilterStep {
    free(): void;
    [Symbol.dispose](): void;
    /**
     * The blade of the covariance after some steps.
     */
    apply(blade: WSubspace, count: number): WSubspace;
    constructor(f: Float64Array | number[], n: number, noise: WNoise, h: Float64Array | number[], m: number, measurement_noise: WNoise);
    steadyState(): WSteadyState;
}

/**
 * The place where a filter leaves what `fitNoise` needs.
 */
export class WFitReport {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
}

/**
 * A state with a covariance.
 */
export class WGaussian {
    free(): void;
    [Symbol.dispose](): void;
    covariance(): WCovariance;
    mapQuadrature(to: WStates, f: Function, noise: WNoise, order: number): WGaussian;
    mapUnscented(to: WStates, f: Function, noise: WNoise): WGaussian;
    /**
     * The image under a function of tangents.
     */
    map(to: WStates, f: Function, noise: WNoise): WGaussian;
    mean(): WState;
    constructor(states: WStates, mean: WState, covariance: WNoise);
    normalizedErrorSquared(x: WState): number;
    sample(seed: number, count: number): WState[];
    states(): WStates;
}

/**
 * The encoders and decoders of PGA and CGA for objects with rates.
 */
export class WGeometryCalculus {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    static cga(space: WCga, count: number): WGeometryCalculus;
    /**
     * The position of a point.
     */
    decodePoint(p: WSubspaceTangent): WVectorTangent;
    /**
     * A versor of the rotations of the Euclidean space as a versor of the model.
     */
    euclideanRotation(r: WSimilitudeTangent): WSimilitudeTangent;
    /**
     * The distance of a point from a flat of a conformal space.
     */
    flatDistanceToPoint(flat: WSubspaceTangent, point: WVectorTangent): WScalarJet;
    /**
     * The hyper-sphere as the dual vector `P(c) − r² ∞ / 2`.
     */
    ipnsHyperSphere(center: WVectorTangent, squared_radius: WScalarJet): WSubspaceTangent;
    static pga(space: WPga, count: number): WGeometryCalculus;
    point(x: WVectorTangent): WSubspaceTangent;
    rotationAroundAxis3D(point: WVectorTangent, axis: WVectorTangent, angle: WScalarJet): WSimilitudeTangent;
    rotationAroundPoint2D(point: WVectorTangent, angle: WScalarJet): WSimilitudeTangent;
    /**
     * The center of a round blade.
     */
    roundCenter(round: WSubspaceTangent): WVectorTangent;
    roundSquaredRadius(round: WSubspaceTangent): WScalarJet;
    /**
     * The dilation about a point.
     */
    scaling(center: WVectorTangent, factor: WScalarJet): WSimilitudeTangent;
    /**
     * The center of a dual sphere. Its squared radius is the result of `sphereSquaredRadius`.
     */
    sphereCenter(sphere: WSubspaceTangent): WVectorTangent;
    sphereSquaredRadius(sphere: WSubspaceTangent): WScalarJet;
    translation(a: WVectorTangent): WSimilitudeTangent;
}

/**
 * The circles and lines that a real multichannel periodic signal is the sum of.
 */
export class WHarmonicSpectrum {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    static analyze(x: Float64Array | number[], period: number, n: number, adaptive: boolean): WHarmonicSpectrum;
    /**
     * `[harmonic, piece or −1, size, sense or 0 for a line]` of component `i`.
     */
    component(i: number): Float64Array;
    count(): number;
    energy(): number;
    phasor(i: number): WComplexArray;
    reconstruct(): Float64Array;
}

/**
 * The filter for a body with an inertial sensor: attitude, velocity, position, and the biases of the sensor.
 */
export class WInertialFilter {
    free(): void;
    [Symbol.dispose](): void;
    addLandmark(seen: Float64Array | number[], noise: WNoise): number;
    biases(): Float64Array;
    covariance(): WCovariance;
    /**
     * The landmarks, packed.
     */
    landmarks(): Float64Array;
    /**
     * `covariance` belongs to the nine coordinates of attitude, velocity and position with components along the axes of the body.
     */
    constructor(rotation: Float64Array | number[], velocity: Float64Array | number[], position: Float64Array | number[], covariance: WNoise, biases: Float64Array | number[], bias_covariance: WNoise, gravity: Float64Array | number[], mode: string, outliers: Float64Array | number[] | null | undefined, history: boolean, coning: boolean);
    position(): Float64Array;
    /**
     * A step with the measured angular velocity and acceleration.
     */
    predict(angular_velocity: Float64Array | number[], acceleration: Float64Array | number[], time: number, noise: WNoise, bias_noise: WNoise): void;
    /**
     * The attitude by rows.
     */
    rotation(): Float64Array;
    tell(report: WFitReport): void;
    /**
     * Known directions of the world as the body sees them, packed.
     */
    updateDirections(directions: Float64Array | number[], measured: Float64Array | number[], noise: WNoise): WUpdateResult;
    updateLandmarks(indices: Uint32Array | number[], measured: Float64Array | number[], noise: WNoise): WUpdateResult;
    updatePoints(points: Float64Array | number[], measured: Float64Array | number[], noise: WNoise): WUpdateResult;
    updatePosition(value: Float64Array | number[], noise: WNoise, offset: Float64Array | number[]): WUpdateResult;
    updateVelocity(value: Float64Array | number[], noise: WNoise, seen_from: string): WUpdateResult;
    /**
     * The velocity (1) or the position (2) with its covariance in the world.
     */
    vector(index: number): WVectorEstimate;
    velocity(): Float64Array;
    readonly logLikelihood: number;
}

/**
 * An integral with an estimate of its error.
 */
export class WIntegralEstimate {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    /**
     * A number or a `WMultivector`.
     */
    value(): any;
    readonly converged: boolean;
    readonly error: number;
    readonly evaluations: number;
}

/**
 * A sum of oriented curves, surfaces or solids.
 */
export class WIntegrationDomain {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    add(other: WIntegrationDomain): WIntegrationDomain;
    boundary(): WIntegrationDomain | undefined;
    cone(apex: WMultivector): WIntegrationDomain;
    directedMeasure(orders: Uint32Array | number[]): WMultivector;
    /**
     * The function gets an array of `WScalarJet` and returns a `WMultivectorJet`. `bounds` has two numbers for each coordinate.
     */
    static fromParametrization(f: Function, bounds: Float64Array | number[], periodic: Uint8Array | number[], is_simplex: boolean): WIntegrationDomain;
    integrateAdaptive(f: Function, relative: number, absolute: number, orders: Uint32Array | number[], limit: number): WIntegralEstimate;
    integrateDirectedAdaptive(f: Function, relative: number, absolute: number, orders: Uint32Array | number[], limit: number): WIntegralEstimate;
    /**
     * The function gets an array of the position and the directed measure.
     */
    integrateDirected(f: Function, orders: Uint32Array | number[]): any;
    /**
     * The function gets a position and returns a number or a `WMultivector`.
     */
    integrate(f: Function, orders: Uint32Array | number[]): any;
    measure(orders: Uint32Array | number[]): number;
    /**
     * One point in each row of `points`, and `size` numbers of points for each element.
     */
    static mesh(ga: WAlgebra, points: Float64Array | number[], columns: number, simplices: Uint32Array | number[], size: number): WIntegrationDomain;
    moments(density: Function | null | undefined, signed: boolean, orders: Uint32Array | number[]): WMoments;
    /**
     * The parallelepiped with a corner and edges. The first row of the coordinates is the corner.
     */
    static parallelepiped(ga: WAlgebra, coordinates: Float64Array | number[]): WIntegrationDomain;
    reversed(): WIntegrationDomain;
    readonly count: number;
    readonly dimension: number;
}

/**
 * The Kalman filter for vectors, versors, subspaces and combinations of them.
 */
export class WKalmanFilter {
    free(): void;
    [Symbol.dispose](): void;
    estimate(): WGaussian;
    constructor(start: WGaussian, mode: string, outliers: Float64Array | number[] | null | undefined, history: boolean);
    predictUnscented(f: Function, noise: WNoise): void;
    /**
     * A step with a known derivative: the function gets a `WState` and returns a `WPrediction`.
     */
    predictWith(f: Function): void;
    predict(f: Function, noise: WNoise): void;
    smooth(): WGaussian[];
    tell(report: WFitReport): void;
    /**
     * Measured numbers. NaN means that a number is missing.
     */
    updateNumbers(f: Function, value: Float64Array | number[], noise: WNoise, side: string | null | undefined, mode: string, outliers?: Float64Array | number[] | null): WUpdateResult;
    /**
     * A measured versor, subspace or combination.
     */
    updateState(f: Function, value: WGaussian, side: string | null | undefined, mode: string, outliers?: Float64Array | number[] | null): WUpdateResult;
    readonly logLikelihood: number;
}

export class WLinearKalmanFilter {
    free(): void;
    [Symbol.dispose](): void;
    copy(): WLinearKalmanFilter;
    covariance(): WCovariance;
    mean(): Float64Array;
    constructor(mean: Float64Array | number[], covariance: WNoise, history: boolean);
    predict(f: Float64Array | number[], noise: WNoise, offset?: Float64Array | number[] | null): void;
    smooth(): WVectorEstimate[];
    tell(report: WFitReport): void;
    update(measured: Float64Array | number[], h: Float64Array | number[], noise: WNoise, outliers?: Float64Array | number[] | null): WUpdateResult;
    readonly logLikelihood: number;
}

/**
 * The tangent space and the curvature of a surface at one point.
 */
export class WManifoldPoint {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    curvatureBivector(a: WMultivector, b: WMultivector): WMultivector;
    /**
     * The point of a surface given by equations `f(x) = 0`. The function returns an array of `WScalarJet`.
     */
    static fromEquations(f: Function, x: WMultivector, n?: number | null): WManifoldPoint;
    /**
     * The point of a surface with coordinates. The function gets an array of `WScalarJet` and returns a `WMultivectorJet`.
     */
    static fromParametrization(f: Function, u: Float64Array | number[], n?: number | null): WManifoldPoint;
    gramMatrix(): Float64Array;
    laplacian(f: Function): WMultivector;
    meanCurvature(): number;
    normal(): WMultivector;
    position(): WMultivector;
    principalCurvatures(): Float64Array;
    scalarCurvature(): number;
    shapeOperator(a: WMultivector): WMultivector;
    tangentBlade(): WMultivector;
    /**
     * The part of the derivative of a field along the surface that is in the surface: `full`, `inner` or `outer`.
     */
    vectorDerivative(f: Function, part: string, covariant: boolean): WMultivector;
}

/**
 * The options of a fit of maps.
 */
export class WMapFitOptions {
    free(): void;
    [Symbol.dispose](): void;
    /**
     * The linear map between two spaces that fits some vectors.
     */
    fitLinear(input: WSpace, output: WSpace, source: Float64Array | number[], target: Float64Array | number[], weights?: Float64Array | number[] | null): WMapFitResult;
    /**
     * An affine map, a homography or a camera from points and from lines with two points each.
     */
    fitProjective(input: WPga, output: WPga, is_affine: boolean, source: Float64Array | number[], target: Float64Array | number[], starts: Float64Array | number[], ends: Float64Array | number[], target_starts: Float64Array | number[], target_ends: Float64Array | number[], weights?: Float64Array | number[] | null, line_weights?: Float64Array | number[] | null): WMapFitResult;
    /**
     * The loss is `[1, threshold]` for Huber's loss, where 0 is the default, or `[2, degrees of freedom]` for Student's t distribution.
     */
    constructor(loss: Float64Array | number[] | null | undefined, standard_deviation: number | null | undefined, start_count: number, max_iterations: number, tolerance: number);
}

/**
 * A fitted map with its uncertainty.
 */
export class WMapFitResult {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    covariance(): Float64Array;
    lineResiduals(): Float64Array;
    linearMap(): WSpaceOutermorphism | undefined;
    pointCovariance(point: Float64Array | number[]): Float64Array;
    projectiveMap(): WProjectiveMap | undefined;
    residuals(): Float64Array;
    /**
     * The image of a blade with its covariance.
     */
    subspaceCovariance(subspace: WSubspace, covariance: WNoise): WGaussian;
    weights(): Float64Array;
    readonly error: number;
    readonly isConverged: boolean;
    readonly iterations: number;
    readonly standardDeviation: number;
}

/**
 * The parts of a map.
 */
export class WMapPolarDecomposition {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    isometry(): WSpaceOutermorphism;
    outputStretch(): WSpaceOutermorphism;
    stretch(): WSpaceOutermorphism;
}

/**
 * An ordered product of plane rotations and directional scalings of ℝⁿ; the first map is applied first.
 */
export class WMapSequence {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    count(): number;
    dimension(): number;
    /**
     * `kind` is `rotations`, `orthogonal`, `reflections` or `scalings`.
     */
    static factor(kind: string, matrix: Float64Array | number[], n: number, tolerance?: number | null): WMapSequence;
    inverse(): WMapSequence;
    /**
     * Map `i`: `[0, angle, u_1..u_n, v_1..v_n]` for a rotation, `[1, factor, d_1..d_n]` for a scaling.
     */
    item(i: number): Float64Array;
    reduced(): WMapSequence;
    toMatrix(): Float64Array;
    toReflections(): WMapSequence;
}

/**
 * The modes of a group: the blocks of all operators that commute with it.
 */
export class WModeDecomposition {
    free(): void;
    [Symbol.dispose](): void;
    /**
     * The complex blocks of an operator.
     */
    blocks(a: Float64Array | number[]): WComplexArray[];
    /**
     * The relative size of the part of an operator that does not commute with the group.
     */
    defect(a: Float64Array | number[]): number;
    constructor(group: WSymmetryGroup);
    /**
     * The projection on the subspace of a mode.
     */
    projector(i: number): Float64Array;
    /**
     * `[multiplicity, dimension of the irreducible part, size of the block, repetitions]` for each mode.
     */
    sizes(): Uint32Array;
    /**
     * `real`, `complex` or `quaternionic` for each mode.
     */
    types(): string[];
    /**
     * The dimension of the class of the commuting operators.
     */
    readonly classDimension: number;
    readonly count: number;
}

/**
 * The mass, the centroid and the second moments of a domain.
 */
export class WMoments {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    centroid(): WMultivector;
    inertia(space: WSpace, point?: WMultivector | null): WBilinearForm;
    /**
     * The matrix about a point, by default the centroid.
     */
    secondMoment(point?: WMultivector | null): Float64Array;
    readonly mass: number;
}

/**
 * An estimated versor with its covariance.
 */
export class WMotorEstimate {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    covariance(): WCovariance;
    mean(): WSimilitude;
}

/**
 * The Kalman filter for a pose.
 */
export class WMotorFilter {
    free(): void;
    [Symbol.dispose](): void;
    estimate(): WMotorEstimate;
    constructor(states: WMotorStates, mean: WSimilitude, covariance: WNoise, mode: string, outliers: Float64Array | number[] | null | undefined, history: boolean);
    normalizedErrorSquared(x: WSimilitude): number;
    /**
     * A measured motion with its covariance.
     */
    predictMotion(motion: WSimilitude, covariance: WNoise, frame: string): void;
    /**
     * A motion with a constant velocity. `frame` is `body` or `world`.
     */
    predictVelocity(velocity: Float64Array | number[], time: number, noise: WNoise, frame: string): void;
    sample(seed: number, count: number): WSimilitude[];
    smooth(): WMotorEstimate[];
    tell(report: WFitReport): void;
    /**
     * Known lines, and two points of the image of each line in a camera.
     */
    updateCameraLines(camera: WProjectiveMap, points: Float64Array | number[], directions: Float64Array | number[], starts: Float64Array | number[], ends: Float64Array | number[], noise: WNoise, seen_from: string): WUpdateResult;
    /**
     * Known points and their images in a camera.
     */
    updateCameraPoints(camera: WProjectiveMap, points: Float64Array | number[], measured: Float64Array | number[], noise: WNoise, seen_from: string): WUpdateResult;
    updateDirections(directions: Float64Array | number[], measured: Float64Array | number[], noise: WNoise, seen_from: string): WUpdateResult;
    /**
     * A measurement given by a function of the versor with its rates, which returns numbers.
     */
    updateNumbers(f: Function, value: Float64Array | number[], noise: WNoise): WUpdateResult;
    /**
     * Known planes and their measured normals and distances.
     */
    updatePlanes(normals: Float64Array | number[], distances: Float64Array | number[], measured_normals: Float64Array | number[], measured_distances: Float64Array | number[], noise: WNoise, seen_from: string): WUpdateResult;
    /**
     * Measured points that lie on known planes.
     */
    updatePointsOnPlanes(points: Float64Array | number[], normals: Float64Array | number[], distances: Float64Array | number[], noise: WNoise, points_of: string): WUpdateResult;
    /**
     * Known points and their measured positions, packed. `seen_from` says where the sensor is.
     */
    updatePoints(points: Float64Array | number[], measured: Float64Array | number[], noise: WNoise, seen_from: string): WUpdateResult;
    readonly logLikelihood: number;
}

/**
 * The motions of a group as versors of PGA or CGA.
 */
export class WMotorStates {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    static cga(space: WCga, group: string, world: boolean): WMotorStates;
    changeVersor(change: Float64Array | number[]): WSimilitude;
    /**
     * The coordinates of a velocity `a + Ω x + λ x`. The matrix Ω is skew.
     */
    change(linear: Float64Array | number[], angular: Float64Array | number[], scale: number): Float64Array;
    /**
     * Independent errors with one deviation for lengths, angles and relative lengths.
     */
    covariance(linear: number, angular: number, scale: number): WCovariance;
    /**
     * The entries of R by rows, then t, then s.
     */
    decode(versor: WSimilitude): Float64Array;
    difference(x: WSimilitude, y: WSimilitude): Float64Array;
    /**
     * The versor of `x ↦ s R x + t`.
     */
    encode(rotation: Float64Array | number[], translation: Float64Array | number[], scale: number): WSimilitude;
    moveBy(x: WSimilitude, change: Float64Array | number[]): WSimilitude;
    /**
     * `group` is `translation`, `rotation`, `rigid`, or `similarity` for a conformal space. `world` puts the error on the side of the world.
     */
    static pga(space: WPga, group: string, world: boolean): WMotorStates;
    /**
     * The symmetries of a pose measured with markers, given as packed points.
     */
    poseSymmetry(markers: Float64Array | number[]): WPoseSymmetry;
    /**
     * The same versors for a filter with other states or with a function of its own.
     */
    toStates(): WStates;
    readonly dimension: number;
    /**
     * The dimension of the Euclidean space.
     */
    readonly n: number;
}

/**
 * Sparse multivector of a geometric algebra (at most 128 basis vectors).
 */
export class WMultivector {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    add(o: WMultivector): WMultivector;
    algebra(): WAlgebra;
    antiCommutator(o: WMultivector): WMultivector;
    cliffordConjugate(): WMultivector;
    coefficients(): Float64Array;
    commutator(o: WMultivector): WMultivector;
    copy(): WMultivector;
    cos(): WMultivector;
    cosh(): WMultivector;
    dropSmallTerms(tolerance: number): WMultivector;
    dual(n?: number | null): WMultivector;
    enorm(): number;
    enormalized(): WMultivector;
    evenPart(): WMultivector;
    exp(): WMultivector;
    fdp(o: WMultivector): WMultivector;
    static fromBivector(b: WBivector): WMultivector;
    static fromCoefficients(p: number, q: number, r: number, coefficients: Float64Array | number[]): WMultivector;
    static fromSimilitude(s: WSimilitude): WMultivector;
    static fromSubspace(s: WSubspace): WMultivector;
    gp(o: WMultivector): WMultivector;
    gradeInvolution(): WMultivector;
    grade(k: number): WMultivector;
    grades(tolerance: number): Uint32Array;
    hip(o: WMultivector): WMultivector;
    /**
     * Orthogonal invariant planes of a Euclidean bivector: flat `[weight, u_1..u_n, v_1..v_n, ...]`.
     */
    invariantPlanes(): Float64Array;
    inverse(): WMultivector;
    isBlade(tolerance: number): boolean;
    isClose(o: WMultivector, rtol: number, atol: number): boolean;
    isVersor(tolerance: number): boolean;
    lc(o: WMultivector): WMultivector;
    normSquared(): number;
    normalized(): WMultivector;
    oddPart(): WMultivector;
    op(o: WMultivector): WMultivector;
    /**
     * Product by name: gp, op, lcp, rcp, sp, fdp or hip, optionally with the Euclidean metric.
     */
    product(kind: string, o: WMultivector, euclidean: boolean): WMultivector;
    rc(o: WMultivector): WMultivector;
    reverse(): WMultivector;
    scalarPart(): number;
    scalarProduct(o: WMultivector): number;
    sin(): WMultivector;
    sinh(): WMultivector;
    subtract(o: WMultivector): WMultivector;
    /**
     * Flat `[k, i_1..i_k, c, ...]` groups of the stored terms.
     */
    terms(): Float64Array;
    times(s: number): WMultivector;
    toArray(n?: number | null): Float64Array;
    toBivector(space: WSpace): WBivector;
    toLatex(): string;
    toSimilitude(space: WSpace, scaling_factor: number): WSimilitude;
    toSkewMatrix(n?: number | null): Float64Array;
    toString(): string;
    toSubspace(space: WSpace): WSubspace;
    undual(n?: number | null): WMultivector;
    vectorPart(n?: number | null): Float64Array;
    static vector(p: number, q: number, r: number, coordinates: Float64Array | number[]): WMultivector;
    versorInverse(): WMultivector;
}

/**
 * A multivector with its derivatives.
 */
export class WMultivectorJet {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    add(o: WMultivectorJet): WMultivectorJet;
    antiCommutator(o: WMultivectorJet): WMultivectorJet;
    cliffordConjugate(): WMultivectorJet;
    commutator(o: WMultivectorJet): WMultivectorJet;
    constantLike(value: WMultivector): WMultivectorJet;
    copy(): WMultivectorJet;
    cos(): WMultivectorJet;
    cosh(): WMultivectorJet;
    derivative(k: number): WMultivector;
    dual(): WMultivectorJet;
    exp(): WMultivectorJet;
    fdp(o: WMultivectorJet): WMultivectorJet;
    /**
     * A number as a multivector of the algebra of `like`.
     */
    static fromScalar(like: WMultivectorJet, x: WScalarJet): WMultivectorJet;
    /**
     * The coefficient of a basis blade, given by its indices from 0.
     */
    get(indices: Uint32Array | number[]): WScalarJet;
    gp(o: WMultivectorJet): WMultivectorJet;
    gradeInvolution(): WMultivectorJet;
    grade(k: number): WMultivectorJet;
    hip(o: WMultivectorJet): WMultivectorJet;
    inverse(): WMultivectorJet;
    lc(o: WMultivectorJet): WMultivectorJet;
    normSquared(): WScalarJet;
    norm(): WScalarJet;
    normalized(): WMultivectorJet;
    op(o: WMultivectorJet): WMultivectorJet;
    pow(n: number): WMultivectorJet;
    rc(o: WMultivectorJet): WMultivectorJet;
    reverse(): WMultivectorJet;
    scalarLike(value: number): WMultivectorJet;
    /**
     * The multivector `x M`.
     */
    static scaled(x: WScalarJet, m: WMultivector): WMultivectorJet;
    sin(): WMultivectorJet;
    sinh(): WMultivectorJet;
    sp(o: WMultivectorJet): WScalarJet;
    subtract(o: WMultivectorJet): WMultivectorJet;
    timesJet(s: WScalarJet): WMultivectorJet;
    times(s: number): WMultivectorJet;
    undual(): WMultivectorJet;
    value(): WMultivector;
    /**
     * `value + direction t` up to an order in t.
     */
    static variable(value: WMultivector, direction: WMultivector, order: number): WMultivectorJet;
    versorInverse(): WMultivectorJet;
}

/**
 * An argument that is a covariance.
 */
export class WNoise {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    static any(p: WCovariance): WNoise;
    /**
     * The noise that a filter estimates.
     */
    static estimate(e: WNoiseEstimate): WNoise;
    /**
     * The noise `G w` for an estimated noise w.
     */
    static mapped(e: WNoiseEstimate, matrix: Float64Array | number[], rows: number): WNoise;
    static same(variance: number): WNoise;
    /**
     * The covariance for n numbers.
     */
    sized(n: number): WCovariance;
    static variances(variances: Float64Array | number[]): WNoise;
}

/**
 * A noise covariance that a filter estimates.
 */
export class WNoiseEstimate {
    free(): void;
    [Symbol.dispose](): void;
    matrix(): Float64Array;
    /**
     * `structure` is `full`, `diagonal` or `scale`. A group replaces it.
     */
    constructor(dimension: number, start: WNoise, structure: string, group: WSymmetryGroup | null | undefined, confidence: number, memory?: number | null);
    /**
     * Another handle of the same estimate.
     */
    same(): WNoiseEstimate;
    setFixed(is_fixed: boolean): void;
    varianceDeviations(): Float64Array;
    readonly dimension: number;
    readonly isFixed: boolean;
}

/**
 * A subspace, a flat or a round object that is closest to some points.
 */
export class WObjectFit {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    attitude(): WSubspace;
    center(): Float64Array;
    static flat(points: Float64Array | number[], n: number, dimension: number, weights?: Float64Array | number[] | null): WObjectFit;
    /**
     * A circle has the dimension 2, and a sphere of the space the dimension 3.
     */
    static round(points: Float64Array | number[], n: number, dimension: number, weights?: Float64Array | number[] | null): WObjectFit;
    /**
     * The subspace of a dimension through the origin.
     */
    static subspace(points: Float64Array | number[], n: number, dimension: number): WObjectFit;
    readonly radius: number;
    readonly squaredError: number;
}

/**
 * The generator of a linear flow.
 */
export class WOuterDerivation {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    add(other: WOuterDerivation): WOuterDerivation;
    commutator(other: WOuterDerivation): WOuterDerivation;
    compoundMatrix(grade: number): Float64Array;
    copy(): WOuterDerivation;
    exp(time: number): WSpaceOutermorphism;
    static fromBivector(bivector: WBivector): WOuterDerivation;
    static fromMatrix(space: WSpace, matrix: Float64Array | number[]): WOuterDerivation;
    generatesIsometries(): boolean;
    static magnusExpOfSamples(times: Float64Array | number[], samples: WOuterDerivation[]): WSpaceOutermorphism;
    /**
     * The flow of a derivation that depends on the time. This call takes over the derivations that the function returns.
     */
    static magnusExp(rate: Function, start: number, end: number, steps: number): WSpaceOutermorphism;
    mapBivector(x: WBivector): WBivector;
    mapMultivector(x: WMultivector): WMultivector;
    matrix(): Float64Array;
    rateOf(x: WSubspace): WSubspaceTangent;
    skewBivector(): WBivector;
    space(): WSpace;
    symmetricPart(): WOuterDerivation;
    times(factor: number): WOuterDerivation;
    toOutermorphism(): WSpaceOutermorphism;
    trace(): number;
}

/**
 * The extension of a linear map of vectors to the whole algebra.
 */
export class WOutermorphism {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    apply(x: WMultivector): WMultivector;
    compoundMatrix(grade: number, n?: number | null): Float64Array;
    static create(algebra: WAlgebra, matrix: Float64Array | number[], n: number): WOutermorphism;
    determinant(n?: number | null): number;
    toMatrix(n?: number | null): Float64Array;
    transpose(): WOutermorphism;
}

/**
 * The principal directions and stretches of a map.
 */
export class WOutermorphismSvd {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    inputSubspace(grade: number): WSubspace;
    inputVectors(): Float64Array;
    largestGain(grade: number): number;
    outputSubspace(grade: number): WSubspace;
    outputVectors(): Float64Array;
    singularValues(): Float64Array;
    smallestGain(grade: number): number;
    readonly rank: number;
}

/**
 * Projective geometric algebra over R^n (Galilean space of dimension n + 1).
 */
export class WPga {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    static create(n: number): WPga;
    galileanSpace(): WSpace;
    hyperPlaneReflection(normal: Float64Array | number[], distance: number): WSimilitude;
    hyperPlane(normal: Float64Array | number[], distance: number, weight: number): WSubspace;
    line(p: Float64Array | number[], direction: Float64Array | number[], weight: number): WSubspace;
    pointReflection(p: Float64Array | number[]): WSimilitude;
    point(p: Float64Array | number[], weight: number): WSubspace;
    reflection(flat: WSubspace): WSimilitude;
    rotationAroundAxis3d(point: Float64Array | number[], axis: Float64Array | number[], angle: number): WSimilitude;
    translation(t: Float64Array | number[]): WSimilitude;
}

/**
 * Invariant planes (`P·2·n`) and rates of a bivector.
 */
export class WPlanes {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    planes(): Float64Array;
    rates(): Float64Array;
}

/**
 * Polar data of a batch of vectors (see `nuga::signals::PolarDecomposition`).
 */
export class WPolarDecomposition {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    /**
     * 1 where the sample contributes, 0 where it does not (zero, or skipped antipodal).
     */
    activeMask(antipodal: string, fallback?: Float64Array | number[] | null): Uint8Array;
    angles(): Float64Array;
    cosines(): Float64Array;
    magnitudes(): Float64Array;
    planeVectors(): Float64Array;
    /**
     * Reflection normals `[m, e]` per sample (`T·2·n`, NuGA column order: `e` is applied first).
     */
    reflectionNormals(antipodal: string, fallback?: Float64Array | number[] | null): Float64Array;
    rotationMatrices(antipodal: string, fallback?: Float64Array | number[] | null): Float64Array;
    /**
     * `|x_k| R_{x_k}(v_k)` for every sample (`v`: `T·n` values, or one `n`-vector for all).
     */
    scaleRotate(v: Float64Array | number[], antipodal: string, fallback?: Float64Array | number[] | null): Float64Array;
    similarityMatrices(antipodal: string, fallback?: Float64Array | number[] | null): Float64Array;
    /**
     * The polar similitudes as NuGA similitudes of the Euclidean `space` (`null` where undefined).
     */
    similitudes(space: WSpace, antipodal: string, fallback?: Float64Array | number[] | null): Array<any>;
    sines(): Float64Array;
    /**
     * Status codes (0 regular, 1 zero, 2 aligned with e, 3 antipodal).
     */
    status(): Int8Array;
    readonly count: number;
    readonly dimensions: number;
    readonly reference: number;
}

/**
 * The two circular components of a complex amplitude, and the ellipse they draw.
 */
export class WPolarization {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    /**
     * Without `p` and `q` the plane is span{Re z, Im z}.
     */
    static create(re: Float64Array | number[], im: Float64Array | number[], p?: Float64Array | number[] | null, q?: Float64Array | number[] | null): WPolarization;
    energy(): number;
    isLinear(): boolean;
    outOfPlaneResidual(): number;
    /**
     * The phasor of the e₊ (`plus`) or e₋ component.
     */
    phasor(plus: boolean): WComplexArray;
    /**
     * Radii of the e₊ and e₋ circles.
     */
    radii(): Float64Array;
    semiMajor(): number;
    semiMinor(): number;
}

/**
 * The estimate of the components of a polyphase signal.
 */
export class WPolyphaseEstimate {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    amplitudeDeviations(): Float64Array;
    amplitudes(): Float64Array;
    /**
     * The path of the phases at one frequency as an uncertain ellipse.
     */
    ellipse(harmonic: number, tone: number): WUncertainEllipse;
    frequencies(): Float64Array;
    frequencyDeviations(): Float64Array;
    /**
     * The phasors of the phases at one frequency.
     */
    phasePhasors(harmonic: number, tone: number): WComplexArray;
    phaseValues(): Float64Array;
    phasors(): WComplexArray;
    synchronousPhasors(): WComplexArray;
    readonly time: number;
}

/**
 * The filter for the sequences, harmonics and frequencies of a polyphase signal.
 */
export class WPolyphaseTracker {
    free(): void;
    [Symbol.dispose](): void;
    estimate(): WPolyphaseEstimate;
    /**
     * `components` has the sequence, the harmonic and the tone of each component, packed.
     */
    constructor(rate: number, frequencies: Float64Array | number[], phases: number, noise: WNoise, components: Float64Array | number[], amplitude_noise: Float64Array | number[], frequency_deviation: Float64Array | number[] | null | undefined, frequency_noise: Float64Array | number[] | null | undefined, phasor_noise: WNoise | null | undefined, outliers: Float64Array | number[] | null | undefined, history: boolean);
    smooth(): WPolyphaseEstimate[];
    tell(report: WFitReport): void;
    /**
     * The estimates after each of T packed samples.
     */
    track(samples: Float64Array | number[], phases: number, gate?: number | null): WPolyphaseEstimate[];
    /**
     * One sample of all phases. NaN means that a phase is missing.
     */
    update(sample: Float64Array | number[], gate?: number | null): WUpdateResult;
    readonly logLikelihood: number;
    readonly usesModes: boolean;
}

export class WPoseSymmetry {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    defect(p: WNoise): number;
    /**
     * 1 for the entries of a covariance at the centre that can be different from zero.
     */
    pattern(): Uint8Array;
    readonly modeCount: number;
    /**
     * The number of rotations and reflections that keep the markers.
     */
    readonly order: number;
}

/**
 * The next state, its derivative and the noise, as a function for `predictWith` returns them.
 */
export class WPrediction {
    free(): void;
    [Symbol.dispose](): void;
    constructor(state: WState, matrix: Float64Array | number[], noise: WNoise);
}

/**
 * The values and axes of a symmetric form.
 */
export class WPrincipalAxes {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    /**
     * The subspace of the axes `start, …, end - 1`.
     */
    subspace(start: number, end: number): WSubspace;
    values(): Float64Array;
    vectors(): Float64Array;
    withValues(values: Float64Array | number[]): WBilinearForm;
}

/**
 * An affine map, a homography or a camera.
 */
export class WProjectiveMap {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    static affine(space: WPga, linear: Float64Array | number[] | null | undefined, translation: Float64Array | number[] | null | undefined, output: WPga): WProjectiveMap;
    /**
     * The calibration, the rotation and the translation, one after the other.
     */
    cameraParameters(): Float64Array;
    static camera(space: WPga, calibration: Float64Array | number[], rotation?: Float64Array | number[] | null, translation?: Float64Array | number[] | null): WProjectiveMap;
    center(): Float64Array;
    compose(first: WProjectiveMap): WProjectiveMap;
    depths(points: Float64Array | number[]): Float64Array;
    static homography(space: WPga, matrix: Float64Array | number[], output: WPga): WProjectiveMap;
    inputSpace(): WPga;
    interpolate(other: WProjectiveMap, t: number): WProjectiveMap;
    inverse(): WProjectiveMap;
    linearPart(): WSpaceOutermorphism;
    mapDualFlat(flat: WSubspace): WSubspace;
    mapFlatTangent(flat: WSubspaceTangent): WSubspaceTangent;
    mapFlat(flat: WSubspace): WSubspace;
    mapPoints(points: Float64Array | number[]): Float64Array;
    matrix(): Float64Array;
    static ofMotor(space: WPga, motor: WSimilitude): WProjectiveMap;
    outermorphism(): WSpaceOutermorphism;
    outputSpace(): WPga;
    pullBackDualFlat(flat: WSubspace): WSubspace;
    pullBackFlat(flat: WSubspace): WSubspace;
    tryToMotor(): WSimilitude | undefined;
    readonly cols: number;
    readonly isAffine: boolean;
    readonly rows: number;
}

/**
 * The filter for a model that is constant in a rotating frame.
 */
export class WRotatingFrameFilter {
    free(): void;
    [Symbol.dispose](): void;
    estimate(): WVectorEstimate;
    frameEstimate(): WVectorEstimate;
    constructor(mean: Float64Array | number[], covariance: WNoise, step: WFilterStep, rotation: Float64Array | number[], measurement_rotation: Float64Array | number[], steady: boolean);
    predict(offset?: Float64Array | number[] | null): void;
    smooth(): WVectorEstimate[];
    steadyState(): WSteadyState;
    update(measured: Float64Array | number[], outliers?: Float64Array | number[] | null): WUpdateResult;
}

/**
 * A linear time-periodic operator w = A∗z + e^{j2ω₀t} B∗conj(z) given by gains on the d and q axes.
 */
export class WRotatingFrameOperator {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    /**
     * `z` is T×c complex samples.
     */
    apply(re: Float64Array | number[], im: Float64Array | number[], columns: number): WComplexArray;
    static fromDqGains(period: number, base_bin: number, d_gain: number, q_gain: number): WRotatingFrameOperator;
    /**
     * From the multipliers A(ν), B(ν) in the rotating frame.
     */
    static fromMultipliers(base_bin: number, a_re: Float64Array | number[], a_im: Float64Array | number[], b_re: Float64Array | number[], b_im: Float64Array | number[]): WRotatingFrameOperator;
    mirrorBin(bin: number): number;
    pairRho(bin: number): number;
    passivityMargin(): number;
}

/**
 * The filter for a circle, a sphere or another round object.
 */
export class WRoundFilter {
    free(): void;
    [Symbol.dispose](): void;
    center(): Float64Array;
    covariance(): WCovariance;
    direction(): WSubspace | undefined;
    /**
     * `direction` is the plane of a circle. It is missing for a sphere of the full dimension.
     */
    constructor(space: WCga, dimension: number, center: Float64Array | number[], direction: WSubspace | null | undefined, radius: number, covariance: WNoise, mode: string, outliers: Float64Array | number[] | null | undefined, history: boolean);
    /**
     * The object moves with an uncertain motion of a [`WMotorStates`].
     */
    predictMotion(states: WMotorStates, motion: WSimilitude, covariance: WNoise): void;
    radius(): number;
    tell(report: WFitReport): void;
    /**
     * Measured points of the object, packed.
     */
    updatePoints(points: Float64Array | number[], variance: WNoise): WUpdateResult;
}

/**
 * A number with its derivatives.
 */
export class WScalarJet {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    abs(): WScalarJet;
    acos(): WScalarJet;
    acosh(): WScalarJet;
    addNumber(s: number): WScalarJet;
    add(o: WScalarJet): WScalarJet;
    asin(): WScalarJet;
    asinh(): WScalarJet;
    atan2(x: WScalarJet): WScalarJet;
    atan(): WScalarJet;
    atanh(): WScalarJet;
    coefficients(): Float64Array;
    constantLike(value: number): WScalarJet;
    copy(): WScalarJet;
    cos(): WScalarJet;
    cosh(): WScalarJet;
    derivative(k: number): number;
    divide(o: WScalarJet): WScalarJet;
    exp(): WScalarJet;
    /**
     * A number with its first derivatives along several directions.
     */
    static fromRates(value: number, rates: Float64Array | number[]): WScalarJet;
    log(): WScalarJet;
    pow(p: number): WScalarJet;
    recip(): WScalarJet;
    sin(): WScalarJet;
    sinh(): WScalarJet;
    sqrt(): WScalarJet;
    subtract(o: WScalarJet): WScalarJet;
    tan(): WScalarJet;
    tanh(): WScalarJet;
    timesNumber(s: number): WScalarJet;
    times(o: WScalarJet): WScalarJet;
    /**
     * `value + rate t` up to an order in t.
     */
    static variable(value: number, rate: number, order: number): WScalarJet;
    readonly value: number;
}

export class WSimilitude {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    compose(o: WSimilitude): WSimilitude;
    hasBivectorLogarithm(): boolean;
    inverse(): WSimilitude;
    isInIdentityComponent(): boolean;
    isRotation(): boolean;
    isometryMatrix(): Float64Array;
    logarithmBivector(): WBivector;
    logarithmMatrix(): Float64Array;
    mapBivector(b: WBivector): WBivector;
    mapSubspace(s: WSubspace): WSubspace;
    mapVector(v: Float64Array | number[]): Float64Array;
    /**
     * Same as `mapVectors` but through the n×n similarity matrix (faster for large batches).
     */
    mapVectorsViaMatrix(points: Float64Array | number[]): Float64Array;
    /**
     * Map N points (row-major N×n, e.g. a Three.js position buffer) by successive reflections.
     */
    mapVectors(points: Float64Array | number[]): Float64Array;
    /**
     * Row-major n×k reflection normals.
     */
    normals(): Float64Array;
    primaryRotationAngle(): number;
    similarityMatrix(): Float64Array;
    withScalingFactor(s: number): WSimilitude;
    readonly count: number;
    readonly scalingFactor: number;
    readonly spaceDimensions: number;
}

/**
 * A versor with its rates.
 */
export class WSimilitudeTangent {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    compose(o: WSimilitudeTangent): WSimilitudeTangent;
    static constant(value: WSimilitude, count: number): WSimilitudeTangent;
    copy(): WSimilitudeTangent;
    divide(o: WSimilitudeTangent): WSimilitudeTangent;
    static gradientFrom(value: WSimilitude, derivatives: Float64Array | number[]): Float64Array;
    inverse(): WSimilitudeTangent;
    logarithm(): WBivectorTangent;
    mapBivector(b: WBivectorTangent): WBivectorTangent;
    mapSimilitude(t: WSimilitudeTangent): WSimilitudeTangent;
    mapSubspace(s: WSubspaceTangent): WSubspaceTangent;
    mapVector(v: WVectorTangent): WVectorTangent;
    static rateDimension(value: WSimilitude): number;
    rate(k: number): Float64Array;
    scalingFactor(): WScalarJet;
    value(): WSimilitude;
    /**
     * The rate of a versor in n dimensions has `n (n − 1) / 2 + 1` coordinates: the bivector of the motion and the scale.
     */
    static withRates(value: WSimilitude, rates: Float64Array | number[]): WSimilitudeTangent;
    withScalingFactor(s: WScalarJet): WSimilitudeTangent;
    /**
     * The number of directions.
     */
    readonly count: number;
}

export class WSpace {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    basisSubspace(indices: Uint32Array | number[], weight: number): WSubspace;
    bivectorFromBlade(blade: WSubspace): WBivector;
    bivectorFromIsometryGenerator(l: Float64Array | number[]): WBivector;
    bivectorFromRotorMatrix(r: Float64Array | number[]): WBivector;
    bivector(c: Float64Array | number[]): WBivector;
    static canonicalFromSignature(p: number, q: number, r: number): WSpace;
    static canonicalMinkowski(n: number): WSpace;
    static canonical(eta: Float64Array | number[]): WSpace;
    static euclidean(n: number): WSpace;
    /**
     * Generalized eigenspaces of a linear map: returns `[re, im, subspace, re, im, subspace, ...]`.
     */
    generalizedEigenspaces(a: Float64Array | number[]): Array<any>;
    static grassmann(n: number): WSpace;
    hyperplaneFromNormal(normal: Float64Array | number[], weight: number): WSubspace;
    identitySimilitude(scale: number): WSimilitude;
    innerProduct(u: Float64Array | number[], v: Float64Array | number[]): number;
    isDegenerate(): boolean;
    isEuclidean(): boolean;
    isIsometry(a: Float64Array | number[]): boolean;
    metricMatrix(): Float64Array;
    normSquared(v: Float64Array | number[]): number;
    optimalFrameRotation(a: Float64Array | number[], b: Float64Array | number[], k: number): Float64Array;
    pseudoscalar(w: number): WSubspace;
    randomBivector(seed: bigint, lo: number, hi: number): WBivector;
    randomSimilitude(reflections: number, seed: bigint): WSimilitude;
    randomSubspace(grade: number, seed: bigint): WSubspace;
    /**
     * The reciprocal frame of the k columns of an n×k matrix.
     */
    reciprocalFrame(frame: Float64Array | number[], k: number): Float64Array;
    reflection(mirror: WSubspace): WSimilitude;
    rotation(plane: WSubspace, angle: number): WSimilitude;
    scalar(w: number): WSubspace;
    /**
     * `[p, q, r]` (positive, negative, null directions).
     */
    signature(): Uint32Array;
    /**
     * `[1 or 0, squared scale]`: whether a matrix is a similarity of the metric.
     */
    similarityRatio(a: Float64Array | number[]): Float64Array;
    similitudeFromBlade(blade: WSubspace, scale: number): WSimilitude;
    similitudeFromIsometryMatrix(a: Float64Array | number[], scale: number): WSimilitude;
    similitudeFromSimilarityMatrix(a: Float64Array | number[]): WSimilitude;
    /**
     * Row-major n×k normals.
     */
    similitude(normals: Float64Array | number[], k: number, scale: number): WSimilitude;
    /**
     * Blade from `[indices..., coefficient]` groups: `terms` is flat `[k, i_1..i_k, c, ...]`.
     */
    subspaceFromBladeTerms(terms: Float64Array | number[]): WSubspace;
    /**
     * Row-major n×k basis.
     */
    subspace(basis: Float64Array | number[], k: number, weight: number, assume_orthonormal: boolean): WSubspace;
    static sylvesterFromMetric(metric: Float64Array | number[], n: number): WSpace;
    static sylvesterFromSignature(p: number, q: number, r: number): WSpace;
    vector(v: Float64Array | number[], weight: number): WSubspace;
    static wittFromSignature(p: number, q: number, r: number): WSpace;
    static witt(p: number, q: number): WSpace;
    readonly dimensions: number;
    readonly family: string;
}

/**
 * A linear map between two spaces that also maps blades, bivectors and multivectors.
 */
export class WSpaceOutermorphism {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    adjoint(): WSpaceOutermorphism;
    adjugate(): WSpaceOutermorphism;
    boostAndRotation(observer: Float64Array | number[]): WBoostAndRotation;
    static changeOfCoordinates(input: WSpace, output: WSpace): WSpaceOutermorphism;
    characteristicCoefficients(): Float64Array;
    /**
     * The reduced Clarke transform of n channels to the planes of some pairs, or of all pairs.
     */
    static clarkePlanes(n: number, pairs: Uint32Array | number[]): WSpaceOutermorphism;
    /**
     * The names of the properties, separated by spaces.
     */
    classify(): string;
    compose(first: WSpaceOutermorphism): WSpaceOutermorphism;
    compoundMatrix(grade: number): Float64Array;
    conditionNumberOfGrade(grade: number): number;
    conditionNumber(): number;
    conjugateBy(change: WSpaceOutermorphism): WSpaceOutermorphism;
    static coordinateEmbedding(input: WSpace, output: WSpace, indices: Uint32Array | number[]): WSpaceOutermorphism;
    static coordinateSelection(input: WSpace, output: WSpace, indices: Uint32Array | number[]): WSpaceOutermorphism;
    copy(): WSpaceOutermorphism;
    determinant(): number;
    static directSum(first: WSpaceOutermorphism, second: WSpaceOutermorphism, input?: WSpace | null, output?: WSpace | null): WSpaceOutermorphism;
    distanceToIsometry(): number;
    fractionalPower(exponent: number): WSpaceOutermorphism;
    static fromBivector(bivector: WBivector): WSpaceOutermorphism;
    /**
     * The frames have k packed vectors each.
     */
    static fromFrames(input: WSpace, output: WSpace, input_frame: Float64Array | number[], output_frame: Float64Array | number[]): WSpaceOutermorphism;
    static fromMatrix(input: WSpace, output: WSpace, matrix: Float64Array | number[]): WSpaceOutermorphism;
    static fromSimilitude(similitude: WSimilitude): WSpaceOutermorphism;
    getOrder(max_order: number): number | undefined;
    image(): WSubspace;
    inputSpace(): WSpace;
    interpolate(other: WSpaceOutermorphism, t: number): WSpaceOutermorphism;
    /**
     * `[re, im, subspace, …]`
     */
    invariantEigenspaces(): Array<any>;
    inverseAdjoint(): WSpaceOutermorphism;
    inverseTranspose(): WSpaceOutermorphism;
    inverse(): WSpaceOutermorphism;
    isAutomorphism(): boolean;
    isFiniteOrder(): boolean;
    isIdentity(): boolean;
    isInjective(): boolean;
    isInvertible(): boolean;
    isInvolution(): boolean;
    isIsometry(): boolean;
    isNormal(): boolean;
    isOperator(): boolean;
    isOrientationPreserving(): boolean;
    isOrthogonalProjection(): boolean;
    isProjection(): boolean;
    isRotation(): boolean;
    isScaling(): boolean;
    isSelfAdjoint(): boolean;
    isSimilarity(): boolean;
    isSimilitude(): boolean;
    isSkewAdjoint(): boolean;
    isSurjective(): boolean;
    isZero(): boolean;
    kernel(): WSubspace;
    log(): WOuterDerivation;
    lowRankApproximation(rank: number): WSpaceOutermorphism;
    mapBivectorTangent(x: WBivectorTangent): WBivectorTangent;
    mapBivector(x: WBivector): WBivector;
    mapDualSubspace(x: WSubspace): WSubspace;
    mapHyperplaneNormal(normal: Float64Array | number[]): Float64Array;
    mapMultivector(x: WMultivector): WMultivector;
    mapSubspaceTangent(x: WSubspaceTangent): WSubspaceTangent;
    mapSubspace(x: WSubspace): WSubspace;
    mapVectorTangent(x: WVectorTangent): WVectorTangent;
    mapVectors(points: Float64Array | number[]): Float64Array;
    matrix(): Float64Array;
    /**
     * The mean of some maps, which this call takes over.
     */
    static mean(maps: WSpaceOutermorphism[], weights?: Float64Array | number[] | null): WSpaceOutermorphism;
    nearestSimilitude(): WSimilitude;
    norm(): number;
    /**
     * The reflection in a hyperplane, or the projection on it.
     */
    static ofHyperplane(space: WSpace, normal: Float64Array | number[], is_reflection: boolean): WSpaceOutermorphism;
    /**
     * The projection (1), rejection (2) or reflection (3) of a subspace.
     */
    static ofSubspace(subspace: WSubspace, kind: number): WSpaceOutermorphism;
    outputSpace(): WSpace;
    polar(): WMapPolarDecomposition;
    power(exponent: number): WSpaceOutermorphism;
    pseudoinverse(rank?: number | null): WSpaceOutermorphism;
    pullBack(x: WSubspace): WSubspace;
    static randomWithSingularValues(seed: number, input: WSpace, output: WSpace, values: Float64Array | number[]): WSpaceOutermorphism;
    restrictInput(subspace: WSubspace): WSpaceOutermorphism;
    restrictOutput(subspace: WSubspace): WSpaceOutermorphism;
    static scaling(input: WSpace, output: WSpace, factor: number): WSpaceOutermorphism;
    signAndLogDeterminant(): Float64Array;
    similarityFactor(): number | undefined;
    skewBivector(): WBivector;
    skewPart(): WSpaceOutermorphism;
    solveLeastSquares(y: Float64Array | number[]): Float64Array;
    /**
     * The solutions of `f(x) = y` for packed vectors y.
     */
    solve(y: Float64Array | number[]): Float64Array;
    static subspaceEmbedding(subspace: WSubspace): WSpaceOutermorphism;
    svd(): WOutermorphismSvd;
    symmetricPart(): WSpaceOutermorphism;
    toSimilitude(): WSimilitude;
    trace(): number;
    transpose(): WSpaceOutermorphism;
    volumeFactorOf(subspace: WSubspace): number;
    volumeFactor(): number;
    volumePreservingPart(): WSpaceOutermorphism;
    readonly cols: number;
    readonly rank: number;
    readonly rows: number;
}

/**
 * The smallest complex perturbation that makes a stable loop unstable.
 */
export class WStabilityMargin {
    free(): void;
    [Symbol.dispose](): void;
    /**
     * True if the margin proves that the loop stays stable with this perturbation.
     */
    certifies(perturbation: Float64Array | number[], n: number): boolean;
    constructor(matrix: Float64Array | number[], n: number, is_discrete: boolean, modes?: WModeDecomposition | null);
    /**
     * The distance of the eigenvalues from the boundary of the stability region.
     */
    readonly eigenvalueMargin: number;
    readonly frequency: number;
    readonly isStable: boolean;
    readonly margin: number;
}

/**
 * One state.
 */
export class WState {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    parts(): WState[];
    static product(parts: WState[]): WState;
    static subspace(x: WSubspace): WState;
    toSubspace(): WSubspace | undefined;
    toVector(): Float64Array | undefined;
    toVersor(): WSimilitude | undefined;
    static vector(x: Float64Array | number[]): WState;
    static versor(x: WSimilitude): WState;
    /**
     * `vector`, `versor`, `subspace` or `product`.
     */
    readonly kind: string;
}

/**
 * `x' = A x + B u, y = C x + D u`, in continuous or in discrete time.
 */
export class WStateSpaceModel {
    free(): void;
    [Symbol.dispose](): void;
    /**
     * The same three numbers for each mode of a group that acts on the ports.
     */
    modePassivity(modes: WModeDecomposition): Float64Array;
    constructor(a: Float64Array | number[], b: Float64Array | number[], c: Float64Array | number[], d: Float64Array | number[], states: number, ports: number, is_discrete: boolean);
    /**
     * `[margin, frequency, 1 if passive]`.
     */
    passivity(): Float64Array;
    /**
     * The transfer matrix at an angular frequency.
     */
    response(frequency: number): WComplexArray;
}

/**
 * A state with its rates, as a function of a filter gets and returns it.
 */
export class WStateTangent {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    static numbers(jets: WScalarJet[]): WStateTangent;
    parts(): WStateTangent[];
    static product(parts: WStateTangent[]): WStateTangent;
    static subspace(x: WSubspaceTangent): WStateTangent;
    toNumbers(): WScalarJet[];
    toSubspace(): WSubspaceTangent | undefined;
    toVersor(): WSimilitudeTangent | undefined;
    static versor(x: WSimilitudeTangent): WStateTangent;
    /**
     * The number of directions.
     */
    readonly count: number;
    readonly kind: string;
}

/**
 * The states that a filter can estimate: vectors, versors, subspaces, or several of them together.
 */
export class WStates {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    copy(): WStates;
    difference(x: WState, y: WState): Float64Array;
    moveBy(x: WState, change: Float64Array | number[]): WState;
    moveDerivative(x: WState, change: Float64Array | number[]): Float64Array;
    static product(parts: WStates[]): WStates;
    static subspaces(space: WSpace, dimension: number): WStates;
    static vectors(n: number): WStates;
    /**
     * The versors that are products of exponentials of some bivectors, or of all.
     */
    static versors(space: WSpace, generators: WBivector[], world: boolean): WStates;
    readonly dimension: number;
}

/**
 * The transfer matrices of a steady filter: `filter`, `prediction` or `smoother`, at an angle in radians for each step.
 */
export class WSteadyResponse {
    free(): void;
    [Symbol.dispose](): void;
    at(kind: string, angle: number): WComplexArray;
    constructor(step: WFilterStep);
}

export class WSteadyState {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    closedLoop(): Float64Array;
    estimate(): WCovariance;
    gain(): Float64Array;
    /**
     * The absolute values of the eigenvalues of the closed loop.
     */
    poles(): Float64Array;
    prediction(): WCovariance;
    readonly isStable: boolean;
    /**
     * The number of small problems that were solved.
     */
    readonly modeCount: number;
}

export class WSubspace {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    add(other: WSubspace): WSubspace;
    /**
     * Row-major n×k orthonormal basis.
     */
    basisMatrix(): Float64Array;
    bivectorMatrix(): Float64Array;
    /**
     * Flat `[k, i_1..i_k, coefficient, ...]` blade coordinates.
     */
    bladeTerms(): Float64Array;
    cliffordConjugate(): WSubspace;
    complement(scale: number): WSubspace;
    containsVector(v: Float64Array | number[]): boolean;
    copy(): WSubspace;
    /**
     * `[a_part..., b_part...]` decomposition of v along this ⊕ other.
     */
    decompose(v: Float64Array | number[], other: WSubspace): Float64Array;
    dual(scale: number): WSubspace;
    factorOutVector(v: Float64Array | number[]): WSubspace;
    factorOut(other: WSubspace): WSubspace;
    fdp(other: WSubspace): WSubspace;
    gapDistance(other: WSubspace): number;
    geodesicDistance(other: WSubspace): number;
    gradeInvolution(): WSubspace;
    hodgeDual(scale: number): WSubspace;
    innerProduct(other: WSubspace): number;
    inverse(): WSubspace;
    isNull(): boolean;
    isSameSubspace(other: WSubspace): boolean;
    join(other: WSubspace): WSubspace;
    lcp(other: WSubspace): WSubspace;
    magnitudeSquared(): number;
    magnitude(): number;
    mapUsing(m: Float64Array | number[]): WSubspace;
    meet(other: WSubspace): WSubspace;
    negative(): WSubspace;
    normalized(): WSubspace;
    op(other: WSubspace): WSubspace;
    principalAngles(other: WSubspace): Float64Array;
    projectSubspace(other: WSubspace): WSubspace;
    projectVector(v: Float64Array | number[]): Float64Array;
    /**
     * Project N points (row-major N×n) onto the blade in one call.
     */
    projectVectors(points: Float64Array | number[]): Float64Array;
    projectionMatrix(): Float64Array;
    rcp(other: WSubspace): WSubspace;
    reflectSubspace(other: WSubspace): WSubspace;
    reflectVector(v: Float64Array | number[]): Float64Array;
    reflectionMatrix(): Float64Array;
    rejectSubspace(other: WSubspace): WSubspace;
    rejectVector(v: Float64Array | number[]): Float64Array;
    reverse(): WSubspace;
    slerp(target: WSubspace, t: number): WSubspace;
    squared(): number;
    subtract(other: WSubspace): WSubspace;
    times(x: number): WSubspace;
    toGaLatex(): string;
    toGaText(): string;
    undual(scale: number): WSubspace;
    vectorLeftContraction(v: Float64Array | number[]): WSubspace;
    withWeight(w: number): WSubspace;
    readonly grade: number;
    readonly spaceDimensions: number;
    readonly weight: number;
}

export class WSubspaceMotionEstimate {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    covariance(): WCovariance;
    subspace(): WSubspace;
    velocity(): WBivector;
}

/**
 * The filter for a subspace that turns with an unknown velocity.
 */
export class WSubspaceMotionFilter {
    free(): void;
    [Symbol.dispose](): void;
    estimate(): WSubspaceMotionEstimate;
    /**
     * The covariance belongs to the turn of the subspace, and then to its velocity.
     */
    constructor(start: WSubspace, velocity: WBivector, covariance: WNoise, mode: string, outliers: Float64Array | number[] | null | undefined, history: boolean);
    predict(time: number, acceleration: number): void;
    smooth(): WSubspaceMotionEstimate[];
    tell(report: WFitReport): void;
    updateSubspace(blade: WSubspace, noise: WNoise): WUpdateResult;
    /**
     * Measured vectors that lie in the subspace, packed.
     */
    updateVectors(vectors: Float64Array | number[], variance: WNoise): WUpdateResult;
}

/**
 * A blade with its rates.
 */
export class WSubspaceTangent {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    addSubspace(o: WSubspaceTangent): WSubspaceTangent;
    static constant(value: WSubspace, count: number): WSubspaceTangent;
    copy(): WSubspaceTangent;
    divideByMagnitude(): WSubspaceTangent;
    divide(s: WScalarJet): WSubspaceTangent;
    gaDual(): WSubspaceTangent;
    gaInverse(): WSubspaceTangent;
    gaOp(o: WSubspaceTangent): WSubspaceTangent;
    gaReverse(): WSubspaceTangent;
    gaUndual(): WSubspaceTangent;
    geodesicDistance(o: WSubspaceTangent): WScalarJet;
    static gradientFrom(value: WSubspace, derivatives: Float64Array | number[]): Float64Array;
    hodgeDual(): WSubspaceTangent;
    hodgeUndual(): WSubspaceTangent;
    innerProduct(o: WSubspaceTangent): WScalarJet;
    join(o: WSubspaceTangent): WSubspaceTangent;
    leftContraction(o: WSubspaceTangent): WSubspaceTangent;
    magnitudeSquared(): WScalarJet;
    magnitude(): WScalarJet;
    mapUsingSimilitude(s: WSimilitudeTangent): WSubspaceTangent;
    meet(o: WSubspaceTangent): WSubspaceTangent;
    negative(): WSubspaceTangent;
    outerProductWithVector(v: WVectorTangent): WSubspaceTangent;
    projectSubspace(o: WSubspaceTangent): WSubspaceTangent;
    projectVector(v: WVectorTangent): WVectorTangent;
    static rateDimension(value: WSubspace): number;
    rate(k: number): Float64Array;
    reflectSubspace(o: WSubspaceTangent): WSubspaceTangent;
    reflectVector(v: WVectorTangent): WVectorTangent;
    rejectSubspace(o: WSubspaceTangent): WSubspaceTangent;
    rejectVector(v: WVectorTangent): WVectorTangent;
    rightContraction(o: WSubspaceTangent): WSubspaceTangent;
    slerp(target: WSubspaceTangent, t: WScalarJet): WSubspaceTangent;
    squared(): WScalarJet;
    times(s: WScalarJet): WSubspaceTangent;
    toBivector(): WBivectorTangent;
    toScalar(): WScalarJet;
    toVector(): WVectorTangent;
    value(): WSubspace;
    vectorLeftContraction(v: WVectorTangent): WSubspaceTangent;
    weight(): WScalarJet;
    /**
     * The rate of a k-blade in n dimensions has `k (n − k) + 1` coordinates.
     */
    static withRates(value: WSubspace, rates: Float64Array | number[]): WSubspaceTangent;
    withWeight(s: WScalarJet): WSubspaceTangent;
    /**
     * The number of directions.
     */
    readonly count: number;
}

/**
 * The Kalman filter of a system with a symmetry, with one small filter for each mode.
 */
export class WSymmetricKalmanFilter {
    free(): void;
    [Symbol.dispose](): void;
    covariance(): WCovariance;
    mean(): Float64Array;
    modeCovariances(): WCovariance[];
    constructor(modes: WModeDecomposition, mean: Float64Array | number[], covariance: WNoise, history: boolean);
    predict(f: Float64Array | number[], noise: WNoise, offset?: Float64Array | number[] | null): void;
    smooth(): WVectorEstimate[];
    update(measured: Float64Array | number[], h: Float64Array | number[], noise: WNoise, gate?: number | null): WUpdateResult;
    readonly logLikelihood: number;
}

/**
 * A compact group of real matrices, given by its generators and its exact Haar average.
 */
export class WSymmetryGroup {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    /**
     * The group average of a d×d operator: its orthogonal projection on the commuting operators.
     */
    average(a: Float64Array | number[]): Float64Array;
    /**
     * `[margin, residual, frobenius residual, lower bound]` of the passivity certificate.
     */
    certifyPassivity(a: Float64Array | number[]): Float64Array;
    /**
     * An orthonormal basis of the commuting operators, packed count×d×d.
     */
    commutantBasis(): Float64Array;
    commutantDimension(): number;
    /**
     * Another handle of the same group.
     */
    copy(): WSymmetryGroup;
    dimension(): number;
    /**
     * The finite group generated by `count` packed d×d orthogonal matrices.
     */
    static finite(name: string, generators: Float64Array | number[], d: number): WSymmetryGroup;
    /**
     * `real`, `complex` or `quaternionic` for an irreducible representation.
     */
    irreducibleType(): string;
    name(): string;
    /**
     * A named group; `n` is the number of phases, channels, planes or modes.
     */
    static named(kind: string, n: number): WSymmetryGroup;
    /**
     * Signals of `period` samples with a channel symmetry, invariant also under time shifts when `shifts` is true.
     */
    onSignals(period: number, shifts: boolean): WSymmetryGroup;
    /**
     * ‖A − average(A)‖ / ‖A‖.
     */
    rho(a: Float64Array | number[]): number;
}

/**
 * Finds the motion, similarity or conformal map that moves some objects to others.
 */
export class WTransformationFit {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    static cga(space: WCga, group: string): WTransformationFit;
    lines(points: Float64Array | number[], directions: Float64Array | number[], target_points: Float64Array | number[], target_directions: Float64Array | number[], direction_weight: number): WTransformationFitResult;
    static pga(space: WPga, group: string): WTransformationFit;
    planes(points: Float64Array | number[], normals: Float64Array | number[], target_points: Float64Array | number[], target_normals: Float64Array | number[], normal_weight: number): WTransformationFitResult;
    pointsToPlanes(points: Float64Array | number[], plane_points: Float64Array | number[], normals: Float64Array | number[], weights?: Float64Array | number[] | null): WTransformationFitResult;
    points(source: Float64Array | number[], target: Float64Array | number[], weights?: Float64Array | number[] | null): WTransformationFitResult;
    spheres(centers: Float64Array | number[], radii: Float64Array | number[], target_centers: Float64Array | number[], target_radii: Float64Array | number[]): WTransformationFitResult;
}

export class WTransformationFitResult {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    residuals(): Float64Array;
    transformation(): WSimilitude;
    /**
     * The root of the mean of the squared residuals.
     */
    readonly error: number;
    readonly isConverged: boolean;
    readonly iterations: number;
}

/**
 * The ellipse of an uncertain phasor vector.
 */
export class WUncertainEllipse {
    free(): void;
    [Symbol.dispose](): void;
    axesCovariance(): WCovariance;
    majorAxis(): Float64Array;
    minorAxis(): Float64Array;
    constructor(re: Float64Array | number[], im: Float64Array | number[], covariance: WNoise);
    /**
     * The unit normal of the plane, for three phases.
     */
    normal(): Float64Array;
    tiltDeviations(): Float64Array;
    readonly directionDeviation: number;
    readonly hasAxes: boolean;
    readonly hasPlane: boolean;
    readonly phaseDeviation: number;
    readonly phase: number;
    readonly semiMajor: number;
    readonly semiMinor: number;
}

/**
 * One update as a projection in a space with one dimension for each source of uncertainty.
 */
export class WUpdateGeometry {
    free(): void;
    [Symbol.dispose](): void;
    covariance(): WCovariance;
    dataVector(): Float64Array;
    errorVectors(): Float64Array;
    estimate(): Float64Array;
    logLikelihood(): number;
    measurementBlade(): WSubspace;
    measurementVectors(): Float64Array;
    constructor(mean: Float64Array | number[], covariance: WNoise, measured: Float64Array | number[], h: Float64Array | number[], noise: WNoise);
    stateVectors(): Float64Array;
    /**
     * The dimension of the space.
     */
    readonly dimensions: number;
}

/**
 * The result of an update.
 */
export class WUpdateResult {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    innovation(): Float64Array;
    normalizedInnovationSquared(): number;
    normalizedInnovation(): Float64Array;
    /**
     * With a robust loss, the weight of each group.
     */
    weights(): Float64Array | undefined;
    readonly isAccepted: boolean;
    readonly isConverged: boolean;
    readonly logLikelihood: number;
}

/**
 * The mean and the covariance of a vector.
 */
export class WVectorEstimate {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    covariance(): WCovariance;
    mean(): Float64Array;
}

/**
 * An ordered list of independent vectors (the columns of an n×k matrix).
 */
export class WVectorFrame {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    blade(): WMultivector;
    count(): number;
    /**
     * The curvatures κ_i of a curve whose derivatives are the vectors of this frame.
     */
    curvatures(): Float64Array;
    darbouxBivector(): WMultivector;
    static fromMatrix(algebra: WAlgebra, matrix: Float64Array | number[], n: number, k: number): WVectorFrame;
    gramMatrix(): Float64Array;
    /**
     * The unit directions of the Gram–Schmidt process.
     */
    gramSchmidt(): WVectorFrame;
    reciprocal(): WVectorFrame;
    toMatrix(n: number): Float64Array;
}

/**
 * A vector with its rates.
 */
export class WVectorTangent {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    add(o: WVectorTangent): WVectorTangent;
    component(i: number): WScalarJet;
    static constant(space: WSpace, value: Float64Array | number[], count: number): WVectorTangent;
    copy(): WVectorTangent;
    divide(s: WScalarJet): WVectorTangent;
    dot(o: WVectorTangent): WScalarJet;
    static gradientFrom(space: WSpace, value: Float64Array | number[], derivatives: Float64Array | number[], euclidean: boolean): Float64Array;
    innerProduct(o: WVectorTangent): WScalarJet;
    normSquared(): WScalarJet;
    norm(): WScalarJet;
    outerProduct(o: WVectorTangent): WBivectorTangent;
    rate(k: number): Float64Array;
    subtract(o: WVectorTangent): WVectorTangent;
    times(s: WScalarJet): WVectorTangent;
    toSubspace(): WSubspaceTangent;
    value(): Float64Array;
    /**
     * `rates` has the components of each direction, one direction after the other.
     */
    static withRates(space: WSpace, value: Float64Array | number[], rates: Float64Array | number[]): WVectorTangent;
    /**
     * The number of directions.
     */
    readonly count: number;
}

/**
 * A product of non-null vectors and the linear map x ↦ V̂ x V⁻¹ (grade involution on odd versors).
 */
export class WVersor {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    apply(x: WMultivector): WMultivector;
    static betweenVectors(source: WMultivector, target: WMultivector): WVersor;
    static create(multivector: WMultivector): WVersor;
    static fromAngle(angle: number, plane: WMultivector): WVersor;
    static fromBivector(bivector: WMultivector): WVersor;
    /**
     * An orthogonal matrix of the metric, as a versor.
     */
    static fromMatrix(algebra: WAlgebra, matrix: Float64Array | number[], n: number): WVersor;
    inverse(): WVersor;
    kind(): string;
    mapVector(v: Float64Array | number[]): Float64Array;
    multivector(): WMultivector;
    rotationAngle(): number;
    rotationPlane(): WMultivector;
    static rotor(multivector: WMultivector): WVersor;
    toMatrix(n?: number | null): Float64Array;
}

/**
 * Output of `signalsVvConvolve`.
 */
export class WVvConvolution {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    y(): Float64Array;
    readonly antipodalCount: number;
    readonly method: string;
    readonly zeroCount: number;
}

/**
 * Witt (null) basis ↔ metric (orthonormal) basis converter for signature (p, q).
 */
export class WWittConverter {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    static create(p: number, q: number): WWittConverter;
    metricToWittVector(v: Float64Array | number[]): Float64Array;
    wittToMetricMatrix(m: Float64Array | number[], n: number): Float64Array;
    wittToMetricVector(v: Float64Array | number[]): Float64Array;
}

/**
 * The multivectors of a list, one handle each (used for `darbouxBlades`).
 */
export function algebraDarbouxBlades(frame: WVectorFrame): Array<any>;

/**
 * The orthogonal projection of `x` on a blade.
 */
export function algebraProject(blade: WMultivector, x: WMultivector): WMultivector;

/**
 * The reflection of `x` in the hyperplane normal to a vector.
 */
export function algebraReflect(normal: WMultivector, x: WMultivector): WMultivector;

/**
 * The adjoint of the differential of f at x, applied to b.
 */
export function calculusAdjoint(f: Function, x: WMultivector, b: WMultivector, grades: Uint32Array | number[] | null | undefined, n: number | null | undefined, euclidean: boolean): WMultivector;

/**
 * The derivative of the given order of `f(x + t a)` at t = 0.
 */
export function calculusDifferential(f: Function, x: WMultivector, a: WMultivector, order: number): WMultivector;

export function calculusDifferentialOfJet(f: Function, x: WMultivectorJet, a: WMultivectorJet, order: number): WMultivectorJet;

/**
 * A derivative of a function of a multivector. `operator` is one of `derivative`, `right-derivative`, `full`, `divergence`, `curl` and `laplacian`.
 */
export function calculusOperator(operator: string, f: Function, x: WMultivector, grades: Uint32Array | number[] | null | undefined, n: number | null | undefined, within: WMultivector | null | undefined, euclidean: boolean): WMultivector;

/**
 * The same at a point that carries derivatives, in the function of another operator.
 */
export function calculusOperatorOfJet(operator: string, f: Function, x: WMultivectorJet, grades: Uint32Array | number[] | null | undefined, n: number | null | undefined, within: WMultivector | null | undefined, euclidean: boolean): WMultivectorJet;

/**
 * `[mean, lower limit, upper limit, p-value]` of a test of normalised squares.
 */
export function checkConsistency(squares: Float64Array | number[], degrees_of_freedom: number, probability: number): Float64Array;

/**
 * Replay a Python-generated fixture document (JSON text); returns a JSON summary.
 */
export function checkEquivalence(doc_json: string, rtol: number): string;

export function chiSquaredQuantile(probability: number, degrees_of_freedom: number): number;

/**
 * Weighted blend of K packed motions (K×8).
 */
export function dualQuaternionBlend(motions: Float64Array | number[], weights: Float64Array | number[]): Float64Array;

export function dualQuaternionDistance(kind: string, a: Float64Array | number[], b: Float64Array | number[]): number;

export function dualQuaternionExp(a: Float64Array | number[]): Float64Array;

export function dualQuaternionFromMatrix(m: Float64Array | number[]): Float64Array;

export function dualQuaternionInverse(a: Float64Array | number[]): Float64Array;

export function dualQuaternionJoinLinePoint(line: Float64Array | number[], point: Float64Array | number[]): Float64Array;

export function dualQuaternionLineThrough(p: Float64Array | number[], q: Float64Array | number[]): Float64Array;

export function dualQuaternionLog(a: Float64Array | number[]): Float64Array;

export function dualQuaternionMeetLinePlane(line: Float64Array | number[], plane: Float64Array | number[]): Float64Array;

export function dualQuaternionMeetPlanes(a: Float64Array | number[], b: Float64Array | number[]): Float64Array;

/**
 * Rotate, then translate.
 */
export function dualQuaternionMotion(translation: Float64Array | number[], rotation: Float64Array | number[]): Float64Array;

export function dualQuaternionMultiply(a: Float64Array | number[], b: Float64Array | number[]): Float64Array;

export function dualQuaternionNormalized(a: Float64Array | number[]): Float64Array;

export function dualQuaternionPlane(normal: Float64Array | number[], d: number): Float64Array;

export function dualQuaternionPoint(p: Float64Array | number[]): Float64Array;

/**
 * Position of a point.
 */
export function dualQuaternionPosition(a: Float64Array | number[]): Float64Array;

export function dualQuaternionPower(a: Float64Array | number[], t: number): Float64Array;

export function dualQuaternionRotation(a: Float64Array | number[]): Float64Array;

export function dualQuaternionSclerp(a: Float64Array | number[], b: Float64Array | number[], t: number): Float64Array;

export function dualQuaternionScrew(axis: Float64Array | number[], angle: number, pitch: number, point: Float64Array | number[]): Float64Array;

/**
 * `[axis (3), angle, pitch, point (3), distance]` of a rigid motion.
 */
export function dualQuaternionScrewParameters(a: Float64Array | number[]): Float64Array;

export function dualQuaternionToMatrix(a: Float64Array | number[]): Float64Array;

export function dualQuaternionTransformLine(a: Float64Array | number[], line: Float64Array | number[]): Float64Array;

export function dualQuaternionTransformPlane(a: Float64Array | number[], plane: Float64Array | number[]): Float64Array;

/**
 * Move N packed positions.
 */
export function dualQuaternionTransformPositions(a: Float64Array | number[], points: Float64Array | number[]): Float64Array;

export function dualQuaternionTranslation(a: Float64Array | number[]): Float64Array;

/**
 * The best covariance with a symmetry for some samples.
 */
export function estimateSymmetricCovariance(samples: Float64Array | number[], n: number, group: WSymmetryGroup): Float64Array;

/**
 * How strongly the exponential of a bivector enlarges small relative changes.
 */
export function exponentialCondition(b: WBivector): number;

/**
 * `run` gets a report, runs a filter, and lets it `tell` the report. The result is `[log-likelihood, number of the best run, iterations, is converged]`.
 */
export function fitNoise(run: Function, estimates: WNoiseEstimate[], max_iterations: number, tolerance: number): Float64Array;

/**
 * The rotation of the pairs (Re, Im) of some complex numbers by an angle.
 */
export function frameRotation(angle: number, copies: number): Float64Array;

export function geodesicExponential(start: WSubspace, direction: WBivector): WSubspace;

/**
 * The bivector of the shortest turn from one blade to another.
 */
export function geodesicLogarithm(start: WSubspace, target: WSubspace): WBivector;

/**
 * One step of inertial navigation without a filter: `[R by rows, v, p]`. `slopes` are the changes per second of the six measured numbers.
 */
export function inertialStep(state: Float64Array | number[], angular_velocity: Float64Array | number[], acceleration: Float64Array | number[], time: number, gravity: Float64Array | number[], slopes: Float64Array | number[]): Float64Array;

/**
 * The frame a fraction `t` of the way from `a` to `b` along the shortest rotation (n×k orthonormal columns).
 */
export function interpolateOrthonormalFrames(a: Float64Array | number[], b: Float64Array | number[], n: number, k: number, t: number): Float64Array;

/**
 * `M x + b` for a vector with rates.
 */
export function linearTangent(space: WSpace, m: Float64Array | number[], x: WVectorTangent): WVectorTangent;

export function logarithmCondition(s: WSimilitude): number;

/**
 * The part of a matrix that commutes with J, and then the part that reverses it.
 */
export function mirrorParts(p: Float64Array | number[], n: number): Float64Array;

/**
 * The principal angles that say how well a state is seen, in growing order. A zero belongs to a state that cannot be seen.
 */
export function observabilityAngles(f: Float64Array | number[], n: number, h: Float64Array | number[], m: number): Float64Array;

export function parallelTransport(start: WSubspace, direction: WBivector, moved: WBivector): WBivector;

/**
 * `[angle, x, y, z]` of the rotation axis.
 */
export function quaternionAngleAxis(q: Float64Array | number[]): Float64Array;

export function quaternionBetween(source: Float64Array | number[], target: Float64Array | number[]): Float64Array;

export function quaternionFromAxisAngle(axis: Float64Array | number[], angle: number): Float64Array;

export function quaternionFromMatrix(m: Float64Array | number[]): Float64Array;

export function quaternionFromYawPitchRoll(yaw: number, pitch: number, roll: number): Float64Array;

export function quaternionInverse(q: Float64Array | number[]): Float64Array;

export function quaternionMultiply(a: Float64Array | number[], b: Float64Array | number[]): Float64Array;

export function quaternionNormalized(q: Float64Array | number[]): Float64Array;

/**
 * Rotate N packed 3-vectors.
 */
export function quaternionRotate(q: Float64Array | number[], points: Float64Array | number[]): Float64Array;

export function quaternionSlerp(a: Float64Array | number[], b: Float64Array | number[], t: number): Float64Array;

export function quaternionToMatrix(q: Float64Array | number[]): Float64Array;

/**
 * `[weight, cost, log density]` of a group of numbers with a squared distance.
 */
export function robustLoss(rule: Float64Array | number[], square: number, size: number): Float64Array;

/**
 * The gain of Wiener's filter for a scalar signal `s' = a s + w` with the given noises, at the frequencies `2πk/T`, and the variance of its error.
 */
export function scalarWienerFilter(a: number, noise: number, measurement_noise: number, period: number): Float64Array;

export function sectionalCurvature(start: WSubspace, a: WBivector, b: WBivector): number;

export function signalsCanonicalPlanes(n: number): Float64Array;

export function signalsInvariantPlanes(bivector: WBivector): WPlanes;

/**
 * One similitude per sample from `k` reflection normals each (`T·k·n`; the last normal is applied first).
 */
export function signalsMapByReflectionsBatch(normals: Float64Array | number[], k: number, scaling: Float64Array | number[], v: Float64Array | number[], n: number): Float64Array;

/**
 * `y_k = Δt Σ_j S_j h_{k-j}` for `T` matrices `S` (`T·n·n`) and `L` vectors `h` (`L·n`).
 */
export function signalsMatrixSequenceConvolve(s: Float64Array | number[], h: Float64Array | number[], n: number, dt: number, method_name: string): Float64Array;

export function signalsPlanarComponents(x: Float64Array | number[], n: number, planes?: Float64Array | number[] | null): WComplexArray;

export function signalsPlanarInverseDft(re: Float64Array | number[], im: Float64Array | number[], t: number, dt: number, t0: number, planes: Float64Array | number[] | null | undefined, n: number): Float64Array;

export function signalsPlanarSpectra(x: Float64Array | number[], n: number, dt: number, t0: number, omegas: Float64Array | number[], planes?: Float64Array | number[] | null): WComplexArray;

export function signalsPlanarSpectraDft(x: Float64Array | number[], n: number, dt: number, t0: number, planes?: Float64Array | number[] | null): WComplexArray;

export function signalsPolarDecomposition(x: Float64Array | number[], n: number, reference: number, antipodal_tolerance?: number | null, zero_tolerance?: number | null): WPolarDecomposition;

export function signalsSandwichFourierTransform(x: Float64Array | number[], n: number, dt: number, t0: number, plane: Float64Array | number[], omegas: Float64Array | number[]): Float64Array;

/**
 * One-call batched scale-rotation: `|x_k| R_{x_k}(v_k)` (`v` is `T·n` values or one vector).
 */
export function signalsScaleRotateBatch(x: Float64Array | number[], v: Float64Array | number[], n: number, reference: number, antipodal: string, fallback?: Float64Array | number[] | null, antipodal_tolerance?: number | null, zero_tolerance?: number | null): Float64Array;

/**
 * Dalal's VV convolution (4.29f) of `x` (`T·n`) with the impulse response `h` (`L·n`, from `t = 0`).
 */
export function signalsVvConvolve(x: Float64Array | number[], h: Float64Array | number[], n: number, dt: number, reference: number, method_name: string, antipodal: string, fallback?: Float64Array | number[] | null, antipodal_tolerance?: number | null, zero_tolerance?: number | null): WVvConvolution;

/**
 * The VV convolution at selected output indices (`indices.length·n` values).
 */
export function signalsVvConvolveAt(x: Float64Array | number[], h: Float64Array | number[], n: number, dt: number, indices: Uint32Array | number[], reference: number, antipodal: string, fallback?: Float64Array | number[] | null): Float64Array;

/**
 * The steady state of a system with a symmetry, from one small problem for each mode.
 */
export function symmetricSteadyState(modes: WModeDecomposition, f: Float64Array | number[], noise: WNoise, h: Float64Array | number[], m: number, measurement_noise: WNoise): WSteadyState;

export function symmetryAnalyticSignal(x: Float64Array | number[], period: number, n: number): WComplexArray;

/**
 * `[class dimension, rho]` pairs of a phasor operator (2n×2n) for the rungs named by `symmetryRungNames`.
 */
export function symmetryClassify(a: Float64Array | number[], n: number): Float64Array;

/**
 * Fractional power Fᵗ of the unitary DFT.
 */
export function symmetryFractionalDft(n: number, t: number, alternative_branch: boolean): WComplexArray;

export function symmetryHilbert(x: Float64Array | number[], period: number, n: number): Float64Array;

export function symmetryInverseJointDft(re: Float64Array | number[], im: Float64Array | number[], n: number, period: number): Float64Array;

export function symmetryJointDft(x: Float64Array | number[], period: number, n: number): WComplexArray;

export function symmetryRungNames(n: number): string[];

export function symmetrySequenceAnalysis(re: Float64Array | number[], im: Float64Array | number[]): WComplexArray;

export function symmetrySequenceSynthesis(re: Float64Array | number[], im: Float64Array | number[]): WComplexArray;

/**
 * The convolution whose kernel (T×n) is rotated by the input direction. `part` is `all`, `linear` or `nonlinear`.
 */
export function symmetrySteeredConvolution(kernel: Float64Array | number[], x: Float64Array | number[], period: number, n: number, part: string): Float64Array;

/**
 * Unitary short-time DFT of every channel: (frame·L + bin) × n.
 */
export function symmetryStft(x: Float64Array | number[], length: number, n: number, window: Float64Array | number[], hop: number, circular: boolean): WComplexArray;

/**
 * `[statistic, degrees of freedom, p-value]` of the test that the covariance of some samples has a symmetry.
 */
export function symmetryTest(samples: Float64Array | number[], n: number, modes: WModeDecomposition): Float64Array;

/**
 * Collect pending numerical-accuracy warnings (Python's `NumericalAccuracyWarning`).
 */
export function takeWarnings(): Array<any>;

export function version(): string;

export type InitInput = RequestInfo | URL | Response | BufferSource | WebAssembly.Module;

export interface InitOutput {
    readonly memory: WebAssembly.Memory;
    readonly __wbg_get_wintegralestimate_converged: (a: number) => number;
    readonly __wbg_get_wintegralestimate_error: (a: number) => number;
    readonly __wbg_get_wintegralestimate_evaluations: (a: number) => number;
    readonly __wbg_waffine_free: (a: number, b: number) => void;
    readonly __wbg_walgebra_free: (a: number, b: number) => void;
    readonly __wbg_walternatingform_free: (a: number, b: number) => void;
    readonly __wbg_waveragedfilterreport_free: (a: number, b: number) => void;
    readonly __wbg_wbasisspecs_free: (a: number, b: number) => void;
    readonly __wbg_wbilinearform_free: (a: number, b: number) => void;
    readonly __wbg_wbivector_free: (a: number, b: number) => void;
    readonly __wbg_wbivectortangent_free: (a: number, b: number) => void;
    readonly __wbg_wboostandrotation_free: (a: number, b: number) => void;
    readonly __wbg_wcga_free: (a: number, b: number) => void;
    readonly __wbg_wcgacomponents_free: (a: number, b: number) => void;
    readonly __wbg_wcomplexarray_free: (a: number, b: number) => void;
    readonly __wbg_wconformalspace_free: (a: number, b: number) => void;
    readonly __wbg_wcovariance_free: (a: number, b: number) => void;
    readonly __wbg_wdifferentialform_free: (a: number, b: number) => void;
    readonly __wbg_wfilterstep_free: (a: number, b: number) => void;
    readonly __wbg_wfitreport_free: (a: number, b: number) => void;
    readonly __wbg_wgaussian_free: (a: number, b: number) => void;
    readonly __wbg_wgeometrycalculus_free: (a: number, b: number) => void;
    readonly __wbg_wharmonicspectrum_free: (a: number, b: number) => void;
    readonly __wbg_winertialfilter_free: (a: number, b: number) => void;
    readonly __wbg_wintegralestimate_free: (a: number, b: number) => void;
    readonly __wbg_wintegrationdomain_free: (a: number, b: number) => void;
    readonly __wbg_wkalmanfilter_free: (a: number, b: number) => void;
    readonly __wbg_wlinearkalmanfilter_free: (a: number, b: number) => void;
    readonly __wbg_wmanifoldpoint_free: (a: number, b: number) => void;
    readonly __wbg_wmapfitoptions_free: (a: number, b: number) => void;
    readonly __wbg_wmapfitresult_free: (a: number, b: number) => void;
    readonly __wbg_wmappolardecomposition_free: (a: number, b: number) => void;
    readonly __wbg_wmapsequence_free: (a: number, b: number) => void;
    readonly __wbg_wmodedecomposition_free: (a: number, b: number) => void;
    readonly __wbg_wmoments_free: (a: number, b: number) => void;
    readonly __wbg_wmotorestimate_free: (a: number, b: number) => void;
    readonly __wbg_wmotorfilter_free: (a: number, b: number) => void;
    readonly __wbg_wmotorstates_free: (a: number, b: number) => void;
    readonly __wbg_wmultivector_free: (a: number, b: number) => void;
    readonly __wbg_wmultivectorjet_free: (a: number, b: number) => void;
    readonly __wbg_wnoise_free: (a: number, b: number) => void;
    readonly __wbg_wnoiseestimate_free: (a: number, b: number) => void;
    readonly __wbg_wobjectfit_free: (a: number, b: number) => void;
    readonly __wbg_wouterderivation_free: (a: number, b: number) => void;
    readonly __wbg_woutermorphism_free: (a: number, b: number) => void;
    readonly __wbg_woutermorphismsvd_free: (a: number, b: number) => void;
    readonly __wbg_wpga_free: (a: number, b: number) => void;
    readonly __wbg_wplanes_free: (a: number, b: number) => void;
    readonly __wbg_wpolardecomposition_free: (a: number, b: number) => void;
    readonly __wbg_wpolarization_free: (a: number, b: number) => void;
    readonly __wbg_wpolyphaseestimate_free: (a: number, b: number) => void;
    readonly __wbg_wpolyphasetracker_free: (a: number, b: number) => void;
    readonly __wbg_wposesymmetry_free: (a: number, b: number) => void;
    readonly __wbg_wprediction_free: (a: number, b: number) => void;
    readonly __wbg_wprincipalaxes_free: (a: number, b: number) => void;
    readonly __wbg_wprojectivemap_free: (a: number, b: number) => void;
    readonly __wbg_wrotatingframefilter_free: (a: number, b: number) => void;
    readonly __wbg_wrotatingframeoperator_free: (a: number, b: number) => void;
    readonly __wbg_wroundfilter_free: (a: number, b: number) => void;
    readonly __wbg_wscalarjet_free: (a: number, b: number) => void;
    readonly __wbg_wsimilitude_free: (a: number, b: number) => void;
    readonly __wbg_wsimilitudetangent_free: (a: number, b: number) => void;
    readonly __wbg_wspace_free: (a: number, b: number) => void;
    readonly __wbg_wspaceoutermorphism_free: (a: number, b: number) => void;
    readonly __wbg_wstabilitymargin_free: (a: number, b: number) => void;
    readonly __wbg_wstate_free: (a: number, b: number) => void;
    readonly __wbg_wstates_free: (a: number, b: number) => void;
    readonly __wbg_wstatespacemodel_free: (a: number, b: number) => void;
    readonly __wbg_wstatetangent_free: (a: number, b: number) => void;
    readonly __wbg_wsteadyresponse_free: (a: number, b: number) => void;
    readonly __wbg_wsteadystate_free: (a: number, b: number) => void;
    readonly __wbg_wsubspace_free: (a: number, b: number) => void;
    readonly __wbg_wsubspacemotionestimate_free: (a: number, b: number) => void;
    readonly __wbg_wsubspacemotionfilter_free: (a: number, b: number) => void;
    readonly __wbg_wsubspacetangent_free: (a: number, b: number) => void;
    readonly __wbg_wsymmetrickalmanfilter_free: (a: number, b: number) => void;
    readonly __wbg_wsymmetrygroup_free: (a: number, b: number) => void;
    readonly __wbg_wtransformationfit_free: (a: number, b: number) => void;
    readonly __wbg_wtransformationfitresult_free: (a: number, b: number) => void;
    readonly __wbg_wuncertainellipse_free: (a: number, b: number) => void;
    readonly __wbg_wupdategeometry_free: (a: number, b: number) => void;
    readonly __wbg_wupdateresult_free: (a: number, b: number) => void;
    readonly __wbg_wvectorestimate_free: (a: number, b: number) => void;
    readonly __wbg_wvectorframe_free: (a: number, b: number) => void;
    readonly __wbg_wvectortangent_free: (a: number, b: number) => void;
    readonly __wbg_wversor_free: (a: number, b: number) => void;
    readonly __wbg_wvvconvolution_free: (a: number, b: number) => void;
    readonly __wbg_wwittconverter_free: (a: number, b: number) => void;
    readonly algebraDarbouxBlades: (a: number) => [number, number, number];
    readonly algebraProject: (a: number, b: number) => [number, number, number];
    readonly algebraReflect: (a: number, b: number) => [number, number, number];
    readonly calculusAdjoint: (a: any, b: number, c: number, d: number, e: number, f: number, g: number) => [number, number, number];
    readonly calculusDifferential: (a: any, b: number, c: number, d: number) => [number, number, number];
    readonly calculusDifferentialOfJet: (a: any, b: number, c: number, d: number) => [number, number, number];
    readonly calculusOperator: (a: number, b: number, c: any, d: number, e: number, f: number, g: number, h: number, i: number) => [number, number, number];
    readonly calculusOperatorOfJet: (a: number, b: number, c: any, d: number, e: number, f: number, g: number, h: number, i: number) => [number, number, number];
    readonly checkConsistency: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly checkEquivalence: (a: number, b: number, c: number) => [number, number];
    readonly chiSquaredQuantile: (a: number, b: number) => [number, number, number];
    readonly dualQuaternionBlend: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly dualQuaternionDistance: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number];
    readonly dualQuaternionExp: (a: number, b: number) => [number, number, number, number];
    readonly dualQuaternionFromMatrix: (a: number, b: number) => [number, number, number, number];
    readonly dualQuaternionInverse: (a: number, b: number) => [number, number, number, number];
    readonly dualQuaternionJoinLinePoint: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly dualQuaternionLineThrough: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly dualQuaternionLog: (a: number, b: number) => [number, number, number, number];
    readonly dualQuaternionMeetLinePlane: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly dualQuaternionMeetPlanes: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly dualQuaternionMotion: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly dualQuaternionMultiply: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly dualQuaternionNormalized: (a: number, b: number) => [number, number, number, number];
    readonly dualQuaternionPlane: (a: number, b: number, c: number) => [number, number, number, number];
    readonly dualQuaternionPoint: (a: number, b: number) => [number, number, number, number];
    readonly dualQuaternionPosition: (a: number, b: number) => [number, number, number, number];
    readonly dualQuaternionPower: (a: number, b: number, c: number) => [number, number, number, number];
    readonly dualQuaternionRotation: (a: number, b: number) => [number, number, number, number];
    readonly dualQuaternionSclerp: (a: number, b: number, c: number, d: number, e: number) => [number, number, number, number];
    readonly dualQuaternionScrew: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number, number];
    readonly dualQuaternionScrewParameters: (a: number, b: number) => [number, number, number, number];
    readonly dualQuaternionToMatrix: (a: number, b: number) => [number, number, number, number];
    readonly dualQuaternionTransformLine: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly dualQuaternionTransformPlane: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly dualQuaternionTransformPositions: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly dualQuaternionTranslation: (a: number, b: number) => [number, number, number, number];
    readonly estimateSymmetricCovariance: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly exponentialCondition: (a: number) => [number, number, number];
    readonly fitNoise: (a: any, b: number, c: number, d: number, e: number) => [number, number, number, number];
    readonly frameRotation: (a: number, b: number) => [number, number];
    readonly geodesicExponential: (a: number, b: number) => [number, number, number];
    readonly geodesicLogarithm: (a: number, b: number) => [number, number, number];
    readonly inertialStep: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number, j: number, k: number) => [number, number, number, number];
    readonly interpolateOrthonormalFrames: (a: number, b: number, c: number, d: number, e: number, f: number, g: number) => [number, number, number, number];
    readonly linearTangent: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly logarithmCondition: (a: number) => [number, number, number];
    readonly mirrorParts: (a: number, b: number, c: number) => [number, number, number, number];
    readonly observabilityAngles: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number, number];
    readonly parallelTransport: (a: number, b: number, c: number) => [number, number, number];
    readonly quaternionAngleAxis: (a: number, b: number) => [number, number, number, number];
    readonly quaternionBetween: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly quaternionFromAxisAngle: (a: number, b: number, c: number) => [number, number, number, number];
    readonly quaternionFromMatrix: (a: number, b: number) => [number, number, number, number];
    readonly quaternionFromYawPitchRoll: (a: number, b: number, c: number) => [number, number];
    readonly quaternionInverse: (a: number, b: number) => [number, number, number, number];
    readonly quaternionMultiply: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly quaternionNormalized: (a: number, b: number) => [number, number, number, number];
    readonly quaternionRotate: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly quaternionSlerp: (a: number, b: number, c: number, d: number, e: number) => [number, number, number, number];
    readonly quaternionToMatrix: (a: number, b: number) => [number, number, number, number];
    readonly robustLoss: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly scalarWienerFilter: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly sectionalCurvature: (a: number, b: number, c: number) => [number, number, number];
    readonly signalsCanonicalPlanes: (a: number) => [number, number, number, number];
    readonly signalsInvariantPlanes: (a: number) => [number, number, number];
    readonly signalsMapByReflectionsBatch: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number, number, number];
    readonly signalsMatrixSequenceConvolve: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number, number, number];
    readonly signalsPlanarComponents: (a: number, b: number, c: number, d: number, e: number) => [number, number, number];
    readonly signalsPlanarInverseDft: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number, j: number) => [number, number, number, number];
    readonly signalsPlanarSpectra: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number) => [number, number, number];
    readonly signalsPlanarSpectraDft: (a: number, b: number, c: number, d: number, e: number, f: number, g: number) => [number, number, number];
    readonly signalsPolarDecomposition: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number, number];
    readonly signalsSandwichFourierTransform: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number) => [number, number, number, number];
    readonly signalsScaleRotateBatch: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number, j: number, k: number, l: number, m: number, n: number) => [number, number, number, number];
    readonly signalsVvConvolve: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number, j: number, k: number, l: number, m: number, n: number, o: number, p: number, q: number) => [number, number, number];
    readonly signalsVvConvolveAt: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number, j: number, k: number, l: number, m: number) => [number, number, number, number];
    readonly symmetricSteadyState: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number, number];
    readonly symmetryAnalyticSignal: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly symmetryClassify: (a: number, b: number, c: number) => [number, number, number, number];
    readonly symmetryFractionalDft: (a: number, b: number, c: number) => [number, number, number];
    readonly symmetryHilbert: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly symmetryInverseJointDft: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number, number];
    readonly symmetryJointDft: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly symmetryRungNames: (a: number) => [number, number, number, number];
    readonly symmetrySequenceAnalysis: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly symmetrySequenceSynthesis: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly symmetrySteeredConvolution: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number, number, number];
    readonly symmetryStft: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number, number];
    readonly symmetryTest: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly takeWarnings: () => any;
    readonly version: () => [number, number];
    readonly waffine_distanceToPoint: (a: number, b: number, c: number) => [number, number, number];
    readonly waffine_fromPoints: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly waffine_linearSubspace: (a: number) => number;
    readonly waffine_origin: (a: number) => [number, number];
    readonly waffine_project: (a: number, b: number, c: number) => [number, number, number, number];
    readonly walgebra_bivector: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly walgebra_bladeTerm: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly walgebra_dimension: (a: number) => number;
    readonly walgebra_fromMetric: (a: number, b: number, c: number) => [number, number, number];
    readonly walgebra_fromSignature: (a: number, b: number, c: number) => [number, number, number];
    readonly walgebra_fromSpace: (a: number) => number;
    readonly walgebra_fromTerms: (a: number, b: number, c: number) => [number, number, number];
    readonly walgebra_geometricProductOfVectors: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly walgebra_isOrthogonal: (a: number) => number;
    readonly walgebra_metricMatrix: (a: number, b: number) => [number, number, number, number];
    readonly walgebra_multivector: (a: number, b: number, c: number) => [number, number, number];
    readonly walgebra_open: (a: number, b: number) => [number, number, number];
    readonly walgebra_outerProductOfVectors: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly walgebra_pseudoscalar: (a: number, b: number) => [number, number, number];
    readonly walgebra_randomBlade: (a: number, b: bigint, c: number, d: number) => [number, number, number];
    readonly walgebra_randomMultivector: (a: number, b: bigint, c: number) => [number, number, number];
    readonly walgebra_scalar: (a: number, b: number) => number;
    readonly walgebra_vector: (a: number, b: number, c: number) => [number, number, number];
    readonly walternatingform_add: (a: number, b: number) => [number, number, number];
    readonly walternatingform_components: (a: number) => number;
    readonly walternatingform_degree: (a: number) => number;
    readonly walternatingform_evaluate: (a: number, b: number, c: number) => [number, number, number];
    readonly walternatingform_evaluateBlade: (a: number, b: number) => [number, number, number];
    readonly walternatingform_fromBilinear: (a: number) => [number, number, number];
    readonly walternatingform_fromComponents: (a: number, b: number) => [number, number, number];
    readonly walternatingform_fromMultivector: (a: number, b: number) => [number, number, number];
    readonly walternatingform_get: (a: number, b: number, c: number) => number;
    readonly walternatingform_hodgeDual: (a: number) => [number, number, number];
    readonly walternatingform_innerProduct: (a: number, b: number) => [number, number, number];
    readonly walternatingform_interior: (a: number, b: number) => [number, number, number];
    readonly walternatingform_pullBack: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly walternatingform_times: (a: number, b: number) => number;
    readonly walternatingform_toBilinear: (a: number, b: number) => [number, number, number];
    readonly walternatingform_toMultivector: (a: number) => [number, number, number];
    readonly walternatingform_volume: (a: number) => [number, number, number];
    readonly walternatingform_wedge: (a: number, b: number) => [number, number, number];
    readonly waveragedfilterreport_actual: (a: number) => number;
    readonly waveragedfilterreport_averaged: (a: number) => number;
    readonly waveragedfilterreport_loss: (a: number) => number;
    readonly waveragedfilterreport_new: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number, number];
    readonly waveragedfilterreport_optimal: (a: number) => number;
    readonly wbasisspecs_cga: (a: number, b: number) => [number, number, number];
    readonly wbasisspecs_displayTerms: (a: number, b: number, c: number) => [number, number, number, number];
    readonly wbasisspecs_toLatex: (a: number, b: number, c: number) => [number, number, number, number];
    readonly wbasisspecs_toText: (a: number, b: number, c: number) => [number, number, number, number];
    readonly wbasisspecs_vga: (a: number) => [number, number, number];
    readonly wbilinearform_add: (a: number, b: number) => [number, number, number];
    readonly wbilinearform_compoundMatrix: (a: number, b: number) => [number, number, number, number];
    readonly wbilinearform_evaluate: (a: number, b: number, c: number, d: number, e: number) => [number, number, number];
    readonly wbilinearform_evaluateBlades: (a: number, b: number, c: number) => [number, number, number];
    readonly wbilinearform_evaluateMany: (a: number, b: number, c: number, d: number, e: number) => [number, number, number, number];
    readonly wbilinearform_fromBivector: (a: number) => [number, number, number];
    readonly wbilinearform_fromMatrix: (a: number, b: number, c: number) => [number, number, number];
    readonly wbilinearform_fromMetric: (a: number) => [number, number, number];
    readonly wbilinearform_fromOperator: (a: number) => [number, number, number];
    readonly wbilinearform_isIndefinite: (a: number) => number;
    readonly wbilinearform_isPositiveDefinite: (a: number) => number;
    readonly wbilinearform_isPositiveSemidefinite: (a: number) => number;
    readonly wbilinearform_isSkew: (a: number) => number;
    readonly wbilinearform_isSymmetric: (a: number) => number;
    readonly wbilinearform_matrix: (a: number) => [number, number];
    readonly wbilinearform_nearestPositive: (a: number, b: number) => [number, number, number];
    readonly wbilinearform_nearestPositiveRelativeTo: (a: number, b: number, c: number) => [number, number, number];
    readonly wbilinearform_orthogonalComplement: (a: number, b: number) => [number, number, number];
    readonly wbilinearform_principalAxes: (a: number) => [number, number, number];
    readonly wbilinearform_principalAxesRelativeTo: (a: number, b: number) => [number, number, number];
    readonly wbilinearform_pullBack: (a: number, b: number) => [number, number, number];
    readonly wbilinearform_radical: (a: number) => [number, number, number];
    readonly wbilinearform_rank: (a: number) => number;
    readonly wbilinearform_signature: (a: number) => [number, number];
    readonly wbilinearform_skewPart: (a: number) => [number, number, number];
    readonly wbilinearform_space: (a: number) => number;
    readonly wbilinearform_symmetricPart: (a: number) => [number, number, number];
    readonly wbilinearform_times: (a: number, b: number) => [number, number, number];
    readonly wbilinearform_toBivector: (a: number) => [number, number, number];
    readonly wbilinearform_toOperator: (a: number) => [number, number, number];
    readonly wbilinearform_toQuadraticSpace: (a: number) => [number, number, number];
    readonly wbilinearform_transpose: (a: number) => [number, number, number];
    readonly wbivector_add: (a: number, b: number) => [number, number, number];
    readonly wbivector_applyExponential: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly wbivector_applyExponentialBatch: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wbivector_bchCombinator: (a: number, b: number) => [number, number, number];
    readonly wbivector_cayleyRotor: (a: number) => [number, number, number, number];
    readonly wbivector_coefficientsMatrix: (a: number) => [number, number];
    readonly wbivector_commutator: (a: number, b: number) => [number, number, number];
    readonly wbivector_copy: (a: number) => number;
    readonly wbivector_decomposeToBlades: (a: number) => [number, number, number];
    readonly wbivector_dimensions: (a: number) => number;
    readonly wbivector_exp: (a: number) => [number, number, number];
    readonly wbivector_expMatrix: (a: number) => [number, number, number, number];
    readonly wbivector_generatorMatrix: (a: number) => [number, number];
    readonly wbivector_innerProduct: (a: number, b: number) => [number, number, number];
    readonly wbivector_isSimpleBlade: (a: number) => number;
    readonly wbivector_magnitude: (a: number) => number;
    readonly wbivector_mapUsing: (a: number, b: number, c: number) => [number, number, number];
    readonly wbivector_normSquared: (a: number) => number;
    readonly wbivector_normalized: (a: number) => [number, number, number];
    readonly wbivector_pfaffian: (a: number) => number;
    readonly wbivector_projectVector: (a: number, b: number, c: number) => [number, number, number, number];
    readonly wbivector_slerp: (a: number, b: number, c: number) => [number, number, number];
    readonly wbivector_subtract: (a: number, b: number) => [number, number, number];
    readonly wbivector_times: (a: number, b: number) => [number, number, number];
    readonly wbivectortangent_add: (a: number, b: number) => [number, number, number];
    readonly wbivectortangent_cayley: (a: number) => [number, number, number];
    readonly wbivectortangent_coefficient: (a: number, b: number, c: number) => number;
    readonly wbivectortangent_commutator: (a: number, b: number) => [number, number, number];
    readonly wbivectortangent_constant: (a: number, b: number) => [number, number, number];
    readonly wbivectortangent_copy: (a: number) => number;
    readonly wbivectortangent_count: (a: number) => number;
    readonly wbivectortangent_divide: (a: number, b: number) => [number, number, number];
    readonly wbivectortangent_exp: (a: number) => [number, number, number];
    readonly wbivectortangent_gradientFrom: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly wbivectortangent_innerProduct: (a: number, b: number) => [number, number, number];
    readonly wbivectortangent_leftContractionWithVector: (a: number, b: number) => [number, number, number];
    readonly wbivectortangent_mapUsingSimilitude: (a: number, b: number) => [number, number, number];
    readonly wbivectortangent_normSquared: (a: number) => number;
    readonly wbivectortangent_rate: (a: number, b: number) => [number, number, number, number];
    readonly wbivectortangent_rightContractionWithVector: (a: number, b: number) => [number, number, number];
    readonly wbivectortangent_subtract: (a: number, b: number) => [number, number, number];
    readonly wbivectortangent_times: (a: number, b: number) => [number, number, number];
    readonly wbivectortangent_value: (a: number) => number;
    readonly wbivectortangent_withRates: (a: number, b: number, c: number) => [number, number, number];
    readonly wboostandrotation_bivector: (a: number) => number;
    readonly wboostandrotation_boost: (a: number) => number;
    readonly wboostandrotation_observer: (a: number) => [number, number];
    readonly wboostandrotation_rapidity: (a: number) => number;
    readonly wboostandrotation_rotation: (a: number) => number;
    readonly wboostandrotation_velocity: (a: number) => [number, number];
    readonly wcga_bladeKind: (a: number, b: number) => [number, number];
    readonly wcga_canonical: (a: number) => [number, number, number];
    readonly wcga_decodeIpns: (a: number, b: number) => [number, number, number];
    readonly wcga_decodeOpns: (a: number, b: number) => [number, number, number];
    readonly wcga_ei: (a: number, b: number) => [number, number, number];
    readonly wcga_eo: (a: number, b: number) => [number, number, number];
    readonly wcga_euclideanDimensions: (a: number) => number;
    readonly wcga_euclideanSpace: (a: number) => number;
    readonly wcga_hyperPlaneReflection: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wcga_ipnsContainsPoint: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wcga_ipnsDirection: (a: number, b: number, c: number) => [number, number, number];
    readonly wcga_ipnsFlat: (a: number, b: number, c: number, d: number, e: number) => [number, number, number];
    readonly wcga_ipnsHyperPlane: (a: number, b: number, c: number, d: number, e: number) => [number, number, number];
    readonly wcga_ipnsHyperSphere: (a: number, b: number, c: number, d: number, e: number) => [number, number, number];
    readonly wcga_ipnsRound: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number];
    readonly wcga_ipnsTangent: (a: number, b: number, c: number, d: number, e: number) => [number, number, number];
    readonly wcga_layout: (a: number) => [number, number];
    readonly wcga_loxodromic: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number];
    readonly wcga_mapPoints: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wcga_minkowskiSpace: (a: number) => number;
    readonly wcga_normalizeBlade: (a: number, b: number) => [number, number, number];
    readonly wcga_opnsDirection: (a: number, b: number, c: number) => [number, number, number];
    readonly wcga_opnsFlat: (a: number, b: number, c: number, d: number, e: number) => [number, number, number];
    readonly wcga_opnsFlatDistanceToPoint: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wcga_opnsRound: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number];
    readonly wcga_opnsRoundDistanceToPoint: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wcga_opnsTangent: (a: number, b: number, c: number, d: number, e: number) => [number, number, number];
    readonly wcga_point: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wcga_pointReflection: (a: number, b: number, c: number) => [number, number, number];
    readonly wcga_repr: (a: number) => [number, number];
    readonly wcga_rotationAroundAxis3d: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number];
    readonly wcga_scaling: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wcga_screwMotion3d: (a: number, b: number, c: number, d: number, e: number, f: number, g: number) => [number, number, number];
    readonly wcga_sphericalInversion: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wcga_translation: (a: number, b: number, c: number) => [number, number, number];
    readonly wcga_transversion: (a: number, b: number, c: number) => [number, number, number];
    readonly wcga_witt: (a: number) => [number, number, number];
    readonly wcgacomponents_center: (a: number) => [number, number];
    readonly wcgacomponents_kind: (a: number) => [number, number];
    readonly wcgacomponents_pointPairEndpoints: (a: number) => [number, number, number, number];
    readonly wcgacomponents_signedRadius: (a: number) => number;
    readonly wcgacomponents_squaredRadius: (a: number) => number;
    readonly wcgacomponents_supportingPoints: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wcgacomponents_toString: (a: number) => [number, number, number, number];
    readonly wcgacomponents_vgaAttitude: (a: number, b: number) => [number, number, number];
    readonly wcgacomponents_vgaNormal: (a: number, b: number) => [number, number, number];
    readonly wcgacomponents_weight: (a: number) => number;
    readonly wcomplexarray_cols: (a: number) => number;
    readonly wcomplexarray_im: (a: number) => [number, number];
    readonly wcomplexarray_omegas: (a: number) => [number, number];
    readonly wcomplexarray_re: (a: number) => [number, number];
    readonly wcomplexarray_rows: (a: number) => number;
    readonly wconformalspace_center: (a: number, b: number) => [number, number, number, number];
    readonly wconformalspace_create: (a: number) => [number, number, number];
    readonly wconformalspace_distanceFromOrigin: (a: number, b: number) => [number, number, number];
    readonly wconformalspace_flatThrough: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wconformalspace_hyperplane: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wconformalspace_normal: (a: number, b: number) => [number, number, number, number];
    readonly wconformalspace_point: (a: number, b: number, c: number) => [number, number, number];
    readonly wconformalspace_roundThrough: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wconformalspace_sphere: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wconformalspace_squaredDistance: (a: number, b: number, c: number) => [number, number, number];
    readonly wconformalspace_squaredRadius: (a: number, b: number) => [number, number, number];
    readonly wconformalspace_toIpns: (a: number, b: number) => [number, number, number];
    readonly wconformalspace_toOpns: (a: number, b: number) => [number, number, number];
    readonly wcovariance_block: (a: number, b: number, c: number) => number;
    readonly wcovariance_circularityCoefficients: (a: number) => [number, number, number, number];
    readonly wcovariance_copy: (a: number) => number;
    readonly wcovariance_deviations: (a: number) => [number, number];
    readonly wcovariance_dimension: (a: number) => number;
    readonly wcovariance_distance: (a: number, b: number) => [number, number, number];
    readonly wcovariance_fromBlade: (a: number) => [number, number, number];
    readonly wcovariance_fromDeviations: (a: number, b: number) => [number, number, number];
    readonly wcovariance_fromMatrix: (a: number, b: number, c: number) => [number, number, number];
    readonly wcovariance_fromRoot: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wcovariance_isFinite: (a: number) => number;
    readonly wcovariance_join: (a: number, b: number) => number;
    readonly wcovariance_map: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wcovariance_matrix: (a: number) => [number, number, number, number];
    readonly wcovariance_normalizedSquare: (a: number, b: number, c: number) => number;
    readonly wcovariance_plus: (a: number, b: number) => number;
    readonly wcovariance_root: (a: number) => [number, number];
    readonly wcovariance_toBlade: (a: number) => [number, number, number];
    readonly wcovariance_unknown: (a: number) => number;
    readonly wcovariance_unknownDirections: (a: number) => [number, number];
    readonly wcovariance_unknownIn: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wcovariance_zero: (a: number) => number;
    readonly wdifferentialform_add: (a: number, b: number) => [number, number, number];
    readonly wdifferentialform_algebra: (a: number) => number;
    readonly wdifferentialform_at: (a: number, b: number) => [number, number, number];
    readonly wdifferentialform_codifferential: (a: number) => [number, number, number];
    readonly wdifferentialform_components: (a: number, b: number) => [number, number, number];
    readonly wdifferentialform_constant: (a: number) => [number, number, number];
    readonly wdifferentialform_degree: (a: number) => number;
    readonly wdifferentialform_exteriorDerivative: (a: number) => [number, number, number];
    readonly wdifferentialform_field: (a: number, b: number) => [number, number, number];
    readonly wdifferentialform_flux: (a: number, b: any) => [number, number, number];
    readonly wdifferentialform_fromField: (a: number, b: number, c: any) => [number, number, number];
    readonly wdifferentialform_fromFunction: (a: number, b: number, c: any) => [number, number, number];
    readonly wdifferentialform_hodgeDual: (a: number) => number;
    readonly wdifferentialform_integrate: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wdifferentialform_integrateAdaptive: (a: number, b: number, c: number, d: number, e: number, f: number, g: number) => [number, number, number];
    readonly wdifferentialform_interior: (a: number, b: any) => [number, number, number];
    readonly wdifferentialform_isClosed: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wdifferentialform_laplacian: (a: number) => [number, number, number];
    readonly wdifferentialform_potential: (a: number, b: number, c: number) => [number, number, number];
    readonly wdifferentialform_pullBack: (a: number, b: any, c: number) => [number, number, number];
    readonly wdifferentialform_times: (a: number, b: number) => number;
    readonly wdifferentialform_wedge: (a: number, b: number) => number;
    readonly wfilterstep_apply: (a: number, b: number, c: number) => [number, number, number];
    readonly wfilterstep_new: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number, number];
    readonly wfilterstep_steadyState: (a: number) => [number, number, number];
    readonly wgaussian_covariance: (a: number) => number;
    readonly wgaussian_map: (a: number, b: number, c: any, d: number) => [number, number, number];
    readonly wgaussian_mapQuadrature: (a: number, b: number, c: any, d: number, e: number) => [number, number, number];
    readonly wgaussian_mapUnscented: (a: number, b: number, c: any, d: number) => [number, number, number];
    readonly wgaussian_mean: (a: number) => number;
    readonly wgaussian_new: (a: number, b: number, c: number) => [number, number, number];
    readonly wgaussian_normalizedErrorSquared: (a: number, b: number) => [number, number, number];
    readonly wgaussian_sample: (a: number, b: number, c: number) => [number, number, number, number];
    readonly wgaussian_states: (a: number) => number;
    readonly wgeometrycalculus_cga: (a: number, b: number) => number;
    readonly wgeometrycalculus_decodePoint: (a: number, b: number) => [number, number, number];
    readonly wgeometrycalculus_euclideanRotation: (a: number, b: number) => [number, number, number];
    readonly wgeometrycalculus_flatDistanceToPoint: (a: number, b: number, c: number) => [number, number, number];
    readonly wgeometrycalculus_ipnsHyperSphere: (a: number, b: number, c: number) => [number, number, number];
    readonly wgeometrycalculus_pga: (a: number, b: number) => number;
    readonly wgeometrycalculus_point: (a: number, b: number) => [number, number, number];
    readonly wgeometrycalculus_rotationAroundAxis3D: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wgeometrycalculus_rotationAroundPoint2D: (a: number, b: number, c: number) => [number, number, number];
    readonly wgeometrycalculus_roundCenter: (a: number, b: number) => [number, number, number];
    readonly wgeometrycalculus_roundSquaredRadius: (a: number, b: number) => [number, number, number];
    readonly wgeometrycalculus_scaling: (a: number, b: number, c: number) => [number, number, number];
    readonly wgeometrycalculus_sphereCenter: (a: number, b: number) => [number, number, number];
    readonly wgeometrycalculus_sphereSquaredRadius: (a: number, b: number) => [number, number, number];
    readonly wgeometrycalculus_translation: (a: number, b: number) => [number, number, number];
    readonly wharmonicspectrum_analyze: (a: number, b: number, c: number, d: number, e: number) => [number, number, number];
    readonly wharmonicspectrum_component: (a: number, b: number) => [number, number, number, number];
    readonly wharmonicspectrum_count: (a: number) => number;
    readonly wharmonicspectrum_energy: (a: number) => number;
    readonly wharmonicspectrum_phasor: (a: number, b: number) => [number, number, number];
    readonly wharmonicspectrum_reconstruct: (a: number) => [number, number];
    readonly winertialfilter_addLandmark: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly winertialfilter_biases: (a: number) => [number, number];
    readonly winertialfilter_covariance: (a: number) => number;
    readonly winertialfilter_landmarks: (a: number) => [number, number];
    readonly winertialfilter_logLikelihood: (a: number) => number;
    readonly winertialfilter_new: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number, j: number, k: number, l: number, m: number, n: number, o: number, p: number, q: number, r: number) => [number, number, number];
    readonly winertialfilter_position: (a: number) => [number, number];
    readonly winertialfilter_predict: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number];
    readonly winertialfilter_rotation: (a: number) => [number, number];
    readonly winertialfilter_tell: (a: number, b: number) => void;
    readonly winertialfilter_updateDirections: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number];
    readonly winertialfilter_updateLandmarks: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number];
    readonly winertialfilter_updatePoints: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number];
    readonly winertialfilter_updatePosition: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number];
    readonly winertialfilter_updateVelocity: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number];
    readonly winertialfilter_vector: (a: number, b: number) => [number, number, number];
    readonly winertialfilter_velocity: (a: number) => [number, number];
    readonly wintegralestimate_value: (a: number) => any;
    readonly wintegrationdomain_add: (a: number, b: number) => [number, number, number];
    readonly wintegrationdomain_boundary: (a: number) => number;
    readonly wintegrationdomain_cone: (a: number, b: number) => [number, number, number];
    readonly wintegrationdomain_count: (a: number) => number;
    readonly wintegrationdomain_dimension: (a: number) => number;
    readonly wintegrationdomain_directedMeasure: (a: number, b: number, c: number) => [number, number, number];
    readonly wintegrationdomain_fromParametrization: (a: any, b: number, c: number, d: number, e: number, f: number) => [number, number, number];
    readonly wintegrationdomain_integrate: (a: number, b: any, c: number, d: number) => [number, number, number];
    readonly wintegrationdomain_integrateAdaptive: (a: number, b: any, c: number, d: number, e: number, f: number, g: number) => [number, number, number];
    readonly wintegrationdomain_integrateDirected: (a: number, b: any, c: number, d: number) => [number, number, number];
    readonly wintegrationdomain_integrateDirectedAdaptive: (a: number, b: any, c: number, d: number, e: number, f: number, g: number) => [number, number, number];
    readonly wintegrationdomain_measure: (a: number, b: number, c: number) => [number, number, number];
    readonly wintegrationdomain_mesh: (a: number, b: number, c: number, d: number, e: number, f: number, g: number) => [number, number, number];
    readonly wintegrationdomain_moments: (a: number, b: number, c: number, d: number, e: number) => [number, number, number];
    readonly wintegrationdomain_parallelepiped: (a: number, b: number, c: number) => [number, number, number];
    readonly wintegrationdomain_reversed: (a: number) => number;
    readonly wkalmanfilter_estimate: (a: number) => number;
    readonly wkalmanfilter_logLikelihood: (a: number) => number;
    readonly wkalmanfilter_new: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number];
    readonly wkalmanfilter_predict: (a: number, b: any, c: number) => [number, number];
    readonly wkalmanfilter_predictUnscented: (a: number, b: any, c: number) => [number, number];
    readonly wkalmanfilter_predictWith: (a: number, b: any) => [number, number];
    readonly wkalmanfilter_smooth: (a: number) => [number, number, number, number];
    readonly wkalmanfilter_tell: (a: number, b: number) => void;
    readonly wkalmanfilter_updateNumbers: (a: number, b: any, c: number, d: number, e: number, f: number, g: number, h: number, i: number, j: number, k: number) => [number, number, number];
    readonly wkalmanfilter_updateState: (a: number, b: any, c: number, d: number, e: number, f: number, g: number, h: number, i: number) => [number, number, number];
    readonly wlinearkalmanfilter_copy: (a: number) => number;
    readonly wlinearkalmanfilter_covariance: (a: number) => number;
    readonly wlinearkalmanfilter_logLikelihood: (a: number) => number;
    readonly wlinearkalmanfilter_mean: (a: number) => [number, number];
    readonly wlinearkalmanfilter_new: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wlinearkalmanfilter_predict: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number];
    readonly wlinearkalmanfilter_smooth: (a: number) => [number, number, number, number];
    readonly wlinearkalmanfilter_tell: (a: number, b: number) => void;
    readonly wlinearkalmanfilter_update: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number, number];
    readonly wmanifoldpoint_curvatureBivector: (a: number, b: number, c: number) => [number, number, number];
    readonly wmanifoldpoint_fromEquations: (a: any, b: number, c: number) => [number, number, number];
    readonly wmanifoldpoint_fromParametrization: (a: any, b: number, c: number, d: number) => [number, number, number];
    readonly wmanifoldpoint_gramMatrix: (a: number) => [number, number];
    readonly wmanifoldpoint_laplacian: (a: number, b: any) => [number, number, number];
    readonly wmanifoldpoint_meanCurvature: (a: number) => [number, number, number];
    readonly wmanifoldpoint_normal: (a: number) => [number, number, number];
    readonly wmanifoldpoint_position: (a: number) => number;
    readonly wmanifoldpoint_principalCurvatures: (a: number) => [number, number, number, number];
    readonly wmanifoldpoint_scalarCurvature: (a: number) => number;
    readonly wmanifoldpoint_shapeOperator: (a: number, b: number) => [number, number, number];
    readonly wmanifoldpoint_tangentBlade: (a: number) => number;
    readonly wmanifoldpoint_vectorDerivative: (a: number, b: any, c: number, d: number, e: number) => [number, number, number];
    readonly wmapfitoptions_fitLinear: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number) => [number, number, number];
    readonly wmapfitoptions_fitProjective: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number, j: number, k: number, l: number, m: number, n: number, o: number, p: number, q: number, r: number, s: number, t: number) => [number, number, number];
    readonly wmapfitoptions_new: (a: number, b: number, c: number, d: number, e: number, f: number, g: number) => [number, number, number];
    readonly wmapfitresult_covariance: (a: number) => [number, number];
    readonly wmapfitresult_error: (a: number) => number;
    readonly wmapfitresult_isConverged: (a: number) => number;
    readonly wmapfitresult_iterations: (a: number) => number;
    readonly wmapfitresult_lineResiduals: (a: number) => [number, number];
    readonly wmapfitresult_linearMap: (a: number) => number;
    readonly wmapfitresult_pointCovariance: (a: number, b: number, c: number) => [number, number, number, number];
    readonly wmapfitresult_projectiveMap: (a: number) => number;
    readonly wmapfitresult_residuals: (a: number) => [number, number];
    readonly wmapfitresult_standardDeviation: (a: number) => number;
    readonly wmapfitresult_subspaceCovariance: (a: number, b: number, c: number) => [number, number, number];
    readonly wmapfitresult_weights: (a: number) => [number, number];
    readonly wmappolardecomposition_isometry: (a: number) => number;
    readonly wmappolardecomposition_outputStretch: (a: number) => [number, number, number];
    readonly wmappolardecomposition_stretch: (a: number) => number;
    readonly wmapsequence_count: (a: number) => number;
    readonly wmapsequence_dimension: (a: number) => number;
    readonly wmapsequence_factor: (a: number, b: number, c: number, d: number, e: number, f: number, g: number) => [number, number, number];
    readonly wmapsequence_inverse: (a: number) => [number, number, number];
    readonly wmapsequence_item: (a: number, b: number) => [number, number, number, number];
    readonly wmapsequence_reduced: (a: number) => [number, number, number];
    readonly wmapsequence_toMatrix: (a: number) => [number, number];
    readonly wmapsequence_toReflections: (a: number) => [number, number, number];
    readonly wmodedecomposition_blocks: (a: number, b: number, c: number) => [number, number, number, number];
    readonly wmodedecomposition_classDimension: (a: number) => number;
    readonly wmodedecomposition_count: (a: number) => number;
    readonly wmodedecomposition_defect: (a: number, b: number, c: number) => [number, number, number];
    readonly wmodedecomposition_new: (a: number) => [number, number, number];
    readonly wmodedecomposition_projector: (a: number, b: number) => [number, number, number, number];
    readonly wmodedecomposition_sizes: (a: number) => [number, number];
    readonly wmodedecomposition_types: (a: number) => [number, number];
    readonly wmoments_centroid: (a: number) => number;
    readonly wmoments_inertia: (a: number, b: number, c: number) => [number, number, number];
    readonly wmoments_mass: (a: number) => number;
    readonly wmoments_secondMoment: (a: number, b: number) => [number, number, number, number];
    readonly wmotorestimate_covariance: (a: number) => number;
    readonly wmotorestimate_mean: (a: number) => number;
    readonly wmotorfilter_estimate: (a: number) => number;
    readonly wmotorfilter_logLikelihood: (a: number) => number;
    readonly wmotorfilter_new: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number, number];
    readonly wmotorfilter_normalizedErrorSquared: (a: number, b: number) => [number, number, number];
    readonly wmotorfilter_predictMotion: (a: number, b: number, c: number, d: number, e: number) => [number, number];
    readonly wmotorfilter_predictVelocity: (a: number, b: number, c: number, d: number, e: number, f: number, g: number) => [number, number];
    readonly wmotorfilter_sample: (a: number, b: number, c: number) => [number, number, number, number];
    readonly wmotorfilter_smooth: (a: number) => [number, number, number, number];
    readonly wmotorfilter_tell: (a: number, b: number) => void;
    readonly wmotorfilter_updateCameraLines: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number, j: number, k: number, l: number, m: number) => [number, number, number];
    readonly wmotorfilter_updateCameraPoints: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number) => [number, number, number];
    readonly wmotorfilter_updateDirections: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number, number];
    readonly wmotorfilter_updateNumbers: (a: number, b: any, c: number, d: number, e: number) => [number, number, number];
    readonly wmotorfilter_updatePlanes: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number, j: number, k: number, l: number) => [number, number, number];
    readonly wmotorfilter_updatePoints: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number, number];
    readonly wmotorfilter_updatePointsOnPlanes: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number, j: number) => [number, number, number];
    readonly wmotorstates_cga: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wmotorstates_change: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number, number];
    readonly wmotorstates_changeVersor: (a: number, b: number, c: number) => [number, number, number];
    readonly wmotorstates_covariance: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wmotorstates_decode: (a: number, b: number) => [number, number, number, number];
    readonly wmotorstates_difference: (a: number, b: number, c: number) => [number, number, number, number];
    readonly wmotorstates_dimension: (a: number) => number;
    readonly wmotorstates_encode: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number];
    readonly wmotorstates_moveBy: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wmotorstates_n: (a: number) => number;
    readonly wmotorstates_pga: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wmotorstates_poseSymmetry: (a: number, b: number, c: number) => [number, number, number];
    readonly wmotorstates_toStates: (a: number) => number;
    readonly wmultivector_add: (a: number, b: number) => [number, number, number];
    readonly wmultivector_algebra: (a: number) => number;
    readonly wmultivector_antiCommutator: (a: number, b: number) => [number, number, number];
    readonly wmultivector_cliffordConjugate: (a: number) => number;
    readonly wmultivector_coefficients: (a: number) => [number, number, number, number];
    readonly wmultivector_commutator: (a: number, b: number) => [number, number, number];
    readonly wmultivector_copy: (a: number) => number;
    readonly wmultivector_cos: (a: number) => [number, number, number];
    readonly wmultivector_cosh: (a: number) => [number, number, number];
    readonly wmultivector_dropSmallTerms: (a: number, b: number) => number;
    readonly wmultivector_dual: (a: number, b: number) => [number, number, number];
    readonly wmultivector_enorm: (a: number) => number;
    readonly wmultivector_enormalized: (a: number) => [number, number, number];
    readonly wmultivector_evenPart: (a: number) => number;
    readonly wmultivector_exp: (a: number) => [number, number, number];
    readonly wmultivector_fdp: (a: number, b: number) => [number, number, number];
    readonly wmultivector_fromBivector: (a: number) => [number, number, number];
    readonly wmultivector_fromCoefficients: (a: number, b: number, c: number, d: number, e: number) => [number, number, number];
    readonly wmultivector_fromSimilitude: (a: number) => [number, number, number];
    readonly wmultivector_fromSubspace: (a: number) => [number, number, number];
    readonly wmultivector_gp: (a: number, b: number) => [number, number, number];
    readonly wmultivector_grade: (a: number, b: number) => number;
    readonly wmultivector_gradeInvolution: (a: number) => number;
    readonly wmultivector_grades: (a: number, b: number) => [number, number];
    readonly wmultivector_hip: (a: number, b: number) => [number, number, number];
    readonly wmultivector_invariantPlanes: (a: number) => [number, number, number, number];
    readonly wmultivector_inverse: (a: number) => [number, number, number];
    readonly wmultivector_isBlade: (a: number, b: number) => number;
    readonly wmultivector_isClose: (a: number, b: number, c: number, d: number) => number;
    readonly wmultivector_isVersor: (a: number, b: number) => number;
    readonly wmultivector_lc: (a: number, b: number) => [number, number, number];
    readonly wmultivector_normSquared: (a: number) => number;
    readonly wmultivector_normalized: (a: number) => [number, number, number];
    readonly wmultivector_oddPart: (a: number) => number;
    readonly wmultivector_op: (a: number, b: number) => [number, number, number];
    readonly wmultivector_product: (a: number, b: number, c: number, d: number, e: number) => [number, number, number];
    readonly wmultivector_rc: (a: number, b: number) => [number, number, number];
    readonly wmultivector_reverse: (a: number) => number;
    readonly wmultivector_scalarPart: (a: number) => number;
    readonly wmultivector_scalarProduct: (a: number, b: number) => [number, number, number];
    readonly wmultivector_sin: (a: number) => [number, number, number];
    readonly wmultivector_sinh: (a: number) => [number, number, number];
    readonly wmultivector_subtract: (a: number, b: number) => [number, number, number];
    readonly wmultivector_terms: (a: number) => [number, number];
    readonly wmultivector_times: (a: number, b: number) => number;
    readonly wmultivector_toArray: (a: number, b: number) => [number, number, number, number];
    readonly wmultivector_toBivector: (a: number, b: number) => [number, number, number];
    readonly wmultivector_toLatex: (a: number) => [number, number];
    readonly wmultivector_toSimilitude: (a: number, b: number, c: number) => [number, number, number];
    readonly wmultivector_toSkewMatrix: (a: number, b: number) => [number, number, number, number];
    readonly wmultivector_toString: (a: number) => [number, number];
    readonly wmultivector_toSubspace: (a: number, b: number) => [number, number, number];
    readonly wmultivector_undual: (a: number, b: number) => [number, number, number];
    readonly wmultivector_vector: (a: number, b: number, c: number, d: number, e: number) => [number, number, number];
    readonly wmultivector_vectorPart: (a: number, b: number) => [number, number, number, number];
    readonly wmultivector_versorInverse: (a: number) => [number, number, number];
    readonly wmultivectorjet_add: (a: number, b: number) => [number, number, number];
    readonly wmultivectorjet_antiCommutator: (a: number, b: number) => [number, number, number];
    readonly wmultivectorjet_cliffordConjugate: (a: number) => number;
    readonly wmultivectorjet_commutator: (a: number, b: number) => [number, number, number];
    readonly wmultivectorjet_constantLike: (a: number, b: number) => number;
    readonly wmultivectorjet_copy: (a: number) => number;
    readonly wmultivectorjet_cos: (a: number) => [number, number, number];
    readonly wmultivectorjet_cosh: (a: number) => [number, number, number];
    readonly wmultivectorjet_derivative: (a: number, b: number) => number;
    readonly wmultivectorjet_dual: (a: number) => [number, number, number];
    readonly wmultivectorjet_exp: (a: number) => [number, number, number];
    readonly wmultivectorjet_fdp: (a: number, b: number) => [number, number, number];
    readonly wmultivectorjet_fromScalar: (a: number, b: number) => number;
    readonly wmultivectorjet_get: (a: number, b: number, c: number) => number;
    readonly wmultivectorjet_gp: (a: number, b: number) => [number, number, number];
    readonly wmultivectorjet_grade: (a: number, b: number) => number;
    readonly wmultivectorjet_gradeInvolution: (a: number) => number;
    readonly wmultivectorjet_hip: (a: number, b: number) => [number, number, number];
    readonly wmultivectorjet_inverse: (a: number) => [number, number, number];
    readonly wmultivectorjet_lc: (a: number, b: number) => [number, number, number];
    readonly wmultivectorjet_norm: (a: number) => [number, number, number];
    readonly wmultivectorjet_normSquared: (a: number) => [number, number, number];
    readonly wmultivectorjet_normalized: (a: number) => [number, number, number];
    readonly wmultivectorjet_op: (a: number, b: number) => [number, number, number];
    readonly wmultivectorjet_pow: (a: number, b: number) => [number, number, number];
    readonly wmultivectorjet_rc: (a: number, b: number) => [number, number, number];
    readonly wmultivectorjet_reverse: (a: number) => number;
    readonly wmultivectorjet_scalarLike: (a: number, b: number) => number;
    readonly wmultivectorjet_scaled: (a: number, b: number) => [number, number, number];
    readonly wmultivectorjet_sin: (a: number) => [number, number, number];
    readonly wmultivectorjet_sinh: (a: number) => [number, number, number];
    readonly wmultivectorjet_sp: (a: number, b: number) => [number, number, number];
    readonly wmultivectorjet_subtract: (a: number, b: number) => [number, number, number];
    readonly wmultivectorjet_times: (a: number, b: number) => number;
    readonly wmultivectorjet_timesJet: (a: number, b: number) => [number, number, number];
    readonly wmultivectorjet_undual: (a: number) => [number, number, number];
    readonly wmultivectorjet_value: (a: number) => number;
    readonly wmultivectorjet_variable: (a: number, b: number, c: number) => [number, number, number];
    readonly wmultivectorjet_versorInverse: (a: number) => [number, number, number];
    readonly wnoise_any: (a: number) => number;
    readonly wnoise_estimate: (a: number) => number;
    readonly wnoise_mapped: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wnoise_same: (a: number) => number;
    readonly wnoise_sized: (a: number, b: number) => [number, number, number];
    readonly wnoise_variances: (a: number, b: number) => number;
    readonly wnoiseestimate_dimension: (a: number) => number;
    readonly wnoiseestimate_isFixed: (a: number) => number;
    readonly wnoiseestimate_matrix: (a: number) => [number, number];
    readonly wnoiseestimate_new: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number, number];
    readonly wnoiseestimate_same: (a: number) => number;
    readonly wnoiseestimate_setFixed: (a: number, b: number) => void;
    readonly wnoiseestimate_varianceDeviations: (a: number) => [number, number, number, number];
    readonly wobjectfit_attitude: (a: number) => number;
    readonly wobjectfit_center: (a: number) => [number, number];
    readonly wobjectfit_flat: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number];
    readonly wobjectfit_radius: (a: number) => number;
    readonly wobjectfit_round: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number];
    readonly wobjectfit_squaredError: (a: number) => number;
    readonly wobjectfit_subspace: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wouterderivation_add: (a: number, b: number) => [number, number, number];
    readonly wouterderivation_commutator: (a: number, b: number) => [number, number, number];
    readonly wouterderivation_compoundMatrix: (a: number, b: number) => [number, number, number, number];
    readonly wouterderivation_copy: (a: number) => number;
    readonly wouterderivation_exp: (a: number, b: number) => [number, number, number];
    readonly wouterderivation_fromBivector: (a: number) => [number, number, number];
    readonly wouterderivation_fromMatrix: (a: number, b: number, c: number) => [number, number, number];
    readonly wouterderivation_generatesIsometries: (a: number) => number;
    readonly wouterderivation_magnusExp: (a: any, b: number, c: number, d: number) => [number, number, number];
    readonly wouterderivation_magnusExpOfSamples: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wouterderivation_mapBivector: (a: number, b: number) => [number, number, number];
    readonly wouterderivation_mapMultivector: (a: number, b: number) => [number, number, number];
    readonly wouterderivation_matrix: (a: number) => [number, number];
    readonly wouterderivation_rateOf: (a: number, b: number) => [number, number, number];
    readonly wouterderivation_skewBivector: (a: number) => [number, number, number];
    readonly wouterderivation_space: (a: number) => number;
    readonly wouterderivation_symmetricPart: (a: number) => [number, number, number];
    readonly wouterderivation_times: (a: number, b: number) => [number, number, number];
    readonly wouterderivation_toOutermorphism: (a: number) => number;
    readonly wouterderivation_trace: (a: number) => [number, number, number];
    readonly woutermorphism_apply: (a: number, b: number) => [number, number, number];
    readonly woutermorphism_compoundMatrix: (a: number, b: number, c: number) => [number, number, number, number];
    readonly woutermorphism_create: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly woutermorphism_determinant: (a: number, b: number) => [number, number, number];
    readonly woutermorphism_toMatrix: (a: number, b: number) => [number, number, number, number];
    readonly woutermorphism_transpose: (a: number) => [number, number, number];
    readonly woutermorphismsvd_inputSubspace: (a: number, b: number) => [number, number, number];
    readonly woutermorphismsvd_inputVectors: (a: number) => [number, number];
    readonly woutermorphismsvd_largestGain: (a: number, b: number) => [number, number, number];
    readonly woutermorphismsvd_outputSubspace: (a: number, b: number) => [number, number, number];
    readonly woutermorphismsvd_outputVectors: (a: number) => [number, number];
    readonly woutermorphismsvd_rank: (a: number) => number;
    readonly woutermorphismsvd_singularValues: (a: number) => [number, number];
    readonly woutermorphismsvd_smallestGain: (a: number, b: number) => [number, number, number];
    readonly wpga_create: (a: number) => [number, number, number];
    readonly wpga_galileanSpace: (a: number) => number;
    readonly wpga_hyperPlane: (a: number, b: number, c: number, d: number, e: number) => [number, number, number];
    readonly wpga_hyperPlaneReflection: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wpga_line: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number];
    readonly wpga_point: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wpga_pointReflection: (a: number, b: number, c: number) => [number, number, number];
    readonly wpga_reflection: (a: number, b: number) => [number, number, number];
    readonly wpga_rotationAroundAxis3d: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number];
    readonly wpga_translation: (a: number, b: number, c: number) => [number, number, number];
    readonly wplanes_planes: (a: number) => [number, number];
    readonly wplanes_rates: (a: number) => [number, number];
    readonly wpolardecomposition_activeMask: (a: number, b: number, c: number, d: number, e: number) => [number, number, number, number];
    readonly wpolardecomposition_angles: (a: number) => [number, number];
    readonly wpolardecomposition_cosines: (a: number) => [number, number];
    readonly wpolardecomposition_count: (a: number) => number;
    readonly wpolardecomposition_dimensions: (a: number) => number;
    readonly wpolardecomposition_magnitudes: (a: number) => [number, number];
    readonly wpolardecomposition_planeVectors: (a: number) => [number, number];
    readonly wpolardecomposition_reference: (a: number) => number;
    readonly wpolardecomposition_reflectionNormals: (a: number, b: number, c: number, d: number, e: number) => [number, number, number, number];
    readonly wpolardecomposition_rotationMatrices: (a: number, b: number, c: number, d: number, e: number) => [number, number, number, number];
    readonly wpolardecomposition_scaleRotate: (a: number, b: number, c: number, d: number, e: number, f: number, g: number) => [number, number, number, number];
    readonly wpolardecomposition_similarityMatrices: (a: number, b: number, c: number, d: number, e: number) => [number, number, number, number];
    readonly wpolardecomposition_similitudes: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number];
    readonly wpolardecomposition_sines: (a: number) => [number, number];
    readonly wpolardecomposition_status: (a: number) => [number, number];
    readonly wpolarization_create: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number, number];
    readonly wpolarization_energy: (a: number) => number;
    readonly wpolarization_isLinear: (a: number) => number;
    readonly wpolarization_outOfPlaneResidual: (a: number) => number;
    readonly wpolarization_phasor: (a: number, b: number) => number;
    readonly wpolarization_radii: (a: number) => [number, number];
    readonly wpolarization_semiMajor: (a: number) => number;
    readonly wpolarization_semiMinor: (a: number) => number;
    readonly wpolyphaseestimate_amplitudeDeviations: (a: number) => [number, number];
    readonly wpolyphaseestimate_amplitudes: (a: number) => [number, number];
    readonly wpolyphaseestimate_ellipse: (a: number, b: number, c: number) => [number, number, number];
    readonly wpolyphaseestimate_frequencies: (a: number) => [number, number];
    readonly wpolyphaseestimate_frequencyDeviations: (a: number) => [number, number];
    readonly wpolyphaseestimate_phasePhasors: (a: number, b: number, c: number) => number;
    readonly wpolyphaseestimate_phaseValues: (a: number) => [number, number];
    readonly wpolyphaseestimate_phasors: (a: number) => number;
    readonly wpolyphaseestimate_synchronousPhasors: (a: number) => number;
    readonly wpolyphaseestimate_time: (a: number) => number;
    readonly wpolyphasetracker_estimate: (a: number) => number;
    readonly wpolyphasetracker_logLikelihood: (a: number) => number;
    readonly wpolyphasetracker_new: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number, j: number, k: number, l: number, m: number, n: number, o: number, p: number, q: number) => [number, number, number];
    readonly wpolyphasetracker_smooth: (a: number) => [number, number, number, number];
    readonly wpolyphasetracker_tell: (a: number, b: number) => void;
    readonly wpolyphasetracker_track: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number, number];
    readonly wpolyphasetracker_update: (a: number, b: number, c: number, d: number, e: number) => [number, number, number];
    readonly wpolyphasetracker_usesModes: (a: number) => number;
    readonly wposesymmetry_defect: (a: number, b: number) => [number, number, number];
    readonly wposesymmetry_modeCount: (a: number) => number;
    readonly wposesymmetry_order: (a: number) => number;
    readonly wposesymmetry_pattern: (a: number) => [number, number];
    readonly wprediction_new: (a: number, b: number, c: number, d: number) => number;
    readonly wprincipalaxes_subspace: (a: number, b: number, c: number) => [number, number, number];
    readonly wprincipalaxes_values: (a: number) => [number, number];
    readonly wprincipalaxes_vectors: (a: number) => [number, number];
    readonly wprincipalaxes_withValues: (a: number, b: number, c: number) => [number, number, number];
    readonly wprojectivemap_affine: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number];
    readonly wprojectivemap_camera: (a: number, b: number, c: number, d: number, e: number, f: number, g: number) => [number, number, number];
    readonly wprojectivemap_cameraParameters: (a: number) => [number, number, number, number];
    readonly wprojectivemap_center: (a: number) => [number, number, number, number];
    readonly wprojectivemap_cols: (a: number) => number;
    readonly wprojectivemap_compose: (a: number, b: number) => [number, number, number];
    readonly wprojectivemap_depths: (a: number, b: number, c: number) => [number, number, number, number];
    readonly wprojectivemap_homography: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wprojectivemap_inputSpace: (a: number) => number;
    readonly wprojectivemap_interpolate: (a: number, b: number, c: number) => [number, number, number];
    readonly wprojectivemap_inverse: (a: number) => [number, number, number];
    readonly wprojectivemap_isAffine: (a: number) => number;
    readonly wprojectivemap_linearPart: (a: number) => [number, number, number];
    readonly wprojectivemap_mapDualFlat: (a: number, b: number) => [number, number, number];
    readonly wprojectivemap_mapFlat: (a: number, b: number) => [number, number, number];
    readonly wprojectivemap_mapFlatTangent: (a: number, b: number) => [number, number, number];
    readonly wprojectivemap_mapPoints: (a: number, b: number, c: number) => [number, number, number, number];
    readonly wprojectivemap_matrix: (a: number) => [number, number];
    readonly wprojectivemap_ofMotor: (a: number, b: number) => [number, number, number];
    readonly wprojectivemap_outermorphism: (a: number) => number;
    readonly wprojectivemap_outputSpace: (a: number) => number;
    readonly wprojectivemap_pullBackDualFlat: (a: number, b: number) => [number, number, number];
    readonly wprojectivemap_pullBackFlat: (a: number, b: number) => [number, number, number];
    readonly wprojectivemap_rows: (a: number) => number;
    readonly wprojectivemap_tryToMotor: (a: number) => [number, number, number];
    readonly wrotatingframefilter_estimate: (a: number) => number;
    readonly wrotatingframefilter_frameEstimate: (a: number) => number;
    readonly wrotatingframefilter_new: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number) => [number, number, number];
    readonly wrotatingframefilter_predict: (a: number, b: number, c: number) => [number, number];
    readonly wrotatingframefilter_smooth: (a: number) => [number, number, number, number];
    readonly wrotatingframefilter_steadyState: (a: number) => [number, number, number];
    readonly wrotatingframefilter_update: (a: number, b: number, c: number, d: number, e: number) => [number, number, number];
    readonly wrotatingframeoperator_apply: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number];
    readonly wrotatingframeoperator_fromDqGains: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wrotatingframeoperator_fromMultipliers: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number) => [number, number, number];
    readonly wrotatingframeoperator_mirrorBin: (a: number, b: number) => number;
    readonly wrotatingframeoperator_pairRho: (a: number, b: number) => number;
    readonly wrotatingframeoperator_passivityMargin: (a: number) => number;
    readonly wroundfilter_center: (a: number) => [number, number];
    readonly wroundfilter_covariance: (a: number) => number;
    readonly wroundfilter_direction: (a: number) => number;
    readonly wroundfilter_new: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number, j: number, k: number, l: number) => [number, number, number];
    readonly wroundfilter_predictMotion: (a: number, b: number, c: number, d: number) => [number, number];
    readonly wroundfilter_radius: (a: number) => number;
    readonly wroundfilter_tell: (a: number, b: number) => void;
    readonly wroundfilter_updatePoints: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wscalarjet_abs: (a: number) => number;
    readonly wscalarjet_acos: (a: number) => number;
    readonly wscalarjet_acosh: (a: number) => number;
    readonly wscalarjet_add: (a: number, b: number) => number;
    readonly wscalarjet_addNumber: (a: number, b: number) => number;
    readonly wscalarjet_asin: (a: number) => number;
    readonly wscalarjet_asinh: (a: number) => number;
    readonly wscalarjet_atan: (a: number) => number;
    readonly wscalarjet_atan2: (a: number, b: number) => number;
    readonly wscalarjet_atanh: (a: number) => number;
    readonly wscalarjet_coefficients: (a: number) => [number, number];
    readonly wscalarjet_constantLike: (a: number, b: number) => number;
    readonly wscalarjet_copy: (a: number) => number;
    readonly wscalarjet_cos: (a: number) => number;
    readonly wscalarjet_cosh: (a: number) => number;
    readonly wscalarjet_derivative: (a: number, b: number) => number;
    readonly wscalarjet_divide: (a: number, b: number) => number;
    readonly wscalarjet_exp: (a: number) => number;
    readonly wscalarjet_fromRates: (a: number, b: number, c: number) => number;
    readonly wscalarjet_log: (a: number) => number;
    readonly wscalarjet_pow: (a: number, b: number) => number;
    readonly wscalarjet_recip: (a: number) => number;
    readonly wscalarjet_sin: (a: number) => number;
    readonly wscalarjet_sinh: (a: number) => number;
    readonly wscalarjet_sqrt: (a: number) => number;
    readonly wscalarjet_subtract: (a: number, b: number) => number;
    readonly wscalarjet_tan: (a: number) => number;
    readonly wscalarjet_tanh: (a: number) => number;
    readonly wscalarjet_times: (a: number, b: number) => number;
    readonly wscalarjet_timesNumber: (a: number, b: number) => number;
    readonly wscalarjet_value: (a: number) => number;
    readonly wscalarjet_variable: (a: number, b: number, c: number) => number;
    readonly wsimilitude_compose: (a: number, b: number) => [number, number, number];
    readonly wsimilitude_count: (a: number) => number;
    readonly wsimilitude_hasBivectorLogarithm: (a: number) => number;
    readonly wsimilitude_inverse: (a: number) => [number, number, number];
    readonly wsimilitude_isInIdentityComponent: (a: number) => number;
    readonly wsimilitude_isRotation: (a: number) => number;
    readonly wsimilitude_isometryMatrix: (a: number) => [number, number];
    readonly wsimilitude_logarithmBivector: (a: number) => [number, number, number];
    readonly wsimilitude_logarithmMatrix: (a: number) => [number, number, number, number];
    readonly wsimilitude_mapBivector: (a: number, b: number) => [number, number, number];
    readonly wsimilitude_mapSubspace: (a: number, b: number) => [number, number, number];
    readonly wsimilitude_mapVector: (a: number, b: number, c: number) => [number, number, number, number];
    readonly wsimilitude_mapVectors: (a: number, b: number, c: number) => [number, number, number];
    readonly wsimilitude_mapVectorsViaMatrix: (a: number, b: number, c: number) => [number, number, number];
    readonly wsimilitude_normals: (a: number) => [number, number];
    readonly wsimilitude_primaryRotationAngle: (a: number) => number;
    readonly wsimilitude_scalingFactor: (a: number) => number;
    readonly wsimilitude_similarityMatrix: (a: number) => [number, number, number, number];
    readonly wsimilitude_spaceDimensions: (a: number) => number;
    readonly wsimilitude_withScalingFactor: (a: number, b: number) => [number, number, number];
    readonly wsimilitudetangent_compose: (a: number, b: number) => [number, number, number];
    readonly wsimilitudetangent_constant: (a: number, b: number) => [number, number, number];
    readonly wsimilitudetangent_copy: (a: number) => number;
    readonly wsimilitudetangent_count: (a: number) => number;
    readonly wsimilitudetangent_divide: (a: number, b: number) => [number, number, number];
    readonly wsimilitudetangent_gradientFrom: (a: number, b: number, c: number) => [number, number, number, number];
    readonly wsimilitudetangent_inverse: (a: number) => [number, number, number];
    readonly wsimilitudetangent_logarithm: (a: number) => [number, number, number];
    readonly wsimilitudetangent_mapBivector: (a: number, b: number) => [number, number, number];
    readonly wsimilitudetangent_mapSimilitude: (a: number, b: number) => [number, number, number];
    readonly wsimilitudetangent_mapSubspace: (a: number, b: number) => [number, number, number];
    readonly wsimilitudetangent_mapVector: (a: number, b: number) => [number, number, number];
    readonly wsimilitudetangent_rate: (a: number, b: number) => [number, number];
    readonly wsimilitudetangent_rateDimension: (a: number) => number;
    readonly wsimilitudetangent_scalingFactor: (a: number) => number;
    readonly wsimilitudetangent_value: (a: number) => number;
    readonly wsimilitudetangent_withRates: (a: number, b: number, c: number) => [number, number, number];
    readonly wsimilitudetangent_withScalingFactor: (a: number, b: number) => [number, number, number];
    readonly wspace_basisSubspace: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wspace_bivector: (a: number, b: number, c: number) => [number, number, number];
    readonly wspace_bivectorFromBlade: (a: number, b: number) => [number, number, number];
    readonly wspace_bivectorFromIsometryGenerator: (a: number, b: number, c: number) => [number, number, number];
    readonly wspace_bivectorFromRotorMatrix: (a: number, b: number, c: number) => [number, number, number];
    readonly wspace_canonical: (a: number, b: number) => [number, number, number];
    readonly wspace_canonicalFromSignature: (a: number, b: number, c: number) => [number, number, number];
    readonly wspace_canonicalMinkowski: (a: number) => [number, number, number];
    readonly wspace_dimensions: (a: number) => number;
    readonly wspace_euclidean: (a: number) => [number, number, number];
    readonly wspace_family: (a: number) => [number, number];
    readonly wspace_generalizedEigenspaces: (a: number, b: number, c: number) => [number, number, number];
    readonly wspace_grassmann: (a: number) => [number, number, number];
    readonly wspace_hyperplaneFromNormal: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wspace_identitySimilitude: (a: number, b: number) => [number, number, number];
    readonly wspace_innerProduct: (a: number, b: number, c: number, d: number, e: number) => [number, number, number];
    readonly wspace_isDegenerate: (a: number) => number;
    readonly wspace_isEuclidean: (a: number) => number;
    readonly wspace_isIsometry: (a: number, b: number, c: number) => [number, number, number];
    readonly wspace_metricMatrix: (a: number) => [number, number];
    readonly wspace_normSquared: (a: number, b: number, c: number) => [number, number, number];
    readonly wspace_optimalFrameRotation: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number, number];
    readonly wspace_pseudoscalar: (a: number, b: number) => [number, number, number];
    readonly wspace_randomBivector: (a: number, b: bigint, c: number, d: number) => [number, number, number];
    readonly wspace_randomSimilitude: (a: number, b: number, c: bigint) => [number, number, number];
    readonly wspace_randomSubspace: (a: number, b: number, c: bigint) => [number, number, number];
    readonly wspace_reciprocalFrame: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly wspace_reflection: (a: number, b: number) => [number, number, number];
    readonly wspace_rotation: (a: number, b: number, c: number) => [number, number, number];
    readonly wspace_scalar: (a: number, b: number) => [number, number, number];
    readonly wspace_signature: (a: number) => [number, number];
    readonly wspace_similarityRatio: (a: number, b: number, c: number) => [number, number, number, number];
    readonly wspace_similitude: (a: number, b: number, c: number, d: number, e: number) => [number, number, number];
    readonly wspace_similitudeFromBlade: (a: number, b: number, c: number) => [number, number, number];
    readonly wspace_similitudeFromIsometryMatrix: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wspace_similitudeFromSimilarityMatrix: (a: number, b: number, c: number) => [number, number, number];
    readonly wspace_subspace: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number];
    readonly wspace_subspaceFromBladeTerms: (a: number, b: number, c: number) => [number, number, number];
    readonly wspace_sylvesterFromMetric: (a: number, b: number, c: number) => [number, number, number];
    readonly wspace_sylvesterFromSignature: (a: number, b: number, c: number) => [number, number, number];
    readonly wspace_vector: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wspace_witt: (a: number, b: number) => [number, number, number];
    readonly wspace_wittFromSignature: (a: number, b: number, c: number) => [number, number, number];
    readonly wspaceoutermorphism_adjoint: (a: number) => [number, number, number];
    readonly wspaceoutermorphism_adjugate: (a: number) => [number, number, number];
    readonly wspaceoutermorphism_boostAndRotation: (a: number, b: number, c: number) => [number, number, number];
    readonly wspaceoutermorphism_changeOfCoordinates: (a: number, b: number) => [number, number, number];
    readonly wspaceoutermorphism_characteristicCoefficients: (a: number) => [number, number, number, number];
    readonly wspaceoutermorphism_clarkePlanes: (a: number, b: number, c: number) => [number, number, number];
    readonly wspaceoutermorphism_classify: (a: number) => [number, number];
    readonly wspaceoutermorphism_cols: (a: number) => number;
    readonly wspaceoutermorphism_compose: (a: number, b: number) => [number, number, number];
    readonly wspaceoutermorphism_compoundMatrix: (a: number, b: number) => [number, number, number, number];
    readonly wspaceoutermorphism_conditionNumber: (a: number) => [number, number, number];
    readonly wspaceoutermorphism_conditionNumberOfGrade: (a: number, b: number) => [number, number, number];
    readonly wspaceoutermorphism_conjugateBy: (a: number, b: number) => [number, number, number];
    readonly wspaceoutermorphism_coordinateEmbedding: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wspaceoutermorphism_coordinateSelection: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wspaceoutermorphism_copy: (a: number) => number;
    readonly wspaceoutermorphism_determinant: (a: number) => [number, number, number];
    readonly wspaceoutermorphism_directSum: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wspaceoutermorphism_distanceToIsometry: (a: number) => [number, number, number];
    readonly wspaceoutermorphism_fractionalPower: (a: number, b: number) => [number, number, number];
    readonly wspaceoutermorphism_fromBivector: (a: number) => [number, number, number];
    readonly wspaceoutermorphism_fromFrames: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number];
    readonly wspaceoutermorphism_fromMatrix: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wspaceoutermorphism_fromSimilitude: (a: number) => [number, number, number];
    readonly wspaceoutermorphism_getOrder: (a: number, b: number) => [number, number, number];
    readonly wspaceoutermorphism_image: (a: number) => [number, number, number];
    readonly wspaceoutermorphism_inputSpace: (a: number) => number;
    readonly wspaceoutermorphism_interpolate: (a: number, b: number, c: number) => [number, number, number];
    readonly wspaceoutermorphism_invariantEigenspaces: (a: number) => [number, number, number];
    readonly wspaceoutermorphism_inverse: (a: number) => [number, number, number];
    readonly wspaceoutermorphism_inverseAdjoint: (a: number) => [number, number, number];
    readonly wspaceoutermorphism_inverseTranspose: (a: number) => [number, number, number];
    readonly wspaceoutermorphism_isAutomorphism: (a: number) => number;
    readonly wspaceoutermorphism_isFiniteOrder: (a: number) => number;
    readonly wspaceoutermorphism_isIdentity: (a: number) => number;
    readonly wspaceoutermorphism_isInjective: (a: number) => number;
    readonly wspaceoutermorphism_isInvertible: (a: number) => number;
    readonly wspaceoutermorphism_isInvolution: (a: number) => number;
    readonly wspaceoutermorphism_isIsometry: (a: number) => number;
    readonly wspaceoutermorphism_isNormal: (a: number) => [number, number, number];
    readonly wspaceoutermorphism_isOperator: (a: number) => number;
    readonly wspaceoutermorphism_isOrientationPreserving: (a: number) => number;
    readonly wspaceoutermorphism_isOrthogonalProjection: (a: number) => number;
    readonly wspaceoutermorphism_isProjection: (a: number) => number;
    readonly wspaceoutermorphism_isRotation: (a: number) => number;
    readonly wspaceoutermorphism_isScaling: (a: number) => number;
    readonly wspaceoutermorphism_isSelfAdjoint: (a: number) => number;
    readonly wspaceoutermorphism_isSimilarity: (a: number) => number;
    readonly wspaceoutermorphism_isSimilitude: (a: number) => number;
    readonly wspaceoutermorphism_isSkewAdjoint: (a: number) => number;
    readonly wspaceoutermorphism_isSurjective: (a: number) => number;
    readonly wspaceoutermorphism_isZero: (a: number) => number;
    readonly wspaceoutermorphism_kernel: (a: number) => [number, number, number];
    readonly wspaceoutermorphism_log: (a: number) => [number, number, number];
    readonly wspaceoutermorphism_lowRankApproximation: (a: number, b: number) => [number, number, number];
    readonly wspaceoutermorphism_mapBivector: (a: number, b: number) => [number, number, number];
    readonly wspaceoutermorphism_mapBivectorTangent: (a: number, b: number) => [number, number, number];
    readonly wspaceoutermorphism_mapDualSubspace: (a: number, b: number) => [number, number, number];
    readonly wspaceoutermorphism_mapHyperplaneNormal: (a: number, b: number, c: number) => [number, number, number, number];
    readonly wspaceoutermorphism_mapMultivector: (a: number, b: number) => [number, number, number];
    readonly wspaceoutermorphism_mapSubspace: (a: number, b: number) => [number, number, number];
    readonly wspaceoutermorphism_mapSubspaceTangent: (a: number, b: number) => [number, number, number];
    readonly wspaceoutermorphism_mapVectorTangent: (a: number, b: number) => [number, number, number];
    readonly wspaceoutermorphism_mapVectors: (a: number, b: number, c: number) => [number, number, number, number];
    readonly wspaceoutermorphism_matrix: (a: number) => [number, number];
    readonly wspaceoutermorphism_mean: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wspaceoutermorphism_nearestSimilitude: (a: number) => [number, number, number];
    readonly wspaceoutermorphism_norm: (a: number) => [number, number, number];
    readonly wspaceoutermorphism_ofHyperplane: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wspaceoutermorphism_ofSubspace: (a: number, b: number) => [number, number, number];
    readonly wspaceoutermorphism_outputSpace: (a: number) => number;
    readonly wspaceoutermorphism_polar: (a: number) => [number, number, number];
    readonly wspaceoutermorphism_power: (a: number, b: number) => [number, number, number];
    readonly wspaceoutermorphism_pseudoinverse: (a: number, b: number) => [number, number, number];
    readonly wspaceoutermorphism_pullBack: (a: number, b: number) => [number, number, number];
    readonly wspaceoutermorphism_randomWithSingularValues: (a: number, b: number, c: number, d: number, e: number) => [number, number, number];
    readonly wspaceoutermorphism_rank: (a: number) => number;
    readonly wspaceoutermorphism_restrictInput: (a: number, b: number) => [number, number, number];
    readonly wspaceoutermorphism_restrictOutput: (a: number, b: number) => [number, number, number];
    readonly wspaceoutermorphism_rows: (a: number) => number;
    readonly wspaceoutermorphism_scaling: (a: number, b: number, c: number) => [number, number, number];
    readonly wspaceoutermorphism_signAndLogDeterminant: (a: number) => [number, number, number, number];
    readonly wspaceoutermorphism_similarityFactor: (a: number) => [number, number];
    readonly wspaceoutermorphism_skewBivector: (a: number) => [number, number, number];
    readonly wspaceoutermorphism_skewPart: (a: number) => [number, number, number];
    readonly wspaceoutermorphism_solve: (a: number, b: number, c: number) => [number, number, number, number];
    readonly wspaceoutermorphism_solveLeastSquares: (a: number, b: number, c: number) => [number, number, number, number];
    readonly wspaceoutermorphism_subspaceEmbedding: (a: number) => [number, number, number];
    readonly wspaceoutermorphism_svd: (a: number) => [number, number, number];
    readonly wspaceoutermorphism_symmetricPart: (a: number) => [number, number, number];
    readonly wspaceoutermorphism_toSimilitude: (a: number) => [number, number, number];
    readonly wspaceoutermorphism_trace: (a: number) => [number, number, number];
    readonly wspaceoutermorphism_transpose: (a: number) => [number, number, number];
    readonly wspaceoutermorphism_volumeFactor: (a: number) => [number, number, number];
    readonly wspaceoutermorphism_volumeFactorOf: (a: number, b: number) => [number, number, number];
    readonly wspaceoutermorphism_volumePreservingPart: (a: number) => [number, number, number];
    readonly wstabilitymargin_certifies: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wstabilitymargin_eigenvalueMargin: (a: number) => number;
    readonly wstabilitymargin_frequency: (a: number) => number;
    readonly wstabilitymargin_isStable: (a: number) => number;
    readonly wstabilitymargin_margin: (a: number) => number;
    readonly wstabilitymargin_new: (a: number, b: number, c: number, d: number, e: number) => [number, number, number];
    readonly wstate_kind: (a: number) => [number, number];
    readonly wstate_parts: (a: number) => [number, number];
    readonly wstate_product: (a: number, b: number) => number;
    readonly wstate_subspace: (a: number) => number;
    readonly wstate_toSubspace: (a: number) => number;
    readonly wstate_toVector: (a: number) => [number, number];
    readonly wstate_toVersor: (a: number) => number;
    readonly wstate_vector: (a: number, b: number) => number;
    readonly wstate_versor: (a: number) => number;
    readonly wstates_copy: (a: number) => number;
    readonly wstates_difference: (a: number, b: number, c: number) => [number, number, number, number];
    readonly wstates_dimension: (a: number) => number;
    readonly wstates_moveBy: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wstates_moveDerivative: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly wstates_product: (a: number, b: number) => number;
    readonly wstates_subspaces: (a: number, b: number) => [number, number, number];
    readonly wstates_vectors: (a: number) => number;
    readonly wstates_versors: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wstatespacemodel_modePassivity: (a: number, b: number) => [number, number, number, number];
    readonly wstatespacemodel_new: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number, j: number, k: number) => [number, number, number];
    readonly wstatespacemodel_passivity: (a: number) => [number, number, number, number];
    readonly wstatespacemodel_response: (a: number, b: number) => [number, number, number];
    readonly wstatetangent_count: (a: number) => number;
    readonly wstatetangent_kind: (a: number) => [number, number];
    readonly wstatetangent_numbers: (a: number, b: number) => number;
    readonly wstatetangent_parts: (a: number) => [number, number];
    readonly wstatetangent_product: (a: number, b: number) => number;
    readonly wstatetangent_subspace: (a: number) => number;
    readonly wstatetangent_toNumbers: (a: number) => [number, number];
    readonly wstatetangent_toSubspace: (a: number) => number;
    readonly wstatetangent_toVersor: (a: number) => number;
    readonly wstatetangent_versor: (a: number) => number;
    readonly wsteadyresponse_at: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wsteadyresponse_new: (a: number) => [number, number, number];
    readonly wsteadystate_closedLoop: (a: number) => [number, number];
    readonly wsteadystate_estimate: (a: number) => number;
    readonly wsteadystate_gain: (a: number) => [number, number];
    readonly wsteadystate_isStable: (a: number) => number;
    readonly wsteadystate_modeCount: (a: number) => number;
    readonly wsteadystate_poles: (a: number) => [number, number];
    readonly wsteadystate_prediction: (a: number) => number;
    readonly wsubspace_add: (a: number, b: number) => [number, number, number];
    readonly wsubspace_basisMatrix: (a: number) => [number, number];
    readonly wsubspace_bivectorMatrix: (a: number) => [number, number, number, number];
    readonly wsubspace_bladeTerms: (a: number) => [number, number];
    readonly wsubspace_cliffordConjugate: (a: number) => [number, number, number];
    readonly wsubspace_complement: (a: number, b: number) => [number, number, number];
    readonly wsubspace_containsVector: (a: number, b: number, c: number) => [number, number, number];
    readonly wsubspace_copy: (a: number) => number;
    readonly wsubspace_decompose: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly wsubspace_dual: (a: number, b: number) => [number, number, number];
    readonly wsubspace_factorOut: (a: number, b: number) => [number, number, number];
    readonly wsubspace_factorOutVector: (a: number, b: number, c: number) => [number, number, number];
    readonly wsubspace_fdp: (a: number, b: number) => [number, number, number];
    readonly wsubspace_gapDistance: (a: number, b: number) => [number, number, number];
    readonly wsubspace_geodesicDistance: (a: number, b: number) => [number, number, number];
    readonly wsubspace_grade: (a: number) => number;
    readonly wsubspace_gradeInvolution: (a: number) => [number, number, number];
    readonly wsubspace_hodgeDual: (a: number, b: number) => [number, number, number];
    readonly wsubspace_innerProduct: (a: number, b: number) => [number, number, number];
    readonly wsubspace_inverse: (a: number) => [number, number, number];
    readonly wsubspace_isNull: (a: number) => number;
    readonly wsubspace_isSameSubspace: (a: number, b: number) => number;
    readonly wsubspace_join: (a: number, b: number) => [number, number, number];
    readonly wsubspace_lcp: (a: number, b: number) => [number, number, number];
    readonly wsubspace_magnitude: (a: number) => number;
    readonly wsubspace_magnitudeSquared: (a: number) => number;
    readonly wsubspace_mapUsing: (a: number, b: number, c: number) => [number, number, number];
    readonly wsubspace_meet: (a: number, b: number) => [number, number, number];
    readonly wsubspace_negative: (a: number) => [number, number, number];
    readonly wsubspace_normalized: (a: number) => [number, number, number];
    readonly wsubspace_op: (a: number, b: number) => [number, number, number];
    readonly wsubspace_principalAngles: (a: number, b: number) => [number, number, number, number];
    readonly wsubspace_projectSubspace: (a: number, b: number) => [number, number, number];
    readonly wsubspace_projectVector: (a: number, b: number, c: number) => [number, number, number, number];
    readonly wsubspace_projectVectors: (a: number, b: number, c: number) => [number, number, number];
    readonly wsubspace_projectionMatrix: (a: number) => [number, number];
    readonly wsubspace_rcp: (a: number, b: number) => [number, number, number];
    readonly wsubspace_reflectSubspace: (a: number, b: number) => [number, number, number];
    readonly wsubspace_reflectVector: (a: number, b: number, c: number) => [number, number, number, number];
    readonly wsubspace_reflectionMatrix: (a: number) => [number, number];
    readonly wsubspace_rejectSubspace: (a: number, b: number) => [number, number, number];
    readonly wsubspace_rejectVector: (a: number, b: number, c: number) => [number, number, number, number];
    readonly wsubspace_reverse: (a: number) => [number, number, number];
    readonly wsubspace_slerp: (a: number, b: number, c: number) => [number, number, number];
    readonly wsubspace_spaceDimensions: (a: number) => number;
    readonly wsubspace_squared: (a: number) => number;
    readonly wsubspace_subtract: (a: number, b: number) => [number, number, number];
    readonly wsubspace_times: (a: number, b: number) => [number, number, number];
    readonly wsubspace_toGaLatex: (a: number) => [number, number];
    readonly wsubspace_toGaText: (a: number) => [number, number];
    readonly wsubspace_undual: (a: number, b: number) => [number, number, number];
    readonly wsubspace_vectorLeftContraction: (a: number, b: number, c: number) => [number, number, number];
    readonly wsubspace_weight: (a: number) => number;
    readonly wsubspace_withWeight: (a: number, b: number) => [number, number, number];
    readonly wsubspacemotionestimate_covariance: (a: number) => number;
    readonly wsubspacemotionestimate_subspace: (a: number) => number;
    readonly wsubspacemotionestimate_velocity: (a: number) => number;
    readonly wsubspacemotionfilter_estimate: (a: number) => number;
    readonly wsubspacemotionfilter_new: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number, number];
    readonly wsubspacemotionfilter_predict: (a: number, b: number, c: number) => [number, number];
    readonly wsubspacemotionfilter_smooth: (a: number) => [number, number, number, number];
    readonly wsubspacemotionfilter_tell: (a: number, b: number) => void;
    readonly wsubspacemotionfilter_updateSubspace: (a: number, b: number, c: number) => [number, number, number];
    readonly wsubspacemotionfilter_updateVectors: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wsubspacetangent_addSubspace: (a: number, b: number) => [number, number, number];
    readonly wsubspacetangent_constant: (a: number, b: number) => [number, number, number];
    readonly wsubspacetangent_copy: (a: number) => number;
    readonly wsubspacetangent_count: (a: number) => number;
    readonly wsubspacetangent_divide: (a: number, b: number) => [number, number, number];
    readonly wsubspacetangent_divideByMagnitude: (a: number) => [number, number, number];
    readonly wsubspacetangent_gaDual: (a: number) => [number, number, number];
    readonly wsubspacetangent_gaInverse: (a: number) => [number, number, number];
    readonly wsubspacetangent_gaOp: (a: number, b: number) => [number, number, number];
    readonly wsubspacetangent_gaReverse: (a: number) => [number, number, number];
    readonly wsubspacetangent_gaUndual: (a: number) => [number, number, number];
    readonly wsubspacetangent_geodesicDistance: (a: number, b: number) => [number, number, number];
    readonly wsubspacetangent_gradientFrom: (a: number, b: number, c: number) => [number, number, number, number];
    readonly wsubspacetangent_hodgeDual: (a: number) => [number, number, number];
    readonly wsubspacetangent_hodgeUndual: (a: number) => [number, number, number];
    readonly wsubspacetangent_innerProduct: (a: number, b: number) => [number, number, number];
    readonly wsubspacetangent_join: (a: number, b: number) => [number, number, number];
    readonly wsubspacetangent_leftContraction: (a: number, b: number) => [number, number, number];
    readonly wsubspacetangent_magnitude: (a: number) => [number, number, number];
    readonly wsubspacetangent_magnitudeSquared: (a: number) => [number, number, number];
    readonly wsubspacetangent_mapUsingSimilitude: (a: number, b: number) => [number, number, number];
    readonly wsubspacetangent_meet: (a: number, b: number) => [number, number, number];
    readonly wsubspacetangent_negative: (a: number) => [number, number, number];
    readonly wsubspacetangent_outerProductWithVector: (a: number, b: number) => [number, number, number];
    readonly wsubspacetangent_projectSubspace: (a: number, b: number) => [number, number, number];
    readonly wsubspacetangent_projectVector: (a: number, b: number) => [number, number, number];
    readonly wsubspacetangent_rate: (a: number, b: number) => [number, number];
    readonly wsubspacetangent_rateDimension: (a: number) => number;
    readonly wsubspacetangent_reflectSubspace: (a: number, b: number) => [number, number, number];
    readonly wsubspacetangent_reflectVector: (a: number, b: number) => [number, number, number];
    readonly wsubspacetangent_rejectSubspace: (a: number, b: number) => [number, number, number];
    readonly wsubspacetangent_rejectVector: (a: number, b: number) => [number, number, number];
    readonly wsubspacetangent_rightContraction: (a: number, b: number) => [number, number, number];
    readonly wsubspacetangent_slerp: (a: number, b: number, c: number) => [number, number, number];
    readonly wsubspacetangent_squared: (a: number) => [number, number, number];
    readonly wsubspacetangent_times: (a: number, b: number) => [number, number, number];
    readonly wsubspacetangent_toBivector: (a: number) => [number, number, number];
    readonly wsubspacetangent_toScalar: (a: number) => [number, number, number];
    readonly wsubspacetangent_toVector: (a: number) => [number, number, number];
    readonly wsubspacetangent_value: (a: number) => number;
    readonly wsubspacetangent_vectorLeftContraction: (a: number, b: number) => [number, number, number];
    readonly wsubspacetangent_weight: (a: number) => number;
    readonly wsubspacetangent_withRates: (a: number, b: number, c: number) => [number, number, number];
    readonly wsubspacetangent_withWeight: (a: number, b: number) => [number, number, number];
    readonly wsymmetrickalmanfilter_covariance: (a: number) => number;
    readonly wsymmetrickalmanfilter_logLikelihood: (a: number) => number;
    readonly wsymmetrickalmanfilter_mean: (a: number) => [number, number];
    readonly wsymmetrickalmanfilter_modeCovariances: (a: number) => [number, number];
    readonly wsymmetrickalmanfilter_new: (a: number, b: number, c: number, d: number, e: number) => [number, number, number];
    readonly wsymmetrickalmanfilter_predict: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number];
    readonly wsymmetrickalmanfilter_smooth: (a: number) => [number, number, number, number];
    readonly wsymmetrickalmanfilter_update: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number, number];
    readonly wsymmetrygroup_average: (a: number, b: number, c: number) => [number, number, number, number];
    readonly wsymmetrygroup_certifyPassivity: (a: number, b: number, c: number) => [number, number, number, number];
    readonly wsymmetrygroup_commutantBasis: (a: number) => [number, number, number, number];
    readonly wsymmetrygroup_commutantDimension: (a: number) => [number, number, number];
    readonly wsymmetrygroup_copy: (a: number) => number;
    readonly wsymmetrygroup_dimension: (a: number) => number;
    readonly wsymmetrygroup_finite: (a: number, b: number, c: number, d: number, e: number) => [number, number, number];
    readonly wsymmetrygroup_irreducibleType: (a: number) => [number, number, number, number];
    readonly wsymmetrygroup_name: (a: number) => [number, number];
    readonly wsymmetrygroup_named: (a: number, b: number, c: number) => [number, number, number];
    readonly wsymmetrygroup_onSignals: (a: number, b: number, c: number) => [number, number, number];
    readonly wsymmetrygroup_rho: (a: number, b: number, c: number) => [number, number, number];
    readonly wtransformationfit_cga: (a: number, b: number, c: number) => [number, number, number];
    readonly wtransformationfit_lines: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number, j: number) => [number, number, number];
    readonly wtransformationfit_pga: (a: number, b: number, c: number) => [number, number, number];
    readonly wtransformationfit_planes: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number, j: number) => [number, number, number];
    readonly wtransformationfit_points: (a: number, b: number, c: number, d: number, e: number, f: number, g: number) => [number, number, number];
    readonly wtransformationfit_pointsToPlanes: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number) => [number, number, number];
    readonly wtransformationfit_spheres: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number) => [number, number, number];
    readonly wtransformationfitresult_error: (a: number) => number;
    readonly wtransformationfitresult_isConverged: (a: number) => number;
    readonly wtransformationfitresult_iterations: (a: number) => number;
    readonly wtransformationfitresult_residuals: (a: number) => [number, number];
    readonly wtransformationfitresult_transformation: (a: number) => number;
    readonly wuncertainellipse_axesCovariance: (a: number) => number;
    readonly wuncertainellipse_directionDeviation: (a: number) => number;
    readonly wuncertainellipse_hasAxes: (a: number) => number;
    readonly wuncertainellipse_hasPlane: (a: number) => number;
    readonly wuncertainellipse_majorAxis: (a: number) => [number, number];
    readonly wuncertainellipse_minorAxis: (a: number) => [number, number];
    readonly wuncertainellipse_new: (a: number, b: number, c: number, d: number, e: number) => [number, number, number];
    readonly wuncertainellipse_normal: (a: number) => [number, number, number, number];
    readonly wuncertainellipse_phase: (a: number) => number;
    readonly wuncertainellipse_phaseDeviation: (a: number) => number;
    readonly wuncertainellipse_semiMajor: (a: number) => number;
    readonly wuncertainellipse_semiMinor: (a: number) => number;
    readonly wuncertainellipse_tiltDeviations: (a: number) => [number, number];
    readonly wupdategeometry_covariance: (a: number) => [number, number, number];
    readonly wupdategeometry_dataVector: (a: number) => [number, number, number, number];
    readonly wupdategeometry_dimensions: (a: number) => number;
    readonly wupdategeometry_errorVectors: (a: number) => [number, number];
    readonly wupdategeometry_estimate: (a: number) => [number, number, number, number];
    readonly wupdategeometry_logLikelihood: (a: number) => [number, number, number];
    readonly wupdategeometry_measurementBlade: (a: number) => number;
    readonly wupdategeometry_measurementVectors: (a: number) => [number, number];
    readonly wupdategeometry_new: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number, number];
    readonly wupdategeometry_stateVectors: (a: number) => [number, number];
    readonly wupdateresult_innovation: (a: number) => [number, number];
    readonly wupdateresult_isAccepted: (a: number) => number;
    readonly wupdateresult_isConverged: (a: number) => number;
    readonly wupdateresult_logLikelihood: (a: number) => number;
    readonly wupdateresult_normalizedInnovation: (a: number) => [number, number];
    readonly wupdateresult_normalizedInnovationSquared: (a: number) => number;
    readonly wupdateresult_weights: (a: number) => [number, number];
    readonly wvectorestimate_covariance: (a: number) => number;
    readonly wvectorestimate_mean: (a: number) => [number, number];
    readonly wvectorframe_blade: (a: number) => [number, number, number];
    readonly wvectorframe_count: (a: number) => number;
    readonly wvectorframe_curvatures: (a: number) => [number, number, number, number];
    readonly wvectorframe_darbouxBivector: (a: number) => [number, number, number];
    readonly wvectorframe_fromMatrix: (a: number, b: number, c: number, d: number, e: number) => [number, number, number];
    readonly wvectorframe_gramMatrix: (a: number) => [number, number, number, number];
    readonly wvectorframe_gramSchmidt: (a: number) => [number, number, number];
    readonly wvectorframe_reciprocal: (a: number) => [number, number, number];
    readonly wvectorframe_toMatrix: (a: number, b: number) => [number, number, number, number];
    readonly wvectortangent_add: (a: number, b: number) => [number, number, number];
    readonly wvectortangent_component: (a: number, b: number) => number;
    readonly wvectortangent_constant: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wvectortangent_copy: (a: number) => number;
    readonly wvectortangent_count: (a: number) => number;
    readonly wvectortangent_divide: (a: number, b: number) => [number, number, number];
    readonly wvectortangent_dot: (a: number, b: number) => [number, number, number];
    readonly wvectortangent_gradientFrom: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number, number];
    readonly wvectortangent_innerProduct: (a: number, b: number) => [number, number, number];
    readonly wvectortangent_norm: (a: number) => [number, number, number];
    readonly wvectortangent_normSquared: (a: number) => [number, number, number];
    readonly wvectortangent_outerProduct: (a: number, b: number) => [number, number, number];
    readonly wvectortangent_rate: (a: number, b: number) => [number, number];
    readonly wvectortangent_subtract: (a: number, b: number) => [number, number, number];
    readonly wvectortangent_times: (a: number, b: number) => [number, number, number];
    readonly wvectortangent_toSubspace: (a: number) => [number, number, number];
    readonly wvectortangent_value: (a: number) => [number, number];
    readonly wvectortangent_withRates: (a: number, b: number, c: number, d: number, e: number) => [number, number, number];
    readonly wversor_apply: (a: number, b: number) => [number, number, number];
    readonly wversor_betweenVectors: (a: number, b: number) => [number, number, number];
    readonly wversor_create: (a: number) => [number, number, number];
    readonly wversor_fromAngle: (a: number, b: number) => [number, number, number];
    readonly wversor_fromBivector: (a: number) => [number, number, number];
    readonly wversor_fromMatrix: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wversor_inverse: (a: number) => number;
    readonly wversor_kind: (a: number) => [number, number];
    readonly wversor_mapVector: (a: number, b: number, c: number) => [number, number, number, number];
    readonly wversor_multivector: (a: number) => number;
    readonly wversor_rotationAngle: (a: number) => number;
    readonly wversor_rotationPlane: (a: number) => number;
    readonly wversor_rotor: (a: number) => [number, number, number];
    readonly wversor_toMatrix: (a: number, b: number) => [number, number, number, number];
    readonly wvvconvolution_antipodalCount: (a: number) => number;
    readonly wvvconvolution_method: (a: number) => [number, number];
    readonly wvvconvolution_y: (a: number) => [number, number];
    readonly wvvconvolution_zeroCount: (a: number) => number;
    readonly wwittconverter_create: (a: number, b: number) => [number, number, number];
    readonly wwittconverter_metricToWittVector: (a: number, b: number, c: number) => [number, number, number, number];
    readonly wwittconverter_wittToMetricMatrix: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly wwittconverter_wittToMetricVector: (a: number, b: number, c: number) => [number, number, number, number];
    readonly __wbindgen_malloc: (a: number, b: number) => number;
    readonly __wbindgen_realloc: (a: number, b: number, c: number, d: number) => number;
    readonly __wbindgen_free: (a: number, b: number, c: number) => void;
    readonly __wbindgen_exn_store: (a: number) => void;
    readonly __externref_table_alloc: () => number;
    readonly __wbindgen_externrefs: WebAssembly.Table;
    readonly __externref_table_dealloc: (a: number) => void;
    readonly __externref_drop_slice: (a: number, b: number) => void;
    readonly __wbindgen_start: () => void;
}

export type SyncInitInput = BufferSource | WebAssembly.Module;

/**
 * Instantiates the given `module`, which can either be bytes or
 * a precompiled `WebAssembly.Module`.
 *
 * @param {{ module: SyncInitInput }} module - Passing `SyncInitInput` directly is deprecated.
 *
 * @returns {InitOutput}
 */
export function initSync(module: { module: SyncInitInput } | SyncInitInput): InitOutput;

/**
 * If `module_or_path` is {RequestInfo} or {URL}, makes a request and
 * for everything else, calls `WebAssembly.instantiate` directly.
 *
 * @param {{ module_or_path: InitInput | Promise<InitInput> }} module_or_path - Passing `InitInput` directly is deprecated.
 *
 * @returns {Promise<InitOutput>}
 */
export default function __wbg_init (module_or_path?: { module_or_path: InitInput | Promise<InitInput> } | InitInput | Promise<InitInput>): Promise<InitOutput>;
