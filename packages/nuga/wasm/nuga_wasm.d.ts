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
 * Replay a Python-generated fixture document (JSON text); returns a JSON summary.
 */
export function checkEquivalence(doc_json: string, rtol: number): string;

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
 * The frame a fraction `t` of the way from `a` to `b` along the shortest rotation (n×k orthonormal columns).
 */
export function interpolateOrthonormalFrames(a: Float64Array | number[], b: Float64Array | number[], n: number, k: number, t: number): Float64Array;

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
 * Collect pending numerical-accuracy warnings (Python's `NumericalAccuracyWarning`).
 */
export function takeWarnings(): Array<any>;

export function version(): string;

export type InitInput = RequestInfo | URL | Response | BufferSource | WebAssembly.Module;

export interface InitOutput {
    readonly memory: WebAssembly.Memory;
    readonly __wbg_waffine_free: (a: number, b: number) => void;
    readonly __wbg_walgebra_free: (a: number, b: number) => void;
    readonly __wbg_wbasisspecs_free: (a: number, b: number) => void;
    readonly __wbg_wbivector_free: (a: number, b: number) => void;
    readonly __wbg_wcga_free: (a: number, b: number) => void;
    readonly __wbg_wcgacomponents_free: (a: number, b: number) => void;
    readonly __wbg_wcomplexarray_free: (a: number, b: number) => void;
    readonly __wbg_wconformalspace_free: (a: number, b: number) => void;
    readonly __wbg_wharmonicspectrum_free: (a: number, b: number) => void;
    readonly __wbg_wmapsequence_free: (a: number, b: number) => void;
    readonly __wbg_wmultivector_free: (a: number, b: number) => void;
    readonly __wbg_woutermorphism_free: (a: number, b: number) => void;
    readonly __wbg_wpga_free: (a: number, b: number) => void;
    readonly __wbg_wplanes_free: (a: number, b: number) => void;
    readonly __wbg_wpolardecomposition_free: (a: number, b: number) => void;
    readonly __wbg_wpolarization_free: (a: number, b: number) => void;
    readonly __wbg_wrotatingframeoperator_free: (a: number, b: number) => void;
    readonly __wbg_wsimilitude_free: (a: number, b: number) => void;
    readonly __wbg_wspace_free: (a: number, b: number) => void;
    readonly __wbg_wsubspace_free: (a: number, b: number) => void;
    readonly __wbg_wsymmetrygroup_free: (a: number, b: number) => void;
    readonly __wbg_wvectorframe_free: (a: number, b: number) => void;
    readonly __wbg_wversor_free: (a: number, b: number) => void;
    readonly __wbg_wvvconvolution_free: (a: number, b: number) => void;
    readonly __wbg_wwittconverter_free: (a: number, b: number) => void;
    readonly algebraDarbouxBlades: (a: number) => [number, number, number];
    readonly algebraProject: (a: number, b: number) => [number, number, number];
    readonly algebraReflect: (a: number, b: number) => [number, number, number];
    readonly checkEquivalence: (a: number, b: number, c: number) => [number, number];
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
    readonly interpolateOrthonormalFrames: (a: number, b: number, c: number, d: number, e: number, f: number, g: number) => [number, number, number, number];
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
    readonly wbasisspecs_cga: (a: number, b: number) => [number, number, number];
    readonly wbasisspecs_displayTerms: (a: number, b: number, c: number) => [number, number, number, number];
    readonly wbasisspecs_toLatex: (a: number, b: number, c: number) => [number, number, number, number];
    readonly wbasisspecs_toText: (a: number, b: number, c: number) => [number, number, number, number];
    readonly wbasisspecs_vga: (a: number) => [number, number, number];
    readonly wbivector_add: (a: number, b: number) => [number, number, number];
    readonly wbivector_applyExponential: (a: number, b: number, c: number, d: number) => [number, number, number, number];
    readonly wbivector_applyExponentialBatch: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wbivector_bchCombinator: (a: number, b: number) => [number, number, number];
    readonly wbivector_cayleyRotor: (a: number) => [number, number, number, number];
    readonly wbivector_coefficientsMatrix: (a: number) => [number, number];
    readonly wbivector_commutator: (a: number, b: number) => [number, number, number];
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
    readonly wharmonicspectrum_analyze: (a: number, b: number, c: number, d: number, e: number) => [number, number, number];
    readonly wharmonicspectrum_component: (a: number, b: number) => [number, number, number, number];
    readonly wharmonicspectrum_count: (a: number) => number;
    readonly wharmonicspectrum_energy: (a: number) => number;
    readonly wharmonicspectrum_phasor: (a: number, b: number) => [number, number, number];
    readonly wharmonicspectrum_reconstruct: (a: number) => [number, number];
    readonly wmapsequence_count: (a: number) => number;
    readonly wmapsequence_dimension: (a: number) => number;
    readonly wmapsequence_factor: (a: number, b: number, c: number, d: number, e: number, f: number, g: number) => [number, number, number];
    readonly wmapsequence_inverse: (a: number) => [number, number, number];
    readonly wmapsequence_item: (a: number, b: number) => [number, number, number, number];
    readonly wmapsequence_reduced: (a: number) => [number, number, number];
    readonly wmapsequence_toMatrix: (a: number) => [number, number];
    readonly wmapsequence_toReflections: (a: number) => [number, number, number];
    readonly wmultivector_add: (a: number, b: number) => [number, number, number];
    readonly wmultivector_algebra: (a: number) => number;
    readonly wmultivector_antiCommutator: (a: number, b: number) => [number, number, number];
    readonly wmultivector_cliffordConjugate: (a: number) => number;
    readonly wmultivector_coefficients: (a: number) => [number, number, number, number];
    readonly wmultivector_commutator: (a: number, b: number) => [number, number, number];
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
    readonly woutermorphism_apply: (a: number, b: number) => [number, number, number];
    readonly woutermorphism_compoundMatrix: (a: number, b: number, c: number) => [number, number, number, number];
    readonly woutermorphism_create: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly woutermorphism_determinant: (a: number, b: number) => [number, number, number];
    readonly woutermorphism_toMatrix: (a: number, b: number) => [number, number, number, number];
    readonly woutermorphism_transpose: (a: number) => [number, number, number];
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
    readonly wrotatingframeoperator_apply: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number];
    readonly wrotatingframeoperator_fromDqGains: (a: number, b: number, c: number, d: number) => [number, number, number];
    readonly wrotatingframeoperator_fromMultipliers: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number) => [number, number, number];
    readonly wrotatingframeoperator_mirrorBin: (a: number, b: number) => number;
    readonly wrotatingframeoperator_pairRho: (a: number, b: number) => number;
    readonly wrotatingframeoperator_passivityMargin: (a: number) => number;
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
    readonly wsubspace_add: (a: number, b: number) => [number, number, number];
    readonly wsubspace_basisMatrix: (a: number) => [number, number];
    readonly wsubspace_bivectorMatrix: (a: number) => [number, number, number, number];
    readonly wsubspace_bladeTerms: (a: number) => [number, number];
    readonly wsubspace_cliffordConjugate: (a: number) => [number, number, number];
    readonly wsubspace_complement: (a: number, b: number) => [number, number, number];
    readonly wsubspace_containsVector: (a: number, b: number, c: number) => [number, number, number];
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
    readonly wsymmetrygroup_average: (a: number, b: number, c: number) => [number, number, number, number];
    readonly wsymmetrygroup_certifyPassivity: (a: number, b: number, c: number) => [number, number, number, number];
    readonly wsymmetrygroup_commutantBasis: (a: number) => [number, number, number, number];
    readonly wsymmetrygroup_commutantDimension: (a: number) => [number, number, number];
    readonly wsymmetrygroup_dimension: (a: number) => number;
    readonly wsymmetrygroup_finite: (a: number, b: number, c: number, d: number, e: number) => [number, number, number];
    readonly wsymmetrygroup_irreducibleType: (a: number) => [number, number, number, number];
    readonly wsymmetrygroup_name: (a: number) => [number, number];
    readonly wsymmetrygroup_named: (a: number, b: number, c: number) => [number, number, number];
    readonly wsymmetrygroup_onSignals: (a: number, b: number, c: number) => [number, number, number];
    readonly wsymmetrygroup_rho: (a: number, b: number, c: number) => [number, number, number];
    readonly wvectorframe_blade: (a: number) => [number, number, number];
    readonly wvectorframe_count: (a: number) => number;
    readonly wvectorframe_curvatures: (a: number) => [number, number, number, number];
    readonly wvectorframe_darbouxBivector: (a: number) => [number, number, number];
    readonly wvectorframe_fromMatrix: (a: number, b: number, c: number, d: number, e: number) => [number, number, number];
    readonly wvectorframe_gramMatrix: (a: number) => [number, number, number, number];
    readonly wvectorframe_gramSchmidt: (a: number) => [number, number, number];
    readonly wvectorframe_reciprocal: (a: number) => [number, number, number];
    readonly wvectorframe_toMatrix: (a: number, b: number) => [number, number, number, number];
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
    readonly __wbindgen_externrefs: WebAssembly.Table;
    readonly __externref_table_dealloc: (a: number) => void;
    readonly __wbindgen_malloc: (a: number, b: number) => number;
    readonly __wbindgen_realloc: (a: number, b: number, c: number, d: number) => number;
    readonly __wbindgen_free: (a: number, b: number, c: number) => void;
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
