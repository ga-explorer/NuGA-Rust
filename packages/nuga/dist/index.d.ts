/**
 * @nuga/core — numerical geometric algebra over real quadratic spaces, in the browser.
 *
 * A TypeScript API over the Rust/WebAssembly port of NuGApy. Nothing here talks to a
 * server: every computation runs locally in WebAssembly.
 *
 * ```ts
 * import { initNuga, Space } from "@nuga/core";
 * await initNuga();
 * const R3 = Space.euclidean(3);
 * const plane = R3.subspace([[1, 0], [0, 1], [0, 0]]);       // the xy-plane (columns = basis vectors)
 * const rot = R3.rotation(plane, Math.PI / 2);                // a similitude (versor)
 * rot.mapVector([1, 0, 0]);                                   // Float64Array [0, 1, 0]
 * ```
 *
 * Conventions
 * - Vectors are `ArrayLike<number>` in, `Float64Array` out.
 * - Matrices are {@link Matrix} (row-major `Float64Array` + shape). Anything accepted as a
 *   matrix may also be given as nested arrays `number[][]` (rows).
 * - Batch methods (`mapVectors`, `projectVectors`, `applyExponentialBatch`) take N points
 *   packed as one N×n row-major array — e.g. a Three.js `BufferAttribute.array` when n = 3 —
 *   and transform all of them in a single WebAssembly call.
 * - Objects hold WebAssembly memory. It is released automatically when they are garbage
 *   collected; call `dispose()` to release it immediately in hot loops.
 */
import * as W from "../wasm/nuga_wasm.js";
export type VectorLike = ArrayLike<number>;
export type MatrixLike = Matrix | number[][] | {
    rows: number;
    cols: number;
    data: ArrayLike<number>;
};
/**
 * Load the WebAssembly module. Call once before using the API.
 * In a browser the `.wasm` file is fetched next to this module; in Node pass its bytes:
 * `await initNuga(await fs.readFile(require.resolve("@nuga/core/wasm/nuga_wasm_bg.wasm")))`.
 */
export declare function initNuga(source?: BufferSource | URL | string | Response | WebAssembly.Module): Promise<void>;
/** Version of the Rust crate compiled into the WebAssembly module. */
export declare function version(): string;
/** Numerical-accuracy warnings raised since the last call (NuGApy's `NumericalAccuracyWarning`). */
export declare function takeWarnings(): string[];
/**
 * Replay a fixture file produced from the Python library (`tools/gen_fixtures.py`) and
 * return the comparison summary. This is how the website proves equivalence in the browser.
 */
export declare function checkEquivalence(fixtureJson: string, rtol?: number): EquivalenceSummary;
export interface EquivalenceSummary {
    cases: number;
    passed: number;
    median_rel_error: number;
    max_rel_error: number;
    by_op: Record<string, {
        cases: number;
        passed: number;
        max_rel_error: number;
    }>;
    failures: {
        id: string;
        detail: string;
    }[];
}
declare abstract class Handle<T extends {
    free(): void;
}> {
    /** @internal */
    protected h: T | null;
    /** @internal */
    constructor(handle: T);
    /** @internal */
    get raw(): T;
    /** Release the WebAssembly memory now instead of waiting for garbage collection. */
    dispose(): void;
}
/** A dense row-major matrix of doubles. */
export declare class Matrix {
    readonly rows: number;
    readonly cols: number;
    readonly data: Float64Array;
    constructor(rows: number, cols: number, data: Float64Array);
    static from(m: MatrixLike): Matrix;
    /** Matrix whose columns are the given vectors. */
    static fromColumns(cols: VectorLike[], n?: number): Matrix;
    static identity(n: number): Matrix;
    get(i: number, j: number): number;
    column(j: number): Float64Array;
    columns(): Float64Array[];
    toArray(): number[][];
    /** Column-major copy (the layout of Three.js `Matrix4.fromArray`, WebGL and glMatrix). */
    toColumnMajor(): Float64Array;
    /** Embed a 2×2 or 3×3 linear map into a homogeneous 4×4, column-major (for Three.js / WebGL). */
    toHomogeneous4(): Float64Array;
    transpose(): Matrix;
    multiply(b: MatrixLike): Matrix;
    toString(): string;
}
export type SpaceFamily = "grassmann" | "euclidean" | "canonical" | "sylvester" | "witt";
/**
 * A real quadratic space ℝ^(p,q,r): the ambient vector space with its metric.
 * Five families share one API: Grassmann (no metric), Euclidean, Canonical (diagonal metric),
 * Sylvester (general symmetric metric) and Witt (null-pair basis).
 */
export declare class Space extends Handle<W.WSpace> {
    /** Metric-free exterior algebra of dimension n. */
    static grassmann(n: number): Space;
    /** Euclidean space ℝⁿ. */
    static euclidean(n: number): Space;
    /** Diagonal metric diag(eta) (entries +1, −1 or 0 typically). */
    static canonical(eta: VectorLike): Space;
    /** ℝ^(p,q,r) with the diagonal metric (+1 ×p, −1 ×q, 0 ×r). */
    static fromSignature(p: number, q: number, r?: number): Space;
    /** Minkowski space ℝ^(n−1,1) (CGA layout: last two axes e₊, e₋). */
    static minkowski(n: number): Space;
    /** General symmetric metric matrix (diagonalized internally). */
    static sylvester(metric: MatrixLike): Space;
    static sylvesterFromSignature(p: number, q: number, r?: number): Space;
    /** Witt basis: null pairs for the hyperbolic part. */
    static witt(p: number, q: number): Space;
    static wittFromSignature(p: number, q: number, r?: number): Space;
    get dimensions(): number;
    get family(): SpaceFamily;
    /** [p, q, r] counts of positive, negative and null directions. */
    get signature(): [number, number, number];
    get metricMatrix(): Matrix;
    get isDegenerate(): boolean;
    get isEuclidean(): boolean;
    innerProduct(u: VectorLike, v: VectorLike): number;
    normSquared(v: VectorLike): number;
    /** Blade spanned by the columns of `basis` (n×k) with a weight. Vectors may be passed via `subspaceFromVectors`. */
    subspace(basis: MatrixLike, weight?: number, assumeOrthonormal?: boolean): Subspace;
    subspaceFromVectors(vectors: VectorLike[], weight?: number): Subspace;
    /** Blade from coordinates, e.g. `{ "0,1": 2 }` for 2 e₁∧e₂ (0-based indices). */
    subspaceFromBladeTerms(terms: Record<string, number> | [number[], number][]): Subspace;
    vector(v: VectorLike, weight?: number): Subspace;
    scalar(w?: number): Subspace;
    pseudoscalar(w?: number): Subspace;
    basisSubspace(indices: number[], weight?: number): Subspace;
    hyperplaneFromNormal(normal: VectorLike, weight?: number): Subspace;
    /** Bivector from its skew coefficient matrix C (B = Σ_{i<j} C_ij e_i∧e_j). */
    bivector(coefficients: MatrixLike): Bivector;
    bivectorFromIsometryGenerator(generator: MatrixLike): Bivector;
    /** Logarithm of a rotor (an isometry in the identity component). */
    bivectorFromRotorMatrix(rotor: MatrixLike): Bivector;
    bivectorFromBlade(blade: Subspace): Bivector;
    /** Versor s · n₁n₂…n_k from hyperplane normals (columns of an n×k matrix, applied left to right). */
    similitude(normals: MatrixLike, scalingFactor?: number): Similitude;
    similitudeFromNormals(normals: VectorLike[], scalingFactor?: number): Similitude;
    identity(scalingFactor?: number): Similitude;
    /** Factor a metric isometry matrix into reflections. */
    similitudeFromIsometryMatrix(isometry: MatrixLike, scalingFactor?: number): Similitude;
    similitudeFromSimilarityMatrix(m: MatrixLike): Similitude;
    /** Rotation by `angle` in the plane of a 2-blade. */
    rotation(plane: Subspace, angle: number): Similitude;
    /** Reflection in a subspace (mirror). */
    reflection(mirror: Subspace): Similitude;
    /** exp of a 2-blade as a similitude. */
    exponentialOfBlade(blade: Subspace, scalingFactor?: number): Similitude;
    /** Generalized eigenspaces of a linear map: one invariant subspace per eigenvalue cluster. */
    generalizedEigenspaces(linearMap: MatrixLike): {
        re: number;
        im: number;
        subspace: Subspace;
    }[];
    /** Metric rotation best aligning frame A to frame B (both n×k, columns = vectors). */
    optimalFrameRotation(a: MatrixLike, b: MatrixLike): Matrix;
    randomBivector(seed: number, lo?: number, hi?: number): Bivector;
    randomSubspace(grade: number, seed: number): Subspace;
    randomSimilitude(reflections: number, seed: number): Similitude;
}
/** A weighted blade: an oriented subspace with an orthonormal basis and a weight. */
export declare class Subspace extends Handle<W.WSubspace> {
    get grade(): number;
    get weight(): number;
    get spaceDimensions(): number;
    /** Orthonormal basis (n×k, columns). */
    get basis(): Matrix;
    /** Coordinates on the basis blades e_I: `[[indices], coefficient]` (0-based). */
    get bladeTerms(): [number[], number][];
    toString(): string;
    toLatex(): string;
    magnitude(): number;
    magnitudeSquared(): number;
    squared(): number;
    isNull(): boolean;
    dual(scale?: number): Subspace;
    undual(scale?: number): Subspace;
    complement(scale?: number): Subspace;
    hodgeDual(scale?: number): Subspace;
    reverse(): Subspace;
    gradeInvolution(): Subspace;
    cliffordConjugate(): Subspace;
    inverse(): Subspace;
    negative(): Subspace;
    times(s: number): Subspace;
    withWeight(w: number): Subspace;
    normalized(): Subspace;
    mapUsing(linearMap: MatrixLike): Subspace;
    /** Outer (wedge) product A ∧ B. */
    op(b: Subspace): Subspace;
    /** Left contraction A ⌋ B. */
    lcp(b: Subspace): Subspace;
    /** Right contraction A ⌊ B. */
    rcp(b: Subspace): Subspace;
    /** Fat-dot (symmetric) inner product. */
    fdp(b: Subspace): Subspace;
    /** Scalar product A * B. */
    innerProduct(b: Subspace): number;
    join(b: Subspace): Subspace;
    meet(b: Subspace): Subspace;
    add(b: Subspace): Subspace;
    subtract(b: Subspace): Subspace;
    factorOut(b: Subspace): Subspace;
    factorOutVector(v: VectorLike): Subspace;
    vectorLeftContraction(v: VectorLike): Subspace;
    isSameSubspace(b: Subspace): boolean;
    containsVector(v: VectorLike): boolean;
    projectVector(v: VectorLike): Float64Array;
    rejectVector(v: VectorLike): Float64Array;
    reflectVector(v: VectorLike): Float64Array;
    /** Project N points packed as N×n row-major (e.g. a Three.js position buffer when n = 3). */
    projectVectors(points: VectorLike): Float64Array;
    projectSubspace(b: Subspace): Subspace;
    rejectSubspace(b: Subspace): Subspace;
    reflectSubspace(b: Subspace): Subspace;
    projectionMatrix(): Matrix;
    reflectionMatrix(): Matrix;
    /** Split v = a + b with a in this blade and b in `other` (direct sum). */
    decompose(v: VectorLike, other: Subspace): [Float64Array, Float64Array];
    principalAngles(b: Subspace): Float64Array;
    gapDistance(b: Subspace): number;
    geodesicDistance(b: Subspace): number;
    /** Geodesic interpolation on the Grassmannian (weights interpolated geometrically). */
    slerp(target: Subspace, t: number): Subspace;
    /** Skew matrix u vᵀ − v uᵀ (times the weight) of a 2-blade. */
    bivectorMatrix(): Matrix;
}
/** A bivector (element of the Lie algebra of the metric's rotation group). */
export declare class Bivector extends Handle<W.WBivector> {
    get dimensions(): number;
    /** Skew coefficient matrix C. */
    get coefficients(): Matrix;
    /** Isometry generator L (the linear map v ↦ v ⌋ B), metric-skew. */
    get generator(): Matrix;
    normSquared(): number;
    magnitude(): number;
    innerProduct(b: Bivector): number;
    add(b: Bivector): Bivector;
    subtract(b: Bivector): Bivector;
    times(s: number): Bivector;
    normalized(): Bivector;
    /** Lie bracket [A, B]. */
    commutator(b: Bivector): Bivector;
    /** Baker–Campbell–Hausdorff combination (to 4th order). */
    bch(b: Bivector): Bivector;
    slerp(b: Bivector, t: number): Bivector;
    /** exp(B) as a similitude (product of reflections). */
    exp(): Similitude;
    /** exp(B) as an n×n rotor matrix. */
    expMatrix(): Matrix;
    cayleyRotor(): Matrix;
    /** exp(t·L)·v without forming the rotor. */
    applyExponential(t: number, v: VectorLike): Float64Array;
    /** exp(t·B) applied to N points packed N×n row-major (one WebAssembly call). */
    applyExponentialBatch(t: number, points: VectorLike): Float64Array;
    projectVector(v: VectorLike): Float64Array;
    isSimpleBlade(): boolean;
    pfaffian(): number;
    /** Mutually commuting 2-blades whose sum is this bivector (invariant planes). */
    decomposeToBlades(): Subspace[];
    mapUsing(linearMap: MatrixLike): Bivector;
}
/** A similitude s · n₁n₂…n_k: successive hyperplane reflections followed by uniform scaling. */
export declare class Similitude extends Handle<W.WSimilitude> {
    get count(): number;
    get scalingFactor(): number;
    get spaceDimensions(): number;
    /** Reflection normals (n×k, columns). */
    get normals(): Matrix;
    isometryMatrix(): Matrix;
    similarityMatrix(): Matrix;
    mapVector(v: VectorLike): Float64Array;
    /** Map N points packed N×n row-major by successive reflections (one WebAssembly call). */
    mapVectors(points: VectorLike): Float64Array;
    /** Same as `mapVectors` through the precomputed similarity matrix (fastest for large N). */
    mapVectorsViaMatrix(points: VectorLike): Float64Array;
    mapSubspace(s: Subspace): Subspace;
    mapBivector(b: Bivector): Bivector;
    /** this ∘ other (apply `this` first, then `other`; same as NuGApy's compose). */
    compose(other: Similitude): Similitude;
    inverse(): Similitude;
    withScalingFactor(s: number): Similitude;
    logarithm(): Bivector;
    logarithmMatrix(): Matrix;
    isRotation(): boolean;
    isInIdentityComponent(): boolean;
    hasBivectorLogarithm(): boolean;
    primaryRotationAngle(): number;
}
export type CgaBladeKind = "direction" | "flat" | "tangent" | "round" | "undefined";
/** Euclidean reading of a CGA blade: kind, centre, squared radius and weighted attitude. */
export declare class CgaComponents extends Handle<W.WCgaComponents> {
    get kind(): CgaBladeKind;
    get center(): Float64Array;
    /** Negative for imaginary rounds. */
    get squaredRadius(): number;
    get signedRadius(): number;
    get weight(): number;
    /** Euclidean blade spanning the carrier (e.g. the plane of a circle). */
    attitude(normalize?: boolean): Subspace;
    normal(normalize?: boolean): Subspace;
    /** `count` points on the round/flat, packed count×n (ready for a Three.js BufferGeometry). */
    supportingPoints(count: number, radius?: number): Float64Array;
    /** The two points of a point pair, as [a, b]. */
    pointPairEndpoints(): [Float64Array, Float64Array];
    toString(): string;
}
/**
 * Conformal geometric algebra of R^n inside a Minkowski space of dimension n + 2.
 * Points, spheres, planes, circles and lines are blades (`Subspace`s); conformal maps
 * (translations, rotations, scalings, inversions) are `Similitude`s.
 * OPNS = blade spanned by the object's points; IPNS = its dual.
 */
export declare class Cga extends Handle<W.WCga> {
    /** Basis (e_1..e_n, e_+, e_-). */
    static canonical(n: number): Cga;
    /** Null basis (e_o, -e_∞, e_1..e_n). */
    static witt(n: number): Cga;
    get layout(): "canonical" | "witt";
    get euclideanDimensions(): number;
    euclideanSpace(): Space;
    minkowskiSpace(): Space;
    /** Euclidean blade spanned by the given vectors, e.g. `cga.attitude([1,0,0],[0,1,0])` for the xy-plane. */
    attitude(...vectors: VectorLike[]): Subspace;
    point(p: VectorLike, weight?: number): Subspace;
    eo(weight?: number): Subspace;
    ei(weight?: number): Subspace;
    /** Dual sphere c + e_o + ½(|c|² − r²) e_∞ (negative `squaredRadius` = imaginary sphere). */
    ipnsHyperSphere(center: VectorLike, squaredRadius: number, weight?: number): Subspace;
    /** Dual plane n + d e_∞. */
    ipnsHyperPlane(normal: VectorLike, distance: number, weight?: number): Subspace;
    opnsDirection(attitude: Subspace, weight?: number): Subspace;
    ipnsDirection(attitude: Subspace, weight?: number): Subspace;
    opnsFlat(center: VectorLike, attitude: Subspace, weight?: number): Subspace;
    ipnsFlat(center: VectorLike, attitude: Subspace, weight?: number): Subspace;
    opnsTangent(center: VectorLike, attitude: Subspace, weight?: number): Subspace;
    ipnsTangent(center: VectorLike, attitude: Subspace, weight?: number): Subspace;
    /** Round (point pair, circle, sphere, …) with the given centre, attitude and squared radius. */
    opnsRound(center: VectorLike, attitude: Subspace, squaredRadius: number, weight?: number): Subspace;
    ipnsRound(center: VectorLike, attitude: Subspace, squaredRadius: number, weight?: number): Subspace;
    bladeKind(b: Subspace): CgaBladeKind;
    decodeOpns(b: Subspace): CgaComponents;
    decodeIpns(b: Subspace): CgaComponents;
    normalize(b: Subspace): Subspace;
    opnsRoundDistanceToPoint(b: Subspace, p: VectorLike): number;
    opnsFlatDistanceToPoint(b: Subspace, p: VectorLike): number;
    ipnsContainsPoint(b: Subspace, p: VectorLike): boolean;
    translation(t: VectorLike): Similitude;
    transversion(t: VectorLike): Similitude;
    /** Uniform scaling by `s` about `center` (origin when omitted). */
    scaling(s: number, center?: VectorLike): Similitude;
    sphericalInversion(center: VectorLike, squaredRadius: number): Similitude;
    hyperPlaneReflection(normal: VectorLike, originDistance: number): Similitude;
    pointReflection(p: VectorLike): Similitude;
    rotationAroundAxis3d(point: VectorLike, axis: VectorLike, angle: number): Similitude;
    screwMotion3d(point: VectorLike, axis: VectorLike, angle: number, distance: number): Similitude;
    /** Loxodromic (spiral) transformation between two points with the given factor. */
    loxodromic(a: VectorLike, b: VectorLike, factor: number): Similitude;
    /**
     * Apply a conformal map to N Euclidean points (packed N×n) in one call: embed, map,
     * dehomogenise. Points sent to infinity come back as NaN.
     */
    mapPoints(versor: Similitude, points: VectorLike): Float64Array;
}
/** Projective geometric algebra of R^n (degenerate metric, dimension n + 1). */
export declare class Pga extends Handle<W.WPga> {
    static create(n: number): Pga;
    galileanSpace(): Space;
    point(p: VectorLike, weight?: number): Subspace;
    hyperPlane(normal: VectorLike, distance: number, weight?: number): Subspace;
    line(p: VectorLike, direction: VectorLike, weight?: number): Subspace;
    translation(t: VectorLike): Similitude;
    hyperPlaneReflection(normal: VectorLike, distance: number): Similitude;
    pointReflection(p: VectorLike): Similitude;
    rotationAroundAxis3d(point: VectorLike, axis: VectorLike, angle: number): Similitude;
    reflection(flat: Subspace): Similitude;
}
/** Affine subspace (origin + span) fitted to points by PCA. */
export declare class AffineSubspace extends Handle<W.WAffine> {
    /** Fit a `k`-dimensional affine subspace to N points of R^n (packed N×n). */
    static fromPoints(n: number, points: VectorLike, k: number): AffineSubspace;
    get origin(): Float64Array;
    linearSubspace(): Subspace;
    project(p: VectorLike): Float64Array;
    distanceToPoint(p: VectorLike): number;
}
/** Multivector of Cl(p, q, r): 2^n coefficients, blade e_I at index bitmask(I). */
export declare class Multivector extends Handle<W.WMultivector> {
    static fromCoefficients(signature: [number, number, number?], coefficients: VectorLike): Multivector;
    static vector(signature: [number, number, number?], coordinates: VectorLike): Multivector;
    get coefficients(): Float64Array;
    /** Geometric product. */
    gp(o: Multivector): Multivector;
    /** Outer (wedge) product. */
    op(o: Multivector): Multivector;
    lc(o: Multivector): Multivector;
    rc(o: Multivector): Multivector;
    reverse(): Multivector;
    inverse(): Multivector;
    grade(k: number): Multivector;
    scalarProduct(o: Multivector): number;
    toString(): string;
}
/** Witt (null) basis ↔ orthonormal metric basis for signature (p, q). */
export declare class WittConverter extends Handle<W.WWittConverter> {
    static create(p: number, q: number): WittConverter;
    wittToMetricVector(v: VectorLike): Float64Array;
    metricToWittVector(v: VectorLike): Float64Array;
}
export {};
