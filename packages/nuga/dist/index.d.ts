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
 *   collected; call `dispose()` to release it immediately in hot loops. {@link Quaternion} and
 *   {@link DualQuaternion} are plain values and need no release.
 *
 * Besides subspaces, bivectors and similitudes ({@link Space}) and conformal and projective geometry
 * ({@link Cga}, {@link Pga}) the package has full multivectors ({@link GeometricAlgebra}), quaternions and
 * matrix factorizations ({@link MapSequence}), vector signals ({@link Signals}) and symmetry-equivariant
 * operators ({@link SymmetryGroup}, {@link Symmetry}).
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
    /**
     * Factor a metric isometry matrix into the smallest number of reflections. This is at most the dimension, except for a
     * translation along a null direction in the signature (1, 1, 1), which needs four.
     */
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
    /** Reciprocal frame of the columns of an n×k matrix: its columns r_i satisfy r_i · a_j = δ_ij. */
    reciprocalFrame(frame: MatrixLike): Matrix;
    /** Whether a linear map preserves the metric. */
    isIsometry(m: MatrixLike): boolean;
    /** Whether a linear map multiplies the metric by a constant σ, and that constant (the squared scale). */
    similarityRatio(m: MatrixLike): {
        isSimilarity: boolean;
        squaredScale: number;
    };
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
/** Terms of a multivector: `[basis vector indices (0-based), coefficient]`. */
export type BladeTerms = [number[], number][];
/** Bilinear products of {@link Multivector.product}. */
export type ProductName = "gp" | "op" | "lcp" | "rcp" | "sp" | "fdp" | "hip";
/**
 * A geometric algebra whose elements are full multivectors. The metric is a fixed quadratic form, or
 * open-dimensional: a multivector then may use any basis vector up to e₁₂₈. Only nonzero terms are stored.
 */
export declare class GeometricAlgebra extends Handle<W.WAlgebra> {
    /** Open-dimensional algebra: the first `q` basis vectors square to −1, the next `r` to 0, all others to +1. */
    static open(q?: number, r?: number): GeometricAlgebra;
    /** Cl(p, q, r): p basis vectors square to +1, then q to −1, then r to 0. */
    static fromSignature(p: number, q?: number, r?: number): GeometricAlgebra;
    /** The algebra of any symmetric metric matrix. */
    static fromMetric(metric: MatrixLike): GeometricAlgebra;
    /** The algebra with the metric of a {@link Space}. */
    static fromSpace(space: Space): GeometricAlgebra;
    /** Number of basis vectors; `undefined` for an open-dimensional algebra. */
    get dimension(): number | undefined;
    /** True when the basis vectors are mutually orthogonal. */
    get isOrthogonal(): boolean;
    /** Multivector of dense coefficients, blade e_I at index bitmask(I). */
    multivector(coefficients: VectorLike): Multivector;
    /** Multivector of its nonzero terms, e.g. `{ "": 1, "0,2": -3 }` for 1 − 3 e₁∧e₃. */
    fromTerms(terms: Record<string, number> | BladeTerms): Multivector;
    scalar(value: number): Multivector;
    vector(coordinates: VectorLike): Multivector;
    /** `value` e_{i₁} ∧ … ∧ e_{i_k}; a permutation of the indices changes the sign. */
    blade(indices: number[], value?: number): Multivector;
    /** Bivector Σ_{i<j} B_ij e_i ∧ e_j of a skew matrix. */
    bivector(matrix: MatrixLike): Multivector;
    /** Unit pseudoscalar of the first `n` basis vectors (all of them when omitted). */
    pseudoscalar(n?: number): Multivector;
    /** v₁ ∧ v₂ ∧ … of vectors of equal length. */
    outerProduct(...vectors: VectorLike[]): Multivector;
    /** v₁ v₂ … of vectors of equal length: a versor when no factor is null. */
    geometricProduct(...vectors: VectorLike[]): Multivector;
    randomMultivector(seed: number, n?: number): Multivector;
    randomBlade(grade: number, seed: number, n?: number): Multivector;
}
/** Full multivector: a sum of terms of any grade. Create one with {@link GeometricAlgebra} or from the library's other objects. */
export declare class Multivector extends Handle<W.WMultivector> {
    static fromCoefficients(signature: [number, number, number?], coefficients: VectorLike): Multivector;
    static vector(signature: [number, number, number?], coordinates: VectorLike): Multivector;
    /** The weighted blade of a subspace. */
    static fromSubspace(s: Subspace): Multivector;
    static fromBivector(b: Bivector): Multivector;
    /** The product of the normals of a similitude; the scaling factor is not included. */
    static fromSimilitude(s: Similitude): Multivector;
    algebra(): GeometricAlgebra;
    /** All 2ⁿ coefficients, blade e_I at index bitmask(I). Fails for an open-dimensional algebra; use {@link toArray}. */
    get coefficients(): Float64Array;
    /** The 2ⁿ coefficients on the first `n` basis vectors. */
    toArray(n?: number): Float64Array;
    /** The stored terms. */
    get terms(): BladeTerms;
    get scalarPart(): number;
    /** Coordinates of the grade-1 part. */
    vectorPart(n?: number): Float64Array;
    /** Skew matrix B of a bivector Σ_{i<j} B_ij e_i ∧ e_j. */
    toSkewMatrix(n?: number): Matrix;
    /** Grades with a coefficient larger than `tolerance`. */
    grades(tolerance?: number): number[];
    grade(k: number): Multivector;
    evenPart(): Multivector;
    oddPart(): Multivector;
    add(o: Multivector): Multivector;
    subtract(o: Multivector): Multivector;
    times(s: number): Multivector;
    /** Geometric product. */
    gp(o: Multivector): Multivector;
    /** Outer (wedge) product. */
    op(o: Multivector): Multivector;
    /** Left contraction. */
    lc(o: Multivector): Multivector;
    /** Right contraction. */
    rc(o: Multivector): Multivector;
    /** Any product by name; `euclidean` replaces the metric by the Euclidean one. */
    product(name: ProductName, o: Multivector, euclidean?: boolean): Multivector;
    /** ½(ab − ba). */
    commutator(o: Multivector): Multivector;
    /** ½(ab + ba). */
    antiCommutator(o: Multivector): Multivector;
    scalarProduct(o: Multivector): number;
    reverse(): Multivector;
    gradeInvolution(): Multivector;
    cliffordConjugate(): Multivector;
    /** Inverse for the geometric product. */
    inverse(): Multivector;
    /** Scalar part of a ã; negative for some elements of an indefinite metric. */
    normSquared(): number;
    /** Euclidean norm of the coefficients. */
    euclideanNorm(): number;
    normalized(): Multivector;
    /** Contraction into the inverse pseudoscalar of the first `n` basis vectors. */
    dual(n?: number): Multivector;
    /** Inverse of {@link dual}. */
    undual(n?: number): Multivector;
    exp(): Multivector;
    dropSmallTerms(tolerance?: number): Multivector;
    isClose(o: Multivector, rtol?: number, atol?: number): boolean;
    isBlade(tolerance?: number): boolean;
    isVersor(tolerance?: number): boolean;
    /** Orthonormal pairs (u, v) with this Euclidean bivector equal to Σ weight · u ∧ v. */
    invariantPlanes(): {
        weight: number;
        u: Float64Array;
        v: Float64Array;
    }[];
    /** Orthogonal projection of `x` on this blade. */
    project(x: Multivector): Multivector;
    /** Reflection v x v⁻¹ of `x` in the line of this vector v. For the hyperplane normal to v use `Versor.from(v).apply(x)`. */
    reflect(x: Multivector): Multivector;
    toSubspace(space: Space): Subspace;
    toBivector(space: Space): Bivector;
    toSimilitude(space: Space, scalingFactor?: number): Similitude;
    toString(): string;
    toLatex(): string;
}
/** A product of non-null vectors, acting as an orthogonal map on the whole algebra. */
export declare class Versor extends Handle<W.WVersor> {
    static from(multivector: Multivector): Versor;
    /** A unit even versor. */
    static rotor(multivector: Multivector): Versor;
    /** The versor of a matrix that preserves the metric. */
    static fromMatrix(algebra: GeometricAlgebra, matrix: MatrixLike): Versor;
    /** The rotor exp(B/2): the isometry generated by B, the same map as `bivector.exp()` of a {@link Bivector}. */
    static fromBivector(bivector: Multivector): Versor;
    /** Rotation by `angle` in the plane of a 2-blade; for the plane v ∧ u it turns u towards v. */
    static fromAngle(angle: number, plane: Multivector): Versor;
    /** The shortest rotation that takes the direction of one vector to the other. */
    static between(source: Multivector, target: Multivector): Versor;
    multivector(): Multivector;
    get kind(): "versor" | "scaling-rotor" | "rotor";
    inverse(): Versor;
    apply(x: Multivector): Multivector;
    mapVector(v: VectorLike): Float64Array;
    toMatrix(n?: number): Matrix;
    /** Angle and unit plane of a rotor. */
    angleAndPlane(): {
        angle: number;
        plane: Multivector;
    };
}
/** A linear map of vectors extended to all multivectors: f(a ∧ b) = f(a) ∧ f(b). */
export declare class Outermorphism extends Handle<W.WOutermorphism> {
    static fromMatrix(algebra: GeometricAlgebra, matrix: MatrixLike): Outermorphism;
    apply(x: Multivector): Multivector;
    transpose(): Outermorphism;
    determinant(n?: number): number;
    /** Matrix of the map on the grade-`k` blades (all k×k minors). */
    compoundMatrix(k: number, n?: number): Matrix;
}
/** Independent vectors, in order. */
export declare class VectorFrame extends Handle<W.WVectorFrame> {
    private rows;
    private static wrap;
    /** The frame of the columns of an n×k matrix. */
    static fromMatrix(algebra: GeometricAlgebra, matrix: MatrixLike): VectorFrame;
    get length(): number;
    toMatrix(): Matrix;
    gramMatrix(): Matrix;
    /** Outer product of the vectors. */
    blade(): Multivector;
    reciprocal(): VectorFrame;
    /** Unit vectors of the Gram–Schmidt process. */
    gramSchmidt(): VectorFrame;
    /** Curvatures of a curve whose first derivatives are the vectors of this frame. */
    curvatures(): Float64Array;
    /** The Darboux bivector of that curve. */
    darbouxBivector(): Multivector;
    /** The blades that the Darboux bivector is the sum of. */
    darbouxBlades(): Multivector[];
}
/**
 * Conformal space of ℝⁿ in full multivectors, with the basis order (e₋, e₊, e₁, …, e_n). {@link Cga} offers the same
 * objects as subspaces, with more operations, and orders the basis as (e₁, …, e_n, e₊, e₋).
 */
export declare class ConformalSpace extends Handle<W.WConformalSpace> {
    static create(n: number): ConformalSpace;
    point(position: VectorLike): Multivector;
    /** IPNS vector of a sphere. */
    sphere(center: VectorLike, squaredRadius: number): Multivector;
    /** IPNS vector of a hyperplane. */
    hyperplane(normal: VectorLike, distance: number): Multivector;
    /** OPNS blade of the round (point pair, circle, sphere, …) through the points. */
    roundThrough(...points: VectorLike[]): Multivector;
    /** OPNS blade of the flat (line, plane, …) through the points. */
    flatThrough(...points: VectorLike[]): Multivector;
    toOpns(ipns: Multivector): Multivector;
    toIpns(opns: Multivector): Multivector;
    /** Centre of an IPNS sphere, or the position of a point. */
    center(sphere: Multivector): Float64Array;
    squaredRadius(sphere: Multivector): number;
    normal(hyperplane: Multivector): Float64Array;
    distanceFromOrigin(hyperplane: Multivector): number;
    squaredDistance(a: Multivector, b: Multivector): number;
}
/** The basis and the names in which multivectors of ℝⁿ or of its conformal space are printed. */
export declare class BasisSpecs extends Handle<W.WBasisSpecs> {
    static vga(n: number): BasisSpecs;
    /**
     * Conformal space of `n` ≥ 4 dimensions (n − 2 Euclidean ones), shown in the null basis (e_o, …, e_∞), or in
     * (…, e₊, e₋) when `orthogonal`. For multivectors in the basis order of `Cga.canonical`, not of {@link ConformalSpace}.
     */
    static cga(n: number, orthogonal?: boolean): BasisSpecs;
    /** Coefficients in the display basis; those up to `tolerance` times the largest are left out. */
    displayTerms(x: Multivector, tolerance?: number): BladeTerms;
    toText(x: Multivector, tolerance?: number): string;
    toLatex(x: Multivector, tolerance?: number): string;
}
/**
 * Quaternion w + x i + y j + z k, a plain value without WebAssembly memory.
 *
 * A rotation by θ about the unit axis n is cos(θ/2) − sin(θ/2) n, as in NuGA.NET's `LinFloat64Quaternion`. Other
 * software (Three.js for example) uses + sin(θ/2) n: convert with {@link conjugate}.
 */
export declare class Quaternion {
    readonly w: number;
    readonly x: number;
    readonly y: number;
    readonly z: number;
    constructor(w: number, x: number, y: number, z: number);
    static fromArray(v: VectorLike): Quaternion;
    static identity(): Quaternion;
    static fromAxisAngle(axis: VectorLike, angle: number): Quaternion;
    static fromMatrix(rotation: MatrixLike): Quaternion;
    /** Roll about z first, then pitch about x, then yaw about y. */
    static fromYawPitchRoll(yaw: number, pitch: number, roll: number): Quaternion;
    /** The shortest rotation from the direction of `source` to that of `target`. */
    static between(source: VectorLike, target: VectorLike): Quaternion;
    toArray(): Float64Array;
    conjugate(): Quaternion;
    /** The quaternion product `this · o`. For rotations this applies `this` first; see {@link then}. */
    multiply(o: Quaternion): Quaternion;
    /** This rotation followed by `next`. */
    then(next: Quaternion): Quaternion;
    inverse(): Quaternion;
    normalized(): Quaternion;
    /** Rotate one 3-vector, or N packed 3-vectors. */
    rotate(points: VectorLike): Float64Array;
    toMatrix(): Matrix;
    angleAndAxis(): {
        angle: number;
        axis: Float64Array;
    };
    slerp(o: Quaternion, t: number): Quaternion;
}
/**
 * Dual quaternion `real + ε dual`, a plain value: a rigid motion of space, or a point, a line or a plane.
 */
export declare class DualQuaternion {
    readonly real: Quaternion;
    readonly dual: Quaternion;
    constructor(real: Quaternion, dual: Quaternion);
    /** From eight numbers, real part first. */
    static fromArray(v: VectorLike): DualQuaternion;
    static point(position: VectorLike): DualQuaternion;
    static lineThrough(p: VectorLike, q: VectorLike): DualQuaternion;
    /** The plane {x : n · x + d = 0}. */
    static plane(normal: VectorLike, d: number): DualQuaternion;
    /** Rotate, then translate. */
    static motion(translation: VectorLike, rotation?: Quaternion): DualQuaternion;
    /** From a 4×4 rigid motion matrix. */
    static fromMatrix(m: MatrixLike): DualQuaternion;
    /** Rotation about an axis through `point`, with a shift of `pitch · angle` along it. */
    static screw(axis: VectorLike, angle: number, pitch: number, point: VectorLike): DualQuaternion;
    /** Weighted blend of motions, as used for skinning. */
    static blend(motions: DualQuaternion[], weights: VectorLike): DualQuaternion;
    toArray(): Float64Array;
    multiply(o: DualQuaternion): DualQuaternion;
    inverse(): DualQuaternion;
    normalized(): DualQuaternion;
    log(): DualQuaternion;
    exp(): DualQuaternion;
    /** The fraction `t` of a motion along its screw axis. */
    power(t: number): DualQuaternion;
    /** Screw interpolation between two motions. */
    sclerp(o: DualQuaternion, t: number): DualQuaternion;
    rotation(): Quaternion;
    translation(): Float64Array;
    /** The 4×4 matrix of a rigid motion. */
    toMatrix(): Matrix;
    /** Move one position, or N packed positions. */
    transformPositions(points: VectorLike): Float64Array;
    transformLine(line: DualQuaternion): DualQuaternion;
    transformPlane(plane: DualQuaternion): DualQuaternion;
    screwParameters(): {
        axis: Float64Array;
        angle: number;
        pitch: number;
        point: Float64Array;
        distance: number;
    };
    /** Position of a point. */
    position(): Float64Array;
    /** The line in which this plane meets another one. */
    meetPlane(o: DualQuaternion): DualQuaternion;
    /** The point in which this line meets a plane. */
    meetLineWithPlane(plane: DualQuaternion): DualQuaternion;
    /** The plane that contains this line and a point. */
    joinLineWithPoint(point: DualQuaternion): DualQuaternion;
    /** Distance between flats; `kind` says what this object and `o` are. */
    distanceTo(o: DualQuaternion, kind: "point-point" | "point-line" | "point-plane" | "line-line"): number;
}
/** One factor of a {@link MapSequence}. */
export type ElementaryMap = {
    type: "rotation";
    angle: number;
    u: Float64Array;
    v: Float64Array;
} | {
    type: "scaling";
    factor: number;
    direction: Float64Array;
};
/** An ordered product of plane rotations and scalings along a direction (−1 is a reflection); the first is applied first. */
export declare class MapSequence extends Handle<W.WMapSequence> {
    /** Factor a rotation matrix into rotations in mutually orthogonal planes. */
    static rotations(matrix: MatrixLike, tolerance?: number): MapSequence;
    /** Factor an orthogonal matrix into plane rotations and at most one reflection. */
    static orthogonal(matrix: MatrixLike, tolerance?: number): MapSequence;
    /** Factor an orthogonal matrix into reflections. */
    static reflections(matrix: MatrixLike, tolerance?: number): MapSequence;
    /** Factor a matrix into directional scalings. */
    static scalings(matrix: MatrixLike): MapSequence;
    private static factor;
    get dimension(): number;
    get length(): number;
    maps(): ElementaryMap[];
    toMatrix(): Matrix;
    inverse(): MapSequence;
    /** The same map with every rotation written as two reflections. */
    toReflections(): MapSequence;
    /** The same orthogonal map with the fewest planes: at most n/2 rotations and one reflection. */
    reduced(): MapSequence;
}
/** The frame a fraction `t` of the way between two orthonormal frames (n×k), along the shortest rotation. */
export declare function interpolateOrthonormalFrames(a: MatrixLike, b: MatrixLike, t: number): Matrix;
/** Witt (null) basis ↔ orthonormal metric basis for signature (p, q). */
export declare class WittConverter extends Handle<W.WWittConverter> {
    static create(p: number, q: number): WittConverter;
    wittToMetricVector(v: VectorLike): Float64Array;
    metricToWittVector(v: VectorLike): Float64Array;
}
/** Status codes of {@link PolarDecomposition.status}. */
export declare const POLAR_REGULAR = 0;
export declare const POLAR_ZERO = 1;
export declare const POLAR_ALIGNED = 2;
export declare const POLAR_ANTIPODAL = 3;
/**
 * Treatment of samples along −e (no unique rotation plane): `"skip"` (contribute nothing; counted),
 * `"raise"` (throw), or a fallback vector p (rotate by π in the plane e ∧ p).
 */
export type AntipodalPolicy = "skip" | "raise" | VectorLike;
export type ConvolutionMethod = "auto" | "direct" | "fft";
export interface PolarOptions {
    /** Index r of the reference axis e = e_r (default 0, Dalal's e₁). */
    reference?: number;
    antipodal?: AntipodalPolicy;
    /** s = sin θ at or below this counts as aligned / antipodal (default 1e-12). */
    antipodalTolerance?: number;
    /** |x| at or below this counts as zero (default 0). */
    zeroTolerance?: number;
}
/**
 * Polar data of a batch of vectors x_k ∈ Rⁿ: |x|, θ = ∠(e, x̂) ∈ [0, π] and the unit plane vector b ⊥ e, so
 * that the polar rotation M = I + (c−1)(eeᵀ+bbᵀ) + s(beᵀ−ebᵀ) is the smallest rotation taking e to x̂. The
 * polar similitude v ↦ |x| M v is Dalal's scale-rotation |x| X^{−1/2} v X^{1/2}, X = e x̂.
 */
export declare class PolarDecomposition extends Handle<W.WPolarDecomposition> {
    get count(): number;
    get dimensions(): number;
    get reference(): number;
    magnitudes(): Float64Array;
    cosines(): Float64Array;
    sines(): Float64Array;
    angles(): Float64Array;
    /** Plane vectors b, count×n row-major (zero rows where undefined). */
    planeVectors(): Float64Array;
    /** {@link POLAR_REGULAR}, {@link POLAR_ZERO}, {@link POLAR_ALIGNED} or {@link POLAR_ANTIPODAL} per sample. */
    status(): Int8Array;
    /** count×n×n row-major rotation matrices M_k (zero for samples that do not contribute). */
    rotationMatrices(antipodal?: AntipodalPolicy): Float64Array;
    /** count×n×n similarity matrices |x_k| M_k. */
    similarityMatrices(antipodal?: AntipodalPolicy): Float64Array;
    /** Reflection normals [m_k, e] (count×2×n; NuGA column order, e applied first), m = cos(θ/2)e + sin(θ/2)b. */
    reflectionNormals(antipodal?: AntipodalPolicy): Float64Array;
    /** 1 where the sample contributes, 0 where it does not. */
    activeMask(antipodal?: AntipodalPolicy): Uint8Array;
    /** |x_k| R_{x_k}(v_k) for every sample; `v` is count×n packed, or one n-vector used for all samples. */
    scaleRotate(v: VectorLike, antipodal?: AntipodalPolicy): Float64Array;
    /** The polar similitudes as {@link Similitude} objects of a Euclidean space (`null` where undefined). */
    similitudes(space: Space, antipodal?: AntipodalPolicy): (Similitude | null)[];
}
/** Complex planar data: `re`/`im` are rows×cols (plane-major); `omegas` holds the frequencies of a spectrum. */
export interface PlanarArray {
    re: Float64Array;
    im: Float64Array;
    rows: number;
    cols: number;
    omegas: Float64Array;
}
/**
 * Batched kernels for vector-valued signals over Rⁿ (Euclidean metric). A signal is T vectors packed as one
 * T×n row-major array; impulse responses are sampled from t = 0; every convolution and transform sum is
 * multiplied by the sample spacing dt. Transforms use X(ω) = Σ_k z(t_k) e^{−iω t_k} dt, t_k = t0 + k·dt, with
 * the planar component z = x·u + i x·w of a plane (u, w) (planes packed P×2×n; w = 0 marks a line).
 */
export declare const Signals: {
    polarDecomposition(x: VectorLike, n: number, opts?: PolarOptions): PolarDecomposition;
    /** One call: |x_k| R_{x_k}(v_k) for all k (`v` is T×n, or one n-vector). */
    scaleRotateBatch(x: VectorLike, v: VectorLike, n: number, opts?: PolarOptions): Float64Array;
    /** One similitude per sample from k reflection normals each (T×k×n; the last normal is applied first). */
    mapByReflectionsBatch(normals: VectorLike, k: number, scaling: VectorLike | number, v: VectorLike, n: number): Float64Array;
    /** y_k = dt Σ_j S_j h_{k−j} for any matrix sequence S (T×n×n) — polar, TOP-wise or user-chosen similitudes. */
    matrixSequenceConvolve(s: VectorLike, h: VectorLike, n: number, dt?: number, method?: ConvolutionMethod): Float64Array;
    /**
     * Dalal's VV convolution (4.29f), y_k = dt Σ_j |x_j| R_{x_j}(h_{k−j}), on the grid of x. `"direct"` costs
     * O(T·L·n); `"fft"` evaluates n² scalar convolutions by FFT, O(n²(T+L)log(T+L)); `"auto"` chooses.
     */
    vvConvolve(x: VectorLike, h: VectorLike, n: number, dt?: number, opts?: PolarOptions & {
        method?: ConvolutionMethod;
    }): {
        y: Float64Array;
        zeroCount: number;
        antipodalCount: number;
        method: string;
    };
    /** The VV convolution at selected output indices only. */
    vvConvolveAt(x: VectorLike, h: VectorLike, n: number, dt: number, indices: ArrayLike<number>, opts?: PolarOptions): Float64Array;
    /** Dalal's canonical TOPs e_{2k−1}e_{2k}, packed ⌈n/2⌉×2×n (odd n: the last entry is the line (e_n, 0)). */
    canonicalPlanes(n: number): Float64Array;
    /** Invariant planes (P×2×n) and rates of a bivector, from its decomposition into commuting blades. */
    invariantPlanes(b: Bivector): {
        planes: Float64Array;
        rates: Float64Array;
    };
    planarComponents(x: VectorLike, n: number, planes?: VectorLike): PlanarArray;
    /** Planar spectra (D25 (5.19)) at arbitrary frequencies; canonical TOPs unless `planes` is given. */
    planarSpectra(x: VectorLike, n: number, dt: number, t0: number, omegas: VectorLike, planes?: VectorLike): PlanarArray;
    /** Planar spectra on the DFT grid ω_q = 2πq/(T·dt) (FFT order), by FFT. */
    planarSpectraDft(x: VectorLike, n: number, dt: number, t0?: number, planes?: VectorLike): PlanarArray;
    /** Inverse of {@link Signals.planarSpectraDft} (exact when the planes span Rⁿ). */
    planarInverseDft(re: VectorLike, im: VectorLike, samples: number, dt: number, t0: number, n: number, planes?: VectorLike): Float64Array;
    /** Dalal's sandwich transform (5.1) in the plane j = u ∧ w (`plane` = [u, w], 2n values): W×n vectors. */
    sandwichFourierTransform(x: VectorLike, n: number, dt: number, t0: number, plane: VectorLike, omegas: VectorLike): Float64Array;
};
/** Complex data: `re` and `im` are rows×cols, row-major. */
export interface ComplexArray {
    re: Float64Array;
    im: Float64Array;
    rows: number;
    cols: number;
}
export type ComplexLike = {
    re: VectorLike;
    im: VectorLike;
};
/** Groups of {@link SymmetryGroup.named}; the argument is the number of phases, channels, planes or modes. */
export type SymmetryGroupName = "cyclic-channel-shift" | "cyclic-phase-shift" | "quarter-turn" | "phasor-conjugation" | "cyclic-phase-shift-with-quarter-turn" | "cyclic-phase-shift-with-quarter-turn-and-conjugation" | "special-orthogonal" | "tops-torus" | "dihedral" | "dihedral-phase-shift" | "dihedral-phase-shift-with-quarter-turn" | "special-unitary" | "unitary";
/**
 * A compact group of real orthogonal matrices. Its average projects any operator on the operators that commute with
 * the group, and {@link rho} measures how far an operator is from that class.
 */
export declare class SymmetryGroup extends Handle<W.WSymmetryGroup> {
    static named(name: SymmetryGroupName, n: number): SymmetryGroup;
    /** The finite group generated by orthogonal matrices. */
    static finite(name: string, generators: MatrixLike[]): SymmetryGroup;
    /** This channel symmetry on signals of `period` samples, together with the time shifts when `timeShifts` is true. */
    onSignals(period: number, timeShifts?: boolean): SymmetryGroup;
    get name(): string;
    /** Size of the matrices that the group acts on. */
    get dimension(): number;
    /** Orthogonal projection of an operator on the commuting operators. */
    average(a: MatrixLike): Matrix;
    /** Relative distance ‖A − average(A)‖ / ‖A‖ from the commuting operators: 0 inside the class, at most 1. */
    rho(a: MatrixLike): number;
    /** Orthonormal basis of the commuting operators. */
    commutantBasis(): Matrix[];
    commutantDimension(): number;
    /** Schur type of an irreducible representation. */
    irreducibleType(): "real" | "complex" | "quaternionic";
    /** Lower bound of the smallest eigenvalue of ½(A + Aᵀ) from the group average of A. */
    certifyPassivity(a: MatrixLike): PassivityCertificate;
}
/** Result of {@link SymmetryGroup.certifyPassivity}. */
export interface PassivityCertificate {
    margin: number;
    residual: number;
    frobeniusResidual: number;
    lowerBound: number;
    certified: boolean;
}
/** Split of an oscillation Re(z e^{jθ}) into two circular motions of opposite sense. */
export interface Polarization {
    semiMajor: number;
    semiMinor: number;
    energy: number;
    isLinear: boolean;
    /** Norm of the part of z outside the given plane. */
    outOfPlaneResidual: number;
    /** Radii of the two circles. */
    plusRadius: number;
    minusRadius: number;
    plus: ComplexArray;
    minus: ComplexArray;
}
/** One circle or line of a {@link HarmonicSpectrum}. */
export interface HarmonicComponent {
    harmonic: number;
    /** Channel sequence index; `null` in a signal-adaptive spectrum. */
    piece: number | null;
    /** Circle radius, or half the length of a line. */
    size: number;
    kind: "circle" | "line";
    /** Sense of rotation of a circle, 0 for a line. */
    sense: 1 | -1 | 0;
    phasor: ComplexArray;
}
/** A real periodic signal of several channels as a sum of circles and lines. */
export declare class HarmonicSpectrum extends Handle<W.WHarmonicSpectrum> {
    /**
     * @param x T×n samples (rows = time)
     * @param plane `"symmetry"` uses the fixed planes of the channel sequences, `"signal"` the plane of each harmonic
     */
    static analyze(x: MatrixLike, plane?: "symmetry" | "signal"): HarmonicSpectrum;
    private shape;
    components(): HarmonicComponent[];
    /** The signal (T×n) from its components. */
    reconstruct(): Matrix;
    /** Equal to the sum of squares of the signal. */
    energy(): number;
}
/** The linear time-periodic operator w = A∗z + e^{j2ω₀t} B∗conj(z), such as different gains on the d and q axes. */
export declare class RotatingFrameOperator extends Handle<W.WRotatingFrameOperator> {
    static fromDqGains(period: number, baseBin: number, dGain: number, qGain: number): RotatingFrameOperator;
    /** From the multipliers A(ν) and B(ν) in the rotating frame. */
    static fromMultipliers(baseBin: number, a: ComplexLike, b: ComplexLike): RotatingFrameOperator;
    /** Apply to T×columns complex samples. */
    apply(z: ComplexLike, columns?: number): ComplexArray;
    /** Conjugate-linear share |B|/√(|A|² + |B|²) of the mirror pair through a bin. */
    pairRho(bin: number): number;
    /** The bin 2ω₀ − m that bin m is coupled to. */
    mirrorBin(bin: number): number;
    /** Smallest eigenvalue of the Hermitian part; the operator is passive when it is not negative. */
    passivityMargin(): number;
}
/** Transforms and operators of multichannel signals. A real signal is a T×n matrix (rows = time, columns = channels). */
export declare const Symmetry: {
    /** Symmetrical components q = Sₙᴴ u of n phase phasors. */
    sequenceAnalysis(u: ComplexLike): ComplexArray;
    /** Inverse of {@link Symmetry.sequenceAnalysis}. */
    sequenceSynthesis(q: ComplexLike): ComplexArray;
    /** Sequence × harmonic spectrum (n×T) of a real signal. */
    jointDft(x: MatrixLike): ComplexArray;
    /** Inverse of {@link Symmetry.jointDft}. */
    inverseJointDft(s: ComplexArray): Matrix;
    /** Periodic Hilbert transform of every channel. */
    hilbert(x: MatrixLike): Matrix;
    /** x + jHx of every channel. */
    analyticSignal(x: MatrixLike): ComplexArray;
    /** Fractional power Fᵗ of the n-point unitary DFT matrix. */
    fractionalDft(n: number, t: number, alternativeBranch?: boolean): ComplexArray;
    /** Short-time DFT of every channel; row = frame · window length + bin. */
    stft(x: MatrixLike, window: VectorLike, hop: number, circular?: boolean): ComplexArray;
    /** Circular components and ellipse of a complex amplitude, in the plane (p, q) or in its own plane. */
    polarization(z: ComplexLike, plane?: [VectorLike, VectorLike]): Polarization;
    /** Convolution whose kernel is turned by the direction of each input sample, or its linear or nonlinear part. */
    steeredConvolution(kernel: MatrixLike, x: MatrixLike, part?: "all" | "linear" | "nonlinear"): Matrix;
    /** ρ of a 2n×2n phasor operator for every group of the cyclic symmetry ladder. */
    classify(a: MatrixLike): {
        name: string;
        classDimension: number;
        rho: number;
    }[];
};
export {};
