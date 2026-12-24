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
import init, * as W from "../wasm/nuga_wasm.js";
let ready = null;
/**
 * Load the WebAssembly module. Call once before using the API.
 * In a browser the `.wasm` file is fetched next to this module; in Node pass its bytes:
 * `await initNuga(await fs.readFile(require.resolve("@nuga/core/wasm/nuga_wasm_bg.wasm")))`.
 */
export function initNuga(source) {
    if (!ready) {
        ready = init(source === undefined ? undefined : { module_or_path: source }).then(() => undefined);
    }
    return ready;
}
/** Version of the Rust crate compiled into the WebAssembly module. */
export function version() {
    return W.version();
}
/** Numerical-accuracy warnings raised since the last call (NuGApy's `NumericalAccuracyWarning`). */
export function takeWarnings() {
    return W.takeWarnings();
}
/**
 * Replay a fixture file produced from the Python library (`tools/gen_fixtures.py`) and
 * return the comparison summary. This is how the website proves equivalence in the browser.
 */
export function checkEquivalence(fixtureJson, rtol = 1e-8) {
    return JSON.parse(W.checkEquivalence(fixtureJson, rtol));
}
// ------------------------------------------------------------------------------------------
// Memory management
const registry = typeof FinalizationRegistry !== "undefined"
    ? new FinalizationRegistry((h) => {
        try {
            h.free();
        }
        catch {
            /* already freed */
        }
    })
    : null;
class Handle {
    /** @internal */
    constructor(handle) {
        this.h = handle;
        registry?.register(this, handle, this);
    }
    /** @internal */
    get raw() {
        if (!this.h)
            throw new Error("This object has been disposed.");
        return this.h;
    }
    /** Release the WebAssembly memory now instead of waiting for garbage collection. */
    dispose() {
        if (this.h) {
            registry?.unregister(this);
            this.h.free();
            this.h = null;
        }
    }
}
// ------------------------------------------------------------------------------------------
/** A dense row-major matrix of doubles. */
export class Matrix {
    constructor(rows, cols, data) {
        this.rows = rows;
        this.cols = cols;
        this.data = data;
        if (data.length !== rows * cols)
            throw new Error(`Matrix data has ${data.length} entries, expected ${rows * cols}`);
    }
    static from(m) {
        if (m instanceof Matrix)
            return m;
        if (Array.isArray(m)) {
            const rows = m.length;
            const cols = rows ? m[0].length : 0;
            const data = new Float64Array(rows * cols);
            for (let i = 0; i < rows; i++)
                for (let j = 0; j < cols; j++)
                    data[i * cols + j] = m[i][j];
            return new Matrix(rows, cols, data);
        }
        return new Matrix(m.rows, m.cols, Float64Array.from(m.data));
    }
    /** Matrix whose columns are the given vectors. */
    static fromColumns(cols, n) {
        const rows = n ?? (cols.length ? cols[0].length : 0);
        const data = new Float64Array(rows * cols.length);
        cols.forEach((c, j) => {
            for (let i = 0; i < rows; i++)
                data[i * cols.length + j] = c[i];
        });
        return new Matrix(rows, cols.length, data);
    }
    static identity(n) {
        const d = new Float64Array(n * n);
        for (let i = 0; i < n; i++)
            d[i * n + i] = 1;
        return new Matrix(n, n, d);
    }
    get(i, j) {
        return this.data[i * this.cols + j];
    }
    column(j) {
        const out = new Float64Array(this.rows);
        for (let i = 0; i < this.rows; i++)
            out[i] = this.data[i * this.cols + j];
        return out;
    }
    columns() {
        return Array.from({ length: this.cols }, (_, j) => this.column(j));
    }
    toArray() {
        return Array.from({ length: this.rows }, (_, i) => Array.from(this.data.subarray(i * this.cols, (i + 1) * this.cols)));
    }
    /** Column-major copy (the layout of Three.js `Matrix4.fromArray`, WebGL and glMatrix). */
    toColumnMajor() {
        const out = new Float64Array(this.rows * this.cols);
        for (let i = 0; i < this.rows; i++)
            for (let j = 0; j < this.cols; j++)
                out[j * this.rows + i] = this.data[i * this.cols + j];
        return out;
    }
    /** Embed a 2×2 or 3×3 linear map into a homogeneous 4×4, column-major (for Three.js / WebGL). */
    toHomogeneous4() {
        const out = new Float64Array(16);
        out[15] = 1;
        for (let i = 0; i < 4; i++)
            if (i >= this.rows)
                out[i * 4 + i] = 1;
        for (let i = 0; i < Math.min(3, this.rows); i++)
            for (let j = 0; j < Math.min(3, this.cols); j++)
                out[j * 4 + i] = this.get(i, j);
        return out;
    }
    transpose() {
        const out = new Float64Array(this.rows * this.cols);
        for (let i = 0; i < this.rows; i++)
            for (let j = 0; j < this.cols; j++)
                out[j * this.rows + i] = this.data[i * this.cols + j];
        return new Matrix(this.cols, this.rows, out);
    }
    multiply(b) {
        const B = Matrix.from(b);
        if (this.cols !== B.rows)
            throw new Error("shape mismatch");
        const out = new Float64Array(this.rows * B.cols);
        for (let i = 0; i < this.rows; i++)
            for (let k = 0; k < this.cols; k++) {
                const a = this.data[i * this.cols + k];
                if (a === 0)
                    continue;
                for (let j = 0; j < B.cols; j++)
                    out[i * B.cols + j] += a * B.data[k * B.cols + j];
            }
        return new Matrix(this.rows, B.cols, out);
    }
    toString() {
        return this.toArray()
            .map((r) => r.map((x) => x.toPrecision(6)).join("  "))
            .join("\n");
    }
}
const f64 = (v) => (v instanceof Float64Array ? v : Float64Array.from(v));
const sq = (m, n) => {
    const M = Matrix.from(m);
    if (M.rows !== n || M.cols !== n)
        throw new Error(`expected a ${n}x${n} matrix, got ${M.rows}x${M.cols}`);
    return M.data;
};
const mat = (data, rows, cols) => new Matrix(rows, cols, f64(data));
/**
 * A real quadratic space ℝ^(p,q,r): the ambient vector space with its metric.
 * Five families share one API: Grassmann (no metric), Euclidean, Canonical (diagonal metric),
 * Sylvester (general symmetric metric) and Witt (null-pair basis).
 */
export class Space extends Handle {
    /** Metric-free exterior algebra of dimension n. */
    static grassmann(n) {
        return new Space(W.WSpace.grassmann(n));
    }
    /** Euclidean space ℝⁿ. */
    static euclidean(n) {
        return new Space(W.WSpace.euclidean(n));
    }
    /** Diagonal metric diag(eta) (entries +1, −1 or 0 typically). */
    static canonical(eta) {
        return new Space(W.WSpace.canonical(f64(eta)));
    }
    /** ℝ^(p,q,r) with the diagonal metric (+1 ×p, −1 ×q, 0 ×r). */
    static fromSignature(p, q, r = 0) {
        return new Space(W.WSpace.canonicalFromSignature(p, q, r));
    }
    /** Minkowski space ℝ^(n−1,1) (CGA layout: last two axes e₊, e₋). */
    static minkowski(n) {
        return new Space(W.WSpace.canonicalMinkowski(n));
    }
    /** General symmetric metric matrix (diagonalized internally). */
    static sylvester(metric) {
        const M = Matrix.from(metric);
        return new Space(W.WSpace.sylvesterFromMetric(M.data, M.rows));
    }
    static sylvesterFromSignature(p, q, r = 0) {
        return new Space(W.WSpace.sylvesterFromSignature(p, q, r));
    }
    /** Witt basis: null pairs for the hyperbolic part. */
    static witt(p, q) {
        return new Space(W.WSpace.witt(p, q));
    }
    static wittFromSignature(p, q, r = 0) {
        return new Space(W.WSpace.wittFromSignature(p, q, r));
    }
    get dimensions() {
        return this.raw.dimensions;
    }
    get family() {
        return this.raw.family;
    }
    /** [p, q, r] counts of positive, negative and null directions. */
    get signature() {
        const s = this.raw.signature();
        return [s[0], s[1], s[2]];
    }
    get metricMatrix() {
        return mat(this.raw.metricMatrix(), this.dimensions, this.dimensions);
    }
    get isDegenerate() {
        return this.raw.isDegenerate();
    }
    get isEuclidean() {
        return this.raw.isEuclidean();
    }
    innerProduct(u, v) {
        return this.raw.innerProduct(f64(u), f64(v));
    }
    normSquared(v) {
        return this.raw.normSquared(f64(v));
    }
    // ---- blades
    /** Blade spanned by the columns of `basis` (n×k) with a weight. Vectors may be passed via `subspaceFromVectors`. */
    subspace(basis, weight = 1, assumeOrthonormal = false) {
        const B = Matrix.from(basis);
        return new Subspace(this.raw.subspace(B.data, B.cols, weight, assumeOrthonormal));
    }
    subspaceFromVectors(vectors, weight = 1) {
        return this.subspace(Matrix.fromColumns(vectors, this.dimensions), weight);
    }
    /** Blade from coordinates, e.g. `{ "0,1": 2 }` for 2 e₁∧e₂ (0-based indices). */
    subspaceFromBladeTerms(terms) {
        const entries = Array.isArray(terms)
            ? terms
            : Object.entries(terms).map(([k, c]) => [k === "" ? [] : k.split(",").map(Number), c]);
        const flat = [];
        for (const [idx, c] of entries)
            flat.push(idx.length, ...idx, c);
        return new Subspace(this.raw.subspaceFromBladeTerms(Float64Array.from(flat)));
    }
    vector(v, weight = 1) {
        return new Subspace(this.raw.vector(f64(v), weight));
    }
    scalar(w = 1) {
        return new Subspace(this.raw.scalar(w));
    }
    pseudoscalar(w = 1) {
        return new Subspace(this.raw.pseudoscalar(w));
    }
    basisSubspace(indices, weight = 1) {
        return new Subspace(this.raw.basisSubspace(Uint32Array.from(indices), weight));
    }
    hyperplaneFromNormal(normal, weight = 1) {
        return new Subspace(this.raw.hyperplaneFromNormal(f64(normal), weight));
    }
    // ---- bivectors
    /** Bivector from its skew coefficient matrix C (B = Σ_{i<j} C_ij e_i∧e_j). */
    bivector(coefficients) {
        return new Bivector(this.raw.bivector(sq(coefficients, this.dimensions)));
    }
    bivectorFromIsometryGenerator(generator) {
        return new Bivector(this.raw.bivectorFromIsometryGenerator(sq(generator, this.dimensions)));
    }
    /** Logarithm of a rotor (an isometry in the identity component). */
    bivectorFromRotorMatrix(rotor) {
        return new Bivector(this.raw.bivectorFromRotorMatrix(sq(rotor, this.dimensions)));
    }
    bivectorFromBlade(blade) {
        return new Bivector(this.raw.bivectorFromBlade(blade.raw));
    }
    // ---- similitudes
    /** Versor s · n₁n₂…n_k from hyperplane normals (columns of an n×k matrix, applied left to right). */
    similitude(normals, scalingFactor = 1) {
        const N = Matrix.from(normals);
        return new Similitude(this.raw.similitude(N.data, N.cols, scalingFactor));
    }
    similitudeFromNormals(normals, scalingFactor = 1) {
        return this.similitude(Matrix.fromColumns(normals, this.dimensions), scalingFactor);
    }
    identity(scalingFactor = 1) {
        return new Similitude(this.raw.identitySimilitude(scalingFactor));
    }
    /**
     * Factor a metric isometry matrix into the smallest number of reflections. This is at most the dimension, except for a
     * translation along a null direction in the signature (1, 1, 1), which needs four.
     */
    similitudeFromIsometryMatrix(isometry, scalingFactor = 1) {
        return new Similitude(this.raw.similitudeFromIsometryMatrix(sq(isometry, this.dimensions), scalingFactor));
    }
    similitudeFromSimilarityMatrix(m) {
        return new Similitude(this.raw.similitudeFromSimilarityMatrix(sq(m, this.dimensions)));
    }
    /** Rotation by `angle` in the plane of a 2-blade. */
    rotation(plane, angle) {
        return new Similitude(this.raw.rotation(plane.raw, angle));
    }
    /** Reflection in a subspace (mirror). */
    reflection(mirror) {
        return new Similitude(this.raw.reflection(mirror.raw));
    }
    /** exp of a 2-blade as a similitude. */
    exponentialOfBlade(blade, scalingFactor = 1) {
        return new Similitude(this.raw.similitudeFromBlade(blade.raw, scalingFactor));
    }
    // ---- analysis
    /** Generalized eigenspaces of a linear map: one invariant subspace per eigenvalue cluster. */
    generalizedEigenspaces(linearMap) {
        const flat = this.raw.generalizedEigenspaces(sq(linearMap, this.dimensions));
        const out = [];
        for (let i = 0; i < flat.length; i += 3)
            out.push({ re: flat[i], im: flat[i + 1], subspace: new Subspace(flat[i + 2]) });
        return out;
    }
    /** Reciprocal frame of the columns of an n×k matrix: its columns r_i satisfy r_i · a_j = δ_ij. */
    reciprocalFrame(frame) {
        const F = Matrix.from(frame);
        return mat(this.raw.reciprocalFrame(F.data, F.cols), this.dimensions, F.cols);
    }
    /** Whether a linear map preserves the metric. */
    isIsometry(m) {
        return this.raw.isIsometry(sq(m, this.dimensions));
    }
    /** Whether a linear map multiplies the metric by a constant σ, and that constant (the squared scale). */
    similarityRatio(m) {
        const [yes, squaredScale] = this.raw.similarityRatio(sq(m, this.dimensions));
        return { isSimilarity: yes !== 0, squaredScale };
    }
    /** Metric rotation best aligning frame A to frame B (both n×k, columns = vectors). */
    optimalFrameRotation(a, b) {
        const A = Matrix.from(a);
        const B = Matrix.from(b);
        return mat(this.raw.optimalFrameRotation(A.data, B.data, A.cols), this.dimensions, this.dimensions);
    }
    randomBivector(seed, lo = -1, hi = 1) {
        return new Bivector(this.raw.randomBivector(BigInt(seed), lo, hi));
    }
    randomSubspace(grade, seed) {
        return new Subspace(this.raw.randomSubspace(grade, BigInt(seed)));
    }
    randomSimilitude(reflections, seed) {
        return new Similitude(this.raw.randomSimilitude(reflections, BigInt(seed)));
    }
}
// ------------------------------------------------------------------------------------------
/** A weighted blade: an oriented subspace with an orthonormal basis and a weight. */
export class Subspace extends Handle {
    get grade() {
        return this.raw.grade;
    }
    get weight() {
        return this.raw.weight;
    }
    get spaceDimensions() {
        return this.raw.spaceDimensions;
    }
    /** Orthonormal basis (n×k, columns). */
    get basis() {
        return mat(this.raw.basisMatrix(), this.spaceDimensions, this.grade);
    }
    /** Coordinates on the basis blades e_I: `[[indices], coefficient]` (0-based). */
    get bladeTerms() {
        const f = this.raw.bladeTerms();
        const out = [];
        for (let i = 0; i < f.length;) {
            const k = f[i];
            out.push([Array.from(f.slice(i + 1, i + 1 + k)), f[i + 1 + k]]);
            i += k + 2;
        }
        return out;
    }
    toString() {
        return this.raw.toGaText();
    }
    toLatex() {
        return this.raw.toGaLatex();
    }
    magnitude() {
        return this.raw.magnitude();
    }
    magnitudeSquared() {
        return this.raw.magnitudeSquared();
    }
    squared() {
        return this.raw.squared();
    }
    isNull() {
        return this.raw.isNull();
    }
    // unary
    dual(scale = 1) {
        return new Subspace(this.raw.dual(scale));
    }
    undual(scale = 1) {
        return new Subspace(this.raw.undual(scale));
    }
    complement(scale = 1) {
        return new Subspace(this.raw.complement(scale));
    }
    hodgeDual(scale = 1) {
        return new Subspace(this.raw.hodgeDual(scale));
    }
    reverse() {
        return new Subspace(this.raw.reverse());
    }
    gradeInvolution() {
        return new Subspace(this.raw.gradeInvolution());
    }
    cliffordConjugate() {
        return new Subspace(this.raw.cliffordConjugate());
    }
    inverse() {
        return new Subspace(this.raw.inverse());
    }
    negative() {
        return new Subspace(this.raw.negative());
    }
    times(s) {
        return new Subspace(this.raw.times(s));
    }
    withWeight(w) {
        return new Subspace(this.raw.withWeight(w));
    }
    normalized() {
        return new Subspace(this.raw.normalized());
    }
    mapUsing(linearMap) {
        return new Subspace(this.raw.mapUsing(sq(linearMap, this.spaceDimensions)));
    }
    // binary
    /** Outer (wedge) product A ∧ B. */
    op(b) {
        return new Subspace(this.raw.op(b.raw));
    }
    /** Left contraction A ⌋ B. */
    lcp(b) {
        return new Subspace(this.raw.lcp(b.raw));
    }
    /** Right contraction A ⌊ B. */
    rcp(b) {
        return new Subspace(this.raw.rcp(b.raw));
    }
    /** Fat-dot (symmetric) inner product. */
    fdp(b) {
        return new Subspace(this.raw.fdp(b.raw));
    }
    /** Scalar product A * B. */
    innerProduct(b) {
        return this.raw.innerProduct(b.raw);
    }
    join(b) {
        return new Subspace(this.raw.join(b.raw));
    }
    meet(b) {
        return new Subspace(this.raw.meet(b.raw));
    }
    add(b) {
        return new Subspace(this.raw.add(b.raw));
    }
    subtract(b) {
        return new Subspace(this.raw.subtract(b.raw));
    }
    factorOut(b) {
        return new Subspace(this.raw.factorOut(b.raw));
    }
    factorOutVector(v) {
        return new Subspace(this.raw.factorOutVector(f64(v)));
    }
    vectorLeftContraction(v) {
        return new Subspace(this.raw.vectorLeftContraction(f64(v)));
    }
    isSameSubspace(b) {
        return this.raw.isSameSubspace(b.raw);
    }
    containsVector(v) {
        return this.raw.containsVector(f64(v));
    }
    // projections
    projectVector(v) {
        return Float64Array.from(this.raw.projectVector(f64(v)));
    }
    rejectVector(v) {
        return Float64Array.from(this.raw.rejectVector(f64(v)));
    }
    reflectVector(v) {
        return Float64Array.from(this.raw.reflectVector(f64(v)));
    }
    /** Project N points packed as N×n row-major (e.g. a Three.js position buffer when n = 3). */
    projectVectors(points) {
        return this.raw.projectVectors(f64(points));
    }
    projectSubspace(b) {
        return new Subspace(this.raw.projectSubspace(b.raw));
    }
    rejectSubspace(b) {
        return new Subspace(this.raw.rejectSubspace(b.raw));
    }
    reflectSubspace(b) {
        return new Subspace(this.raw.reflectSubspace(b.raw));
    }
    projectionMatrix() {
        const n = this.spaceDimensions;
        return mat(this.raw.projectionMatrix(), n, n);
    }
    reflectionMatrix() {
        const n = this.spaceDimensions;
        return mat(this.raw.reflectionMatrix(), n, n);
    }
    /** Split v = a + b with a in this blade and b in `other` (direct sum). */
    decompose(v, other) {
        const r = this.raw.decompose(f64(v), other.raw);
        const n = this.spaceDimensions;
        return [Float64Array.from(r.slice(0, n)), Float64Array.from(r.slice(n))];
    }
    // angles
    principalAngles(b) {
        return Float64Array.from(this.raw.principalAngles(b.raw));
    }
    gapDistance(b) {
        return this.raw.gapDistance(b.raw);
    }
    geodesicDistance(b) {
        return this.raw.geodesicDistance(b.raw);
    }
    /** Geodesic interpolation on the Grassmannian (weights interpolated geometrically). */
    slerp(target, t) {
        return new Subspace(this.raw.slerp(target.raw, t));
    }
    /** Skew matrix u vᵀ − v uᵀ (times the weight) of a 2-blade. */
    bivectorMatrix() {
        const n = this.spaceDimensions;
        return mat(this.raw.bivectorMatrix(), n, n);
    }
}
// ------------------------------------------------------------------------------------------
/** A bivector (element of the Lie algebra of the metric's rotation group). */
export class Bivector extends Handle {
    get dimensions() {
        return this.raw.dimensions;
    }
    /** Skew coefficient matrix C. */
    get coefficients() {
        const n = this.dimensions;
        return mat(this.raw.coefficientsMatrix(), n, n);
    }
    /** Isometry generator L (the linear map v ↦ v ⌋ B), metric-skew. */
    get generator() {
        const n = this.dimensions;
        return mat(this.raw.generatorMatrix(), n, n);
    }
    normSquared() {
        return this.raw.normSquared();
    }
    magnitude() {
        return this.raw.magnitude();
    }
    innerProduct(b) {
        return this.raw.innerProduct(b.raw);
    }
    add(b) {
        return new Bivector(this.raw.add(b.raw));
    }
    subtract(b) {
        return new Bivector(this.raw.subtract(b.raw));
    }
    times(s) {
        return new Bivector(this.raw.times(s));
    }
    normalized() {
        return new Bivector(this.raw.normalized());
    }
    /** Lie bracket [A, B]. */
    commutator(b) {
        return new Bivector(this.raw.commutator(b.raw));
    }
    /** Baker–Campbell–Hausdorff combination (to 4th order). */
    bch(b) {
        return new Bivector(this.raw.bchCombinator(b.raw));
    }
    slerp(b, t) {
        return new Bivector(this.raw.slerp(b.raw, t));
    }
    /** exp(B) as a similitude (product of reflections). */
    exp() {
        return new Similitude(this.raw.exp());
    }
    /** exp(B) as an n×n rotor matrix. */
    expMatrix() {
        const n = this.dimensions;
        return mat(this.raw.expMatrix(), n, n);
    }
    cayleyRotor() {
        const n = this.dimensions;
        return mat(this.raw.cayleyRotor(), n, n);
    }
    /** exp(t·L)·v without forming the rotor. */
    applyExponential(t, v) {
        return Float64Array.from(this.raw.applyExponential(t, f64(v)));
    }
    /** exp(t·B) applied to N points packed N×n row-major (one WebAssembly call). */
    applyExponentialBatch(t, points) {
        return this.raw.applyExponentialBatch(t, f64(points));
    }
    projectVector(v) {
        return Float64Array.from(this.raw.projectVector(f64(v)));
    }
    isSimpleBlade() {
        return this.raw.isSimpleBlade();
    }
    pfaffian() {
        return this.raw.pfaffian();
    }
    /** Mutually commuting 2-blades whose sum is this bivector (invariant planes). */
    decomposeToBlades() {
        return this.raw.decomposeToBlades().map((s) => new Subspace(s));
    }
    mapUsing(linearMap) {
        return new Bivector(this.raw.mapUsing(sq(linearMap, this.dimensions)));
    }
}
// ------------------------------------------------------------------------------------------
/** A similitude s · n₁n₂…n_k: successive hyperplane reflections followed by uniform scaling. */
export class Similitude extends Handle {
    get count() {
        return this.raw.count;
    }
    get scalingFactor() {
        return this.raw.scalingFactor;
    }
    get spaceDimensions() {
        return this.raw.spaceDimensions;
    }
    /** Reflection normals (n×k, columns). */
    get normals() {
        return mat(this.raw.normals(), this.spaceDimensions, this.count);
    }
    isometryMatrix() {
        const n = this.spaceDimensions;
        return mat(this.raw.isometryMatrix(), n, n);
    }
    similarityMatrix() {
        const n = this.spaceDimensions;
        return mat(this.raw.similarityMatrix(), n, n);
    }
    mapVector(v) {
        return Float64Array.from(this.raw.mapVector(f64(v)));
    }
    /** Map N points packed N×n row-major by successive reflections (one WebAssembly call). */
    mapVectors(points) {
        return this.raw.mapVectors(f64(points));
    }
    /** Same as `mapVectors` through the precomputed similarity matrix (fastest for large N). */
    mapVectorsViaMatrix(points) {
        return this.raw.mapVectorsViaMatrix(f64(points));
    }
    mapSubspace(s) {
        return new Subspace(this.raw.mapSubspace(s.raw));
    }
    mapBivector(b) {
        return new Bivector(this.raw.mapBivector(b.raw));
    }
    /** this ∘ other (apply `this` first, then `other`; same as NuGApy's compose). */
    compose(other) {
        return new Similitude(this.raw.compose(other.raw));
    }
    inverse() {
        return new Similitude(this.raw.inverse());
    }
    withScalingFactor(s) {
        return new Similitude(this.raw.withScalingFactor(s));
    }
    logarithm() {
        return new Bivector(this.raw.logarithmBivector());
    }
    logarithmMatrix() {
        const n = this.spaceDimensions;
        return mat(this.raw.logarithmMatrix(), n, n);
    }
    isRotation() {
        return this.raw.isRotation();
    }
    isInIdentityComponent() {
        return this.raw.isInIdentityComponent();
    }
    hasBivectorLogarithm() {
        return this.raw.hasBivectorLogarithm();
    }
    primaryRotationAngle() {
        return this.raw.primaryRotationAngle();
    }
}
/** Euclidean reading of a CGA blade: kind, centre, squared radius and weighted attitude. */
export class CgaComponents extends Handle {
    get kind() {
        return this.raw.kind;
    }
    get center() {
        return Float64Array.from(this.raw.center);
    }
    /** Negative for imaginary rounds. */
    get squaredRadius() {
        return this.raw.squaredRadius;
    }
    get signedRadius() {
        return this.raw.signedRadius;
    }
    get weight() {
        return this.raw.weight;
    }
    /** Euclidean blade spanning the carrier (e.g. the plane of a circle). */
    attitude(normalize = false) {
        return new Subspace(this.raw.vgaAttitude(normalize));
    }
    normal(normalize = false) {
        return new Subspace(this.raw.vgaNormal(normalize));
    }
    /** `count` points on the round/flat, packed count×n (ready for a Three.js BufferGeometry). */
    supportingPoints(count, radius) {
        return this.raw.supportingPoints(count, radius);
    }
    /** The two points of a point pair, as [a, b]. */
    pointPairEndpoints() {
        const f = this.raw.pointPairEndpoints();
        const n = f.length / 2;
        return [Float64Array.from(f.slice(0, n)), Float64Array.from(f.slice(n))];
    }
    toString() {
        return this.raw.toString();
    }
}
/**
 * Conformal geometric algebra of R^n inside a Minkowski space of dimension n + 2.
 * Points, spheres, planes, circles and lines are blades (`Subspace`s); conformal maps
 * (translations, rotations, scalings, inversions) are `Similitude`s.
 * OPNS = blade spanned by the object's points; IPNS = its dual.
 */
export class Cga extends Handle {
    /** Basis (e_1..e_n, e_+, e_-). */
    static canonical(n) {
        return new Cga(W.WCga.canonical(n));
    }
    /** Null basis (e_o, -e_∞, e_1..e_n). */
    static witt(n) {
        return new Cga(W.WCga.witt(n));
    }
    get layout() {
        return this.raw.layout;
    }
    get euclideanDimensions() {
        return this.raw.euclideanDimensions;
    }
    euclideanSpace() {
        return new Space(this.raw.euclideanSpace());
    }
    minkowskiSpace() {
        return new Space(this.raw.minkowskiSpace());
    }
    /** Euclidean blade spanned by the given vectors, e.g. `cga.attitude([1,0,0],[0,1,0])` for the xy-plane. */
    attitude(...vectors) {
        const E = this.euclideanSpace();
        const s = E.subspace(Matrix.fromColumns(vectors, this.euclideanDimensions));
        E.dispose();
        return s;
    }
    point(p, weight = 1) {
        return new Subspace(this.raw.point(f64(p), weight));
    }
    eo(weight = 1) {
        return new Subspace(this.raw.eo(weight));
    }
    ei(weight = 1) {
        return new Subspace(this.raw.ei(weight));
    }
    /** Dual sphere c + e_o + ½(|c|² − r²) e_∞ (negative `squaredRadius` = imaginary sphere). */
    ipnsHyperSphere(center, squaredRadius, weight = 1) {
        return new Subspace(this.raw.ipnsHyperSphere(f64(center), squaredRadius, weight));
    }
    /** Dual plane n + d e_∞. */
    ipnsHyperPlane(normal, distance, weight = 1) {
        return new Subspace(this.raw.ipnsHyperPlane(f64(normal), distance, weight));
    }
    opnsDirection(attitude, weight = 1) {
        return new Subspace(this.raw.opnsDirection(attitude.raw, weight));
    }
    ipnsDirection(attitude, weight = 1) {
        return new Subspace(this.raw.ipnsDirection(attitude.raw, weight));
    }
    opnsFlat(center, attitude, weight = 1) {
        return new Subspace(this.raw.opnsFlat(f64(center), attitude.raw, weight));
    }
    ipnsFlat(center, attitude, weight = 1) {
        return new Subspace(this.raw.ipnsFlat(f64(center), attitude.raw, weight));
    }
    opnsTangent(center, attitude, weight = 1) {
        return new Subspace(this.raw.opnsTangent(f64(center), attitude.raw, weight));
    }
    ipnsTangent(center, attitude, weight = 1) {
        return new Subspace(this.raw.ipnsTangent(f64(center), attitude.raw, weight));
    }
    /** Round (point pair, circle, sphere, …) with the given centre, attitude and squared radius. */
    opnsRound(center, attitude, squaredRadius, weight = 1) {
        return new Subspace(this.raw.opnsRound(f64(center), attitude.raw, squaredRadius, weight));
    }
    ipnsRound(center, attitude, squaredRadius, weight = 1) {
        return new Subspace(this.raw.ipnsRound(f64(center), attitude.raw, squaredRadius, weight));
    }
    bladeKind(b) {
        return this.raw.bladeKind(b.raw);
    }
    decodeOpns(b) {
        return new CgaComponents(this.raw.decodeOpns(b.raw));
    }
    decodeIpns(b) {
        return new CgaComponents(this.raw.decodeIpns(b.raw));
    }
    normalize(b) {
        return new Subspace(this.raw.normalizeBlade(b.raw));
    }
    opnsRoundDistanceToPoint(b, p) {
        return this.raw.opnsRoundDistanceToPoint(b.raw, f64(p));
    }
    opnsFlatDistanceToPoint(b, p) {
        return this.raw.opnsFlatDistanceToPoint(b.raw, f64(p));
    }
    ipnsContainsPoint(b, p) {
        return this.raw.ipnsContainsPoint(b.raw, f64(p));
    }
    translation(t) {
        return new Similitude(this.raw.translation(f64(t)));
    }
    transversion(t) {
        return new Similitude(this.raw.transversion(f64(t)));
    }
    /** Uniform scaling by `s` about `center` (origin when omitted). */
    scaling(s, center) {
        return new Similitude(this.raw.scaling(center ? f64(center) : new Float64Array(0), s));
    }
    sphericalInversion(center, squaredRadius) {
        return new Similitude(this.raw.sphericalInversion(f64(center), squaredRadius));
    }
    hyperPlaneReflection(normal, originDistance) {
        return new Similitude(this.raw.hyperPlaneReflection(f64(normal), originDistance));
    }
    pointReflection(p) {
        return new Similitude(this.raw.pointReflection(f64(p)));
    }
    rotationAroundAxis3d(point, axis, angle) {
        return new Similitude(this.raw.rotationAroundAxis3d(f64(point), f64(axis), angle));
    }
    screwMotion3d(point, axis, angle, distance) {
        return new Similitude(this.raw.screwMotion3d(f64(point), f64(axis), angle, distance));
    }
    /** Loxodromic (spiral) transformation between two points with the given factor. */
    loxodromic(a, b, factor) {
        return new Similitude(this.raw.loxodromic(f64(a), f64(b), factor));
    }
    /**
     * Apply a conformal map to N Euclidean points (packed N×n) in one call: embed, map,
     * dehomogenise. Points sent to infinity come back as NaN.
     */
    mapPoints(versor, points) {
        return this.raw.mapPoints(versor.raw, f64(points));
    }
}
/** Projective geometric algebra of R^n (degenerate metric, dimension n + 1). */
export class Pga extends Handle {
    static create(n) {
        return new Pga(W.WPga.create(n));
    }
    galileanSpace() {
        return new Space(this.raw.galileanSpace());
    }
    point(p, weight = 1) {
        return new Subspace(this.raw.point(f64(p), weight));
    }
    hyperPlane(normal, distance, weight = 1) {
        return new Subspace(this.raw.hyperPlane(f64(normal), distance, weight));
    }
    line(p, direction, weight = 1) {
        return new Subspace(this.raw.line(f64(p), f64(direction), weight));
    }
    translation(t) {
        return new Similitude(this.raw.translation(f64(t)));
    }
    hyperPlaneReflection(normal, distance) {
        return new Similitude(this.raw.hyperPlaneReflection(f64(normal), distance));
    }
    pointReflection(p) {
        return new Similitude(this.raw.pointReflection(f64(p)));
    }
    rotationAroundAxis3d(point, axis, angle) {
        return new Similitude(this.raw.rotationAroundAxis3d(f64(point), f64(axis), angle));
    }
    reflection(flat) {
        return new Similitude(this.raw.reflection(flat.raw));
    }
}
/** Affine subspace (origin + span) fitted to points by PCA. */
export class AffineSubspace extends Handle {
    /** Fit a `k`-dimensional affine subspace to N points of R^n (packed N×n). */
    static fromPoints(n, points, k) {
        return new AffineSubspace(W.WAffine.fromPoints(n, f64(points), k));
    }
    get origin() {
        return Float64Array.from(this.raw.origin());
    }
    linearSubspace() {
        return new Subspace(this.raw.linearSubspace());
    }
    project(p) {
        return Float64Array.from(this.raw.project(f64(p)));
    }
    distanceToPoint(p) {
        return this.raw.distanceToPoint(f64(p));
    }
}
const packTerms = (terms) => {
    const entries = Array.isArray(terms) ? terms : Object.entries(terms).map(([k, c]) => [k === "" ? [] : k.split(",").map(Number), c]);
    return Float64Array.from(entries.flatMap(([idx, c]) => [idx.length, ...idx, c]));
};
const unpackTerms = (f) => {
    const out = [];
    for (let i = 0; i < f.length; i += f[i] + 2)
        out.push([Array.from(f.subarray(i + 1, i + 1 + f[i])), f[i + 1 + f[i]]]);
    return out;
};
const packVectors = (vectors) => {
    if (vectors.some((v) => v.length !== vectors[0].length))
        throw new Error("The vectors must have equal lengths.");
    const M = Matrix.from(vectors.map((v) => Array.from(v)));
    return [M.data, M.cols];
};
/**
 * A geometric algebra whose elements are full multivectors. The metric is a fixed quadratic form, or
 * open-dimensional: a multivector then may use any basis vector up to e₁₂₈. Only nonzero terms are stored.
 */
export class GeometricAlgebra extends Handle {
    /** Open-dimensional algebra: the first `q` basis vectors square to −1, the next `r` to 0, all others to +1. */
    static open(q = 0, r = 0) {
        return new GeometricAlgebra(W.WAlgebra.open(q, r));
    }
    /** Cl(p, q, r): p basis vectors square to +1, then q to −1, then r to 0. */
    static fromSignature(p, q = 0, r = 0) {
        return new GeometricAlgebra(W.WAlgebra.fromSignature(p, q, r));
    }
    /** The algebra of any symmetric metric matrix. */
    static fromMetric(metric) {
        const M = Matrix.from(metric);
        return new GeometricAlgebra(W.WAlgebra.fromMetric(M.data, M.rows));
    }
    /** The algebra with the metric of a {@link Space}. */
    static fromSpace(space) {
        return new GeometricAlgebra(W.WAlgebra.fromSpace(space.raw));
    }
    /** Number of basis vectors; `undefined` for an open-dimensional algebra. */
    get dimension() {
        return this.raw.dimension();
    }
    /** True when the basis vectors are mutually orthogonal. */
    get isOrthogonal() {
        return this.raw.isOrthogonal();
    }
    /** Multivector of dense coefficients, blade e_I at index bitmask(I). */
    multivector(coefficients) {
        return new Multivector(this.raw.multivector(f64(coefficients)));
    }
    /** Multivector of its nonzero terms, e.g. `{ "": 1, "0,2": -3 }` for 1 − 3 e₁∧e₃. */
    fromTerms(terms) {
        return new Multivector(this.raw.fromTerms(packTerms(terms)));
    }
    scalar(value) {
        return new Multivector(this.raw.scalar(value));
    }
    vector(coordinates) {
        return new Multivector(this.raw.vector(f64(coordinates)));
    }
    /** `value` e_{i₁} ∧ … ∧ e_{i_k}; a permutation of the indices changes the sign. */
    blade(indices, value = 1) {
        return new Multivector(this.raw.bladeTerm(Uint32Array.from(indices), value));
    }
    /** Bivector Σ_{i<j} B_ij e_i ∧ e_j of a skew matrix. */
    bivector(matrix) {
        const M = Matrix.from(matrix);
        return new Multivector(this.raw.bivector(M.data, M.rows));
    }
    /** Unit pseudoscalar of the first `n` basis vectors (all of them when omitted). */
    pseudoscalar(n) {
        return new Multivector(this.raw.pseudoscalar(n));
    }
    /** v₁ ∧ v₂ ∧ … of vectors of equal length. */
    outerProduct(...vectors) {
        return new Multivector(this.raw.outerProductOfVectors(...packVectors(vectors)));
    }
    /** v₁ v₂ … of vectors of equal length: a versor when no factor is null. */
    geometricProduct(...vectors) {
        return new Multivector(this.raw.geometricProductOfVectors(...packVectors(vectors)));
    }
    randomMultivector(seed, n) {
        return new Multivector(this.raw.randomMultivector(BigInt(seed), n));
    }
    randomBlade(grade, seed, n) {
        return new Multivector(this.raw.randomBlade(BigInt(seed), grade, n));
    }
}
/** Full multivector: a sum of terms of any grade. Create one with {@link GeometricAlgebra} or from the library's other objects. */
export class Multivector extends Handle {
    static fromCoefficients(signature, coefficients) {
        const [p, q, r = 0] = signature;
        return new Multivector(W.WMultivector.fromCoefficients(p, q, r, f64(coefficients)));
    }
    static vector(signature, coordinates) {
        const [p, q, r = 0] = signature;
        return new Multivector(W.WMultivector.vector(p, q, r, f64(coordinates)));
    }
    /** The weighted blade of a subspace. */
    static fromSubspace(s) {
        return new Multivector(W.WMultivector.fromSubspace(s.raw));
    }
    static fromBivector(b) {
        return new Multivector(W.WMultivector.fromBivector(b.raw));
    }
    /** The product of the normals of a similitude; the scaling factor is not included. */
    static fromSimilitude(s) {
        return new Multivector(W.WMultivector.fromSimilitude(s.raw));
    }
    algebra() {
        return new GeometricAlgebra(this.raw.algebra());
    }
    /** All 2ⁿ coefficients, blade e_I at index bitmask(I). Fails for an open-dimensional algebra; use {@link toArray}. */
    get coefficients() {
        return this.raw.coefficients();
    }
    /** The 2ⁿ coefficients on the first `n` basis vectors. */
    toArray(n) {
        return this.raw.toArray(n);
    }
    /** The stored terms. */
    get terms() {
        return unpackTerms(this.raw.terms());
    }
    get scalarPart() {
        return this.raw.scalarPart();
    }
    /** Coordinates of the grade-1 part. */
    vectorPart(n) {
        return this.raw.vectorPart(n);
    }
    /** Skew matrix B of a bivector Σ_{i<j} B_ij e_i ∧ e_j. */
    toSkewMatrix(n) {
        const data = this.raw.toSkewMatrix(n);
        const size = Math.round(Math.sqrt(data.length));
        return mat(data, size, size);
    }
    /** Grades with a coefficient larger than `tolerance`. */
    grades(tolerance = 0) {
        return Array.from(this.raw.grades(tolerance));
    }
    grade(k) {
        return new Multivector(this.raw.grade(k));
    }
    evenPart() {
        return new Multivector(this.raw.evenPart());
    }
    oddPart() {
        return new Multivector(this.raw.oddPart());
    }
    add(o) {
        return new Multivector(this.raw.add(o.raw));
    }
    subtract(o) {
        return new Multivector(this.raw.subtract(o.raw));
    }
    times(s) {
        return new Multivector(this.raw.times(s));
    }
    /** Geometric product. */
    gp(o) {
        return new Multivector(this.raw.gp(o.raw));
    }
    /** Outer (wedge) product. */
    op(o) {
        return new Multivector(this.raw.op(o.raw));
    }
    /** Left contraction. */
    lc(o) {
        return new Multivector(this.raw.lc(o.raw));
    }
    /** Right contraction. */
    rc(o) {
        return new Multivector(this.raw.rc(o.raw));
    }
    /** Any product by name; `euclidean` replaces the metric by the Euclidean one. */
    product(name, o, euclidean = false) {
        return new Multivector(this.raw.product(name, o.raw, euclidean));
    }
    /** ½(ab − ba). */
    commutator(o) {
        return new Multivector(this.raw.commutator(o.raw));
    }
    /** ½(ab + ba). */
    antiCommutator(o) {
        return new Multivector(this.raw.antiCommutator(o.raw));
    }
    scalarProduct(o) {
        return this.raw.scalarProduct(o.raw);
    }
    reverse() {
        return new Multivector(this.raw.reverse());
    }
    gradeInvolution() {
        return new Multivector(this.raw.gradeInvolution());
    }
    cliffordConjugate() {
        return new Multivector(this.raw.cliffordConjugate());
    }
    /** Inverse for the geometric product. */
    inverse() {
        return new Multivector(this.raw.inverse());
    }
    /** Scalar part of a ã; negative for some elements of an indefinite metric. */
    normSquared() {
        return this.raw.normSquared();
    }
    /** Euclidean norm of the coefficients. */
    euclideanNorm() {
        return this.raw.enorm();
    }
    normalized() {
        return new Multivector(this.raw.normalized());
    }
    /** Contraction into the inverse pseudoscalar of the first `n` basis vectors. */
    dual(n) {
        return new Multivector(this.raw.dual(n));
    }
    /** Inverse of {@link dual}. */
    undual(n) {
        return new Multivector(this.raw.undual(n));
    }
    exp() {
        return new Multivector(this.raw.exp());
    }
    dropSmallTerms(tolerance = 1e-12) {
        return new Multivector(this.raw.dropSmallTerms(tolerance));
    }
    isClose(o, rtol = 1e-9, atol = 1e-12) {
        return this.raw.isClose(o.raw, rtol, atol);
    }
    isBlade(tolerance = 1e-10) {
        return this.raw.isBlade(tolerance);
    }
    isVersor(tolerance = 1e-10) {
        return this.raw.isVersor(tolerance);
    }
    /** Orthonormal pairs (u, v) with this Euclidean bivector equal to Σ weight · u ∧ v. */
    invariantPlanes() {
        const f = this.raw.invariantPlanes();
        const n = this.toSkewMatrix().rows;
        const out = [];
        for (let i = 0; i < f.length; i += 2 * n + 1)
            out.push({ weight: f[i], u: f.slice(i + 1, i + 1 + n), v: f.slice(i + 1 + n, i + 1 + 2 * n) });
        return out;
    }
    /** Orthogonal projection of `x` on this blade. */
    project(x) {
        return new Multivector(W.algebraProject(this.raw, x.raw));
    }
    /** Reflection v x v⁻¹ of `x` in the line of this vector v. For the hyperplane normal to v use `Versor.from(v).apply(x)`. */
    reflect(x) {
        return new Multivector(W.algebraReflect(this.raw, x.raw));
    }
    toSubspace(space) {
        return new Subspace(this.raw.toSubspace(space.raw));
    }
    toBivector(space) {
        return new Bivector(this.raw.toBivector(space.raw));
    }
    toSimilitude(space, scalingFactor = 1) {
        return new Similitude(this.raw.toSimilitude(space.raw, scalingFactor));
    }
    toString() {
        return this.raw.toString();
    }
    toLatex() {
        return this.raw.toLatex();
    }
}
/** A product of non-null vectors, acting as an orthogonal map on the whole algebra. */
export class Versor extends Handle {
    static from(multivector) {
        return new Versor(W.WVersor.create(multivector.raw));
    }
    /** A unit even versor. */
    static rotor(multivector) {
        return new Versor(W.WVersor.rotor(multivector.raw));
    }
    /** The versor of a matrix that preserves the metric. */
    static fromMatrix(algebra, matrix) {
        const M = Matrix.from(matrix);
        return new Versor(W.WVersor.fromMatrix(algebra.raw, M.data, M.rows));
    }
    /** The rotor exp(B/2): the isometry generated by B, the same map as `bivector.exp()` of a {@link Bivector}. */
    static fromBivector(bivector) {
        return new Versor(W.WVersor.fromBivector(bivector.raw));
    }
    /** Rotation by `angle` in the plane of a 2-blade; for the plane v ∧ u it turns u towards v. */
    static fromAngle(angle, plane) {
        return new Versor(W.WVersor.fromAngle(angle, plane.raw));
    }
    /** The shortest rotation that takes the direction of one vector to the other. */
    static between(source, target) {
        return new Versor(W.WVersor.betweenVectors(source.raw, target.raw));
    }
    multivector() {
        return new Multivector(this.raw.multivector());
    }
    get kind() {
        return this.raw.kind();
    }
    inverse() {
        return new Versor(this.raw.inverse());
    }
    apply(x) {
        return new Multivector(this.raw.apply(x.raw));
    }
    mapVector(v) {
        return this.raw.mapVector(f64(v));
    }
    toMatrix(n) {
        const data = this.raw.toMatrix(n);
        const size = Math.round(Math.sqrt(data.length));
        return mat(data, size, size);
    }
    /** Angle and unit plane of a rotor. */
    angleAndPlane() {
        return { angle: this.raw.rotationAngle(), plane: new Multivector(this.raw.rotationPlane()) };
    }
}
/** A linear map of vectors extended to all multivectors: f(a ∧ b) = f(a) ∧ f(b). */
export class Outermorphism extends Handle {
    static fromMatrix(algebra, matrix) {
        const M = Matrix.from(matrix);
        return new Outermorphism(W.WOutermorphism.create(algebra.raw, M.data, M.rows));
    }
    apply(x) {
        return new Multivector(this.raw.apply(x.raw));
    }
    transpose() {
        return new Outermorphism(this.raw.transpose());
    }
    determinant(n) {
        return this.raw.determinant(n);
    }
    /** Matrix of the map on the grade-`k` blades (all k×k minors). */
    compoundMatrix(k, n) {
        const data = this.raw.compoundMatrix(k, n);
        const size = Math.round(Math.sqrt(data.length));
        return mat(data, size, size);
    }
}
/** Independent vectors, in order. */
export class VectorFrame extends Handle {
    constructor() {
        super(...arguments);
        this.rows = 0;
    }
    static wrap(handle, rows) {
        const f = new VectorFrame(handle);
        f.rows = rows;
        return f;
    }
    /** The frame of the columns of an n×k matrix. */
    static fromMatrix(algebra, matrix) {
        const M = Matrix.from(matrix);
        return VectorFrame.wrap(W.WVectorFrame.fromMatrix(algebra.raw, M.data, M.rows, M.cols), M.rows);
    }
    get length() {
        return this.raw.count();
    }
    toMatrix() {
        return mat(this.raw.toMatrix(this.rows), this.rows, this.length);
    }
    gramMatrix() {
        return mat(this.raw.gramMatrix(), this.length, this.length);
    }
    /** Outer product of the vectors. */
    blade() {
        return new Multivector(this.raw.blade());
    }
    reciprocal() {
        return VectorFrame.wrap(this.raw.reciprocal(), this.rows);
    }
    /** Unit vectors of the Gram–Schmidt process. */
    gramSchmidt() {
        return VectorFrame.wrap(this.raw.gramSchmidt(), this.rows);
    }
    /** Curvatures of a curve whose first derivatives are the vectors of this frame. */
    curvatures() {
        return this.raw.curvatures();
    }
    /** The Darboux bivector of that curve. */
    darbouxBivector() {
        return new Multivector(this.raw.darbouxBivector());
    }
    /** The blades that the Darboux bivector is the sum of. */
    darbouxBlades() {
        return W.algebraDarbouxBlades(this.raw).map((h) => new Multivector(h));
    }
}
/**
 * Conformal space of ℝⁿ in full multivectors, with the basis order (e₋, e₊, e₁, …, e_n). {@link Cga} offers the same
 * objects as subspaces, with more operations, and orders the basis as (e₁, …, e_n, e₊, e₋).
 */
export class ConformalSpace extends Handle {
    static create(n) {
        return new ConformalSpace(W.WConformalSpace.create(n));
    }
    point(position) {
        return new Multivector(this.raw.point(f64(position)));
    }
    /** IPNS vector of a sphere. */
    sphere(center, squaredRadius) {
        return new Multivector(this.raw.sphere(f64(center), squaredRadius));
    }
    /** IPNS vector of a hyperplane. */
    hyperplane(normal, distance) {
        return new Multivector(this.raw.hyperplane(f64(normal), distance));
    }
    /** OPNS blade of the round (point pair, circle, sphere, …) through the points. */
    roundThrough(...points) {
        return new Multivector(this.raw.roundThrough(...packVectors(points)));
    }
    /** OPNS blade of the flat (line, plane, …) through the points. */
    flatThrough(...points) {
        return new Multivector(this.raw.flatThrough(...packVectors(points)));
    }
    toOpns(ipns) {
        return new Multivector(this.raw.toOpns(ipns.raw));
    }
    toIpns(opns) {
        return new Multivector(this.raw.toIpns(opns.raw));
    }
    /** Centre of an IPNS sphere, or the position of a point. */
    center(sphere) {
        return this.raw.center(sphere.raw);
    }
    squaredRadius(sphere) {
        return this.raw.squaredRadius(sphere.raw);
    }
    normal(hyperplane) {
        return this.raw.normal(hyperplane.raw);
    }
    distanceFromOrigin(hyperplane) {
        return this.raw.distanceFromOrigin(hyperplane.raw);
    }
    squaredDistance(a, b) {
        return this.raw.squaredDistance(a.raw, b.raw);
    }
}
/** The basis and the names in which multivectors of ℝⁿ or of its conformal space are printed. */
export class BasisSpecs extends Handle {
    static vga(n) {
        return new BasisSpecs(W.WBasisSpecs.vga(n));
    }
    /**
     * Conformal space of `n` ≥ 4 dimensions (n − 2 Euclidean ones), shown in the null basis (e_o, …, e_∞), or in
     * (…, e₊, e₋) when `orthogonal`. For multivectors in the basis order of `Cga.canonical`, not of {@link ConformalSpace}.
     */
    static cga(n, orthogonal = false) {
        return new BasisSpecs(W.WBasisSpecs.cga(n, orthogonal));
    }
    /** Coefficients in the display basis; those up to `tolerance` times the largest are left out. */
    displayTerms(x, tolerance = 1e-12) {
        return unpackTerms(this.raw.displayTerms(x.raw, tolerance));
    }
    toText(x, tolerance = 1e-12) {
        return this.raw.toText(x.raw, tolerance);
    }
    toLatex(x, tolerance = 1e-12) {
        return this.raw.toLatex(x.raw, tolerance);
    }
}
// ==========================================================================================
// Quaternions, dual quaternions and elementary maps (Rust module `nuga::linalg`, NuGApy `nuga.linalg`)
// ==========================================================================================
/**
 * Quaternion w + x i + y j + z k, a plain value without WebAssembly memory.
 *
 * A rotation by θ about the unit axis n is cos(θ/2) − sin(θ/2) n, as in NuGA.NET's `LinFloat64Quaternion`. Other
 * software (Three.js for example) uses + sin(θ/2) n: convert with {@link conjugate}.
 */
export class Quaternion {
    constructor(w, x, y, z) {
        this.w = w;
        this.x = x;
        this.y = y;
        this.z = z;
    }
    static fromArray(v) {
        return new Quaternion(v[0], v[1], v[2], v[3]);
    }
    static identity() {
        return new Quaternion(1, 0, 0, 0);
    }
    static fromAxisAngle(axis, angle) {
        return Quaternion.fromArray(W.quaternionFromAxisAngle(f64(axis), angle));
    }
    static fromMatrix(rotation) {
        return Quaternion.fromArray(W.quaternionFromMatrix(sq(rotation, 3)));
    }
    /** Roll about z first, then pitch about x, then yaw about y. */
    static fromYawPitchRoll(yaw, pitch, roll) {
        return Quaternion.fromArray(W.quaternionFromYawPitchRoll(yaw, pitch, roll));
    }
    /** The shortest rotation from the direction of `source` to that of `target`. */
    static between(source, target) {
        return Quaternion.fromArray(W.quaternionBetween(f64(source), f64(target)));
    }
    toArray() {
        return Float64Array.of(this.w, this.x, this.y, this.z);
    }
    conjugate() {
        return new Quaternion(this.w, -this.x, -this.y, -this.z);
    }
    /** The quaternion product `this · o`. For rotations this applies `this` first; see {@link then}. */
    multiply(o) {
        return Quaternion.fromArray(W.quaternionMultiply(this.toArray(), o.toArray()));
    }
    /** This rotation followed by `next`. */
    then(next) {
        return this.multiply(next);
    }
    inverse() {
        return Quaternion.fromArray(W.quaternionInverse(this.toArray()));
    }
    normalized() {
        return Quaternion.fromArray(W.quaternionNormalized(this.toArray()));
    }
    /** Rotate one 3-vector, or N packed 3-vectors. */
    rotate(points) {
        return W.quaternionRotate(this.toArray(), f64(points));
    }
    toMatrix() {
        return mat(W.quaternionToMatrix(this.toArray()), 3, 3);
    }
    angleAndAxis() {
        const f = W.quaternionAngleAxis(this.toArray());
        return { angle: f[0], axis: f.slice(1) };
    }
    slerp(o, t) {
        return Quaternion.fromArray(W.quaternionSlerp(this.toArray(), o.toArray(), t));
    }
}
/**
 * Dual quaternion `real + ε dual`, a plain value: a rigid motion of space, or a point, a line or a plane.
 */
export class DualQuaternion {
    constructor(real, dual) {
        this.real = real;
        this.dual = dual;
    }
    /** From eight numbers, real part first. */
    static fromArray(v) {
        return new DualQuaternion(new Quaternion(v[0], v[1], v[2], v[3]), new Quaternion(v[4], v[5], v[6], v[7]));
    }
    static point(position) {
        return DualQuaternion.fromArray(W.dualQuaternionPoint(f64(position)));
    }
    static lineThrough(p, q) {
        return DualQuaternion.fromArray(W.dualQuaternionLineThrough(f64(p), f64(q)));
    }
    /** The plane {x : n · x + d = 0}. */
    static plane(normal, d) {
        return DualQuaternion.fromArray(W.dualQuaternionPlane(f64(normal), d));
    }
    /** Rotate, then translate. */
    static motion(translation, rotation = Quaternion.identity()) {
        return DualQuaternion.fromArray(W.dualQuaternionMotion(f64(translation), rotation.toArray()));
    }
    /** From a 4×4 rigid motion matrix. */
    static fromMatrix(m) {
        return DualQuaternion.fromArray(W.dualQuaternionFromMatrix(sq(m, 4)));
    }
    /** Rotation about an axis through `point`, with a shift of `pitch · angle` along it. */
    static screw(axis, angle, pitch, point) {
        return DualQuaternion.fromArray(W.dualQuaternionScrew(f64(axis), angle, pitch, f64(point)));
    }
    /** Weighted blend of motions, as used for skinning. */
    static blend(motions, weights) {
        return DualQuaternion.fromArray(W.dualQuaternionBlend(Float64Array.from(motions.flatMap((m) => Array.from(m.toArray()))), f64(weights)));
    }
    toArray() {
        return Float64Array.of(...this.real.toArray(), ...this.dual.toArray());
    }
    multiply(o) {
        return DualQuaternion.fromArray(W.dualQuaternionMultiply(this.toArray(), o.toArray()));
    }
    inverse() {
        return DualQuaternion.fromArray(W.dualQuaternionInverse(this.toArray()));
    }
    normalized() {
        return DualQuaternion.fromArray(W.dualQuaternionNormalized(this.toArray()));
    }
    log() {
        return DualQuaternion.fromArray(W.dualQuaternionLog(this.toArray()));
    }
    exp() {
        return DualQuaternion.fromArray(W.dualQuaternionExp(this.toArray()));
    }
    /** The fraction `t` of a motion along its screw axis. */
    power(t) {
        return DualQuaternion.fromArray(W.dualQuaternionPower(this.toArray(), t));
    }
    /** Screw interpolation between two motions. */
    sclerp(o, t) {
        return DualQuaternion.fromArray(W.dualQuaternionSclerp(this.toArray(), o.toArray(), t));
    }
    rotation() {
        return Quaternion.fromArray(W.dualQuaternionRotation(this.toArray()));
    }
    translation() {
        return W.dualQuaternionTranslation(this.toArray());
    }
    /** The 4×4 matrix of a rigid motion. */
    toMatrix() {
        return mat(W.dualQuaternionToMatrix(this.toArray()), 4, 4);
    }
    /** Move one position, or N packed positions. */
    transformPositions(points) {
        return W.dualQuaternionTransformPositions(this.toArray(), f64(points));
    }
    transformLine(line) {
        return DualQuaternion.fromArray(W.dualQuaternionTransformLine(this.toArray(), line.toArray()));
    }
    transformPlane(plane) {
        return DualQuaternion.fromArray(W.dualQuaternionTransformPlane(this.toArray(), plane.toArray()));
    }
    screwParameters() {
        const f = W.dualQuaternionScrewParameters(this.toArray());
        return { axis: f.slice(0, 3), angle: f[3], pitch: f[4], point: f.slice(5, 8), distance: f[8] };
    }
    /** Position of a point. */
    position() {
        return W.dualQuaternionPosition(this.toArray());
    }
    /** The line in which this plane meets another one. */
    meetPlane(o) {
        return DualQuaternion.fromArray(W.dualQuaternionMeetPlanes(this.toArray(), o.toArray()));
    }
    /** The point in which this line meets a plane. */
    meetLineWithPlane(plane) {
        return DualQuaternion.fromArray(W.dualQuaternionMeetLinePlane(this.toArray(), plane.toArray()));
    }
    /** The plane that contains this line and a point. */
    joinLineWithPoint(point) {
        return DualQuaternion.fromArray(W.dualQuaternionJoinLinePoint(this.toArray(), point.toArray()));
    }
    /** Distance between flats; `kind` says what this object and `o` are. */
    distanceTo(o, kind) {
        return W.dualQuaternionDistance(kind, this.toArray(), o.toArray());
    }
}
/** An ordered product of plane rotations and scalings along a direction (−1 is a reflection); the first is applied first. */
export class MapSequence extends Handle {
    /** Factor a rotation matrix into rotations in mutually orthogonal planes. */
    static rotations(matrix, tolerance) {
        return MapSequence.factor("rotations", matrix, tolerance);
    }
    /** Factor an orthogonal matrix into plane rotations and at most one reflection. */
    static orthogonal(matrix, tolerance) {
        return MapSequence.factor("orthogonal", matrix, tolerance);
    }
    /** Factor an orthogonal matrix into reflections. */
    static reflections(matrix, tolerance) {
        return MapSequence.factor("reflections", matrix, tolerance);
    }
    /** Factor a matrix into directional scalings. */
    static scalings(matrix) {
        return MapSequence.factor("scalings", matrix);
    }
    static factor(kind, matrix, tolerance) {
        const M = Matrix.from(matrix);
        return new MapSequence(W.WMapSequence.factor(kind, M.data, M.rows, tolerance));
    }
    get dimension() {
        return this.raw.dimension();
    }
    get length() {
        return this.raw.count();
    }
    maps() {
        const n = this.dimension;
        return Array.from({ length: this.length }, (_, i) => {
            const f = this.raw.item(i);
            return f[0] === 0
                ? { type: "rotation", angle: f[1], u: f.slice(2, 2 + n), v: f.slice(2 + n) }
                : { type: "scaling", factor: f[1], direction: f.slice(2) };
        });
    }
    toMatrix() {
        return mat(this.raw.toMatrix(), this.dimension, this.dimension);
    }
    inverse() {
        return new MapSequence(this.raw.inverse());
    }
    /** The same map with every rotation written as two reflections. */
    toReflections() {
        return new MapSequence(this.raw.toReflections());
    }
    /** The same orthogonal map with the fewest planes: at most n/2 rotations and one reflection. */
    reduced() {
        return new MapSequence(this.raw.reduced());
    }
}
/** The frame a fraction `t` of the way between two orthonormal frames (n×k), along the shortest rotation. */
export function interpolateOrthonormalFrames(a, b, t) {
    const A = Matrix.from(a);
    return mat(W.interpolateOrthonormalFrames(A.data, Matrix.from(b).data, A.rows, A.cols, t), A.rows, A.cols);
}
// ------------------------------------------------------------------------------------------
// Basis converters
/** Witt (null) basis ↔ orthonormal metric basis for signature (p, q). */
export class WittConverter extends Handle {
    static create(p, q) {
        return new WittConverter(W.WWittConverter.create(p, q));
    }
    wittToMetricVector(v) {
        return Float64Array.from(this.raw.wittToMetricVector(f64(v)));
    }
    metricToWittVector(v) {
        return Float64Array.from(this.raw.metricToWittVector(f64(v)));
    }
}
// ==========================================================================================
// Vector-valued signals (Rust module `nuga::signals`, NuGApy `nuga.signals`)
// ==========================================================================================
/** Status codes of {@link PolarDecomposition.status}. */
export const POLAR_REGULAR = 0;
export const POLAR_ZERO = 1;
export const POLAR_ALIGNED = 2;
export const POLAR_ANTIPODAL = 3;
const policyArgs = (a) => a === undefined || a === "skip" ? ["skip", undefined] : a === "raise" ? ["raise", undefined] : ["fallback", f64(a)];
/**
 * Polar data of a batch of vectors x_k ∈ Rⁿ: |x|, θ = ∠(e, x̂) ∈ [0, π] and the unit plane vector b ⊥ e, so
 * that the polar rotation M = I + (c−1)(eeᵀ+bbᵀ) + s(beᵀ−ebᵀ) is the smallest rotation taking e to x̂. The
 * polar similitude v ↦ |x| M v is Dalal's scale-rotation |x| X^{−1/2} v X^{1/2}, X = e x̂.
 */
export class PolarDecomposition extends Handle {
    get count() {
        return this.raw.count;
    }
    get dimensions() {
        return this.raw.dimensions;
    }
    get reference() {
        return this.raw.reference;
    }
    magnitudes() {
        return this.raw.magnitudes();
    }
    cosines() {
        return this.raw.cosines();
    }
    sines() {
        return this.raw.sines();
    }
    angles() {
        return this.raw.angles();
    }
    /** Plane vectors b, count×n row-major (zero rows where undefined). */
    planeVectors() {
        return this.raw.planeVectors();
    }
    /** {@link POLAR_REGULAR}, {@link POLAR_ZERO}, {@link POLAR_ALIGNED} or {@link POLAR_ANTIPODAL} per sample. */
    status() {
        return this.raw.status();
    }
    /** count×n×n row-major rotation matrices M_k (zero for samples that do not contribute). */
    rotationMatrices(antipodal) {
        return this.raw.rotationMatrices(...policyArgs(antipodal));
    }
    /** count×n×n similarity matrices |x_k| M_k. */
    similarityMatrices(antipodal) {
        return this.raw.similarityMatrices(...policyArgs(antipodal));
    }
    /** Reflection normals [m_k, e] (count×2×n; NuGA column order, e applied first), m = cos(θ/2)e + sin(θ/2)b. */
    reflectionNormals(antipodal) {
        return this.raw.reflectionNormals(...policyArgs(antipodal));
    }
    /** 1 where the sample contributes, 0 where it does not. */
    activeMask(antipodal) {
        return this.raw.activeMask(...policyArgs(antipodal));
    }
    /** |x_k| R_{x_k}(v_k) for every sample; `v` is count×n packed, or one n-vector used for all samples. */
    scaleRotate(v, antipodal) {
        return this.raw.scaleRotate(f64(v), ...policyArgs(antipodal));
    }
    /** The polar similitudes as {@link Similitude} objects of a Euclidean space (`null` where undefined). */
    similitudes(space, antipodal) {
        const arr = this.raw.similitudes(space.raw, ...policyArgs(antipodal));
        return arr.map((h) => (h ? new Similitude(h) : null));
    }
}
const takeComplex = (w) => {
    const out = { re: w.re(), im: w.im(), rows: w.rows, cols: w.cols, omegas: w.omegas() };
    w.free();
    return out;
};
/**
 * Batched kernels for vector-valued signals over Rⁿ (Euclidean metric). A signal is T vectors packed as one
 * T×n row-major array; impulse responses are sampled from t = 0; every convolution and transform sum is
 * multiplied by the sample spacing dt. Transforms use X(ω) = Σ_k z(t_k) e^{−iω t_k} dt, t_k = t0 + k·dt, with
 * the planar component z = x·u + i x·w of a plane (u, w) (planes packed P×2×n; w = 0 marks a line).
 */
export const Signals = {
    polarDecomposition(x, n, opts = {}) {
        return new PolarDecomposition(W.signalsPolarDecomposition(f64(x), n, opts.reference ?? 0, opts.antipodalTolerance, opts.zeroTolerance));
    },
    /** One call: |x_k| R_{x_k}(v_k) for all k (`v` is T×n, or one n-vector). */
    scaleRotateBatch(x, v, n, opts = {}) {
        return W.signalsScaleRotateBatch(f64(x), f64(v), n, opts.reference ?? 0, ...policyArgs(opts.antipodal), opts.antipodalTolerance, opts.zeroTolerance);
    },
    /** One similitude per sample from k reflection normals each (T×k×n; the last normal is applied first). */
    mapByReflectionsBatch(normals, k, scaling, v, n) {
        return W.signalsMapByReflectionsBatch(f64(normals), k, typeof scaling === "number" ? Float64Array.of(scaling) : f64(scaling), f64(v), n);
    },
    /** y_k = dt Σ_j S_j h_{k−j} for any matrix sequence S (T×n×n) — polar, TOP-wise or user-chosen similitudes. */
    matrixSequenceConvolve(s, h, n, dt = 1, method = "auto") {
        return W.signalsMatrixSequenceConvolve(f64(s), f64(h), n, dt, method);
    },
    /**
     * Dalal's VV convolution (4.29f), y_k = dt Σ_j |x_j| R_{x_j}(h_{k−j}), on the grid of x. `"direct"` costs
     * O(T·L·n); `"fft"` evaluates n² scalar convolutions by FFT, O(n²(T+L)log(T+L)); `"auto"` chooses.
     */
    vvConvolve(x, h, n, dt = 1, opts = {}) {
        const w = W.signalsVvConvolve(f64(x), f64(h), n, dt, opts.reference ?? 0, opts.method ?? "auto", ...policyArgs(opts.antipodal), opts.antipodalTolerance, opts.zeroTolerance);
        const out = { y: w.y(), zeroCount: w.zeroCount, antipodalCount: w.antipodalCount, method: w.method };
        w.free();
        return out;
    },
    /** The VV convolution at selected output indices only. */
    vvConvolveAt(x, h, n, dt, indices, opts = {}) {
        return W.signalsVvConvolveAt(f64(x), f64(h), n, dt, Uint32Array.from(indices), opts.reference ?? 0, ...policyArgs(opts.antipodal));
    },
    /** Dalal's canonical TOPs e_{2k−1}e_{2k}, packed ⌈n/2⌉×2×n (odd n: the last entry is the line (e_n, 0)). */
    canonicalPlanes(n) {
        return W.signalsCanonicalPlanes(n);
    },
    /** Invariant planes (P×2×n) and rates of a bivector, from its decomposition into commuting blades. */
    invariantPlanes(b) {
        const w = W.signalsInvariantPlanes(b.raw);
        const out = { planes: w.planes(), rates: w.rates() };
        w.free();
        return out;
    },
    planarComponents(x, n, planes) {
        return takeComplex(W.signalsPlanarComponents(f64(x), n, planes === undefined ? undefined : f64(planes)));
    },
    /** Planar spectra (D25 (5.19)) at arbitrary frequencies; canonical TOPs unless `planes` is given. */
    planarSpectra(x, n, dt, t0, omegas, planes) {
        return takeComplex(W.signalsPlanarSpectra(f64(x), n, dt, t0, f64(omegas), planes === undefined ? undefined : f64(planes)));
    },
    /** Planar spectra on the DFT grid ω_q = 2πq/(T·dt) (FFT order), by FFT. */
    planarSpectraDft(x, n, dt, t0 = 0, planes) {
        return takeComplex(W.signalsPlanarSpectraDft(f64(x), n, dt, t0, planes === undefined ? undefined : f64(planes)));
    },
    /** Inverse of {@link Signals.planarSpectraDft} (exact when the planes span Rⁿ). */
    planarInverseDft(re, im, samples, dt, t0, n, planes) {
        return W.signalsPlanarInverseDft(f64(re), f64(im), samples, dt, t0, planes === undefined ? undefined : f64(planes), n);
    },
    /** Dalal's sandwich transform (5.1) in the plane j = u ∧ w (`plane` = [u, w], 2n values): W×n vectors. */
    sandwichFourierTransform(x, n, dt, t0, plane, omegas) {
        return W.signalsSandwichFourierTransform(f64(x), n, dt, t0, f64(plane), f64(omegas));
    },
};
const plainComplex = (w) => {
    const { re, im, rows, cols } = takeComplex(w);
    return { re, im, rows, cols };
};
/**
 * A compact group of real orthogonal matrices. Its average projects any operator on the operators that commute with
 * the group, and {@link rho} measures how far an operator is from that class.
 */
export class SymmetryGroup extends Handle {
    static named(name, n) {
        return new SymmetryGroup(W.WSymmetryGroup.named(name, n));
    }
    /** The finite group generated by orthogonal matrices. */
    static finite(name, generators) {
        const items = generators.map(Matrix.from);
        return new SymmetryGroup(W.WSymmetryGroup.finite(name, Float64Array.from(items.flatMap((m) => Array.from(m.data))), items[0]?.rows ?? 0));
    }
    /** This channel symmetry on signals of `period` samples, together with the time shifts when `timeShifts` is true. */
    onSignals(period, timeShifts = true) {
        return new SymmetryGroup(this.raw.onSignals(period, timeShifts));
    }
    get name() {
        return this.raw.name();
    }
    /** Size of the matrices that the group acts on. */
    get dimension() {
        return this.raw.dimension();
    }
    /** Orthogonal projection of an operator on the commuting operators. */
    average(a) {
        return mat(this.raw.average(Matrix.from(a).data), this.dimension, this.dimension);
    }
    /** Relative distance ‖A − average(A)‖ / ‖A‖ from the commuting operators: 0 inside the class, at most 1. */
    rho(a) {
        return this.raw.rho(Matrix.from(a).data);
    }
    /** Orthonormal basis of the commuting operators. */
    commutantBasis() {
        const d = this.dimension;
        const f = this.raw.commutantBasis();
        return Array.from({ length: f.length / (d * d) }, (_, i) => mat(f.slice(i * d * d, (i + 1) * d * d), d, d));
    }
    commutantDimension() {
        return this.raw.commutantDimension();
    }
    /** Schur type of an irreducible representation. */
    irreducibleType() {
        return this.raw.irreducibleType();
    }
    /** Lower bound of the smallest eigenvalue of ½(A + Aᵀ) from the group average of A. */
    certifyPassivity(a) {
        const [margin, residual, frobeniusResidual, lowerBound] = this.raw.certifyPassivity(Matrix.from(a).data);
        return { margin, residual, frobeniusResidual, lowerBound, certified: lowerBound > 0 };
    }
}
/** A real periodic signal of several channels as a sum of circles and lines. */
export class HarmonicSpectrum extends Handle {
    constructor() {
        super(...arguments);
        this.shape = [0, 0];
    }
    /**
     * @param x T×n samples (rows = time)
     * @param plane `"symmetry"` uses the fixed planes of the channel sequences, `"signal"` the plane of each harmonic
     */
    static analyze(x, plane = "symmetry") {
        const X = Matrix.from(x);
        const s = new HarmonicSpectrum(W.WHarmonicSpectrum.analyze(X.data, X.rows, X.cols, plane === "signal"));
        s.shape = [X.rows, X.cols];
        return s;
    }
    components() {
        return Array.from({ length: this.raw.count() }, (_, i) => {
            const [harmonic, piece, size, sense] = this.raw.component(i);
            return { harmonic, piece: piece < 0 ? null : piece, size, kind: sense === 0 ? "line" : "circle", sense: sense, phasor: plainComplex(this.raw.phasor(i)) };
        });
    }
    /** The signal (T×n) from its components. */
    reconstruct() {
        return mat(this.raw.reconstruct(), ...this.shape);
    }
    /** Equal to the sum of squares of the signal. */
    energy() {
        return this.raw.energy();
    }
}
/** The linear time-periodic operator w = A∗z + e^{j2ω₀t} B∗conj(z), such as different gains on the d and q axes. */
export class RotatingFrameOperator extends Handle {
    static fromDqGains(period, baseBin, dGain, qGain) {
        return new RotatingFrameOperator(W.WRotatingFrameOperator.fromDqGains(period, baseBin, dGain, qGain));
    }
    /** From the multipliers A(ν) and B(ν) in the rotating frame. */
    static fromMultipliers(baseBin, a, b) {
        return new RotatingFrameOperator(W.WRotatingFrameOperator.fromMultipliers(baseBin, f64(a.re), f64(a.im), f64(b.re), f64(b.im)));
    }
    /** Apply to T×columns complex samples. */
    apply(z, columns = 1) {
        return plainComplex(this.raw.apply(f64(z.re), f64(z.im), columns));
    }
    /** Conjugate-linear share |B|/√(|A|² + |B|²) of the mirror pair through a bin. */
    pairRho(bin) {
        return this.raw.pairRho(bin);
    }
    /** The bin 2ω₀ − m that bin m is coupled to. */
    mirrorBin(bin) {
        return this.raw.mirrorBin(bin);
    }
    /** Smallest eigenvalue of the Hermitian part; the operator is passive when it is not negative. */
    passivityMargin() {
        return this.raw.passivityMargin();
    }
}
/** Transforms and operators of multichannel signals. A real signal is a T×n matrix (rows = time, columns = channels). */
export const Symmetry = {
    /** Symmetrical components q = Sₙᴴ u of n phase phasors. */
    sequenceAnalysis(u) {
        return plainComplex(W.symmetrySequenceAnalysis(f64(u.re), f64(u.im)));
    },
    /** Inverse of {@link Symmetry.sequenceAnalysis}. */
    sequenceSynthesis(q) {
        return plainComplex(W.symmetrySequenceSynthesis(f64(q.re), f64(q.im)));
    },
    /** Sequence × harmonic spectrum (n×T) of a real signal. */
    jointDft(x) {
        const X = Matrix.from(x);
        return plainComplex(W.symmetryJointDft(X.data, X.rows, X.cols));
    },
    /** Inverse of {@link Symmetry.jointDft}. */
    inverseJointDft(s) {
        return mat(W.symmetryInverseJointDft(s.re, s.im, s.rows, s.cols), s.cols, s.rows);
    },
    /** Periodic Hilbert transform of every channel. */
    hilbert(x) {
        const X = Matrix.from(x);
        return mat(W.symmetryHilbert(X.data, X.rows, X.cols), X.rows, X.cols);
    },
    /** x + jHx of every channel. */
    analyticSignal(x) {
        const X = Matrix.from(x);
        return plainComplex(W.symmetryAnalyticSignal(X.data, X.rows, X.cols));
    },
    /** Fractional power Fᵗ of the n-point unitary DFT matrix. */
    fractionalDft(n, t, alternativeBranch = false) {
        return plainComplex(W.symmetryFractionalDft(n, t, alternativeBranch));
    },
    /** Short-time DFT of every channel; row = frame · window length + bin. */
    stft(x, window, hop, circular = true) {
        const X = Matrix.from(x);
        return plainComplex(W.symmetryStft(X.data, X.rows, X.cols, f64(window), hop, circular));
    },
    /** Circular components and ellipse of a complex amplitude, in the plane (p, q) or in its own plane. */
    polarization(z, plane) {
        const w = W.WPolarization.create(f64(z.re), f64(z.im), plane && f64(plane[0]), plane && f64(plane[1]));
        const [plusRadius, minusRadius] = w.radii();
        const out = {
            semiMajor: w.semiMajor(), semiMinor: w.semiMinor(), energy: w.energy(), isLinear: w.isLinear(), outOfPlaneResidual: w.outOfPlaneResidual(),
            plusRadius, minusRadius, plus: plainComplex(w.phasor(true)), minus: plainComplex(w.phasor(false)),
        };
        w.free();
        return out;
    },
    /** Convolution whose kernel is turned by the direction of each input sample, or its linear or nonlinear part. */
    steeredConvolution(kernel, x, part = "all") {
        const X = Matrix.from(x);
        return mat(W.symmetrySteeredConvolution(Matrix.from(kernel).data, X.data, X.rows, X.cols, part), X.rows, X.cols);
    },
    /** ρ of a 2n×2n phasor operator for every group of the cyclic symmetry ladder. */
    classify(a) {
        const A = Matrix.from(a);
        const f = W.symmetryClassify(A.data, A.rows / 2);
        return W.symmetryRungNames(A.rows / 2).map((name, i) => ({ name, classDimension: f[2 * i], rho: f[2 * i + 1] }));
    },
};
