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

export type VectorLike = ArrayLike<number>;
export type MatrixLike = Matrix | number[][] | { rows: number; cols: number; data: ArrayLike<number> };

let ready: Promise<void> | null = null;

/**
 * Load the WebAssembly module. Call once before using the API.
 * In a browser the `.wasm` file is fetched next to this module; in Node pass its bytes:
 * `await initNuga(await fs.readFile(require.resolve("@nuga/core/wasm/nuga_wasm_bg.wasm")))`.
 */
export function initNuga(source?: BufferSource | URL | string | Response | WebAssembly.Module): Promise<void> {
  if (!ready) {
    ready = init(source === undefined ? undefined : { module_or_path: source as never }).then(() => undefined);
  }
  return ready;
}

/** Version of the Rust crate compiled into the WebAssembly module. */
export function version(): string {
  return W.version();
}

/** Numerical-accuracy warnings raised since the last call (NuGApy's `NumericalAccuracyWarning`). */
export function takeWarnings(): string[] {
  return W.takeWarnings() as string[];
}

/**
 * Replay a fixture file produced from the Python library (`tools/gen_fixtures.py`) and
 * return the comparison summary. This is how the website proves equivalence in the browser.
 */
export function checkEquivalence(fixtureJson: string, rtol = 1e-8): EquivalenceSummary {
  return JSON.parse(W.checkEquivalence(fixtureJson, rtol));
}

export interface EquivalenceSummary {
  cases: number;
  passed: number;
  median_rel_error: number;
  max_rel_error: number;
  by_op: Record<string, { cases: number; passed: number; max_rel_error: number }>;
  failures: { id: string; detail: string }[];
}

// ------------------------------------------------------------------------------------------
// Memory management
const registry =
  typeof FinalizationRegistry !== "undefined"
    ? new FinalizationRegistry<{ free(): void }>((h) => {
        try {
          h.free();
        } catch {
          /* already freed */
        }
      })
    : null;

abstract class Handle<T extends { free(): void }> {
  /** @internal */
  protected h: T | null;
  /** @internal */
  constructor(handle: T) {
    this.h = handle;
    registry?.register(this, handle, this);
  }
  /** @internal */
  get raw(): T {
    if (!this.h) throw new Error("This object has been disposed.");
    return this.h;
  }
  /** Release the WebAssembly memory now instead of waiting for garbage collection. */
  dispose(): void {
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
  constructor(public readonly rows: number, public readonly cols: number, public readonly data: Float64Array) {
    if (data.length !== rows * cols) throw new Error(`Matrix data has ${data.length} entries, expected ${rows * cols}`);
  }
  static from(m: MatrixLike): Matrix {
    if (m instanceof Matrix) return m;
    if (Array.isArray(m)) {
      const rows = m.length;
      const cols = rows ? m[0].length : 0;
      const data = new Float64Array(rows * cols);
      for (let i = 0; i < rows; i++) for (let j = 0; j < cols; j++) data[i * cols + j] = m[i][j];
      return new Matrix(rows, cols, data);
    }
    return new Matrix(m.rows, m.cols, Float64Array.from(m.data));
  }
  /** Matrix whose columns are the given vectors. */
  static fromColumns(cols: VectorLike[], n?: number): Matrix {
    const rows = n ?? (cols.length ? cols[0].length : 0);
    const data = new Float64Array(rows * cols.length);
    cols.forEach((c, j) => {
      for (let i = 0; i < rows; i++) data[i * cols.length + j] = c[i];
    });
    return new Matrix(rows, cols.length, data);
  }
  static identity(n: number): Matrix {
    const d = new Float64Array(n * n);
    for (let i = 0; i < n; i++) d[i * n + i] = 1;
    return new Matrix(n, n, d);
  }
  get(i: number, j: number): number {
    return this.data[i * this.cols + j];
  }
  column(j: number): Float64Array {
    const out = new Float64Array(this.rows);
    for (let i = 0; i < this.rows; i++) out[i] = this.data[i * this.cols + j];
    return out;
  }
  columns(): Float64Array[] {
    return Array.from({ length: this.cols }, (_, j) => this.column(j));
  }
  toArray(): number[][] {
    return Array.from({ length: this.rows }, (_, i) => Array.from(this.data.subarray(i * this.cols, (i + 1) * this.cols)));
  }
  /** Column-major copy (the layout of Three.js `Matrix4.fromArray`, WebGL and glMatrix). */
  toColumnMajor(): Float64Array {
    const out = new Float64Array(this.rows * this.cols);
    for (let i = 0; i < this.rows; i++) for (let j = 0; j < this.cols; j++) out[j * this.rows + i] = this.data[i * this.cols + j];
    return out;
  }
  /** Embed a 2×2 or 3×3 linear map into a homogeneous 4×4, column-major (for Three.js / WebGL). */
  toHomogeneous4(): Float64Array {
    const out = new Float64Array(16);
    out[15] = 1;
    for (let i = 0; i < 4; i++) if (i >= this.rows) out[i * 4 + i] = 1;
    for (let i = 0; i < Math.min(3, this.rows); i++) for (let j = 0; j < Math.min(3, this.cols); j++) out[j * 4 + i] = this.get(i, j);
    return out;
  }
  transpose(): Matrix {
    const out = new Float64Array(this.rows * this.cols);
    for (let i = 0; i < this.rows; i++) for (let j = 0; j < this.cols; j++) out[j * this.rows + i] = this.data[i * this.cols + j];
    return new Matrix(this.cols, this.rows, out);
  }
  multiply(b: MatrixLike): Matrix {
    const B = Matrix.from(b);
    if (this.cols !== B.rows) throw new Error("shape mismatch");
    const out = new Float64Array(this.rows * B.cols);
    for (let i = 0; i < this.rows; i++)
      for (let k = 0; k < this.cols; k++) {
        const a = this.data[i * this.cols + k];
        if (a === 0) continue;
        for (let j = 0; j < B.cols; j++) out[i * B.cols + j] += a * B.data[k * B.cols + j];
      }
    return new Matrix(this.rows, B.cols, out);
  }
  toString(): string {
    return this.toArray()
      .map((r) => r.map((x) => x.toPrecision(6)).join("  "))
      .join("\n");
  }
}

const f64 = (v: VectorLike): Float64Array => (v instanceof Float64Array ? v : Float64Array.from(v));
const sq = (m: MatrixLike, n: number): Float64Array => {
  const M = Matrix.from(m);
  if (M.rows !== n || M.cols !== n) throw new Error(`expected a ${n}x${n} matrix, got ${M.rows}x${M.cols}`);
  return M.data;
};
const mat = (data: ArrayLike<number>, rows: number, cols: number) => new Matrix(rows, cols, f64(data));

// ------------------------------------------------------------------------------------------
export type SpaceFamily = "grassmann" | "euclidean" | "canonical" | "sylvester" | "witt";

/**
 * A real quadratic space ℝ^(p,q,r): the ambient vector space with its metric.
 * Five families share one API: Grassmann (no metric), Euclidean, Canonical (diagonal metric),
 * Sylvester (general symmetric metric) and Witt (null-pair basis).
 */
export class Space extends Handle<W.WSpace> {
  /** Metric-free exterior algebra of dimension n. */
  static grassmann(n: number): Space {
    return new Space(W.WSpace.grassmann(n));
  }
  /** Euclidean space ℝⁿ. */
  static euclidean(n: number): Space {
    return new Space(W.WSpace.euclidean(n));
  }
  /** Diagonal metric diag(eta) (entries +1, −1 or 0 typically). */
  static canonical(eta: VectorLike): Space {
    return new Space(W.WSpace.canonical(f64(eta)));
  }
  /** ℝ^(p,q,r) with the diagonal metric (+1 ×p, −1 ×q, 0 ×r). */
  static fromSignature(p: number, q: number, r = 0): Space {
    return new Space(W.WSpace.canonicalFromSignature(p, q, r));
  }
  /** Minkowski space ℝ^(n−1,1) (CGA layout: last two axes e₊, e₋). */
  static minkowski(n: number): Space {
    return new Space(W.WSpace.canonicalMinkowski(n));
  }
  /** General symmetric metric matrix (diagonalized internally). */
  static sylvester(metric: MatrixLike): Space {
    const M = Matrix.from(metric);
    return new Space(W.WSpace.sylvesterFromMetric(M.data, M.rows));
  }
  static sylvesterFromSignature(p: number, q: number, r = 0): Space {
    return new Space(W.WSpace.sylvesterFromSignature(p, q, r));
  }
  /** Witt basis: null pairs for the hyperbolic part. */
  static witt(p: number, q: number): Space {
    return new Space(W.WSpace.witt(p, q));
  }
  static wittFromSignature(p: number, q: number, r = 0): Space {
    return new Space(W.WSpace.wittFromSignature(p, q, r));
  }

  get dimensions(): number {
    return this.raw.dimensions;
  }
  get family(): SpaceFamily {
    return this.raw.family as SpaceFamily;
  }
  /** [p, q, r] counts of positive, negative and null directions. */
  get signature(): [number, number, number] {
    const s = this.raw.signature();
    return [s[0], s[1], s[2]];
  }
  get metricMatrix(): Matrix {
    return mat(this.raw.metricMatrix(), this.dimensions, this.dimensions);
  }
  get isDegenerate(): boolean {
    return this.raw.isDegenerate();
  }
  get isEuclidean(): boolean {
    return this.raw.isEuclidean();
  }
  innerProduct(u: VectorLike, v: VectorLike): number {
    return this.raw.innerProduct(f64(u), f64(v));
  }
  normSquared(v: VectorLike): number {
    return this.raw.normSquared(f64(v));
  }

  // ---- blades
  /** Blade spanned by the columns of `basis` (n×k) with a weight. Vectors may be passed via `subspaceFromVectors`. */
  subspace(basis: MatrixLike, weight = 1, assumeOrthonormal = false): Subspace {
    const B = Matrix.from(basis);
    return new Subspace(this.raw.subspace(B.data, B.cols, weight, assumeOrthonormal));
  }
  subspaceFromVectors(vectors: VectorLike[], weight = 1): Subspace {
    return this.subspace(Matrix.fromColumns(vectors, this.dimensions), weight);
  }
  /** Blade from coordinates, e.g. `{ "0,1": 2 }` for 2 e₁∧e₂ (0-based indices). */
  subspaceFromBladeTerms(terms: Record<string, number> | [number[], number][]): Subspace {
    const entries: [number[], number][] = Array.isArray(terms)
      ? terms
      : Object.entries(terms).map(([k, c]) => [k === "" ? [] : k.split(",").map(Number), c]);
    const flat: number[] = [];
    for (const [idx, c] of entries) flat.push(idx.length, ...idx, c);
    return new Subspace(this.raw.subspaceFromBladeTerms(Float64Array.from(flat)));
  }
  vector(v: VectorLike, weight = 1): Subspace {
    return new Subspace(this.raw.vector(f64(v), weight));
  }
  scalar(w = 1): Subspace {
    return new Subspace(this.raw.scalar(w));
  }
  pseudoscalar(w = 1): Subspace {
    return new Subspace(this.raw.pseudoscalar(w));
  }
  basisSubspace(indices: number[], weight = 1): Subspace {
    return new Subspace(this.raw.basisSubspace(Uint32Array.from(indices) as never, weight));
  }
  hyperplaneFromNormal(normal: VectorLike, weight = 1): Subspace {
    return new Subspace(this.raw.hyperplaneFromNormal(f64(normal), weight));
  }

  // ---- bivectors
  /** Bivector from its skew coefficient matrix C (B = Σ_{i<j} C_ij e_i∧e_j). */
  bivector(coefficients: MatrixLike): Bivector {
    return new Bivector(this.raw.bivector(sq(coefficients, this.dimensions)));
  }
  bivectorFromIsometryGenerator(generator: MatrixLike): Bivector {
    return new Bivector(this.raw.bivectorFromIsometryGenerator(sq(generator, this.dimensions)));
  }
  /** Logarithm of a rotor (an isometry in the identity component). */
  bivectorFromRotorMatrix(rotor: MatrixLike): Bivector {
    return new Bivector(this.raw.bivectorFromRotorMatrix(sq(rotor, this.dimensions)));
  }
  bivectorFromBlade(blade: Subspace): Bivector {
    return new Bivector(this.raw.bivectorFromBlade(blade.raw));
  }

  // ---- similitudes
  /** Versor s · n₁n₂…n_k from hyperplane normals (columns of an n×k matrix, applied left to right). */
  similitude(normals: MatrixLike, scalingFactor = 1): Similitude {
    const N = Matrix.from(normals);
    return new Similitude(this.raw.similitude(N.data, N.cols, scalingFactor));
  }
  similitudeFromNormals(normals: VectorLike[], scalingFactor = 1): Similitude {
    return this.similitude(Matrix.fromColumns(normals, this.dimensions), scalingFactor);
  }
  identity(scalingFactor = 1): Similitude {
    return new Similitude(this.raw.identitySimilitude(scalingFactor));
  }
  /**
   * Factor a metric isometry matrix into the smallest number of reflections. This is at most the dimension, except for a
   * translation along a null direction in the signature (1, 1, 1), which needs four.
   */
  similitudeFromIsometryMatrix(isometry: MatrixLike, scalingFactor = 1): Similitude {
    return new Similitude(this.raw.similitudeFromIsometryMatrix(sq(isometry, this.dimensions), scalingFactor));
  }
  similitudeFromSimilarityMatrix(m: MatrixLike): Similitude {
    return new Similitude(this.raw.similitudeFromSimilarityMatrix(sq(m, this.dimensions)));
  }
  /** Rotation by `angle` in the plane of a 2-blade. */
  rotation(plane: Subspace, angle: number): Similitude {
    return new Similitude(this.raw.rotation(plane.raw, angle));
  }
  /** Reflection in a subspace (mirror). */
  reflection(mirror: Subspace): Similitude {
    return new Similitude(this.raw.reflection(mirror.raw));
  }
  /** exp of a 2-blade as a similitude. */
  exponentialOfBlade(blade: Subspace, scalingFactor = 1): Similitude {
    return new Similitude(this.raw.similitudeFromBlade(blade.raw, scalingFactor));
  }

  // ---- analysis
  /** Generalized eigenspaces of a linear map: one invariant subspace per eigenvalue cluster. */
  generalizedEigenspaces(linearMap: MatrixLike): { re: number; im: number; subspace: Subspace }[] {
    const flat = this.raw.generalizedEigenspaces(sq(linearMap, this.dimensions)) as unknown[];
    const out = [];
    for (let i = 0; i < flat.length; i += 3) out.push({ re: flat[i] as number, im: flat[i + 1] as number, subspace: new Subspace(flat[i + 2] as W.WSubspace) });
    return out;
  }
  /** Reciprocal frame of the columns of an n×k matrix: its columns r_i satisfy r_i · a_j = δ_ij. */
  reciprocalFrame(frame: MatrixLike): Matrix {
    const F = Matrix.from(frame);
    return mat(this.raw.reciprocalFrame(F.data, F.cols), this.dimensions, F.cols);
  }
  /** Whether a linear map preserves the metric. */
  isIsometry(m: MatrixLike): boolean {
    return this.raw.isIsometry(sq(m, this.dimensions));
  }
  /** Whether a linear map multiplies the metric by a constant σ, and that constant (the squared scale). */
  similarityRatio(m: MatrixLike): { isSimilarity: boolean; squaredScale: number } {
    const [yes, squaredScale] = this.raw.similarityRatio(sq(m, this.dimensions));
    return { isSimilarity: yes !== 0, squaredScale };
  }
  /** Metric rotation best aligning frame A to frame B (both n×k, columns = vectors). */
  optimalFrameRotation(a: MatrixLike, b: MatrixLike): Matrix {
    const A = Matrix.from(a);
    const B = Matrix.from(b);
    return mat(this.raw.optimalFrameRotation(A.data, B.data, A.cols), this.dimensions, this.dimensions);
  }
  randomBivector(seed: number, lo = -1, hi = 1): Bivector {
    return new Bivector(this.raw.randomBivector(BigInt(seed), lo, hi));
  }
  randomSubspace(grade: number, seed: number): Subspace {
    return new Subspace(this.raw.randomSubspace(grade, BigInt(seed)));
  }
  randomSimilitude(reflections: number, seed: number): Similitude {
    return new Similitude(this.raw.randomSimilitude(reflections, BigInt(seed)));
  }
}

// ------------------------------------------------------------------------------------------
/** A weighted blade: an oriented subspace with an orthonormal basis and a weight. */
export class Subspace extends Handle<W.WSubspace> {
  get grade(): number {
    return this.raw.grade;
  }
  get weight(): number {
    return this.raw.weight;
  }
  get spaceDimensions(): number {
    return this.raw.spaceDimensions;
  }
  /** Orthonormal basis (n×k, columns). */
  get basis(): Matrix {
    return mat(this.raw.basisMatrix(), this.spaceDimensions, this.grade);
  }
  /** Coordinates on the basis blades e_I: `[[indices], coefficient]` (0-based). */
  get bladeTerms(): [number[], number][] {
    const f = this.raw.bladeTerms();
    const out: [number[], number][] = [];
    for (let i = 0; i < f.length; ) {
      const k = f[i];
      out.push([Array.from(f.slice(i + 1, i + 1 + k)), f[i + 1 + k]]);
      i += k + 2;
    }
    return out;
  }
  toString(): string {
    return this.raw.toGaText();
  }
  toLatex(): string {
    return this.raw.toGaLatex();
  }
  magnitude(): number {
    return this.raw.magnitude();
  }
  magnitudeSquared(): number {
    return this.raw.magnitudeSquared();
  }
  squared(): number {
    return this.raw.squared();
  }
  isNull(): boolean {
    return this.raw.isNull();
  }
  // unary
  dual(scale = 1): Subspace {
    return new Subspace(this.raw.dual(scale));
  }
  undual(scale = 1): Subspace {
    return new Subspace(this.raw.undual(scale));
  }
  complement(scale = 1): Subspace {
    return new Subspace(this.raw.complement(scale));
  }
  hodgeDual(scale = 1): Subspace {
    return new Subspace(this.raw.hodgeDual(scale));
  }
  reverse(): Subspace {
    return new Subspace(this.raw.reverse());
  }
  gradeInvolution(): Subspace {
    return new Subspace(this.raw.gradeInvolution());
  }
  cliffordConjugate(): Subspace {
    return new Subspace(this.raw.cliffordConjugate());
  }
  inverse(): Subspace {
    return new Subspace(this.raw.inverse());
  }
  negative(): Subspace {
    return new Subspace(this.raw.negative());
  }
  times(s: number): Subspace {
    return new Subspace(this.raw.times(s));
  }
  withWeight(w: number): Subspace {
    return new Subspace(this.raw.withWeight(w));
  }
  normalized(): Subspace {
    return new Subspace(this.raw.normalized());
  }
  mapUsing(linearMap: MatrixLike): Subspace {
    return new Subspace(this.raw.mapUsing(sq(linearMap, this.spaceDimensions)));
  }
  // binary
  /** Outer (wedge) product A ∧ B. */
  op(b: Subspace): Subspace {
    return new Subspace(this.raw.op(b.raw));
  }
  /** Left contraction A ⌋ B. */
  lcp(b: Subspace): Subspace {
    return new Subspace(this.raw.lcp(b.raw));
  }
  /** Right contraction A ⌊ B. */
  rcp(b: Subspace): Subspace {
    return new Subspace(this.raw.rcp(b.raw));
  }
  /** Fat-dot (symmetric) inner product. */
  fdp(b: Subspace): Subspace {
    return new Subspace(this.raw.fdp(b.raw));
  }
  /** Scalar product A * B. */
  innerProduct(b: Subspace): number {
    return this.raw.innerProduct(b.raw);
  }
  join(b: Subspace): Subspace {
    return new Subspace(this.raw.join(b.raw));
  }
  meet(b: Subspace): Subspace {
    return new Subspace(this.raw.meet(b.raw));
  }
  add(b: Subspace): Subspace {
    return new Subspace(this.raw.add(b.raw));
  }
  subtract(b: Subspace): Subspace {
    return new Subspace(this.raw.subtract(b.raw));
  }
  factorOut(b: Subspace): Subspace {
    return new Subspace(this.raw.factorOut(b.raw));
  }
  factorOutVector(v: VectorLike): Subspace {
    return new Subspace(this.raw.factorOutVector(f64(v)));
  }
  vectorLeftContraction(v: VectorLike): Subspace {
    return new Subspace(this.raw.vectorLeftContraction(f64(v)));
  }
  isSameSubspace(b: Subspace): boolean {
    return this.raw.isSameSubspace(b.raw);
  }
  containsVector(v: VectorLike): boolean {
    return this.raw.containsVector(f64(v));
  }
  // projections
  projectVector(v: VectorLike): Float64Array {
    return Float64Array.from(this.raw.projectVector(f64(v)));
  }
  rejectVector(v: VectorLike): Float64Array {
    return Float64Array.from(this.raw.rejectVector(f64(v)));
  }
  reflectVector(v: VectorLike): Float64Array {
    return Float64Array.from(this.raw.reflectVector(f64(v)));
  }
  /** Project N points packed as N×n row-major (e.g. a Three.js position buffer when n = 3). */
  projectVectors(points: VectorLike): Float64Array {
    return this.raw.projectVectors(f64(points));
  }
  projectSubspace(b: Subspace): Subspace {
    return new Subspace(this.raw.projectSubspace(b.raw));
  }
  rejectSubspace(b: Subspace): Subspace {
    return new Subspace(this.raw.rejectSubspace(b.raw));
  }
  reflectSubspace(b: Subspace): Subspace {
    return new Subspace(this.raw.reflectSubspace(b.raw));
  }
  projectionMatrix(): Matrix {
    const n = this.spaceDimensions;
    return mat(this.raw.projectionMatrix(), n, n);
  }
  reflectionMatrix(): Matrix {
    const n = this.spaceDimensions;
    return mat(this.raw.reflectionMatrix(), n, n);
  }
  /** Split v = a + b with a in this blade and b in `other` (direct sum). */
  decompose(v: VectorLike, other: Subspace): [Float64Array, Float64Array] {
    const r = this.raw.decompose(f64(v), other.raw);
    const n = this.spaceDimensions;
    return [Float64Array.from(r.slice(0, n)), Float64Array.from(r.slice(n))];
  }
  // angles
  principalAngles(b: Subspace): Float64Array {
    return Float64Array.from(this.raw.principalAngles(b.raw));
  }
  gapDistance(b: Subspace): number {
    return this.raw.gapDistance(b.raw);
  }
  geodesicDistance(b: Subspace): number {
    return this.raw.geodesicDistance(b.raw);
  }
  /** Geodesic interpolation on the Grassmannian (weights interpolated geometrically). */
  slerp(target: Subspace, t: number): Subspace {
    return new Subspace(this.raw.slerp(target.raw, t));
  }
  /** Skew matrix u vᵀ − v uᵀ (times the weight) of a 2-blade. */
  bivectorMatrix(): Matrix {
    const n = this.spaceDimensions;
    return mat(this.raw.bivectorMatrix(), n, n);
  }
}

// ------------------------------------------------------------------------------------------
/** A bivector (element of the Lie algebra of the metric's rotation group). */
export class Bivector extends Handle<W.WBivector> {
  get dimensions(): number {
    return this.raw.dimensions;
  }
  /** Skew coefficient matrix C. */
  get coefficients(): Matrix {
    const n = this.dimensions;
    return mat(this.raw.coefficientsMatrix(), n, n);
  }
  /** Isometry generator L (the linear map v ↦ v ⌋ B), metric-skew. */
  get generator(): Matrix {
    const n = this.dimensions;
    return mat(this.raw.generatorMatrix(), n, n);
  }
  normSquared(): number {
    return this.raw.normSquared();
  }
  magnitude(): number {
    return this.raw.magnitude();
  }
  innerProduct(b: Bivector): number {
    return this.raw.innerProduct(b.raw);
  }
  add(b: Bivector): Bivector {
    return new Bivector(this.raw.add(b.raw));
  }
  subtract(b: Bivector): Bivector {
    return new Bivector(this.raw.subtract(b.raw));
  }
  times(s: number): Bivector {
    return new Bivector(this.raw.times(s));
  }
  normalized(): Bivector {
    return new Bivector(this.raw.normalized());
  }
  /** Lie bracket [A, B]. */
  commutator(b: Bivector): Bivector {
    return new Bivector(this.raw.commutator(b.raw));
  }
  /** Baker–Campbell–Hausdorff combination (to 4th order). */
  bch(b: Bivector): Bivector {
    return new Bivector(this.raw.bchCombinator(b.raw));
  }
  slerp(b: Bivector, t: number): Bivector {
    return new Bivector(this.raw.slerp(b.raw, t));
  }
  /** exp(B) as a similitude (product of reflections). */
  exp(): Similitude {
    return new Similitude(this.raw.exp());
  }
  /** exp(B) as an n×n rotor matrix. */
  expMatrix(): Matrix {
    const n = this.dimensions;
    return mat(this.raw.expMatrix(), n, n);
  }
  cayleyRotor(): Matrix {
    const n = this.dimensions;
    return mat(this.raw.cayleyRotor(), n, n);
  }
  /** exp(t·L)·v without forming the rotor. */
  applyExponential(t: number, v: VectorLike): Float64Array {
    return Float64Array.from(this.raw.applyExponential(t, f64(v)));
  }
  /** exp(t·B) applied to N points packed N×n row-major (one WebAssembly call). */
  applyExponentialBatch(t: number, points: VectorLike): Float64Array {
    return this.raw.applyExponentialBatch(t, f64(points));
  }
  projectVector(v: VectorLike): Float64Array {
    return Float64Array.from(this.raw.projectVector(f64(v)));
  }
  isSimpleBlade(): boolean {
    return this.raw.isSimpleBlade();
  }
  pfaffian(): number {
    return this.raw.pfaffian();
  }
  /** Mutually commuting 2-blades whose sum is this bivector (invariant planes). */
  decomposeToBlades(): Subspace[] {
    return (this.raw.decomposeToBlades() as W.WSubspace[]).map((s) => new Subspace(s));
  }
  mapUsing(linearMap: MatrixLike): Bivector {
    return new Bivector(this.raw.mapUsing(sq(linearMap, this.dimensions)));
  }
}

// ------------------------------------------------------------------------------------------
/** A similitude s · n₁n₂…n_k: successive hyperplane reflections followed by uniform scaling. */
export class Similitude extends Handle<W.WSimilitude> {
  get count(): number {
    return this.raw.count;
  }
  get scalingFactor(): number {
    return this.raw.scalingFactor;
  }
  get spaceDimensions(): number {
    return this.raw.spaceDimensions;
  }
  /** Reflection normals (n×k, columns). */
  get normals(): Matrix {
    return mat(this.raw.normals(), this.spaceDimensions, this.count);
  }
  isometryMatrix(): Matrix {
    const n = this.spaceDimensions;
    return mat(this.raw.isometryMatrix(), n, n);
  }
  similarityMatrix(): Matrix {
    const n = this.spaceDimensions;
    return mat(this.raw.similarityMatrix(), n, n);
  }
  mapVector(v: VectorLike): Float64Array {
    return Float64Array.from(this.raw.mapVector(f64(v)));
  }
  /** Map N points packed N×n row-major by successive reflections (one WebAssembly call). */
  mapVectors(points: VectorLike): Float64Array {
    return this.raw.mapVectors(f64(points));
  }
  /** Same as `mapVectors` through the precomputed similarity matrix (fastest for large N). */
  mapVectorsViaMatrix(points: VectorLike): Float64Array {
    return this.raw.mapVectorsViaMatrix(f64(points));
  }
  mapSubspace(s: Subspace): Subspace {
    return new Subspace(this.raw.mapSubspace(s.raw));
  }
  mapBivector(b: Bivector): Bivector {
    return new Bivector(this.raw.mapBivector(b.raw));
  }
  /** this ∘ other (apply `this` first, then `other`; same as NuGApy's compose). */
  compose(other: Similitude): Similitude {
    return new Similitude(this.raw.compose(other.raw));
  }
  inverse(): Similitude {
    return new Similitude(this.raw.inverse());
  }
  withScalingFactor(s: number): Similitude {
    return new Similitude(this.raw.withScalingFactor(s));
  }
  logarithm(): Bivector {
    return new Bivector(this.raw.logarithmBivector());
  }
  logarithmMatrix(): Matrix {
    const n = this.spaceDimensions;
    return mat(this.raw.logarithmMatrix(), n, n);
  }
  isRotation(): boolean {
    return this.raw.isRotation();
  }
  isInIdentityComponent(): boolean {
    return this.raw.isInIdentityComponent();
  }
  hasBivectorLogarithm(): boolean {
    return this.raw.hasBivectorLogarithm();
  }
  primaryRotationAngle(): number {
    return this.raw.primaryRotationAngle();
  }
}

// ------------------------------------------------------------------------------------------
// Geometry: conformal (CGA) and projective (PGA) models, affine subspaces
export type CgaBladeKind = "direction" | "flat" | "tangent" | "round" | "undefined";

/** Euclidean reading of a CGA blade: kind, centre, squared radius and weighted attitude. */
export class CgaComponents extends Handle<W.WCgaComponents> {
  get kind(): CgaBladeKind {
    return this.raw.kind as CgaBladeKind;
  }
  get center(): Float64Array {
    return Float64Array.from(this.raw.center);
  }
  /** Negative for imaginary rounds. */
  get squaredRadius(): number {
    return this.raw.squaredRadius;
  }
  get signedRadius(): number {
    return this.raw.signedRadius;
  }
  get weight(): number {
    return this.raw.weight;
  }
  /** Euclidean blade spanning the carrier (e.g. the plane of a circle). */
  attitude(normalize = false): Subspace {
    return new Subspace(this.raw.vgaAttitude(normalize));
  }
  normal(normalize = false): Subspace {
    return new Subspace(this.raw.vgaNormal(normalize));
  }
  /** `count` points on the round/flat, packed count×n (ready for a Three.js BufferGeometry). */
  supportingPoints(count: number, radius?: number): Float64Array {
    return this.raw.supportingPoints(count, radius);
  }
  /** The two points of a point pair, as [a, b]. */
  pointPairEndpoints(): [Float64Array, Float64Array] {
    const f = this.raw.pointPairEndpoints();
    const n = f.length / 2;
    return [Float64Array.from(f.slice(0, n)), Float64Array.from(f.slice(n))];
  }
  toString(): string {
    return this.raw.toString();
  }
}

/**
 * Conformal geometric algebra of R^n inside a Minkowski space of dimension n + 2.
 * Points, spheres, planes, circles and lines are blades (`Subspace`s); conformal maps
 * (translations, rotations, scalings, inversions) are `Similitude`s.
 * OPNS = blade spanned by the object's points; IPNS = its dual.
 */
export class Cga extends Handle<W.WCga> {
  /** Basis (e_1..e_n, e_+, e_-). */
  static canonical(n: number): Cga {
    return new Cga(W.WCga.canonical(n));
  }
  /** Null basis (e_o, -e_∞, e_1..e_n). */
  static witt(n: number): Cga {
    return new Cga(W.WCga.witt(n));
  }
  get layout(): "canonical" | "witt" {
    return this.raw.layout as "canonical" | "witt";
  }
  get euclideanDimensions(): number {
    return this.raw.euclideanDimensions;
  }
  euclideanSpace(): Space {
    return new Space(this.raw.euclideanSpace());
  }
  minkowskiSpace(): Space {
    return new Space(this.raw.minkowskiSpace());
  }
  /** Euclidean blade spanned by the given vectors, e.g. `cga.attitude([1,0,0],[0,1,0])` for the xy-plane. */
  attitude(...vectors: VectorLike[]): Subspace {
    const E = this.euclideanSpace();
    const s = E.subspace(Matrix.fromColumns(vectors, this.euclideanDimensions));
    E.dispose();
    return s;
  }
  point(p: VectorLike, weight = 1): Subspace {
    return new Subspace(this.raw.point(f64(p), weight));
  }
  eo(weight = 1): Subspace {
    return new Subspace(this.raw.eo(weight));
  }
  ei(weight = 1): Subspace {
    return new Subspace(this.raw.ei(weight));
  }
  /** Dual sphere c + e_o + ½(|c|² − r²) e_∞ (negative `squaredRadius` = imaginary sphere). */
  ipnsHyperSphere(center: VectorLike, squaredRadius: number, weight = 1): Subspace {
    return new Subspace(this.raw.ipnsHyperSphere(f64(center), squaredRadius, weight));
  }
  /** Dual plane n + d e_∞. */
  ipnsHyperPlane(normal: VectorLike, distance: number, weight = 1): Subspace {
    return new Subspace(this.raw.ipnsHyperPlane(f64(normal), distance, weight));
  }
  opnsDirection(attitude: Subspace, weight = 1): Subspace {
    return new Subspace(this.raw.opnsDirection(attitude.raw, weight));
  }
  ipnsDirection(attitude: Subspace, weight = 1): Subspace {
    return new Subspace(this.raw.ipnsDirection(attitude.raw, weight));
  }
  opnsFlat(center: VectorLike, attitude: Subspace, weight = 1): Subspace {
    return new Subspace(this.raw.opnsFlat(f64(center), attitude.raw, weight));
  }
  ipnsFlat(center: VectorLike, attitude: Subspace, weight = 1): Subspace {
    return new Subspace(this.raw.ipnsFlat(f64(center), attitude.raw, weight));
  }
  opnsTangent(center: VectorLike, attitude: Subspace, weight = 1): Subspace {
    return new Subspace(this.raw.opnsTangent(f64(center), attitude.raw, weight));
  }
  ipnsTangent(center: VectorLike, attitude: Subspace, weight = 1): Subspace {
    return new Subspace(this.raw.ipnsTangent(f64(center), attitude.raw, weight));
  }
  /** Round (point pair, circle, sphere, …) with the given centre, attitude and squared radius. */
  opnsRound(center: VectorLike, attitude: Subspace, squaredRadius: number, weight = 1): Subspace {
    return new Subspace(this.raw.opnsRound(f64(center), attitude.raw, squaredRadius, weight));
  }
  ipnsRound(center: VectorLike, attitude: Subspace, squaredRadius: number, weight = 1): Subspace {
    return new Subspace(this.raw.ipnsRound(f64(center), attitude.raw, squaredRadius, weight));
  }
  bladeKind(b: Subspace): CgaBladeKind {
    return this.raw.bladeKind(b.raw) as CgaBladeKind;
  }
  decodeOpns(b: Subspace): CgaComponents {
    return new CgaComponents(this.raw.decodeOpns(b.raw));
  }
  decodeIpns(b: Subspace): CgaComponents {
    return new CgaComponents(this.raw.decodeIpns(b.raw));
  }
  normalize(b: Subspace): Subspace {
    return new Subspace(this.raw.normalizeBlade(b.raw));
  }
  opnsRoundDistanceToPoint(b: Subspace, p: VectorLike): number {
    return this.raw.opnsRoundDistanceToPoint(b.raw, f64(p));
  }
  opnsFlatDistanceToPoint(b: Subspace, p: VectorLike): number {
    return this.raw.opnsFlatDistanceToPoint(b.raw, f64(p));
  }
  ipnsContainsPoint(b: Subspace, p: VectorLike): boolean {
    return this.raw.ipnsContainsPoint(b.raw, f64(p));
  }
  translation(t: VectorLike): Similitude {
    return new Similitude(this.raw.translation(f64(t)));
  }
  transversion(t: VectorLike): Similitude {
    return new Similitude(this.raw.transversion(f64(t)));
  }
  /** Uniform scaling by `s` about `center` (origin when omitted). */
  scaling(s: number, center?: VectorLike): Similitude {
    return new Similitude(this.raw.scaling(center ? f64(center) : new Float64Array(0), s));
  }
  sphericalInversion(center: VectorLike, squaredRadius: number): Similitude {
    return new Similitude(this.raw.sphericalInversion(f64(center), squaredRadius));
  }
  hyperPlaneReflection(normal: VectorLike, originDistance: number): Similitude {
    return new Similitude(this.raw.hyperPlaneReflection(f64(normal), originDistance));
  }
  pointReflection(p: VectorLike): Similitude {
    return new Similitude(this.raw.pointReflection(f64(p)));
  }
  rotationAroundAxis3d(point: VectorLike, axis: VectorLike, angle: number): Similitude {
    return new Similitude(this.raw.rotationAroundAxis3d(f64(point), f64(axis), angle));
  }
  screwMotion3d(point: VectorLike, axis: VectorLike, angle: number, distance: number): Similitude {
    return new Similitude(this.raw.screwMotion3d(f64(point), f64(axis), angle, distance));
  }
  /** Loxodromic (spiral) transformation between two points with the given factor. */
  loxodromic(a: VectorLike, b: VectorLike, factor: number): Similitude {
    return new Similitude(this.raw.loxodromic(f64(a), f64(b), factor));
  }
  /**
   * Apply a conformal map to N Euclidean points (packed N×n) in one call: embed, map,
   * dehomogenise. Points sent to infinity come back as NaN.
   */
  mapPoints(versor: Similitude, points: VectorLike): Float64Array {
    return this.raw.mapPoints(versor.raw, f64(points));
  }
}

/** Projective geometric algebra of R^n (degenerate metric, dimension n + 1). */
export class Pga extends Handle<W.WPga> {
  static create(n: number): Pga {
    return new Pga(W.WPga.create(n));
  }
  galileanSpace(): Space {
    return new Space(this.raw.galileanSpace());
  }
  point(p: VectorLike, weight = 1): Subspace {
    return new Subspace(this.raw.point(f64(p), weight));
  }
  hyperPlane(normal: VectorLike, distance: number, weight = 1): Subspace {
    return new Subspace(this.raw.hyperPlane(f64(normal), distance, weight));
  }
  line(p: VectorLike, direction: VectorLike, weight = 1): Subspace {
    return new Subspace(this.raw.line(f64(p), f64(direction), weight));
  }
  translation(t: VectorLike): Similitude {
    return new Similitude(this.raw.translation(f64(t)));
  }
  hyperPlaneReflection(normal: VectorLike, distance: number): Similitude {
    return new Similitude(this.raw.hyperPlaneReflection(f64(normal), distance));
  }
  pointReflection(p: VectorLike): Similitude {
    return new Similitude(this.raw.pointReflection(f64(p)));
  }
  rotationAroundAxis3d(point: VectorLike, axis: VectorLike, angle: number): Similitude {
    return new Similitude(this.raw.rotationAroundAxis3d(f64(point), f64(axis), angle));
  }
  reflection(flat: Subspace): Similitude {
    return new Similitude(this.raw.reflection(flat.raw));
  }
}

/** Affine subspace (origin + span) fitted to points by PCA. */
export class AffineSubspace extends Handle<W.WAffine> {
  /** Fit a `k`-dimensional affine subspace to N points of R^n (packed N×n). */
  static fromPoints(n: number, points: VectorLike, k: number): AffineSubspace {
    return new AffineSubspace(W.WAffine.fromPoints(n, f64(points), k));
  }
  get origin(): Float64Array {
    return Float64Array.from(this.raw.origin());
  }
  linearSubspace(): Subspace {
    return new Subspace(this.raw.linearSubspace());
  }
  project(p: VectorLike): Float64Array {
    return Float64Array.from(this.raw.project(f64(p)));
  }
  distanceToPoint(p: VectorLike): number {
    return this.raw.distanceToPoint(f64(p));
  }
}

// ==========================================================================================
// Full multivectors (Rust module `nuga::algebra`, NuGApy `nuga.algebra`)
// ==========================================================================================
/** Terms of a multivector: `[basis vector indices (0-based), coefficient]`. */
export type BladeTerms = [number[], number][];

const packTerms = (terms: Record<string, number> | BladeTerms): Float64Array => {
  const entries: BladeTerms = Array.isArray(terms) ? terms : Object.entries(terms).map(([k, c]) => [k === "" ? [] : k.split(",").map(Number), c]);
  return Float64Array.from(entries.flatMap(([idx, c]) => [idx.length, ...idx, c]));
};
const unpackTerms = (f: Float64Array): BladeTerms => {
  const out: BladeTerms = [];
  for (let i = 0; i < f.length; i += f[i] + 2) out.push([Array.from(f.subarray(i + 1, i + 1 + f[i])), f[i + 1 + f[i]]]);
  return out;
};
const packVectors = (vectors: VectorLike[]): [Float64Array, number] => {
  if (vectors.some((v) => v.length !== vectors[0].length)) throw new Error("The vectors must have equal lengths.");
  const M = Matrix.from(vectors.map((v) => Array.from(v)));
  return [M.data, M.cols];
};

/** Bilinear products of {@link Multivector.product}. */
export type ProductName = "gp" | "op" | "lcp" | "rcp" | "sp" | "fdp" | "hip";

/**
 * A geometric algebra whose elements are full multivectors. The metric is a fixed quadratic form, or
 * open-dimensional: a multivector then may use any basis vector up to e₁₂₈. Only nonzero terms are stored.
 */
export class GeometricAlgebra extends Handle<W.WAlgebra> {
  /** Open-dimensional algebra: the first `q` basis vectors square to −1, the next `r` to 0, all others to +1. */
  static open(q = 0, r = 0): GeometricAlgebra {
    return new GeometricAlgebra(W.WAlgebra.open(q, r));
  }
  /** Cl(p, q, r): p basis vectors square to +1, then q to −1, then r to 0. */
  static fromSignature(p: number, q = 0, r = 0): GeometricAlgebra {
    return new GeometricAlgebra(W.WAlgebra.fromSignature(p, q, r));
  }
  /** The algebra of any symmetric metric matrix. */
  static fromMetric(metric: MatrixLike): GeometricAlgebra {
    const M = Matrix.from(metric);
    return new GeometricAlgebra(W.WAlgebra.fromMetric(M.data, M.rows));
  }
  /** The algebra with the metric of a {@link Space}. */
  static fromSpace(space: Space): GeometricAlgebra {
    return new GeometricAlgebra(W.WAlgebra.fromSpace(space.raw));
  }
  /** Number of basis vectors; `undefined` for an open-dimensional algebra. */
  get dimension(): number | undefined {
    return this.raw.dimension();
  }
  /** True when the basis vectors are mutually orthogonal. */
  get isOrthogonal(): boolean {
    return this.raw.isOrthogonal();
  }
  /** Multivector of dense coefficients, blade e_I at index bitmask(I). */
  multivector(coefficients: VectorLike): Multivector {
    return new Multivector(this.raw.multivector(f64(coefficients)));
  }
  /** Multivector of its nonzero terms, e.g. `{ "": 1, "0,2": -3 }` for 1 − 3 e₁∧e₃. */
  fromTerms(terms: Record<string, number> | BladeTerms): Multivector {
    return new Multivector(this.raw.fromTerms(packTerms(terms)));
  }
  scalar(value: number): Multivector {
    return new Multivector(this.raw.scalar(value));
  }
  vector(coordinates: VectorLike): Multivector {
    return new Multivector(this.raw.vector(f64(coordinates)));
  }
  /** `value` e_{i₁} ∧ … ∧ e_{i_k}; a permutation of the indices changes the sign. */
  blade(indices: number[], value = 1): Multivector {
    return new Multivector(this.raw.bladeTerm(Uint32Array.from(indices) as never, value));
  }
  /** Bivector Σ_{i<j} B_ij e_i ∧ e_j of a skew matrix. */
  bivector(matrix: MatrixLike): Multivector {
    const M = Matrix.from(matrix);
    return new Multivector(this.raw.bivector(M.data, M.rows));
  }
  /** Unit pseudoscalar of the first `n` basis vectors (all of them when omitted). */
  pseudoscalar(n?: number): Multivector {
    return new Multivector(this.raw.pseudoscalar(n));
  }
  /** v₁ ∧ v₂ ∧ … of vectors of equal length. */
  outerProduct(...vectors: VectorLike[]): Multivector {
    return new Multivector(this.raw.outerProductOfVectors(...packVectors(vectors)));
  }
  /** v₁ v₂ … of vectors of equal length: a versor when no factor is null. */
  geometricProduct(...vectors: VectorLike[]): Multivector {
    return new Multivector(this.raw.geometricProductOfVectors(...packVectors(vectors)));
  }
  randomMultivector(seed: number, n?: number): Multivector {
    return new Multivector(this.raw.randomMultivector(BigInt(seed), n));
  }
  randomBlade(grade: number, seed: number, n?: number): Multivector {
    return new Multivector(this.raw.randomBlade(BigInt(seed), grade, n));
  }
}

/** Full multivector: a sum of terms of any grade. Create one with {@link GeometricAlgebra} or from the library's other objects. */
export class Multivector extends Handle<W.WMultivector> {
  static fromCoefficients(signature: [number, number, number?], coefficients: VectorLike): Multivector {
    const [p, q, r = 0] = signature;
    return new Multivector(W.WMultivector.fromCoefficients(p, q, r, f64(coefficients)));
  }
  static vector(signature: [number, number, number?], coordinates: VectorLike): Multivector {
    const [p, q, r = 0] = signature;
    return new Multivector(W.WMultivector.vector(p, q, r, f64(coordinates)));
  }
  /** The weighted blade of a subspace. */
  static fromSubspace(s: Subspace): Multivector {
    return new Multivector(W.WMultivector.fromSubspace(s.raw));
  }
  static fromBivector(b: Bivector): Multivector {
    return new Multivector(W.WMultivector.fromBivector(b.raw));
  }
  /** The product of the normals of a similitude; the scaling factor is not included. */
  static fromSimilitude(s: Similitude): Multivector {
    return new Multivector(W.WMultivector.fromSimilitude(s.raw));
  }
  algebra(): GeometricAlgebra {
    return new GeometricAlgebra(this.raw.algebra());
  }
  /** All 2ⁿ coefficients, blade e_I at index bitmask(I). Fails for an open-dimensional algebra; use {@link toArray}. */
  get coefficients(): Float64Array {
    return this.raw.coefficients();
  }
  /** The 2ⁿ coefficients on the first `n` basis vectors. */
  toArray(n?: number): Float64Array {
    return this.raw.toArray(n);
  }
  /** The stored terms. */
  get terms(): BladeTerms {
    return unpackTerms(this.raw.terms());
  }
  get scalarPart(): number {
    return this.raw.scalarPart();
  }
  /** Coordinates of the grade-1 part. */
  vectorPart(n?: number): Float64Array {
    return this.raw.vectorPart(n);
  }
  /** Skew matrix B of a bivector Σ_{i<j} B_ij e_i ∧ e_j. */
  toSkewMatrix(n?: number): Matrix {
    const data = this.raw.toSkewMatrix(n);
    const size = Math.round(Math.sqrt(data.length));
    return mat(data, size, size);
  }
  /** Grades with a coefficient larger than `tolerance`. */
  grades(tolerance = 0): number[] {
    return Array.from(this.raw.grades(tolerance));
  }
  grade(k: number): Multivector {
    return new Multivector(this.raw.grade(k));
  }
  evenPart(): Multivector {
    return new Multivector(this.raw.evenPart());
  }
  oddPart(): Multivector {
    return new Multivector(this.raw.oddPart());
  }
  add(o: Multivector): Multivector {
    return new Multivector(this.raw.add(o.raw));
  }
  subtract(o: Multivector): Multivector {
    return new Multivector(this.raw.subtract(o.raw));
  }
  times(s: number): Multivector {
    return new Multivector(this.raw.times(s));
  }
  /** Geometric product. */
  gp(o: Multivector): Multivector {
    return new Multivector(this.raw.gp(o.raw));
  }
  /** Outer (wedge) product. */
  op(o: Multivector): Multivector {
    return new Multivector(this.raw.op(o.raw));
  }
  /** Left contraction. */
  lc(o: Multivector): Multivector {
    return new Multivector(this.raw.lc(o.raw));
  }
  /** Right contraction. */
  rc(o: Multivector): Multivector {
    return new Multivector(this.raw.rc(o.raw));
  }
  /** Any product by name; `euclidean` replaces the metric by the Euclidean one. */
  product(name: ProductName, o: Multivector, euclidean = false): Multivector {
    return new Multivector(this.raw.product(name, o.raw, euclidean));
  }
  /** ½(ab − ba). */
  commutator(o: Multivector): Multivector {
    return new Multivector(this.raw.commutator(o.raw));
  }
  /** ½(ab + ba). */
  antiCommutator(o: Multivector): Multivector {
    return new Multivector(this.raw.antiCommutator(o.raw));
  }
  scalarProduct(o: Multivector): number {
    return this.raw.scalarProduct(o.raw);
  }
  reverse(): Multivector {
    return new Multivector(this.raw.reverse());
  }
  gradeInvolution(): Multivector {
    return new Multivector(this.raw.gradeInvolution());
  }
  cliffordConjugate(): Multivector {
    return new Multivector(this.raw.cliffordConjugate());
  }
  /** Inverse for the geometric product. */
  inverse(): Multivector {
    return new Multivector(this.raw.inverse());
  }
  /** Scalar part of a ã; negative for some elements of an indefinite metric. */
  normSquared(): number {
    return this.raw.normSquared();
  }
  /** Euclidean norm of the coefficients. */
  euclideanNorm(): number {
    return this.raw.enorm();
  }
  normalized(): Multivector {
    return new Multivector(this.raw.normalized());
  }
  /** Contraction into the inverse pseudoscalar of the first `n` basis vectors. */
  dual(n?: number): Multivector {
    return new Multivector(this.raw.dual(n));
  }
  /** Inverse of {@link dual}. */
  undual(n?: number): Multivector {
    return new Multivector(this.raw.undual(n));
  }
  exp(): Multivector {
    return new Multivector(this.raw.exp());
  }
  dropSmallTerms(tolerance = 1e-12): Multivector {
    return new Multivector(this.raw.dropSmallTerms(tolerance));
  }
  isClose(o: Multivector, rtol = 1e-9, atol = 1e-12): boolean {
    return this.raw.isClose(o.raw, rtol, atol);
  }
  isBlade(tolerance = 1e-10): boolean {
    return this.raw.isBlade(tolerance);
  }
  isVersor(tolerance = 1e-10): boolean {
    return this.raw.isVersor(tolerance);
  }
  /** Orthonormal pairs (u, v) with this Euclidean bivector equal to Σ weight · u ∧ v. */
  invariantPlanes(): { weight: number; u: Float64Array; v: Float64Array }[] {
    const f = this.raw.invariantPlanes();
    const n = this.toSkewMatrix().rows;
    const out = [];
    for (let i = 0; i < f.length; i += 2 * n + 1) out.push({ weight: f[i], u: f.slice(i + 1, i + 1 + n), v: f.slice(i + 1 + n, i + 1 + 2 * n) });
    return out;
  }
  /** Orthogonal projection of `x` on this blade. */
  project(x: Multivector): Multivector {
    return new Multivector(W.algebraProject(this.raw, x.raw));
  }
  /** Reflection v x v⁻¹ of `x` in the line of this vector v. For the hyperplane normal to v use `Versor.from(v).apply(x)`. */
  reflect(x: Multivector): Multivector {
    return new Multivector(W.algebraReflect(this.raw, x.raw));
  }
  toSubspace(space: Space): Subspace {
    return new Subspace(this.raw.toSubspace(space.raw));
  }
  toBivector(space: Space): Bivector {
    return new Bivector(this.raw.toBivector(space.raw));
  }
  toSimilitude(space: Space, scalingFactor = 1): Similitude {
    return new Similitude(this.raw.toSimilitude(space.raw, scalingFactor));
  }
  toString(): string {
    return this.raw.toString();
  }
  toLatex(): string {
    return this.raw.toLatex();
  }
}

/** A product of non-null vectors, acting as an orthogonal map on the whole algebra. */
export class Versor extends Handle<W.WVersor> {
  static from(multivector: Multivector): Versor {
    return new Versor(W.WVersor.create(multivector.raw));
  }
  /** A unit even versor. */
  static rotor(multivector: Multivector): Versor {
    return new Versor(W.WVersor.rotor(multivector.raw));
  }
  /** The versor of a matrix that preserves the metric. */
  static fromMatrix(algebra: GeometricAlgebra, matrix: MatrixLike): Versor {
    const M = Matrix.from(matrix);
    return new Versor(W.WVersor.fromMatrix(algebra.raw, M.data, M.rows));
  }
  /** The rotor exp(B/2): the isometry generated by B, the same map as `bivector.exp()` of a {@link Bivector}. */
  static fromBivector(bivector: Multivector): Versor {
    return new Versor(W.WVersor.fromBivector(bivector.raw));
  }
  /** Rotation by `angle` in the plane of a 2-blade; for the plane v ∧ u it turns u towards v. */
  static fromAngle(angle: number, plane: Multivector): Versor {
    return new Versor(W.WVersor.fromAngle(angle, plane.raw));
  }
  /** The shortest rotation that takes the direction of one vector to the other. */
  static between(source: Multivector, target: Multivector): Versor {
    return new Versor(W.WVersor.betweenVectors(source.raw, target.raw));
  }
  multivector(): Multivector {
    return new Multivector(this.raw.multivector());
  }
  get kind(): "versor" | "scaling-rotor" | "rotor" {
    return this.raw.kind() as "versor" | "scaling-rotor" | "rotor";
  }
  inverse(): Versor {
    return new Versor(this.raw.inverse());
  }
  apply(x: Multivector): Multivector {
    return new Multivector(this.raw.apply(x.raw));
  }
  mapVector(v: VectorLike): Float64Array {
    return this.raw.mapVector(f64(v));
  }
  toMatrix(n?: number): Matrix {
    const data = this.raw.toMatrix(n);
    const size = Math.round(Math.sqrt(data.length));
    return mat(data, size, size);
  }
  /** Angle and unit plane of a rotor. */
  angleAndPlane(): { angle: number; plane: Multivector } {
    return { angle: this.raw.rotationAngle(), plane: new Multivector(this.raw.rotationPlane()) };
  }
}

/** A linear map of vectors extended to all multivectors: f(a ∧ b) = f(a) ∧ f(b). */
export class Outermorphism extends Handle<W.WOutermorphism> {
  static fromMatrix(algebra: GeometricAlgebra, matrix: MatrixLike): Outermorphism {
    const M = Matrix.from(matrix);
    return new Outermorphism(W.WOutermorphism.create(algebra.raw, M.data, M.rows));
  }
  apply(x: Multivector): Multivector {
    return new Multivector(this.raw.apply(x.raw));
  }
  transpose(): Outermorphism {
    return new Outermorphism(this.raw.transpose());
  }
  determinant(n?: number): number {
    return this.raw.determinant(n);
  }
  /** Matrix of the map on the grade-`k` blades (all k×k minors). */
  compoundMatrix(k: number, n?: number): Matrix {
    const data = this.raw.compoundMatrix(k, n);
    const size = Math.round(Math.sqrt(data.length));
    return mat(data, size, size);
  }
}

/** Independent vectors, in order. */
export class VectorFrame extends Handle<W.WVectorFrame> {
  private rows = 0;
  private static wrap(handle: W.WVectorFrame, rows: number): VectorFrame {
    const f = new VectorFrame(handle);
    f.rows = rows;
    return f;
  }
  /** The frame of the columns of an n×k matrix. */
  static fromMatrix(algebra: GeometricAlgebra, matrix: MatrixLike): VectorFrame {
    const M = Matrix.from(matrix);
    return VectorFrame.wrap(W.WVectorFrame.fromMatrix(algebra.raw, M.data, M.rows, M.cols), M.rows);
  }
  get length(): number {
    return this.raw.count();
  }
  toMatrix(): Matrix {
    return mat(this.raw.toMatrix(this.rows), this.rows, this.length);
  }
  gramMatrix(): Matrix {
    return mat(this.raw.gramMatrix(), this.length, this.length);
  }
  /** Outer product of the vectors. */
  blade(): Multivector {
    return new Multivector(this.raw.blade());
  }
  reciprocal(): VectorFrame {
    return VectorFrame.wrap(this.raw.reciprocal(), this.rows);
  }
  /** Unit vectors of the Gram–Schmidt process. */
  gramSchmidt(): VectorFrame {
    return VectorFrame.wrap(this.raw.gramSchmidt(), this.rows);
  }
  /** Curvatures of a curve whose first derivatives are the vectors of this frame. */
  curvatures(): Float64Array {
    return this.raw.curvatures();
  }
  /** The Darboux bivector of that curve. */
  darbouxBivector(): Multivector {
    return new Multivector(this.raw.darbouxBivector());
  }
  /** The blades that the Darboux bivector is the sum of. */
  darbouxBlades(): Multivector[] {
    return (W.algebraDarbouxBlades(this.raw) as W.WMultivector[]).map((h) => new Multivector(h));
  }
}

/**
 * Conformal space of ℝⁿ in full multivectors, with the basis order (e₋, e₊, e₁, …, e_n). {@link Cga} offers the same
 * objects as subspaces, with more operations, and orders the basis as (e₁, …, e_n, e₊, e₋).
 */
export class ConformalSpace extends Handle<W.WConformalSpace> {
  static create(n: number): ConformalSpace {
    return new ConformalSpace(W.WConformalSpace.create(n));
  }
  point(position: VectorLike): Multivector {
    return new Multivector(this.raw.point(f64(position)));
  }
  /** IPNS vector of a sphere. */
  sphere(center: VectorLike, squaredRadius: number): Multivector {
    return new Multivector(this.raw.sphere(f64(center), squaredRadius));
  }
  /** IPNS vector of a hyperplane. */
  hyperplane(normal: VectorLike, distance: number): Multivector {
    return new Multivector(this.raw.hyperplane(f64(normal), distance));
  }
  /** OPNS blade of the round (point pair, circle, sphere, …) through the points. */
  roundThrough(...points: VectorLike[]): Multivector {
    return new Multivector(this.raw.roundThrough(...packVectors(points)));
  }
  /** OPNS blade of the flat (line, plane, …) through the points. */
  flatThrough(...points: VectorLike[]): Multivector {
    return new Multivector(this.raw.flatThrough(...packVectors(points)));
  }
  toOpns(ipns: Multivector): Multivector {
    return new Multivector(this.raw.toOpns(ipns.raw));
  }
  toIpns(opns: Multivector): Multivector {
    return new Multivector(this.raw.toIpns(opns.raw));
  }
  /** Centre of an IPNS sphere, or the position of a point. */
  center(sphere: Multivector): Float64Array {
    return this.raw.center(sphere.raw);
  }
  squaredRadius(sphere: Multivector): number {
    return this.raw.squaredRadius(sphere.raw);
  }
  normal(hyperplane: Multivector): Float64Array {
    return this.raw.normal(hyperplane.raw);
  }
  distanceFromOrigin(hyperplane: Multivector): number {
    return this.raw.distanceFromOrigin(hyperplane.raw);
  }
  squaredDistance(a: Multivector, b: Multivector): number {
    return this.raw.squaredDistance(a.raw, b.raw);
  }
}

/** The basis and the names in which multivectors of ℝⁿ or of its conformal space are printed. */
export class BasisSpecs extends Handle<W.WBasisSpecs> {
  static vga(n: number): BasisSpecs {
    return new BasisSpecs(W.WBasisSpecs.vga(n));
  }
  /**
   * Conformal space of `n` ≥ 4 dimensions (n − 2 Euclidean ones), shown in the null basis (e_o, …, e_∞), or in
   * (…, e₊, e₋) when `orthogonal`. For multivectors in the basis order of `Cga.canonical`, not of {@link ConformalSpace}.
   */
  static cga(n: number, orthogonal = false): BasisSpecs {
    return new BasisSpecs(W.WBasisSpecs.cga(n, orthogonal));
  }
  /** Coefficients in the display basis; those up to `tolerance` times the largest are left out. */
  displayTerms(x: Multivector, tolerance = 1e-12): BladeTerms {
    return unpackTerms(this.raw.displayTerms(x.raw, tolerance));
  }
  toText(x: Multivector, tolerance = 1e-12): string {
    return this.raw.toText(x.raw, tolerance);
  }
  toLatex(x: Multivector, tolerance = 1e-12): string {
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
  constructor(public readonly w: number, public readonly x: number, public readonly y: number, public readonly z: number) {}
  static fromArray(v: VectorLike): Quaternion {
    return new Quaternion(v[0], v[1], v[2], v[3]);
  }
  static identity(): Quaternion {
    return new Quaternion(1, 0, 0, 0);
  }
  static fromAxisAngle(axis: VectorLike, angle: number): Quaternion {
    return Quaternion.fromArray(W.quaternionFromAxisAngle(f64(axis), angle));
  }
  static fromMatrix(rotation: MatrixLike): Quaternion {
    return Quaternion.fromArray(W.quaternionFromMatrix(sq(rotation, 3)));
  }
  /** Roll about z first, then pitch about x, then yaw about y. */
  static fromYawPitchRoll(yaw: number, pitch: number, roll: number): Quaternion {
    return Quaternion.fromArray(W.quaternionFromYawPitchRoll(yaw, pitch, roll));
  }
  /** The shortest rotation from the direction of `source` to that of `target`. */
  static between(source: VectorLike, target: VectorLike): Quaternion {
    return Quaternion.fromArray(W.quaternionBetween(f64(source), f64(target)));
  }
  toArray(): Float64Array {
    return Float64Array.of(this.w, this.x, this.y, this.z);
  }
  conjugate(): Quaternion {
    return new Quaternion(this.w, -this.x, -this.y, -this.z);
  }
  /** The quaternion product `this · o`. For rotations this applies `this` first; see {@link then}. */
  multiply(o: Quaternion): Quaternion {
    return Quaternion.fromArray(W.quaternionMultiply(this.toArray(), o.toArray()));
  }
  /** This rotation followed by `next`. */
  then(next: Quaternion): Quaternion {
    return this.multiply(next);
  }
  inverse(): Quaternion {
    return Quaternion.fromArray(W.quaternionInverse(this.toArray()));
  }
  normalized(): Quaternion {
    return Quaternion.fromArray(W.quaternionNormalized(this.toArray()));
  }
  /** Rotate one 3-vector, or N packed 3-vectors. */
  rotate(points: VectorLike): Float64Array {
    return W.quaternionRotate(this.toArray(), f64(points));
  }
  toMatrix(): Matrix {
    return mat(W.quaternionToMatrix(this.toArray()), 3, 3);
  }
  angleAndAxis(): { angle: number; axis: Float64Array } {
    const f = W.quaternionAngleAxis(this.toArray());
    return { angle: f[0], axis: f.slice(1) };
  }
  slerp(o: Quaternion, t: number): Quaternion {
    return Quaternion.fromArray(W.quaternionSlerp(this.toArray(), o.toArray(), t));
  }
}

/**
 * Dual quaternion `real + ε dual`, a plain value: a rigid motion of space, or a point, a line or a plane.
 */
export class DualQuaternion {
  constructor(public readonly real: Quaternion, public readonly dual: Quaternion) {}
  /** From eight numbers, real part first. */
  static fromArray(v: VectorLike): DualQuaternion {
    return new DualQuaternion(new Quaternion(v[0], v[1], v[2], v[3]), new Quaternion(v[4], v[5], v[6], v[7]));
  }
  static point(position: VectorLike): DualQuaternion {
    return DualQuaternion.fromArray(W.dualQuaternionPoint(f64(position)));
  }
  static lineThrough(p: VectorLike, q: VectorLike): DualQuaternion {
    return DualQuaternion.fromArray(W.dualQuaternionLineThrough(f64(p), f64(q)));
  }
  /** The plane {x : n · x + d = 0}. */
  static plane(normal: VectorLike, d: number): DualQuaternion {
    return DualQuaternion.fromArray(W.dualQuaternionPlane(f64(normal), d));
  }
  /** Rotate, then translate. */
  static motion(translation: VectorLike, rotation: Quaternion = Quaternion.identity()): DualQuaternion {
    return DualQuaternion.fromArray(W.dualQuaternionMotion(f64(translation), rotation.toArray()));
  }
  /** From a 4×4 rigid motion matrix. */
  static fromMatrix(m: MatrixLike): DualQuaternion {
    return DualQuaternion.fromArray(W.dualQuaternionFromMatrix(sq(m, 4)));
  }
  /** Rotation about an axis through `point`, with a shift of `pitch · angle` along it. */
  static screw(axis: VectorLike, angle: number, pitch: number, point: VectorLike): DualQuaternion {
    return DualQuaternion.fromArray(W.dualQuaternionScrew(f64(axis), angle, pitch, f64(point)));
  }
  /** Weighted blend of motions, as used for skinning. */
  static blend(motions: DualQuaternion[], weights: VectorLike): DualQuaternion {
    return DualQuaternion.fromArray(W.dualQuaternionBlend(Float64Array.from(motions.flatMap((m) => Array.from(m.toArray()))), f64(weights)));
  }
  toArray(): Float64Array {
    return Float64Array.of(...this.real.toArray(), ...this.dual.toArray());
  }
  multiply(o: DualQuaternion): DualQuaternion {
    return DualQuaternion.fromArray(W.dualQuaternionMultiply(this.toArray(), o.toArray()));
  }
  inverse(): DualQuaternion {
    return DualQuaternion.fromArray(W.dualQuaternionInverse(this.toArray()));
  }
  normalized(): DualQuaternion {
    return DualQuaternion.fromArray(W.dualQuaternionNormalized(this.toArray()));
  }
  log(): DualQuaternion {
    return DualQuaternion.fromArray(W.dualQuaternionLog(this.toArray()));
  }
  exp(): DualQuaternion {
    return DualQuaternion.fromArray(W.dualQuaternionExp(this.toArray()));
  }
  /** The fraction `t` of a motion along its screw axis. */
  power(t: number): DualQuaternion {
    return DualQuaternion.fromArray(W.dualQuaternionPower(this.toArray(), t));
  }
  /** Screw interpolation between two motions. */
  sclerp(o: DualQuaternion, t: number): DualQuaternion {
    return DualQuaternion.fromArray(W.dualQuaternionSclerp(this.toArray(), o.toArray(), t));
  }
  rotation(): Quaternion {
    return Quaternion.fromArray(W.dualQuaternionRotation(this.toArray()));
  }
  translation(): Float64Array {
    return W.dualQuaternionTranslation(this.toArray());
  }
  /** The 4×4 matrix of a rigid motion. */
  toMatrix(): Matrix {
    return mat(W.dualQuaternionToMatrix(this.toArray()), 4, 4);
  }
  /** Move one position, or N packed positions. */
  transformPositions(points: VectorLike): Float64Array {
    return W.dualQuaternionTransformPositions(this.toArray(), f64(points));
  }
  transformLine(line: DualQuaternion): DualQuaternion {
    return DualQuaternion.fromArray(W.dualQuaternionTransformLine(this.toArray(), line.toArray()));
  }
  transformPlane(plane: DualQuaternion): DualQuaternion {
    return DualQuaternion.fromArray(W.dualQuaternionTransformPlane(this.toArray(), plane.toArray()));
  }
  screwParameters(): { axis: Float64Array; angle: number; pitch: number; point: Float64Array; distance: number } {
    const f = W.dualQuaternionScrewParameters(this.toArray());
    return { axis: f.slice(0, 3), angle: f[3], pitch: f[4], point: f.slice(5, 8), distance: f[8] };
  }
  /** Position of a point. */
  position(): Float64Array {
    return W.dualQuaternionPosition(this.toArray());
  }
  /** The line in which this plane meets another one. */
  meetPlane(o: DualQuaternion): DualQuaternion {
    return DualQuaternion.fromArray(W.dualQuaternionMeetPlanes(this.toArray(), o.toArray()));
  }
  /** The point in which this line meets a plane. */
  meetLineWithPlane(plane: DualQuaternion): DualQuaternion {
    return DualQuaternion.fromArray(W.dualQuaternionMeetLinePlane(this.toArray(), plane.toArray()));
  }
  /** The plane that contains this line and a point. */
  joinLineWithPoint(point: DualQuaternion): DualQuaternion {
    return DualQuaternion.fromArray(W.dualQuaternionJoinLinePoint(this.toArray(), point.toArray()));
  }
  /** Distance between flats; `kind` says what this object and `o` are. */
  distanceTo(o: DualQuaternion, kind: "point-point" | "point-line" | "point-plane" | "line-line"): number {
    return W.dualQuaternionDistance(kind, this.toArray(), o.toArray());
  }
}

/** One factor of a {@link MapSequence}. */
export type ElementaryMap =
  | { type: "rotation"; angle: number; u: Float64Array; v: Float64Array }
  | { type: "scaling"; factor: number; direction: Float64Array };

/** An ordered product of plane rotations and scalings along a direction (−1 is a reflection); the first is applied first. */
export class MapSequence extends Handle<W.WMapSequence> {
  /** Factor a rotation matrix into rotations in mutually orthogonal planes. */
  static rotations(matrix: MatrixLike, tolerance?: number): MapSequence {
    return MapSequence.factor("rotations", matrix, tolerance);
  }
  /** Factor an orthogonal matrix into plane rotations and at most one reflection. */
  static orthogonal(matrix: MatrixLike, tolerance?: number): MapSequence {
    return MapSequence.factor("orthogonal", matrix, tolerance);
  }
  /** Factor an orthogonal matrix into reflections. */
  static reflections(matrix: MatrixLike, tolerance?: number): MapSequence {
    return MapSequence.factor("reflections", matrix, tolerance);
  }
  /** Factor a matrix into directional scalings. */
  static scalings(matrix: MatrixLike): MapSequence {
    return MapSequence.factor("scalings", matrix);
  }
  private static factor(kind: string, matrix: MatrixLike, tolerance?: number): MapSequence {
    const M = Matrix.from(matrix);
    return new MapSequence(W.WMapSequence.factor(kind, M.data, M.rows, tolerance));
  }
  get dimension(): number {
    return this.raw.dimension();
  }
  get length(): number {
    return this.raw.count();
  }
  maps(): ElementaryMap[] {
    const n = this.dimension;
    return Array.from({ length: this.length }, (_, i) => {
      const f = this.raw.item(i);
      return f[0] === 0
        ? { type: "rotation", angle: f[1], u: f.slice(2, 2 + n), v: f.slice(2 + n) }
        : { type: "scaling", factor: f[1], direction: f.slice(2) };
    });
  }
  toMatrix(): Matrix {
    return mat(this.raw.toMatrix(), this.dimension, this.dimension);
  }
  inverse(): MapSequence {
    return new MapSequence(this.raw.inverse());
  }
  /** The same map with every rotation written as two reflections. */
  toReflections(): MapSequence {
    return new MapSequence(this.raw.toReflections());
  }
  /** The same orthogonal map with the fewest planes: at most n/2 rotations and one reflection. */
  reduced(): MapSequence {
    return new MapSequence(this.raw.reduced());
  }
}

/** The frame a fraction `t` of the way between two orthonormal frames (n×k), along the shortest rotation. */
export function interpolateOrthonormalFrames(a: MatrixLike, b: MatrixLike, t: number): Matrix {
  const A = Matrix.from(a);
  return mat(W.interpolateOrthonormalFrames(A.data, Matrix.from(b).data, A.rows, A.cols, t), A.rows, A.cols);
}

// ------------------------------------------------------------------------------------------
// Basis converters
/** Witt (null) basis ↔ orthonormal metric basis for signature (p, q). */
export class WittConverter extends Handle<W.WWittConverter> {
  static create(p: number, q: number): WittConverter {
    return new WittConverter(W.WWittConverter.create(p, q));
  }
  wittToMetricVector(v: VectorLike): Float64Array {
    return Float64Array.from(this.raw.wittToMetricVector(f64(v)));
  }
  metricToWittVector(v: VectorLike): Float64Array {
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

const policyArgs = (a: AntipodalPolicy | undefined): [string, Float64Array | undefined] =>
  a === undefined || a === "skip" ? ["skip", undefined] : a === "raise" ? ["raise", undefined] : ["fallback", f64(a as VectorLike)];

/**
 * Polar data of a batch of vectors x_k ∈ Rⁿ: |x|, θ = ∠(e, x̂) ∈ [0, π] and the unit plane vector b ⊥ e, so
 * that the polar rotation M = I + (c−1)(eeᵀ+bbᵀ) + s(beᵀ−ebᵀ) is the smallest rotation taking e to x̂. The
 * polar similitude v ↦ |x| M v is Dalal's scale-rotation |x| X^{−1/2} v X^{1/2}, X = e x̂.
 */
export class PolarDecomposition extends Handle<W.WPolarDecomposition> {
  get count(): number {
    return this.raw.count;
  }
  get dimensions(): number {
    return this.raw.dimensions;
  }
  get reference(): number {
    return this.raw.reference;
  }
  magnitudes(): Float64Array {
    return this.raw.magnitudes();
  }
  cosines(): Float64Array {
    return this.raw.cosines();
  }
  sines(): Float64Array {
    return this.raw.sines();
  }
  angles(): Float64Array {
    return this.raw.angles();
  }
  /** Plane vectors b, count×n row-major (zero rows where undefined). */
  planeVectors(): Float64Array {
    return this.raw.planeVectors();
  }
  /** {@link POLAR_REGULAR}, {@link POLAR_ZERO}, {@link POLAR_ALIGNED} or {@link POLAR_ANTIPODAL} per sample. */
  status(): Int8Array {
    return this.raw.status();
  }
  /** count×n×n row-major rotation matrices M_k (zero for samples that do not contribute). */
  rotationMatrices(antipodal?: AntipodalPolicy): Float64Array {
    return this.raw.rotationMatrices(...policyArgs(antipodal));
  }
  /** count×n×n similarity matrices |x_k| M_k. */
  similarityMatrices(antipodal?: AntipodalPolicy): Float64Array {
    return this.raw.similarityMatrices(...policyArgs(antipodal));
  }
  /** Reflection normals [m_k, e] (count×2×n; NuGA column order, e applied first), m = cos(θ/2)e + sin(θ/2)b. */
  reflectionNormals(antipodal?: AntipodalPolicy): Float64Array {
    return this.raw.reflectionNormals(...policyArgs(antipodal));
  }
  /** 1 where the sample contributes, 0 where it does not. */
  activeMask(antipodal?: AntipodalPolicy): Uint8Array {
    return this.raw.activeMask(...policyArgs(antipodal));
  }
  /** |x_k| R_{x_k}(v_k) for every sample; `v` is count×n packed, or one n-vector used for all samples. */
  scaleRotate(v: VectorLike, antipodal?: AntipodalPolicy): Float64Array {
    return this.raw.scaleRotate(f64(v), ...policyArgs(antipodal));
  }
  /** The polar similitudes as {@link Similitude} objects of a Euclidean space (`null` where undefined). */
  similitudes(space: Space, antipodal?: AntipodalPolicy): (Similitude | null)[] {
    const arr = this.raw.similitudes(space.raw, ...policyArgs(antipodal)) as (W.WSimilitude | null)[];
    return arr.map((h) => (h ? new Similitude(h) : null));
  }
}

/** Complex planar data: `re`/`im` are rows×cols (plane-major); `omegas` holds the frequencies of a spectrum. */
export interface PlanarArray {
  re: Float64Array;
  im: Float64Array;
  rows: number;
  cols: number;
  omegas: Float64Array;
}

const takeComplex = (w: W.WComplexArray): PlanarArray => {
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
  polarDecomposition(x: VectorLike, n: number, opts: PolarOptions = {}): PolarDecomposition {
    return new PolarDecomposition(W.signalsPolarDecomposition(f64(x), n, opts.reference ?? 0, opts.antipodalTolerance, opts.zeroTolerance));
  },
  /** One call: |x_k| R_{x_k}(v_k) for all k (`v` is T×n, or one n-vector). */
  scaleRotateBatch(x: VectorLike, v: VectorLike, n: number, opts: PolarOptions = {}): Float64Array {
    return W.signalsScaleRotateBatch(f64(x), f64(v), n, opts.reference ?? 0, ...policyArgs(opts.antipodal), opts.antipodalTolerance, opts.zeroTolerance);
  },
  /** One similitude per sample from k reflection normals each (T×k×n; the last normal is applied first). */
  mapByReflectionsBatch(normals: VectorLike, k: number, scaling: VectorLike | number, v: VectorLike, n: number): Float64Array {
    return W.signalsMapByReflectionsBatch(f64(normals), k, typeof scaling === "number" ? Float64Array.of(scaling) : f64(scaling), f64(v), n);
  },
  /** y_k = dt Σ_j S_j h_{k−j} for any matrix sequence S (T×n×n) — polar, TOP-wise or user-chosen similitudes. */
  matrixSequenceConvolve(s: VectorLike, h: VectorLike, n: number, dt = 1, method: ConvolutionMethod = "auto"): Float64Array {
    return W.signalsMatrixSequenceConvolve(f64(s), f64(h), n, dt, method);
  },
  /**
   * Dalal's VV convolution (4.29f), y_k = dt Σ_j |x_j| R_{x_j}(h_{k−j}), on the grid of x. `"direct"` costs
   * O(T·L·n); `"fft"` evaluates n² scalar convolutions by FFT, O(n²(T+L)log(T+L)); `"auto"` chooses.
   */
  vvConvolve(x: VectorLike, h: VectorLike, n: number, dt = 1, opts: PolarOptions & { method?: ConvolutionMethod } = {}): { y: Float64Array; zeroCount: number; antipodalCount: number; method: string } {
    const w = W.signalsVvConvolve(f64(x), f64(h), n, dt, opts.reference ?? 0, opts.method ?? "auto", ...policyArgs(opts.antipodal), opts.antipodalTolerance, opts.zeroTolerance);
    const out = { y: w.y(), zeroCount: w.zeroCount, antipodalCount: w.antipodalCount, method: w.method };
    w.free();
    return out;
  },
  /** The VV convolution at selected output indices only. */
  vvConvolveAt(x: VectorLike, h: VectorLike, n: number, dt: number, indices: ArrayLike<number>, opts: PolarOptions = {}): Float64Array {
    return W.signalsVvConvolveAt(f64(x), f64(h), n, dt, Uint32Array.from(indices), opts.reference ?? 0, ...policyArgs(opts.antipodal));
  },
  /** Dalal's canonical TOPs e_{2k−1}e_{2k}, packed ⌈n/2⌉×2×n (odd n: the last entry is the line (e_n, 0)). */
  canonicalPlanes(n: number): Float64Array {
    return W.signalsCanonicalPlanes(n);
  },
  /** Invariant planes (P×2×n) and rates of a bivector, from its decomposition into commuting blades. */
  invariantPlanes(b: Bivector): { planes: Float64Array; rates: Float64Array } {
    const w = W.signalsInvariantPlanes(b.raw);
    const out = { planes: w.planes(), rates: w.rates() };
    w.free();
    return out;
  },
  planarComponents(x: VectorLike, n: number, planes?: VectorLike): PlanarArray {
    return takeComplex(W.signalsPlanarComponents(f64(x), n, planes === undefined ? undefined : f64(planes)));
  },
  /** Planar spectra (D25 (5.19)) at arbitrary frequencies; canonical TOPs unless `planes` is given. */
  planarSpectra(x: VectorLike, n: number, dt: number, t0: number, omegas: VectorLike, planes?: VectorLike): PlanarArray {
    return takeComplex(W.signalsPlanarSpectra(f64(x), n, dt, t0, f64(omegas), planes === undefined ? undefined : f64(planes)));
  },
  /** Planar spectra on the DFT grid ω_q = 2πq/(T·dt) (FFT order), by FFT. */
  planarSpectraDft(x: VectorLike, n: number, dt: number, t0 = 0, planes?: VectorLike): PlanarArray {
    return takeComplex(W.signalsPlanarSpectraDft(f64(x), n, dt, t0, planes === undefined ? undefined : f64(planes)));
  },
  /** Inverse of {@link Signals.planarSpectraDft} (exact when the planes span Rⁿ). */
  planarInverseDft(re: VectorLike, im: VectorLike, samples: number, dt: number, t0: number, n: number, planes?: VectorLike): Float64Array {
    return W.signalsPlanarInverseDft(f64(re), f64(im), samples, dt, t0, planes === undefined ? undefined : f64(planes), n);
  },
  /** Dalal's sandwich transform (5.1) in the plane j = u ∧ w (`plane` = [u, w], 2n values): W×n vectors. */
  sandwichFourierTransform(x: VectorLike, n: number, dt: number, t0: number, plane: VectorLike, omegas: VectorLike): Float64Array {
    return W.signalsSandwichFourierTransform(f64(x), n, dt, t0, f64(plane), f64(omegas));
  },
};

// ==========================================================================================
// Symmetry-equivariant operators (Rust module `nuga::symmetry`, NuGApy `nuga.symmetry`)
// ==========================================================================================
/** Complex data: `re` and `im` are rows×cols, row-major. */
export interface ComplexArray {
  re: Float64Array;
  im: Float64Array;
  rows: number;
  cols: number;
}
export type ComplexLike = { re: VectorLike; im: VectorLike };

const plainComplex = (w: W.WComplexArray): ComplexArray => {
  const { re, im, rows, cols } = takeComplex(w);
  return { re, im, rows, cols };
};

/** Groups of {@link SymmetryGroup.named}; the argument is the number of phases, channels, planes or modes. */
export type SymmetryGroupName =
  | "cyclic-channel-shift"
  | "cyclic-phase-shift"
  | "quarter-turn"
  | "phasor-conjugation"
  | "cyclic-phase-shift-with-quarter-turn"
  | "cyclic-phase-shift-with-quarter-turn-and-conjugation"
  | "special-orthogonal"
  | "tops-torus"
  | "dihedral"
  | "dihedral-phase-shift"
  | "dihedral-phase-shift-with-quarter-turn"
  | "special-unitary"
  | "unitary";

/**
 * A compact group of real orthogonal matrices. Its average projects any operator on the operators that commute with
 * the group, and {@link rho} measures how far an operator is from that class.
 */
export class SymmetryGroup extends Handle<W.WSymmetryGroup> {
  static named(name: SymmetryGroupName, n: number): SymmetryGroup {
    return new SymmetryGroup(W.WSymmetryGroup.named(name, n));
  }
  /** The finite group generated by orthogonal matrices. */
  static finite(name: string, generators: MatrixLike[]): SymmetryGroup {
    const items = generators.map(Matrix.from);
    return new SymmetryGroup(W.WSymmetryGroup.finite(name, Float64Array.from(items.flatMap((m) => Array.from(m.data))), items[0]?.rows ?? 0));
  }
  /** This channel symmetry on signals of `period` samples, together with the time shifts when `timeShifts` is true. */
  onSignals(period: number, timeShifts = true): SymmetryGroup {
    return new SymmetryGroup(this.raw.onSignals(period, timeShifts));
  }
  get name(): string {
    return this.raw.name();
  }
  /** Size of the matrices that the group acts on. */
  get dimension(): number {
    return this.raw.dimension();
  }
  /** Orthogonal projection of an operator on the commuting operators. */
  average(a: MatrixLike): Matrix {
    return mat(this.raw.average(Matrix.from(a).data), this.dimension, this.dimension);
  }
  /** Relative distance ‖A − average(A)‖ / ‖A‖ from the commuting operators: 0 inside the class, at most 1. */
  rho(a: MatrixLike): number {
    return this.raw.rho(Matrix.from(a).data);
  }
  /** Orthonormal basis of the commuting operators. */
  commutantBasis(): Matrix[] {
    const d = this.dimension;
    const f = this.raw.commutantBasis();
    return Array.from({ length: f.length / (d * d) }, (_, i) => mat(f.slice(i * d * d, (i + 1) * d * d), d, d));
  }
  commutantDimension(): number {
    return this.raw.commutantDimension();
  }
  /** Schur type of an irreducible representation. */
  irreducibleType(): "real" | "complex" | "quaternionic" {
    return this.raw.irreducibleType() as "real" | "complex" | "quaternionic";
  }
  /** Lower bound of the smallest eigenvalue of ½(A + Aᵀ) from the group average of A. */
  certifyPassivity(a: MatrixLike): PassivityCertificate {
    const [margin, residual, frobeniusResidual, lowerBound] = this.raw.certifyPassivity(Matrix.from(a).data);
    return { margin, residual, frobeniusResidual, lowerBound, certified: lowerBound > 0 };
  }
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
export class HarmonicSpectrum extends Handle<W.WHarmonicSpectrum> {
  /**
   * @param x T×n samples (rows = time)
   * @param plane `"symmetry"` uses the fixed planes of the channel sequences, `"signal"` the plane of each harmonic
   */
  static analyze(x: MatrixLike, plane: "symmetry" | "signal" = "symmetry"): HarmonicSpectrum {
    const X = Matrix.from(x);
    const s = new HarmonicSpectrum(W.WHarmonicSpectrum.analyze(X.data, X.rows, X.cols, plane === "signal"));
    s.shape = [X.rows, X.cols];
    return s;
  }
  private shape: [number, number] = [0, 0];
  components(): HarmonicComponent[] {
    return Array.from({ length: this.raw.count() }, (_, i) => {
      const [harmonic, piece, size, sense] = this.raw.component(i);
      return { harmonic, piece: piece < 0 ? null : piece, size, kind: sense === 0 ? "line" : "circle", sense: sense as 1 | -1 | 0, phasor: plainComplex(this.raw.phasor(i)) };
    });
  }
  /** The signal (T×n) from its components. */
  reconstruct(): Matrix {
    return mat(this.raw.reconstruct(), ...this.shape);
  }
  /** Equal to the sum of squares of the signal. */
  energy(): number {
    return this.raw.energy();
  }
}

/** The linear time-periodic operator w = A∗z + e^{j2ω₀t} B∗conj(z), such as different gains on the d and q axes. */
export class RotatingFrameOperator extends Handle<W.WRotatingFrameOperator> {
  static fromDqGains(period: number, baseBin: number, dGain: number, qGain: number): RotatingFrameOperator {
    return new RotatingFrameOperator(W.WRotatingFrameOperator.fromDqGains(period, baseBin, dGain, qGain));
  }
  /** From the multipliers A(ν) and B(ν) in the rotating frame. */
  static fromMultipliers(baseBin: number, a: ComplexLike, b: ComplexLike): RotatingFrameOperator {
    return new RotatingFrameOperator(W.WRotatingFrameOperator.fromMultipliers(baseBin, f64(a.re), f64(a.im), f64(b.re), f64(b.im)));
  }
  /** Apply to T×columns complex samples. */
  apply(z: ComplexLike, columns = 1): ComplexArray {
    return plainComplex(this.raw.apply(f64(z.re), f64(z.im), columns));
  }
  /** Conjugate-linear share |B|/√(|A|² + |B|²) of the mirror pair through a bin. */
  pairRho(bin: number): number {
    return this.raw.pairRho(bin);
  }
  /** The bin 2ω₀ − m that bin m is coupled to. */
  mirrorBin(bin: number): number {
    return this.raw.mirrorBin(bin);
  }
  /** Smallest eigenvalue of the Hermitian part; the operator is passive when it is not negative. */
  passivityMargin(): number {
    return this.raw.passivityMargin();
  }
}

/** Transforms and operators of multichannel signals. A real signal is a T×n matrix (rows = time, columns = channels). */
export const Symmetry = {
  /** Symmetrical components q = Sₙᴴ u of n phase phasors. */
  sequenceAnalysis(u: ComplexLike): ComplexArray {
    return plainComplex(W.symmetrySequenceAnalysis(f64(u.re), f64(u.im)));
  },
  /** Inverse of {@link Symmetry.sequenceAnalysis}. */
  sequenceSynthesis(q: ComplexLike): ComplexArray {
    return plainComplex(W.symmetrySequenceSynthesis(f64(q.re), f64(q.im)));
  },
  /** Sequence × harmonic spectrum (n×T) of a real signal. */
  jointDft(x: MatrixLike): ComplexArray {
    const X = Matrix.from(x);
    return plainComplex(W.symmetryJointDft(X.data, X.rows, X.cols));
  },
  /** Inverse of {@link Symmetry.jointDft}. */
  inverseJointDft(s: ComplexArray): Matrix {
    return mat(W.symmetryInverseJointDft(s.re, s.im, s.rows, s.cols), s.cols, s.rows);
  },
  /** Periodic Hilbert transform of every channel. */
  hilbert(x: MatrixLike): Matrix {
    const X = Matrix.from(x);
    return mat(W.symmetryHilbert(X.data, X.rows, X.cols), X.rows, X.cols);
  },
  /** x + jHx of every channel. */
  analyticSignal(x: MatrixLike): ComplexArray {
    const X = Matrix.from(x);
    return plainComplex(W.symmetryAnalyticSignal(X.data, X.rows, X.cols));
  },
  /** Fractional power Fᵗ of the n-point unitary DFT matrix. */
  fractionalDft(n: number, t: number, alternativeBranch = false): ComplexArray {
    return plainComplex(W.symmetryFractionalDft(n, t, alternativeBranch));
  },
  /** Short-time DFT of every channel; row = frame · window length + bin. */
  stft(x: MatrixLike, window: VectorLike, hop: number, circular = true): ComplexArray {
    const X = Matrix.from(x);
    return plainComplex(W.symmetryStft(X.data, X.rows, X.cols, f64(window), hop, circular));
  },
  /** Circular components and ellipse of a complex amplitude, in the plane (p, q) or in its own plane. */
  polarization(z: ComplexLike, plane?: [VectorLike, VectorLike]): Polarization {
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
  steeredConvolution(kernel: MatrixLike, x: MatrixLike, part: "all" | "linear" | "nonlinear" = "all"): Matrix {
    const X = Matrix.from(x);
    return mat(W.symmetrySteeredConvolution(Matrix.from(kernel).data, X.data, X.rows, X.cols, part), X.rows, X.cols);
  },
  /** ρ of a 2n×2n phasor operator for every group of the cyclic symmetry ladder. */
  classify(a: MatrixLike): { name: string; classDimension: number; rho: number }[] {
    const A = Matrix.from(a);
    const f = W.symmetryClassify(A.data, A.rows / 2);
    return W.symmetryRungNames(A.rows / 2).map((name, i) => ({ name, classDimension: f[2 * i], rho: f[2 * i + 1] }));
  },
};
