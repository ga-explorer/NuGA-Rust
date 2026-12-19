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
  /** Factor a metric isometry matrix into reflections. */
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

// ------------------------------------------------------------------------------------------
// Dense Clifford algebra and basis converters
/** Multivector of Cl(p, q, r): 2^n coefficients, blade e_I at index bitmask(I). */
export class Multivector extends Handle<W.WMultivector> {
  static fromCoefficients(signature: [number, number, number?], coefficients: VectorLike): Multivector {
    const [p, q, r = 0] = signature;
    return new Multivector(W.WMultivector.fromCoefficients(p, q, r, f64(coefficients)));
  }
  static vector(signature: [number, number, number?], coordinates: VectorLike): Multivector {
    const [p, q, r = 0] = signature;
    return new Multivector(W.WMultivector.vector(p, q, r, f64(coordinates)));
  }
  get coefficients(): Float64Array {
    return Float64Array.from(this.raw.coefficients());
  }
  /** Geometric product. */
  gp(o: Multivector): Multivector {
    return new Multivector(this.raw.gp(o.raw));
  }
  /** Outer (wedge) product. */
  op(o: Multivector): Multivector {
    return new Multivector(this.raw.op(o.raw));
  }
  lc(o: Multivector): Multivector {
    return new Multivector(this.raw.lc(o.raw));
  }
  rc(o: Multivector): Multivector {
    return new Multivector(this.raw.rc(o.raw));
  }
  reverse(): Multivector {
    return new Multivector(this.raw.reverse());
  }
  inverse(): Multivector {
    return new Multivector(this.raw.inverse());
  }
  grade(k: number): Multivector {
    return new Multivector(this.raw.grade(k));
  }
  scalarProduct(o: Multivector): number {
    return this.raw.scalarProduct(o.raw);
  }
  toString(): string {
    return this.raw.toString();
  }
}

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
