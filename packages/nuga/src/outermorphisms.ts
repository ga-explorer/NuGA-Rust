/** Linear maps between spaces, affine maps, homographies and cameras of PGA, and their fits to measured points and lines. */
import * as W from "../wasm/nuga_wasm.js";
import { BivectorTangent, SubspaceTangent, VectorTangent } from "./calculus.js";
import { Bivector, Multivector, Pga, Similitude, Space, Subspace } from "./core.js";
import { Gaussian, lossCode, noiseOf, States, type CovarianceLike, type RobustLoss } from "./filtering.js";
import { f64, Handle, mat, Matrix, type MatrixLike, type VectorLike } from "./internal.js";
import { packed, type PointsLike } from "./modes.js";

/** The properties that {@link SpaceOutermorphism.classify} finds. The methods with the same names explain them. */
export type OutermorphismKind =
  | "zero" | "injective" | "surjective" | "invertible" | "automorphism" | "orientation_preserving" | "similarity" | "isometry" | "similitude"
  | "rotation" | "scaling" | "identity" | "projection" | "orthogonal_projection" | "involution" | "self_adjoint" | "skew_adjoint" | "normal";

const shaped = (m: MatrixLike, rows: number, cols: number): Float64Array => {
  const M = Matrix.from(m);
  if (M.rows !== rows || M.cols !== cols) throw new Error(`expected a ${rows}x${cols} matrix, got ${M.rows}x${M.cols}`);
  return M.data;
};
const square = (data: Float64Array): Matrix => {
  const n = Math.round(Math.sqrt(data.length));
  return mat(data, n, n);
};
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
export class SpaceOutermorphism extends Handle<W.WSpaceOutermorphism> {
  // ------------------------------------------------------------------------------------------- factories
  /** The map with a given matrix. Without an output space it maps the space to itself. */
  static fromMatrix(input: Space, matrix: MatrixLike, output: Space = input): SpaceOutermorphism {
    return new SpaceOutermorphism(W.WSpaceOutermorphism.fromMatrix(input.raw, output.raw, shaped(matrix, output.dimensions, input.dimensions)));
  }
  /** The map that takes some vectors to others, in the sense of least squares. */
  static fromFrames(input: Space, source: PointsLike, target: PointsLike, output: Space = input): SpaceOutermorphism {
    return new SpaceOutermorphism(W.WSpaceOutermorphism.fromFrames(input.raw, output.raw, packed(source), packed(target)));
  }
  static identity(space: Space, output: Space = space): SpaceOutermorphism {
    return SpaceOutermorphism.scaling(space, 1, output);
  }
  /** `x ↦ factor · x`. A blade of grade k is multiplied by `factorᵏ`. */
  static scaling(space: Space, factor: number, output: Space = space): SpaceOutermorphism {
    return new SpaceOutermorphism(W.WSpaceOutermorphism.scaling(space.raw, output.raw, factor));
  }
  /** The output coordinate i is the input coordinate `indices[i]`. */
  static coordinateSelection(input: Space, indices: number[], output: Space): SpaceOutermorphism {
    return new SpaceOutermorphism(W.WSpaceOutermorphism.coordinateSelection(input.raw, output.raw, Uint32Array.from(indices)));
  }
  /** The input coordinate i becomes the output coordinate `indices[i]`. The other ones are 0. */
  static coordinateEmbedding(input: Space, indices: number[], output: Space): SpaceOutermorphism {
    return new SpaceOutermorphism(W.WSpaceOutermorphism.coordinateEmbedding(input.raw, output.raw, Uint32Array.from(indices)));
  }
  static fromSimilitude(similitude: Similitude): SpaceOutermorphism {
    return new SpaceOutermorphism(W.WSpaceOutermorphism.fromSimilitude(similitude.raw));
  }
  /** The skew-adjoint operator `x ↦ B·x`. */
  static fromBivector(bivector: Bivector): SpaceOutermorphism {
    return new SpaceOutermorphism(W.WSpaceOutermorphism.fromBivector(bivector.raw));
  }
  /** The reflection `x - 2 (x·n)/(n·n) n` in the hyperplane with the normal n. */
  static hyperplaneReflection(space: Space, normal: VectorLike): SpaceOutermorphism {
    return new SpaceOutermorphism(W.WSpaceOutermorphism.ofHyperplane(space.raw, f64(normal), true));
  }
  /** The projection on the hyperplane with the normal n. */
  static hyperplaneProjection(space: Space, normal: VectorLike): SpaceOutermorphism {
    return new SpaceOutermorphism(W.WSpaceOutermorphism.ofHyperplane(space.raw, f64(normal), false));
  }
  static subspaceProjection(subspace: Subspace): SpaceOutermorphism {
    return new SpaceOutermorphism(W.WSpaceOutermorphism.ofSubspace(subspace.raw, 1));
  }
  static subspaceRejection(subspace: Subspace): SpaceOutermorphism {
    return new SpaceOutermorphism(W.WSpaceOutermorphism.ofSubspace(subspace.raw, 2));
  }
  /** The reflection in a subspace. It keeps the vectors of the subspace. */
  static subspaceReflection(subspace: Subspace): SpaceOutermorphism {
    return new SpaceOutermorphism(W.WSpaceOutermorphism.ofSubspace(subspace.raw, 3));
  }
  /**
   * A random map with given stretches, from the largest to the smallest one or in any other order. The other `n - k` stretches are 0. Both metrics must be
   * positive definite. The same seed gives the same map.
   */
  static randomWithSingularValues(seed: number, input: Space, singularValues: VectorLike, output: Space = input): SpaceOutermorphism {
    return new SpaceOutermorphism(W.WSpaceOutermorphism.randomWithSingularValues(seed, input.raw, output.raw, f64(singularValues)));
  }
  /**
   * The mean m of some invertible maps of a space, with `Σ wᵢ log(m⁻¹ fᵢ) = 0`. The mean of similitudes is a similitude.
   *
   * A change of coordinates and a map before or after all maps move the mean with them. The maps must be near enough to each other. If they are not, the
   * method throws.
   */
  static mean(maps: SpaceOutermorphism[], weights?: VectorLike): SpaceOutermorphism {
    return new SpaceOutermorphism(W.WSpaceOutermorphism.mean(maps.map((f) => f.raw.copy()), weights && f64(weights)));
  }
  /** An isometry from a small space with the dimension and the signature of a subspace, whose image is the subspace. */
  static subspaceEmbedding(subspace: Subspace): SpaceOutermorphism {
    return new SpaceOutermorphism(W.WSpaceOutermorphism.subspaceEmbedding(subspace.raw));
  }
  /** An isometry between two spaces with the same signature, such as the canonical and the Witt layout of CGA. */
  static changeOfCoordinates(input: Space, output: Space): SpaceOutermorphism {
    return new SpaceOutermorphism(W.WSpaceOutermorphism.changeOfCoordinates(input.raw, output.raw));
  }
  /** The reduced Clarke transform from n channels to the planes of some pairs k from 1, or of all pairs if none is given. */
  static clarkePlanes(n: number, ...pairs: number[]): SpaceOutermorphism {
    return new SpaceOutermorphism(W.WSpaceOutermorphism.clarkePlanes(n, Uint32Array.from(pairs)));
  }

  // ------------------------------------------------------------------------------------------ properties
  get inputSpace(): Space {
    return new Space(this.raw.inputSpace());
  }
  get outputSpace(): Space {
    return new Space(this.raw.outputSpace());
  }
  get matrix(): Matrix {
    return mat(this.raw.matrix(), this.raw.rows, this.raw.cols);
  }
  get rank(): number {
    return this.raw.rank;
  }
  /** The subspace that maps to 0. It is the scalar 1 if there is none. */
  kernel(): Subspace {
    return new Subspace(this.raw.kernel());
  }
  /** The subspace of all images. */
  image(): Subspace {
    return new Subspace(this.raw.image());
  }

  // -------------------------------------------------------------------------------------- classification
  /** All properties of the map in one step. The last six in the list of {@link OutermorphismKind} are only found for a map from a space to itself. */
  classify(): Set<OutermorphismKind> {
    return new Set(this.raw.classify().split(" ").filter((s) => s) as OutermorphismKind[]);
  }
  /** True if the map goes from a space to itself. */
  isOperator(): boolean {
    return this.raw.isOperator();
  }
  isInjective(): boolean {
    return this.raw.isInjective();
  }
  isSurjective(): boolean {
    return this.raw.isSurjective();
  }
  isInvertible(): boolean {
    return this.raw.isInvertible();
  }
  /** True if the map keeps all inner products. The spaces can have different dimensions. */
  isIsometry(): boolean {
    return this.raw.isIsometry();
  }
  /** True if the map keeps all inner products up to a common positive factor. */
  isSimilarity(): boolean {
    return this.raw.isSimilarity();
  }
  /** The factor of the lengths of a similarity, or undefined. */
  get similarityFactor(): number | undefined {
    return this.raw.similarityFactor();
  }
  /** True if the map is invertible and both spaces have the same metric. */
  isAutomorphism(): boolean {
    return this.raw.isAutomorphism();
  }
  /** True if {@link toSimilitude} works. */
  isSimilitude(): boolean {
    return this.raw.isSimilitude();
  }
  /** True for an isometry of a space with the determinant 1. */
  isRotation(): boolean {
    return this.raw.isRotation();
  }
  isOrientationPreserving(): boolean {
    return this.raw.isOrientationPreserving();
  }
  isZero(): boolean {
    return this.raw.isZero();
  }
  isScaling(): boolean {
    return this.raw.isScaling();
  }
  isIdentity(): boolean {
    return this.raw.isIdentity();
  }
  isProjection(): boolean {
    return this.raw.isProjection();
  }
  isOrthogonalProjection(): boolean {
    return this.raw.isOrthogonalProjection();
  }
  isInvolution(): boolean {
    return this.raw.isInvolution();
  }
  isSelfAdjoint(): boolean {
    return this.raw.isSelfAdjoint();
  }
  isSkewAdjoint(): boolean {
    return this.raw.isSkewAdjoint();
  }
  /** True if the map commutes with its adjoint. */
  isNormal(): boolean {
    return this.raw.isOperator() && this.raw.isNormal();
  }
  /** The smallest `k ≤ maxOrder` for which k applications of the map give the identity, or undefined. */
  getOrder(maxOrder = 120): number | undefined {
    return this.raw.getOrder(maxOrder);
  }
  /** True if some number of applications, up to 120, gives the identity. */
  isFiniteOrder(): boolean {
    return this.raw.isOperator() && this.raw.isFiniteOrder();
  }
  /** The similitude with the same matrix. It throws if there is none. Both spaces need the same metric matrix, but not the same family. */
  toSimilitude(): Similitude {
    return new Similitude(this.raw.toSimilitude());
  }
  /** The similitude with the smallest error over an orthonormal basis. */
  nearestSimilitude(): Similitude {
    return new Similitude(this.raw.nearestSimilitude());
  }

  // ------------------------------------------------------------------------- determinants and invariants
  determinant(): number {
    return this.raw.determinant();
  }
  /** The sign of the determinant and the logarithm of its absolute value, which cannot overflow. */
  signAndLogDeterminant(): { sign: number; log: number } {
    const [sign, log] = this.raw.signAndLogDeterminant();
    return { sign, log };
  }
  /** The map with the matrix `adj(A)`, which also exists for a singular map. */
  adjugate(): SpaceOutermorphism {
    return new SpaceOutermorphism(this.raw.adjugate());
  }
  /** The factor of the metric volume in a subspace, or in the whole input space. */
  volumeFactor(subspace?: Subspace): number {
    return subspace ? this.raw.volumeFactorOf(subspace.raw) : this.raw.volumeFactor();
  }
  trace(): number {
    return this.raw.trace();
  }
  /** The traces of the map on the k-vectors for `k = 0, …, n`: 1, the trace, …, the determinant. */
  characteristicCoefficients(): Float64Array {
    return this.raw.characteristicCoefficients();
  }
  /** The self-adjoint part. */
  symmetricPart(): SpaceOutermorphism {
    return new SpaceOutermorphism(this.raw.symmetricPart());
  }
  /** The part `x ↦ B·x`. */
  skewPart(): SpaceOutermorphism {
    return new SpaceOutermorphism(this.raw.skewPart());
  }
  /** The bivector B of {@link skewPart}. */
  skewBivector(): Bivector {
    return new Bivector(this.raw.skewBivector());
  }
  /** The matrix of the map on k-vectors, with the basis blades in the order of ascending bit masks. */
  compoundMatrix(grade: number): Matrix {
    const choose = (n: number) => Array.from({ length: Math.min(grade, n) }, (_, i) => (n - i) / (i + 1)).reduce((a, b) => a * b, grade > n ? 0 : 1);
    return mat(this.raw.compoundMatrix(grade), Math.round(choose(this.raw.rows)), Math.round(choose(this.raw.cols)));
  }
  /** The subspaces that the map keeps, by eigenvalue. A complex pair has one real subspace. */
  invariantEigenspaces(): { re: number; im: number; subspace: Subspace }[] {
    const flat = this.raw.invariantEigenspaces() as unknown[];
    const out = [];
    for (let i = 0; i < flat.length; i += 3) out.push({ re: flat[i] as number, im: flat[i + 1] as number, subspace: new Subspace(flat[i + 2] as W.WSubspace) });
    return out;
  }

  // -------------------------------------------------------------------------------------- decompositions
  /** The principal directions and stretches. Both metrics must be positive definite. */
  singularValueDecomposition(): OutermorphismSvd {
    return new OutermorphismSvd(this.raw.svd(), this.raw.rows, this.raw.cols);
  }
  /**
   * The parts `f = isometry ∘ stretch = outputStretch ∘ isometry`. They exist for every map between spaces with positive definite metrics. For other
   * metrics the map must be invertible, and the parts need not exist: the method throws then.
   */
  polarDecomposition(): { isometry: SpaceOutermorphism; stretch: SpaceOutermorphism; outputStretch: SpaceOutermorphism } {
    const p = this.raw.polar();
    const [isometry, stretch, outputStretch] = [p.isometry(), p.stretch(), p.outputStretch()].map((f) => new SpaceOutermorphism(f));
    p.free();
    return { isometry, stretch, outputStretch };
  }
  /** The largest factor by which the map stretches a vector. */
  norm(): number {
    return this.raw.norm();
  }
  /** The ratio of the largest and the smallest gain for k-blades. It is 1 for the full grade, and infinite for a singular map. */
  conditionNumber(grade = 1): number {
    return grade === 1 ? this.raw.conditionNumber() : this.raw.conditionNumberOfGrade(grade);
  }
  /** The norm of the logarithms of the stretches. It is 0 for an isometry, infinite for a singular map, and equal for a map and its inverse. */
  distanceToIsometry(): number {
    return this.raw.distanceToIsometry();
  }
  /** The map `f / |det f|^(1/n)`, which keeps the size of volumes (the isochoric part). */
  volumePreservingPart(): SpaceOutermorphism {
    return new SpaceOutermorphism(this.raw.volumePreservingPart());
  }
  /**
   * The parts `f = boost ∘ rotation` of a Lorentz transformation for an observer with a timelike velocity u. The rotation keeps u, and the boost acts in the
   * plane of u and `f(u)`. The transformation must keep the direction of time.
   */
  boostAndRotation(observer: VectorLike): BoostAndRotation {
    const p = this.raw.boostAndRotation(f64(observer));
    const parts = {
      observer: p.observer(), boost: new SpaceOutermorphism(p.boost()), rotation: new SpaceOutermorphism(p.rotation()),
      rapidity: p.rapidity, velocity: p.velocity(), bivector: new Bivector(p.bivector()),
    };
    p.free();
    return parts;
  }
  /** The nearest map whose image has at most `rank` dimensions. */
  lowRankApproximation(rank: number): SpaceOutermorphism {
    return new SpaceOutermorphism(this.raw.lowRankApproximation(rank));
  }
  /** The map that takes y to the shortest x for which `f(x)` is as near as possible to y. `rank` keeps only the largest stretches. */
  pseudoinverse(rank?: number): SpaceOutermorphism {
    return new SpaceOutermorphism(this.raw.pseudoinverse(rank));
  }
  /** The map limited to a subspace of the input space, of the output space or of both, in coordinates of {@link subspaceEmbedding}. */
  restrict(input?: Subspace, output?: Subspace): SpaceOutermorphism {
    const f = input ? new SpaceOutermorphism(this.raw.restrictInput(input.raw)) : this;
    return output ? new SpaceOutermorphism(f.raw.restrictOutput(output.raw)) : f;
  }
  /** The map `(x, y) ↦ (f(x), g(y))`. The spaces are needed if they are not Euclidean. */
  directSum(other: SpaceOutermorphism, input?: Space, output?: Space): SpaceOutermorphism {
    const own = (s?: Space) => s && SpaceOutermorphism.identity(s).raw.inputSpace();
    return new SpaceOutermorphism(W.WSpaceOutermorphism.directSum(this.raw, other.raw, own(input), own(output)));
  }

  // ------------------------------------------------------------------------------------------ operations
  /** The image of a vector, a blade, a bivector, a multivector or an object with rates. */
  map<T extends Mappable>(x: T): T extends VectorLike ? Float64Array : T;
  map(x: Mappable): unknown {
    const raw = this.raw;
    if (x instanceof Subspace) return new Subspace(raw.mapSubspace(x.raw));
    if (x instanceof Bivector) return new Bivector(raw.mapBivector(x.raw));
    if (x instanceof Multivector) return new Multivector(raw.mapMultivector(x.raw));
    if (x instanceof VectorTangent) return new VectorTangent(raw.mapVectorTangent(x.raw), this.outputSpace);
    if (x instanceof SubspaceTangent) return new SubspaceTangent(raw.mapSubspaceTangent(x.raw), this.outputSpace);
    if (x instanceof BivectorTangent) return new BivectorTangent(raw.mapBivectorTangent(x.raw), this.outputSpace);
    if (x.length !== raw.cols) throw new Error(`expected a vector with ${raw.cols} coordinates`);
    return raw.mapVectors(f64(x));
  }
  /** The x with `f(x) = y`. It is more accurate than the map {@link inverse}, above all in the residual. */
  solve(y: VectorLike): Float64Array {
    if (y.length !== this.raw.rows) throw new Error(`expected a vector with ${this.raw.rows} coordinates`);
    return this.raw.solve(f64(y));
  }
  /** The solutions for many vectors in one packed array. */
  solveMany(vectors: PointsLike): Float64Array {
    return this.raw.solve(packed(vectors));
  }
  /** The shortest x for which `f(x)` is as near as possible to y, for one vector or for many in one packed array. */
  solveLeastSquares(y: PointsLike): Float64Array {
    return this.raw.solveLeastSquares(packed(y));
  }
  /** The images of many vectors in one packed array. */
  mapVectors(vectors: PointsLike): Float64Array {
    return this.raw.mapVectors(packed(vectors));
  }
  /** The normal of the image of a hyperplane. */
  mapHyperplaneNormal(normal: VectorLike): Float64Array {
    return this.raw.mapHyperplaneNormal(f64(normal));
  }
  /** The dual blade of the image of a subspace that is given by its dual blade (IPNS). */
  mapDualSubspace(dual: Subspace): Subspace {
    return new Subspace(this.raw.mapDualSubspace(dual.raw));
  }
  /** The subspace of all x whose image lies in a given subspace of the output space. */
  pullBack(subspace: Subspace): Subspace {
    return new Subspace(this.raw.pullBack(subspace.raw));
  }
  /** The map "first `first`, then this one". */
  compose(first: SpaceOutermorphism): SpaceOutermorphism {
    return new SpaceOutermorphism(this.raw.compose(first.raw));
  }
  /** The map `c ∘ f ∘ c⁻¹`: the same operator after a change of coordinates c. */
  conjugateBy(change: SpaceOutermorphism): SpaceOutermorphism {
    return new SpaceOutermorphism(this.raw.conjugateBy(change.raw));
  }
  inverse(): SpaceOutermorphism {
    return new SpaceOutermorphism(this.raw.inverse());
  }
  /** The map with the matrix `Aᵀ`. It uses no metric. */
  transpose(): SpaceOutermorphism {
    return new SpaceOutermorphism(this.raw.transpose());
  }
  /** The map `f̄` with `f(X)·Y = X·f̄(Y)`. The metric of the input space must not be degenerate. */
  adjoint(): SpaceOutermorphism {
    return new SpaceOutermorphism(this.raw.adjoint());
  }
  inverseTranspose(): SpaceOutermorphism {
    return new SpaceOutermorphism(this.raw.inverseTranspose());
  }
  inverseAdjoint(): SpaceOutermorphism {
    return new SpaceOutermorphism(this.raw.inverseAdjoint());
  }
  /** The map applied `exponent` times. A negative exponent needs an inverse. */
  power(exponent: number): SpaceOutermorphism {
    if (!Number.isInteger(exponent)) return this.fractionalPower(exponent);
    return new SpaceOutermorphism(this.raw.power(exponent));
  }
  /** The map `exp(p log f)`. */
  fractionalPower(exponent: number): SpaceOutermorphism {
    return new SpaceOutermorphism(this.raw.fractionalPower(exponent));
  }
  /** The derivation D with `exp(D) = f`. It throws if a real eigenvalue is negative or 0, except for a rotation by 180°. */
  log(): OuterDerivation {
    return new OuterDerivation(this.raw.log());
  }
  /** The map `f exp(t log(f⁻¹ g))`, which is this one at `t = 0` and the other one at `t = 1`. */
  interpolate(other: SpaceOutermorphism, t: number): SpaceOutermorphism {
    return new SpaceOutermorphism(this.raw.interpolate(other.raw, t));
  }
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
export class OutermorphismSvd extends Handle<W.WOutermorphismSvd> {
  /** The stretches, from the largest to the smallest one. */
  readonly singularValues: Float64Array;
  /** The columns are the vectors v_i of the input space. */
  readonly inputVectors: Matrix;
  /** The columns are the vectors u_i of the output space. */
  readonly outputVectors: Matrix;
  /** @internal */
  constructor(raw: W.WOutermorphismSvd, rows: number, cols: number) {
    super(raw);
    this.singularValues = raw.singularValues();
    const k = this.singularValues.length;
    this.inputVectors = mat(raw.inputVectors(), cols, k);
    this.outputVectors = mat(raw.outputVectors(), rows, k);
  }
  get rank(): number {
    return this.raw.rank;
  }
  /** The largest factor for the volume of a k-blade: a length for 1, an area for 2, and so on. */
  largestGain(grade = 1): number {
    return this.raw.largestGain(grade);
  }
  /** The smallest factor for the volume of a k-blade. It is 0 if some k-blade maps to 0. */
  smallestGain(grade = 1): number {
    return this.raw.smallestGain(grade);
  }
  /** The unit k-blade of the input space that grows most. */
  inputSubspace(grade: number): Subspace {
    return new Subspace(this.raw.inputSubspace(grade));
  }
  /** The direction of the image of {@link inputSubspace}. */
  outputSubspace(grade: number): Subspace {
    return new Subspace(this.raw.outputSubspace(grade));
  }
}

/**
 * The extension `D(a ∧ b) = D(a) ∧ b + a ∧ D(b)` of a linear operator: the velocity of a flow. If vectors move by `x' = D x`, every blade, bivector
 * and multivector X moves by `X' = D(X)`, and {@link exp} moves them by a time.
 */
export class OuterDerivation extends Handle<W.WOuterDerivation> {
  static fromMatrix(space: Space, matrix: MatrixLike): OuterDerivation {
    return new OuterDerivation(W.WOuterDerivation.fromMatrix(space.raw, shaped(matrix, space.dimensions, space.dimensions)));
  }
  /** The derivation `x ↦ B·x`, whose flow is a rotation. */
  static fromBivector(bivector: Bivector): OuterDerivation {
    return new OuterDerivation(W.WOuterDerivation.fromBivector(bivector.raw));
  }
  /**
   * The flow from `start` to `end` of a derivation that depends on the time, by the Magnus expansion with an error of fourth order in the size of the
   * steps. `f' = D(t) f` keeps its properties in every step: if all D(t) generate isometries, the flow is an isometry.
   */
  static magnusExp(rate: (time: number) => OuterDerivation, start: number, end: number, steps: number): SpaceOutermorphism {
    return new SpaceOutermorphism(W.WOuterDerivation.magnusExp((t: number) => rate(t).raw.copy(), start, end, steps));
  }
  /** The flow for a derivation that is known at some times. Between them it is a cubic polynomial through the four nearest samples. */
  static magnusExpOfSamples(times: VectorLike, samples: OuterDerivation[]): SpaceOutermorphism {
    return new SpaceOutermorphism(W.WOuterDerivation.magnusExpOfSamples(f64(times), samples.map((d) => d.raw.copy())));
  }
  get space(): Space {
    return new Space(this.raw.space());
  }
  get matrix(): Matrix {
    return square(this.raw.matrix());
  }
  /** The outermorphism of the same operator. It has the same effect on vectors but not on other objects. */
  toOutermorphism(): SpaceOutermorphism {
    return new SpaceOutermorphism(this.raw.toOutermorphism());
  }
  mapVector(vector: VectorLike): Float64Array {
    return this.toOutermorphism().map(vector);
  }
  mapBivector(bivector: Bivector): Bivector {
    return new Bivector(this.raw.mapBivector(bivector.raw));
  }
  mapMultivector(multivector: Multivector): Multivector {
    return new Multivector(this.raw.mapMultivector(multivector.raw));
  }
  /** A blade with its rate `D(B)`. */
  rateOf(subspace: Subspace): SubspaceTangent {
    return new SubspaceTangent(this.raw.rateOf(subspace.raw), this.space);
  }
  /** The flow `exp(t D)`, which moves every object by the time t. */
  exp(time = 1): SpaceOutermorphism {
    return new SpaceOutermorphism(this.raw.exp(time));
  }
  /** The derivation `D E - E D`. */
  commutator(other: OuterDerivation): OuterDerivation {
    return new OuterDerivation(this.raw.commutator(other.raw));
  }
  add(other: OuterDerivation): OuterDerivation {
    return new OuterDerivation(this.raw.add(other.raw));
  }
  sub(other: OuterDerivation): OuterDerivation {
    return this.add(other.times(-1));
  }
  times(factor: number): OuterDerivation {
    return new OuterDerivation(this.raw.times(factor));
  }
  /** The relative rate of the volume. */
  trace(): number {
    return this.raw.trace();
  }
  /** The self-adjoint part, which changes lengths and angles (the rate of strain). */
  symmetricPart(): OuterDerivation {
    return new OuterDerivation(this.raw.symmetricPart());
  }
  /** The bivector of the skew-adjoint part, which is the angular velocity. */
  skewBivector(): Bivector {
    return new Bivector(this.raw.skewBivector());
  }
  /** True if the flow keeps all inner products. */
  generatesIsometries(): boolean {
    return this.raw.generatesIsometries();
  }
  compoundMatrix(grade: number): Matrix {
    return square(this.raw.compoundMatrix(grade));
  }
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
export class ProjectiveMap extends Handle<W.WProjectiveMap> {
  /** The map `x ↦ L x + t`. L need not be invertible or square. */
  static affine(space: Pga, linear?: MatrixLike, translation?: VectorLike, output?: Pga): ProjectiveMap {
    const L = linear && Matrix.from(linear);
    const target = output ?? (L && L.rows !== L.cols ? Pga.create(L.rows) : space);
    return new ProjectiveMap(W.WProjectiveMap.affine(space.raw, L?.data, translation && f64(translation), target.raw));
  }
  /** The map of a motor, which can be combined with a camera or an affine map. */
  static fromMotor(space: Pga, motor: Similitude): ProjectiveMap {
    return new ProjectiveMap(W.WProjectiveMap.ofMotor(space.raw, motor.raw));
  }
  /** The map `(x, 1) ↦ H (x, 1)` of homogeneous coordinates, for an invertible matrix H. */
  static homography(space: Pga, matrix: MatrixLike, output: Pga = space): ProjectiveMap {
    return new ProjectiveMap(W.WProjectiveMap.homography(space.raw, Matrix.from(matrix).data, output.raw));
  }
  /** The camera `(u, 1) ∝ K (R x + t)`. R and t take the coordinates of the world to those of the camera, which looks along its last axis. */
  static pinholeCamera(space: Pga, calibration: MatrixLike, rotation?: MatrixLike, translation?: VectorLike): ProjectiveMap {
    return new ProjectiveMap(
      W.WProjectiveMap.camera(space.raw, Matrix.from(calibration).data, rotation && Matrix.from(rotation).data, translation && f64(translation)),
    );
  }
  get inputSpace(): Pga {
    return new Pga(this.raw.inputSpace());
  }
  get outputSpace(): Pga {
    return new Pga(this.raw.outputSpace());
  }
  get matrix(): Matrix {
    return mat(this.raw.matrix(), this.raw.rows, this.raw.cols);
  }
  /** The map of the dual form, whose vectors are homogeneous points. */
  get outermorphism(): SpaceOutermorphism {
    return new SpaceOutermorphism(this.raw.outermorphism());
  }
  /** True if finite points have finite images. */
  get isAffine(): boolean {
    return this.raw.isAffine;
  }
  mapPoint(point: VectorLike): Float64Array {
    return this.raw.mapPoints(f64(point));
  }
  /** The images of many points in one packed array. */
  mapPoints(points: PointsLike): Float64Array {
    return this.raw.mapPoints(packed(points));
  }
  /** The last homogeneous coordinate of the image of each point. A camera sees a point if its depth is positive. */
  depths(points: PointsLike): Float64Array {
    return this.raw.depths(packed(points));
  }
  /** The image of a point, line or other flat, whose vectors are planes. */
  mapFlat(flat: Subspace): Subspace;
  mapFlat(flat: SubspaceTangent): SubspaceTangent;
  mapFlat(flat: Subspace | SubspaceTangent): Subspace | SubspaceTangent {
    if (flat instanceof SubspaceTangent) return new SubspaceTangent(this.raw.mapFlatTangent(flat.raw), this.outputSpace.galileanSpace());
    return new Subspace(this.raw.mapFlat(flat.raw));
  }
  /** The image of a flat in the dual form, whose vectors are points. */
  mapDualFlat(flat: Subspace): Subspace {
    return new Subspace(this.raw.mapDualFlat(flat.raw));
  }
  /** All points whose image lies in a flat: the line of sight of an image point, or the plane of an image line. */
  pullBackFlat(flat: Subspace): Subspace {
    return new Subspace(this.raw.pullBackFlat(flat.raw));
  }
  pullBackDualFlat(flat: Subspace): Subspace {
    return new Subspace(this.raw.pullBackDualFlat(flat.raw));
  }
  /** The centre of a camera. */
  center(): Float64Array {
    return this.raw.center();
  }
  /** The matrix L of an affine map, as a map between the Euclidean spaces. Its stretches and its polar decomposition exist. */
  linearPart(): SpaceOutermorphism {
    return new SpaceOutermorphism(this.raw.linearPart());
  }
  /** The calibration, rotation and translation of a camera, for example of a fitted one. */
  cameraParameters(): CameraParameters {
    const [data, n] = [this.raw.cameraParameters(), this.raw.rows];
    return { calibration: mat(data.slice(0, n * n), n, n), rotation: mat(data.slice(n * n, 2 * n * n), n, n), translation: data.slice(2 * n * n) };
  }
  /** The motor with the same effect on points, or undefined if the map is not a rigid motion or reflection. */
  tryToMotor(): Similitude | undefined {
    const m = this.raw.tryToMotor();
    return m && new Similitude(m);
  }
  /** The affine map between this one at `t = 0` and another one at `t = 1`. */
  interpolate(other: ProjectiveMap, t: number): ProjectiveMap {
    return new ProjectiveMap(this.raw.interpolate(other.raw, t));
  }
  /** The map "first `first`, then this one". */
  compose(first: ProjectiveMap): ProjectiveMap {
    return new ProjectiveMap(this.raw.compose(first.raw));
  }
  inverse(): ProjectiveMap {
    return new ProjectiveMap(this.raw.inverse());
  }
}

// ------------------------------------------------------------------------------------------------------- fits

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
  sourceLines?: { starts: PointsLike; ends: PointsLike };
  targetLines?: { starts: PointsLike; ends: PointsLike };
  lineWeights?: VectorLike;
}

const optionsOf = (o: MapFitOptions): W.WMapFitOptions =>
  new W.WMapFitOptions(lossCode(o.loss), o.standardDeviation, o.startCount ?? 200, o.maxIterations ?? 100, o.tolerance ?? 1e-10);
const resultOf = <M>(r: W.WMapFitResult, map: M, output: Space): MapFitResult<M> => {
  const holder = new Fitted(r);
  return {
    map, covariance: square(r.covariance()), residuals: r.residuals(), lineResiduals: r.lineResiduals(), weights: r.weights(),
    standardDeviation: r.standardDeviation, error: r.error, isConverged: r.isConverged, iterations: r.iterations,
    pointCovariance: (point) => square(holder.raw.pointCovariance(f64(point))),
    subspaceCovariance: (subspace, covariance = 0) => {
      const g = holder.raw.subspaceCovariance(subspace.raw, noiseOf(covariance));
      return Gaussian.of(States.of(g.states(), output), g);
    },
  };
};
/** Frees the memory of a result when nothing uses it. */
class Fitted extends Handle<W.WMapFitResult> {}

/** Least-squares fits of linear maps, affine maps, homographies and cameras. The errors are distances in the output space. */
export const MapFit = {
  /** The linear map that takes some vectors to others. */
  linear(input: Space, source: PointsLike, target: PointsLike, options: MapFitOptions = {}, output: Space = input): MapFitResult<SpaceOutermorphism> {
    const o = optionsOf(options);
    const r = o.fitLinear(input.raw, output.raw, packed(source), packed(target), options.weights && f64(options.weights));
    o.free();
    return resultOf(r, new SpaceOutermorphism(r.linearMap()!), output);
  },
  /** The homography between two spaces with the same dimension, or the camera if the output space has one dimension less. */
  projective(input: Pga, data: MapFitData, options: MapFitOptions = {}, output: Pga = input): MapFitResult<ProjectiveMap> {
    return fitProjective(input, data, options, output, false);
  },
  /** The camera that maps a space to one with one dimension less. */
  camera(input: Pga, data: MapFitData, options: MapFitOptions = {}): MapFitResult<ProjectiveMap> {
    return fitProjective(input, data, options, Pga.create(input.galileanSpace().dimensions - 2), false);
  },
  /** The affine map between any two spaces. */
  affine(input: Pga, data: MapFitData, options: MapFitOptions = {}, output: Pga = input): MapFitResult<ProjectiveMap> {
    return fitProjective(input, data, options, output, true);
  },
};
const fitProjective = (input: Pga, data: MapFitData, options: MapFitOptions, output: Pga, isAffine: boolean): MapFitResult<ProjectiveMap> => {
  const o = optionsOf(options);
  const flat = (p?: PointsLike) => (p ? packed(p) : new Float64Array(0));
  const r = o.fitProjective(
    input.raw, output.raw, isAffine, flat(data.source), flat(data.target), flat(data.sourceLines?.starts), flat(data.sourceLines?.ends),
    flat(data.targetLines?.starts), flat(data.targetLines?.ends), options.weights && f64(options.weights), data.lineWeights && f64(data.lineWeights),
  );
  o.free();
  const map = new ProjectiveMap(r.projectiveMap()!);
  return resultOf(r, map, map.outermorphism.outputSpace);
};
