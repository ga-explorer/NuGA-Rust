/** Bilinear forms (inertias, stiffnesses, weights and other numbers that are linear in two vectors), alternating forms and differential forms. */
import * as W from "../wasm/nuga_wasm.js";
import { MultivectorJet, ScalarJet, wrap, type MultivectorFunction } from "./calculus.js";
import { Bivector, GeometricAlgebra, Multivector, Space, Subspace } from "./core.js";
import { adaptive, coordinates, estimate, orders, type AdaptiveOptions, type IntegralEstimate, type IntegrationDomain, type Order } from "./integration.js";
import { f64, Handle, mat, Matrix, type MatrixLike, type VectorLike } from "./internal.js";
import { SpaceOutermorphism } from "./outermorphisms.js";

/**
 * A number `b(x, y) = xᵀ B y` for two vectors, linear in both.
 *
 * A form belongs to a space, but its values do not depend on the metric. So it works in every space, including the degenerate ones of PGA. The metric matters
 * only for the conversions to operators and bivectors, and for the principal axes.
 *
 * ```ts
 * // Two equal masses between three equal springs
 * const space = Space.euclidean(2);
 * const stiffness = BilinearForm.fromMatrix(space, [[2, -1], [-1, 2]]);
 * stiffness.principalAxes(BilinearForm.fromMetric(space)).values;   // the squares of the angular frequencies: 1, 3
 * ```
 */
export class BilinearForm extends Handle<W.WBilinearForm> {
  /** The form `xᵀ B y`. The numbers of B are `b(eᵢ, eⱼ)`. */
  static fromMatrix(space: Space, matrix: MatrixLike): BilinearForm {
    const [M, n] = [Matrix.from(matrix), space.dimensions];
    if (M.rows !== n || M.cols !== n) throw new Error(`expected a ${n}x${n} matrix, got ${M.rows}x${M.cols}`);
    return new BilinearForm(W.WBilinearForm.fromMatrix(space.raw, M.data));
  }
  /** The inner product of the space. */
  static fromMetric(space: Space): BilinearForm {
    return new BilinearForm(W.WBilinearForm.fromMetric(space.raw));
  }
  /** The form `⟨x, f(y)⟩` of an operator. It is symmetric if f is self-adjoint. */
  static fromOperator(f: SpaceOutermorphism): BilinearForm {
    return new BilinearForm(W.WBilinearForm.fromOperator(f.raw));
  }
  /** The skew form `⟨x, B·y⟩` of a bivector B. */
  static fromBivector(bivector: Bivector): BilinearForm {
    return new BilinearForm(W.WBilinearForm.fromBivector(bivector.raw));
  }
  get space(): Space {
    return new Space(this.raw.space());
  }
  get matrix(): Matrix {
    const data = this.raw.matrix();
    const n = Math.round(Math.sqrt(data.length));
    return mat(data, n, n);
  }

  // --------------------------------------------------------------------------------------------- values
  /** `b(x, y)`. */
  evaluate(x: VectorLike, y: VectorLike): number {
    return this.raw.evaluate(f64(x), f64(y));
  }
  /** `b(x, x)`. Only the symmetric part contributes. */
  quadratic(x: VectorLike): number {
    return this.evaluate(x, x);
  }
  /** The matrix of all `b(xᵢ, yⱼ)` for the columns of two matrices. */
  evaluateMany(x: MatrixLike, y: MatrixLike): Matrix {
    const [X, Y] = [Matrix.from(x), Matrix.from(y)];
    return mat(this.raw.evaluateMany(X.data, Y.data), X.cols, Y.cols);
  }
  /**
   * The extension to blades of the same grade: the determinant of the numbers `b(xᵢ, yⱼ)` for `x₁ ∧ … ∧ xₖ` and `y₁ ∧ … ∧ yₖ`. It is 0 for different grades.
   * For the metric, the value of two equal blades is the square of their volume.
   */
  evaluateBlades(x: Subspace, y: Subspace): number {
    return this.raw.evaluateBlades(x.raw, y.raw);
  }
  /** The matrix of {@link evaluateBlades} for the basis blades of a grade, in the order of ascending bit masks. */
  compoundMatrix(grade: number): Matrix {
    const data = this.raw.compoundMatrix(grade);
    const n = Math.round(Math.sqrt(data.length));
    return mat(data, n, n);
  }

  // -------------------------------------------------------------------------------------- sums and parts
  add(other: BilinearForm): BilinearForm {
    return new BilinearForm(this.raw.add(other.raw));
  }
  sub(other: BilinearForm): BilinearForm {
    return this.add(other.times(-1));
  }
  times(factor: number): BilinearForm {
    return new BilinearForm(this.raw.times(factor));
  }
  /** The form `b(y, x)`. */
  transpose(): BilinearForm {
    return new BilinearForm(this.raw.transpose());
  }
  /** The form `(b(x, y) + b(y, x))/2`. */
  symmetricPart(): BilinearForm {
    return new BilinearForm(this.raw.symmetricPart());
  }
  /** The form `(b(x, y) - b(y, x))/2`. */
  skewPart(): BilinearForm {
    return new BilinearForm(this.raw.skewPart());
  }

  // ------------------------------------------------------------------------------------------ properties
  isSymmetric(): boolean {
    return this.raw.isSymmetric();
  }
  /** True if `b(x, x) = 0` for all x. */
  isSkew(): boolean {
    return this.raw.isSkew();
  }
  /** The rank of the matrix. It does not depend on the units of the coordinates. */
  get rank(): number {
    return this.raw.rank;
  }
  /** True if there is a vector `x ≠ 0` with `b(x, y) = 0` for all y. */
  isDegenerate(): boolean {
    return this.rank < this.space.dimensions;
  }
  /** The subspace of all x with `b(y, x) = 0` for all y. It is the scalar 1 if there is none. */
  radical(): Subspace {
    return new Subspace(this.raw.radical());
  }
  /** The subspace of all y with `b(x, y) = 0` for all x of a subspace. */
  orthogonalComplement(subspace: Subspace): Subspace {
    return new Subspace(this.raw.orthogonalComplement(subspace.raw));
  }
  /** The numbers of positive, negative and zero squares of the symmetric part. They are the same in every basis. */
  signature(): [number, number, number] {
    const [p, q, r] = this.raw.signature();
    return [p, q, r];
  }
  /** True if `b(x, x) > 0` for all `x ≠ 0`. */
  isPositiveDefinite(): boolean {
    return this.raw.isPositiveDefinite();
  }
  /** True if `b(x, x) ≥ 0` for all x. */
  isPositiveSemidefinite(): boolean {
    return this.raw.isPositiveSemidefinite();
  }
  /** True if `b(x, x)` takes both signs. */
  isIndefinite(): boolean {
    return this.raw.isIndefinite();
  }

  // ----------------------------------------------------------------------------------------- conversions
  /** The form `b(f(x), f(y))` on the input space of a map f. */
  pullBack(f: SpaceOutermorphism): BilinearForm {
    return new BilinearForm(this.raw.pullBack(f.raw));
  }
  /** The operator f with `b(x, y) = ⟨x, f(y)⟩`. The metric must not be degenerate. */
  toOperator(): SpaceOutermorphism {
    return new SpaceOutermorphism(this.raw.toOperator());
  }
  /** The bivector B with `⟨x, B·y⟩` equal to the skew part. The metric must not be degenerate. */
  toBivector(): Bivector {
    return new Bivector(this.raw.toBivector());
  }
  /** The space with the symmetric part as its metric. */
  toQuadraticSpace(): Space {
    return new Space(this.raw.toQuadraticSpace());
  }

  // -------------------------------------------------------------------------------------- principal axes
  /**
   * The solutions of `b(x, v) = λ m(x, v)` for all x, where b is this symmetric form and m is the metric or a second form. m must be symmetric and positive
   * definite. For a stiffness b and a mass m, the vectors are the modes of the vibration and the roots of λ are the angular frequencies.
   */
  principalAxes(relativeTo?: BilinearForm): PrincipalAxes {
    return new PrincipalAxes(relativeTo ? this.raw.principalAxesRelativeTo(relativeTo.raw) : this.raw.principalAxes());
  }
  /**
   * The nearest symmetric form whose principal values are not below a limit. The values below it are raised to it. Distances are those of the metric or of
   * the second form, as in {@link principalAxes}. A form that is not symmetric first loses its skew part.
   */
  nearestPositive(lowerLimit = 0, relativeTo?: BilinearForm): BilinearForm {
    return new BilinearForm(relativeTo ? this.raw.nearestPositiveRelativeTo(lowerLimit, relativeTo.raw) : this.raw.nearestPositive(lowerLimit));
  }
}

/** The principal values λ and axes v of a symmetric form, `b(x, vᵢ) = λᵢ m(x, vᵢ)` with `m(vᵢ, vⱼ) = δᵢⱼ`. */
export class PrincipalAxes extends Handle<W.WPrincipalAxes> {
  /** The numbers λ in ascending order. */
  readonly values: Float64Array;
  /** The axes, one in each column. */
  readonly vectors: Matrix;
  /** @internal */
  constructor(raw: W.WPrincipalAxes) {
    super(raw);
    this.values = raw.values();
    this.vectors = mat(raw.vectors(), this.values.length, this.values.length);
  }
  /** The outer product of the axes `start, …, end - 1`, for example of those with equal values. */
  subspace(start: number, end = start + 1): Subspace {
    return new Subspace(this.raw.subspace(start, end));
  }
  /** The form that has these axes. */
  toForm(): BilinearForm {
    return this.withValues(this.values);
  }
  /** The form with the same axes and other values. */
  withValues(values: VectorLike): BilinearForm {
    return new BilinearForm(this.raw.withValues(f64(values)));
  }
}

/**
 * A number `ω(v₁, …, vₖ)` that is linear in k vectors and changes its sign when two of them change places. A form of degree 1 is a linear form.
 *
 * The components are the values for the basis vectors, `ω(eᵢ, eⱼ, …)`. They are stored as the coefficients of a k-vector, but the values do not depend on a
 * metric. So the forms work in every algebra, including the degenerate ones of PGA. Only the methods for vectors, inner products and the Hodge dual need the metric.
 */
export class AlternatingForm extends Handle<W.WAlternatingForm> {
  /** The form with the coefficients of a k-vector as its components. */
  static fromComponents(components: Multivector, degree: number): AlternatingForm {
    return new AlternatingForm(W.WAlternatingForm.fromComponents(components.raw, degree));
  }
  /** The linear form `v ↦ Σ cᵢ vᵢ`. */
  static linear(algebra: GeometricAlgebra, coefficients: VectorLike): AlternatingForm {
    return AlternatingForm.fromComponents(algebra.vector(coefficients), 1);
  }
  /** `dxᵢ ∧ dxⱼ ∧ …`, which is 1 for the basis vectors `eᵢ, eⱼ, …`. */
  static coordinate(algebra: GeometricAlgebra, ...indices: number[]): AlternatingForm {
    return AlternatingForm.fromComponents(algebra.blade(indices), indices.length);
  }
  /** The signed volume of n vectors in the metric. */
  static volume(algebra: GeometricAlgebra): AlternatingForm {
    return new AlternatingForm(W.WAlternatingForm.volume(algebra.raw));
  }
  /** The form with the inner products as its values: a vector a gives `v ↦ a·v`, and a blade the determinant of the inner products. */
  static fromMultivector(x: Multivector, degree: number): AlternatingForm {
    return new AlternatingForm(W.WAlternatingForm.fromMultivector(x.raw, degree));
  }
  /** The skew part of a bilinear form. */
  static fromBilinear(form: BilinearForm): AlternatingForm {
    return new AlternatingForm(W.WAlternatingForm.fromBilinear(form.raw));
  }
  /** The number of vectors. */
  get degree(): number {
    return this.raw.degree;
  }
  /** The values for the basis vectors, as the coefficients of a k-vector. */
  get components(): Multivector {
    return new Multivector(this.raw.components());
  }
  /** The component `ω(eᵢ, eⱼ, …)`, with indices from 0. */
  get(...indices: number[]): number {
    return this.raw.get(Uint32Array.from(indices));
  }
  /** `ω(v₁, …, vₖ)` for the coordinates of vectors. One multivector as the argument is the k-vector `v₁ ∧ … ∧ vₖ`. */
  evaluate(...vectors: VectorLike[] | [Multivector]): number {
    if (vectors[0] instanceof Multivector) return this.raw.evaluateBlade(vectors[0].raw);
    if (vectors.length !== this.degree) throw new Error(`expected ${this.degree} vectors`);
    return this.raw.evaluate(Float64Array.from((vectors as VectorLike[]).flatMap((v) => Array.from(v))));
  }
  wedge(o: AlternatingForm): AlternatingForm {
    return new AlternatingForm(this.raw.wedge(o.raw));
  }
  /** The form `(v₂, …, vₖ) ↦ ω(v, v₂, …, vₖ)`. */
  interior(v: Multivector): AlternatingForm {
    return new AlternatingForm(this.raw.interior(v.raw));
  }
  /**
   * `ω(f(v₁), f(v₂), …)` for the linear map f with a matrix, whose columns belong to the given algebra. It uses the transpose of the matrix, not the adjoint, so it
   * works in degenerate metrics.
   */
  pullBack(matrix: MatrixLike, algebra: GeometricAlgebra): AlternatingForm {
    return new AlternatingForm(this.raw.pullBack(Matrix.from(matrix).data, algebra.raw));
  }
  add(o: AlternatingForm): AlternatingForm {
    return new AlternatingForm(this.raw.add(o.raw));
  }
  sub(o: AlternatingForm): AlternatingForm {
    return this.add(o.times(-1));
  }
  times(factor: number): AlternatingForm {
    return new AlternatingForm(this.raw.times(factor));
  }
  /** The k-vector whose inner product with `v₁ ∧ … ∧ vₖ` is `ω(v₁, …, vₖ)`. A degenerate metric is an error. */
  toMultivector(): Multivector {
    return new Multivector(this.raw.toMultivector());
  }
  /** A form of degree 2 as a bilinear form of a space. */
  toBilinear(space: Space): BilinearForm {
    return new BilinearForm(this.raw.toBilinear(space.raw));
  }
  /** The inner product of the k-vectors of both forms. */
  innerProduct(o: AlternatingForm): number {
    return this.raw.innerProduct(o.raw);
  }
  /** The form `⋆ω` of degree n − k with `α ∧ ⋆ω = ⟨α, ω⟩ vol` for every α of degree k. */
  hodgeDual(): AlternatingForm {
    return new AlternatingForm(this.raw.hodgeDual());
  }
}

/** A term of a differential form: the indices of `dxᵢ ∧ dxⱼ ∧ …` from 0, and a number or a function of the position with real values. */
export type FormTerm = [number[], number | ((x: MultivectorJet) => ScalarJet | number)];

/**
 * An alternating form of a fixed degree at every point.
 *
 * The functions get the position as a {@link MultivectorJet}, so the exterior derivative is exact, and it can be applied again. The exterior derivative, the wedge
 * product, the pullback and the integral do not need a metric. Forms have up to 2ⁿ components, so they are for small dimensions.
 *
 * ```ts
 * // The area inside of an ellipse is the integral of (x dy − y dx)/2 along it.
 * const ga = GeometricAlgebra.fromSignature(2);
 * const w = DifferentialForm.fromComponents(ga, 1, [[[0], (x) => x.get(1).mul(-0.5)], [[1], (x) => x.get(0).mul(0.5)]]);
 * const e = [ga.vector([3, 0]), ga.vector([0, 1])];
 * w.integrate(IntegrationDomain.curve((t) => MultivectorJet.combination([t.cos(), t.sin()], e), 0, 2 * Math.PI, true));   // 9.4248
 * w.exteriorDerivative().at(ga.vector([1, 2])).get(0, 1);                                                                // 1
 * ```
 */
export class DifferentialForm extends Handle<W.WDifferentialForm> {
  /** `components(x)` returns the components of the form at x as the coefficients of a k-vector, see {@link AlternatingForm}. */
  static fromFunction(algebra: GeometricAlgebra, degree: number, components: MultivectorFunction): DifferentialForm {
    return new DifferentialForm(W.WDifferentialForm.fromFunction(algebra.raw, degree, wrap(components)));
  }
  /** The sum of the terms `f(x) dxᵢ ∧ dxⱼ ∧ …`. */
  static fromComponents(algebra: GeometricAlgebra, degree: number, terms: FormTerm[]): DifferentialForm {
    const blades = terms.map(([indices]) => {
      if (indices.length !== degree || new Set(indices).size !== degree) throw new Error(`expected ${degree} different basis vectors`);
      return algebra.blade(indices);
    });
    return DifferentialForm.fromFunction(algebra, degree, (x) => {
      let total = x.scalarLike(0);
      terms.forEach(([, f], i) => {
        const c = typeof f === "number" ? f : f(x);
        total = total.add(typeof c === "number" ? blades[i].times(c) : MultivectorJet.combination([c], [blades[i]]));
      });
      return total;
    });
  }
  /** The same form at every point. */
  static constant(form: AlternatingForm): DifferentialForm {
    return new DifferentialForm(W.WDifferentialForm.constant(form.raw));
  }
  /** `dxᵢ ∧ dxⱼ ∧ …`. */
  static coordinate(algebra: GeometricAlgebra, ...indices: number[]): DifferentialForm {
    return DifferentialForm.constant(AlternatingForm.coordinate(algebra, ...indices));
  }
  /** The form of a field of k-vectors by the inner product. For a vector field F, its integral along a curve is the work of F. */
  static fromField(algebra: GeometricAlgebra, degree: number, field: MultivectorFunction): DifferentialForm {
    return new DifferentialForm(W.WDifferentialForm.fromField(algebra.raw, degree, wrap(field)));
  }
  /**
   * The form of degree n − 1 whose integral over a hypersurface is the flux of a vector field. A surface has the orientation of its normal N if N followed by its
   * tangent vectors has the orientation of the space.
   */
  static flux(algebra: GeometricAlgebra, field: MultivectorFunction): DifferentialForm {
    return new DifferentialForm(W.WDifferentialForm.flux(algebra.raw, wrap(field)));
  }
  /** The dimension of the curves, surfaces or solids that the form is for. */
  get degree(): number {
    return this.raw.degree;
  }
  get algebra(): GeometricAlgebra {
    return new GeometricAlgebra(this.raw.algebra());
  }
  /** The form at a point. */
  at(x: Multivector): AlternatingForm {
    return new AlternatingForm(this.raw.at(x.raw));
  }
  /** The components at a point with derivatives, for the functions of {@link Calculus}. */
  componentsAt(x: MultivectorJet): MultivectorJet {
    return new MultivectorJet(this.raw.components(x.raw));
  }
  /** The field of k-vectors that gives this form with {@link fromField}. */
  toField(): (x: MultivectorJet) => MultivectorJet {
    return (x) => new MultivectorJet(this.raw.field(x.raw));
  }
  add(o: DifferentialForm): DifferentialForm {
    return new DifferentialForm(this.raw.add(o.raw));
  }
  sub(o: DifferentialForm): DifferentialForm {
    return this.add(o.times(-1));
  }
  times(factor: number): DifferentialForm {
    return new DifferentialForm(this.raw.times(factor));
  }
  wedge(o: DifferentialForm): DifferentialForm {
    return new DifferentialForm(this.raw.wedge(o.raw));
  }
  /** The interior product with a vector field or a constant vector. */
  interior(field: MultivectorFunction | Multivector): DifferentialForm {
    return new DifferentialForm(this.raw.interior(wrap(field instanceof Multivector ? () => field : field)));
  }
  /** `dω`. By Stokes' theorem its integral over a domain is the integral of ω over the boundary, and `d(dω) = 0`. */
  exteriorDerivative(): DifferentialForm {
    return new DifferentialForm(this.raw.exteriorDerivative());
  }
  /** `δω`, the adjoint of the exterior derivative, of degree k − 1. For the form of a vector field it is minus the divergence. */
  codifferential(): DifferentialForm {
    return new DifferentialForm(this.raw.codifferential());
  }
  /** `−(dδ + δd)ω`, the Laplacian of every component. */
  laplacian(): DifferentialForm {
    return new DifferentialForm(this.raw.laplacian());
  }
  /** `⋆ω`, see {@link AlternatingForm.hodgeDual}. */
  hodgeDual(): DifferentialForm {
    return new DifferentialForm(this.raw.hodgeDual());
  }
  /** The pullback along a map `y ↦ f(y)` from another algebra, such as a change of coordinates. Its integral is the integral of ω over the image. */
  pullBack(map: (y: MultivectorJet) => MultivectorJet, algebra: GeometricAlgebra): DifferentialForm {
    return new DifferentialForm(this.raw.pullBack(wrap(map), algebra.raw));
  }
  /** `∫ ω` over an oriented domain with the dimension of the degree. */
  integrate(domain: IntegrationDomain, order: Order = 8): number {
    return this.raw.integrate(domain.raw, orders(order));
  }
  /** The integral with an error estimate. */
  integrateAdaptive(domain: IntegrationDomain, options: AdaptiveOptions = {}): IntegralEstimate {
    return estimate<number>(this.raw.integrateAdaptive(domain.raw, ...adaptive(options)));
  }
  /** Whether `dω` is zero at the given points, relative to the size of ω and its derivatives. This is a test at these points and not a proof. */
  isClosed(points: Multivector[], tolerance = 1e-10): boolean {
    return this.raw.isClosed(coordinates(points).data.data, tolerance);
  }
  /**
   * A form α with `dα = ω` for a closed form ω, by the formula of Poincaré. For the form of a conservative field it is the potential with the value 0 at the
   * center, by default the origin. ω must be closed and smooth on all segments from the center to the points of interest.
   */
  potential(center?: Multivector, order = 16): DifferentialForm {
    return new DifferentialForm(this.raw.potential((center ?? this.algebra.scalar(0)).raw, order));
  }
}
