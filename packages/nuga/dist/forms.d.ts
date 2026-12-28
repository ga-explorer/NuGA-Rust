/** Bilinear forms (inertias, stiffnesses, weights and other numbers that are linear in two vectors), alternating forms and differential forms. */
import * as W from "../wasm/nuga_wasm.js";
import { MultivectorJet, ScalarJet, type MultivectorFunction } from "./calculus.js";
import { Bivector, GeometricAlgebra, Multivector, Space, Subspace } from "./core.js";
import { type AdaptiveOptions, type IntegralEstimate, type IntegrationDomain, type Order } from "./integration.js";
import { Handle, Matrix, type MatrixLike, type VectorLike } from "./internal.js";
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
export declare class BilinearForm extends Handle<W.WBilinearForm> {
    /** The form `xᵀ B y`. The numbers of B are `b(eᵢ, eⱼ)`. */
    static fromMatrix(space: Space, matrix: MatrixLike): BilinearForm;
    /** The inner product of the space. */
    static fromMetric(space: Space): BilinearForm;
    /** The form `⟨x, f(y)⟩` of an operator. It is symmetric if f is self-adjoint. */
    static fromOperator(f: SpaceOutermorphism): BilinearForm;
    /** The skew form `⟨x, B·y⟩` of a bivector B. */
    static fromBivector(bivector: Bivector): BilinearForm;
    get space(): Space;
    get matrix(): Matrix;
    /** `b(x, y)`. */
    evaluate(x: VectorLike, y: VectorLike): number;
    /** `b(x, x)`. Only the symmetric part contributes. */
    quadratic(x: VectorLike): number;
    /** The matrix of all `b(xᵢ, yⱼ)` for the columns of two matrices. */
    evaluateMany(x: MatrixLike, y: MatrixLike): Matrix;
    /**
     * The extension to blades of the same grade: the determinant of the numbers `b(xᵢ, yⱼ)` for `x₁ ∧ … ∧ xₖ` and `y₁ ∧ … ∧ yₖ`. It is 0 for different grades.
     * For the metric, the value of two equal blades is the square of their volume.
     */
    evaluateBlades(x: Subspace, y: Subspace): number;
    /** The matrix of {@link evaluateBlades} for the basis blades of a grade, in the order of ascending bit masks. */
    compoundMatrix(grade: number): Matrix;
    add(other: BilinearForm): BilinearForm;
    sub(other: BilinearForm): BilinearForm;
    times(factor: number): BilinearForm;
    /** The form `b(y, x)`. */
    transpose(): BilinearForm;
    /** The form `(b(x, y) + b(y, x))/2`. */
    symmetricPart(): BilinearForm;
    /** The form `(b(x, y) - b(y, x))/2`. */
    skewPart(): BilinearForm;
    isSymmetric(): boolean;
    /** True if `b(x, x) = 0` for all x. */
    isSkew(): boolean;
    /** The rank of the matrix. It does not depend on the units of the coordinates. */
    get rank(): number;
    /** True if there is a vector `x ≠ 0` with `b(x, y) = 0` for all y. */
    isDegenerate(): boolean;
    /** The subspace of all x with `b(y, x) = 0` for all y. It is the scalar 1 if there is none. */
    radical(): Subspace;
    /** The subspace of all y with `b(x, y) = 0` for all x of a subspace. */
    orthogonalComplement(subspace: Subspace): Subspace;
    /** The numbers of positive, negative and zero squares of the symmetric part. They are the same in every basis. */
    signature(): [number, number, number];
    /** True if `b(x, x) > 0` for all `x ≠ 0`. */
    isPositiveDefinite(): boolean;
    /** True if `b(x, x) ≥ 0` for all x. */
    isPositiveSemidefinite(): boolean;
    /** True if `b(x, x)` takes both signs. */
    isIndefinite(): boolean;
    /** The form `b(f(x), f(y))` on the input space of a map f. */
    pullBack(f: SpaceOutermorphism): BilinearForm;
    /** The operator f with `b(x, y) = ⟨x, f(y)⟩`. The metric must not be degenerate. */
    toOperator(): SpaceOutermorphism;
    /** The bivector B with `⟨x, B·y⟩` equal to the skew part. The metric must not be degenerate. */
    toBivector(): Bivector;
    /** The space with the symmetric part as its metric. */
    toQuadraticSpace(): Space;
    /**
     * The solutions of `b(x, v) = λ m(x, v)` for all x, where b is this symmetric form and m is the metric or a second form. m must be symmetric and positive
     * definite. For a stiffness b and a mass m, the vectors are the modes of the vibration and the roots of λ are the angular frequencies.
     */
    principalAxes(relativeTo?: BilinearForm): PrincipalAxes;
    /**
     * The nearest symmetric form whose principal values are not below a limit. The values below it are raised to it. Distances are those of the metric or of
     * the second form, as in {@link principalAxes}. A form that is not symmetric first loses its skew part.
     */
    nearestPositive(lowerLimit?: number, relativeTo?: BilinearForm): BilinearForm;
}
/** The principal values λ and axes v of a symmetric form, `b(x, vᵢ) = λᵢ m(x, vᵢ)` with `m(vᵢ, vⱼ) = δᵢⱼ`. */
export declare class PrincipalAxes extends Handle<W.WPrincipalAxes> {
    /** The numbers λ in ascending order. */
    readonly values: Float64Array;
    /** The axes, one in each column. */
    readonly vectors: Matrix;
    /** @internal */
    constructor(raw: W.WPrincipalAxes);
    /** The outer product of the axes `start, …, end - 1`, for example of those with equal values. */
    subspace(start: number, end?: number): Subspace;
    /** The form that has these axes. */
    toForm(): BilinearForm;
    /** The form with the same axes and other values. */
    withValues(values: VectorLike): BilinearForm;
}
/**
 * A number `ω(v₁, …, vₖ)` that is linear in k vectors and changes its sign when two of them change places. A form of degree 1 is a linear form.
 *
 * The components are the values for the basis vectors, `ω(eᵢ, eⱼ, …)`. They are stored as the coefficients of a k-vector, but the values do not depend on a
 * metric. So the forms work in every algebra, including the degenerate ones of PGA. Only the methods for vectors, inner products and the Hodge dual need the metric.
 */
export declare class AlternatingForm extends Handle<W.WAlternatingForm> {
    /** The form with the coefficients of a k-vector as its components. */
    static fromComponents(components: Multivector, degree: number): AlternatingForm;
    /** The linear form `v ↦ Σ cᵢ vᵢ`. */
    static linear(algebra: GeometricAlgebra, coefficients: VectorLike): AlternatingForm;
    /** `dxᵢ ∧ dxⱼ ∧ …`, which is 1 for the basis vectors `eᵢ, eⱼ, …`. */
    static coordinate(algebra: GeometricAlgebra, ...indices: number[]): AlternatingForm;
    /** The signed volume of n vectors in the metric. */
    static volume(algebra: GeometricAlgebra): AlternatingForm;
    /** The form with the inner products as its values: a vector a gives `v ↦ a·v`, and a blade the determinant of the inner products. */
    static fromMultivector(x: Multivector, degree: number): AlternatingForm;
    /** The skew part of a bilinear form. */
    static fromBilinear(form: BilinearForm): AlternatingForm;
    /** The number of vectors. */
    get degree(): number;
    /** The values for the basis vectors, as the coefficients of a k-vector. */
    get components(): Multivector;
    /** The component `ω(eᵢ, eⱼ, …)`, with indices from 0. */
    get(...indices: number[]): number;
    /** `ω(v₁, …, vₖ)` for the coordinates of vectors. One multivector as the argument is the k-vector `v₁ ∧ … ∧ vₖ`. */
    evaluate(...vectors: VectorLike[] | [Multivector]): number;
    wedge(o: AlternatingForm): AlternatingForm;
    /** The form `(v₂, …, vₖ) ↦ ω(v, v₂, …, vₖ)`. */
    interior(v: Multivector): AlternatingForm;
    /**
     * `ω(f(v₁), f(v₂), …)` for the linear map f with a matrix, whose columns belong to the given algebra. It uses the transpose of the matrix, not the adjoint, so it
     * works in degenerate metrics.
     */
    pullBack(matrix: MatrixLike, algebra: GeometricAlgebra): AlternatingForm;
    add(o: AlternatingForm): AlternatingForm;
    sub(o: AlternatingForm): AlternatingForm;
    times(factor: number): AlternatingForm;
    /** The k-vector whose inner product with `v₁ ∧ … ∧ vₖ` is `ω(v₁, …, vₖ)`. A degenerate metric is an error. */
    toMultivector(): Multivector;
    /** A form of degree 2 as a bilinear form of a space. */
    toBilinear(space: Space): BilinearForm;
    /** The inner product of the k-vectors of both forms. */
    innerProduct(o: AlternatingForm): number;
    /** The form `⋆ω` of degree n − k with `α ∧ ⋆ω = ⟨α, ω⟩ vol` for every α of degree k. */
    hodgeDual(): AlternatingForm;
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
export declare class DifferentialForm extends Handle<W.WDifferentialForm> {
    /** `components(x)` returns the components of the form at x as the coefficients of a k-vector, see {@link AlternatingForm}. */
    static fromFunction(algebra: GeometricAlgebra, degree: number, components: MultivectorFunction): DifferentialForm;
    /** The sum of the terms `f(x) dxᵢ ∧ dxⱼ ∧ …`. */
    static fromComponents(algebra: GeometricAlgebra, degree: number, terms: FormTerm[]): DifferentialForm;
    /** The same form at every point. */
    static constant(form: AlternatingForm): DifferentialForm;
    /** `dxᵢ ∧ dxⱼ ∧ …`. */
    static coordinate(algebra: GeometricAlgebra, ...indices: number[]): DifferentialForm;
    /** The form of a field of k-vectors by the inner product. For a vector field F, its integral along a curve is the work of F. */
    static fromField(algebra: GeometricAlgebra, degree: number, field: MultivectorFunction): DifferentialForm;
    /**
     * The form of degree n − 1 whose integral over a hypersurface is the flux of a vector field. A surface has the orientation of its normal N if N followed by its
     * tangent vectors has the orientation of the space.
     */
    static flux(algebra: GeometricAlgebra, field: MultivectorFunction): DifferentialForm;
    /** The dimension of the curves, surfaces or solids that the form is for. */
    get degree(): number;
    get algebra(): GeometricAlgebra;
    /** The form at a point. */
    at(x: Multivector): AlternatingForm;
    /** The components at a point with derivatives, for the functions of {@link Calculus}. */
    componentsAt(x: MultivectorJet): MultivectorJet;
    /** The field of k-vectors that gives this form with {@link fromField}. */
    toField(): (x: MultivectorJet) => MultivectorJet;
    add(o: DifferentialForm): DifferentialForm;
    sub(o: DifferentialForm): DifferentialForm;
    times(factor: number): DifferentialForm;
    wedge(o: DifferentialForm): DifferentialForm;
    /** The interior product with a vector field or a constant vector. */
    interior(field: MultivectorFunction | Multivector): DifferentialForm;
    /** `dω`. By Stokes' theorem its integral over a domain is the integral of ω over the boundary, and `d(dω) = 0`. */
    exteriorDerivative(): DifferentialForm;
    /** `δω`, the adjoint of the exterior derivative, of degree k − 1. For the form of a vector field it is minus the divergence. */
    codifferential(): DifferentialForm;
    /** `−(dδ + δd)ω`, the Laplacian of every component. */
    laplacian(): DifferentialForm;
    /** `⋆ω`, see {@link AlternatingForm.hodgeDual}. */
    hodgeDual(): DifferentialForm;
    /** The pullback along a map `y ↦ f(y)` from another algebra, such as a change of coordinates. Its integral is the integral of ω over the image. */
    pullBack(map: (y: MultivectorJet) => MultivectorJet, algebra: GeometricAlgebra): DifferentialForm;
    /** `∫ ω` over an oriented domain with the dimension of the degree. */
    integrate(domain: IntegrationDomain, order?: Order): number;
    /** The integral with an error estimate. */
    integrateAdaptive(domain: IntegrationDomain, options?: AdaptiveOptions): IntegralEstimate;
    /** Whether `dω` is zero at the given points, relative to the size of ω and its derivatives. This is a test at these points and not a proof. */
    isClosed(points: Multivector[], tolerance?: number): boolean;
    /**
     * A form α with `dα = ω` for a closed form ω, by the formula of Poincaré. For the form of a conservative field it is the potential with the value 0 at the
     * center, by default the origin. ω must be closed and smooth on all segments from the center to the points of interest.
     */
    potential(center?: Multivector, order?: number): DifferentialForm;
}
