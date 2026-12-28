/** Geometric calculus: derivatives of functions of multivectors and of the objects of a quadratic space (Rust module `nuga::calculus`). */
import * as W from "../wasm/nuga_wasm.js";
import { Bivector, Multivector, Similitude, Space, Subspace, type Cga, type Pga } from "./core.js";
import { Handle, Matrix, type MatrixLike, type VectorLike } from "./internal.js";
export type NumberLike = number | ScalarJet;
/**
 * A number with its derivatives. The functions that {@link SpaceCalculus}, {@link Calculus} and the filters call get such numbers, and they
 * compute with the methods of this class or with the functions of {@link jets}, which also take plain numbers.
 */
export declare class ScalarJet {
    readonly raw: W.WScalarJet;
    /** @internal */
    constructor(raw: W.WScalarJet);
    /** `value + rate·t` with all derivatives by t up to an order. */
    static variable(value: number, rate?: number, order?: number): ScalarJet;
    /** A number with its first derivatives along some directions. */
    static fromRates(value: number, rates: VectorLike): ScalarJet;
    get value(): number;
    /** For {@link variable}, the derivative of order k; for {@link fromRates}, the rate along direction k − 1. */
    derivative(k?: number): number;
    /** The rates along all directions. */
    get rates(): Float64Array;
    /** A number without derivatives of the same kind. */
    constantLike(value: number): ScalarJet;
    add(o: NumberLike): ScalarJet;
    sub(o: NumberLike): ScalarJet;
    mul(o: NumberLike): ScalarJet;
    div(o: NumberLike): ScalarJet;
    neg(): ScalarJet;
    pow(p: number): ScalarJet;
    atan2(x: NumberLike): ScalarJet;
    exp(): ScalarJet;
    log(): ScalarJet;
    sqrt(): ScalarJet;
    abs(): ScalarJet;
    sin(): ScalarJet;
    cos(): ScalarJet;
    tan(): ScalarJet;
    sinh(): ScalarJet;
    cosh(): ScalarJet;
    tanh(): ScalarJet;
    asin(): ScalarJet;
    acos(): ScalarJet;
    atan(): ScalarJet;
}
type Unary = <T extends NumberLike>(x: T) => T extends number ? number : ScalarJet;
/** Arithmetic and functions that take plain numbers and {@link ScalarJet}s, so that one function works with both. */
export declare const jets: {
    add: (a: NumberLike, b: NumberLike) => NumberLike;
    sub: (a: NumberLike, b: NumberLike) => NumberLike;
    mul: (a: NumberLike, b: NumberLike) => NumberLike;
    div: (a: NumberLike, b: NumberLike) => NumberLike;
    atan2: (a: NumberLike, b: NumberLike) => NumberLike;
    exp: Unary;
    log: Unary;
    sqrt: Unary;
    abs: Unary;
    sin: Unary;
    cos: Unary;
    tan: Unary;
    sinh: Unary;
    cosh: Unary;
    tanh: Unary;
    asin: Unary;
    acos: Unary;
    atan: Unary;
    /** The sum of the products of a list of numbers and a list of numbers. */
    dot(a: ArrayLike<NumberLike>, b: ArrayLike<NumberLike>): NumberLike;
    value(x: NumberLike): number;
};
export type MultivectorLike = MultivectorJet | Multivector | number;
/** A multivector with its derivatives, the argument of the functions of {@link Calculus}. */
export declare class MultivectorJet {
    readonly raw: W.WMultivectorJet;
    /** @internal */
    constructor(raw: W.WMultivectorJet);
    /** `value + direction·t` with all derivatives by t up to an order. */
    static variable(value: Multivector, direction: Multivector, order?: number): MultivectorJet;
    /** The sum of `x_i M_i`. */
    static combination(numbers: ScalarJet[], multivectors: Multivector[]): MultivectorJet;
    get value(): Multivector;
    derivative(k?: number): Multivector;
    private other;
    gp(o: MultivectorLike): MultivectorJet;
    op(o: MultivectorLike): MultivectorJet;
    lc(o: MultivectorLike): MultivectorJet;
    rc(o: MultivectorLike): MultivectorJet;
    fdp(o: MultivectorLike): MultivectorJet;
    commutator(o: MultivectorLike): MultivectorJet;
    add(o: MultivectorLike): MultivectorJet;
    sub(o: MultivectorLike): MultivectorJet;
    times(s: NumberLike): MultivectorJet;
    sp(o: MultivectorLike): ScalarJet;
    normSquared(): ScalarJet;
    norm(): ScalarJet;
    /**
     * A multivector whose derivatives are zero. A derivative in the function of another derivative needs such a point if only its function, and not its point,
     * depends on the outer variable: `Calculus.differential((z) => y.gp(z), y.constantLike(a), b)`.
     */
    constantLike(value: Multivector): MultivectorJet;
    /** A number without derivatives, as a multivector of the same kind. */
    scalarLike(value: number): MultivectorJet;
    /** The coefficient of a basis blade, given by the indices of its vectors from 0. */
    get(...indices: number[]): ScalarJet;
    grade(k: number): MultivectorJet;
    reverse(): MultivectorJet;
    gradeInvolution(): MultivectorJet;
    dual(): MultivectorJet;
    undual(): MultivectorJet;
    inverse(): MultivectorJet;
    normalized(): MultivectorJet;
    exp(): MultivectorJet;
    pow(n: number): MultivectorJet;
}
export type MultivectorFunction = (x: MultivectorJet) => MultivectorJet | ScalarJet | Multivector | number;
/** The variable of a derivative. */
export interface VariableOptions {
    /** Only these grades. The default is all grades for {@link Calculus.derivative}, and vectors for the other operators. */
    grades?: number[];
    /** The dimension, for an algebra without a fixed one. */
    dimension?: number;
    /** Only the subspace of this blade. */
    within?: Multivector;
    /** Reciprocal vectors of the Euclidean metric, which exist for every algebra. */
    euclidean?: boolean;
}
/** @internal */
export declare const wrap: (f: MultivectorFunction) => (raw: W.WMultivectorJet) => W.WMultivectorJet;
/** The point of a derivative: a multivector, or a multivector with derivatives in the function of another derivative. The result is of the same kind. */
export type Point = Multivector | MultivectorJet;
/**
 * The vector derivative and the derivative by a multivector of functions of multivectors. The derivatives are exact up to rounding: the function is
 * called with a {@link MultivectorJet}.
 *
 * ```ts
 * const ga = GeometricAlgebra.fromSignature(3);
 * const x = ga.vector([1, 2, 2]);
 * Calculus.gradient((x) => x.norm(), x);     // x / |x|
 * ```
 *
 * The function can contain another derivative, because the point can carry derivatives: `Calculus.curl((y) => Calculus.curl(f, y), x)` is an exact second
 * derivative.
 */
export declare const Calculus: {
    /** `∂F`, the derivative by a multivector, or by a k-vector with the option `grades`. */
    derivative<P extends Point>(f: MultivectorFunction, x: P, options?: VariableOptions): P;
    /** The vector derivative `∂F`, the sum of the divergence and the curl. */
    vectorDerivative<P extends Point>(f: MultivectorFunction, x: P, options?: VariableOptions): P;
    /** The derivative of a scalar function. */
    gradient<P extends Point>(f: MultivectorFunction, x: P, options?: VariableOptions): P;
    divergence<P extends Point>(f: MultivectorFunction, x: P, options?: VariableOptions): P;
    curl<P extends Point>(f: MultivectorFunction, x: P, options?: VariableOptions): P;
    laplacian<P extends Point>(f: MultivectorFunction, x: P, options?: VariableOptions): P;
    /** The derivative of `F(x + t a)` by t at zero, of the given order. */
    differential<P extends Point>(f: MultivectorFunction, x: P, a: Point, order?: number): P;
    /** The adjoint of the differential, applied to b. */
    adjoint(f: MultivectorFunction, x: Multivector, b: Multivector, options?: VariableOptions): Multivector;
};
/** The tangent space and the curvature of a surface at one point. */
export declare class ManifoldPoint extends Handle<W.WManifoldPoint> {
    /** The point with the coordinates u of a surface `x(u)`. */
    static fromParametrization(f: (u: ScalarJet[]) => MultivectorJet, u: VectorLike, dimension?: number): ManifoldPoint;
    /** A point of the surface with the equations `f(x) = 0`. */
    static fromEquations(f: (x: MultivectorJet) => ScalarJet[], x: Multivector, dimension?: number): ManifoldPoint;
    get position(): Multivector;
    get tangentBlade(): Multivector;
    normal(): Multivector;
    get gramMatrix(): Matrix;
    principalCurvatures(): Float64Array;
    meanCurvature(): number;
    scalarCurvature(): number;
    shapeOperator(a: Multivector): Multivector;
    curvatureBivector(a: Multivector, b: Multivector): Multivector;
    /** The derivative of a field by the position in the surface. */
    vectorDerivative(f: MultivectorFunction, part?: "full" | "inner" | "outer", covariant?: boolean): Multivector;
    laplacian(f: MultivectorFunction): Multivector;
}
/** A vector of a space with its rates. */
export declare class VectorTangent {
    readonly raw: W.WVectorTangent;
    readonly space: Space;
    /** @internal */
    constructor(raw: W.WVectorTangent, space: Space);
    /** Rates by rows, one row for each direction. */
    static withRates(space: Space, value: VectorLike, rates: MatrixLike): VectorTangent;
    static constant(space: Space, value: VectorLike, count: number): VectorTangent;
    /** The number of directions. */
    get count(): number;
    get value(): Float64Array;
    derivative(k?: number): Float64Array;
    component(i: number): ScalarJet;
    components(): ScalarJet[];
    private other;
    add(o: VectorTangent | VectorLike): VectorTangent;
    sub(o: VectorTangent | VectorLike): VectorTangent;
    times(s: NumberLike): VectorTangent;
    innerProduct(o: VectorTangent | VectorLike): ScalarJet;
    /** The Euclidean scalar product of the components. */
    dot(o: VectorTangent | VectorLike): ScalarJet;
    norm(): ScalarJet;
    normSquared(): ScalarJet;
    outerProduct(o: VectorTangent | VectorLike): BivectorTangent;
    toSubspace(): SubspaceTangent;
}
/** A bivector with its rates. */
export declare class BivectorTangent {
    readonly raw: W.WBivectorTangent;
    readonly space: Space;
    /** @internal */
    constructor(raw: W.WBivectorTangent, space: Space);
    static constant(space: Space, value: Bivector, count: number): BivectorTangent;
    get count(): number;
    get value(): Bivector;
    /** The coefficients of `e_i ∧ e_j` with i < j of the rate along direction k, counted from 1. */
    derivative(k?: number): Float64Array;
    coefficient(i: number, j: number): ScalarJet;
    add(o: BivectorTangent): BivectorTangent;
    times(s: NumberLike): BivectorTangent;
    innerProduct(o: BivectorTangent): ScalarJet;
    normSquared(): ScalarJet;
    /** The versor `exp(B)`. */
    exp(): SimilitudeTangent;
}
/** A blade with its rates. */
export declare class SubspaceTangent {
    readonly raw: W.WSubspaceTangent;
    readonly space: Space;
    /** @internal */
    constructor(raw: W.WSubspaceTangent, space: Space);
    static constant(space: Space, value: Subspace, count: number): SubspaceTangent;
    get count(): number;
    get value(): Subspace;
    /** The coordinates of the rate along direction k, counted from 1: the turn of the subspace, and the relative rate of the weight. */
    derivative(k?: number): Float64Array;
    weight(): ScalarJet;
    private blade;
    private vector;
    private made;
    times(s: NumberLike): SubspaceTangent;
    outerProduct(o: SubspaceTangent | Subspace): SubspaceTangent;
    leftContraction(o: SubspaceTangent | Subspace): SubspaceTangent;
    innerProduct(o: SubspaceTangent | Subspace): ScalarJet;
    magnitudeSquared(): ScalarJet;
    dual(): SubspaceTangent;
    undual(): SubspaceTangent;
    join(o: SubspaceTangent | Subspace): SubspaceTangent;
    meet(o: SubspaceTangent | Subspace): SubspaceTangent;
    projectVector(v: VectorTangent | VectorLike): VectorTangent;
    rejectVector(v: VectorTangent | VectorLike): VectorTangent;
    reflectVector(v: VectorTangent | VectorLike): VectorTangent;
    projectSubspace(o: SubspaceTangent | Subspace): SubspaceTangent;
    geodesicDistance(o: SubspaceTangent | Subspace): ScalarJet;
    toVector(): VectorTangent;
}
/** A versor with its rates. */
export declare class SimilitudeTangent {
    readonly raw: W.WSimilitudeTangent;
    readonly space: Space;
    /** @internal */
    constructor(raw: W.WSimilitudeTangent, space: Space);
    static constant(space: Space, value: Similitude, count: number): SimilitudeTangent;
    get count(): number;
    get value(): Similitude;
    /** The coordinates of the rate along direction k, counted from 1: the bivector of the motion, and the relative rate of the scale. */
    derivative(k?: number): Float64Array;
    private made;
    private versor;
    compose(o: SimilitudeTangent | Similitude): SimilitudeTangent;
    inverse(): SimilitudeTangent;
    logarithm(): BivectorTangent;
    mapVector(v: VectorTangent | VectorLike): VectorTangent;
    mapSubspace(s: SubspaceTangent | Subspace): SubspaceTangent;
}
export type SpaceObject = Bivector | Subspace | Similitude;
export type Tangent<X> = X extends Bivector ? BivectorTangent : X extends Subspace ? SubspaceTangent : X extends Similitude ? SimilitudeTangent : VectorTangent;
export type TangentResult = ScalarJet | VectorTangent | BivectorTangent | SubspaceTangent | SimilitudeTangent;
/**
 * Derivatives of functions of vectors, bivectors, blades and versors of a space.
 *
 * The rate of an object has coordinates: the components of a vector, the coefficients of `e_i ∧ e_j` with i < j of a bivector, the turn and the
 * relative rate of the weight of a blade, and the bivector and the relative rate of the scale of a versor.
 */
export declare const SpaceCalculus: {
    /** The number of coordinates of a rate. */
    rateDimension: (x: SpaceObject | VectorLike) => number;
    /** The rate of `f(x)` when x moves with the given rate. */
    differential<X extends SpaceObject | VectorLike>(space: Space, f: (x: Tangent<X>) => TangentResult, x: X, rate: VectorLike): Float64Array;
    /** The matrix of the differential in the coordinates of the rates. */
    jacobian<X extends SpaceObject | VectorLike>(space: Space, f: (x: Tangent<X>) => TangentResult, x: X): Matrix;
    /** The coordinates of the gradient of a scalar function. */
    gradient<X extends SpaceObject | VectorLike>(space: Space, f: (x: Tangent<X>) => ScalarJet, x: X, euclidean?: boolean): Float64Array;
    /** The bivector of the shortest turn from one subspace to another. */
    geodesicLogarithm(start: Subspace, target: Subspace): Bivector;
    /** The subspace after the turn with a bivector. */
    geodesicExponential(start: Subspace, direction: Bivector): Subspace;
    parallelTransport(start: Subspace, direction: Bivector, moved: Bivector): Bivector;
    sectionalCurvature(start: Subspace, a: Bivector, b: Bivector): number;
};
/** Encoders and decoders of PGA and CGA for objects with rates. */
export declare class GeometryCalculus extends Handle<W.WGeometryCalculus> {
    private readonly euclidean;
    private readonly blades;
    readonly count: number;
    private constructor();
    static pga(space: Pga, count: number): GeometryCalculus;
    static cga(space: Cga, count: number): GeometryCalculus;
    private v;
    private b;
    point(x: VectorTangent | VectorLike): SubspaceTangent;
    decodePoint(p: SubspaceTangent | Subspace): VectorTangent;
    translation(a: VectorTangent | VectorLike): SimilitudeTangent;
    rotationAroundAxis3d(point: VectorTangent | VectorLike, axis: VectorTangent | VectorLike, angle: NumberLike): SimilitudeTangent;
    rotationAroundPoint2d(point: VectorTangent | VectorLike, angle: NumberLike): SimilitudeTangent;
    /** The dilation about a point (CGA). */
    scaling(center: VectorTangent | VectorLike, factor: NumberLike): SimilitudeTangent;
    /** The hyper-sphere as a dual vector (CGA). */
    ipnsHyperSphere(center: VectorTangent | VectorLike, squaredRadius: NumberLike): SubspaceTangent;
    decodeIpnsHyperSphere(s: SubspaceTangent | Subspace): {
        center: VectorTangent;
        squaredRadius: ScalarJet;
    };
    decodeOpnsRound(s: SubspaceTangent | Subspace): {
        center: VectorTangent;
        squaredRadius: ScalarJet;
    };
}
export {};
