/** Geometric calculus: derivatives of functions of multivectors and of the objects of a quadratic space (Rust module `nuga::calculus`). */
import * as W from "../wasm/nuga_wasm.js";
import { Bivector, Multivector, Similitude, Space, Subspace, type Cga, type Pga } from "./core.js";
import { f64, Handle, mat, Matrix, type MatrixLike, type VectorLike } from "./internal.js";

export type NumberLike = number | ScalarJet;

// Jets are small and many, so only the finalizer of the WebAssembly bindings releases them.
/**
 * A number with its derivatives. The functions that {@link SpaceCalculus}, {@link Calculus} and the filters call get such numbers, and they
 * compute with the methods of this class or with the functions of {@link jets}, which also take plain numbers.
 */
export class ScalarJet {
  /** @internal */
  constructor(readonly raw: W.WScalarJet) {}
  /** `value + rate·t` with all derivatives by t up to an order. */
  static variable(value: number, rate = 1, order = 1): ScalarJet {
    return new ScalarJet(W.WScalarJet.variable(value, rate, order));
  }
  /** A number with its first derivatives along some directions. */
  static fromRates(value: number, rates: VectorLike): ScalarJet {
    return new ScalarJet(W.WScalarJet.fromRates(value, f64(rates)));
  }
  get value(): number {
    return this.raw.value;
  }
  /** For {@link variable}, the derivative of order k; for {@link fromRates}, the rate along direction k − 1. */
  derivative(k = 1): number {
    return this.raw.derivative(k);
  }
  /** The rates along all directions. */
  get rates(): Float64Array {
    return this.raw.coefficients().slice(1);
  }
  /** A number without derivatives of the same kind. */
  constantLike(value: number): ScalarJet {
    return new ScalarJet(this.raw.constantLike(value));
  }
  add(o: NumberLike): ScalarJet {
    return new ScalarJet(typeof o === "number" ? this.raw.addNumber(o) : this.raw.add(o.raw));
  }
  sub(o: NumberLike): ScalarJet {
    return new ScalarJet(typeof o === "number" ? this.raw.addNumber(-o) : this.raw.subtract(o.raw));
  }
  mul(o: NumberLike): ScalarJet {
    return new ScalarJet(typeof o === "number" ? this.raw.timesNumber(o) : this.raw.times(o.raw));
  }
  div(o: NumberLike): ScalarJet {
    return new ScalarJet(typeof o === "number" ? this.raw.timesNumber(1 / o) : this.raw.divide(o.raw));
  }
  neg(): ScalarJet {
    return new ScalarJet(this.raw.timesNumber(-1));
  }
  pow(p: number): ScalarJet {
    return new ScalarJet(this.raw.pow(p));
  }
  atan2(x: NumberLike): ScalarJet {
    return new ScalarJet(this.raw.atan2(lift(x, this).raw));
  }
  exp(): ScalarJet {
    return new ScalarJet(this.raw.exp());
  }
  log(): ScalarJet {
    return new ScalarJet(this.raw.log());
  }
  sqrt(): ScalarJet {
    return new ScalarJet(this.raw.sqrt());
  }
  abs(): ScalarJet {
    return new ScalarJet(this.raw.abs());
  }
  sin(): ScalarJet {
    return new ScalarJet(this.raw.sin());
  }
  cos(): ScalarJet {
    return new ScalarJet(this.raw.cos());
  }
  tan(): ScalarJet {
    return new ScalarJet(this.raw.tan());
  }
  sinh(): ScalarJet {
    return new ScalarJet(this.raw.sinh());
  }
  cosh(): ScalarJet {
    return new ScalarJet(this.raw.cosh());
  }
  tanh(): ScalarJet {
    return new ScalarJet(this.raw.tanh());
  }
  asin(): ScalarJet {
    return new ScalarJet(this.raw.asin());
  }
  acos(): ScalarJet {
    return new ScalarJet(this.raw.acos());
  }
  atan(): ScalarJet {
    return new ScalarJet(this.raw.atan());
  }
}
const lift = (x: NumberLike, like: ScalarJet): ScalarJet => (typeof x === "number" ? like.constantLike(x) : x);

type Unary = <T extends NumberLike>(x: T) => T extends number ? number : ScalarJet;
const unary = (name: "exp" | "log" | "sqrt" | "abs" | "sin" | "cos" | "tan" | "sinh" | "cosh" | "tanh" | "asin" | "acos" | "atan"): Unary =>
  ((x: NumberLike) => (typeof x === "number" ? Math[name](x) : x[name]())) as Unary;
const binary =
  (plain: (a: number, b: number) => number, jet: "add" | "sub" | "mul" | "div" | "atan2") =>
  (a: NumberLike, b: NumberLike): NumberLike =>
    typeof a === "number" ? (typeof b === "number" ? plain(a, b) : b.constantLike(a)[jet](b)) : a[jet](b);

/** Arithmetic and functions that take plain numbers and {@link ScalarJet}s, so that one function works with both. */
export const jets = {
  add: binary((a, b) => a + b, "add"),
  sub: binary((a, b) => a - b, "sub"),
  mul: binary((a, b) => a * b, "mul"),
  div: binary((a, b) => a / b, "div"),
  atan2: binary(Math.atan2, "atan2"),
  exp: unary("exp"),
  log: unary("log"),
  sqrt: unary("sqrt"),
  abs: unary("abs"),
  sin: unary("sin"),
  cos: unary("cos"),
  tan: unary("tan"),
  sinh: unary("sinh"),
  cosh: unary("cosh"),
  tanh: unary("tanh"),
  asin: unary("asin"),
  acos: unary("acos"),
  atan: unary("atan"),
  /** The sum of the products of a list of numbers and a list of numbers. */
  dot(a: ArrayLike<NumberLike>, b: ArrayLike<NumberLike>): NumberLike {
    let s: NumberLike = 0;
    for (let i = 0; i < a.length; i++) s = jets.add(s, jets.mul(a[i], b[i]));
    return s;
  },
  value(x: NumberLike): number {
    return typeof x === "number" ? x : x.value;
  },
};

// ------------------------------------------------------------------------------------------------------------ multivectors
export type MultivectorLike = MultivectorJet | Multivector | number;

/** A multivector with its derivatives, the argument of the functions of {@link Calculus}. */
export class MultivectorJet {
  /** @internal */
  constructor(readonly raw: W.WMultivectorJet) {}
  /** `value + direction·t` with all derivatives by t up to an order. */
  static variable(value: Multivector, direction: Multivector, order = 1): MultivectorJet {
    return new MultivectorJet(W.WMultivectorJet.variable(value.raw, direction.raw, order));
  }
  /** The sum of `x_i M_i`. */
  static combination(numbers: ScalarJet[], multivectors: Multivector[]): MultivectorJet {
    const terms = numbers.map((x, i) => W.WMultivectorJet.scaled(x.raw, multivectors[i].raw));
    return new MultivectorJet(terms.reduce((a, b) => a.add(b)));
  }
  get value(): Multivector {
    return new Multivector(this.raw.value());
  }
  derivative(k = 1): Multivector {
    return new Multivector(this.raw.derivative(k));
  }
  private other(o: MultivectorLike): W.WMultivectorJet {
    return typeof o === "number" ? this.raw.scalarLike(o) : o instanceof Multivector ? this.raw.constantLike(o.raw) : o.raw;
  }
  gp(o: MultivectorLike): MultivectorJet {
    return new MultivectorJet(this.raw.gp(this.other(o)));
  }
  op(o: MultivectorLike): MultivectorJet {
    return new MultivectorJet(this.raw.op(this.other(o)));
  }
  lc(o: MultivectorLike): MultivectorJet {
    return new MultivectorJet(this.raw.lc(this.other(o)));
  }
  rc(o: MultivectorLike): MultivectorJet {
    return new MultivectorJet(this.raw.rc(this.other(o)));
  }
  fdp(o: MultivectorLike): MultivectorJet {
    return new MultivectorJet(this.raw.fdp(this.other(o)));
  }
  commutator(o: MultivectorLike): MultivectorJet {
    return new MultivectorJet(this.raw.commutator(this.other(o)));
  }
  add(o: MultivectorLike): MultivectorJet {
    return new MultivectorJet(this.raw.add(this.other(o)));
  }
  sub(o: MultivectorLike): MultivectorJet {
    return new MultivectorJet(this.raw.subtract(this.other(o)));
  }
  times(s: NumberLike): MultivectorJet {
    return new MultivectorJet(typeof s === "number" ? this.raw.times(s) : this.raw.timesJet(s.raw));
  }
  sp(o: MultivectorLike): ScalarJet {
    return new ScalarJet(this.raw.sp(this.other(o)));
  }
  normSquared(): ScalarJet {
    return new ScalarJet(this.raw.normSquared());
  }
  norm(): ScalarJet {
    return new ScalarJet(this.raw.norm());
  }
  /**
   * A multivector whose derivatives are zero. A derivative in the function of another derivative needs such a point if only its function, and not its point,
   * depends on the outer variable: `Calculus.differential((z) => y.gp(z), y.constantLike(a), b)`.
   */
  constantLike(value: Multivector): MultivectorJet {
    return new MultivectorJet(this.raw.constantLike(value.raw));
  }
  /** A number without derivatives, as a multivector of the same kind. */
  scalarLike(value: number): MultivectorJet {
    return new MultivectorJet(this.raw.scalarLike(value));
  }
  /** The coefficient of a basis blade, given by the indices of its vectors from 0. */
  get(...indices: number[]): ScalarJet {
    return new ScalarJet(this.raw.get(Uint32Array.from(indices)));
  }
  grade(k: number): MultivectorJet {
    return new MultivectorJet(this.raw.grade(k));
  }
  reverse(): MultivectorJet {
    return new MultivectorJet(this.raw.reverse());
  }
  gradeInvolution(): MultivectorJet {
    return new MultivectorJet(this.raw.gradeInvolution());
  }
  dual(): MultivectorJet {
    return new MultivectorJet(this.raw.dual());
  }
  undual(): MultivectorJet {
    return new MultivectorJet(this.raw.undual());
  }
  inverse(): MultivectorJet {
    return new MultivectorJet(this.raw.inverse());
  }
  normalized(): MultivectorJet {
    return new MultivectorJet(this.raw.normalized());
  }
  exp(): MultivectorJet {
    return new MultivectorJet(this.raw.exp());
  }
  pow(n: number): MultivectorJet {
    return new MultivectorJet(this.raw.pow(n));
  }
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
export const wrap =
  (f: MultivectorFunction) =>
  (raw: W.WMultivectorJet): W.WMultivectorJet => {
    const x = new MultivectorJet(raw);
    const y = f(x);
    // The caller takes the result, so an object that the function may still hold is copied.
    if (y instanceof ScalarJet) return W.WMultivectorJet.fromScalar(raw, y.raw);
    if (y instanceof MultivectorJet) return y.raw.copy();
    return typeof y === "number" ? raw.scalarLike(y) : raw.constantLike(y.raw);
  };
/** The point of a derivative: a multivector, or a multivector with derivatives in the function of another derivative. The result is of the same kind. */
export type Point = Multivector | MultivectorJet;
const operator = <P extends Point>(name: string, f: MultivectorFunction, x: P, o: VariableOptions): P => {
  const rest = [o.grades && Uint32Array.from(o.grades), o.dimension, o.within && o.within.raw.copy(), o.euclidean ?? false] as const;
  return (
    x instanceof MultivectorJet
      ? new MultivectorJet(W.calculusOperatorOfJet(name, wrap(f), x.raw, ...rest))
      : new Multivector(W.calculusOperator(name, wrap(f), x.raw, ...rest))
  ) as P;
};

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
export const Calculus = {
  /** `∂F`, the derivative by a multivector, or by a k-vector with the option `grades`. */
  derivative<P extends Point>(f: MultivectorFunction, x: P, options: VariableOptions = {}): P {
    return operator("derivative", f, x, options);
  },
  /** The vector derivative `∂F`, the sum of the divergence and the curl. */
  vectorDerivative<P extends Point>(f: MultivectorFunction, x: P, options: VariableOptions = {}): P {
    return operator("full", f, x, options);
  },
  /** The derivative of a scalar function. */
  gradient<P extends Point>(f: MultivectorFunction, x: P, options: VariableOptions = {}): P {
    return operator("derivative", f, x, options);
  },
  divergence<P extends Point>(f: MultivectorFunction, x: P, options: VariableOptions = {}): P {
    return operator("divergence", f, x, options);
  },
  curl<P extends Point>(f: MultivectorFunction, x: P, options: VariableOptions = {}): P {
    return operator("curl", f, x, options);
  },
  laplacian<P extends Point>(f: MultivectorFunction, x: P, options: VariableOptions = {}): P {
    return operator("laplacian", f, x, options);
  },
  /** The derivative of `F(x + t a)` by t at zero, of the given order. */
  differential<P extends Point>(f: MultivectorFunction, x: P, a: Point, order = 1): P {
    if (x instanceof Multivector && a instanceof Multivector) return new Multivector(W.calculusDifferential(wrap(f), x.raw, a.raw, order)) as P;
    const like = (x instanceof MultivectorJet ? x : a) as MultivectorJet;
    const jet = (p: Point) => (p instanceof MultivectorJet ? p.raw : like.raw.constantLike(p.raw));
    return new MultivectorJet(W.calculusDifferentialOfJet(wrap(f), jet(x), jet(a), order)) as unknown as P;
  },
  /** The adjoint of the differential, applied to b. */
  adjoint(f: MultivectorFunction, x: Multivector, b: Multivector, options: VariableOptions = {}): Multivector {
    return new Multivector(
      W.calculusAdjoint(wrap(f), x.raw, b.raw, options.grades && Uint32Array.from(options.grades), options.dimension, options.euclidean ?? false),
    );
  },
};

/** The tangent space and the curvature of a surface at one point. */
export class ManifoldPoint extends Handle<W.WManifoldPoint> {
  /** The point with the coordinates u of a surface `x(u)`. */
  static fromParametrization(f: (u: ScalarJet[]) => MultivectorJet, u: VectorLike, dimension?: number): ManifoldPoint {
    const g = (items: W.WScalarJet[]) => f(items.map((x) => new ScalarJet(x))).raw.copy();
    return new ManifoldPoint(W.WManifoldPoint.fromParametrization(g, f64(u), dimension));
  }
  /** A point of the surface with the equations `f(x) = 0`. */
  static fromEquations(f: (x: MultivectorJet) => ScalarJet[], x: Multivector, dimension?: number): ManifoldPoint {
    return new ManifoldPoint(W.WManifoldPoint.fromEquations((y: W.WMultivectorJet) => f(new MultivectorJet(y)).map((s) => s.raw.copy()), x.raw, dimension));
  }
  get position(): Multivector {
    return new Multivector(this.raw.position());
  }
  get tangentBlade(): Multivector {
    return new Multivector(this.raw.tangentBlade());
  }
  normal(): Multivector {
    return new Multivector(this.raw.normal());
  }
  get gramMatrix(): Matrix {
    const g = this.raw.gramMatrix();
    const m = Math.round(Math.sqrt(g.length));
    return mat(g, m, m);
  }
  principalCurvatures(): Float64Array {
    return this.raw.principalCurvatures();
  }
  meanCurvature(): number {
    return this.raw.meanCurvature();
  }
  scalarCurvature(): number {
    return this.raw.scalarCurvature();
  }
  shapeOperator(a: Multivector): Multivector {
    return new Multivector(this.raw.shapeOperator(a.raw));
  }
  curvatureBivector(a: Multivector, b: Multivector): Multivector {
    return new Multivector(this.raw.curvatureBivector(a.raw, b.raw));
  }
  /** The derivative of a field by the position in the surface. */
  vectorDerivative(f: MultivectorFunction, part: "full" | "inner" | "outer" = "full", covariant = false): Multivector {
    return new Multivector(this.raw.vectorDerivative(wrap(f), part, covariant));
  }
  laplacian(f: MultivectorFunction): Multivector {
    return new Multivector(this.raw.laplacian(wrap(f)));
  }
}

// ---------------------------------------------------------------------------------------------- objects of a quadratic space
const number = (s: NumberLike, count: number): W.WScalarJet => (typeof s === "number" ? W.WScalarJet.fromRates(s, new Float64Array(count)) : s.raw);

const direction = (k: number, count: number): number => {
  if (!(k >= 1 && k <= count)) throw new Error(`the directions are counted from 1 to ${count}, got ${k}`);
  return k;
};

/** A vector of a space with its rates. */
export class VectorTangent {
  /** @internal */
  constructor(readonly raw: W.WVectorTangent, readonly space: Space) {}
  /** Rates by rows, one row for each direction. */
  static withRates(space: Space, value: VectorLike, rates: MatrixLike): VectorTangent {
    return new VectorTangent(W.WVectorTangent.withRates(space.raw, f64(value), Matrix.from(rates).data), space);
  }
  static constant(space: Space, value: VectorLike, count: number): VectorTangent {
    return new VectorTangent(W.WVectorTangent.constant(space.raw, f64(value), count), space);
  }
  /** The number of directions. */
  get count(): number {
    return this.raw.count;
  }
  get value(): Float64Array {
    return this.raw.value();
  }
  derivative(k = 1): Float64Array {
    return this.raw.rate(direction(k, this.count));
  }
  component(i: number): ScalarJet {
    return new ScalarJet(this.raw.component(i));
  }
  components(): ScalarJet[] {
    return Array.from(this.value, (_, i) => this.component(i));
  }
  private other(o: VectorTangent | VectorLike): W.WVectorTangent {
    return o instanceof VectorTangent ? o.raw : W.WVectorTangent.constant(this.space.raw, f64(o), this.count);
  }
  add(o: VectorTangent | VectorLike): VectorTangent {
    return new VectorTangent(this.raw.add(this.other(o)), this.space);
  }
  sub(o: VectorTangent | VectorLike): VectorTangent {
    return new VectorTangent(this.raw.subtract(this.other(o)), this.space);
  }
  times(s: NumberLike): VectorTangent {
    return new VectorTangent(this.raw.times(number(s, this.count)), this.space);
  }
  innerProduct(o: VectorTangent | VectorLike): ScalarJet {
    return new ScalarJet(this.raw.innerProduct(this.other(o)));
  }
  /** The Euclidean scalar product of the components. */
  dot(o: VectorTangent | VectorLike): ScalarJet {
    return new ScalarJet(this.raw.dot(this.other(o)));
  }
  norm(): ScalarJet {
    return new ScalarJet(this.raw.norm());
  }
  normSquared(): ScalarJet {
    return new ScalarJet(this.raw.normSquared());
  }
  outerProduct(o: VectorTangent | VectorLike): BivectorTangent {
    return new BivectorTangent(this.raw.outerProduct(this.other(o)), this.space);
  }
  toSubspace(): SubspaceTangent {
    return new SubspaceTangent(this.raw.toSubspace(), this.space);
  }
}

/** A bivector with its rates. */
export class BivectorTangent {
  /** @internal */
  constructor(readonly raw: W.WBivectorTangent, readonly space: Space) {}
  static constant(space: Space, value: Bivector, count: number): BivectorTangent {
    return new BivectorTangent(W.WBivectorTangent.constant(value.raw, count), space);
  }
  get count(): number {
    return this.raw.count;
  }
  get value(): Bivector {
    return new Bivector(this.raw.value());
  }
  /** The coefficients of `e_i ∧ e_j` with i < j of the rate along direction k, counted from 1. */
  derivative(k = 1): Float64Array {
    return this.raw.rate(direction(k, this.count));
  }
  coefficient(i: number, j: number): ScalarJet {
    return new ScalarJet(this.raw.coefficient(i, j));
  }
  add(o: BivectorTangent): BivectorTangent {
    return new BivectorTangent(this.raw.add(o.raw), this.space);
  }
  times(s: NumberLike): BivectorTangent {
    return new BivectorTangent(this.raw.times(number(s, this.count)), this.space);
  }
  innerProduct(o: BivectorTangent): ScalarJet {
    return new ScalarJet(this.raw.innerProduct(o.raw));
  }
  normSquared(): ScalarJet {
    return new ScalarJet(this.raw.normSquared());
  }
  /** The versor `exp(B)`. */
  exp(): SimilitudeTangent {
    return new SimilitudeTangent(this.raw.exp(), this.space);
  }
}

/** A blade with its rates. */
export class SubspaceTangent {
  /** @internal */
  constructor(readonly raw: W.WSubspaceTangent, readonly space: Space) {}
  static constant(space: Space, value: Subspace, count: number): SubspaceTangent {
    return new SubspaceTangent(W.WSubspaceTangent.constant(value.raw, count), space);
  }
  get count(): number {
    return this.raw.count;
  }
  get value(): Subspace {
    return new Subspace(this.raw.value());
  }
  /** The coordinates of the rate along direction k, counted from 1: the turn of the subspace, and the relative rate of the weight. */
  derivative(k = 1): Float64Array {
    return this.raw.rate(direction(k, this.count));
  }
  weight(): ScalarJet {
    return new ScalarJet(this.raw.weight());
  }
  private blade(o: SubspaceTangent | Subspace): W.WSubspaceTangent {
    return o instanceof SubspaceTangent ? o.raw : W.WSubspaceTangent.constant(o.raw, this.count);
  }
  private vector(o: VectorTangent | VectorLike): W.WVectorTangent {
    return o instanceof VectorTangent ? o.raw : W.WVectorTangent.constant(this.space.raw, f64(o), this.count);
  }
  private made(raw: W.WSubspaceTangent): SubspaceTangent {
    return new SubspaceTangent(raw, this.space);
  }
  times(s: NumberLike): SubspaceTangent {
    return this.made(this.raw.times(number(s, this.count)));
  }
  outerProduct(o: SubspaceTangent | Subspace): SubspaceTangent {
    return this.made(this.raw.gaOp(this.blade(o)));
  }
  leftContraction(o: SubspaceTangent | Subspace): SubspaceTangent {
    return this.made(this.raw.leftContraction(this.blade(o)));
  }
  innerProduct(o: SubspaceTangent | Subspace): ScalarJet {
    return new ScalarJet(this.raw.innerProduct(this.blade(o)));
  }
  magnitudeSquared(): ScalarJet {
    return new ScalarJet(this.raw.magnitudeSquared());
  }
  dual(): SubspaceTangent {
    return this.made(this.raw.gaDual());
  }
  undual(): SubspaceTangent {
    return this.made(this.raw.gaUndual());
  }
  join(o: SubspaceTangent | Subspace): SubspaceTangent {
    return this.made(this.raw.join(this.blade(o)));
  }
  meet(o: SubspaceTangent | Subspace): SubspaceTangent {
    return this.made(this.raw.meet(this.blade(o)));
  }
  projectVector(v: VectorTangent | VectorLike): VectorTangent {
    return new VectorTangent(this.raw.projectVector(this.vector(v)), this.space);
  }
  rejectVector(v: VectorTangent | VectorLike): VectorTangent {
    return new VectorTangent(this.raw.rejectVector(this.vector(v)), this.space);
  }
  reflectVector(v: VectorTangent | VectorLike): VectorTangent {
    return new VectorTangent(this.raw.reflectVector(this.vector(v)), this.space);
  }
  projectSubspace(o: SubspaceTangent | Subspace): SubspaceTangent {
    return this.made(this.raw.projectSubspace(this.blade(o)));
  }
  geodesicDistance(o: SubspaceTangent | Subspace): ScalarJet {
    return new ScalarJet(this.raw.geodesicDistance(this.blade(o)));
  }
  toVector(): VectorTangent {
    return new VectorTangent(this.raw.toVector(), this.space);
  }
}

/** A versor with its rates. */
export class SimilitudeTangent {
  /** @internal */
  constructor(readonly raw: W.WSimilitudeTangent, readonly space: Space) {}
  static constant(space: Space, value: Similitude, count: number): SimilitudeTangent {
    return new SimilitudeTangent(W.WSimilitudeTangent.constant(value.raw, count), space);
  }
  get count(): number {
    return this.raw.count;
  }
  get value(): Similitude {
    return new Similitude(this.raw.value());
  }
  /** The coordinates of the rate along direction k, counted from 1: the bivector of the motion, and the relative rate of the scale. */
  derivative(k = 1): Float64Array {
    return this.raw.rate(direction(k, this.count));
  }
  private made(raw: W.WSimilitudeTangent): SimilitudeTangent {
    return new SimilitudeTangent(raw, this.space);
  }
  private versor(o: SimilitudeTangent | Similitude): W.WSimilitudeTangent {
    return o instanceof SimilitudeTangent ? o.raw : W.WSimilitudeTangent.constant(o.raw, this.count);
  }
  compose(o: SimilitudeTangent | Similitude): SimilitudeTangent {
    return this.made(this.raw.compose(this.versor(o)));
  }
  inverse(): SimilitudeTangent {
    return this.made(this.raw.inverse());
  }
  logarithm(): BivectorTangent {
    return new BivectorTangent(this.raw.logarithm(), this.space);
  }
  mapVector(v: VectorTangent | VectorLike): VectorTangent {
    const x = v instanceof VectorTangent ? v.raw : W.WVectorTangent.constant(this.space.raw, f64(v), this.count);
    return new VectorTangent(this.raw.mapVector(x), this.space);
  }
  mapSubspace(s: SubspaceTangent | Subspace): SubspaceTangent {
    const x = s instanceof SubspaceTangent ? s.raw : W.WSubspaceTangent.constant(s.raw, this.count);
    return new SubspaceTangent(this.raw.mapSubspace(x), this.space);
  }
}

export type SpaceObject = Bivector | Subspace | Similitude;
export type Tangent<X> = X extends Bivector ? BivectorTangent : X extends Subspace ? SubspaceTangent : X extends Similitude ? SimilitudeTangent : VectorTangent;
export type TangentResult = ScalarJet | VectorTangent | BivectorTangent | SubspaceTangent | SimilitudeTangent;
const rateOf = (y: TangentResult, k: number): Float64Array => (y instanceof ScalarJet ? Float64Array.of(y.derivative(k + 1)) : y.derivative(k + 1));
const rateSize = (x: SpaceObject | VectorLike): number => {
  if (x instanceof Subspace) return W.WSubspaceTangent.rateDimension(x.raw);
  if (x instanceof Similitude) return W.WSimilitudeTangent.rateDimension(x.raw);
  if (x instanceof Bivector) return (x.dimensions * (x.dimensions - 1)) / 2;
  return x.length;
};
const tangentOf = (space: Space, x: SpaceObject | VectorLike, rates: Float64Array): TangentResult => {
  if (x instanceof Subspace) return new SubspaceTangent(W.WSubspaceTangent.withRates(x.raw, rates), space);
  if (x instanceof Similitude) return new SimilitudeTangent(W.WSimilitudeTangent.withRates(x.raw, rates), space);
  if (x instanceof Bivector) return new BivectorTangent(W.WBivectorTangent.withRates(x.raw, rates), space);
  return new VectorTangent(W.WVectorTangent.withRates(space.raw, f64(x), rates), space);
};

/**
 * Derivatives of functions of vectors, bivectors, blades and versors of a space.
 *
 * The rate of an object has coordinates: the components of a vector, the coefficients of `e_i ∧ e_j` with i < j of a bivector, the turn and the
 * relative rate of the weight of a blade, and the bivector and the relative rate of the scale of a versor.
 */
export const SpaceCalculus = {
  /** The number of coordinates of a rate. */
  rateDimension: rateSize,
  /** The rate of `f(x)` when x moves with the given rate. */
  differential<X extends SpaceObject | VectorLike>(space: Space, f: (x: Tangent<X>) => TangentResult, x: X, rate: VectorLike): Float64Array {
    return rateOf(f(tangentOf(space, x, f64(rate)) as Tangent<X>), 0);
  },
  /** The matrix of the differential in the coordinates of the rates. */
  jacobian<X extends SpaceObject | VectorLike>(space: Space, f: (x: Tangent<X>) => TangentResult, x: X): Matrix {
    const n = rateSize(x);
    const y = f(tangentOf(space, x, Matrix.identity(n).data) as Tangent<X>);
    return Matrix.fromColumns(Array.from({ length: n }, (_, k) => rateOf(y, k)));
  },
  /** The coordinates of the gradient of a scalar function. */
  gradient<X extends SpaceObject | VectorLike>(space: Space, f: (x: Tangent<X>) => ScalarJet, x: X, euclidean = false): Float64Array {
    const d = SpaceCalculus.jacobian(space, f, x).data;
    if (x instanceof Subspace) return W.WSubspaceTangent.gradientFrom(x.raw, d);
    if (x instanceof Similitude) return W.WSimilitudeTangent.gradientFrom(x.raw, d);
    if (x instanceof Bivector) return W.WBivectorTangent.gradientFrom(x.raw, d, euclidean);
    return W.WVectorTangent.gradientFrom(space.raw, f64(x), d, euclidean);
  },
  /** The bivector of the shortest turn from one subspace to another. */
  geodesicLogarithm(start: Subspace, target: Subspace): Bivector {
    return new Bivector(W.geodesicLogarithm(start.raw, target.raw));
  },
  /** The subspace after the turn with a bivector. */
  geodesicExponential(start: Subspace, direction: Bivector): Subspace {
    return new Subspace(W.geodesicExponential(start.raw, direction.raw));
  },
  parallelTransport(start: Subspace, direction: Bivector, moved: Bivector): Bivector {
    return new Bivector(W.parallelTransport(start.raw, direction.raw, moved.raw));
  },
  sectionalCurvature(start: Subspace, a: Bivector, b: Bivector): number {
    return W.sectionalCurvature(start.raw, a.raw, b.raw);
  },
};

/** Encoders and decoders of PGA and CGA for objects with rates. */
export class GeometryCalculus extends Handle<W.WGeometryCalculus> {
  private constructor(raw: W.WGeometryCalculus, private readonly euclidean: Space, private readonly blades: Space, readonly count: number) {
    super(raw);
  }
  static pga(space: Pga, count: number): GeometryCalculus {
    const s = space.galileanSpace();
    return new GeometryCalculus(W.WGeometryCalculus.pga(space.raw, count), Space.euclidean(s.dimensions - 1), s, count);
  }
  static cga(space: Cga, count: number): GeometryCalculus {
    return new GeometryCalculus(W.WGeometryCalculus.cga(space.raw, count), space.euclideanSpace(), space.minkowskiSpace(), count);
  }
  private v(x: VectorTangent | VectorLike): W.WVectorTangent {
    return x instanceof VectorTangent ? x.raw : W.WVectorTangent.constant(this.euclidean.raw, f64(x), this.count);
  }
  private b(x: SubspaceTangent | Subspace): W.WSubspaceTangent {
    return x instanceof SubspaceTangent ? x.raw : W.WSubspaceTangent.constant(x.raw, this.count);
  }
  point(x: VectorTangent | VectorLike): SubspaceTangent {
    return new SubspaceTangent(this.raw.point(this.v(x)), this.blades);
  }
  decodePoint(p: SubspaceTangent | Subspace): VectorTangent {
    return new VectorTangent(this.raw.decodePoint(this.b(p)), this.euclidean);
  }
  translation(a: VectorTangent | VectorLike): SimilitudeTangent {
    return new SimilitudeTangent(this.raw.translation(this.v(a)), this.blades);
  }
  rotationAroundAxis3d(point: VectorTangent | VectorLike, axis: VectorTangent | VectorLike, angle: NumberLike): SimilitudeTangent {
    return new SimilitudeTangent(this.raw.rotationAroundAxis3D(this.v(point), this.v(axis), number(angle, this.count)), this.blades);
  }
  rotationAroundPoint2d(point: VectorTangent | VectorLike, angle: NumberLike): SimilitudeTangent {
    return new SimilitudeTangent(this.raw.rotationAroundPoint2D(this.v(point), number(angle, this.count)), this.blades);
  }
  /** The dilation about a point (CGA). */
  scaling(center: VectorTangent | VectorLike, factor: NumberLike): SimilitudeTangent {
    return new SimilitudeTangent(this.raw.scaling(this.v(center), number(factor, this.count)), this.blades);
  }
  /** The hyper-sphere as a dual vector (CGA). */
  ipnsHyperSphere(center: VectorTangent | VectorLike, squaredRadius: NumberLike): SubspaceTangent {
    return new SubspaceTangent(this.raw.ipnsHyperSphere(this.v(center), number(squaredRadius, this.count)), this.blades);
  }
  decodeIpnsHyperSphere(s: SubspaceTangent | Subspace): { center: VectorTangent; squaredRadius: ScalarJet } {
    return { center: new VectorTangent(this.raw.sphereCenter(this.b(s)), this.euclidean), squaredRadius: new ScalarJet(this.raw.sphereSquaredRadius(this.b(s))) };
  }
  decodeOpnsRound(s: SubspaceTangent | Subspace): { center: VectorTangent; squaredRadius: ScalarJet } {
    return { center: new VectorTangent(this.raw.roundCenter(this.b(s)), this.euclidean), squaredRadius: new ScalarJet(this.raw.roundSquaredRadius(this.b(s))) };
  }
}
