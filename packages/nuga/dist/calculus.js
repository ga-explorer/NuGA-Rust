/** Geometric calculus: derivatives of functions of multivectors and of the objects of a quadratic space (Rust module `nuga::calculus`). */
import * as W from "../wasm/nuga_wasm.js";
import { Bivector, Multivector, Similitude, Space, Subspace } from "./core.js";
import { f64, Handle, mat, Matrix } from "./internal.js";
// Jets are small and many, so only the finalizer of the WebAssembly bindings releases them.
/**
 * A number with its derivatives. The functions that {@link SpaceCalculus}, {@link Calculus} and the filters call get such numbers, and they
 * compute with the methods of this class or with the functions of {@link jets}, which also take plain numbers.
 */
export class ScalarJet {
    /** @internal */
    constructor(raw) {
        this.raw = raw;
    }
    /** `value + rate·t` with all derivatives by t up to an order. */
    static variable(value, rate = 1, order = 1) {
        return new ScalarJet(W.WScalarJet.variable(value, rate, order));
    }
    /** A number with its first derivatives along some directions. */
    static fromRates(value, rates) {
        return new ScalarJet(W.WScalarJet.fromRates(value, f64(rates)));
    }
    get value() {
        return this.raw.value;
    }
    /** For {@link variable}, the derivative of order k; for {@link fromRates}, the rate along direction k − 1. */
    derivative(k = 1) {
        return this.raw.derivative(k);
    }
    /** The rates along all directions. */
    get rates() {
        return this.raw.coefficients().slice(1);
    }
    /** A number without derivatives of the same kind. */
    constantLike(value) {
        return new ScalarJet(this.raw.constantLike(value));
    }
    add(o) {
        return new ScalarJet(typeof o === "number" ? this.raw.addNumber(o) : this.raw.add(o.raw));
    }
    sub(o) {
        return new ScalarJet(typeof o === "number" ? this.raw.addNumber(-o) : this.raw.subtract(o.raw));
    }
    mul(o) {
        return new ScalarJet(typeof o === "number" ? this.raw.timesNumber(o) : this.raw.times(o.raw));
    }
    div(o) {
        return new ScalarJet(typeof o === "number" ? this.raw.timesNumber(1 / o) : this.raw.divide(o.raw));
    }
    neg() {
        return new ScalarJet(this.raw.timesNumber(-1));
    }
    pow(p) {
        return new ScalarJet(this.raw.pow(p));
    }
    atan2(x) {
        return new ScalarJet(this.raw.atan2(lift(x, this).raw));
    }
    exp() {
        return new ScalarJet(this.raw.exp());
    }
    log() {
        return new ScalarJet(this.raw.log());
    }
    sqrt() {
        return new ScalarJet(this.raw.sqrt());
    }
    abs() {
        return new ScalarJet(this.raw.abs());
    }
    sin() {
        return new ScalarJet(this.raw.sin());
    }
    cos() {
        return new ScalarJet(this.raw.cos());
    }
    tan() {
        return new ScalarJet(this.raw.tan());
    }
    sinh() {
        return new ScalarJet(this.raw.sinh());
    }
    cosh() {
        return new ScalarJet(this.raw.cosh());
    }
    tanh() {
        return new ScalarJet(this.raw.tanh());
    }
    asin() {
        return new ScalarJet(this.raw.asin());
    }
    acos() {
        return new ScalarJet(this.raw.acos());
    }
    atan() {
        return new ScalarJet(this.raw.atan());
    }
}
const lift = (x, like) => (typeof x === "number" ? like.constantLike(x) : x);
const unary = (name) => ((x) => (typeof x === "number" ? Math[name](x) : x[name]()));
const binary = (plain, jet) => (a, b) => typeof a === "number" ? (typeof b === "number" ? plain(a, b) : b.constantLike(a)[jet](b)) : a[jet](b);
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
    dot(a, b) {
        let s = 0;
        for (let i = 0; i < a.length; i++)
            s = jets.add(s, jets.mul(a[i], b[i]));
        return s;
    },
    value(x) {
        return typeof x === "number" ? x : x.value;
    },
};
/** A multivector with its derivatives, the argument of the functions of {@link Calculus}. */
export class MultivectorJet {
    /** @internal */
    constructor(raw) {
        this.raw = raw;
    }
    /** `value + direction·t` with all derivatives by t up to an order. */
    static variable(value, direction, order = 1) {
        return new MultivectorJet(W.WMultivectorJet.variable(value.raw, direction.raw, order));
    }
    /** The sum of `x_i M_i`. */
    static combination(numbers, multivectors) {
        const terms = numbers.map((x, i) => W.WMultivectorJet.scaled(x.raw, multivectors[i].raw));
        return new MultivectorJet(terms.reduce((a, b) => a.add(b)));
    }
    get value() {
        return new Multivector(this.raw.value());
    }
    derivative(k = 1) {
        return new Multivector(this.raw.derivative(k));
    }
    other(o) {
        return typeof o === "number" ? this.raw.scalarLike(o) : o instanceof Multivector ? this.raw.constantLike(o.raw) : o.raw;
    }
    gp(o) {
        return new MultivectorJet(this.raw.gp(this.other(o)));
    }
    op(o) {
        return new MultivectorJet(this.raw.op(this.other(o)));
    }
    lc(o) {
        return new MultivectorJet(this.raw.lc(this.other(o)));
    }
    rc(o) {
        return new MultivectorJet(this.raw.rc(this.other(o)));
    }
    fdp(o) {
        return new MultivectorJet(this.raw.fdp(this.other(o)));
    }
    commutator(o) {
        return new MultivectorJet(this.raw.commutator(this.other(o)));
    }
    add(o) {
        return new MultivectorJet(this.raw.add(this.other(o)));
    }
    sub(o) {
        return new MultivectorJet(this.raw.subtract(this.other(o)));
    }
    times(s) {
        return new MultivectorJet(typeof s === "number" ? this.raw.times(s) : this.raw.timesJet(s.raw));
    }
    sp(o) {
        return new ScalarJet(this.raw.sp(this.other(o)));
    }
    normSquared() {
        return new ScalarJet(this.raw.normSquared());
    }
    norm() {
        return new ScalarJet(this.raw.norm());
    }
    /**
     * A multivector whose derivatives are zero. A derivative in the function of another derivative needs such a point if only its function, and not its point,
     * depends on the outer variable: `Calculus.differential((z) => y.gp(z), y.constantLike(a), b)`.
     */
    constantLike(value) {
        return new MultivectorJet(this.raw.constantLike(value.raw));
    }
    /** A number without derivatives, as a multivector of the same kind. */
    scalarLike(value) {
        return new MultivectorJet(this.raw.scalarLike(value));
    }
    /** The coefficient of a basis blade, given by the indices of its vectors from 0. */
    get(...indices) {
        return new ScalarJet(this.raw.get(Uint32Array.from(indices)));
    }
    grade(k) {
        return new MultivectorJet(this.raw.grade(k));
    }
    reverse() {
        return new MultivectorJet(this.raw.reverse());
    }
    gradeInvolution() {
        return new MultivectorJet(this.raw.gradeInvolution());
    }
    dual() {
        return new MultivectorJet(this.raw.dual());
    }
    undual() {
        return new MultivectorJet(this.raw.undual());
    }
    inverse() {
        return new MultivectorJet(this.raw.inverse());
    }
    normalized() {
        return new MultivectorJet(this.raw.normalized());
    }
    exp() {
        return new MultivectorJet(this.raw.exp());
    }
    pow(n) {
        return new MultivectorJet(this.raw.pow(n));
    }
}
/** @internal */
export const wrap = (f) => (raw) => {
    const x = new MultivectorJet(raw);
    const y = f(x);
    // The caller takes the result, so an object that the function may still hold is copied.
    if (y instanceof ScalarJet)
        return W.WMultivectorJet.fromScalar(raw, y.raw);
    if (y instanceof MultivectorJet)
        return y.raw.copy();
    return typeof y === "number" ? raw.scalarLike(y) : raw.constantLike(y.raw);
};
const operator = (name, f, x, o) => {
    const rest = [o.grades && Uint32Array.from(o.grades), o.dimension, o.within && o.within.raw.copy(), o.euclidean ?? false];
    return (x instanceof MultivectorJet
        ? new MultivectorJet(W.calculusOperatorOfJet(name, wrap(f), x.raw, ...rest))
        : new Multivector(W.calculusOperator(name, wrap(f), x.raw, ...rest)));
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
    derivative(f, x, options = {}) {
        return operator("derivative", f, x, options);
    },
    /** The vector derivative `∂F`, the sum of the divergence and the curl. */
    vectorDerivative(f, x, options = {}) {
        return operator("full", f, x, options);
    },
    /** The derivative of a scalar function. */
    gradient(f, x, options = {}) {
        return operator("derivative", f, x, options);
    },
    divergence(f, x, options = {}) {
        return operator("divergence", f, x, options);
    },
    curl(f, x, options = {}) {
        return operator("curl", f, x, options);
    },
    laplacian(f, x, options = {}) {
        return operator("laplacian", f, x, options);
    },
    /** The derivative of `F(x + t a)` by t at zero, of the given order. */
    differential(f, x, a, order = 1) {
        if (x instanceof Multivector && a instanceof Multivector)
            return new Multivector(W.calculusDifferential(wrap(f), x.raw, a.raw, order));
        const like = (x instanceof MultivectorJet ? x : a);
        const jet = (p) => (p instanceof MultivectorJet ? p.raw : like.raw.constantLike(p.raw));
        return new MultivectorJet(W.calculusDifferentialOfJet(wrap(f), jet(x), jet(a), order));
    },
    /** The adjoint of the differential, applied to b. */
    adjoint(f, x, b, options = {}) {
        return new Multivector(W.calculusAdjoint(wrap(f), x.raw, b.raw, options.grades && Uint32Array.from(options.grades), options.dimension, options.euclidean ?? false));
    },
};
/** The tangent space and the curvature of a surface at one point. */
export class ManifoldPoint extends Handle {
    /** The point with the coordinates u of a surface `x(u)`. */
    static fromParametrization(f, u, dimension) {
        const g = (items) => f(items.map((x) => new ScalarJet(x))).raw.copy();
        return new ManifoldPoint(W.WManifoldPoint.fromParametrization(g, f64(u), dimension));
    }
    /** A point of the surface with the equations `f(x) = 0`. */
    static fromEquations(f, x, dimension) {
        return new ManifoldPoint(W.WManifoldPoint.fromEquations((y) => f(new MultivectorJet(y)).map((s) => s.raw.copy()), x.raw, dimension));
    }
    get position() {
        return new Multivector(this.raw.position());
    }
    get tangentBlade() {
        return new Multivector(this.raw.tangentBlade());
    }
    normal() {
        return new Multivector(this.raw.normal());
    }
    get gramMatrix() {
        const g = this.raw.gramMatrix();
        const m = Math.round(Math.sqrt(g.length));
        return mat(g, m, m);
    }
    principalCurvatures() {
        return this.raw.principalCurvatures();
    }
    meanCurvature() {
        return this.raw.meanCurvature();
    }
    scalarCurvature() {
        return this.raw.scalarCurvature();
    }
    shapeOperator(a) {
        return new Multivector(this.raw.shapeOperator(a.raw));
    }
    curvatureBivector(a, b) {
        return new Multivector(this.raw.curvatureBivector(a.raw, b.raw));
    }
    /** The derivative of a field by the position in the surface. */
    vectorDerivative(f, part = "full", covariant = false) {
        return new Multivector(this.raw.vectorDerivative(wrap(f), part, covariant));
    }
    laplacian(f) {
        return new Multivector(this.raw.laplacian(wrap(f)));
    }
}
// ---------------------------------------------------------------------------------------------- objects of a quadratic space
const number = (s, count) => (typeof s === "number" ? W.WScalarJet.fromRates(s, new Float64Array(count)) : s.raw);
const direction = (k, count) => {
    if (!(k >= 1 && k <= count))
        throw new Error(`the directions are counted from 1 to ${count}, got ${k}`);
    return k;
};
/** A vector of a space with its rates. */
export class VectorTangent {
    /** @internal */
    constructor(raw, space) {
        this.raw = raw;
        this.space = space;
    }
    /** Rates by rows, one row for each direction. */
    static withRates(space, value, rates) {
        return new VectorTangent(W.WVectorTangent.withRates(space.raw, f64(value), Matrix.from(rates).data), space);
    }
    static constant(space, value, count) {
        return new VectorTangent(W.WVectorTangent.constant(space.raw, f64(value), count), space);
    }
    /** The number of directions. */
    get count() {
        return this.raw.count;
    }
    get value() {
        return this.raw.value();
    }
    derivative(k = 1) {
        return this.raw.rate(direction(k, this.count));
    }
    component(i) {
        return new ScalarJet(this.raw.component(i));
    }
    components() {
        return Array.from(this.value, (_, i) => this.component(i));
    }
    other(o) {
        return o instanceof VectorTangent ? o.raw : W.WVectorTangent.constant(this.space.raw, f64(o), this.count);
    }
    add(o) {
        return new VectorTangent(this.raw.add(this.other(o)), this.space);
    }
    sub(o) {
        return new VectorTangent(this.raw.subtract(this.other(o)), this.space);
    }
    times(s) {
        return new VectorTangent(this.raw.times(number(s, this.count)), this.space);
    }
    innerProduct(o) {
        return new ScalarJet(this.raw.innerProduct(this.other(o)));
    }
    /** The Euclidean scalar product of the components. */
    dot(o) {
        return new ScalarJet(this.raw.dot(this.other(o)));
    }
    norm() {
        return new ScalarJet(this.raw.norm());
    }
    normSquared() {
        return new ScalarJet(this.raw.normSquared());
    }
    outerProduct(o) {
        return new BivectorTangent(this.raw.outerProduct(this.other(o)), this.space);
    }
    toSubspace() {
        return new SubspaceTangent(this.raw.toSubspace(), this.space);
    }
}
/** A bivector with its rates. */
export class BivectorTangent {
    /** @internal */
    constructor(raw, space) {
        this.raw = raw;
        this.space = space;
    }
    static constant(space, value, count) {
        return new BivectorTangent(W.WBivectorTangent.constant(value.raw, count), space);
    }
    get count() {
        return this.raw.count;
    }
    get value() {
        return new Bivector(this.raw.value());
    }
    /** The coefficients of `e_i ∧ e_j` with i < j of the rate along direction k, counted from 1. */
    derivative(k = 1) {
        return this.raw.rate(direction(k, this.count));
    }
    coefficient(i, j) {
        return new ScalarJet(this.raw.coefficient(i, j));
    }
    add(o) {
        return new BivectorTangent(this.raw.add(o.raw), this.space);
    }
    times(s) {
        return new BivectorTangent(this.raw.times(number(s, this.count)), this.space);
    }
    innerProduct(o) {
        return new ScalarJet(this.raw.innerProduct(o.raw));
    }
    normSquared() {
        return new ScalarJet(this.raw.normSquared());
    }
    /** The versor `exp(B)`. */
    exp() {
        return new SimilitudeTangent(this.raw.exp(), this.space);
    }
}
/** A blade with its rates. */
export class SubspaceTangent {
    /** @internal */
    constructor(raw, space) {
        this.raw = raw;
        this.space = space;
    }
    static constant(space, value, count) {
        return new SubspaceTangent(W.WSubspaceTangent.constant(value.raw, count), space);
    }
    get count() {
        return this.raw.count;
    }
    get value() {
        return new Subspace(this.raw.value());
    }
    /** The coordinates of the rate along direction k, counted from 1: the turn of the subspace, and the relative rate of the weight. */
    derivative(k = 1) {
        return this.raw.rate(direction(k, this.count));
    }
    weight() {
        return new ScalarJet(this.raw.weight());
    }
    blade(o) {
        return o instanceof SubspaceTangent ? o.raw : W.WSubspaceTangent.constant(o.raw, this.count);
    }
    vector(o) {
        return o instanceof VectorTangent ? o.raw : W.WVectorTangent.constant(this.space.raw, f64(o), this.count);
    }
    made(raw) {
        return new SubspaceTangent(raw, this.space);
    }
    times(s) {
        return this.made(this.raw.times(number(s, this.count)));
    }
    outerProduct(o) {
        return this.made(this.raw.gaOp(this.blade(o)));
    }
    leftContraction(o) {
        return this.made(this.raw.leftContraction(this.blade(o)));
    }
    innerProduct(o) {
        return new ScalarJet(this.raw.innerProduct(this.blade(o)));
    }
    magnitudeSquared() {
        return new ScalarJet(this.raw.magnitudeSquared());
    }
    dual() {
        return this.made(this.raw.gaDual());
    }
    undual() {
        return this.made(this.raw.gaUndual());
    }
    join(o) {
        return this.made(this.raw.join(this.blade(o)));
    }
    meet(o) {
        return this.made(this.raw.meet(this.blade(o)));
    }
    projectVector(v) {
        return new VectorTangent(this.raw.projectVector(this.vector(v)), this.space);
    }
    rejectVector(v) {
        return new VectorTangent(this.raw.rejectVector(this.vector(v)), this.space);
    }
    reflectVector(v) {
        return new VectorTangent(this.raw.reflectVector(this.vector(v)), this.space);
    }
    projectSubspace(o) {
        return this.made(this.raw.projectSubspace(this.blade(o)));
    }
    geodesicDistance(o) {
        return new ScalarJet(this.raw.geodesicDistance(this.blade(o)));
    }
    toVector() {
        return new VectorTangent(this.raw.toVector(), this.space);
    }
}
/** A versor with its rates. */
export class SimilitudeTangent {
    /** @internal */
    constructor(raw, space) {
        this.raw = raw;
        this.space = space;
    }
    static constant(space, value, count) {
        return new SimilitudeTangent(W.WSimilitudeTangent.constant(value.raw, count), space);
    }
    get count() {
        return this.raw.count;
    }
    get value() {
        return new Similitude(this.raw.value());
    }
    /** The coordinates of the rate along direction k, counted from 1: the bivector of the motion, and the relative rate of the scale. */
    derivative(k = 1) {
        return this.raw.rate(direction(k, this.count));
    }
    made(raw) {
        return new SimilitudeTangent(raw, this.space);
    }
    versor(o) {
        return o instanceof SimilitudeTangent ? o.raw : W.WSimilitudeTangent.constant(o.raw, this.count);
    }
    compose(o) {
        return this.made(this.raw.compose(this.versor(o)));
    }
    inverse() {
        return this.made(this.raw.inverse());
    }
    logarithm() {
        return new BivectorTangent(this.raw.logarithm(), this.space);
    }
    mapVector(v) {
        const x = v instanceof VectorTangent ? v.raw : W.WVectorTangent.constant(this.space.raw, f64(v), this.count);
        return new VectorTangent(this.raw.mapVector(x), this.space);
    }
    mapSubspace(s) {
        const x = s instanceof SubspaceTangent ? s.raw : W.WSubspaceTangent.constant(s.raw, this.count);
        return new SubspaceTangent(this.raw.mapSubspace(x), this.space);
    }
}
const rateOf = (y, k) => (y instanceof ScalarJet ? Float64Array.of(y.derivative(k + 1)) : y.derivative(k + 1));
const rateSize = (x) => {
    if (x instanceof Subspace)
        return W.WSubspaceTangent.rateDimension(x.raw);
    if (x instanceof Similitude)
        return W.WSimilitudeTangent.rateDimension(x.raw);
    if (x instanceof Bivector)
        return (x.dimensions * (x.dimensions - 1)) / 2;
    return x.length;
};
const tangentOf = (space, x, rates) => {
    if (x instanceof Subspace)
        return new SubspaceTangent(W.WSubspaceTangent.withRates(x.raw, rates), space);
    if (x instanceof Similitude)
        return new SimilitudeTangent(W.WSimilitudeTangent.withRates(x.raw, rates), space);
    if (x instanceof Bivector)
        return new BivectorTangent(W.WBivectorTangent.withRates(x.raw, rates), space);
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
    differential(space, f, x, rate) {
        return rateOf(f(tangentOf(space, x, f64(rate))), 0);
    },
    /** The matrix of the differential in the coordinates of the rates. */
    jacobian(space, f, x) {
        const n = rateSize(x);
        const y = f(tangentOf(space, x, Matrix.identity(n).data));
        return Matrix.fromColumns(Array.from({ length: n }, (_, k) => rateOf(y, k)));
    },
    /** The coordinates of the gradient of a scalar function. */
    gradient(space, f, x, euclidean = false) {
        const d = SpaceCalculus.jacobian(space, f, x).data;
        if (x instanceof Subspace)
            return W.WSubspaceTangent.gradientFrom(x.raw, d);
        if (x instanceof Similitude)
            return W.WSimilitudeTangent.gradientFrom(x.raw, d);
        if (x instanceof Bivector)
            return W.WBivectorTangent.gradientFrom(x.raw, d, euclidean);
        return W.WVectorTangent.gradientFrom(space.raw, f64(x), d, euclidean);
    },
    /** The bivector of the shortest turn from one subspace to another. */
    geodesicLogarithm(start, target) {
        return new Bivector(W.geodesicLogarithm(start.raw, target.raw));
    },
    /** The subspace after the turn with a bivector. */
    geodesicExponential(start, direction) {
        return new Subspace(W.geodesicExponential(start.raw, direction.raw));
    },
    parallelTransport(start, direction, moved) {
        return new Bivector(W.parallelTransport(start.raw, direction.raw, moved.raw));
    },
    sectionalCurvature(start, a, b) {
        return W.sectionalCurvature(start.raw, a.raw, b.raw);
    },
};
/** Encoders and decoders of PGA and CGA for objects with rates. */
export class GeometryCalculus extends Handle {
    constructor(raw, euclidean, blades, count) {
        super(raw);
        this.euclidean = euclidean;
        this.blades = blades;
        this.count = count;
    }
    static pga(space, count) {
        const s = space.galileanSpace();
        return new GeometryCalculus(W.WGeometryCalculus.pga(space.raw, count), Space.euclidean(s.dimensions - 1), s, count);
    }
    static cga(space, count) {
        return new GeometryCalculus(W.WGeometryCalculus.cga(space.raw, count), space.euclideanSpace(), space.minkowskiSpace(), count);
    }
    v(x) {
        return x instanceof VectorTangent ? x.raw : W.WVectorTangent.constant(this.euclidean.raw, f64(x), this.count);
    }
    b(x) {
        return x instanceof SubspaceTangent ? x.raw : W.WSubspaceTangent.constant(x.raw, this.count);
    }
    point(x) {
        return new SubspaceTangent(this.raw.point(this.v(x)), this.blades);
    }
    decodePoint(p) {
        return new VectorTangent(this.raw.decodePoint(this.b(p)), this.euclidean);
    }
    translation(a) {
        return new SimilitudeTangent(this.raw.translation(this.v(a)), this.blades);
    }
    rotationAroundAxis3d(point, axis, angle) {
        return new SimilitudeTangent(this.raw.rotationAroundAxis3D(this.v(point), this.v(axis), number(angle, this.count)), this.blades);
    }
    rotationAroundPoint2d(point, angle) {
        return new SimilitudeTangent(this.raw.rotationAroundPoint2D(this.v(point), number(angle, this.count)), this.blades);
    }
    /** The dilation about a point (CGA). */
    scaling(center, factor) {
        return new SimilitudeTangent(this.raw.scaling(this.v(center), number(factor, this.count)), this.blades);
    }
    /** The hyper-sphere as a dual vector (CGA). */
    ipnsHyperSphere(center, squaredRadius) {
        return new SubspaceTangent(this.raw.ipnsHyperSphere(this.v(center), number(squaredRadius, this.count)), this.blades);
    }
    decodeIpnsHyperSphere(s) {
        return { center: new VectorTangent(this.raw.sphereCenter(this.b(s)), this.euclidean), squaredRadius: new ScalarJet(this.raw.sphereSquaredRadius(this.b(s))) };
    }
    decodeOpnsRound(s) {
        return { center: new VectorTangent(this.raw.roundCenter(this.b(s)), this.euclidean), squaredRadius: new ScalarJet(this.raw.roundSquaredRadius(this.b(s))) };
    }
}
