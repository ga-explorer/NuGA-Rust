/** Integrals over oriented curves, surfaces, solids and meshes (Rust module `nuga::calculus::integration`). */
import * as W from "../wasm/nuga_wasm.js";
import { ScalarJet } from "./calculus.js";
import { Multivector } from "./core.js";
import { BilinearForm } from "./forms.js";
import { Handle, mat, Matrix } from "./internal.js";
/** @internal */
export const orders = (n) => Uint32Array.from(typeof n === "number" ? [n] : n);
/** @internal */
export const adaptive = (o) => [o.relativeTolerance ?? 1e-10, o.absoluteTolerance ?? 1e-14, orders(o.order ?? 8), o.maxEvaluations ?? 200000];
/** @internal */
export const estimate = (raw) => {
    const result = { value: valueOf(raw.value()), error: raw.error, evaluations: raw.evaluations, converged: raw.converged };
    raw.free();
    return result;
};
const valueOf = (x) => (typeof x === "number" ? x : new Multivector(x));
// The caller takes a multivector that a function returns, so it gets a copy.
const out = (y) => (typeof y === "number" ? y : y.raw.copy());
const at = (f) => (x) => out(f(new Multivector(x)));
const directed = (f) => (pair) => out(f(new Multivector(pair[0]), new Multivector(pair[1])));
/** @internal */
export const coordinates = (points) => {
    if (points.length === 0)
        throw new Error("at least one point is required");
    return { algebra: points[0].algebra(), data: Matrix.from(points.map((p) => Array.from(p.vectorPart()))) };
};
/** The mass, the centroid and the second moments of a domain. */
export class Moments extends Handle {
    /** The length, area or volume if the density is 1. */
    get mass() {
        return this.raw.mass;
    }
    /** The centre of mass. */
    get centroid() {
        return new Multivector(this.raw.centroid());
    }
    /** The matrix `∫ ρ (x − p)(x − p)ᵀ |dX|` about a point p, by default the centroid. */
    secondMoment(point) {
        const data = this.raw.secondMoment(point?.raw.copy());
        const n = Math.round(Math.sqrt(data.length));
        return mat(data, n, n);
    }
    /**
     * The inertia J of a Euclidean space with three dimensions. `J.quadratic(ω) / 2` is the energy of the rotation with the angular velocity ω about the point,
     * by default the centroid.
     */
    inertia(space, point) {
        return new BilinearForm(this.raw.inertia(space.raw, point?.raw.copy()));
    }
}
/**
 * A sum of oriented pieces of the same dimension: points, curves, surfaces or solids in the vectors of an algebra. The order of the parameters of a piece gives
 * its orientation, and {@link boundary} has the orientation of Stokes' theorem.
 *
 * ```ts
 * const ga = GeometricAlgebra.fromSignature(3);
 * const e = [0, 1, 2].map((i) => ga.blade([i]));
 * const sphere = IntegrationDomain.fromParametrization(
 *   ([t, p]) => MultivectorJet.combination([t.sin().mul(p.cos()), t.sin().mul(p.sin()), t.cos()], e),
 *   [[0, Math.PI], [0, 2 * Math.PI]], { periodic: [false, true] });
 * sphere.measure();                                                  // 12.566, the area
 * sphere.cone(ga.scalar(0)).moments({ signed: true }).mass;          // 4.1888, the volume
 * ```
 */
export class IntegrationDomain extends Handle {
    /**
     * The points `f(u)` for coordinates u between the given bounds. `periodic` says which coordinates close on themselves, as an angle does. They have no boundary.
     * `simplex` keeps only the points with `Σ (uᵢ − aᵢ)/(bᵢ − aᵢ) ≤ 1`.
     */
    static fromParametrization(f, bounds, options = {}) {
        const periodic = options.periodic ?? false;
        const flags = Array.isArray(periodic) ? periodic : bounds.map(() => periodic);
        const g = (items) => f(items.map((x) => new ScalarJet(x))).raw.copy();
        return new IntegrationDomain(W.WIntegrationDomain.fromParametrization(g, Float64Array.from(bounds.flat()), Uint8Array.from(flags, Number), options.simplex ?? false));
    }
    /** The curve `f(t)` from start to end. */
    static curve(f, start, end, periodic = false) {
        return IntegrationDomain.fromParametrization(([t]) => f(t), [[start, end]], { periodic });
    }
    /** The point, segment, triangle or tetrahedron with the given corners, in this order. */
    static simplex(points) {
        const { algebra, data } = coordinates(points);
        return IntegrationDomain.mesh(algebra, data, [points.map((_, i) => i)]);
    }
    /** The segments from each point to the next one. */
    static polyline(points, closed = false) {
        if (points.length < 2)
            throw new Error("a polyline needs at least two points");
        const { algebra, data } = coordinates(points);
        const pairs = points.map((_, i) => [i, (i + 1) % points.length]);
        return IntegrationDomain.mesh(algebra, data, closed ? pairs : pairs.slice(0, -1));
    }
    /** The parallelepiped with a corner and edges, such as a rectangle or a brick. */
    static box(corner, edges) {
        const { algebra, data } = coordinates([corner, ...edges]);
        return new IntegrationDomain(W.WIntegrationDomain.parallelepiped(algebra.raw, data.data));
    }
    /**
     * A mesh of segments, triangles or tetrahedra. `points` has one point in each row, and `simplices` the numbers of the corners of each element. The order of the
     * corners gives the orientation.
     */
    static mesh(algebra, points, simplices) {
        const P = Matrix.from(points);
        const size = simplices.length > 0 ? simplices[0].length : 0;
        if (simplices.some((s) => s.length !== size))
            throw new Error("the elements of a mesh have the same number of corners");
        const numbers = Uint32Array.from(simplices.flatMap((s) => Array.from(s)));
        return new IntegrationDomain(W.WIntegrationDomain.mesh(algebra.raw, P.data, P.cols, numbers, size));
    }
    /** 0 for points, 1 for curves, 2 for surfaces and 3 for solids. */
    get dimension() {
        return this.raw.dimension;
    }
    /** The number of pieces. */
    get count() {
        return this.raw.count;
    }
    add(o) {
        return new IntegrationDomain(this.raw.add(o.raw));
    }
    sub(o) {
        return this.add(o.reversed());
    }
    /** The domain with the opposite orientation. */
    reversed() {
        return new IntegrationDomain(this.raw.reversed());
    }
    /** The oriented boundary, or null if the domain has none. Elements of a mesh lose the faces that they share. */
    boundary() {
        const b = this.raw.boundary();
        return b ? new IntegrationDomain(b) : null;
    }
    /**
     * All segments from a point to this domain. The cone of a closed surface with outward orientation is the solid inside: parts that the segments cover twice have
     * opposite signs, so the apex can be anywhere.
     */
    cone(apex) {
        return new IntegrationDomain(this.raw.cone(apex.raw));
    }
    /** `∫ f(x) |dX|`, the integral with the length, area or volume. The orientation does not matter. */
    integrate(f, order = 8) {
        return valueOf(this.raw.integrate(at(f), orders(order)));
    }
    /** `∫ f(x, dX)` of a function that is linear in the directed measure dX, a blade of the tangent space. For points, dX is the sign of the point. */
    integrateDirected(f, order = 8) {
        return valueOf(this.raw.integrateDirected(directed(f), orders(order)));
    }
    /** As {@link integrate}, with pieces that are cut until the estimated error is within the tolerance. */
    integrateAdaptive(f, options = {}) {
        return estimate(this.raw.integrateAdaptive(at(f), ...adaptive(options)));
    }
    /** As {@link integrateDirected}, with pieces that are cut until the estimated error is within the tolerance. */
    integrateDirectedAdaptive(f, options = {}) {
        return estimate(this.raw.integrateDirectedAdaptive(directed(f), ...adaptive(options)));
    }
    /** The length, area or volume. For points it is their number. */
    measure(order = 8) {
        return this.raw.measure(orders(order));
    }
    /** `∫ dX`. For a plane area it is the area times the unit bivector of the plane, and for a closed surface it is zero. */
    directedMeasure(order = 8) {
        return new Multivector(this.raw.directedMeasure(orders(order)));
    }
    /**
     * The mass, the centroid and the second moments. The density is 1 by default. `signed` counts the volume of the pieces with the opposite orientation as negative,
     * as the cone of a closed surface needs it.
     */
    moments(options = {}) {
        return new Moments(this.raw.moments(options.density && at(options.density), options.signed ?? false, orders(options.order ?? 8)));
    }
}
