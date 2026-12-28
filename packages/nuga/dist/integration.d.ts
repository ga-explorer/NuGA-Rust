/** Integrals over oriented curves, surfaces, solids and meshes (Rust module `nuga::calculus::integration`). */
import * as W from "../wasm/nuga_wasm.js";
import { MultivectorJet, ScalarJet } from "./calculus.js";
import { GeometricAlgebra, Multivector, Space } from "./core.js";
import { BilinearForm } from "./forms.js";
import { Handle, Matrix, type MatrixLike } from "./internal.js";
/** The number of Gauss nodes for every coordinate, or a list with a number for each. A periodic coordinate gets four times as many at equal distances. */
export type Order = number | number[];
/** The values of a function that can be integrated. */
export type IntegralValue = number | Multivector;
/** The tolerances of an adaptive integral. */
export interface AdaptiveOptions {
    /** The default is 1e-10. */
    relativeTolerance?: number;
    /** The default is 1e-14. */
    absoluteTolerance?: number;
    /** The default is 8. */
    order?: Order;
    /** The default is 200 000. */
    maxEvaluations?: number;
}
/** An integral with an estimate of its error. */
export interface IntegralEstimate<V extends IntegralValue = number> {
    value: V;
    /** The estimated error. It compares every piece with its parts, so it is usually much larger than the real error. */
    error: number;
    /** The number of points at which the function was evaluated. */
    evaluations: number;
    /** Whether the estimated error is within the tolerance. */
    converged: boolean;
}
/** @internal */
export declare const orders: (n: Order) => Uint32Array;
/** @internal */
export declare const adaptive: (o: AdaptiveOptions) => readonly [number, number, Uint32Array<ArrayBufferLike>, number];
/** @internal */
export declare const estimate: <V extends IntegralValue>(raw: W.WIntegralEstimate) => IntegralEstimate<V>;
/** @internal */
export declare const coordinates: (points: Multivector[]) => {
    algebra: GeometricAlgebra;
    data: Matrix;
};
/** The mass, the centroid and the second moments of a domain. */
export declare class Moments extends Handle<W.WMoments> {
    /** The length, area or volume if the density is 1. */
    get mass(): number;
    /** The centre of mass. */
    get centroid(): Multivector;
    /** The matrix `∫ ρ (x − p)(x − p)ᵀ |dX|` about a point p, by default the centroid. */
    secondMoment(point?: Multivector): Matrix;
    /**
     * The inertia J of a Euclidean space with three dimensions. `J.quadratic(ω) / 2` is the energy of the rotation with the angular velocity ω about the point,
     * by default the centroid.
     */
    inertia(space: Space, point?: Multivector): BilinearForm;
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
export declare class IntegrationDomain extends Handle<W.WIntegrationDomain> {
    /**
     * The points `f(u)` for coordinates u between the given bounds. `periodic` says which coordinates close on themselves, as an angle does. They have no boundary.
     * `simplex` keeps only the points with `Σ (uᵢ − aᵢ)/(bᵢ − aᵢ) ≤ 1`.
     */
    static fromParametrization(f: (u: ScalarJet[]) => MultivectorJet, bounds: [number, number][], options?: {
        periodic?: boolean | boolean[];
        simplex?: boolean;
    }): IntegrationDomain;
    /** The curve `f(t)` from start to end. */
    static curve(f: (t: ScalarJet) => MultivectorJet, start: number, end: number, periodic?: boolean): IntegrationDomain;
    /** The point, segment, triangle or tetrahedron with the given corners, in this order. */
    static simplex(points: Multivector[]): IntegrationDomain;
    /** The segments from each point to the next one. */
    static polyline(points: Multivector[], closed?: boolean): IntegrationDomain;
    /** The parallelepiped with a corner and edges, such as a rectangle or a brick. */
    static box(corner: Multivector, edges: Multivector[]): IntegrationDomain;
    /**
     * A mesh of segments, triangles or tetrahedra. `points` has one point in each row, and `simplices` the numbers of the corners of each element. The order of the
     * corners gives the orientation.
     */
    static mesh(algebra: GeometricAlgebra, points: MatrixLike, simplices: ArrayLike<number>[]): IntegrationDomain;
    /** 0 for points, 1 for curves, 2 for surfaces and 3 for solids. */
    get dimension(): number;
    /** The number of pieces. */
    get count(): number;
    add(o: IntegrationDomain): IntegrationDomain;
    sub(o: IntegrationDomain): IntegrationDomain;
    /** The domain with the opposite orientation. */
    reversed(): IntegrationDomain;
    /** The oriented boundary, or null if the domain has none. Elements of a mesh lose the faces that they share. */
    boundary(): IntegrationDomain | null;
    /**
     * All segments from a point to this domain. The cone of a closed surface with outward orientation is the solid inside: parts that the segments cover twice have
     * opposite signs, so the apex can be anywhere.
     */
    cone(apex: Multivector): IntegrationDomain;
    /** `∫ f(x) |dX|`, the integral with the length, area or volume. The orientation does not matter. */
    integrate<V extends IntegralValue>(f: (x: Multivector) => V, order?: Order): V;
    /** `∫ f(x, dX)` of a function that is linear in the directed measure dX, a blade of the tangent space. For points, dX is the sign of the point. */
    integrateDirected<V extends IntegralValue>(f: (x: Multivector, blade: Multivector) => V, order?: Order): V;
    /** As {@link integrate}, with pieces that are cut until the estimated error is within the tolerance. */
    integrateAdaptive<V extends IntegralValue>(f: (x: Multivector) => V, options?: AdaptiveOptions): IntegralEstimate<V>;
    /** As {@link integrateDirected}, with pieces that are cut until the estimated error is within the tolerance. */
    integrateDirectedAdaptive<V extends IntegralValue>(f: (x: Multivector, blade: Multivector) => V, options?: AdaptiveOptions): IntegralEstimate<V>;
    /** The length, area or volume. For points it is their number. */
    measure(order?: Order): number;
    /** `∫ dX`. For a plane area it is the area times the unit bivector of the plane, and for a closed surface it is zero. */
    directedMeasure(order?: Order): Multivector;
    /**
     * The mass, the centroid and the second moments. The density is 1 by default. `signed` counts the volume of the pieces with the opposite orientation as negative,
     * as the cone of a closed surface needs it.
     */
    moments(options?: {
        density?: (x: Multivector) => number;
        signed?: boolean;
        order?: Order;
    }): Moments;
}
