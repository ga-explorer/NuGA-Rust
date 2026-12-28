/** Integrals over oriented curves, surfaces, solids and meshes (Rust module `nuga::calculus::integration`). */
import * as W from "../wasm/nuga_wasm.js";
import { MultivectorJet, ScalarJet } from "./calculus.js";
import { GeometricAlgebra, Multivector, Space } from "./core.js";
import { BilinearForm } from "./forms.js";
import { Handle, mat, Matrix, type MatrixLike } from "./internal.js";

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
export const orders = (n: Order): Uint32Array => Uint32Array.from(typeof n === "number" ? [n] : n);
/** @internal */
export const adaptive = (o: AdaptiveOptions) =>
  [o.relativeTolerance ?? 1e-10, o.absoluteTolerance ?? 1e-14, orders(o.order ?? 8), o.maxEvaluations ?? 200_000] as const;
/** @internal */
export const estimate = <V extends IntegralValue>(raw: W.WIntegralEstimate): IntegralEstimate<V> => {
  const result = { value: valueOf<V>(raw.value()), error: raw.error, evaluations: raw.evaluations, converged: raw.converged };
  raw.free();
  return result;
};
const valueOf = <V extends IntegralValue>(x: number | W.WMultivector): V => (typeof x === "number" ? x : new Multivector(x)) as V;
// The caller takes a multivector that a function returns, so it gets a copy.
const out = (y: IntegralValue) => (typeof y === "number" ? y : y.raw.copy());
const at = (f: (x: Multivector) => IntegralValue) => (x: W.WMultivector) => out(f(new Multivector(x)));
const directed = (f: (x: Multivector, blade: Multivector) => IntegralValue) => (pair: W.WMultivector[]) =>
  out(f(new Multivector(pair[0]), new Multivector(pair[1])));
/** @internal */
export const coordinates = (points: Multivector[]): { algebra: GeometricAlgebra; data: Matrix } => {
  if (points.length === 0) throw new Error("at least one point is required");
  return { algebra: points[0].algebra(), data: Matrix.from(points.map((p) => Array.from(p.vectorPart()))) };
};

/** The mass, the centroid and the second moments of a domain. */
export class Moments extends Handle<W.WMoments> {
  /** The length, area or volume if the density is 1. */
  get mass(): number {
    return this.raw.mass;
  }
  /** The centre of mass. */
  get centroid(): Multivector {
    return new Multivector(this.raw.centroid());
  }
  /** The matrix `∫ ρ (x − p)(x − p)ᵀ |dX|` about a point p, by default the centroid. */
  secondMoment(point?: Multivector): Matrix {
    const data = this.raw.secondMoment(point?.raw.copy());
    const n = Math.round(Math.sqrt(data.length));
    return mat(data, n, n);
  }
  /**
   * The inertia J of a Euclidean space with three dimensions. `J.quadratic(ω) / 2` is the energy of the rotation with the angular velocity ω about the point,
   * by default the centroid.
   */
  inertia(space: Space, point?: Multivector): BilinearForm {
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
export class IntegrationDomain extends Handle<W.WIntegrationDomain> {
  /**
   * The points `f(u)` for coordinates u between the given bounds. `periodic` says which coordinates close on themselves, as an angle does. They have no boundary.
   * `simplex` keeps only the points with `Σ (uᵢ − aᵢ)/(bᵢ − aᵢ) ≤ 1`.
   */
  static fromParametrization(
    f: (u: ScalarJet[]) => MultivectorJet, bounds: [number, number][], options: { periodic?: boolean | boolean[]; simplex?: boolean } = {},
  ): IntegrationDomain {
    const periodic = options.periodic ?? false;
    const flags = Array.isArray(periodic) ? periodic : bounds.map(() => periodic);
    const g = (items: W.WScalarJet[]) => f(items.map((x) => new ScalarJet(x))).raw.copy();
    return new IntegrationDomain(W.WIntegrationDomain.fromParametrization(g, Float64Array.from(bounds.flat()), Uint8Array.from(flags, Number), options.simplex ?? false));
  }
  /** The curve `f(t)` from start to end. */
  static curve(f: (t: ScalarJet) => MultivectorJet, start: number, end: number, periodic = false): IntegrationDomain {
    return IntegrationDomain.fromParametrization(([t]) => f(t), [[start, end]], { periodic });
  }
  /** The point, segment, triangle or tetrahedron with the given corners, in this order. */
  static simplex(points: Multivector[]): IntegrationDomain {
    const { algebra, data } = coordinates(points);
    return IntegrationDomain.mesh(algebra, data, [points.map((_, i) => i)]);
  }
  /** The segments from each point to the next one. */
  static polyline(points: Multivector[], closed = false): IntegrationDomain {
    if (points.length < 2) throw new Error("a polyline needs at least two points");
    const { algebra, data } = coordinates(points);
    const pairs = points.map((_, i) => [i, (i + 1) % points.length]);
    return IntegrationDomain.mesh(algebra, data, closed ? pairs : pairs.slice(0, -1));
  }
  /** The parallelepiped with a corner and edges, such as a rectangle or a brick. */
  static box(corner: Multivector, edges: Multivector[]): IntegrationDomain {
    const { algebra, data } = coordinates([corner, ...edges]);
    return new IntegrationDomain(W.WIntegrationDomain.parallelepiped(algebra.raw, data.data));
  }
  /**
   * A mesh of segments, triangles or tetrahedra. `points` has one point in each row, and `simplices` the numbers of the corners of each element. The order of the
   * corners gives the orientation.
   */
  static mesh(algebra: GeometricAlgebra, points: MatrixLike, simplices: ArrayLike<number>[]): IntegrationDomain {
    const P = Matrix.from(points);
    const size = simplices.length > 0 ? simplices[0].length : 0;
    if (simplices.some((s) => s.length !== size)) throw new Error("the elements of a mesh have the same number of corners");
    const numbers = Uint32Array.from(simplices.flatMap((s) => Array.from(s)));
    return new IntegrationDomain(W.WIntegrationDomain.mesh(algebra.raw, P.data, P.cols, numbers, size));
  }
  /** 0 for points, 1 for curves, 2 for surfaces and 3 for solids. */
  get dimension(): number {
    return this.raw.dimension;
  }
  /** The number of pieces. */
  get count(): number {
    return this.raw.count;
  }
  add(o: IntegrationDomain): IntegrationDomain {
    return new IntegrationDomain(this.raw.add(o.raw));
  }
  sub(o: IntegrationDomain): IntegrationDomain {
    return this.add(o.reversed());
  }
  /** The domain with the opposite orientation. */
  reversed(): IntegrationDomain {
    return new IntegrationDomain(this.raw.reversed());
  }
  /** The oriented boundary, or null if the domain has none. Elements of a mesh lose the faces that they share. */
  boundary(): IntegrationDomain | null {
    const b = this.raw.boundary();
    return b ? new IntegrationDomain(b) : null;
  }
  /**
   * All segments from a point to this domain. The cone of a closed surface with outward orientation is the solid inside: parts that the segments cover twice have
   * opposite signs, so the apex can be anywhere.
   */
  cone(apex: Multivector): IntegrationDomain {
    return new IntegrationDomain(this.raw.cone(apex.raw));
  }
  /** `∫ f(x) |dX|`, the integral with the length, area or volume. The orientation does not matter. */
  integrate<V extends IntegralValue>(f: (x: Multivector) => V, order: Order = 8): V {
    return valueOf<V>(this.raw.integrate(at(f), orders(order)));
  }
  /** `∫ f(x, dX)` of a function that is linear in the directed measure dX, a blade of the tangent space. For points, dX is the sign of the point. */
  integrateDirected<V extends IntegralValue>(f: (x: Multivector, blade: Multivector) => V, order: Order = 8): V {
    return valueOf<V>(this.raw.integrateDirected(directed(f), orders(order)));
  }
  /** As {@link integrate}, with pieces that are cut until the estimated error is within the tolerance. */
  integrateAdaptive<V extends IntegralValue>(f: (x: Multivector) => V, options: AdaptiveOptions = {}): IntegralEstimate<V> {
    return estimate<V>(this.raw.integrateAdaptive(at(f), ...adaptive(options)));
  }
  /** As {@link integrateDirected}, with pieces that are cut until the estimated error is within the tolerance. */
  integrateDirectedAdaptive<V extends IntegralValue>(f: (x: Multivector, blade: Multivector) => V, options: AdaptiveOptions = {}): IntegralEstimate<V> {
    return estimate<V>(this.raw.integrateDirectedAdaptive(directed(f), ...adaptive(options)));
  }
  /** The length, area or volume. For points it is their number. */
  measure(order: Order = 8): number {
    return this.raw.measure(orders(order));
  }
  /** `∫ dX`. For a plane area it is the area times the unit bivector of the plane, and for a closed surface it is zero. */
  directedMeasure(order: Order = 8): Multivector {
    return new Multivector(this.raw.directedMeasure(orders(order)));
  }
  /**
   * The mass, the centroid and the second moments. The density is 1 by default. `signed` counts the volume of the pieces with the opposite orientation as negative,
   * as the cone of a closed surface needs it.
   */
  moments(options: { density?: (x: Multivector) => number; signed?: boolean; order?: Order } = {}): Moments {
    return new Moments(this.raw.moments(options.density && at(options.density), options.signed ?? false, orders(options.order ?? 8)));
  }
}
