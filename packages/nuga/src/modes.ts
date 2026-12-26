/** Modes of a symmetry group, causal passivity, stability margins and fits (Rust modules `nuga::symmetry` and `nuga::estimation`). */
import * as W from "../wasm/nuga_wasm.js";
import { plainComplex, Similitude, Subspace, SymmetryGroup, type Cga, type ComplexArray, type Pga } from "./core.js";
import { f64, Handle, mat, Matrix, type MatrixLike, type VectorLike } from "./internal.js";

export type ModeType = "real" | "complex" | "quaternionic";

/** The modes of a group: every operator that commutes with the group has one block for each mode. */
export class ModeDecomposition extends Handle<W.WModeDecomposition> {
  constructor(readonly group: SymmetryGroup) {
    super(new W.WModeDecomposition(group.raw));
  }
  get count(): number {
    return this.raw.count;
  }
  /** The type, the number of copies and the dimension of each mode. */
  get modes(): { type: ModeType; multiplicity: number; dimension: number; repetitions: number }[] {
    const sizes = this.raw.sizes();
    return this.raw.types().map((type, i) => ({ type: type as ModeType, multiplicity: sizes[4 * i], dimension: sizes[4 * i + 1], repetitions: sizes[4 * i + 3] }));
  }
  /** The dimension of the class of the operators that commute with the group. */
  get classDimension(): number {
    return this.raw.classDimension;
  }
  /** The projection on all copies of one mode. */
  projector(i: number): Matrix {
    const d = this.group.dimension;
    return mat(this.raw.projector(i), d, d);
  }
  /** The block of an operator for each mode. */
  blocks(a: MatrixLike): ComplexArray[] {
    return this.raw.blocks(Matrix.from(a).data).map(plainComplex);
  }
  /** The largest entry that does not fit the block form. */
  defect(a: MatrixLike): number {
    return this.raw.defect(Matrix.from(a).data);
  }
  /** The likelihood-ratio test for samples (rows) with a covariance of this symmetry and the mean zero. */
  test(samples: MatrixLike): { statistic: number; degreesOfFreedom: number; pValue: number } {
    const s = Matrix.from(samples);
    const [statistic, degreesOfFreedom, pValue] = W.symmetryTest(s.data, s.cols, this.raw);
    return { statistic, degreesOfFreedom, pValue };
  }
  /** The covariance of samples (rows) with the mean zero, averaged over the group. */
  estimateCovariance(samples: MatrixLike): Matrix {
    const s = Matrix.from(samples);
    return mat(W.estimateSymmetricCovariance(s.data, s.cols, this.group.raw), s.cols, s.cols);
  }
}

export interface CausalPassivity {
  /** The smallest eigenvalue of the Hermitian part of the transfer matrix over all frequencies. */
  margin: number;
  /** The angular frequency of the smallest value. */
  frequency: number;
  isPassive: boolean;
}

/** `x' = A x + B u, y = C x + D u` in discrete or continuous time. */
export class StateSpaceModel extends Handle<W.WStateSpaceModel> {
  constructor(a: MatrixLike, b: MatrixLike, c: MatrixLike, d: MatrixLike, isDiscrete = true) {
    const [A, B, C, D] = [a, b, c, d].map(Matrix.from);
    super(new W.WStateSpaceModel(A.data, B.data, C.data, D.data, A.rows, B.cols, isDiscrete));
  }
  /** The transfer matrix at an angular frequency. */
  response(frequency: number): ComplexArray {
    return plainComplex(this.raw.response(frequency));
  }
  passivity(): CausalPassivity {
    return certificates(this.raw.passivity())[0];
  }
  /** One result for each mode of a group that acts on the ports. */
  modePassivity(modes: ModeDecomposition): CausalPassivity[] {
    return certificates(this.raw.modePassivity(modes.raw));
  }
}
const certificates = (f: Float64Array): CausalPassivity[] =>
  Array.from({ length: f.length / 3 }, (_, i) => ({ margin: f[3 * i], frequency: f[3 * i + 1], isPassive: f[3 * i + 2] === 1 }));

/** The size of the smallest complex perturbation that makes a stable loop unstable. */
export class StabilityMargin extends Handle<W.WStabilityMargin> {
  constructor(matrix: MatrixLike, isDiscrete: boolean, modes?: ModeDecomposition) {
    const a = Matrix.from(matrix);
    super(new W.WStabilityMargin(a.data, a.rows, isDiscrete, modes && new W.WModeDecomposition(modes.group.raw)));
  }
  get margin(): number {
    return this.raw.margin;
  }
  /** The distance of the eigenvalues from the boundary of the stable region. It can be much larger than the margin. */
  get eigenvalueMargin(): number {
    return this.raw.eigenvalueMargin;
  }
  /** The angular frequency of the smallest perturbation. */
  get frequency(): number {
    return this.raw.frequency;
  }
  get isStable(): boolean {
    return this.raw.isStable;
  }
  /** True if the margin proves that the loop stays stable with this perturbation. */
  certifies(perturbation: MatrixLike): boolean {
    const p = Matrix.from(perturbation);
    return this.raw.certifies(p.data, p.rows);
  }
}

/** N points as an array of vectors, or packed N×n. */
export type PointsLike = VectorLike | VectorLike[];
/** @internal */
export const packed = (p: PointsLike): Float64Array =>
  p instanceof Float64Array ? p : Array.isArray(p) && typeof p[0] !== "number" ? Float64Array.from((p as VectorLike[]).flatMap((v) => Array.from(v))) : f64(p as VectorLike);

/** The subspace, flat, circle or sphere that is closest to some points. */
export class ObjectFit extends Handle<W.WObjectFit> {
  private constructor(raw: W.WObjectFit) {
    super(raw);
  }
  /** The subspace of a dimension through the origin. */
  static subspace(points: PointsLike, n: number, dimension: number): ObjectFit {
    return new ObjectFit(W.WObjectFit.subspace(packed(points), n, dimension));
  }
  /** The line, plane or other flat of a dimension. */
  static flat(points: PointsLike, n: number, dimension: number, weights?: VectorLike): ObjectFit {
    return new ObjectFit(W.WObjectFit.flat(packed(points), n, dimension, weights && f64(weights)));
  }
  /** A circle has the dimension 2, and a sphere of the space the dimension 3. */
  static round(points: PointsLike, n: number, dimension: number, weights?: VectorLike): ObjectFit {
    return new ObjectFit(W.WObjectFit.round(packed(points), n, dimension, weights && f64(weights)));
  }
  get center(): Float64Array {
    return this.raw.center();
  }
  get attitude(): Subspace {
    return new Subspace(this.raw.attitude());
  }
  get radius(): number {
    return this.raw.radius;
  }
  /** The sum of the squared distances. */
  get squaredError(): number {
    return this.raw.squaredError;
  }
}

export interface TransformationResult {
  transformation: Similitude;
  residuals: Float64Array;
  /** The root of the mean of the squared residuals. */
  error: number;
  iterations: number;
  isConverged: boolean;
}
const result = (r: W.WTransformationFitResult): TransformationResult => {
  const out = { transformation: new Similitude(r.transformation()), residuals: r.residuals(), error: r.error, iterations: r.iterations, isConverged: r.isConverged };
  r.free();
  return out;
};

/** Finds the motion that moves some points, lines, planes or spheres to others. */
export class TransformationFit extends Handle<W.WTransformationFit> {
  private constructor(raw: W.WTransformationFit) {
    super(raw);
  }
  static pga(space: Pga, group: "translation" | "rotation" | "rigid" = "rigid"): TransformationFit {
    return new TransformationFit(W.WTransformationFit.pga(space.raw, group));
  }
  static cga(space: Cga, group: "translation" | "rotation" | "rigid" | "similarity" | "conformal" = "rigid"): TransformationFit {
    return new TransformationFit(W.WTransformationFit.cga(space.raw, group));
  }
  points(source: PointsLike, target: PointsLike, weights?: VectorLike): TransformationResult {
    return result(this.raw.points(packed(source), packed(target), weights && f64(weights)));
  }
  pointsToPlanes(points: PointsLike, planePoints: PointsLike, normals: PointsLike, weights?: VectorLike): TransformationResult {
    return result(this.raw.pointsToPlanes(packed(points), packed(planePoints), packed(normals), weights && f64(weights)));
  }
  lines(points: PointsLike, directions: PointsLike, targetPoints: PointsLike, targetDirections: PointsLike, directionWeight = 1): TransformationResult {
    return result(this.raw.lines(packed(points), packed(directions), packed(targetPoints), packed(targetDirections), directionWeight));
  }
  planes(points: PointsLike, normals: PointsLike, targetPoints: PointsLike, targetNormals: PointsLike, normalWeight = 1): TransformationResult {
    return result(this.raw.planes(packed(points), packed(normals), packed(targetPoints), packed(targetNormals), normalWeight));
  }
  spheres(centers: PointsLike, radii: VectorLike, targetCenters: PointsLike, targetRadii: VectorLike): TransformationResult {
    return result(this.raw.spheres(packed(centers), f64(radii), packed(targetCenters), f64(targetRadii)));
  }
}
