/** Modes of a symmetry group, causal passivity, stability margins and fits (Rust modules `nuga::symmetry` and `nuga::estimation`). */
import * as W from "../wasm/nuga_wasm.js";
import { Similitude, Subspace, SymmetryGroup, type Cga, type ComplexArray, type Pga } from "./core.js";
import { Handle, Matrix, type MatrixLike, type VectorLike } from "./internal.js";
export type ModeType = "real" | "complex" | "quaternionic";
/** The modes of a group: every operator that commutes with the group has one block for each mode. */
export declare class ModeDecomposition extends Handle<W.WModeDecomposition> {
    readonly group: SymmetryGroup;
    constructor(group: SymmetryGroup);
    get count(): number;
    /** The type, the number of copies and the dimension of each mode. */
    get modes(): {
        type: ModeType;
        multiplicity: number;
        dimension: number;
        repetitions: number;
    }[];
    /** The dimension of the class of the operators that commute with the group. */
    get classDimension(): number;
    /** The projection on all copies of one mode. */
    projector(i: number): Matrix;
    /** The block of an operator for each mode. */
    blocks(a: MatrixLike): ComplexArray[];
    /** The largest entry that does not fit the block form. */
    defect(a: MatrixLike): number;
    /** The likelihood-ratio test for samples (rows) with a covariance of this symmetry and the mean zero. */
    test(samples: MatrixLike): {
        statistic: number;
        degreesOfFreedom: number;
        pValue: number;
    };
    /** The covariance of samples (rows) with the mean zero, averaged over the group. */
    estimateCovariance(samples: MatrixLike): Matrix;
}
export interface CausalPassivity {
    /** The smallest eigenvalue of the Hermitian part of the transfer matrix over all frequencies. */
    margin: number;
    /** The angular frequency of the smallest value. */
    frequency: number;
    isPassive: boolean;
}
/** `x' = A x + B u, y = C x + D u` in discrete or continuous time. */
export declare class StateSpaceModel extends Handle<W.WStateSpaceModel> {
    constructor(a: MatrixLike, b: MatrixLike, c: MatrixLike, d: MatrixLike, isDiscrete?: boolean);
    /** The transfer matrix at an angular frequency. */
    response(frequency: number): ComplexArray;
    passivity(): CausalPassivity;
    /** One result for each mode of a group that acts on the ports. */
    modePassivity(modes: ModeDecomposition): CausalPassivity[];
}
/** The size of the smallest complex perturbation that makes a stable loop unstable. */
export declare class StabilityMargin extends Handle<W.WStabilityMargin> {
    constructor(matrix: MatrixLike, isDiscrete: boolean, modes?: ModeDecomposition);
    get margin(): number;
    /** The distance of the eigenvalues from the boundary of the stable region. It can be much larger than the margin. */
    get eigenvalueMargin(): number;
    /** The angular frequency of the smallest perturbation. */
    get frequency(): number;
    get isStable(): boolean;
    /** True if the margin proves that the loop stays stable with this perturbation. */
    certifies(perturbation: MatrixLike): boolean;
}
/** N points as an array of vectors, or packed N×n. */
export type PointsLike = VectorLike | VectorLike[];
/** @internal */
export declare const packed: (p: PointsLike) => Float64Array;
/** The subspace, flat, circle or sphere that is closest to some points. */
export declare class ObjectFit extends Handle<W.WObjectFit> {
    private constructor();
    /** The subspace of a dimension through the origin. */
    static subspace(points: PointsLike, n: number, dimension: number): ObjectFit;
    /** The line, plane or other flat of a dimension. */
    static flat(points: PointsLike, n: number, dimension: number, weights?: VectorLike): ObjectFit;
    /** A circle has the dimension 2, and a sphere of the space the dimension 3. */
    static round(points: PointsLike, n: number, dimension: number, weights?: VectorLike): ObjectFit;
    get center(): Float64Array;
    get attitude(): Subspace;
    get radius(): number;
    /** The sum of the squared distances. */
    get squaredError(): number;
}
export interface TransformationResult {
    transformation: Similitude;
    residuals: Float64Array;
    /** The root of the mean of the squared residuals. */
    error: number;
    iterations: number;
    isConverged: boolean;
}
/** Finds the motion that moves some points, lines, planes or spheres to others. */
export declare class TransformationFit extends Handle<W.WTransformationFit> {
    private constructor();
    static pga(space: Pga, group?: "translation" | "rotation" | "rigid"): TransformationFit;
    static cga(space: Cga, group?: "translation" | "rotation" | "rigid" | "similarity" | "conformal"): TransformationFit;
    points(source: PointsLike, target: PointsLike, weights?: VectorLike): TransformationResult;
    pointsToPlanes(points: PointsLike, planePoints: PointsLike, normals: PointsLike, weights?: VectorLike): TransformationResult;
    lines(points: PointsLike, directions: PointsLike, targetPoints: PointsLike, targetDirections: PointsLike, directionWeight?: number): TransformationResult;
    planes(points: PointsLike, normals: PointsLike, targetPoints: PointsLike, targetNormals: PointsLike, normalWeight?: number): TransformationResult;
    spheres(centers: PointsLike, radii: VectorLike, targetCenters: PointsLike, targetRadii: VectorLike): TransformationResult;
}
