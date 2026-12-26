/** Matrices and the handles of WebAssembly objects, which the other modules share. */
export type VectorLike = ArrayLike<number>;
export type MatrixLike = Matrix | number[][] | {
    rows: number;
    cols: number;
    data: ArrayLike<number>;
};
export declare abstract class Handle<T extends {
    free(): void;
}> {
    /** @internal */
    protected h: T | null;
    /** @internal */
    constructor(handle: T);
    /** @internal */
    get raw(): T;
    /** Release the WebAssembly memory now instead of waiting for garbage collection. */
    dispose(): void;
}
/** A dense row-major matrix of doubles. */
export declare class Matrix {
    readonly rows: number;
    readonly cols: number;
    readonly data: Float64Array;
    constructor(rows: number, cols: number, data: Float64Array);
    static from(m: MatrixLike): Matrix;
    /** Matrix whose columns are the given vectors. */
    static fromColumns(cols: VectorLike[], n?: number): Matrix;
    static identity(n: number): Matrix;
    get(i: number, j: number): number;
    column(j: number): Float64Array;
    columns(): Float64Array[];
    toArray(): number[][];
    /** Column-major copy (the layout of Three.js `Matrix4.fromArray`, WebGL and glMatrix). */
    toColumnMajor(): Float64Array;
    /** Embed a 2×2 or 3×3 linear map into a homogeneous 4×4, column-major (for Three.js / WebGL). */
    toHomogeneous4(): Float64Array;
    transpose(): Matrix;
    multiply(b: MatrixLike): Matrix;
    toString(): string;
}
export declare const f64: (v: VectorLike) => Float64Array;
export declare const sq: (m: MatrixLike, n: number) => Float64Array;
export declare const mat: (data: ArrayLike<number>, rows: number, cols: number) => Matrix;
