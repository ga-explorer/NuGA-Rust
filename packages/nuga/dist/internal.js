// ------------------------------------------------------------------------------------------
// Memory management
const registry = typeof FinalizationRegistry !== "undefined"
    ? new FinalizationRegistry((h) => {
        try {
            h.free();
        }
        catch {
            /* already freed */
        }
    })
    : null;
export class Handle {
    /** @internal */
    constructor(handle) {
        this.h = handle;
        registry?.register(this, handle, this);
    }
    /** @internal */
    get raw() {
        if (!this.h)
            throw new Error("This object has been disposed.");
        return this.h;
    }
    /** Release the WebAssembly memory now instead of waiting for garbage collection. */
    dispose() {
        if (this.h) {
            registry?.unregister(this);
            this.h.free();
            this.h = null;
        }
    }
}
// ------------------------------------------------------------------------------------------
/** A dense row-major matrix of doubles. */
export class Matrix {
    constructor(rows, cols, data) {
        this.rows = rows;
        this.cols = cols;
        this.data = data;
        if (data.length !== rows * cols)
            throw new Error(`Matrix data has ${data.length} entries, expected ${rows * cols}`);
    }
    static from(m) {
        if (m instanceof Matrix)
            return m;
        if (Array.isArray(m)) {
            const rows = m.length;
            const cols = rows ? m[0].length : 0;
            const data = new Float64Array(rows * cols);
            for (let i = 0; i < rows; i++)
                for (let j = 0; j < cols; j++)
                    data[i * cols + j] = m[i][j];
            return new Matrix(rows, cols, data);
        }
        return new Matrix(m.rows, m.cols, Float64Array.from(m.data));
    }
    /** Matrix whose columns are the given vectors. */
    static fromColumns(cols, n) {
        const rows = n ?? (cols.length ? cols[0].length : 0);
        const data = new Float64Array(rows * cols.length);
        cols.forEach((c, j) => {
            for (let i = 0; i < rows; i++)
                data[i * cols.length + j] = c[i];
        });
        return new Matrix(rows, cols.length, data);
    }
    static identity(n) {
        const d = new Float64Array(n * n);
        for (let i = 0; i < n; i++)
            d[i * n + i] = 1;
        return new Matrix(n, n, d);
    }
    get(i, j) {
        return this.data[i * this.cols + j];
    }
    column(j) {
        const out = new Float64Array(this.rows);
        for (let i = 0; i < this.rows; i++)
            out[i] = this.data[i * this.cols + j];
        return out;
    }
    columns() {
        return Array.from({ length: this.cols }, (_, j) => this.column(j));
    }
    toArray() {
        return Array.from({ length: this.rows }, (_, i) => Array.from(this.data.subarray(i * this.cols, (i + 1) * this.cols)));
    }
    /** Column-major copy (the layout of Three.js `Matrix4.fromArray`, WebGL and glMatrix). */
    toColumnMajor() {
        const out = new Float64Array(this.rows * this.cols);
        for (let i = 0; i < this.rows; i++)
            for (let j = 0; j < this.cols; j++)
                out[j * this.rows + i] = this.data[i * this.cols + j];
        return out;
    }
    /** Embed a 2×2 or 3×3 linear map into a homogeneous 4×4, column-major (for Three.js / WebGL). */
    toHomogeneous4() {
        const out = new Float64Array(16);
        out[15] = 1;
        for (let i = 0; i < 4; i++)
            if (i >= this.rows)
                out[i * 4 + i] = 1;
        for (let i = 0; i < Math.min(3, this.rows); i++)
            for (let j = 0; j < Math.min(3, this.cols); j++)
                out[j * 4 + i] = this.get(i, j);
        return out;
    }
    transpose() {
        const out = new Float64Array(this.rows * this.cols);
        for (let i = 0; i < this.rows; i++)
            for (let j = 0; j < this.cols; j++)
                out[j * this.rows + i] = this.data[i * this.cols + j];
        return new Matrix(this.cols, this.rows, out);
    }
    multiply(b) {
        const B = Matrix.from(b);
        if (this.cols !== B.rows)
            throw new Error("shape mismatch");
        const out = new Float64Array(this.rows * B.cols);
        for (let i = 0; i < this.rows; i++)
            for (let k = 0; k < this.cols; k++) {
                const a = this.data[i * this.cols + k];
                if (a === 0)
                    continue;
                for (let j = 0; j < B.cols; j++)
                    out[i * B.cols + j] += a * B.data[k * B.cols + j];
            }
        return new Matrix(this.rows, B.cols, out);
    }
    toString() {
        return this.toArray()
            .map((r) => r.map((x) => x.toPrecision(6)).join("  "))
            .join("\n");
    }
}
export const f64 = (v) => (v instanceof Float64Array ? v : Float64Array.from(v));
export const sq = (m, n) => {
    const M = Matrix.from(m);
    if (M.rows !== n || M.cols !== n)
        throw new Error(`expected a ${n}x${n} matrix, got ${M.rows}x${M.cols}`);
    return M.data;
};
export const mat = (data, rows, cols) => new Matrix(rows, cols, f64(data));
