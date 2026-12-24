/* @ts-self-types="./nuga_wasm.d.ts" */

/**
 * Affine subspace (origin + linear span) fitted to points by PCA.
 */
export class WAffine {
    static __wrap(ptr) {
        const obj = Object.create(WAffine.prototype);
        obj.__wbg_ptr = ptr;
        WAffineFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WAffineFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_waffine_free(ptr, 0);
    }
    /**
     * @param {Float64Array | number[]} p
     * @returns {number}
     */
    distanceToPoint(p) {
        const ptr0 = passArrayF64ToWasm0(p, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.waffine_distanceToPoint(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * Fit a `k`-dimensional affine subspace to N points (row-major N×n).
     * @param {number} n
     * @param {Float64Array | number[]} points
     * @param {number} k
     * @returns {WAffine}
     */
    static fromPoints(n, points, k) {
        const val2 = +n;
        const val3 = +k;
        const ptr0 = passArrayF64ToWasm0(points, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.waffine_fromPoints(val2, ptr0, len0, val3);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WAffine.__wrap(ret[0]);
    }
    /**
     * @returns {WSubspace}
     */
    linearSubspace() {
        const ret = wasm.waffine_linearSubspace(this.__wbg_ptr);
        return WSubspace.__wrap(ret);
    }
    /**
     * @returns {Float64Array}
     */
    origin() {
        const ret = wasm.waffine_origin(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {Float64Array | number[]} p
     * @returns {Float64Array}
     */
    project(p) {
        const ptr0 = passArrayF64ToWasm0(p, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.waffine_project(this.__wbg_ptr, ptr0, len0);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v2;
    }
}
if (Symbol.dispose) WAffine.prototype[Symbol.dispose] = WAffine.prototype.free;

/**
 * A geometric algebra: a fixed quadratic form, or an open-dimensional diagonal metric.
 */
export class WAlgebra {
    static __wrap(ptr) {
        const obj = Object.create(WAlgebra.prototype);
        obj.__wbg_ptr = ptr;
        WAlgebraFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WAlgebraFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_walgebra_free(ptr, 0);
    }
    /**
     * Σ_{i<j} B_ij e_i ∧ e_j of a skew n×n matrix.
     * @param {Float64Array | number[]} matrix
     * @param {number} n
     * @returns {WMultivector}
     */
    bivector(matrix, n) {
        const val2 = +n;
        const ptr0 = passArrayF64ToWasm0(matrix, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.walgebra_bivector(this.__wbg_ptr, ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @param {Uint32Array | number[]} indices
     * @param {number} value
     * @returns {WMultivector}
     */
    bladeTerm(indices, value) {
        const val2 = +value;
        const ptr0 = passArray32ToWasm0(indices, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.walgebra_bladeTerm(this.__wbg_ptr, ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @returns {number | undefined}
     */
    dimension() {
        const ret = wasm.walgebra_dimension(this.__wbg_ptr);
        return ret === Number.MAX_SAFE_INTEGER ? undefined : ret;
    }
    /**
     * @param {Float64Array | number[]} metric
     * @param {number} n
     * @returns {WAlgebra}
     */
    static fromMetric(metric, n) {
        const val2 = +n;
        const ptr0 = passArrayF64ToWasm0(metric, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.walgebra_fromMetric(ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WAlgebra.__wrap(ret[0]);
    }
    /**
     * @param {number} p
     * @param {number} q
     * @param {number} r
     * @returns {WAlgebra}
     */
    static fromSignature(p, q, r) {
        const ret = wasm.walgebra_fromSignature(p, q, r);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WAlgebra.__wrap(ret[0]);
    }
    /**
     * @param {WSpace} space
     * @returns {WAlgebra}
     */
    static fromSpace(space) {
        _assertClass(space, WSpace);
        const ret = wasm.walgebra_fromSpace(space.__wbg_ptr);
        return WAlgebra.__wrap(ret);
    }
    /**
     * Sum of `[k, i_1..i_k, c, ...]` groups; indices in any order, repeated blades are added.
     * @param {Float64Array | number[]} terms
     * @returns {WMultivector}
     */
    fromTerms(terms) {
        const ptr0 = passArrayF64ToWasm0(terms, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.walgebra_fromTerms(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * v_1 v_2 … v_k of `k` packed vectors (k×n).
     * @param {Float64Array | number[]} vectors
     * @param {number} n
     * @returns {WMultivector}
     */
    geometricProductOfVectors(vectors, n) {
        const val2 = +n;
        const ptr0 = passArrayF64ToWasm0(vectors, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.walgebra_geometricProductOfVectors(this.__wbg_ptr, ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @returns {boolean}
     */
    isOrthogonal() {
        const ret = wasm.walgebra_isOrthogonal(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @param {number | null} [n]
     * @returns {Float64Array}
     */
    metricMatrix(n) {
        const ret = wasm.walgebra_metricMatrix(this.__wbg_ptr, isLikeNone(n) ? Number.MAX_SAFE_INTEGER : (n) >>> 0);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * Dense coefficients, blade e_I at index bitmask(I).
     * @param {Float64Array | number[]} coefficients
     * @returns {WMultivector}
     */
    multivector(coefficients) {
        const ptr0 = passArrayF64ToWasm0(coefficients, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.walgebra_multivector(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * Open-dimensional algebra whose first `q` basis vectors square to −1, the next `r` to 0 and all others to +1.
     * @param {number} q
     * @param {number} r
     * @returns {WAlgebra}
     */
    static open(q, r) {
        const ret = wasm.walgebra_open(q, r);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WAlgebra.__wrap(ret[0]);
    }
    /**
     * v_1 ∧ … ∧ v_k of `k` packed vectors (k×n).
     * @param {Float64Array | number[]} vectors
     * @param {number} n
     * @returns {WMultivector}
     */
    outerProductOfVectors(vectors, n) {
        const val2 = +n;
        const ptr0 = passArrayF64ToWasm0(vectors, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.walgebra_outerProductOfVectors(this.__wbg_ptr, ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @param {number | null} [n]
     * @returns {WMultivector}
     */
    pseudoscalar(n) {
        const ret = wasm.walgebra_pseudoscalar(this.__wbg_ptr, isLikeNone(n) ? Number.MAX_SAFE_INTEGER : (n) >>> 0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @param {bigint} seed
     * @param {number} grade
     * @param {number | null} [n]
     * @returns {WMultivector}
     */
    randomBlade(seed, grade, n) {
        const ret = wasm.walgebra_randomBlade(this.__wbg_ptr, seed, grade, isLikeNone(n) ? Number.MAX_SAFE_INTEGER : (n) >>> 0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @param {bigint} seed
     * @param {number | null} [n]
     * @returns {WMultivector}
     */
    randomMultivector(seed, n) {
        const ret = wasm.walgebra_randomMultivector(this.__wbg_ptr, seed, isLikeNone(n) ? Number.MAX_SAFE_INTEGER : (n) >>> 0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @param {number} value
     * @returns {WMultivector}
     */
    scalar(value) {
        const ret = wasm.walgebra_scalar(this.__wbg_ptr, value);
        return WMultivector.__wrap(ret);
    }
    /**
     * @param {Float64Array | number[]} coordinates
     * @returns {WMultivector}
     */
    vector(coordinates) {
        const ptr0 = passArrayF64ToWasm0(coordinates, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.walgebra_vector(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WAlgebra.prototype[Symbol.dispose] = WAlgebra.prototype.free;

/**
 * The basis in which multivectors of a vector or conformal space are printed.
 */
export class WBasisSpecs {
    static __wrap(ptr) {
        const obj = Object.create(WBasisSpecs.prototype);
        obj.__wbg_ptr = ptr;
        WBasisSpecsFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WBasisSpecsFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wbasisspecs_free(ptr, 0);
    }
    /**
     * @param {number} n
     * @param {boolean} orthogonal
     * @returns {WBasisSpecs}
     */
    static cga(n, orthogonal) {
        const ret = wasm.wbasisspecs_cga(n, orthogonal);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBasisSpecs.__wrap(ret[0]);
    }
    /**
     * @param {WMultivector} x
     * @param {number} tolerance
     * @returns {Float64Array}
     */
    displayTerms(x, tolerance) {
        _assertClass(x, WMultivector);
        const ret = wasm.wbasisspecs_displayTerms(this.__wbg_ptr, x.__wbg_ptr, tolerance);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {WMultivector} x
     * @param {number} tolerance
     * @returns {string}
     */
    toLatex(x, tolerance) {
        let deferred2_0;
        let deferred2_1;
        try {
            _assertClass(x, WMultivector);
            const ret = wasm.wbasisspecs_toLatex(this.__wbg_ptr, x.__wbg_ptr, tolerance);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * @param {WMultivector} x
     * @param {number} tolerance
     * @returns {string}
     */
    toText(x, tolerance) {
        let deferred2_0;
        let deferred2_1;
        try {
            _assertClass(x, WMultivector);
            const ret = wasm.wbasisspecs_toText(this.__wbg_ptr, x.__wbg_ptr, tolerance);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * @param {number} n
     * @returns {WBasisSpecs}
     */
    static vga(n) {
        const ret = wasm.wbasisspecs_vga(n);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBasisSpecs.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WBasisSpecs.prototype[Symbol.dispose] = WBasisSpecs.prototype.free;

export class WBivector {
    static __wrap(ptr) {
        const obj = Object.create(WBivector.prototype);
        obj.__wbg_ptr = ptr;
        WBivectorFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WBivectorFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wbivector_free(ptr, 0);
    }
    /**
     * @param {WBivector} o
     * @returns {WBivector}
     */
    add(o) {
        _assertClass(o, WBivector);
        const ret = wasm.wbivector_add(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBivector.__wrap(ret[0]);
    }
    /**
     * exp(t·B) applied to N points (row-major N×n): computes the rotor once.
     * @param {number} t
     * @param {Float64Array | number[]} points
     * @returns {Float64Array}
     */
    applyExponentialBatch(t, points) {
        const val2 = +t;
        const ptr0 = passArrayF64ToWasm0(points, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wbivector_applyExponentialBatch(this.__wbg_ptr, val2, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return takeFromExternrefTable0(ret[0]);
    }
    /**
     * @param {number} t
     * @param {Float64Array | number[]} v
     * @returns {Float64Array}
     */
    applyExponential(t, v) {
        const val2 = +t;
        const ptr0 = passArrayF64ToWasm0(v, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wbivector_applyExponential(this.__wbg_ptr, val2, ptr0, len0);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v3 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v3;
    }
    /**
     * @param {WBivector} o
     * @returns {WBivector}
     */
    bchCombinator(o) {
        _assertClass(o, WBivector);
        const ret = wasm.wbivector_bchCombinator(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBivector.__wrap(ret[0]);
    }
    /**
     * @returns {Float64Array}
     */
    cayleyRotor() {
        const ret = wasm.wbivector_cayleyRotor(this.__wbg_ptr);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {Float64Array}
     */
    coefficientsMatrix() {
        const ret = wasm.wbivector_coefficientsMatrix(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {WBivector} o
     * @returns {WBivector}
     */
    commutator(o) {
        _assertClass(o, WBivector);
        const ret = wasm.wbivector_commutator(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBivector.__wrap(ret[0]);
    }
    /**
     * @returns {Array<any>}
     */
    decomposeToBlades() {
        const ret = wasm.wbivector_decomposeToBlades(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return takeFromExternrefTable0(ret[0]);
    }
    /**
     * @returns {number}
     */
    get dimensions() {
        const ret = wasm.wbivector_dimensions(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @returns {Float64Array}
     */
    expMatrix() {
        const ret = wasm.wbivector_expMatrix(this.__wbg_ptr);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {WSimilitude}
     */
    exp() {
        const ret = wasm.wbivector_exp(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitude.__wrap(ret[0]);
    }
    /**
     * @returns {Float64Array}
     */
    generatorMatrix() {
        const ret = wasm.wbivector_generatorMatrix(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {WBivector} o
     * @returns {number}
     */
    innerProduct(o) {
        _assertClass(o, WBivector);
        const ret = wasm.wbivector_innerProduct(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * @returns {boolean}
     */
    isSimpleBlade() {
        const ret = wasm.wbivector_isSimpleBlade(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {number}
     */
    magnitude() {
        const ret = wasm.wbivector_magnitude(this.__wbg_ptr);
        return ret;
    }
    /**
     * @param {Float64Array | number[]} m
     * @returns {WBivector}
     */
    mapUsing(m) {
        const ptr0 = passArrayF64ToWasm0(m, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wbivector_mapUsing(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBivector.__wrap(ret[0]);
    }
    /**
     * @returns {number}
     */
    normSquared() {
        const ret = wasm.wbivector_normSquared(this.__wbg_ptr);
        return ret;
    }
    /**
     * @returns {WBivector}
     */
    normalized() {
        const ret = wasm.wbivector_normalized(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBivector.__wrap(ret[0]);
    }
    /**
     * @returns {number}
     */
    pfaffian() {
        const ret = wasm.wbivector_pfaffian(this.__wbg_ptr);
        return ret;
    }
    /**
     * @param {Float64Array | number[]} v
     * @returns {Float64Array}
     */
    projectVector(v) {
        const ptr0 = passArrayF64ToWasm0(v, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wbivector_projectVector(this.__wbg_ptr, ptr0, len0);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v2;
    }
    /**
     * @param {WBivector} o
     * @param {number} t
     * @returns {WBivector}
     */
    slerp(o, t) {
        _assertClass(o, WBivector);
        const ret = wasm.wbivector_slerp(this.__wbg_ptr, o.__wbg_ptr, t);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBivector.__wrap(ret[0]);
    }
    /**
     * @param {WBivector} o
     * @returns {WBivector}
     */
    subtract(o) {
        _assertClass(o, WBivector);
        const ret = wasm.wbivector_subtract(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBivector.__wrap(ret[0]);
    }
    /**
     * @param {number} s
     * @returns {WBivector}
     */
    times(s) {
        const ret = wasm.wbivector_times(this.__wbg_ptr, s);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBivector.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WBivector.prototype[Symbol.dispose] = WBivector.prototype.free;

/**
 * Conformal geometric algebra over R^n (canonical or Witt basis layout).
 */
export class WCga {
    static __wrap(ptr) {
        const obj = Object.create(WCga.prototype);
        obj.__wbg_ptr = ptr;
        WCgaFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WCgaFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wcga_free(ptr, 0);
    }
    /**
     * @param {WSubspace} b
     * @returns {string}
     */
    bladeKind(b) {
        let deferred1_0;
        let deferred1_1;
        try {
            _assertClass(b, WSubspace);
            const ret = wasm.wcga_bladeKind(this.__wbg_ptr, b.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * @param {number} n
     * @returns {WCga}
     */
    static canonical(n) {
        const ret = wasm.wcga_canonical(n);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WCga.__wrap(ret[0]);
    }
    /**
     * @param {WSubspace} b
     * @returns {WCgaComponents}
     */
    decodeIpns(b) {
        _assertClass(b, WSubspace);
        const ret = wasm.wcga_decodeIpns(this.__wbg_ptr, b.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WCgaComponents.__wrap(ret[0]);
    }
    /**
     * @param {WSubspace} b
     * @returns {WCgaComponents}
     */
    decodeOpns(b) {
        _assertClass(b, WSubspace);
        const ret = wasm.wcga_decodeOpns(this.__wbg_ptr, b.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WCgaComponents.__wrap(ret[0]);
    }
    /**
     * @param {number} weight
     * @returns {WSubspace}
     */
    ei(weight) {
        const ret = wasm.wcga_ei(this.__wbg_ptr, weight);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {number} weight
     * @returns {WSubspace}
     */
    eo(weight) {
        const ret = wasm.wcga_eo(this.__wbg_ptr, weight);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @returns {number}
     */
    get euclideanDimensions() {
        const ret = wasm.wcga_euclideanDimensions(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @returns {WSpace}
     */
    euclideanSpace() {
        const ret = wasm.wcga_euclideanSpace(this.__wbg_ptr);
        return WSpace.__wrap(ret);
    }
    /**
     * @param {Float64Array | number[]} normal
     * @param {number} origin_distance
     * @returns {WSimilitude}
     */
    hyperPlaneReflection(normal, origin_distance) {
        const val2 = +origin_distance;
        const ptr0 = passArrayF64ToWasm0(normal, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wcga_hyperPlaneReflection(this.__wbg_ptr, ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitude.__wrap(ret[0]);
    }
    /**
     * @param {WSubspace} b
     * @param {Float64Array | number[]} p
     * @returns {boolean}
     */
    ipnsContainsPoint(b, p) {
        _assertClass(b, WSubspace);
        const ptr0 = passArrayF64ToWasm0(p, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wcga_ipnsContainsPoint(this.__wbg_ptr, b.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0] !== 0;
    }
    /**
     * @param {WSubspace} attitude
     * @param {number} weight
     * @returns {WSubspace}
     */
    ipnsDirection(attitude, weight) {
        _assertClass(attitude, WSubspace);
        const ret = wasm.wcga_ipnsDirection(this.__wbg_ptr, attitude.__wbg_ptr, weight);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} center
     * @param {WSubspace} attitude
     * @param {number} weight
     * @returns {WSubspace}
     */
    ipnsFlat(center, attitude, weight) {
        _assertClass(attitude, WSubspace);
        const val2 = +weight;
        const ptr0 = passArrayF64ToWasm0(center, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wcga_ipnsFlat(this.__wbg_ptr, ptr0, len0, attitude.__wbg_ptr, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} normal
     * @param {number} distance
     * @param {number} weight
     * @returns {WSubspace}
     */
    ipnsHyperPlane(normal, distance, weight) {
        const val2 = +distance;
        const val3 = +weight;
        const ptr0 = passArrayF64ToWasm0(normal, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wcga_ipnsHyperPlane(this.__wbg_ptr, ptr0, len0, val2, val3);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} center
     * @param {number} squared_radius
     * @param {number} weight
     * @returns {WSubspace}
     */
    ipnsHyperSphere(center, squared_radius, weight) {
        const val2 = +squared_radius;
        const val3 = +weight;
        const ptr0 = passArrayF64ToWasm0(center, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wcga_ipnsHyperSphere(this.__wbg_ptr, ptr0, len0, val2, val3);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} center
     * @param {WSubspace} attitude
     * @param {number} squared_radius
     * @param {number} weight
     * @returns {WSubspace}
     */
    ipnsRound(center, attitude, squared_radius, weight) {
        _assertClass(attitude, WSubspace);
        const val2 = +squared_radius;
        const val3 = +weight;
        const ptr0 = passArrayF64ToWasm0(center, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wcga_ipnsRound(this.__wbg_ptr, ptr0, len0, attitude.__wbg_ptr, val2, val3);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} center
     * @param {WSubspace} attitude
     * @param {number} weight
     * @returns {WSubspace}
     */
    ipnsTangent(center, attitude, weight) {
        _assertClass(attitude, WSubspace);
        const val2 = +weight;
        const ptr0 = passArrayF64ToWasm0(center, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wcga_ipnsTangent(this.__wbg_ptr, ptr0, len0, attitude.__wbg_ptr, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @returns {string}
     */
    get layout() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.wcga_layout(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * @param {Float64Array | number[]} a
     * @param {Float64Array | number[]} b
     * @param {number} factor
     * @returns {WSimilitude}
     */
    loxodromic(a, b, factor) {
        const val3 = +factor;
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArrayF64ToWasm0(a, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(b, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wcga_loxodromic(this.__wbg_ptr, ptr0, len0, ptr1, len1, val3);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitude.__wrap(ret[0]);
    }
    /**
     * Map N Euclidean points (row-major N×n) through a CGA versor: embed as conformal points,
     * apply, and dehomogenise. Points sent to infinity come back as NaN.
     * @param {WSimilitude} versor
     * @param {Float64Array | number[]} points
     * @returns {Float64Array}
     */
    mapPoints(versor, points) {
        _assertClass(versor, WSimilitude);
        const ptr0 = passArrayF64ToWasm0(points, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wcga_mapPoints(this.__wbg_ptr, versor.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return takeFromExternrefTable0(ret[0]);
    }
    /**
     * @returns {WSpace}
     */
    minkowskiSpace() {
        const ret = wasm.wcga_minkowskiSpace(this.__wbg_ptr);
        return WSpace.__wrap(ret);
    }
    /**
     * @param {WSubspace} b
     * @returns {WSubspace}
     */
    normalizeBlade(b) {
        _assertClass(b, WSubspace);
        const ret = wasm.wcga_normalizeBlade(this.__wbg_ptr, b.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {WSubspace} attitude
     * @param {number} weight
     * @returns {WSubspace}
     */
    opnsDirection(attitude, weight) {
        _assertClass(attitude, WSubspace);
        const ret = wasm.wcga_opnsDirection(this.__wbg_ptr, attitude.__wbg_ptr, weight);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {WSubspace} b
     * @param {Float64Array | number[]} p
     * @returns {number}
     */
    opnsFlatDistanceToPoint(b, p) {
        _assertClass(b, WSubspace);
        const ptr0 = passArrayF64ToWasm0(p, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wcga_opnsFlatDistanceToPoint(this.__wbg_ptr, b.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * @param {Float64Array | number[]} center
     * @param {WSubspace} attitude
     * @param {number} weight
     * @returns {WSubspace}
     */
    opnsFlat(center, attitude, weight) {
        _assertClass(attitude, WSubspace);
        const val2 = +weight;
        const ptr0 = passArrayF64ToWasm0(center, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wcga_opnsFlat(this.__wbg_ptr, ptr0, len0, attitude.__wbg_ptr, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {WSubspace} b
     * @param {Float64Array | number[]} p
     * @returns {number}
     */
    opnsRoundDistanceToPoint(b, p) {
        _assertClass(b, WSubspace);
        const ptr0 = passArrayF64ToWasm0(p, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wcga_opnsRoundDistanceToPoint(this.__wbg_ptr, b.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * @param {Float64Array | number[]} center
     * @param {WSubspace} attitude
     * @param {number} squared_radius
     * @param {number} weight
     * @returns {WSubspace}
     */
    opnsRound(center, attitude, squared_radius, weight) {
        _assertClass(attitude, WSubspace);
        const val2 = +squared_radius;
        const val3 = +weight;
        const ptr0 = passArrayF64ToWasm0(center, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wcga_opnsRound(this.__wbg_ptr, ptr0, len0, attitude.__wbg_ptr, val2, val3);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} center
     * @param {WSubspace} attitude
     * @param {number} weight
     * @returns {WSubspace}
     */
    opnsTangent(center, attitude, weight) {
        _assertClass(attitude, WSubspace);
        const val2 = +weight;
        const ptr0 = passArrayF64ToWasm0(center, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wcga_opnsTangent(this.__wbg_ptr, ptr0, len0, attitude.__wbg_ptr, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} p
     * @returns {WSimilitude}
     */
    pointReflection(p) {
        const ptr0 = passArrayF64ToWasm0(p, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wcga_pointReflection(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitude.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} p
     * @param {number} weight
     * @returns {WSubspace}
     */
    point(p, weight) {
        const val2 = +weight;
        const ptr0 = passArrayF64ToWasm0(p, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wcga_point(this.__wbg_ptr, ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @returns {string}
     */
    repr() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.wcga_repr(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * @param {Float64Array | number[]} point
     * @param {Float64Array | number[]} axis
     * @param {number} angle
     * @returns {WSimilitude}
     */
    rotationAroundAxis3d(point, axis, angle) {
        const val3 = +angle;
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArrayF64ToWasm0(point, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(axis, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wcga_rotationAroundAxis3d(this.__wbg_ptr, ptr0, len0, ptr1, len1, val3);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitude.__wrap(ret[0]);
    }
    /**
     * Uniform scaling by `s` about `center` (pass an empty array for the origin).
     * @param {Float64Array | number[]} center
     * @param {number} s
     * @returns {WSimilitude}
     */
    scaling(center, s) {
        const val2 = +s;
        const ptr0 = passArrayF64ToWasm0(center, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wcga_scaling(this.__wbg_ptr, ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitude.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} point
     * @param {Float64Array | number[]} axis
     * @param {number} angle
     * @param {number} distance
     * @returns {WSimilitude}
     */
    screwMotion3d(point, axis, angle, distance) {
        const val3 = +angle;
        const val4 = +distance;
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArrayF64ToWasm0(point, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(axis, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wcga_screwMotion3d(this.__wbg_ptr, ptr0, len0, ptr1, len1, val3, val4);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitude.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} center
     * @param {number} squared_radius
     * @returns {WSimilitude}
     */
    sphericalInversion(center, squared_radius) {
        const val2 = +squared_radius;
        const ptr0 = passArrayF64ToWasm0(center, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wcga_sphericalInversion(this.__wbg_ptr, ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitude.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} t
     * @returns {WSimilitude}
     */
    translation(t) {
        const ptr0 = passArrayF64ToWasm0(t, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wcga_translation(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitude.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} t
     * @returns {WSimilitude}
     */
    transversion(t) {
        const ptr0 = passArrayF64ToWasm0(t, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wcga_transversion(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitude.__wrap(ret[0]);
    }
    /**
     * @param {number} n
     * @returns {WCga}
     */
    static witt(n) {
        const ret = wasm.wcga_witt(n);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WCga.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WCga.prototype[Symbol.dispose] = WCga.prototype.free;

/**
 * Euclidean decomposition of a CGA blade.
 */
export class WCgaComponents {
    static __wrap(ptr) {
        const obj = Object.create(WCgaComponents.prototype);
        obj.__wbg_ptr = ptr;
        WCgaComponentsFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WCgaComponentsFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wcgacomponents_free(ptr, 0);
    }
    /**
     * @returns {Float64Array}
     */
    get center() {
        const ret = wasm.wcgacomponents_center(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {string}
     */
    get kind() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.wcgacomponents_kind(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * @returns {Float64Array}
     */
    pointPairEndpoints() {
        const ret = wasm.wcgacomponents_pointPairEndpoints(this.__wbg_ptr);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {number}
     */
    get signedRadius() {
        const ret = wasm.wcgacomponents_signedRadius(this.__wbg_ptr);
        return ret;
    }
    /**
     * @returns {number}
     */
    get squaredRadius() {
        const ret = wasm.wcgacomponents_squaredRadius(this.__wbg_ptr);
        return ret;
    }
    /**
     * `count` points on the carrier (row-major count×n), for drawing circles, spheres, lines.
     * @param {number} count
     * @param {number | null} [radius]
     * @returns {Float64Array}
     */
    supportingPoints(count, radius) {
        const ret = wasm.wcgacomponents_supportingPoints(this.__wbg_ptr, count, !isLikeNone(radius), isLikeNone(radius) ? 0 : radius);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return takeFromExternrefTable0(ret[0]);
    }
    /**
     * @returns {string}
     */
    toString() {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.wcgacomponents_toString(this.__wbg_ptr);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * @param {boolean} normalize
     * @returns {WSubspace}
     */
    vgaAttitude(normalize) {
        const ret = wasm.wcgacomponents_vgaAttitude(this.__wbg_ptr, normalize);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {boolean} normalize
     * @returns {WSubspace}
     */
    vgaNormal(normalize) {
        const ret = wasm.wcgacomponents_vgaNormal(this.__wbg_ptr, normalize);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @returns {number}
     */
    get weight() {
        const ret = wasm.wcgacomponents_weight(this.__wbg_ptr);
        return ret;
    }
}
if (Symbol.dispose) WCgaComponents.prototype[Symbol.dispose] = WCgaComponents.prototype.free;

/**
 * Complex result: `re` and `im` each `rows·cols` (plane-major), plus `omegas` for the DFT grid.
 */
export class WComplexArray {
    static __wrap(ptr) {
        const obj = Object.create(WComplexArray.prototype);
        obj.__wbg_ptr = ptr;
        WComplexArrayFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WComplexArrayFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wcomplexarray_free(ptr, 0);
    }
    /**
     * @returns {number}
     */
    get cols() {
        const ret = wasm.wcomplexarray_cols(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @returns {Float64Array}
     */
    im() {
        const ret = wasm.wcomplexarray_im(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {Float64Array}
     */
    omegas() {
        const ret = wasm.wcomplexarray_omegas(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {Float64Array}
     */
    re() {
        const ret = wasm.wcomplexarray_re(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {number}
     */
    get rows() {
        const ret = wasm.wcomplexarray_rows(this.__wbg_ptr);
        return ret >>> 0;
    }
}
if (Symbol.dispose) WComplexArray.prototype[Symbol.dispose] = WComplexArray.prototype.free;

/**
 * Conformal space of ℝⁿ as full multivectors.
 */
export class WConformalSpace {
    static __wrap(ptr) {
        const obj = Object.create(WConformalSpace.prototype);
        obj.__wbg_ptr = ptr;
        WConformalSpaceFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WConformalSpaceFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wconformalspace_free(ptr, 0);
    }
    /**
     * @param {WMultivector} sphere
     * @returns {Float64Array}
     */
    center(sphere) {
        _assertClass(sphere, WMultivector);
        const ret = wasm.wconformalspace_center(this.__wbg_ptr, sphere.__wbg_ptr);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {number} n
     * @returns {WConformalSpace}
     */
    static create(n) {
        const ret = wasm.wconformalspace_create(n);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WConformalSpace.__wrap(ret[0]);
    }
    /**
     * @param {WMultivector} hyperplane
     * @returns {number}
     */
    distanceFromOrigin(hyperplane) {
        _assertClass(hyperplane, WMultivector);
        const ret = wasm.wconformalspace_distanceFromOrigin(this.__wbg_ptr, hyperplane.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * @param {Float64Array | number[]} points
     * @param {number} n
     * @returns {WMultivector}
     */
    flatThrough(points, n) {
        const val2 = +n;
        const ptr0 = passArrayF64ToWasm0(points, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wconformalspace_flatThrough(this.__wbg_ptr, ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} normal
     * @param {number} distance
     * @returns {WMultivector}
     */
    hyperplane(normal, distance) {
        const val2 = +distance;
        const ptr0 = passArrayF64ToWasm0(normal, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wconformalspace_hyperplane(this.__wbg_ptr, ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @param {WMultivector} hyperplane
     * @returns {Float64Array}
     */
    normal(hyperplane) {
        _assertClass(hyperplane, WMultivector);
        const ret = wasm.wconformalspace_normal(this.__wbg_ptr, hyperplane.__wbg_ptr);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {Float64Array | number[]} position
     * @returns {WMultivector}
     */
    point(position) {
        const ptr0 = passArrayF64ToWasm0(position, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wconformalspace_point(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} points
     * @param {number} n
     * @returns {WMultivector}
     */
    roundThrough(points, n) {
        const val2 = +n;
        const ptr0 = passArrayF64ToWasm0(points, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wconformalspace_roundThrough(this.__wbg_ptr, ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} center
     * @param {number} squared_radius
     * @returns {WMultivector}
     */
    sphere(center, squared_radius) {
        const val2 = +squared_radius;
        const ptr0 = passArrayF64ToWasm0(center, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wconformalspace_sphere(this.__wbg_ptr, ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @param {WMultivector} a
     * @param {WMultivector} b
     * @returns {number}
     */
    squaredDistance(a, b) {
        _assertClass(a, WMultivector);
        _assertClass(b, WMultivector);
        const ret = wasm.wconformalspace_squaredDistance(this.__wbg_ptr, a.__wbg_ptr, b.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * @param {WMultivector} sphere
     * @returns {number}
     */
    squaredRadius(sphere) {
        _assertClass(sphere, WMultivector);
        const ret = wasm.wconformalspace_squaredRadius(this.__wbg_ptr, sphere.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * @param {WMultivector} opns
     * @returns {WMultivector}
     */
    toIpns(opns) {
        _assertClass(opns, WMultivector);
        const ret = wasm.wconformalspace_toIpns(this.__wbg_ptr, opns.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @param {WMultivector} ipns
     * @returns {WMultivector}
     */
    toOpns(ipns) {
        _assertClass(ipns, WMultivector);
        const ret = wasm.wconformalspace_toOpns(this.__wbg_ptr, ipns.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WConformalSpace.prototype[Symbol.dispose] = WConformalSpace.prototype.free;

/**
 * The circles and lines that a real multichannel periodic signal is the sum of.
 */
export class WHarmonicSpectrum {
    static __wrap(ptr) {
        const obj = Object.create(WHarmonicSpectrum.prototype);
        obj.__wbg_ptr = ptr;
        WHarmonicSpectrumFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WHarmonicSpectrumFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wharmonicspectrum_free(ptr, 0);
    }
    /**
     * @param {Float64Array | number[]} x
     * @param {number} period
     * @param {number} n
     * @param {boolean} adaptive
     * @returns {WHarmonicSpectrum}
     */
    static analyze(x, period, n, adaptive) {
        const val2 = +period;
        const val3 = +n;
        const val4 = +adaptive;
        const ptr0 = passArrayF64ToWasm0(x, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wharmonicspectrum_analyze(ptr0, len0, val2, val3, val4);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WHarmonicSpectrum.__wrap(ret[0]);
    }
    /**
     * `[harmonic, piece or −1, size, sense or 0 for a line]` of component `i`.
     * @param {number} i
     * @returns {Float64Array}
     */
    component(i) {
        const ret = wasm.wharmonicspectrum_component(this.__wbg_ptr, i);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {number}
     */
    count() {
        const ret = wasm.wharmonicspectrum_count(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @returns {number}
     */
    energy() {
        const ret = wasm.wharmonicspectrum_energy(this.__wbg_ptr);
        return ret;
    }
    /**
     * @param {number} i
     * @returns {WComplexArray}
     */
    phasor(i) {
        const ret = wasm.wharmonicspectrum_phasor(this.__wbg_ptr, i);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WComplexArray.__wrap(ret[0]);
    }
    /**
     * @returns {Float64Array}
     */
    reconstruct() {
        const ret = wasm.wharmonicspectrum_reconstruct(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
}
if (Symbol.dispose) WHarmonicSpectrum.prototype[Symbol.dispose] = WHarmonicSpectrum.prototype.free;

/**
 * An ordered product of plane rotations and directional scalings of ℝⁿ; the first map is applied first.
 */
export class WMapSequence {
    static __wrap(ptr) {
        const obj = Object.create(WMapSequence.prototype);
        obj.__wbg_ptr = ptr;
        WMapSequenceFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WMapSequenceFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wmapsequence_free(ptr, 0);
    }
    /**
     * @returns {number}
     */
    count() {
        const ret = wasm.wmapsequence_count(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @returns {number}
     */
    dimension() {
        const ret = wasm.wmapsequence_dimension(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * `kind` is `rotations`, `orthogonal`, `reflections` or `scalings`.
     * @param {string} kind
     * @param {Float64Array | number[]} matrix
     * @param {number} n
     * @param {number | null} [tolerance]
     * @returns {WMapSequence}
     */
    static factor(kind, matrix, n, tolerance) {
        const val3 = +n;
        const val4 = +(isLikeNone(tolerance) ? 0 : tolerance);
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(kind, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(matrix, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.wmapsequence_factor(ptr0, len0, ptr1, len1, val3, !isLikeNone(tolerance), val4);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMapSequence.__wrap(ret[0]);
    }
    /**
     * @returns {WMapSequence}
     */
    inverse() {
        const ret = wasm.wmapsequence_inverse(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMapSequence.__wrap(ret[0]);
    }
    /**
     * Map `i`: `[0, angle, u_1..u_n, v_1..v_n]` for a rotation, `[1, factor, d_1..d_n]` for a scaling.
     * @param {number} i
     * @returns {Float64Array}
     */
    item(i) {
        const ret = wasm.wmapsequence_item(this.__wbg_ptr, i);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {WMapSequence}
     */
    reduced() {
        const ret = wasm.wmapsequence_reduced(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMapSequence.__wrap(ret[0]);
    }
    /**
     * @returns {Float64Array}
     */
    toMatrix() {
        const ret = wasm.wmapsequence_toMatrix(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {WMapSequence}
     */
    toReflections() {
        const ret = wasm.wmapsequence_toReflections(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMapSequence.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WMapSequence.prototype[Symbol.dispose] = WMapSequence.prototype.free;

/**
 * Sparse multivector of a geometric algebra (at most 128 basis vectors).
 */
export class WMultivector {
    static __wrap(ptr) {
        const obj = Object.create(WMultivector.prototype);
        obj.__wbg_ptr = ptr;
        WMultivectorFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WMultivectorFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wmultivector_free(ptr, 0);
    }
    /**
     * @param {WMultivector} o
     * @returns {WMultivector}
     */
    add(o) {
        _assertClass(o, WMultivector);
        const ret = wasm.wmultivector_add(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @returns {WAlgebra}
     */
    algebra() {
        const ret = wasm.wmultivector_algebra(this.__wbg_ptr);
        return WAlgebra.__wrap(ret);
    }
    /**
     * @param {WMultivector} o
     * @returns {WMultivector}
     */
    antiCommutator(o) {
        _assertClass(o, WMultivector);
        const ret = wasm.wmultivector_antiCommutator(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @returns {WMultivector}
     */
    cliffordConjugate() {
        const ret = wasm.wmultivector_cliffordConjugate(this.__wbg_ptr);
        return WMultivector.__wrap(ret);
    }
    /**
     * @returns {Float64Array}
     */
    coefficients() {
        const ret = wasm.wmultivector_coefficients(this.__wbg_ptr);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {WMultivector} o
     * @returns {WMultivector}
     */
    commutator(o) {
        _assertClass(o, WMultivector);
        const ret = wasm.wmultivector_commutator(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @returns {WMultivector}
     */
    cos() {
        const ret = wasm.wmultivector_cos(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @returns {WMultivector}
     */
    cosh() {
        const ret = wasm.wmultivector_cosh(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @param {number} tolerance
     * @returns {WMultivector}
     */
    dropSmallTerms(tolerance) {
        const ret = wasm.wmultivector_dropSmallTerms(this.__wbg_ptr, tolerance);
        return WMultivector.__wrap(ret);
    }
    /**
     * @param {number | null} [n]
     * @returns {WMultivector}
     */
    dual(n) {
        const ret = wasm.wmultivector_dual(this.__wbg_ptr, isLikeNone(n) ? Number.MAX_SAFE_INTEGER : (n) >>> 0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @returns {number}
     */
    enorm() {
        const ret = wasm.wmultivector_enorm(this.__wbg_ptr);
        return ret;
    }
    /**
     * @returns {WMultivector}
     */
    enormalized() {
        const ret = wasm.wmultivector_enormalized(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @returns {WMultivector}
     */
    evenPart() {
        const ret = wasm.wmultivector_evenPart(this.__wbg_ptr);
        return WMultivector.__wrap(ret);
    }
    /**
     * @returns {WMultivector}
     */
    exp() {
        const ret = wasm.wmultivector_exp(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @param {WMultivector} o
     * @returns {WMultivector}
     */
    fdp(o) {
        _assertClass(o, WMultivector);
        const ret = wasm.wmultivector_fdp(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @param {WBivector} b
     * @returns {WMultivector}
     */
    static fromBivector(b) {
        _assertClass(b, WBivector);
        const ret = wasm.wmultivector_fromBivector(b.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @param {number} p
     * @param {number} q
     * @param {number} r
     * @param {Float64Array | number[]} coefficients
     * @returns {WMultivector}
     */
    static fromCoefficients(p, q, r, coefficients) {
        const val2 = +p;
        const val3 = +q;
        const val4 = +r;
        const ptr0 = passArrayF64ToWasm0(coefficients, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wmultivector_fromCoefficients(val2, val3, val4, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @param {WSimilitude} s
     * @returns {WMultivector}
     */
    static fromSimilitude(s) {
        _assertClass(s, WSimilitude);
        const ret = wasm.wmultivector_fromSimilitude(s.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @param {WSubspace} s
     * @returns {WMultivector}
     */
    static fromSubspace(s) {
        _assertClass(s, WSubspace);
        const ret = wasm.wmultivector_fromSubspace(s.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @param {WMultivector} o
     * @returns {WMultivector}
     */
    gp(o) {
        _assertClass(o, WMultivector);
        const ret = wasm.wmultivector_gp(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @returns {WMultivector}
     */
    gradeInvolution() {
        const ret = wasm.wmultivector_gradeInvolution(this.__wbg_ptr);
        return WMultivector.__wrap(ret);
    }
    /**
     * @param {number} k
     * @returns {WMultivector}
     */
    grade(k) {
        const ret = wasm.wmultivector_grade(this.__wbg_ptr, k);
        return WMultivector.__wrap(ret);
    }
    /**
     * @param {number} tolerance
     * @returns {Uint32Array}
     */
    grades(tolerance) {
        const ret = wasm.wmultivector_grades(this.__wbg_ptr, tolerance);
        var v1 = getArrayU32FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 4, 4);
        return v1;
    }
    /**
     * @param {WMultivector} o
     * @returns {WMultivector}
     */
    hip(o) {
        _assertClass(o, WMultivector);
        const ret = wasm.wmultivector_hip(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * Orthogonal invariant planes of a Euclidean bivector: flat `[weight, u_1..u_n, v_1..v_n, ...]`.
     * @returns {Float64Array}
     */
    invariantPlanes() {
        const ret = wasm.wmultivector_invariantPlanes(this.__wbg_ptr);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {WMultivector}
     */
    inverse() {
        const ret = wasm.wmultivector_inverse(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @param {number} tolerance
     * @returns {boolean}
     */
    isBlade(tolerance) {
        const ret = wasm.wmultivector_isBlade(this.__wbg_ptr, tolerance);
        return ret !== 0;
    }
    /**
     * @param {WMultivector} o
     * @param {number} rtol
     * @param {number} atol
     * @returns {boolean}
     */
    isClose(o, rtol, atol) {
        _assertClass(o, WMultivector);
        const ret = wasm.wmultivector_isClose(this.__wbg_ptr, o.__wbg_ptr, rtol, atol);
        return ret !== 0;
    }
    /**
     * @param {number} tolerance
     * @returns {boolean}
     */
    isVersor(tolerance) {
        const ret = wasm.wmultivector_isVersor(this.__wbg_ptr, tolerance);
        return ret !== 0;
    }
    /**
     * @param {WMultivector} o
     * @returns {WMultivector}
     */
    lc(o) {
        _assertClass(o, WMultivector);
        const ret = wasm.wmultivector_lc(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @returns {number}
     */
    normSquared() {
        const ret = wasm.wmultivector_normSquared(this.__wbg_ptr);
        return ret;
    }
    /**
     * @returns {WMultivector}
     */
    normalized() {
        const ret = wasm.wmultivector_normalized(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @returns {WMultivector}
     */
    oddPart() {
        const ret = wasm.wmultivector_oddPart(this.__wbg_ptr);
        return WMultivector.__wrap(ret);
    }
    /**
     * @param {WMultivector} o
     * @returns {WMultivector}
     */
    op(o) {
        _assertClass(o, WMultivector);
        const ret = wasm.wmultivector_op(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * Product by name: gp, op, lcp, rcp, sp, fdp or hip, optionally with the Euclidean metric.
     * @param {string} kind
     * @param {WMultivector} o
     * @param {boolean} euclidean
     * @returns {WMultivector}
     */
    product(kind, o, euclidean) {
        _assertClass(o, WMultivector);
        const val2 = +euclidean;
        const ptr0 = passStringToWasm0(kind, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wmultivector_product(this.__wbg_ptr, ptr0, len0, o.__wbg_ptr, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @param {WMultivector} o
     * @returns {WMultivector}
     */
    rc(o) {
        _assertClass(o, WMultivector);
        const ret = wasm.wmultivector_rc(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @returns {WMultivector}
     */
    reverse() {
        const ret = wasm.wmultivector_reverse(this.__wbg_ptr);
        return WMultivector.__wrap(ret);
    }
    /**
     * @returns {number}
     */
    scalarPart() {
        const ret = wasm.wmultivector_scalarPart(this.__wbg_ptr);
        return ret;
    }
    /**
     * @param {WMultivector} o
     * @returns {number}
     */
    scalarProduct(o) {
        _assertClass(o, WMultivector);
        const ret = wasm.wmultivector_scalarProduct(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * @returns {WMultivector}
     */
    sin() {
        const ret = wasm.wmultivector_sin(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @returns {WMultivector}
     */
    sinh() {
        const ret = wasm.wmultivector_sinh(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @param {WMultivector} o
     * @returns {WMultivector}
     */
    subtract(o) {
        _assertClass(o, WMultivector);
        const ret = wasm.wmultivector_subtract(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * Flat `[k, i_1..i_k, c, ...]` groups of the stored terms.
     * @returns {Float64Array}
     */
    terms() {
        const ret = wasm.wmultivector_terms(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {number} s
     * @returns {WMultivector}
     */
    times(s) {
        const ret = wasm.wmultivector_times(this.__wbg_ptr, s);
        return WMultivector.__wrap(ret);
    }
    /**
     * @param {number | null} [n]
     * @returns {Float64Array}
     */
    toArray(n) {
        const ret = wasm.wmultivector_toArray(this.__wbg_ptr, isLikeNone(n) ? Number.MAX_SAFE_INTEGER : (n) >>> 0);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {WSpace} space
     * @returns {WBivector}
     */
    toBivector(space) {
        _assertClass(space, WSpace);
        const ret = wasm.wmultivector_toBivector(this.__wbg_ptr, space.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBivector.__wrap(ret[0]);
    }
    /**
     * @returns {string}
     */
    toLatex() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.wmultivector_toLatex(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * @param {WSpace} space
     * @param {number} scaling_factor
     * @returns {WSimilitude}
     */
    toSimilitude(space, scaling_factor) {
        _assertClass(space, WSpace);
        const ret = wasm.wmultivector_toSimilitude(this.__wbg_ptr, space.__wbg_ptr, scaling_factor);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitude.__wrap(ret[0]);
    }
    /**
     * @param {number | null} [n]
     * @returns {Float64Array}
     */
    toSkewMatrix(n) {
        const ret = wasm.wmultivector_toSkewMatrix(this.__wbg_ptr, isLikeNone(n) ? Number.MAX_SAFE_INTEGER : (n) >>> 0);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {string}
     */
    toString() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.wmultivector_toString(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * @param {WSpace} space
     * @returns {WSubspace}
     */
    toSubspace(space) {
        _assertClass(space, WSpace);
        const ret = wasm.wmultivector_toSubspace(this.__wbg_ptr, space.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {number | null} [n]
     * @returns {WMultivector}
     */
    undual(n) {
        const ret = wasm.wmultivector_undual(this.__wbg_ptr, isLikeNone(n) ? Number.MAX_SAFE_INTEGER : (n) >>> 0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @param {number | null} [n]
     * @returns {Float64Array}
     */
    vectorPart(n) {
        const ret = wasm.wmultivector_vectorPart(this.__wbg_ptr, isLikeNone(n) ? Number.MAX_SAFE_INTEGER : (n) >>> 0);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {number} p
     * @param {number} q
     * @param {number} r
     * @param {Float64Array | number[]} coordinates
     * @returns {WMultivector}
     */
    static vector(p, q, r, coordinates) {
        const val2 = +p;
        const val3 = +q;
        const val4 = +r;
        const ptr0 = passArrayF64ToWasm0(coordinates, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wmultivector_vector(val2, val3, val4, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @returns {WMultivector}
     */
    versorInverse() {
        const ret = wasm.wmultivector_versorInverse(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WMultivector.prototype[Symbol.dispose] = WMultivector.prototype.free;

/**
 * The extension of a linear map of vectors to the whole algebra.
 */
export class WOutermorphism {
    static __wrap(ptr) {
        const obj = Object.create(WOutermorphism.prototype);
        obj.__wbg_ptr = ptr;
        WOutermorphismFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WOutermorphismFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_woutermorphism_free(ptr, 0);
    }
    /**
     * @param {WMultivector} x
     * @returns {WMultivector}
     */
    apply(x) {
        _assertClass(x, WMultivector);
        const ret = wasm.woutermorphism_apply(this.__wbg_ptr, x.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @param {number} grade
     * @param {number | null} [n]
     * @returns {Float64Array}
     */
    compoundMatrix(grade, n) {
        const ret = wasm.woutermorphism_compoundMatrix(this.__wbg_ptr, grade, isLikeNone(n) ? Number.MAX_SAFE_INTEGER : (n) >>> 0);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {WAlgebra} algebra
     * @param {Float64Array | number[]} matrix
     * @param {number} n
     * @returns {WOutermorphism}
     */
    static create(algebra, matrix, n) {
        _assertClass(algebra, WAlgebra);
        const val2 = +n;
        const ptr0 = passArrayF64ToWasm0(matrix, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.woutermorphism_create(algebra.__wbg_ptr, ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WOutermorphism.__wrap(ret[0]);
    }
    /**
     * @param {number | null} [n]
     * @returns {number}
     */
    determinant(n) {
        const ret = wasm.woutermorphism_determinant(this.__wbg_ptr, isLikeNone(n) ? Number.MAX_SAFE_INTEGER : (n) >>> 0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * @param {number | null} [n]
     * @returns {Float64Array}
     */
    toMatrix(n) {
        const ret = wasm.woutermorphism_toMatrix(this.__wbg_ptr, isLikeNone(n) ? Number.MAX_SAFE_INTEGER : (n) >>> 0);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {WOutermorphism}
     */
    transpose() {
        const ret = wasm.woutermorphism_transpose(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WOutermorphism.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WOutermorphism.prototype[Symbol.dispose] = WOutermorphism.prototype.free;

/**
 * Projective geometric algebra over R^n (Galilean space of dimension n + 1).
 */
export class WPga {
    static __wrap(ptr) {
        const obj = Object.create(WPga.prototype);
        obj.__wbg_ptr = ptr;
        WPgaFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WPgaFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wpga_free(ptr, 0);
    }
    /**
     * @param {number} n
     * @returns {WPga}
     */
    static create(n) {
        const ret = wasm.wpga_create(n);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WPga.__wrap(ret[0]);
    }
    /**
     * @returns {WSpace}
     */
    galileanSpace() {
        const ret = wasm.wpga_galileanSpace(this.__wbg_ptr);
        return WSpace.__wrap(ret);
    }
    /**
     * @param {Float64Array | number[]} normal
     * @param {number} distance
     * @returns {WSimilitude}
     */
    hyperPlaneReflection(normal, distance) {
        const val2 = +distance;
        const ptr0 = passArrayF64ToWasm0(normal, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wpga_hyperPlaneReflection(this.__wbg_ptr, ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitude.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} normal
     * @param {number} distance
     * @param {number} weight
     * @returns {WSubspace}
     */
    hyperPlane(normal, distance, weight) {
        const val2 = +distance;
        const val3 = +weight;
        const ptr0 = passArrayF64ToWasm0(normal, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wpga_hyperPlane(this.__wbg_ptr, ptr0, len0, val2, val3);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} p
     * @param {Float64Array | number[]} direction
     * @param {number} weight
     * @returns {WSubspace}
     */
    line(p, direction, weight) {
        const val3 = +weight;
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArrayF64ToWasm0(p, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(direction, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wpga_line(this.__wbg_ptr, ptr0, len0, ptr1, len1, val3);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} p
     * @returns {WSimilitude}
     */
    pointReflection(p) {
        const ptr0 = passArrayF64ToWasm0(p, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wpga_pointReflection(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitude.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} p
     * @param {number} weight
     * @returns {WSubspace}
     */
    point(p, weight) {
        const val2 = +weight;
        const ptr0 = passArrayF64ToWasm0(p, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wpga_point(this.__wbg_ptr, ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {WSubspace} flat
     * @returns {WSimilitude}
     */
    reflection(flat) {
        _assertClass(flat, WSubspace);
        const ret = wasm.wpga_reflection(this.__wbg_ptr, flat.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitude.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} point
     * @param {Float64Array | number[]} axis
     * @param {number} angle
     * @returns {WSimilitude}
     */
    rotationAroundAxis3d(point, axis, angle) {
        const val3 = +angle;
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArrayF64ToWasm0(point, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(axis, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wpga_rotationAroundAxis3d(this.__wbg_ptr, ptr0, len0, ptr1, len1, val3);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitude.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} t
     * @returns {WSimilitude}
     */
    translation(t) {
        const ptr0 = passArrayF64ToWasm0(t, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wpga_translation(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitude.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WPga.prototype[Symbol.dispose] = WPga.prototype.free;

/**
 * Invariant planes (`P·2·n`) and rates of a bivector.
 */
export class WPlanes {
    static __wrap(ptr) {
        const obj = Object.create(WPlanes.prototype);
        obj.__wbg_ptr = ptr;
        WPlanesFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WPlanesFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wplanes_free(ptr, 0);
    }
    /**
     * @returns {Float64Array}
     */
    planes() {
        const ret = wasm.wplanes_planes(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {Float64Array}
     */
    rates() {
        const ret = wasm.wplanes_rates(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
}
if (Symbol.dispose) WPlanes.prototype[Symbol.dispose] = WPlanes.prototype.free;

/**
 * Polar data of a batch of vectors (see `nuga::signals::PolarDecomposition`).
 */
export class WPolarDecomposition {
    static __wrap(ptr) {
        const obj = Object.create(WPolarDecomposition.prototype);
        obj.__wbg_ptr = ptr;
        WPolarDecompositionFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WPolarDecompositionFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wpolardecomposition_free(ptr, 0);
    }
    /**
     * 1 where the sample contributes, 0 where it does not (zero, or skipped antipodal).
     * @param {string} antipodal
     * @param {Float64Array | number[] | null} [fallback]
     * @returns {Uint8Array}
     */
    activeMask(antipodal, fallback) {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(antipodal, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = isLikeNone(fallback) ? 0 : passArrayF64ToWasm0(fallback, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.wpolardecomposition_activeMask(this.__wbg_ptr, ptr0, len0, ptr1, len1);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v3 = getArrayU8FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 1, 1);
        return v3;
    }
    /**
     * @returns {Float64Array}
     */
    angles() {
        const ret = wasm.wpolardecomposition_angles(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {Float64Array}
     */
    cosines() {
        const ret = wasm.wpolardecomposition_cosines(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {number}
     */
    get count() {
        const ret = wasm.wpolardecomposition_count(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @returns {number}
     */
    get dimensions() {
        const ret = wasm.wpolardecomposition_dimensions(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @returns {Float64Array}
     */
    magnitudes() {
        const ret = wasm.wpolardecomposition_magnitudes(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {Float64Array}
     */
    planeVectors() {
        const ret = wasm.wpolardecomposition_planeVectors(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {number}
     */
    get reference() {
        const ret = wasm.wpolardecomposition_reference(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * Reflection normals `[m, e]` per sample (`T·2·n`, NuGA column order: `e` is applied first).
     * @param {string} antipodal
     * @param {Float64Array | number[] | null} [fallback]
     * @returns {Float64Array}
     */
    reflectionNormals(antipodal, fallback) {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(antipodal, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = isLikeNone(fallback) ? 0 : passArrayF64ToWasm0(fallback, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.wpolardecomposition_reflectionNormals(this.__wbg_ptr, ptr0, len0, ptr1, len1);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v3 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v3;
    }
    /**
     * @param {string} antipodal
     * @param {Float64Array | number[] | null} [fallback]
     * @returns {Float64Array}
     */
    rotationMatrices(antipodal, fallback) {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(antipodal, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = isLikeNone(fallback) ? 0 : passArrayF64ToWasm0(fallback, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.wpolardecomposition_rotationMatrices(this.__wbg_ptr, ptr0, len0, ptr1, len1);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v3 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v3;
    }
    /**
     * `|x_k| R_{x_k}(v_k)` for every sample (`v`: `T·n` values, or one `n`-vector for all).
     * @param {Float64Array | number[]} v
     * @param {string} antipodal
     * @param {Float64Array | number[] | null} [fallback]
     * @returns {Float64Array}
     */
    scaleRotate(v, antipodal, fallback) {
        let ptr0, len0, ptr1, len1, ptr2, len2;
        try {
            ptr0 = passArrayF64ToWasm0(v, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(antipodal, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = isLikeNone(fallback) ? 0 : passArrayF64ToWasm0(fallback, wasm.__wbindgen_malloc);
            len2 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 8, 8); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wpolardecomposition_scaleRotate(this.__wbg_ptr, ptr0, len0, ptr1, len1, ptr2, len2);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v4 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v4;
    }
    /**
     * @param {string} antipodal
     * @param {Float64Array | number[] | null} [fallback]
     * @returns {Float64Array}
     */
    similarityMatrices(antipodal, fallback) {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(antipodal, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = isLikeNone(fallback) ? 0 : passArrayF64ToWasm0(fallback, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.wpolardecomposition_similarityMatrices(this.__wbg_ptr, ptr0, len0, ptr1, len1);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v3 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v3;
    }
    /**
     * The polar similitudes as NuGA similitudes of the Euclidean `space` (`null` where undefined).
     * @param {WSpace} space
     * @param {string} antipodal
     * @param {Float64Array | number[] | null} [fallback]
     * @returns {Array<any>}
     */
    similitudes(space, antipodal, fallback) {
        _assertClass(space, WSpace);
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(antipodal, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = isLikeNone(fallback) ? 0 : passArrayF64ToWasm0(fallback, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.wpolardecomposition_similitudes(this.__wbg_ptr, space.__wbg_ptr, ptr0, len0, ptr1, len1);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return takeFromExternrefTable0(ret[0]);
    }
    /**
     * @returns {Float64Array}
     */
    sines() {
        const ret = wasm.wpolardecomposition_sines(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * Status codes (0 regular, 1 zero, 2 aligned with e, 3 antipodal).
     * @returns {Int8Array}
     */
    status() {
        const ret = wasm.wpolardecomposition_status(this.__wbg_ptr);
        var v1 = getArrayI8FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 1, 1);
        return v1;
    }
}
if (Symbol.dispose) WPolarDecomposition.prototype[Symbol.dispose] = WPolarDecomposition.prototype.free;

/**
 * The two circular components of a complex amplitude, and the ellipse they draw.
 */
export class WPolarization {
    static __wrap(ptr) {
        const obj = Object.create(WPolarization.prototype);
        obj.__wbg_ptr = ptr;
        WPolarizationFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WPolarizationFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wpolarization_free(ptr, 0);
    }
    /**
     * Without `p` and `q` the plane is span{Re z, Im z}.
     * @param {Float64Array | number[]} re
     * @param {Float64Array | number[]} im
     * @param {Float64Array | number[] | null} [p]
     * @param {Float64Array | number[] | null} [q]
     * @returns {WPolarization}
     */
    static create(re, im, p, q) {
        let ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3;
        try {
            ptr0 = passArrayF64ToWasm0(re, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(im, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = isLikeNone(p) ? 0 : passArrayF64ToWasm0(p, wasm.__wbindgen_malloc);
            len2 = WASM_VECTOR_LEN;
            ptr3 = isLikeNone(q) ? 0 : passArrayF64ToWasm0(q, wasm.__wbindgen_malloc);
            len3 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr3) { wasm.__wbindgen_free(ptr3, len3 * 8, 8); }
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 8, 8); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wpolarization_create(ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WPolarization.__wrap(ret[0]);
    }
    /**
     * @returns {number}
     */
    energy() {
        const ret = wasm.wpolarization_energy(this.__wbg_ptr);
        return ret;
    }
    /**
     * @returns {boolean}
     */
    isLinear() {
        const ret = wasm.wpolarization_isLinear(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {number}
     */
    outOfPlaneResidual() {
        const ret = wasm.wpolarization_outOfPlaneResidual(this.__wbg_ptr);
        return ret;
    }
    /**
     * The phasor of the e₊ (`plus`) or e₋ component.
     * @param {boolean} plus
     * @returns {WComplexArray}
     */
    phasor(plus) {
        const ret = wasm.wpolarization_phasor(this.__wbg_ptr, plus);
        return WComplexArray.__wrap(ret);
    }
    /**
     * Radii of the e₊ and e₋ circles.
     * @returns {Float64Array}
     */
    radii() {
        const ret = wasm.wpolarization_radii(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {number}
     */
    semiMajor() {
        const ret = wasm.wpolarization_semiMajor(this.__wbg_ptr);
        return ret;
    }
    /**
     * @returns {number}
     */
    semiMinor() {
        const ret = wasm.wpolarization_semiMinor(this.__wbg_ptr);
        return ret;
    }
}
if (Symbol.dispose) WPolarization.prototype[Symbol.dispose] = WPolarization.prototype.free;

/**
 * A linear time-periodic operator w = A∗z + e^{j2ω₀t} B∗conj(z) given by gains on the d and q axes.
 */
export class WRotatingFrameOperator {
    static __wrap(ptr) {
        const obj = Object.create(WRotatingFrameOperator.prototype);
        obj.__wbg_ptr = ptr;
        WRotatingFrameOperatorFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WRotatingFrameOperatorFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wrotatingframeoperator_free(ptr, 0);
    }
    /**
     * `z` is T×c complex samples.
     * @param {Float64Array | number[]} re
     * @param {Float64Array | number[]} im
     * @param {number} columns
     * @returns {WComplexArray}
     */
    apply(re, im, columns) {
        const val3 = +columns;
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArrayF64ToWasm0(re, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(im, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wrotatingframeoperator_apply(this.__wbg_ptr, ptr0, len0, ptr1, len1, val3);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WComplexArray.__wrap(ret[0]);
    }
    /**
     * @param {number} period
     * @param {number} base_bin
     * @param {number} d_gain
     * @param {number} q_gain
     * @returns {WRotatingFrameOperator}
     */
    static fromDqGains(period, base_bin, d_gain, q_gain) {
        const ret = wasm.wrotatingframeoperator_fromDqGains(period, base_bin, d_gain, q_gain);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WRotatingFrameOperator.__wrap(ret[0]);
    }
    /**
     * From the multipliers A(ν), B(ν) in the rotating frame.
     * @param {number} base_bin
     * @param {Float64Array | number[]} a_re
     * @param {Float64Array | number[]} a_im
     * @param {Float64Array | number[]} b_re
     * @param {Float64Array | number[]} b_im
     * @returns {WRotatingFrameOperator}
     */
    static fromMultipliers(base_bin, a_re, a_im, b_re, b_im) {
        const val5 = +base_bin;
        let ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3;
        try {
            ptr0 = passArrayF64ToWasm0(a_re, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(a_im, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = passArrayF64ToWasm0(b_re, wasm.__wbindgen_malloc);
            len2 = WASM_VECTOR_LEN;
            ptr3 = passArrayF64ToWasm0(b_im, wasm.__wbindgen_malloc);
            len3 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr3) { wasm.__wbindgen_free(ptr3, len3 * 8, 8); }
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 8, 8); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wrotatingframeoperator_fromMultipliers(val5, ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WRotatingFrameOperator.__wrap(ret[0]);
    }
    /**
     * @param {number} bin
     * @returns {number}
     */
    mirrorBin(bin) {
        const ret = wasm.wrotatingframeoperator_mirrorBin(this.__wbg_ptr, bin);
        return ret >>> 0;
    }
    /**
     * @param {number} bin
     * @returns {number}
     */
    pairRho(bin) {
        const ret = wasm.wrotatingframeoperator_pairRho(this.__wbg_ptr, bin);
        return ret;
    }
    /**
     * @returns {number}
     */
    passivityMargin() {
        const ret = wasm.wrotatingframeoperator_passivityMargin(this.__wbg_ptr);
        return ret;
    }
}
if (Symbol.dispose) WRotatingFrameOperator.prototype[Symbol.dispose] = WRotatingFrameOperator.prototype.free;

export class WSimilitude {
    static __wrap(ptr) {
        const obj = Object.create(WSimilitude.prototype);
        obj.__wbg_ptr = ptr;
        WSimilitudeFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WSimilitudeFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wsimilitude_free(ptr, 0);
    }
    /**
     * @param {WSimilitude} o
     * @returns {WSimilitude}
     */
    compose(o) {
        _assertClass(o, WSimilitude);
        const ret = wasm.wsimilitude_compose(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitude.__wrap(ret[0]);
    }
    /**
     * @returns {number}
     */
    get count() {
        const ret = wasm.wsimilitude_count(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @returns {boolean}
     */
    hasBivectorLogarithm() {
        const ret = wasm.wsimilitude_hasBivectorLogarithm(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {WSimilitude}
     */
    inverse() {
        const ret = wasm.wsimilitude_inverse(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitude.__wrap(ret[0]);
    }
    /**
     * @returns {boolean}
     */
    isInIdentityComponent() {
        const ret = wasm.wsimilitude_isInIdentityComponent(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {boolean}
     */
    isRotation() {
        const ret = wasm.wsimilitude_isRotation(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {Float64Array}
     */
    isometryMatrix() {
        const ret = wasm.wsimilitude_isometryMatrix(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {WBivector}
     */
    logarithmBivector() {
        const ret = wasm.wsimilitude_logarithmBivector(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBivector.__wrap(ret[0]);
    }
    /**
     * @returns {Float64Array}
     */
    logarithmMatrix() {
        const ret = wasm.wsimilitude_logarithmMatrix(this.__wbg_ptr);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {WBivector} b
     * @returns {WBivector}
     */
    mapBivector(b) {
        _assertClass(b, WBivector);
        const ret = wasm.wsimilitude_mapBivector(this.__wbg_ptr, b.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBivector.__wrap(ret[0]);
    }
    /**
     * @param {WSubspace} s
     * @returns {WSubspace}
     */
    mapSubspace(s) {
        _assertClass(s, WSubspace);
        const ret = wasm.wsimilitude_mapSubspace(this.__wbg_ptr, s.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} v
     * @returns {Float64Array}
     */
    mapVector(v) {
        const ptr0 = passArrayF64ToWasm0(v, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wsimilitude_mapVector(this.__wbg_ptr, ptr0, len0);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v2;
    }
    /**
     * Same as `mapVectors` but through the n×n similarity matrix (faster for large batches).
     * @param {Float64Array | number[]} points
     * @returns {Float64Array}
     */
    mapVectorsViaMatrix(points) {
        const ptr0 = passArrayF64ToWasm0(points, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wsimilitude_mapVectorsViaMatrix(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return takeFromExternrefTable0(ret[0]);
    }
    /**
     * Map N points (row-major N×n, e.g. a Three.js position buffer) by successive reflections.
     * @param {Float64Array | number[]} points
     * @returns {Float64Array}
     */
    mapVectors(points) {
        const ptr0 = passArrayF64ToWasm0(points, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wsimilitude_mapVectors(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return takeFromExternrefTable0(ret[0]);
    }
    /**
     * Row-major n×k reflection normals.
     * @returns {Float64Array}
     */
    normals() {
        const ret = wasm.wsimilitude_normals(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {number}
     */
    primaryRotationAngle() {
        const ret = wasm.wsimilitude_primaryRotationAngle(this.__wbg_ptr);
        return ret;
    }
    /**
     * @returns {number}
     */
    get scalingFactor() {
        const ret = wasm.wsimilitude_scalingFactor(this.__wbg_ptr);
        return ret;
    }
    /**
     * @returns {Float64Array}
     */
    similarityMatrix() {
        const ret = wasm.wsimilitude_similarityMatrix(this.__wbg_ptr);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {number}
     */
    get spaceDimensions() {
        const ret = wasm.wsimilitude_spaceDimensions(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @param {number} s
     * @returns {WSimilitude}
     */
    withScalingFactor(s) {
        const ret = wasm.wsimilitude_withScalingFactor(this.__wbg_ptr, s);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitude.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WSimilitude.prototype[Symbol.dispose] = WSimilitude.prototype.free;

export class WSpace {
    static __wrap(ptr) {
        const obj = Object.create(WSpace.prototype);
        obj.__wbg_ptr = ptr;
        WSpaceFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WSpaceFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wspace_free(ptr, 0);
    }
    /**
     * @param {Uint32Array | number[]} indices
     * @param {number} weight
     * @returns {WSubspace}
     */
    basisSubspace(indices, weight) {
        const val2 = +weight;
        const ptr0 = passArray32ToWasm0(indices, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wspace_basisSubspace(this.__wbg_ptr, ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {WSubspace} blade
     * @returns {WBivector}
     */
    bivectorFromBlade(blade) {
        _assertClass(blade, WSubspace);
        const ret = wasm.wspace_bivectorFromBlade(this.__wbg_ptr, blade.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBivector.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} l
     * @returns {WBivector}
     */
    bivectorFromIsometryGenerator(l) {
        const ptr0 = passArrayF64ToWasm0(l, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wspace_bivectorFromIsometryGenerator(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBivector.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} r
     * @returns {WBivector}
     */
    bivectorFromRotorMatrix(r) {
        const ptr0 = passArrayF64ToWasm0(r, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wspace_bivectorFromRotorMatrix(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBivector.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} c
     * @returns {WBivector}
     */
    bivector(c) {
        const ptr0 = passArrayF64ToWasm0(c, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wspace_bivector(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBivector.__wrap(ret[0]);
    }
    /**
     * @param {number} p
     * @param {number} q
     * @param {number} r
     * @returns {WSpace}
     */
    static canonicalFromSignature(p, q, r) {
        const ret = wasm.wspace_canonicalFromSignature(p, q, r);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpace.__wrap(ret[0]);
    }
    /**
     * @param {number} n
     * @returns {WSpace}
     */
    static canonicalMinkowski(n) {
        const ret = wasm.wspace_canonicalMinkowski(n);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpace.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} eta
     * @returns {WSpace}
     */
    static canonical(eta) {
        const ptr0 = passArrayF64ToWasm0(eta, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wspace_canonical(ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpace.__wrap(ret[0]);
    }
    /**
     * @returns {number}
     */
    get dimensions() {
        const ret = wasm.wspace_dimensions(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @param {number} n
     * @returns {WSpace}
     */
    static euclidean(n) {
        const ret = wasm.wspace_euclidean(n);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpace.__wrap(ret[0]);
    }
    /**
     * @returns {string}
     */
    get family() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.wspace_family(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * Generalized eigenspaces of a linear map: returns `[re, im, subspace, re, im, subspace, ...]`.
     * @param {Float64Array | number[]} a
     * @returns {Array<any>}
     */
    generalizedEigenspaces(a) {
        const ptr0 = passArrayF64ToWasm0(a, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wspace_generalizedEigenspaces(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return takeFromExternrefTable0(ret[0]);
    }
    /**
     * @param {number} n
     * @returns {WSpace}
     */
    static grassmann(n) {
        const ret = wasm.wspace_grassmann(n);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpace.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} normal
     * @param {number} weight
     * @returns {WSubspace}
     */
    hyperplaneFromNormal(normal, weight) {
        const val2 = +weight;
        const ptr0 = passArrayF64ToWasm0(normal, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wspace_hyperplaneFromNormal(this.__wbg_ptr, ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {number} scale
     * @returns {WSimilitude}
     */
    identitySimilitude(scale) {
        const ret = wasm.wspace_identitySimilitude(this.__wbg_ptr, scale);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitude.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} u
     * @param {Float64Array | number[]} v
     * @returns {number}
     */
    innerProduct(u, v) {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArrayF64ToWasm0(u, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(v, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wspace_innerProduct(this.__wbg_ptr, ptr0, len0, ptr1, len1);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * @returns {boolean}
     */
    isDegenerate() {
        const ret = wasm.wspace_isDegenerate(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {boolean}
     */
    isEuclidean() {
        const ret = wasm.wspace_isEuclidean(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @param {Float64Array | number[]} a
     * @returns {boolean}
     */
    isIsometry(a) {
        const ptr0 = passArrayF64ToWasm0(a, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wspace_isIsometry(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0] !== 0;
    }
    /**
     * @returns {Float64Array}
     */
    metricMatrix() {
        const ret = wasm.wspace_metricMatrix(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {Float64Array | number[]} v
     * @returns {number}
     */
    normSquared(v) {
        const ptr0 = passArrayF64ToWasm0(v, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wspace_normSquared(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * @param {Float64Array | number[]} a
     * @param {Float64Array | number[]} b
     * @param {number} k
     * @returns {Float64Array}
     */
    optimalFrameRotation(a, b, k) {
        const val3 = +k;
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArrayF64ToWasm0(a, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(b, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wspace_optimalFrameRotation(this.__wbg_ptr, ptr0, len0, ptr1, len1, val3);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v4 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v4;
    }
    /**
     * @param {number} w
     * @returns {WSubspace}
     */
    pseudoscalar(w) {
        const ret = wasm.wspace_pseudoscalar(this.__wbg_ptr, w);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {bigint} seed
     * @param {number} lo
     * @param {number} hi
     * @returns {WBivector}
     */
    randomBivector(seed, lo, hi) {
        const ret = wasm.wspace_randomBivector(this.__wbg_ptr, seed, lo, hi);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBivector.__wrap(ret[0]);
    }
    /**
     * @param {number} reflections
     * @param {bigint} seed
     * @returns {WSimilitude}
     */
    randomSimilitude(reflections, seed) {
        const ret = wasm.wspace_randomSimilitude(this.__wbg_ptr, reflections, seed);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitude.__wrap(ret[0]);
    }
    /**
     * @param {number} grade
     * @param {bigint} seed
     * @returns {WSubspace}
     */
    randomSubspace(grade, seed) {
        const ret = wasm.wspace_randomSubspace(this.__wbg_ptr, grade, seed);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * The reciprocal frame of the k columns of an n×k matrix.
     * @param {Float64Array | number[]} frame
     * @param {number} k
     * @returns {Float64Array}
     */
    reciprocalFrame(frame, k) {
        const val2 = +k;
        const ptr0 = passArrayF64ToWasm0(frame, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wspace_reciprocalFrame(this.__wbg_ptr, ptr0, len0, val2);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v3 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v3;
    }
    /**
     * @param {WSubspace} mirror
     * @returns {WSimilitude}
     */
    reflection(mirror) {
        _assertClass(mirror, WSubspace);
        const ret = wasm.wspace_reflection(this.__wbg_ptr, mirror.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitude.__wrap(ret[0]);
    }
    /**
     * @param {WSubspace} plane
     * @param {number} angle
     * @returns {WSimilitude}
     */
    rotation(plane, angle) {
        _assertClass(plane, WSubspace);
        const ret = wasm.wspace_rotation(this.__wbg_ptr, plane.__wbg_ptr, angle);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitude.__wrap(ret[0]);
    }
    /**
     * @param {number} w
     * @returns {WSubspace}
     */
    scalar(w) {
        const ret = wasm.wspace_scalar(this.__wbg_ptr, w);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * `[p, q, r]` (positive, negative, null directions).
     * @returns {Uint32Array}
     */
    signature() {
        const ret = wasm.wspace_signature(this.__wbg_ptr);
        var v1 = getArrayU32FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 4, 4);
        return v1;
    }
    /**
     * `[1 or 0, squared scale]`: whether a matrix is a similarity of the metric.
     * @param {Float64Array | number[]} a
     * @returns {Float64Array}
     */
    similarityRatio(a) {
        const ptr0 = passArrayF64ToWasm0(a, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wspace_similarityRatio(this.__wbg_ptr, ptr0, len0);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v2;
    }
    /**
     * @param {WSubspace} blade
     * @param {number} scale
     * @returns {WSimilitude}
     */
    similitudeFromBlade(blade, scale) {
        _assertClass(blade, WSubspace);
        const ret = wasm.wspace_similitudeFromBlade(this.__wbg_ptr, blade.__wbg_ptr, scale);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitude.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} a
     * @param {number} scale
     * @returns {WSimilitude}
     */
    similitudeFromIsometryMatrix(a, scale) {
        const val2 = +scale;
        const ptr0 = passArrayF64ToWasm0(a, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wspace_similitudeFromIsometryMatrix(this.__wbg_ptr, ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitude.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} a
     * @returns {WSimilitude}
     */
    similitudeFromSimilarityMatrix(a) {
        const ptr0 = passArrayF64ToWasm0(a, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wspace_similitudeFromSimilarityMatrix(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitude.__wrap(ret[0]);
    }
    /**
     * Row-major n×k normals.
     * @param {Float64Array | number[]} normals
     * @param {number} k
     * @param {number} scale
     * @returns {WSimilitude}
     */
    similitude(normals, k, scale) {
        const val2 = +k;
        const val3 = +scale;
        const ptr0 = passArrayF64ToWasm0(normals, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wspace_similitude(this.__wbg_ptr, ptr0, len0, val2, val3);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitude.__wrap(ret[0]);
    }
    /**
     * Blade from `[indices..., coefficient]` groups: `terms` is flat `[k, i_1..i_k, c, ...]`.
     * @param {Float64Array | number[]} terms
     * @returns {WSubspace}
     */
    subspaceFromBladeTerms(terms) {
        const ptr0 = passArrayF64ToWasm0(terms, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wspace_subspaceFromBladeTerms(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * Row-major n×k basis.
     * @param {Float64Array | number[]} basis
     * @param {number} k
     * @param {number} weight
     * @param {boolean} assume_orthonormal
     * @returns {WSubspace}
     */
    subspace(basis, k, weight, assume_orthonormal) {
        const val2 = +k;
        const val3 = +weight;
        const val4 = +assume_orthonormal;
        const ptr0 = passArrayF64ToWasm0(basis, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wspace_subspace(this.__wbg_ptr, ptr0, len0, val2, val3, val4);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} metric
     * @param {number} n
     * @returns {WSpace}
     */
    static sylvesterFromMetric(metric, n) {
        const val2 = +n;
        const ptr0 = passArrayF64ToWasm0(metric, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wspace_sylvesterFromMetric(ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpace.__wrap(ret[0]);
    }
    /**
     * @param {number} p
     * @param {number} q
     * @param {number} r
     * @returns {WSpace}
     */
    static sylvesterFromSignature(p, q, r) {
        const ret = wasm.wspace_sylvesterFromSignature(p, q, r);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpace.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} v
     * @param {number} weight
     * @returns {WSubspace}
     */
    vector(v, weight) {
        const val2 = +weight;
        const ptr0 = passArrayF64ToWasm0(v, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wspace_vector(this.__wbg_ptr, ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {number} p
     * @param {number} q
     * @param {number} r
     * @returns {WSpace}
     */
    static wittFromSignature(p, q, r) {
        const ret = wasm.wspace_wittFromSignature(p, q, r);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpace.__wrap(ret[0]);
    }
    /**
     * @param {number} p
     * @param {number} q
     * @returns {WSpace}
     */
    static witt(p, q) {
        const ret = wasm.wspace_witt(p, q);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpace.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WSpace.prototype[Symbol.dispose] = WSpace.prototype.free;

export class WSubspace {
    static __wrap(ptr) {
        const obj = Object.create(WSubspace.prototype);
        obj.__wbg_ptr = ptr;
        WSubspaceFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WSubspaceFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wsubspace_free(ptr, 0);
    }
    /**
     * @param {WSubspace} other
     * @returns {WSubspace}
     */
    add(other) {
        _assertClass(other, WSubspace);
        const ret = wasm.wsubspace_add(this.__wbg_ptr, other.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * Row-major n×k orthonormal basis.
     * @returns {Float64Array}
     */
    basisMatrix() {
        const ret = wasm.wsubspace_basisMatrix(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {Float64Array}
     */
    bivectorMatrix() {
        const ret = wasm.wsubspace_bivectorMatrix(this.__wbg_ptr);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * Flat `[k, i_1..i_k, coefficient, ...]` blade coordinates.
     * @returns {Float64Array}
     */
    bladeTerms() {
        const ret = wasm.wsubspace_bladeTerms(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {WSubspace}
     */
    cliffordConjugate() {
        const ret = wasm.wsubspace_cliffordConjugate(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {number} scale
     * @returns {WSubspace}
     */
    complement(scale) {
        const ret = wasm.wsubspace_complement(this.__wbg_ptr, scale);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} v
     * @returns {boolean}
     */
    containsVector(v) {
        const ptr0 = passArrayF64ToWasm0(v, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wsubspace_containsVector(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0] !== 0;
    }
    /**
     * `[a_part..., b_part...]` decomposition of v along this ⊕ other.
     * @param {Float64Array | number[]} v
     * @param {WSubspace} other
     * @returns {Float64Array}
     */
    decompose(v, other) {
        _assertClass(other, WSubspace);
        const ptr0 = passArrayF64ToWasm0(v, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wsubspace_decompose(this.__wbg_ptr, ptr0, len0, other.__wbg_ptr);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v2;
    }
    /**
     * @param {number} scale
     * @returns {WSubspace}
     */
    dual(scale) {
        const ret = wasm.wsubspace_dual(this.__wbg_ptr, scale);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} v
     * @returns {WSubspace}
     */
    factorOutVector(v) {
        const ptr0 = passArrayF64ToWasm0(v, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wsubspace_factorOutVector(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {WSubspace} other
     * @returns {WSubspace}
     */
    factorOut(other) {
        _assertClass(other, WSubspace);
        const ret = wasm.wsubspace_factorOut(this.__wbg_ptr, other.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {WSubspace} other
     * @returns {WSubspace}
     */
    fdp(other) {
        _assertClass(other, WSubspace);
        const ret = wasm.wsubspace_fdp(this.__wbg_ptr, other.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {WSubspace} other
     * @returns {number}
     */
    gapDistance(other) {
        _assertClass(other, WSubspace);
        const ret = wasm.wsubspace_gapDistance(this.__wbg_ptr, other.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * @param {WSubspace} other
     * @returns {number}
     */
    geodesicDistance(other) {
        _assertClass(other, WSubspace);
        const ret = wasm.wsubspace_geodesicDistance(this.__wbg_ptr, other.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * @returns {WSubspace}
     */
    gradeInvolution() {
        const ret = wasm.wsubspace_gradeInvolution(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @returns {number}
     */
    get grade() {
        const ret = wasm.wsubspace_grade(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @param {number} scale
     * @returns {WSubspace}
     */
    hodgeDual(scale) {
        const ret = wasm.wsubspace_hodgeDual(this.__wbg_ptr, scale);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {WSubspace} other
     * @returns {number}
     */
    innerProduct(other) {
        _assertClass(other, WSubspace);
        const ret = wasm.wsubspace_innerProduct(this.__wbg_ptr, other.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * @returns {WSubspace}
     */
    inverse() {
        const ret = wasm.wsubspace_inverse(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @returns {boolean}
     */
    isNull() {
        const ret = wasm.wsubspace_isNull(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @param {WSubspace} other
     * @returns {boolean}
     */
    isSameSubspace(other) {
        _assertClass(other, WSubspace);
        const ret = wasm.wsubspace_isSameSubspace(this.__wbg_ptr, other.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @param {WSubspace} other
     * @returns {WSubspace}
     */
    join(other) {
        _assertClass(other, WSubspace);
        const ret = wasm.wsubspace_join(this.__wbg_ptr, other.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {WSubspace} other
     * @returns {WSubspace}
     */
    lcp(other) {
        _assertClass(other, WSubspace);
        const ret = wasm.wsubspace_lcp(this.__wbg_ptr, other.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @returns {number}
     */
    magnitudeSquared() {
        const ret = wasm.wsubspace_magnitudeSquared(this.__wbg_ptr);
        return ret;
    }
    /**
     * @returns {number}
     */
    magnitude() {
        const ret = wasm.wsubspace_magnitude(this.__wbg_ptr);
        return ret;
    }
    /**
     * @param {Float64Array | number[]} m
     * @returns {WSubspace}
     */
    mapUsing(m) {
        const ptr0 = passArrayF64ToWasm0(m, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wsubspace_mapUsing(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {WSubspace} other
     * @returns {WSubspace}
     */
    meet(other) {
        _assertClass(other, WSubspace);
        const ret = wasm.wsubspace_meet(this.__wbg_ptr, other.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @returns {WSubspace}
     */
    negative() {
        const ret = wasm.wsubspace_negative(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @returns {WSubspace}
     */
    normalized() {
        const ret = wasm.wsubspace_normalized(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {WSubspace} other
     * @returns {WSubspace}
     */
    op(other) {
        _assertClass(other, WSubspace);
        const ret = wasm.wsubspace_op(this.__wbg_ptr, other.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {WSubspace} other
     * @returns {Float64Array}
     */
    principalAngles(other) {
        _assertClass(other, WSubspace);
        const ret = wasm.wsubspace_principalAngles(this.__wbg_ptr, other.__wbg_ptr);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {WSubspace} other
     * @returns {WSubspace}
     */
    projectSubspace(other) {
        _assertClass(other, WSubspace);
        const ret = wasm.wsubspace_projectSubspace(this.__wbg_ptr, other.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} v
     * @returns {Float64Array}
     */
    projectVector(v) {
        const ptr0 = passArrayF64ToWasm0(v, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wsubspace_projectVector(this.__wbg_ptr, ptr0, len0);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v2;
    }
    /**
     * Project N points (row-major N×n) onto the blade in one call.
     * @param {Float64Array | number[]} points
     * @returns {Float64Array}
     */
    projectVectors(points) {
        const ptr0 = passArrayF64ToWasm0(points, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wsubspace_projectVectors(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return takeFromExternrefTable0(ret[0]);
    }
    /**
     * @returns {Float64Array}
     */
    projectionMatrix() {
        const ret = wasm.wsubspace_projectionMatrix(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {WSubspace} other
     * @returns {WSubspace}
     */
    rcp(other) {
        _assertClass(other, WSubspace);
        const ret = wasm.wsubspace_rcp(this.__wbg_ptr, other.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {WSubspace} other
     * @returns {WSubspace}
     */
    reflectSubspace(other) {
        _assertClass(other, WSubspace);
        const ret = wasm.wsubspace_reflectSubspace(this.__wbg_ptr, other.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} v
     * @returns {Float64Array}
     */
    reflectVector(v) {
        const ptr0 = passArrayF64ToWasm0(v, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wsubspace_reflectVector(this.__wbg_ptr, ptr0, len0);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v2;
    }
    /**
     * @returns {Float64Array}
     */
    reflectionMatrix() {
        const ret = wasm.wsubspace_reflectionMatrix(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {WSubspace} other
     * @returns {WSubspace}
     */
    rejectSubspace(other) {
        _assertClass(other, WSubspace);
        const ret = wasm.wsubspace_rejectSubspace(this.__wbg_ptr, other.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} v
     * @returns {Float64Array}
     */
    rejectVector(v) {
        const ptr0 = passArrayF64ToWasm0(v, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wsubspace_rejectVector(this.__wbg_ptr, ptr0, len0);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v2;
    }
    /**
     * @returns {WSubspace}
     */
    reverse() {
        const ret = wasm.wsubspace_reverse(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {WSubspace} target
     * @param {number} t
     * @returns {WSubspace}
     */
    slerp(target, t) {
        _assertClass(target, WSubspace);
        const ret = wasm.wsubspace_slerp(this.__wbg_ptr, target.__wbg_ptr, t);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @returns {number}
     */
    get spaceDimensions() {
        const ret = wasm.wsubspace_spaceDimensions(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @returns {number}
     */
    squared() {
        const ret = wasm.wsubspace_squared(this.__wbg_ptr);
        return ret;
    }
    /**
     * @param {WSubspace} other
     * @returns {WSubspace}
     */
    subtract(other) {
        _assertClass(other, WSubspace);
        const ret = wasm.wsubspace_subtract(this.__wbg_ptr, other.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {number} x
     * @returns {WSubspace}
     */
    times(x) {
        const ret = wasm.wsubspace_times(this.__wbg_ptr, x);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @returns {string}
     */
    toGaLatex() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.wsubspace_toGaLatex(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * @returns {string}
     */
    toGaText() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.wsubspace_toGaText(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * @param {number} scale
     * @returns {WSubspace}
     */
    undual(scale) {
        const ret = wasm.wsubspace_undual(this.__wbg_ptr, scale);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} v
     * @returns {WSubspace}
     */
    vectorLeftContraction(v) {
        const ptr0 = passArrayF64ToWasm0(v, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wsubspace_vectorLeftContraction(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @returns {number}
     */
    get weight() {
        const ret = wasm.wsubspace_weight(this.__wbg_ptr);
        return ret;
    }
    /**
     * @param {number} w
     * @returns {WSubspace}
     */
    withWeight(w) {
        const ret = wasm.wsubspace_withWeight(this.__wbg_ptr, w);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WSubspace.prototype[Symbol.dispose] = WSubspace.prototype.free;

/**
 * A compact group of real matrices, given by its generators and its exact Haar average.
 */
export class WSymmetryGroup {
    static __wrap(ptr) {
        const obj = Object.create(WSymmetryGroup.prototype);
        obj.__wbg_ptr = ptr;
        WSymmetryGroupFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WSymmetryGroupFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wsymmetrygroup_free(ptr, 0);
    }
    /**
     * The group average of a d×d operator: its orthogonal projection on the commuting operators.
     * @param {Float64Array | number[]} a
     * @returns {Float64Array}
     */
    average(a) {
        const ptr0 = passArrayF64ToWasm0(a, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wsymmetrygroup_average(this.__wbg_ptr, ptr0, len0);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v2;
    }
    /**
     * `[margin, residual, frobenius residual, lower bound]` of the passivity certificate.
     * @param {Float64Array | number[]} a
     * @returns {Float64Array}
     */
    certifyPassivity(a) {
        const ptr0 = passArrayF64ToWasm0(a, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wsymmetrygroup_certifyPassivity(this.__wbg_ptr, ptr0, len0);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v2;
    }
    /**
     * An orthonormal basis of the commuting operators, packed count×d×d.
     * @returns {Float64Array}
     */
    commutantBasis() {
        const ret = wasm.wsymmetrygroup_commutantBasis(this.__wbg_ptr);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {number}
     */
    commutantDimension() {
        const ret = wasm.wsymmetrygroup_commutantDimension(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0] >>> 0;
    }
    /**
     * @returns {number}
     */
    dimension() {
        const ret = wasm.wsymmetrygroup_dimension(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * The finite group generated by `count` packed d×d orthogonal matrices.
     * @param {string} name
     * @param {Float64Array | number[]} generators
     * @param {number} d
     * @returns {WSymmetryGroup}
     */
    static finite(name, generators, d) {
        const val3 = +d;
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(name, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(generators, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.wsymmetrygroup_finite(ptr0, len0, ptr1, len1, val3);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSymmetryGroup.__wrap(ret[0]);
    }
    /**
     * `real`, `complex` or `quaternionic` for an irreducible representation.
     * @returns {string}
     */
    irreducibleType() {
        let deferred2_0;
        let deferred2_1;
        try {
            const ret = wasm.wsymmetrygroup_irreducibleType(this.__wbg_ptr);
            var ptr1 = ret[0];
            var len1 = ret[1];
            if (ret[3]) {
                ptr1 = 0; len1 = 0;
                throw takeFromExternrefTable0(ret[2]);
            }
            deferred2_0 = ptr1;
            deferred2_1 = len1;
            return getStringFromWasm0(ptr1, len1);
        } finally {
            wasm.__wbindgen_free(deferred2_0, deferred2_1, 1);
        }
    }
    /**
     * @returns {string}
     */
    name() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.wsymmetrygroup_name(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * A named group; `n` is the number of phases, channels, planes or modes.
     * @param {string} kind
     * @param {number} n
     * @returns {WSymmetryGroup}
     */
    static named(kind, n) {
        const val2 = +n;
        const ptr0 = passStringToWasm0(kind, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wsymmetrygroup_named(ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSymmetryGroup.__wrap(ret[0]);
    }
    /**
     * Signals of `period` samples with a channel symmetry, invariant also under time shifts when `shifts` is true.
     * @param {number} period
     * @param {boolean} shifts
     * @returns {WSymmetryGroup}
     */
    onSignals(period, shifts) {
        const ret = wasm.wsymmetrygroup_onSignals(this.__wbg_ptr, period, shifts);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSymmetryGroup.__wrap(ret[0]);
    }
    /**
     * ‖A − average(A)‖ / ‖A‖.
     * @param {Float64Array | number[]} a
     * @returns {number}
     */
    rho(a) {
        const ptr0 = passArrayF64ToWasm0(a, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wsymmetrygroup_rho(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
}
if (Symbol.dispose) WSymmetryGroup.prototype[Symbol.dispose] = WSymmetryGroup.prototype.free;

/**
 * An ordered list of independent vectors (the columns of an n×k matrix).
 */
export class WVectorFrame {
    static __wrap(ptr) {
        const obj = Object.create(WVectorFrame.prototype);
        obj.__wbg_ptr = ptr;
        WVectorFrameFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WVectorFrameFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wvectorframe_free(ptr, 0);
    }
    /**
     * @returns {WMultivector}
     */
    blade() {
        const ret = wasm.wvectorframe_blade(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @returns {number}
     */
    count() {
        const ret = wasm.wvectorframe_count(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * The curvatures κ_i of a curve whose derivatives are the vectors of this frame.
     * @returns {Float64Array}
     */
    curvatures() {
        const ret = wasm.wvectorframe_curvatures(this.__wbg_ptr);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {WMultivector}
     */
    darbouxBivector() {
        const ret = wasm.wvectorframe_darbouxBivector(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @param {WAlgebra} algebra
     * @param {Float64Array | number[]} matrix
     * @param {number} n
     * @param {number} k
     * @returns {WVectorFrame}
     */
    static fromMatrix(algebra, matrix, n, k) {
        _assertClass(algebra, WAlgebra);
        const val2 = +n;
        const val3 = +k;
        const ptr0 = passArrayF64ToWasm0(matrix, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wvectorframe_fromMatrix(algebra.__wbg_ptr, ptr0, len0, val2, val3);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WVectorFrame.__wrap(ret[0]);
    }
    /**
     * @returns {Float64Array}
     */
    gramMatrix() {
        const ret = wasm.wvectorframe_gramMatrix(this.__wbg_ptr);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * The unit directions of the Gram–Schmidt process.
     * @returns {WVectorFrame}
     */
    gramSchmidt() {
        const ret = wasm.wvectorframe_gramSchmidt(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WVectorFrame.__wrap(ret[0]);
    }
    /**
     * @returns {WVectorFrame}
     */
    reciprocal() {
        const ret = wasm.wvectorframe_reciprocal(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WVectorFrame.__wrap(ret[0]);
    }
    /**
     * @param {number} n
     * @returns {Float64Array}
     */
    toMatrix(n) {
        const ret = wasm.wvectorframe_toMatrix(this.__wbg_ptr, n);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
}
if (Symbol.dispose) WVectorFrame.prototype[Symbol.dispose] = WVectorFrame.prototype.free;

/**
 * A product of non-null vectors and the linear map x ↦ V̂ x V⁻¹ (grade involution on odd versors).
 */
export class WVersor {
    static __wrap(ptr) {
        const obj = Object.create(WVersor.prototype);
        obj.__wbg_ptr = ptr;
        WVersorFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WVersorFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wversor_free(ptr, 0);
    }
    /**
     * @param {WMultivector} x
     * @returns {WMultivector}
     */
    apply(x) {
        _assertClass(x, WMultivector);
        const ret = wasm.wversor_apply(this.__wbg_ptr, x.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @param {WMultivector} source
     * @param {WMultivector} target
     * @returns {WVersor}
     */
    static betweenVectors(source, target) {
        _assertClass(source, WMultivector);
        _assertClass(target, WMultivector);
        const ret = wasm.wversor_betweenVectors(source.__wbg_ptr, target.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WVersor.__wrap(ret[0]);
    }
    /**
     * @param {WMultivector} multivector
     * @returns {WVersor}
     */
    static create(multivector) {
        _assertClass(multivector, WMultivector);
        const ret = wasm.wversor_create(multivector.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WVersor.__wrap(ret[0]);
    }
    /**
     * @param {number} angle
     * @param {WMultivector} plane
     * @returns {WVersor}
     */
    static fromAngle(angle, plane) {
        _assertClass(plane, WMultivector);
        const ret = wasm.wversor_fromAngle(angle, plane.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WVersor.__wrap(ret[0]);
    }
    /**
     * @param {WMultivector} bivector
     * @returns {WVersor}
     */
    static fromBivector(bivector) {
        _assertClass(bivector, WMultivector);
        const ret = wasm.wversor_fromBivector(bivector.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WVersor.__wrap(ret[0]);
    }
    /**
     * An orthogonal matrix of the metric, as a versor.
     * @param {WAlgebra} algebra
     * @param {Float64Array | number[]} matrix
     * @param {number} n
     * @returns {WVersor}
     */
    static fromMatrix(algebra, matrix, n) {
        _assertClass(algebra, WAlgebra);
        const val2 = +n;
        const ptr0 = passArrayF64ToWasm0(matrix, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wversor_fromMatrix(algebra.__wbg_ptr, ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WVersor.__wrap(ret[0]);
    }
    /**
     * @returns {WVersor}
     */
    inverse() {
        const ret = wasm.wversor_inverse(this.__wbg_ptr);
        return WVersor.__wrap(ret);
    }
    /**
     * @returns {string}
     */
    kind() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.wversor_kind(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * @param {Float64Array | number[]} v
     * @returns {Float64Array}
     */
    mapVector(v) {
        const ptr0 = passArrayF64ToWasm0(v, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wversor_mapVector(this.__wbg_ptr, ptr0, len0);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v2;
    }
    /**
     * @returns {WMultivector}
     */
    multivector() {
        const ret = wasm.wversor_multivector(this.__wbg_ptr);
        return WMultivector.__wrap(ret);
    }
    /**
     * @returns {number}
     */
    rotationAngle() {
        const ret = wasm.wversor_rotationAngle(this.__wbg_ptr);
        return ret;
    }
    /**
     * @returns {WMultivector}
     */
    rotationPlane() {
        const ret = wasm.wversor_rotationPlane(this.__wbg_ptr);
        return WMultivector.__wrap(ret);
    }
    /**
     * @param {WMultivector} multivector
     * @returns {WVersor}
     */
    static rotor(multivector) {
        _assertClass(multivector, WMultivector);
        const ret = wasm.wversor_rotor(multivector.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WVersor.__wrap(ret[0]);
    }
    /**
     * @param {number | null} [n]
     * @returns {Float64Array}
     */
    toMatrix(n) {
        const ret = wasm.wversor_toMatrix(this.__wbg_ptr, isLikeNone(n) ? Number.MAX_SAFE_INTEGER : (n) >>> 0);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
}
if (Symbol.dispose) WVersor.prototype[Symbol.dispose] = WVersor.prototype.free;

/**
 * Output of `signalsVvConvolve`.
 */
export class WVvConvolution {
    static __wrap(ptr) {
        const obj = Object.create(WVvConvolution.prototype);
        obj.__wbg_ptr = ptr;
        WVvConvolutionFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WVvConvolutionFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wvvconvolution_free(ptr, 0);
    }
    /**
     * @returns {number}
     */
    get antipodalCount() {
        const ret = wasm.wvvconvolution_antipodalCount(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @returns {string}
     */
    get method() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.wvvconvolution_method(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * @returns {Float64Array}
     */
    y() {
        const ret = wasm.wvvconvolution_y(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {number}
     */
    get zeroCount() {
        const ret = wasm.wvvconvolution_zeroCount(this.__wbg_ptr);
        return ret >>> 0;
    }
}
if (Symbol.dispose) WVvConvolution.prototype[Symbol.dispose] = WVvConvolution.prototype.free;

/**
 * Witt (null) basis ↔ metric (orthonormal) basis converter for signature (p, q).
 */
export class WWittConverter {
    static __wrap(ptr) {
        const obj = Object.create(WWittConverter.prototype);
        obj.__wbg_ptr = ptr;
        WWittConverterFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WWittConverterFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wwittconverter_free(ptr, 0);
    }
    /**
     * @param {number} p
     * @param {number} q
     * @returns {WWittConverter}
     */
    static create(p, q) {
        const ret = wasm.wwittconverter_create(p, q);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WWittConverter.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} v
     * @returns {Float64Array}
     */
    metricToWittVector(v) {
        const ptr0 = passArrayF64ToWasm0(v, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wwittconverter_metricToWittVector(this.__wbg_ptr, ptr0, len0);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v2;
    }
    /**
     * @param {Float64Array | number[]} m
     * @param {number} n
     * @returns {Float64Array}
     */
    wittToMetricMatrix(m, n) {
        const val2 = +n;
        const ptr0 = passArrayF64ToWasm0(m, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wwittconverter_wittToMetricMatrix(this.__wbg_ptr, ptr0, len0, val2);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v3 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v3;
    }
    /**
     * @param {Float64Array | number[]} v
     * @returns {Float64Array}
     */
    wittToMetricVector(v) {
        const ptr0 = passArrayF64ToWasm0(v, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wwittconverter_wittToMetricVector(this.__wbg_ptr, ptr0, len0);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v2;
    }
}
if (Symbol.dispose) WWittConverter.prototype[Symbol.dispose] = WWittConverter.prototype.free;

/**
 * The multivectors of a list, one handle each (used for `darbouxBlades`).
 * @param {WVectorFrame} frame
 * @returns {Array<any>}
 */
export function algebraDarbouxBlades(frame) {
    _assertClass(frame, WVectorFrame);
    const ret = wasm.algebraDarbouxBlades(frame.__wbg_ptr);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return takeFromExternrefTable0(ret[0]);
}

/**
 * The orthogonal projection of `x` on a blade.
 * @param {WMultivector} blade
 * @param {WMultivector} x
 * @returns {WMultivector}
 */
export function algebraProject(blade, x) {
    _assertClass(blade, WMultivector);
    _assertClass(x, WMultivector);
    const ret = wasm.algebraProject(blade.__wbg_ptr, x.__wbg_ptr);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return WMultivector.__wrap(ret[0]);
}

/**
 * The reflection of `x` in the hyperplane normal to a vector.
 * @param {WMultivector} normal
 * @param {WMultivector} x
 * @returns {WMultivector}
 */
export function algebraReflect(normal, x) {
    _assertClass(normal, WMultivector);
    _assertClass(x, WMultivector);
    const ret = wasm.algebraReflect(normal.__wbg_ptr, x.__wbg_ptr);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return WMultivector.__wrap(ret[0]);
}

/**
 * Replay a Python-generated fixture document (JSON text); returns a JSON summary.
 * @param {string} doc_json
 * @param {number} rtol
 * @returns {string}
 */
export function checkEquivalence(doc_json, rtol) {
    let deferred3_0;
    let deferred3_1;
    try {
        const val2 = +rtol;
        const ptr0 = passStringToWasm0(doc_json, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.checkEquivalence(ptr0, len0, val2);
        deferred3_0 = ret[0];
        deferred3_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred3_0, deferred3_1, 1);
    }
}

/**
 * Weighted blend of K packed motions (K×8).
 * @param {Float64Array | number[]} motions
 * @param {Float64Array | number[]} weights
 * @returns {Float64Array}
 */
export function dualQuaternionBlend(motions, weights) {
    let ptr0, len0, ptr1, len1;
    try {
        ptr0 = passArrayF64ToWasm0(motions, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArrayF64ToWasm0(weights, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.dualQuaternionBlend(ptr0, len0, ptr1, len1);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v3 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v3;
}

/**
 * @param {string} kind
 * @param {Float64Array | number[]} a
 * @param {Float64Array | number[]} b
 * @returns {number}
 */
export function dualQuaternionDistance(kind, a, b) {
    let ptr0, len0, ptr1, len1, ptr2, len2;
    try {
        ptr0 = passStringToWasm0(kind, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArrayF64ToWasm0(a, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
        ptr2 = passArrayF64ToWasm0(b, wasm.__wbindgen_malloc);
        len2 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 8, 8); }
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
        throw e;
    }
    const ret = wasm.dualQuaternionDistance(ptr0, len0, ptr1, len1, ptr2, len2);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return ret[0];
}

/**
 * @param {Float64Array | number[]} a
 * @returns {Float64Array}
 */
export function dualQuaternionExp(a) {
    const ptr0 = passArrayF64ToWasm0(a, wasm.__wbindgen_malloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.dualQuaternionExp(ptr0, len0);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v2;
}

/**
 * @param {Float64Array | number[]} m
 * @returns {Float64Array}
 */
export function dualQuaternionFromMatrix(m) {
    const ptr0 = passArrayF64ToWasm0(m, wasm.__wbindgen_malloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.dualQuaternionFromMatrix(ptr0, len0);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v2;
}

/**
 * @param {Float64Array | number[]} a
 * @returns {Float64Array}
 */
export function dualQuaternionInverse(a) {
    const ptr0 = passArrayF64ToWasm0(a, wasm.__wbindgen_malloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.dualQuaternionInverse(ptr0, len0);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v2;
}

/**
 * @param {Float64Array | number[]} line
 * @param {Float64Array | number[]} point
 * @returns {Float64Array}
 */
export function dualQuaternionJoinLinePoint(line, point) {
    let ptr0, len0, ptr1, len1;
    try {
        ptr0 = passArrayF64ToWasm0(line, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArrayF64ToWasm0(point, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.dualQuaternionJoinLinePoint(ptr0, len0, ptr1, len1);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v3 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v3;
}

/**
 * @param {Float64Array | number[]} p
 * @param {Float64Array | number[]} q
 * @returns {Float64Array}
 */
export function dualQuaternionLineThrough(p, q) {
    let ptr0, len0, ptr1, len1;
    try {
        ptr0 = passArrayF64ToWasm0(p, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArrayF64ToWasm0(q, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.dualQuaternionLineThrough(ptr0, len0, ptr1, len1);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v3 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v3;
}

/**
 * @param {Float64Array | number[]} a
 * @returns {Float64Array}
 */
export function dualQuaternionLog(a) {
    const ptr0 = passArrayF64ToWasm0(a, wasm.__wbindgen_malloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.dualQuaternionLog(ptr0, len0);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v2;
}

/**
 * @param {Float64Array | number[]} line
 * @param {Float64Array | number[]} plane
 * @returns {Float64Array}
 */
export function dualQuaternionMeetLinePlane(line, plane) {
    let ptr0, len0, ptr1, len1;
    try {
        ptr0 = passArrayF64ToWasm0(line, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArrayF64ToWasm0(plane, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.dualQuaternionMeetLinePlane(ptr0, len0, ptr1, len1);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v3 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v3;
}

/**
 * @param {Float64Array | number[]} a
 * @param {Float64Array | number[]} b
 * @returns {Float64Array}
 */
export function dualQuaternionMeetPlanes(a, b) {
    let ptr0, len0, ptr1, len1;
    try {
        ptr0 = passArrayF64ToWasm0(a, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArrayF64ToWasm0(b, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.dualQuaternionMeetPlanes(ptr0, len0, ptr1, len1);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v3 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v3;
}

/**
 * Rotate, then translate.
 * @param {Float64Array | number[]} translation
 * @param {Float64Array | number[]} rotation
 * @returns {Float64Array}
 */
export function dualQuaternionMotion(translation, rotation) {
    let ptr0, len0, ptr1, len1;
    try {
        ptr0 = passArrayF64ToWasm0(translation, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArrayF64ToWasm0(rotation, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.dualQuaternionMotion(ptr0, len0, ptr1, len1);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v3 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v3;
}

/**
 * @param {Float64Array | number[]} a
 * @param {Float64Array | number[]} b
 * @returns {Float64Array}
 */
export function dualQuaternionMultiply(a, b) {
    let ptr0, len0, ptr1, len1;
    try {
        ptr0 = passArrayF64ToWasm0(a, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArrayF64ToWasm0(b, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.dualQuaternionMultiply(ptr0, len0, ptr1, len1);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v3 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v3;
}

/**
 * @param {Float64Array | number[]} a
 * @returns {Float64Array}
 */
export function dualQuaternionNormalized(a) {
    const ptr0 = passArrayF64ToWasm0(a, wasm.__wbindgen_malloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.dualQuaternionNormalized(ptr0, len0);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v2;
}

/**
 * @param {Float64Array | number[]} normal
 * @param {number} d
 * @returns {Float64Array}
 */
export function dualQuaternionPlane(normal, d) {
    const val2 = +d;
    const ptr0 = passArrayF64ToWasm0(normal, wasm.__wbindgen_malloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.dualQuaternionPlane(ptr0, len0, val2);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v3 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v3;
}

/**
 * @param {Float64Array | number[]} p
 * @returns {Float64Array}
 */
export function dualQuaternionPoint(p) {
    const ptr0 = passArrayF64ToWasm0(p, wasm.__wbindgen_malloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.dualQuaternionPoint(ptr0, len0);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v2;
}

/**
 * Position of a point.
 * @param {Float64Array | number[]} a
 * @returns {Float64Array}
 */
export function dualQuaternionPosition(a) {
    const ptr0 = passArrayF64ToWasm0(a, wasm.__wbindgen_malloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.dualQuaternionPosition(ptr0, len0);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v2;
}

/**
 * @param {Float64Array | number[]} a
 * @param {number} t
 * @returns {Float64Array}
 */
export function dualQuaternionPower(a, t) {
    const val2 = +t;
    const ptr0 = passArrayF64ToWasm0(a, wasm.__wbindgen_malloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.dualQuaternionPower(ptr0, len0, val2);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v3 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v3;
}

/**
 * @param {Float64Array | number[]} a
 * @returns {Float64Array}
 */
export function dualQuaternionRotation(a) {
    const ptr0 = passArrayF64ToWasm0(a, wasm.__wbindgen_malloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.dualQuaternionRotation(ptr0, len0);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v2;
}

/**
 * @param {Float64Array | number[]} a
 * @param {Float64Array | number[]} b
 * @param {number} t
 * @returns {Float64Array}
 */
export function dualQuaternionSclerp(a, b, t) {
    const val3 = +t;
    let ptr0, len0, ptr1, len1;
    try {
        ptr0 = passArrayF64ToWasm0(a, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArrayF64ToWasm0(b, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.dualQuaternionSclerp(ptr0, len0, ptr1, len1, val3);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v4 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v4;
}

/**
 * @param {Float64Array | number[]} axis
 * @param {number} angle
 * @param {number} pitch
 * @param {Float64Array | number[]} point
 * @returns {Float64Array}
 */
export function dualQuaternionScrew(axis, angle, pitch, point) {
    const val3 = +angle;
    const val4 = +pitch;
    let ptr0, len0, ptr1, len1;
    try {
        ptr0 = passArrayF64ToWasm0(axis, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArrayF64ToWasm0(point, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.dualQuaternionScrew(ptr0, len0, val3, val4, ptr1, len1);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v5 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v5;
}

/**
 * `[axis (3), angle, pitch, point (3), distance]` of a rigid motion.
 * @param {Float64Array | number[]} a
 * @returns {Float64Array}
 */
export function dualQuaternionScrewParameters(a) {
    const ptr0 = passArrayF64ToWasm0(a, wasm.__wbindgen_malloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.dualQuaternionScrewParameters(ptr0, len0);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v2;
}

/**
 * @param {Float64Array | number[]} a
 * @returns {Float64Array}
 */
export function dualQuaternionToMatrix(a) {
    const ptr0 = passArrayF64ToWasm0(a, wasm.__wbindgen_malloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.dualQuaternionToMatrix(ptr0, len0);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v2;
}

/**
 * @param {Float64Array | number[]} a
 * @param {Float64Array | number[]} line
 * @returns {Float64Array}
 */
export function dualQuaternionTransformLine(a, line) {
    let ptr0, len0, ptr1, len1;
    try {
        ptr0 = passArrayF64ToWasm0(a, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArrayF64ToWasm0(line, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.dualQuaternionTransformLine(ptr0, len0, ptr1, len1);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v3 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v3;
}

/**
 * @param {Float64Array | number[]} a
 * @param {Float64Array | number[]} plane
 * @returns {Float64Array}
 */
export function dualQuaternionTransformPlane(a, plane) {
    let ptr0, len0, ptr1, len1;
    try {
        ptr0 = passArrayF64ToWasm0(a, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArrayF64ToWasm0(plane, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.dualQuaternionTransformPlane(ptr0, len0, ptr1, len1);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v3 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v3;
}

/**
 * Move N packed positions.
 * @param {Float64Array | number[]} a
 * @param {Float64Array | number[]} points
 * @returns {Float64Array}
 */
export function dualQuaternionTransformPositions(a, points) {
    let ptr0, len0, ptr1, len1;
    try {
        ptr0 = passArrayF64ToWasm0(a, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArrayF64ToWasm0(points, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.dualQuaternionTransformPositions(ptr0, len0, ptr1, len1);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v3 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v3;
}

/**
 * @param {Float64Array | number[]} a
 * @returns {Float64Array}
 */
export function dualQuaternionTranslation(a) {
    const ptr0 = passArrayF64ToWasm0(a, wasm.__wbindgen_malloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.dualQuaternionTranslation(ptr0, len0);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v2;
}

/**
 * The frame a fraction `t` of the way from `a` to `b` along the shortest rotation (n×k orthonormal columns).
 * @param {Float64Array | number[]} a
 * @param {Float64Array | number[]} b
 * @param {number} n
 * @param {number} k
 * @param {number} t
 * @returns {Float64Array}
 */
export function interpolateOrthonormalFrames(a, b, n, k, t) {
    const val3 = +n;
    const val4 = +k;
    const val5 = +t;
    let ptr0, len0, ptr1, len1;
    try {
        ptr0 = passArrayF64ToWasm0(a, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArrayF64ToWasm0(b, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.interpolateOrthonormalFrames(ptr0, len0, ptr1, len1, val3, val4, val5);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v6 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v6;
}

/**
 * `[angle, x, y, z]` of the rotation axis.
 * @param {Float64Array | number[]} q
 * @returns {Float64Array}
 */
export function quaternionAngleAxis(q) {
    const ptr0 = passArrayF64ToWasm0(q, wasm.__wbindgen_malloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.quaternionAngleAxis(ptr0, len0);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v2;
}

/**
 * @param {Float64Array | number[]} source
 * @param {Float64Array | number[]} target
 * @returns {Float64Array}
 */
export function quaternionBetween(source, target) {
    let ptr0, len0, ptr1, len1;
    try {
        ptr0 = passArrayF64ToWasm0(source, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArrayF64ToWasm0(target, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.quaternionBetween(ptr0, len0, ptr1, len1);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v3 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v3;
}

/**
 * @param {Float64Array | number[]} axis
 * @param {number} angle
 * @returns {Float64Array}
 */
export function quaternionFromAxisAngle(axis, angle) {
    const val2 = +angle;
    const ptr0 = passArrayF64ToWasm0(axis, wasm.__wbindgen_malloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.quaternionFromAxisAngle(ptr0, len0, val2);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v3 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v3;
}

/**
 * @param {Float64Array | number[]} m
 * @returns {Float64Array}
 */
export function quaternionFromMatrix(m) {
    const ptr0 = passArrayF64ToWasm0(m, wasm.__wbindgen_malloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.quaternionFromMatrix(ptr0, len0);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v2;
}

/**
 * @param {number} yaw
 * @param {number} pitch
 * @param {number} roll
 * @returns {Float64Array}
 */
export function quaternionFromYawPitchRoll(yaw, pitch, roll) {
    const ret = wasm.quaternionFromYawPitchRoll(yaw, pitch, roll);
    var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v1;
}

/**
 * @param {Float64Array | number[]} q
 * @returns {Float64Array}
 */
export function quaternionInverse(q) {
    const ptr0 = passArrayF64ToWasm0(q, wasm.__wbindgen_malloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.quaternionInverse(ptr0, len0);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v2;
}

/**
 * @param {Float64Array | number[]} a
 * @param {Float64Array | number[]} b
 * @returns {Float64Array}
 */
export function quaternionMultiply(a, b) {
    let ptr0, len0, ptr1, len1;
    try {
        ptr0 = passArrayF64ToWasm0(a, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArrayF64ToWasm0(b, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.quaternionMultiply(ptr0, len0, ptr1, len1);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v3 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v3;
}

/**
 * @param {Float64Array | number[]} q
 * @returns {Float64Array}
 */
export function quaternionNormalized(q) {
    const ptr0 = passArrayF64ToWasm0(q, wasm.__wbindgen_malloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.quaternionNormalized(ptr0, len0);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v2;
}

/**
 * Rotate N packed 3-vectors.
 * @param {Float64Array | number[]} q
 * @param {Float64Array | number[]} points
 * @returns {Float64Array}
 */
export function quaternionRotate(q, points) {
    let ptr0, len0, ptr1, len1;
    try {
        ptr0 = passArrayF64ToWasm0(q, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArrayF64ToWasm0(points, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.quaternionRotate(ptr0, len0, ptr1, len1);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v3 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v3;
}

/**
 * @param {Float64Array | number[]} a
 * @param {Float64Array | number[]} b
 * @param {number} t
 * @returns {Float64Array}
 */
export function quaternionSlerp(a, b, t) {
    const val3 = +t;
    let ptr0, len0, ptr1, len1;
    try {
        ptr0 = passArrayF64ToWasm0(a, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArrayF64ToWasm0(b, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.quaternionSlerp(ptr0, len0, ptr1, len1, val3);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v4 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v4;
}

/**
 * @param {Float64Array | number[]} q
 * @returns {Float64Array}
 */
export function quaternionToMatrix(q) {
    const ptr0 = passArrayF64ToWasm0(q, wasm.__wbindgen_malloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.quaternionToMatrix(ptr0, len0);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v2;
}

/**
 * @param {number} n
 * @returns {Float64Array}
 */
export function signalsCanonicalPlanes(n) {
    const ret = wasm.signalsCanonicalPlanes(n);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v1;
}

/**
 * @param {WBivector} bivector
 * @returns {WPlanes}
 */
export function signalsInvariantPlanes(bivector) {
    _assertClass(bivector, WBivector);
    const ret = wasm.signalsInvariantPlanes(bivector.__wbg_ptr);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return WPlanes.__wrap(ret[0]);
}

/**
 * One similitude per sample from `k` reflection normals each (`T·k·n`; the last normal is applied first).
 * @param {Float64Array | number[]} normals
 * @param {number} k
 * @param {Float64Array | number[]} scaling
 * @param {Float64Array | number[]} v
 * @param {number} n
 * @returns {Float64Array}
 */
export function signalsMapByReflectionsBatch(normals, k, scaling, v, n) {
    const val4 = +k;
    const val5 = +n;
    let ptr0, len0, ptr1, len1, ptr2, len2;
    try {
        ptr0 = passArrayF64ToWasm0(normals, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArrayF64ToWasm0(scaling, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
        ptr2 = passArrayF64ToWasm0(v, wasm.__wbindgen_malloc);
        len2 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 8, 8); }
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.signalsMapByReflectionsBatch(ptr0, len0, val4, ptr1, len1, ptr2, len2, val5);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v6 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v6;
}

/**
 * `y_k = Δt Σ_j S_j h_{k-j}` for `T` matrices `S` (`T·n·n`) and `L` vectors `h` (`L·n`).
 * @param {Float64Array | number[]} s
 * @param {Float64Array | number[]} h
 * @param {number} n
 * @param {number} dt
 * @param {string} method_name
 * @returns {Float64Array}
 */
export function signalsMatrixSequenceConvolve(s, h, n, dt, method_name) {
    const val4 = +n;
    const val5 = +dt;
    let ptr0, len0, ptr1, len1, ptr2, len2;
    try {
        ptr0 = passArrayF64ToWasm0(s, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArrayF64ToWasm0(h, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
        ptr2 = passStringToWasm0(method_name, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        len2 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.signalsMatrixSequenceConvolve(ptr0, len0, ptr1, len1, val4, val5, ptr2, len2);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v6 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v6;
}

/**
 * @param {Float64Array | number[]} x
 * @param {number} n
 * @param {Float64Array | number[] | null} [planes]
 * @returns {WComplexArray}
 */
export function signalsPlanarComponents(x, n, planes) {
    const val3 = +n;
    let ptr0, len0, ptr1, len1;
    try {
        ptr0 = passArrayF64ToWasm0(x, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = isLikeNone(planes) ? 0 : passArrayF64ToWasm0(planes, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.signalsPlanarComponents(ptr0, len0, val3, ptr1, len1);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return WComplexArray.__wrap(ret[0]);
}

/**
 * @param {Float64Array | number[]} re
 * @param {Float64Array | number[]} im
 * @param {number} t
 * @param {number} dt
 * @param {number} t0
 * @param {Float64Array | number[] | null | undefined} planes
 * @param {number} n
 * @returns {Float64Array}
 */
export function signalsPlanarInverseDft(re, im, t, dt, t0, planes, n) {
    const val4 = +t;
    const val5 = +dt;
    const val6 = +t0;
    const val7 = +n;
    let ptr0, len0, ptr1, len1, ptr2, len2;
    try {
        ptr0 = passArrayF64ToWasm0(re, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArrayF64ToWasm0(im, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
        ptr2 = isLikeNone(planes) ? 0 : passArrayF64ToWasm0(planes, wasm.__wbindgen_malloc);
        len2 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 8, 8); }
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.signalsPlanarInverseDft(ptr0, len0, ptr1, len1, val4, val5, val6, ptr2, len2, val7);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v8 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v8;
}

/**
 * @param {Float64Array | number[]} x
 * @param {number} n
 * @param {number} dt
 * @param {number} t0
 * @param {Float64Array | number[]} omegas
 * @param {Float64Array | number[] | null} [planes]
 * @returns {WComplexArray}
 */
export function signalsPlanarSpectra(x, n, dt, t0, omegas, planes) {
    const val4 = +n;
    const val5 = +dt;
    const val6 = +t0;
    let ptr0, len0, ptr1, len1, ptr2, len2;
    try {
        ptr0 = passArrayF64ToWasm0(x, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArrayF64ToWasm0(omegas, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
        ptr2 = isLikeNone(planes) ? 0 : passArrayF64ToWasm0(planes, wasm.__wbindgen_malloc);
        len2 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 8, 8); }
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.signalsPlanarSpectra(ptr0, len0, val4, val5, val6, ptr1, len1, ptr2, len2);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return WComplexArray.__wrap(ret[0]);
}

/**
 * @param {Float64Array | number[]} x
 * @param {number} n
 * @param {number} dt
 * @param {number} t0
 * @param {Float64Array | number[] | null} [planes]
 * @returns {WComplexArray}
 */
export function signalsPlanarSpectraDft(x, n, dt, t0, planes) {
    const val3 = +n;
    const val4 = +dt;
    const val5 = +t0;
    let ptr0, len0, ptr1, len1;
    try {
        ptr0 = passArrayF64ToWasm0(x, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = isLikeNone(planes) ? 0 : passArrayF64ToWasm0(planes, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.signalsPlanarSpectraDft(ptr0, len0, val3, val4, val5, ptr1, len1);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return WComplexArray.__wrap(ret[0]);
}

/**
 * @param {Float64Array | number[]} x
 * @param {number} n
 * @param {number} reference
 * @param {number | null} [antipodal_tolerance]
 * @param {number | null} [zero_tolerance]
 * @returns {WPolarDecomposition}
 */
export function signalsPolarDecomposition(x, n, reference, antipodal_tolerance, zero_tolerance) {
    const val2 = +n;
    const val3 = +reference;
    const val4 = +(isLikeNone(antipodal_tolerance) ? 0 : antipodal_tolerance);
    const val5 = +(isLikeNone(zero_tolerance) ? 0 : zero_tolerance);
    const ptr0 = passArrayF64ToWasm0(x, wasm.__wbindgen_malloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.signalsPolarDecomposition(ptr0, len0, val2, val3, !isLikeNone(antipodal_tolerance), val4, !isLikeNone(zero_tolerance), val5);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return WPolarDecomposition.__wrap(ret[0]);
}

/**
 * @param {Float64Array | number[]} x
 * @param {number} n
 * @param {number} dt
 * @param {number} t0
 * @param {Float64Array | number[]} plane
 * @param {Float64Array | number[]} omegas
 * @returns {Float64Array}
 */
export function signalsSandwichFourierTransform(x, n, dt, t0, plane, omegas) {
    const val4 = +n;
    const val5 = +dt;
    const val6 = +t0;
    let ptr0, len0, ptr1, len1, ptr2, len2;
    try {
        ptr0 = passArrayF64ToWasm0(x, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArrayF64ToWasm0(plane, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
        ptr2 = passArrayF64ToWasm0(omegas, wasm.__wbindgen_malloc);
        len2 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 8, 8); }
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.signalsSandwichFourierTransform(ptr0, len0, val4, val5, val6, ptr1, len1, ptr2, len2);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v7 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v7;
}

/**
 * One-call batched scale-rotation: `|x_k| R_{x_k}(v_k)` (`v` is `T·n` values or one vector).
 * @param {Float64Array | number[]} x
 * @param {Float64Array | number[]} v
 * @param {number} n
 * @param {number} reference
 * @param {string} antipodal
 * @param {Float64Array | number[] | null} [fallback]
 * @param {number | null} [antipodal_tolerance]
 * @param {number | null} [zero_tolerance]
 * @returns {Float64Array}
 */
export function signalsScaleRotateBatch(x, v, n, reference, antipodal, fallback, antipodal_tolerance, zero_tolerance) {
    const val5 = +n;
    const val6 = +reference;
    const val7 = +(isLikeNone(antipodal_tolerance) ? 0 : antipodal_tolerance);
    const val8 = +(isLikeNone(zero_tolerance) ? 0 : zero_tolerance);
    let ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3;
    try {
        ptr0 = passArrayF64ToWasm0(x, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArrayF64ToWasm0(v, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
        ptr2 = passStringToWasm0(antipodal, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        len2 = WASM_VECTOR_LEN;
        ptr3 = isLikeNone(fallback) ? 0 : passArrayF64ToWasm0(fallback, wasm.__wbindgen_malloc);
        len3 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr3) { wasm.__wbindgen_free(ptr3, len3 * 8, 8); }
        if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.signalsScaleRotateBatch(ptr0, len0, ptr1, len1, val5, val6, ptr2, len2, ptr3, len3, !isLikeNone(antipodal_tolerance), val7, !isLikeNone(zero_tolerance), val8);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v9 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v9;
}

/**
 * Dalal's VV convolution (4.29f) of `x` (`T·n`) with the impulse response `h` (`L·n`, from `t = 0`).
 * @param {Float64Array | number[]} x
 * @param {Float64Array | number[]} h
 * @param {number} n
 * @param {number} dt
 * @param {number} reference
 * @param {string} method_name
 * @param {string} antipodal
 * @param {Float64Array | number[] | null} [fallback]
 * @param {number | null} [antipodal_tolerance]
 * @param {number | null} [zero_tolerance]
 * @returns {WVvConvolution}
 */
export function signalsVvConvolve(x, h, n, dt, reference, method_name, antipodal, fallback, antipodal_tolerance, zero_tolerance) {
    const val6 = +n;
    const val7 = +dt;
    const val8 = +reference;
    const val9 = +(isLikeNone(antipodal_tolerance) ? 0 : antipodal_tolerance);
    const val10 = +(isLikeNone(zero_tolerance) ? 0 : zero_tolerance);
    let ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3, ptr4, len4;
    try {
        ptr0 = passArrayF64ToWasm0(x, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArrayF64ToWasm0(h, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
        ptr2 = passStringToWasm0(method_name, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        len2 = WASM_VECTOR_LEN;
        ptr3 = passStringToWasm0(antipodal, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        len3 = WASM_VECTOR_LEN;
        ptr4 = isLikeNone(fallback) ? 0 : passArrayF64ToWasm0(fallback, wasm.__wbindgen_malloc);
        len4 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr4) { wasm.__wbindgen_free(ptr4, len4 * 8, 8); }
        if (ptr3) { wasm.__wbindgen_free(ptr3, len3 * 1, 1); }
        if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.signalsVvConvolve(ptr0, len0, ptr1, len1, val6, val7, val8, ptr2, len2, ptr3, len3, ptr4, len4, !isLikeNone(antipodal_tolerance), val9, !isLikeNone(zero_tolerance), val10);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return WVvConvolution.__wrap(ret[0]);
}

/**
 * The VV convolution at selected output indices (`indices.length·n` values).
 * @param {Float64Array | number[]} x
 * @param {Float64Array | number[]} h
 * @param {number} n
 * @param {number} dt
 * @param {Uint32Array | number[]} indices
 * @param {number} reference
 * @param {string} antipodal
 * @param {Float64Array | number[] | null} [fallback]
 * @returns {Float64Array}
 */
export function signalsVvConvolveAt(x, h, n, dt, indices, reference, antipodal, fallback) {
    const val6 = +n;
    const val7 = +dt;
    const val8 = +reference;
    let ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3, ptr4, len4;
    try {
        ptr0 = passArrayF64ToWasm0(x, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArrayF64ToWasm0(h, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
        ptr2 = passArray32ToWasm0(indices, wasm.__wbindgen_malloc);
        len2 = WASM_VECTOR_LEN;
        ptr3 = passStringToWasm0(antipodal, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        len3 = WASM_VECTOR_LEN;
        ptr4 = isLikeNone(fallback) ? 0 : passArrayF64ToWasm0(fallback, wasm.__wbindgen_malloc);
        len4 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr4) { wasm.__wbindgen_free(ptr4, len4 * 8, 8); }
        if (ptr3) { wasm.__wbindgen_free(ptr3, len3 * 1, 1); }
        if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 4, 4); }
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.signalsVvConvolveAt(ptr0, len0, ptr1, len1, val6, val7, ptr2, len2, val8, ptr3, len3, ptr4, len4);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v9 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v9;
}

/**
 * @param {Float64Array | number[]} x
 * @param {number} period
 * @param {number} n
 * @returns {WComplexArray}
 */
export function symmetryAnalyticSignal(x, period, n) {
    const val2 = +period;
    const val3 = +n;
    const ptr0 = passArrayF64ToWasm0(x, wasm.__wbindgen_malloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.symmetryAnalyticSignal(ptr0, len0, val2, val3);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return WComplexArray.__wrap(ret[0]);
}

/**
 * `[class dimension, rho]` pairs of a phasor operator (2n×2n) for the rungs named by `symmetryRungNames`.
 * @param {Float64Array | number[]} a
 * @param {number} n
 * @returns {Float64Array}
 */
export function symmetryClassify(a, n) {
    const val2 = +n;
    const ptr0 = passArrayF64ToWasm0(a, wasm.__wbindgen_malloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.symmetryClassify(ptr0, len0, val2);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v3 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v3;
}

/**
 * Fractional power Fᵗ of the unitary DFT.
 * @param {number} n
 * @param {number} t
 * @param {boolean} alternative_branch
 * @returns {WComplexArray}
 */
export function symmetryFractionalDft(n, t, alternative_branch) {
    const ret = wasm.symmetryFractionalDft(n, t, alternative_branch);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return WComplexArray.__wrap(ret[0]);
}

/**
 * @param {Float64Array | number[]} x
 * @param {number} period
 * @param {number} n
 * @returns {Float64Array}
 */
export function symmetryHilbert(x, period, n) {
    const val2 = +period;
    const val3 = +n;
    const ptr0 = passArrayF64ToWasm0(x, wasm.__wbindgen_malloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.symmetryHilbert(ptr0, len0, val2, val3);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v4 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v4;
}

/**
 * @param {Float64Array | number[]} re
 * @param {Float64Array | number[]} im
 * @param {number} n
 * @param {number} period
 * @returns {Float64Array}
 */
export function symmetryInverseJointDft(re, im, n, period) {
    const val3 = +n;
    const val4 = +period;
    let ptr0, len0, ptr1, len1;
    try {
        ptr0 = passArrayF64ToWasm0(re, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArrayF64ToWasm0(im, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.symmetryInverseJointDft(ptr0, len0, ptr1, len1, val3, val4);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v5 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v5;
}

/**
 * @param {Float64Array | number[]} x
 * @param {number} period
 * @param {number} n
 * @returns {WComplexArray}
 */
export function symmetryJointDft(x, period, n) {
    const val2 = +period;
    const val3 = +n;
    const ptr0 = passArrayF64ToWasm0(x, wasm.__wbindgen_malloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.symmetryJointDft(ptr0, len0, val2, val3);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return WComplexArray.__wrap(ret[0]);
}

/**
 * @param {number} n
 * @returns {string[]}
 */
export function symmetryRungNames(n) {
    const ret = wasm.symmetryRungNames(n);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v1 = getArrayJsValueFromWasm0(ret[0], ret[1]);
    wasm.__wbindgen_free(ret[0], ret[1] * 4, 4);
    return v1;
}

/**
 * @param {Float64Array | number[]} re
 * @param {Float64Array | number[]} im
 * @returns {WComplexArray}
 */
export function symmetrySequenceAnalysis(re, im) {
    let ptr0, len0, ptr1, len1;
    try {
        ptr0 = passArrayF64ToWasm0(re, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArrayF64ToWasm0(im, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.symmetrySequenceAnalysis(ptr0, len0, ptr1, len1);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return WComplexArray.__wrap(ret[0]);
}

/**
 * @param {Float64Array | number[]} re
 * @param {Float64Array | number[]} im
 * @returns {WComplexArray}
 */
export function symmetrySequenceSynthesis(re, im) {
    let ptr0, len0, ptr1, len1;
    try {
        ptr0 = passArrayF64ToWasm0(re, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArrayF64ToWasm0(im, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.symmetrySequenceSynthesis(ptr0, len0, ptr1, len1);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return WComplexArray.__wrap(ret[0]);
}

/**
 * The convolution whose kernel (T×n) is rotated by the input direction. `part` is `all`, `linear` or `nonlinear`.
 * @param {Float64Array | number[]} kernel
 * @param {Float64Array | number[]} x
 * @param {number} period
 * @param {number} n
 * @param {string} part
 * @returns {Float64Array}
 */
export function symmetrySteeredConvolution(kernel, x, period, n, part) {
    const val4 = +period;
    const val5 = +n;
    let ptr0, len0, ptr1, len1, ptr2, len2;
    try {
        ptr0 = passArrayF64ToWasm0(kernel, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArrayF64ToWasm0(x, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
        ptr2 = passStringToWasm0(part, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        len2 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.symmetrySteeredConvolution(ptr0, len0, ptr1, len1, val4, val5, ptr2, len2);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v6 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v6;
}

/**
 * Unitary short-time DFT of every channel: (frame·L + bin) × n.
 * @param {Float64Array | number[]} x
 * @param {number} length
 * @param {number} n
 * @param {Float64Array | number[]} window
 * @param {number} hop
 * @param {boolean} circular
 * @returns {WComplexArray}
 */
export function symmetryStft(x, length, n, window, hop, circular) {
    const val3 = +length;
    const val4 = +n;
    const val5 = +hop;
    const val6 = +circular;
    let ptr0, len0, ptr1, len1;
    try {
        ptr0 = passArrayF64ToWasm0(x, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArrayF64ToWasm0(window, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.symmetryStft(ptr0, len0, val3, val4, ptr1, len1, val5, val6);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return WComplexArray.__wrap(ret[0]);
}

/**
 * Collect pending numerical-accuracy warnings (Python's `NumericalAccuracyWarning`).
 * @returns {Array<any>}
 */
export function takeWarnings() {
    const ret = wasm.takeWarnings();
    return ret;
}

/**
 * @returns {string}
 */
export function version() {
    let deferred1_0;
    let deferred1_1;
    try {
        const ret = wasm.version();
        deferred1_0 = ret[0];
        deferred1_1 = ret[1];
        return getStringFromWasm0(ret[0], ret[1]);
    } finally {
        wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
    }
}
function __wbg_get_imports() {
    const import0 = {
        __proto__: null,
        __wbg_Error_208446807d0d1e30: function(arg0, arg1) {
            const ret = Error(getStringFromWasm0(arg0, arg1));
            return ret;
        },
        __wbg___wbindgen_throw_4c88d8bf264fd984: function(arg0, arg1) {
            throw new Error(getStringFromWasm0(arg0, arg1));
        },
        __wbg_new_37eb45aaf5eeb820: function() {
            const ret = new Array();
            return ret;
        },
        __wbg_new_from_slice_aaf85a9746711968: function(arg0, arg1) {
            const ret = new Float64Array(getArrayF64FromWasm0(arg0, arg1));
            return ret;
        },
        __wbg_push_c9f4893fc209f768: function(arg0, arg1) {
            const ret = arg0.push(arg1);
            return ret;
        },
        __wbg_wmultivector_new: function(arg0) {
            const ret = WMultivector.__wrap(arg0);
            return ret;
        },
        __wbg_wsimilitude_new: function(arg0) {
            const ret = WSimilitude.__wrap(arg0);
            return ret;
        },
        __wbg_wsubspace_new: function(arg0) {
            const ret = WSubspace.__wrap(arg0);
            return ret;
        },
        __wbindgen_generic_0000000000000001: function(arg0) {
            // Cast intrinsic for `F64 -> Externref`.
            const ret = arg0;
            return ret;
        },
        __wbindgen_generic_0000000000000002: function(arg0, arg1) {
            // Cast intrinsic for `Ref(String) -> Externref`.
            const ret = getStringFromWasm0(arg0, arg1);
            return ret;
        },
        __wbindgen_init_externref_table: function() {
            const table = wasm.__wbindgen_externrefs;
            table.set(0, undefined);
            table.set(1024, undefined);
            table.set(1025, null);
            table.set(1026, true);
            table.set(1027, false);
        },
    };
    return {
        __proto__: null,
        "./nuga_wasm_bg.js": import0,
    };
}

const WAffineFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_waffine_free(ptr, 1));
const WAlgebraFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_walgebra_free(ptr, 1));
const WBasisSpecsFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wbasisspecs_free(ptr, 1));
const WBivectorFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wbivector_free(ptr, 1));
const WCgaFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wcga_free(ptr, 1));
const WCgaComponentsFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wcgacomponents_free(ptr, 1));
const WComplexArrayFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wcomplexarray_free(ptr, 1));
const WConformalSpaceFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wconformalspace_free(ptr, 1));
const WHarmonicSpectrumFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wharmonicspectrum_free(ptr, 1));
const WMapSequenceFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wmapsequence_free(ptr, 1));
const WMultivectorFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wmultivector_free(ptr, 1));
const WOutermorphismFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_woutermorphism_free(ptr, 1));
const WPgaFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wpga_free(ptr, 1));
const WPlanesFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wplanes_free(ptr, 1));
const WPolarDecompositionFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wpolardecomposition_free(ptr, 1));
const WPolarizationFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wpolarization_free(ptr, 1));
const WRotatingFrameOperatorFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wrotatingframeoperator_free(ptr, 1));
const WSimilitudeFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wsimilitude_free(ptr, 1));
const WSpaceFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wspace_free(ptr, 1));
const WSubspaceFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wsubspace_free(ptr, 1));
const WSymmetryGroupFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wsymmetrygroup_free(ptr, 1));
const WVectorFrameFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wvectorframe_free(ptr, 1));
const WVersorFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wversor_free(ptr, 1));
const WVvConvolutionFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wvvconvolution_free(ptr, 1));
const WWittConverterFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wwittconverter_free(ptr, 1));

function _assertClass(instance, klass) {
    if (!(instance instanceof klass)) {
        throw new Error(`expected instance of ${klass.name}`);
    }
}

function getArrayF64FromWasm0(ptr, len) {
    ptr = ptr >>> 0;
    return getFloat64ArrayMemory0().subarray(ptr / 8, ptr / 8 + len);
}

function getArrayI8FromWasm0(ptr, len) {
    ptr = ptr >>> 0;
    return getInt8ArrayMemory0().subarray(ptr / 1, ptr / 1 + len);
}

function getArrayJsValueFromWasm0(ptr, len) {
    ptr = ptr >>> 0;
    const mem = getDataViewMemory0();
    const result = [];
    for (let i = ptr; i < ptr + 4 * len; i += 4) {
        result.push(wasm.__wbindgen_externrefs.get(mem.getUint32(i, true)));
    }
    wasm.__externref_drop_slice(ptr, len);
    return result;
}

function getArrayU32FromWasm0(ptr, len) {
    ptr = ptr >>> 0;
    return getUint32ArrayMemory0().subarray(ptr / 4, ptr / 4 + len);
}

function getArrayU8FromWasm0(ptr, len) {
    ptr = ptr >>> 0;
    return getUint8ArrayMemory0().subarray(ptr / 1, ptr / 1 + len);
}

let cachedDataViewMemory0 = null;
function getDataViewMemory0() {
    if (cachedDataViewMemory0 === null || cachedDataViewMemory0.buffer.detached === true || (cachedDataViewMemory0.buffer.detached === undefined && cachedDataViewMemory0.buffer !== wasm.memory.buffer)) {
        cachedDataViewMemory0 = new DataView(wasm.memory.buffer);
    }
    return cachedDataViewMemory0;
}

let cachedFloat64ArrayMemory0 = null;
function getFloat64ArrayMemory0() {
    if (cachedFloat64ArrayMemory0 === null || cachedFloat64ArrayMemory0.byteLength === 0) {
        cachedFloat64ArrayMemory0 = new Float64Array(wasm.memory.buffer);
    }
    return cachedFloat64ArrayMemory0;
}

let cachedInt8ArrayMemory0 = null;
function getInt8ArrayMemory0() {
    if (cachedInt8ArrayMemory0 === null || cachedInt8ArrayMemory0.byteLength === 0) {
        cachedInt8ArrayMemory0 = new Int8Array(wasm.memory.buffer);
    }
    return cachedInt8ArrayMemory0;
}

function getStringFromWasm0(ptr, len) {
    ptr = ptr >>> 0;
    return decodeText(getUint8ArrayMemory0().subarray(ptr, ptr + len));
}

let cachedUint32ArrayMemory0 = null;
function getUint32ArrayMemory0() {
    if (cachedUint32ArrayMemory0 === null || cachedUint32ArrayMemory0.byteLength === 0) {
        cachedUint32ArrayMemory0 = new Uint32Array(wasm.memory.buffer);
    }
    return cachedUint32ArrayMemory0;
}

let cachedUint8ArrayMemory0 = null;
function getUint8ArrayMemory0() {
    if (cachedUint8ArrayMemory0 === null || cachedUint8ArrayMemory0.byteLength === 0) {
        cachedUint8ArrayMemory0 = new Uint8Array(wasm.memory.buffer);
    }
    return cachedUint8ArrayMemory0;
}

function isLikeNone(x) {
    return x === undefined || x === null;
}

function passArray32ToWasm0(arg, malloc) {
    const ptr = malloc(arg.length * 4, 4) >>> 0;
    getUint32ArrayMemory0().set(arg, ptr / 4);
    WASM_VECTOR_LEN = arg.length;
    return ptr;
}

function passArrayF64ToWasm0(arg, malloc) {
    const ptr = malloc(arg.length * 8, 8) >>> 0;
    getFloat64ArrayMemory0().set(arg, ptr / 8);
    WASM_VECTOR_LEN = arg.length;
    return ptr;
}

function passStringToWasm0(arg, malloc, realloc) {
    if (realloc === undefined) {
        const buf = cachedTextEncoder.encode(arg);
        const ptr = malloc(buf.length, 1) >>> 0;
        getUint8ArrayMemory0().subarray(ptr, ptr + buf.length).set(buf);
        WASM_VECTOR_LEN = buf.length;
        return ptr;
    }

    let len = arg.length;
    let ptr = malloc(len, 1) >>> 0;

    const mem = getUint8ArrayMemory0();

    let offset = 0;

    for (; offset < len; offset++) {
        const code = arg.charCodeAt(offset);
        if (code > 0x7F) break;
        mem[ptr + offset] = code;
    }
    if (offset !== len) {
        if (offset !== 0) {
            arg = arg.slice(offset);
        }
        ptr = realloc(ptr, len, len = offset + arg.length * 3, 1) >>> 0;
        const view = getUint8ArrayMemory0().subarray(ptr + offset, ptr + len);
        const ret = cachedTextEncoder.encodeInto(arg, view);

        offset += ret.written;
        ptr = realloc(ptr, len, offset, 1) >>> 0;
    }

    WASM_VECTOR_LEN = offset;
    return ptr;
}

function takeFromExternrefTable0(idx) {
    const value = wasm.__wbindgen_externrefs.get(idx);
    wasm.__externref_table_dealloc(idx);
    return value;
}

let cachedTextDecoder = new TextDecoder('utf-8', { ignoreBOM: true });
cachedTextDecoder.decode();
const MAX_SAFARI_DECODE_BYTES = 2146435072;
let numBytesDecoded = 0;
function decodeText(bytes) {
    numBytesDecoded += bytes.length;
    if (numBytesDecoded >= MAX_SAFARI_DECODE_BYTES) {
        cachedTextDecoder = new TextDecoder('utf-8', { ignoreBOM: true });
        cachedTextDecoder.decode();
        numBytesDecoded = bytes.length;
    }
    return cachedTextDecoder.decode(bytes);
}

const cachedTextEncoder = new TextEncoder();

if (!('encodeInto' in cachedTextEncoder)) {
    cachedTextEncoder.encodeInto = function (arg, view) {
        const buf = cachedTextEncoder.encode(arg);
        view.set(buf);
        return {
            read: arg.length,
            written: buf.length
        };
    };
}

let WASM_VECTOR_LEN = 0;

let wasmModule, wasmInstance, wasm;
function __wbg_finalize_init(instance, module) {
    wasmInstance = instance;
    wasm = instance.exports;
    wasmModule = module;
    cachedDataViewMemory0 = null;
    cachedFloat64ArrayMemory0 = null;
    cachedInt8ArrayMemory0 = null;
    cachedUint32ArrayMemory0 = null;
    cachedUint8ArrayMemory0 = null;
    wasm.__wbindgen_start();
    return wasm;
}

async function __wbg_load(module, imports) {
    if (typeof Response === 'function' && module instanceof Response) {
        if (!module.ok) {
            throw new Error(`failed to fetch Wasm: ${module.status} ${module.statusText} fetching '${module.url}'`);
        }

        if (typeof WebAssembly.instantiateStreaming === 'function') {
            try {
                return await WebAssembly.instantiateStreaming(module, imports);
            } catch (e) {
                const validResponse = expectedResponseType(module.type);

                if (validResponse && module.headers.get('Content-Type') !== 'application/wasm') {
                    console.warn("`WebAssembly.instantiateStreaming` failed because your server does not serve Wasm with `application/wasm` MIME type. Falling back to `WebAssembly.instantiate` which is slower. Original error:\n", e);

                } else { throw e; }
            }
        }

        const bytes = await module.arrayBuffer();
        return await WebAssembly.instantiate(bytes, imports);
    } else {
        const instance = await WebAssembly.instantiate(module, imports);

        if (instance instanceof WebAssembly.Instance) {
            return { instance, module };
        } else {
            return instance;
        }
    }

    function expectedResponseType(type) {
        switch (type) {
            case 'basic': case 'cors': case 'default': return true;
        }
        return false;
    }
}

function initSync(module) {
    if (wasm !== undefined) return wasm;


    if (module !== undefined) {
        if (Object.getPrototypeOf(module) === Object.prototype) {
            ({module} = module)
        } else {
            console.warn('using deprecated parameters for `initSync()`; pass a single object instead')
        }
    }

    const imports = __wbg_get_imports();
    if (!(module instanceof WebAssembly.Module)) {
        module = new WebAssembly.Module(module);
    }
    const instance = new WebAssembly.Instance(module, imports);
    return __wbg_finalize_init(instance, module);
}

let __wbg_init_promise;
async function __wbg_init(module_or_path) {
    if (wasm !== undefined) return wasm;
    if (__wbg_init_promise === undefined) {
        __wbg_init_promise = __wbg_init_once(module_or_path);
        __wbg_init_promise.catch(() => { __wbg_init_promise = undefined; });
    }
    return __wbg_init_promise;
}

async function __wbg_init_once(module_or_path) {

    if (module_or_path !== undefined) {
        if (Object.getPrototypeOf(module_or_path) === Object.prototype) {
            ({module_or_path} = module_or_path)
        } else {
            console.warn('using deprecated parameters for the initialization function; pass a single object instead')
        }
    }

    if (module_or_path === undefined) {
        module_or_path = new URL('nuga_wasm_bg.wasm', import.meta.url);
    }
    const imports = __wbg_get_imports();

    if (typeof module_or_path === 'string' || (typeof Request === 'function' && module_or_path instanceof Request) || (typeof URL === 'function' && module_or_path instanceof URL)) {
        module_or_path = fetch(module_or_path);
    }

    const { instance, module } = await __wbg_load(await module_or_path, imports);

    return __wbg_finalize_init(instance, module);
}

export { initSync, __wbg_init as default };
