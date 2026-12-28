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
 * An alternating form of k vectors.
 */
export class WAlternatingForm {
    static __wrap(ptr) {
        const obj = Object.create(WAlternatingForm.prototype);
        obj.__wbg_ptr = ptr;
        WAlternatingFormFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WAlternatingFormFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_walternatingform_free(ptr, 0);
    }
    /**
     * @param {WAlternatingForm} other
     * @returns {WAlternatingForm}
     */
    add(other) {
        _assertClass(other, WAlternatingForm);
        const ret = wasm.walternatingform_add(this.__wbg_ptr, other.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WAlternatingForm.__wrap(ret[0]);
    }
    /**
     * @returns {WMultivector}
     */
    components() {
        const ret = wasm.walternatingform_components(this.__wbg_ptr);
        return WMultivector.__wrap(ret);
    }
    /**
     * @returns {number}
     */
    get degree() {
        const ret = wasm.walternatingform_degree(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @param {WMultivector} blade
     * @returns {number}
     */
    evaluateBlade(blade) {
        _assertClass(blade, WMultivector);
        const ret = wasm.walternatingform_evaluateBlade(this.__wbg_ptr, blade.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * The coordinates of the vectors, one vector after the other.
     * @param {Float64Array | number[]} coordinates
     * @returns {number}
     */
    evaluate(coordinates) {
        const ptr0 = passArrayF64ToWasm0(coordinates, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.walternatingform_evaluate(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * @param {WBilinearForm} b
     * @returns {WAlternatingForm}
     */
    static fromBilinear(b) {
        _assertClass(b, WBilinearForm);
        const ret = wasm.walternatingform_fromBilinear(b.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WAlternatingForm.__wrap(ret[0]);
    }
    /**
     * @param {WMultivector} components
     * @param {number} degree
     * @returns {WAlternatingForm}
     */
    static fromComponents(components, degree) {
        _assertClass(components, WMultivector);
        const ret = wasm.walternatingform_fromComponents(components.__wbg_ptr, degree);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WAlternatingForm.__wrap(ret[0]);
    }
    /**
     * @param {WMultivector} x
     * @param {number} degree
     * @returns {WAlternatingForm}
     */
    static fromMultivector(x, degree) {
        _assertClass(x, WMultivector);
        const ret = wasm.walternatingform_fromMultivector(x.__wbg_ptr, degree);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WAlternatingForm.__wrap(ret[0]);
    }
    /**
     * @param {Uint32Array | number[]} indices
     * @returns {number}
     */
    get(indices) {
        const ptr0 = passArray32ToWasm0(indices, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.walternatingform_get(this.__wbg_ptr, ptr0, len0);
        return ret;
    }
    /**
     * @returns {WAlternatingForm}
     */
    hodgeDual() {
        const ret = wasm.walternatingform_hodgeDual(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WAlternatingForm.__wrap(ret[0]);
    }
    /**
     * @param {WAlternatingForm} other
     * @returns {number}
     */
    innerProduct(other) {
        _assertClass(other, WAlternatingForm);
        const ret = wasm.walternatingform_innerProduct(this.__wbg_ptr, other.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * @param {WMultivector} vector
     * @returns {WAlternatingForm}
     */
    interior(vector) {
        _assertClass(vector, WMultivector);
        const ret = wasm.walternatingform_interior(this.__wbg_ptr, vector.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WAlternatingForm.__wrap(ret[0]);
    }
    /**
     * The pullback with a matrix by rows.
     * @param {Float64Array | number[]} matrix
     * @param {WAlgebra} ga
     * @returns {WAlternatingForm}
     */
    pullBack(matrix, ga) {
        _assertClass(ga, WAlgebra);
        const ptr0 = passArrayF64ToWasm0(matrix, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.walternatingform_pullBack(this.__wbg_ptr, ptr0, len0, ga.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WAlternatingForm.__wrap(ret[0]);
    }
    /**
     * @param {number} factor
     * @returns {WAlternatingForm}
     */
    times(factor) {
        const ret = wasm.walternatingform_times(this.__wbg_ptr, factor);
        return WAlternatingForm.__wrap(ret);
    }
    /**
     * @param {WSpace} space
     * @returns {WBilinearForm}
     */
    toBilinear(space) {
        _assertClass(space, WSpace);
        const ret = wasm.walternatingform_toBilinear(this.__wbg_ptr, space.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBilinearForm.__wrap(ret[0]);
    }
    /**
     * @returns {WMultivector}
     */
    toMultivector() {
        const ret = wasm.walternatingform_toMultivector(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @param {WAlgebra} ga
     * @returns {WAlternatingForm}
     */
    static volume(ga) {
        _assertClass(ga, WAlgebra);
        const ret = wasm.walternatingform_volume(ga.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WAlternatingForm.__wrap(ret[0]);
    }
    /**
     * @param {WAlternatingForm} other
     * @returns {WAlternatingForm}
     */
    wedge(other) {
        _assertClass(other, WAlternatingForm);
        const ret = wasm.walternatingform_wedge(this.__wbg_ptr, other.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WAlternatingForm.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WAlternatingForm.prototype[Symbol.dispose] = WAlternatingForm.prototype.free;

/**
 * Compares the filter with averaged noise with the best one.
 */
export class WAveragedFilterReport {
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WAveragedFilterReportFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_waveragedfilterreport_free(ptr, 0);
    }
    /**
     * @returns {WCovariance}
     */
    actual() {
        const ret = wasm.waveragedfilterreport_actual(this.__wbg_ptr);
        return WCovariance.__wrap(ret);
    }
    /**
     * @returns {WCovariance}
     */
    averaged() {
        const ret = wasm.waveragedfilterreport_averaged(this.__wbg_ptr);
        return WCovariance.__wrap(ret);
    }
    /**
     * @returns {number}
     */
    get loss() {
        const ret = wasm.waveragedfilterreport_loss(this.__wbg_ptr);
        return ret;
    }
    /**
     * @param {WSymmetryGroup} group
     * @param {WSymmetryGroup} measurement_group
     * @param {Float64Array | number[]} f
     * @param {WNoise} noise
     * @param {Float64Array | number[]} h
     * @param {WNoise} measurement_noise
     */
    constructor(group, measurement_group, f, noise, h, measurement_noise) {
        _assertClass(group, WSymmetryGroup);
        _assertClass(measurement_group, WSymmetryGroup);
        _assertClass(noise, WNoise);
        _assertClass(measurement_noise, WNoise);
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArrayF64ToWasm0(f, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(h, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.waveragedfilterreport_new(group.__wbg_ptr, measurement_group.__wbg_ptr, ptr0, len0, noise.__wbg_ptr, ptr1, len1, measurement_noise.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        this.__wbg_ptr = ret[0];
        WAveragedFilterReportFinalization.register(this, this.__wbg_ptr, this);
        return this;
    }
    /**
     * @returns {WCovariance}
     */
    optimal() {
        const ret = wasm.waveragedfilterreport_optimal(this.__wbg_ptr);
        return WCovariance.__wrap(ret);
    }
}
if (Symbol.dispose) WAveragedFilterReport.prototype[Symbol.dispose] = WAveragedFilterReport.prototype.free;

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

/**
 * The form `b(x, y) = xᵀ B y` on a space.
 */
export class WBilinearForm {
    static __wrap(ptr) {
        const obj = Object.create(WBilinearForm.prototype);
        obj.__wbg_ptr = ptr;
        WBilinearFormFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WBilinearFormFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wbilinearform_free(ptr, 0);
    }
    /**
     * @param {WBilinearForm} other
     * @returns {WBilinearForm}
     */
    add(other) {
        _assertClass(other, WBilinearForm);
        const ret = wasm.wbilinearform_add(this.__wbg_ptr, other.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBilinearForm.__wrap(ret[0]);
    }
    /**
     * @param {number} grade
     * @returns {Float64Array}
     */
    compoundMatrix(grade) {
        const ret = wasm.wbilinearform_compoundMatrix(this.__wbg_ptr, grade);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {WSubspace} x
     * @param {WSubspace} y
     * @returns {number}
     */
    evaluateBlades(x, y) {
        _assertClass(x, WSubspace);
        _assertClass(y, WSubspace);
        const ret = wasm.wbilinearform_evaluateBlades(this.__wbg_ptr, x.__wbg_ptr, y.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * The values for all pairs of the columns of two matrices, which cross by rows.
     * @param {Float64Array | number[]} x
     * @param {Float64Array | number[]} y
     * @returns {Float64Array}
     */
    evaluateMany(x, y) {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArrayF64ToWasm0(x, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(y, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wbilinearform_evaluateMany(this.__wbg_ptr, ptr0, len0, ptr1, len1);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v3 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v3;
    }
    /**
     * @param {Float64Array | number[]} x
     * @param {Float64Array | number[]} y
     * @returns {number}
     */
    evaluate(x, y) {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArrayF64ToWasm0(x, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(y, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wbilinearform_evaluate(this.__wbg_ptr, ptr0, len0, ptr1, len1);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * @param {WBivector} b
     * @returns {WBilinearForm}
     */
    static fromBivector(b) {
        _assertClass(b, WBivector);
        const ret = wasm.wbilinearform_fromBivector(b.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBilinearForm.__wrap(ret[0]);
    }
    /**
     * @param {WSpace} space
     * @param {Float64Array | number[]} matrix
     * @returns {WBilinearForm}
     */
    static fromMatrix(space, matrix) {
        _assertClass(space, WSpace);
        const ptr0 = passArrayF64ToWasm0(matrix, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wbilinearform_fromMatrix(space.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBilinearForm.__wrap(ret[0]);
    }
    /**
     * @param {WSpace} space
     * @returns {WBilinearForm}
     */
    static fromMetric(space) {
        _assertClass(space, WSpace);
        const ret = wasm.wbilinearform_fromMetric(space.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBilinearForm.__wrap(ret[0]);
    }
    /**
     * @param {WSpaceOutermorphism} f
     * @returns {WBilinearForm}
     */
    static fromOperator(f) {
        _assertClass(f, WSpaceOutermorphism);
        const ret = wasm.wbilinearform_fromOperator(f.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBilinearForm.__wrap(ret[0]);
    }
    /**
     * @returns {boolean}
     */
    isIndefinite() {
        const ret = wasm.wbilinearform_isIndefinite(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {boolean}
     */
    isPositiveDefinite() {
        const ret = wasm.wbilinearform_isPositiveDefinite(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {boolean}
     */
    isPositiveSemidefinite() {
        const ret = wasm.wbilinearform_isPositiveSemidefinite(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {boolean}
     */
    isSkew() {
        const ret = wasm.wbilinearform_isSkew(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {boolean}
     */
    isSymmetric() {
        const ret = wasm.wbilinearform_isSymmetric(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {Float64Array}
     */
    matrix() {
        const ret = wasm.wbilinearform_matrix(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {number} lower_limit
     * @param {WBilinearForm} second
     * @returns {WBilinearForm}
     */
    nearestPositiveRelativeTo(lower_limit, second) {
        _assertClass(second, WBilinearForm);
        const ret = wasm.wbilinearform_nearestPositiveRelativeTo(this.__wbg_ptr, lower_limit, second.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBilinearForm.__wrap(ret[0]);
    }
    /**
     * @param {number} lower_limit
     * @returns {WBilinearForm}
     */
    nearestPositive(lower_limit) {
        const ret = wasm.wbilinearform_nearestPositive(this.__wbg_ptr, lower_limit);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBilinearForm.__wrap(ret[0]);
    }
    /**
     * @param {WSubspace} subspace
     * @returns {WSubspace}
     */
    orthogonalComplement(subspace) {
        _assertClass(subspace, WSubspace);
        const ret = wasm.wbilinearform_orthogonalComplement(this.__wbg_ptr, subspace.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {WBilinearForm} second
     * @returns {WPrincipalAxes}
     */
    principalAxesRelativeTo(second) {
        _assertClass(second, WBilinearForm);
        const ret = wasm.wbilinearform_principalAxesRelativeTo(this.__wbg_ptr, second.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WPrincipalAxes.__wrap(ret[0]);
    }
    /**
     * @returns {WPrincipalAxes}
     */
    principalAxes() {
        const ret = wasm.wbilinearform_principalAxes(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WPrincipalAxes.__wrap(ret[0]);
    }
    /**
     * @param {WSpaceOutermorphism} f
     * @returns {WBilinearForm}
     */
    pullBack(f) {
        _assertClass(f, WSpaceOutermorphism);
        const ret = wasm.wbilinearform_pullBack(this.__wbg_ptr, f.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBilinearForm.__wrap(ret[0]);
    }
    /**
     * @returns {WSubspace}
     */
    radical() {
        const ret = wasm.wbilinearform_radical(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @returns {number}
     */
    get rank() {
        const ret = wasm.wbilinearform_rank(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @returns {Uint32Array}
     */
    signature() {
        const ret = wasm.wbilinearform_signature(this.__wbg_ptr);
        var v1 = getArrayU32FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 4, 4);
        return v1;
    }
    /**
     * @returns {WBilinearForm}
     */
    skewPart() {
        const ret = wasm.wbilinearform_skewPart(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBilinearForm.__wrap(ret[0]);
    }
    /**
     * @returns {WSpace}
     */
    space() {
        const ret = wasm.wbilinearform_space(this.__wbg_ptr);
        return WSpace.__wrap(ret);
    }
    /**
     * @returns {WBilinearForm}
     */
    symmetricPart() {
        const ret = wasm.wbilinearform_symmetricPart(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBilinearForm.__wrap(ret[0]);
    }
    /**
     * @param {number} factor
     * @returns {WBilinearForm}
     */
    times(factor) {
        const ret = wasm.wbilinearform_times(this.__wbg_ptr, factor);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBilinearForm.__wrap(ret[0]);
    }
    /**
     * @returns {WBivector}
     */
    toBivector() {
        const ret = wasm.wbilinearform_toBivector(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBivector.__wrap(ret[0]);
    }
    /**
     * @returns {WSpaceOutermorphism}
     */
    toOperator() {
        const ret = wasm.wbilinearform_toOperator(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * @returns {WSpace}
     */
    toQuadraticSpace() {
        const ret = wasm.wbilinearform_toQuadraticSpace(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpace.__wrap(ret[0]);
    }
    /**
     * @returns {WBilinearForm}
     */
    transpose() {
        const ret = wasm.wbilinearform_transpose(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBilinearForm.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WBilinearForm.prototype[Symbol.dispose] = WBilinearForm.prototype.free;

export class WBivector {
    static __wrap(ptr) {
        const obj = Object.create(WBivector.prototype);
        obj.__wbg_ptr = ptr;
        WBivectorFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    static __unwrap(jsValue) {
        if (!(jsValue instanceof WBivector)) {
            return 0;
        }
        return jsValue.__destroy_into_raw();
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
     * @returns {WBivector}
     */
    copy() {
        const ret = wasm.wbivector_copy(this.__wbg_ptr);
        return WBivector.__wrap(ret);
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
 * A bivector with its rates.
 */
export class WBivectorTangent {
    static __wrap(ptr) {
        const obj = Object.create(WBivectorTangent.prototype);
        obj.__wbg_ptr = ptr;
        WBivectorTangentFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WBivectorTangentFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wbivectortangent_free(ptr, 0);
    }
    /**
     * @param {WBivectorTangent} o
     * @returns {WBivectorTangent}
     */
    add(o) {
        _assertClass(o, WBivectorTangent);
        const ret = wasm.wbivectortangent_add(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBivectorTangent.__wrap(ret[0]);
    }
    /**
     * @returns {WSimilitudeTangent}
     */
    cayley() {
        const ret = wasm.wbivectortangent_cayley(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitudeTangent.__wrap(ret[0]);
    }
    /**
     * @param {number} i
     * @param {number} j
     * @returns {WScalarJet}
     */
    coefficient(i, j) {
        const ret = wasm.wbivectortangent_coefficient(this.__wbg_ptr, i, j);
        return WScalarJet.__wrap(ret);
    }
    /**
     * @param {WBivectorTangent} o
     * @returns {WBivectorTangent}
     */
    commutator(o) {
        _assertClass(o, WBivectorTangent);
        const ret = wasm.wbivectortangent_commutator(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBivectorTangent.__wrap(ret[0]);
    }
    /**
     * @param {WBivector} value
     * @param {number} count
     * @returns {WBivectorTangent}
     */
    static constant(value, count) {
        _assertClass(value, WBivector);
        const ret = wasm.wbivectortangent_constant(value.__wbg_ptr, count);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBivectorTangent.__wrap(ret[0]);
    }
    /**
     * @returns {WBivectorTangent}
     */
    copy() {
        const ret = wasm.wbivectortangent_copy(this.__wbg_ptr);
        return WBivectorTangent.__wrap(ret);
    }
    /**
     * The number of directions.
     * @returns {number}
     */
    get count() {
        const ret = wasm.wbivectortangent_count(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @param {WScalarJet} s
     * @returns {WBivectorTangent}
     */
    divide(s) {
        _assertClass(s, WScalarJet);
        const ret = wasm.wbivectortangent_divide(this.__wbg_ptr, s.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBivectorTangent.__wrap(ret[0]);
    }
    /**
     * @returns {WSimilitudeTangent}
     */
    exp() {
        const ret = wasm.wbivectortangent_exp(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitudeTangent.__wrap(ret[0]);
    }
    /**
     * @param {WBivector} value
     * @param {Float64Array | number[]} derivatives
     * @param {boolean} euclidean
     * @returns {Float64Array}
     */
    static gradientFrom(value, derivatives, euclidean) {
        _assertClass(value, WBivector);
        const val2 = +euclidean;
        const ptr0 = passArrayF64ToWasm0(derivatives, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wbivectortangent_gradientFrom(value.__wbg_ptr, ptr0, len0, val2);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v3 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v3;
    }
    /**
     * @param {WBivectorTangent} o
     * @returns {WScalarJet}
     */
    innerProduct(o) {
        _assertClass(o, WBivectorTangent);
        const ret = wasm.wbivectortangent_innerProduct(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WScalarJet.__wrap(ret[0]);
    }
    /**
     * @param {WVectorTangent} v
     * @returns {WVectorTangent}
     */
    leftContractionWithVector(v) {
        _assertClass(v, WVectorTangent);
        const ret = wasm.wbivectortangent_leftContractionWithVector(this.__wbg_ptr, v.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WVectorTangent.__wrap(ret[0]);
    }
    /**
     * @param {WSimilitudeTangent} s
     * @returns {WBivectorTangent}
     */
    mapUsingSimilitude(s) {
        _assertClass(s, WSimilitudeTangent);
        const ret = wasm.wbivectortangent_mapUsingSimilitude(this.__wbg_ptr, s.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBivectorTangent.__wrap(ret[0]);
    }
    /**
     * @returns {WScalarJet}
     */
    normSquared() {
        const ret = wasm.wbivectortangent_normSquared(this.__wbg_ptr);
        return WScalarJet.__wrap(ret);
    }
    /**
     * @param {number} k
     * @returns {Float64Array}
     */
    rate(k) {
        const ret = wasm.wbivectortangent_rate(this.__wbg_ptr, k);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {WVectorTangent} v
     * @returns {WVectorTangent}
     */
    rightContractionWithVector(v) {
        _assertClass(v, WVectorTangent);
        const ret = wasm.wbivectortangent_rightContractionWithVector(this.__wbg_ptr, v.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WVectorTangent.__wrap(ret[0]);
    }
    /**
     * @param {WBivectorTangent} o
     * @returns {WBivectorTangent}
     */
    subtract(o) {
        _assertClass(o, WBivectorTangent);
        const ret = wasm.wbivectortangent_subtract(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBivectorTangent.__wrap(ret[0]);
    }
    /**
     * @param {WScalarJet} s
     * @returns {WBivectorTangent}
     */
    times(s) {
        _assertClass(s, WScalarJet);
        const ret = wasm.wbivectortangent_times(this.__wbg_ptr, s.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBivectorTangent.__wrap(ret[0]);
    }
    /**
     * @returns {WBivector}
     */
    value() {
        const ret = wasm.wbivectortangent_value(this.__wbg_ptr);
        return WBivector.__wrap(ret);
    }
    /**
     * @param {WBivector} value
     * @param {Float64Array | number[]} rates
     * @returns {WBivectorTangent}
     */
    static withRates(value, rates) {
        _assertClass(value, WBivector);
        const ptr0 = passArrayF64ToWasm0(rates, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wbivectortangent_withRates(value.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBivectorTangent.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WBivectorTangent.prototype[Symbol.dispose] = WBivectorTangent.prototype.free;

/**
 * The parts of a Lorentz transformation for an observer.
 */
export class WBoostAndRotation {
    static __wrap(ptr) {
        const obj = Object.create(WBoostAndRotation.prototype);
        obj.__wbg_ptr = ptr;
        WBoostAndRotationFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WBoostAndRotationFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wboostandrotation_free(ptr, 0);
    }
    /**
     * @returns {WBivector}
     */
    bivector() {
        const ret = wasm.wboostandrotation_bivector(this.__wbg_ptr);
        return WBivector.__wrap(ret);
    }
    /**
     * @returns {WSpaceOutermorphism}
     */
    boost() {
        const ret = wasm.wboostandrotation_boost(this.__wbg_ptr);
        return WSpaceOutermorphism.__wrap(ret);
    }
    /**
     * @returns {Float64Array}
     */
    observer() {
        const ret = wasm.wboostandrotation_observer(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {number}
     */
    get rapidity() {
        const ret = wasm.wboostandrotation_rapidity(this.__wbg_ptr);
        return ret;
    }
    /**
     * @returns {WSpaceOutermorphism}
     */
    rotation() {
        const ret = wasm.wboostandrotation_rotation(this.__wbg_ptr);
        return WSpaceOutermorphism.__wrap(ret);
    }
    /**
     * @returns {Float64Array}
     */
    velocity() {
        const ret = wasm.wboostandrotation_velocity(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
}
if (Symbol.dispose) WBoostAndRotation.prototype[Symbol.dispose] = WBoostAndRotation.prototype.free;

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
 * A covariance, stored as a square root, and directions about which nothing is known.
 */
export class WCovariance {
    static __wrap(ptr) {
        const obj = Object.create(WCovariance.prototype);
        obj.__wbg_ptr = ptr;
        WCovarianceFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    static __unwrap(jsValue) {
        if (!(jsValue instanceof WCovariance)) {
            return 0;
        }
        return jsValue.__destroy_into_raw();
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WCovarianceFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wcovariance_free(ptr, 0);
    }
    /**
     * @param {Uint32Array | number[]} indices
     * @returns {WCovariance}
     */
    block(indices) {
        const ptr0 = passArray32ToWasm0(indices, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wcovariance_block(this.__wbg_ptr, ptr0, len0);
        return WCovariance.__wrap(ret);
    }
    /**
     * The coefficients of Takagi's factorisation for a covariance of (Re z, Im z): zero for a proper signal.
     * @returns {Float64Array}
     */
    circularityCoefficients() {
        const ret = wasm.wcovariance_circularityCoefficients(this.__wbg_ptr);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {WCovariance}
     */
    copy() {
        const ret = wasm.wcovariance_copy(this.__wbg_ptr);
        return WCovariance.__wrap(ret);
    }
    /**
     * @returns {Float64Array}
     */
    deviations() {
        const ret = wasm.wcovariance_deviations(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {number}
     */
    get dimension() {
        const ret = wasm.wcovariance_dimension(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * The Riemannian distance of two covariances.
     * @param {WCovariance} o
     * @returns {number}
     */
    distance(o) {
        _assertClass(o, WCovariance);
        const ret = wasm.wcovariance_distance(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * @param {WSubspace} blade
     * @returns {WCovariance}
     */
    static fromBlade(blade) {
        _assertClass(blade, WSubspace);
        const ret = wasm.wcovariance_fromBlade(blade.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WCovariance.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} deviations
     * @returns {WCovariance}
     */
    static fromDeviations(deviations) {
        const ptr0 = passArrayF64ToWasm0(deviations, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wcovariance_fromDeviations(ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WCovariance.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} p
     * @param {number} n
     * @returns {WCovariance}
     */
    static fromMatrix(p, n) {
        const val2 = +n;
        const ptr0 = passArrayF64ToWasm0(p, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wcovariance_fromMatrix(ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WCovariance.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} root
     * @param {number} n
     * @param {number} k
     * @returns {WCovariance}
     */
    static fromRoot(root, n, k) {
        const val2 = +n;
        const val3 = +k;
        const ptr0 = passArrayF64ToWasm0(root, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wcovariance_fromRoot(ptr0, len0, val2, val3);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WCovariance.__wrap(ret[0]);
    }
    /**
     * @returns {boolean}
     */
    isFinite() {
        const ret = wasm.wcovariance_isFinite(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * The blocks one after the other, for independent quantities.
     * @param {WCovariance[]} parts
     * @returns {WCovariance}
     */
    static join(parts) {
        const ptr0 = passArrayJsValueToWasm0(parts, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wcovariance_join(ptr0, len0);
        return WCovariance.__wrap(ret);
    }
    /**
     * @param {Float64Array | number[]} f
     * @param {number} r
     * @returns {WCovariance}
     */
    map(f, r) {
        const val2 = +r;
        const ptr0 = passArrayF64ToWasm0(f, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wcovariance_map(this.__wbg_ptr, ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WCovariance.__wrap(ret[0]);
    }
    /**
     * @returns {Float64Array}
     */
    matrix() {
        const ret = wasm.wcovariance_matrix(this.__wbg_ptr);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {Float64Array | number[]} error
     * @returns {number}
     */
    normalizedSquare(error) {
        const ptr0 = passArrayF64ToWasm0(error, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wcovariance_normalizedSquare(this.__wbg_ptr, ptr0, len0);
        return ret;
    }
    /**
     * @param {WCovariance} o
     * @returns {WCovariance}
     */
    plus(o) {
        _assertClass(o, WCovariance);
        const ret = wasm.wcovariance_plus(this.__wbg_ptr, o.__wbg_ptr);
        return WCovariance.__wrap(ret);
    }
    /**
     * @returns {Float64Array}
     */
    root() {
        const ret = wasm.wcovariance_root(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * The covariance as a Lagrangian blade.
     * @returns {WSubspace}
     */
    toBlade() {
        const ret = wasm.wcovariance_toBlade(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @returns {Float64Array}
     */
    unknownDirections() {
        const ret = wasm.wcovariance_unknownDirections(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * Nothing is known in the directions of the columns, and the rest is exact.
     * @param {Float64Array | number[]} directions
     * @param {number} n
     * @param {number} k
     * @returns {WCovariance}
     */
    static unknownIn(directions, n, k) {
        const val2 = +n;
        const val3 = +k;
        const ptr0 = passArrayF64ToWasm0(directions, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wcovariance_unknownIn(ptr0, len0, val2, val3);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WCovariance.__wrap(ret[0]);
    }
    /**
     * Nothing is known.
     * @param {number} n
     * @returns {WCovariance}
     */
    static unknown(n) {
        const ret = wasm.wcovariance_unknown(n);
        return WCovariance.__wrap(ret);
    }
    /**
     * @param {number} n
     * @returns {WCovariance}
     */
    static zero(n) {
        const ret = wasm.wcovariance_zero(n);
        return WCovariance.__wrap(ret);
    }
}
if (Symbol.dispose) WCovariance.prototype[Symbol.dispose] = WCovariance.prototype.free;

/**
 * An alternating form at every point.
 */
export class WDifferentialForm {
    static __wrap(ptr) {
        const obj = Object.create(WDifferentialForm.prototype);
        obj.__wbg_ptr = ptr;
        WDifferentialFormFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WDifferentialFormFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wdifferentialform_free(ptr, 0);
    }
    /**
     * @param {WDifferentialForm} other
     * @returns {WDifferentialForm}
     */
    add(other) {
        _assertClass(other, WDifferentialForm);
        const ret = wasm.wdifferentialform_add(this.__wbg_ptr, other.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WDifferentialForm.__wrap(ret[0]);
    }
    /**
     * @returns {WAlgebra}
     */
    algebra() {
        const ret = wasm.wdifferentialform_algebra(this.__wbg_ptr);
        return WAlgebra.__wrap(ret);
    }
    /**
     * @param {WMultivector} x
     * @returns {WAlternatingForm}
     */
    at(x) {
        _assertClass(x, WMultivector);
        const ret = wasm.wdifferentialform_at(this.__wbg_ptr, x.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WAlternatingForm.__wrap(ret[0]);
    }
    /**
     * @returns {WDifferentialForm}
     */
    codifferential() {
        const ret = wasm.wdifferentialform_codifferential(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WDifferentialForm.__wrap(ret[0]);
    }
    /**
     * @param {WMultivectorJet} x
     * @returns {WMultivectorJet}
     */
    components(x) {
        _assertClass(x, WMultivectorJet);
        const ret = wasm.wdifferentialform_components(this.__wbg_ptr, x.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivectorJet.__wrap(ret[0]);
    }
    /**
     * @param {WAlternatingForm} form
     * @returns {WDifferentialForm}
     */
    static constant(form) {
        _assertClass(form, WAlternatingForm);
        const ret = wasm.wdifferentialform_constant(form.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WDifferentialForm.__wrap(ret[0]);
    }
    /**
     * @returns {number}
     */
    get degree() {
        const ret = wasm.wdifferentialform_degree(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @returns {WDifferentialForm}
     */
    exteriorDerivative() {
        const ret = wasm.wdifferentialform_exteriorDerivative(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WDifferentialForm.__wrap(ret[0]);
    }
    /**
     * The multivector field of the form, at a point with derivatives.
     * @param {WMultivectorJet} x
     * @returns {WMultivectorJet}
     */
    field(x) {
        _assertClass(x, WMultivectorJet);
        const ret = wasm.wdifferentialform_field(this.__wbg_ptr, x.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivectorJet.__wrap(ret[0]);
    }
    /**
     * @param {WAlgebra} ga
     * @param {Function} f
     * @returns {WDifferentialForm}
     */
    static flux(ga, f) {
        _assertClass(ga, WAlgebra);
        const ret = wasm.wdifferentialform_flux(ga.__wbg_ptr, f);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WDifferentialForm.__wrap(ret[0]);
    }
    /**
     * @param {WAlgebra} ga
     * @param {number} degree
     * @param {Function} f
     * @returns {WDifferentialForm}
     */
    static fromField(ga, degree, f) {
        _assertClass(ga, WAlgebra);
        const ret = wasm.wdifferentialform_fromField(ga.__wbg_ptr, degree, f);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WDifferentialForm.__wrap(ret[0]);
    }
    /**
     * The functions of this class get a `WMultivectorJet` and return one.
     * @param {WAlgebra} ga
     * @param {number} degree
     * @param {Function} f
     * @returns {WDifferentialForm}
     */
    static fromFunction(ga, degree, f) {
        _assertClass(ga, WAlgebra);
        const ret = wasm.wdifferentialform_fromFunction(ga.__wbg_ptr, degree, f);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WDifferentialForm.__wrap(ret[0]);
    }
    /**
     * @returns {WDifferentialForm}
     */
    hodgeDual() {
        const ret = wasm.wdifferentialform_hodgeDual(this.__wbg_ptr);
        return WDifferentialForm.__wrap(ret);
    }
    /**
     * @param {WIntegrationDomain} domain
     * @param {number} relative
     * @param {number} absolute
     * @param {Uint32Array | number[]} orders
     * @param {number} limit
     * @returns {WIntegralEstimate}
     */
    integrateAdaptive(domain, relative, absolute, orders, limit) {
        _assertClass(domain, WIntegrationDomain);
        const val2 = +relative;
        const val3 = +absolute;
        const val4 = +limit;
        const ptr0 = passArray32ToWasm0(orders, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wdifferentialform_integrateAdaptive(this.__wbg_ptr, domain.__wbg_ptr, val2, val3, ptr0, len0, val4);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WIntegralEstimate.__wrap(ret[0]);
    }
    /**
     * @param {WIntegrationDomain} domain
     * @param {Uint32Array | number[]} orders
     * @returns {number}
     */
    integrate(domain, orders) {
        _assertClass(domain, WIntegrationDomain);
        const ptr0 = passArray32ToWasm0(orders, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wdifferentialform_integrate(this.__wbg_ptr, domain.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * @param {Function} f
     * @returns {WDifferentialForm}
     */
    interior(f) {
        const ret = wasm.wdifferentialform_interior(this.__wbg_ptr, f);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WDifferentialForm.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} coordinates
     * @param {number} tolerance
     * @returns {boolean}
     */
    isClosed(coordinates, tolerance) {
        const val2 = +tolerance;
        const ptr0 = passArrayF64ToWasm0(coordinates, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wdifferentialform_isClosed(this.__wbg_ptr, ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0] !== 0;
    }
    /**
     * @returns {WDifferentialForm}
     */
    laplacian() {
        const ret = wasm.wdifferentialform_laplacian(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WDifferentialForm.__wrap(ret[0]);
    }
    /**
     * @param {WMultivector} center
     * @param {number} order
     * @returns {WDifferentialForm}
     */
    potential(center, order) {
        _assertClass(center, WMultivector);
        const ret = wasm.wdifferentialform_potential(this.__wbg_ptr, center.__wbg_ptr, order);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WDifferentialForm.__wrap(ret[0]);
    }
    /**
     * @param {Function} map
     * @param {WAlgebra} ga
     * @returns {WDifferentialForm}
     */
    pullBack(map, ga) {
        _assertClass(ga, WAlgebra);
        const ret = wasm.wdifferentialform_pullBack(this.__wbg_ptr, map, ga.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WDifferentialForm.__wrap(ret[0]);
    }
    /**
     * @param {number} factor
     * @returns {WDifferentialForm}
     */
    times(factor) {
        const ret = wasm.wdifferentialform_times(this.__wbg_ptr, factor);
        return WDifferentialForm.__wrap(ret);
    }
    /**
     * @param {WDifferentialForm} other
     * @returns {WDifferentialForm}
     */
    wedge(other) {
        _assertClass(other, WDifferentialForm);
        const ret = wasm.wdifferentialform_wedge(this.__wbg_ptr, other.__wbg_ptr);
        return WDifferentialForm.__wrap(ret);
    }
}
if (Symbol.dispose) WDifferentialForm.prototype[Symbol.dispose] = WDifferentialForm.prototype.free;

/**
 * One update and one prediction of a system that does not change, as a symplectic matrix.
 */
export class WFilterStep {
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WFilterStepFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wfilterstep_free(ptr, 0);
    }
    /**
     * The blade of the covariance after some steps.
     * @param {WSubspace} blade
     * @param {number} count
     * @returns {WSubspace}
     */
    apply(blade, count) {
        _assertClass(blade, WSubspace);
        const ret = wasm.wfilterstep_apply(this.__wbg_ptr, blade.__wbg_ptr, count);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} f
     * @param {number} n
     * @param {WNoise} noise
     * @param {Float64Array | number[]} h
     * @param {number} m
     * @param {WNoise} measurement_noise
     */
    constructor(f, n, noise, h, m, measurement_noise) {
        _assertClass(noise, WNoise);
        _assertClass(measurement_noise, WNoise);
        const val3 = +n;
        const val4 = +m;
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArrayF64ToWasm0(f, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(h, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wfilterstep_new(ptr0, len0, val3, noise.__wbg_ptr, ptr1, len1, val4, measurement_noise.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        this.__wbg_ptr = ret[0];
        WFilterStepFinalization.register(this, this.__wbg_ptr, this);
        return this;
    }
    /**
     * @returns {WSteadyState}
     */
    steadyState() {
        const ret = wasm.wfilterstep_steadyState(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSteadyState.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WFilterStep.prototype[Symbol.dispose] = WFilterStep.prototype.free;

/**
 * The place where a filter leaves what `fitNoise` needs.
 */
export class WFitReport {
    static __wrap(ptr) {
        const obj = Object.create(WFitReport.prototype);
        obj.__wbg_ptr = ptr;
        WFitReportFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WFitReportFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wfitreport_free(ptr, 0);
    }
}
if (Symbol.dispose) WFitReport.prototype[Symbol.dispose] = WFitReport.prototype.free;

/**
 * A state with a covariance.
 */
export class WGaussian {
    static __wrap(ptr) {
        const obj = Object.create(WGaussian.prototype);
        obj.__wbg_ptr = ptr;
        WGaussianFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WGaussianFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wgaussian_free(ptr, 0);
    }
    /**
     * @returns {WCovariance}
     */
    covariance() {
        const ret = wasm.wgaussian_covariance(this.__wbg_ptr);
        return WCovariance.__wrap(ret);
    }
    /**
     * @param {WStates} to
     * @param {Function} f
     * @param {WNoise} noise
     * @param {number} order
     * @returns {WGaussian}
     */
    mapQuadrature(to, f, noise, order) {
        _assertClass(to, WStates);
        _assertClass(noise, WNoise);
        const ret = wasm.wgaussian_mapQuadrature(this.__wbg_ptr, to.__wbg_ptr, f, noise.__wbg_ptr, order);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WGaussian.__wrap(ret[0]);
    }
    /**
     * @param {WStates} to
     * @param {Function} f
     * @param {WNoise} noise
     * @returns {WGaussian}
     */
    mapUnscented(to, f, noise) {
        _assertClass(to, WStates);
        _assertClass(noise, WNoise);
        const ret = wasm.wgaussian_mapUnscented(this.__wbg_ptr, to.__wbg_ptr, f, noise.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WGaussian.__wrap(ret[0]);
    }
    /**
     * The image under a function of tangents.
     * @param {WStates} to
     * @param {Function} f
     * @param {WNoise} noise
     * @returns {WGaussian}
     */
    map(to, f, noise) {
        _assertClass(to, WStates);
        _assertClass(noise, WNoise);
        const ret = wasm.wgaussian_map(this.__wbg_ptr, to.__wbg_ptr, f, noise.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WGaussian.__wrap(ret[0]);
    }
    /**
     * @returns {WState}
     */
    mean() {
        const ret = wasm.wgaussian_mean(this.__wbg_ptr);
        return WState.__wrap(ret);
    }
    /**
     * @param {WStates} states
     * @param {WState} mean
     * @param {WNoise} covariance
     */
    constructor(states, mean, covariance) {
        _assertClass(states, WStates);
        _assertClass(mean, WState);
        _assertClass(covariance, WNoise);
        const ret = wasm.wgaussian_new(states.__wbg_ptr, mean.__wbg_ptr, covariance.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        this.__wbg_ptr = ret[0];
        WGaussianFinalization.register(this, this.__wbg_ptr, this);
        return this;
    }
    /**
     * @param {WState} x
     * @returns {number}
     */
    normalizedErrorSquared(x) {
        _assertClass(x, WState);
        const ret = wasm.wgaussian_normalizedErrorSquared(this.__wbg_ptr, x.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * @param {number} seed
     * @param {number} count
     * @returns {WState[]}
     */
    sample(seed, count) {
        const ret = wasm.wgaussian_sample(this.__wbg_ptr, seed, count);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayJsValueFromWasm0(ret[0], ret[1]);
        wasm.__wbindgen_free(ret[0], ret[1] * 4, 4);
        return v1;
    }
    /**
     * @returns {WStates}
     */
    states() {
        const ret = wasm.wgaussian_states(this.__wbg_ptr);
        return WStates.__wrap(ret);
    }
}
if (Symbol.dispose) WGaussian.prototype[Symbol.dispose] = WGaussian.prototype.free;

/**
 * The encoders and decoders of PGA and CGA for objects with rates.
 */
export class WGeometryCalculus {
    static __wrap(ptr) {
        const obj = Object.create(WGeometryCalculus.prototype);
        obj.__wbg_ptr = ptr;
        WGeometryCalculusFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WGeometryCalculusFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wgeometrycalculus_free(ptr, 0);
    }
    /**
     * @param {WCga} space
     * @param {number} count
     * @returns {WGeometryCalculus}
     */
    static cga(space, count) {
        _assertClass(space, WCga);
        const ret = wasm.wgeometrycalculus_cga(space.__wbg_ptr, count);
        return WGeometryCalculus.__wrap(ret);
    }
    /**
     * The position of a point.
     * @param {WSubspaceTangent} p
     * @returns {WVectorTangent}
     */
    decodePoint(p) {
        _assertClass(p, WSubspaceTangent);
        const ret = wasm.wgeometrycalculus_decodePoint(this.__wbg_ptr, p.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WVectorTangent.__wrap(ret[0]);
    }
    /**
     * A versor of the rotations of the Euclidean space as a versor of the model.
     * @param {WSimilitudeTangent} r
     * @returns {WSimilitudeTangent}
     */
    euclideanRotation(r) {
        _assertClass(r, WSimilitudeTangent);
        const ret = wasm.wgeometrycalculus_euclideanRotation(this.__wbg_ptr, r.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitudeTangent.__wrap(ret[0]);
    }
    /**
     * The distance of a point from a flat of a conformal space.
     * @param {WSubspaceTangent} flat
     * @param {WVectorTangent} point
     * @returns {WScalarJet}
     */
    flatDistanceToPoint(flat, point) {
        _assertClass(flat, WSubspaceTangent);
        _assertClass(point, WVectorTangent);
        const ret = wasm.wgeometrycalculus_flatDistanceToPoint(this.__wbg_ptr, flat.__wbg_ptr, point.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WScalarJet.__wrap(ret[0]);
    }
    /**
     * The hyper-sphere as the dual vector `P(c) − r² ∞ / 2`.
     * @param {WVectorTangent} center
     * @param {WScalarJet} squared_radius
     * @returns {WSubspaceTangent}
     */
    ipnsHyperSphere(center, squared_radius) {
        _assertClass(center, WVectorTangent);
        _assertClass(squared_radius, WScalarJet);
        const ret = wasm.wgeometrycalculus_ipnsHyperSphere(this.__wbg_ptr, center.__wbg_ptr, squared_radius.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspaceTangent.__wrap(ret[0]);
    }
    /**
     * @param {WPga} space
     * @param {number} count
     * @returns {WGeometryCalculus}
     */
    static pga(space, count) {
        _assertClass(space, WPga);
        const ret = wasm.wgeometrycalculus_pga(space.__wbg_ptr, count);
        return WGeometryCalculus.__wrap(ret);
    }
    /**
     * @param {WVectorTangent} x
     * @returns {WSubspaceTangent}
     */
    point(x) {
        _assertClass(x, WVectorTangent);
        const ret = wasm.wgeometrycalculus_point(this.__wbg_ptr, x.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspaceTangent.__wrap(ret[0]);
    }
    /**
     * @param {WVectorTangent} point
     * @param {WVectorTangent} axis
     * @param {WScalarJet} angle
     * @returns {WSimilitudeTangent}
     */
    rotationAroundAxis3D(point, axis, angle) {
        _assertClass(point, WVectorTangent);
        _assertClass(axis, WVectorTangent);
        _assertClass(angle, WScalarJet);
        const ret = wasm.wgeometrycalculus_rotationAroundAxis3D(this.__wbg_ptr, point.__wbg_ptr, axis.__wbg_ptr, angle.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitudeTangent.__wrap(ret[0]);
    }
    /**
     * @param {WVectorTangent} point
     * @param {WScalarJet} angle
     * @returns {WSimilitudeTangent}
     */
    rotationAroundPoint2D(point, angle) {
        _assertClass(point, WVectorTangent);
        _assertClass(angle, WScalarJet);
        const ret = wasm.wgeometrycalculus_rotationAroundPoint2D(this.__wbg_ptr, point.__wbg_ptr, angle.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitudeTangent.__wrap(ret[0]);
    }
    /**
     * The center of a round blade.
     * @param {WSubspaceTangent} round
     * @returns {WVectorTangent}
     */
    roundCenter(round) {
        _assertClass(round, WSubspaceTangent);
        const ret = wasm.wgeometrycalculus_roundCenter(this.__wbg_ptr, round.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WVectorTangent.__wrap(ret[0]);
    }
    /**
     * @param {WSubspaceTangent} round
     * @returns {WScalarJet}
     */
    roundSquaredRadius(round) {
        _assertClass(round, WSubspaceTangent);
        const ret = wasm.wgeometrycalculus_roundSquaredRadius(this.__wbg_ptr, round.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WScalarJet.__wrap(ret[0]);
    }
    /**
     * The dilation about a point.
     * @param {WVectorTangent} center
     * @param {WScalarJet} factor
     * @returns {WSimilitudeTangent}
     */
    scaling(center, factor) {
        _assertClass(center, WVectorTangent);
        _assertClass(factor, WScalarJet);
        const ret = wasm.wgeometrycalculus_scaling(this.__wbg_ptr, center.__wbg_ptr, factor.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitudeTangent.__wrap(ret[0]);
    }
    /**
     * The center of a dual sphere. Its squared radius is the result of `sphereSquaredRadius`.
     * @param {WSubspaceTangent} sphere
     * @returns {WVectorTangent}
     */
    sphereCenter(sphere) {
        _assertClass(sphere, WSubspaceTangent);
        const ret = wasm.wgeometrycalculus_sphereCenter(this.__wbg_ptr, sphere.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WVectorTangent.__wrap(ret[0]);
    }
    /**
     * @param {WSubspaceTangent} sphere
     * @returns {WScalarJet}
     */
    sphereSquaredRadius(sphere) {
        _assertClass(sphere, WSubspaceTangent);
        const ret = wasm.wgeometrycalculus_sphereSquaredRadius(this.__wbg_ptr, sphere.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WScalarJet.__wrap(ret[0]);
    }
    /**
     * @param {WVectorTangent} a
     * @returns {WSimilitudeTangent}
     */
    translation(a) {
        _assertClass(a, WVectorTangent);
        const ret = wasm.wgeometrycalculus_translation(this.__wbg_ptr, a.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitudeTangent.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WGeometryCalculus.prototype[Symbol.dispose] = WGeometryCalculus.prototype.free;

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
 * The filter for a body with an inertial sensor: attitude, velocity, position, and the biases of the sensor.
 */
export class WInertialFilter {
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WInertialFilterFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_winertialfilter_free(ptr, 0);
    }
    /**
     * @param {Float64Array | number[]} seen
     * @param {WNoise} noise
     * @returns {number}
     */
    addLandmark(seen, noise) {
        _assertClass(noise, WNoise);
        const ptr0 = passArrayF64ToWasm0(seen, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.winertialfilter_addLandmark(this.__wbg_ptr, ptr0, len0, noise.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0] >>> 0;
    }
    /**
     * @returns {Float64Array}
     */
    biases() {
        const ret = wasm.winertialfilter_biases(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {WCovariance}
     */
    covariance() {
        const ret = wasm.winertialfilter_covariance(this.__wbg_ptr);
        return WCovariance.__wrap(ret);
    }
    /**
     * The landmarks, packed.
     * @returns {Float64Array}
     */
    landmarks() {
        const ret = wasm.winertialfilter_landmarks(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {number}
     */
    get logLikelihood() {
        const ret = wasm.winertialfilter_logLikelihood(this.__wbg_ptr);
        return ret;
    }
    /**
     * `covariance` belongs to the nine coordinates of attitude, velocity and position with components along the axes of the body.
     * @param {Float64Array | number[]} rotation
     * @param {Float64Array | number[]} velocity
     * @param {Float64Array | number[]} position
     * @param {WNoise} covariance
     * @param {Float64Array | number[]} biases
     * @param {WNoise} bias_covariance
     * @param {Float64Array | number[]} gravity
     * @param {string} mode
     * @param {Float64Array | number[] | null | undefined} outliers
     * @param {boolean} history
     * @param {boolean} coning
     */
    constructor(rotation, velocity, position, covariance, biases, bias_covariance, gravity, mode, outliers, history, coning) {
        _assertClass(covariance, WNoise);
        _assertClass(bias_covariance, WNoise);
        const val8 = +history;
        const val9 = +coning;
        let ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3, ptr4, len4, ptr5, len5, ptr6, len6;
        try {
            ptr0 = passArrayF64ToWasm0(rotation, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(velocity, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = passArrayF64ToWasm0(position, wasm.__wbindgen_malloc);
            len2 = WASM_VECTOR_LEN;
            ptr3 = passArrayF64ToWasm0(biases, wasm.__wbindgen_malloc);
            len3 = WASM_VECTOR_LEN;
            ptr4 = passArrayF64ToWasm0(gravity, wasm.__wbindgen_malloc);
            len4 = WASM_VECTOR_LEN;
            ptr5 = passStringToWasm0(mode, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len5 = WASM_VECTOR_LEN;
            ptr6 = isLikeNone(outliers) ? 0 : passArrayF64ToWasm0(outliers, wasm.__wbindgen_malloc);
            len6 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr6) { wasm.__wbindgen_free(ptr6, len6 * 8, 8); }
            if (ptr5) { wasm.__wbindgen_free(ptr5, len5 * 1, 1); }
            if (ptr4) { wasm.__wbindgen_free(ptr4, len4 * 8, 8); }
            if (ptr3) { wasm.__wbindgen_free(ptr3, len3 * 8, 8); }
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 8, 8); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.winertialfilter_new(ptr0, len0, ptr1, len1, ptr2, len2, covariance.__wbg_ptr, ptr3, len3, bias_covariance.__wbg_ptr, ptr4, len4, ptr5, len5, ptr6, len6, val8, val9);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        this.__wbg_ptr = ret[0];
        WInertialFilterFinalization.register(this, this.__wbg_ptr, this);
        return this;
    }
    /**
     * @returns {Float64Array}
     */
    position() {
        const ret = wasm.winertialfilter_position(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * A step with the measured angular velocity and acceleration.
     * @param {Float64Array | number[]} angular_velocity
     * @param {Float64Array | number[]} acceleration
     * @param {number} time
     * @param {WNoise} noise
     * @param {WNoise} bias_noise
     */
    predict(angular_velocity, acceleration, time, noise, bias_noise) {
        _assertClass(noise, WNoise);
        _assertClass(bias_noise, WNoise);
        const val3 = +time;
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArrayF64ToWasm0(angular_velocity, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(acceleration, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.winertialfilter_predict(this.__wbg_ptr, ptr0, len0, ptr1, len1, val3, noise.__wbg_ptr, bias_noise.__wbg_ptr);
        if (ret[1]) {
            throw takeFromExternrefTable0(ret[0]);
        }
    }
    /**
     * The attitude by rows.
     * @returns {Float64Array}
     */
    rotation() {
        const ret = wasm.winertialfilter_rotation(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {WFitReport} report
     */
    tell(report) {
        _assertClass(report, WFitReport);
        wasm.winertialfilter_tell(this.__wbg_ptr, report.__wbg_ptr);
    }
    /**
     * Known directions of the world as the body sees them, packed.
     * @param {Float64Array | number[]} directions
     * @param {Float64Array | number[]} measured
     * @param {WNoise} noise
     * @returns {WUpdateResult}
     */
    updateDirections(directions, measured, noise) {
        _assertClass(noise, WNoise);
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArrayF64ToWasm0(directions, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(measured, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.winertialfilter_updateDirections(this.__wbg_ptr, ptr0, len0, ptr1, len1, noise.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WUpdateResult.__wrap(ret[0]);
    }
    /**
     * @param {Uint32Array | number[]} indices
     * @param {Float64Array | number[]} measured
     * @param {WNoise} noise
     * @returns {WUpdateResult}
     */
    updateLandmarks(indices, measured, noise) {
        _assertClass(noise, WNoise);
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArray32ToWasm0(indices, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(measured, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 4, 4); }
            throw e;
        }
        const ret = wasm.winertialfilter_updateLandmarks(this.__wbg_ptr, ptr0, len0, ptr1, len1, noise.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WUpdateResult.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} points
     * @param {Float64Array | number[]} measured
     * @param {WNoise} noise
     * @returns {WUpdateResult}
     */
    updatePoints(points, measured, noise) {
        _assertClass(noise, WNoise);
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArrayF64ToWasm0(points, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(measured, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.winertialfilter_updatePoints(this.__wbg_ptr, ptr0, len0, ptr1, len1, noise.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WUpdateResult.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} value
     * @param {WNoise} noise
     * @param {Float64Array | number[]} offset
     * @returns {WUpdateResult}
     */
    updatePosition(value, noise, offset) {
        _assertClass(noise, WNoise);
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArrayF64ToWasm0(value, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(offset, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.winertialfilter_updatePosition(this.__wbg_ptr, ptr0, len0, noise.__wbg_ptr, ptr1, len1);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WUpdateResult.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} value
     * @param {WNoise} noise
     * @param {string} seen_from
     * @returns {WUpdateResult}
     */
    updateVelocity(value, noise, seen_from) {
        _assertClass(noise, WNoise);
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArrayF64ToWasm0(value, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(seen_from, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.winertialfilter_updateVelocity(this.__wbg_ptr, ptr0, len0, noise.__wbg_ptr, ptr1, len1);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WUpdateResult.__wrap(ret[0]);
    }
    /**
     * The velocity (1) or the position (2) with its covariance in the world.
     * @param {number} index
     * @returns {WVectorEstimate}
     */
    vector(index) {
        const ret = wasm.winertialfilter_vector(this.__wbg_ptr, index);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WVectorEstimate.__wrap(ret[0]);
    }
    /**
     * @returns {Float64Array}
     */
    velocity() {
        const ret = wasm.winertialfilter_velocity(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
}
if (Symbol.dispose) WInertialFilter.prototype[Symbol.dispose] = WInertialFilter.prototype.free;

/**
 * An integral with an estimate of its error.
 */
export class WIntegralEstimate {
    static __wrap(ptr) {
        const obj = Object.create(WIntegralEstimate.prototype);
        obj.__wbg_ptr = ptr;
        WIntegralEstimateFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WIntegralEstimateFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wintegralestimate_free(ptr, 0);
    }
    /**
     * @returns {boolean}
     */
    get converged() {
        const ret = wasm.__wbg_get_wintegralestimate_converged(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {number}
     */
    get error() {
        const ret = wasm.__wbg_get_wintegralestimate_error(this.__wbg_ptr);
        return ret;
    }
    /**
     * @returns {number}
     */
    get evaluations() {
        const ret = wasm.__wbg_get_wintegralestimate_evaluations(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * A number or a `WMultivector`.
     * @returns {any}
     */
    value() {
        const ret = wasm.wintegralestimate_value(this.__wbg_ptr);
        return ret;
    }
}
if (Symbol.dispose) WIntegralEstimate.prototype[Symbol.dispose] = WIntegralEstimate.prototype.free;

/**
 * A sum of oriented curves, surfaces or solids.
 */
export class WIntegrationDomain {
    static __wrap(ptr) {
        const obj = Object.create(WIntegrationDomain.prototype);
        obj.__wbg_ptr = ptr;
        WIntegrationDomainFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WIntegrationDomainFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wintegrationdomain_free(ptr, 0);
    }
    /**
     * @param {WIntegrationDomain} other
     * @returns {WIntegrationDomain}
     */
    add(other) {
        _assertClass(other, WIntegrationDomain);
        const ret = wasm.wintegrationdomain_add(this.__wbg_ptr, other.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WIntegrationDomain.__wrap(ret[0]);
    }
    /**
     * @returns {WIntegrationDomain | undefined}
     */
    boundary() {
        const ret = wasm.wintegrationdomain_boundary(this.__wbg_ptr);
        return ret === 0 ? undefined : WIntegrationDomain.__wrap(ret);
    }
    /**
     * @param {WMultivector} apex
     * @returns {WIntegrationDomain}
     */
    cone(apex) {
        _assertClass(apex, WMultivector);
        const ret = wasm.wintegrationdomain_cone(this.__wbg_ptr, apex.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WIntegrationDomain.__wrap(ret[0]);
    }
    /**
     * @returns {number}
     */
    get count() {
        const ret = wasm.wintegrationdomain_count(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @returns {number}
     */
    get dimension() {
        const ret = wasm.wintegrationdomain_dimension(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @param {Uint32Array | number[]} orders
     * @returns {WMultivector}
     */
    directedMeasure(orders) {
        const ptr0 = passArray32ToWasm0(orders, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wintegrationdomain_directedMeasure(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * The function gets an array of `WScalarJet` and returns a `WMultivectorJet`. `bounds` has two numbers for each coordinate.
     * @param {Function} f
     * @param {Float64Array | number[]} bounds
     * @param {Uint8Array | number[]} periodic
     * @param {boolean} is_simplex
     * @returns {WIntegrationDomain}
     */
    static fromParametrization(f, bounds, periodic, is_simplex) {
        const val3 = +is_simplex;
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArrayF64ToWasm0(bounds, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArray8ToWasm0(periodic, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wintegrationdomain_fromParametrization(f, ptr0, len0, ptr1, len1, val3);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WIntegrationDomain.__wrap(ret[0]);
    }
    /**
     * @param {Function} f
     * @param {number} relative
     * @param {number} absolute
     * @param {Uint32Array | number[]} orders
     * @param {number} limit
     * @returns {WIntegralEstimate}
     */
    integrateAdaptive(f, relative, absolute, orders, limit) {
        const val2 = +relative;
        const val3 = +absolute;
        const val4 = +limit;
        const ptr0 = passArray32ToWasm0(orders, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wintegrationdomain_integrateAdaptive(this.__wbg_ptr, f, val2, val3, ptr0, len0, val4);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WIntegralEstimate.__wrap(ret[0]);
    }
    /**
     * @param {Function} f
     * @param {number} relative
     * @param {number} absolute
     * @param {Uint32Array | number[]} orders
     * @param {number} limit
     * @returns {WIntegralEstimate}
     */
    integrateDirectedAdaptive(f, relative, absolute, orders, limit) {
        const val2 = +relative;
        const val3 = +absolute;
        const val4 = +limit;
        const ptr0 = passArray32ToWasm0(orders, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wintegrationdomain_integrateDirectedAdaptive(this.__wbg_ptr, f, val2, val3, ptr0, len0, val4);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WIntegralEstimate.__wrap(ret[0]);
    }
    /**
     * The function gets an array of the position and the directed measure.
     * @param {Function} f
     * @param {Uint32Array | number[]} orders
     * @returns {any}
     */
    integrateDirected(f, orders) {
        const ptr0 = passArray32ToWasm0(orders, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wintegrationdomain_integrateDirected(this.__wbg_ptr, f, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return takeFromExternrefTable0(ret[0]);
    }
    /**
     * The function gets a position and returns a number or a `WMultivector`.
     * @param {Function} f
     * @param {Uint32Array | number[]} orders
     * @returns {any}
     */
    integrate(f, orders) {
        const ptr0 = passArray32ToWasm0(orders, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wintegrationdomain_integrate(this.__wbg_ptr, f, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return takeFromExternrefTable0(ret[0]);
    }
    /**
     * @param {Uint32Array | number[]} orders
     * @returns {number}
     */
    measure(orders) {
        const ptr0 = passArray32ToWasm0(orders, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wintegrationdomain_measure(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * One point in each row of `points`, and `size` numbers of points for each element.
     * @param {WAlgebra} ga
     * @param {Float64Array | number[]} points
     * @param {number} columns
     * @param {Uint32Array | number[]} simplices
     * @param {number} size
     * @returns {WIntegrationDomain}
     */
    static mesh(ga, points, columns, simplices, size) {
        _assertClass(ga, WAlgebra);
        const val3 = +columns;
        const val4 = +size;
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArrayF64ToWasm0(points, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArray32ToWasm0(simplices, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 4, 4); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wintegrationdomain_mesh(ga.__wbg_ptr, ptr0, len0, val3, ptr1, len1, val4);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WIntegrationDomain.__wrap(ret[0]);
    }
    /**
     * @param {Function | null | undefined} density
     * @param {boolean} signed
     * @param {Uint32Array | number[]} orders
     * @returns {WMoments}
     */
    moments(density, signed, orders) {
        const val2 = +signed;
        const ptr0 = passArray32ToWasm0(orders, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wintegrationdomain_moments(this.__wbg_ptr, isLikeNone(density) ? 0 : addToExternrefTable0(density), val2, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMoments.__wrap(ret[0]);
    }
    /**
     * The parallelepiped with a corner and edges. The first row of the coordinates is the corner.
     * @param {WAlgebra} ga
     * @param {Float64Array | number[]} coordinates
     * @returns {WIntegrationDomain}
     */
    static parallelepiped(ga, coordinates) {
        _assertClass(ga, WAlgebra);
        const ptr0 = passArrayF64ToWasm0(coordinates, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wintegrationdomain_parallelepiped(ga.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WIntegrationDomain.__wrap(ret[0]);
    }
    /**
     * @returns {WIntegrationDomain}
     */
    reversed() {
        const ret = wasm.wintegrationdomain_reversed(this.__wbg_ptr);
        return WIntegrationDomain.__wrap(ret);
    }
}
if (Symbol.dispose) WIntegrationDomain.prototype[Symbol.dispose] = WIntegrationDomain.prototype.free;

/**
 * The Kalman filter for vectors, versors, subspaces and combinations of them.
 */
export class WKalmanFilter {
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WKalmanFilterFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wkalmanfilter_free(ptr, 0);
    }
    /**
     * @returns {WGaussian}
     */
    estimate() {
        const ret = wasm.wkalmanfilter_estimate(this.__wbg_ptr);
        return WGaussian.__wrap(ret);
    }
    /**
     * @returns {number}
     */
    get logLikelihood() {
        const ret = wasm.wkalmanfilter_logLikelihood(this.__wbg_ptr);
        return ret;
    }
    /**
     * @param {WGaussian} start
     * @param {string} mode
     * @param {Float64Array | number[] | null | undefined} outliers
     * @param {boolean} history
     */
    constructor(start, mode, outliers, history) {
        _assertClass(start, WGaussian);
        const val3 = +history;
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(mode, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = isLikeNone(outliers) ? 0 : passArrayF64ToWasm0(outliers, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.wkalmanfilter_new(start.__wbg_ptr, ptr0, len0, ptr1, len1, val3);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        this.__wbg_ptr = ret[0];
        WKalmanFilterFinalization.register(this, this.__wbg_ptr, this);
        return this;
    }
    /**
     * @param {Function} f
     * @param {WNoise} noise
     */
    predictUnscented(f, noise) {
        _assertClass(noise, WNoise);
        const ret = wasm.wkalmanfilter_predictUnscented(this.__wbg_ptr, f, noise.__wbg_ptr);
        if (ret[1]) {
            throw takeFromExternrefTable0(ret[0]);
        }
    }
    /**
     * A step with a known derivative: the function gets a `WState` and returns a `WPrediction`.
     * @param {Function} f
     */
    predictWith(f) {
        const ret = wasm.wkalmanfilter_predictWith(this.__wbg_ptr, f);
        if (ret[1]) {
            throw takeFromExternrefTable0(ret[0]);
        }
    }
    /**
     * @param {Function} f
     * @param {WNoise} noise
     */
    predict(f, noise) {
        _assertClass(noise, WNoise);
        const ret = wasm.wkalmanfilter_predict(this.__wbg_ptr, f, noise.__wbg_ptr);
        if (ret[1]) {
            throw takeFromExternrefTable0(ret[0]);
        }
    }
    /**
     * @returns {WGaussian[]}
     */
    smooth() {
        const ret = wasm.wkalmanfilter_smooth(this.__wbg_ptr);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayJsValueFromWasm0(ret[0], ret[1]);
        wasm.__wbindgen_free(ret[0], ret[1] * 4, 4);
        return v1;
    }
    /**
     * @param {WFitReport} report
     */
    tell(report) {
        _assertClass(report, WFitReport);
        wasm.wkalmanfilter_tell(this.__wbg_ptr, report.__wbg_ptr);
    }
    /**
     * Measured numbers. NaN means that a number is missing.
     * @param {Function} f
     * @param {Float64Array | number[]} value
     * @param {WNoise} noise
     * @param {string | null | undefined} side
     * @param {string} mode
     * @param {Float64Array | number[] | null} [outliers]
     * @returns {WUpdateResult}
     */
    updateNumbers(f, value, noise, side, mode, outliers) {
        _assertClass(noise, WNoise);
        let ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3;
        try {
            ptr0 = passArrayF64ToWasm0(value, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = isLikeNone(side) ? 0 : passStringToWasm0(side, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = passStringToWasm0(mode, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len2 = WASM_VECTOR_LEN;
            ptr3 = isLikeNone(outliers) ? 0 : passArrayF64ToWasm0(outliers, wasm.__wbindgen_malloc);
            len3 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr3) { wasm.__wbindgen_free(ptr3, len3 * 8, 8); }
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wkalmanfilter_updateNumbers(this.__wbg_ptr, f, ptr0, len0, noise.__wbg_ptr, ptr1, len1, ptr2, len2, ptr3, len3);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WUpdateResult.__wrap(ret[0]);
    }
    /**
     * A measured versor, subspace or combination.
     * @param {Function} f
     * @param {WGaussian} value
     * @param {string | null | undefined} side
     * @param {string} mode
     * @param {Float64Array | number[] | null} [outliers]
     * @returns {WUpdateResult}
     */
    updateState(f, value, side, mode, outliers) {
        _assertClass(value, WGaussian);
        let ptr0, len0, ptr1, len1, ptr2, len2;
        try {
            ptr0 = isLikeNone(side) ? 0 : passStringToWasm0(side, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(mode, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = isLikeNone(outliers) ? 0 : passArrayF64ToWasm0(outliers, wasm.__wbindgen_malloc);
            len2 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 8, 8); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.wkalmanfilter_updateState(this.__wbg_ptr, f, value.__wbg_ptr, ptr0, len0, ptr1, len1, ptr2, len2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WUpdateResult.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WKalmanFilter.prototype[Symbol.dispose] = WKalmanFilter.prototype.free;

export class WLinearKalmanFilter {
    static __wrap(ptr) {
        const obj = Object.create(WLinearKalmanFilter.prototype);
        obj.__wbg_ptr = ptr;
        WLinearKalmanFilterFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WLinearKalmanFilterFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wlinearkalmanfilter_free(ptr, 0);
    }
    /**
     * @returns {WLinearKalmanFilter}
     */
    copy() {
        const ret = wasm.wlinearkalmanfilter_copy(this.__wbg_ptr);
        return WLinearKalmanFilter.__wrap(ret);
    }
    /**
     * @returns {WCovariance}
     */
    covariance() {
        const ret = wasm.wlinearkalmanfilter_covariance(this.__wbg_ptr);
        return WCovariance.__wrap(ret);
    }
    /**
     * @returns {number}
     */
    get logLikelihood() {
        const ret = wasm.wlinearkalmanfilter_logLikelihood(this.__wbg_ptr);
        return ret;
    }
    /**
     * @returns {Float64Array}
     */
    mean() {
        const ret = wasm.wlinearkalmanfilter_mean(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {Float64Array | number[]} mean
     * @param {WNoise} covariance
     * @param {boolean} history
     */
    constructor(mean, covariance, history) {
        _assertClass(covariance, WNoise);
        const val2 = +history;
        const ptr0 = passArrayF64ToWasm0(mean, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wlinearkalmanfilter_new(ptr0, len0, covariance.__wbg_ptr, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        this.__wbg_ptr = ret[0];
        WLinearKalmanFilterFinalization.register(this, this.__wbg_ptr, this);
        return this;
    }
    /**
     * @param {Float64Array | number[]} f
     * @param {WNoise} noise
     * @param {Float64Array | number[] | null} [offset]
     */
    predict(f, noise, offset) {
        _assertClass(noise, WNoise);
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArrayF64ToWasm0(f, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = isLikeNone(offset) ? 0 : passArrayF64ToWasm0(offset, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wlinearkalmanfilter_predict(this.__wbg_ptr, ptr0, len0, noise.__wbg_ptr, ptr1, len1);
        if (ret[1]) {
            throw takeFromExternrefTable0(ret[0]);
        }
    }
    /**
     * @returns {WVectorEstimate[]}
     */
    smooth() {
        const ret = wasm.wlinearkalmanfilter_smooth(this.__wbg_ptr);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayJsValueFromWasm0(ret[0], ret[1]);
        wasm.__wbindgen_free(ret[0], ret[1] * 4, 4);
        return v1;
    }
    /**
     * @param {WFitReport} report
     */
    tell(report) {
        _assertClass(report, WFitReport);
        wasm.wlinearkalmanfilter_tell(this.__wbg_ptr, report.__wbg_ptr);
    }
    /**
     * @param {Float64Array | number[]} measured
     * @param {Float64Array | number[]} h
     * @param {WNoise} noise
     * @param {Float64Array | number[] | null} [outliers]
     * @returns {WUpdateResult}
     */
    update(measured, h, noise, outliers) {
        _assertClass(noise, WNoise);
        let ptr0, len0, ptr1, len1, ptr2, len2;
        try {
            ptr0 = passArrayF64ToWasm0(measured, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(h, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = isLikeNone(outliers) ? 0 : passArrayF64ToWasm0(outliers, wasm.__wbindgen_malloc);
            len2 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 8, 8); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wlinearkalmanfilter_update(this.__wbg_ptr, ptr0, len0, ptr1, len1, noise.__wbg_ptr, ptr2, len2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WUpdateResult.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WLinearKalmanFilter.prototype[Symbol.dispose] = WLinearKalmanFilter.prototype.free;

/**
 * The tangent space and the curvature of a surface at one point.
 */
export class WManifoldPoint {
    static __wrap(ptr) {
        const obj = Object.create(WManifoldPoint.prototype);
        obj.__wbg_ptr = ptr;
        WManifoldPointFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WManifoldPointFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wmanifoldpoint_free(ptr, 0);
    }
    /**
     * @param {WMultivector} a
     * @param {WMultivector} b
     * @returns {WMultivector}
     */
    curvatureBivector(a, b) {
        _assertClass(a, WMultivector);
        _assertClass(b, WMultivector);
        const ret = wasm.wmanifoldpoint_curvatureBivector(this.__wbg_ptr, a.__wbg_ptr, b.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * The point of a surface given by equations `f(x) = 0`. The function returns an array of `WScalarJet`.
     * @param {Function} f
     * @param {WMultivector} x
     * @param {number | null} [n]
     * @returns {WManifoldPoint}
     */
    static fromEquations(f, x, n) {
        _assertClass(x, WMultivector);
        const ret = wasm.wmanifoldpoint_fromEquations(f, x.__wbg_ptr, isLikeNone(n) ? Number.MAX_SAFE_INTEGER : (n) >>> 0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WManifoldPoint.__wrap(ret[0]);
    }
    /**
     * The point of a surface with coordinates. The function gets an array of `WScalarJet` and returns a `WMultivectorJet`.
     * @param {Function} f
     * @param {Float64Array | number[]} u
     * @param {number | null} [n]
     * @returns {WManifoldPoint}
     */
    static fromParametrization(f, u, n) {
        const val2 = +(isLikeNone(n) ? Number.MAX_SAFE_INTEGER : (n) >>> 0);
        const ptr0 = passArrayF64ToWasm0(u, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wmanifoldpoint_fromParametrization(f, ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WManifoldPoint.__wrap(ret[0]);
    }
    /**
     * @returns {Float64Array}
     */
    gramMatrix() {
        const ret = wasm.wmanifoldpoint_gramMatrix(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {Function} f
     * @returns {WMultivector}
     */
    laplacian(f) {
        const ret = wasm.wmanifoldpoint_laplacian(this.__wbg_ptr, f);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @returns {number}
     */
    meanCurvature() {
        const ret = wasm.wmanifoldpoint_meanCurvature(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * @returns {WMultivector}
     */
    normal() {
        const ret = wasm.wmanifoldpoint_normal(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @returns {WMultivector}
     */
    position() {
        const ret = wasm.wmanifoldpoint_position(this.__wbg_ptr);
        return WMultivector.__wrap(ret);
    }
    /**
     * @returns {Float64Array}
     */
    principalCurvatures() {
        const ret = wasm.wmanifoldpoint_principalCurvatures(this.__wbg_ptr);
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
    scalarCurvature() {
        const ret = wasm.wmanifoldpoint_scalarCurvature(this.__wbg_ptr);
        return ret;
    }
    /**
     * @param {WMultivector} a
     * @returns {WMultivector}
     */
    shapeOperator(a) {
        _assertClass(a, WMultivector);
        const ret = wasm.wmanifoldpoint_shapeOperator(this.__wbg_ptr, a.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @returns {WMultivector}
     */
    tangentBlade() {
        const ret = wasm.wmanifoldpoint_tangentBlade(this.__wbg_ptr);
        return WMultivector.__wrap(ret);
    }
    /**
     * The part of the derivative of a field along the surface that is in the surface: `full`, `inner` or `outer`.
     * @param {Function} f
     * @param {string} part
     * @param {boolean} covariant
     * @returns {WMultivector}
     */
    vectorDerivative(f, part, covariant) {
        const val2 = +covariant;
        const ptr0 = passStringToWasm0(part, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wmanifoldpoint_vectorDerivative(this.__wbg_ptr, f, ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WManifoldPoint.prototype[Symbol.dispose] = WManifoldPoint.prototype.free;

/**
 * The options of a fit of maps.
 */
export class WMapFitOptions {
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WMapFitOptionsFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wmapfitoptions_free(ptr, 0);
    }
    /**
     * The linear map between two spaces that fits some vectors.
     * @param {WSpace} input
     * @param {WSpace} output
     * @param {Float64Array | number[]} source
     * @param {Float64Array | number[]} target
     * @param {Float64Array | number[] | null} [weights]
     * @returns {WMapFitResult}
     */
    fitLinear(input, output, source, target, weights) {
        _assertClass(input, WSpace);
        _assertClass(output, WSpace);
        let ptr0, len0, ptr1, len1, ptr2, len2;
        try {
            ptr0 = passArrayF64ToWasm0(source, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(target, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = isLikeNone(weights) ? 0 : passArrayF64ToWasm0(weights, wasm.__wbindgen_malloc);
            len2 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 8, 8); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wmapfitoptions_fitLinear(this.__wbg_ptr, input.__wbg_ptr, output.__wbg_ptr, ptr0, len0, ptr1, len1, ptr2, len2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMapFitResult.__wrap(ret[0]);
    }
    /**
     * An affine map, a homography or a camera from points and from lines with two points each.
     * @param {WPga} input
     * @param {WPga} output
     * @param {boolean} is_affine
     * @param {Float64Array | number[]} source
     * @param {Float64Array | number[]} target
     * @param {Float64Array | number[]} starts
     * @param {Float64Array | number[]} ends
     * @param {Float64Array | number[]} target_starts
     * @param {Float64Array | number[]} target_ends
     * @param {Float64Array | number[] | null} [weights]
     * @param {Float64Array | number[] | null} [line_weights]
     * @returns {WMapFitResult}
     */
    fitProjective(input, output, is_affine, source, target, starts, ends, target_starts, target_ends, weights, line_weights) {
        _assertClass(input, WPga);
        _assertClass(output, WPga);
        const val9 = +is_affine;
        let ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3, ptr4, len4, ptr5, len5, ptr6, len6, ptr7, len7;
        try {
            ptr0 = passArrayF64ToWasm0(source, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(target, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = passArrayF64ToWasm0(starts, wasm.__wbindgen_malloc);
            len2 = WASM_VECTOR_LEN;
            ptr3 = passArrayF64ToWasm0(ends, wasm.__wbindgen_malloc);
            len3 = WASM_VECTOR_LEN;
            ptr4 = passArrayF64ToWasm0(target_starts, wasm.__wbindgen_malloc);
            len4 = WASM_VECTOR_LEN;
            ptr5 = passArrayF64ToWasm0(target_ends, wasm.__wbindgen_malloc);
            len5 = WASM_VECTOR_LEN;
            ptr6 = isLikeNone(weights) ? 0 : passArrayF64ToWasm0(weights, wasm.__wbindgen_malloc);
            len6 = WASM_VECTOR_LEN;
            ptr7 = isLikeNone(line_weights) ? 0 : passArrayF64ToWasm0(line_weights, wasm.__wbindgen_malloc);
            len7 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr7) { wasm.__wbindgen_free(ptr7, len7 * 8, 8); }
            if (ptr6) { wasm.__wbindgen_free(ptr6, len6 * 8, 8); }
            if (ptr5) { wasm.__wbindgen_free(ptr5, len5 * 8, 8); }
            if (ptr4) { wasm.__wbindgen_free(ptr4, len4 * 8, 8); }
            if (ptr3) { wasm.__wbindgen_free(ptr3, len3 * 8, 8); }
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 8, 8); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wmapfitoptions_fitProjective(this.__wbg_ptr, input.__wbg_ptr, output.__wbg_ptr, val9, ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3, ptr4, len4, ptr5, len5, ptr6, len6, ptr7, len7);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMapFitResult.__wrap(ret[0]);
    }
    /**
     * The loss is `[1, threshold]` for Huber's loss, where 0 is the default, or `[2, degrees of freedom]` for Student's t distribution.
     * @param {Float64Array | number[] | null | undefined} loss
     * @param {number | null | undefined} standard_deviation
     * @param {number} start_count
     * @param {number} max_iterations
     * @param {number} tolerance
     */
    constructor(loss, standard_deviation, start_count, max_iterations, tolerance) {
        const val2 = +(isLikeNone(standard_deviation) ? 0 : standard_deviation);
        const val3 = +start_count;
        const val4 = +max_iterations;
        const val5 = +tolerance;
        var ptr0 = isLikeNone(loss) ? 0 : passArrayF64ToWasm0(loss, wasm.__wbindgen_malloc);
        var len0 = WASM_VECTOR_LEN;
        const ret = wasm.wmapfitoptions_new(ptr0, len0, !isLikeNone(standard_deviation), val2, val3, val4, val5);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        this.__wbg_ptr = ret[0];
        WMapFitOptionsFinalization.register(this, this.__wbg_ptr, this);
        return this;
    }
}
if (Symbol.dispose) WMapFitOptions.prototype[Symbol.dispose] = WMapFitOptions.prototype.free;

/**
 * A fitted map with its uncertainty.
 */
export class WMapFitResult {
    static __wrap(ptr) {
        const obj = Object.create(WMapFitResult.prototype);
        obj.__wbg_ptr = ptr;
        WMapFitResultFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WMapFitResultFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wmapfitresult_free(ptr, 0);
    }
    /**
     * @returns {Float64Array}
     */
    covariance() {
        const ret = wasm.wmapfitresult_covariance(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {number}
     */
    get error() {
        const ret = wasm.wmapfitresult_error(this.__wbg_ptr);
        return ret;
    }
    /**
     * @returns {boolean}
     */
    get isConverged() {
        const ret = wasm.wmapfitresult_isConverged(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {number}
     */
    get iterations() {
        const ret = wasm.wmapfitresult_iterations(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @returns {Float64Array}
     */
    lineResiduals() {
        const ret = wasm.wmapfitresult_lineResiduals(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {WSpaceOutermorphism | undefined}
     */
    linearMap() {
        const ret = wasm.wmapfitresult_linearMap(this.__wbg_ptr);
        return ret === 0 ? undefined : WSpaceOutermorphism.__wrap(ret);
    }
    /**
     * @param {Float64Array | number[]} point
     * @returns {Float64Array}
     */
    pointCovariance(point) {
        const ptr0 = passArrayF64ToWasm0(point, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wmapfitresult_pointCovariance(this.__wbg_ptr, ptr0, len0);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v2;
    }
    /**
     * @returns {WProjectiveMap | undefined}
     */
    projectiveMap() {
        const ret = wasm.wmapfitresult_projectiveMap(this.__wbg_ptr);
        return ret === 0 ? undefined : WProjectiveMap.__wrap(ret);
    }
    /**
     * @returns {Float64Array}
     */
    residuals() {
        const ret = wasm.wmapfitresult_residuals(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {number}
     */
    get standardDeviation() {
        const ret = wasm.wmapfitresult_standardDeviation(this.__wbg_ptr);
        return ret;
    }
    /**
     * The image of a blade with its covariance.
     * @param {WSubspace} subspace
     * @param {WNoise} covariance
     * @returns {WGaussian}
     */
    subspaceCovariance(subspace, covariance) {
        _assertClass(subspace, WSubspace);
        _assertClass(covariance, WNoise);
        const ret = wasm.wmapfitresult_subspaceCovariance(this.__wbg_ptr, subspace.__wbg_ptr, covariance.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WGaussian.__wrap(ret[0]);
    }
    /**
     * @returns {Float64Array}
     */
    weights() {
        const ret = wasm.wmapfitresult_weights(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
}
if (Symbol.dispose) WMapFitResult.prototype[Symbol.dispose] = WMapFitResult.prototype.free;

/**
 * The parts of a map.
 */
export class WMapPolarDecomposition {
    static __wrap(ptr) {
        const obj = Object.create(WMapPolarDecomposition.prototype);
        obj.__wbg_ptr = ptr;
        WMapPolarDecompositionFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WMapPolarDecompositionFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wmappolardecomposition_free(ptr, 0);
    }
    /**
     * @returns {WSpaceOutermorphism}
     */
    isometry() {
        const ret = wasm.wmappolardecomposition_isometry(this.__wbg_ptr);
        return WSpaceOutermorphism.__wrap(ret);
    }
    /**
     * @returns {WSpaceOutermorphism}
     */
    outputStretch() {
        const ret = wasm.wmappolardecomposition_outputStretch(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * @returns {WSpaceOutermorphism}
     */
    stretch() {
        const ret = wasm.wmappolardecomposition_stretch(this.__wbg_ptr);
        return WSpaceOutermorphism.__wrap(ret);
    }
}
if (Symbol.dispose) WMapPolarDecomposition.prototype[Symbol.dispose] = WMapPolarDecomposition.prototype.free;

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
 * The modes of a group: the blocks of all operators that commute with it.
 */
export class WModeDecomposition {
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WModeDecompositionFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wmodedecomposition_free(ptr, 0);
    }
    /**
     * The complex blocks of an operator.
     * @param {Float64Array | number[]} a
     * @returns {WComplexArray[]}
     */
    blocks(a) {
        const ptr0 = passArrayF64ToWasm0(a, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wmodedecomposition_blocks(this.__wbg_ptr, ptr0, len0);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v2 = getArrayJsValueFromWasm0(ret[0], ret[1]);
        wasm.__wbindgen_free(ret[0], ret[1] * 4, 4);
        return v2;
    }
    /**
     * The dimension of the class of the commuting operators.
     * @returns {number}
     */
    get classDimension() {
        const ret = wasm.wmodedecomposition_classDimension(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @returns {number}
     */
    get count() {
        const ret = wasm.wmodedecomposition_count(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * The relative size of the part of an operator that does not commute with the group.
     * @param {Float64Array | number[]} a
     * @returns {number}
     */
    defect(a) {
        const ptr0 = passArrayF64ToWasm0(a, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wmodedecomposition_defect(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * @param {WSymmetryGroup} group
     */
    constructor(group) {
        _assertClass(group, WSymmetryGroup);
        const ret = wasm.wmodedecomposition_new(group.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        this.__wbg_ptr = ret[0];
        WModeDecompositionFinalization.register(this, this.__wbg_ptr, this);
        return this;
    }
    /**
     * The projection on the subspace of a mode.
     * @param {number} i
     * @returns {Float64Array}
     */
    projector(i) {
        const ret = wasm.wmodedecomposition_projector(this.__wbg_ptr, i);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * `[multiplicity, dimension of the irreducible part, size of the block, repetitions]` for each mode.
     * @returns {Uint32Array}
     */
    sizes() {
        const ret = wasm.wmodedecomposition_sizes(this.__wbg_ptr);
        var v1 = getArrayU32FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 4, 4);
        return v1;
    }
    /**
     * `real`, `complex` or `quaternionic` for each mode.
     * @returns {string[]}
     */
    types() {
        const ret = wasm.wmodedecomposition_types(this.__wbg_ptr);
        var v1 = getArrayJsValueFromWasm0(ret[0], ret[1]);
        wasm.__wbindgen_free(ret[0], ret[1] * 4, 4);
        return v1;
    }
}
if (Symbol.dispose) WModeDecomposition.prototype[Symbol.dispose] = WModeDecomposition.prototype.free;

/**
 * The mass, the centroid and the second moments of a domain.
 */
export class WMoments {
    static __wrap(ptr) {
        const obj = Object.create(WMoments.prototype);
        obj.__wbg_ptr = ptr;
        WMomentsFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WMomentsFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wmoments_free(ptr, 0);
    }
    /**
     * @returns {WMultivector}
     */
    centroid() {
        const ret = wasm.wmoments_centroid(this.__wbg_ptr);
        return WMultivector.__wrap(ret);
    }
    /**
     * @param {WSpace} space
     * @param {WMultivector | null} [point]
     * @returns {WBilinearForm}
     */
    inertia(space, point) {
        _assertClass(space, WSpace);
        let ptr0 = 0;
        if (!isLikeNone(point)) {
            _assertClass(point, WMultivector);
            ptr0 = point.__destroy_into_raw();
        }
        const ret = wasm.wmoments_inertia(this.__wbg_ptr, space.__wbg_ptr, ptr0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBilinearForm.__wrap(ret[0]);
    }
    /**
     * @returns {number}
     */
    get mass() {
        const ret = wasm.wmoments_mass(this.__wbg_ptr);
        return ret;
    }
    /**
     * The matrix about a point, by default the centroid.
     * @param {WMultivector | null} [point]
     * @returns {Float64Array}
     */
    secondMoment(point) {
        let ptr0 = 0;
        if (!isLikeNone(point)) {
            _assertClass(point, WMultivector);
            ptr0 = point.__destroy_into_raw();
        }
        const ret = wasm.wmoments_secondMoment(this.__wbg_ptr, ptr0);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v2;
    }
}
if (Symbol.dispose) WMoments.prototype[Symbol.dispose] = WMoments.prototype.free;

/**
 * An estimated versor with its covariance.
 */
export class WMotorEstimate {
    static __wrap(ptr) {
        const obj = Object.create(WMotorEstimate.prototype);
        obj.__wbg_ptr = ptr;
        WMotorEstimateFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WMotorEstimateFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wmotorestimate_free(ptr, 0);
    }
    /**
     * @returns {WCovariance}
     */
    covariance() {
        const ret = wasm.wmotorestimate_covariance(this.__wbg_ptr);
        return WCovariance.__wrap(ret);
    }
    /**
     * @returns {WSimilitude}
     */
    mean() {
        const ret = wasm.wmotorestimate_mean(this.__wbg_ptr);
        return WSimilitude.__wrap(ret);
    }
}
if (Symbol.dispose) WMotorEstimate.prototype[Symbol.dispose] = WMotorEstimate.prototype.free;

/**
 * The Kalman filter for a pose.
 */
export class WMotorFilter {
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WMotorFilterFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wmotorfilter_free(ptr, 0);
    }
    /**
     * @returns {WMotorEstimate}
     */
    estimate() {
        const ret = wasm.wmotorfilter_estimate(this.__wbg_ptr);
        return WMotorEstimate.__wrap(ret);
    }
    /**
     * @returns {number}
     */
    get logLikelihood() {
        const ret = wasm.wmotorfilter_logLikelihood(this.__wbg_ptr);
        return ret;
    }
    /**
     * @param {WMotorStates} states
     * @param {WSimilitude} mean
     * @param {WNoise} covariance
     * @param {string} mode
     * @param {Float64Array | number[] | null | undefined} outliers
     * @param {boolean} history
     */
    constructor(states, mean, covariance, mode, outliers, history) {
        _assertClass(states, WMotorStates);
        _assertClass(mean, WSimilitude);
        _assertClass(covariance, WNoise);
        const val3 = +history;
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(mode, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = isLikeNone(outliers) ? 0 : passArrayF64ToWasm0(outliers, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.wmotorfilter_new(states.__wbg_ptr, mean.__wbg_ptr, covariance.__wbg_ptr, ptr0, len0, ptr1, len1, val3);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        this.__wbg_ptr = ret[0];
        WMotorFilterFinalization.register(this, this.__wbg_ptr, this);
        return this;
    }
    /**
     * @param {WSimilitude} x
     * @returns {number}
     */
    normalizedErrorSquared(x) {
        _assertClass(x, WSimilitude);
        const ret = wasm.wmotorfilter_normalizedErrorSquared(this.__wbg_ptr, x.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * A measured motion with its covariance.
     * @param {WSimilitude} motion
     * @param {WNoise} covariance
     * @param {string} frame
     */
    predictMotion(motion, covariance, frame) {
        _assertClass(motion, WSimilitude);
        _assertClass(covariance, WNoise);
        const ptr0 = passStringToWasm0(frame, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wmotorfilter_predictMotion(this.__wbg_ptr, motion.__wbg_ptr, covariance.__wbg_ptr, ptr0, len0);
        if (ret[1]) {
            throw takeFromExternrefTable0(ret[0]);
        }
    }
    /**
     * A motion with a constant velocity. `frame` is `body` or `world`.
     * @param {Float64Array | number[]} velocity
     * @param {number} time
     * @param {WNoise} noise
     * @param {string} frame
     */
    predictVelocity(velocity, time, noise, frame) {
        _assertClass(noise, WNoise);
        const val3 = +time;
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArrayF64ToWasm0(velocity, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passStringToWasm0(frame, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 1, 1); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wmotorfilter_predictVelocity(this.__wbg_ptr, ptr0, len0, val3, noise.__wbg_ptr, ptr1, len1);
        if (ret[1]) {
            throw takeFromExternrefTable0(ret[0]);
        }
    }
    /**
     * @param {number} seed
     * @param {number} count
     * @returns {WSimilitude[]}
     */
    sample(seed, count) {
        const ret = wasm.wmotorfilter_sample(this.__wbg_ptr, seed, count);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayJsValueFromWasm0(ret[0], ret[1]);
        wasm.__wbindgen_free(ret[0], ret[1] * 4, 4);
        return v1;
    }
    /**
     * @returns {WMotorEstimate[]}
     */
    smooth() {
        const ret = wasm.wmotorfilter_smooth(this.__wbg_ptr);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayJsValueFromWasm0(ret[0], ret[1]);
        wasm.__wbindgen_free(ret[0], ret[1] * 4, 4);
        return v1;
    }
    /**
     * @param {WFitReport} report
     */
    tell(report) {
        _assertClass(report, WFitReport);
        wasm.wmotorfilter_tell(this.__wbg_ptr, report.__wbg_ptr);
    }
    /**
     * Known lines, and two points of the image of each line in a camera.
     * @param {WProjectiveMap} camera
     * @param {Float64Array | number[]} points
     * @param {Float64Array | number[]} directions
     * @param {Float64Array | number[]} starts
     * @param {Float64Array | number[]} ends
     * @param {WNoise} noise
     * @param {string} seen_from
     * @returns {WUpdateResult}
     */
    updateCameraLines(camera, points, directions, starts, ends, noise, seen_from) {
        _assertClass(camera, WProjectiveMap);
        _assertClass(noise, WNoise);
        let ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3, ptr4, len4;
        try {
            ptr0 = passArrayF64ToWasm0(points, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(directions, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = passArrayF64ToWasm0(starts, wasm.__wbindgen_malloc);
            len2 = WASM_VECTOR_LEN;
            ptr3 = passArrayF64ToWasm0(ends, wasm.__wbindgen_malloc);
            len3 = WASM_VECTOR_LEN;
            ptr4 = passStringToWasm0(seen_from, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len4 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr4) { wasm.__wbindgen_free(ptr4, len4 * 1, 1); }
            if (ptr3) { wasm.__wbindgen_free(ptr3, len3 * 8, 8); }
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 8, 8); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wmotorfilter_updateCameraLines(this.__wbg_ptr, camera.__wbg_ptr, ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3, noise.__wbg_ptr, ptr4, len4);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WUpdateResult.__wrap(ret[0]);
    }
    /**
     * Known points and their images in a camera.
     * @param {WProjectiveMap} camera
     * @param {Float64Array | number[]} points
     * @param {Float64Array | number[]} measured
     * @param {WNoise} noise
     * @param {string} seen_from
     * @returns {WUpdateResult}
     */
    updateCameraPoints(camera, points, measured, noise, seen_from) {
        _assertClass(camera, WProjectiveMap);
        _assertClass(noise, WNoise);
        let ptr0, len0, ptr1, len1, ptr2, len2;
        try {
            ptr0 = passArrayF64ToWasm0(points, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(measured, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = passStringToWasm0(seen_from, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len2 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wmotorfilter_updateCameraPoints(this.__wbg_ptr, camera.__wbg_ptr, ptr0, len0, ptr1, len1, noise.__wbg_ptr, ptr2, len2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WUpdateResult.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} directions
     * @param {Float64Array | number[]} measured
     * @param {WNoise} noise
     * @param {string} seen_from
     * @returns {WUpdateResult}
     */
    updateDirections(directions, measured, noise, seen_from) {
        _assertClass(noise, WNoise);
        let ptr0, len0, ptr1, len1, ptr2, len2;
        try {
            ptr0 = passArrayF64ToWasm0(directions, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(measured, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = passStringToWasm0(seen_from, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len2 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wmotorfilter_updateDirections(this.__wbg_ptr, ptr0, len0, ptr1, len1, noise.__wbg_ptr, ptr2, len2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WUpdateResult.__wrap(ret[0]);
    }
    /**
     * A measurement given by a function of the versor with its rates, which returns numbers.
     * @param {Function} f
     * @param {Float64Array | number[]} value
     * @param {WNoise} noise
     * @returns {WUpdateResult}
     */
    updateNumbers(f, value, noise) {
        _assertClass(noise, WNoise);
        const ptr0 = passArrayF64ToWasm0(value, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wmotorfilter_updateNumbers(this.__wbg_ptr, f, ptr0, len0, noise.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WUpdateResult.__wrap(ret[0]);
    }
    /**
     * Known planes and their measured normals and distances.
     * @param {Float64Array | number[]} normals
     * @param {Float64Array | number[]} distances
     * @param {Float64Array | number[]} measured_normals
     * @param {Float64Array | number[]} measured_distances
     * @param {WNoise} noise
     * @param {string} seen_from
     * @returns {WUpdateResult}
     */
    updatePlanes(normals, distances, measured_normals, measured_distances, noise, seen_from) {
        _assertClass(noise, WNoise);
        let ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3, ptr4, len4;
        try {
            ptr0 = passArrayF64ToWasm0(normals, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(distances, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = passArrayF64ToWasm0(measured_normals, wasm.__wbindgen_malloc);
            len2 = WASM_VECTOR_LEN;
            ptr3 = passArrayF64ToWasm0(measured_distances, wasm.__wbindgen_malloc);
            len3 = WASM_VECTOR_LEN;
            ptr4 = passStringToWasm0(seen_from, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len4 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr4) { wasm.__wbindgen_free(ptr4, len4 * 1, 1); }
            if (ptr3) { wasm.__wbindgen_free(ptr3, len3 * 8, 8); }
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 8, 8); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wmotorfilter_updatePlanes(this.__wbg_ptr, ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3, noise.__wbg_ptr, ptr4, len4);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WUpdateResult.__wrap(ret[0]);
    }
    /**
     * Measured points that lie on known planes.
     * @param {Float64Array | number[]} points
     * @param {Float64Array | number[]} normals
     * @param {Float64Array | number[]} distances
     * @param {WNoise} noise
     * @param {string} points_of
     * @returns {WUpdateResult}
     */
    updatePointsOnPlanes(points, normals, distances, noise, points_of) {
        _assertClass(noise, WNoise);
        let ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3;
        try {
            ptr0 = passArrayF64ToWasm0(points, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(normals, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = passArrayF64ToWasm0(distances, wasm.__wbindgen_malloc);
            len2 = WASM_VECTOR_LEN;
            ptr3 = passStringToWasm0(points_of, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len3 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr3) { wasm.__wbindgen_free(ptr3, len3 * 1, 1); }
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 8, 8); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wmotorfilter_updatePointsOnPlanes(this.__wbg_ptr, ptr0, len0, ptr1, len1, ptr2, len2, noise.__wbg_ptr, ptr3, len3);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WUpdateResult.__wrap(ret[0]);
    }
    /**
     * Known points and their measured positions, packed. `seen_from` says where the sensor is.
     * @param {Float64Array | number[]} points
     * @param {Float64Array | number[]} measured
     * @param {WNoise} noise
     * @param {string} seen_from
     * @returns {WUpdateResult}
     */
    updatePoints(points, measured, noise, seen_from) {
        _assertClass(noise, WNoise);
        let ptr0, len0, ptr1, len1, ptr2, len2;
        try {
            ptr0 = passArrayF64ToWasm0(points, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(measured, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = passStringToWasm0(seen_from, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len2 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wmotorfilter_updatePoints(this.__wbg_ptr, ptr0, len0, ptr1, len1, noise.__wbg_ptr, ptr2, len2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WUpdateResult.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WMotorFilter.prototype[Symbol.dispose] = WMotorFilter.prototype.free;

/**
 * The motions of a group as versors of PGA or CGA.
 */
export class WMotorStates {
    static __wrap(ptr) {
        const obj = Object.create(WMotorStates.prototype);
        obj.__wbg_ptr = ptr;
        WMotorStatesFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WMotorStatesFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wmotorstates_free(ptr, 0);
    }
    /**
     * @param {WCga} space
     * @param {string} group
     * @param {boolean} world
     * @returns {WMotorStates}
     */
    static cga(space, group, world) {
        _assertClass(space, WCga);
        const val2 = +world;
        const ptr0 = passStringToWasm0(group, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wmotorstates_cga(space.__wbg_ptr, ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMotorStates.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} change
     * @returns {WSimilitude}
     */
    changeVersor(change) {
        const ptr0 = passArrayF64ToWasm0(change, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wmotorstates_changeVersor(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitude.__wrap(ret[0]);
    }
    /**
     * The coordinates of a velocity `a + Ω x + λ x`. The matrix Ω is skew.
     * @param {Float64Array | number[]} linear
     * @param {Float64Array | number[]} angular
     * @param {number} scale
     * @returns {Float64Array}
     */
    change(linear, angular, scale) {
        const val3 = +scale;
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArrayF64ToWasm0(linear, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(angular, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wmotorstates_change(this.__wbg_ptr, ptr0, len0, ptr1, len1, val3);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v4 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v4;
    }
    /**
     * Independent errors with one deviation for lengths, angles and relative lengths.
     * @param {number} linear
     * @param {number} angular
     * @param {number} scale
     * @returns {WCovariance}
     */
    covariance(linear, angular, scale) {
        const ret = wasm.wmotorstates_covariance(this.__wbg_ptr, linear, angular, scale);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WCovariance.__wrap(ret[0]);
    }
    /**
     * The entries of R by rows, then t, then s.
     * @param {WSimilitude} versor
     * @returns {Float64Array}
     */
    decode(versor) {
        _assertClass(versor, WSimilitude);
        const ret = wasm.wmotorstates_decode(this.__wbg_ptr, versor.__wbg_ptr);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {WSimilitude} x
     * @param {WSimilitude} y
     * @returns {Float64Array}
     */
    difference(x, y) {
        _assertClass(x, WSimilitude);
        _assertClass(y, WSimilitude);
        const ret = wasm.wmotorstates_difference(this.__wbg_ptr, x.__wbg_ptr, y.__wbg_ptr);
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
    get dimension() {
        const ret = wasm.wmotorstates_dimension(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * The versor of `x ↦ s R x + t`.
     * @param {Float64Array | number[]} rotation
     * @param {Float64Array | number[]} translation
     * @param {number} scale
     * @returns {WSimilitude}
     */
    encode(rotation, translation, scale) {
        const val3 = +scale;
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArrayF64ToWasm0(rotation, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(translation, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wmotorstates_encode(this.__wbg_ptr, ptr0, len0, ptr1, len1, val3);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitude.__wrap(ret[0]);
    }
    /**
     * @param {WSimilitude} x
     * @param {Float64Array | number[]} change
     * @returns {WSimilitude}
     */
    moveBy(x, change) {
        _assertClass(x, WSimilitude);
        const ptr0 = passArrayF64ToWasm0(change, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wmotorstates_moveBy(this.__wbg_ptr, x.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitude.__wrap(ret[0]);
    }
    /**
     * The dimension of the Euclidean space.
     * @returns {number}
     */
    get n() {
        const ret = wasm.wmotorstates_n(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * `group` is `translation`, `rotation`, `rigid`, or `similarity` for a conformal space. `world` puts the error on the side of the world.
     * @param {WPga} space
     * @param {string} group
     * @param {boolean} world
     * @returns {WMotorStates}
     */
    static pga(space, group, world) {
        _assertClass(space, WPga);
        const val2 = +world;
        const ptr0 = passStringToWasm0(group, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wmotorstates_pga(space.__wbg_ptr, ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMotorStates.__wrap(ret[0]);
    }
    /**
     * The symmetries of a pose measured with markers, given as packed points.
     * @param {Float64Array | number[]} markers
     * @returns {WPoseSymmetry}
     */
    poseSymmetry(markers) {
        const ptr0 = passArrayF64ToWasm0(markers, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wmotorstates_poseSymmetry(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WPoseSymmetry.__wrap(ret[0]);
    }
    /**
     * The same versors for a filter with other states or with a function of its own.
     * @returns {WStates}
     */
    toStates() {
        const ret = wasm.wmotorstates_toStates(this.__wbg_ptr);
        return WStates.__wrap(ret);
    }
}
if (Symbol.dispose) WMotorStates.prototype[Symbol.dispose] = WMotorStates.prototype.free;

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
    static __unwrap(jsValue) {
        if (!(jsValue instanceof WMultivector)) {
            return 0;
        }
        return jsValue.__destroy_into_raw();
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
    copy() {
        const ret = wasm.wmultivector_copy(this.__wbg_ptr);
        return WMultivector.__wrap(ret);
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
 * A multivector with its derivatives.
 */
export class WMultivectorJet {
    static __wrap(ptr) {
        const obj = Object.create(WMultivectorJet.prototype);
        obj.__wbg_ptr = ptr;
        WMultivectorJetFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    static __unwrap(jsValue) {
        if (!(jsValue instanceof WMultivectorJet)) {
            return 0;
        }
        return jsValue.__destroy_into_raw();
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WMultivectorJetFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wmultivectorjet_free(ptr, 0);
    }
    /**
     * @param {WMultivectorJet} o
     * @returns {WMultivectorJet}
     */
    add(o) {
        _assertClass(o, WMultivectorJet);
        const ret = wasm.wmultivectorjet_add(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivectorJet.__wrap(ret[0]);
    }
    /**
     * @param {WMultivectorJet} o
     * @returns {WMultivectorJet}
     */
    antiCommutator(o) {
        _assertClass(o, WMultivectorJet);
        const ret = wasm.wmultivectorjet_antiCommutator(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivectorJet.__wrap(ret[0]);
    }
    /**
     * @returns {WMultivectorJet}
     */
    cliffordConjugate() {
        const ret = wasm.wmultivectorjet_cliffordConjugate(this.__wbg_ptr);
        return WMultivectorJet.__wrap(ret);
    }
    /**
     * @param {WMultivectorJet} o
     * @returns {WMultivectorJet}
     */
    commutator(o) {
        _assertClass(o, WMultivectorJet);
        const ret = wasm.wmultivectorjet_commutator(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivectorJet.__wrap(ret[0]);
    }
    /**
     * @param {WMultivector} value
     * @returns {WMultivectorJet}
     */
    constantLike(value) {
        _assertClass(value, WMultivector);
        const ret = wasm.wmultivectorjet_constantLike(this.__wbg_ptr, value.__wbg_ptr);
        return WMultivectorJet.__wrap(ret);
    }
    /**
     * @returns {WMultivectorJet}
     */
    copy() {
        const ret = wasm.wmultivectorjet_copy(this.__wbg_ptr);
        return WMultivectorJet.__wrap(ret);
    }
    /**
     * @returns {WMultivectorJet}
     */
    cos() {
        const ret = wasm.wmultivectorjet_cos(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivectorJet.__wrap(ret[0]);
    }
    /**
     * @returns {WMultivectorJet}
     */
    cosh() {
        const ret = wasm.wmultivectorjet_cosh(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivectorJet.__wrap(ret[0]);
    }
    /**
     * @param {number} k
     * @returns {WMultivector}
     */
    derivative(k) {
        const ret = wasm.wmultivectorjet_derivative(this.__wbg_ptr, k);
        return WMultivector.__wrap(ret);
    }
    /**
     * @returns {WMultivectorJet}
     */
    dual() {
        const ret = wasm.wmultivectorjet_dual(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivectorJet.__wrap(ret[0]);
    }
    /**
     * @returns {WMultivectorJet}
     */
    exp() {
        const ret = wasm.wmultivectorjet_exp(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivectorJet.__wrap(ret[0]);
    }
    /**
     * @param {WMultivectorJet} o
     * @returns {WMultivectorJet}
     */
    fdp(o) {
        _assertClass(o, WMultivectorJet);
        const ret = wasm.wmultivectorjet_fdp(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivectorJet.__wrap(ret[0]);
    }
    /**
     * A number as a multivector of the algebra of `like`.
     * @param {WMultivectorJet} like
     * @param {WScalarJet} x
     * @returns {WMultivectorJet}
     */
    static fromScalar(like, x) {
        _assertClass(like, WMultivectorJet);
        _assertClass(x, WScalarJet);
        const ret = wasm.wmultivectorjet_fromScalar(like.__wbg_ptr, x.__wbg_ptr);
        return WMultivectorJet.__wrap(ret);
    }
    /**
     * The coefficient of a basis blade, given by its indices from 0.
     * @param {Uint32Array | number[]} indices
     * @returns {WScalarJet}
     */
    get(indices) {
        const ptr0 = passArray32ToWasm0(indices, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wmultivectorjet_get(this.__wbg_ptr, ptr0, len0);
        return WScalarJet.__wrap(ret);
    }
    /**
     * @param {WMultivectorJet} o
     * @returns {WMultivectorJet}
     */
    gp(o) {
        _assertClass(o, WMultivectorJet);
        const ret = wasm.wmultivectorjet_gp(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivectorJet.__wrap(ret[0]);
    }
    /**
     * @returns {WMultivectorJet}
     */
    gradeInvolution() {
        const ret = wasm.wmultivectorjet_gradeInvolution(this.__wbg_ptr);
        return WMultivectorJet.__wrap(ret);
    }
    /**
     * @param {number} k
     * @returns {WMultivectorJet}
     */
    grade(k) {
        const ret = wasm.wmultivectorjet_grade(this.__wbg_ptr, k);
        return WMultivectorJet.__wrap(ret);
    }
    /**
     * @param {WMultivectorJet} o
     * @returns {WMultivectorJet}
     */
    hip(o) {
        _assertClass(o, WMultivectorJet);
        const ret = wasm.wmultivectorjet_hip(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivectorJet.__wrap(ret[0]);
    }
    /**
     * @returns {WMultivectorJet}
     */
    inverse() {
        const ret = wasm.wmultivectorjet_inverse(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivectorJet.__wrap(ret[0]);
    }
    /**
     * @param {WMultivectorJet} o
     * @returns {WMultivectorJet}
     */
    lc(o) {
        _assertClass(o, WMultivectorJet);
        const ret = wasm.wmultivectorjet_lc(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivectorJet.__wrap(ret[0]);
    }
    /**
     * @returns {WScalarJet}
     */
    normSquared() {
        const ret = wasm.wmultivectorjet_normSquared(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WScalarJet.__wrap(ret[0]);
    }
    /**
     * @returns {WScalarJet}
     */
    norm() {
        const ret = wasm.wmultivectorjet_norm(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WScalarJet.__wrap(ret[0]);
    }
    /**
     * @returns {WMultivectorJet}
     */
    normalized() {
        const ret = wasm.wmultivectorjet_normalized(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivectorJet.__wrap(ret[0]);
    }
    /**
     * @param {WMultivectorJet} o
     * @returns {WMultivectorJet}
     */
    op(o) {
        _assertClass(o, WMultivectorJet);
        const ret = wasm.wmultivectorjet_op(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivectorJet.__wrap(ret[0]);
    }
    /**
     * @param {number} n
     * @returns {WMultivectorJet}
     */
    pow(n) {
        const ret = wasm.wmultivectorjet_pow(this.__wbg_ptr, n);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivectorJet.__wrap(ret[0]);
    }
    /**
     * @param {WMultivectorJet} o
     * @returns {WMultivectorJet}
     */
    rc(o) {
        _assertClass(o, WMultivectorJet);
        const ret = wasm.wmultivectorjet_rc(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivectorJet.__wrap(ret[0]);
    }
    /**
     * @returns {WMultivectorJet}
     */
    reverse() {
        const ret = wasm.wmultivectorjet_reverse(this.__wbg_ptr);
        return WMultivectorJet.__wrap(ret);
    }
    /**
     * @param {number} value
     * @returns {WMultivectorJet}
     */
    scalarLike(value) {
        const ret = wasm.wmultivectorjet_scalarLike(this.__wbg_ptr, value);
        return WMultivectorJet.__wrap(ret);
    }
    /**
     * The multivector `x M`.
     * @param {WScalarJet} x
     * @param {WMultivector} m
     * @returns {WMultivectorJet}
     */
    static scaled(x, m) {
        _assertClass(x, WScalarJet);
        _assertClass(m, WMultivector);
        const ret = wasm.wmultivectorjet_scaled(x.__wbg_ptr, m.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivectorJet.__wrap(ret[0]);
    }
    /**
     * @returns {WMultivectorJet}
     */
    sin() {
        const ret = wasm.wmultivectorjet_sin(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivectorJet.__wrap(ret[0]);
    }
    /**
     * @returns {WMultivectorJet}
     */
    sinh() {
        const ret = wasm.wmultivectorjet_sinh(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivectorJet.__wrap(ret[0]);
    }
    /**
     * @param {WMultivectorJet} o
     * @returns {WScalarJet}
     */
    sp(o) {
        _assertClass(o, WMultivectorJet);
        const ret = wasm.wmultivectorjet_sp(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WScalarJet.__wrap(ret[0]);
    }
    /**
     * @param {WMultivectorJet} o
     * @returns {WMultivectorJet}
     */
    subtract(o) {
        _assertClass(o, WMultivectorJet);
        const ret = wasm.wmultivectorjet_subtract(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivectorJet.__wrap(ret[0]);
    }
    /**
     * @param {WScalarJet} s
     * @returns {WMultivectorJet}
     */
    timesJet(s) {
        _assertClass(s, WScalarJet);
        const ret = wasm.wmultivectorjet_timesJet(this.__wbg_ptr, s.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivectorJet.__wrap(ret[0]);
    }
    /**
     * @param {number} s
     * @returns {WMultivectorJet}
     */
    times(s) {
        const ret = wasm.wmultivectorjet_times(this.__wbg_ptr, s);
        return WMultivectorJet.__wrap(ret);
    }
    /**
     * @returns {WMultivectorJet}
     */
    undual() {
        const ret = wasm.wmultivectorjet_undual(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivectorJet.__wrap(ret[0]);
    }
    /**
     * @returns {WMultivector}
     */
    value() {
        const ret = wasm.wmultivectorjet_value(this.__wbg_ptr);
        return WMultivector.__wrap(ret);
    }
    /**
     * `value + direction t` up to an order in t.
     * @param {WMultivector} value
     * @param {WMultivector} direction
     * @param {number} order
     * @returns {WMultivectorJet}
     */
    static variable(value, direction, order) {
        _assertClass(value, WMultivector);
        _assertClass(direction, WMultivector);
        const ret = wasm.wmultivectorjet_variable(value.__wbg_ptr, direction.__wbg_ptr, order);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivectorJet.__wrap(ret[0]);
    }
    /**
     * @returns {WMultivectorJet}
     */
    versorInverse() {
        const ret = wasm.wmultivectorjet_versorInverse(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivectorJet.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WMultivectorJet.prototype[Symbol.dispose] = WMultivectorJet.prototype.free;

/**
 * An argument that is a covariance.
 */
export class WNoise {
    static __wrap(ptr) {
        const obj = Object.create(WNoise.prototype);
        obj.__wbg_ptr = ptr;
        WNoiseFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WNoiseFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wnoise_free(ptr, 0);
    }
    /**
     * @param {WCovariance} p
     * @returns {WNoise}
     */
    static any(p) {
        _assertClass(p, WCovariance);
        const ret = wasm.wnoise_any(p.__wbg_ptr);
        return WNoise.__wrap(ret);
    }
    /**
     * The noise that a filter estimates.
     * @param {WNoiseEstimate} e
     * @returns {WNoise}
     */
    static estimate(e) {
        _assertClass(e, WNoiseEstimate);
        const ret = wasm.wnoise_estimate(e.__wbg_ptr);
        return WNoise.__wrap(ret);
    }
    /**
     * The noise `G w` for an estimated noise w.
     * @param {WNoiseEstimate} e
     * @param {Float64Array | number[]} matrix
     * @param {number} rows
     * @returns {WNoise}
     */
    static mapped(e, matrix, rows) {
        _assertClass(e, WNoiseEstimate);
        const val2 = +rows;
        const ptr0 = passArrayF64ToWasm0(matrix, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wnoise_mapped(e.__wbg_ptr, ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WNoise.__wrap(ret[0]);
    }
    /**
     * @param {number} variance
     * @returns {WNoise}
     */
    static same(variance) {
        const ret = wasm.wnoise_same(variance);
        return WNoise.__wrap(ret);
    }
    /**
     * The covariance for n numbers.
     * @param {number} n
     * @returns {WCovariance}
     */
    sized(n) {
        const ret = wasm.wnoise_sized(this.__wbg_ptr, n);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WCovariance.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} variances
     * @returns {WNoise}
     */
    static variances(variances) {
        const ptr0 = passArrayF64ToWasm0(variances, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wnoise_variances(ptr0, len0);
        return WNoise.__wrap(ret);
    }
}
if (Symbol.dispose) WNoise.prototype[Symbol.dispose] = WNoise.prototype.free;

/**
 * A noise covariance that a filter estimates.
 */
export class WNoiseEstimate {
    static __wrap(ptr) {
        const obj = Object.create(WNoiseEstimate.prototype);
        obj.__wbg_ptr = ptr;
        WNoiseEstimateFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    static __unwrap(jsValue) {
        if (!(jsValue instanceof WNoiseEstimate)) {
            return 0;
        }
        return jsValue.__destroy_into_raw();
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WNoiseEstimateFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wnoiseestimate_free(ptr, 0);
    }
    /**
     * @returns {number}
     */
    get dimension() {
        const ret = wasm.wnoiseestimate_dimension(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @returns {boolean}
     */
    get isFixed() {
        const ret = wasm.wnoiseestimate_isFixed(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {Float64Array}
     */
    matrix() {
        const ret = wasm.wnoiseestimate_matrix(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * `structure` is `full`, `diagonal` or `scale`. A group replaces it.
     * @param {number} dimension
     * @param {WNoise} start
     * @param {string} structure
     * @param {WSymmetryGroup | null | undefined} group
     * @param {number} confidence
     * @param {number | null} [memory]
     */
    constructor(dimension, start, structure, group, confidence, memory) {
        _assertClass(start, WNoise);
        const val3 = +dimension;
        const val4 = +confidence;
        const val5 = +(isLikeNone(memory) ? 0 : memory);
        let ptr0, len0, ptr1 = 0;
        try {
            ptr0 = passStringToWasm0(structure, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            if (!isLikeNone(group)) {
                _assertClass(group, WSymmetryGroup);
                ptr1 = group.__destroy_into_raw();
            }
        } catch (e) {
            if (ptr1) wasm.__wbg_wsymmetrygroup_free(ptr1, 1);
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.wnoiseestimate_new(val3, start.__wbg_ptr, ptr0, len0, ptr1, val4, !isLikeNone(memory), val5);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        this.__wbg_ptr = ret[0];
        WNoiseEstimateFinalization.register(this, this.__wbg_ptr, this);
        return this;
    }
    /**
     * Another handle of the same estimate.
     * @returns {WNoiseEstimate}
     */
    same() {
        const ret = wasm.wnoiseestimate_same(this.__wbg_ptr);
        return WNoiseEstimate.__wrap(ret);
    }
    /**
     * @param {boolean} is_fixed
     */
    setFixed(is_fixed) {
        wasm.wnoiseestimate_setFixed(this.__wbg_ptr, is_fixed);
    }
    /**
     * @returns {Float64Array}
     */
    varianceDeviations() {
        const ret = wasm.wnoiseestimate_varianceDeviations(this.__wbg_ptr);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
}
if (Symbol.dispose) WNoiseEstimate.prototype[Symbol.dispose] = WNoiseEstimate.prototype.free;

/**
 * A subspace, a flat or a round object that is closest to some points.
 */
export class WObjectFit {
    static __wrap(ptr) {
        const obj = Object.create(WObjectFit.prototype);
        obj.__wbg_ptr = ptr;
        WObjectFitFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WObjectFitFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wobjectfit_free(ptr, 0);
    }
    /**
     * @returns {WSubspace}
     */
    attitude() {
        const ret = wasm.wobjectfit_attitude(this.__wbg_ptr);
        return WSubspace.__wrap(ret);
    }
    /**
     * @returns {Float64Array}
     */
    center() {
        const ret = wasm.wobjectfit_center(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {Float64Array | number[]} points
     * @param {number} n
     * @param {number} dimension
     * @param {Float64Array | number[] | null} [weights]
     * @returns {WObjectFit}
     */
    static flat(points, n, dimension, weights) {
        const val3 = +n;
        const val4 = +dimension;
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArrayF64ToWasm0(points, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = isLikeNone(weights) ? 0 : passArrayF64ToWasm0(weights, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wobjectfit_flat(ptr0, len0, val3, val4, ptr1, len1);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WObjectFit.__wrap(ret[0]);
    }
    /**
     * @returns {number}
     */
    get radius() {
        const ret = wasm.wobjectfit_radius(this.__wbg_ptr);
        return ret;
    }
    /**
     * A circle has the dimension 2, and a sphere of the space the dimension 3.
     * @param {Float64Array | number[]} points
     * @param {number} n
     * @param {number} dimension
     * @param {Float64Array | number[] | null} [weights]
     * @returns {WObjectFit}
     */
    static round(points, n, dimension, weights) {
        const val3 = +n;
        const val4 = +dimension;
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArrayF64ToWasm0(points, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = isLikeNone(weights) ? 0 : passArrayF64ToWasm0(weights, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wobjectfit_round(ptr0, len0, val3, val4, ptr1, len1);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WObjectFit.__wrap(ret[0]);
    }
    /**
     * @returns {number}
     */
    get squaredError() {
        const ret = wasm.wobjectfit_squaredError(this.__wbg_ptr);
        return ret;
    }
    /**
     * The subspace of a dimension through the origin.
     * @param {Float64Array | number[]} points
     * @param {number} n
     * @param {number} dimension
     * @returns {WObjectFit}
     */
    static subspace(points, n, dimension) {
        const val2 = +n;
        const val3 = +dimension;
        const ptr0 = passArrayF64ToWasm0(points, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wobjectfit_subspace(ptr0, len0, val2, val3);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WObjectFit.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WObjectFit.prototype[Symbol.dispose] = WObjectFit.prototype.free;

/**
 * The generator of a linear flow.
 */
export class WOuterDerivation {
    static __wrap(ptr) {
        const obj = Object.create(WOuterDerivation.prototype);
        obj.__wbg_ptr = ptr;
        WOuterDerivationFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    static __unwrap(jsValue) {
        if (!(jsValue instanceof WOuterDerivation)) {
            return 0;
        }
        return jsValue.__destroy_into_raw();
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WOuterDerivationFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wouterderivation_free(ptr, 0);
    }
    /**
     * @param {WOuterDerivation} other
     * @returns {WOuterDerivation}
     */
    add(other) {
        _assertClass(other, WOuterDerivation);
        const ret = wasm.wouterderivation_add(this.__wbg_ptr, other.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WOuterDerivation.__wrap(ret[0]);
    }
    /**
     * @param {WOuterDerivation} other
     * @returns {WOuterDerivation}
     */
    commutator(other) {
        _assertClass(other, WOuterDerivation);
        const ret = wasm.wouterderivation_commutator(this.__wbg_ptr, other.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WOuterDerivation.__wrap(ret[0]);
    }
    /**
     * @param {number} grade
     * @returns {Float64Array}
     */
    compoundMatrix(grade) {
        const ret = wasm.wouterderivation_compoundMatrix(this.__wbg_ptr, grade);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {WOuterDerivation}
     */
    copy() {
        const ret = wasm.wouterderivation_copy(this.__wbg_ptr);
        return WOuterDerivation.__wrap(ret);
    }
    /**
     * @param {number} time
     * @returns {WSpaceOutermorphism}
     */
    exp(time) {
        const ret = wasm.wouterderivation_exp(this.__wbg_ptr, time);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * @param {WBivector} bivector
     * @returns {WOuterDerivation}
     */
    static fromBivector(bivector) {
        _assertClass(bivector, WBivector);
        const ret = wasm.wouterderivation_fromBivector(bivector.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WOuterDerivation.__wrap(ret[0]);
    }
    /**
     * @param {WSpace} space
     * @param {Float64Array | number[]} matrix
     * @returns {WOuterDerivation}
     */
    static fromMatrix(space, matrix) {
        _assertClass(space, WSpace);
        const ptr0 = passArrayF64ToWasm0(matrix, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wouterderivation_fromMatrix(space.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WOuterDerivation.__wrap(ret[0]);
    }
    /**
     * @returns {boolean}
     */
    generatesIsometries() {
        const ret = wasm.wouterderivation_generatesIsometries(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @param {Float64Array | number[]} times
     * @param {WOuterDerivation[]} samples
     * @returns {WSpaceOutermorphism}
     */
    static magnusExpOfSamples(times, samples) {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArrayF64ToWasm0(times, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayJsValueToWasm0(samples, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__externref_drop_slice(ptr1, len1); wasm.__wbindgen_free(ptr1, len1 * 4, 4); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wouterderivation_magnusExpOfSamples(ptr0, len0, ptr1, len1);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * The flow of a derivation that depends on the time. This call takes over the derivations that the function returns.
     * @param {Function} rate
     * @param {number} start
     * @param {number} end
     * @param {number} steps
     * @returns {WSpaceOutermorphism}
     */
    static magnusExp(rate, start, end, steps) {
        const ret = wasm.wouterderivation_magnusExp(rate, start, end, steps);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * @param {WBivector} x
     * @returns {WBivector}
     */
    mapBivector(x) {
        _assertClass(x, WBivector);
        const ret = wasm.wouterderivation_mapBivector(this.__wbg_ptr, x.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBivector.__wrap(ret[0]);
    }
    /**
     * @param {WMultivector} x
     * @returns {WMultivector}
     */
    mapMultivector(x) {
        _assertClass(x, WMultivector);
        const ret = wasm.wouterderivation_mapMultivector(this.__wbg_ptr, x.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @returns {Float64Array}
     */
    matrix() {
        const ret = wasm.wouterderivation_matrix(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {WSubspace} x
     * @returns {WSubspaceTangent}
     */
    rateOf(x) {
        _assertClass(x, WSubspace);
        const ret = wasm.wouterderivation_rateOf(this.__wbg_ptr, x.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspaceTangent.__wrap(ret[0]);
    }
    /**
     * @returns {WBivector}
     */
    skewBivector() {
        const ret = wasm.wouterderivation_skewBivector(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBivector.__wrap(ret[0]);
    }
    /**
     * @returns {WSpace}
     */
    space() {
        const ret = wasm.wouterderivation_space(this.__wbg_ptr);
        return WSpace.__wrap(ret);
    }
    /**
     * @returns {WOuterDerivation}
     */
    symmetricPart() {
        const ret = wasm.wouterderivation_symmetricPart(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WOuterDerivation.__wrap(ret[0]);
    }
    /**
     * @param {number} factor
     * @returns {WOuterDerivation}
     */
    times(factor) {
        const ret = wasm.wouterderivation_times(this.__wbg_ptr, factor);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WOuterDerivation.__wrap(ret[0]);
    }
    /**
     * @returns {WSpaceOutermorphism}
     */
    toOutermorphism() {
        const ret = wasm.wouterderivation_toOutermorphism(this.__wbg_ptr);
        return WSpaceOutermorphism.__wrap(ret);
    }
    /**
     * @returns {number}
     */
    trace() {
        const ret = wasm.wouterderivation_trace(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
}
if (Symbol.dispose) WOuterDerivation.prototype[Symbol.dispose] = WOuterDerivation.prototype.free;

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
 * The principal directions and stretches of a map.
 */
export class WOutermorphismSvd {
    static __wrap(ptr) {
        const obj = Object.create(WOutermorphismSvd.prototype);
        obj.__wbg_ptr = ptr;
        WOutermorphismSvdFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WOutermorphismSvdFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_woutermorphismsvd_free(ptr, 0);
    }
    /**
     * @param {number} grade
     * @returns {WSubspace}
     */
    inputSubspace(grade) {
        const ret = wasm.woutermorphismsvd_inputSubspace(this.__wbg_ptr, grade);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @returns {Float64Array}
     */
    inputVectors() {
        const ret = wasm.woutermorphismsvd_inputVectors(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {number} grade
     * @returns {number}
     */
    largestGain(grade) {
        const ret = wasm.woutermorphismsvd_largestGain(this.__wbg_ptr, grade);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * @param {number} grade
     * @returns {WSubspace}
     */
    outputSubspace(grade) {
        const ret = wasm.woutermorphismsvd_outputSubspace(this.__wbg_ptr, grade);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @returns {Float64Array}
     */
    outputVectors() {
        const ret = wasm.woutermorphismsvd_outputVectors(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {number}
     */
    get rank() {
        const ret = wasm.woutermorphismsvd_rank(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @returns {Float64Array}
     */
    singularValues() {
        const ret = wasm.woutermorphismsvd_singularValues(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {number} grade
     * @returns {number}
     */
    smallestGain(grade) {
        const ret = wasm.woutermorphismsvd_smallestGain(this.__wbg_ptr, grade);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
}
if (Symbol.dispose) WOutermorphismSvd.prototype[Symbol.dispose] = WOutermorphismSvd.prototype.free;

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
 * The estimate of the components of a polyphase signal.
 */
export class WPolyphaseEstimate {
    static __wrap(ptr) {
        const obj = Object.create(WPolyphaseEstimate.prototype);
        obj.__wbg_ptr = ptr;
        WPolyphaseEstimateFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WPolyphaseEstimateFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wpolyphaseestimate_free(ptr, 0);
    }
    /**
     * @returns {Float64Array}
     */
    amplitudeDeviations() {
        const ret = wasm.wpolyphaseestimate_amplitudeDeviations(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {Float64Array}
     */
    amplitudes() {
        const ret = wasm.wpolyphaseestimate_amplitudes(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * The path of the phases at one frequency as an uncertain ellipse.
     * @param {number} harmonic
     * @param {number} tone
     * @returns {WUncertainEllipse}
     */
    ellipse(harmonic, tone) {
        const ret = wasm.wpolyphaseestimate_ellipse(this.__wbg_ptr, harmonic, tone);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WUncertainEllipse.__wrap(ret[0]);
    }
    /**
     * @returns {Float64Array}
     */
    frequencies() {
        const ret = wasm.wpolyphaseestimate_frequencies(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {Float64Array}
     */
    frequencyDeviations() {
        const ret = wasm.wpolyphaseestimate_frequencyDeviations(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * The phasors of the phases at one frequency.
     * @param {number} harmonic
     * @param {number} tone
     * @returns {WComplexArray}
     */
    phasePhasors(harmonic, tone) {
        const ret = wasm.wpolyphaseestimate_phasePhasors(this.__wbg_ptr, harmonic, tone);
        return WComplexArray.__wrap(ret);
    }
    /**
     * @returns {Float64Array}
     */
    phaseValues() {
        const ret = wasm.wpolyphaseestimate_phaseValues(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {WComplexArray}
     */
    phasors() {
        const ret = wasm.wpolyphaseestimate_phasors(this.__wbg_ptr);
        return WComplexArray.__wrap(ret);
    }
    /**
     * @returns {WComplexArray}
     */
    synchronousPhasors() {
        const ret = wasm.wpolyphaseestimate_synchronousPhasors(this.__wbg_ptr);
        return WComplexArray.__wrap(ret);
    }
    /**
     * @returns {number}
     */
    get time() {
        const ret = wasm.wpolyphaseestimate_time(this.__wbg_ptr);
        return ret;
    }
}
if (Symbol.dispose) WPolyphaseEstimate.prototype[Symbol.dispose] = WPolyphaseEstimate.prototype.free;

/**
 * The filter for the sequences, harmonics and frequencies of a polyphase signal.
 */
export class WPolyphaseTracker {
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WPolyphaseTrackerFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wpolyphasetracker_free(ptr, 0);
    }
    /**
     * @returns {WPolyphaseEstimate}
     */
    estimate() {
        const ret = wasm.wpolyphasetracker_estimate(this.__wbg_ptr);
        return WPolyphaseEstimate.__wrap(ret);
    }
    /**
     * @returns {number}
     */
    get logLikelihood() {
        const ret = wasm.wpolyphasetracker_logLikelihood(this.__wbg_ptr);
        return ret;
    }
    /**
     * `components` has the sequence, the harmonic and the tone of each component, packed.
     * @param {number} rate
     * @param {Float64Array | number[]} frequencies
     * @param {number} phases
     * @param {WNoise} noise
     * @param {Float64Array | number[]} components
     * @param {Float64Array | number[]} amplitude_noise
     * @param {Float64Array | number[] | null | undefined} frequency_deviation
     * @param {Float64Array | number[] | null | undefined} frequency_noise
     * @param {WNoise | null | undefined} phasor_noise
     * @param {Float64Array | number[] | null | undefined} outliers
     * @param {boolean} history
     */
    constructor(rate, frequencies, phases, noise, components, amplitude_noise, frequency_deviation, frequency_noise, phasor_noise, outliers, history) {
        _assertClass(noise, WNoise);
        const val8 = +rate;
        const val9 = +phases;
        const val10 = +history;
        let ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3, ptr4, len4, ptr5 = 0, ptr6, len6;
        try {
            ptr0 = passArrayF64ToWasm0(frequencies, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(components, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = passArrayF64ToWasm0(amplitude_noise, wasm.__wbindgen_malloc);
            len2 = WASM_VECTOR_LEN;
            ptr3 = isLikeNone(frequency_deviation) ? 0 : passArrayF64ToWasm0(frequency_deviation, wasm.__wbindgen_malloc);
            len3 = WASM_VECTOR_LEN;
            ptr4 = isLikeNone(frequency_noise) ? 0 : passArrayF64ToWasm0(frequency_noise, wasm.__wbindgen_malloc);
            len4 = WASM_VECTOR_LEN;
            if (!isLikeNone(phasor_noise)) {
                _assertClass(phasor_noise, WNoise);
                ptr5 = phasor_noise.__destroy_into_raw();
            }
            ptr6 = isLikeNone(outliers) ? 0 : passArrayF64ToWasm0(outliers, wasm.__wbindgen_malloc);
            len6 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr6) { wasm.__wbindgen_free(ptr6, len6 * 8, 8); }
            if (ptr5) wasm.__wbg_wnoise_free(ptr5, 1);
            if (ptr4) { wasm.__wbindgen_free(ptr4, len4 * 8, 8); }
            if (ptr3) { wasm.__wbindgen_free(ptr3, len3 * 8, 8); }
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 8, 8); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wpolyphasetracker_new(val8, ptr0, len0, val9, noise.__wbg_ptr, ptr1, len1, ptr2, len2, ptr3, len3, ptr4, len4, ptr5, ptr6, len6, val10);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        this.__wbg_ptr = ret[0];
        WPolyphaseTrackerFinalization.register(this, this.__wbg_ptr, this);
        return this;
    }
    /**
     * @returns {WPolyphaseEstimate[]}
     */
    smooth() {
        const ret = wasm.wpolyphasetracker_smooth(this.__wbg_ptr);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayJsValueFromWasm0(ret[0], ret[1]);
        wasm.__wbindgen_free(ret[0], ret[1] * 4, 4);
        return v1;
    }
    /**
     * @param {WFitReport} report
     */
    tell(report) {
        _assertClass(report, WFitReport);
        wasm.wpolyphasetracker_tell(this.__wbg_ptr, report.__wbg_ptr);
    }
    /**
     * The estimates after each of T packed samples.
     * @param {Float64Array | number[]} samples
     * @param {number} phases
     * @param {number | null} [gate]
     * @returns {WPolyphaseEstimate[]}
     */
    track(samples, phases, gate) {
        const val2 = +phases;
        const val3 = +(isLikeNone(gate) ? 0 : gate);
        const ptr0 = passArrayF64ToWasm0(samples, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wpolyphasetracker_track(this.__wbg_ptr, ptr0, len0, val2, !isLikeNone(gate), val3);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v4 = getArrayJsValueFromWasm0(ret[0], ret[1]);
        wasm.__wbindgen_free(ret[0], ret[1] * 4, 4);
        return v4;
    }
    /**
     * One sample of all phases. NaN means that a phase is missing.
     * @param {Float64Array | number[]} sample
     * @param {number | null} [gate]
     * @returns {WUpdateResult}
     */
    update(sample, gate) {
        const val2 = +(isLikeNone(gate) ? 0 : gate);
        const ptr0 = passArrayF64ToWasm0(sample, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wpolyphasetracker_update(this.__wbg_ptr, ptr0, len0, !isLikeNone(gate), val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WUpdateResult.__wrap(ret[0]);
    }
    /**
     * @returns {boolean}
     */
    get usesModes() {
        const ret = wasm.wpolyphasetracker_usesModes(this.__wbg_ptr);
        return ret !== 0;
    }
}
if (Symbol.dispose) WPolyphaseTracker.prototype[Symbol.dispose] = WPolyphaseTracker.prototype.free;

export class WPoseSymmetry {
    static __wrap(ptr) {
        const obj = Object.create(WPoseSymmetry.prototype);
        obj.__wbg_ptr = ptr;
        WPoseSymmetryFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WPoseSymmetryFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wposesymmetry_free(ptr, 0);
    }
    /**
     * @param {WNoise} p
     * @returns {number}
     */
    defect(p) {
        _assertClass(p, WNoise);
        const ret = wasm.wposesymmetry_defect(this.__wbg_ptr, p.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * @returns {number}
     */
    get modeCount() {
        const ret = wasm.wposesymmetry_modeCount(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * The number of rotations and reflections that keep the markers.
     * @returns {number}
     */
    get order() {
        const ret = wasm.wposesymmetry_order(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * 1 for the entries of a covariance at the centre that can be different from zero.
     * @returns {Uint8Array}
     */
    pattern() {
        const ret = wasm.wposesymmetry_pattern(this.__wbg_ptr);
        var v1 = getArrayU8FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 1, 1);
        return v1;
    }
}
if (Symbol.dispose) WPoseSymmetry.prototype[Symbol.dispose] = WPoseSymmetry.prototype.free;

/**
 * The next state, its derivative and the noise, as a function for `predictWith` returns them.
 */
export class WPrediction {
    static __unwrap(jsValue) {
        if (!(jsValue instanceof WPrediction)) {
            return 0;
        }
        return jsValue.__destroy_into_raw();
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WPredictionFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wprediction_free(ptr, 0);
    }
    /**
     * @param {WState} state
     * @param {Float64Array | number[]} matrix
     * @param {WNoise} noise
     */
    constructor(state, matrix, noise) {
        _assertClass(state, WState);
        _assertClass(noise, WNoise);
        const ptr0 = passArrayF64ToWasm0(matrix, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wprediction_new(state.__wbg_ptr, ptr0, len0, noise.__wbg_ptr);
        this.__wbg_ptr = ret;
        WPredictionFinalization.register(this, this.__wbg_ptr, this);
        return this;
    }
}
if (Symbol.dispose) WPrediction.prototype[Symbol.dispose] = WPrediction.prototype.free;

/**
 * The values and axes of a symmetric form.
 */
export class WPrincipalAxes {
    static __wrap(ptr) {
        const obj = Object.create(WPrincipalAxes.prototype);
        obj.__wbg_ptr = ptr;
        WPrincipalAxesFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WPrincipalAxesFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wprincipalaxes_free(ptr, 0);
    }
    /**
     * The subspace of the axes `start, …, end - 1`.
     * @param {number} start
     * @param {number} end
     * @returns {WSubspace}
     */
    subspace(start, end) {
        const ret = wasm.wprincipalaxes_subspace(this.__wbg_ptr, start, end);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @returns {Float64Array}
     */
    values() {
        const ret = wasm.wprincipalaxes_values(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {Float64Array}
     */
    vectors() {
        const ret = wasm.wprincipalaxes_vectors(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {Float64Array | number[]} values
     * @returns {WBilinearForm}
     */
    withValues(values) {
        const ptr0 = passArrayF64ToWasm0(values, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wprincipalaxes_withValues(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBilinearForm.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WPrincipalAxes.prototype[Symbol.dispose] = WPrincipalAxes.prototype.free;

/**
 * An affine map, a homography or a camera.
 */
export class WProjectiveMap {
    static __wrap(ptr) {
        const obj = Object.create(WProjectiveMap.prototype);
        obj.__wbg_ptr = ptr;
        WProjectiveMapFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WProjectiveMapFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wprojectivemap_free(ptr, 0);
    }
    /**
     * @param {WPga} space
     * @param {Float64Array | number[] | null | undefined} linear
     * @param {Float64Array | number[] | null | undefined} translation
     * @param {WPga} output
     * @returns {WProjectiveMap}
     */
    static affine(space, linear, translation, output) {
        _assertClass(space, WPga);
        _assertClass(output, WPga);
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = isLikeNone(linear) ? 0 : passArrayF64ToWasm0(linear, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = isLikeNone(translation) ? 0 : passArrayF64ToWasm0(translation, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wprojectivemap_affine(space.__wbg_ptr, ptr0, len0, ptr1, len1, output.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WProjectiveMap.__wrap(ret[0]);
    }
    /**
     * The calibration, the rotation and the translation, one after the other.
     * @returns {Float64Array}
     */
    cameraParameters() {
        const ret = wasm.wprojectivemap_cameraParameters(this.__wbg_ptr);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {WPga} space
     * @param {Float64Array | number[]} calibration
     * @param {Float64Array | number[] | null} [rotation]
     * @param {Float64Array | number[] | null} [translation]
     * @returns {WProjectiveMap}
     */
    static camera(space, calibration, rotation, translation) {
        _assertClass(space, WPga);
        let ptr0, len0, ptr1, len1, ptr2, len2;
        try {
            ptr0 = passArrayF64ToWasm0(calibration, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = isLikeNone(rotation) ? 0 : passArrayF64ToWasm0(rotation, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = isLikeNone(translation) ? 0 : passArrayF64ToWasm0(translation, wasm.__wbindgen_malloc);
            len2 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 8, 8); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wprojectivemap_camera(space.__wbg_ptr, ptr0, len0, ptr1, len1, ptr2, len2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WProjectiveMap.__wrap(ret[0]);
    }
    /**
     * @returns {Float64Array}
     */
    center() {
        const ret = wasm.wprojectivemap_center(this.__wbg_ptr);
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
    get cols() {
        const ret = wasm.wprojectivemap_cols(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @param {WProjectiveMap} first
     * @returns {WProjectiveMap}
     */
    compose(first) {
        _assertClass(first, WProjectiveMap);
        const ret = wasm.wprojectivemap_compose(this.__wbg_ptr, first.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WProjectiveMap.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} points
     * @returns {Float64Array}
     */
    depths(points) {
        const ptr0 = passArrayF64ToWasm0(points, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wprojectivemap_depths(this.__wbg_ptr, ptr0, len0);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v2;
    }
    /**
     * @param {WPga} space
     * @param {Float64Array | number[]} matrix
     * @param {WPga} output
     * @returns {WProjectiveMap}
     */
    static homography(space, matrix, output) {
        _assertClass(space, WPga);
        _assertClass(output, WPga);
        const ptr0 = passArrayF64ToWasm0(matrix, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wprojectivemap_homography(space.__wbg_ptr, ptr0, len0, output.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WProjectiveMap.__wrap(ret[0]);
    }
    /**
     * @returns {WPga}
     */
    inputSpace() {
        const ret = wasm.wprojectivemap_inputSpace(this.__wbg_ptr);
        return WPga.__wrap(ret);
    }
    /**
     * @param {WProjectiveMap} other
     * @param {number} t
     * @returns {WProjectiveMap}
     */
    interpolate(other, t) {
        _assertClass(other, WProjectiveMap);
        const ret = wasm.wprojectivemap_interpolate(this.__wbg_ptr, other.__wbg_ptr, t);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WProjectiveMap.__wrap(ret[0]);
    }
    /**
     * @returns {WProjectiveMap}
     */
    inverse() {
        const ret = wasm.wprojectivemap_inverse(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WProjectiveMap.__wrap(ret[0]);
    }
    /**
     * @returns {boolean}
     */
    get isAffine() {
        const ret = wasm.wprojectivemap_isAffine(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {WSpaceOutermorphism}
     */
    linearPart() {
        const ret = wasm.wprojectivemap_linearPart(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * @param {WSubspace} flat
     * @returns {WSubspace}
     */
    mapDualFlat(flat) {
        _assertClass(flat, WSubspace);
        const ret = wasm.wprojectivemap_mapDualFlat(this.__wbg_ptr, flat.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {WSubspaceTangent} flat
     * @returns {WSubspaceTangent}
     */
    mapFlatTangent(flat) {
        _assertClass(flat, WSubspaceTangent);
        const ret = wasm.wprojectivemap_mapFlatTangent(this.__wbg_ptr, flat.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspaceTangent.__wrap(ret[0]);
    }
    /**
     * @param {WSubspace} flat
     * @returns {WSubspace}
     */
    mapFlat(flat) {
        _assertClass(flat, WSubspace);
        const ret = wasm.wprojectivemap_mapFlat(this.__wbg_ptr, flat.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} points
     * @returns {Float64Array}
     */
    mapPoints(points) {
        const ptr0 = passArrayF64ToWasm0(points, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wprojectivemap_mapPoints(this.__wbg_ptr, ptr0, len0);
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
    matrix() {
        const ret = wasm.wprojectivemap_matrix(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {WPga} space
     * @param {WSimilitude} motor
     * @returns {WProjectiveMap}
     */
    static ofMotor(space, motor) {
        _assertClass(space, WPga);
        _assertClass(motor, WSimilitude);
        const ret = wasm.wprojectivemap_ofMotor(space.__wbg_ptr, motor.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WProjectiveMap.__wrap(ret[0]);
    }
    /**
     * @returns {WSpaceOutermorphism}
     */
    outermorphism() {
        const ret = wasm.wprojectivemap_outermorphism(this.__wbg_ptr);
        return WSpaceOutermorphism.__wrap(ret);
    }
    /**
     * @returns {WPga}
     */
    outputSpace() {
        const ret = wasm.wprojectivemap_outputSpace(this.__wbg_ptr);
        return WPga.__wrap(ret);
    }
    /**
     * @param {WSubspace} flat
     * @returns {WSubspace}
     */
    pullBackDualFlat(flat) {
        _assertClass(flat, WSubspace);
        const ret = wasm.wprojectivemap_pullBackDualFlat(this.__wbg_ptr, flat.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {WSubspace} flat
     * @returns {WSubspace}
     */
    pullBackFlat(flat) {
        _assertClass(flat, WSubspace);
        const ret = wasm.wprojectivemap_pullBackFlat(this.__wbg_ptr, flat.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @returns {number}
     */
    get rows() {
        const ret = wasm.wprojectivemap_rows(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @returns {WSimilitude | undefined}
     */
    tryToMotor() {
        const ret = wasm.wprojectivemap_tryToMotor(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0] === 0 ? undefined : WSimilitude.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WProjectiveMap.prototype[Symbol.dispose] = WProjectiveMap.prototype.free;

/**
 * The filter for a model that is constant in a rotating frame.
 */
export class WRotatingFrameFilter {
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WRotatingFrameFilterFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wrotatingframefilter_free(ptr, 0);
    }
    /**
     * @returns {WVectorEstimate}
     */
    estimate() {
        const ret = wasm.wrotatingframefilter_estimate(this.__wbg_ptr);
        return WVectorEstimate.__wrap(ret);
    }
    /**
     * @returns {WVectorEstimate}
     */
    frameEstimate() {
        const ret = wasm.wrotatingframefilter_frameEstimate(this.__wbg_ptr);
        return WVectorEstimate.__wrap(ret);
    }
    /**
     * @param {Float64Array | number[]} mean
     * @param {WNoise} covariance
     * @param {WFilterStep} step
     * @param {Float64Array | number[]} rotation
     * @param {Float64Array | number[]} measurement_rotation
     * @param {boolean} steady
     */
    constructor(mean, covariance, step, rotation, measurement_rotation, steady) {
        _assertClass(covariance, WNoise);
        _assertClass(step, WFilterStep);
        const val4 = +steady;
        let ptr0, len0, ptr1, len1, ptr2, len2;
        try {
            ptr0 = passArrayF64ToWasm0(mean, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(rotation, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = passArrayF64ToWasm0(measurement_rotation, wasm.__wbindgen_malloc);
            len2 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 8, 8); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wrotatingframefilter_new(ptr0, len0, covariance.__wbg_ptr, step.__wbg_ptr, ptr1, len1, ptr2, len2, val4);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        this.__wbg_ptr = ret[0];
        WRotatingFrameFilterFinalization.register(this, this.__wbg_ptr, this);
        return this;
    }
    /**
     * @param {Float64Array | number[] | null} [offset]
     */
    predict(offset) {
        var ptr0 = isLikeNone(offset) ? 0 : passArrayF64ToWasm0(offset, wasm.__wbindgen_malloc);
        var len0 = WASM_VECTOR_LEN;
        const ret = wasm.wrotatingframefilter_predict(this.__wbg_ptr, ptr0, len0);
        if (ret[1]) {
            throw takeFromExternrefTable0(ret[0]);
        }
    }
    /**
     * @returns {WVectorEstimate[]}
     */
    smooth() {
        const ret = wasm.wrotatingframefilter_smooth(this.__wbg_ptr);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayJsValueFromWasm0(ret[0], ret[1]);
        wasm.__wbindgen_free(ret[0], ret[1] * 4, 4);
        return v1;
    }
    /**
     * @returns {WSteadyState}
     */
    steadyState() {
        const ret = wasm.wrotatingframefilter_steadyState(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSteadyState.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} measured
     * @param {Float64Array | number[] | null} [outliers]
     * @returns {WUpdateResult}
     */
    update(measured, outliers) {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArrayF64ToWasm0(measured, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = isLikeNone(outliers) ? 0 : passArrayF64ToWasm0(outliers, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wrotatingframefilter_update(this.__wbg_ptr, ptr0, len0, ptr1, len1);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WUpdateResult.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WRotatingFrameFilter.prototype[Symbol.dispose] = WRotatingFrameFilter.prototype.free;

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

/**
 * The filter for a circle, a sphere or another round object.
 */
export class WRoundFilter {
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WRoundFilterFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wroundfilter_free(ptr, 0);
    }
    /**
     * @returns {Float64Array}
     */
    center() {
        const ret = wasm.wroundfilter_center(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {WCovariance}
     */
    covariance() {
        const ret = wasm.wroundfilter_covariance(this.__wbg_ptr);
        return WCovariance.__wrap(ret);
    }
    /**
     * @returns {WSubspace | undefined}
     */
    direction() {
        const ret = wasm.wroundfilter_direction(this.__wbg_ptr);
        return ret === 0 ? undefined : WSubspace.__wrap(ret);
    }
    /**
     * `direction` is the plane of a circle. It is missing for a sphere of the full dimension.
     * @param {WCga} space
     * @param {number} dimension
     * @param {Float64Array | number[]} center
     * @param {WSubspace | null | undefined} direction
     * @param {number} radius
     * @param {WNoise} covariance
     * @param {string} mode
     * @param {Float64Array | number[] | null | undefined} outliers
     * @param {boolean} history
     */
    constructor(space, dimension, center, direction, radius, covariance, mode, outliers, history) {
        _assertClass(space, WCga);
        _assertClass(covariance, WNoise);
        const val5 = +dimension;
        const val6 = +radius;
        const val7 = +history;
        let ptr0, len0, ptr1 = 0, ptr2, len2, ptr3, len3;
        try {
            ptr0 = passArrayF64ToWasm0(center, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            if (!isLikeNone(direction)) {
                _assertClass(direction, WSubspace);
                ptr1 = direction.__destroy_into_raw();
            }
            ptr2 = passStringToWasm0(mode, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len2 = WASM_VECTOR_LEN;
            ptr3 = isLikeNone(outliers) ? 0 : passArrayF64ToWasm0(outliers, wasm.__wbindgen_malloc);
            len3 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr3) { wasm.__wbindgen_free(ptr3, len3 * 8, 8); }
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 1, 1); }
            if (ptr1) wasm.__wbg_wsubspace_free(ptr1, 1);
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wroundfilter_new(space.__wbg_ptr, val5, ptr0, len0, ptr1, val6, covariance.__wbg_ptr, ptr2, len2, ptr3, len3, val7);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        this.__wbg_ptr = ret[0];
        WRoundFilterFinalization.register(this, this.__wbg_ptr, this);
        return this;
    }
    /**
     * The object moves with an uncertain motion of a [`WMotorStates`].
     * @param {WMotorStates} states
     * @param {WSimilitude} motion
     * @param {WNoise} covariance
     */
    predictMotion(states, motion, covariance) {
        _assertClass(states, WMotorStates);
        _assertClass(motion, WSimilitude);
        _assertClass(covariance, WNoise);
        const ret = wasm.wroundfilter_predictMotion(this.__wbg_ptr, states.__wbg_ptr, motion.__wbg_ptr, covariance.__wbg_ptr);
        if (ret[1]) {
            throw takeFromExternrefTable0(ret[0]);
        }
    }
    /**
     * @returns {number}
     */
    radius() {
        const ret = wasm.wroundfilter_radius(this.__wbg_ptr);
        return ret;
    }
    /**
     * @param {WFitReport} report
     */
    tell(report) {
        _assertClass(report, WFitReport);
        wasm.wroundfilter_tell(this.__wbg_ptr, report.__wbg_ptr);
    }
    /**
     * Measured points of the object, packed.
     * @param {Float64Array | number[]} points
     * @param {WNoise} variance
     * @returns {WUpdateResult}
     */
    updatePoints(points, variance) {
        _assertClass(variance, WNoise);
        const ptr0 = passArrayF64ToWasm0(points, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wroundfilter_updatePoints(this.__wbg_ptr, ptr0, len0, variance.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WUpdateResult.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WRoundFilter.prototype[Symbol.dispose] = WRoundFilter.prototype.free;

/**
 * A number with its derivatives.
 */
export class WScalarJet {
    static __wrap(ptr) {
        const obj = Object.create(WScalarJet.prototype);
        obj.__wbg_ptr = ptr;
        WScalarJetFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    static __unwrap(jsValue) {
        if (!(jsValue instanceof WScalarJet)) {
            return 0;
        }
        return jsValue.__destroy_into_raw();
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WScalarJetFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wscalarjet_free(ptr, 0);
    }
    /**
     * @returns {WScalarJet}
     */
    abs() {
        const ret = wasm.wscalarjet_abs(this.__wbg_ptr);
        return WScalarJet.__wrap(ret);
    }
    /**
     * @returns {WScalarJet}
     */
    acos() {
        const ret = wasm.wscalarjet_acos(this.__wbg_ptr);
        return WScalarJet.__wrap(ret);
    }
    /**
     * @returns {WScalarJet}
     */
    acosh() {
        const ret = wasm.wscalarjet_acosh(this.__wbg_ptr);
        return WScalarJet.__wrap(ret);
    }
    /**
     * @param {number} s
     * @returns {WScalarJet}
     */
    addNumber(s) {
        const ret = wasm.wscalarjet_addNumber(this.__wbg_ptr, s);
        return WScalarJet.__wrap(ret);
    }
    /**
     * @param {WScalarJet} o
     * @returns {WScalarJet}
     */
    add(o) {
        _assertClass(o, WScalarJet);
        const ret = wasm.wscalarjet_add(this.__wbg_ptr, o.__wbg_ptr);
        return WScalarJet.__wrap(ret);
    }
    /**
     * @returns {WScalarJet}
     */
    asin() {
        const ret = wasm.wscalarjet_asin(this.__wbg_ptr);
        return WScalarJet.__wrap(ret);
    }
    /**
     * @returns {WScalarJet}
     */
    asinh() {
        const ret = wasm.wscalarjet_asinh(this.__wbg_ptr);
        return WScalarJet.__wrap(ret);
    }
    /**
     * @param {WScalarJet} x
     * @returns {WScalarJet}
     */
    atan2(x) {
        _assertClass(x, WScalarJet);
        const ret = wasm.wscalarjet_atan2(this.__wbg_ptr, x.__wbg_ptr);
        return WScalarJet.__wrap(ret);
    }
    /**
     * @returns {WScalarJet}
     */
    atan() {
        const ret = wasm.wscalarjet_atan(this.__wbg_ptr);
        return WScalarJet.__wrap(ret);
    }
    /**
     * @returns {WScalarJet}
     */
    atanh() {
        const ret = wasm.wscalarjet_atanh(this.__wbg_ptr);
        return WScalarJet.__wrap(ret);
    }
    /**
     * @returns {Float64Array}
     */
    coefficients() {
        const ret = wasm.wscalarjet_coefficients(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {number} value
     * @returns {WScalarJet}
     */
    constantLike(value) {
        const ret = wasm.wscalarjet_constantLike(this.__wbg_ptr, value);
        return WScalarJet.__wrap(ret);
    }
    /**
     * @returns {WScalarJet}
     */
    copy() {
        const ret = wasm.wscalarjet_copy(this.__wbg_ptr);
        return WScalarJet.__wrap(ret);
    }
    /**
     * @returns {WScalarJet}
     */
    cos() {
        const ret = wasm.wscalarjet_cos(this.__wbg_ptr);
        return WScalarJet.__wrap(ret);
    }
    /**
     * @returns {WScalarJet}
     */
    cosh() {
        const ret = wasm.wscalarjet_cosh(this.__wbg_ptr);
        return WScalarJet.__wrap(ret);
    }
    /**
     * @param {number} k
     * @returns {number}
     */
    derivative(k) {
        const ret = wasm.wscalarjet_derivative(this.__wbg_ptr, k);
        return ret;
    }
    /**
     * @param {WScalarJet} o
     * @returns {WScalarJet}
     */
    divide(o) {
        _assertClass(o, WScalarJet);
        const ret = wasm.wscalarjet_divide(this.__wbg_ptr, o.__wbg_ptr);
        return WScalarJet.__wrap(ret);
    }
    /**
     * @returns {WScalarJet}
     */
    exp() {
        const ret = wasm.wscalarjet_exp(this.__wbg_ptr);
        return WScalarJet.__wrap(ret);
    }
    /**
     * A number with its first derivatives along several directions.
     * @param {number} value
     * @param {Float64Array | number[]} rates
     * @returns {WScalarJet}
     */
    static fromRates(value, rates) {
        const val2 = +value;
        const ptr0 = passArrayF64ToWasm0(rates, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wscalarjet_fromRates(val2, ptr0, len0);
        return WScalarJet.__wrap(ret);
    }
    /**
     * @returns {WScalarJet}
     */
    log() {
        const ret = wasm.wscalarjet_log(this.__wbg_ptr);
        return WScalarJet.__wrap(ret);
    }
    /**
     * @param {number} p
     * @returns {WScalarJet}
     */
    pow(p) {
        const ret = wasm.wscalarjet_pow(this.__wbg_ptr, p);
        return WScalarJet.__wrap(ret);
    }
    /**
     * @returns {WScalarJet}
     */
    recip() {
        const ret = wasm.wscalarjet_recip(this.__wbg_ptr);
        return WScalarJet.__wrap(ret);
    }
    /**
     * @returns {WScalarJet}
     */
    sin() {
        const ret = wasm.wscalarjet_sin(this.__wbg_ptr);
        return WScalarJet.__wrap(ret);
    }
    /**
     * @returns {WScalarJet}
     */
    sinh() {
        const ret = wasm.wscalarjet_sinh(this.__wbg_ptr);
        return WScalarJet.__wrap(ret);
    }
    /**
     * @returns {WScalarJet}
     */
    sqrt() {
        const ret = wasm.wscalarjet_sqrt(this.__wbg_ptr);
        return WScalarJet.__wrap(ret);
    }
    /**
     * @param {WScalarJet} o
     * @returns {WScalarJet}
     */
    subtract(o) {
        _assertClass(o, WScalarJet);
        const ret = wasm.wscalarjet_subtract(this.__wbg_ptr, o.__wbg_ptr);
        return WScalarJet.__wrap(ret);
    }
    /**
     * @returns {WScalarJet}
     */
    tan() {
        const ret = wasm.wscalarjet_tan(this.__wbg_ptr);
        return WScalarJet.__wrap(ret);
    }
    /**
     * @returns {WScalarJet}
     */
    tanh() {
        const ret = wasm.wscalarjet_tanh(this.__wbg_ptr);
        return WScalarJet.__wrap(ret);
    }
    /**
     * @param {number} s
     * @returns {WScalarJet}
     */
    timesNumber(s) {
        const ret = wasm.wscalarjet_timesNumber(this.__wbg_ptr, s);
        return WScalarJet.__wrap(ret);
    }
    /**
     * @param {WScalarJet} o
     * @returns {WScalarJet}
     */
    times(o) {
        _assertClass(o, WScalarJet);
        const ret = wasm.wscalarjet_times(this.__wbg_ptr, o.__wbg_ptr);
        return WScalarJet.__wrap(ret);
    }
    /**
     * @returns {number}
     */
    get value() {
        const ret = wasm.wscalarjet_value(this.__wbg_ptr);
        return ret;
    }
    /**
     * `value + rate t` up to an order in t.
     * @param {number} value
     * @param {number} rate
     * @param {number} order
     * @returns {WScalarJet}
     */
    static variable(value, rate, order) {
        const ret = wasm.wscalarjet_variable(value, rate, order);
        return WScalarJet.__wrap(ret);
    }
}
if (Symbol.dispose) WScalarJet.prototype[Symbol.dispose] = WScalarJet.prototype.free;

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

/**
 * A versor with its rates.
 */
export class WSimilitudeTangent {
    static __wrap(ptr) {
        const obj = Object.create(WSimilitudeTangent.prototype);
        obj.__wbg_ptr = ptr;
        WSimilitudeTangentFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WSimilitudeTangentFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wsimilitudetangent_free(ptr, 0);
    }
    /**
     * @param {WSimilitudeTangent} o
     * @returns {WSimilitudeTangent}
     */
    compose(o) {
        _assertClass(o, WSimilitudeTangent);
        const ret = wasm.wsimilitudetangent_compose(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitudeTangent.__wrap(ret[0]);
    }
    /**
     * @param {WSimilitude} value
     * @param {number} count
     * @returns {WSimilitudeTangent}
     */
    static constant(value, count) {
        _assertClass(value, WSimilitude);
        const ret = wasm.wsimilitudetangent_constant(value.__wbg_ptr, count);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitudeTangent.__wrap(ret[0]);
    }
    /**
     * @returns {WSimilitudeTangent}
     */
    copy() {
        const ret = wasm.wsimilitudetangent_copy(this.__wbg_ptr);
        return WSimilitudeTangent.__wrap(ret);
    }
    /**
     * The number of directions.
     * @returns {number}
     */
    get count() {
        const ret = wasm.wsimilitudetangent_count(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @param {WSimilitudeTangent} o
     * @returns {WSimilitudeTangent}
     */
    divide(o) {
        _assertClass(o, WSimilitudeTangent);
        const ret = wasm.wsimilitudetangent_divide(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitudeTangent.__wrap(ret[0]);
    }
    /**
     * @param {WSimilitude} value
     * @param {Float64Array | number[]} derivatives
     * @returns {Float64Array}
     */
    static gradientFrom(value, derivatives) {
        _assertClass(value, WSimilitude);
        const ptr0 = passArrayF64ToWasm0(derivatives, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wsimilitudetangent_gradientFrom(value.__wbg_ptr, ptr0, len0);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v2;
    }
    /**
     * @returns {WSimilitudeTangent}
     */
    inverse() {
        const ret = wasm.wsimilitudetangent_inverse(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitudeTangent.__wrap(ret[0]);
    }
    /**
     * @returns {WBivectorTangent}
     */
    logarithm() {
        const ret = wasm.wsimilitudetangent_logarithm(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBivectorTangent.__wrap(ret[0]);
    }
    /**
     * @param {WBivectorTangent} b
     * @returns {WBivectorTangent}
     */
    mapBivector(b) {
        _assertClass(b, WBivectorTangent);
        const ret = wasm.wsimilitudetangent_mapBivector(this.__wbg_ptr, b.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBivectorTangent.__wrap(ret[0]);
    }
    /**
     * @param {WSimilitudeTangent} t
     * @returns {WSimilitudeTangent}
     */
    mapSimilitude(t) {
        _assertClass(t, WSimilitudeTangent);
        const ret = wasm.wsimilitudetangent_mapSimilitude(this.__wbg_ptr, t.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitudeTangent.__wrap(ret[0]);
    }
    /**
     * @param {WSubspaceTangent} s
     * @returns {WSubspaceTangent}
     */
    mapSubspace(s) {
        _assertClass(s, WSubspaceTangent);
        const ret = wasm.wsimilitudetangent_mapSubspace(this.__wbg_ptr, s.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspaceTangent.__wrap(ret[0]);
    }
    /**
     * @param {WVectorTangent} v
     * @returns {WVectorTangent}
     */
    mapVector(v) {
        _assertClass(v, WVectorTangent);
        const ret = wasm.wsimilitudetangent_mapVector(this.__wbg_ptr, v.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WVectorTangent.__wrap(ret[0]);
    }
    /**
     * @param {WSimilitude} value
     * @returns {number}
     */
    static rateDimension(value) {
        _assertClass(value, WSimilitude);
        const ret = wasm.wsimilitudetangent_rateDimension(value.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @param {number} k
     * @returns {Float64Array}
     */
    rate(k) {
        const ret = wasm.wsimilitudetangent_rate(this.__wbg_ptr, k);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {WScalarJet}
     */
    scalingFactor() {
        const ret = wasm.wsimilitudetangent_scalingFactor(this.__wbg_ptr);
        return WScalarJet.__wrap(ret);
    }
    /**
     * @returns {WSimilitude}
     */
    value() {
        const ret = wasm.wsimilitudetangent_value(this.__wbg_ptr);
        return WSimilitude.__wrap(ret);
    }
    /**
     * The rate of a versor in n dimensions has `n (n − 1) / 2 + 1` coordinates: the bivector of the motion and the scale.
     * @param {WSimilitude} value
     * @param {Float64Array | number[]} rates
     * @returns {WSimilitudeTangent}
     */
    static withRates(value, rates) {
        _assertClass(value, WSimilitude);
        const ptr0 = passArrayF64ToWasm0(rates, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wsimilitudetangent_withRates(value.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitudeTangent.__wrap(ret[0]);
    }
    /**
     * @param {WScalarJet} s
     * @returns {WSimilitudeTangent}
     */
    withScalingFactor(s) {
        _assertClass(s, WScalarJet);
        const ret = wasm.wsimilitudetangent_withScalingFactor(this.__wbg_ptr, s.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitudeTangent.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WSimilitudeTangent.prototype[Symbol.dispose] = WSimilitudeTangent.prototype.free;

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

/**
 * A linear map between two spaces that also maps blades, bivectors and multivectors.
 */
export class WSpaceOutermorphism {
    static __wrap(ptr) {
        const obj = Object.create(WSpaceOutermorphism.prototype);
        obj.__wbg_ptr = ptr;
        WSpaceOutermorphismFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    static __unwrap(jsValue) {
        if (!(jsValue instanceof WSpaceOutermorphism)) {
            return 0;
        }
        return jsValue.__destroy_into_raw();
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WSpaceOutermorphismFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wspaceoutermorphism_free(ptr, 0);
    }
    /**
     * @returns {WSpaceOutermorphism}
     */
    adjoint() {
        const ret = wasm.wspaceoutermorphism_adjoint(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * @returns {WSpaceOutermorphism}
     */
    adjugate() {
        const ret = wasm.wspaceoutermorphism_adjugate(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} observer
     * @returns {WBoostAndRotation}
     */
    boostAndRotation(observer) {
        const ptr0 = passArrayF64ToWasm0(observer, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wspaceoutermorphism_boostAndRotation(this.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBoostAndRotation.__wrap(ret[0]);
    }
    /**
     * @param {WSpace} input
     * @param {WSpace} output
     * @returns {WSpaceOutermorphism}
     */
    static changeOfCoordinates(input, output) {
        _assertClass(input, WSpace);
        _assertClass(output, WSpace);
        const ret = wasm.wspaceoutermorphism_changeOfCoordinates(input.__wbg_ptr, output.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * @returns {Float64Array}
     */
    characteristicCoefficients() {
        const ret = wasm.wspaceoutermorphism_characteristicCoefficients(this.__wbg_ptr);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * The reduced Clarke transform of n channels to the planes of some pairs, or of all pairs.
     * @param {number} n
     * @param {Uint32Array | number[]} pairs
     * @returns {WSpaceOutermorphism}
     */
    static clarkePlanes(n, pairs) {
        const val2 = +n;
        const ptr0 = passArray32ToWasm0(pairs, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wspaceoutermorphism_clarkePlanes(val2, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * The names of the properties, separated by spaces.
     * @returns {string}
     */
    classify() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.wspaceoutermorphism_classify(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * @returns {number}
     */
    get cols() {
        const ret = wasm.wspaceoutermorphism_cols(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @param {WSpaceOutermorphism} first
     * @returns {WSpaceOutermorphism}
     */
    compose(first) {
        _assertClass(first, WSpaceOutermorphism);
        const ret = wasm.wspaceoutermorphism_compose(this.__wbg_ptr, first.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * @param {number} grade
     * @returns {Float64Array}
     */
    compoundMatrix(grade) {
        const ret = wasm.wspaceoutermorphism_compoundMatrix(this.__wbg_ptr, grade);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {number} grade
     * @returns {number}
     */
    conditionNumberOfGrade(grade) {
        const ret = wasm.wspaceoutermorphism_conditionNumberOfGrade(this.__wbg_ptr, grade);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * @returns {number}
     */
    conditionNumber() {
        const ret = wasm.wspaceoutermorphism_conditionNumber(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * @param {WSpaceOutermorphism} change
     * @returns {WSpaceOutermorphism}
     */
    conjugateBy(change) {
        _assertClass(change, WSpaceOutermorphism);
        const ret = wasm.wspaceoutermorphism_conjugateBy(this.__wbg_ptr, change.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * @param {WSpace} input
     * @param {WSpace} output
     * @param {Uint32Array | number[]} indices
     * @returns {WSpaceOutermorphism}
     */
    static coordinateEmbedding(input, output, indices) {
        _assertClass(input, WSpace);
        _assertClass(output, WSpace);
        const ptr0 = passArray32ToWasm0(indices, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wspaceoutermorphism_coordinateEmbedding(input.__wbg_ptr, output.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * @param {WSpace} input
     * @param {WSpace} output
     * @param {Uint32Array | number[]} indices
     * @returns {WSpaceOutermorphism}
     */
    static coordinateSelection(input, output, indices) {
        _assertClass(input, WSpace);
        _assertClass(output, WSpace);
        const ptr0 = passArray32ToWasm0(indices, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wspaceoutermorphism_coordinateSelection(input.__wbg_ptr, output.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * @returns {WSpaceOutermorphism}
     */
    copy() {
        const ret = wasm.wspaceoutermorphism_copy(this.__wbg_ptr);
        return WSpaceOutermorphism.__wrap(ret);
    }
    /**
     * @returns {number}
     */
    determinant() {
        const ret = wasm.wspaceoutermorphism_determinant(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * @param {WSpaceOutermorphism} first
     * @param {WSpaceOutermorphism} second
     * @param {WSpace | null} [input]
     * @param {WSpace | null} [output]
     * @returns {WSpaceOutermorphism}
     */
    static directSum(first, second, input, output) {
        _assertClass(first, WSpaceOutermorphism);
        _assertClass(second, WSpaceOutermorphism);
        let ptr0 = 0, ptr1 = 0;
        try {
            if (!isLikeNone(input)) {
                _assertClass(input, WSpace);
                ptr0 = input.__destroy_into_raw();
            }
            if (!isLikeNone(output)) {
                _assertClass(output, WSpace);
                ptr1 = output.__destroy_into_raw();
            }
        } catch (e) {
            if (ptr1) wasm.__wbg_wspace_free(ptr1, 1);
            if (ptr0) wasm.__wbg_wspace_free(ptr0, 1);
            throw e;
        }
        const ret = wasm.wspaceoutermorphism_directSum(first.__wbg_ptr, second.__wbg_ptr, ptr0, ptr1);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * @returns {number}
     */
    distanceToIsometry() {
        const ret = wasm.wspaceoutermorphism_distanceToIsometry(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * @param {number} exponent
     * @returns {WSpaceOutermorphism}
     */
    fractionalPower(exponent) {
        const ret = wasm.wspaceoutermorphism_fractionalPower(this.__wbg_ptr, exponent);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * @param {WBivector} bivector
     * @returns {WSpaceOutermorphism}
     */
    static fromBivector(bivector) {
        _assertClass(bivector, WBivector);
        const ret = wasm.wspaceoutermorphism_fromBivector(bivector.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * The frames have k packed vectors each.
     * @param {WSpace} input
     * @param {WSpace} output
     * @param {Float64Array | number[]} input_frame
     * @param {Float64Array | number[]} output_frame
     * @returns {WSpaceOutermorphism}
     */
    static fromFrames(input, output, input_frame, output_frame) {
        _assertClass(input, WSpace);
        _assertClass(output, WSpace);
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArrayF64ToWasm0(input_frame, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(output_frame, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wspaceoutermorphism_fromFrames(input.__wbg_ptr, output.__wbg_ptr, ptr0, len0, ptr1, len1);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * @param {WSpace} input
     * @param {WSpace} output
     * @param {Float64Array | number[]} matrix
     * @returns {WSpaceOutermorphism}
     */
    static fromMatrix(input, output, matrix) {
        _assertClass(input, WSpace);
        _assertClass(output, WSpace);
        const ptr0 = passArrayF64ToWasm0(matrix, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wspaceoutermorphism_fromMatrix(input.__wbg_ptr, output.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * @param {WSimilitude} similitude
     * @returns {WSpaceOutermorphism}
     */
    static fromSimilitude(similitude) {
        _assertClass(similitude, WSimilitude);
        const ret = wasm.wspaceoutermorphism_fromSimilitude(similitude.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * @param {number} max_order
     * @returns {number | undefined}
     */
    getOrder(max_order) {
        const ret = wasm.wspaceoutermorphism_getOrder(this.__wbg_ptr, max_order);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0] === Number.MAX_SAFE_INTEGER ? undefined : ret[0];
    }
    /**
     * @returns {WSubspace}
     */
    image() {
        const ret = wasm.wspaceoutermorphism_image(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @returns {WSpace}
     */
    inputSpace() {
        const ret = wasm.wspaceoutermorphism_inputSpace(this.__wbg_ptr);
        return WSpace.__wrap(ret);
    }
    /**
     * @param {WSpaceOutermorphism} other
     * @param {number} t
     * @returns {WSpaceOutermorphism}
     */
    interpolate(other, t) {
        _assertClass(other, WSpaceOutermorphism);
        const ret = wasm.wspaceoutermorphism_interpolate(this.__wbg_ptr, other.__wbg_ptr, t);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * `[re, im, subspace, …]`
     * @returns {Array<any>}
     */
    invariantEigenspaces() {
        const ret = wasm.wspaceoutermorphism_invariantEigenspaces(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return takeFromExternrefTable0(ret[0]);
    }
    /**
     * @returns {WSpaceOutermorphism}
     */
    inverseAdjoint() {
        const ret = wasm.wspaceoutermorphism_inverseAdjoint(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * @returns {WSpaceOutermorphism}
     */
    inverseTranspose() {
        const ret = wasm.wspaceoutermorphism_inverseTranspose(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * @returns {WSpaceOutermorphism}
     */
    inverse() {
        const ret = wasm.wspaceoutermorphism_inverse(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * @returns {boolean}
     */
    isAutomorphism() {
        const ret = wasm.wspaceoutermorphism_isAutomorphism(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {boolean}
     */
    isFiniteOrder() {
        const ret = wasm.wspaceoutermorphism_isFiniteOrder(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {boolean}
     */
    isIdentity() {
        const ret = wasm.wspaceoutermorphism_isIdentity(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {boolean}
     */
    isInjective() {
        const ret = wasm.wspaceoutermorphism_isInjective(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {boolean}
     */
    isInvertible() {
        const ret = wasm.wspaceoutermorphism_isInvertible(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {boolean}
     */
    isInvolution() {
        const ret = wasm.wspaceoutermorphism_isInvolution(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {boolean}
     */
    isIsometry() {
        const ret = wasm.wspaceoutermorphism_isIsometry(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {boolean}
     */
    isNormal() {
        const ret = wasm.wspaceoutermorphism_isNormal(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0] !== 0;
    }
    /**
     * @returns {boolean}
     */
    isOperator() {
        const ret = wasm.wspaceoutermorphism_isOperator(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {boolean}
     */
    isOrientationPreserving() {
        const ret = wasm.wspaceoutermorphism_isOrientationPreserving(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {boolean}
     */
    isOrthogonalProjection() {
        const ret = wasm.wspaceoutermorphism_isOrthogonalProjection(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {boolean}
     */
    isProjection() {
        const ret = wasm.wspaceoutermorphism_isProjection(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {boolean}
     */
    isRotation() {
        const ret = wasm.wspaceoutermorphism_isRotation(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {boolean}
     */
    isScaling() {
        const ret = wasm.wspaceoutermorphism_isScaling(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {boolean}
     */
    isSelfAdjoint() {
        const ret = wasm.wspaceoutermorphism_isSelfAdjoint(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {boolean}
     */
    isSimilarity() {
        const ret = wasm.wspaceoutermorphism_isSimilarity(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {boolean}
     */
    isSimilitude() {
        const ret = wasm.wspaceoutermorphism_isSimilitude(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {boolean}
     */
    isSkewAdjoint() {
        const ret = wasm.wspaceoutermorphism_isSkewAdjoint(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {boolean}
     */
    isSurjective() {
        const ret = wasm.wspaceoutermorphism_isSurjective(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {boolean}
     */
    isZero() {
        const ret = wasm.wspaceoutermorphism_isZero(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {WSubspace}
     */
    kernel() {
        const ret = wasm.wspaceoutermorphism_kernel(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @returns {WOuterDerivation}
     */
    log() {
        const ret = wasm.wspaceoutermorphism_log(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WOuterDerivation.__wrap(ret[0]);
    }
    /**
     * @param {number} rank
     * @returns {WSpaceOutermorphism}
     */
    lowRankApproximation(rank) {
        const ret = wasm.wspaceoutermorphism_lowRankApproximation(this.__wbg_ptr, rank);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * @param {WBivectorTangent} x
     * @returns {WBivectorTangent}
     */
    mapBivectorTangent(x) {
        _assertClass(x, WBivectorTangent);
        const ret = wasm.wspaceoutermorphism_mapBivectorTangent(this.__wbg_ptr, x.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBivectorTangent.__wrap(ret[0]);
    }
    /**
     * @param {WBivector} x
     * @returns {WBivector}
     */
    mapBivector(x) {
        _assertClass(x, WBivector);
        const ret = wasm.wspaceoutermorphism_mapBivector(this.__wbg_ptr, x.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBivector.__wrap(ret[0]);
    }
    /**
     * @param {WSubspace} x
     * @returns {WSubspace}
     */
    mapDualSubspace(x) {
        _assertClass(x, WSubspace);
        const ret = wasm.wspaceoutermorphism_mapDualSubspace(this.__wbg_ptr, x.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} normal
     * @returns {Float64Array}
     */
    mapHyperplaneNormal(normal) {
        const ptr0 = passArrayF64ToWasm0(normal, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wspaceoutermorphism_mapHyperplaneNormal(this.__wbg_ptr, ptr0, len0);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v2;
    }
    /**
     * @param {WMultivector} x
     * @returns {WMultivector}
     */
    mapMultivector(x) {
        _assertClass(x, WMultivector);
        const ret = wasm.wspaceoutermorphism_mapMultivector(this.__wbg_ptr, x.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMultivector.__wrap(ret[0]);
    }
    /**
     * @param {WSubspaceTangent} x
     * @returns {WSubspaceTangent}
     */
    mapSubspaceTangent(x) {
        _assertClass(x, WSubspaceTangent);
        const ret = wasm.wspaceoutermorphism_mapSubspaceTangent(this.__wbg_ptr, x.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspaceTangent.__wrap(ret[0]);
    }
    /**
     * @param {WSubspace} x
     * @returns {WSubspace}
     */
    mapSubspace(x) {
        _assertClass(x, WSubspace);
        const ret = wasm.wspaceoutermorphism_mapSubspace(this.__wbg_ptr, x.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {WVectorTangent} x
     * @returns {WVectorTangent}
     */
    mapVectorTangent(x) {
        _assertClass(x, WVectorTangent);
        const ret = wasm.wspaceoutermorphism_mapVectorTangent(this.__wbg_ptr, x.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WVectorTangent.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} points
     * @returns {Float64Array}
     */
    mapVectors(points) {
        const ptr0 = passArrayF64ToWasm0(points, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wspaceoutermorphism_mapVectors(this.__wbg_ptr, ptr0, len0);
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
    matrix() {
        const ret = wasm.wspaceoutermorphism_matrix(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * The mean of some maps, which this call takes over.
     * @param {WSpaceOutermorphism[]} maps
     * @param {Float64Array | number[] | null} [weights]
     * @returns {WSpaceOutermorphism}
     */
    static mean(maps, weights) {
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArrayJsValueToWasm0(maps, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = isLikeNone(weights) ? 0 : passArrayF64ToWasm0(weights, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__externref_drop_slice(ptr0, len0); wasm.__wbindgen_free(ptr0, len0 * 4, 4); }
            throw e;
        }
        const ret = wasm.wspaceoutermorphism_mean(ptr0, len0, ptr1, len1);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * @returns {WSimilitude}
     */
    nearestSimilitude() {
        const ret = wasm.wspaceoutermorphism_nearestSimilitude(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitude.__wrap(ret[0]);
    }
    /**
     * @returns {number}
     */
    norm() {
        const ret = wasm.wspaceoutermorphism_norm(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * The reflection in a hyperplane, or the projection on it.
     * @param {WSpace} space
     * @param {Float64Array | number[]} normal
     * @param {boolean} is_reflection
     * @returns {WSpaceOutermorphism}
     */
    static ofHyperplane(space, normal, is_reflection) {
        _assertClass(space, WSpace);
        const val2 = +is_reflection;
        const ptr0 = passArrayF64ToWasm0(normal, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wspaceoutermorphism_ofHyperplane(space.__wbg_ptr, ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * The projection (1), rejection (2) or reflection (3) of a subspace.
     * @param {WSubspace} subspace
     * @param {number} kind
     * @returns {WSpaceOutermorphism}
     */
    static ofSubspace(subspace, kind) {
        _assertClass(subspace, WSubspace);
        const ret = wasm.wspaceoutermorphism_ofSubspace(subspace.__wbg_ptr, kind);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * @returns {WSpace}
     */
    outputSpace() {
        const ret = wasm.wspaceoutermorphism_outputSpace(this.__wbg_ptr);
        return WSpace.__wrap(ret);
    }
    /**
     * @returns {WMapPolarDecomposition}
     */
    polar() {
        const ret = wasm.wspaceoutermorphism_polar(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WMapPolarDecomposition.__wrap(ret[0]);
    }
    /**
     * @param {number} exponent
     * @returns {WSpaceOutermorphism}
     */
    power(exponent) {
        const ret = wasm.wspaceoutermorphism_power(this.__wbg_ptr, exponent);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * @param {number | null} [rank]
     * @returns {WSpaceOutermorphism}
     */
    pseudoinverse(rank) {
        const ret = wasm.wspaceoutermorphism_pseudoinverse(this.__wbg_ptr, isLikeNone(rank) ? Number.MAX_SAFE_INTEGER : (rank) >>> 0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * @param {WSubspace} x
     * @returns {WSubspace}
     */
    pullBack(x) {
        _assertClass(x, WSubspace);
        const ret = wasm.wspaceoutermorphism_pullBack(this.__wbg_ptr, x.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspace.__wrap(ret[0]);
    }
    /**
     * @param {number} seed
     * @param {WSpace} input
     * @param {WSpace} output
     * @param {Float64Array | number[]} values
     * @returns {WSpaceOutermorphism}
     */
    static randomWithSingularValues(seed, input, output, values) {
        _assertClass(input, WSpace);
        _assertClass(output, WSpace);
        const val2 = +seed;
        const ptr0 = passArrayF64ToWasm0(values, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wspaceoutermorphism_randomWithSingularValues(val2, input.__wbg_ptr, output.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * @returns {number}
     */
    get rank() {
        const ret = wasm.wspaceoutermorphism_rank(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @param {WSubspace} subspace
     * @returns {WSpaceOutermorphism}
     */
    restrictInput(subspace) {
        _assertClass(subspace, WSubspace);
        const ret = wasm.wspaceoutermorphism_restrictInput(this.__wbg_ptr, subspace.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * @param {WSubspace} subspace
     * @returns {WSpaceOutermorphism}
     */
    restrictOutput(subspace) {
        _assertClass(subspace, WSubspace);
        const ret = wasm.wspaceoutermorphism_restrictOutput(this.__wbg_ptr, subspace.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * @returns {number}
     */
    get rows() {
        const ret = wasm.wspaceoutermorphism_rows(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @param {WSpace} input
     * @param {WSpace} output
     * @param {number} factor
     * @returns {WSpaceOutermorphism}
     */
    static scaling(input, output, factor) {
        _assertClass(input, WSpace);
        _assertClass(output, WSpace);
        const ret = wasm.wspaceoutermorphism_scaling(input.__wbg_ptr, output.__wbg_ptr, factor);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * @returns {Float64Array}
     */
    signAndLogDeterminant() {
        const ret = wasm.wspaceoutermorphism_signAndLogDeterminant(this.__wbg_ptr);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {number | undefined}
     */
    similarityFactor() {
        const ret = wasm.wspaceoutermorphism_similarityFactor(this.__wbg_ptr);
        return ret[0] === 0 ? undefined : ret[1];
    }
    /**
     * @returns {WBivector}
     */
    skewBivector() {
        const ret = wasm.wspaceoutermorphism_skewBivector(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBivector.__wrap(ret[0]);
    }
    /**
     * @returns {WSpaceOutermorphism}
     */
    skewPart() {
        const ret = wasm.wspaceoutermorphism_skewPart(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} y
     * @returns {Float64Array}
     */
    solveLeastSquares(y) {
        const ptr0 = passArrayF64ToWasm0(y, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wspaceoutermorphism_solveLeastSquares(this.__wbg_ptr, ptr0, len0);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v2;
    }
    /**
     * The solutions of `f(x) = y` for packed vectors y.
     * @param {Float64Array | number[]} y
     * @returns {Float64Array}
     */
    solve(y) {
        const ptr0 = passArrayF64ToWasm0(y, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wspaceoutermorphism_solve(this.__wbg_ptr, ptr0, len0);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v2;
    }
    /**
     * @param {WSubspace} subspace
     * @returns {WSpaceOutermorphism}
     */
    static subspaceEmbedding(subspace) {
        _assertClass(subspace, WSubspace);
        const ret = wasm.wspaceoutermorphism_subspaceEmbedding(subspace.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * @returns {WOutermorphismSvd}
     */
    svd() {
        const ret = wasm.wspaceoutermorphism_svd(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WOutermorphismSvd.__wrap(ret[0]);
    }
    /**
     * @returns {WSpaceOutermorphism}
     */
    symmetricPart() {
        const ret = wasm.wspaceoutermorphism_symmetricPart(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * @returns {WSimilitude}
     */
    toSimilitude() {
        const ret = wasm.wspaceoutermorphism_toSimilitude(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSimilitude.__wrap(ret[0]);
    }
    /**
     * @returns {number}
     */
    trace() {
        const ret = wasm.wspaceoutermorphism_trace(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * @returns {WSpaceOutermorphism}
     */
    transpose() {
        const ret = wasm.wspaceoutermorphism_transpose(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
    /**
     * @param {WSubspace} subspace
     * @returns {number}
     */
    volumeFactorOf(subspace) {
        _assertClass(subspace, WSubspace);
        const ret = wasm.wspaceoutermorphism_volumeFactorOf(this.__wbg_ptr, subspace.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * @returns {number}
     */
    volumeFactor() {
        const ret = wasm.wspaceoutermorphism_volumeFactor(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * @returns {WSpaceOutermorphism}
     */
    volumePreservingPart() {
        const ret = wasm.wspaceoutermorphism_volumePreservingPart(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSpaceOutermorphism.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WSpaceOutermorphism.prototype[Symbol.dispose] = WSpaceOutermorphism.prototype.free;

/**
 * The smallest complex perturbation that makes a stable loop unstable.
 */
export class WStabilityMargin {
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WStabilityMarginFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wstabilitymargin_free(ptr, 0);
    }
    /**
     * True if the margin proves that the loop stays stable with this perturbation.
     * @param {Float64Array | number[]} perturbation
     * @param {number} n
     * @returns {boolean}
     */
    certifies(perturbation, n) {
        const val2 = +n;
        const ptr0 = passArrayF64ToWasm0(perturbation, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wstabilitymargin_certifies(this.__wbg_ptr, ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0] !== 0;
    }
    /**
     * The distance of the eigenvalues from the boundary of the stability region.
     * @returns {number}
     */
    get eigenvalueMargin() {
        const ret = wasm.wstabilitymargin_eigenvalueMargin(this.__wbg_ptr);
        return ret;
    }
    /**
     * @returns {number}
     */
    get frequency() {
        const ret = wasm.wstabilitymargin_frequency(this.__wbg_ptr);
        return ret;
    }
    /**
     * @returns {boolean}
     */
    get isStable() {
        const ret = wasm.wstabilitymargin_isStable(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {number}
     */
    get margin() {
        const ret = wasm.wstabilitymargin_margin(this.__wbg_ptr);
        return ret;
    }
    /**
     * @param {Float64Array | number[]} matrix
     * @param {number} n
     * @param {boolean} is_discrete
     * @param {WModeDecomposition | null} [modes]
     */
    constructor(matrix, n, is_discrete, modes) {
        const val3 = +n;
        const val4 = +is_discrete;
        let ptr0, len0, ptr1 = 0;
        try {
            ptr0 = passArrayF64ToWasm0(matrix, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            if (!isLikeNone(modes)) {
                _assertClass(modes, WModeDecomposition);
                ptr1 = modes.__destroy_into_raw();
            }
        } catch (e) {
            if (ptr1) wasm.__wbg_wmodedecomposition_free(ptr1, 1);
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wstabilitymargin_new(ptr0, len0, val3, val4, ptr1);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        this.__wbg_ptr = ret[0];
        WStabilityMarginFinalization.register(this, this.__wbg_ptr, this);
        return this;
    }
}
if (Symbol.dispose) WStabilityMargin.prototype[Symbol.dispose] = WStabilityMargin.prototype.free;

/**
 * One state.
 */
export class WState {
    static __wrap(ptr) {
        const obj = Object.create(WState.prototype);
        obj.__wbg_ptr = ptr;
        WStateFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    static __unwrap(jsValue) {
        if (!(jsValue instanceof WState)) {
            return 0;
        }
        return jsValue.__destroy_into_raw();
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WStateFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wstate_free(ptr, 0);
    }
    /**
     * `vector`, `versor`, `subspace` or `product`.
     * @returns {string}
     */
    get kind() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.wstate_kind(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * @returns {WState[]}
     */
    parts() {
        const ret = wasm.wstate_parts(this.__wbg_ptr);
        var v1 = getArrayJsValueFromWasm0(ret[0], ret[1]);
        wasm.__wbindgen_free(ret[0], ret[1] * 4, 4);
        return v1;
    }
    /**
     * @param {WState[]} parts
     * @returns {WState}
     */
    static product(parts) {
        const ptr0 = passArrayJsValueToWasm0(parts, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wstate_product(ptr0, len0);
        return WState.__wrap(ret);
    }
    /**
     * @param {WSubspace} x
     * @returns {WState}
     */
    static subspace(x) {
        _assertClass(x, WSubspace);
        const ret = wasm.wstate_subspace(x.__wbg_ptr);
        return WState.__wrap(ret);
    }
    /**
     * @returns {WSubspace | undefined}
     */
    toSubspace() {
        const ret = wasm.wstate_toSubspace(this.__wbg_ptr);
        return ret === 0 ? undefined : WSubspace.__wrap(ret);
    }
    /**
     * @returns {Float64Array | undefined}
     */
    toVector() {
        const ret = wasm.wstate_toVector(this.__wbg_ptr);
        let v1;
        if (ret[0] !== 0) {
            v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
            wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        }
        return v1;
    }
    /**
     * @returns {WSimilitude | undefined}
     */
    toVersor() {
        const ret = wasm.wstate_toVersor(this.__wbg_ptr);
        return ret === 0 ? undefined : WSimilitude.__wrap(ret);
    }
    /**
     * @param {Float64Array | number[]} x
     * @returns {WState}
     */
    static vector(x) {
        const ptr0 = passArrayF64ToWasm0(x, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wstate_vector(ptr0, len0);
        return WState.__wrap(ret);
    }
    /**
     * @param {WSimilitude} x
     * @returns {WState}
     */
    static versor(x) {
        _assertClass(x, WSimilitude);
        const ret = wasm.wstate_versor(x.__wbg_ptr);
        return WState.__wrap(ret);
    }
}
if (Symbol.dispose) WState.prototype[Symbol.dispose] = WState.prototype.free;

/**
 * `x' = A x + B u, y = C x + D u`, in continuous or in discrete time.
 */
export class WStateSpaceModel {
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WStateSpaceModelFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wstatespacemodel_free(ptr, 0);
    }
    /**
     * The same three numbers for each mode of a group that acts on the ports.
     * @param {WModeDecomposition} modes
     * @returns {Float64Array}
     */
    modePassivity(modes) {
        _assertClass(modes, WModeDecomposition);
        const ret = wasm.wstatespacemodel_modePassivity(this.__wbg_ptr, modes.__wbg_ptr);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {Float64Array | number[]} a
     * @param {Float64Array | number[]} b
     * @param {Float64Array | number[]} c
     * @param {Float64Array | number[]} d
     * @param {number} states
     * @param {number} ports
     * @param {boolean} is_discrete
     */
    constructor(a, b, c, d, states, ports, is_discrete) {
        const val5 = +states;
        const val6 = +ports;
        const val7 = +is_discrete;
        let ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3;
        try {
            ptr0 = passArrayF64ToWasm0(a, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(b, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = passArrayF64ToWasm0(c, wasm.__wbindgen_malloc);
            len2 = WASM_VECTOR_LEN;
            ptr3 = passArrayF64ToWasm0(d, wasm.__wbindgen_malloc);
            len3 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr3) { wasm.__wbindgen_free(ptr3, len3 * 8, 8); }
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 8, 8); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wstatespacemodel_new(ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3, val5, val6, val7);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        this.__wbg_ptr = ret[0];
        WStateSpaceModelFinalization.register(this, this.__wbg_ptr, this);
        return this;
    }
    /**
     * `[margin, frequency, 1 if passive]`.
     * @returns {Float64Array}
     */
    passivity() {
        const ret = wasm.wstatespacemodel_passivity(this.__wbg_ptr);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * The transfer matrix at an angular frequency.
     * @param {number} frequency
     * @returns {WComplexArray}
     */
    response(frequency) {
        const ret = wasm.wstatespacemodel_response(this.__wbg_ptr, frequency);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WComplexArray.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WStateSpaceModel.prototype[Symbol.dispose] = WStateSpaceModel.prototype.free;

/**
 * A state with its rates, as a function of a filter gets and returns it.
 */
export class WStateTangent {
    static __wrap(ptr) {
        const obj = Object.create(WStateTangent.prototype);
        obj.__wbg_ptr = ptr;
        WStateTangentFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    static __unwrap(jsValue) {
        if (!(jsValue instanceof WStateTangent)) {
            return 0;
        }
        return jsValue.__destroy_into_raw();
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WStateTangentFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wstatetangent_free(ptr, 0);
    }
    /**
     * The number of directions.
     * @returns {number}
     */
    get count() {
        const ret = wasm.wstatetangent_count(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @returns {string}
     */
    get kind() {
        let deferred1_0;
        let deferred1_1;
        try {
            const ret = wasm.wstatetangent_kind(this.__wbg_ptr);
            deferred1_0 = ret[0];
            deferred1_1 = ret[1];
            return getStringFromWasm0(ret[0], ret[1]);
        } finally {
            wasm.__wbindgen_free(deferred1_0, deferred1_1, 1);
        }
    }
    /**
     * @param {WScalarJet[]} jets
     * @returns {WStateTangent}
     */
    static numbers(jets) {
        const ptr0 = passArrayJsValueToWasm0(jets, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wstatetangent_numbers(ptr0, len0);
        return WStateTangent.__wrap(ret);
    }
    /**
     * @returns {WStateTangent[]}
     */
    parts() {
        const ret = wasm.wstatetangent_parts(this.__wbg_ptr);
        var v1 = getArrayJsValueFromWasm0(ret[0], ret[1]);
        wasm.__wbindgen_free(ret[0], ret[1] * 4, 4);
        return v1;
    }
    /**
     * @param {WStateTangent[]} parts
     * @returns {WStateTangent}
     */
    static product(parts) {
        const ptr0 = passArrayJsValueToWasm0(parts, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wstatetangent_product(ptr0, len0);
        return WStateTangent.__wrap(ret);
    }
    /**
     * @param {WSubspaceTangent} x
     * @returns {WStateTangent}
     */
    static subspace(x) {
        _assertClass(x, WSubspaceTangent);
        const ret = wasm.wstatetangent_subspace(x.__wbg_ptr);
        return WStateTangent.__wrap(ret);
    }
    /**
     * @returns {WScalarJet[]}
     */
    toNumbers() {
        const ret = wasm.wstatetangent_toNumbers(this.__wbg_ptr);
        var v1 = getArrayJsValueFromWasm0(ret[0], ret[1]);
        wasm.__wbindgen_free(ret[0], ret[1] * 4, 4);
        return v1;
    }
    /**
     * @returns {WSubspaceTangent | undefined}
     */
    toSubspace() {
        const ret = wasm.wstatetangent_toSubspace(this.__wbg_ptr);
        return ret === 0 ? undefined : WSubspaceTangent.__wrap(ret);
    }
    /**
     * @returns {WSimilitudeTangent | undefined}
     */
    toVersor() {
        const ret = wasm.wstatetangent_toVersor(this.__wbg_ptr);
        return ret === 0 ? undefined : WSimilitudeTangent.__wrap(ret);
    }
    /**
     * @param {WSimilitudeTangent} x
     * @returns {WStateTangent}
     */
    static versor(x) {
        _assertClass(x, WSimilitudeTangent);
        const ret = wasm.wstatetangent_versor(x.__wbg_ptr);
        return WStateTangent.__wrap(ret);
    }
}
if (Symbol.dispose) WStateTangent.prototype[Symbol.dispose] = WStateTangent.prototype.free;

/**
 * The states that a filter can estimate: vectors, versors, subspaces, or several of them together.
 */
export class WStates {
    static __wrap(ptr) {
        const obj = Object.create(WStates.prototype);
        obj.__wbg_ptr = ptr;
        WStatesFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    static __unwrap(jsValue) {
        if (!(jsValue instanceof WStates)) {
            return 0;
        }
        return jsValue.__destroy_into_raw();
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WStatesFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wstates_free(ptr, 0);
    }
    /**
     * @returns {WStates}
     */
    copy() {
        const ret = wasm.wstates_copy(this.__wbg_ptr);
        return WStates.__wrap(ret);
    }
    /**
     * @param {WState} x
     * @param {WState} y
     * @returns {Float64Array}
     */
    difference(x, y) {
        _assertClass(x, WState);
        _assertClass(y, WState);
        const ret = wasm.wstates_difference(this.__wbg_ptr, x.__wbg_ptr, y.__wbg_ptr);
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
    get dimension() {
        const ret = wasm.wstates_dimension(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @param {WState} x
     * @param {Float64Array | number[]} change
     * @returns {WState}
     */
    moveBy(x, change) {
        _assertClass(x, WState);
        const ptr0 = passArrayF64ToWasm0(change, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wstates_moveBy(this.__wbg_ptr, x.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WState.__wrap(ret[0]);
    }
    /**
     * @param {WState} x
     * @param {Float64Array | number[]} change
     * @returns {Float64Array}
     */
    moveDerivative(x, change) {
        _assertClass(x, WState);
        const ptr0 = passArrayF64ToWasm0(change, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wstates_moveDerivative(this.__wbg_ptr, x.__wbg_ptr, ptr0, len0);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v2;
    }
    /**
     * @param {WStates[]} parts
     * @returns {WStates}
     */
    static product(parts) {
        const ptr0 = passArrayJsValueToWasm0(parts, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wstates_product(ptr0, len0);
        return WStates.__wrap(ret);
    }
    /**
     * @param {WSpace} space
     * @param {number} dimension
     * @returns {WStates}
     */
    static subspaces(space, dimension) {
        _assertClass(space, WSpace);
        const ret = wasm.wstates_subspaces(space.__wbg_ptr, dimension);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WStates.__wrap(ret[0]);
    }
    /**
     * @param {number} n
     * @returns {WStates}
     */
    static vectors(n) {
        const ret = wasm.wstates_vectors(n);
        return WStates.__wrap(ret);
    }
    /**
     * The versors that are products of exponentials of some bivectors, or of all.
     * @param {WSpace} space
     * @param {WBivector[]} generators
     * @param {boolean} world
     * @returns {WStates}
     */
    static versors(space, generators, world) {
        _assertClass(space, WSpace);
        const val2 = +world;
        const ptr0 = passArrayJsValueToWasm0(generators, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wstates_versors(space.__wbg_ptr, ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WStates.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WStates.prototype[Symbol.dispose] = WStates.prototype.free;

/**
 * The transfer matrices of a steady filter: `filter`, `prediction` or `smoother`, at an angle in radians for each step.
 */
export class WSteadyResponse {
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WSteadyResponseFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wsteadyresponse_free(ptr, 0);
    }
    /**
     * @param {string} kind
     * @param {number} angle
     * @returns {WComplexArray}
     */
    at(kind, angle) {
        const val2 = +angle;
        const ptr0 = passStringToWasm0(kind, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wsteadyresponse_at(this.__wbg_ptr, ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WComplexArray.__wrap(ret[0]);
    }
    /**
     * @param {WFilterStep} step
     */
    constructor(step) {
        _assertClass(step, WFilterStep);
        const ret = wasm.wsteadyresponse_new(step.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        this.__wbg_ptr = ret[0];
        WSteadyResponseFinalization.register(this, this.__wbg_ptr, this);
        return this;
    }
}
if (Symbol.dispose) WSteadyResponse.prototype[Symbol.dispose] = WSteadyResponse.prototype.free;

export class WSteadyState {
    static __wrap(ptr) {
        const obj = Object.create(WSteadyState.prototype);
        obj.__wbg_ptr = ptr;
        WSteadyStateFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WSteadyStateFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wsteadystate_free(ptr, 0);
    }
    /**
     * @returns {Float64Array}
     */
    closedLoop() {
        const ret = wasm.wsteadystate_closedLoop(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {WCovariance}
     */
    estimate() {
        const ret = wasm.wsteadystate_estimate(this.__wbg_ptr);
        return WCovariance.__wrap(ret);
    }
    /**
     * @returns {Float64Array}
     */
    gain() {
        const ret = wasm.wsteadystate_gain(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {boolean}
     */
    get isStable() {
        const ret = wasm.wsteadystate_isStable(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * The number of small problems that were solved.
     * @returns {number}
     */
    get modeCount() {
        const ret = wasm.wsteadystate_modeCount(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * The absolute values of the eigenvalues of the closed loop.
     * @returns {Float64Array}
     */
    poles() {
        const ret = wasm.wsteadystate_poles(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {WCovariance}
     */
    prediction() {
        const ret = wasm.wsteadystate_prediction(this.__wbg_ptr);
        return WCovariance.__wrap(ret);
    }
}
if (Symbol.dispose) WSteadyState.prototype[Symbol.dispose] = WSteadyState.prototype.free;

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
     * @returns {WSubspace}
     */
    copy() {
        const ret = wasm.wsubspace_copy(this.__wbg_ptr);
        return WSubspace.__wrap(ret);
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

export class WSubspaceMotionEstimate {
    static __wrap(ptr) {
        const obj = Object.create(WSubspaceMotionEstimate.prototype);
        obj.__wbg_ptr = ptr;
        WSubspaceMotionEstimateFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WSubspaceMotionEstimateFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wsubspacemotionestimate_free(ptr, 0);
    }
    /**
     * @returns {WCovariance}
     */
    covariance() {
        const ret = wasm.wsubspacemotionestimate_covariance(this.__wbg_ptr);
        return WCovariance.__wrap(ret);
    }
    /**
     * @returns {WSubspace}
     */
    subspace() {
        const ret = wasm.wsubspacemotionestimate_subspace(this.__wbg_ptr);
        return WSubspace.__wrap(ret);
    }
    /**
     * @returns {WBivector}
     */
    velocity() {
        const ret = wasm.wsubspacemotionestimate_velocity(this.__wbg_ptr);
        return WBivector.__wrap(ret);
    }
}
if (Symbol.dispose) WSubspaceMotionEstimate.prototype[Symbol.dispose] = WSubspaceMotionEstimate.prototype.free;

/**
 * The filter for a subspace that turns with an unknown velocity.
 */
export class WSubspaceMotionFilter {
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WSubspaceMotionFilterFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wsubspacemotionfilter_free(ptr, 0);
    }
    /**
     * @returns {WSubspaceMotionEstimate}
     */
    estimate() {
        const ret = wasm.wsubspacemotionfilter_estimate(this.__wbg_ptr);
        return WSubspaceMotionEstimate.__wrap(ret);
    }
    /**
     * The covariance belongs to the turn of the subspace, and then to its velocity.
     * @param {WSubspace} start
     * @param {WBivector} velocity
     * @param {WNoise} covariance
     * @param {string} mode
     * @param {Float64Array | number[] | null | undefined} outliers
     * @param {boolean} history
     */
    constructor(start, velocity, covariance, mode, outliers, history) {
        _assertClass(start, WSubspace);
        _assertClass(velocity, WBivector);
        _assertClass(covariance, WNoise);
        const val3 = +history;
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passStringToWasm0(mode, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = isLikeNone(outliers) ? 0 : passArrayF64ToWasm0(outliers, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
            throw e;
        }
        const ret = wasm.wsubspacemotionfilter_new(start.__wbg_ptr, velocity.__wbg_ptr, covariance.__wbg_ptr, ptr0, len0, ptr1, len1, val3);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        this.__wbg_ptr = ret[0];
        WSubspaceMotionFilterFinalization.register(this, this.__wbg_ptr, this);
        return this;
    }
    /**
     * @param {number} time
     * @param {number} acceleration
     */
    predict(time, acceleration) {
        const ret = wasm.wsubspacemotionfilter_predict(this.__wbg_ptr, time, acceleration);
        if (ret[1]) {
            throw takeFromExternrefTable0(ret[0]);
        }
    }
    /**
     * @returns {WSubspaceMotionEstimate[]}
     */
    smooth() {
        const ret = wasm.wsubspacemotionfilter_smooth(this.__wbg_ptr);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayJsValueFromWasm0(ret[0], ret[1]);
        wasm.__wbindgen_free(ret[0], ret[1] * 4, 4);
        return v1;
    }
    /**
     * @param {WFitReport} report
     */
    tell(report) {
        _assertClass(report, WFitReport);
        wasm.wsubspacemotionfilter_tell(this.__wbg_ptr, report.__wbg_ptr);
    }
    /**
     * @param {WSubspace} blade
     * @param {WNoise} noise
     * @returns {WUpdateResult}
     */
    updateSubspace(blade, noise) {
        _assertClass(blade, WSubspace);
        _assertClass(noise, WNoise);
        const ret = wasm.wsubspacemotionfilter_updateSubspace(this.__wbg_ptr, blade.__wbg_ptr, noise.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WUpdateResult.__wrap(ret[0]);
    }
    /**
     * Measured vectors that lie in the subspace, packed.
     * @param {Float64Array | number[]} vectors
     * @param {WNoise} variance
     * @returns {WUpdateResult}
     */
    updateVectors(vectors, variance) {
        _assertClass(variance, WNoise);
        const ptr0 = passArrayF64ToWasm0(vectors, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wsubspacemotionfilter_updateVectors(this.__wbg_ptr, ptr0, len0, variance.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WUpdateResult.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WSubspaceMotionFilter.prototype[Symbol.dispose] = WSubspaceMotionFilter.prototype.free;

/**
 * A blade with its rates.
 */
export class WSubspaceTangent {
    static __wrap(ptr) {
        const obj = Object.create(WSubspaceTangent.prototype);
        obj.__wbg_ptr = ptr;
        WSubspaceTangentFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WSubspaceTangentFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wsubspacetangent_free(ptr, 0);
    }
    /**
     * @param {WSubspaceTangent} o
     * @returns {WSubspaceTangent}
     */
    addSubspace(o) {
        _assertClass(o, WSubspaceTangent);
        const ret = wasm.wsubspacetangent_addSubspace(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspaceTangent.__wrap(ret[0]);
    }
    /**
     * @param {WSubspace} value
     * @param {number} count
     * @returns {WSubspaceTangent}
     */
    static constant(value, count) {
        _assertClass(value, WSubspace);
        const ret = wasm.wsubspacetangent_constant(value.__wbg_ptr, count);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspaceTangent.__wrap(ret[0]);
    }
    /**
     * @returns {WSubspaceTangent}
     */
    copy() {
        const ret = wasm.wsubspacetangent_copy(this.__wbg_ptr);
        return WSubspaceTangent.__wrap(ret);
    }
    /**
     * The number of directions.
     * @returns {number}
     */
    get count() {
        const ret = wasm.wsubspacetangent_count(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @returns {WSubspaceTangent}
     */
    divideByMagnitude() {
        const ret = wasm.wsubspacetangent_divideByMagnitude(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspaceTangent.__wrap(ret[0]);
    }
    /**
     * @param {WScalarJet} s
     * @returns {WSubspaceTangent}
     */
    divide(s) {
        _assertClass(s, WScalarJet);
        const ret = wasm.wsubspacetangent_divide(this.__wbg_ptr, s.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspaceTangent.__wrap(ret[0]);
    }
    /**
     * @returns {WSubspaceTangent}
     */
    gaDual() {
        const ret = wasm.wsubspacetangent_gaDual(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspaceTangent.__wrap(ret[0]);
    }
    /**
     * @returns {WSubspaceTangent}
     */
    gaInverse() {
        const ret = wasm.wsubspacetangent_gaInverse(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspaceTangent.__wrap(ret[0]);
    }
    /**
     * @param {WSubspaceTangent} o
     * @returns {WSubspaceTangent}
     */
    gaOp(o) {
        _assertClass(o, WSubspaceTangent);
        const ret = wasm.wsubspacetangent_gaOp(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspaceTangent.__wrap(ret[0]);
    }
    /**
     * @returns {WSubspaceTangent}
     */
    gaReverse() {
        const ret = wasm.wsubspacetangent_gaReverse(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspaceTangent.__wrap(ret[0]);
    }
    /**
     * @returns {WSubspaceTangent}
     */
    gaUndual() {
        const ret = wasm.wsubspacetangent_gaUndual(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspaceTangent.__wrap(ret[0]);
    }
    /**
     * @param {WSubspaceTangent} o
     * @returns {WScalarJet}
     */
    geodesicDistance(o) {
        _assertClass(o, WSubspaceTangent);
        const ret = wasm.wsubspacetangent_geodesicDistance(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WScalarJet.__wrap(ret[0]);
    }
    /**
     * @param {WSubspace} value
     * @param {Float64Array | number[]} derivatives
     * @returns {Float64Array}
     */
    static gradientFrom(value, derivatives) {
        _assertClass(value, WSubspace);
        const ptr0 = passArrayF64ToWasm0(derivatives, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wsubspacetangent_gradientFrom(value.__wbg_ptr, ptr0, len0);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v2 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v2;
    }
    /**
     * @returns {WSubspaceTangent}
     */
    hodgeDual() {
        const ret = wasm.wsubspacetangent_hodgeDual(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspaceTangent.__wrap(ret[0]);
    }
    /**
     * @returns {WSubspaceTangent}
     */
    hodgeUndual() {
        const ret = wasm.wsubspacetangent_hodgeUndual(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspaceTangent.__wrap(ret[0]);
    }
    /**
     * @param {WSubspaceTangent} o
     * @returns {WScalarJet}
     */
    innerProduct(o) {
        _assertClass(o, WSubspaceTangent);
        const ret = wasm.wsubspacetangent_innerProduct(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WScalarJet.__wrap(ret[0]);
    }
    /**
     * @param {WSubspaceTangent} o
     * @returns {WSubspaceTangent}
     */
    join(o) {
        _assertClass(o, WSubspaceTangent);
        const ret = wasm.wsubspacetangent_join(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspaceTangent.__wrap(ret[0]);
    }
    /**
     * @param {WSubspaceTangent} o
     * @returns {WSubspaceTangent}
     */
    leftContraction(o) {
        _assertClass(o, WSubspaceTangent);
        const ret = wasm.wsubspacetangent_leftContraction(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspaceTangent.__wrap(ret[0]);
    }
    /**
     * @returns {WScalarJet}
     */
    magnitudeSquared() {
        const ret = wasm.wsubspacetangent_magnitudeSquared(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WScalarJet.__wrap(ret[0]);
    }
    /**
     * @returns {WScalarJet}
     */
    magnitude() {
        const ret = wasm.wsubspacetangent_magnitude(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WScalarJet.__wrap(ret[0]);
    }
    /**
     * @param {WSimilitudeTangent} s
     * @returns {WSubspaceTangent}
     */
    mapUsingSimilitude(s) {
        _assertClass(s, WSimilitudeTangent);
        const ret = wasm.wsubspacetangent_mapUsingSimilitude(this.__wbg_ptr, s.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspaceTangent.__wrap(ret[0]);
    }
    /**
     * @param {WSubspaceTangent} o
     * @returns {WSubspaceTangent}
     */
    meet(o) {
        _assertClass(o, WSubspaceTangent);
        const ret = wasm.wsubspacetangent_meet(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspaceTangent.__wrap(ret[0]);
    }
    /**
     * @returns {WSubspaceTangent}
     */
    negative() {
        const ret = wasm.wsubspacetangent_negative(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspaceTangent.__wrap(ret[0]);
    }
    /**
     * @param {WVectorTangent} v
     * @returns {WSubspaceTangent}
     */
    outerProductWithVector(v) {
        _assertClass(v, WVectorTangent);
        const ret = wasm.wsubspacetangent_outerProductWithVector(this.__wbg_ptr, v.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspaceTangent.__wrap(ret[0]);
    }
    /**
     * @param {WSubspaceTangent} o
     * @returns {WSubspaceTangent}
     */
    projectSubspace(o) {
        _assertClass(o, WSubspaceTangent);
        const ret = wasm.wsubspacetangent_projectSubspace(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspaceTangent.__wrap(ret[0]);
    }
    /**
     * @param {WVectorTangent} v
     * @returns {WVectorTangent}
     */
    projectVector(v) {
        _assertClass(v, WVectorTangent);
        const ret = wasm.wsubspacetangent_projectVector(this.__wbg_ptr, v.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WVectorTangent.__wrap(ret[0]);
    }
    /**
     * @param {WSubspace} value
     * @returns {number}
     */
    static rateDimension(value) {
        _assertClass(value, WSubspace);
        const ret = wasm.wsubspacetangent_rateDimension(value.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @param {number} k
     * @returns {Float64Array}
     */
    rate(k) {
        const ret = wasm.wsubspacetangent_rate(this.__wbg_ptr, k);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {WSubspaceTangent} o
     * @returns {WSubspaceTangent}
     */
    reflectSubspace(o) {
        _assertClass(o, WSubspaceTangent);
        const ret = wasm.wsubspacetangent_reflectSubspace(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspaceTangent.__wrap(ret[0]);
    }
    /**
     * @param {WVectorTangent} v
     * @returns {WVectorTangent}
     */
    reflectVector(v) {
        _assertClass(v, WVectorTangent);
        const ret = wasm.wsubspacetangent_reflectVector(this.__wbg_ptr, v.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WVectorTangent.__wrap(ret[0]);
    }
    /**
     * @param {WSubspaceTangent} o
     * @returns {WSubspaceTangent}
     */
    rejectSubspace(o) {
        _assertClass(o, WSubspaceTangent);
        const ret = wasm.wsubspacetangent_rejectSubspace(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspaceTangent.__wrap(ret[0]);
    }
    /**
     * @param {WVectorTangent} v
     * @returns {WVectorTangent}
     */
    rejectVector(v) {
        _assertClass(v, WVectorTangent);
        const ret = wasm.wsubspacetangent_rejectVector(this.__wbg_ptr, v.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WVectorTangent.__wrap(ret[0]);
    }
    /**
     * @param {WSubspaceTangent} o
     * @returns {WSubspaceTangent}
     */
    rightContraction(o) {
        _assertClass(o, WSubspaceTangent);
        const ret = wasm.wsubspacetangent_rightContraction(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspaceTangent.__wrap(ret[0]);
    }
    /**
     * @param {WSubspaceTangent} target
     * @param {WScalarJet} t
     * @returns {WSubspaceTangent}
     */
    slerp(target, t) {
        _assertClass(target, WSubspaceTangent);
        _assertClass(t, WScalarJet);
        const ret = wasm.wsubspacetangent_slerp(this.__wbg_ptr, target.__wbg_ptr, t.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspaceTangent.__wrap(ret[0]);
    }
    /**
     * @returns {WScalarJet}
     */
    squared() {
        const ret = wasm.wsubspacetangent_squared(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WScalarJet.__wrap(ret[0]);
    }
    /**
     * @param {WScalarJet} s
     * @returns {WSubspaceTangent}
     */
    times(s) {
        _assertClass(s, WScalarJet);
        const ret = wasm.wsubspacetangent_times(this.__wbg_ptr, s.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspaceTangent.__wrap(ret[0]);
    }
    /**
     * @returns {WBivectorTangent}
     */
    toBivector() {
        const ret = wasm.wsubspacetangent_toBivector(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBivectorTangent.__wrap(ret[0]);
    }
    /**
     * @returns {WScalarJet}
     */
    toScalar() {
        const ret = wasm.wsubspacetangent_toScalar(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WScalarJet.__wrap(ret[0]);
    }
    /**
     * @returns {WVectorTangent}
     */
    toVector() {
        const ret = wasm.wsubspacetangent_toVector(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WVectorTangent.__wrap(ret[0]);
    }
    /**
     * @returns {WSubspace}
     */
    value() {
        const ret = wasm.wsubspacetangent_value(this.__wbg_ptr);
        return WSubspace.__wrap(ret);
    }
    /**
     * @param {WVectorTangent} v
     * @returns {WSubspaceTangent}
     */
    vectorLeftContraction(v) {
        _assertClass(v, WVectorTangent);
        const ret = wasm.wsubspacetangent_vectorLeftContraction(this.__wbg_ptr, v.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspaceTangent.__wrap(ret[0]);
    }
    /**
     * @returns {WScalarJet}
     */
    weight() {
        const ret = wasm.wsubspacetangent_weight(this.__wbg_ptr);
        return WScalarJet.__wrap(ret);
    }
    /**
     * The rate of a k-blade in n dimensions has `k (n − k) + 1` coordinates.
     * @param {WSubspace} value
     * @param {Float64Array | number[]} rates
     * @returns {WSubspaceTangent}
     */
    static withRates(value, rates) {
        _assertClass(value, WSubspace);
        const ptr0 = passArrayF64ToWasm0(rates, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wsubspacetangent_withRates(value.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspaceTangent.__wrap(ret[0]);
    }
    /**
     * @param {WScalarJet} s
     * @returns {WSubspaceTangent}
     */
    withWeight(s) {
        _assertClass(s, WScalarJet);
        const ret = wasm.wsubspacetangent_withWeight(this.__wbg_ptr, s.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspaceTangent.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WSubspaceTangent.prototype[Symbol.dispose] = WSubspaceTangent.prototype.free;

/**
 * The Kalman filter of a system with a symmetry, with one small filter for each mode.
 */
export class WSymmetricKalmanFilter {
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WSymmetricKalmanFilterFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wsymmetrickalmanfilter_free(ptr, 0);
    }
    /**
     * @returns {WCovariance}
     */
    covariance() {
        const ret = wasm.wsymmetrickalmanfilter_covariance(this.__wbg_ptr);
        return WCovariance.__wrap(ret);
    }
    /**
     * @returns {number}
     */
    get logLikelihood() {
        const ret = wasm.wsymmetrickalmanfilter_logLikelihood(this.__wbg_ptr);
        return ret;
    }
    /**
     * @returns {Float64Array}
     */
    mean() {
        const ret = wasm.wsymmetrickalmanfilter_mean(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {WCovariance[]}
     */
    modeCovariances() {
        const ret = wasm.wsymmetrickalmanfilter_modeCovariances(this.__wbg_ptr);
        var v1 = getArrayJsValueFromWasm0(ret[0], ret[1]);
        wasm.__wbindgen_free(ret[0], ret[1] * 4, 4);
        return v1;
    }
    /**
     * @param {WModeDecomposition} modes
     * @param {Float64Array | number[]} mean
     * @param {WNoise} covariance
     * @param {boolean} history
     */
    constructor(modes, mean, covariance, history) {
        _assertClass(modes, WModeDecomposition);
        _assertClass(covariance, WNoise);
        const val2 = +history;
        const ptr0 = passArrayF64ToWasm0(mean, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wsymmetrickalmanfilter_new(modes.__wbg_ptr, ptr0, len0, covariance.__wbg_ptr, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        this.__wbg_ptr = ret[0];
        WSymmetricKalmanFilterFinalization.register(this, this.__wbg_ptr, this);
        return this;
    }
    /**
     * @param {Float64Array | number[]} f
     * @param {WNoise} noise
     * @param {Float64Array | number[] | null} [offset]
     */
    predict(f, noise, offset) {
        _assertClass(noise, WNoise);
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArrayF64ToWasm0(f, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = isLikeNone(offset) ? 0 : passArrayF64ToWasm0(offset, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wsymmetrickalmanfilter_predict(this.__wbg_ptr, ptr0, len0, noise.__wbg_ptr, ptr1, len1);
        if (ret[1]) {
            throw takeFromExternrefTable0(ret[0]);
        }
    }
    /**
     * @returns {WVectorEstimate[]}
     */
    smooth() {
        const ret = wasm.wsymmetrickalmanfilter_smooth(this.__wbg_ptr);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayJsValueFromWasm0(ret[0], ret[1]);
        wasm.__wbindgen_free(ret[0], ret[1] * 4, 4);
        return v1;
    }
    /**
     * @param {Float64Array | number[]} measured
     * @param {Float64Array | number[]} h
     * @param {WNoise} noise
     * @param {number | null} [gate]
     * @returns {WUpdateResult}
     */
    update(measured, h, noise, gate) {
        _assertClass(noise, WNoise);
        const val3 = +(isLikeNone(gate) ? 0 : gate);
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArrayF64ToWasm0(measured, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(h, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wsymmetrickalmanfilter_update(this.__wbg_ptr, ptr0, len0, ptr1, len1, noise.__wbg_ptr, !isLikeNone(gate), val3);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WUpdateResult.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WSymmetricKalmanFilter.prototype[Symbol.dispose] = WSymmetricKalmanFilter.prototype.free;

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
     * Another handle of the same group.
     * @returns {WSymmetryGroup}
     */
    copy() {
        const ret = wasm.wsymmetrygroup_copy(this.__wbg_ptr);
        return WSymmetryGroup.__wrap(ret);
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
 * Finds the motion, similarity or conformal map that moves some objects to others.
 */
export class WTransformationFit {
    static __wrap(ptr) {
        const obj = Object.create(WTransformationFit.prototype);
        obj.__wbg_ptr = ptr;
        WTransformationFitFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WTransformationFitFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wtransformationfit_free(ptr, 0);
    }
    /**
     * @param {WCga} space
     * @param {string} group
     * @returns {WTransformationFit}
     */
    static cga(space, group) {
        _assertClass(space, WCga);
        const ptr0 = passStringToWasm0(group, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wtransformationfit_cga(space.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WTransformationFit.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} points
     * @param {Float64Array | number[]} directions
     * @param {Float64Array | number[]} target_points
     * @param {Float64Array | number[]} target_directions
     * @param {number} direction_weight
     * @returns {WTransformationFitResult}
     */
    lines(points, directions, target_points, target_directions, direction_weight) {
        const val5 = +direction_weight;
        let ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3;
        try {
            ptr0 = passArrayF64ToWasm0(points, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(directions, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = passArrayF64ToWasm0(target_points, wasm.__wbindgen_malloc);
            len2 = WASM_VECTOR_LEN;
            ptr3 = passArrayF64ToWasm0(target_directions, wasm.__wbindgen_malloc);
            len3 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr3) { wasm.__wbindgen_free(ptr3, len3 * 8, 8); }
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 8, 8); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wtransformationfit_lines(this.__wbg_ptr, ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3, val5);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WTransformationFitResult.__wrap(ret[0]);
    }
    /**
     * @param {WPga} space
     * @param {string} group
     * @returns {WTransformationFit}
     */
    static pga(space, group) {
        _assertClass(space, WPga);
        const ptr0 = passStringToWasm0(group, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wtransformationfit_pga(space.__wbg_ptr, ptr0, len0);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WTransformationFit.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} points
     * @param {Float64Array | number[]} normals
     * @param {Float64Array | number[]} target_points
     * @param {Float64Array | number[]} target_normals
     * @param {number} normal_weight
     * @returns {WTransformationFitResult}
     */
    planes(points, normals, target_points, target_normals, normal_weight) {
        const val5 = +normal_weight;
        let ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3;
        try {
            ptr0 = passArrayF64ToWasm0(points, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(normals, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = passArrayF64ToWasm0(target_points, wasm.__wbindgen_malloc);
            len2 = WASM_VECTOR_LEN;
            ptr3 = passArrayF64ToWasm0(target_normals, wasm.__wbindgen_malloc);
            len3 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr3) { wasm.__wbindgen_free(ptr3, len3 * 8, 8); }
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 8, 8); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wtransformationfit_planes(this.__wbg_ptr, ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3, val5);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WTransformationFitResult.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} points
     * @param {Float64Array | number[]} plane_points
     * @param {Float64Array | number[]} normals
     * @param {Float64Array | number[] | null} [weights]
     * @returns {WTransformationFitResult}
     */
    pointsToPlanes(points, plane_points, normals, weights) {
        let ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3;
        try {
            ptr0 = passArrayF64ToWasm0(points, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(plane_points, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = passArrayF64ToWasm0(normals, wasm.__wbindgen_malloc);
            len2 = WASM_VECTOR_LEN;
            ptr3 = isLikeNone(weights) ? 0 : passArrayF64ToWasm0(weights, wasm.__wbindgen_malloc);
            len3 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr3) { wasm.__wbindgen_free(ptr3, len3 * 8, 8); }
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 8, 8); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wtransformationfit_pointsToPlanes(this.__wbg_ptr, ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WTransformationFitResult.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} source
     * @param {Float64Array | number[]} target
     * @param {Float64Array | number[] | null} [weights]
     * @returns {WTransformationFitResult}
     */
    points(source, target, weights) {
        let ptr0, len0, ptr1, len1, ptr2, len2;
        try {
            ptr0 = passArrayF64ToWasm0(source, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(target, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = isLikeNone(weights) ? 0 : passArrayF64ToWasm0(weights, wasm.__wbindgen_malloc);
            len2 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 8, 8); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wtransformationfit_points(this.__wbg_ptr, ptr0, len0, ptr1, len1, ptr2, len2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WTransformationFitResult.__wrap(ret[0]);
    }
    /**
     * @param {Float64Array | number[]} centers
     * @param {Float64Array | number[]} radii
     * @param {Float64Array | number[]} target_centers
     * @param {Float64Array | number[]} target_radii
     * @returns {WTransformationFitResult}
     */
    spheres(centers, radii, target_centers, target_radii) {
        let ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3;
        try {
            ptr0 = passArrayF64ToWasm0(centers, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(radii, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = passArrayF64ToWasm0(target_centers, wasm.__wbindgen_malloc);
            len2 = WASM_VECTOR_LEN;
            ptr3 = passArrayF64ToWasm0(target_radii, wasm.__wbindgen_malloc);
            len3 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr3) { wasm.__wbindgen_free(ptr3, len3 * 8, 8); }
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 8, 8); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wtransformationfit_spheres(this.__wbg_ptr, ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WTransformationFitResult.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WTransformationFit.prototype[Symbol.dispose] = WTransformationFit.prototype.free;

export class WTransformationFitResult {
    static __wrap(ptr) {
        const obj = Object.create(WTransformationFitResult.prototype);
        obj.__wbg_ptr = ptr;
        WTransformationFitResultFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WTransformationFitResultFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wtransformationfitresult_free(ptr, 0);
    }
    /**
     * The root of the mean of the squared residuals.
     * @returns {number}
     */
    get error() {
        const ret = wasm.wtransformationfitresult_error(this.__wbg_ptr);
        return ret;
    }
    /**
     * @returns {boolean}
     */
    get isConverged() {
        const ret = wasm.wtransformationfitresult_isConverged(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {number}
     */
    get iterations() {
        const ret = wasm.wtransformationfitresult_iterations(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @returns {Float64Array}
     */
    residuals() {
        const ret = wasm.wtransformationfitresult_residuals(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {WSimilitude}
     */
    transformation() {
        const ret = wasm.wtransformationfitresult_transformation(this.__wbg_ptr);
        return WSimilitude.__wrap(ret);
    }
}
if (Symbol.dispose) WTransformationFitResult.prototype[Symbol.dispose] = WTransformationFitResult.prototype.free;

/**
 * The ellipse of an uncertain phasor vector.
 */
export class WUncertainEllipse {
    static __wrap(ptr) {
        const obj = Object.create(WUncertainEllipse.prototype);
        obj.__wbg_ptr = ptr;
        WUncertainEllipseFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WUncertainEllipseFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wuncertainellipse_free(ptr, 0);
    }
    /**
     * @returns {WCovariance}
     */
    axesCovariance() {
        const ret = wasm.wuncertainellipse_axesCovariance(this.__wbg_ptr);
        return WCovariance.__wrap(ret);
    }
    /**
     * @returns {number}
     */
    get directionDeviation() {
        const ret = wasm.wuncertainellipse_directionDeviation(this.__wbg_ptr);
        return ret;
    }
    /**
     * @returns {boolean}
     */
    get hasAxes() {
        const ret = wasm.wuncertainellipse_hasAxes(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {boolean}
     */
    get hasPlane() {
        const ret = wasm.wuncertainellipse_hasPlane(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {Float64Array}
     */
    majorAxis() {
        const ret = wasm.wuncertainellipse_majorAxis(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {Float64Array}
     */
    minorAxis() {
        const ret = wasm.wuncertainellipse_minorAxis(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {Float64Array | number[]} re
     * @param {Float64Array | number[]} im
     * @param {WNoise} covariance
     */
    constructor(re, im, covariance) {
        _assertClass(covariance, WNoise);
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
        const ret = wasm.wuncertainellipse_new(ptr0, len0, ptr1, len1, covariance.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        this.__wbg_ptr = ret[0];
        WUncertainEllipseFinalization.register(this, this.__wbg_ptr, this);
        return this;
    }
    /**
     * The unit normal of the plane, for three phases.
     * @returns {Float64Array}
     */
    normal() {
        const ret = wasm.wuncertainellipse_normal(this.__wbg_ptr);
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
    get phaseDeviation() {
        const ret = wasm.wuncertainellipse_phaseDeviation(this.__wbg_ptr);
        return ret;
    }
    /**
     * @returns {number}
     */
    get phase() {
        const ret = wasm.wuncertainellipse_phase(this.__wbg_ptr);
        return ret;
    }
    /**
     * @returns {number}
     */
    get semiMajor() {
        const ret = wasm.wuncertainellipse_semiMajor(this.__wbg_ptr);
        return ret;
    }
    /**
     * @returns {number}
     */
    get semiMinor() {
        const ret = wasm.wuncertainellipse_semiMinor(this.__wbg_ptr);
        return ret;
    }
    /**
     * @returns {Float64Array}
     */
    tiltDeviations() {
        const ret = wasm.wuncertainellipse_tiltDeviations(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
}
if (Symbol.dispose) WUncertainEllipse.prototype[Symbol.dispose] = WUncertainEllipse.prototype.free;

/**
 * One update as a projection in a space with one dimension for each source of uncertainty.
 */
export class WUpdateGeometry {
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WUpdateGeometryFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wupdategeometry_free(ptr, 0);
    }
    /**
     * @returns {WCovariance}
     */
    covariance() {
        const ret = wasm.wupdategeometry_covariance(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WCovariance.__wrap(ret[0]);
    }
    /**
     * @returns {Float64Array}
     */
    dataVector() {
        const ret = wasm.wupdategeometry_dataVector(this.__wbg_ptr);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * The dimension of the space.
     * @returns {number}
     */
    get dimensions() {
        const ret = wasm.wupdategeometry_dimensions(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @returns {Float64Array}
     */
    errorVectors() {
        const ret = wasm.wupdategeometry_errorVectors(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {Float64Array}
     */
    estimate() {
        const ret = wasm.wupdategeometry_estimate(this.__wbg_ptr);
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
    logLikelihood() {
        const ret = wasm.wupdategeometry_logLikelihood(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return ret[0];
    }
    /**
     * @returns {WSubspace}
     */
    measurementBlade() {
        const ret = wasm.wupdategeometry_measurementBlade(this.__wbg_ptr);
        return WSubspace.__wrap(ret);
    }
    /**
     * @returns {Float64Array}
     */
    measurementVectors() {
        const ret = wasm.wupdategeometry_measurementVectors(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {Float64Array | number[]} mean
     * @param {WNoise} covariance
     * @param {Float64Array | number[]} measured
     * @param {Float64Array | number[]} h
     * @param {WNoise} noise
     */
    constructor(mean, covariance, measured, h, noise) {
        _assertClass(covariance, WNoise);
        _assertClass(noise, WNoise);
        let ptr0, len0, ptr1, len1, ptr2, len2;
        try {
            ptr0 = passArrayF64ToWasm0(mean, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(measured, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
            ptr2 = passArrayF64ToWasm0(h, wasm.__wbindgen_malloc);
            len2 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 8, 8); }
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wupdategeometry_new(ptr0, len0, covariance.__wbg_ptr, ptr1, len1, ptr2, len2, noise.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        this.__wbg_ptr = ret[0];
        WUpdateGeometryFinalization.register(this, this.__wbg_ptr, this);
        return this;
    }
    /**
     * @returns {Float64Array}
     */
    stateVectors() {
        const ret = wasm.wupdategeometry_stateVectors(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
}
if (Symbol.dispose) WUpdateGeometry.prototype[Symbol.dispose] = WUpdateGeometry.prototype.free;

/**
 * The result of an update.
 */
export class WUpdateResult {
    static __wrap(ptr) {
        const obj = Object.create(WUpdateResult.prototype);
        obj.__wbg_ptr = ptr;
        WUpdateResultFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WUpdateResultFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wupdateresult_free(ptr, 0);
    }
    /**
     * @returns {Float64Array}
     */
    innovation() {
        const ret = wasm.wupdateresult_innovation(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @returns {boolean}
     */
    get isAccepted() {
        const ret = wasm.wupdateresult_isAccepted(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {boolean}
     */
    get isConverged() {
        const ret = wasm.wupdateresult_isConverged(this.__wbg_ptr);
        return ret !== 0;
    }
    /**
     * @returns {number}
     */
    get logLikelihood() {
        const ret = wasm.wupdateresult_logLikelihood(this.__wbg_ptr);
        return ret;
    }
    /**
     * @returns {number}
     */
    normalizedInnovationSquared() {
        const ret = wasm.wupdateresult_normalizedInnovationSquared(this.__wbg_ptr);
        return ret;
    }
    /**
     * @returns {Float64Array}
     */
    normalizedInnovation() {
        const ret = wasm.wupdateresult_normalizedInnovation(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * With a robust loss, the weight of each group.
     * @returns {Float64Array | undefined}
     */
    weights() {
        const ret = wasm.wupdateresult_weights(this.__wbg_ptr);
        let v1;
        if (ret[0] !== 0) {
            v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
            wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        }
        return v1;
    }
}
if (Symbol.dispose) WUpdateResult.prototype[Symbol.dispose] = WUpdateResult.prototype.free;

/**
 * The mean and the covariance of a vector.
 */
export class WVectorEstimate {
    static __wrap(ptr) {
        const obj = Object.create(WVectorEstimate.prototype);
        obj.__wbg_ptr = ptr;
        WVectorEstimateFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WVectorEstimateFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wvectorestimate_free(ptr, 0);
    }
    /**
     * @returns {WCovariance}
     */
    covariance() {
        const ret = wasm.wvectorestimate_covariance(this.__wbg_ptr);
        return WCovariance.__wrap(ret);
    }
    /**
     * @returns {Float64Array}
     */
    mean() {
        const ret = wasm.wvectorestimate_mean(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
}
if (Symbol.dispose) WVectorEstimate.prototype[Symbol.dispose] = WVectorEstimate.prototype.free;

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
 * A vector with its rates.
 */
export class WVectorTangent {
    static __wrap(ptr) {
        const obj = Object.create(WVectorTangent.prototype);
        obj.__wbg_ptr = ptr;
        WVectorTangentFinalization.register(obj, obj.__wbg_ptr, obj);
        return obj;
    }
    __destroy_into_raw() {
        const ptr = this.__wbg_ptr;
        this.__wbg_ptr = 0;
        WVectorTangentFinalization.unregister(this);
        return ptr;
    }
    free() {
        const ptr = this.__destroy_into_raw();
        wasm.__wbg_wvectortangent_free(ptr, 0);
    }
    /**
     * @param {WVectorTangent} o
     * @returns {WVectorTangent}
     */
    add(o) {
        _assertClass(o, WVectorTangent);
        const ret = wasm.wvectortangent_add(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WVectorTangent.__wrap(ret[0]);
    }
    /**
     * @param {number} i
     * @returns {WScalarJet}
     */
    component(i) {
        const ret = wasm.wvectortangent_component(this.__wbg_ptr, i);
        return WScalarJet.__wrap(ret);
    }
    /**
     * @param {WSpace} space
     * @param {Float64Array | number[]} value
     * @param {number} count
     * @returns {WVectorTangent}
     */
    static constant(space, value, count) {
        _assertClass(space, WSpace);
        const val2 = +count;
        const ptr0 = passArrayF64ToWasm0(value, wasm.__wbindgen_malloc);
        const len0 = WASM_VECTOR_LEN;
        const ret = wasm.wvectortangent_constant(space.__wbg_ptr, ptr0, len0, val2);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WVectorTangent.__wrap(ret[0]);
    }
    /**
     * @returns {WVectorTangent}
     */
    copy() {
        const ret = wasm.wvectortangent_copy(this.__wbg_ptr);
        return WVectorTangent.__wrap(ret);
    }
    /**
     * The number of directions.
     * @returns {number}
     */
    get count() {
        const ret = wasm.wvectortangent_count(this.__wbg_ptr);
        return ret >>> 0;
    }
    /**
     * @param {WScalarJet} s
     * @returns {WVectorTangent}
     */
    divide(s) {
        _assertClass(s, WScalarJet);
        const ret = wasm.wvectortangent_divide(this.__wbg_ptr, s.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WVectorTangent.__wrap(ret[0]);
    }
    /**
     * @param {WVectorTangent} o
     * @returns {WScalarJet}
     */
    dot(o) {
        _assertClass(o, WVectorTangent);
        const ret = wasm.wvectortangent_dot(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WScalarJet.__wrap(ret[0]);
    }
    /**
     * @param {WSpace} space
     * @param {Float64Array | number[]} value
     * @param {Float64Array | number[]} derivatives
     * @param {boolean} euclidean
     * @returns {Float64Array}
     */
    static gradientFrom(space, value, derivatives, euclidean) {
        _assertClass(space, WSpace);
        const val3 = +euclidean;
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArrayF64ToWasm0(value, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(derivatives, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wvectortangent_gradientFrom(space.__wbg_ptr, ptr0, len0, ptr1, len1, val3);
        if (ret[3]) {
            throw takeFromExternrefTable0(ret[2]);
        }
        var v4 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v4;
    }
    /**
     * @param {WVectorTangent} o
     * @returns {WScalarJet}
     */
    innerProduct(o) {
        _assertClass(o, WVectorTangent);
        const ret = wasm.wvectortangent_innerProduct(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WScalarJet.__wrap(ret[0]);
    }
    /**
     * @returns {WScalarJet}
     */
    normSquared() {
        const ret = wasm.wvectortangent_normSquared(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WScalarJet.__wrap(ret[0]);
    }
    /**
     * @returns {WScalarJet}
     */
    norm() {
        const ret = wasm.wvectortangent_norm(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WScalarJet.__wrap(ret[0]);
    }
    /**
     * @param {WVectorTangent} o
     * @returns {WBivectorTangent}
     */
    outerProduct(o) {
        _assertClass(o, WVectorTangent);
        const ret = wasm.wvectortangent_outerProduct(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WBivectorTangent.__wrap(ret[0]);
    }
    /**
     * @param {number} k
     * @returns {Float64Array}
     */
    rate(k) {
        const ret = wasm.wvectortangent_rate(this.__wbg_ptr, k);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * @param {WVectorTangent} o
     * @returns {WVectorTangent}
     */
    subtract(o) {
        _assertClass(o, WVectorTangent);
        const ret = wasm.wvectortangent_subtract(this.__wbg_ptr, o.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WVectorTangent.__wrap(ret[0]);
    }
    /**
     * @param {WScalarJet} s
     * @returns {WVectorTangent}
     */
    times(s) {
        _assertClass(s, WScalarJet);
        const ret = wasm.wvectortangent_times(this.__wbg_ptr, s.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WVectorTangent.__wrap(ret[0]);
    }
    /**
     * @returns {WSubspaceTangent}
     */
    toSubspace() {
        const ret = wasm.wvectortangent_toSubspace(this.__wbg_ptr);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WSubspaceTangent.__wrap(ret[0]);
    }
    /**
     * @returns {Float64Array}
     */
    value() {
        const ret = wasm.wvectortangent_value(this.__wbg_ptr);
        var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
        wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
        return v1;
    }
    /**
     * `rates` has the components of each direction, one direction after the other.
     * @param {WSpace} space
     * @param {Float64Array | number[]} value
     * @param {Float64Array | number[]} rates
     * @returns {WVectorTangent}
     */
    static withRates(space, value, rates) {
        _assertClass(space, WSpace);
        let ptr0, len0, ptr1, len1;
        try {
            ptr0 = passArrayF64ToWasm0(value, wasm.__wbindgen_malloc);
            len0 = WASM_VECTOR_LEN;
            ptr1 = passArrayF64ToWasm0(rates, wasm.__wbindgen_malloc);
            len1 = WASM_VECTOR_LEN;
        } catch (e) {
            if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
            if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
            throw e;
        }
        const ret = wasm.wvectortangent_withRates(space.__wbg_ptr, ptr0, len0, ptr1, len1);
        if (ret[2]) {
            throw takeFromExternrefTable0(ret[1]);
        }
        return WVectorTangent.__wrap(ret[0]);
    }
}
if (Symbol.dispose) WVectorTangent.prototype[Symbol.dispose] = WVectorTangent.prototype.free;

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
 * The adjoint of the differential of f at x, applied to b.
 * @param {Function} f
 * @param {WMultivector} x
 * @param {WMultivector} b
 * @param {Uint32Array | number[] | null | undefined} grades
 * @param {number | null | undefined} n
 * @param {boolean} euclidean
 * @returns {WMultivector}
 */
export function calculusAdjoint(f, x, b, grades, n, euclidean) {
    _assertClass(x, WMultivector);
    _assertClass(b, WMultivector);
    const val2 = +(isLikeNone(n) ? Number.MAX_SAFE_INTEGER : (n) >>> 0);
    const val3 = +euclidean;
    var ptr0 = isLikeNone(grades) ? 0 : passArray32ToWasm0(grades, wasm.__wbindgen_malloc);
    var len0 = WASM_VECTOR_LEN;
    const ret = wasm.calculusAdjoint(f, x.__wbg_ptr, b.__wbg_ptr, ptr0, len0, val2, val3);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return WMultivector.__wrap(ret[0]);
}

/**
 * The derivative of the given order of `f(x + t a)` at t = 0.
 * @param {Function} f
 * @param {WMultivector} x
 * @param {WMultivector} a
 * @param {number} order
 * @returns {WMultivector}
 */
export function calculusDifferential(f, x, a, order) {
    _assertClass(x, WMultivector);
    _assertClass(a, WMultivector);
    const ret = wasm.calculusDifferential(f, x.__wbg_ptr, a.__wbg_ptr, order);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return WMultivector.__wrap(ret[0]);
}

/**
 * @param {Function} f
 * @param {WMultivectorJet} x
 * @param {WMultivectorJet} a
 * @param {number} order
 * @returns {WMultivectorJet}
 */
export function calculusDifferentialOfJet(f, x, a, order) {
    _assertClass(x, WMultivectorJet);
    _assertClass(a, WMultivectorJet);
    const ret = wasm.calculusDifferentialOfJet(f, x.__wbg_ptr, a.__wbg_ptr, order);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return WMultivectorJet.__wrap(ret[0]);
}

/**
 * A derivative of a function of a multivector. `operator` is one of `derivative`, `right-derivative`, `full`, `divergence`, `curl` and `laplacian`.
 * @param {string} operator
 * @param {Function} f
 * @param {WMultivector} x
 * @param {Uint32Array | number[] | null | undefined} grades
 * @param {number | null | undefined} n
 * @param {WMultivector | null | undefined} within
 * @param {boolean} euclidean
 * @returns {WMultivector}
 */
export function calculusOperator(operator, f, x, grades, n, within, euclidean) {
    _assertClass(x, WMultivector);
    const val4 = +(isLikeNone(n) ? Number.MAX_SAFE_INTEGER : (n) >>> 0);
    const val5 = +euclidean;
    let ptr0, len0, ptr1, len1, ptr2 = 0;
    try {
        ptr0 = passStringToWasm0(operator, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = isLikeNone(grades) ? 0 : passArray32ToWasm0(grades, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
        if (!isLikeNone(within)) {
            _assertClass(within, WMultivector);
            ptr2 = within.__destroy_into_raw();
        }
    } catch (e) {
        if (ptr2) wasm.__wbg_wmultivector_free(ptr2, 1);
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 4, 4); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
        throw e;
    }
    const ret = wasm.calculusOperator(ptr0, len0, f, x.__wbg_ptr, ptr1, len1, val4, ptr2, val5);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return WMultivector.__wrap(ret[0]);
}

/**
 * The same at a point that carries derivatives, in the function of another operator.
 * @param {string} operator
 * @param {Function} f
 * @param {WMultivectorJet} x
 * @param {Uint32Array | number[] | null | undefined} grades
 * @param {number | null | undefined} n
 * @param {WMultivector | null | undefined} within
 * @param {boolean} euclidean
 * @returns {WMultivectorJet}
 */
export function calculusOperatorOfJet(operator, f, x, grades, n, within, euclidean) {
    _assertClass(x, WMultivectorJet);
    const val4 = +(isLikeNone(n) ? Number.MAX_SAFE_INTEGER : (n) >>> 0);
    const val5 = +euclidean;
    let ptr0, len0, ptr1, len1, ptr2 = 0;
    try {
        ptr0 = passStringToWasm0(operator, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = isLikeNone(grades) ? 0 : passArray32ToWasm0(grades, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
        if (!isLikeNone(within)) {
            _assertClass(within, WMultivector);
            ptr2 = within.__destroy_into_raw();
        }
    } catch (e) {
        if (ptr2) wasm.__wbg_wmultivector_free(ptr2, 1);
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 4, 4); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 1, 1); }
        throw e;
    }
    const ret = wasm.calculusOperatorOfJet(ptr0, len0, f, x.__wbg_ptr, ptr1, len1, val4, ptr2, val5);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return WMultivectorJet.__wrap(ret[0]);
}

/**
 * `[mean, lower limit, upper limit, p-value]` of a test of normalised squares.
 * @param {Float64Array | number[]} squares
 * @param {number} degrees_of_freedom
 * @param {number} probability
 * @returns {Float64Array}
 */
export function checkConsistency(squares, degrees_of_freedom, probability) {
    const val2 = +degrees_of_freedom;
    const val3 = +probability;
    const ptr0 = passArrayF64ToWasm0(squares, wasm.__wbindgen_malloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.checkConsistency(ptr0, len0, val2, val3);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v4 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v4;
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
 * @param {number} probability
 * @param {number} degrees_of_freedom
 * @returns {number}
 */
export function chiSquaredQuantile(probability, degrees_of_freedom) {
    const ret = wasm.chiSquaredQuantile(probability, degrees_of_freedom);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return ret[0];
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
 * The best covariance with a symmetry for some samples.
 * @param {Float64Array | number[]} samples
 * @param {number} n
 * @param {WSymmetryGroup} group
 * @returns {Float64Array}
 */
export function estimateSymmetricCovariance(samples, n, group) {
    _assertClass(group, WSymmetryGroup);
    const val2 = +n;
    const ptr0 = passArrayF64ToWasm0(samples, wasm.__wbindgen_malloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.estimateSymmetricCovariance(ptr0, len0, val2, group.__wbg_ptr);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v3 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v3;
}

/**
 * How strongly the exponential of a bivector enlarges small relative changes.
 * @param {WBivector} b
 * @returns {number}
 */
export function exponentialCondition(b) {
    _assertClass(b, WBivector);
    const ret = wasm.exponentialCondition(b.__wbg_ptr);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return ret[0];
}

/**
 * `run` gets a report, runs a filter, and lets it `tell` the report. The result is `[log-likelihood, number of the best run, iterations, is converged]`.
 * @param {Function} run
 * @param {WNoiseEstimate[]} estimates
 * @param {number} max_iterations
 * @param {number} tolerance
 * @returns {Float64Array}
 */
export function fitNoise(run, estimates, max_iterations, tolerance) {
    const val2 = +max_iterations;
    const val3 = +tolerance;
    const ptr0 = passArrayJsValueToWasm0(estimates, wasm.__wbindgen_malloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.fitNoise(run, ptr0, len0, val2, val3);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v4 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v4;
}

/**
 * The rotation of the pairs (Re, Im) of some complex numbers by an angle.
 * @param {number} angle
 * @param {number} copies
 * @returns {Float64Array}
 */
export function frameRotation(angle, copies) {
    const ret = wasm.frameRotation(angle, copies);
    var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v1;
}

/**
 * @param {WSubspace} start
 * @param {WBivector} direction
 * @returns {WSubspace}
 */
export function geodesicExponential(start, direction) {
    _assertClass(start, WSubspace);
    _assertClass(direction, WBivector);
    const ret = wasm.geodesicExponential(start.__wbg_ptr, direction.__wbg_ptr);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return WSubspace.__wrap(ret[0]);
}

/**
 * The bivector of the shortest turn from one blade to another.
 * @param {WSubspace} start
 * @param {WSubspace} target
 * @returns {WBivector}
 */
export function geodesicLogarithm(start, target) {
    _assertClass(start, WSubspace);
    _assertClass(target, WSubspace);
    const ret = wasm.geodesicLogarithm(start.__wbg_ptr, target.__wbg_ptr);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return WBivector.__wrap(ret[0]);
}

/**
 * One step of inertial navigation without a filter: `[R by rows, v, p]`. `slopes` are the changes per second of the six measured numbers.
 * @param {Float64Array | number[]} state
 * @param {Float64Array | number[]} angular_velocity
 * @param {Float64Array | number[]} acceleration
 * @param {number} time
 * @param {Float64Array | number[]} gravity
 * @param {Float64Array | number[]} slopes
 * @returns {Float64Array}
 */
export function inertialStep(state, angular_velocity, acceleration, time, gravity, slopes) {
    const val6 = +time;
    let ptr0, len0, ptr1, len1, ptr2, len2, ptr3, len3, ptr4, len4;
    try {
        ptr0 = passArrayF64ToWasm0(state, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArrayF64ToWasm0(angular_velocity, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
        ptr2 = passArrayF64ToWasm0(acceleration, wasm.__wbindgen_malloc);
        len2 = WASM_VECTOR_LEN;
        ptr3 = passArrayF64ToWasm0(gravity, wasm.__wbindgen_malloc);
        len3 = WASM_VECTOR_LEN;
        ptr4 = passArrayF64ToWasm0(slopes, wasm.__wbindgen_malloc);
        len4 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr4) { wasm.__wbindgen_free(ptr4, len4 * 8, 8); }
        if (ptr3) { wasm.__wbindgen_free(ptr3, len3 * 8, 8); }
        if (ptr2) { wasm.__wbindgen_free(ptr2, len2 * 8, 8); }
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.inertialStep(ptr0, len0, ptr1, len1, ptr2, len2, val6, ptr3, len3, ptr4, len4);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v7 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v7;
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
 * `M x + b` for a vector with rates.
 * @param {WSpace} space
 * @param {Float64Array | number[]} m
 * @param {WVectorTangent} x
 * @returns {WVectorTangent}
 */
export function linearTangent(space, m, x) {
    _assertClass(space, WSpace);
    _assertClass(x, WVectorTangent);
    const ptr0 = passArrayF64ToWasm0(m, wasm.__wbindgen_malloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.linearTangent(space.__wbg_ptr, ptr0, len0, x.__wbg_ptr);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return WVectorTangent.__wrap(ret[0]);
}

/**
 * @param {WSimilitude} s
 * @returns {number}
 */
export function logarithmCondition(s) {
    _assertClass(s, WSimilitude);
    const ret = wasm.logarithmCondition(s.__wbg_ptr);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return ret[0];
}

/**
 * The part of a matrix that commutes with J, and then the part that reverses it.
 * @param {Float64Array | number[]} p
 * @param {number} n
 * @returns {Float64Array}
 */
export function mirrorParts(p, n) {
    const val2 = +n;
    const ptr0 = passArrayF64ToWasm0(p, wasm.__wbindgen_malloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.mirrorParts(ptr0, len0, val2);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v3 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v3;
}

/**
 * The principal angles that say how well a state is seen, in growing order. A zero belongs to a state that cannot be seen.
 * @param {Float64Array | number[]} f
 * @param {number} n
 * @param {Float64Array | number[]} h
 * @param {number} m
 * @returns {Float64Array}
 */
export function observabilityAngles(f, n, h, m) {
    const val3 = +n;
    const val4 = +m;
    let ptr0, len0, ptr1, len1;
    try {
        ptr0 = passArrayF64ToWasm0(f, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArrayF64ToWasm0(h, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.observabilityAngles(ptr0, len0, val3, ptr1, len1, val4);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v5 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v5;
}

/**
 * @param {WSubspace} start
 * @param {WBivector} direction
 * @param {WBivector} moved
 * @returns {WBivector}
 */
export function parallelTransport(start, direction, moved) {
    _assertClass(start, WSubspace);
    _assertClass(direction, WBivector);
    _assertClass(moved, WBivector);
    const ret = wasm.parallelTransport(start.__wbg_ptr, direction.__wbg_ptr, moved.__wbg_ptr);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return WBivector.__wrap(ret[0]);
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
 * `[weight, cost, log density]` of a group of numbers with a squared distance.
 * @param {Float64Array | number[]} rule
 * @param {number} square
 * @param {number} size
 * @returns {Float64Array}
 */
export function robustLoss(rule, square, size) {
    const val2 = +square;
    const val3 = +size;
    const ptr0 = passArrayF64ToWasm0(rule, wasm.__wbindgen_malloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.robustLoss(ptr0, len0, val2, val3);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v4 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v4;
}

/**
 * The gain of Wiener's filter for a scalar signal `s' = a s + w` with the given noises, at the frequencies `2πk/T`, and the variance of its error.
 * @param {number} a
 * @param {number} noise
 * @param {number} measurement_noise
 * @param {number} period
 * @returns {Float64Array}
 */
export function scalarWienerFilter(a, noise, measurement_noise, period) {
    const ret = wasm.scalarWienerFilter(a, noise, measurement_noise, period);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v1 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v1;
}

/**
 * @param {WSubspace} start
 * @param {WBivector} a
 * @param {WBivector} b
 * @returns {number}
 */
export function sectionalCurvature(start, a, b) {
    _assertClass(start, WSubspace);
    _assertClass(a, WBivector);
    _assertClass(b, WBivector);
    const ret = wasm.sectionalCurvature(start.__wbg_ptr, a.__wbg_ptr, b.__wbg_ptr);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return ret[0];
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
 * The steady state of a system with a symmetry, from one small problem for each mode.
 * @param {WModeDecomposition} modes
 * @param {Float64Array | number[]} f
 * @param {WNoise} noise
 * @param {Float64Array | number[]} h
 * @param {number} m
 * @param {WNoise} measurement_noise
 * @returns {WSteadyState}
 */
export function symmetricSteadyState(modes, f, noise, h, m, measurement_noise) {
    _assertClass(modes, WModeDecomposition);
    _assertClass(noise, WNoise);
    _assertClass(measurement_noise, WNoise);
    const val3 = +m;
    let ptr0, len0, ptr1, len1;
    try {
        ptr0 = passArrayF64ToWasm0(f, wasm.__wbindgen_malloc);
        len0 = WASM_VECTOR_LEN;
        ptr1 = passArrayF64ToWasm0(h, wasm.__wbindgen_malloc);
        len1 = WASM_VECTOR_LEN;
    } catch (e) {
        if (ptr1) { wasm.__wbindgen_free(ptr1, len1 * 8, 8); }
        if (ptr0) { wasm.__wbindgen_free(ptr0, len0 * 8, 8); }
        throw e;
    }
    const ret = wasm.symmetricSteadyState(modes.__wbg_ptr, ptr0, len0, noise.__wbg_ptr, ptr1, len1, val3, measurement_noise.__wbg_ptr);
    if (ret[2]) {
        throw takeFromExternrefTable0(ret[1]);
    }
    return WSteadyState.__wrap(ret[0]);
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
 * `[statistic, degrees of freedom, p-value]` of the test that the covariance of some samples has a symmetry.
 * @param {Float64Array | number[]} samples
 * @param {number} n
 * @param {WModeDecomposition} modes
 * @returns {Float64Array}
 */
export function symmetryTest(samples, n, modes) {
    _assertClass(modes, WModeDecomposition);
    const val2 = +n;
    const ptr0 = passArrayF64ToWasm0(samples, wasm.__wbindgen_malloc);
    const len0 = WASM_VECTOR_LEN;
    const ret = wasm.symmetryTest(ptr0, len0, val2, modes.__wbg_ptr);
    if (ret[3]) {
        throw takeFromExternrefTable0(ret[2]);
    }
    var v3 = getArrayF64FromWasm0(ret[0], ret[1]).slice();
    wasm.__wbindgen_free(ret[0], ret[1] * 8, 8);
    return v3;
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
        __wbg___wbindgen_debug_string_f249a2a76caa9a55: function(arg0, arg1) {
            const ret = debugString(arg1);
            const ptr1 = passStringToWasm0(ret, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            const len1 = WASM_VECTOR_LEN;
            getDataViewMemory0().setInt32((arg0 >>> 0) + 4 * 1, len1, true);
            getDataViewMemory0().setInt32((arg0 >>> 0) + 4 * 0, ptr1, true);
        },
        __wbg___wbindgen_number_get_934b640d0889af78: function(arg0, arg1) {
            const obj = arg1;
            const ret = typeof(obj) === 'number' ? obj : undefined;
            getDataViewMemory0().setFloat64((arg0 >>> 0) + 8 * 1, isLikeNone(ret) ? 0 : ret, true);
            getDataViewMemory0().setInt32((arg0 >>> 0) + 4 * 0, !isLikeNone(ret), true);
        },
        __wbg___wbindgen_string_get_7ce8eee7fd327545: function(arg0, arg1) {
            const obj = arg1;
            const ret = typeof(obj) === 'string' ? obj : undefined;
            var ptr1 = isLikeNone(ret) ? 0 : passStringToWasm0(ret, wasm.__wbindgen_malloc, wasm.__wbindgen_realloc);
            var len1 = WASM_VECTOR_LEN;
            getDataViewMemory0().setInt32((arg0 >>> 0) + 4 * 1, len1, true);
            getDataViewMemory0().setInt32((arg0 >>> 0) + 4 * 0, ptr1, true);
        },
        __wbg___wbindgen_throw_4c88d8bf264fd984: function(arg0, arg1) {
            throw new Error(getStringFromWasm0(arg0, arg1));
        },
        __wbg_call_a410eb4b59ed5965: function() { return handleError(function (arg0, arg1, arg2) {
            const ret = arg0.call(arg1, arg2);
            return ret;
        }, arguments); },
        __wbg_from_eac91875c8a5ffa4: function(arg0) {
            const ret = Array.from(arg0);
            return ret;
        },
        __wbg_get_2080c49015e35254: function() { return handleError(function (arg0, arg1) {
            const ret = Reflect.get(arg0, arg1);
            return ret;
        }, arguments); },
        __wbg_get_unchecked_e6325ad374eff861: function(arg0, arg1) {
            const ret = arg0[arg1 >>> 0];
            return ret;
        },
        __wbg_length_b03a0fabb109b1e9: function(arg0) {
            const ret = arg0.length;
            return ret;
        },
        __wbg_new_37eb45aaf5eeb820: function() {
            const ret = new Array();
            return ret;
        },
        __wbg_new_from_slice_aaf85a9746711968: function(arg0, arg1) {
            const ret = new Float64Array(getArrayF64FromWasm0(arg0, arg1));
            return ret;
        },
        __wbg_of_e7ea0fcd535c1444: function(arg0, arg1) {
            const ret = Array.of(arg0, arg1);
            return ret;
        },
        __wbg_push_c9f4893fc209f768: function(arg0, arg1) {
            const ret = arg0.push(arg1);
            return ret;
        },
        __wbg_wbivector_unwrap: function(arg0) {
            const ret = WBivector.__unwrap(arg0);
            return ret;
        },
        __wbg_wcomplexarray_new: function(arg0) {
            const ret = WComplexArray.__wrap(arg0);
            return ret;
        },
        __wbg_wcovariance_new: function(arg0) {
            const ret = WCovariance.__wrap(arg0);
            return ret;
        },
        __wbg_wcovariance_unwrap: function(arg0) {
            const ret = WCovariance.__unwrap(arg0);
            return ret;
        },
        __wbg_wfitreport_new: function(arg0) {
            const ret = WFitReport.__wrap(arg0);
            return ret;
        },
        __wbg_wgaussian_new: function(arg0) {
            const ret = WGaussian.__wrap(arg0);
            return ret;
        },
        __wbg_wmotorestimate_new: function(arg0) {
            const ret = WMotorEstimate.__wrap(arg0);
            return ret;
        },
        __wbg_wmultivector_new: function(arg0) {
            const ret = WMultivector.__wrap(arg0);
            return ret;
        },
        __wbg_wmultivector_unwrap: function(arg0) {
            const ret = WMultivector.__unwrap(arg0);
            return ret;
        },
        __wbg_wmultivectorjet_new: function(arg0) {
            const ret = WMultivectorJet.__wrap(arg0);
            return ret;
        },
        __wbg_wmultivectorjet_unwrap: function(arg0) {
            const ret = WMultivectorJet.__unwrap(arg0);
            return ret;
        },
        __wbg_wnoiseestimate_unwrap: function(arg0) {
            const ret = WNoiseEstimate.__unwrap(arg0);
            return ret;
        },
        __wbg_wouterderivation_unwrap: function(arg0) {
            const ret = WOuterDerivation.__unwrap(arg0);
            return ret;
        },
        __wbg_wpolyphaseestimate_new: function(arg0) {
            const ret = WPolyphaseEstimate.__wrap(arg0);
            return ret;
        },
        __wbg_wprediction_unwrap: function(arg0) {
            const ret = WPrediction.__unwrap(arg0);
            return ret;
        },
        __wbg_wscalarjet_new: function(arg0) {
            const ret = WScalarJet.__wrap(arg0);
            return ret;
        },
        __wbg_wscalarjet_unwrap: function(arg0) {
            const ret = WScalarJet.__unwrap(arg0);
            return ret;
        },
        __wbg_wsimilitude_new: function(arg0) {
            const ret = WSimilitude.__wrap(arg0);
            return ret;
        },
        __wbg_wsimilitudetangent_new: function(arg0) {
            const ret = WSimilitudeTangent.__wrap(arg0);
            return ret;
        },
        __wbg_wspaceoutermorphism_unwrap: function(arg0) {
            const ret = WSpaceOutermorphism.__unwrap(arg0);
            return ret;
        },
        __wbg_wstate_new: function(arg0) {
            const ret = WState.__wrap(arg0);
            return ret;
        },
        __wbg_wstate_unwrap: function(arg0) {
            const ret = WState.__unwrap(arg0);
            return ret;
        },
        __wbg_wstates_unwrap: function(arg0) {
            const ret = WStates.__unwrap(arg0);
            return ret;
        },
        __wbg_wstatetangent_new: function(arg0) {
            const ret = WStateTangent.__wrap(arg0);
            return ret;
        },
        __wbg_wstatetangent_unwrap: function(arg0) {
            const ret = WStateTangent.__unwrap(arg0);
            return ret;
        },
        __wbg_wsubspace_new: function(arg0) {
            const ret = WSubspace.__wrap(arg0);
            return ret;
        },
        __wbg_wsubspacemotionestimate_new: function(arg0) {
            const ret = WSubspaceMotionEstimate.__wrap(arg0);
            return ret;
        },
        __wbg_wvectorestimate_new: function(arg0) {
            const ret = WVectorEstimate.__wrap(arg0);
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
const WAlternatingFormFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_walternatingform_free(ptr, 1));
const WAveragedFilterReportFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_waveragedfilterreport_free(ptr, 1));
const WBasisSpecsFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wbasisspecs_free(ptr, 1));
const WBilinearFormFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wbilinearform_free(ptr, 1));
const WBivectorFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wbivector_free(ptr, 1));
const WBivectorTangentFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wbivectortangent_free(ptr, 1));
const WBoostAndRotationFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wboostandrotation_free(ptr, 1));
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
const WCovarianceFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wcovariance_free(ptr, 1));
const WDifferentialFormFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wdifferentialform_free(ptr, 1));
const WFilterStepFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wfilterstep_free(ptr, 1));
const WFitReportFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wfitreport_free(ptr, 1));
const WGaussianFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wgaussian_free(ptr, 1));
const WGeometryCalculusFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wgeometrycalculus_free(ptr, 1));
const WHarmonicSpectrumFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wharmonicspectrum_free(ptr, 1));
const WInertialFilterFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_winertialfilter_free(ptr, 1));
const WIntegralEstimateFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wintegralestimate_free(ptr, 1));
const WIntegrationDomainFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wintegrationdomain_free(ptr, 1));
const WKalmanFilterFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wkalmanfilter_free(ptr, 1));
const WLinearKalmanFilterFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wlinearkalmanfilter_free(ptr, 1));
const WManifoldPointFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wmanifoldpoint_free(ptr, 1));
const WMapFitOptionsFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wmapfitoptions_free(ptr, 1));
const WMapFitResultFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wmapfitresult_free(ptr, 1));
const WMapPolarDecompositionFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wmappolardecomposition_free(ptr, 1));
const WMapSequenceFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wmapsequence_free(ptr, 1));
const WModeDecompositionFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wmodedecomposition_free(ptr, 1));
const WMomentsFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wmoments_free(ptr, 1));
const WMotorEstimateFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wmotorestimate_free(ptr, 1));
const WMotorFilterFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wmotorfilter_free(ptr, 1));
const WMotorStatesFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wmotorstates_free(ptr, 1));
const WMultivectorFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wmultivector_free(ptr, 1));
const WMultivectorJetFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wmultivectorjet_free(ptr, 1));
const WNoiseFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wnoise_free(ptr, 1));
const WNoiseEstimateFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wnoiseestimate_free(ptr, 1));
const WObjectFitFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wobjectfit_free(ptr, 1));
const WOuterDerivationFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wouterderivation_free(ptr, 1));
const WOutermorphismFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_woutermorphism_free(ptr, 1));
const WOutermorphismSvdFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_woutermorphismsvd_free(ptr, 1));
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
const WPolyphaseEstimateFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wpolyphaseestimate_free(ptr, 1));
const WPolyphaseTrackerFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wpolyphasetracker_free(ptr, 1));
const WPoseSymmetryFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wposesymmetry_free(ptr, 1));
const WPredictionFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wprediction_free(ptr, 1));
const WPrincipalAxesFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wprincipalaxes_free(ptr, 1));
const WProjectiveMapFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wprojectivemap_free(ptr, 1));
const WRotatingFrameFilterFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wrotatingframefilter_free(ptr, 1));
const WRotatingFrameOperatorFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wrotatingframeoperator_free(ptr, 1));
const WRoundFilterFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wroundfilter_free(ptr, 1));
const WScalarJetFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wscalarjet_free(ptr, 1));
const WSimilitudeFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wsimilitude_free(ptr, 1));
const WSimilitudeTangentFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wsimilitudetangent_free(ptr, 1));
const WSpaceFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wspace_free(ptr, 1));
const WSpaceOutermorphismFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wspaceoutermorphism_free(ptr, 1));
const WStabilityMarginFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wstabilitymargin_free(ptr, 1));
const WStateFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wstate_free(ptr, 1));
const WStateSpaceModelFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wstatespacemodel_free(ptr, 1));
const WStateTangentFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wstatetangent_free(ptr, 1));
const WStatesFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wstates_free(ptr, 1));
const WSteadyResponseFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wsteadyresponse_free(ptr, 1));
const WSteadyStateFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wsteadystate_free(ptr, 1));
const WSubspaceFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wsubspace_free(ptr, 1));
const WSubspaceMotionEstimateFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wsubspacemotionestimate_free(ptr, 1));
const WSubspaceMotionFilterFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wsubspacemotionfilter_free(ptr, 1));
const WSubspaceTangentFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wsubspacetangent_free(ptr, 1));
const WSymmetricKalmanFilterFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wsymmetrickalmanfilter_free(ptr, 1));
const WSymmetryGroupFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wsymmetrygroup_free(ptr, 1));
const WTransformationFitFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wtransformationfit_free(ptr, 1));
const WTransformationFitResultFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wtransformationfitresult_free(ptr, 1));
const WUncertainEllipseFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wuncertainellipse_free(ptr, 1));
const WUpdateGeometryFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wupdategeometry_free(ptr, 1));
const WUpdateResultFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wupdateresult_free(ptr, 1));
const WVectorEstimateFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wvectorestimate_free(ptr, 1));
const WVectorFrameFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wvectorframe_free(ptr, 1));
const WVectorTangentFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wvectortangent_free(ptr, 1));
const WVersorFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wversor_free(ptr, 1));
const WVvConvolutionFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wvvconvolution_free(ptr, 1));
const WWittConverterFinalization = (typeof FinalizationRegistry === 'undefined')
    ? { register: () => {}, unregister: () => {} }
    : new FinalizationRegistry(ptr => wasm.__wbg_wwittconverter_free(ptr, 1));

function addToExternrefTable0(obj) {
    const idx = wasm.__externref_table_alloc();
    wasm.__wbindgen_externrefs.set(idx, obj);
    return idx;
}

function _assertClass(instance, klass) {
    if (!(instance instanceof klass)) {
        throw new Error(`expected instance of ${klass.name}`);
    }
}

function debugString(val) {
    switch (typeof val) {
        // primitive types
        case 'number':
        case 'boolean':
        case 'undefined':
        return `${val}`;
        case 'string':
        return JSON.stringify(val);
        case 'bigint':
        return `${val}n`;
        case 'symbol':
        return val.description !== undefined
            ? `Symbol(${val.description})`
            : 'Symbol';
        case 'function':
        return typeof val.name === 'string' && val.name !== ''
            ? `Function(${val.name})`
            : 'Function';
        case 'object': {
            if (val === null) {
                return 'null';
            }
            // objects
            if (Array.isArray(val)) {
                return '[' + Array.from(val, debugString).join(', ') + ']';
            }
            // errors
            if (val instanceof Error) {
                return `${val.name}: ${val.message}\n${val.stack}`;
            }

            const toStringOutput = toString.call(val);
            // Test for built-in
            const className = /\[object ([^\]]+)\]/.exec(toStringOutput)?.[1];

            // Failed to match the standard '[object ClassName]'
            if (className === undefined) {
                return toStringOutput;
            }
            if (className === 'Object') {
                // we're a user defined class or Object
                // JSON.stringify avoids problems with cycles, and is generally much
                // easier than looping through ownProperties of `val`.
                try {
                    return 'Object(' + JSON.stringify(val) + ')';
                } catch (_) {
                    return 'Object';
                }
            }
            // TODO we could test for more things here, like `Set`s and `Map`s.
            return className;
        }
        // Per MDN: 'This list of values is exhaustive.'
        // https://developer.mozilla.org/en-US/docs/Web/JavaScript/Reference/Operators/typeof#description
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

function handleError(f, args) {
    try {
        return f.apply(this, args);
    } catch (e) {
        const idx = addToExternrefTable0(e);
        wasm.__wbindgen_exn_store(idx);
    }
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

function passArray8ToWasm0(arg, malloc) {
    const ptr = malloc(arg.length * 1, 1) >>> 0;
    getUint8ArrayMemory0().set(arg, ptr / 1);
    WASM_VECTOR_LEN = arg.length;
    return ptr;
}

function passArrayF64ToWasm0(arg, malloc) {
    const ptr = malloc(arg.length * 8, 8) >>> 0;
    getFloat64ArrayMemory0().set(arg, ptr / 8);
    WASM_VECTOR_LEN = arg.length;
    return ptr;
}

function passArrayJsValueToWasm0(array, malloc) {
    const ptr = malloc(array.length * 4, 4) >>> 0;
    for (let i = 0; i < array.length; i++) {
        const add = addToExternrefTable0(array[i]);
        getDataViewMemory0().setUint32(ptr + 4 * i, add, true);
    }
    WASM_VECTOR_LEN = array.length;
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
