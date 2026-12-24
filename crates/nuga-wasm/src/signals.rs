//! WASM bindings for `nuga::signals`: batched polar scale-rotations, VV convolution, planar Fourier transforms.
//!
//! Arrays cross as row-major `Float64Array`s with explicit sizes (a signal of `T` vectors of R^n is `T·n`
//! values; matrix sequences `T·n·n`; planes `P·2·n`). `antipodal` is `"skip"`, `"raise"` or `"fallback"`
//! (then `fallback` is the vector `p`); `method` is `"auto"`, `"direct"` or `"fft"`.
use js_sys::Array;
use nuga::signals::{self as sig, Antipodal, ConvMethod};
use wasm_bindgen::prelude::*;

use crate::{je, JsResult, WBivector, WSimilitude, WSpace};

fn policy(antipodal: &str, fallback: Option<Vec<f64>>) -> JsResult<Antipodal> {
    match antipodal {
        "skip" | "" => Ok(Antipodal::Skip),
        "raise" => Ok(Antipodal::Raise),
        "fallback" => Ok(Antipodal::Fallback(fallback.ok_or_else(|| JsError::new("ValueError: the fallback policy needs a fallback vector."))?)),
        _ => Err(JsError::new("ValueError: antipodal must be \"skip\", \"raise\" or a fallback vector.")),
    }
}
fn method(m: &str) -> JsResult<ConvMethod> {
    ConvMethod::parse(if m.is_empty() { "auto" } else { m }).map_err(je)
}
fn tol(t: Option<f64>) -> f64 {
    t.unwrap_or(sig::DEFAULT_ANTIPODAL_TOLERANCE)
}

/// Polar data of a batch of vectors (see `nuga::signals::PolarDecomposition`).
#[wasm_bindgen]
pub struct WPolarDecomposition {
    inner: sig::PolarDecomposition,
}

#[wasm_bindgen]
impl WPolarDecomposition {
    #[wasm_bindgen(getter)]
    pub fn count(&self) -> usize {
        self.inner.count()
    }
    #[wasm_bindgen(getter)]
    pub fn dimensions(&self) -> usize {
        self.inner.dimensions
    }
    #[wasm_bindgen(getter)]
    pub fn reference(&self) -> usize {
        self.inner.reference
    }
    pub fn magnitudes(&self) -> Vec<f64> {
        self.inner.magnitudes.clone()
    }
    pub fn cosines(&self) -> Vec<f64> {
        self.inner.cosines.clone()
    }
    pub fn sines(&self) -> Vec<f64> {
        self.inner.sines.clone()
    }
    pub fn angles(&self) -> Vec<f64> {
        self.inner.angles.clone()
    }
    #[wasm_bindgen(js_name = planeVectors)]
    pub fn plane_vectors(&self) -> Vec<f64> {
        self.inner.plane_vectors.clone()
    }
    /// Status codes (0 regular, 1 zero, 2 aligned with e, 3 antipodal).
    pub fn status(&self) -> Vec<i8> {
        self.inner.status.clone()
    }
    #[wasm_bindgen(js_name = rotationMatrices)]
    pub fn rotation_matrices(&self, antipodal: &str, fallback: Option<Vec<f64>>) -> JsResult<Vec<f64>> {
        sig::polar_rotation_matrices(&self.inner, &policy(antipodal, fallback)?).map_err(je)
    }
    #[wasm_bindgen(js_name = similarityMatrices)]
    pub fn similarity_matrices(&self, antipodal: &str, fallback: Option<Vec<f64>>) -> JsResult<Vec<f64>> {
        sig::polar_similarity_matrices(&self.inner, &policy(antipodal, fallback)?).map_err(je)
    }
    /// Reflection normals `[m, e]` per sample (`T·2·n`, NuGA column order: `e` is applied first).
    #[wasm_bindgen(js_name = reflectionNormals)]
    pub fn reflection_normals(&self, antipodal: &str, fallback: Option<Vec<f64>>) -> JsResult<Vec<f64>> {
        Ok(sig::polar_reflection_normals(&self.inner, &policy(antipodal, fallback)?).map_err(je)?.0)
    }
    /// 1 where the sample contributes, 0 where it does not (zero, or skipped antipodal).
    #[wasm_bindgen(js_name = activeMask)]
    pub fn active_mask(&self, antipodal: &str, fallback: Option<Vec<f64>>) -> JsResult<Vec<u8>> {
        Ok(sig::polar_reflection_normals(&self.inner, &policy(antipodal, fallback)?).map_err(je)?.2.into_iter().map(u8::from).collect())
    }
    /// `|x_k| R_{x_k}(v_k)` for every sample (`v`: `T·n` values, or one `n`-vector for all).
    #[wasm_bindgen(js_name = scaleRotate)]
    pub fn scale_rotate(&self, v: &[f64], antipodal: &str, fallback: Option<Vec<f64>>) -> JsResult<Vec<f64>> {
        sig::scale_rotate_batch(&self.inner, v, &policy(antipodal, fallback)?).map_err(je)
    }
    /// The polar similitudes as NuGA similitudes of the Euclidean `space` (`null` where undefined).
    pub fn similitudes(&self, space: &WSpace, antipodal: &str, fallback: Option<Vec<f64>>) -> JsResult<Array> {
        let sims = sig::polar_similitudes(&space.inner, &self.inner, &policy(antipodal, fallback)?).map_err(je)?;
        Ok(sims.into_iter().map(|s| s.map(|inner| JsValue::from(WSimilitude { inner })).unwrap_or(JsValue::NULL)).collect())
    }
}

#[wasm_bindgen(js_name = signalsPolarDecomposition)]
pub fn signals_polar_decomposition(x: &[f64], n: usize, reference: usize, antipodal_tolerance: Option<f64>, zero_tolerance: Option<f64>) -> JsResult<WPolarDecomposition> {
    Ok(WPolarDecomposition { inner: sig::polar_decomposition(x, n, reference, tol(antipodal_tolerance), zero_tolerance.unwrap_or(0.0)).map_err(je)? })
}

/// One-call batched scale-rotation: `|x_k| R_{x_k}(v_k)` (`v` is `T·n` values or one vector).
#[wasm_bindgen(js_name = signalsScaleRotateBatch)]
#[allow(clippy::too_many_arguments)]
pub fn signals_scale_rotate_batch(x: &[f64], v: &[f64], n: usize, reference: usize, antipodal: &str, fallback: Option<Vec<f64>>, antipodal_tolerance: Option<f64>, zero_tolerance: Option<f64>) -> JsResult<Vec<f64>> {
    let pd = sig::polar_decomposition(x, n, reference, tol(antipodal_tolerance), zero_tolerance.unwrap_or(0.0)).map_err(je)?;
    sig::scale_rotate_batch(&pd, v, &policy(antipodal, fallback)?).map_err(je)
}

/// One similitude per sample from `k` reflection normals each (`T·k·n`; the last normal is applied first).
#[wasm_bindgen(js_name = signalsMapByReflectionsBatch)]
pub fn signals_map_by_reflections_batch(normals: &[f64], k: usize, scaling: &[f64], v: &[f64], n: usize) -> JsResult<Vec<f64>> {
    sig::map_vectors_by_reflections_batch(normals, k, scaling, v, n).map_err(je)
}

/// `y_k = Δt Σ_j S_j h_{k-j}` for `T` matrices `S` (`T·n·n`) and `L` vectors `h` (`L·n`).
#[wasm_bindgen(js_name = signalsMatrixSequenceConvolve)]
pub fn signals_matrix_sequence_convolve(s: &[f64], h: &[f64], n: usize, dt: f64, method_name: &str) -> JsResult<Vec<f64>> {
    Ok(sig::matrix_sequence_convolve(s, h, n, dt, method(method_name)?).map_err(je)?.0)
}

/// Output of `signalsVvConvolve`.
#[wasm_bindgen]
pub struct WVvConvolution {
    inner: sig::VvConvolution,
}

#[wasm_bindgen]
impl WVvConvolution {
    pub fn y(&self) -> Vec<f64> {
        self.inner.y.clone()
    }
    #[wasm_bindgen(getter, js_name = zeroCount)]
    pub fn zero_count(&self) -> usize {
        self.inner.zero_count
    }
    #[wasm_bindgen(getter, js_name = antipodalCount)]
    pub fn antipodal_count(&self) -> usize {
        self.inner.antipodal_count
    }
    #[wasm_bindgen(getter)]
    pub fn method(&self) -> String {
        self.inner.method.name().to_string()
    }
}

/// Dalal's VV convolution (4.29f) of `x` (`T·n`) with the impulse response `h` (`L·n`, from `t = 0`).
#[wasm_bindgen(js_name = signalsVvConvolve)]
#[allow(clippy::too_many_arguments)]
pub fn signals_vv_convolve(x: &[f64], h: &[f64], n: usize, dt: f64, reference: usize, method_name: &str, antipodal: &str, fallback: Option<Vec<f64>>, antipodal_tolerance: Option<f64>, zero_tolerance: Option<f64>) -> JsResult<WVvConvolution> {
    let out = sig::vv_convolve(x, h, n, dt, reference, method(method_name)?, &policy(antipodal, fallback)?, tol(antipodal_tolerance), zero_tolerance.unwrap_or(0.0)).map_err(je)?;
    Ok(WVvConvolution { inner: out })
}

/// The VV convolution at selected output indices (`indices.length·n` values).
#[wasm_bindgen(js_name = signalsVvConvolveAt)]
#[allow(clippy::too_many_arguments)]
pub fn signals_vv_convolve_at(x: &[f64], h: &[f64], n: usize, dt: f64, indices: &[u32], reference: usize, antipodal: &str, fallback: Option<Vec<f64>>) -> JsResult<Vec<f64>> {
    let idx: Vec<usize> = indices.iter().map(|&i| i as usize).collect();
    sig::vv_convolve_at(x, h, n, dt, &idx, reference, &policy(antipodal, fallback)?, sig::DEFAULT_ANTIPODAL_TOLERANCE, 0.0).map_err(je)
}

#[wasm_bindgen(js_name = signalsCanonicalPlanes)]
pub fn signals_canonical_planes(n: usize) -> JsResult<Vec<f64>> {
    sig::canonical_planes(n).map_err(je)
}

/// Complex result: `re` and `im` each `rows·cols` (plane-major), plus `omegas` for the DFT grid.
#[wasm_bindgen]
pub struct WComplexArray {
    re: Vec<f64>,
    im: Vec<f64>,
    rows: usize,
    cols: usize,
    omegas: Vec<f64>,
}

impl WComplexArray {
    pub(crate) fn new(re: Vec<f64>, im: Vec<f64>, rows: usize, cols: usize) -> Self {
        WComplexArray { re, im, rows, cols, omegas: vec![] }
    }
}

#[wasm_bindgen]
impl WComplexArray {
    pub fn re(&self) -> Vec<f64> {
        self.re.clone()
    }
    pub fn im(&self) -> Vec<f64> {
        self.im.clone()
    }
    #[wasm_bindgen(getter)]
    pub fn rows(&self) -> usize {
        self.rows
    }
    #[wasm_bindgen(getter)]
    pub fn cols(&self) -> usize {
        self.cols
    }
    pub fn omegas(&self) -> Vec<f64> {
        self.omegas.clone()
    }
}

/// Invariant planes (`P·2·n`) and rates of a bivector.
#[wasm_bindgen]
pub struct WPlanes {
    planes: Vec<f64>,
    rates: Vec<f64>,
}

#[wasm_bindgen]
impl WPlanes {
    pub fn planes(&self) -> Vec<f64> {
        self.planes.clone()
    }
    pub fn rates(&self) -> Vec<f64> {
        self.rates.clone()
    }
}

#[wasm_bindgen(js_name = signalsInvariantPlanes)]
pub fn signals_invariant_planes(bivector: &WBivector) -> JsResult<WPlanes> {
    let (planes, rates) = sig::invariant_planes(&bivector.inner).map_err(je)?;
    Ok(WPlanes { planes, rates })
}

#[wasm_bindgen(js_name = signalsPlanarComponents)]
pub fn signals_planar_components(x: &[f64], n: usize, planes: Option<Vec<f64>>) -> JsResult<WComplexArray> {
    let (re, im) = sig::planar_components(x, n, planes.as_deref()).map_err(je)?;
    let cols = if n > 0 { x.len() / n } else { 0 };
    let rows = if cols > 0 { re.len() / cols } else { 0 };
    Ok(WComplexArray { re, im, rows, cols, omegas: vec![] })
}

#[wasm_bindgen(js_name = signalsPlanarSpectra)]
pub fn signals_planar_spectra(x: &[f64], n: usize, dt: f64, t0: f64, omegas: &[f64], planes: Option<Vec<f64>>) -> JsResult<WComplexArray> {
    let (re, im) = sig::planar_spectra(x, n, dt, t0, omegas, planes.as_deref()).map_err(je)?;
    let cols = omegas.len();
    let rows = if cols > 0 { re.len() / cols } else { 0 };
    Ok(WComplexArray { re, im, rows, cols, omegas: omegas.to_vec() })
}

#[wasm_bindgen(js_name = signalsPlanarSpectraDft)]
pub fn signals_planar_spectra_dft(x: &[f64], n: usize, dt: f64, t0: f64, planes: Option<Vec<f64>>) -> JsResult<WComplexArray> {
    let (omegas, re, im) = sig::planar_spectra_dft(x, n, dt, t0, planes.as_deref()).map_err(je)?;
    let cols = omegas.len();
    let rows = if cols > 0 { re.len() / cols } else { 0 };
    Ok(WComplexArray { re, im, rows, cols, omegas })
}

#[wasm_bindgen(js_name = signalsPlanarInverseDft)]
#[allow(clippy::too_many_arguments)]
pub fn signals_planar_inverse_dft(re: &[f64], im: &[f64], t: usize, dt: f64, t0: f64, planes: Option<Vec<f64>>, n: usize) -> JsResult<Vec<f64>> {
    sig::planar_inverse_dft(re, im, t, dt, t0, planes.as_deref(), n).map_err(je)
}

#[wasm_bindgen(js_name = signalsSandwichFourierTransform)]
pub fn signals_sandwich_fourier_transform(x: &[f64], n: usize, dt: f64, t0: f64, plane: &[f64], omegas: &[f64]) -> JsResult<Vec<f64>> {
    sig::sandwich_fourier_transform(x, n, dt, t0, plane, omegas).map_err(je)
}
