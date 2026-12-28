//! WebAssembly bindings for `nuga`. These are the raw handles; the `@nuga/core` TypeScript
//! package wraps them in idiomatic classes. All matrices cross the boundary as row-major
//! `Float64Array`s plus explicit row/column counts; batch methods (`mapVectors`,
//! `projectVectors`, `applyExponentialBatch`) take N points packed as an N×n row-major array
//! so that a whole D3/Three.js buffer is transformed in one call. The `signals*` functions
//! (module `signals`) batch whole vector-valued signals: polar scale-rotations, VV convolution
//! and planar Fourier transforms. The modules `algebra`, `linalg` and `symmetry` bind the crate modules of the same
//! names: full multivectors, quaternions and map factorizations, and symmetry-equivariant operators.
use js_sys::{Array, Float64Array};
use nuga::rng::Rng;
use nuga::{Bivector, Mat, NugaError, Similitude, Space, Subspace, Vector};
use wasm_bindgen::prelude::*;

mod algebra;
pub use algebra::*;
mod calculus;
pub use calculus::*;
mod estimation;
pub use estimation::*;
mod filtering;
pub use filtering::*;
mod forms;
pub use forms::*;
mod geometry;
pub use geometry::*;
mod integration;
pub use integration::*;
mod linalg;
pub use linalg::*;
mod outermorphisms;
pub use outermorphisms::*;
mod signals;
pub use signals::*;
mod symmetry;
pub use symmetry::*;

type JsResult<T> = Result<T, JsError>;

fn je(e: NugaError) -> JsError {
    JsError::new(&e.to_string())
}
fn mat(data: &[f64], rows: usize, cols: usize) -> JsResult<Mat> {
    if data.len() != rows * cols {
        return Err(JsError::new(&format!("ValueError: expected {} entries for a {rows}x{cols} matrix, got {}", rows * cols, data.len())));
    }
    Ok(Mat::from_row_slice(rows, cols, data))
}
fn sq(data: &[f64], n: usize) -> JsResult<Mat> {
    mat(data, n, n)
}
fn vecn(data: &[f64]) -> Vector {
    Vector::from_column_slice(data)
}
/// out_j = M · p_j for N packed points (tight loop; much faster than a general GEMM for n ≤ 16).
fn apply_small_matrix(m: &Mat, points: &[f64], count: usize) -> Vec<f64> {
    let n = m.nrows();
    let mr = nuga::mat::to_row_vec(m);
    let mut out = vec![0.0; n * count];
    for (p, o) in points.chunks_exact(n).zip(out.chunks_exact_mut(n)) {
        for i in 0..n {
            let row = &mr[i * n..(i + 1) * n];
            let mut acc = 0.0;
            for k in 0..n {
                acc += row[k] * p[k];
            }
            o[i] = acc;
        }
    }
    out
}

fn rows(m: &Mat) -> Vec<f64> {
    nuga::mat::to_row_vec(m)
}

/// Collect pending numerical-accuracy warnings (Python's `NumericalAccuracyWarning`).
#[wasm_bindgen(js_name = takeWarnings)]
pub fn take_warnings() -> Array {
    nuga::error::take_warnings().into_iter().map(JsValue::from).collect()
}

/// Replay a Python-generated fixture document (JSON text); returns a JSON summary.
#[wasm_bindgen(js_name = checkEquivalence)]
pub fn check_equivalence(doc_json: &str, rtol: f64) -> String {
    nuga::harness::check_document(doc_json, if rtol > 0.0 { rtol } else { nuga::harness::RTOL })
}

#[wasm_bindgen(js_name = version)]
pub fn version() -> String {
    env!("CARGO_PKG_VERSION").to_string()
}

// =====================================================================================
#[wasm_bindgen]
pub struct WSpace {
    inner: Space,
}

#[wasm_bindgen]
impl WSpace {
    pub fn grassmann(n: usize) -> JsResult<WSpace> {
        Ok(WSpace { inner: Space::grassmann(n).map_err(je)? })
    }
    pub fn euclidean(n: usize) -> JsResult<WSpace> {
        Ok(WSpace { inner: Space::euclidean(n).map_err(je)? })
    }
    pub fn canonical(eta: &[f64]) -> JsResult<WSpace> {
        Ok(WSpace { inner: Space::canonical(eta).map_err(je)? })
    }
    #[wasm_bindgen(js_name = canonicalFromSignature)]
    pub fn canonical_from_signature(p: usize, q: usize, r: usize) -> JsResult<WSpace> {
        Ok(WSpace { inner: Space::canonical_from_signature(p, q, r, None).map_err(je)? })
    }
    #[wasm_bindgen(js_name = canonicalMinkowski)]
    pub fn canonical_minkowski(n: usize) -> JsResult<WSpace> {
        Ok(WSpace { inner: Space::canonical_minkowski(n).map_err(je)? })
    }
    #[wasm_bindgen(js_name = sylvesterFromMetric)]
    pub fn sylvester_from_metric(metric: &[f64], n: usize) -> JsResult<WSpace> {
        Ok(WSpace { inner: Space::sylvester_from_metric(&sq(metric, n)?).map_err(je)? })
    }
    #[wasm_bindgen(js_name = sylvesterFromSignature)]
    pub fn sylvester_from_signature(p: usize, q: usize, r: usize) -> JsResult<WSpace> {
        Ok(WSpace { inner: Space::sylvester_from_signature(p, q, r).map_err(je)? })
    }
    pub fn witt(p: usize, q: usize) -> JsResult<WSpace> {
        Ok(WSpace { inner: Space::witt(p, q).map_err(je)? })
    }
    #[wasm_bindgen(js_name = wittFromSignature)]
    pub fn witt_from_signature(p: usize, q: usize, r: usize) -> JsResult<WSpace> {
        Ok(WSpace { inner: Space::witt_from_signature(p, q, r).map_err(je)? })
    }

    #[wasm_bindgen(getter)]
    pub fn dimensions(&self) -> usize {
        self.inner.dimensions()
    }
    #[wasm_bindgen(getter)]
    pub fn family(&self) -> String {
        format!("{:?}", self.inner.family()).to_lowercase()
    }
    /// `[p, q, r]` (positive, negative, null directions).
    pub fn signature(&self) -> Vec<usize> {
        let (p, q, r) = self.inner.signature();
        vec![p, q, r]
    }
    #[wasm_bindgen(js_name = metricMatrix)]
    pub fn metric_matrix(&self) -> Vec<f64> {
        rows(self.inner.metric_matrix())
    }
    #[wasm_bindgen(js_name = isDegenerate)]
    pub fn is_degenerate(&self) -> bool {
        self.inner.is_degenerate()
    }
    #[wasm_bindgen(js_name = isEuclidean)]
    pub fn is_euclidean(&self) -> bool {
        self.inner.is_euclidean()
    }
    #[wasm_bindgen(js_name = innerProduct)]
    pub fn inner_product(&self, u: &[f64], v: &[f64]) -> JsResult<f64> {
        self.inner.inner_product(&vecn(u), &vecn(v)).map_err(je)
    }
    #[wasm_bindgen(js_name = normSquared)]
    pub fn norm_squared(&self, v: &[f64]) -> JsResult<f64> {
        self.inner.norm_squared(&vecn(v)).map_err(je)
    }
    /// Row-major n×k basis.
    pub fn subspace(&self, basis: &[f64], k: usize, weight: f64, assume_orthonormal: bool) -> JsResult<WSubspace> {
        let n = self.inner.dimensions();
        Ok(WSubspace { inner: self.inner.subspace(&mat(basis, n, k)?, weight, assume_orthonormal).map_err(je)? })
    }
    pub fn vector(&self, v: &[f64], weight: f64) -> JsResult<WSubspace> {
        Ok(WSubspace { inner: self.inner.vector(&vecn(v), weight).map_err(je)? })
    }
    pub fn scalar(&self, w: f64) -> JsResult<WSubspace> {
        Ok(WSubspace { inner: self.inner.scalar(w).map_err(je)? })
    }
    pub fn pseudoscalar(&self, w: f64) -> JsResult<WSubspace> {
        Ok(WSubspace { inner: self.inner.pseudoscalar(w).map_err(je)? })
    }
    #[wasm_bindgen(js_name = basisSubspace)]
    pub fn basis_subspace(&self, indices: &[usize], weight: f64) -> JsResult<WSubspace> {
        Ok(WSubspace { inner: self.inner.basis_subspace(indices, weight).map_err(je)? })
    }
    #[wasm_bindgen(js_name = hyperplaneFromNormal)]
    pub fn hyperplane_from_normal(&self, normal: &[f64], weight: f64) -> JsResult<WSubspace> {
        Ok(WSubspace { inner: self.inner.hyperplane_from_normal(&vecn(normal), weight).map_err(je)? })
    }
    /// Blade from `[indices..., coefficient]` groups: `terms` is flat `[k, i_1..i_k, c, ...]`.
    #[wasm_bindgen(js_name = subspaceFromBladeTerms)]
    pub fn subspace_from_blade_terms(&self, terms: &[f64]) -> JsResult<WSubspace> {
        let mut out = vec![];
        let mut i = 0;
        while i < terms.len() {
            let k = terms[i] as usize;
            let idx: Vec<usize> = terms[i + 1..i + 1 + k].iter().map(|&x| x as usize).collect();
            out.push((idx, terms[i + 1 + k]));
            i += k + 2;
        }
        Ok(WSubspace { inner: self.inner.subspace_from_blade_terms(&out).map_err(je)? })
    }
    pub fn bivector(&self, c: &[f64]) -> JsResult<WBivector> {
        Ok(WBivector { inner: self.inner.bivector(&sq(c, self.inner.dimensions())?).map_err(je)? })
    }
    #[wasm_bindgen(js_name = bivectorFromIsometryGenerator)]
    pub fn bivector_from_isometry_generator(&self, l: &[f64]) -> JsResult<WBivector> {
        Ok(WBivector { inner: self.inner.bivector_from_isometry_generator_matrix(&sq(l, self.inner.dimensions())?).map_err(je)? })
    }
    #[wasm_bindgen(js_name = bivectorFromRotorMatrix)]
    pub fn bivector_from_rotor_matrix(&self, r: &[f64]) -> JsResult<WBivector> {
        Ok(WBivector { inner: self.inner.bivector_from_rotor_matrix(&sq(r, self.inner.dimensions())?).map_err(je)? })
    }
    #[wasm_bindgen(js_name = bivectorFromBlade)]
    pub fn bivector_from_blade(&self, blade: &WSubspace) -> JsResult<WBivector> {
        Ok(WBivector { inner: self.inner.bivector_from_subspace(&blade.inner).map_err(je)? })
    }
    /// Row-major n×k normals.
    pub fn similitude(&self, normals: &[f64], k: usize, scale: f64) -> JsResult<WSimilitude> {
        let n = self.inner.dimensions();
        Ok(WSimilitude { inner: self.inner.similitude(&mat(normals, n, k)?, scale).map_err(je)? })
    }
    #[wasm_bindgen(js_name = identitySimilitude)]
    pub fn identity_similitude(&self, scale: f64) -> JsResult<WSimilitude> {
        Ok(WSimilitude { inner: self.inner.identity_similitude(scale).map_err(je)? })
    }
    #[wasm_bindgen(js_name = similitudeFromIsometryMatrix)]
    pub fn similitude_from_isometry_matrix(&self, a: &[f64], scale: f64) -> JsResult<WSimilitude> {
        Ok(WSimilitude { inner: self.inner.similitude_from_isometry_matrix(&sq(a, self.inner.dimensions())?, scale).map_err(je)? })
    }
    #[wasm_bindgen(js_name = similitudeFromSimilarityMatrix)]
    pub fn similitude_from_similarity_matrix(&self, a: &[f64]) -> JsResult<WSimilitude> {
        Ok(WSimilitude { inner: self.inner.similitude_from_similarity_matrix(&sq(a, self.inner.dimensions())?).map_err(je)? })
    }
    pub fn rotation(&self, plane: &WSubspace, angle: f64) -> JsResult<WSimilitude> {
        Ok(WSimilitude { inner: self.inner.rotation(&plane.inner, angle).map_err(je)? })
    }
    pub fn reflection(&self, mirror: &WSubspace) -> JsResult<WSimilitude> {
        Ok(WSimilitude { inner: self.inner.reflection(&mirror.inner).map_err(je)? })
    }
    #[wasm_bindgen(js_name = similitudeFromBlade)]
    pub fn similitude_from_blade(&self, blade: &WSubspace, scale: f64) -> JsResult<WSimilitude> {
        Ok(WSimilitude { inner: self.inner.similitude_from_blade(&blade.inner, scale).map_err(je)? })
    }
    /// Generalized eigenspaces of a linear map: returns `[re, im, subspace, re, im, subspace, ...]`.
    #[wasm_bindgen(js_name = generalizedEigenspaces)]
    pub fn generalized_eigenspaces(&self, a: &[f64]) -> JsResult<Array> {
        let out = Array::new();
        for e in self.inner.get_generalized_eigenspaces(&sq(a, self.inner.dimensions())?).map_err(je)? {
            out.push(&JsValue::from(e.re));
            out.push(&JsValue::from(e.im));
            out.push(&JsValue::from(WSubspace { inner: e.subspace }));
        }
        Ok(out)
    }
    /// The reciprocal frame of the k columns of an n×k matrix.
    #[wasm_bindgen(js_name = reciprocalFrame)]
    pub fn reciprocal_frame(&self, frame: &[f64], k: usize) -> JsResult<Vec<f64>> {
        Ok(rows(&self.inner.get_reciprocal_frame(&mat(frame, self.inner.dimensions(), k)?).map_err(je)?))
    }
    /// `[1 or 0, squared scale]`: whether a matrix is a similarity of the metric.
    #[wasm_bindgen(js_name = similarityRatio)]
    pub fn similarity_ratio(&self, a: &[f64]) -> JsResult<Vec<f64>> {
        let (yes, ratio) = self.inner.is_similarity(&sq(a, self.inner.dimensions())?).map_err(je)?;
        Ok(vec![yes as u8 as f64, ratio])
    }
    #[wasm_bindgen(js_name = isIsometry)]
    pub fn is_isometry(&self, a: &[f64]) -> JsResult<bool> {
        Ok(self.inner.is_isometry(&sq(a, self.inner.dimensions())?))
    }
    #[wasm_bindgen(js_name = optimalFrameRotation)]
    pub fn optimal_frame_rotation(&self, a: &[f64], b: &[f64], k: usize) -> JsResult<Vec<f64>> {
        let n = self.inner.dimensions();
        Ok(rows(&self.inner.get_optimal_frame_rotation_matrix(&mat(a, n, k)?, &mat(b, n, k)?, None).map_err(je)?))
    }
    #[wasm_bindgen(js_name = randomBivector)]
    pub fn random_bivector(&self, seed: u64, lo: f64, hi: f64) -> JsResult<WBivector> {
        let mut rng = Rng::new(seed);
        Ok(WBivector { inner: self.inner.random_bivector(&mut rng, lo, hi).map_err(je)? })
    }
    #[wasm_bindgen(js_name = randomSubspace)]
    pub fn random_subspace(&self, grade: usize, seed: u64) -> JsResult<WSubspace> {
        let mut rng = Rng::new(seed);
        Ok(WSubspace { inner: self.inner.random_subspace(grade, &mut rng, 0.5, 2.0).map_err(je)? })
    }
    #[wasm_bindgen(js_name = randomSimilitude)]
    pub fn random_similitude(&self, reflections: usize, seed: u64) -> JsResult<WSimilitude> {
        let mut rng = Rng::new(seed);
        Ok(WSimilitude { inner: self.inner.random_similitude(&mut rng, reflections, 1.0).map_err(je)? })
    }
}

// =====================================================================================
#[wasm_bindgen]
pub struct WSubspace {
    inner: Subspace,
}

macro_rules! sub_unary {
    ($($js:literal => $name:ident($($arg:ident : $t:ty),*) => $call:expr;)*) => {
        #[wasm_bindgen]
        impl WSubspace {
            $(
                #[wasm_bindgen(js_name = $js)]
                pub fn $name(&self, $($arg: $t),*) -> JsResult<WSubspace> {
                    let s = &self.inner;
                    Ok(WSubspace { inner: ($call)(s).map_err(je)? })
                }
            )*
        }
    };
}

sub_unary! {
    "dual" => dual(scale: f64) => |s: &Subspace| s.ga_dual(scale);
    "undual" => undual(scale: f64) => |s: &Subspace| s.ga_undual(scale);
    "complement" => complement(scale: f64) => |s: &Subspace| s.complement(scale);
    "hodgeDual" => hodge_dual(scale: f64) => |s: &Subspace| s.hodge_dual(scale);
    "reverse" => reverse() => |s: &Subspace| s.ga_reverse(1.0);
    "gradeInvolution" => grade_involution() => |s: &Subspace| s.ga_grade_involution(1.0);
    "cliffordConjugate" => clifford_conjugate() => |s: &Subspace| s.ga_clifford_conjugate(1.0);
    "inverse" => inverse() => |s: &Subspace| s.ga_inverse(1.0);
    "negative" => negative() => |s: &Subspace| s.negative();
    "times" => times(x: f64) => |s: &Subspace| s.times(x);
    "withWeight" => with_weight(w: f64) => |s: &Subspace| s.with_weight(w);
    "normalized" => normalized() => |s: &Subspace| s.divide_by_magnitude();
    "factorOutVector" => factor_out_vector(v: &[f64]) => |s: &Subspace| s.factor_out_vector(&vecn(v));
    "vectorLeftContraction" => vector_left_contraction(v: &[f64]) => |s: &Subspace| s.vector_left_contraction(&vecn(v));
    "mapUsing" => map_using(m: &[f64]) => |s: &Subspace| s.map_using(&Mat::from_row_slice(s.space_dimensions(), s.space_dimensions(), m));
}

macro_rules! sub_binary {
    ($($js:literal => $name:ident => $method:ident;)*) => {
        #[wasm_bindgen]
        impl WSubspace {
            $(
                #[wasm_bindgen(js_name = $js)]
                pub fn $name(&self, other: &WSubspace) -> JsResult<WSubspace> {
                    Ok(WSubspace { inner: self.inner.$method(&other.inner).map_err(je)? })
                }
            )*
        }
    };
}

sub_binary! {
    "op" => op => ga_op;
    "lcp" => lcp => left_contraction;
    "rcp" => rcp => right_contraction;
    "fdp" => fdp => symmetric_inner_product;
    "join" => join => join;
    "meet" => meet => meet;
    "add" => add => add_subspace;
    "subtract" => subtract => subtract_subspace;
    "projectSubspace" => project_subspace => project_subspace;
    "rejectSubspace" => reject_subspace => reject_subspace;
    "reflectSubspace" => reflect_subspace => reflect_subspace;
    "factorOut" => factor_out => factor_out;
}

#[wasm_bindgen]
impl WSubspace {
    pub fn copy(&self) -> WSubspace {
        WSubspace { inner: self.inner.clone() }
    }
    #[wasm_bindgen(getter)]
    pub fn grade(&self) -> usize {
        self.inner.grade()
    }
    #[wasm_bindgen(getter)]
    pub fn weight(&self) -> f64 {
        self.inner.weight()
    }
    #[wasm_bindgen(getter, js_name = spaceDimensions)]
    pub fn space_dimensions(&self) -> usize {
        self.inner.space_dimensions()
    }
    /// Row-major n×k orthonormal basis.
    #[wasm_bindgen(js_name = basisMatrix)]
    pub fn basis_matrix(&self) -> Vec<f64> {
        rows(self.inner.basis_matrix())
    }
    /// Flat `[k, i_1..i_k, coefficient, ...]` blade coordinates.
    #[wasm_bindgen(js_name = bladeTerms)]
    pub fn blade_terms(&self) -> Vec<f64> {
        let mut out = vec![];
        for (idx, c) in self.inner.get_ga_basis_scalar_dictionary(1.0) {
            out.push(idx.len() as f64);
            out.extend(idx.iter().map(|&i| i as f64));
            out.push(c);
        }
        out
    }
    #[wasm_bindgen(js_name = toGaText)]
    pub fn to_ga_text(&self) -> String {
        self.inner.to_ga_text(None)
    }
    #[wasm_bindgen(js_name = toGaLatex)]
    pub fn to_ga_latex(&self) -> String {
        self.inner.to_ga_latex(None)
    }
    pub fn magnitude(&self) -> f64 {
        self.inner.magnitude()
    }
    #[wasm_bindgen(js_name = magnitudeSquared)]
    pub fn magnitude_squared(&self) -> f64 {
        self.inner.magnitude_squared()
    }
    pub fn squared(&self) -> f64 {
        self.inner.squared()
    }
    #[wasm_bindgen(js_name = isNull)]
    pub fn is_null(&self) -> bool {
        self.inner.is_null()
    }
    #[wasm_bindgen(js_name = innerProduct)]
    pub fn inner_product(&self, other: &WSubspace) -> JsResult<f64> {
        self.inner.inner_product(&other.inner).map_err(je)
    }
    #[wasm_bindgen(js_name = isSameSubspace)]
    pub fn is_same_subspace(&self, other: &WSubspace) -> bool {
        self.inner.is_same_subspace(&other.inner)
    }
    #[wasm_bindgen(js_name = containsVector)]
    pub fn contains_vector(&self, v: &[f64]) -> JsResult<bool> {
        self.inner.contains_vector(&vecn(v)).map_err(je)
    }
    #[wasm_bindgen(js_name = projectVector)]
    pub fn project_vector(&self, v: &[f64]) -> JsResult<Vec<f64>> {
        Ok(self.inner.project_vector(&vecn(v)).map_err(je)?.as_slice().to_vec())
    }
    #[wasm_bindgen(js_name = rejectVector)]
    pub fn reject_vector(&self, v: &[f64]) -> JsResult<Vec<f64>> {
        Ok(self.inner.reject_vector(&vecn(v)).map_err(je)?.as_slice().to_vec())
    }
    #[wasm_bindgen(js_name = reflectVector)]
    pub fn reflect_vector(&self, v: &[f64]) -> JsResult<Vec<f64>> {
        Ok(self.inner.reflect_vector(&vecn(v)).map_err(je)?.as_slice().to_vec())
    }
    /// Project N points (row-major N×n) onto the blade in one call.
    #[wasm_bindgen(js_name = projectVectors)]
    pub fn project_vectors(&self, points: &[f64]) -> JsResult<Float64Array> {
        let n = self.inner.space_dimensions();
        let count = if n == 0 { 0 } else { points.len() / n };
        let cols = Mat::from_column_slice(n, count, points);
        let p = self.inner.project_column_vectors(&cols).map_err(je)?;
        Ok(Float64Array::from(p.as_slice()))
    }
    #[wasm_bindgen(js_name = projectionMatrix)]
    pub fn projection_matrix(&self) -> Vec<f64> {
        rows(&self.inner.get_projection_matrix())
    }
    #[wasm_bindgen(js_name = reflectionMatrix)]
    pub fn reflection_matrix(&self) -> Vec<f64> {
        rows(&self.inner.get_reflection_matrix())
    }
    #[wasm_bindgen(js_name = principalAngles)]
    pub fn principal_angles(&self, other: &WSubspace) -> JsResult<Vec<f64>> {
        self.inner.get_principal_angles(&other.inner).map_err(je)
    }
    #[wasm_bindgen(js_name = gapDistance)]
    pub fn gap_distance(&self, other: &WSubspace) -> JsResult<f64> {
        self.inner.get_gap_distance(&other.inner).map_err(je)
    }
    #[wasm_bindgen(js_name = geodesicDistance)]
    pub fn geodesic_distance(&self, other: &WSubspace) -> JsResult<f64> {
        self.inner.get_geodesic_distance(&other.inner).map_err(je)
    }
    pub fn slerp(&self, target: &WSubspace, t: f64) -> JsResult<WSubspace> {
        Ok(WSubspace { inner: self.inner.slerp(&target.inner, t).map_err(je)? })
    }
    /// `[a_part..., b_part...]` decomposition of v along this ⊕ other.
    pub fn decompose(&self, v: &[f64], other: &WSubspace) -> JsResult<Vec<f64>> {
        let (a, b) = self.inner.decompose(&vecn(v), &other.inner).map_err(je)?;
        Ok(a.iter().chain(b.iter()).copied().collect())
    }
    #[wasm_bindgen(js_name = bivectorMatrix)]
    pub fn bivector_matrix(&self) -> JsResult<Vec<f64>> {
        Ok(rows(&self.inner.get_bivector_matrix().map_err(je)?))
    }
}

// =====================================================================================
#[wasm_bindgen]
pub struct WBivector {
    inner: Bivector,
}

#[wasm_bindgen]
impl WBivector {
    pub fn copy(&self) -> WBivector {
        WBivector { inner: self.inner.clone() }
    }
    #[wasm_bindgen(getter)]
    pub fn dimensions(&self) -> usize {
        self.inner.dimensions()
    }
    #[wasm_bindgen(js_name = coefficientsMatrix)]
    pub fn coefficients_matrix(&self) -> Vec<f64> {
        rows(self.inner.coefficients_matrix())
    }
    #[wasm_bindgen(js_name = generatorMatrix)]
    pub fn generator_matrix(&self) -> Vec<f64> {
        rows(self.inner.generator_matrix())
    }
    #[wasm_bindgen(js_name = normSquared)]
    pub fn norm_squared(&self) -> f64 {
        self.inner.norm_squared()
    }
    pub fn magnitude(&self) -> f64 {
        self.inner.magnitude()
    }
    #[wasm_bindgen(js_name = innerProduct)]
    pub fn inner_product(&self, o: &WBivector) -> JsResult<f64> {
        self.inner.inner_product(&o.inner).map_err(je)
    }
    pub fn add(&self, o: &WBivector) -> JsResult<WBivector> {
        Ok(WBivector { inner: self.inner.add(&o.inner).map_err(je)? })
    }
    pub fn subtract(&self, o: &WBivector) -> JsResult<WBivector> {
        Ok(WBivector { inner: self.inner.subtract(&o.inner).map_err(je)? })
    }
    pub fn times(&self, s: f64) -> JsResult<WBivector> {
        Ok(WBivector { inner: self.inner.times(s).map_err(je)? })
    }
    pub fn normalized(&self) -> JsResult<WBivector> {
        Ok(WBivector { inner: self.inner.normalize().map_err(je)? })
    }
    pub fn commutator(&self, o: &WBivector) -> JsResult<WBivector> {
        Ok(WBivector { inner: self.inner.commutator(&o.inner).map_err(je)? })
    }
    #[wasm_bindgen(js_name = bchCombinator)]
    pub fn bch(&self, o: &WBivector) -> JsResult<WBivector> {
        Ok(WBivector { inner: self.inner.bch_combinator(&o.inner).map_err(je)? })
    }
    pub fn slerp(&self, o: &WBivector, t: f64) -> JsResult<WBivector> {
        Ok(WBivector { inner: self.inner.slerp(&o.inner, t).map_err(je)? })
    }
    pub fn exp(&self) -> JsResult<WSimilitude> {
        Ok(WSimilitude { inner: self.inner.exp().map_err(je)? })
    }
    #[wasm_bindgen(js_name = expMatrix)]
    pub fn exp_matrix(&self) -> JsResult<Vec<f64>> {
        Ok(rows(&self.inner.exp_as_matrix().map_err(je)?))
    }
    #[wasm_bindgen(js_name = cayleyRotor)]
    pub fn cayley_rotor(&self) -> JsResult<Vec<f64>> {
        Ok(rows(&self.inner.get_cayley_transform_rotor().map_err(je)?))
    }
    #[wasm_bindgen(js_name = applyExponential)]
    pub fn apply_exponential(&self, t: f64, v: &[f64]) -> JsResult<Vec<f64>> {
        Ok(self.inner.apply_exponential(t, &vecn(v)).map_err(je)?.as_slice().to_vec())
    }
    /// exp(t·B) applied to N points (row-major N×n): computes the rotor once.
    #[wasm_bindgen(js_name = applyExponentialBatch)]
    pub fn apply_exponential_batch(&self, t: f64, points: &[f64]) -> JsResult<Float64Array> {
        let n = self.inner.dimensions();
        let r = self.inner.times(t).map_err(je)?.exp_as_matrix().map_err(je)?;
        let count = if n == 0 { 0 } else { points.len() / n };
        Ok(Float64Array::from(apply_small_matrix(&r, points, count).as_slice()))
    }
    #[wasm_bindgen(js_name = projectVector)]
    pub fn project_vector(&self, v: &[f64]) -> JsResult<Vec<f64>> {
        Ok(self.inner.project_vector(&vecn(v)).map_err(je)?.as_slice().to_vec())
    }
    #[wasm_bindgen(js_name = isSimpleBlade)]
    pub fn is_simple_blade(&self) -> bool {
        self.inner.is_simple_blade()
    }
    #[wasm_bindgen(js_name = pfaffian)]
    pub fn pfaffian(&self) -> f64 {
        self.inner.pfaffian_value()
    }
    #[wasm_bindgen(js_name = decomposeToBlades)]
    pub fn decompose_to_blades(&self) -> JsResult<Array> {
        Ok(self.inner.decompose_to_blades().map_err(je)?.into_iter().map(|s| JsValue::from(WSubspace { inner: s })).collect())
    }
    #[wasm_bindgen(js_name = mapUsing)]
    pub fn map_using(&self, m: &[f64]) -> JsResult<WBivector> {
        Ok(WBivector { inner: self.inner.map_using(&sq(m, self.inner.dimensions())?).map_err(je)? })
    }
}

// =====================================================================================
#[wasm_bindgen]
pub struct WSimilitude {
    inner: Similitude,
}

#[wasm_bindgen]
impl WSimilitude {
    #[wasm_bindgen(getter)]
    pub fn count(&self) -> usize {
        self.inner.count()
    }
    #[wasm_bindgen(getter, js_name = scalingFactor)]
    pub fn scaling_factor(&self) -> f64 {
        self.inner.scaling_factor()
    }
    #[wasm_bindgen(getter, js_name = spaceDimensions)]
    pub fn space_dimensions(&self) -> usize {
        self.inner.space_dimensions()
    }
    /// Row-major n×k reflection normals.
    pub fn normals(&self) -> Vec<f64> {
        rows(self.inner.reflection_vectors_matrix())
    }
    #[wasm_bindgen(js_name = isometryMatrix)]
    pub fn isometry_matrix(&self) -> Vec<f64> {
        rows(&self.inner.get_isometry_matrix())
    }
    #[wasm_bindgen(js_name = similarityMatrix)]
    pub fn similarity_matrix(&self) -> JsResult<Vec<f64>> {
        Ok(rows(&self.inner.get_similarity_matrix().map_err(je)?))
    }
    #[wasm_bindgen(js_name = mapVector)]
    pub fn map_vector(&self, v: &[f64]) -> JsResult<Vec<f64>> {
        Ok(self.inner.map_vector(&vecn(v)).map_err(je)?.as_slice().to_vec())
    }
    /// Map N points (row-major N×n, e.g. a Three.js position buffer) by successive reflections.
    #[wasm_bindgen(js_name = mapVectors)]
    pub fn map_vectors(&self, points: &[f64]) -> JsResult<Float64Array> {
        let n = self.inner.space_dimensions();
        let count = if n == 0 { 0 } else { points.len() / n };
        let cols = Mat::from_column_slice(n, count, points);
        Ok(Float64Array::from(self.inner.map_column_vectors(&cols).map_err(je)?.as_slice()))
    }
    /// Same as `mapVectors` but through the n×n similarity matrix (faster for large batches).
    #[wasm_bindgen(js_name = mapVectorsViaMatrix)]
    pub fn map_vectors_via_matrix(&self, points: &[f64]) -> JsResult<Float64Array> {
        let n = self.inner.space_dimensions();
        let count = if n == 0 { 0 } else { points.len() / n };
        let cols = Mat::from_column_slice(n, count, points);
        let _ = cols;
        let m = self.inner.get_similarity_matrix().map_err(je)?;
        Ok(Float64Array::from(apply_small_matrix(&m, points, count).as_slice()))
    }
    #[wasm_bindgen(js_name = mapSubspace)]
    pub fn map_subspace(&self, s: &WSubspace) -> JsResult<WSubspace> {
        Ok(WSubspace { inner: self.inner.map_subspace(&s.inner).map_err(je)? })
    }
    #[wasm_bindgen(js_name = mapBivector)]
    pub fn map_bivector(&self, b: &WBivector) -> JsResult<WBivector> {
        Ok(WBivector { inner: self.inner.map_bivector(&b.inner).map_err(je)? })
    }
    pub fn compose(&self, o: &WSimilitude) -> JsResult<WSimilitude> {
        Ok(WSimilitude { inner: self.inner.compose(&o.inner).map_err(je)? })
    }
    pub fn inverse(&self) -> JsResult<WSimilitude> {
        Ok(WSimilitude { inner: self.inner.get_inverse().map_err(je)? })
    }
    #[wasm_bindgen(js_name = withScalingFactor)]
    pub fn with_scaling_factor(&self, s: f64) -> JsResult<WSimilitude> {
        Ok(WSimilitude { inner: self.inner.with_scaling_factor(s).map_err(je)? })
    }
    #[wasm_bindgen(js_name = logarithmBivector)]
    pub fn logarithm_bivector(&self) -> JsResult<WBivector> {
        Ok(WBivector { inner: self.inner.get_logarithm_bivector().map_err(je)? })
    }
    #[wasm_bindgen(js_name = logarithmMatrix)]
    pub fn logarithm_matrix(&self) -> JsResult<Vec<f64>> {
        Ok(rows(&self.inner.get_logarithm_matrix().map_err(je)?))
    }
    #[wasm_bindgen(js_name = isRotation)]
    pub fn is_rotation(&self) -> bool {
        self.inner.is_rotation()
    }
    #[wasm_bindgen(js_name = isInIdentityComponent)]
    pub fn is_in_identity_component(&self) -> bool {
        self.inner.is_in_identity_component()
    }
    #[wasm_bindgen(js_name = hasBivectorLogarithm)]
    pub fn has_bivector_logarithm(&self) -> bool {
        self.inner.has_bivector_logarithm()
    }
    #[wasm_bindgen(js_name = primaryRotationAngle)]
    pub fn primary_rotation_angle(&self) -> f64 {
        self.inner.get_primary_rotation_angle()
    }
}
