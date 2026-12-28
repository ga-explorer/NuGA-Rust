//! WASM bindings for full multivectors, versors, outermorphisms, vector frames and conformal space
//! (Rust module `nuga::algebra`, NuGApy `nuga.algebra`).
//!
//! Sparse multivectors cross the boundary as flat term groups `[k, i_1..i_k, c, ...]`, the same format as
//! `WSubspace.bladeTerms`, so an open-dimensional algebra needs no dense 2^n array.
use js_sys::Array;
use nuga::algebra::basis::{blade_of, Product};
use nuga::algebra::convert;
use nuga::algebra::maps::{MultivectorMap, Outermorphism, Projector, Reflector, Versor, VersorKind};
use nuga::algebra::{bivectors, frames::VectorFrame, ConformalSpace, GeometricAlgebra, Multivector};
use nuga::rng::Rng;
use nuga::spaces::basis_specs::BasisSpecs;
use nuga::Vector;
use wasm_bindgen::prelude::*;

use crate::{je, mat, rows, vecn, JsResult, WBivector, WSimilitude, WSpace, WSubspace};

fn mv(m: nuga::Result<Multivector>) -> JsResult<WMultivector> {
    Ok(WMultivector { inner: m.map_err(je)? })
}
fn versor(v: nuga::Result<Versor>) -> JsResult<WVersor> {
    Ok(WVersor { inner: v.map_err(je)? })
}
fn mv_list(items: Vec<Multivector>) -> Array {
    items.into_iter().map(|inner| JsValue::from(WMultivector { inner })).collect()
}
fn flat_terms(terms: Vec<(Vec<usize>, f64)>) -> Vec<f64> {
    let mut out = vec![];
    for (indices, c) in terms {
        out.push(indices.len() as f64);
        out.extend(indices.into_iter().map(|i| i as f64));
        out.push(c);
    }
    out
}
fn product_named(name: &str) -> JsResult<Product> {
    Product::from_name(name).map_err(je)
}
/// Rows of a packed N×n array.
fn packed_rows(points: &[f64], n: usize) -> JsResult<Vec<Vector>> {
    if n == 0 || points.len() % n != 0 {
        return Err(JsError::new(&format!("ValueError: expected packed vectors of length {n}, got {} numbers", points.len())));
    }
    Ok(points.chunks_exact(n).map(vecn).collect())
}

// =====================================================================================
/// A geometric algebra: a fixed quadratic form, or an open-dimensional diagonal metric.
#[wasm_bindgen]
pub struct WAlgebra {
    pub(crate) inner: GeometricAlgebra,
}

#[wasm_bindgen]
impl WAlgebra {
    /// Open-dimensional algebra whose first `q` basis vectors square to −1, the next `r` to 0 and all others to +1.
    pub fn open(q: usize, r: usize) -> JsResult<WAlgebra> {
        Ok(WAlgebra { inner: GeometricAlgebra::new(q, r).map_err(je)? })
    }
    #[wasm_bindgen(js_name = fromSignature)]
    pub fn from_signature(p: usize, q: usize, r: usize) -> JsResult<WAlgebra> {
        Ok(WAlgebra { inner: GeometricAlgebra::from_signature(p, q, r).map_err(je)? })
    }
    #[wasm_bindgen(js_name = fromMetric)]
    pub fn from_metric(metric: &[f64], n: usize) -> JsResult<WAlgebra> {
        Ok(WAlgebra { inner: GeometricAlgebra::from_metric(&mat(metric, n, n)?).map_err(je)? })
    }
    #[wasm_bindgen(js_name = fromSpace)]
    pub fn from_space(space: &WSpace) -> WAlgebra {
        WAlgebra { inner: GeometricAlgebra::from_space(&space.inner) }
    }
    pub fn dimension(&self) -> Option<usize> {
        self.inner.dimension()
    }
    #[wasm_bindgen(js_name = isOrthogonal)]
    pub fn is_orthogonal(&self) -> bool {
        self.inner.is_orthogonal()
    }
    #[wasm_bindgen(js_name = metricMatrix)]
    pub fn metric_matrix(&self, n: Option<usize>) -> JsResult<Vec<f64>> {
        Ok(rows(&self.inner.metric_matrix(n).map_err(je)?))
    }
    /// Dense coefficients, blade e_I at index bitmask(I).
    pub fn multivector(&self, coefficients: &[f64]) -> JsResult<WMultivector> {
        mv(self.inner.multivector(coefficients))
    }
    /// Sum of `[k, i_1..i_k, c, ...]` groups; indices in any order, repeated blades are added.
    #[wasm_bindgen(js_name = fromTerms)]
    pub fn from_terms(&self, terms: &[f64]) -> JsResult<WMultivector> {
        let bad = || JsError::new("ValueError: terms must be groups [k, i_1..i_k, coefficient]");
        let mut out = vec![];
        let mut i = 0;
        while i < terms.len() {
            let k = terms[i] as usize;
            let group = terms.get(i + 1..i + k + 2).ok_or_else(bad)?;
            let indices: Vec<usize> = group[..k].iter().map(|&x| x as usize).collect();
            let (sign, blade) = blade_of(&indices).map_err(je)?;
            out.push((blade, sign as f64 * group[k]));
            i += k + 2;
        }
        mv(self.inner.multivector_from_terms(out))
    }
    pub fn scalar(&self, value: f64) -> WMultivector {
        WMultivector { inner: self.inner.scalar(value) }
    }
    pub fn vector(&self, coordinates: &[f64]) -> JsResult<WMultivector> {
        mv(self.inner.vector(coordinates))
    }
    #[wasm_bindgen(js_name = bladeTerm)]
    pub fn blade_term(&self, indices: &[usize], value: f64) -> JsResult<WMultivector> {
        mv(self.inner.blade_term(indices, value))
    }
    /// Σ_{i<j} B_ij e_i ∧ e_j of a skew n×n matrix.
    pub fn bivector(&self, matrix: &[f64], n: usize) -> JsResult<WMultivector> {
        mv(self.inner.bivector(&mat(matrix, n, n)?))
    }
    pub fn pseudoscalar(&self, n: Option<usize>) -> JsResult<WMultivector> {
        mv(self.inner.pseudoscalar(n))
    }
    /// v_1 ∧ … ∧ v_k of `k` packed vectors (k×n).
    #[wasm_bindgen(js_name = outerProductOfVectors)]
    pub fn outer_product_of_vectors(&self, vectors: &[f64], n: usize) -> JsResult<WMultivector> {
        let items = self.lift(vectors, n)?;
        mv(self.inner.outer_product(&items))
    }
    /// v_1 v_2 … v_k of `k` packed vectors (k×n).
    #[wasm_bindgen(js_name = geometricProductOfVectors)]
    pub fn geometric_product_of_vectors(&self, vectors: &[f64], n: usize) -> JsResult<WMultivector> {
        let items = self.lift(vectors, n)?;
        mv(self.inner.geometric_product(&items))
    }
    #[wasm_bindgen(js_name = randomMultivector)]
    pub fn random_multivector(&self, seed: u64, n: Option<usize>) -> JsResult<WMultivector> {
        mv(self.inner.random_multivector(&mut Rng::new(seed), n))
    }
    #[wasm_bindgen(js_name = randomBlade)]
    pub fn random_blade(&self, seed: u64, grade: usize, n: Option<usize>) -> JsResult<WMultivector> {
        mv(self.inner.random_blade(&mut Rng::new(seed), grade, n))
    }
}

impl WAlgebra {
    fn lift(&self, vectors: &[f64], n: usize) -> JsResult<Vec<Multivector>> {
        packed_rows(vectors, n)?.iter().map(|v| self.inner.vector(v.as_slice()).map_err(je)).collect()
    }
}

// =====================================================================================
/// Sparse multivector of a geometric algebra (at most 128 basis vectors).
#[wasm_bindgen]
pub struct WMultivector {
    pub(crate) inner: Multivector,
}

macro_rules! binary {
    ($($(#[$doc:meta])* $js:literal $name:ident => $method:ident),* $(,)?) => {
        #[wasm_bindgen]
        impl WMultivector {
            $($(#[$doc])* #[wasm_bindgen(js_name = $js)]
            pub fn $name(&self, o: &WMultivector) -> JsResult<WMultivector> {
                mv(self.inner.$method(&o.inner))
            })*
        }
    };
}
binary! {
    "gp" gp => gp,
    "op" op => op,
    "lc" lc => lcp,
    "rc" rc => rcp,
    "fdp" fdp => fdp,
    "hip" hip => hip,
    "commutator" commutator => cp,
    "antiCommutator" anti_commutator => acp,
    "add" add => add,
    "subtract" subtract => sub,
}

macro_rules! unary {
    ($($js:literal $name:ident),* $(,)?) => {
        #[wasm_bindgen]
        impl WMultivector {
            $(#[wasm_bindgen(js_name = $js)]
            pub fn $name(&self) -> JsResult<WMultivector> {
                mv(self.inner.$name())
            })*
        }
    };
}
unary! {
    "inverse" inverse, "versorInverse" versor_inverse, "normalized" normalized, "enormalized" enormalized,
    "exp" exp, "sin" sin, "cos" cos, "sinh" sinh, "cosh" cosh,
}

#[wasm_bindgen]
impl WMultivector {
    pub fn copy(&self) -> WMultivector {
        WMultivector { inner: self.inner.clone() }
    }
    #[wasm_bindgen(js_name = fromCoefficients)]
    pub fn from_coefficients(p: usize, q: usize, r: usize, coefficients: &[f64]) -> JsResult<WMultivector> {
        WAlgebra::from_signature(p, q, r)?.multivector(coefficients)
    }
    #[wasm_bindgen(js_name = vector)]
    pub fn vector(p: usize, q: usize, r: usize, coordinates: &[f64]) -> JsResult<WMultivector> {
        WAlgebra::from_signature(p, q, r)?.vector(coordinates)
    }
    pub fn algebra(&self) -> WAlgebra {
        WAlgebra { inner: self.inner.algebra().clone() }
    }
    pub fn coefficients(&self) -> JsResult<Vec<f64>> {
        self.inner.coefficients().map_err(je)
    }
    #[wasm_bindgen(js_name = toArray)]
    pub fn to_array(&self, n: Option<usize>) -> JsResult<Vec<f64>> {
        self.inner.to_array(n).map_err(je)
    }
    /// Flat `[k, i_1..i_k, c, ...]` groups of the stored terms.
    pub fn terms(&self) -> Vec<f64> {
        flat_terms(self.inner.indexed_terms())
    }
    #[wasm_bindgen(js_name = scalarPart)]
    pub fn scalar_part(&self) -> f64 {
        self.inner.scalar_part()
    }
    #[wasm_bindgen(js_name = vectorPart)]
    pub fn vector_part(&self, n: Option<usize>) -> JsResult<Vec<f64>> {
        Ok(self.inner.grade(1).to_vector(n).map_err(je)?.as_slice().to_vec())
    }
    #[wasm_bindgen(js_name = toSkewMatrix)]
    pub fn to_skew_matrix(&self, n: Option<usize>) -> JsResult<Vec<f64>> {
        Ok(rows(&self.inner.to_skew_matrix(n).map_err(je)?))
    }
    pub fn grades(&self, tolerance: f64) -> Vec<usize> {
        self.inner.grades(tolerance)
    }
    pub fn grade(&self, k: usize) -> WMultivector {
        WMultivector { inner: self.inner.grade(k) }
    }
    #[wasm_bindgen(js_name = evenPart)]
    pub fn even_part(&self) -> WMultivector {
        WMultivector { inner: self.inner.even_part() }
    }
    #[wasm_bindgen(js_name = oddPart)]
    pub fn odd_part(&self) -> WMultivector {
        WMultivector { inner: self.inner.odd_part() }
    }
    pub fn reverse(&self) -> WMultivector {
        WMultivector { inner: self.inner.reverse() }
    }
    #[wasm_bindgen(js_name = gradeInvolution)]
    pub fn grade_involution(&self) -> WMultivector {
        WMultivector { inner: self.inner.grade_involution() }
    }
    #[wasm_bindgen(js_name = cliffordConjugate)]
    pub fn clifford_conjugate(&self) -> WMultivector {
        WMultivector { inner: self.inner.clifford_conjugate() }
    }
    pub fn times(&self, s: f64) -> WMultivector {
        WMultivector { inner: self.inner.times(s) }
    }
    #[wasm_bindgen(js_name = dropSmallTerms)]
    pub fn drop_small_terms(&self, tolerance: f64) -> WMultivector {
        WMultivector { inner: self.inner.drop_small_terms(tolerance) }
    }
    /// Product by name: gp, op, lcp, rcp, sp, fdp or hip, optionally with the Euclidean metric.
    pub fn product(&self, kind: &str, o: &WMultivector, euclidean: bool) -> JsResult<WMultivector> {
        mv(self.inner.product(product_named(kind)?, &o.inner, euclidean))
    }
    #[wasm_bindgen(js_name = scalarProduct)]
    pub fn scalar_product(&self, o: &WMultivector) -> JsResult<f64> {
        self.inner.scalar_product(&o.inner).map_err(je)
    }
    #[wasm_bindgen(js_name = normSquared)]
    pub fn norm_squared(&self) -> f64 {
        self.inner.norm_squared()
    }
    pub fn enorm(&self) -> f64 {
        self.inner.enorm()
    }
    pub fn dual(&self, n: Option<usize>) -> JsResult<WMultivector> {
        mv(self.inner.dual(n))
    }
    pub fn undual(&self, n: Option<usize>) -> JsResult<WMultivector> {
        mv(self.inner.undual(n))
    }
    #[wasm_bindgen(js_name = isClose)]
    pub fn is_close(&self, o: &WMultivector, rtol: f64, atol: f64) -> bool {
        self.inner.isclose(&o.inner, rtol, atol)
    }
    #[wasm_bindgen(js_name = isBlade)]
    pub fn is_blade(&self, tolerance: f64) -> bool {
        self.inner.is_blade(tolerance)
    }
    #[wasm_bindgen(js_name = isVersor)]
    pub fn is_versor(&self, tolerance: f64) -> bool {
        self.inner.is_versor(tolerance)
    }
    /// Orthogonal invariant planes of a Euclidean bivector: flat `[weight, u_1..u_n, v_1..v_n, ...]`.
    #[wasm_bindgen(js_name = invariantPlanes)]
    pub fn invariant_planes(&self) -> JsResult<Vec<f64>> {
        let mut out = vec![];
        for p in bivectors::invariant_planes(&self.inner).map_err(je)? {
            out.push(p.weight);
            out.extend_from_slice(p.u.as_slice());
            out.extend_from_slice(p.v.as_slice());
        }
        Ok(out)
    }
    #[wasm_bindgen(js_name = toString)]
    pub fn to_string_js(&self) -> String {
        self.inner.repr()
    }
    #[wasm_bindgen(js_name = toLatex)]
    pub fn to_latex(&self) -> String {
        self.inner.to_latex(None)
    }

    // --- conversions between multivectors and the matrix-based objects of the library ---
    #[wasm_bindgen(js_name = fromSubspace)]
    pub fn from_subspace(s: &WSubspace) -> JsResult<WMultivector> {
        mv(convert::from_subspace(&s.inner))
    }
    #[wasm_bindgen(js_name = fromBivector)]
    pub fn from_bivector(b: &WBivector) -> JsResult<WMultivector> {
        mv(convert::from_bivector(&b.inner))
    }
    #[wasm_bindgen(js_name = fromSimilitude)]
    pub fn from_similitude(s: &WSimilitude) -> JsResult<WMultivector> {
        mv(convert::from_similitude(&s.inner))
    }
    #[wasm_bindgen(js_name = toSubspace)]
    pub fn to_subspace(&self, space: &WSpace) -> JsResult<WSubspace> {
        Ok(WSubspace { inner: convert::to_subspace(&self.inner, &space.inner).map_err(je)? })
    }
    #[wasm_bindgen(js_name = toBivector)]
    pub fn to_bivector(&self, space: &WSpace) -> JsResult<WBivector> {
        Ok(WBivector { inner: convert::to_bivector(&self.inner, &space.inner).map_err(je)? })
    }
    #[wasm_bindgen(js_name = toSimilitude)]
    pub fn to_similitude(&self, space: &WSpace, scaling_factor: f64) -> JsResult<WSimilitude> {
        Ok(WSimilitude { inner: convert::to_similitude(&self.inner, &space.inner, scaling_factor).map_err(je)? })
    }
}

// =====================================================================================
/// A product of non-null vectors and the linear map x ↦ V̂ x V⁻¹ (grade involution on odd versors).
#[wasm_bindgen]
pub struct WVersor {
    inner: Versor,
}

#[wasm_bindgen]
impl WVersor {
    pub fn create(multivector: &WMultivector) -> JsResult<WVersor> {
        versor(Versor::new(&multivector.inner))
    }
    pub fn rotor(multivector: &WMultivector) -> JsResult<WVersor> {
        versor(Versor::rotor(&multivector.inner))
    }
    /// An orthogonal matrix of the metric, as a versor.
    #[wasm_bindgen(js_name = fromMatrix)]
    pub fn from_matrix(algebra: &WAlgebra, matrix: &[f64], n: usize) -> JsResult<WVersor> {
        versor(Versor::from_matrix(&algebra.inner, &mat(matrix, n, n)?))
    }
    #[wasm_bindgen(js_name = fromBivector)]
    pub fn from_bivector(bivector: &WMultivector) -> JsResult<WVersor> {
        versor(Versor::rotor_from_bivector(&bivector.inner))
    }
    #[wasm_bindgen(js_name = fromAngle)]
    pub fn from_angle(angle: f64, plane: &WMultivector) -> JsResult<WVersor> {
        versor(Versor::rotor_from_angle(angle, &plane.inner))
    }
    #[wasm_bindgen(js_name = betweenVectors)]
    pub fn between_vectors(source: &WMultivector, target: &WMultivector) -> JsResult<WVersor> {
        versor(Versor::rotor_from_two_vectors(&source.inner, &target.inner, &[]))
    }
    pub fn multivector(&self) -> WMultivector {
        WMultivector { inner: self.inner.multivector().clone() }
    }
    pub fn kind(&self) -> String {
        match self.inner.kind() {
            VersorKind::Versor => "versor",
            VersorKind::ScalingRotor => "scaling-rotor",
            VersorKind::Rotor => "rotor",
        }
        .to_string()
    }
    pub fn inverse(&self) -> WVersor {
        WVersor { inner: self.inner.inverse() }
    }
    pub fn apply(&self, x: &WMultivector) -> JsResult<WMultivector> {
        mv(self.inner.apply(&x.inner))
    }
    #[wasm_bindgen(js_name = mapVector)]
    pub fn map_vector(&self, v: &[f64]) -> JsResult<Vec<f64>> {
        Ok(self.inner.map_vector(v).map_err(je)?.as_slice().to_vec())
    }
    #[wasm_bindgen(js_name = toMatrix)]
    pub fn to_matrix(&self, n: Option<usize>) -> JsResult<Vec<f64>> {
        Ok(rows(&self.inner.to_matrix(n).map_err(je)?))
    }
    #[wasm_bindgen(js_name = rotationAngle)]
    pub fn rotation_angle(&self) -> f64 {
        self.inner.angle_and_plane().0
    }
    #[wasm_bindgen(js_name = rotationPlane)]
    pub fn rotation_plane(&self) -> WMultivector {
        WMultivector { inner: self.inner.angle_and_plane().1 }
    }
}

// =====================================================================================
/// The extension of a linear map of vectors to the whole algebra.
#[wasm_bindgen]
pub struct WOutermorphism {
    inner: Outermorphism,
}

#[wasm_bindgen]
impl WOutermorphism {
    pub fn create(algebra: &WAlgebra, matrix: &[f64], n: usize) -> JsResult<WOutermorphism> {
        Ok(WOutermorphism { inner: Outermorphism::new(&algebra.inner, &mat(matrix, n, n)?) })
    }
    pub fn apply(&self, x: &WMultivector) -> JsResult<WMultivector> {
        mv(self.inner.apply(&x.inner))
    }
    pub fn transpose(&self) -> JsResult<WOutermorphism> {
        Ok(WOutermorphism { inner: self.inner.transpose().map_err(je)? })
    }
    pub fn determinant(&self, n: Option<usize>) -> JsResult<f64> {
        self.inner.determinant(n).map_err(je)
    }
    #[wasm_bindgen(js_name = toMatrix)]
    pub fn to_matrix(&self, n: Option<usize>) -> JsResult<Vec<f64>> {
        Ok(rows(&self.inner.to_matrix(n).map_err(je)?))
    }
    #[wasm_bindgen(js_name = compoundMatrix)]
    pub fn compound_matrix(&self, grade: usize, n: Option<usize>) -> JsResult<Vec<f64>> {
        Ok(rows(&self.inner.compound_matrix(grade, n).map_err(je)?))
    }
}

/// The orthogonal projection of `x` on a blade.
#[wasm_bindgen(js_name = algebraProject)]
pub fn algebra_project(blade: &WMultivector, x: &WMultivector) -> JsResult<WMultivector> {
    mv(Projector::new(&blade.inner).and_then(|p| p.apply(&x.inner)))
}
/// The reflection of `x` in the hyperplane normal to a vector.
#[wasm_bindgen(js_name = algebraReflect)]
pub fn algebra_reflect(normal: &WMultivector, x: &WMultivector) -> JsResult<WMultivector> {
    mv(Reflector::new(&normal.inner).and_then(|p| p.apply(&x.inner)))
}

// =====================================================================================
/// An ordered list of independent vectors (the columns of an n×k matrix).
#[wasm_bindgen]
pub struct WVectorFrame {
    inner: VectorFrame,
}

#[wasm_bindgen]
impl WVectorFrame {
    #[wasm_bindgen(js_name = fromMatrix)]
    pub fn from_matrix(algebra: &WAlgebra, matrix: &[f64], n: usize, k: usize) -> JsResult<WVectorFrame> {
        Ok(WVectorFrame { inner: VectorFrame::from_matrix(&algebra.inner, &mat(matrix, n, k)?).map_err(je)? })
    }
    pub fn count(&self) -> usize {
        self.inner.len()
    }
    #[wasm_bindgen(js_name = toMatrix)]
    pub fn to_matrix(&self, n: usize) -> JsResult<Vec<f64>> {
        Ok(rows(&self.inner.to_matrix(Some(n)).map_err(je)?))
    }
    #[wasm_bindgen(js_name = gramMatrix)]
    pub fn gram_matrix(&self) -> JsResult<Vec<f64>> {
        Ok(rows(&self.inner.gram_matrix().map_err(je)?))
    }
    pub fn blade(&self) -> JsResult<WMultivector> {
        mv(self.inner.blade())
    }
    pub fn reciprocal(&self) -> JsResult<WVectorFrame> {
        Ok(WVectorFrame { inner: self.inner.reciprocal().map_err(je)? })
    }
    /// The unit directions of the Gram–Schmidt process.
    #[wasm_bindgen(js_name = gramSchmidt)]
    pub fn gram_schmidt(&self) -> JsResult<WVectorFrame> {
        Ok(WVectorFrame { inner: self.inner.gram_schmidt().map_err(je)?.unit_directions })
    }
    /// The curvatures κ_i of a curve whose derivatives are the vectors of this frame.
    pub fn curvatures(&self) -> JsResult<Vec<f64>> {
        Ok(self.inner.gram_schmidt().map_err(je)?.curvatures())
    }
    #[wasm_bindgen(js_name = darbouxBivector)]
    pub fn darboux_bivector(&self) -> JsResult<WMultivector> {
        mv(self.inner.gram_schmidt().and_then(|g| g.darboux_bivector()))
    }
}

// =====================================================================================
/// Conformal space of ℝⁿ as full multivectors.
#[wasm_bindgen]
pub struct WConformalSpace {
    inner: ConformalSpace,
}

#[wasm_bindgen]
impl WConformalSpace {
    pub fn create(n: usize) -> JsResult<WConformalSpace> {
        Ok(WConformalSpace { inner: ConformalSpace::new(n).map_err(je)? })
    }
    pub fn point(&self, position: &[f64]) -> JsResult<WMultivector> {
        mv(self.inner.point(position))
    }
    pub fn sphere(&self, center: &[f64], squared_radius: f64) -> JsResult<WMultivector> {
        mv(self.inner.sphere(center, squared_radius))
    }
    pub fn hyperplane(&self, normal: &[f64], distance: f64) -> JsResult<WMultivector> {
        mv(self.inner.hyperplane(normal, distance))
    }
    #[wasm_bindgen(js_name = roundThrough)]
    pub fn round_through(&self, points: &[f64], n: usize) -> JsResult<WMultivector> {
        mv(self.inner.round_through(&packed_rows(points, n)?))
    }
    #[wasm_bindgen(js_name = flatThrough)]
    pub fn flat_through(&self, points: &[f64], n: usize) -> JsResult<WMultivector> {
        mv(self.inner.flat_through(&packed_rows(points, n)?))
    }
    #[wasm_bindgen(js_name = toOpns)]
    pub fn to_opns(&self, ipns: &WMultivector) -> JsResult<WMultivector> {
        mv(self.inner.to_opns(&ipns.inner))
    }
    #[wasm_bindgen(js_name = toIpns)]
    pub fn to_ipns(&self, opns: &WMultivector) -> JsResult<WMultivector> {
        mv(self.inner.to_ipns(&opns.inner))
    }
    pub fn center(&self, sphere: &WMultivector) -> JsResult<Vec<f64>> {
        Ok(self.inner.center(&sphere.inner).map_err(je)?.as_slice().to_vec())
    }
    #[wasm_bindgen(js_name = squaredRadius)]
    pub fn squared_radius(&self, sphere: &WMultivector) -> JsResult<f64> {
        self.inner.squared_radius(&sphere.inner).map_err(je)
    }
    pub fn normal(&self, hyperplane: &WMultivector) -> JsResult<Vec<f64>> {
        Ok(self.inner.normal(&hyperplane.inner).map_err(je)?.as_slice().to_vec())
    }
    #[wasm_bindgen(js_name = distanceFromOrigin)]
    pub fn distance_from_origin(&self, hyperplane: &WMultivector) -> JsResult<f64> {
        self.inner.distance_from_origin(&hyperplane.inner).map_err(je)
    }
    #[wasm_bindgen(js_name = squaredDistance)]
    pub fn squared_distance(&self, a: &WMultivector, b: &WMultivector) -> JsResult<f64> {
        self.inner.squared_distance(&a.inner, &b.inner).map_err(je)
    }
}

// =====================================================================================
/// The basis in which multivectors of a vector or conformal space are printed.
#[wasm_bindgen]
pub struct WBasisSpecs {
    inner: BasisSpecs,
}

#[wasm_bindgen]
impl WBasisSpecs {
    pub fn vga(n: usize) -> JsResult<WBasisSpecs> {
        Ok(WBasisSpecs { inner: BasisSpecs::vga(n).map_err(je)? })
    }
    pub fn cga(n: usize, orthogonal: bool) -> JsResult<WBasisSpecs> {
        Ok(WBasisSpecs { inner: BasisSpecs::cga(n, orthogonal).map_err(je)? })
    }
    #[wasm_bindgen(js_name = displayTerms)]
    pub fn display_terms(&self, x: &WMultivector, tolerance: f64) -> JsResult<Vec<f64>> {
        Ok(flat_terms(self.inner.display_terms(&x.inner, tolerance).map_err(je)?))
    }
    #[wasm_bindgen(js_name = toText)]
    pub fn to_text(&self, x: &WMultivector, tolerance: f64) -> JsResult<String> {
        self.inner.to_text(&x.inner, tolerance).map_err(je)
    }
    #[wasm_bindgen(js_name = toLatex)]
    pub fn to_latex(&self, x: &WMultivector, tolerance: f64) -> JsResult<String> {
        self.inner.to_latex(&x.inner, tolerance).map_err(je)
    }
}

/// The multivectors of a list, one handle each (used for `darbouxBlades`).
#[wasm_bindgen(js_name = algebraDarbouxBlades)]
pub fn algebra_darboux_blades(frame: &WVectorFrame) -> JsResult<Array> {
    Ok(mv_list(frame.inner.gram_schmidt().and_then(|g| g.darboux_blades()).map_err(je)?))
}
