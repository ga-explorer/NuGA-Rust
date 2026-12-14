//! WASM bindings for geometry (CGA, PGA, affine), Clifford multivectors and converters.
use js_sys::Float64Array;
use nuga::clifford::{Multivector, QuadraticForm};
use nuga::converters::witt_metric::WittMetricConverter;
use nuga::geometry::{
    AffineSubspace, CGaBladeComponents, CGaBladeKind, CGaGeometricSpace, CanonicalCGaGeometricSpace, PGaGeometricSpace, PolarAngle,
    WittCGaGeometricSpace,
};
use nuga::{Space, Vector};
use wasm_bindgen::prelude::*;

use crate::{je, mat, rows, vecn, JsResult, WSimilitude, WSpace, WSubspace};

fn arr3(v: &[f64]) -> JsResult<[f64; 3]> {
    if v.len() != 3 {
        return Err(JsError::new("ValueError: expected a 3-vector"));
    }
    Ok([v[0], v[1], v[2]])
}
fn kind_name(k: CGaBladeKind) -> String {
    match k {
        CGaBladeKind::Direction => "direction",
        CGaBladeKind::Tangent => "tangent",
        CGaBladeKind::Flat => "flat",
        CGaBladeKind::Round => "round",
        CGaBladeKind::Undefined => "undefined",
    }
    .to_string()
}
fn sub(s: nuga::Result<nuga::Subspace>) -> JsResult<WSubspace> {
    Ok(WSubspace { inner: s.map_err(je)? })
}
fn sim(s: nuga::Result<nuga::Similitude>) -> JsResult<WSimilitude> {
    Ok(WSimilitude { inner: s.map_err(je)? })
}

// =====================================================================================
/// Conformal geometric algebra over R^n (canonical or Witt basis layout).
#[wasm_bindgen]
pub struct WCga {
    inner: CGaGeometricSpace,
}

#[wasm_bindgen]
impl WCga {
    pub fn canonical(n: usize) -> JsResult<WCga> {
        Ok(WCga { inner: CanonicalCGaGeometricSpace::create(n).map_err(je)? })
    }
    pub fn witt(n: usize) -> JsResult<WCga> {
        Ok(WCga { inner: WittCGaGeometricSpace::create(n).map_err(je)? })
    }
    #[wasm_bindgen(getter)]
    pub fn layout(&self) -> String {
        format!("{:?}", self.inner.layout()).to_lowercase()
    }
    #[wasm_bindgen(getter, js_name = euclideanDimensions)]
    pub fn euclidean_dimensions(&self) -> usize {
        self.inner.euclidean_space_base().dimensions()
    }
    #[wasm_bindgen(js_name = euclideanSpace)]
    pub fn euclidean_space(&self) -> WSpace {
        WSpace { inner: self.inner.euclidean_space_base().clone() }
    }
    #[wasm_bindgen(js_name = minkowskiSpace)]
    pub fn minkowski_space(&self) -> WSpace {
        WSpace { inner: self.inner.minkowski_space_base().clone() }
    }
    pub fn repr(&self) -> String {
        self.inner.repr()
    }
    // ---- encoders
    pub fn point(&self, p: &[f64], weight: f64) -> JsResult<WSubspace> {
        sub(self.inner.point(p, weight))
    }
    pub fn eo(&self, weight: f64) -> JsResult<WSubspace> {
        sub(self.inner.eo(weight))
    }
    pub fn ei(&self, weight: f64) -> JsResult<WSubspace> {
        sub(self.inner.ei(weight))
    }
    #[wasm_bindgen(js_name = ipnsHyperSphere)]
    pub fn ipns_hyper_sphere(&self, center: &[f64], squared_radius: f64, weight: f64) -> JsResult<WSubspace> {
        sub(self.inner.ipns_hyper_sphere(center, squared_radius, weight))
    }
    #[wasm_bindgen(js_name = ipnsHyperPlane)]
    pub fn ipns_hyper_plane(&self, normal: &[f64], distance: f64, weight: f64) -> JsResult<WSubspace> {
        sub(self.inner.ipns_hyper_plane(normal, distance, weight))
    }
    #[wasm_bindgen(js_name = opnsDirection)]
    pub fn opns_direction(&self, attitude: &WSubspace, weight: f64) -> JsResult<WSubspace> {
        sub(self.inner.opns_direction(&attitude.inner, weight))
    }
    #[wasm_bindgen(js_name = ipnsDirection)]
    pub fn ipns_direction(&self, attitude: &WSubspace, weight: f64) -> JsResult<WSubspace> {
        sub(self.inner.ipns_direction(&attitude.inner, weight))
    }
    #[wasm_bindgen(js_name = opnsFlat)]
    pub fn opns_flat(&self, center: &[f64], attitude: &WSubspace, weight: f64) -> JsResult<WSubspace> {
        sub(self.inner.opns_flat(center, &attitude.inner, weight))
    }
    #[wasm_bindgen(js_name = ipnsFlat)]
    pub fn ipns_flat(&self, center: &[f64], attitude: &WSubspace, weight: f64) -> JsResult<WSubspace> {
        sub(self.inner.ipns_flat(center, &attitude.inner, weight))
    }
    #[wasm_bindgen(js_name = opnsTangent)]
    pub fn opns_tangent(&self, center: &[f64], attitude: &WSubspace, weight: f64) -> JsResult<WSubspace> {
        sub(self.inner.opns_tangent(center, &attitude.inner, weight))
    }
    #[wasm_bindgen(js_name = ipnsTangent)]
    pub fn ipns_tangent(&self, center: &[f64], attitude: &WSubspace, weight: f64) -> JsResult<WSubspace> {
        sub(self.inner.ipns_tangent(center, &attitude.inner, weight))
    }
    #[wasm_bindgen(js_name = opnsRound)]
    pub fn opns_round(&self, center: &[f64], attitude: &WSubspace, squared_radius: f64, weight: f64) -> JsResult<WSubspace> {
        sub(self.inner.opns_round(center, &attitude.inner, squared_radius, weight))
    }
    #[wasm_bindgen(js_name = ipnsRound)]
    pub fn ipns_round(&self, center: &[f64], attitude: &WSubspace, squared_radius: f64, weight: f64) -> JsResult<WSubspace> {
        sub(self.inner.ipns_round(center, &attitude.inner, squared_radius, weight))
    }
    // ---- decoders
    #[wasm_bindgen(js_name = bladeKind)]
    pub fn blade_kind(&self, b: &WSubspace) -> String {
        kind_name(self.inner.get_blade_kind(&b.inner))
    }
    #[wasm_bindgen(js_name = decodeOpns)]
    pub fn decode_opns(&self, b: &WSubspace) -> JsResult<WCgaComponents> {
        Ok(WCgaComponents { inner: self.inner.decode_opns_blade(&b.inner, None).map_err(je)? })
    }
    #[wasm_bindgen(js_name = decodeIpns)]
    pub fn decode_ipns(&self, b: &WSubspace) -> JsResult<WCgaComponents> {
        Ok(WCgaComponents { inner: self.inner.decode_ipns_blade(&b.inner, None).map_err(je)? })
    }
    #[wasm_bindgen(js_name = normalizeBlade)]
    pub fn normalize_blade(&self, b: &WSubspace) -> JsResult<WSubspace> {
        sub(self.inner.normalize_blade(&b.inner))
    }
    #[wasm_bindgen(js_name = opnsRoundDistanceToPoint)]
    pub fn opns_round_distance_to_point(&self, b: &WSubspace, p: &[f64]) -> JsResult<f64> {
        self.inner.opns_round_distance_to_point(&b.inner, p).map_err(je)
    }
    #[wasm_bindgen(js_name = opnsFlatDistanceToPoint)]
    pub fn opns_flat_distance_to_point(&self, b: &WSubspace, p: &[f64]) -> JsResult<f64> {
        self.inner.opns_flat_distance_to_point(&b.inner, p).map_err(je)
    }
    #[wasm_bindgen(js_name = ipnsContainsPoint)]
    pub fn ipns_contains_point(&self, b: &WSubspace, p: &[f64]) -> JsResult<bool> {
        self.inner.ipns_round_contains_point(&b.inner, p).map_err(je)
    }
    // ---- versors
    pub fn translation(&self, t: &[f64]) -> JsResult<WSimilitude> {
        sim(self.inner.translation(t))
    }
    pub fn transversion(&self, t: &[f64]) -> JsResult<WSimilitude> {
        sim(self.inner.transversion(t))
    }
    /// Uniform scaling by `s` about `center` (pass an empty array for the origin).
    pub fn scaling(&self, center: &[f64], s: f64) -> JsResult<WSimilitude> {
        sim(self.inner.scaling(if center.is_empty() { None } else { Some(center) }, s))
    }
    #[wasm_bindgen(js_name = sphericalInversion)]
    pub fn spherical_inversion(&self, center: &[f64], squared_radius: f64) -> JsResult<WSimilitude> {
        sim(self.inner.spherical_inversion(center, squared_radius))
    }
    #[wasm_bindgen(js_name = hyperPlaneReflection)]
    pub fn hyper_plane_reflection(&self, normal: &[f64], origin_distance: f64) -> JsResult<WSimilitude> {
        sim(self.inner.hyper_plane_reflection(normal, origin_distance))
    }
    #[wasm_bindgen(js_name = pointReflection)]
    pub fn point_reflection(&self, p: &[f64]) -> JsResult<WSimilitude> {
        sim(self.inner.point_reflection(p))
    }
    #[wasm_bindgen(js_name = rotationAroundAxis3d)]
    pub fn rotation_around_axis_3d(&self, point: &[f64], axis: &[f64], angle: f64) -> JsResult<WSimilitude> {
        sim(self.inner.euclidean_rotation_around_axis_3d(&arr3(point)?, &arr3(axis)?, PolarAngle::new(angle)))
    }
    #[wasm_bindgen(js_name = screwMotion3d)]
    pub fn screw_motion_3d(&self, point: &[f64], axis: &[f64], angle: f64, distance: f64) -> JsResult<WSimilitude> {
        sim(self.inner.screw_motion_3d(&arr3(point)?, &arr3(axis)?, PolarAngle::new(angle), distance))
    }
    #[wasm_bindgen(js_name = loxodromic)]
    pub fn loxodromic(&self, a: &[f64], b: &[f64], factor: f64) -> JsResult<WSimilitude> {
        sim(self.inner.loxodromic_transformation(a, b, factor))
    }
    /// Map N Euclidean points (row-major N×n) through a CGA versor: embed as conformal points,
    /// apply, and dehomogenise. Points sent to infinity come back as NaN.
    #[wasm_bindgen(js_name = mapPoints)]
    pub fn map_points(&self, versor: &WSimilitude, points: &[f64]) -> JsResult<Float64Array> {
        let n = self.euclidean_dimensions();
        let m = n + 2;
        let count = if n == 0 { 0 } else { points.len() / n };
        let witt = self.inner.layout() == nuga::geometry::CgaLayout::Witt;
        let mut cols = nuga::Mat::zeros(m, count);
        for j in 0..count {
            let p = &points[j * n..(j + 1) * n];
            let sq: f64 = p.iter().map(|x| x * x).sum();
            if witt {
                cols[(0, j)] = 1.0;
                cols[(1, j)] = -0.5 * sq;
                for i in 0..n {
                    cols[(2 + i, j)] = p[i];
                }
            } else {
                for i in 0..n {
                    cols[(i, j)] = p[i];
                }
                cols[(n, j)] = -0.5 + 0.5 * sq;
                cols[(n + 1, j)] = 0.5 + 0.5 * sq;
            }
        }
        let mapped = versor.inner.map_column_vectors(&cols).map_err(je)?;
        let mut out = vec![0.0; n * count];
        for j in 0..count {
            let (w, off) = if witt { (mapped[(0, j)], 2) } else { (mapped[(n + 1, j)] - mapped[(n, j)], 0) };
            for i in 0..n {
                out[j * n + i] = if w.abs() > 1e-300 { mapped[(off + i, j)] / w } else { f64::NAN };
            }
        }
        Ok(Float64Array::from(out.as_slice()))
    }
}

/// Euclidean decomposition of a CGA blade.
#[wasm_bindgen]
pub struct WCgaComponents {
    inner: CGaBladeComponents,
}

#[wasm_bindgen]
impl WCgaComponents {
    #[wasm_bindgen(getter)]
    pub fn kind(&self) -> String {
        kind_name(self.inner.kind)
    }
    #[wasm_bindgen(getter)]
    pub fn center(&self) -> Vec<f64> {
        self.inner.center.as_slice().to_vec()
    }
    #[wasm_bindgen(getter, js_name = squaredRadius)]
    pub fn squared_radius(&self) -> f64 {
        self.inner.squared_radius
    }
    #[wasm_bindgen(getter, js_name = signedRadius)]
    pub fn signed_radius(&self) -> f64 {
        self.inner.signed_radius()
    }
    #[wasm_bindgen(getter)]
    pub fn weight(&self) -> f64 {
        self.inner.get_weight()
    }
    #[wasm_bindgen(js_name = vgaAttitude)]
    pub fn vga_attitude(&self, normalize: bool) -> JsResult<WSubspace> {
        sub(self.inner.get_vga_attitude(normalize))
    }
    #[wasm_bindgen(js_name = vgaNormal)]
    pub fn vga_normal(&self, normalize: bool) -> JsResult<WSubspace> {
        sub(self.inner.get_vga_normal(normalize))
    }
    /// `count` points on the carrier (row-major count×n), for drawing circles, spheres, lines.
    #[wasm_bindgen(js_name = supportingPoints)]
    pub fn supporting_points(&self, count: usize, radius: Option<f64>) -> JsResult<Float64Array> {
        let pts = self.inner.get_supporting_points(count, radius).map_err(je)?;
        let flat: Vec<f64> = pts.iter().flat_map(|p| p.iter().copied().collect::<Vec<_>>()).collect();
        Ok(Float64Array::from(flat.as_slice()))
    }
    #[wasm_bindgen(js_name = pointPairEndpoints)]
    pub fn point_pair_endpoints(&self) -> JsResult<Vec<f64>> {
        let (a, b) = self.inner.get_point_pair_endpoints().map_err(je)?;
        Ok(a.iter().chain(b.iter()).copied().collect())
    }
    #[wasm_bindgen(js_name = toString)]
    pub fn to_string_js(&self) -> JsResult<String> {
        self.inner.to_string().map_err(je)
    }
}

// =====================================================================================
/// Projective geometric algebra over R^n (Galilean space of dimension n + 1).
#[wasm_bindgen]
pub struct WPga {
    inner: PGaGeometricSpace,
}

#[wasm_bindgen]
impl WPga {
    pub fn create(n: usize) -> JsResult<WPga> {
        Ok(WPga { inner: PGaGeometricSpace::create(n).map_err(je)? })
    }
    #[wasm_bindgen(js_name = galileanSpace)]
    pub fn galilean_space(&self) -> WSpace {
        WSpace { inner: self.inner.galilean_space_base.clone() }
    }
    pub fn point(&self, p: &[f64], weight: f64) -> JsResult<WSubspace> {
        sub(self.inner.point(p, weight))
    }
    #[wasm_bindgen(js_name = hyperPlane)]
    pub fn hyper_plane(&self, normal: &[f64], distance: f64, weight: f64) -> JsResult<WSubspace> {
        sub(self.inner.hyper_plane(normal, distance, weight))
    }
    pub fn line(&self, p: &[f64], direction: &[f64], weight: f64) -> JsResult<WSubspace> {
        sub(self.inner.line(p, direction, weight))
    }
    pub fn translation(&self, t: &[f64]) -> JsResult<WSimilitude> {
        sim(self.inner.translation(t))
    }
    #[wasm_bindgen(js_name = hyperPlaneReflection)]
    pub fn hyper_plane_reflection(&self, normal: &[f64], distance: f64) -> JsResult<WSimilitude> {
        sim(self.inner.hyper_plane_reflection(normal, distance))
    }
    #[wasm_bindgen(js_name = pointReflection)]
    pub fn point_reflection(&self, p: &[f64]) -> JsResult<WSimilitude> {
        sim(self.inner.point_reflection(p))
    }
    #[wasm_bindgen(js_name = rotationAroundAxis3d)]
    pub fn rotation_around_axis_3d(&self, point: &[f64], axis: &[f64], angle: f64) -> JsResult<WSimilitude> {
        sim(self.inner.euclidean_rotation_around_axis_3d(&arr3(point)?, &arr3(axis)?, PolarAngle::new(angle)))
    }
    pub fn reflection(&self, flat: &WSubspace) -> JsResult<WSimilitude> {
        sim(self.inner.reflection(&flat.inner))
    }
}

// =====================================================================================
/// Affine subspace (origin + linear span) fitted to points by PCA.
#[wasm_bindgen]
pub struct WAffine {
    inner: AffineSubspace,
}

#[wasm_bindgen]
impl WAffine {
    /// Fit a `k`-dimensional affine subspace to N points (row-major N×n).
    #[wasm_bindgen(js_name = fromPoints)]
    pub fn from_points(n: usize, points: &[f64], k: usize) -> JsResult<WAffine> {
        let e = Space::euclidean(n).map_err(je)?;
        let pts: Vec<Vector> = points.chunks_exact(n.max(1)).map(vecn).collect();
        Ok(WAffine { inner: AffineSubspace::create_from_points(&e, &pts, k).map_err(je)? })
    }
    pub fn origin(&self) -> Vec<f64> {
        self.inner.origin().as_slice().to_vec()
    }
    #[wasm_bindgen(js_name = linearSubspace)]
    pub fn linear_subspace(&self) -> WSubspace {
        WSubspace { inner: self.inner.linear_subspace_base().clone() }
    }
    pub fn project(&self, p: &[f64]) -> JsResult<Vec<f64>> {
        Ok(self.inner.project(&vecn(p)).map_err(je)?.as_slice().to_vec())
    }
    #[wasm_bindgen(js_name = distanceToPoint)]
    pub fn distance_to_point(&self, p: &[f64]) -> JsResult<f64> {
        self.inner.distance_to_point(&vecn(p)).map_err(je)
    }
}

// =====================================================================================
/// Dense Clifford algebra Cl(p, q, r) multivector (2^n coefficients, bitmask blade order).
#[wasm_bindgen]
pub struct WMultivector {
    inner: Multivector,
}

#[wasm_bindgen]
impl WMultivector {
    #[wasm_bindgen(js_name = fromCoefficients)]
    pub fn from_coefficients(p: usize, q: usize, r: usize, coefficients: &[f64]) -> JsResult<WMultivector> {
        let f = QuadraticForm::from_signature(p, q, r).map_err(je)?;
        Ok(WMultivector { inner: Multivector::new(&f, coefficients).map_err(je)? })
    }
    pub fn vector(p: usize, q: usize, r: usize, coordinates: &[f64]) -> JsResult<WMultivector> {
        let f = QuadraticForm::from_signature(p, q, r).map_err(je)?;
        Ok(WMultivector { inner: Multivector::vector(&f, coordinates).map_err(je)? })
    }
    pub fn coefficients(&self) -> Vec<f64> {
        self.inner.coefficients().to_vec()
    }
    pub fn gp(&self, o: &WMultivector) -> JsResult<WMultivector> {
        Ok(WMultivector { inner: self.inner.geometric_product(&o.inner).map_err(je)? })
    }
    pub fn op(&self, o: &WMultivector) -> JsResult<WMultivector> {
        Ok(WMultivector { inner: self.inner.outer_product(&o.inner).map_err(je)? })
    }
    pub fn lc(&self, o: &WMultivector) -> JsResult<WMultivector> {
        Ok(WMultivector { inner: self.inner.left_contraction(&o.inner).map_err(je)? })
    }
    pub fn rc(&self, o: &WMultivector) -> JsResult<WMultivector> {
        Ok(WMultivector { inner: self.inner.right_contraction(&o.inner).map_err(je)? })
    }
    pub fn reverse(&self) -> WMultivector {
        WMultivector { inner: self.inner.reverse() }
    }
    pub fn inverse(&self) -> JsResult<WMultivector> {
        Ok(WMultivector { inner: self.inner.inverse().map_err(je)? })
    }
    pub fn grade(&self, k: usize) -> WMultivector {
        WMultivector { inner: self.inner.grade(k) }
    }
    #[wasm_bindgen(js_name = scalarProduct)]
    pub fn scalar_product(&self, o: &WMultivector) -> JsResult<f64> {
        self.inner.scalar_product(&o.inner).map_err(je)
    }
    #[wasm_bindgen(js_name = toString)]
    pub fn to_string_js(&self) -> String {
        self.inner.repr()
    }
}

// =====================================================================================
/// Witt (null) basis ↔ metric (orthonormal) basis converter for signature (p, q).
#[wasm_bindgen]
pub struct WWittConverter {
    inner: WittMetricConverter,
}

#[wasm_bindgen]
impl WWittConverter {
    pub fn create(p: usize, q: usize) -> JsResult<WWittConverter> {
        Ok(WWittConverter { inner: WittMetricConverter::witt(p, q, None).map_err(je)? })
    }
    #[wasm_bindgen(js_name = wittToMetricVector)]
    pub fn witt_to_metric_vector(&self, v: &[f64]) -> JsResult<Vec<f64>> {
        Ok(self.inner.witt_to_metric_vector(&vecn(v)).map_err(je)?.as_slice().to_vec())
    }
    #[wasm_bindgen(js_name = metricToWittVector)]
    pub fn metric_to_witt_vector(&self, v: &[f64]) -> JsResult<Vec<f64>> {
        Ok(self.inner.metric_to_witt_vector(&vecn(v)).map_err(je)?.as_slice().to_vec())
    }
    #[wasm_bindgen(js_name = wittToMetricMatrix)]
    pub fn witt_to_metric_matrix(&self, m: &[f64], n: usize) -> JsResult<Vec<f64>> {
        Ok(rows(&self.inner.witt_to_metric_matrix(&mat(m, n, n)?).map_err(je)?))
    }
}
