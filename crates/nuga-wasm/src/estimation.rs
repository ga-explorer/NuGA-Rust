//! WASM bindings for the fits of flats, round objects and transformations (Rust module `nuga::estimation`, NuGApy `nuga.estimation`).
//!
//! N points cross as a packed N×n array. A transformation comes back as a versor of the space of the fit.
use nuga::estimation::{fit_flat, fit_round, principal_subspace, TransformationFit, TransformationFitResult};
use nuga::geometry::{CGaGeometricSpace, PGaGeometricSpace};
use nuga::Mat;
use wasm_bindgen::prelude::*;

use crate::{je, JsResult, WCga, WPga, WSimilitude, WSubspace};

fn columns(data: &[f64], n: usize) -> JsResult<Mat> {
    if n == 0 || data.len() % n != 0 {
        return Err(JsError::new(&format!("ValueError: expected {n} numbers for each object")));
    }
    Ok(Mat::from_column_slice(n, data.len() / n, data))
}

/// A subspace, a flat or a round object that is closest to some points.
#[wasm_bindgen]
pub struct WObjectFit {
    center: Vec<f64>,
    attitude: nuga::Subspace,
    radius: f64,
    squared_error: f64,
}
#[wasm_bindgen]
impl WObjectFit {
    /// The subspace of a dimension through the origin.
    pub fn subspace(points: &[f64], n: usize, dimension: usize) -> JsResult<WObjectFit> {
        let f = principal_subspace(&columns(points, n)?, dimension).map_err(je)?;
        Ok(WObjectFit { center: vec![0.0; n], attitude: f.subspace, radius: 0.0, squared_error: f.squared_error })
    }
    pub fn flat(points: &[f64], n: usize, dimension: usize, weights: Option<Vec<f64>>) -> JsResult<WObjectFit> {
        let f = fit_flat(&columns(points, n)?, dimension, weights.as_deref()).map_err(je)?;
        Ok(WObjectFit { center: f.center.as_slice().to_vec(), attitude: f.attitude, radius: 0.0, squared_error: f.squared_error })
    }
    /// A circle has the dimension 2, and a sphere of the space the dimension 3.
    pub fn round(points: &[f64], n: usize, dimension: usize, weights: Option<Vec<f64>>) -> JsResult<WObjectFit> {
        let f = fit_round(&columns(points, n)?, dimension, weights.as_deref()).map_err(je)?;
        Ok(WObjectFit { center: f.center.as_slice().to_vec(), attitude: f.attitude, radius: f.radius, squared_error: f.squared_error })
    }
    pub fn center(&self) -> Vec<f64> {
        self.center.clone()
    }
    pub fn attitude(&self) -> WSubspace {
        WSubspace { inner: self.attitude.clone() }
    }
    #[wasm_bindgen(getter)]
    pub fn radius(&self) -> f64 {
        self.radius
    }
    #[wasm_bindgen(getter, js_name = squaredError)]
    pub fn squared_error(&self) -> f64 {
        self.squared_error
    }
}

enum Fit {
    Pga(TransformationFit<PGaGeometricSpace>),
    Cga(TransformationFit<CGaGeometricSpace>),
}
/// Finds the motion, similarity or conformal map that moves some objects to others.
#[wasm_bindgen]
pub struct WTransformationFit {
    inner: Fit,
    n: usize,
}
#[wasm_bindgen]
pub struct WTransformationFitResult {
    inner: TransformationFitResult,
}
#[wasm_bindgen]
impl WTransformationFitResult {
    pub fn transformation(&self) -> WSimilitude {
        WSimilitude { inner: self.inner.transformation.clone() }
    }
    pub fn residuals(&self) -> Vec<f64> {
        self.inner.residuals.as_slice().to_vec()
    }
    /// The root of the mean of the squared residuals.
    #[wasm_bindgen(getter)]
    pub fn error(&self) -> f64 {
        self.inner.error()
    }
    #[wasm_bindgen(getter, js_name = isConverged)]
    pub fn is_converged(&self) -> bool {
        self.inner.is_converged
    }
    #[wasm_bindgen(getter)]
    pub fn iterations(&self) -> usize {
        self.inner.iterations
    }
}
macro_rules! fit {
    ($self:ident, $f:ident => $e:expr) => {
        Ok(WTransformationFitResult {
            inner: match &$self.inner {
                Fit::Pga($f) => $e,
                Fit::Cga($f) => $e,
            }
            .map_err(je)?,
        })
    };
}
#[wasm_bindgen]
impl WTransformationFit {
    pub fn pga(space: &WPga, group: &str) -> JsResult<WTransformationFit> {
        let n = nuga::geometry::MotionModel::euclidean(&space.inner).dimensions();
        Ok(WTransformationFit { inner: Fit::Pga(TransformationFit::new(&space.inner, group.parse().map_err(je)?).map_err(je)?), n })
    }
    pub fn cga(space: &WCga, group: &str) -> JsResult<WTransformationFit> {
        let n = space.inner.euclidean_space_base().dimensions();
        Ok(WTransformationFit { inner: Fit::Cga(TransformationFit::new(&space.inner, group.parse().map_err(je)?).map_err(je)?), n })
    }
    pub fn points(&self, source: &[f64], target: &[f64], weights: Option<Vec<f64>>) -> JsResult<WTransformationFitResult> {
        let (x, y) = (columns(source, self.n)?, columns(target, self.n)?);
        fit!(self, f => f.points(&x, &y, weights.as_deref(), None))
    }
    #[wasm_bindgen(js_name = pointsToPlanes)]
    pub fn points_to_planes(&self, points: &[f64], plane_points: &[f64], normals: &[f64], weights: Option<Vec<f64>>) -> JsResult<WTransformationFitResult> {
        let (x, y, n) = (columns(points, self.n)?, columns(plane_points, self.n)?, columns(normals, self.n)?);
        fit!(self, f => f.points_to_planes(&x, &y, &n, weights.as_deref(), None))
    }
    pub fn lines(&self, points: &[f64], directions: &[f64], target_points: &[f64], target_directions: &[f64], direction_weight: f64) -> JsResult<WTransformationFitResult> {
        let (x, d, y, e) = (columns(points, self.n)?, columns(directions, self.n)?, columns(target_points, self.n)?, columns(target_directions, self.n)?);
        fit!(self, f => f.lines((&x, &d), (&y, &e), None, direction_weight, None))
    }
    pub fn planes(&self, points: &[f64], normals: &[f64], target_points: &[f64], target_normals: &[f64], normal_weight: f64) -> JsResult<WTransformationFitResult> {
        let (x, d, y, e) = (columns(points, self.n)?, columns(normals, self.n)?, columns(target_points, self.n)?, columns(target_normals, self.n)?);
        fit!(self, f => f.planes((&x, &d), (&y, &e), None, normal_weight, None))
    }
    pub fn spheres(&self, centers: &[f64], radii: &[f64], target_centers: &[f64], target_radii: &[f64]) -> JsResult<WTransformationFitResult> {
        let (x, y) = (columns(centers, self.n)?, columns(target_centers, self.n)?);
        fit!(self, f => f.spheres((&x, radii), (&y, target_radii), None, None))
    }
}
