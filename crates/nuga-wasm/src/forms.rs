//! WASM bindings for bilinear forms (Rust module `nuga::forms`).
use nuga::forms::PrincipalAxes;
use nuga::BilinearForm;
use wasm_bindgen::prelude::*;

use crate::{je, mat, rows, vecn, JsResult, WBivector, WSpace, WSpaceOutermorphism, WSubspace};

/// The form `b(x, y) = xᵀ B y` on a space.
#[wasm_bindgen]
pub struct WBilinearForm {
    pub(crate) inner: BilinearForm,
}
type Form = WBilinearForm;
fn form(b: nuga::Result<BilinearForm>) -> JsResult<Form> {
    Ok(WBilinearForm { inner: b.map_err(je)? })
}
#[wasm_bindgen]
impl WBilinearForm {
    #[wasm_bindgen(js_name = fromMatrix)]
    pub fn from_matrix(space: &WSpace, matrix: &[f64]) -> JsResult<Form> {
        let n = space.inner.dimensions();
        form(BilinearForm::from_matrix(&space.inner, &mat(matrix, n, n)?))
    }
    #[wasm_bindgen(js_name = fromMetric)]
    pub fn from_metric(space: &WSpace) -> JsResult<Form> {
        form(BilinearForm::from_metric(&space.inner))
    }
    #[wasm_bindgen(js_name = fromOperator)]
    pub fn from_operator(f: &WSpaceOutermorphism) -> JsResult<Form> {
        form(BilinearForm::from_operator(&f.inner))
    }
    #[wasm_bindgen(js_name = fromBivector)]
    pub fn from_bivector(b: &WBivector) -> JsResult<Form> {
        form(BilinearForm::from_bivector(&b.inner))
    }
    pub fn space(&self) -> WSpace {
        WSpace { inner: self.inner.space().clone() }
    }
    pub fn matrix(&self) -> Vec<f64> {
        rows(self.inner.matrix())
    }
    pub fn evaluate(&self, x: &[f64], y: &[f64]) -> JsResult<f64> {
        self.inner.evaluate(&vecn(x), &vecn(y)).map_err(je)
    }
    /// The values for all pairs of the columns of two matrices, which cross by rows.
    #[wasm_bindgen(js_name = evaluateMany)]
    pub fn evaluate_many(&self, x: &[f64], y: &[f64]) -> JsResult<Vec<f64>> {
        let n = self.inner.space().dimensions();
        Ok(rows(&self.inner.evaluate_many(&mat(x, n, x.len() / n)?, &mat(y, n, y.len() / n)?).map_err(je)?))
    }
    #[wasm_bindgen(js_name = evaluateBlades)]
    pub fn evaluate_blades(&self, x: &WSubspace, y: &WSubspace) -> JsResult<f64> {
        self.inner.evaluate_blades(&x.inner, &y.inner).map_err(je)
    }
    #[wasm_bindgen(js_name = compoundMatrix)]
    pub fn compound_matrix(&self, grade: usize) -> JsResult<Vec<f64>> {
        Ok(rows(&self.inner.compound_matrix(grade).map_err(je)?))
    }
    pub fn add(&self, other: &WBilinearForm) -> JsResult<Form> {
        form(self.inner.add(&other.inner))
    }
    pub fn times(&self, factor: f64) -> JsResult<Form> {
        form(self.inner.times(factor))
    }
    pub fn transpose(&self) -> JsResult<Form> {
        form(self.inner.transpose())
    }
    #[wasm_bindgen(js_name = symmetricPart)]
    pub fn symmetric_part(&self) -> JsResult<Form> {
        form(self.inner.symmetric_part())
    }
    #[wasm_bindgen(js_name = skewPart)]
    pub fn skew_part(&self) -> JsResult<Form> {
        form(self.inner.skew_part())
    }
    #[wasm_bindgen(js_name = isSymmetric)]
    pub fn is_symmetric(&self) -> bool {
        self.inner.is_symmetric()
    }
    #[wasm_bindgen(js_name = isSkew)]
    pub fn is_skew(&self) -> bool {
        self.inner.is_skew()
    }
    #[wasm_bindgen(js_name = isPositiveDefinite)]
    pub fn is_positive_definite(&self) -> bool {
        self.inner.is_positive_definite()
    }
    #[wasm_bindgen(js_name = isPositiveSemidefinite)]
    pub fn is_positive_semidefinite(&self) -> bool {
        self.inner.is_positive_semidefinite()
    }
    #[wasm_bindgen(js_name = isIndefinite)]
    pub fn is_indefinite(&self) -> bool {
        self.inner.is_indefinite()
    }
    #[wasm_bindgen(getter)]
    pub fn rank(&self) -> usize {
        self.inner.rank()
    }
    pub fn radical(&self) -> JsResult<WSubspace> {
        Ok(WSubspace { inner: self.inner.radical().map_err(je)? })
    }
    #[wasm_bindgen(js_name = orthogonalComplement)]
    pub fn orthogonal_complement(&self, subspace: &WSubspace) -> JsResult<WSubspace> {
        Ok(WSubspace { inner: self.inner.orthogonal_complement(&subspace.inner).map_err(je)? })
    }
    pub fn signature(&self) -> Vec<usize> {
        let (p, q, r) = self.inner.signature();
        vec![p, q, r]
    }
    #[wasm_bindgen(js_name = pullBack)]
    pub fn pull_back(&self, f: &WSpaceOutermorphism) -> JsResult<Form> {
        form(self.inner.pull_back(&f.inner))
    }
    #[wasm_bindgen(js_name = toOperator)]
    pub fn to_operator(&self) -> JsResult<WSpaceOutermorphism> {
        Ok(WSpaceOutermorphism { inner: self.inner.to_operator().map_err(je)? })
    }
    #[wasm_bindgen(js_name = toBivector)]
    pub fn to_bivector(&self) -> JsResult<WBivector> {
        Ok(WBivector { inner: self.inner.to_bivector().map_err(je)? })
    }
    #[wasm_bindgen(js_name = toQuadraticSpace)]
    pub fn to_quadratic_space(&self) -> JsResult<WSpace> {
        Ok(WSpace { inner: self.inner.to_quadratic_space().map_err(je)? })
    }
    #[wasm_bindgen(js_name = principalAxes)]
    pub fn principal_axes(&self) -> JsResult<WPrincipalAxes> {
        Ok(WPrincipalAxes { inner: self.inner.principal_axes(None).map_err(je)? })
    }
    #[wasm_bindgen(js_name = principalAxesRelativeTo)]
    pub fn principal_axes_relative_to(&self, second: &WBilinearForm) -> JsResult<WPrincipalAxes> {
        Ok(WPrincipalAxes { inner: self.inner.principal_axes(Some(&second.inner)).map_err(je)? })
    }
    #[wasm_bindgen(js_name = nearestPositive)]
    pub fn nearest_positive(&self, lower_limit: f64) -> JsResult<Form> {
        form(self.inner.nearest_positive(lower_limit, None))
    }
    #[wasm_bindgen(js_name = nearestPositiveRelativeTo)]
    pub fn nearest_positive_relative_to(&self, lower_limit: f64, second: &WBilinearForm) -> JsResult<Form> {
        form(self.inner.nearest_positive(lower_limit, Some(&second.inner)))
    }
}

/// The values and axes of a symmetric form.
#[wasm_bindgen]
pub struct WPrincipalAxes {
    inner: PrincipalAxes,
}
#[wasm_bindgen]
impl WPrincipalAxes {
    pub fn values(&self) -> Vec<f64> {
        self.inner.values.clone()
    }
    pub fn vectors(&self) -> Vec<f64> {
        rows(&self.inner.vectors)
    }
    /// The subspace of the axes `start, …, end - 1`.
    pub fn subspace(&self, start: usize, end: usize) -> JsResult<WSubspace> {
        Ok(WSubspace { inner: self.inner.subspace(start..end).map_err(je)? })
    }
    #[wasm_bindgen(js_name = withValues)]
    pub fn with_values(&self, values: &[f64]) -> JsResult<Form> {
        form(self.inner.with_values(values))
    }
}
