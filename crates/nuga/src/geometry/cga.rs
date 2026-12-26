//! CGA encoder/decoder and versor builders (port of `geometry/canonical_cga.py` and
//! `geometry/witt_cga.py`).
//!
//! Python has one shared core class with two coordinate layouts as subclasses. Rust has one
//! type, [`CGaGeometricSpace`], whose `layout` field selects the overridden hooks:
//! * `Canonical`: basis `(e_1..e_n, e_+, e_-)`, `e_o = ½(e_- − e_+)`, `e_∞ = e_+ + e_-`;
//! * `Witt`: basis `(e_0 = e_o, e_1 = −e_∞, e_2..e_{n+1})`.
//! Method names, argument order and arithmetic order follow the Python code.
use std::sync::Arc;

use crate::error::{NugaError, Result};
use crate::kernels::utils::INV_SQRT2;
use crate::mat::{Mat, Vector};
use crate::spaces::Space;
use crate::tolerances::Tolerances;
use crate::{Similitude, Subspace};

use super::cga_components::CGaBladeComponents;
use super::rounds::{self, NullCoordinates};
use super::motions::EuclideanMotion;
use super::vectors::{DualQuaternion, PolarAngle, Quaternion};
use super::CGaBladeKind;

pub const DEFAULT_TOLERANCE: f64 = 1e-12;
const EO_INDEX: usize = 0;
const NEG_EI_INDEX: usize = 1;
const EUCLIDEAN_OFFSET: usize = 2;
const ORIGIN_WEIGHT_RELATIVE_TOLERANCE: f64 = 64.0 * 2.220446049250313e-16;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CgaLayout {
    Canonical,
    Witt,
}

fn value(m: impl Into<String>) -> NugaError {
    NugaError::Value(m.into())
}
fn runtime(m: impl Into<String>) -> NugaError {
    NugaError::Runtime(m.into())
}
fn norm(v: &[f64]) -> f64 {
    v.iter().map(|x| x * x).sum::<f64>().sqrt()
}
fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
fn sign_of(x: f64) -> f64 {
    if x > 0.0 { 1.0 } else if x < 0.0 { -1.0 } else { 0.0 }
}
fn set_col(m: &mut Mat, j: usize, col: &[f64]) {
    for (i, v) in col.iter().enumerate() {
        m[(i, j)] = *v;
    }
}

/// `(center, squared_radius)`.
#[derive(Debug, Clone)]
pub struct CenterAndSquaredRadius {
    pub center: Vector,
    pub squared_radius: f64,
}
/// `(weight, center)`.
#[derive(Debug, Clone)]
pub struct WeightAndCenter {
    pub weight: f64,
    pub center: Vector,
}

struct Inner {
    layout: CgaLayout,
    minkowski_space_base: Space,
    euclidean_space_base: Space,
    e_plus_index: usize,
    e_minus_index: usize,
    cga_eo_vector: Vector,
    cga_eo_neg_vector: Vector,
    cga_ei_neg_vector: Vector,
}

/// CGA over a Minkowski space of dimension n + 2 (canonical or Witt layout).
#[derive(Clone)]
pub struct CGaGeometricSpace(Arc<Inner>);

/// Canonical-layout constructors (`CanonicalCGaGeometricSpace`).
pub struct CanonicalCGaGeometricSpace;
impl CanonicalCGaGeometricSpace {
    pub fn create(n: usize) -> Result<CGaGeometricSpace> {
        CGaGeometricSpace::new(CgaLayout::Canonical, &Space::canonical_minkowski(n + 2)?, &Space::euclidean(n)?)
    }
    pub fn create_from_euclidean(e: &Space) -> Result<CGaGeometricSpace> {
        CGaGeometricSpace::new(CgaLayout::Canonical, &Space::canonical_minkowski(e.dimensions() + 2)?, e)
    }
    pub fn create_from_minkowski(m: &Space, e: Option<&Space>) -> Result<CGaGeometricSpace> {
        let e = match e { Some(e) => e.clone(), None => Space::euclidean(m.dimensions() - 2)? };
        CGaGeometricSpace::new(CgaLayout::Canonical, m, &e)
    }
}
/// Witt-layout constructors (`WittCGaGeometricSpace`).
pub struct WittCGaGeometricSpace;
impl WittCGaGeometricSpace {
    pub fn create(n: usize) -> Result<CGaGeometricSpace> {
        CGaGeometricSpace::new(CgaLayout::Witt, &Space::witt_minkowski(n + 2)?, &Space::euclidean(n)?)
    }
    pub fn create_from_euclidean(e: &Space) -> Result<CGaGeometricSpace> {
        CGaGeometricSpace::new(CgaLayout::Witt, &Space::witt_minkowski(e.dimensions() + 2)?, e)
    }
    pub fn create_from_minkowski(m: &Space, e: Option<&Space>) -> Result<CGaGeometricSpace> {
        let e = match e { Some(e) => e.clone(), None => Space::euclidean(m.dimensions() - 2)? };
        CGaGeometricSpace::new(CgaLayout::Witt, m, &e)
    }
}

impl CGaGeometricSpace {
    pub fn new(layout: CgaLayout, minkowski: &Space, euclidean: &Space) -> Result<Self> {
        let dim = minkowski.dimensions();
        match layout {
            CgaLayout::Canonical => {
                if !minkowski.is_minkowski() {
                    return Err(runtime("Quadratic space has a non-Minkowski signature."));
                }
                if dim < 2 || dim - 2 != euclidean.dimensions() {
                    return Err(runtime("Minkowski space dimensions must be Euclidean dimensions + 2."));
                }
                let mut ei = Vector::zeros(dim);
                ei[dim - 2] = 1.0;
                ei[dim - 1] = 1.0;
                let mut eo = Vector::zeros(dim);
                eo[dim - 2] = -0.5;
                eo[dim - 1] = 0.5;
                Ok(Self(Arc::new(Inner {
                    layout,
                    minkowski_space_base: minkowski.clone(),
                    euclidean_space_base: euclidean.clone(),
                    e_plus_index: dim - 2,
                    e_minus_index: dim - 1,
                    cga_eo_neg_vector: -&eo,
                    cga_eo_vector: eo,
                    cga_ei_neg_vector: -ei,
                })))
            }
            CgaLayout::Witt => {
                let (p, q) = match minkowski.witt_data() {
                    Some(w) => (w.p, w.q),
                    None => return Err(runtime("The Witt space must have signature (n + 1, 1) with n ≥ 1.")),
                };
                if q != 1 || p < 2 {
                    return Err(runtime("The Witt space must have signature (n + 1, 1) with n ≥ 1."));
                }
                if dim - 2 != euclidean.dimensions() {
                    return Err(runtime("Minkowski space dimensions must be Euclidean dimensions + 2."));
                }
                let mut eo = Vector::zeros(dim);
                eo[EO_INDEX] = 1.0;
                let mut ei_neg = Vector::zeros(dim);
                ei_neg[NEG_EI_INDEX] = 1.0;
                Ok(Self(Arc::new(Inner {
                    layout,
                    minkowski_space_base: minkowski.clone(),
                    euclidean_space_base: euclidean.clone(),
                    e_plus_index: 0,
                    e_minus_index: 0,
                    cga_eo_neg_vector: -&eo,
                    cga_eo_vector: eo,
                    cga_ei_neg_vector: ei_neg,
                })))
            }
        }
    }

    pub fn layout(&self) -> CgaLayout {
        self.0.layout
    }
    fn witt(&self) -> bool {
        self.0.layout == CgaLayout::Witt
    }
    pub fn minkowski_space_base(&self) -> &Space {
        &self.0.minkowski_space_base
    }
    pub fn euclidean_space_base(&self) -> &Space {
        &self.0.euclidean_space_base
    }
    pub fn tolerances(&self) -> Tolerances {
        self.0.minkowski_space_base.tolerances()
    }
    fn dim(&self) -> usize {
        self.0.minkowski_space_base.dimensions()
    }
    fn space(&self) -> &Space {
        &self.0.minkowski_space_base
    }
    fn n_euc(&self) -> usize {
        self.0.euclidean_space_base.dimensions()
    }
    pub fn repr(&self) -> String {
        match self.0.layout {
            CgaLayout::Canonical => format!("CanonicalCGaGeometricSpace(n={})", self.n_euc()),
            CgaLayout::Witt => format!("WittCGaGeometricSpace(n={})", self.n_euc()),
        }
    }

    fn check_len(&self, v: &[f64], n: usize, msg: String) -> Result<()> {
        if v.len() != n {
            return Err(value(msg));
        }
        Ok(())
    }
    fn check_point(&self, p: &[f64]) -> Result<()> {
        let n = self.dim() - 2;
        self.check_len(p, n, format!("Point dimension must be {} to match the Euclidean subspace of this Minkowski space.", n))
    }

    // ================================================================ layout hooks
    fn eo_coefficient(&self, v: &[f64]) -> f64 {
        if self.witt() { v[EO_INDEX] } else { v[self.0.e_minus_index] - v[self.0.e_plus_index] }
    }
    fn euclidean_coordinates(&self, v: &[f64]) -> Vec<f64> {
        let n = self.n_euc();
        if self.witt() { v[EUCLIDEAN_OFFSET..EUCLIDEAN_OFFSET + n].to_vec() } else { v[..n].to_vec() }
    }
    /// Witt: `[1, −½(|c|² − ρ²), c]`.
    fn write_conformal(col: &mut [f64], center: &[f64], squared_radius: f64) {
        let mut c_sq = 0.0;
        for (i, &ci) in center.iter().enumerate() {
            col[EUCLIDEAN_OFFSET + i] = ci;
            c_sq += ci * ci;
        }
        col[EO_INDEX] = 1.0;
        col[NEG_EI_INDEX] = -0.5 * (c_sq - squared_radius);
    }
    fn conformal_vector(&self, center: &[f64], squared_radius: f64) -> Vec<f64> {
        let mut v = vec![0.0; self.dim()];
        Self::write_conformal(&mut v, center, squared_radius);
        v
    }

    // ================================================================ basic blades
    /// The Euclidean rows of the basis, re-orthonormalised in the Euclidean metric.
    pub fn get_cga_euclidean_part(&self, b: &Subspace) -> Result<Subspace> {
        let e = self.euclidean_space_base();
        if b.subspace_dimensions() == 0 {
            return e.scalar(b.weight());
        }
        let n = self.n_euc();
        let off = if self.witt() { EUCLIDEAN_OFFSET } else { 0 };
        let basis = b.basis_matrix().rows(off, n).into_owned();
        e.subspace(&basis, b.weight(), false)
    }
    pub fn eo(&self, weight: f64) -> Result<Subspace> {
        let mut v = Vector::zeros(self.dim());
        if self.witt() {
            v[EO_INDEX] = 1.0;
        } else {
            let d = self.dim();
            v[d - 2] = -0.5;
            v[d - 1] = 0.5;
        }
        self.space().vector(&v, weight)
    }
    pub fn ei(&self, weight: f64) -> Result<Subspace> {
        let mut v = Vector::zeros(self.dim());
        if self.witt() {
            v[NEG_EI_INDEX] = -1.0;
        } else {
            let d = self.dim();
            v[d - 2] = 1.0;
            v[d - 1] = 1.0;
        }
        self.space().vector(&v, weight)
    }
    pub fn euclidean_pseudoscalar(&self, weight: f64) -> Result<Subspace> {
        let dim = self.dim();
        let n = dim - 2;
        let off = if self.witt() { EUCLIDEAN_OFFSET } else { 0 };
        let mut basis = Mat::zeros(dim, n);
        for i in 0..n {
            basis[(off + i, i)] = 1.0;
        }
        self.space().subspace(&basis, weight, true)
    }
    /// Embeds a Euclidean blade.
    pub fn euclidean_subspace(&self, direction: &Subspace, set_unit_weight: bool) -> Result<Subspace> {
        let be = direction.basis_matrix();
        let k = be.ncols();
        let w = if set_unit_weight { 1.0 } else { direction.weight() };
        if k == 0 {
            return self.space().scalar(w);
        }
        let off = if self.witt() { EUCLIDEAN_OFFSET } else { 0 };
        let mut m = Mat::zeros(self.dim(), k);
        m.view_mut((off, 0), (be.nrows(), k)).copy_from(be);
        self.space().subspace(&m, w, true)
    }
    /// The null vector p + e_o + ½|p|² e_∞.
    pub fn point(&self, p: &[f64], weight: f64) -> Result<Subspace> {
        self.check_point(p)?;
        let dim = self.dim();
        if self.witt() {
            return self.space().vector(&Vector::from_vec(self.conformal_vector(p, 0.0)), weight);
        }
        let n = dim - 2;
        let mut q = Vector::zeros(dim);
        let mut ns = 0.0;
        for i in 0..n {
            q[i] = p[i];
        }
        for i in 0..n {
            ns += p[i] * p[i];
        }
        q[dim - 2] = -0.5 + 0.5 * ns;
        q[dim - 1] = 0.5 + 0.5 * ns;
        self.space().vector(&q, weight)
    }
    /// π = n + δ e_∞.
    pub fn ipns_hyper_plane(&self, normal: &[f64], distance: f64, weight: f64) -> Result<Subspace> {
        let dim = self.dim();
        let n = dim - 2;
        self.check_len(normal, n, format!("Normal dimension must be {}.", n))?;
        if !distance.is_finite() {
            return Err(value("Distance must be finite."));
        }
        let mut v = vec![0.0; dim];
        self.write_ipns_plane(&mut v, normal, distance);
        self.space().vector(&Vector::from_vec(v), weight)
    }
    /// S = p + e_o + ½(|p|² + ρ²) e_∞.
    pub fn opns_round_seed(&self, p: &[f64], squared_radius: f64, weight: f64) -> Result<Subspace> {
        self.check_point(p)?;
        if self.witt() {
            return self.space().vector(&Vector::from_vec(self.conformal_vector(p, -squared_radius)), weight);
        }
        let dim = self.dim();
        let n = dim - 2;
        let mut v = Vector::zeros(dim);
        let mut p_sq = 0.0;
        for i in 0..n {
            v[i] = p[i];
        }
        for i in 0..n {
            p_sq += p[i] * p[i];
        }
        v[dim - 2] = 0.5 * (p_sq - 1.0) + 0.5 * squared_radius;
        v[dim - 1] = 0.5 * (p_sq + 1.0) + 0.5 * squared_radius;
        self.space().vector(&v, weight)
    }
    /// σ = c + e_o + ½(|c|² − ρ²) e_∞.
    pub fn ipns_hyper_sphere(&self, p: &[f64], squared_radius: f64, weight: f64) -> Result<Subspace> {
        self.check_point(p)?;
        if !squared_radius.is_finite() {
            return Err(value("Squared radius must be finite."));
        }
        let mut v = vec![0.0; self.dim()];
        self.write_ipns_sphere(&mut v, p, squared_radius);
        self.space().vector(&Vector::from_vec(v), weight)
    }

    // ================================================================ OPNS encoders
    /// E ∧ e_∞.
    pub fn opns_direction(&self, attitude: &Subspace, weight: f64) -> Result<Subspace> {
        let dim = self.dim();
        let n = dim - 2;
        let k = attitude.subspace_dimensions();
        let mut m = Mat::zeros(dim, k + 1);
        let a = attitude.basis_matrix();
        let off = if self.witt() { EUCLIDEAN_OFFSET } else { 0 };
        for c in 0..k {
            for r in 0..n {
                m[(off + r, c)] = a[(r, c)];
            }
        }
        if self.witt() {
            m[(NEG_EI_INDEX, k)] = 1.0;
            return self.space().subspace(&m, -weight * attitude.weight(), true);
        }
        m[(dim - 2, k)] = INV_SQRT2;
        m[(dim - 1, k)] = INV_SQRT2;
        self.space().subspace(&m, weight * attitude.weight() * 2f64.sqrt(), true)
    }
    pub fn opns_flat_from_points(&self, euclidean: &Space, points: &[Vector]) -> Result<Subspace> {
        let (att, center) = euclidean.get_affine_flat_attitude_center(points)?;
        self.opns_flat(center.as_slice(), &att, 1.0)
    }
    fn center_column(&self, c: &[f64], extra: f64) -> Vec<f64> {
        if self.witt() {
            return self.conformal_vector(c, -extra);
        }
        let dim = self.dim();
        let n = dim - 2;
        let mut col = vec![0.0; dim];
        let mut sq = 0.0;
        for i in 0..n {
            col[i] = c[i];
            sq += c[i] * c[i];
        }
        col[dim - 2] = 0.5 * (sq - 1.0) + 0.5 * extra;
        col[dim - 1] = 0.5 * (sq + 1.0) + 0.5 * extra;
        col
    }
    /// Columns a_i + (c·a_i) e_∞.
    fn translated_columns(&self, c: &[f64], a: &Mat) -> Mat {
        let dim = self.dim();
        let n = dim - 2;
        let k = a.ncols();
        let mut m = Mat::zeros(dim, k);
        for col in 0..k {
            let mut d = 0.0;
            for row in 0..n {
                let ai = a[(row, col)];
                if self.witt() {
                    m[(EUCLIDEAN_OFFSET + row, col)] = ai;
                } else {
                    m[(row, col)] = ai;
                }
                d += c[row] * ai;
            }
            if self.witt() {
                m[(EO_INDEX, col)] = 0.0;
                m[(NEG_EI_INDEX, col)] = -d;
            } else {
                m[(dim - 2, col)] = d;
                m[(dim - 1, col)] = d;
            }
        }
        m
    }
    fn check_center(&self, c: &[f64]) -> Result<()> {
        let n = self.dim() - 2;
        self.check_len(c, n, format!("expected a {}-vector, got {} entries", n, c.len()))
    }
    /// p ∧ E ∧ e_∞.
    pub fn opns_flat(&self, center: &[f64], attitude: &Subspace, weight: f64) -> Result<Subspace> {
        self.check_center(center)?;
        let dim = self.dim();
        let n = dim - 2;
        let k = attitude.subspace_dimensions();
        let mut m = Mat::zeros(dim, k + 2);
        let col0 = if self.witt() { self.conformal_vector(center, 0.0) } else { self.center_column(center, 0.0) };
        set_col(&mut m, 0, &col0);
        let off = if self.witt() { EUCLIDEAN_OFFSET } else { 0 };
        let a = attitude.basis_matrix();
        for c in 0..k {
            for r in 0..n {
                m[(off + r, c + 1)] = a[(r, c)];
            }
        }
        if self.witt() {
            m[(NEG_EI_INDEX, k + 1)] = -1.0;
        } else {
            m[(dim - 2, k + 1)] = 1.0;
            m[(dim - 1, k + 1)] = 1.0;
        }
        self.space().subspace(&m, attitude.weight() * weight, false)
    }
    /// p ∧ T_p[E].
    pub fn opns_tangent(&self, center: &[f64], attitude: &Subspace, weight: f64) -> Result<Subspace> {
        self.opns_round(center, attitude, 0.0, weight)
    }
    pub fn opns_real_round(&self, euclidean: &Space, points: &[Vector]) -> Result<Subspace> {
        let (att, center, r) = euclidean.get_subspace_sphere(points)?;
        self.opns_round(center.as_slice(), &att, r * r, 1.0)
    }
    pub fn opns_imaginary_round(&self, euclidean: &Space, points: &[Vector]) -> Result<Subspace> {
        let (att, center, r) = euclidean.get_subspace_sphere(points)?;
        self.opns_round(center.as_slice(), &att, -r * r, 1.0)
    }
    /// S ∧ T_c[E] with S = e_o + c + ½(|c|² + ρ²) e_∞.
    pub fn opns_round(&self, center: &[f64], attitude: &Subspace, squared_radius: f64, weight: f64) -> Result<Subspace> {
        self.check_center(center)?;
        // Euclidean squared norms of the coordinates of e_o and e_∞.
        let (origin, infinity) = if self.witt() { (1.0, 1.0) } else { (0.5, 2.0) };
        let (basis, factor) = rounds::create_basis(&Vector::from_column_slice(center), attitude.basis_matrix(), squared_radius, origin, infinity);
        self.space().subspace(&self.from_null_coordinates(&basis), factor * attitude.weight() * weight, true)
    }
    /// Columns `w·e_o + v + s·e_∞` in the coordinates of the model.
    pub(crate) fn from_null_coordinates(&self, c: &NullCoordinates) -> Mat {
        let (dim, k) = (self.dim(), c.weights.len());
        let mut m = Mat::zeros(dim, k);
        let offset = if self.witt() { EUCLIDEAN_OFFSET } else { 0 };
        m.rows_mut(offset, dim - 2).copy_from(&c.euclidean);
        for j in 0..k {
            let (w, s) = (c.weights[j], c.infinities[j]);
            if self.witt() {
                m[(EO_INDEX, j)] = w;
                m[(NEG_EI_INDEX, j)] = -s;
            } else {
                m[(dim - 2, j)] = s - 0.5 * w;
                m[(dim - 1, j)] = s + 0.5 * w;
            }
        }
        m
    }
    pub(crate) fn to_null_coordinates(&self, basis: &Mat) -> NullCoordinates {
        let (dim, k) = (self.dim(), basis.ncols());
        let offset = if self.witt() { EUCLIDEAN_OFFSET } else { 0 };
        let pair = |j: usize| {
            if self.witt() {
                return (basis[(EO_INDEX, j)], -basis[(NEG_EI_INDEX, j)]);
            }
            let (ep, em) = (basis[(dim - 2, j)], basis[(dim - 1, j)]);
            (em - ep, 0.5 * (em + ep))
        };
        NullCoordinates {
            euclidean: basis.rows(offset, dim - 2).into_owned(),
            weights: Vector::from_iterator(k, (0..k).map(|j| pair(j).0)),
            infinities: Vector::from_iterator(k, (0..k).map(|j| pair(j).1)),
        }
    }

    // ================================================================ IPNS encoders
    pub fn ipns_direction(&self, attitude: &Subspace, weight: f64) -> Result<Subspace> {
        let n = attitude.space_dimensions();
        let sign = if n % 2 == 1 { -1.0 } else { 1.0 };
        self.opns_direction(&attitude.ga_dual(sign)?, weight)
    }
    pub fn ipns_flat_from_points(&self, euclidean: &Space, points: &[Vector]) -> Result<Subspace> {
        let (att, center) = euclidean.get_affine_flat_attitude_center(points)?;
        self.ipns_flat(center.as_slice(), &att, 1.0)
    }
    /// Wedge of the IPNS hyperplanes a_i + (c·a_i) e_∞ over the dual attitude E*.
    pub fn ipns_flat(&self, center: &[f64], attitude: &Subspace, weight: f64) -> Result<Subspace> {
        let k = attitude.subspace_dimensions();
        let parity = if k % 2 == 0 { -1.0 } else { 1.0 };
        let star = attitude.ga_dual(parity)?;
        if star.subspace_dimensions() == 0 {
            return self.space().scalar(weight * star.weight());
        }
        self.check_center(center)?;
        let m = self.translated_columns(center, star.basis_matrix());
        self.space().subspace(&m, star.weight() * weight, false)
    }
    /// `IpnsFlat(signedDistance, normal, weight)`: only the first normal hyperplane is offset.
    pub fn ipns_flat_from_normal(&self, signed_distance: f64, normal: &Subspace, weight: f64) -> Result<Subspace> {
        let dim = self.dim();
        let n = dim - 2;
        let k = normal.subspace_dimensions();
        if k == 0 {
            return self.space().scalar(weight * normal.weight());
        }
        let off = if self.witt() { EUCLIDEAN_OFFSET } else { 0 };
        let mut m = Mat::zeros(dim, k);
        let b = normal.basis_matrix();
        for c in 0..k {
            for r in 0..n {
                m[(off + r, c)] = b[(r, c)];
            }
        }
        if self.witt() {
            m[(NEG_EI_INDEX, 0)] = -signed_distance;
        } else {
            m[(dim - 2, 0)] = signed_distance;
            m[(dim - 1, 0)] = signed_distance;
        }
        self.space().subspace(&m, normal.weight() * weight, false)
    }
    pub fn ipns_tangent(&self, point: &[f64], attitude: &Subspace, weight: f64) -> Result<Subspace> {
        self.opns_tangent(point, &attitude.ga_dual(-1.0)?, weight)
    }
    pub fn ipns_real_round(&self, euclidean: &Space, points: &[Vector]) -> Result<Subspace> {
        let (att, center, r) = euclidean.get_subspace_sphere(points)?;
        self.ipns_round(center.as_slice(), &att, r * r, 1.0)
    }
    pub fn ipns_imaginary_round(&self, euclidean: &Space, points: &[Vector]) -> Result<Subspace> {
        let (att, center, r) = euclidean.get_subspace_sphere(points)?;
        self.ipns_round(center.as_slice(), &att, -r * r, 1.0)
    }
    pub fn ipns_round(&self, center: &[f64], attitude: &Subspace, squared_radius: f64, weight: f64) -> Result<Subspace> {
        self.opns_round(center, &attitude.ga_dual(-1.0)?, -squared_radius, weight)
    }

    // ================================================================ musical isomorphism
    pub fn musical_isomorphism_matrix(&self) -> Mat {
        let dim = self.dim();
        let mut m = Mat::zeros(dim, dim);
        if self.witt() {
            m[(EO_INDEX, NEG_EI_INDEX)] = 1.0;
            m[(NEG_EI_INDEX, EO_INDEX)] = 1.0;
            for i in EUCLIDEAN_OFFSET..dim {
                m[(i, i)] = 1.0;
            }
            return m;
        }
        let n = dim - 2;
        for i in 0..n {
            m[(i, i)] = 1.0;
        }
        let (ep, em) = (n, n + 1);
        m[(ep, ep)] = 1.25;
        m[(em, ep)] = 0.75;
        m[(ep, em)] = -0.75;
        m[(em, em)] = -1.25;
        m
    }
    pub fn musical_isomorphism(&self) -> Result<Similitude> {
        let dim = self.dim();
        let mut normals = Mat::zeros(dim, 1);
        if self.witt() {
            normals[(EO_INDEX, 0)] = 1.0;
            normals[(NEG_EI_INDEX, 0)] = -1.0;
            return self.space().similitude(&normals, 1.0);
        }
        if self.space().is_euclidean() {
            return self.identity();
        }
        normals[(dim - 2, 0)] = 1.0;
        normals[(dim - 1, 0)] = 3.0;
        self.space().similitude(&normals, 1.0)
    }
    fn identity(&self) -> Result<Similitude> {
        self.space().similitude(&Mat::zeros(self.dim(), 0), 1.0)
    }

    /// The vectors e_o and e_∞.
    pub(crate) fn null_vectors(&self) -> (Vector, Vector) {
        (self.0.cga_eo_vector.clone(), -&self.0.cga_ei_neg_vector)
    }
    /// The map `x ↦ s R x + t` of a versor that keeps `e_∞` up to a factor.
    pub fn decode_motion(&self, similitude: &Similitude) -> Result<EuclideanMotion> {
        let n = self.n_euc();
        let s = similitude.get_similarity_matrix()?;
        let c = self.to_null_coordinates(&(&s * self.null_basis()));
        let w = c.weights[n];
        if c.euclidean.column(n + 1).norm() > self.tolerances().geometric * s.norm() {
            return Err(value("the versor does not map planes to planes, so it is not a Euclidean similarity"));
        }
        Ok(EuclideanMotion {
            rotation: c.euclidean.columns(0, n) * w.signum(),
            translation: c.euclidean.column(n) / w,
            scaling_factor: 1.0 / w.abs(),
        })
    }
    /// The columns `(e_1, …, e_n, e_o, e_∞)`.
    pub(crate) fn null_basis(&self) -> Mat {
        let n = self.n_euc();
        let mut c = NullCoordinates { euclidean: Mat::zeros(n, n + 2), weights: Vector::zeros(n + 2), infinities: Vector::zeros(n + 2) };
        c.euclidean.view_mut((0, 0), (n, n)).fill_with_identity();
        c.weights[n] = 1.0;
        c.infinities[n + 1] = 1.0;
        self.from_null_coordinates(&c)
    }

    // ================================================================ column writers
    fn write_ipns_sphere(&self, col: &mut [f64], center: &[f64], radius_squared: f64) {
        if self.witt() {
            Self::write_conformal(col, center, radius_squared);
            return;
        }
        let dim = self.dim();
        let mut c_sq = 0.0;
        for i in 0..center.len() {
            col[i] = center[i];
            c_sq += center[i] * center[i];
        }
        let e_inf = 0.5 * (c_sq - radius_squared);
        col[dim - 2] = e_inf - 0.5;
        col[dim - 1] = e_inf + 0.5;
    }
    fn write_ipns_plane(&self, col: &mut [f64], normal: &[f64], distance: f64) {
        if self.witt() {
            col[EO_INDEX] = 0.0;
            col[NEG_EI_INDEX] = -distance;
            for i in 0..normal.len() {
                col[EUCLIDEAN_OFFSET + i] = normal[i];
            }
            return;
        }
        let dim = self.dim();
        for i in 0..normal.len() {
            col[i] = normal[i];
        }
        col[dim - 2] = distance;
        col[dim - 1] = distance;
    }
    #[allow(clippy::too_many_arguments)]
    fn write_rotation_pair(&self, m: &mut Mat, j: usize, u: &[f64], v: &[f64], cos_half: f64, sin_half: f64, pivot: &[f64]) {
        let dim = self.dim();
        let n = u.len();
        let has_pivot = !pivot.is_empty();
        let off = if self.witt() { EUCLIDEAN_OFFSET } else { 0 };
        let (mut m_dot, mut u_dot) = (0.0, 0.0);
        for i in 0..n {
            let ui = u[i];
            let mi = cos_half * ui + sin_half * v[i];
            m[(off + i, j)] = mi;
            m[(off + i, j + 1)] = ui;
            if has_pivot {
                m_dot += mi * pivot[i];
                u_dot += ui * pivot[i];
            }
        }
        if self.witt() {
            m[(EO_INDEX, j)] = 0.0;
            m[(NEG_EI_INDEX, j)] = -m_dot;
            m[(EO_INDEX, j + 1)] = 0.0;
            m[(NEG_EI_INDEX, j + 1)] = -u_dot;
        } else {
            m[(dim - 2, j)] = m_dot;
            m[(dim - 1, j)] = m_dot;
            m[(dim - 2, j + 1)] = u_dot;
            m[(dim - 1, j + 1)] = u_dot;
        }
    }
    #[allow(clippy::too_many_arguments)]
    fn write_rotation_pair_3d(&self, m: &mut Mat, j: usize, u: &[f64; 3], v: &[f64; 3], cos_half: f64, sin_half: f64, u_dot_pivot: f64, v_dot_pivot: f64) {
        let dim = self.dim();
        let off = if self.witt() { EUCLIDEAN_OFFSET } else { 0 };
        for i in 0..3 {
            m[(off + i, j)] = cos_half * u[i] + sin_half * v[i];
            m[(off + i, j + 1)] = u[i];
        }
        let m_dot = cos_half * u_dot_pivot + sin_half * v_dot_pivot;
        if self.witt() {
            m[(EO_INDEX, j)] = 0.0;
            m[(NEG_EI_INDEX, j)] = -m_dot;
            m[(EO_INDEX, j + 1)] = 0.0;
            m[(NEG_EI_INDEX, j + 1)] = -u_dot_pivot;
        } else {
            m[(dim - 2, j)] = m_dot;
            m[(dim - 1, j)] = m_dot;
            m[(dim - 2, j + 1)] = u_dot_pivot;
            m[(dim - 1, j + 1)] = u_dot_pivot;
        }
    }
    fn write_translation_pair(&self, m: &mut Mat, j: usize, unit_direction: &[f64], distance: f64) {
        let dim = self.dim();
        if self.witt() {
            let mut c0 = vec![0.0; dim];
            let mut c1 = vec![0.0; dim];
            self.write_ipns_plane(&mut c0, unit_direction, 0.0);
            self.write_ipns_plane(&mut c1, unit_direction, -0.5 * distance);
            set_col(m, j, &c0);
            set_col(m, j + 1, &c1);
            return;
        }
        for i in 0..unit_direction.len() {
            m[(i, j)] = unit_direction[i];
            m[(i, j + 1)] = unit_direction[i];
        }
        m[(dim - 2, j)] = 0.0;
        m[(dim - 1, j)] = 0.0;
        m[(dim - 2, j + 1)] = -0.5 * distance;
        m[(dim - 1, j + 1)] = -0.5 * distance;
    }
    /// Two concentric spheres of squared radius `scale·ρ²` and `ρ²` (applied first), with `ρ² = 1 + |c|²`.
    ///
    /// Every ρ gives the same versor. A small sphere far from the origin is nearly a null vector and loses digits, and this ρ keeps the
    /// Euclidean size of the normals close to their metric size.
    fn write_dilation_pair(&self, m: &mut Mat, j: usize, center: &[f64], scale: f64) {
        let dim = self.dim();
        let mut c0 = vec![0.0; dim];
        let mut c1 = vec![0.0; dim];
        let rho_sq = 1.0 + center.iter().map(|x| x * x).sum::<f64>();
        self.write_ipns_sphere(&mut c0, center, scale * rho_sq);
        self.write_ipns_sphere(&mut c1, center, rho_sq);
        set_col(m, j, &c0);
        set_col(m, j + 1, &c1);
    }
    /// Together the versor o ∧ ∞ (x ↦ −x).
    fn write_origin_reflection_pair(&self, m: &mut Mat, j: usize) {
        let dim = self.dim();
        if self.witt() {
            m[(EO_INDEX, j)] = 1.0;
            m[(NEG_EI_INDEX, j)] = 1.0;
            m[(EO_INDEX, j + 1)] = 1.0;
            m[(NEG_EI_INDEX, j + 1)] = -1.0;
        } else {
            m[(dim - 2, j)] = 1.0;
            m[(dim - 1, j + 1)] = 1.0;
        }
    }
    fn minkowski_inner(&self, x: &[f64], y: &[f64]) -> f64 {
        let dim = self.dim();
        if self.witt() {
            let mut s = x[EO_INDEX] * y[NEG_EI_INDEX] + x[NEG_EI_INDEX] * y[EO_INDEX];
            for i in EUCLIDEAN_OFFSET..dim {
                s += x[i] * y[i];
            }
            return s;
        }
        let mut s = 0.0;
        for i in 0..dim - 1 {
            s += x[i] * y[i];
        }
        s - x[dim - 1] * y[dim - 1]
    }
    fn get_axis_frame_3d(&self, a: &[f64]) -> Result<([f64; 3], [f64; 3], [f64; 3])> {
        if a.len() != 3 {
            return Err(value(format!("expected a 3-vector, got {} entries", a.len())));
        }
        let an = dot(a, a).sqrt();
        if !(an > self.tolerances().zero) {
            return Err(value("Axis direction cannot be zero."));
        }
        let d = [a[0] / an, a[1] / an, a[2] / an];
        let mut u = if d[0].abs() < d[1].abs() {
            if d[0].abs() < d[2].abs() { [0.0, -d[2], d[1]] } else { [-d[1], d[0], 0.0] }
        } else if d[1].abs() < d[2].abs() {
            [d[2], 0.0, -d[0]]
        } else {
            [-d[1], d[0], 0.0]
        };
        let un = dot(&u, &u).sqrt();
        u = [u[0] / un, u[1] / un, u[2] / un];
        let v = [d[1] * u[2] - d[2] * u[1], d[2] * u[0] - d[0] * u[2], d[0] * u[1] - d[1] * u[0]];
        Ok((d, u, v))
    }
    fn sim(&self, normals: &Mat) -> Result<Similitude> {
        Similitude::new(self.space(), normals, 1.0)
    }
    fn check_dim(&self, n_required: usize, message: &str) -> Result<()> {
        if self.dim() - 2 != n_required {
            return Err(runtime(message));
        }
        Ok(())
    }

    // ================================================================ versors
    pub fn translation(&self, a: &[f64]) -> Result<Similitude> {
        let dim = self.dim();
        let n = dim - 2;
        self.check_len(a, n, format!("Translation vector must have dimension {}.", n))?;
        let an = norm(a);
        if an < self.tolerances().geometric {
            return self.identity();
        }
        let mut normals = Mat::zeros(dim, 2);
        if self.witt() {
            let direction: Vec<f64> = (0..n).map(|i| a[i] / an).collect();
            self.write_translation_pair(&mut normals, 0, &direction, an);
            return self.space().similitude(&normals, 1.0);
        }
        for k in 0..n {
            let u = a[k] / an;
            normals[(k, 0)] = u;
            normals[(k, 1)] = u;
        }
        normals[(n, 1)] = -0.5 * an;
        normals[(n + 1, 1)] = -0.5 * an;
        self.space().similitude(&normals, 1.0)
    }
    /// Special conformal transformation K_v = 1 − v e_o.
    pub fn transversion(&self, a: &[f64]) -> Result<Similitude> {
        let dim = self.dim();
        let n = dim - 2;
        self.check_len(a, n, format!("Transversion vector must have dimension {}.", n))?;
        let vn = norm(a);
        if vn < self.tolerances().geometric {
            return self.identity();
        }
        let mut normals = Mat::zeros(dim, 2);
        let off = if self.witt() { EUCLIDEAN_OFFSET } else { 0 };
        for k in 0..n {
            let u = a[k] / vn;
            normals[(off + k, 0)] = u;
            normals[(off + k, 1)] = u;
        }
        if self.witt() {
            normals[(EO_INDEX, 1)] = -vn;
        } else {
            normals[(n, 1)] = 0.5 * vn;
            normals[(n + 1, 1)] = -0.5 * vn;
        }
        self.space().similitude(&normals, 1.0)
    }
    /// Scaling about the origin (`center = None`) or about `center`.
    pub fn scaling(&self, center: Option<&[f64]>, s: f64) -> Result<Similitude> {
        let dim = self.dim();
        let n = dim - 2;
        if !(s > 0.0) || !s.is_finite() {
            return Err(value("Scale must be positive and finite."));
        }
        if let Some(c) = center {
            self.check_len(c, n, format!("Center dimension must match the Euclidean base space ({}).", n))?;
        }
        if (s - 1.0).abs() < self.tolerances().geometric {
            return self.identity();
        }
        let mut normals = Mat::zeros(dim, 2);
        self.write_dilation_pair(&mut normals, 0, center.unwrap_or(&vec![0.0; n]), s);
        self.space().similitude(&normals, 1.0)
    }
    /// Embeds x ↦ s R x.
    pub fn euclidean_similitude(&self, versor: &Similitude) -> Result<Similitude> {
        let dim = self.dim();
        let ne = versor.reflection_vectors_matrix();
        let (n_euclid, k) = ne.shape();
        if n_euclid != dim - 2 {
            return Err(value(format!(
                "Euclidean versor dimensions ({}) do not match the Euclidean subspace dimensions of this CGA space ({}).",
                n_euclid,
                dim - 2
            )));
        }
        let scale = versor.scaling_factor();
        if scale == 0.0 {
            return Err(value("A similitude with zero scale has no conformal embedding."));
        }
        let abs_scale = scale.abs();
        let needs_dilation = (abs_scale - 1.0).abs() > self.tolerances().geometric;
        let needs_inversion = scale < 0.0;
        let cc = k + if needs_dilation { 2 } else { 0 } + if needs_inversion { 2 } else { 0 };
        if cc == 0 {
            return self.identity();
        }
        let mut m = Mat::zeros(dim, cc);
        let off = if self.witt() { EUCLIDEAN_OFFSET } else { 0 };
        m.view_mut((off, 0), (n_euclid, k)).copy_from(ne);
        let mut j = k;
        if needs_dilation {
            self.write_dilation_pair(&mut m, j, &[], abs_scale);
            j += 2;
        }
        if needs_inversion {
            self.write_origin_reflection_pair(&mut m, j);
        }
        if self.witt() { self.space().similitude(&m, 1.0) } else { self.sim(&m) }
    }
    pub fn euclidean_rotation(&self, r: &Mat) -> Result<Similitude> {
        let dim = self.dim();
        let n = dim - 2;
        if r.shape() != (n, n) {
            return Err(value("Rotation matrix must match Euclidean dimensions."));
        }
        let mut m = Mat::zeros(dim, dim);
        if self.witt() {
            m[(EO_INDEX, EO_INDEX)] = 1.0;
            m[(NEG_EI_INDEX, NEG_EI_INDEX)] = 1.0;
            m.view_mut((EUCLIDEAN_OFFSET, EUCLIDEAN_OFFSET), (n, n)).copy_from(r);
        } else {
            m.view_mut((0, 0), (n, n)).copy_from(r);
            m[(n, n)] = 1.0;
            m[(n + 1, n + 1)] = 1.0;
        }
        self.space().similitude_from_isometry_matrix(&m, 1.0)
    }
    pub fn origin_hyper_plane_reflection(&self, normal: &[f64]) -> Result<Similitude> {
        let dim = self.dim();
        let n = dim - 2;
        self.check_len(normal, n, format!("Normal dimension must be {}.", n))?;
        let mut m = Mat::zeros(dim, 1);
        if self.witt() {
            let mut c = vec![0.0; dim];
            self.write_ipns_plane(&mut c, normal, 0.0);
            set_col(&mut m, 0, &c);
            return self.space().similitude(&m, 1.0);
        }
        for i in 0..n {
            m[(i, 0)] = normal[i];
        }
        self.sim(&m)
    }
    pub fn spherical_inversion(&self, center: &[f64], squared_radius: f64) -> Result<Similitude> {
        self.sim(self.ipns_hyper_sphere(center, squared_radius, 1.0)?.basis_matrix())
    }
    pub fn origin_reflection(&self) -> Result<Similitude> {
        let mut m = Mat::zeros(self.dim(), 2);
        self.write_origin_reflection_pair(&mut m, 0);
        if self.witt() { self.space().similitude(&m, 1.0) } else { self.sim(&m) }
    }
    pub fn circle_reflection(&self, sphere_center: &[f64], sphere_squared_radius: f64, plane: &Subspace, plane_origin_distance: f64) -> Result<Similitude> {
        let dim = self.dim();
        let n = dim - 2;
        self.check_len(sphere_center, n, format!("Center dimension must be {}.", n))?;
        let unit_normal = self.get_plane_unit_normal(plane)?;
        let mut m = Mat::zeros(dim, 2);
        let mut c0 = vec![0.0; dim];
        let mut c1 = vec![0.0; dim];
        self.write_ipns_sphere(&mut c0, sphere_center, sphere_squared_radius);
        self.write_ipns_plane(&mut c1, &unit_normal, plane_origin_distance);
        set_col(&mut m, 0, &c0);
        set_col(&mut m, 1, &c1);
        self.sim(&m)
    }
    /// x ↦ s R(x) + t; R rotates in the plane of the 2-blade about the flat through δ u.
    pub fn scaled_rigid_body_motion(&self, scaling_factor: f64, t: &[f64], plane: &Subspace, plane_origin_distance: f64, angle: PolarAngle) -> Result<Similitude> {
        let dim = self.dim();
        let n = dim - 2;
        if !(scaling_factor > 0.0) || !scaling_factor.is_finite() {
            return Err(value("Scaling factor must be positive and finite."));
        }
        self.check_len(t, n, format!("Translation dimension must be {}.", n))?;
        if !plane_origin_distance.is_finite() {
            return Err(value("Rotation center distance must be finite."));
        }
        let geo = self.tolerances().geometric;
        let tn = norm(t);
        let needs_scale = (scaling_factor - 1.0).abs() > geo;
        let needs_translation = tn > geo;
        let needs_rotation = angle.radians_value.abs() > geo && plane.weight() != 0.0;
        if needs_rotation {
            if plane.subspace_dimensions() != 2 {
                return Err(value("The rotation plane must be a grade-2 subspace."));
            }
            if plane.space_dimensions() != n {
                return Err(value(format!("Rotation plane ambient dimension must be {}.", n)));
            }
        }
        let cc = 2 * (needs_translation as usize + needs_scale as usize + needs_rotation as usize);
        if cc == 0 {
            return self.identity();
        }
        let mut m = Mat::zeros(dim, cc);
        let mut j = 0;
        if needs_translation {
            let dir: Vec<f64> = t.iter().map(|x| x / tn).collect();
            self.write_translation_pair(&mut m, j, &dir, tn);
            j += 2;
        }
        if needs_scale {
            self.write_dilation_pair(&mut m, j, &[], scaling_factor);
            j += 2;
        }
        if needs_rotation {
            let u = plane.basis_vector(0);
            let v = plane.basis_vector(1);
            let (c, mut s) = angle.half_polar_angle();
            s *= sign_of(plane.weight());
            let pivot: Vec<f64> = u.iter().map(|x| plane_origin_distance * x).collect();
            self.write_rotation_pair(&mut m, j, u.as_slice(), v.as_slice(), c, s, &pivot);
        }
        self.sim(&m)
    }
    /// Hyperbolic map with fixed points `a` (source) and `b` (sink).
    pub fn loxodromic_transformation(&self, a: &[f64], b: &[f64], factor: f64) -> Result<Similitude> {
        let dim = self.dim();
        let n = dim - 2;
        if a.len() != n || b.len() != n {
            return Err(value(format!("Points must have dimension {}.", n)));
        }
        if !factor.is_finite() {
            return Err(value("Factor must be finite."));
        }
        let (mut a_sq, mut b_sq, mut ab_sq) = (0.0, 0.0, 0.0);
        for i in 0..n {
            a_sq += a[i] * a[i];
            b_sq += b[i] * b[i];
            let d = a[i] - b[i];
            ab_sq += d * d;
        }
        let geo = self.tolerances().geometric;
        if !(ab_sq.sqrt() > geo * 1f64.max(a_sq.max(b_sq).sqrt())) {
            return Err(value("Source and sink points must be distinct."));
        }
        if factor.abs() <= geo {
            return self.identity();
        }
        let alpha = (-0.5 * factor).exp();
        let beta = (0.5 * factor).exp();
        let mut m = Mat::zeros(dim, 2);
        if self.witt() {
            m[(EO_INDEX, 0)] = alpha - beta;
            m[(NEG_EI_INDEX, 0)] = -0.5 * (alpha * a_sq - beta * b_sq);
            m[(EO_INDEX, 1)] = 0.0;
            m[(NEG_EI_INDEX, 1)] = -0.5 * (a_sq - b_sq);
            for i in 0..n {
                m[(EUCLIDEAN_OFFSET + i, 0)] = alpha * a[i] - beta * b[i];
                m[(EUCLIDEAN_OFFSET + i, 1)] = a[i] - b[i];
            }
            return self.space().similitude(&m, 1.0);
        }
        for i in 0..n {
            m[(i, 0)] = alpha * a[i] - beta * b[i];
            m[(i, 1)] = a[i] - b[i];
        }
        m[(dim - 2, 0)] = alpha * (-0.5 + 0.5 * a_sq) - beta * (-0.5 + 0.5 * b_sq);
        m[(dim - 1, 0)] = alpha * (0.5 + 0.5 * a_sq) - beta * (0.5 + 0.5 * b_sq);
        m[(dim - 2, 1)] = 0.5 * (a_sq - b_sq);
        m[(dim - 1, 1)] = 0.5 * (a_sq - b_sq);
        self.sim(&m)
    }
    /// The second loxodromic overload: x ↦ s x + d ŵ.
    pub fn loxodromic_dilation_translation(&self, w: &[f64], translation_dist: f64, scaling_factor: f64) -> Result<Similitude> {
        let dim = self.dim();
        let n = dim - 2;
        self.check_len(w, n, format!("Direction dimension must be {}.", n))?;
        if !(scaling_factor > 0.0) || !scaling_factor.is_finite() {
            return Err(value("Scaling factor must be positive and finite."));
        }
        if !translation_dist.is_finite() {
            return Err(value("Translation distance must be finite."));
        }
        let geo = self.tolerances().geometric;
        let needs_translation = translation_dist.abs() > geo;
        let needs_scale = (scaling_factor - 1.0).abs() > geo;
        let mut direction = vec![0.0; n];
        if needs_translation {
            let dn = norm(w);
            if !(dn > self.tolerances().zero) {
                return Err(value("Translation direction cannot be zero."));
            }
            direction = w.iter().map(|x| x / dn).collect();
        }
        let cc = 2 * (needs_translation as usize + needs_scale as usize);
        if cc == 0 {
            return self.identity();
        }
        let mut m = Mat::zeros(dim, cc);
        let mut j = 0;
        if needs_translation {
            self.write_translation_pair(&mut m, j, &direction, translation_dist);
            j += 2;
        }
        if needs_scale {
            self.write_dilation_pair(&mut m, j, &[], scaling_factor);
        }
        self.sim(&m)
    }
    /// Circular rotation about the circle sphere ∩ plane.
    pub fn circular_rotation(&self, sphere_center: &[f64], sphere_squared_radius: f64, plane: &Subspace, plane_distance: f64, angle: PolarAngle) -> Result<Similitude> {
        let dim = self.dim();
        let n = dim - 2;
        self.check_len(sphere_center, n, format!("Center dimension must be {}.", n))?;
        let mut sphere = vec![0.0; dim];
        self.write_ipns_sphere(&mut sphere, sphere_center, sphere_squared_radius);
        let mut pl = vec![0.0; dim];
        self.write_ipns_plane(&mut pl, &self.get_plane_unit_normal(plane)?, plane_distance);
        self.circular_rotation_core(sphere, pl, angle)
    }
    /// The circle of `radius` about `center` in the plane through the centre with this normal.
    pub fn circular_rotation_about_center(&self, center: &[f64], radius: f64, normal: &[f64], angle: PolarAngle) -> Result<Similitude> {
        let dim = self.dim();
        let n = dim - 2;
        if center.len() != n || normal.len() != n {
            return Err(value(format!("Center and normal must have dimension {}.", n)));
        }
        if !(radius.abs() > self.tolerances().zero) || !radius.is_finite() {
            return Err(value("Radius must be non-zero and finite."));
        }
        let nn = norm(normal);
        if !(nn > self.tolerances().zero) {
            return Err(value("Plane normal cannot be zero."));
        }
        let mut unit = vec![0.0; n];
        let mut distance = 0.0;
        for i in 0..n {
            unit[i] = normal[i] / nn;
            distance += unit[i] * center[i];
        }
        let mut sphere = vec![0.0; dim];
        self.write_ipns_sphere(&mut sphere, center, radius * radius);
        let mut pl = vec![0.0; dim];
        self.write_ipns_plane(&mut pl, &unit, distance);
        self.circular_rotation_core(sphere, pl, angle)
    }
    fn circular_rotation_core(&self, sphere: Vec<f64>, plane: Vec<f64>, angle: PolarAngle) -> Result<Similitude> {
        let dim = self.dim();
        let sphere_sq = self.minkowski_inner(&sphere, &sphere);
        if !(sphere_sq > self.tolerances().zero) {
            return Err(value("Circular rotation requires a real sphere (positive squared radius)."));
        }
        let f = 1.0 / sphere_sq.sqrt();
        let sphere: Vec<f64> = sphere.iter().map(|x| x * f).collect();
        let overlap = self.minkowski_inner(&plane, &sphere);
        let plane: Vec<f64> = plane.iter().zip(&sphere).map(|(p, s)| p - overlap * s).collect();
        let plane_sq = self.minkowski_inner(&plane, &plane);
        if !(plane_sq > self.tolerances().geometric) {
            return Err(value("The plane does not intersect the sphere in a real circle."));
        }
        let f = 1.0 / plane_sq.sqrt();
        let plane: Vec<f64> = plane.iter().map(|x| x * f).collect();
        if angle.radians_value.abs() < self.tolerances().geometric {
            return self.identity();
        }
        let (c, s) = angle.half_polar_angle();
        let mut m = Mat::zeros(dim, 2);
        for i in 0..dim {
            m[(i, 0)] = c * sphere[i] + s * plane[i];
            m[(i, 1)] = sphere[i];
        }
        self.sim(&m)
    }
    pub fn hyper_plane_reflection(&self, normal: &[f64], origin_distance: f64) -> Result<Similitude> {
        let dim = self.dim();
        let n = dim - 2;
        self.check_len(normal, n, format!("Normal dimension must be {}.", n))?;
        let mut m = Mat::zeros(dim, 1);
        if self.witt() {
            let mut c = vec![0.0; dim];
            self.write_ipns_plane(&mut c, normal, origin_distance);
            set_col(&mut m, 0, &c);
            return self.space().similitude(&m, 1.0);
        }
        for i in 0..n {
            m[(i, 0)] = normal[i];
        }
        m[(dim - 2, 0)] = origin_distance;
        m[(dim - 1, 0)] = origin_distance;
        self.sim(&m)
    }
    pub fn point_reflection(&self, p: &[f64]) -> Result<Similitude> {
        let dim = self.dim();
        let n = dim - 2;
        self.check_len(p, n, format!("Point dimension must be {}.", n))?;
        let mut m = Mat::zeros(dim, n);
        for i in 0..n {
            if self.witt() {
                m[(EUCLIDEAN_OFFSET + i, i)] = 1.0;
                m[(NEG_EI_INDEX, i)] = -p[i];
            } else {
                m[(i, i)] = 1.0;
                m[(dim - 2, i)] = p[i];
                m[(dim - 1, i)] = p[i];
            }
        }
        if self.witt() { self.space().similitude(&m, 1.0) } else { self.sim(&m) }
    }
    pub fn translation_from_points(&self, from: &[f64], to: &[f64]) -> Result<Similitude> {
        let n = self.dim() - 2;
        if from.len() != n || to.len() != n {
            return Err(value(format!("Points must have dimension {}.", n)));
        }
        let d: Vec<f64> = (0..n).map(|i| to[i] - from[i]).collect();
        self.translation(&d)
    }
    /// Rotation in the plane of a 2-blade.
    pub fn euclidean_rotation_from_plane_angle(&self, plane: &Subspace, angle: PolarAngle) -> Result<Similitude> {
        let dim = self.dim();
        let n = dim - 2;
        if plane.subspace_dimensions() != 2 {
            return Err(value("The subspace must be a 2D plane (grade 2)."));
        }
        if plane.space_dimensions() != n {
            return Err(value(format!("Plane ambient dimension must be {}.", n)));
        }
        let sign = sign_of(plane.weight());
        if sign == 0.0 || angle.radians_value.abs() < self.tolerances().geometric {
            return self.identity();
        }
        let u = plane.basis_vector(0);
        let v = plane.basis_vector(1);
        let (c, mut s) = angle.half_polar_angle();
        s *= sign;
        let mut m = Mat::zeros(dim, 2);
        self.write_rotation_pair(&mut m, 0, u.as_slice(), v.as_slice(), c, s, &[]);
        self.sim(&m)
    }
    /// Rotation turning u towards v.
    pub fn euclidean_rotation_from_vectors(&self, u: &[f64], v: &[f64], angle: PolarAngle) -> Result<Similitude> {
        let dim = self.dim();
        let n = dim - 2;
        if u.len() != n || v.len() != n {
            return Err(value(format!("Vectors must have dimension {}.", n)));
        }
        if angle.radians_value.abs() < self.tolerances().geometric {
            return self.identity();
        }
        let un = norm(u);
        if !(un > self.tolerances().zero) {
            return Err(value("Vectors must span a 2D plane."));
        }
        let mut uh = vec![0.0; n];
        let mut vh = vec![0.0; n];
        let mut d = 0.0;
        for i in 0..n {
            uh[i] = u[i] / un;
            d += uh[i] * v[i];
        }
        let mut v_sq = 0.0;
        for i in 0..n {
            vh[i] = v[i] - d * uh[i];
            v_sq += vh[i] * vh[i];
        }
        let vn = v_sq.sqrt();
        if !(vn > self.tolerances().geometric * 1f64.max(norm(v))) {
            return Err(value("Vectors must span a 2D plane."));
        }
        let vh: Vec<f64> = vh.iter().map(|x| x / vn).collect();
        let (c, s) = angle.half_polar_angle();
        let mut m = Mat::zeros(dim, 2);
        self.write_rotation_pair(&mut m, 0, &uh, &vh, c, s, &[]);
        self.sim(&m)
    }
    pub fn euclidean_rotation_2d(&self, angle: PolarAngle) -> Result<Similitude> {
        self.check_dim(2, "This method is only valid for 2D Euclidean spaces.")?;
        if angle.radians_value.abs() < self.tolerances().geometric {
            return self.identity();
        }
        let (c, s) = angle.half_polar_angle();
        let mut m = Mat::zeros(self.dim(), 2);
        self.write_rotation_pair(&mut m, 0, &[1.0, 0.0], &[0.0, 1.0], c, s, &[]);
        self.sim(&m)
    }
    pub fn euclidean_rotation_around_point_2d(&self, p: &[f64; 2], angle: PolarAngle) -> Result<Similitude> {
        self.check_dim(2, "This method is only valid for 2D Euclidean spaces.")?;
        if angle.radians_value.abs() < self.tolerances().geometric {
            return self.identity();
        }
        let (c, s) = angle.half_polar_angle();
        let mut m = Mat::zeros(self.dim(), 2);
        self.write_rotation_pair(&mut m, 0, &[1.0, 0.0], &[0.0, 1.0], c, s, &[p[0], p[1]]);
        self.sim(&m)
    }
    pub fn euclidean_rotation_3d(&self, axis: &[f64], angle: PolarAngle) -> Result<Similitude> {
        self.check_dim(3, "This method is only valid for 3D Euclidean spaces.")?;
        if angle.radians_value.abs() < self.tolerances().geometric {
            return self.identity();
        }
        let (_, u, v) = self.get_axis_frame_3d(axis)?;
        let (c, s) = angle.half_polar_angle();
        let mut m = Mat::zeros(self.dim(), 2);
        self.write_rotation_pair_3d(&mut m, 0, &u, &v, c, s, 0.0, 0.0);
        self.sim(&m)
    }
    pub fn euclidean_rotation_around_axis_3d(&self, p: &[f64; 3], axis: &[f64; 3], angle: PolarAngle) -> Result<Similitude> {
        self.check_dim(3, "This method is only valid for 3D Euclidean spaces.")?;
        if angle.radians_value.abs() < self.tolerances().geometric {
            return self.identity();
        }
        let (_, u, v) = self.get_axis_frame_3d(axis)?;
        let (c, s) = angle.half_polar_angle();
        let mut m = Mat::zeros(self.dim(), 2);
        self.write_rotation_pair_3d(&mut m, 0, &u, &v, c, s, dot(p, &u), dot(p, &v));
        self.sim(&m)
    }
    pub fn euclidean_rotation_from_axis_angle_3d(&self, axis: &[f64], angle: PolarAngle) -> Result<Similitude> {
        self.euclidean_rotation_3d(axis, angle)
    }
    pub fn screw_motion_3d(&self, axis_point: &[f64; 3], axis: &[f64; 3], angle: PolarAngle, translation_distance: f64) -> Result<Similitude> {
        self.check_dim(3, "Screw motion is only valid for 3D Euclidean spaces.")?;
        let dim = self.dim();
        let geo = self.tolerances().geometric;
        let needs_rot = angle.radians_value.abs() > geo;
        let needs_tr = translation_distance.abs() > geo;
        if !needs_rot && !needs_tr {
            return self.identity();
        }
        let (d, u, v) = self.get_axis_frame_3d(axis)?;
        let mut m = Mat::zeros(dim, 2 * (needs_rot as usize + needs_tr as usize));
        let mut j = 0;
        if needs_rot {
            let (c, s) = angle.half_polar_angle();
            self.write_rotation_pair_3d(&mut m, j, &u, &v, c, s, dot(axis_point, &u), dot(axis_point, &v));
            j += 2;
        }
        if needs_tr {
            self.write_translation_pair(&mut m, j, &d, translation_distance);
        }
        self.sim(&m)
    }
    pub fn motor_from_dual_quaternion_3d(&self, dq: &DualQuaternion) -> Result<Similitude> {
        self.check_dim(3, "This method is only valid for 3D Euclidean spaces.")?;
        let r = dq.get_rotation();
        let t = dq.get_translation();
        self.translation(&t)?.compose(&self.euclidean_rotation_from_quaternion_3d(&r)?)
    }
    // PGA (CGA_0 subalgebra) versors
    pub fn pga_translation(&self, t: &[f64]) -> Result<Similitude> {
        self.translation(t)
    }
    pub fn pga_hyper_plane_reflection(&self, normal: &[f64], origin_distance: f64) -> Result<Similitude> {
        self.hyper_plane_reflection(normal, origin_distance)
    }
    pub fn pga_euclidean_rotation_around_point_2d(&self, p: &[f64; 2], angle: PolarAngle) -> Result<Similitude> {
        self.euclidean_rotation_around_point_2d(p, angle)
    }
    pub fn pga_euclidean_rotation_around_axis_3d(&self, p: &[f64; 3], axis: &[f64; 3], angle: PolarAngle) -> Result<Similitude> {
        self.euclidean_rotation_around_axis_3d(p, axis, angle)
    }
    pub fn pga_screw_motion_3d(&self, p: &[f64; 3], axis: &[f64; 3], angle: PolarAngle, d: f64) -> Result<Similitude> {
        self.screw_motion_3d(p, axis, angle, d)
    }
    pub fn pga_euclidean_rotation(&self, r: &Mat) -> Result<Similitude> {
        self.euclidean_rotation(r)
    }
    pub fn pga_motor_from_dual_quaternion_3d(&self, dq: &DualQuaternion) -> Result<Similitude> {
        self.check_dim(3, "This method is only valid for 3D Euclidean spaces.")?;
        let r = dq.get_rotation();
        let t = dq.get_translation();
        self.pga_translation(&t)?.compose(&self.pga_euclidean_rotation_from_quaternion_3d(&r)?)
    }
    pub fn pga_point_reflection(&self, p: &[f64]) -> Result<Similitude> {
        self.point_reflection(p)
    }
    /// Half-turn about a line.
    pub fn pga_line_reflection_3d(&self, point: &[f64; 3], direction: &[f64; 3]) -> Result<Similitude> {
        self.check_dim(3, "Line reflection is only valid for 3D Euclidean spaces.")?;
        let (_, u, v) = self.get_axis_frame_3d(direction)?;
        let mut m = Mat::zeros(self.dim(), 2);
        self.write_rotation_pair_3d(&mut m, 0, &u, &v, 0.0, 1.0, dot(point, &u), dot(point, &v));
        self.sim(&m)
    }
    pub fn pga_glide_reflection(&self, normal: &[f64], origin_distance: f64, t: &[f64]) -> Result<Similitude> {
        let dim = self.dim();
        let n = dim - 2;
        if normal.len() != n || t.len() != n {
            return Err(value(format!("Vectors must have dimension {}.", n)));
        }
        let nn = norm(normal);
        if !(nn > self.tolerances().zero) {
            return Err(value("Plane normal cannot be zero."));
        }
        let tn = norm(t);
        let geo = self.tolerances().geometric;
        if tn <= geo {
            return self.hyper_plane_reflection(normal, origin_distance);
        }
        if dot(normal, t).abs() > geo * nn * tn {
            return Err(value("Translation vector must be orthogonal to the plane normal for a glide reflection."));
        }
        let mut m = Mat::zeros(dim, 3);
        let dir: Vec<f64> = t.iter().map(|x| x / tn).collect();
        if self.witt() {
            let mut c = vec![0.0; dim];
            self.write_ipns_plane(&mut c, normal, origin_distance);
            set_col(&mut m, 0, &c);
            self.write_translation_pair(&mut m, 1, &dir, tn);
            return self.space().similitude(&m, 1.0);
        }
        for i in 0..n {
            m[(i, 0)] = normal[i];
        }
        m[(dim - 2, 0)] = origin_distance;
        m[(dim - 1, 0)] = origin_distance;
        self.write_translation_pair(&mut m, 1, &dir, tn);
        self.sim(&m)
    }
    /// Maps the oriented plane A onto B.
    pub fn pga_motor_to_align_planes(&self, a: &[f64], dist_a: f64, b: &[f64], dist_b: f64) -> Result<Similitude> {
        let dim = self.dim();
        let n = dim - 2;
        if a.len() != n || b.len() != n {
            return Err(value(format!("Normals must have dimension {}.", n)));
        }
        let (norm_a, norm_b) = (norm(a), norm(b));
        let z = self.tolerances().zero;
        if !(norm_a > z) || !(norm_b > z) {
            return Err(value("Plane normals cannot be zero."));
        }
        let mut na = vec![0.0; n];
        let mut nb = vec![0.0; n];
        let mut bis = vec![0.0; n];
        let mut bis_sq = 0.0;
        for i in 0..n {
            na[i] = a[i] / norm_a;
            nb[i] = b[i] / norm_b;
            bis[i] = na[i] + nb[i];
            bis_sq += bis[i] * bis[i];
        }
        let delta_a = dist_a / norm_a;
        let delta_b = dist_b / norm_b;
        let bis_norm = bis_sq.sqrt();
        let mut c0 = vec![0.0; dim];
        let mut c1 = vec![0.0; dim];
        if bis_norm > self.tolerances().geometric {
            let bis: Vec<f64> = bis.iter().map(|x| x / bis_norm).collect();
            self.write_ipns_plane(&mut c0, &bis, (delta_a + delta_b) / bis_norm);
            self.write_ipns_plane(&mut c1, &na, delta_a);
        } else {
            let mid = 0.5 * (delta_a - delta_b);
            if n == 1 {
                self.write_ipns_plane(&mut c0, &na, mid);
                self.write_ipns_plane(&mut c1, &na, delta_a);
            } else {
                let mut tangent = vec![0.0; n];
                let mut max_index = 0;
                for i in 1..n {
                    if na[i].abs() > na[max_index].abs() {
                        max_index = i;
                    }
                }
                tangent[(max_index + 1) % n] = 1.0;
                let proj = na[(max_index + 1) % n];
                let mut t_sq = 0.0;
                for i in 0..n {
                    tangent[i] -= proj * na[i];
                    t_sq += tangent[i] * tangent[i];
                }
                let tn = t_sq.sqrt();
                let tangent: Vec<f64> = tangent.iter().map(|x| x / tn).collect();
                self.write_ipns_plane(&mut c0, &na, mid);
                self.write_ipns_plane(&mut c1, &tangent, 0.0);
            }
        }
        let mut m = Mat::zeros(dim, 2);
        set_col(&mut m, 0, &c0);
        set_col(&mut m, 1, &c1);
        self.sim(&m)
    }
    pub fn pga_euclidean_rotation_from_axis_angle_3d(&self, axis: &[f64], angle: PolarAngle) -> Result<Similitude> {
        self.euclidean_rotation_from_axis_angle_3d(axis, angle)
    }
    pub fn pga_rigid_body_motion(&self, t: &[f64], plane: &Subspace, plane_origin_distance: f64, angle: PolarAngle) -> Result<Similitude> {
        self.scaled_rigid_body_motion(1.0, t, plane, plane_origin_distance, angle)
    }
    pub fn pga_translation_from_points(&self, from: &[f64], to: &[f64]) -> Result<Similitude> {
        let n = self.dim() - 2;
        if from.len() != n || to.len() != n {
            return Err(value(format!("Points must have dimension {}.", n)));
        }
        let d: Vec<f64> = (0..n).map(|i| to[i] - from[i]).collect();
        self.pga_translation(&d)
    }
    pub fn pga_euclidean_rotation_from_plane_angle(&self, plane: &Subspace, angle: PolarAngle) -> Result<Similitude> {
        self.euclidean_rotation_from_plane_angle(plane, angle)
    }
    pub fn pga_euclidean_rotation_2d(&self, angle: PolarAngle) -> Result<Similitude> {
        self.euclidean_rotation_2d(angle)
    }
    pub fn pga_euclidean_rotation_3d(&self, axis: &[f64], angle: PolarAngle) -> Result<Similitude> {
        self.euclidean_rotation_3d(axis, angle)
    }
    pub fn pga_origin_hyper_plane_reflection(&self, normal: &[f64]) -> Result<Similitude> {
        self.origin_hyper_plane_reflection(normal)
    }
    /// x ↦ c + α(x − c).
    pub fn dilation(&self, alpha: f64, center: &[f64]) -> Result<Similitude> {
        if !(alpha > 0.0) || !alpha.is_finite() {
            return Err(value("Scale must be positive and finite."));
        }
        let dim = self.dim();
        let n = dim - 2;
        self.check_len(center, n, format!("Center dimension must be {}.", n))?;
        if (alpha - 1.0).abs() < self.tolerances().geometric {
            return self.identity();
        }
        let mut m = Mat::zeros(dim, 2);
        self.write_dilation_pair(&mut m, 0, center, alpha);
        self.sim(&m)
    }
    /// Axis and angle read from q (θ = 2 atan2(|v|, w)).
    pub fn euclidean_rotation_from_quaternion_3d(&self, q: &Quaternion) -> Result<Similitude> {
        self.check_dim(3, "This method is only valid for 3D Euclidean spaces.")?;
        let [w, x, y, z] = *q;
        if ![w, x, y, z].iter().all(|t| t.is_finite()) {
            return Err(value("Quaternion components must be finite."));
        }
        let vn = (x * x + y * y + z * z).sqrt();
        let qn = (w * w + vn * vn).sqrt();
        if !(qn > self.tolerances().zero) {
            return Err(value("Quaternion cannot be zero."));
        }
        if vn == 0.0 {
            return self.identity();
        }
        let radians = 2.0 * vn.atan2(w);
        self.euclidean_rotation_3d(&[x / vn, y / vn, z / vn], PolarAngle::new(radians))
    }
    pub fn pga_euclidean_rotation_from_quaternion_3d(&self, q: &Quaternion) -> Result<Similitude> {
        self.euclidean_rotation_from_quaternion_3d(q)
    }

    // ================================================================ classification
    /// `X² = 0` test that separates tangents from rounds, for a blade with `∞⌋X ≠ 0`.
    ///
    /// True if `|ρ²|` is zero within rounding for the size `N = 1 + |c|²` of the blade:
    /// `|ρ²| <= min(zero·N², geometric·N)`. The rank of the metric Gram matrix is not enough, because its smallest
    /// eigenvalue is about `ρ²/N²`, below the rank tolerance for a round far from the origin.
    fn is_null_blade(&self, b: &Subspace) -> bool {
        let Ok((center, squared_radius)) = self.decode_round(b, false, false) else { return b.is_null() };
        let size = 1.0 + center.dot(&center);
        let tol = self.space().tolerances();
        !(squared_radius.abs() > size * (tol.zero * size).min(tol.geometric))
    }
    pub fn is_direction(&self, b: &Subspace) -> bool {
        self.is_ei_wedge_zero(b) && self.is_ei_contraction_zero(b)
    }
    pub fn is_flat(&self, b: &Subspace) -> bool {
        self.is_ei_wedge_zero(b) != self.is_ei_contraction_zero(b)
    }
    pub fn is_tangent(&self, b: &Subspace) -> bool {
        !self.is_ei_wedge_zero(b) && !self.is_ei_contraction_zero(b) && self.is_null_blade(b)
    }
    pub fn is_point_or_hyper_sphere(&self, b: &Subspace) -> bool {
        let k = b.subspace_dimensions();
        (k == 1 && !self.is_ei_contraction_zero(b)) || (k == self.dim() - 1 && !self.is_ei_wedge_zero(b))
    }
    pub fn is_round(&self, b: &Subspace) -> bool {
        !self.is_ei_wedge_zero(b) && !self.is_ei_contraction_zero(b) && !self.is_null_blade(b)
    }
    pub fn is_round_or_tangent(&self, b: &Subspace) -> bool {
        !self.is_ei_wedge_zero(b) && !self.is_ei_contraction_zero(b)
    }
    pub fn is_opns_direction(&self, b: &Subspace) -> bool {
        self.is_direction(b)
    }
    pub fn is_opns_hyper_plane(&self, b: &Subspace) -> bool {
        b.subspace_dimensions() == self.dim() - 1 && self.is_ei_wedge_zero(b) && !self.is_ei_contraction_zero(b)
    }
    pub fn is_opns_flat(&self, b: &Subspace) -> bool {
        self.is_ei_wedge_zero(b) && !self.is_ei_contraction_zero(b)
    }
    pub fn is_opns_tangent(&self, b: &Subspace) -> bool {
        self.is_tangent(b)
    }
    pub fn is_opns_hyper_sphere(&self, b: &Subspace) -> bool {
        b.subspace_dimensions() == self.dim() - 1 && self.is_round(b)
    }
    pub fn is_opns_point_or_hyper_sphere(&self, b: &Subspace) -> bool {
        b.subspace_dimensions() == self.dim() - 1 && self.is_round_or_tangent(b)
    }
    pub fn is_opns_round(&self, b: &Subspace) -> bool {
        self.is_round(b)
    }
    pub fn is_opns_round_or_tangent(&self, b: &Subspace) -> bool {
        self.is_round_or_tangent(b)
    }
    pub fn is_ipns_direction(&self, b: &Subspace) -> bool {
        self.is_direction(b)
    }
    pub fn is_ipns_hyper_plane(&self, b: &Subspace) -> bool {
        b.subspace_dimensions() == 1 && self.is_ei_contraction_zero(b) && !self.is_ei_wedge_zero(b)
    }
    pub fn is_ipns_flat(&self, b: &Subspace) -> bool {
        self.is_ei_contraction_zero(b) && !self.is_ei_wedge_zero(b)
    }
    pub fn is_ipns_tangent(&self, b: &Subspace) -> bool {
        self.is_tangent(b)
    }
    pub fn is_ipns_hyper_sphere(&self, b: &Subspace) -> bool {
        b.subspace_dimensions() == 1 && self.is_round(b)
    }
    pub fn is_ipns_point_or_hyper_sphere(&self, b: &Subspace) -> bool {
        b.subspace_dimensions() == 1 && self.is_round_or_tangent(b)
    }
    pub fn is_ipns_round(&self, b: &Subspace) -> bool {
        self.is_round(b)
    }
    pub fn is_ipns_round_or_tangent(&self, b: &Subspace) -> bool {
        self.is_round_or_tangent(b)
    }
    pub fn is_hyper_plane(&self, b: &Subspace) -> bool {
        let k = b.subspace_dimensions();
        if k == 1 {
            return self.is_ei_contraction_zero(b) && !self.is_ei_wedge_zero(b);
        }
        if k == self.dim() - 1 {
            return self.is_ei_wedge_zero(b) && !self.is_ei_contraction_zero(b);
        }
        false
    }
    pub fn get_opns_blade_kind(&self, b: &Subspace) -> Result<CGaBladeKind> {
        let (wz, cz) = (self.is_ei_wedge_zero(b), self.is_ei_contraction_zero(b));
        if wz && cz {
            return Ok(CGaBladeKind::Direction);
        }
        if wz {
            return Ok(CGaBladeKind::Flat);
        }
        if cz {
            return Err(runtime("Unknown OPNS blade kind: ∞⌋X = 0 but ∞∧X ≠ 0 (this is an IPNS flat)."));
        }
        Ok(if self.is_null_blade(b) { CGaBladeKind::Tangent } else { CGaBladeKind::Round })
    }
    pub fn get_ipns_blade_kind(&self, b: &Subspace) -> Result<CGaBladeKind> {
        let (wz, cz) = (self.is_ei_wedge_zero(b), self.is_ei_contraction_zero(b));
        if wz && cz {
            return Ok(CGaBladeKind::Direction);
        }
        if cz {
            return Ok(CGaBladeKind::Flat);
        }
        if wz {
            return Err(runtime("Unknown IPNS blade kind: ∞∧X = 0 but ∞⌋X ≠ 0 (this is an OPNS flat)."));
        }
        Ok(if self.is_null_blade(b) { CGaBladeKind::Tangent } else { CGaBladeKind::Round })
    }
    pub fn get_blade_kind(&self, b: &Subspace) -> CGaBladeKind {
        let (wz, cz) = (self.is_ei_wedge_zero(b), self.is_ei_contraction_zero(b));
        if wz && cz {
            return CGaBladeKind::Direction;
        }
        if wz != cz {
            return CGaBladeKind::Flat;
        }
        if self.is_null_blade(b) { CGaBladeKind::Tangent } else { CGaBladeKind::Round }
    }
}

type Comp = CGaBladeComponents;

// ==================================================================== decoders
impl CGaGeometricSpace {
    // ---------------------------------------------------------------- is-same
    fn is_same_with(
        &self,
        decoder: impl Fn(&Self, &Subspace) -> Result<Comp>,
        b1: &Subspace,
        b2: &Subspace,
        normalize: bool,
        tolerance: f64,
    ) -> Result<bool> {
        decoder(self, b1)?.is_same_as(&decoder(self, b2)?, normalize, tolerance)
    }
    pub fn is_same_opns_direction(&self, b1: &Subspace, b2: &Subspace, normalize: bool, tolerance: f64) -> Result<bool> {
        self.is_same_with(|s, b| s.decode_opns_direction(b), b1, b2, normalize, tolerance)
    }
    pub fn is_same_opns_flat(&self, b1: &Subspace, b2: &Subspace, normalize: bool, tolerance: f64) -> Result<bool> {
        self.is_same_with(|s, b| s.decode_opns_flat(b, None), b1, b2, normalize, tolerance)
    }
    pub fn is_same_opns_tangent(&self, b1: &Subspace, b2: &Subspace, normalize: bool, tolerance: f64) -> Result<bool> {
        self.is_same_with(|s, b| s.decode_opns_tangent(b), b1, b2, normalize, tolerance)
    }
    pub fn is_same_opns_round(&self, b1: &Subspace, b2: &Subspace, normalize: bool, tolerance: f64) -> Result<bool> {
        self.is_same_with(|s, b| s.decode_opns_round(b), b1, b2, normalize, tolerance)
    }
    pub fn is_same_opns_blade(&self, b1: &Subspace, b2: &Subspace, normalize: bool, tolerance: f64) -> Result<bool> {
        self.is_same_with(|s, b| s.decode_opns_blade(b, None), b1, b2, normalize, tolerance)
    }
    pub fn is_same_ipns_direction(&self, b1: &Subspace, b2: &Subspace, normalize: bool, tolerance: f64) -> Result<bool> {
        self.is_same_with(|s, b| s.decode_ipns_direction(b), b1, b2, normalize, tolerance)
    }
    pub fn is_same_ipns_flat(&self, b1: &Subspace, b2: &Subspace, normalize: bool, tolerance: f64) -> Result<bool> {
        self.is_same_with(|s, b| s.decode_ipns_flat(b, None), b1, b2, normalize, tolerance)
    }
    pub fn is_same_ipns_tangent(&self, b1: &Subspace, b2: &Subspace, normalize: bool, tolerance: f64) -> Result<bool> {
        self.is_same_with(|s, b| s.decode_ipns_tangent(b), b1, b2, normalize, tolerance)
    }
    pub fn is_same_ipns_round(&self, b1: &Subspace, b2: &Subspace, normalize: bool, tolerance: f64) -> Result<bool> {
        self.is_same_with(|s, b| s.decode_ipns_round(b), b1, b2, normalize, tolerance)
    }
    pub fn is_same_ipns_blade(&self, b1: &Subspace, b2: &Subspace, normalize: bool, tolerance: f64) -> Result<bool> {
        self.is_same_with(|s, b| s.decode_ipns_blade(b, None), b1, b2, normalize, tolerance)
    }

    // ---------------------------------------------------------------- helpers
    fn contract_ei(&self, b: &Subspace) -> Result<Subspace> {
        b.vector_left_contraction(&self.0.cga_ei_neg_vector)
    }
    fn contract_eo(&self, b: &Subspace) -> Result<Subspace> {
        b.vector_left_contraction(&self.0.cga_eo_neg_vector)
    }
    fn point_vector(&self, point: &[f64]) -> Result<Vector> {
        let n = self.n_euc();
        if point.len() != n {
            return Err(value(format!("Point dimension must be {}.", n)));
        }
        if self.witt() {
            return Ok(Vector::from_vec(self.conformal_vector(point, 0.0)));
        }
        let mut q = Vector::zeros(self.dim());
        let mut sq = 0.0;
        for i in 0..n {
            q[i] = point[i];
            sq += point[i] * point[i];
        }
        let d = self.dim();
        q[d - 2] = -0.5 + 0.5 * sq;
        q[d - 1] = 0.5 + 0.5 * sq;
        Ok(q)
    }
    fn probe_vector(&self, probe: Option<&[f64]>) -> Result<Vector> {
        match probe {
            None => Ok(self.0.cga_eo_vector.clone()),
            Some(p) => self.point_vector(p),
        }
    }
    fn ipw(&self) -> f64 {
        self.space().inverse_pseudoscalar_weight()
    }
    fn n_parity_sign(&self) -> f64 {
        ((self.n_euc() & 2) as f64) - 1.0
    }

    // ---------------------------------------------------------------- blade decoders
    pub fn decode_opns_direction(&self, b: &Subspace) -> Result<Comp> {
        let mut att = self.get_cga_euclidean_part(&self.contract_eo(b)?)?;
        if att.subspace_dimensions() % 2 == 1 {
            att = att.negative()?;
        }
        Ok(Comp::direction_from_attitude(self, att))
    }
    pub fn decode_vga_direction(&self, b: &Subspace) -> Result<Comp> {
        Ok(Comp::direction_from_attitude(self, self.get_cga_euclidean_part(b)?))
    }
    pub fn decode_opns_hyper_plane(&self, b: &Subspace, probe: Option<&[f64]>) -> Result<Comp> {
        self.decode_ipns_hyper_plane(&b.ga_dual(1.0)?, probe)
    }
    pub fn decode_opns_flat(&self, b: &Subspace, probe: Option<&[f64]>) -> Result<Comp> {
        let cga_att = self.contract_eo(&self.contract_ei(b)?)?;
        let mut att = self.get_cga_euclidean_part(&cga_att)?;
        if cga_att.grade() % 2 == 1 {
            att = att.negative()?;
        }
        let q = self.probe_vector(probe)?;
        let v = b.project_vector(&q)?;
        let w = self.eo_coefficient(v.as_slice());
        let center = self.extract_euclidean_point(v.as_slice(), w)?;
        Ok(Comp::flat_from_attitude(self, att, center))
    }
    pub fn decode_opns_tangent(&self, b: &Subspace) -> Result<Comp> {
        let c = self.contract_ei(b)?;
        let att = self.get_cga_euclidean_part(&c)?;
        let center = self.decode_round(b, false, true)?.0;
        Ok(Comp::tangent_from_attitude(self, att, center))
    }
    pub fn decode_opns_hyper_sphere(&self, b: &Subspace) -> Result<Comp> {
        self.decode_ipns_hyper_sphere(&b.ga_dual(1.0)?)
    }
    pub fn decode_opns_round(&self, b: &Subspace) -> Result<Comp> {
        let c = self.contract_ei(b)?;
        let (center, squared_radius) = self.decode_round(b, false, false)?;
        Ok(Comp::round_from_attitude(self, self.get_cga_euclidean_part(&c)?, center, squared_radius))
    }
    pub fn decode_opns_blade(&self, b: &Subspace, probe: Option<&[f64]>) -> Result<Comp> {
        match self.get_opns_blade_kind(b)? {
            CGaBladeKind::Round => self.decode_opns_round(b),
            CGaBladeKind::Tangent => self.decode_opns_tangent(b),
            CGaBladeKind::Flat => self.decode_opns_flat(b, probe),
            CGaBladeKind::Direction => self.decode_opns_direction(b),
            CGaBladeKind::Undefined => Err(value("Invalid OPNS subspace kind.")),
        }
    }
    pub fn decode_ipns_direction(&self, b: &Subspace) -> Result<Comp> {
        let mut normal = self.get_cga_euclidean_part(&self.contract_eo(b)?)?;
        let k = self.n_euc() as i64 - normal.subspace_dimensions() as i64;
        if k.rem_euclid(2) == 1 {
            normal = normal.negative()?;
        }
        Ok(Comp::direction_from_normal(self, normal))
    }
    pub fn decode_ipns_hyper_plane(&self, b: &Subspace, probe: Option<&[f64]>) -> Result<Comp> {
        let s = b.to_vector()?;
        Ok(Comp::flat_from_normal(
            self,
            self.ipns_hyper_plane_vga_normal_core(s.as_slice())?,
            self.ipns_hyper_plane_center_core(s.as_slice(), probe)?,
        ))
    }
    pub fn decode_ipns_flat(&self, b: &Subspace, probe: Option<&[f64]>) -> Result<Comp> {
        if b.subspace_dimensions() == 1 {
            return self.decode_ipns_hyper_plane(b, probe);
        }
        let mut normal = self.get_cga_euclidean_part(b)?;
        let k = self.n_euc() as i64 - normal.subspace_dimensions() as i64;
        if k.rem_euclid(2) == 0 {
            normal = normal.negative()?;
        }
        let center = self.decode_ipns_flat_center(b, probe)?;
        Ok(Comp::flat_from_normal(self, normal, center))
    }
    pub fn decode_ipns_tangent(&self, b: &Subspace) -> Result<Comp> {
        let c = self.contract_ei(b)?;
        let sign = if (self.n_euc() & 2) == 0 { -1.0 } else { 1.0 };
        let normal = self.get_cga_euclidean_part(&c.times(sign * self.ipw())?)?;
        let center = self.decode_round(b, false, true)?.0;
        Ok(Comp::tangent_from_normal(self, normal, center))
    }
    pub fn decode_ipns_round(&self, b: &Subspace) -> Result<Comp> {
        let c = self.contract_ei(b)?;
        let normal = self.get_cga_euclidean_part(&c.times(self.n_parity_sign() * self.ipw())?)?;
        let (center, squared_radius) = self.decode_round(b, true, false)?;
        Ok(Comp::round_from_normal(self, normal, center, squared_radius))
    }
    pub fn decode_ipns_blade(&self, b: &Subspace, probe: Option<&[f64]>) -> Result<Comp> {
        match self.get_ipns_blade_kind(b)? {
            CGaBladeKind::Round => self.decode_ipns_round(b),
            CGaBladeKind::Tangent => self.decode_ipns_tangent(b),
            CGaBladeKind::Flat => self.decode_ipns_flat(b, probe),
            CGaBladeKind::Direction => self.decode_ipns_direction(b),
            CGaBladeKind::Undefined => Err(value("Invalid IPNS subspace kind.")),
        }
    }

    // ---------------------------------------------------------------- CGA-embedded attitudes
    pub fn decode_opns_direction_cga_attitude(&self, b: &Subspace) -> Result<Subspace> {
        let a = self.contract_eo(b)?;
        if a.subspace_dimensions() % 2 == 1 { a.negative() } else { Ok(a) }
    }
    pub fn decode_opns_hyper_plane_cga_attitude(&self, b: &Subspace) -> Result<Subspace> {
        self.decode_ipns_hyper_plane_cga_attitude(&b.ga_dual(1.0)?)
    }
    pub fn decode_opns_flat_cga_attitude(&self, b: &Subspace) -> Result<Subspace> {
        let a = self.contract_eo(&self.contract_ei(b)?)?;
        if a.grade() % 2 == 1 { a.negative() } else { Ok(a) }
    }
    pub fn decode_opns_tangent_cga_attitude(&self, b: &Subspace) -> Result<Subspace> {
        self.euclidean_subspace(&self.decode_opns_tangent_vga_attitude(b)?, false)
    }
    pub fn decode_opns_hyper_sphere_cga_attitude(&self, b: &Subspace) -> Result<Subspace> {
        self.euclidean_subspace(&self.decode_opns_hyper_sphere_vga_attitude(b)?, false)
    }
    pub fn decode_opns_round_cga_attitude(&self, b: &Subspace) -> Result<Subspace> {
        self.euclidean_subspace(&self.decode_opns_round_vga_attitude(b)?, false)
    }
    pub fn decode_opns_blade_cga_attitude(&self, b: &Subspace) -> Result<Subspace> {
        match self.get_opns_blade_kind(b)? {
            CGaBladeKind::Round => self.decode_opns_round_cga_attitude(b),
            CGaBladeKind::Tangent => self.decode_opns_tangent_cga_attitude(b),
            CGaBladeKind::Flat => self.decode_opns_flat_cga_attitude(b),
            CGaBladeKind::Direction => self.decode_opns_direction_cga_attitude(b),
            CGaBladeKind::Undefined => Err(value("Invalid or undefined OPNS subspace kind.")),
        }
    }
    pub fn decode_ipns_direction_cga_attitude(&self, b: &Subspace) -> Result<Subspace> {
        self.euclidean_subspace(&self.decode_ipns_direction_vga_attitude(b)?, false)
    }
    pub fn decode_ipns_hyper_plane_cga_attitude(&self, b: &Subspace) -> Result<Subspace> {
        self.euclidean_subspace(&self.decode_ipns_hyper_plane_vga_attitude(b)?, false)
    }
    pub fn decode_ipns_flat_cga_attitude(&self, b: &Subspace) -> Result<Subspace> {
        self.euclidean_subspace(&self.decode_ipns_flat_vga_attitude(b)?, false)
    }
    fn ipns_tangent_normal_core(&self, b: &Subspace) -> Result<Subspace> {
        let mut normal = self.get_cga_euclidean_part(&self.contract_ei(b)?.times(self.ipw())?)?;
        if (self.n_euc() & 2) == 0 {
            normal = normal.negative()?;
        }
        Ok(normal)
    }
    pub fn decode_ipns_tangent_cga_attitude(&self, b: &Subspace) -> Result<Subspace> {
        if b.subspace_dimensions() == 1 {
            let s = b.to_vector()?;
            return self.euclidean_pseudoscalar(-self.eo_coefficient(s.as_slice()));
        }
        self.euclidean_subspace(&self.ipns_tangent_normal_core(b)?.ga_undual(1.0)?, false)
    }
    fn hyper_sphere_ei_weight(&self, b: &Subspace) -> Result<f64> {
        self.space().inner_product(&self.0.cga_ei_neg_vector, &b.to_vector()?)
    }
    pub fn decode_ipns_hyper_sphere_cga_attitude(&self, b: &Subspace) -> Result<Subspace> {
        self.euclidean_pseudoscalar(-self.hyper_sphere_ei_weight(b)?)
    }
    pub fn decode_ipns_round_cga_attitude(&self, b: &Subspace) -> Result<Subspace> {
        self.euclidean_subspace(&self.decode_ipns_round_vga_attitude(b)?, false)
    }
    pub fn decode_ipns_blade_cga_attitude(&self, b: &Subspace) -> Result<Subspace> {
        match self.get_ipns_blade_kind(b)? {
            CGaBladeKind::Round => self.decode_ipns_round_cga_attitude(b),
            CGaBladeKind::Tangent => self.decode_ipns_tangent_cga_attitude(b),
            CGaBladeKind::Flat => self.decode_ipns_flat_cga_attitude(b),
            CGaBladeKind::Direction => self.decode_ipns_direction_cga_attitude(b),
            CGaBladeKind::Undefined => Err(value("Invalid or undefined IPNS subspace kind.")),
        }
    }

    // ---------------------------------------------------------------- VGA attitudes
    pub fn decode_opns_direction_vga_attitude(&self, b: &Subspace) -> Result<Subspace> {
        let att = self.get_cga_euclidean_part(&self.contract_eo(b)?)?;
        if att.subspace_dimensions() % 2 == 1 { att.negative() } else { Ok(att) }
    }
    pub fn decode_opns_hyper_plane_vga_attitude(&self, b: &Subspace) -> Result<Subspace> {
        self.decode_ipns_hyper_plane_vga_attitude(&b.ga_dual(1.0)?)
    }
    pub fn decode_opns_flat_vga_attitude(&self, b: &Subspace) -> Result<Subspace> {
        let cga_att = self.contract_eo(&self.contract_ei(b)?)?;
        let att = self.get_cga_euclidean_part(&cga_att)?;
        if cga_att.grade() % 2 == 1 { att.negative() } else { Ok(att) }
    }
    fn opns_tangent_hyper_weight(&self, b: &Subspace) -> Result<f64> {
        let s = b.ga_undual(1.0)?.to_vector()?;
        Ok(self.n_parity_sign() * self.eo_coefficient(s.as_slice()))
    }
    pub fn decode_opns_tangent_vga_attitude(&self, b: &Subspace) -> Result<Subspace> {
        if b.subspace_dimensions() == self.dim() - 1 {
            return self.euclidean_space_base().pseudoscalar(self.opns_tangent_hyper_weight(b)?);
        }
        self.get_cga_euclidean_part(&self.contract_ei(b)?)
    }
    pub fn decode_opns_hyper_sphere_vga_attitude(&self, b: &Subspace) -> Result<Subspace> {
        self.get_cga_euclidean_part(&self.contract_ei(b)?)
    }
    pub fn decode_opns_round_vga_attitude(&self, b: &Subspace) -> Result<Subspace> {
        self.get_cga_euclidean_part(&self.contract_ei(b)?)
    }
    pub fn decode_opns_blade_vga_attitude(&self, b: &Subspace) -> Result<Subspace> {
        match self.get_opns_blade_kind(b)? {
            CGaBladeKind::Round => self.decode_opns_round_vga_attitude(b),
            CGaBladeKind::Tangent => self.decode_opns_tangent_vga_attitude(b),
            CGaBladeKind::Flat => self.decode_opns_flat_vga_attitude(b),
            CGaBladeKind::Direction => self.decode_opns_direction_vga_attitude(b),
            CGaBladeKind::Undefined => Err(value("Invalid or undefined OPNS subspace kind.")),
        }
    }
    pub fn decode_ipns_direction_vga_attitude(&self, b: &Subspace) -> Result<Subspace> {
        self.decode_ipns_direction_vga_normal(b)?.ga_undual(1.0)
    }
    pub fn decode_ipns_hyper_plane_vga_attitude(&self, b: &Subspace) -> Result<Subspace> {
        self.ipns_hyper_plane_vga_normal_core(b.to_vector()?.as_slice())?.ga_undual(1.0)
    }
    pub fn decode_ipns_flat_vga_attitude(&self, b: &Subspace) -> Result<Subspace> {
        self.decode_ipns_flat_vga_normal(b)?.ga_undual(1.0)
    }
    pub fn decode_ipns_tangent_vga_attitude(&self, b: &Subspace) -> Result<Subspace> {
        if b.subspace_dimensions() == 1 {
            let s = b.to_vector()?;
            return self.euclidean_space_base().pseudoscalar(-self.eo_coefficient(s.as_slice()));
        }
        self.ipns_tangent_normal_core(b)?.ga_undual(1.0)
    }
    pub fn decode_ipns_hyper_sphere_vga_attitude(&self, b: &Subspace) -> Result<Subspace> {
        self.euclidean_space_base().pseudoscalar(-self.hyper_sphere_ei_weight(b)?)
    }
    pub fn decode_ipns_round_vga_attitude(&self, b: &Subspace) -> Result<Subspace> {
        self.decode_ipns_round_vga_normal(b)?.ga_undual(1.0)
    }
    pub fn decode_ipns_blade_vga_attitude(&self, b: &Subspace) -> Result<Subspace> {
        match self.get_ipns_blade_kind(b)? {
            CGaBladeKind::Round => self.decode_ipns_round_vga_attitude(b),
            CGaBladeKind::Tangent => self.decode_ipns_tangent_vga_attitude(b),
            CGaBladeKind::Flat => self.decode_ipns_flat_vga_attitude(b),
            CGaBladeKind::Direction => self.decode_ipns_direction_vga_attitude(b),
            CGaBladeKind::Undefined => Err(value("Invalid or undefined IPNS subspace kind.")),
        }
    }

    // ---------------------------------------------------------------- CGA-embedded normals
    pub fn decode_opns_direction_cga_normal(&self, b: &Subspace) -> Result<Subspace> {
        self.euclidean_subspace(&self.decode_opns_direction_vga_normal(b)?, false)
    }
    pub fn decode_opns_hyper_plane_cga_normal(&self, b: &Subspace) -> Result<Subspace> {
        self.euclidean_subspace(&self.decode_opns_hyper_plane_vga_normal(b)?, false)
    }
    pub fn decode_opns_flat_cga_normal(&self, b: &Subspace) -> Result<Subspace> {
        self.euclidean_subspace(&self.decode_opns_flat_vga_normal(b)?, false)
    }
    pub fn decode_opns_tangent_cga_normal(&self, b: &Subspace) -> Result<Subspace> {
        if b.subspace_dimensions() == self.dim() - 1 {
            return self.space().scalar(self.opns_tangent_hyper_weight(b)?);
        }
        self.euclidean_subspace(&self.get_cga_euclidean_part(&self.contract_ei(b)?)?.ga_dual(1.0)?, false)
    }
    pub fn decode_opns_hyper_sphere_cga_normal(&self, b: &Subspace) -> Result<Subspace> {
        self.euclidean_subspace(&self.decode_opns_hyper_sphere_vga_normal(b)?, false)
    }
    pub fn decode_opns_round_cga_normal(&self, b: &Subspace) -> Result<Subspace> {
        self.euclidean_subspace(&self.decode_opns_round_vga_normal(b)?, false)
    }
    pub fn decode_opns_blade_cga_normal(&self, b: &Subspace) -> Result<Subspace> {
        match self.get_opns_blade_kind(b)? {
            CGaBladeKind::Round => self.decode_opns_round_cga_normal(b),
            CGaBladeKind::Tangent => self.decode_opns_tangent_cga_normal(b),
            CGaBladeKind::Flat => self.decode_opns_flat_cga_normal(b),
            CGaBladeKind::Direction => self.decode_opns_direction_cga_normal(b),
            CGaBladeKind::Undefined => Err(value("Invalid or undefined OPNS subspace kind.")),
        }
    }
    pub fn decode_ipns_direction_cga_normal(&self, b: &Subspace) -> Result<Subspace> {
        let a = self.contract_eo(b)?;
        let k = self.n_euc() as i64 - a.subspace_dimensions() as i64;
        if k.rem_euclid(2) == 1 { a.negative() } else { Ok(a) }
    }
    pub fn decode_ipns_hyper_plane_cga_normal(&self, b: &Subspace) -> Result<Subspace> {
        self.euclidean_subspace(&self.decode_ipns_hyper_plane_vga_normal(b)?, false)
    }
    pub fn decode_ipns_flat_cga_normal(&self, b: &Subspace) -> Result<Subspace> {
        self.euclidean_subspace(&self.decode_ipns_flat_vga_normal(b)?, false)
    }
    pub fn decode_ipns_tangent_cga_normal(&self, b: &Subspace) -> Result<Subspace> {
        if b.subspace_dimensions() == 1 {
            let s = b.to_vector()?;
            return self.space().scalar(-self.eo_coefficient(s.as_slice()));
        }
        self.euclidean_subspace(&self.ipns_tangent_normal_core(b)?, false)
    }
    pub fn decode_ipns_hyper_sphere_cga_normal(&self, b: &Subspace) -> Result<Subspace> {
        self.space().scalar(-self.hyper_sphere_ei_weight(b)?)
    }
    pub fn decode_ipns_round_cga_normal(&self, b: &Subspace) -> Result<Subspace> {
        self.euclidean_subspace(&self.decode_ipns_round_vga_normal(b)?, false)
    }
    pub fn decode_ipns_blade_cga_normal(&self, b: &Subspace) -> Result<Subspace> {
        match self.get_ipns_blade_kind(b)? {
            CGaBladeKind::Round => self.decode_ipns_round_cga_normal(b),
            CGaBladeKind::Tangent => self.decode_ipns_tangent_cga_normal(b),
            CGaBladeKind::Flat => self.decode_ipns_flat_cga_normal(b),
            CGaBladeKind::Direction => self.decode_ipns_direction_cga_normal(b),
            CGaBladeKind::Undefined => Err(value("Invalid or undefined IPNS subspace kind.")),
        }
    }

    // ---------------------------------------------------------------- VGA normals
    pub fn decode_opns_direction_vga_normal(&self, b: &Subspace) -> Result<Subspace> {
        self.decode_opns_direction_vga_attitude(b)?.ga_dual(1.0)
    }
    pub fn decode_opns_hyper_plane_vga_normal(&self, b: &Subspace) -> Result<Subspace> {
        self.decode_ipns_hyper_plane_vga_normal(&b.ga_dual(1.0)?)
    }
    pub fn decode_opns_flat_vga_normal(&self, b: &Subspace) -> Result<Subspace> {
        self.decode_opns_flat_vga_attitude(b)?.ga_dual(1.0)
    }
    pub fn decode_opns_tangent_vga_normal(&self, b: &Subspace) -> Result<Subspace> {
        if b.subspace_dimensions() == self.dim() - 1 {
            return self.euclidean_space_base().scalar(self.opns_tangent_hyper_weight(b)?);
        }
        self.get_cga_euclidean_part(&self.contract_ei(b)?)?.ga_dual(1.0)
    }
    pub fn decode_opns_hyper_sphere_vga_normal(&self, b: &Subspace) -> Result<Subspace> {
        self.decode_ipns_hyper_sphere_vga_normal(&b.ga_dual(1.0)?)
    }
    pub fn decode_opns_round_vga_normal(&self, b: &Subspace) -> Result<Subspace> {
        self.decode_opns_round_vga_attitude(b)?.ga_dual(1.0)
    }
    pub fn decode_opns_blade_vga_normal(&self, b: &Subspace) -> Result<Subspace> {
        match self.get_opns_blade_kind(b)? {
            CGaBladeKind::Round => self.decode_opns_round_vga_normal(b),
            CGaBladeKind::Tangent => self.decode_opns_tangent_vga_normal(b),
            CGaBladeKind::Flat => self.decode_opns_flat_vga_normal(b),
            CGaBladeKind::Direction => self.decode_opns_direction_vga_normal(b),
            CGaBladeKind::Undefined => Err(value("Invalid or undefined OPNS subspace kind.")),
        }
    }
    pub fn decode_ipns_direction_vga_normal(&self, b: &Subspace) -> Result<Subspace> {
        let normal = self.get_cga_euclidean_part(&self.contract_eo(b)?)?;
        let k = self.n_euc() as i64 - normal.subspace_dimensions() as i64;
        if k.rem_euclid(2) == 1 { normal.negative() } else { Ok(normal) }
    }
    pub fn decode_ipns_hyper_plane_vga_normal(&self, b: &Subspace) -> Result<Subspace> {
        self.ipns_hyper_plane_vga_normal_core(b.to_vector()?.as_slice())
    }
    pub fn decode_ipns_flat_vga_normal(&self, b: &Subspace) -> Result<Subspace> {
        let normal = self.get_cga_euclidean_part(b)?;
        let k = self.n_euc() as i64 - normal.subspace_dimensions() as i64;
        if k.rem_euclid(2) == 0 { normal.negative() } else { Ok(normal) }
    }
    pub fn decode_ipns_tangent_vga_normal(&self, b: &Subspace) -> Result<Subspace> {
        if b.subspace_dimensions() == 1 {
            let s = b.to_vector()?;
            return self.euclidean_space_base().scalar(-self.eo_coefficient(s.as_slice()));
        }
        self.ipns_tangent_normal_core(b)
    }
    pub fn decode_ipns_hyper_sphere_vga_normal(&self, b: &Subspace) -> Result<Subspace> {
        self.euclidean_space_base().scalar(-self.hyper_sphere_ei_weight(b)?)
    }
    pub fn decode_ipns_round_vga_normal(&self, b: &Subspace) -> Result<Subspace> {
        self.get_cga_euclidean_part(&self.contract_ei(b)?.times(self.n_parity_sign() * self.ipw())?)
    }
    pub fn decode_ipns_blade_vga_normal(&self, b: &Subspace) -> Result<Subspace> {
        match self.get_ipns_blade_kind(b)? {
            CGaBladeKind::Round => self.decode_ipns_round_vga_normal(b),
            CGaBladeKind::Tangent => self.decode_ipns_tangent_vga_normal(b),
            CGaBladeKind::Flat => self.decode_ipns_flat_vga_normal(b),
            CGaBladeKind::Direction => self.decode_ipns_direction_vga_normal(b),
            CGaBladeKind::Undefined => Err(value("Invalid or undefined IPNS subspace kind.")),
        }
    }

    // ---------------------------------------------------------------- weights
    fn euclidean_norm_of_vector(&self, b: &Subspace) -> Result<f64> {
        let s = b.to_vector()?;
        Ok(norm(&self.euclidean_coordinates(s.as_slice())))
    }
    pub fn decode_opns_direction_weight(&self, b: &Subspace) -> Result<f64> {
        Ok(self.contract_eo(b)?.magnitude())
    }
    pub fn decode_opns_hyper_plane_weight(&self, b: &Subspace) -> Result<f64> {
        self.decode_ipns_hyper_plane_weight(&b.ga_dual(1.0)?)
    }
    pub fn decode_opns_flat_weight(&self, b: &Subspace) -> Result<f64> {
        Ok(self.contract_eo(&self.contract_ei(b)?)?.magnitude())
    }
    pub fn decode_opns_tangent_weight(&self, b: &Subspace) -> Result<f64> {
        Ok(self.contract_ei(b)?.magnitude())
    }
    pub fn decode_opns_hyper_sphere_weight(&self, b: &Subspace) -> Result<f64> {
        Ok(self.contract_ei(b)?.magnitude())
    }
    pub fn decode_opns_round_weight(&self, b: &Subspace) -> Result<f64> {
        Ok(self.contract_ei(b)?.magnitude())
    }
    pub fn decode_opns_blade_weight(&self, b: &Subspace) -> Result<f64> {
        match self.get_opns_blade_kind(b)? {
            CGaBladeKind::Round | CGaBladeKind::Tangent => Ok(self.contract_ei(b)?.magnitude()),
            CGaBladeKind::Flat => Ok(self.contract_eo(&self.contract_ei(b)?)?.magnitude()),
            CGaBladeKind::Direction => Ok(self.contract_eo(b)?.magnitude()),
            CGaBladeKind::Undefined => Err(value("")),
        }
    }
    pub fn decode_ipns_direction_weight(&self, b: &Subspace) -> Result<f64> {
        Ok(self.contract_eo(b)?.magnitude())
    }
    pub fn decode_ipns_hyper_plane_weight(&self, b: &Subspace) -> Result<f64> {
        self.euclidean_norm_of_vector(b)
    }
    pub fn decode_ipns_flat_weight(&self, b: &Subspace) -> Result<f64> {
        if b.subspace_dimensions() == 1 {
            return self.euclidean_norm_of_vector(b);
        }
        Ok(self.get_cga_euclidean_part(b)?.magnitude())
    }
    pub fn decode_ipns_tangent_weight(&self, b: &Subspace) -> Result<f64> {
        Ok(self.contract_ei(b)?.magnitude())
    }
    pub fn decode_ipns_hyper_sphere_weight(&self, b: &Subspace) -> Result<f64> {
        if self.witt() {
            return Ok(b.to_vector()?[EO_INDEX].abs());
        }
        Ok(b.get_cga_vector_eo_scalar()?.abs())
    }
    pub fn decode_ipns_round_weight(&self, b: &Subspace) -> Result<f64> {
        Ok(self.contract_ei(b)?.magnitude())
    }
    pub fn decode_ipns_blade_weight(&self, b: &Subspace) -> Result<f64> {
        match self.get_ipns_blade_kind(b)? {
            CGaBladeKind::Round => self.decode_ipns_round_weight(b),
            CGaBladeKind::Tangent => self.decode_ipns_tangent_weight(b),
            CGaBladeKind::Flat => self.decode_ipns_flat_weight(b),
            CGaBladeKind::Direction => self.decode_ipns_direction_weight(b),
            CGaBladeKind::Undefined => Err(value("Invalid or undefined IPNS subspace kind.")),
        }
    }
    pub fn decode_direction_weight(&self, b: &Subspace) -> Result<f64> {
        Ok(self.contract_eo(b)?.magnitude())
    }
    pub fn decode_flat_weight(&self, b: &Subspace) -> Result<f64> {
        let (wz, cz) = (self.is_ei_wedge_zero(b), self.is_ei_contraction_zero(b));
        if wz && !cz {
            return self.decode_opns_flat_weight(b);
        }
        if !wz && cz {
            return self.decode_ipns_flat_weight(b);
        }
        Err(runtime("The CGA blade is not a flat!"))
    }
    pub fn decode_tangent_weight(&self, b: &Subspace) -> Result<f64> {
        Ok(self.contract_ei(b)?.magnitude())
    }
    pub fn decode_round_weight(&self, b: &Subspace) -> Result<f64> {
        Ok(self.contract_ei(b)?.magnitude())
    }
    pub fn decode_blade_weight(&self, b: &Subspace) -> Result<f64> {
        let (wz, cz) = (self.is_ei_wedge_zero(b), self.is_ei_contraction_zero(b));
        if wz && cz {
            return Ok(self.contract_eo(b)?.magnitude());
        }
        if wz && !cz {
            return Ok(self.contract_eo(&self.contract_ei(b)?)?.magnitude());
        }
        if !wz && cz {
            return Ok(self.get_cga_euclidean_part(b)?.magnitude());
        }
        Ok(self.contract_ei(b)?.magnitude())
    }

    // ---------------------------------------------------------------- centers
    pub fn decode_opns_hyper_plane_center(&self, b: &Subspace, probe: Option<&[f64]>) -> Result<Vector> {
        self.decode_ipns_hyper_plane_center(&b.ga_dual(1.0)?, probe)
    }
    pub fn decode_opns_flat_center(&self, b: &Subspace, probe: Option<&[f64]>) -> Result<Vector> {
        let v = b.project_vector(&self.probe_vector(probe)?)?;
        self.extract_euclidean_point(v.as_slice(), self.eo_coefficient(v.as_slice()))
    }
    pub fn decode_opns_tangent_center(&self, b: &Subspace) -> Result<Vector> {
        Ok(self.decode_round(b, false, true)?.0)
    }
    pub fn decode_opns_hyper_sphere_center(&self, b: &Subspace) -> Result<Vector> {
        self.decode_ipns_hyper_sphere_center(&b.ga_dual(1.0)?)
    }
    pub fn decode_opns_round_center(&self, b: &Subspace) -> Result<Vector> {
        Ok(self.decode_round(b, false, false)?.0)
    }
    pub fn decode_opns_blade_center(&self, b: &Subspace, probe: Option<&[f64]>) -> Result<Vector> {
        match self.get_opns_blade_kind(b)? {
            CGaBladeKind::Round => self.decode_opns_round_center(b),
            CGaBladeKind::Tangent => self.decode_opns_tangent_center(b),
            CGaBladeKind::Flat => self.decode_opns_flat_center(b, probe),
            CGaBladeKind::Direction => Ok(Vector::zeros(self.n_euc())),
            CGaBladeKind::Undefined => Err(value("Invalid or undefined OPNS subspace kind.")),
        }
    }
    pub fn decode_ipns_hyper_plane_center(&self, b: &Subspace, probe: Option<&[f64]>) -> Result<Vector> {
        self.ipns_hyper_plane_center_core(b.to_vector()?.as_slice(), probe)
    }
    pub fn decode_ipns_flat_center(&self, b: &Subspace, probe: Option<&[f64]>) -> Result<Vector> {
        if b.subspace_dimensions() == 1 {
            return self.ipns_hyper_plane_center_core(b.to_vector()?.as_slice(), probe);
        }
        let v = b.reject_vector(&self.probe_vector(probe)?)?;
        self.extract_euclidean_point(v.as_slice(), self.eo_coefficient(v.as_slice()))
    }
    pub fn decode_ipns_tangent_center(&self, b: &Subspace) -> Result<Vector> {
        Ok(self.decode_round(b, false, true)?.0)
    }
    pub fn decode_ipns_round_center(&self, b: &Subspace) -> Result<Vector> {
        Ok(self.decode_round(b, false, false)?.0)
    }
    pub fn decode_ipns_blade_center(&self, b: &Subspace, probe: Option<&[f64]>) -> Result<Vector> {
        match self.get_ipns_blade_kind(b)? {
            CGaBladeKind::Round => self.decode_ipns_round_center(b),
            CGaBladeKind::Tangent => self.decode_ipns_tangent_center(b),
            CGaBladeKind::Flat => self.decode_ipns_flat_center(b, probe),
            CGaBladeKind::Direction => Ok(Vector::zeros(self.n_euc())),
            CGaBladeKind::Undefined => Err(value("Invalid or undefined IPNS subspace kind.")),
        }
    }
    pub fn decode_opns_hyper_sphere_weight_and_center(&self, b: &Subspace) -> Result<WeightAndCenter> {
        self.decode_ipns_hyper_sphere_weight_and_center(&b.ga_dual(1.0)?)
    }
    pub fn decode_opns_hyper_sphere_center_and_squared_radius(&self, b: &Subspace) -> Result<CenterAndSquaredRadius> {
        self.decode_ipns_hyper_sphere_center_and_squared_radius(&b.ga_dual(1.0)?)
    }
    pub fn decode_opns_round_center_and_squared_radius(&self, b: &Subspace) -> Result<CenterAndSquaredRadius> {
        let (center, squared_radius) = self.decode_round(b, false, false)?;
        Ok(CenterAndSquaredRadius { center, squared_radius })
    }
    pub fn decode_ipns_round_center_and_squared_radius(&self, b: &Subspace) -> Result<CenterAndSquaredRadius> {
        let (center, squared_radius) = self.decode_round(b, true, false)?;
        Ok(CenterAndSquaredRadius { center, squared_radius })
    }

    // ---------------------------------------------------------------- radii
    pub fn decode_opns_hyper_sphere_squared_radius(&self, b: &Subspace) -> Result<f64> {
        self.decode_ipns_hyper_sphere_squared_radius(&b.ga_dual(1.0)?)
    }
    pub fn decode_opns_round_squared_radius(&self, b: &Subspace) -> Result<f64> {
        Ok(self.decode_round(b, false, false)?.1)
    }
    pub fn decode_opns_blade_squared_radius(&self, b: &Subspace) -> Result<f64> {
        match self.get_opns_blade_kind(b)? {
            CGaBladeKind::Round => self.decode_opns_round_squared_radius(b),
            CGaBladeKind::Undefined => Err(value("Invalid or undefined OPNS subspace kind.")),
            _ => Ok(0.0),
        }
    }
    pub fn decode_ipns_round_squared_radius(&self, b: &Subspace) -> Result<f64> {
        Ok(self.decode_round(b, true, false)?.1)
    }
    pub fn decode_ipns_blade_squared_radius(&self, b: &Subspace) -> Result<f64> {
        match self.get_ipns_blade_kind(b)? {
            CGaBladeKind::Round => self.decode_ipns_round_squared_radius(b),
            CGaBladeKind::Undefined => Err(value("Invalid or undefined IPNS subspace kind.")),
            _ => Ok(0.0),
        }
    }

    // ---------------------------------------------------------------- distances and containment
    pub fn opns_flat_contains_point(&self, b: &Subspace, point: &[f64]) -> Result<bool> {
        Ok(self.opns_flat_distance_to_point(b, point)?.abs() <= self.tolerances().geometric)
    }
    pub fn opns_round_contains_point(&self, b: &Subspace, point: &[f64]) -> Result<bool> {
        let radius = self.decode_opns_round_squared_radius(b)?.abs().sqrt();
        Ok(self.opns_round_distance_to_point(b, point)?.abs() <= self.tolerances().geometric * radius.max(1.0))
    }
    pub fn ipns_flat_contains_point(&self, b: &Subspace, point: &[f64]) -> Result<bool> {
        self.is_point_metric_orthogonal_to(b, point)
    }
    pub fn ipns_round_contains_point(&self, b: &Subspace, point: &[f64]) -> Result<bool> {
        self.is_point_metric_orthogonal_to(b, point)
    }
    fn dist(p: &[f64], c: &Vector) -> f64 {
        p.iter().zip(c.iter()).map(|(a, b)| (a - b) * (a - b)).sum::<f64>().sqrt()
    }
    pub fn opns_flat_distance_to_point(&self, b: &Subspace, point: &[f64]) -> Result<f64> {
        Ok(Self::dist(point, &self.decode_opns_flat_center(b, Some(point))?))
    }
    pub fn opns_tangent_distance_to_point(&self, b: &Subspace, point: &[f64]) -> Result<f64> {
        Ok(Self::dist(point, &self.decode_opns_tangent_center(b)?))
    }
    pub fn opns_round_distance_to_point(&self, b: &Subspace, point: &[f64]) -> Result<f64> {
        let cr = self.decode_opns_round_center_and_squared_radius(b)?;
        let radius = if cr.squared_radius > 0.0 { cr.squared_radius.sqrt() } else { 0.0 };
        let att = self.decode_opns_round_vga_attitude(b)?;
        let v = Vector::from_iterator(point.len(), point.iter().zip(cr.center.iter()).map(|(a, c)| a - c));
        let v_par = att.project_vector(&v)?;
        let mut v_perp_sq = 0.0;
        for i in 0..v.len() {
            let d = v[i] - v_par[i];
            v_perp_sq += d * d;
        }
        let to_boundary = v_par.norm() - radius;
        Ok((v_perp_sq + to_boundary * to_boundary).sqrt())
    }
    pub fn ipns_flat_distance_to_point(&self, b: &Subspace, point: &[f64]) -> Result<f64> {
        Ok(Self::dist(point, &self.decode_ipns_flat_center(b, Some(point))?))
    }
    pub fn ipns_tangent_distance_to_point(&self, b: &Subspace, point: &[f64]) -> Result<f64> {
        Ok(Self::dist(point, &self.decode_ipns_tangent_center(b)?))
    }
    pub fn ipns_round_distance_to_point(&self, b: &Subspace, point: &[f64]) -> Result<f64> {
        let cr = self.decode_ipns_round_center_and_squared_radius(b)?;
        let radius = if cr.squared_radius > 0.0 { cr.squared_radius.sqrt() } else { 0.0 };
        let normal = self.decode_ipns_round_vga_normal(b)?;
        let v = Vector::from_iterator(point.len(), point.iter().zip(cr.center.iter()).map(|(a, c)| a - c));
        let v_perp = normal.project_vector(&v)?;
        let mut v_par_sq = 0.0;
        for i in 0..v.len() {
            let d = v[i] - v_perp[i];
            v_par_sq += d * d;
        }
        let to_boundary = v_par_sq.sqrt() - radius;
        Ok((v_perp.dot(&v_perp) + to_boundary * to_boundary).sqrt())
    }

    // ---------------------------------------------------------------- supporting simplex
    pub fn decode_opns_flat_simplex_points(&self, b: &Subspace) -> Result<Vec<Vector>> {
        self.decode_opns_flat(b, None)?.get_supporting_simplex_points(None)
    }
    pub fn decode_opns_round_simplex_points(&self, b: &Subspace) -> Result<Vec<Vector>> {
        self.decode_opns_round(b)?.get_supporting_simplex_points(None)
    }
    pub fn decode_ipns_flat_simplex_points(&self, b: &Subspace) -> Result<Vec<Vector>> {
        self.decode_ipns_flat(b, None)?.get_supporting_simplex_points(None)
    }
    pub fn decode_ipns_round_simplex_points(&self, b: &Subspace) -> Result<Vec<Vector>> {
        self.decode_ipns_round(b)?.get_supporting_simplex_points(None)
    }

    // ---------------------------------------------------------------- blade conversion
    pub fn opns_direction_to_flat(&self, b: &Subspace, center: &[f64]) -> Result<Subspace> {
        self.opns_flat(center, &self.decode_opns_direction(b)?.get_vga_attitude(false)?, 1.0)
    }
    pub fn opns_direction_to_tangent(&self, b: &Subspace, center: &[f64]) -> Result<Subspace> {
        self.opns_tangent(center, &self.decode_opns_direction(b)?.get_vga_attitude(false)?, 1.0)
    }
    pub fn opns_direction_to_round(&self, b: &Subspace, center: &[f64], squared_radius: f64) -> Result<Subspace> {
        self.opns_round(center, &self.decode_opns_direction(b)?.get_vga_attitude(false)?, squared_radius, 1.0)
    }
    pub fn opns_flat_to_direction(&self, b: &Subspace) -> Result<Subspace> {
        self.opns_direction(&self.decode_opns_flat_vga_attitude(b)?, 1.0)
    }
    pub fn opns_flat_to_tangent(&self, b: &Subspace, probe: Option<&[f64]>) -> Result<Subspace> {
        self.decode_opns_flat(b, probe)?.get_opns_tangent_blade()
    }
    pub fn opns_flat_to_round(&self, b: &Subspace, squared_radius: f64, probe: Option<&[f64]>) -> Result<Subspace> {
        let c = self.decode_opns_flat(b, probe)?;
        self.opns_round(c.center.as_slice(), &c.get_vga_attitude(false)?, squared_radius, 1.0)
    }
    pub fn opns_tangent_to_direction(&self, b: &Subspace) -> Result<Subspace> {
        self.opns_direction(&self.decode_opns_tangent_vga_attitude(b)?, 1.0)
    }
    pub fn opns_tangent_to_flat(&self, b: &Subspace) -> Result<Subspace> {
        self.decode_opns_tangent(b)?.get_opns_flat_blade()
    }
    pub fn opns_tangent_to_round(&self, b: &Subspace, squared_radius: f64) -> Result<Subspace> {
        let c = self.decode_opns_tangent(b)?;
        self.opns_round(c.center.as_slice(), &c.get_vga_attitude(false)?, squared_radius, 1.0)
    }
    pub fn opns_round_to_direction(&self, b: &Subspace) -> Result<Subspace> {
        self.opns_direction(&self.decode_opns_round_vga_attitude(b)?, 1.0)
    }
    pub fn opns_round_to_flat(&self, b: &Subspace) -> Result<Subspace> {
        let c = self.contract_ei(b)?;
        self.opns_flat(self.decode_round(b, false, false)?.0.as_slice(), &self.get_cga_euclidean_part(&c)?, 1.0)
    }
    pub fn opns_round_to_tangent(&self, b: &Subspace) -> Result<Subspace> {
        let c = self.contract_ei(b)?;
        self.opns_tangent(self.decode_round(b, false, false)?.0.as_slice(), &self.get_cga_euclidean_part(&c)?, 1.0)
    }
    pub fn ipns_direction_to_flat(&self, b: &Subspace, center: &[f64]) -> Result<Subspace> {
        self.ipns_flat(center, &self.decode_ipns_direction(b)?.get_vga_attitude(false)?, 1.0)
    }
    pub fn ipns_direction_to_tangent(&self, b: &Subspace, center: &[f64]) -> Result<Subspace> {
        self.ipns_tangent(center, &self.decode_ipns_direction(b)?.get_vga_attitude(false)?, 1.0)
    }
    pub fn ipns_direction_to_round(&self, b: &Subspace, center: &[f64], squared_radius: f64) -> Result<Subspace> {
        self.ipns_round(center, &self.decode_ipns_direction(b)?.get_vga_attitude(false)?, squared_radius, 1.0)
    }
    pub fn ipns_flat_to_direction(&self, b: &Subspace) -> Result<Subspace> {
        self.ipns_direction(&self.decode_ipns_flat_vga_attitude(b)?, 1.0)
    }
    pub fn ipns_flat_to_tangent(&self, b: &Subspace, probe: Option<&[f64]>) -> Result<Subspace> {
        self.decode_ipns_flat(b, probe)?.get_ipns_tangent_blade()
    }
    pub fn ipns_flat_to_round(&self, b: &Subspace, squared_radius: f64, probe: Option<&[f64]>) -> Result<Subspace> {
        let c = self.decode_ipns_flat(b, probe)?;
        self.ipns_round(c.center.as_slice(), &c.get_vga_attitude(false)?, squared_radius, 1.0)
    }
    pub fn ipns_tangent_to_direction(&self, b: &Subspace) -> Result<Subspace> {
        self.ipns_direction(&self.decode_ipns_tangent_vga_attitude(b)?, 1.0)
    }
    pub fn ipns_tangent_to_flat(&self, b: &Subspace) -> Result<Subspace> {
        self.decode_ipns_tangent(b)?.get_ipns_flat_blade()
    }
    pub fn ipns_tangent_to_round(&self, b: &Subspace, squared_radius: f64) -> Result<Subspace> {
        let c = self.decode_ipns_tangent(b)?;
        self.ipns_round(c.center.as_slice(), &c.get_vga_attitude(false)?, squared_radius, 1.0)
    }
    pub fn ipns_round_to_direction(&self, b: &Subspace) -> Result<Subspace> {
        self.ipns_direction(&self.decode_ipns_round_vga_attitude(b)?, 1.0)
    }
    pub fn ipns_round_to_flat(&self, b: &Subspace) -> Result<Subspace> {
        let c = self.contract_ei(b)?;
        self.ipns_flat(self.decode_round(b, false, false)?.0.as_slice(), &self.ipns_round_attitude_from_contraction(&c)?, 1.0)
    }
    pub fn ipns_round_to_tangent(&self, b: &Subspace) -> Result<Subspace> {
        let c = self.contract_ei(b)?;
        self.ipns_tangent(self.decode_round(b, false, false)?.0.as_slice(), &self.ipns_round_attitude_from_contraction(&c)?, 1.0)
    }

    // ---------------------------------------------------------------- normalization
    fn normalized(&self, b: &Subspace, weight: f64) -> Result<Subspace> {
        if weight.abs() <= self.tolerances().zero { Ok(b.clone()) } else { b.divide(weight) }
    }
    pub fn normalize_opns_direction(&self, b: &Subspace) -> Result<Subspace> {
        self.normalized(b, self.decode_opns_direction_weight(b)?)
    }
    pub fn normalize_opns_flat(&self, b: &Subspace) -> Result<Subspace> {
        self.normalized(b, self.decode_opns_flat_weight(b)?)
    }
    pub fn normalize_opns_tangent(&self, b: &Subspace) -> Result<Subspace> {
        self.normalized(b, self.decode_opns_tangent_weight(b)?)
    }
    pub fn normalize_opns_round(&self, b: &Subspace) -> Result<Subspace> {
        self.normalized(b, self.decode_opns_round_weight(b)?)
    }
    pub fn normalize_opns_blade(&self, b: &Subspace) -> Result<Subspace> {
        self.normalized(b, self.decode_opns_blade_weight(b)?)
    }
    pub fn normalize_ipns_direction(&self, b: &Subspace) -> Result<Subspace> {
        self.normalized(b, self.decode_ipns_direction_weight(b)?)
    }
    pub fn normalize_ipns_flat(&self, b: &Subspace) -> Result<Subspace> {
        self.normalized(b, self.decode_ipns_flat_weight(b)?)
    }
    pub fn normalize_ipns_tangent(&self, b: &Subspace) -> Result<Subspace> {
        self.normalized(b, self.decode_ipns_tangent_weight(b)?)
    }
    pub fn normalize_ipns_round(&self, b: &Subspace) -> Result<Subspace> {
        self.normalized(b, self.decode_ipns_round_weight(b)?)
    }
    pub fn normalize_ipns_blade(&self, b: &Subspace) -> Result<Subspace> {
        self.normalized(b, self.decode_ipns_blade_weight(b)?)
    }
    pub fn normalize_direction(&self, b: &Subspace) -> Result<Subspace> {
        self.normalized(b, self.decode_direction_weight(b)?)
    }
    pub fn normalize_flat(&self, b: &Subspace) -> Result<Subspace> {
        self.normalized(b, self.decode_flat_weight(b)?)
    }
    pub fn normalize_tangent(&self, b: &Subspace) -> Result<Subspace> {
        self.normalized(b, self.decode_tangent_weight(b)?)
    }
    pub fn normalize_round(&self, b: &Subspace) -> Result<Subspace> {
        self.normalized(b, self.decode_round_weight(b)?)
    }
    pub fn normalize_blade(&self, b: &Subspace) -> Result<Subspace> {
        self.normalized(b, self.decode_blade_weight(b)?)
    }

    // ---------------------------------------------------------------- internal helpers
    /// `∞ ∧ X = 0`: the residual of the e_∞ direction after projecting on the orthonormal basis.
    pub(crate) fn is_ei_wedge_zero(&self, b: &Subspace) -> bool {
        let dim = self.dim();
        let k = b.subspace_dimensions();
        if k >= dim || b.weight() == 0.0 {
            return true;
        }
        if k == 0 {
            return false;
        }
        let q = b.basis_matrix();
        let mut r = vec![0.0; dim];
        let tol;
        if self.witt() {
            r[NEG_EI_INDEX] = 1.0;
            for j in 0..k {
                let c = q[(NEG_EI_INDEX, j)];
                if c == 0.0 {
                    continue;
                }
                for i in 0..dim {
                    r[i] -= c * q[(i, j)];
                }
            }
            tol = self.tolerances().geometric;
        } else {
            let (ep, em) = (self.0.e_plus_index, self.0.e_minus_index);
            r[ep] = 1.0;
            r[em] = 1.0;
            for j in 0..k {
                let c = q[(ep, j)] + q[(em, j)];
                if c == 0.0 {
                    continue;
                }
                for i in 0..dim {
                    r[i] -= c * q[(i, j)];
                }
            }
            tol = self.tolerances().geometric * 2f64.sqrt();
        }
        let mut res_sq = 0.0;
        for x in &r {
            res_sq += x * x;
        }
        res_sq.sqrt() <= tol
    }
    /// `∞ ⌋ X = 0`.
    pub(crate) fn is_ei_contraction_zero(&self, b: &Subspace) -> bool {
        let k = b.subspace_dimensions();
        if k == 0 || b.weight() == 0.0 {
            return true;
        }
        let q = b.basis_matrix();
        let mut s = 0.0;
        if self.witt() {
            for j in 0..k {
                let c = q[(EO_INDEX, j)];
                s += c * c;
            }
            return s.sqrt() <= self.tolerances().geometric;
        }
        let (ep, em) = (self.0.e_plus_index, self.0.e_minus_index);
        for j in 0..k {
            let c = q[(ep, j)] - q[(em, j)];
            s += c * c;
        }
        s.sqrt() <= self.tolerances().geometric * 2f64.sqrt()
    }
    fn ipns_hyper_plane_vga_normal_core(&self, s: &[f64]) -> Result<Subspace> {
        let n = self.n_euc();
        let d = Vector::from_vec(self.euclidean_coordinates(s));
        let sign = if (n as i64 - 1).rem_euclid(2) == 0 { -1.0 } else { 1.0 };
        let normal = self.euclidean_space_base().vector(&d, sign)?;
        if normal.subspace_dimensions() != 1 {
            return Err(runtime("Degenerate hyperplane: zero Euclidean normal component."));
        }
        Ok(normal)
    }
    fn ipns_hyper_plane_center_core(&self, s: &[f64], probe: Option<&[f64]>) -> Result<Vector> {
        let n = self.n_euc();
        let e = self.euclidean_coordinates(s);
        let mut n_sq = 0.0;
        for x in &e {
            n_sq += x * x;
        }
        let delta = if self.witt() {
            -s[NEG_EI_INDEX]
        } else {
            0.5 * (s[self.0.e_plus_index] + s[self.0.e_minus_index])
        };
        if !(n_sq.sqrt() > self.tolerances().zero * delta.abs().max(1.0)) {
            return Err(runtime("Degenerate hyperplane: zero Euclidean normal component."));
        }
        match probe {
            None => {
                let f = delta / n_sq;
                Ok(Vector::from_iterator(n, e.iter().map(|x| f * x)))
            }
            Some(q) => {
                if q.len() != n {
                    return Err(value(format!("Probe point dimension must be {}.", n)));
                }
                let mut n_dot_q = 0.0;
                for i in 0..n {
                    n_dot_q += e[i] * q[i];
                }
                let g = (n_dot_q - delta) / n_sq;
                Ok(Vector::from_iterator(n, (0..n).map(|i| q[i] - g * e[i])))
            }
        }
    }
    fn ipns_round_attitude_from_contraction(&self, c: &Subspace) -> Result<Subspace> {
        self.get_cga_euclidean_part(&c.times(self.n_parity_sign() * self.ipw())?)?.ga_undual(1.0)
    }
    fn is_point_metric_orthogonal_to(&self, b: &Subspace, point: &[f64]) -> Result<bool> {
        if b.subspace_dimensions() == 0 {
            return Ok(true);
        }
        let p = self.point(point, 1.0)?.to_vector()?;
        let cross = b.get_metric_cross_vector(&p)?;
        Ok(cross.norm() <= self.tolerances().geometric * p.norm())
    }
    fn is_origin_weight_significant(w: f64, v: &[f64]) -> bool {
        let m = v.iter().fold(0.0f64, |a, x| a.max(x.abs()));
        w.is_finite() && w.abs() > ORIGIN_WEIGHT_RELATIVE_TOLERANCE * m
    }
    /// Returns `(ok, w, center, squared_radius)`.
    fn try_decode_ipns_hyper_sphere_core(&self, s: &[f64]) -> (bool, f64, Vector, f64) {
        let n = self.n_euc();
        let (w, beta_term) = if self.witt() {
            (s[EO_INDEX], None)
        } else {
            let (sp, sm) = (s[self.0.e_plus_index], s[self.0.e_minus_index]);
            (sm - sp, Some(sp + sm))
        };
        let mut center = Vector::zeros(n);
        if !Self::is_origin_weight_significant(w, s) {
            return (false, w, center, 0.0);
        }
        let scale = 1.0 / w;
        let e = self.euclidean_coordinates(s);
        let mut c_sq = 0.0;
        for i in 0..n {
            let ci = e[i] * scale;
            center[i] = ci;
            c_sq += ci * ci;
        }
        let r_sq = match beta_term {
            Some(t) => c_sq - t * scale,
            None => c_sq + 2.0 * s[NEG_EI_INDEX] * scale,
        };
        let sq_r = if r_sq.abs() <= self.tolerances().zero * c_sq.max(1.0) { 0.0 } else { r_sq };
        (true, w, center, sq_r)
    }
    pub fn decode_ipns_hyper_sphere(&self, b: &Subspace) -> Result<Comp> {
        let (ok, w, center, sq_r) = self.try_decode_ipns_hyper_sphere_core(b.to_vector()?.as_slice());
        if !ok {
            return Err(runtime("Degenerate hypersphere: its e_o coefficient is zero."));
        }
        let att = self.euclidean_space_base().pseudoscalar(-w)?;
        if sq_r == 0.0 {
            return Ok(Comp::tangent_from_attitude(self, att, center));
        }
        Ok(Comp::round_from_attitude(self, att, center, sq_r))
    }
    pub fn decode_ipns_hyper_sphere_center(&self, b: &Subspace) -> Result<Vector> {
        let (ok, _, center, _) = self.try_decode_ipns_hyper_sphere_core(b.to_vector()?.as_slice());
        if !ok {
            return Err(runtime("Degenerate hypersphere: cannot extract center from zero weight."));
        }
        Ok(center)
    }
    pub fn decode_ipns_hyper_sphere_weight_and_center(&self, b: &Subspace) -> Result<WeightAndCenter> {
        let (ok, w, center, _) = self.try_decode_ipns_hyper_sphere_core(b.to_vector()?.as_slice());
        if !ok {
            return Err(runtime("Degenerate hypersphere: weight is zero."));
        }
        Ok(WeightAndCenter { weight: w.abs(), center })
    }
    pub fn decode_ipns_hyper_sphere_center_and_squared_radius(&self, b: &Subspace) -> Result<CenterAndSquaredRadius> {
        let (ok, _, center, sq_r) = self.try_decode_ipns_hyper_sphere_core(b.to_vector()?.as_slice());
        if !ok {
            return Err(runtime("Degenerate hypersphere: weight is zero."));
        }
        Ok(CenterAndSquaredRadius { center, squared_radius: sq_r })
    }
    pub fn decode_ipns_hyper_sphere_squared_radius(&self, b: &Subspace) -> Result<f64> {
        let (ok, _, _, sq_r) = self.try_decode_ipns_hyper_sphere_core(b.to_vector()?.as_slice());
        Ok(if ok { sq_r } else { 0.0 })
    }
    /// Centre and squared radius of a round or tangent, both independent of the weight of the blade.
    ///
    /// `is_ipns` changes only the sign of the squared radius. See [`super::rounds`].
    fn decode_round(&self, b: &Subspace, is_ipns: bool, is_tangent: bool) -> Result<(Vector, f64)> {
        let (center, squared_radius) = rounds::decode(&self.to_null_coordinates(b.basis_matrix()), is_tangent)?;
        Ok((center, if is_ipns { -squared_radius } else { squared_radius }))
    }
    fn extract_euclidean_point(&self, v: &[f64], w: f64) -> Result<Vector> {
        if !Self::is_origin_weight_significant(w, v) {
            return Err(runtime("CGA element is a pure direction with no center."));
        }
        let scale = 1.0 / w;
        let e = self.euclidean_coordinates(v);
        Ok(Vector::from_iterator(e.len(), e.iter().map(|x| x * scale)))
    }
    /// Unit normal of a grade-1 blade (the normal) or of a grade n−1 blade (the plane).
    fn get_plane_unit_normal(&self, plane: &Subspace) -> Result<Vec<f64>> {
        let n = self.n_euc();
        if plane.space_dimensions() != n {
            return Err(value(format!("Plane ambient dimension must be {}.", n)));
        }
        if plane.weight() == 0.0 {
            return Err(value("Plane blade has zero weight."));
        }
        let normal = if plane.subspace_dimensions() == 1 {
            plane.to_vector()?
        } else if plane.subspace_dimensions() + 1 == n {
            plane.ga_dual(1.0)?.to_vector()?
        } else {
            return Err(value("Expected a hyperplane (grade n−1) or its normal (grade 1)."));
        };
        let nn = normal.norm();
        if !(nn > self.tolerances().zero) {
            return Err(value("Plane normal is degenerate."));
        }
        Ok(normal.iter().map(|x| x / nn).collect())
    }
}
