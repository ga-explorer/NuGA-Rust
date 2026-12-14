//! Port of `nuga/bivectors/*`: one [`Bivector`] type covering `GrassmannBivector`,
//! `QuadraticBivector` and the Euclidean / Canonical / Sylvester / Witt subclasses.
//! Python's `*_in_place` mutators are replaced by the value-returning variants.
pub mod canonical;
pub mod plane_exponential;

use crate::error::{runtime_err, value_err, NugaError, Result};
use crate::kernels::linalg::{self as la, SkewPlane};
use crate::kernels::utils as U;
use crate::mat::{self, Mat, Vector};
use crate::rng::Rng;
use crate::spaces::{Kind, Space};
use crate::subspaces::Subspace;
use std::sync::{Arc, OnceLock};

pub const EXP_TAYLOR_MAX_TERMS: usize = 30;
const SPLIT: f64 = 134217729.0;
const INV_SQRT2: f64 = 0.7071067811865476;

/// Row-major flattening (NumPy `ravel()` order), so compensated sums match bit-for-bit.
fn ravel(m: &Mat) -> Vec<f64> {
    mat::to_row_vec(m)
}

fn frob_safe(m: &Mat) -> f64 {
    U::safe_norm(&Vector::from_vec(ravel(m)))
}

pub fn antisymmetric_part_times_two(x: &Mat) -> Mat {
    let mut r = x - x.transpose();
    r.fill_diagonal(0.0);
    r
}

/// Grassmann `to_exact_skew`: `tril(c,-1) - tril(c,-1)^T`.
pub fn to_exact_skew(c: &Mat) -> Mat {
    let lower = mat::tril(c, -1);
    &lower - lower.transpose()
}

/// Quadratic `to_exact_skew_dense`: `s - s^T` with `s = triu(0.5 (a - a^T), 1)`.
pub fn to_exact_skew_dense(a: &Mat) -> Result<Mat> {
    if a.nrows() != a.ncols() {
        return value_err("Bivector coefficient matrix must be square.");
    }
    let s = mat::triu(&((a - a.transpose()) * 0.5), 1);
    Ok(&s - s.transpose())
}

/// `-tr(A·B)/2` evaluated with error-free products and a Neumaier sum.
pub fn negative_half_trace_of_product(a: &Mat, b: &Mat) -> f64 {
    let x = ravel(&a.transpose());
    let y = ravel(b);
    let mut terms = Vec::with_capacity(2 * x.len());
    for i in 0..x.len() {
        let (xi, yi) = (x[i], y[i]);
        let p = xi * yi;
        let xs = SPLIT * xi;
        let xh = xs - (xs - xi);
        let xl = xi - xh;
        let ys = SPLIT * yi;
        let yh = ys - (ys - yi);
        let yl = yi - yh;
        let mut e = xh * yh - p + xh * yl + xl * yh + xl * yl;
        if !e.is_finite() {
            e = 0.0;
        }
        terms.push(p);
        terms.push(e);
    }
    -0.5 * U::neumaier_sum(&terms)
}

/// Pfaffian `(sign, log|pf|)` of a skew matrix by skew Gaussian elimination.
pub fn pfaffian(c: &Mat, zero_threshold: f64) -> (i32, f64) {
    let n = c.nrows();
    if n % 2 == 1 {
        return (0, f64::NEG_INFINITY);
    }
    let mut v = la::enforce_skew_symmetry(c);
    let mut log_abs = 0.0;
    let mut negative = false;
    let mut k = 0;
    while k + 1 < n {
        let mut p = k + 1;
        let mut best = v[(k + 1, k)].abs();
        for r in k + 2..n {
            if v[(r, k)].abs() > best {
                best = v[(r, k)].abs();
                p = r;
            }
        }
        if best <= zero_threshold {
            return (0, f64::NEG_INFINITY);
        }
        if p != k + 1 {
            v.swap_rows(k + 1, p);
            v.swap_columns(k + 1, p);
            negative = !negative;
        }
        let pivot = v[(k, k + 1)];
        log_abs += pivot.abs().ln();
        if pivot < 0.0 {
            negative = !negative;
        }
        if k + 2 < n {
            let m = n - k - 2;
            let tau = Vector::from_iterator(m, (0..m).map(|j| v[(k, k + 2 + j)] / pivot));
            let a_k1 = Vector::from_iterator(m, (0..m).map(|i| v[(k + 2 + i, k + 1)]));
            let upd = mat::outer(&tau, &a_k1) - mat::outer(&a_k1, &tau);
            let mut blk = v.view_mut((k + 2, k + 2), (m, m));
            blk += upd;
        }
        k += 2;
    }
    (if negative { -1 } else { 1 }, log_abs)
}

fn norm_inf(a: &Mat) -> f64 {
    (0..a.nrows()).map(|i| a.row(i).iter().map(|x| x.abs()).sum::<f64>()).fold(0.0, f64::max)
}

#[derive(Default)]
struct Caches {
    generator: OnceLock<Mat>,
    planes: OnceLock<Vec<SkewPlane>>,
    support_planes: OnceLock<Vec<SkewPlane>>,
    is_simple: OnceLock<bool>,
    support_projector: OnceLock<Mat>,
    range_solver: OnceLock<Mat>,
    blades: OnceLock<Vec<Subspace>>,
}

pub struct BivectorInner {
    space: Space,
    c: Mat,
    caches: Caches,
}

/// A bivector stored by its skew coefficient matrix `C` (`B = Σ_{i<j} C_ij e_i∧e_j`).
#[derive(Clone)]
pub struct Bivector(Arc<BivectorInner>);

impl std::fmt::Debug for Bivector {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "Bivector(n={}, |B|²={})", self.dimensions(), self.norm_squared())
    }
}

/// Orthonormal frame completed from canonical planes (`SchurReduction`).
pub struct SchurReduction {
    pub q: Mat,
    pub rates: Vec<f64>,
}

impl SchurReduction {
    pub fn new(planes: &[SkewPlane], n: usize) -> Self {
        let mut cols = vec![];
        for p in planes {
            cols.push(p.u1.clone());
            cols.push(p.u2.clone());
        }
        let mut q = if cols.is_empty() { Mat::zeros(n, 0) } else { mat::column_stack(&cols, n) };
        if q.ncols() < n {
            let svd = mat::svd_full(&(mat::eye(n) - &q * q.transpose()));
            let extra = mat::col_range(&svd.u, 0, n - q.ncols());
            q = mat::hstack(&[&q, &extra], n);
        }
        SchurReduction { q, rates: planes.iter().map(|p| p.w).collect() }
    }
    pub fn apply_forward_to_vector(&self, v: &Vector) -> Vector {
        self.q.transpose() * v
    }
    pub fn apply_inverse_to_vector(&self, x: &Vector) -> Vector {
        &self.q * x
    }
}

impl Bivector {
    // ================================================================ construction
    pub fn new(space: &Space, coefficient_matrix: &Mat) -> Result<Bivector> {
        let c = if space.is_grassmann() {
            to_exact_skew(&space.validate_bivector_matrix(coefficient_matrix)?)
        } else {
            let n = space.dimensions();
            if coefficient_matrix.shape() != (n, n) {
                return value_err(format!("Bivector coefficient matrix must be {n}×{n}."));
            }
            if !U::is_near_skew_symmetric(coefficient_matrix, space.tolerances().equivalence) {
                return value_err("Bivector coefficient matrix must be finite and skew-symmetric.");
            }
            to_exact_skew_dense(coefficient_matrix)?.add_scalar(0.0)
        };
        Ok(Bivector(Arc::new(BivectorInner { space: space.clone(), c, caches: Caches::default() })))
    }
    fn copy_of(&self, c: &Mat) -> Result<Bivector> {
        self.space().bivector(c)
    }
    fn is_quadratic(&self) -> bool {
        !self.space().is_grassmann()
    }
    /// True for spaces whose bivectors are `EuclideanBivector`s.
    fn is_euclidean_kind(&self) -> bool {
        matches!(self.space().kind(), Kind::Euclidean)
    }

    // ================================================================ properties
    pub fn space(&self) -> &Space {
        &self.0.space
    }
    pub fn base_space(&self) -> &Space {
        &self.0.space
    }
    pub fn dimensions(&self) -> usize {
        self.0.space.dimensions()
    }
    pub fn grade(&self) -> usize {
        2
    }
    pub fn coefficients_matrix(&self) -> &Mat {
        &self.0.c
    }
    pub fn generator_matrix(&self) -> &Mat {
        if !self.is_quadratic() {
            return &self.0.c;
        }
        self.0.caches.generator.get_or_init(|| {
            self.space()
                .bivector_isometry_generator_from_coefficients_matrix(&self.0.c)
                .expect("validated coefficient matrix")
        })
    }
    fn same(&self, other: &Bivector) -> Result<()> {
        if !self.space().is_same_metric(other.space()) {
            return value_err("Bivectors must belong to the same metric space.");
        }
        Ok(())
    }

    // ================================================================ arithmetic
    pub fn add(&self, other: &Bivector) -> Result<Bivector> {
        if !self.space().is_same_metric(other.space()) {
            return value_err(if self.is_quadratic() { "Cannot add bivectors from different metric spaces." } else { "Bivectors must belong to the same metric space." });
        }
        self.copy_of(&(&self.0.c + &other.0.c))
    }
    pub fn subtract(&self, other: &Bivector) -> Result<Bivector> {
        if !self.space().is_same_metric(other.space()) {
            return value_err(if self.is_quadratic() { "Cannot subtract bivectors from different metric spaces." } else { "Bivectors must belong to the same metric space." });
        }
        self.copy_of(&(&self.0.c - &other.0.c))
    }
    pub fn times(&self, s: f64) -> Result<Bivector> {
        self.copy_of(&(&self.0.c * s))
    }
    pub fn divide(&self, s: f64) -> Result<Bivector> {
        self.copy_of(&(&self.0.c / s))
    }
    pub fn negative(&self) -> Result<Bivector> {
        self.copy_of(&(&self.0.c * -1.0))
    }
    pub fn scale(&self, s: f64) -> Result<Bivector> {
        if !s.is_finite() {
            return value_err("Scale factor must be finite.");
        }
        self.times(s)
    }
    fn is_non_null_norm(&self, norm_squared: f64) -> bool {
        let coeff_norm_sq = 0.5 * U::dot_slices(self.0.c.as_slice(), self.0.c.as_slice());
        let mu = self.space().metric_entry_scale();
        norm_squared.abs() > self.space().tolerances().zero * mu * mu * coeff_norm_sq
    }
    pub fn normalize(&self) -> Result<Bivector> {
        if !self.is_quadratic() {
            let m = self.magnitude();
            return if m > 0.0 && m.is_finite() { self.copy_of(&(&self.0.c / m)) } else { self.copy_of(&self.0.c) };
        }
        let ns = self.norm_squared();
        if self.is_non_null_norm(ns) {
            self.copy_of(&(&self.0.c / ns.abs().sqrt()))
        } else {
            self.copy_of(&self.0.c)
        }
    }

    // ================================================================ norms / products
    pub fn norm_squared(&self) -> f64 {
        if !self.is_quadratic() {
            let r = ravel(&self.0.c);
            return 0.5 * U::dot2(&r, &r);
        }
        let g = self.generator_matrix();
        negative_half_trace_of_product(g, g)
    }
    pub fn magnitude(&self) -> f64 {
        if !self.is_quadratic() {
            return frob_safe(&self.0.c) * INV_SQRT2;
        }
        self.norm_squared().abs().sqrt()
    }
    pub fn quad_blade_norm_squared(&self) -> f64 {
        let ns = self.norm_squared();
        let g = self.generator_matrix();
        let sq = g * g;
        let tr4: f64 = sq.component_mul(&sq.transpose()).sum();
        2.0 * ns * ns - tr4
    }
    pub fn inner_product(&self, other: &Bivector) -> Result<f64> {
        self.same(other)?;
        if !self.is_quadratic() {
            return Ok(0.5 * U::dot2(&ravel(&self.0.c), &ravel(&other.0.c)));
        }
        Ok(negative_half_trace_of_product(self.generator_matrix(), other.generator_matrix()))
    }
    pub fn grassmann_distance_to(&self, other: &Bivector) -> Result<f64> {
        if other.dimensions() != self.dimensions() {
            return value_err("Bivectors must have the same dimensions.");
        }
        Ok(frob_safe(&(&self.0.c - &other.0.c)) * INV_SQRT2)
    }
    pub fn metric_distance_to(&self, other: &Bivector) -> Result<f64> {
        self.same(other)?;
        if !self.is_quadratic() {
            return self.grassmann_distance_to(other);
        }
        let d = self.generator_matrix() - other.generator_matrix();
        Ok(negative_half_trace_of_product(&d, &d).abs().sqrt())
    }
    pub fn euclidean_distance_to(&self, other: &Bivector) -> Result<f64> {
        self.same(other)?;
        let d = mat::triu(&(&self.0.c - &other.0.c), 1);
        Ok(d.iter().map(|x| x * x).sum::<f64>().sqrt())
    }
    /// `get_distance_to`: Grassmann distance for Grassmann bivectors, coefficient distance otherwise.
    pub fn get_distance_to(&self, other: &Bivector) -> Result<f64> {
        if self.is_quadratic() {
            self.euclidean_distance_to(other)
        } else {
            self.grassmann_distance_to(other)
        }
    }
    pub fn get_isometry_generator_matrix(&self) -> Mat {
        self.generator_matrix().clone()
    }
    pub fn get_2form_matrix(&self) -> Result<Mat> {
        if !self.is_quadratic() {
            return Ok(self.0.c.clone());
        }
        to_exact_skew_dense(&self.space().get_metric_weighted_column_vectors(self.generator_matrix()))
    }
    pub fn enumerate_indexed(&self) -> Vec<(usize, usize, f64)> {
        let n = self.dimensions();
        let mut out = vec![];
        for i in 0..n {
            for j in i + 1..n {
                out.push((i, j, self.0.c[(i, j)]));
            }
        }
        out
    }
    pub fn get_ga_basis_scalar_dictionary(&self, scaling_factor: f64) -> Vec<((usize, usize), f64)> {
        self.enumerate_indexed().into_iter().filter(|t| t.2 != 0.0).map(|(i, j, c)| ((i, j), scaling_factor * c)).collect()
    }
    pub fn determinant(&self) -> (i32, f64) {
        U::determinant_sign_in_place(&self.0.c, self.space().tolerances().zero)
    }
    pub fn pfaffian(&self) -> (i32, f64) {
        if !self.is_quadratic() || self.is_euclidean_kind() {
            if self.dimensions() % 2 == 1 {
                return (0, f64::NEG_INFINITY);
            }
            return pfaffian(&self.0.c, 0.0);
        }
        if self.dimensions() % 2 == 1 {
            return (0, f64::NEG_INFINITY);
        }
        let max_abs = mat::max_abs(&self.0.c);
        if max_abs == 0.0 {
            return (0, f64::NEG_INFINITY);
        }
        pfaffian(&self.0.c, self.space().tolerances().zero * max_abs)
    }
    pub fn pfaffian_value(&self) -> f64 {
        let (s, l) = self.pfaffian();
        if s == 0 {
            0.0
        } else {
            s as f64 * U::cs_exp(l)
        }
    }

    // ================================================================ blade structure
    /// Randomised simplicity test. NOTE: NumPy's PCG64 stream is replaced by `Rng`
    /// (xoshiro256**) with the same seed; the test is a tolerance check on random ±1 probes.
    pub fn is_simple_blade(&self) -> bool {
        let c = &self.0.c;
        let fro = c.norm();
        if fro == 0.0 {
            return true;
        }
        if !fro.is_finite() {
            return false;
        }
        let half = 0.5 * fro * fro;
        let mut rng = Rng::new(24301);
        let n = self.dimensions();
        for _ in 0..n.min(4) {
            let v = Vector::from_iterator(n, (0..n).map(|_| if rng.random() < 0.5 { -1.0 } else { 1.0 }));
            let u1 = c * &v;
            let u3 = c * (c * &u1);
            if (u3 + &u1 * half).norm() > self.space().tolerances().equivalence * half * fro * v.norm() {
                return false;
            }
        }
        true
    }
    fn is_simple_cached(&self) -> bool {
        *self.0.caches.is_simple.get_or_init(|| self.is_simple_blade())
    }
    pub fn is_simple_blade_deterministic(&self, tolerance: Option<f64>) -> Result<bool> {
        let planes = self.canonical_plane_list()?;
        if planes.len() <= 1 {
            return Ok(true);
        }
        let maxw = planes.iter().map(|p| p.w).fold(f64::NEG_INFINITY, f64::max);
        let thr = tolerance.unwrap_or(self.space().tolerances().zero) * maxw;
        Ok(planes.iter().filter(|p| p.w > thr).count() <= 1)
    }

    /// Canonical (mutually commuting, metric-invariant) planes `(u1, u2, w)`.
    pub fn canonical_plane_list(&self) -> Result<Vec<SkewPlane>> {
        if let Some(p) = self.0.caches.planes.get() {
            return Ok(p.clone());
        }
        let planes = match self.space().kind() {
            Kind::Grassmann | Kind::Euclidean => la::skew_planes(&self.0.c, None)?,
            Kind::Canonical(_) => canonical::compute_canonical_planes(self.space(), &self.0.c)?,
            _ => return Err(NugaError::NotImplemented("canonical_plane_list is defined for Grassmann, Euclidean and canonical bivectors; use decompose_to_blades().".into())),
        };
        let _ = self.0.caches.planes.set(planes.clone());
        Ok(planes)
    }
    fn support_planes(&self) -> Result<Vec<SkewPlane>> {
        if let Some(p) = self.0.caches.support_planes.get() {
            return Ok(p.clone());
        }
        let planes = self.canonical_plane_list()?;
        let maxw = planes.iter().map(|p| p.w).fold(0.0, f64::max);
        let thr = (self.dimensions() as f64 * f64::EPSILON).max(self.space().tolerances().rank) * maxw;
        let out: Vec<SkewPlane> = planes.into_iter().filter(|p| p.w > thr).collect();
        let _ = self.0.caches.support_planes.set(out.clone());
        Ok(out)
    }
    fn plane_subspaces(&self, planes: &[SkewPlane]) -> Result<Vec<Subspace>> {
        let n = self.dimensions();
        planes.iter().map(|p| self.space().subspace(&mat::column_stack(&[p.u1.clone(), p.u2.clone()], n), p.w, true)).collect()
    }
    pub fn get_canonical_subspaces(&self) -> Result<Vec<Subspace>> {
        let n = self.dimensions();
        let thr = self.space().tolerances().zero * mat::max_abs(&self.0.c);
        let mut out = vec![];
        for i in 0..n {
            for j in i + 1..n {
                let w = self.0.c[(i, j)];
                if w.abs() > thr {
                    let mut b = Mat::zeros(n, 2);
                    b[(i, 0)] = 1.0;
                    b[(j, 1)] = 1.0;
                    out.push(self.space().subspace(&b, w, true)?);
                }
            }
        }
        Ok(out)
    }
    /// `decompose_to_blades` / `get_commuting_subspaces` / `get_invariant_subspaces`.
    pub fn decompose_to_blades(&self) -> Result<Vec<Subspace>> {
        match self.space().kind() {
            Kind::Grassmann | Kind::Euclidean | Kind::Canonical(_) => self.plane_subspaces(&self.canonical_plane_list()?),
            Kind::Sylvester(_) | Kind::Witt(_) => {
                if let Some(b) = self.0.caches.blades.get() {
                    return Ok(b.clone());
                }
                let sp = self.space();
                let base = sp.base_metric_space().expect("Sylvester/Witt spaces have a base space");
                let base_biv = base.bivector_from_coefficients_matrix(&sp.map_bivector_to_base_space(&self.0.c))?;
                let mut blades = vec![];
                for bb in base_biv.decompose_to_blades()? {
                    let basis = sp.map_column_vectors_from_base_space(bb.basis_matrix());
                    blades.push(sp.subspace(&basis, bb.weight(), false)?);
                }
                let _ = self.0.caches.blades.set(blades.clone());
                Ok(blades)
            }
        }
    }
    pub fn get_commuting_subspaces(&self) -> Result<Vec<Subspace>> {
        self.decompose_to_blades()
    }
    pub fn get_invariant_subspaces(&self) -> Result<Vec<Subspace>> {
        self.decompose_to_blades()
    }
    pub fn get_schur_reduction(&self) -> Result<SchurReduction> {
        Ok(SchurReduction::new(&self.canonical_plane_list()?, self.dimensions()))
    }

    // ================================================================ exponentials
    pub fn exp(&self) -> Result<crate::similitudes::Similitude> {
        if !self.is_quadratic() {
            return self.space().similitude_from_skew_planes(&self.canonical_plane_list()?, 1.0);
        }
        self.space().similitude_from_bivector_coefficients_matrix(&self.0.c)
    }
    pub fn exp_as_matrix(&self) -> Result<Mat> {
        if !self.is_quadratic() {
            return Ok(la::exp_matrix_from_skew_planes(&self.canonical_plane_list()?, self.dimensions()));
        }
        let rotor = self.space().exp_of_isometry_generator_core(self.generator_matrix())?;
        if !mat::all_finite(&rotor) {
            return Err(NugaError::Overflow("The bivector exponential overflows double precision (a hyperbolic angle is too large).".into()));
        }
        Ok(rotor)
    }
    pub fn get_cayley_transform_rotor(&self) -> Result<Mat> {
        let l = self.generator_matrix();
        let n = l.nrows();
        let a = mat::eye(n) + l;
        let lu = mat::Lu::new(&a);
        let min_pivot = if n > 0 { lu.u_diag().iter().map(|x| x.abs()).fold(f64::INFINITY, f64::min) } else { f64::INFINITY };
        let thr = 64.0 * f64::EPSILON * n as f64 * 1f64.max(if n > 0 { norm_inf(&a) } else { 0.0 });
        if !(min_pivot > thr) {
            return runtime_err("Cayley transform singularity: the isometry generator has an eigenvalue at −1.");
        }
        lu.solve(&(mat::eye(n) - l))
    }
    pub fn apply_exponential(&self, t: f64, v: &Vector) -> Result<Vector> {
        let n = self.dimensions();
        if v.len() != n {
            return value_err("Vector dimensions must match the space dimensions.");
        }
        if !t.is_finite() {
            return value_err("The exponent t must be a finite number.");
        }
        if t == 0.0 {
            return Ok(v.clone());
        }
        let mut a = self.generator_matrix().clone();
        if t != 1.0 || !self.is_quadratic() {
            a *= t;
        }
        let ninf = if n > 0 { norm_inf(&a) } else { 0.0 };
        if !ninf.is_finite() {
            return runtime_err("The isometry generator matrix contains non-finite entries; the exponential is undefined.");
        }
        let step_limit = (n / 2).max(1) as f64;
        if ninf <= step_limit {
            let steps = (ninf.ceil() as usize).max(1);
            if steps > 1 {
                if self.is_quadratic() {
                    a *= 1.0 / steps as f64;
                } else {
                    a /= steps as f64;
                }
            }
            let mut cur = v.clone();
            for _ in 0..steps {
                let mut term = cur.clone();
                let mut total = cur.clone();
                for k in 1..=EXP_TAYLOR_MAX_TERMS {
                    term = &a * &term / k as f64;
                    total += &term;
                    if mat::vmax_abs(&term) <= f64::EPSILON * mat::vmax_abs(&total) {
                        break;
                    }
                }
                cur = total;
                if !cur.iter().all(|x| x.is_finite()) {
                    return Err(NugaError::Overflow(format!("exp(t*L)·v is not representable in double precision (||t*L||_inf = {}).", crate::subspaces::fmt_g6(ninf))));
                }
            }
            return Ok(cur);
        }
        let e = mat::expm(&a);
        if !mat::all_finite(&e) {
            return Err(NugaError::Overflow(format!("exp(t*L) is not representable in double precision (||t*L||_inf = {}).", crate::subspaces::fmt_g6(ninf))));
        }
        Ok(e * v)
    }
    pub fn apply_exponential_via_taylor(&self, v: &Vector) -> Result<Vector> {
        self.apply_exponential(1.0, v)
    }
    pub fn apply_exponential_via_krylov(&self, v: &Vector, t: f64, m: usize) -> Result<Vector> {
        let n = self.dimensions();
        if v.len() != n {
            return value_err("Vector dimensions must match the space dimensions.");
        }
        if !t.is_finite() {
            return value_err("The exponent t must be a finite number.");
        }
        if m < 1 {
            return value_err("The Krylov dimension must be at least 1.");
        }
        let m = m.min(n);
        let beta = U::safe_norm(v);
        if beta == 0.0 {
            return Ok(Vector::zeros(n));
        }
        if !beta.is_finite() {
            return value_err("Vector contains NaN or infinity.");
        }
        let l = self.generator_matrix();
        let l_norm = l.norm();
        if l_norm == 0.0 || t == 0.0 {
            return Ok(v.clone());
        }
        let mut basis = Mat::zeros(n, m + 1);
        let mut h = Mat::zeros(m + 1, m);
        let breakdown = 64.0 * f64::EPSILON * l_norm;
        basis.set_column(0, &(v * (1.0 / beta)));
        let mut k = 0;
        while k < m {
            let mut w = l * basis.column(k);
            for _ in 0..2 {
                for j in 0..=k {
                    let bj = basis.column(j).into_owned();
                    let hjk = U::dot(&bj, &w);
                    h[(j, k)] += hjk;
                    w -= bj * hjk;
                }
            }
            let hn = U::safe_norm(&w);
            h[(k + 1, k)] = hn;
            if hn <= breakdown {
                k += 1;
                break;
            }
            basis.set_column(k + 1, &(w * (1.0 / hn)));
            k += 1;
        }
        let e = mat::expm(&(h.view((0, 0), (k, k)).into_owned() * t));
        Ok(basis.columns(0, k) * (e.column(0) * beta))
    }
    pub fn apply_exponential_closed_form(&self, t: f64, v: &Vector) -> Result<Vector> {
        if self.is_quadratic() && !self.is_euclidean_kind() {
            return Err(NugaError::NotImplemented("apply_exponential_closed_form is defined for Grassmann and Euclidean bivectors.".into()));
        }
        if v.len() != self.dimensions() {
            return value_err("Vector dimensions must match the space dimensions.");
        }
        let planes: Vec<SkewPlane> = self.canonical_plane_list()?.into_iter().map(|p| SkewPlane { w: t * p.w, ..p }).collect();
        Ok(la::exp_matrix_from_skew_planes(&planes, self.dimensions()) * v)
    }

    // ================================================================ Lie algebra
    pub fn commutator(&self, b2: &Bivector) -> Result<Bivector> {
        self.same(b2)?;
        if !self.is_quadratic() {
            return self.copy_of(&antisymmetric_part_times_two(&(&self.0.c * &b2.0.c)));
        }
        let r = self.generator_matrix() * &b2.0.c - b2.generator_matrix() * &self.0.c;
        self.copy_of(&to_exact_skew_dense(&r)?)
    }
    pub fn adjoint_action(&self, b2: &Bivector) -> Result<Bivector> {
        self.commutator(b2)
    }
    pub fn killing_form(&self, other: &Bivector) -> Result<f64> {
        self.same(other)?;
        let n = self.dimensions();
        if n <= 2 {
            return Ok(0.0);
        }
        Ok(-2.0 * (n as f64 - 2.0) * self.inner_product(other)?)
    }
    fn bracket(&self, a_c: &Mat, a_l: &Mat, b_c: &Mat, b_l: &Mat) -> Result<(Mat, Mat)> {
        let out_c = to_exact_skew_dense(&(a_l * b_c - b_l * a_c))?;
        let out_l = self.space().bivector_isometry_generator_from_coefficients_matrix(&out_c)?;
        Ok((out_c, out_l))
    }
    pub fn bch_combinator(&self, y: &Bivector) -> Result<Bivector> {
        self.same(y)?;
        if !self.is_quadratic() {
            let (x, yc) = (&self.0.c, &y.0.c);
            let br = |a: &Mat, b: &Mat| antisymmetric_part_times_two(&(a * b));
            let xy = br(x, yc);
            let x_xy = br(x, &xy);
            let y_xy = br(yc, &xy);
            let y_x_xy = br(yc, &x_xy);
            let z = x + yc + &xy / 2.0 + &x_xy / 12.0 - &y_xy / 12.0 - &y_x_xy / 24.0;
            return self.copy_of(&z);
        }
        let (x_c, x_l) = (&self.0.c, self.generator_matrix());
        let (y_c, y_l) = (&y.0.c, y.generator_matrix());
        let (xy_c, xy_l) = self.bracket(x_c, x_l, y_c, y_l)?;
        let (x_xy_c, x_xy_l) = self.bracket(x_c, x_l, &xy_c, &xy_l)?;
        let (y_xy_c, _) = self.bracket(y_c, y_l, &xy_c, &xy_l)?;
        let (y_x_xy_c, _) = self.bracket(y_c, y_l, &x_xy_c, &x_xy_l)?;
        let mut z = x_c + y_c;
        z += &xy_c * (1.0 / 2.0);
        z += &x_xy_c * (1.0 / 12.0);
        z -= &y_xy_c * (1.0 / 12.0);
        z -= &y_x_xy_c * (1.0 / 24.0);
        self.copy_of(&z)
    }
    fn isometry_inverse(&self, r: &Mat) -> Mat {
        if self.space().is_euclidean() {
            return r.transpose();
        }
        self.space().metric_matrix_inverse() * self.space().get_metric_weighted_column_vectors(r).transpose()
    }
    fn slerp_via_rotors(&self, other: &Bivector, t: f64) -> Result<Bivector> {
        let sp = self.space();
        if !self.is_quadratic() {
            let r0 = self.exp_as_matrix()?;
            let r1 = other.exp_as_matrix()?;
            let rel = sp.bivector_matrix_from_rotor_matrix(&(r0.transpose() * &r1))? * t;
            let step = la::exp_matrix_from_skew_planes(&la::skew_planes(&rel, None)?, self.dimensions());
            return sp.bivector(&sp.bivector_matrix_from_rotor_matrix(&(r0 * step))?);
        }
        let r0 = self.exp_as_matrix()?;
        let r1 = other.exp_as_matrix()?;
        let rel = sp.bivector_isometry_generator_matrix_from_rotor_matrix(&(self.isometry_inverse(&r0) * &r1))? * t;
        let step = sp.exp_of_isometry_generator_core(&rel)?;
        let result_l = sp.bivector_isometry_generator_matrix_from_rotor_matrix(&(r0 * step))?;
        sp.bivector_from_isometry_generator_matrix(&result_l)
    }
    pub fn slerp(&self, other: &Bivector, t: f64) -> Result<Bivector> {
        self.same(other)?;
        if !t.is_finite() {
            return value_err("Interpolation parameter must be finite.");
        }
        if t <= 0.0 {
            return self.copy_of(&self.0.c);
        }
        if t >= 1.0 {
            return self.copy_of(&other.0.c);
        }
        if !self.is_quadratic() || self.space().is_pseudo_euclidean() {
            match self.slerp_via_rotors(other, t) {
                Ok(r) if mat::max_abs(&r.0.c).is_finite() => return Ok(r),
                Ok(_) => {}
                Err(NugaError::Value(_)) | Err(NugaError::Runtime(_)) | Err(NugaError::Overflow(_)) => {}
                Err(e) => return Err(e),
            }
        }
        let z = self.negative()?.bch_combinator(other)?.times(t)?;
        self.bch_combinator(&z)
    }

    // ================================================================ maps
    pub fn map_using(&self, m: &Mat) -> Result<Bivector> {
        let mc = m * &self.0.c * m.transpose();
        if !self.is_quadratic() {
            return self.copy_of(&la::enforce_skew_symmetry(&mc));
        }
        self.copy_of(&to_exact_skew_dense(&mc)?)
    }
    pub fn map_using_similitude(&self, s: &crate::similitudes::Similitude) -> Result<Bivector> {
        self.map_using(&s.get_similarity_matrix()?)
    }
    pub fn reflect_in_hyperplane(&self, normal: &Vector) -> Result<Bivector> {
        if normal.len() != self.dimensions() {
            return value_err("Normal vector dimension must match the space dimension.");
        }
        let nm = Mat::from_column_slice(normal.len(), 1, normal.as_slice());
        self.space().similitude(&nm, 1.0)?.map_bivector(self)
    }
    pub fn reflect_in_subspace(&self, sub: &Subspace) -> Result<Bivector> {
        let (n, k) = (self.dimensions(), sub.subspace_dimensions());
        if !self.is_quadratic() {
            if !self.space().is_same_metric(&sub.base_grassmann_space()) {
                return value_err("Subspace must belong to the same metric space.");
            }
        } else if !self.space().is_same_metric(sub.base_space()) {
            return value_err("Subspace must belong to the same metric space.");
        }
        if k == 0 || k == n {
            return self.copy_of(&self.0.c);
        }
        let (u, w) = if self.is_quadratic() { (sub.get_reciprocal_basis(), sub.metric_weighted_basis().clone()) } else { (sub.basis_matrix().clone(), sub.basis_matrix().clone()) };
        let v = &self.0.c * &w;
        let v3 = w.transpose() * &v;
        let y = &v * 2.0 - &u * v3 * 2.0;
        let x = &u * y.transpose();
        let upper = mat::triu(&(&x - x.transpose()), 1);
        self.copy_of(&(&self.0.c + &upper - upper.transpose()))
    }
    pub fn apply_matrix(&self, v: &Vector) -> Result<Vector> {
        if v.len() != self.dimensions() {
            return value_err("Vector dimensions must match the space dimensions.");
        }
        Ok(self.generator_matrix() * v)
    }
    pub fn left_contraction_with_vector(&self, v: &Vector) -> Result<Vector> {
        Ok(-self.apply_matrix(v)?)
    }
    pub fn right_contraction_with_vector(&self, v: &Vector) -> Result<Vector> {
        self.apply_matrix(v)
    }

    // ---------------------------------------------------------------- support projection
    fn rank_and_svd(&self, a: &Mat) -> (mat::Svd, usize, f64) {
        let n = self.dimensions();
        let svd = mat::svd_full(a);
        let rel = (n as f64 * f64::EPSILON).max(self.space().tolerances().rank);
        let thr = svd.s.first().map(|s| rel * s).unwrap_or(0.0);
        let rank = svd.s.iter().filter(|&&s| s > thr).count();
        (svd, rank, rel)
    }
    fn compute_support_solver(&self) -> Mat {
        let n = self.dimensions();
        let l = self.generator_matrix();
        let ml2 = self.space().get_metric_weighted_column_vectors(&(l * l));
        let svd = mat::svd_full(&ml2);
        let s_max = svd.s.first().copied().unwrap_or(0.0);
        let thr = (n as f64 * f64::EPSILON).max(self.space().tolerances().rank) * s_max;
        let f = Vector::from_iterator(svd.s.len(), svd.s.iter().map(|&s| if s > thr { 1.0 / s } else { 0.0 }));
        let pinv = svd.vt.transpose() * mat::scale_rows(&svd.u.transpose(), &f);
        self.space().get_metric_weighted_column_vectors(&pinv.transpose()).transpose()
    }
    fn compute_support_projector(&self) -> Result<Mat> {
        let n = self.dimensions();
        let l = self.generator_matrix();
        let (svd, rank, _) = self.rank_and_svd(l);
        if rank == 0 {
            return Ok(Mat::zeros(n, n));
        }
        if rank == n {
            return Ok(mat::eye(n));
        }
        let kernel = mat::row_range(&svd.vt, rank, n).transpose();
        let mk = self.space().get_metric_weighted_column_vectors(&kernel);
        let gram = kernel.transpose() * &mk;
        let gs = mat::singular_values(&gram);
        if gs[gs.len() - 1] > f64::EPSILON.sqrt() * self.space().metric_entry_scale() {
            return Ok(mat::eye(n) - &kernel * mat::solve(&gram, &mk.transpose())?);
        }
        Ok(l * self.compute_support_solver() * l)
    }
    fn compute_range_solver(&self) -> Mat {
        let n = self.dimensions();
        let l = self.generator_matrix();
        let (svd, rank, rel) = self.rank_and_svd(l);
        if rank == 0 {
            return Mat::zeros(n, n);
        }
        let ur = mat::col_range(&svd.u, 0, rank);
        let lu = l * &ur;
        let s2 = mat::svd_thin(&lu);
        let thr = rel * s2.s[0];
        let mut pinv = Mat::zeros(rank, n);
        for i in 0..s2.s.len() {
            if !(s2.s[i] > thr) {
                break;
            }
            pinv += mat::outer(&s2.vt.row(i).transpose(), &s2.u.column(i).into_owned()) * (1.0 / s2.s[i]);
        }
        ur * pinv
    }
    pub fn project_vector(&self, v: &Vector) -> Result<Vector> {
        if v.len() != self.dimensions() {
            return value_err("Vector dimensions must match the space dimensions.");
        }
        if !self.is_quadratic() {
            let mut r = Vector::zeros(v.len());
            for p in self.support_planes()? {
                r += &p.u1 * U::dot(&p.u1, v) + &p.u2 * U::dot(&p.u2, v);
            }
            return Ok(r);
        }
        let ns = self.norm_squared();
        if self.is_simple_cached() && self.is_non_null_norm(ns) {
            return Ok(self.apply_matrix(&self.apply_matrix(v)?)? * (-1.0 / ns));
        }
        if self.0.caches.support_projector.get().is_none() {
            let p = self.compute_support_projector()?;
            let _ = self.0.caches.support_projector.set(p);
        }
        Ok(self.0.caches.support_projector.get().unwrap() * v)
    }
    pub fn rejection_of_vector(&self, v: &Vector) -> Result<Vector> {
        Ok(v - self.project_vector(v)?)
    }
    pub fn solve_support(&self, y: &Vector) -> Result<Vector> {
        if y.len() != self.dimensions() {
            return value_err("Vector dimensions must match the space dimensions.");
        }
        if !self.is_quadratic() {
            let mut sol = Vector::zeros(y.len());
            for p in self.support_planes()? {
                let ca = U::dot(&p.u1, y) / p.w;
                let cb = U::dot(&p.u2, y) / p.w;
                sol += &p.u2 * ca - &p.u1 * cb;
            }
            return Ok(sol);
        }
        let ns = self.norm_squared();
        if self.is_simple_cached() && self.is_non_null_norm(ns) {
            return Ok(self.apply_matrix(y)? * (-1.0 / ns));
        }
        Ok(self.0.caches.range_solver.get_or_init(|| self.compute_range_solver()) * y)
    }
}
