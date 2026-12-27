//! Port of `nuga/subspaces/*`: one [`Subspace`] type (a weighted blade with an orthonormal
//! basis) covering `GrassmannSubspace`, `QuadraticSubspace` and the Euclidean / Canonical /
//! Sylvester / Witt subclasses. Python overrides in `QuadraticSubspace` become branches on
//! `self.is_quadratic()`; the metric Gram caches are lazily computed `OnceLock`s.
pub mod canonical;

use crate::error::{runtime_err, value_err, NugaError, Result};
use crate::kernels::determinants::{frexp, ldexp, scaled_product, DeterminantData};
use crate::kernels::linalg as la;
use crate::kernels::utils as U;
use crate::mat::{self, Mat, Vector};
use crate::rng::Rng;
use crate::similitudes::Similitude;
use crate::spaces::Space;
use crate::tolerances::Tolerances;
use std::sync::{Arc, OnceLock};

// ------------------------------------------------------------------ module-level helpers
fn identity_of_order(k: usize) -> Mat {
    mat::eye(k)
}

pub(crate) fn determinant_sign(m: &Mat, zero_tolerance: f64) -> i32 {
    if m.len() == 0 {
        return 1;
    }
    U::determinant_sign_in_place(m, zero_tolerance).0
}

fn from_svd(u: &Mat, s: &[f64], vt: &Mat, weight: f64, tol: &Tolerances, n: usize) -> (Mat, f64) {
    let max_s = s.first().copied().unwrap_or(0.0);
    let threshold = (max_s * tol.rank).max(tol.rank);
    let significant: Vec<f64> = s.iter().copied().filter(|&x| x > threshold).collect();
    let rank = significant.len();
    if rank == 0 {
        return (Mat::zeros(n, 0), 0.0);
    }
    let basis = mat::col_range(u, 0, rank);
    let orientation = determinant_sign(&vt.view((0, 0), (rank, rank)).into_owned(), tol.zero) as f64;
    let mut factors = vec![weight * orientation];
    factors.extend(significant);
    (basis, DeterminantData::from_product(factors).value())
}

/// Thin QR with a non-negative diagonal of R.
fn positive_qr(a: &Mat) -> (Mat, Mat) {
    let (mut q, mut r) = mat::qr(a);
    for i in 0..r.nrows() {
        if r[(i, i)] < 0.0 {
            q.column_mut(i).neg_mut();
            r.row_mut(i).neg_mut();
        }
    }
    (q, r)
}

/// Orthonormal frame and weight of the wedge of the columns of `a`.
///
/// The columns are scaled to lengths in [1/2, 1) by powers of two before the rank test, so columns of very different
/// lengths do not look dependent. The scaling is exact, and the lengths go back into the weight. Only a frame that is
/// still nearly dependent goes through the slower SVD.
fn orthonormalize_by_qr(a: &Mat, weight: f64, tol: &Tolerances) -> (Mat, f64) {
    let (n, k) = a.shape();
    let norms: Vec<f64> = (0..k).map(|j| U::safe_norm(&a.column(j).into_owned())).collect();
    if norms.iter().all(|&x| x > tol.zero) {
        let mut scaled = a.clone();
        let mut exponent = 0i64;
        for (mut c, &x) in scaled.column_iter_mut().zip(&norms) {
            let e = frexp(x).1;
            c.apply(|v| *v = ldexp(*v, -e));
            exponent += e as i64;
        }
        let (q, r) = positive_qr(&scaled);
        let diag: Vec<f64> = (0..k).map(|i| r[(i, i)]).collect();
        if diag.iter().all(|&d| d > tol.rank) {
            let volume = DeterminantData::from_product(diag.iter().copied()).times(DeterminantData::with_exponent(weight, exponent));
            return (q, volume.value());
        }
    }
    let (q, r) = positive_qr(a);
    let svd = mat::svd_full(&r);
    from_svd(&(q * svd.u), &svd.s, &svd.vt, weight, tol, n)
}

/// `(Q, weight')` of the image of an orthonormal frame under a linear map, or `None`.
///
/// The lengths of the mapped columns are results of the map, not a choice of the caller, so they are compared with
/// `floor` (rank tolerance times the size of the map) and not with each other.
pub(crate) fn orthonormalize_image(mapped: &Mat, weight: f64, floor: f64) -> Option<(Mat, f64)> {
    let (n, k) = mapped.shape();
    if k > n {
        return None;
    }
    let (q, r) = positive_qr(mapped);
    let mut factors = vec![weight];
    for i in 0..k {
        if !(r[(i, i)] > floor) {
            return None;
        }
        factors.push(r[(i, i)]);
    }
    Some((q, DeterminantData::from_product(factors).value()))
}

fn orthonormalize_by_svd(a: &Mat, weight: f64, tol: &Tolerances) -> (Mat, f64) {
    let svd = mat::svd_thin(a);
    from_svd(&svd.u, &svd.s, &svd.vt, weight, tol, a.nrows())
}

fn initialize_basis(src: &Mat, weight: f64, assume_orthonormal: bool, tol: &Tolerances) -> Result<(f64, Mat)> {
    if !weight.is_finite() {
        return value_err("Subspace weight must be finite.");
    }
    if !mat::all_finite(src) {
        return value_err("Basis vectors must be finite.");
    }
    let (n, cols) = src.shape();
    if assume_orthonormal || cols == 0 {
        return Ok((weight, src.clone()));
    }
    if cols == 1 {
        let norm = U::safe_norm(&src.column(0).into_owned());
        if norm <= tol.zero {
            return Ok((0.0, Mat::zeros(n, 0)));
        }
        return Ok((weight * norm, src / norm));
    }
    let (b, w) = if cols <= n { orthonormalize_by_qr(src, weight, tol) } else { orthonormalize_by_svd(src, weight, tol) };
    Ok((w, b))
}

/// `w1 · w2 · det` without overflow or underflow in between.
pub fn weighted_determinant(w1: f64, w2: f64, det: DeterminantData) -> f64 {
    det.times_f64(w1).times_f64(w2).value()
}

/// Determinant of a square matrix (empty matrix: det = 1), with a rank test against `zero_tolerance`.
pub fn determinant_data(m: &Mat, zero_tolerance: f64) -> DeterminantData {
    if m.len() == 0 {
        return DeterminantData::ONE;
    }
    if zero_tolerance > 0.0 {
        let scale = (0..m.nrows().min(m.ncols())).map(|i| m[(i, i)].abs()).fold(0.0, f64::max);
        if !(scale > 0.0) {
            return DeterminantData::ONE;
        }
        let s = mat::singular_values(m);
        if !s.is_empty() && s[0] > 0.0 && s[s.len() - 1] <= zero_tolerance * scale.max(1.0) * s[0] {
            return DeterminantData::ZERO;
        }
    }
    DeterminantData::from_square_matrix(m, 0.0)
}

pub fn robust_invert(m: &Mat, tol: &Tolerances) -> Mat {
    let svd = mat::svd_full(m);
    let max_s = svd.s.first().copied().unwrap_or(0.0);
    let threshold = tol.rank.max(m.nrows() as f64 * tol.rank * max_s);
    let inv = Vector::from_iterator(svd.s.len(), svd.s.iter().map(|&s| if s > threshold { 1.0 / if s == 0.0 { 1.0 } else { s } } else { 0.0 }));
    mat::scale_cols(&svd.vt.transpose().columns(0, svd.s.len()).into_owned(), &inv) * svd.u.columns(0, svd.s.len()).transpose()
}

fn sgn(x: f64) -> f64 {
    if x > 0.0 {
        1.0
    } else if x < 0.0 {
        -1.0
    } else {
        0.0
    }
}

// ------------------------------------------------------------------ the blade type
struct GramSpectrum {
    vectors: Mat,
    values: Vec<f64>,
    threshold: f64,
}

pub struct SubspaceInner {
    space: Space,
    basis: Mat,
    weight: f64,
    mq: OnceLock<Mat>,
    gram: OnceLock<Mat>,
    gram_det: OnceLock<DeterminantData>,
    metric_reciprocal: OnceLock<Option<Mat>>,
    gram_spec: OnceLock<GramSpectrum>,
    gram_pinv: OnceLock<Mat>,
    gram_isqrt: OnceLock<Mat>,
}

/// A weighted blade (oriented subspace with a weight), cheap to clone.
#[derive(Clone)]
pub struct Subspace(Arc<SubspaceInner>);

impl std::fmt::Debug for Subspace {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "Subspace(grade={}, weight={}, n={}, {})", self.grade(), self.weight(), self.space_dimensions(), self.to_ga_text(None))
    }
}

impl std::fmt::Display for Subspace {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.to_ga_text(None))
    }
}

impl Subspace {
    // ================================================================ construction
    pub fn new(space: &Space, basis: &Mat, weight: f64, assume_orthonormal: bool) -> Result<Subspace> {
        let n = space.dimensions();
        let b = if basis.len() == 0 { Mat::zeros(n, 0) } else { basis.clone() };
        if b.nrows() != n {
            return value_err(format!("Basis row count ({}) must match the space dimensions ({}).", b.nrows(), n));
        }
        let (w, basis) = initialize_basis(&b, weight, assume_orthonormal, &space.tolerances())?;
        Ok(Self::raw(space, basis, w))
    }
    fn raw(space: &Space, basis: Mat, weight: f64) -> Subspace {
        Subspace(Arc::new(SubspaceInner {
            space: space.clone(),
            basis,
            weight,
            mq: OnceLock::new(),
            gram: OnceLock::new(),
            gram_det: OnceLock::new(),
            metric_reciprocal: OnceLock::new(),
            gram_spec: OnceLock::new(),
            gram_pinv: OnceLock::new(),
            gram_isqrt: OnceLock::new(),
        }))
    }
    pub fn from_column_vectors(space: &Space, basis: &Mat, weight: f64, assume_orthonormal: bool) -> Result<Subspace> {
        Self::new(space, basis, weight, assume_orthonormal)
    }
    pub fn from_vectors(space: &Space, vectors: &[Vector], weight: f64, assume_orthonormal: bool) -> Result<Subspace> {
        let m = if vectors.is_empty() { Mat::zeros(space.dimensions(), 0) } else { mat::column_stack(vectors, space.dimensions()) };
        Self::new(space, &m, weight, assume_orthonormal)
    }
    pub fn from_points(space: &Space, points: &[Vector], subspace_dimension: usize, weight: f64) -> Result<Subspace> {
        let data = mat::column_stack(points, space.dimensions());
        if data.nrows() != space.dimensions() {
            return value_err("Point dimension must match the space dimensions.");
        }
        let svd = mat::svd_thin(&data);
        let max_s = svd.s.first().copied().unwrap_or(0.0);
        let rank = svd.s.iter().filter(|&&x| x > max_s * space.tolerances().rank).count();
        let k = rank.min(subspace_dimension);
        Self::new(space, &mat::col_range(&svd.u, 0, k), weight, true)
    }

    fn new_same(&self, basis: &Mat, weight: f64) -> Result<Subspace> {
        self.space().subspace(basis, weight, true)
    }
    fn ptr_eq(&self, other: &Subspace) -> bool {
        Arc::ptr_eq(&self.0, &other.0)
    }

    // ================================================================ properties
    pub fn space(&self) -> &Space {
        &self.0.space
    }
    /// `base_space` (the space this blade lives in).
    pub fn base_space(&self) -> &Space {
        &self.0.space
    }
    pub fn base_grassmann_space(&self) -> Space {
        self.space().base_grassmann_space()
    }
    pub fn base_grassmann_subspace(&self) -> Subspace {
        Self::raw(&self.base_grassmann_space(), self.0.basis.clone(), self.0.weight)
    }
    pub fn is_quadratic(&self) -> bool {
        !self.space().is_grassmann()
    }
    fn euclid(&self) -> bool {
        self.space().is_euclidean()
    }
    pub fn is_euclidean_metric(&self) -> bool {
        self.space().is_euclidean()
    }
    pub fn basis_matrix(&self) -> &Mat {
        &self.0.basis
    }
    pub fn weight(&self) -> f64 {
        self.0.weight
    }
    pub fn abs_weight(&self) -> f64 {
        self.0.weight.abs()
    }
    pub fn tolerances(&self) -> Tolerances {
        self.space().tolerances()
    }
    pub fn space_dimensions(&self) -> usize {
        self.0.basis.nrows()
    }
    pub fn subspace_dimensions(&self) -> usize {
        self.0.basis.ncols()
    }
    pub fn dual_subspace_dimensions(&self) -> usize {
        self.space_dimensions() - self.subspace_dimensions()
    }
    pub fn grade(&self) -> usize {
        self.0.basis.ncols()
    }
    pub fn len(&self) -> usize {
        self.subspace_dimensions()
    }
    pub fn is_empty(&self) -> bool {
        self.subspace_dimensions() == 0
    }
    fn metric_entry_scale(&self) -> f64 {
        if self.is_quadratic() {
            self.space().metric_entry_scale()
        } else {
            1.0
        }
    }

    // ---------------------------------------------------------------- metric caches
    pub fn metric_weighted_basis(&self) -> &Mat {
        self.0.mq.get_or_init(|| self.space().get_metric_weighted_column_vectors(&self.0.basis))
    }
    pub fn metric_gram_matrix(&self) -> Mat {
        let k = self.subspace_dimensions();
        if !self.is_quadratic() {
            return identity_of_order(k);
        }
        self.0
            .gram
            .get_or_init(|| {
                if k == 0 {
                    Mat::zeros(0, 0)
                } else if self.euclid() {
                    mat::eye(k)
                } else {
                    U::symmetric_gram(&self.0.basis, self.metric_weighted_basis())
                }
            })
            .clone()
    }
    pub fn weighted_metric_gram_matrix(&self) -> Mat {
        let k = self.subspace_dimensions();
        let mut g = self.metric_gram_matrix();
        let w = self.0.weight;
        if k == 0 || w == 1.0 {
            return g;
        }
        g *= w.abs().powf(2.0 / k as f64);
        if self.is_quadratic() && w < 0.0 {
            let last = k - 1;
            for j in 0..last {
                g[(last, j)] = -g[(last, j)];
                g[(j, last)] = -g[(j, last)];
            }
        }
        g
    }
    /// `(sign, log|det G|)` of the metric Gram matrix.
    pub fn metric_gram_matrix_determinant(&self) -> (i32, f64) {
        let det = self.gram_determinant_data();
        (det.sign(), det.log_abs())
    }
    /// `det G` of the metric Gram matrix as a mantissa and an exponent (cached).
    pub fn gram_determinant_data(&self) -> DeterminantData {
        if !self.is_quadratic() {
            return DeterminantData::ONE;
        }
        *self.0.gram_det.get_or_init(|| {
            if self.subspace_dimensions() == 0 || self.euclid() {
                DeterminantData::ONE
            } else {
                DeterminantData::from_square_matrix(&self.metric_gram_matrix(), self.tolerances().zero)
            }
        })
    }
    fn gram_spectrum(&self) -> &GramSpectrum {
        self.0.gram_spec.get_or_init(|| {
            let k = self.subspace_dimensions();
            if k == 0 {
                return GramSpectrum { vectors: Mat::zeros(0, 0), values: vec![], threshold: 0.0 };
            }
            if !self.is_quadratic() || self.euclid() {
                return GramSpectrum { vectors: mat::eye(k), values: vec![1.0; k], threshold: self.tolerances().rank };
            }
            let (lam, vec) = mat::eigh(&self.metric_gram_matrix());
            let max_abs = lam.iter().map(|x| x.abs()).fold(0.0, f64::max);
            GramSpectrum { vectors: vec, threshold: self.tolerances().rank * self.metric_entry_scale().max(max_abs), values: lam }
        })
    }
    pub fn metric_gram_rank(&self) -> usize {
        let s = self.gram_spectrum();
        s.values.iter().filter(|x| x.abs() > s.threshold).count()
    }
    pub fn metric_gram_pseudo_inverse(&self) -> Mat {
        let k = self.subspace_dimensions();
        if !self.is_quadratic() || self.euclid() {
            return identity_of_order(k);
        }
        self.0
            .gram_pinv
            .get_or_init(|| {
                if k == 0 {
                    return Mat::zeros(0, 0);
                }
                let s = self.gram_spectrum();
                let f = Vector::from_iterator(k, s.values.iter().map(|&l| if l.abs() > s.threshold { 1.0 / l } else { 0.0 }));
                U::symmetric_congruence(&s.vectors, &f)
            })
            .clone()
    }
    pub fn metric_inverse_square_root(&self) -> Mat {
        let k = self.subspace_dimensions();
        if !self.is_quadratic() || self.euclid() {
            return identity_of_order(k);
        }
        self.0
            .gram_isqrt
            .get_or_init(|| {
                if k == 0 {
                    return Mat::zeros(0, 0);
                }
                let s = self.gram_spectrum();
                let f = Vector::from_iterator(k, s.values.iter().map(|&l| if l.abs() > s.threshold { 1.0 / l.abs().sqrt() } else { 0.0 }));
                U::symmetric_congruence(&s.vectors, &f)
            })
            .clone()
    }
    pub fn is_null(&self) -> bool {
        self.is_quadratic() && self.subspace_dimensions() > 0 && self.metric_gram_rank() < self.subspace_dimensions()
    }
    fn definite_gram_sign(&self) -> i32 {
        let k = self.subspace_dimensions();
        if k == 0 {
            return 0;
        }
        if self.euclid() {
            return 1;
        }
        let lam = mat::eigvalsh(&self.metric_gram_matrix());
        let threshold = self.tolerances().rank * self.metric_entry_scale().max(lam.iter().map(|x| x.abs()).fold(0.0, f64::max));
        let pos = lam.iter().filter(|&&x| x > threshold).count();
        let neg = lam.iter().filter(|&&x| x < -threshold).count();
        if pos == k {
            1
        } else if neg == k {
            -1
        } else {
            0
        }
    }
    fn solve_symmetric(&self, system: &Mat, rhs: &Vector) -> Vector {
        let (lam, v) = mat::eigh(system);
        let max_abs = lam.iter().map(|x| x.abs()).fold(0.0, f64::max);
        let threshold = self.tolerances().rank * self.metric_entry_scale().max(max_abs);
        let mut c = v.transpose() * rhs;
        for i in 0..c.len() {
            c[i] = if lam[i].abs() > threshold { c[i] / lam[i] } else { 0.0 };
        }
        v * c
    }
    fn shared_direction_count(&self, other: &Subspace) -> usize {
        let (k1, k2) = (self.subspace_dimensions(), other.subspace_dimensions());
        if k1 == 0 || k2 == 0 {
            return 0;
        }
        let s = mat::singular_values(&mat::hstack(&[&self.0.basis, &other.0.basis], self.space_dimensions()));
        let max_s = s.first().copied().unwrap_or(0.0);
        let rank = s.iter().filter(|&&x| x > self.tolerances().rank * max_s.max(1.0)).count();
        ((k1 + k2).saturating_sub(rank)).min(k1.min(k2))
    }
    pub fn get_euclidean_rejection_basis(&self, t: &Mat, p: &Mat) -> Mat {
        if p.ncols() == 0 {
            return t.clone();
        }
        if t.ncols() == 0 {
            return Mat::zeros(t.nrows(), 0);
        }
        t - p * (p.transpose() * t)
    }

    // ---------------------------------------------------------------- internals
    fn cross_gram(&self, other: &Subspace) -> Mat {
        self.0.basis.transpose() * &other.0.basis
    }
    fn sum_squared_principal_sines(&self, other: &Subspace) -> f64 {
        let c = self.cross_gram(other);
        let residual = &other.0.basis - &self.0.basis * c;
        residual.iter().map(|x| x * x).sum()
    }
    fn relative_orientation_sign(&self, other: &Subspace) -> i32 {
        let k = self.subspace_dimensions();
        let (a, b) = (&self.0.basis, &other.0.basis);
        if k == 1 {
            return sgn(U::dot(&a.column(0).into_owned(), &b.column(0).into_owned())) as i32;
        }
        if k == 2 {
            let d = |i: usize, j: usize| U::dot(&a.column(i).into_owned(), &b.column(j).into_owned());
            let (g00, g01, g10, g11) = (d(0, 0), d(0, 1), d(1, 0), d(1, 1));
            return sgn(g00.mul_add(g11, -g01 * g10)) as i32;
        }
        U::determinant_sign_in_place(&self.cross_gram(other), self.tolerances().zero).0
    }

    fn combine_same_grade(&self, other: &Subspace, subtract: bool) -> Result<Subspace> {
        let k = self.subspace_dimensions();
        let n = self.space_dimensions();
        let verb = if subtract { "subtract" } else { "add" };
        let prep = if subtract { "from" } else { "to" };
        let what = if subtract { "Subtraction" } else { "Addition" };
        if !self.is_quadratic() && other.space_dimensions() != n {
            return value_err("Subspaces must belong to spaces of the same dimension.");
        }
        if k != other.subspace_dimensions() {
            return runtime_err(format!("Dimension mismatch: Cannot {verb} a grade-{} subspace {prep} a grade-{k} subspace.", other.subspace_dimensions()));
        }
        let s = if subtract { -1.0 } else { 1.0 };
        if k == 0 {
            return self.with_weight(self.0.weight + s * other.0.weight);
        }
        if k == 1 {
            return self.space().vector(&(self.to_vector()? + other.to_vector()? * s), 1.0);
        }
        if !self.is_quadratic() {
            if k == n - 1 {
                let n1 = self.get_grassmann_oriented_hyperplane_normal()?;
                let n2 = other.get_grassmann_oriented_hyperplane_normal()?;
                return self.space().hyperplane_from_normal(&(n1 + n2 * s), 1.0);
            }
            if k != n && !(self.sum_squared_principal_sines(other) <= self.tolerances().equivalence * k as f64) {
                return runtime_err(format!("Subspaces are not parallel. {what} would result in a mathematically invalid or mixed-grade structure."));
            }
            let rel = self.relative_orientation_sign(other) as f64;
            return self.with_weight(self.0.weight + s * other.0.weight * rel);
        }
        let z = self.tolerances().zero;
        if k == n - 1 {
            let n1 = self.get_euclidean_oriented_hyperplane_normal()?;
            let n2 = other.get_euclidean_oriented_hyperplane_normal()?;
            return self.space().hyperplane_from_euclidean_normal(&(n1 + n2 * s), 1.0);
        }
        if k == n {
            let rel = (determinant_sign(&self.0.basis, z) * determinant_sign(&other.0.basis, z)) as f64;
            return self.with_weight(self.0.weight + s * other.0.weight * rel);
        }
        let cross = self.cross_gram(other);
        let frob_sq: f64 = cross.iter().map(|x| x * x).sum();
        if (frob_sq - k as f64).abs() > self.tolerances().equivalence * k as f64 {
            return runtime_err(format!("Subspaces are not parallel. {what} would result in a mathematically invalid or mixed-grade structure."));
        }
        let rel = determinant_sign(&cross, 0.0) as f64;
        self.with_weight(self.0.weight + s * other.0.weight * rel)
    }

    /// Blade of the image of an orthonormal basis under a linear map of size `map_norm`.
    ///
    /// The image is the zero blade if the map loses a dimension: a column that adds no more than `rank · map_norm` to the
    /// span of the columns before it is rounding noise.
    pub(crate) fn from_linear_image(&self, mapped_basis: &Mat, weight: f64, map_norm: f64) -> Result<Subspace> {
        let k = mapped_basis.ncols();
        if k == 0 {
            return self.space().subspace(mapped_basis, weight, false);
        }
        if !mat::all_finite(mapped_basis) {
            return value_err("Basis vectors must be finite.");
        }
        let Some((basis, image_weight)) = orthonormalize_image(mapped_basis, weight, self.tolerances().rank * map_norm) else {
            return self.space().scalar_zero();
        };
        if image_weight.is_finite() {
            return self.new_same(&basis, image_weight);
        }
        let result = self.space().subspace(mapped_basis, weight, false)?;
        if result.subspace_dimensions() == k {
            Ok(result)
        } else {
            self.space().scalar_zero()
        }
    }

    fn vector_contraction(&self, v: &Vector, right: bool) -> Result<Subspace> {
        let k = self.subspace_dimensions();
        if k == 0 {
            return self.space().scalar_zero();
        }
        U::check_len(v, self.space_dimensions())?;
        let c = self.get_metric_cross_vector(v)?;
        if k == 1 {
            return self.space().scalar(self.0.weight * c[0]);
        }
        let c_norm = U::safe_norm(&c);
        let v_norm = U::safe_norm(v);
        if !(c_norm > self.tolerances().zero * self.metric_entry_scale() * v_norm) {
            return self.space().scalar_zero();
        }
        let mut vh = c / c_norm;
        let sign = if vh[0] >= 0.0 { 1.0 } else { -1.0 };
        vh[0] += sign;
        let factor = 2.0 / U::dot(&vh, &vh);
        let h = mat::eye(k) - mat::outer(&vh, &vh) * factor;
        let mut null = mat::col_range(&h, 1, k);
        null.column_mut(0).neg_mut();
        let mut weight = self.0.weight * (-sign * c_norm);
        if right && (k - 1) % 2 != 0 {
            weight = -weight;
        }
        self.new_same(&(&self.0.basis * null), weight)
    }

    fn factor_out_local_vector(&self, x: &Vector) -> Result<Subspace> {
        let k = self.subspace_dimensions();
        let x_norm = U::safe_norm(x);
        if !(x_norm > 0.0) || !x_norm.is_finite() {
            return runtime_err("The vector to factor out has a zero (or non-finite) component in this subspace.");
        }
        if k == 1 {
            return self.space().scalar(self.0.weight / x[0]);
        }
        let mut vh = x / x_norm;
        let sign = if vh[k - 1] >= 0.0 { 1.0 } else { -1.0 };
        vh[k - 1] += sign;
        let factor = 2.0 / U::dot(&vh, &vh);
        let q = &self.0.basis;
        let w = q * &vh;
        let head = vh.rows(0, k - 1).into_owned() * factor;
        let mut basis = mat::col_range(q, 0, k - 1) - mat::outer(&w, &head);
        if sign < 0.0 {
            basis.column_mut(0).neg_mut();
        }
        self.new_same(&basis, self.0.weight / x_norm)
    }

    // ================================================================ predicates
    pub fn is_valid(&self, tolerance: Option<f64>) -> bool {
        let tol = tolerance.unwrap_or(self.tolerances().equivalence);
        if !self.0.weight.is_finite() {
            return false;
        }
        if self.subspace_dimensions() == 0 {
            return true;
        }
        let g = self.0.basis.transpose() * &self.0.basis;
        mat::max_abs(&(&g - mat::eye(g.nrows()))) <= tol
    }
    pub fn is_zero(&self) -> bool {
        self.0.weight == 0.0
    }
    pub fn is_near_unit_weight(&self) -> bool {
        (self.0.weight.abs() - 1.0).abs() <= self.tolerances().equivalence
    }
    pub fn is_near_zero(&self, tolerance: Option<f64>) -> bool {
        self.0.weight.abs() <= tolerance.unwrap_or(self.tolerances().zero)
    }
    pub fn is_scalar(&self) -> bool {
        self.grade() == 0
    }
    pub fn is_vector(&self) -> bool {
        self.grade() == 1
    }
    pub fn is_bivector(&self) -> bool {
        self.grade() == 2
    }
    pub fn is_trivector(&self) -> bool {
        self.grade() == 3
    }
    pub fn is_of_grade(&self, g: usize) -> bool {
        self.grade() == g
    }
    fn same_shape(&self, o: &Subspace) -> bool {
        self.subspace_dimensions() == o.subspace_dimensions() && self.space_dimensions() == o.space_dimensions()
    }
    pub fn is_same_span(&self, other: &Subspace) -> bool {
        if self.ptr_eq(other) {
            return true;
        }
        if !self.same_shape(other) {
            return false;
        }
        let (k, n) = (self.subspace_dimensions(), self.space_dimensions());
        if k == 0 || k == n {
            return true;
        }
        self.sum_squared_principal_sines(other) <= self.tolerances().geometric * k as f64
    }
    pub fn is_same_oriented_span(&self, other: &Subspace) -> bool {
        if self.ptr_eq(other) {
            return true;
        }
        if !self.same_shape(other) {
            return false;
        }
        let (k, n) = (self.subspace_dimensions(), self.space_dimensions());
        let (sa, sb) = (sgn(self.0.weight), sgn(other.0.weight));
        if k == 0 {
            return sa == sb;
        }
        if sa == 0.0 || sb == 0.0 {
            return false;
        }
        if k != n && !self.is_same_span(other) {
            return false;
        }
        sa * sb * self.relative_orientation_sign(other) as f64 > 0.0
    }
    pub fn is_same_subspace(&self, other: &Subspace) -> bool {
        if self.ptr_eq(other) {
            return true;
        }
        if !self.same_shape(other) {
            return false;
        }
        let z = self.tolerances().zero;
        let (w1, w2) = (self.abs_weight(), other.abs_weight());
        if w1 <= z && w2 <= z {
            return true;
        }
        if w1 <= z || w2 <= z {
            return false;
        }
        if !self.is_same_oriented_span(other) {
            return false;
        }
        (w1 - w2).abs() <= self.tolerances().geometric * 1f64.max(w1).max(w2)
    }
    pub fn is_negative_subspace(&self, other: &Subspace) -> bool {
        if self.ptr_eq(other) || !self.same_shape(other) {
            return false;
        }
        let z = self.tolerances().zero;
        if self.0.weight.abs() <= z || other.0.weight.abs() <= z {
            return false;
        }
        if !self.is_same_span(other) {
            return false;
        }
        match self.get_relative_scale(other) {
            Ok(r) => (r + 1.0).abs() <= self.tolerances().geometric,
            Err(_) => false,
        }
    }
    pub fn is_same_unoriented_subspace(&self, other: &Subspace) -> bool {
        if self.ptr_eq(other) {
            return true;
        }
        if !self.same_shape(other) {
            return false;
        }
        let z = self.tolerances().zero;
        let (a, b) = (self.0.weight.abs() <= z, other.0.weight.abs() <= z);
        if a && b {
            return true;
        }
        if a || b {
            return false;
        }
        if !self.is_same_span(other) {
            return false;
        }
        match self.get_relative_scale(other) {
            Ok(r) => (r.abs() - 1.0).abs() <= self.tolerances().geometric,
            Err(_) => false,
        }
    }
    pub fn get_relative_scale(&self, other: &Subspace) -> Result<f64> {
        if !self.same_shape(other) {
            return value_err("Subspaces must share the same ambient and subspace dimensions.");
        }
        if other.0.weight.abs() < self.tolerances().zero {
            return value_err("Cannot compute relative scale against a zero-weight subspace.");
        }
        if self.subspace_dimensions() == 0 {
            return Ok(self.0.weight / other.0.weight);
        }
        Ok(self.0.weight / other.0.weight * self.relative_orientation_sign(other) as f64)
    }
    pub fn is_orthogonal_to(&self, other: &Subspace) -> Result<bool> {
        let g = self.get_cross_gram_matrix(other)?.norm();
        if self.is_quadratic() {
            Ok(g < self.tolerances().geometric * self.metric_entry_scale().max(5e-324))
        } else {
            Ok(g < self.tolerances().geometric)
        }
    }
    pub fn is_isoclinic_to(&self, other: &Subspace) -> bool {
        if self.subspace_dimensions() != other.subspace_dimensions() {
            return false;
        }
        if self.ptr_eq(other) {
            return true;
        }
        let s = mat::singular_values(&self.cross_gram(other));
        if s.is_empty() {
            return true;
        }
        s[0] - s[s.len() - 1] < self.tolerances().geometric
    }
    pub fn contains(&self, other: &Subspace) -> bool {
        let c = self.cross_gram(other);
        (&other.0.basis - &self.0.basis * c).norm() < self.tolerances().geometric
    }
    pub fn contains_vector(&self, v: &Vector) -> Result<bool> {
        if v.len() != self.space_dimensions() {
            return value_err("Vector dimension must match ambient space dimension.");
        }
        let norm = U::safe_norm(v);
        if norm == 0.0 {
            return Ok(true);
        }
        if self.subspace_dimensions() == 0 {
            return Ok(false);
        }
        let r = v - &self.0.basis * (self.0.basis.transpose() * v);
        Ok(r.norm() <= self.tolerances().geometric * norm)
    }

    // ================================================================ norms
    pub fn hermitian_norm_squared(&self) -> f64 {
        if !self.is_quadratic() || self.subspace_dimensions() == 0 {
            return self.0.weight * self.0.weight;
        }
        weighted_determinant(self.0.weight, self.0.weight, self.gram_determinant_data()).abs()
    }
    pub fn hermitian_norm(&self) -> f64 {
        self.hermitian_norm_squared().abs().sqrt()
    }
    pub fn magnitude_squared(&self) -> f64 {
        if !self.is_quadratic() || self.subspace_dimensions() == 0 {
            return self.0.weight * self.0.weight;
        }
        weighted_determinant(self.0.weight, self.0.weight, self.gram_determinant_data())
    }
    pub fn magnitude(&self) -> f64 {
        if !self.is_quadratic() {
            return self.0.weight.abs();
        }
        self.magnitude_squared().abs().sqrt()
    }
    pub fn squared(&self) -> f64 {
        let m2 = self.magnitude_squared();
        if U::reverse_is_negative_of_grade(self.subspace_dimensions()) {
            -m2
        } else {
            m2
        }
    }
    pub fn metric_volume(&self) -> f64 {
        if !self.is_quadratic() {
            return 1.0;
        }
        self.gram_determinant_data().sqrt_of_abs()
    }
    pub fn pseudoscalar_orientation(&self) -> Result<i32> {
        let n = self.space_dimensions();
        if self.subspace_dimensions() != n {
            return runtime_err("Subspace must span the full quadratic space (k = n) to evaluate relative orientation.");
        }
        if n == 0 || self.0.weight.abs() <= self.tolerances().zero {
            return Ok(0);
        }
        Ok(U::determinant_sign_in_place(&self.0.basis, self.tolerances().zero).0.signum())
    }
    pub fn pseudoscalar_scaling_factor(&self) -> Result<f64> {
        let o = self.pseudoscalar_orientation()?;
        if o == 0 {
            return Ok(0.0);
        }
        if !self.is_quadratic() {
            return Ok(if o > 0 { self.0.weight } else { -self.0.weight });
        }
        let volume = self.metric_volume();
        if volume.is_infinite() && self.0.weight.abs() <= self.tolerances().zero {
            return Ok(0.0);
        }
        let s = self.0.weight * volume;
        Ok(if o > 0 { s } else { -s })
    }
    pub fn get_volume_contraction_factor(&self, new_subspace: &Subspace) -> f64 {
        if self.is_zero() || new_subspace.is_zero() {
            return 0.0;
        }
        if !self.is_quadratic() {
            return 1.0;
        }
        let (old, new) = (self.gram_determinant_data(), new_subspace.gram_determinant_data());
        if new.sign() == 0 {
            return 0.0;
        }
        new.divide(old).map_or(0.0, |ratio| ratio.sqrt_of_abs())
    }
    pub fn get_effective_volume_contraction_factor(&self, new_subspace: &Subspace) -> f64 {
        let v = self.get_volume_contraction_factor(new_subspace);
        if v == 0.0 {
            return 0.0;
        }
        let r = (new_subspace.0.weight / self.0.weight).abs();
        if self.is_quadratic() {
            r * v
        } else {
            r
        }
    }

    // ================================================================ arithmetic
    pub fn with_weight(&self, weight: f64) -> Result<Subspace> {
        if !weight.is_finite() {
            return value_err("weight");
        }
        self.new_same(&self.0.basis, weight)
    }
    pub fn with_scaled_weight(&self, factor: f64) -> Result<Subspace> {
        self.with_weight(self.0.weight * factor)
    }
    pub fn negative(&self) -> Result<Subspace> {
        self.with_weight(-self.0.weight)
    }
    pub fn times(&self, s: f64) -> Result<Subspace> {
        self.with_weight(self.0.weight * s)
    }
    pub fn divide(&self, s: f64) -> Result<Subspace> {
        self.with_weight(self.0.weight / s)
    }
    pub fn divide_by_magnitude(&self) -> Result<Subspace> {
        self.divide(self.magnitude())
    }
    pub fn divide_by_magnitude_squared(&self) -> Result<Subspace> {
        self.divide(self.magnitude_squared())
    }
    pub fn add_scalar_subspace(&self, s: f64) -> Result<Subspace> {
        if !s.is_finite() {
            return runtime_err("NAN not allowed");
        }
        if self.is_zero() {
            return self.space().scalar(s);
        }
        if s == 0.0 {
            return Ok(self.clone());
        }
        if self.subspace_dimensions() == 0 {
            return self.space().scalar(self.0.weight + s);
        }
        runtime_err("Cannot add a scalar to a non-scalar subspace. Mixed-grade multivectors are not supported.")
    }
    pub fn add_vector_subspace(&self, v: &Vector) -> Result<Subspace> {
        if self.is_zero() {
            return self.space().vector(v, 1.0);
        }
        if v.iter().all(|&x| x == 0.0) {
            return Ok(self.clone());
        }
        if self.subspace_dimensions() == 1 {
            return self.space().vector(&(self.to_vector()? + v), 1.0);
        }
        runtime_err("Cannot add a vector to a non-vector subspace. Dimension mismatch.")
    }
    pub fn add_subspace(&self, other: &Subspace) -> Result<Subspace> {
        if self.is_zero() {
            return Ok(other.clone());
        }
        if other.is_zero() {
            return Ok(self.clone());
        }
        self.combine_same_grade(other, false)
    }
    pub fn subtract_scalar_subspace(&self, s: f64) -> Result<Subspace> {
        if !s.is_finite() {
            return runtime_err("NAN not allowed");
        }
        if self.is_zero() {
            return self.space().scalar(-s);
        }
        if s == 0.0 {
            return Ok(self.clone());
        }
        if self.subspace_dimensions() == 0 {
            return self.space().scalar(self.0.weight - s);
        }
        runtime_err("Cannot subtract a scalar from a non-scalar subspace. Mixed-grade multivectors are not supported.")
    }
    pub fn subtract_vector_subspace(&self, v: &Vector) -> Result<Subspace> {
        if self.is_zero() {
            return self.space().vector(&-v, 1.0);
        }
        if v.iter().all(|&x| x == 0.0) {
            return Ok(self.clone());
        }
        if self.subspace_dimensions() == 1 {
            return self.space().vector(&(self.to_vector()? - v), 1.0);
        }
        runtime_err("Cannot subtract a vector from a non-vector subspace. Dimension mismatch.")
    }
    pub fn subtract_subspace(&self, other: &Subspace) -> Result<Subspace> {
        if self.is_zero() {
            return other.negative();
        }
        if other.is_zero() {
            return Ok(self.clone());
        }
        self.combine_same_grade(other, true)
    }

    // ================================================================ basis access
    pub fn get_basis_matrix(&self) -> Mat {
        self.0.basis.clone()
    }
    pub fn get_weighted_basis_matrix(&self) -> Mat {
        &self.0.basis * self.0.weight
    }
    pub fn basis_vector(&self, i: usize) -> Vector {
        self.0.basis.column(i).into_owned()
    }
    pub fn basis_vectors(&self) -> Vec<Vector> {
        (0..self.subspace_dimensions()).map(|j| self.basis_vector(j)).collect()
    }
    pub fn spanning_vectors(&self) -> Vec<Vector> {
        let g = self.grade();
        if g == 0 {
            return vec![];
        }
        let w = self.abs_weight().powf(1.0 / g as f64);
        if w.abs() <= self.tolerances().zero {
            return vec![];
        }
        (0..g)
            .map(|i| {
                let wi = if i == g - 1 && self.0.weight < 0.0 { -w } else { w };
                self.basis_vector(i) * wi
            })
            .collect()
    }
    pub fn basis_vectors_as_subspaces(&self) -> Result<Vec<Subspace>> {
        self.basis_vectors().iter().map(|v| self.space().vector(v, 1.0)).collect()
    }
    pub fn spanning_vectors_as_subspaces(&self) -> Result<Vec<Subspace>> {
        self.spanning_vectors().iter().map(|v| self.space().vector(v, 1.0)).collect()
    }
    pub fn to_vector(&self) -> Result<Vector> {
        if !self.is_vector() {
            return runtime_err("Subspace must be of grade 1 to be converted to a vector.");
        }
        Ok(self.basis_vector(0) * self.0.weight)
    }
    pub fn get_bivector_matrix(&self) -> Result<Mat> {
        if self.subspace_dimensions() != 2 {
            return runtime_err("Bivector matrix extraction is strictly defined for 2-dimensional subspaces (planes).");
        }
        let (u, v) = (self.basis_vector(0), self.basis_vector(1));
        let mut m = mat::outer(&u, &v) - mat::outer(&v, &u);
        if (self.0.weight - 1.0).abs() > self.tolerances().zero {
            m *= self.0.weight;
        }
        Ok(m)
    }

    // ================================================================ GA unary operations
    pub fn ga_reverse(&self, s: f64) -> Result<Subspace> {
        self.times(if U::reverse_is_negative_of_grade(self.subspace_dimensions()) { -s } else { s })
    }
    pub fn ga_grade_involution(&self, s: f64) -> Result<Subspace> {
        self.times(if self.subspace_dimensions() % 2 == 1 { -s } else { s })
    }
    pub fn ga_clifford_conjugate(&self, s: f64) -> Result<Subspace> {
        self.times(if matches!(self.subspace_dimensions() % 4, 1 | 2) { -s } else { s })
    }
    pub fn ga_hermitian_conjugate(&self, s: f64) -> Result<Subspace> {
        if !self.is_quadratic() {
            return self.ga_reverse(s);
        }
        if self.subspace_dimensions() == 0 {
            return self.times(s);
        }
        let sign = self.metric_gram_matrix_determinant().0;
        if sign > 0 {
            self.ga_reverse(s)
        } else if sign < 0 {
            self.ga_reverse(-s)
        } else {
            self.with_weight(0.0)
        }
    }
    pub fn ga_inverse(&self, s: f64) -> Result<Subspace> {
        let d = self.magnitude_squared();
        if !(s.is_finite() && d.is_finite() && d != 0.0) {
            return runtime_err("blade is not invertible");
        }
        self.ga_reverse(s / d)
    }
    pub fn ga_hermitian_inverse(&self, s: f64) -> Result<Subspace> {
        if !self.is_quadratic() {
            return self.ga_inverse(s);
        }
        let d = self.hermitian_norm_squared();
        if !(s.is_finite() && d.is_finite() && d != 0.0) {
            return runtime_err("blade is not invertible");
        }
        self.ga_hermitian_conjugate(s / d)
    }
    pub fn ga_undual(&self, scaling_factor: f64) -> Result<Subspace> {
        let scale = if U::reverse_is_negative_of_grade(self.subspace_dimensions()) { -scaling_factor } else { scaling_factor };
        if !self.is_quadratic() || self.euclid() {
            return self.hodge_dual(scale);
        }
        let image = self.space().subspace(self.metric_weighted_basis(), self.0.weight, false)?;
        if image.subspace_dimensions() != self.subspace_dimensions() {
            return self.space().scalar_zero();
        }
        image.hodge_dual(scale)
    }
    pub fn ga_dual(&self, scaling_factor: f64) -> Result<Subspace> {
        let inv = self.space().inverse_pseudoscalar_weight();
        if self.is_quadratic() && !inv.is_finite() {
            return runtime_err("The dual is undefined in a degenerate metric (the pseudoscalar has no inverse). Use GaUndual (contraction onto I).");
        }
        self.ga_undual(inv * scaling_factor)
    }
    /// `ga_exp()` of a 2-blade: returns `(scalar part, bivector part)`.
    pub fn ga_exp(&self) -> Result<(f64, Subspace)> {
        if self.subspace_dimensions() != 2 {
            return runtime_err("Not a 2-blade");
        }
        if !self.is_quadratic() {
            let alpha = self.0.weight.abs();
            return Ok((alpha.cos(), self.times(U::sinc(alpha))?));
        }
        let signature = self.squared();
        if signature.abs() <= self.tolerances().zero {
            return Ok((1.0, self.clone()));
        }
        let alpha = signature.abs().sqrt();
        if signature < 0.0 {
            Ok((alpha.cos(), self.times(alpha.sin() / alpha)?))
        } else {
            Ok((U::cs_cosh(alpha), self.times(U::cs_sinh(alpha) / alpha)?))
        }
    }

    // ================================================================ GA binary operations
    pub fn ga_op(&self, other: &Subspace) -> Result<Subspace> {
        if self.subspace_dimensions() == 0 {
            return other.times(self.0.weight);
        }
        if other.subspace_dimensions() == 0 {
            return self.times(other.0.weight);
        }
        self.direct_sum(&[other])
    }
    pub fn outer_product(&self, other: &Subspace) -> Result<Subspace> {
        self.ga_op(other)
    }
    pub fn ga_sp(&self, other: &Subspace) -> Result<Subspace> {
        self.space().scalar(self.inner_product(other)?)
    }
    pub fn ga_lcp(&self, other: &Subspace) -> Result<Subspace> {
        self.left_contraction(other)
    }
    pub fn ga_rcp(&self, other: &Subspace) -> Result<Subspace> {
        self.right_contraction(other)
    }
    pub fn ga_fdp(&self, other: &Subspace) -> Result<Subspace> {
        self.symmetric_inner_product(other)
    }
    pub fn inner_product(&self, other: &Subspace) -> Result<f64> {
        let k = self.subspace_dimensions();
        if k != other.subspace_dimensions() {
            return Ok(0.0);
        }
        if k == 0 {
            return Ok(self.0.weight * other.0.weight);
        }
        let value = if self.is_quadratic() {
            let det = if self.ptr_eq(other) {
                self.gram_determinant_data()
            } else {
                DeterminantData::from_square_matrix(&self.get_cross_gram_matrix(other)?, self.tolerances().zero)
            };
            weighted_determinant(self.0.weight, other.0.weight, det)
        } else if self.ptr_eq(other) {
            self.0.weight * self.0.weight
        } else {
            weighted_determinant(self.0.weight, other.0.weight, determinant_data(&self.get_cross_gram_matrix(other)?, self.tolerances().zero))
        };
        Ok(if U::reverse_is_negative_of_grade(k) { -value } else { value })
    }
    pub fn symmetric_inner_product(&self, other: &Subspace) -> Result<Subspace> {
        if self.subspace_dimensions() <= other.subspace_dimensions() {
            self.left_contraction(other)
        } else {
            self.right_contraction(other)
        }
    }
    pub fn left_contraction(&self, sub: &Subspace) -> Result<Subspace> {
        let (ga, gb) = (self.subspace_dimensions(), sub.subspace_dimensions());
        if ga > gb {
            return self.space().scalar_zero();
        }
        if ga == gb {
            return self.space().scalar(self.inner_product(sub)?);
        }
        if ga == 0 {
            return sub.times(self.0.weight);
        }
        let svd = mat::svd_full(&self.get_cross_gram_matrix(sub)?);
        let threshold = self.tolerances().rank * svd.s[0].max(self.metric_entry_scale());
        let significant: Vec<f64> = svd.s.iter().copied().filter(|&x| x > threshold).collect();
        if significant.len() < ga {
            return self.space().scalar_zero();
        }
        let magnitude = scaled_product(&significant);
        let local = mat::row_range(&svd.vt, ga, gb).transpose();
        let vectors = &sub.0.basis * local;
        let z = self.tolerances().zero;
        let parity = (determinant_sign(&svd.u, z) * determinant_sign(&svd.vt, z)) as f64;
        let rev = if U::reverse_is_negative_of_grade(ga) { -1.0 } else { 1.0 };
        self.new_same(&vectors, self.0.weight * sub.0.weight * magnitude * parity * rev)
    }
    pub fn right_contraction(&self, sub: &Subspace) -> Result<Subspace> {
        let (ga, gb) = (self.subspace_dimensions(), sub.subspace_dimensions());
        if ga < gb {
            return self.space().scalar_zero();
        }
        if ga == gb {
            return self.space().scalar(self.inner_product(sub)?);
        }
        if gb == 0 {
            return self.times(sub.0.weight);
        }
        let svd = mat::svd_full(&self.get_cross_gram_matrix(sub)?);
        let threshold = self.tolerances().rank * svd.s[0].max(self.metric_entry_scale());
        let significant: Vec<f64> = svd.s.iter().copied().filter(|&x| x > threshold).collect();
        if significant.len() < gb {
            return self.space().scalar_zero();
        }
        let magnitude = scaled_product(&significant);
        let local = mat::col_range(&svd.u, gb, ga);
        let vectors = &self.0.basis * local;
        let z = self.tolerances().zero;
        let parity = (determinant_sign(&svd.u, z) * determinant_sign(&svd.vt, z)) as f64;
        let swap = if (gb * (ga - gb)) % 2 == 1 { -1.0 } else { 1.0 };
        let rev = if U::reverse_is_negative_of_grade(gb) { -1.0 } else { 1.0 };
        self.new_same(&vectors, self.0.weight * sub.0.weight * magnitude * parity * swap * rev)
    }
    pub fn vector_left_contraction(&self, v: &Vector) -> Result<Subspace> {
        self.vector_contraction(v, false)
    }
    pub fn vector_right_contraction(&self, v: &Vector) -> Result<Subspace> {
        self.vector_contraction(v, true)
    }

    // ================================================================ maps
    pub fn map_using(&self, m: &Mat) -> Result<Subspace> {
        let n = self.space_dimensions();
        if m.shape() != (n, n) {
            return value_err("Map matrix must be square and match the space dimensions.");
        }
        self.from_linear_image(&(m * &self.0.basis), self.0.weight, m.norm())
    }
    pub fn map_using_cga_musical_isomorphism(&self) -> Result<Subspace> {
        if !self.is_quadratic() || self.euclid() {
            return Ok(self.clone());
        }
        if !self.space().is_minkowski() {
            return runtime_err("Can't apply this map to a non-Minkowski quadratic subspace");
        }
        let n = self.space_dimensions();
        let ne = n - 2;
        let mut b = self.0.basis.clone();
        let ep = self.0.basis.row(ne).into_owned();
        let em = self.0.basis.row(ne + 1).into_owned();
        b.row_mut(ne).copy_from(&(&ep * 1.25 - &em * 0.75));
        b.row_mut(ne + 1).copy_from(&(&ep * 0.75 - &em * 1.25));
        self.from_linear_image(&b, self.0.weight, 0.0)
    }
    /// `rotate_using([(u, v, angle), ...])`.
    pub fn rotate_using(&self, planes: &[(Vector, Vector, f64)]) -> Result<Subspace> {
        let mut b = self.0.basis.clone();
        for (u, v, angle) in planes {
            let (c, s) = (angle.cos(), angle.sin());
            let pu = u.transpose() * &b;
            let pv = v.transpose() * &b;
            let a1 = (&pu * (c - 1.0) - &pv * s).transpose();
            let a2 = (&pu * s + &pv * (c - 1.0)).transpose();
            b = &b + mat::outer(u, &a1) + mat::outer(v, &a2);
        }
        self.new_same(&b, self.0.weight)
    }
    pub fn zero_out_first_rows(&self, k: usize) -> Result<Subspace> {
        let (n, m) = (self.space_dimensions(), self.subspace_dimensions());
        if k == 0 || m == 0 {
            return Ok(self.clone());
        }
        if k >= n {
            return self.space().scalar_zero();
        }
        let mut b = self.0.basis.clone();
        b.rows_mut(0, k).fill(0.0);
        self.from_linear_image(&b, self.0.weight, 1.0)
    }
    pub fn zero_out_last_rows(&self, k: usize) -> Result<Subspace> {
        let (n, m) = (self.space_dimensions(), self.subspace_dimensions());
        if k == 0 || m == 0 {
            return Ok(self.clone());
        }
        if k >= n {
            return self.space().scalar_zero();
        }
        let mut b = self.0.basis.clone();
        b.rows_mut(n - k, k).fill(0.0);
        self.from_linear_image(&b, self.0.weight, 1.0)
    }

    // ================================================================ cross Gram / projections
    pub fn get_metric_cross_matrix(&self, c: &Mat) -> Result<Mat> {
        if c.nrows() != self.space_dimensions() {
            return value_err("Row count must match the space dimensions.");
        }
        if self.is_quadratic() {
            Ok(U::cross_product(self.metric_weighted_basis(), c))
        } else {
            Ok(self.0.basis.transpose() * c)
        }
    }
    pub fn get_metric_cross_vector(&self, v: &Vector) -> Result<Vector> {
        if v.len() != self.space_dimensions() {
            return value_err("Vector dimension must match the space dimensions.");
        }
        if !self.is_quadratic() {
            return Ok(self.0.basis.transpose() * v);
        }
        let k = self.subspace_dimensions();
        let mq = self.metric_weighted_basis();
        let n = v.len();
        let mut buf = vec![0.0; n];
        Ok(Vector::from_iterator(
            k,
            (0..k).map(|j| {
                for i in 0..n {
                    buf[i] = mq[(i, j)] * v[i];
                }
                U::lane_reduce(&buf)
            }),
        ))
    }
    pub fn get_cross_gram_matrix(&self, other: &Subspace) -> Result<Mat> {
        if self.ptr_eq(other) {
            return Ok(self.metric_gram_matrix());
        }
        self.get_metric_cross_matrix(&other.0.basis)
    }
    pub fn project_column_vectors(&self, c: &Mat) -> Result<Mat> {
        let (n, k) = (self.space_dimensions(), self.subspace_dimensions());
        if c.nrows() != n {
            return value_err("Row count must match the space dimensions.");
        }
        if k == 0 {
            return Ok(Mat::zeros(c.nrows(), c.ncols()));
        }
        if k == n {
            return Ok(c.clone());
        }
        Ok(&self.0.basis * self.projection_coordinates(c)?)
    }
    /// `R = M Q G⁺` for a degenerate diagonal metric, else `None` (then the Gram matrix is used).
    ///
    /// On a degenerate metric the Gram matrix `QᵀMQ` has squared the condition number of the non-null part of the basis.
    /// The reciprocal basis is computed from `√|M|·Q` directly, so `G⁺·QᵀMv = Rᵀv` keeps the accuracy that the
    /// pseudo-inverse of G loses.
    pub fn metric_reciprocal_basis(&self) -> Option<&Mat> {
        self.0.metric_reciprocal.get_or_init(|| self.compute_metric_reciprocal_basis()).as_ref()
    }
    fn compute_metric_reciprocal_basis(&self) -> Option<Mat> {
        if self.subspace_dimensions() == 0 || !self.is_quadratic() || !self.space().is_degenerate() {
            return None;
        }
        let m = self.space().metric_matrix();
        let n = m.nrows();
        if (0..n).any(|j| (0..n).any(|i| i != j && m[(i, j)] != 0.0)) {
            return None;
        }
        let q = &self.0.basis;
        let root = m.diagonal().map(|x| x.abs().sqrt());
        let svd = mat::svd_thin(&Mat::from_fn(n, q.ncols(), |i, j| root[i] * q[(i, j)]));
        let rank = self.tolerances().rank;
        let largest = svd.s[0] * svd.s[0];
        let r = svd.s.iter().filter(|&&x| x * x > rank * self.metric_entry_scale().max(largest)).count();
        if r == 0 {
            return Some(Mat::zeros(n, q.ncols()));
        }
        let u = mat::col_range(&svd.u, 0, r);
        // G = V s (UᵀSU) s Vᵀ with S = sign(M): the middle factor carries the signature.
        let su = Mat::from_fn(n, r, |i, j| sgn(m[(i, i)]) * u[(i, j)]);
        let (lam, w) = mat::eigh(&U::symmetrize(&(u.transpose() * &su)));
        if lam.iter().any(|x| x.abs() <= rank) {
            return None;
        }
        let vt = Mat::from_fn(r, q.ncols(), |i, j| svd.vt[(i, j)] / svd.s[i]);
        let inverse = mat::scale_cols(&w, &Vector::from_iterator(r, lam.iter().map(|x| 1.0 / x)));
        let mut result = su * (inverse * (w.transpose() * vt));
        for (i, mut row) in result.row_iter_mut().enumerate() {
            row *= root[i];
        }
        Some(result)
    }
    /// `G⁺ QᵀM c` for the columns of a matrix.
    fn projection_coordinates(&self, c: &Mat) -> Result<Mat> {
        if let Some(reciprocal) = self.metric_reciprocal_basis() {
            return Ok(reciprocal.transpose() * c);
        }
        let y = self.get_metric_cross_matrix(c)?;
        Ok(if self.is_quadratic() && !self.euclid() { self.metric_gram_pseudo_inverse() * y } else { y })
    }
    /// `G⁺ QᵀM v` for a vector.
    fn projection_coordinates_of_vector(&self, v: &Vector) -> Result<Vector> {
        U::check_len(v, self.space_dimensions())?;
        if let Some(reciprocal) = self.metric_reciprocal_basis() {
            return Ok(reciprocal.transpose() * v);
        }
        let y = self.get_metric_cross_vector(v)?;
        Ok(if self.is_quadratic() && !self.euclid() { self.metric_gram_pseudo_inverse() * y } else { y })
    }
    pub fn project_vector(&self, v: &Vector) -> Result<Vector> {
        let (n, k) = (self.space_dimensions(), self.subspace_dimensions());
        if v.len() != n {
            return value_err("Vector dimension must match the space dimensions.");
        }
        if k == 0 {
            return Ok(Vector::zeros(n));
        }
        if k == n {
            return Ok(v.clone());
        }
        Ok(&self.0.basis * self.projection_coordinates_of_vector(v)?)
    }
    pub fn project_subspace(&self, p: &Subspace) -> Result<Subspace> {
        let b = self.project_column_vectors(&p.0.basis)?;
        self.from_linear_image(&b, p.0.weight, b.norm().max(1.0))
    }
    pub fn reject_subspace(&self, r: &Subspace) -> Result<Subspace> {
        let b = &r.0.basis - self.project_column_vectors(&r.0.basis)?;
        self.from_linear_image(&b, r.0.weight, b.norm().max(1.0))
    }
    pub fn reject_vector(&self, v: &Vector) -> Result<Vector> {
        let r = v - self.project_vector(v)?;
        if r.norm() < self.tolerances().geometric * v.norm() {
            return Ok(Vector::zeros(v.len()));
        }
        Ok(r)
    }
    pub fn to_local_coordinates(&self, v: &Vector) -> Result<Vector> {
        if v.len() != self.space_dimensions() {
            return value_err("World vector dimension must match space dimension.");
        }
        Ok(self.0.basis.transpose() * v)
    }
    pub fn to_world_coordinates(&self, v: &Vector) -> Result<Vector> {
        if v.len() != self.subspace_dimensions() {
            return value_err("Local vector dimension must match subspace dimension.");
        }
        Ok(&self.0.basis * v)
    }
    pub fn get_projection_matrix(&self) -> Mat {
        let (n, k) = (self.space_dimensions(), self.subspace_dimensions());
        if k == 0 {
            return Mat::zeros(n, n);
        }
        if k == n {
            return mat::eye(n);
        }
        if !self.is_quadratic() {
            return U::symmetric_outer_gram(&self.0.basis);
        }
        if let Some(reciprocal) = self.metric_reciprocal_basis() {
            return &self.0.basis * reciprocal.transpose();
        }
        let left = if self.euclid() { self.0.basis.clone() } else { &self.0.basis * self.metric_gram_pseudo_inverse() };
        left * self.metric_weighted_basis().transpose()
    }
    pub fn reflect_vector(&self, v: &Vector) -> Result<Vector> {
        Ok(self.project_vector(v)? * 2.0 - v)
    }
    pub fn reflect_column_vectors(&self, c: &Mat) -> Result<Mat> {
        Ok(self.project_column_vectors(c)? * 2.0 - c)
    }
    pub fn reflect_subspace(&self, r: &Subspace) -> Result<Subspace> {
        self.from_linear_image(&self.reflect_column_vectors(&r.0.basis)?, r.0.weight, 0.0)
    }
    pub fn reflect_in_subspace(&self, mirror: &Subspace) -> Result<Subspace> {
        mirror.reflect_subspace(self)
    }
    pub fn reflect_in_hyper_plane(&self, normal: &Vector) -> Result<Subspace> {
        self.subtract_normal_component(normal, 2.0, Some("Reflection undefined for a null vector normal."))
    }
    pub fn project_on_hyper_plane(&self, normal: &Vector) -> Result<Subspace> {
        self.subtract_normal_component(normal, 1.0, Some("Cannot project onto a hyperplane defined by a null vector."))
    }
    pub fn subtract_normal_component(&self, nv: &Vector, factor: f64, null_normal_message: Option<&str>) -> Result<Subspace> {
        let n = self.space_dimensions();
        if nv.len() != n {
            return value_err("Vector dimension must match ambient space dimension.");
        }
        let en = U::safe_norm(nv);
        if !(en > 0.0) || !en.is_finite() {
            return value_err("Normal vector must be non-zero and finite.");
        }
        // A reflection (factor 2) keeps every dimension; a projection can lose one.
        let size = |b: &Mat| if factor == 2.0 { 0.0 } else { b.norm().max(1.0) };
        if !self.is_quadratic() {
            let unit = nv / en;
            let proj = unit.transpose() * &self.0.basis;
            let b = &self.0.basis - mat::outer(&unit, &proj.transpose()) * factor;
            return self.from_linear_image(&b, self.0.weight, size(&b));
        }
        let mn2 = self.space().norm_squared(nv)?;
        if !(mn2.abs() > self.tolerances().zero * self.metric_entry_scale() * en * en) {
            return runtime_err(null_normal_message.unwrap_or("Reflection undefined for a null vector normal.").to_string());
        }
        let overlaps = self.get_metric_cross_vector(nv)?;
        let scale = factor / mn2;
        let b = &self.0.basis - mat::outer(nv, &(overlaps * scale));
        self.from_linear_image(&b, self.0.weight, size(&b))
    }
    pub fn get_reflection_matrix(&self) -> Mat {
        self.get_projection_matrix() * 2.0 - mat::eye(self.space_dimensions())
    }
    pub fn opns_reflect_in_opns_subspace(&self, mirror: &Subspace) -> Result<Subspace> {
        mirror.reflect_subspace(self)
    }
    pub fn opns_reflect_in_ipns_subspace(&self, mirror: &Subspace) -> Result<Subspace> {
        let r = mirror.reflect_subspace(self)?;
        if self.subspace_dimensions() % 2 == 1 {
            r.negative()
        } else {
            Ok(r)
        }
    }
    pub fn ipns_reflect_in_opns_subspace(&self, mirror: &Subspace) -> Result<Subspace> {
        let r = mirror.reflect_subspace(self)?;
        if (mirror.subspace_dimensions() + self.space_dimensions()) % 2 == 1 {
            r.negative()
        } else {
            Ok(r)
        }
    }
    pub fn ipns_reflect_in_ipns_subspace(&self, mirror: &Subspace) -> Result<Subspace> {
        let r = mirror.reflect_subspace(self)?;
        if (mirror.subspace_dimensions() + self.subspace_dimensions()) % 2 == 1 {
            r.negative()
        } else {
            Ok(r)
        }
    }

    // ================================================================ duals / complements
    pub fn get_hodge_dual_data(&self) -> (f64, Mat) {
        let (n, k) = (self.space_dimensions(), self.subspace_dimensions());
        let z = self.tolerances().zero;
        if k == 0 {
            return (self.0.weight, mat::eye(n));
        }
        if k == n {
            return (self.0.weight * determinant_sign(&self.0.basis, z) as f64, Mat::zeros(n, 0));
        }
        let mut r = self.0.basis.clone();
        let mut v = Mat::zeros(n, k);
        let mut applied = vec![false; k];
        let mut parity = 1.0;
        for i in 0..k {
            let x = r.view((i, i), (n - i, 1));
            let norm_x = x.iter().map(|a| a * a).sum::<f64>().sqrt();
            if norm_x <= z {
                continue;
            }
            let u1 = r[(i, i)];
            let tau = if u1 >= 0.0 { norm_x } else { -norm_x };
            let mut vi: Vector = r.view((i, i), (n - i, 1)).column(0).into_owned();
            vi[0] = u1 + tau;
            let nv = vi.dot(&vi).sqrt();
            vi /= nv;
            v.view_mut((i, i), (n - i, 1)).copy_from(&vi);
            let sub = r.view((i, i), (n - i, k - i)).into_owned();
            let dots = vi.transpose() * &sub;
            let upd = sub - (&vi * dots) * 2.0;
            r.view_mut((i, i), (n - i, k - i)).copy_from(&upd);
            for rr in i + 1..n {
                r[(rr, i)] = 0.0;
            }
            applied[i] = true;
            parity = -parity;
        }
        let dual_dim = n - k;
        let mut basis = Mat::zeros(n, dual_dim);
        for j in 0..dual_dim {
            basis[(k + j, j)] = 1.0;
        }
        for i in (0..k).rev() {
            if !applied[i] {
                continue;
            }
            let vi: Vector = v.view((i, i), (n - i, 1)).column(0).into_owned();
            let sub = basis.rows(i, n - i).into_owned();
            let upd = &sub - (&vi * (vi.transpose() * &sub)) * 2.0;
            basis.rows_mut(i, n - i).copy_from(&upd);
        }
        let r_sign: f64 = (0..k).map(|i| sgn(r[(i, i)])).product();
        (self.0.weight * sgn(parity * r_sign), basis)
    }
    pub fn complement(&self, new_scale: f64) -> Result<Subspace> {
        let (n, k) = (self.space_dimensions(), self.subspace_dimensions());
        let z = self.tolerances().zero;
        if k == 0 {
            return self.space().pseudoscalar(new_scale);
        }
        if k == n {
            let sign = determinant_sign(&self.0.basis, z);
            return self.space().scalar(new_scale * if sign < 0 { -1.0 } else { 1.0 });
        }
        let (mut comp, exact) = if !self.is_quadratic() || self.euclid() {
            (self.get_hodge_dual_data().1, true)
        } else {
            let image = self.space().subspace(self.metric_weighted_basis(), 1.0, false)?;
            (image.get_hodge_dual_data().1, image.subspace_dimensions() == k)
        };
        if exact && comp.ncols() > 0 && determinant_sign(&mat::hstack(&[&self.0.basis, &comp], n), z) < 0 {
            comp.column_mut(0).neg_mut();
        }
        self.new_same(&comp, new_scale)
    }
    pub fn hodge_dual(&self, scaling_factor: f64) -> Result<Subspace> {
        let (n, k) = (self.space_dimensions(), self.subspace_dimensions());
        if k == 0 {
            return self.space().pseudoscalar(self.0.weight * scaling_factor);
        }
        if k == n {
            return self.space().scalar(self.0.weight * scaling_factor * determinant_sign(&self.0.basis, self.tolerances().zero) as f64);
        }
        let (w, b) = self.get_hodge_dual_data();
        self.new_same(&b, w * scaling_factor)
    }
    pub fn hodge_undual(&self, scaling_factor: f64) -> Result<Subspace> {
        let (n, k) = (self.space_dimensions(), self.subspace_dimensions());
        let sign = 1 - (((k & !n & 1) as i64) << 1);
        self.hodge_dual(scaling_factor * sign as f64)
    }

    // ================================================================ lattice operations
    pub fn join(&self, other: &Subspace) -> Result<Subspace> {
        let (da, db) = (self.subspace_dimensions(), other.subspace_dimensions());
        if da == 0 && db == 0 {
            return self.space().scalar(1.0);
        }
        if da == 0 {
            return other.with_weight(1.0);
        }
        if db == 0 {
            return self.with_weight(1.0);
        }
        let span = self.space().subspace(&mat::hstack(&[&self.0.basis, &other.0.basis], self.space_dimensions()), 1.0, false)?;
        if span.subspace_dimensions() == 0 {
            self.space().scalar(1.0)
        } else {
            span.with_weight(1.0)
        }
    }
    pub fn union(&self, other: &Subspace) -> Result<Subspace> {
        self.join(other)
    }
    pub fn meet(&self, other: &Subspace) -> Result<Subspace> {
        if self.subspace_dimensions() == 0 || other.subspace_dimensions() == 0 {
            return self.space().scalar_zero();
        }
        let svd = mat::svd_full(&self.cross_gram(other));
        let common: Vec<usize> = (0..svd.s.len()).filter(|&i| svd.s[i] >= 1.0 - self.tolerances().rank).collect();
        if common.is_empty() {
            return self.space().scalar_zero();
        }
        self.new_same(&(&self.0.basis * mat::cols(&svd.u, &common)), 1.0)
    }
    pub fn intersection(&self, other: &Subspace) -> Result<Subspace> {
        self.meet(other)
    }
    pub fn symmetric_difference(&self, other: &Subspace) -> Result<Subspace> {
        let j = self.join(other)?;
        let m = self.meet(other)?;
        if m.subspace_dimensions() == 0 {
            return Ok(j);
        }
        if j.subspace_dimensions() == m.subspace_dimensions() {
            return self.space().scalar_zero();
        }
        let (qj, qm) = (&j.0.basis, &m.0.basis);
        let span = self.space().subspace(&(qj - qm * (qm.transpose() * qj)), 1.0, false)?;
        if span.subspace_dimensions() == 0 {
            self.space().scalar_zero()
        } else {
            span.with_weight(1.0)
        }
    }
    pub fn direct_sum(&self, others: &[&Subspace]) -> Result<Subspace> {
        if others.is_empty() {
            return Ok(self.clone());
        }
        let n = self.space_dimensions();
        let mut total_dim = self.subspace_dimensions();
        let mut total_w = self.0.weight;
        for o in others {
            if o.space_dimensions() != n {
                return value_err("All subspaces must belong to spaces of the same dimension.");
            }
            total_dim += o.subspace_dimensions();
            total_w *= o.0.weight;
        }
        if total_dim > n {
            return self.space().scalar_zero();
        }
        let mut blocks: Vec<&Mat> = vec![&self.0.basis];
        blocks.extend(others.iter().map(|o| &o.0.basis));
        self.from_linear_image(&mat::hstack(&blocks, n), total_w, 1.0)
    }
    pub fn get_reciprocal_subspace(&self) -> Result<Subspace> {
        if self.0.weight == 0.0 {
            return runtime_err("Cannot compute the reciprocal of a zero subspace.");
        }
        let k = self.subspace_dimensions();
        if k == 0 {
            return self.space().scalar(1.0 / self.0.weight);
        }
        let rev = if U::reverse_is_negative_of_grade(k) { -1.0 } else { 1.0 };
        if !self.is_quadratic() {
            return self.new_same(&self.0.basis, rev / self.0.weight);
        }
        if self.is_null() {
            return runtime_err("Cannot compute the reciprocal of a null (degenerate) subspace.");
        }
        let denom = weighted_determinant(self.0.weight, 1.0, self.gram_determinant_data());
        self.new_same(&self.0.basis, rev / denom)
    }
    pub fn get_reciprocal_basis(&self) -> Mat {
        if !self.is_quadratic() || self.euclid() {
            return self.0.basis.clone();
        }
        &self.0.basis * self.metric_gram_pseudo_inverse()
    }
    pub fn get_grassmann_oriented_hyperplane_normal(&self) -> Result<Vector> {
        if self.subspace_dimensions() + 1 != self.space_dimensions() {
            return runtime_err("Subspace must be a hyperplane (dimension n-1).");
        }
        let (w, b) = self.get_hodge_dual_data();
        Ok(b.column(0).into_owned() * w)
    }
    pub fn get_euclidean_oriented_hyperplane_normal(&self) -> Result<Vector> {
        self.get_grassmann_oriented_hyperplane_normal()
    }

    // ================================================================ factoring
    pub fn factor_out(&self, sub: &Subspace) -> Result<Subspace> {
        let (k, m) = (self.subspace_dimensions(), sub.subspace_dimensions());
        let tol = self.tolerances();
        if m == 0 {
            if sub.0.weight.abs() <= tol.zero {
                return runtime_err("Cannot factor out a zero-weight scalar.");
            }
            return self.new_same(&self.0.basis, self.0.weight / sub.0.weight);
        }
        if m > k {
            return runtime_err("Cannot factor out a subspace of higher dimension.");
        }
        if sub.0.weight.abs() <= tol.zero {
            return runtime_err("Cannot factor out a zero-weight subspace.");
        }
        let x = self.0.basis.transpose() * &sub.0.basis;
        if mat::max_abs(&(x.transpose() * &x - mat::eye(m))) > tol.geometric {
            return runtime_err("The provided subspace is not completely contained within this subspace.");
        }
        if m == k {
            return self.space().scalar(self.0.weight / sub.0.weight * determinant_sign(&x, tol.zero) as f64);
        }
        let q = qr_complete(&x);
        let dim_a = k - m;
        let mut ua = mat::col_range(&q, m, m + dim_a);
        if determinant_sign(&mat::hstack(&[&ua, &x], k), tol.zero) < 0 {
            ua.column_mut(0).neg_mut();
        }
        self.new_same(&(&self.0.basis * ua), self.0.weight / sub.0.weight)
    }
    pub fn factor_out_vector(&self, v: &Vector) -> Result<Subspace> {
        if v.len() != self.space_dimensions() {
            return value_err("Vector dimension must match the space dimensions.");
        }
        if self.subspace_dimensions() == 0 {
            return runtime_err("Cannot factor a vector out of a scalar subspace.");
        }
        let vn = U::safe_norm(v);
        if !(vn > self.tolerances().zero) {
            return runtime_err("Cannot factor out a zero vector.");
        }
        let x = self.0.basis.transpose() * v;
        let sine = (v - &self.0.basis * &x).norm() / vn;
        if sine * sine > self.tolerances().geometric {
            return runtime_err("Vector v is not contained in this subspace. The decomposition A = B ∧ v has no exact solution.");
        }
        self.factor_out_local_vector(&x)
    }
    pub fn factor_out_projection_of_vector(&self, v: &Vector) -> Result<Subspace> {
        if self.subspace_dimensions() == 0 {
            return runtime_err("Cannot factor a vector out of a scalar subspace.");
        }
        self.factor_out_local_vector(&self.projection_coordinates_of_vector(v)?)
    }
    pub fn inverse_projection_of_vector(&self, v: &Vector) -> Result<Subspace> {
        if self.subspace_dimensions() == 0 {
            return runtime_err("Left contraction with a scalar subspace yields zero, which has no inverse.");
        }
        let y = self.get_metric_cross_vector(v)?;
        if !self.is_quadratic() {
            let xn = U::safe_norm(&y);
            if !(xn > 0.0) || !xn.is_finite() {
                return runtime_err("The projection of the vector onto the subspace is null or zero. Its inverse is undefined.");
            }
            return self.space().vector(&(&self.0.basis * (y / xn)), 1.0 / xn);
        }
        let x = self.projection_coordinates_of_vector(v)?;
        let proj_sq = x.dot(&y);
        if !(proj_sq.abs() > self.tolerances().zero * self.metric_entry_scale() * x.dot(&x)) {
            return runtime_err("The projection of the vector onto the subspace is null or zero. Its inverse is undefined.");
        }
        let d = &self.0.basis * x;
        let dn = U::safe_norm(&d);
        self.space().vector(&(d / dn), dn / proj_sq)
    }
    /// Split `v` into its parts in this subspace and in `s2` (oblique, not projections).
    ///
    /// Works from one QR factorization `[Q_A Q_B] = Z R` of the frames. Forming the Gram matrix of the combined frame
    /// instead would square its condition number when the subspaces are close.
    pub fn decompose(&self, v: &Vector, s2: &Subspace) -> Result<(Vector, Vector)> {
        let n = self.space_dimensions();
        if v.len() != n || s2.space_dimensions() != n {
            return value_err("Dimension mismatch.");
        }
        let (da, db) = (self.subspace_dimensions(), s2.subspace_dimensions());
        if da == 0 && db == 0 {
            return Ok((Vector::zeros(n), Vector::zeros(n)));
        }
        if db == 0 {
            return Ok((self.project_vector(v)?, Vector::zeros(n)));
        }
        if da == 0 {
            return Ok((Vector::zeros(n), s2.project_vector(v)?));
        }
        let err = || runtime_err("Cannot decompose vector: Subspaces intersect (not a Direct Sum).");
        let m = da + db;
        if m > n {
            return err();
        }
        let frame = mat::hstack(&[&self.0.basis, &s2.0.basis], n);
        let s = mat::singular_values(&frame);
        if !(s[m - 1] > self.tolerances().rank * s[0].max(1.0)) {
            return err();
        }
        let (z, r) = mat::qr(&frame);
        let Some(x) = r.solve_upper_triangular(&self.coordinates_in_orthonormal_frame(&z, v)) else { return err() };
        Ok((&self.0.basis * x.rows(0, da), &s2.0.basis * x.rows(da, db)))
    }
    /// Coordinates of the metric-orthogonal projection of `v` on the span of `z`.
    fn coordinates_in_orthonormal_frame(&self, z: &Mat, v: &Vector) -> Vector {
        // A frame that fills the space needs no metric: the coordinates are exact.
        if !self.is_quadratic() || self.euclid() || z.ncols() == z.nrows() {
            return z.transpose() * v;
        }
        let mz = self.space().get_metric_weighted_column_vectors(z);
        self.solve_symmetric(&U::symmetrize(&(z.transpose() * &mz)), &(mz.transpose() * v))
    }
    pub fn randomize_basis(&self, rng: &mut Rng, ignore_orientation: bool) -> Result<Subspace> {
        let k = self.subspace_dimensions();
        if k == 0 {
            return Ok(self.clone());
        }
        if k == 1 {
            let flip = if rng.random() > 0.5 { 1.0 } else { -1.0 };
            return self.new_same(&(&self.0.basis * flip), self.0.weight * flip);
        }
        let g = Mat::from_fn(k, k, |_, _| rng.standard_normal());
        let (mut q, r) = mat::qr(&g);
        for i in 0..k {
            if r[(i, i)] < 0.0 {
                q.column_mut(i).neg_mut();
            }
        }
        let w = if ignore_orientation { self.0.weight } else { self.0.weight * determinant_sign(&q, self.tolerances().zero) as f64 };
        self.new_same(&(&self.0.basis * q), w)
    }
    pub fn filter_basis_vectors(&self, predicate: impl Fn(&Vector) -> bool) -> Result<Subspace> {
        let cols: Vec<Vector> = self.basis_vectors().into_iter().filter(|c| predicate(c)).collect();
        let b = if cols.is_empty() { Mat::zeros(self.space_dimensions(), 0) } else { mat::column_stack(&cols, self.space_dimensions()) };
        self.new_same(&b, self.0.weight)
    }

    // ================================================================ angles / distances
    fn is_metric_orthonormal_basis(&self, sign: i32) -> bool {
        let k = self.subspace_dimensions();
        if k == 0 {
            return true;
        }
        let g = self.metric_gram_matrix();
        let tolerance = 128.0 * f64::EPSILON * self.metric_entry_scale().max(1.0) * self.space_dimensions() as f64;
        mat::max_abs(&(g - mat::eye(k) * sign as f64)) <= tolerance
    }
    pub fn get_principal_angles(&self, s2: &Subspace) -> Result<Vec<f64>> {
        if self.subspace_dimensions() == 0 || s2.subspace_dimensions() == 0 {
            return Ok(vec![std::f64::consts::FRAC_PI_2]);
        }
        if !self.is_quadratic() || self.euclid() {
            return Ok(la::euclidean_principal_angles(&self.0.basis, &s2.0.basis));
        }
        let ncg = self.metric_inverse_square_root() * self.get_cross_gram_matrix(s2)? * s2.metric_inverse_square_root();
        let sv = mat::singular_values(&ncg);
        let sign_a = self.definite_gram_sign();
        if sign_a != 0 && sign_a == s2.definite_gram_sign() && (sv.is_empty() || sv[0] <= 1.0 + self.tolerances().equivalence) {
            if self.is_metric_orthonormal_basis(sign_a) && s2.is_metric_orthonormal_basis(sign_a) {
                return Ok(la::euclidean_principal_angles(&self.0.basis, &s2.0.basis));
            }
            let on_a = &self.0.basis * self.metric_inverse_square_root();
            let on_b = &s2.0.basis * s2.metric_inverse_square_root();
            let n = self.space_dimensions();
            let svd = mat::svd_thin(&mat::hstack(&[&self.0.basis, &s2.0.basis], n));
            let max_s = svd.s.first().copied().unwrap_or(0.0);
            let rank = svd.s.iter().filter(|&&x| x > max_s * 1e-13).count();
            let w = mat::col_range(&svd.u, 0, rank);
            let gram_w = w.transpose() * self.space().get_metric_weighted_column_vectors(&w);
            let (lam, vec) = mat::eigh(&U::symmetrize(&gram_w));
            let f = Vector::from_iterator(lam.len(), lam.iter().map(|l| l.abs().sqrt()));
            let sqrt_gw = U::symmetric_congruence(&vec, &f);
            let iso_a = &sqrt_gw * (w.transpose() * on_a);
            let iso_b = &sqrt_gw * (w.transpose() * on_b);
            return Ok(la::euclidean_principal_angles(&iso_a, &iso_b));
        }
        let eq = self.tolerances().equivalence;
        let mut angles: Vec<f64> = sv.iter().map(|&x| if x.abs() <= 1.0 + eq { x.abs().min(1.0).acos() } else { x.abs().acosh() }).collect();
        let shared = self.shared_direction_count(s2);
        if shared > 0 {
            let mut order: Vec<usize> = (0..angles.len()).collect();
            order.sort_by(|&i, &j| (sv[i].abs() - 1.0).abs().partial_cmp(&(sv[j].abs() - 1.0).abs()).unwrap());
            for &i in order.iter().take(shared) {
                angles[i] = 0.0;
            }
        }
        angles.sort_by(|a, b| b.partial_cmp(a).unwrap());
        Ok(angles)
    }
    pub fn get_min_principal_angle(&self, s2: &Subspace) -> Result<f64> {
        let a = self.get_principal_angles(s2)?;
        if !self.is_quadratic() || self.euclid() {
            return Ok(a[0]);
        }
        Ok(a.iter().copied().fold(f64::INFINITY, f64::min))
    }
    pub fn get_max_principal_angle(&self, s2: &Subspace) -> Result<f64> {
        let a = self.get_principal_angles(s2)?;
        if !self.is_quadratic() || self.euclid() {
            return Ok(a[a.len() - 1]);
        }
        Ok(a.iter().copied().fold(f64::NEG_INFINITY, f64::max))
    }
    pub fn get_gap_distance(&self, s2: &Subspace) -> Result<f64> {
        let (k1, k2) = (self.subspace_dimensions(), s2.subspace_dimensions());
        if k1 == 0 && k2 == 0 {
            return Ok(0.0);
        }
        if k1 == 0 || k2 == 0 || k1 != k2 {
            return Ok(1.0);
        }
        if self.ptr_eq(s2) {
            return Ok(0.0);
        }
        if !self.is_quadratic() || self.euclid() {
            return Ok(la::largest_principal_sine(&self.0.basis, &s2.0.basis));
        }
        if self.metric_gram_rank() == k1 && s2.metric_gram_rank() == k2 {
            let projected = self.project_column_vectors(&s2.0.basis)?;
            let residual = &s2.0.basis - &projected;
            let sign_a = self.definite_gram_sign();
            if sign_a != 0 && sign_a == s2.definite_gram_sign() {
                if self.is_metric_orthonormal_basis(sign_a) && s2.is_metric_orthonormal_basis(sign_a) {
                    return Ok(la::largest_principal_sine(&self.0.basis, &s2.0.basis));
                }
                let nr = &residual * s2.metric_inverse_square_root();
                let h = nr.transpose() * self.space().get_metric_weighted_column_vectors(&nr);
                let h = (&h + h.transpose()) * (0.5 * sign_a as f64);
                let largest = mat::eigvalsh(&h).iter().copied().fold(f64::NEG_INFINITY, f64::max).max(0.0);
                return Ok(largest.min(1.0).sqrt());
            }
            let pn = projected.norm();
            let rn = residual.norm();
            if rn <= 1024.0 * f64::EPSILON * self.space_dimensions() as f64 * pn.max(5e-324) {
                return Ok(0.0);
            }
            if rn <= 1e-8 * pn.max(1.0) {
                return Ok((rn / pn.max(1.0)).min(1.0));
            }
        }
        let ncg = self.metric_inverse_square_root() * self.get_cross_gram_matrix(s2)? * s2.metric_inverse_square_root();
        let sv = mat::singular_values(&ncg);
        if sv.is_empty() {
            return Ok(0.0);
        }
        let mc = sv[sv.len() - 1];
        if mc >= 1.0 - self.tolerances().equivalence {
            return Ok(0.0);
        }
        Ok((1.0 - (mc * mc).min(1.0)).sqrt())
    }
    pub fn get_geodesic_distance(&self, s2: &Subspace) -> Result<f64> {
        let (k1, k2) = (self.subspace_dimensions(), s2.subspace_dimensions());
        if k1 == 0 && k2 == 0 {
            return Ok(0.0);
        }
        let mut angles = self.get_principal_angles(s2)?;
        while angles.len() < k1.max(k2) {
            angles.push(std::f64::consts::FRAC_PI_2);
        }
        if angles.is_empty() {
            return Ok(0.0);
        }
        if !angles.iter().all(|t| t.is_finite()) {
            return runtime_err("Principal-angle computation produced a non-finite value.");
        }
        Ok((angles.iter().map(|t| t * t).sum::<f64>() / angles.len() as f64).sqrt())
    }
    pub fn get_chordal_distance(&self, other: &Subspace) -> Result<f64> {
        if self.subspace_dimensions() != other.subspace_dimensions() {
            return value_err("Chordal distance requires subspaces of the exact same dimension.");
        }
        if self.ptr_eq(other) || self.subspace_dimensions() == 0 {
            return Ok(0.0);
        }
        let angles = la::euclidean_principal_angles(&self.0.basis, &other.0.basis);
        Ok(angles.iter().map(|t| t.sin().powi(2)).sum::<f64>().sqrt())
    }
    pub fn get_blade_distance(&self, other: &Subspace) -> f64 {
        let k = self.subspace_dimensions();
        let (w1, w2) = (self.0.weight, other.0.weight);
        if k != other.subspace_dimensions() {
            return w1.hypot(w2);
        }
        if k == 0 {
            return (w1 - w2).abs();
        }
        if w1 == 0.0 || w2 == 0.0 {
            return w1.hypot(w2);
        }
        let cross = determinant_sign(&self.cross_gram(other), self.tolerances().zero);
        if cross == 0 {
            return w1.hypot(w2);
        }
        let angles = la::euclidean_principal_angles(&self.0.basis, &other.0.basis);
        let omd = if cross > 0 {
            let mut omd = 0.0;
            for t in &angles {
                let hs = (0.5 * t).sin();
                let u = 2.0 * hs * hs;
                omd = omd * (1.0 - u) + u;
            }
            omd
        } else {
            1.0 + angles.iter().map(|t| t.cos()).product::<f64>()
        };
        let d = w1 - w2;
        (d * d + 2.0 * w1 * w2 * omd).max(0.0).sqrt()
    }
    pub fn get_volume_overlap(&self, other: &Subspace) -> f64 {
        if self.subspace_dimensions() != other.subspace_dimensions() {
            return 0.0;
        }
        determinant_data(&self.cross_gram(other), self.tolerances().zero).value().abs()
    }
    pub fn get_frechet_variance(&self, subspaces: &[Subspace]) -> Result<f64> {
        if subspaces.is_empty() {
            return Ok(0.0);
        }
        let mut s = 0.0;
        for x in subspaces {
            s += self.get_chordal_distance(x)?.powi(2);
        }
        Ok(s / subspaces.len() as f64)
    }
    pub fn slerp(&self, target: &Subspace, t: f64) -> Result<Subspace> {
        let (k, n) = (self.subspace_dimensions(), self.space_dimensions());
        let z = self.tolerances().zero;
        if k != target.subspace_dimensions() {
            return value_err("Subspaces must have the exact same dimension to interpolate.");
        }
        if t <= z {
            return Ok(self.clone());
        }
        if t >= 1.0 - z {
            return Ok(target.clone());
        }
        let ma = z.max(self.0.weight.abs());
        let mb = z.max(target.0.weight.abs());
        let mag = ma.powf(1.0 - t) * mb.powf(t);
        if k == 0 {
            let (sa, sb) = (sgn(self.0.weight), sgn(target.0.weight));
            let s = if sa == sb { sa } else if t < 0.5 { sa } else { sb };
            return self.new_same(&Mat::zeros(n, 0), mag * s);
        }
        let svd = mat::svd_full(&self.cross_gram(target));
        let v = svd.vt.transpose();
        let ua = &self.0.basis * &svd.u;
        let w = &target.0.basis * &v - mat::scale_cols(&ua, &Vector::from_column_slice(&svd.s));
        let mut basis = Mat::zeros(n, k);
        for j in 0..k {
            let sin_theta = w.column(j).norm();
            if !(sin_theta > 0.0) {
                basis.set_column(j, &ua.column(j));
                continue;
            }
            let theta = sin_theta.atan2(svd.s[j]);
            let col = ua.column(j) * (t * theta).cos() + w.column(j) * ((t * theta).sin() / sin_theta);
            basis.set_column(j, &col);
        }
        let sa = sgn(self.0.weight) * if mat::det(&svd.u) < 0.0 { -1.0 } else { 1.0 };
        let sb = sgn(target.0.weight) * if mat::det(&v) < 0.0 { -1.0 } else { 1.0 };
        let s = if sa == sb { sa } else if t < 0.5 { sa } else { sb };
        self.new_same(&basis, mag * s)
    }
    pub fn get_karcher_mean(&self, subspaces: &[Subspace], max_iterations: usize) -> Result<Subspace> {
        if subspaces.is_empty() {
            return value_err("Subspace list cannot be empty.");
        }
        let k = subspaces[0].subspace_dimensions();
        let n = subspaces[0].space_dimensions();
        if subspaces.iter().any(|s| s.subspace_dimensions() != k) {
            return value_err("All subspaces must have the same dimension to compute a mean.");
        }
        if subspaces.len() == 1 || k == 0 {
            return Ok(subspaces[0].clone());
        }
        let mut mean = subspaces[0].0.basis.clone();
        let tol = subspaces[0].tolerances();
        for _ in 0..max_iterations {
            let mut delta = Mat::zeros(n, k);
            for sub in subspaces {
                let p = &sub.0.basis;
                let x = p * robust_invert(&(mean.transpose() * p), &tol) - &mean;
                let svd = mat::svd_thin(&x);
                let at = Vector::from_iterator(svd.s.len(), svd.s.iter().map(|s| s.atan()));
                delta += mat::scale_cols(&svd.u, &at) * &svd.vt;
            }
            delta /= subspaces.len() as f64;
            if delta.norm() < tol.convergence {
                break;
            }
            let svd = mat::svd_thin(&delta);
            let cos = Vector::from_iterator(svd.s.len(), svd.s.iter().map(|s| s.cos()));
            let sin = Vector::from_iterator(svd.s.len(), svd.s.iter().map(|s| s.sin()));
            let nxt = (mat::scale_cols(&(&mean * svd.vt.transpose()), &cos) + mat::scale_cols(&svd.u, &sin)) * &svd.vt;
            let (mut q, r) = mat::qr(&nxt);
            for i in 0..q.ncols() {
                if r[(i, i)] < 0.0 {
                    q.column_mut(i).neg_mut();
                }
            }
            mean = q;
        }
        let mut mag = 0.0;
        let mut vote = 0i64;
        for sub in subspaces {
            mag += sub.0.weight.abs();
            let rel = determinant_sign(&(mean.transpose() * &sub.0.basis), tol.zero);
            vote += sgn(sub.0.weight) as i64 * rel.signum() as i64;
        }
        let w = mag / subspaces.len() as f64 * if vote < 0 { -1.0 } else { 1.0 };
        self.space().subspace(&mean, w, true)
    }

    // ================================================================ least squares
    pub fn solve_constrained_least_squares(&self, a: &Mat, b: &Vector) -> Result<Vector> {
        if a.ncols() != self.space_dimensions() {
            return value_err("Matrix column count must match the space dimension.");
        }
        if self.subspace_dimensions() == 0 {
            return Ok(Vector::zeros(self.space_dimensions()));
        }
        let z = mat::pinv(&(a * &self.0.basis), f64::EPSILON * a.nrows().max(self.subspace_dimensions()) as f64) * b;
        Ok(&self.0.basis * z)
    }
    pub fn solve_constrained_total_least_squares(&self, a: &Mat, b: &Vector) -> Result<Vector> {
        if a.ncols() != self.space_dimensions() {
            return value_err("Matrix column count must match the space dimension.");
        }
        let k = self.subspace_dimensions();
        if k == 0 {
            return Ok(Vector::zeros(self.space_dimensions()));
        }
        let ab = a * &self.0.basis;
        let mut aug = Mat::zeros(a.nrows(), k + 1);
        aug.view_mut((0, 0), (a.nrows(), k)).copy_from(&ab);
        aug.set_column(k, b);
        let svd = mat::svd_full(&aug);
        let last = la::refine_smallest_singular_vector(&aug, &svd.vt.row(svd.vt.nrows() - 1).transpose());
        let vl = last[k];
        if vl.abs() < self.tolerances().zero {
            return runtime_err("Total least squares solution is degenerate: v_last ≈ 0.");
        }
        Ok(&self.0.basis * (last.rows(0, k) * (-1.0 / vl)))
    }

    // ================================================================ alignment
    pub fn align_with_basis(&self, k: usize) -> Result<(Subspace, Similitude)> {
        if self.is_quadratic() && !self.euclid() {
            return Err(NugaError::NotImplemented("AlignWithBasis uses Euclidean reflections and is only defined for a Euclidean metric.".into()));
        }
        let mut basis = self.0.basis.clone();
        let (n, m) = basis.shape();
        let z = self.tolerances().zero;
        let mut normals = vec![];
        for j in 0..k.min(m) {
            let mut x = basis.column(j).into_owned();
            x.rows_mut(0, j).fill(0.0);
            let xsq = x.dot(&x);
            if xsq.abs() < z {
                continue;
            }
            let mut alpha = xsq.sqrt();
            if x[j] >= 0.0 {
                alpha = -alpha;
            }
            let mut v = x.clone();
            v[j] -= alpha;
            let vsq = v.dot(&v);
            if vsq.abs() < z {
                continue;
            }
            let proj = (v.transpose() * &basis) * (-2.0 / vsq);
            basis += &v * proj;
            normals.push(&v / vsq.sqrt());
        }
        normals.reverse();
        let aligned = self.space().subspace(&basis, self.0.weight, false)?;
        let m = if normals.is_empty() { Mat::zeros(n, 0) } else { mat::column_stack(&normals, n) };
        Ok((aligned, self.space().similitude(&m, 1.0)?))
    }
    pub fn align_with_subspace(&self, target: &Subspace) -> Result<(Subspace, Similitude)> {
        if self.is_quadratic() && !self.euclid() {
            return Err(NugaError::NotImplemented("AlignWithSubspace uses Euclidean reflections and is only defined for a Euclidean metric.".into()));
        }
        let mut basis = self.0.basis.clone();
        let (n, k) = basis.shape();
        let tv = &target.0.basis;
        let align_tol = 8.0 * f64::EPSILON * n.max(1) as f64;
        let zsq = self.tolerances().zero.powi(2);
        let mut refl: Vec<Vector> = vec![];
        let mut reflect = |basis: &mut Mat, normal: &Vector, nsq: f64| {
            let proj = (normal.transpose() * &*basis) * (-2.0 / nsq);
            *basis += normal * proj;
            refl.push(normal / nsq.sqrt());
        };
        for j in 0..k.min(target.subspace_dimensions()) {
            let mut x = basis.column(j).into_owned();
            let mut y = tv.column(j).into_owned();
            for i in 0..j {
                let t = tv.column(i).into_owned();
                let tsq = t.dot(&t);
                if tsq <= zsq {
                    continue;
                }
                x -= &t * (x.dot(&t) / tsq);
                y -= &t * (y.dot(&t) / tsq);
            }
            let (xsq, ysq) = (x.dot(&x), y.dot(&y));
            if xsq <= zsq || ysq <= zsq {
                continue;
            }
            let alpha = (xsq / ysq).sqrt();
            let diff = &x - &y * alpha;
            let summ = &x + &y * alpha;
            let (dsq, ssq) = (diff.dot(&diff), summ.dot(&summ));
            if dsq.sqrt() <= align_tol * xsq.sqrt() {
                continue;
            }
            if dsq >= ssq {
                reflect(&mut basis, &diff, dsq);
            } else {
                reflect(&mut basis, &summ, ssq);
                reflect(&mut basis, &y, ysq);
            }
        }
        refl.reverse();
        let aligned = self.space().subspace(&basis, self.0.weight, false)?;
        let m = if refl.is_empty() { Mat::zeros(n, 0) } else { mat::column_stack(&refl, n) };
        Ok((aligned, self.space().similitude(&m, 1.0)?))
    }
    pub fn align_to(&self, reflected: &Subspace, target: &Subspace) -> Result<Subspace> {
        let rot = la::optimal_euclidean_subspace_rotation(&reflected.0.basis, &target.0.basis);
        Subspace::new(self.space(), &(rot * &reflected.0.basis), reflected.0.weight, true)
    }
    pub fn get_optimal_subspace_rotation_matrix(&self, s2: &Subspace) -> Mat {
        la::optimal_euclidean_subspace_rotation(&self.0.basis, &s2.0.basis)
    }
    pub fn get_optimal_basis_rotation_matrix(&self, s2: &Subspace, weights: Option<&Vector>) -> Mat {
        la::optimal_euclidean_frame_rotation_weighted(&self.0.basis, &s2.0.basis, weights)
    }
    pub fn set_space(&self, space: &Space, weight: Option<f64>) -> Result<Subspace> {
        if self.space_dimensions() != space.dimensions() {
            return runtime_err("Space dimensions differ.");
        }
        space.subspace(&self.0.basis, weight.unwrap_or(self.0.weight), true)
    }

    // ================================================================ text output
    /// `get_ga_basis_scalar_dictionary`: list of `(sorted basis indices, coefficient)`.
    pub fn get_ga_basis_scalar_dictionary(&self, scaling_factor: f64) -> Vec<(Vec<usize>, f64)> {
        let (n, k) = (self.space_dimensions(), self.subspace_dimensions());
        let ws = self.0.weight * scaling_factor;
        let scale = ws.abs();
        let tol = self.tolerances().zero * scale;
        let mut out = vec![];
        if k == 0 {
            if scale > tol {
                out.push((vec![], ws));
            }
            return out;
        }
        if scale <= tol {
            return out;
        }
        let q = &self.0.basis;
        for comb in crate::spaces::factories::combinations(n, k) {
            let sub = Mat::from_fn(k, k, |i, j| q[(comb[i], j)]);
            let det = match k {
                1 => sub[(0, 0)],
                2 => sub[(0, 0)] * sub[(1, 1)] - sub[(0, 1)] * sub[(1, 0)],
                _ => DeterminantData::from_square_matrix(&sub, 0.0).value(),
            };
            let c = ws * det;
            if c.abs() > tol {
                out.push((comb, c));
            }
        }
        out
    }
    fn format_terms(&self, basis_subscripts: Option<&[String]>, latex: bool) -> String {
        let n = self.space_dimensions();
        let bs: Vec<String> = match basis_subscripts {
            Some(b) => b.to_vec(),
            None => (1..=n).map(|i| i.to_string()).collect(),
        };
        let eq = self.tolerances().equivalence;
        let mut terms: Vec<(Vec<usize>, f64)> = self.get_ga_basis_scalar_dictionary(1.0).into_iter().filter(|(_, c)| c.abs() > self.tolerances().zero).collect();
        terms.sort_by(|a, b| (a.0.len(), &a.0).cmp(&(b.0.len(), &b.0)));
        if terms.is_empty() {
            return "0".into();
        }
        let fmt = |x: f64| -> String {
            if x.is_nan() {
                return "\\text{NaN}".into();
            }
            if x.is_infinite() {
                return "\\infty".into();
            }
            if (x - x.round()).abs() <= eq {
                return format!("{}", x.round() as i64);
            }
            if latex {
                for den in 2..21 {
                    let num = (x * den as f64).round();
                    if (x - num / den as f64).abs() <= eq && num != 0.0 {
                        return format!("\\frac{{{}}}{{{}}}", num as i64, den);
                    }
                }
            }
            fmt_g6(x)
        };
        let mut out = String::new();
        for (idx, (key, c)) in terms.iter().enumerate() {
            let prefix = if idx == 0 {
                if *c < 0.0 {
                    "-"
                } else {
                    ""
                }
            } else if *c < 0.0 {
                " - "
            } else {
                " + "
            };
            let a = c.abs();
            if key.is_empty() {
                out += &format!("{prefix}{}", fmt(a));
                continue;
            }
            let coeff = if (a - 1.0).abs() <= eq { String::new() } else { fmt(a) + " " };
            let label = key.iter().map(|&i| bs[i].clone()).collect::<Vec<_>>().join(",");
            let blade = if latex { format!("\\boldsymbol{{e}}_{{{label}}}") } else { format!("<{label}>") };
            out += &format!("{prefix}{coeff}{blade}");
        }
        out
    }
    pub fn to_ga_text(&self, basis_subscripts: Option<&[String]>) -> String {
        self.format_terms(basis_subscripts, false)
    }
    pub fn to_ga_latex(&self, basis_subscripts: Option<&[String]>) -> String {
        self.format_terms(basis_subscripts, true)
    }
}

/// `np.linalg.qr(x, mode='complete')` Q factor.
pub(crate) fn qr_complete(x: &Mat) -> Mat {
    let (m, _) = x.shape();
    let (q, _) = mat::qr(x);
    if q.ncols() == m {
        return q;
    }
    mat::complete_orthonormal(&q)
}

/// Python `f'{x:.6g}'`.
pub fn fmt_g6(x: f64) -> String {
    fmt_g(x, 6, false)
}

/// Python `%.{p}g` / `%.{p}G` formatting.
pub fn fmt_g(x: f64, p: usize, upper: bool) -> String {
    if x == 0.0 {
        return "0".into();
    }
    if !x.is_finite() {
        return if x.is_nan() { "nan".into() } else if x > 0.0 { "inf".into() } else { "-inf".into() };
    }
    let p = p.max(1);
    let e = format!("{:.*e}", p - 1, x);
    let (mant, exp) = e.split_once('e').unwrap();
    let exp: i32 = exp.parse().unwrap();
    let s = if exp < -4 || exp >= p as i32 {
        let mant = trim_zeros(mant);
        format!("{}{}{}{:02}", mant, if upper { 'E' } else { 'e' }, if exp < 0 { '-' } else { '+' }, exp.abs())
    } else {
        let decimals = (p as i32 - 1 - exp).max(0) as usize;
        trim_zeros(&format!("{:.*}", decimals, x))
    };
    s
}

fn trim_zeros(s: &str) -> String {
    if s.contains('.') {
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    } else {
        s.to_string()
    }
}
