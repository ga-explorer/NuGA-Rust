//! Real quadratic spaces: ℝⁿ with a symmetric bilinear form stored as its metric matrix M,
//! B(u, v) = uᵀ M v (port of `clifford/form.py`).
use std::sync::{Arc, OnceLock};

use crate::error::{NugaError, Result};
use crate::mat::{self, Mat, Vector};
use crate::tolerances::CliffordTolerances as Tolerances;

use super::multivector::Algebra;

/// Inertia of the metric: counts of positive, negative and zero eigenvalues.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Signature {
    pub p: usize,
    pub q: usize,
    pub r: usize,
}
impl Signature {
    pub fn dimension(&self) -> usize {
        self.p + self.q + self.r
    }
}

pub(crate) struct FormInner {
    pub metric: Mat,
    pub tolerances: Tolerances,
    pub signature: Signature,
    pub is_diagonal: bool,
    pub algebra: OnceLock<std::result::Result<Arc<Algebra>, NugaError>>,
}

/// A real vector space with a symmetric bilinear form. Immutable and cheap to clone.
#[derive(Clone)]
pub struct QuadraticForm(pub(crate) Arc<FormInner>);

impl PartialEq for QuadraticForm {
    fn eq(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.0, &other.0) || self.0.metric == other.0.metric
    }
}

impl std::fmt::Debug for QuadraticForm {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.repr())
    }
}

fn require_positive(n: usize) -> Result<()> {
    if n < 1 {
        return Err(NugaError::Value("dimension must be at least 1".into()));
    }
    Ok(())
}

impl QuadraticForm {
    pub fn new(metric: &Mat, tolerances: Option<Tolerances>) -> Result<Self> {
        if metric.nrows() != metric.ncols() {
            return Err(NugaError::Value(format!(
                "metric must be a square matrix, got shape ({}, {})",
                metric.nrows(),
                metric.ncols()
            )));
        }
        let n = metric.nrows();
        let tol = tolerances.unwrap_or_else(|| Tolerances::from_dimensions(n));
        let scale = if n > 0 { 1f64.max(mat::max_abs(metric)) } else { 1.0 };
        let atol = tol.equivalence * scale;
        for i in 0..n {
            for j in 0..n {
                if (metric[(i, j)] - metric[(j, i)]).abs() > atol {
                    return Err(NugaError::Value("metric matrix must be symmetric".into()));
                }
            }
        }
        let m = (metric + metric.transpose()) * 0.5;
        let mut is_diagonal = true;
        for i in 0..n {
            for j in 0..n {
                if i != j && m[(i, j)] != 0.0 {
                    is_diagonal = false;
                }
            }
        }
        let signature = Self::compute_signature(&m, is_diagonal, &tol);
        Ok(QuadraticForm(Arc::new(FormInner { metric: m, tolerances: tol, signature, is_diagonal, algebra: OnceLock::new() })))
    }

    // factories
    pub fn from_metric(metric: &Mat, tolerances: Option<Tolerances>) -> Result<Self> {
        Self::new(metric, tolerances)
    }
    pub fn from_diagonal(diagonal: &[f64], tolerances: Option<Tolerances>) -> Result<Self> {
        let n = diagonal.len();
        Self::new(&Mat::from_fn(n, n, |i, j| if i == j { diagonal[i] } else { 0.0 }), tolerances)
    }
    pub fn from_signature(p: usize, q: usize, r: usize) -> Result<Self> {
        let mut d = vec![1.0; p];
        d.extend(std::iter::repeat(-1.0).take(q));
        d.extend(std::iter::repeat(0.0).take(r));
        Self::from_diagonal(&d, None)
    }
    pub fn euclidean(n: usize) -> Result<Self> {
        Self::from_signature(n, 0, 0)
    }
    pub fn anti_euclidean(n: usize) -> Result<Self> {
        Self::from_signature(0, n, 0)
    }
    pub fn semi_euclidean(p: usize, q: usize) -> Result<Self> {
        Self::from_signature(p, q, 0)
    }
    /// diag(1, …, 1, −1): the last axis is time-like.
    pub fn minkowski(n: usize) -> Result<Self> {
        require_positive(n)?;
        let mut d = vec![1.0; n - 1];
        d.push(-1.0);
        Self::from_diagonal(&d, None)
    }
    /// diag(1, −1, …, −1): the first axis is time-like.
    pub fn lorentzian(n: usize) -> Result<Self> {
        require_positive(n)?;
        let mut d = vec![1.0];
        d.extend(std::iter::repeat(-1.0).take(n - 1));
        Self::from_diagonal(&d, None)
    }
    /// diag(1, …, 1, 0): degenerate in the last axis.
    pub fn galilean(n: usize) -> Result<Self> {
        require_positive(n)?;
        let mut d = vec![1.0; n - 1];
        d.push(0.0);
        Self::from_diagonal(&d, None)
    }

    // properties
    pub fn dimension(&self) -> usize {
        self.0.metric.nrows()
    }
    pub fn tolerances(&self) -> Tolerances {
        self.0.tolerances
    }
    pub fn metric(&self) -> &Mat {
        &self.0.metric
    }
    pub fn signature(&self) -> Signature {
        self.0.signature
    }
    pub fn is_diagonal(&self) -> bool {
        self.0.is_diagonal
    }
    pub fn is_degenerate(&self) -> bool {
        self.0.signature.r > 0
    }
    pub fn is_euclidean(&self) -> bool {
        self.0.is_diagonal && (0..self.dimension()).all(|i| self.0.metric[(i, i)] == 1.0)
    }
    pub fn is_positive_definite(&self) -> bool {
        self.0.signature.p == self.dimension()
    }
    pub fn is_minkowski(&self) -> bool {
        let s = self.0.signature;
        self.dimension() >= 2 && s.q == 1 && s.r == 0
    }

    // bilinear form
    pub fn bilinear_form(&self, u: &[f64], v: &[f64]) -> Result<f64> {
        let (u, v) = (self.vec(u)?, self.vec(v)?);
        Ok(u.dot(&(&self.0.metric * v)))
    }
    pub fn inner_product(&self, u: &[f64], v: &[f64]) -> Result<f64> {
        self.bilinear_form(u, v)
    }
    pub fn norm_squared(&self, v: &[f64]) -> Result<f64> {
        let x = self.vec(v)?;
        Ok(x.dot(&(&self.0.metric * &x)))
    }
    pub fn norm(&self, v: &[f64]) -> Result<f64> {
        Ok(self.norm_squared(v)?.abs().sqrt())
    }
    pub fn distance_squared(&self, u: &[f64], v: &[f64]) -> Result<f64> {
        let d = self.vec(u)? - self.vec(v)?;
        self.norm_squared(d.as_slice())
    }
    pub fn distance(&self, u: &[f64], v: &[f64]) -> Result<f64> {
        Ok(self.distance_squared(u, v)?.abs().sqrt())
    }
    /// Q(v) zero relative to the size of v and of M; the zero vector counts as null.
    pub fn is_null_vector(&self, v: &[f64]) -> Result<bool> {
        let x = self.vec(v)?;
        let e2 = x.dot(&x);
        let tol = self.0.tolerances;
        if e2 <= tol.zero * tol.zero {
            return Ok(true);
        }
        Ok(self.norm_squared(v)?.abs() <= tol.equivalence * self.metric_scale() * e2)
    }
    pub fn metric_weighted_vector(&self, v: &[f64]) -> Result<Vector> {
        Ok(&self.0.metric * self.vec(v)?)
    }
    /// Bᵀ M B for column vectors B, made exactly symmetric.
    pub fn gram_matrix(&self, basis: &Mat) -> Result<Mat> {
        self.columns(basis)?;
        let g = basis.transpose() * &self.0.metric * basis;
        Ok((&g + g.transpose()) * 0.5)
    }
    /// F (Fᵀ M F)⁺: the reciprocal frame of the columns of F.
    pub fn reciprocal_frame(&self, frame: &Mat) -> Result<Mat> {
        let g = self.gram_matrix(frame)?;
        Ok(frame * pinv_hermitian(&g, self.0.tolerances.zero))
    }
    pub fn basis_vector(&self, i: usize) -> Result<Vector> {
        if i >= self.dimension() {
            return Err(NugaError::Index(format!("basis index {} out of range for dimension {}", i, self.dimension())));
        }
        let mut e = Vector::zeros(self.dimension());
        e[i] = 1.0;
        Ok(e)
    }

    pub fn repr(&self) -> String {
        let n = self.dimension();
        let f = |x: f64| if x == x.trunc() && x.abs() < 1e16 { format!("{:.1}", x) } else { format!("{}", x) };
        if self.0.is_diagonal {
            let d: Vec<String> = (0..n).map(|i| f(self.0.metric[(i, i)])).collect();
            format!("QuadraticForm.from_diagonal([{}])", d.join(", "))
        } else {
            let rows: Vec<String> = (0..n).map(|i| format!("[{}]", (0..n).map(|j| f(self.0.metric[(i, j)])).collect::<Vec<_>>().join(", "))).collect();
            format!("QuadraticForm.from_metric([{}])", rows.join(", "))
        }
    }

    // helpers
    fn metric_scale(&self) -> f64 {
        if self.dimension() > 0 { 1f64.max(mat::max_abs(&self.0.metric)) } else { 1.0 }
    }
    fn compute_signature(m: &Mat, is_diagonal: bool, tol: &Tolerances) -> Signature {
        let n = m.nrows();
        if n == 0 {
            return Signature { p: 0, q: 0, r: 0 };
        }
        let eig: Vec<f64> = if is_diagonal { (0..n).map(|i| m[(i, i)]).collect() } else { mat::eigvalsh(m) };
        let cut = tol.zero * 1f64.max(mat::max_abs(m));
        Signature {
            p: eig.iter().filter(|&&e| e > cut).count(),
            q: eig.iter().filter(|&&e| e < -cut).count(),
            r: eig.iter().filter(|&&e| e.abs() <= cut).count(),
        }
    }
    fn vec(&self, v: &[f64]) -> Result<Vector> {
        if v.len() != self.dimension() {
            return Err(NugaError::Value(format!("expected a vector of length {}, got shape ({},)", self.dimension(), v.len())));
        }
        Ok(Vector::from_column_slice(v))
    }
    fn columns(&self, b: &Mat) -> Result<()> {
        if b.nrows() != self.dimension() {
            return Err(NugaError::Value(format!(
                "expected a matrix with {} rows, got shape ({}, {})",
                self.dimension(),
                b.nrows(),
                b.ncols()
            )));
        }
        Ok(())
    }
}

/// `np.linalg.pinv(g, rcond, hermitian=True)`: eigen-based pseudo-inverse, cut-off rcond·max|λ|.
fn pinv_hermitian(g: &Mat, rcond: f64) -> Mat {
    let (w, v) = mat::eigh(g);
    let n = g.nrows();
    if n == 0 {
        return g.clone();
    }
    let cut = rcond * w.iter().fold(0f64, |a, x| a.max(x.abs()));
    let mut d = Mat::zeros(n, n);
    for i in 0..n {
        if w[i].abs() > cut {
            d[(i, i)] = 1.0 / w[i];
        }
    }
    &v * d * v.transpose()
}
