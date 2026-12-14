//! Port of `nuga/spaces/*`: one `Space` type covering the five families
//! (Grassmann, Euclidean, Canonical, Sylvester, Witt). Python subclass overrides become
//! `match` arms on [`Kind`]; methods keep the Python names.
//!
//! | Python | Rust |
//! |---|---|
//! | `GrassmannSpace.grassmann(n)` | `Space::grassmann(n)` |
//! | `EuclideanQuadraticSpace.euclidean(n)` | `Space::euclidean(n)` |
//! | `CanonicalQuadraticSpace.canonical(eta)` | `Space::canonical(&eta)` |
//! | `SylvesterQuadraticSpace.sylvester(M)` | `Space::sylvester_from_metric(&m)` |
//! | `WittQuadraticSpace.witt(p, q)` | `Space::witt(p, q)` |
pub mod base;
pub mod factories;
pub mod spectral;

use crate::error::{value_err, Result};
use crate::kernels::utils as U;
use crate::mat::{self, Mat, Vector};
use crate::tolerances::Tolerances;
use std::sync::Arc;

pub const INV_SQRT2: f64 = 0.7071067811865476;

/// `QuadraticSpaceMetricMatrixKind`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MetricMatrixKind {
    Euclidean = 0,
    Diagonal = 1,
    Symmetric = 2,
    Witt = 3,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Family {
    Grassmann,
    Euclidean,
    Canonical,
    Sylvester,
    Witt,
}

#[derive(Debug)]
pub struct CanonicalData {
    pub eta: Vector,
    pub is_euclidean: bool,
    pub is_positive_definite: bool,
    pub is_negative_definite: bool,
    pub is_definite: bool,
    pub is_pseudo_euclidean: bool,
    pub is_galilean: bool,
    pub is_minkowski: bool,
}

#[derive(Debug)]
pub struct SylvesterData {
    pub base: Space,
    pub q: Mat,
    pub s: Vector,
    pub to_base: Mat,
    pub from_base: Mat,
    pub to_base_t: Mat,
    pub from_base_t: Mat,
    pub is_diagonal: bool,
    pub is_unit_scaling: bool,
    pub pattern: Option<Vec<i32>>,
    pub mct: Option<Mat>,
}

#[derive(Debug)]
pub struct WittData {
    pub p: usize,
    pub q: usize,
    pub r: usize,
    pub t: usize,
    pub tail_sign: f64,
    pub canonical: Space,
}

#[derive(Debug)]
pub enum Kind {
    Grassmann,
    Euclidean,
    Canonical(CanonicalData),
    Sylvester(Box<SylvesterData>),
    Witt(Box<WittData>),
}

#[derive(Debug)]
pub struct SpaceInner {
    pub n: usize,
    pub tol: Tolerances,
    pub metric_check_tol: f64,
    pub kind: Kind,
    pub metric: Mat,
    pub metric_inv: Mat,
    pub metric_entry_scale: f64,
    pub metric_rank: usize,
    pub is_degenerate: bool,
    /// Grassmann engine with the same dimension and tolerances (`base_grassmann_space`).
    pub grassmann: Option<Space>,
}

/// A real quadratic space (cheap to clone: reference counted).
#[derive(Debug, Clone)]
pub struct Space(pub Arc<SpaceInner>);

pub fn resolve_tolerances(n: usize, tol: Option<Tolerances>) -> Tolerances {
    match tol {
        None => Tolerances::from_dimensions(n, None),
        Some(t) => t.set_dimensions(n),
    }
}

impl Space {
    // ------------------------------------------------------------ construction
    fn build(n: usize, tol: Tolerances, kind: Kind, metric: Mat, metric_inv: Mat) -> Result<Space> {
        if !tol.is_valid() {
            return value_err("tolerances are not valid");
        }
        let is_grassmann = matches!(kind, Kind::Grassmann);
        let metric_entry_scale = if is_grassmann { 1.0 } else { mat::max_abs(&metric) };
        let metric_rank = if is_grassmann {
            n
        } else {
            let mut trace = 0.0;
            for i in 0..n {
                for j in 0..n {
                    if metric[(i, j)] != 0.0 {
                        trace += metric[(i, j)] * metric_inv[(i, j)];
                    }
                }
            }
            trace.round() as usize
        };
        let is_degenerate = if is_grassmann {
            false
        } else {
            let s = mat::singular_values(&metric);
            !s.is_empty() && (s[s.len() - 1] <= tol.rank * s[0].max(0.0) || s[0] == 0.0)
        };
        let grassmann = if is_grassmann { None } else { Some(Space::grassmann_with(n, Some(tol))?) };
        Ok(Space(Arc::new(SpaceInner {
            n,
            tol,
            metric_check_tol: tol.metric_check_tolerance(Some(n)),
            kind,
            metric,
            metric_inv,
            metric_entry_scale,
            metric_rank,
            is_degenerate,
            grassmann,
        })))
    }

    /// `GrassmannSpace.grassmann(n)`.
    pub fn grassmann(n: usize) -> Result<Space> {
        Self::grassmann_with(n, None)
    }
    pub fn grassmann_with(n: usize, tol: Option<Tolerances>) -> Result<Space> {
        if n < 1 {
            return value_err("dimensions must be at least 1");
        }
        let tol = resolve_tolerances(n, tol);
        Space::build(n, tol, Kind::Grassmann, mat::eye(n), mat::eye(n))
    }

    /// `EuclideanQuadraticSpace.euclidean(n)`.
    pub fn euclidean(n: usize) -> Result<Space> {
        Self::euclidean_with(n, None)
    }
    pub fn euclidean_with(n: usize, tol: Option<Tolerances>) -> Result<Space> {
        if n < 1 {
            return value_err("dimensions");
        }
        let tol = resolve_tolerances(n, tol);
        Space::build(n, tol, Kind::Euclidean, mat::eye(n), mat::eye(n))
    }

    /// `CanonicalQuadraticSpace.canonical(eta)`.
    pub fn canonical(eta: &[f64]) -> Result<Space> {
        Self::canonical_with(eta, None)
    }
    pub fn canonical_with(eta: &[f64], tol: Option<Tolerances>) -> Result<Space> {
        let n = eta.len();
        if n < 1 {
            return value_err("dimensions");
        }
        if !eta.iter().all(|&x| x == 1.0 || x == -1.0 || x == 0.0) {
            return value_err("A canonical metric diagonal must contain only -1, 0 and +1; use SylvesterQuadraticSpace.diagonal for a general diagonal metric.");
        }
        let tol = resolve_tolerances(n, tol);
        let eta_v = Vector::from_column_slice(eta);
        let all_positive = eta.iter().all(|&x| x == 1.0);
        let all_negative = eta.iter().all(|&x| x == -1.0);
        let non_degenerate = eta.iter().all(|&x| x != 0.0);
        let prefix_ones = eta[..n - 1].iter().all(|&x| x == 1.0);
        let data = CanonicalData {
            eta: eta_v.clone(),
            is_euclidean: all_positive,
            is_positive_definite: all_positive,
            is_negative_definite: all_negative,
            is_definite: all_positive || all_negative,
            is_pseudo_euclidean: non_degenerate,
            is_galilean: eta[n - 1] == 0.0 && prefix_ones,
            is_minkowski: eta[n - 1] == -1.0 && prefix_ones,
        };
        let m = mat::diag(&eta_v);
        Space::build(n, tol, Kind::Canonical(data), m.clone(), m)
    }
    pub fn canonical_euclidean(n: usize) -> Result<Space> {
        Self::canonical(&vec![1.0; n])
    }
    pub fn canonical_anti_euclidean(n: usize) -> Result<Space> {
        Self::canonical(&vec![-1.0; n])
    }
    pub fn canonical_semi_euclidean(p: usize, q: usize) -> Result<Space> {
        if p < 1 || q < 1 {
            return value_err("p and q must be at least 1.");
        }
        let mut e = vec![1.0; p];
        e.extend(vec![-1.0; q]);
        Self::canonical(&e)
    }
    pub fn canonical_minkowski(n: usize) -> Result<Space> {
        Self::canonical(&(0..n).map(|i| if i + 1 < n { 1.0 } else { -1.0 }).collect::<Vec<_>>())
    }
    pub fn canonical_lorentzian(n: usize) -> Result<Space> {
        Self::canonical(&(0..n).map(|i| if i == 0 { 1.0 } else { -1.0 }).collect::<Vec<_>>())
    }
    pub fn canonical_galilean(n: usize) -> Result<Space> {
        Self::canonical(&(0..n).map(|i| if i + 1 < n { 1.0 } else { 0.0 }).collect::<Vec<_>>())
    }
    pub fn canonical_from_signature(p: usize, q: usize, r: usize, tol: Option<Tolerances>) -> Result<Space> {
        let mut e = vec![1.0; p];
        e.extend(vec![-1.0; q]);
        e.extend(vec![0.0; r]);
        Self::canonical_with(&e, tol)
    }
    pub fn canonical_witt(p: usize, q: usize, r: usize) -> Result<Space> {
        let m = p.min(q);
        let mut e = Vec::new();
        for _ in 0..m {
            e.push(1.0);
            e.push(-1.0);
        }
        e.extend(vec![1.0; p - m]);
        e.extend(vec![-1.0; q - m]);
        e.extend(vec![0.0; r]);
        Self::canonical(&e)
    }

    /// `SylvesterQuadraticSpace(base, s, Q)`.
    pub fn sylvester_from_parts(base: &Space, s: &[f64], q: &Mat, tol: Option<Tolerances>) -> Result<Space> {
        let n = base.dimensions();
        let tol = match tol {
            None => base.tolerances(),
            Some(t) => t.set_dimensions(n),
        };
        let eta = match &base.0.kind {
            Kind::Canonical(c) => c.eta.clone(),
            _ => return value_err("base must be a canonical space"),
        };
        if q.shape() != (n, n) {
            return value_err("orthogonalFrame must be the same dimension as base metric space");
        }
        if !is_square_orthogonal(q, tol.zero) {
            return value_err("orthogonalFrame must be an orthogonal matrix");
        }
        if s.len() != n {
            return value_err("squaredScalingVector must be the same dimension as base metric space");
        }
        if s.iter().any(|&x| !(x > 0.0) || !x.is_finite()) {
            return value_err("elements of squaredScalingVector must be finite and strictly positive");
        }
        let sv = Vector::from_iterator(n, s.iter().map(|x| x.sqrt()));
        let to_base = mat::scale_rows(&q.transpose(), &sv);
        let inv_sv = sv.map(|x| 1.0 / x);
        let from_base = mat::scale_cols(q, &inv_sv);
        let s_v = Vector::from_column_slice(s);
        let metric_diag = s_v.component_mul(&eta);
        let inverse_diag = Vector::from_iterator(n, (0..n).map(|i| if eta[i] == 0.0 { 0.0 } else { eta[i] / s[i] }));
        let metric = U::symmetric_congruence_lane(q, &metric_diag);
        let inverse = U::symmetric_congruence_lane(q, &inverse_diag);
        let is_unit_scaling = s.iter().all(|x| (x - 1.0).abs() <= tol.zero);
        let is_diagonal = {
            if mat::max_abs(&(q - mat::eye(n))) <= tol.zero {
                true
            } else {
                let t = tol.zero * mat::max_abs(&metric);
                let mut ok = true;
                for i in 0..n {
                    for j in 0..n {
                        if i != j && !(metric[(i, j)].abs() <= t) {
                            ok = false;
                        }
                    }
                }
                ok
            }
        };
        let pattern = if is_diagonal {
            let t = tol.zero * (n as f64).max(1.0);
            let mut p = Vec::with_capacity(n);
            let mut ok = true;
            for i in 0..n {
                let d = metric[(i, i)];
                if (d - 1.0).abs() <= t {
                    p.push(1);
                } else if (d + 1.0).abs() <= t {
                    p.push(-1);
                } else if d.abs() <= t {
                    p.push(0);
                } else {
                    ok = false;
                    break;
                }
            }
            if ok {
                Some(p)
            } else {
                None
            }
        } else {
            None
        };
        let mct = base.get_metric_coordinate_transform().map(|d| d * &to_base);
        let data = SylvesterData {
            base: base.clone(),
            q: q.clone(),
            s: s_v,
            to_base_t: to_base.transpose(),
            from_base_t: from_base.transpose(),
            to_base,
            from_base,
            is_diagonal,
            is_unit_scaling,
            pattern,
            mct,
        };
        Space::build(n, tol, Kind::Sylvester(Box::new(data)), metric, inverse)
    }

    fn sylvester_wrap(base: Space, tol: Option<Tolerances>) -> Result<Space> {
        let n = base.dimensions();
        Self::sylvester_from_parts(&base, &vec![1.0; n], &mat::eye(n), tol)
    }
    pub fn sylvester_euclidean(n: usize) -> Result<Space> {
        Self::sylvester_wrap(Self::canonical_euclidean(n)?, None)
    }
    pub fn sylvester_anti_euclidean(n: usize) -> Result<Space> {
        Self::sylvester_wrap(Self::canonical_anti_euclidean(n)?, None)
    }
    pub fn sylvester_semi_euclidean(p: usize, q: usize) -> Result<Space> {
        if p < 1 || q < 1 {
            return value_err("p and q must be at least 1 (use euclidean/anti_euclidean for a definite metric).");
        }
        Self::sylvester_wrap(Self::canonical_semi_euclidean(p, q)?, None)
    }
    pub fn sylvester_minkowski(n: usize) -> Result<Space> {
        Self::sylvester_wrap(Self::canonical_minkowski(n)?, None)
    }
    pub fn sylvester_lorentzian(n: usize) -> Result<Space> {
        Self::sylvester_wrap(Self::canonical_lorentzian(n)?, None)
    }
    pub fn sylvester_galilean(n: usize) -> Result<Space> {
        Self::sylvester_wrap(Self::canonical_galilean(n)?, None)
    }
    pub fn sylvester_from_signature(p: usize, q: usize, r: usize) -> Result<Space> {
        Self::sylvester_wrap(Self::canonical_from_signature(p, q, r, None)?, None)
    }
    /// `SylvesterQuadraticSpace.sylvester(base, Q)`.
    pub fn sylvester_from_frame(base: &Space, q: &Mat) -> Result<Space> {
        let n = base.dimensions();
        Self::sylvester_from_parts(base, &vec![1.0; n], q, None)
    }
    /// `SylvesterQuadraticSpace.diagonal(d)`.
    pub fn sylvester_diagonal(d: &[f64]) -> Result<Space> {
        if d.iter().any(|x| !x.is_finite()) {
            return value_err("Metric diagonal entries must be finite.");
        }
        let n = d.len();
        let eta: Vec<f64> = d.iter().map(|&x| mat::sign(x)).collect();
        let scaling: Vec<f64> = d.iter().map(|&x| if x == 0.0 { 1.0 } else { x.abs() }).collect();
        let base = Self::canonical(&eta)?;
        if scaling.iter().all(|&x| x == 1.0) {
            return Self::sylvester_wrap(base, None);
        }
        Self::sylvester_from_parts(&base, &scaling, &mat::eye(n), None)
    }
    /// `SylvesterQuadraticSpace.sylvester(M)`: spectral decomposition of a symmetric metric.
    pub fn sylvester_from_metric(m: &Mat) -> Result<Space> {
        Self::sylvester_from_metric_with(m, None)
    }
    pub fn sylvester_from_metric_with(m: &Mat, tol: Option<Tolerances>) -> Result<Space> {
        let n = m.nrows();
        if m.shape() != (n, n) || !mat::all_finite(m) {
            return value_err("Metric matrix must be a finite square matrix.");
        }
        let tol = resolve_tolerances(n, tol);
        let sym = U::symmetrize(m);
        let (mut evals, mut frame) = mat::eigh(&sym);
        let max_abs = evals.iter().fold(0.0f64, |a, x| a.max(x.abs()));
        if !max_abs.is_finite() {
            return crate::error::runtime_err("Spectral decomposition produced non-finite eigenvalues.");
        }
        let threshold = tol.zero * max_abs;
        for e in evals.iter_mut() {
            if e.abs() <= threshold {
                *e = 0.0;
            }
        }
        if !is_square_orthogonal(&frame, tol.zero) {
            let mut new_q = Mat::zeros(n, n);
            let mut i = 0;
            while i < n {
                let mut j = i + 1;
                while j < n && (evals[j] - evals[i]).abs() <= threshold {
                    j += 1;
                }
                if j - i == 1 {
                    let c = frame.column(i).into_owned();
                    let nn = c.norm();
                    new_q.set_column(i, &(c / nn));
                } else {
                    let (qq, _) = mat::qr(&mat::col_range(&frame, i, j));
                    for c in 0..(j - i) {
                        new_q.set_column(i + c, &qq.column(c));
                    }
                }
                i = j;
            }
            frame = new_q;
        }
        // normalise column signs: largest |entry| positive
        for c in 0..n {
            let mut r = 0;
            let mut best = -1.0;
            for i in 0..n {
                if frame[(i, c)].abs() > best {
                    best = frame[(i, c)].abs();
                    r = i;
                }
            }
            if frame[(r, c)] < 0.0 {
                let col = -frame.column(c);
                frame.set_column(c, &col);
            }
        }
        let signature: Vec<f64> = evals.iter().map(|&e| if e == 0.0 { 0.0 } else { mat::sign(e) }).collect();
        let scaling: Vec<f64> = evals.iter().map(|&e| if e == 0.0 { 1.0 } else { e.abs() }).collect();
        let base = Self::canonical_with(&signature, Some(tol))?;
        Self::sylvester_from_parts(&base, &scaling, &frame, Some(tol))
    }

    /// `WittQuadraticSpace(p, q)`.
    pub fn witt(p: usize, q: usize) -> Result<Space> {
        Self::witt_with(p, q, None)
    }
    pub fn witt_with(p: usize, q: usize, tol: Option<Tolerances>) -> Result<Space> {
        if p == 0 && q == 0 {
            return value_err("At least one dimension must be positive.");
        }
        let n = p + q;
        let tol = resolve_tolerances(n, tol);
        let r = p.min(q);
        let t = p.abs_diff(q);
        let tail_sign = if p >= q { 1.0 } else { -1.0 };
        let mut m = Mat::zeros(n, n);
        for i in 0..r {
            m[(2 * i, 2 * i + 1)] = 1.0;
            m[(2 * i + 1, 2 * i)] = 1.0;
        }
        for i in 0..t {
            m[(2 * r + i, 2 * r + i)] = tail_sign;
        }
        let canonical = Self::canonical_from_signature(p, q, 0, Some(tol))?;
        let data = WittData { p, q, r, t, tail_sign, canonical };
        Space::build(n, tol, Kind::Witt(Box::new(data)), m.clone(), m)
    }
    pub fn witt_euclidean(n: usize) -> Result<Space> {
        Self::witt(n, 0)
    }
    pub fn witt_minkowski(n: usize) -> Result<Space> {
        Self::witt(n - 1, 1)
    }
    pub fn witt_anti_euclidean(n: usize) -> Result<Space> {
        Self::witt(0, n)
    }
    pub fn witt_lorentzian(n: usize) -> Result<Space> {
        Self::witt(1, n - 1)
    }
    pub fn witt_semi_euclidean(p: usize, q: usize) -> Result<Space> {
        if p < 1 || q < 1 {
            return value_err("p and q must be at least 1 (use euclidean/anti_euclidean for a definite metric).");
        }
        Self::witt(p, q)
    }
    pub fn witt_from_signature(p: usize, q: usize, r: usize) -> Result<Space> {
        if r != 0 {
            return value_err("A Witt space is non-degenerate (r must be 0); use the canonical or Sylvester family for a degenerate metric.");
        }
        Self::witt(p, q)
    }

    // ------------------------------------------------------------ accessors
    pub fn dimensions(&self) -> usize {
        self.0.n
    }
    pub fn tolerances(&self) -> Tolerances {
        self.0.tol
    }
    pub fn metric_check_tolerance(&self) -> f64 {
        self.0.metric_check_tol
    }
    pub fn family(&self) -> Family {
        match &self.0.kind {
            Kind::Grassmann => Family::Grassmann,
            Kind::Euclidean => Family::Euclidean,
            Kind::Canonical(_) => Family::Canonical,
            Kind::Sylvester(_) => Family::Sylvester,
            Kind::Witt(_) => Family::Witt,
        }
    }
    pub fn kind(&self) -> &Kind {
        &self.0.kind
    }
    pub fn is_grassmann(&self) -> bool {
        matches!(self.0.kind, Kind::Grassmann)
    }
    /// The Grassmann engine (`base_grassmann_space`); a Grassmann space returns itself.
    pub fn base_grassmann_space(&self) -> Space {
        match &self.0.grassmann {
            Some(g) => g.clone(),
            None => self.clone(),
        }
    }
    pub fn canonical_data(&self) -> Option<&CanonicalData> {
        match &self.0.kind {
            Kind::Canonical(c) => Some(c),
            _ => None,
        }
    }
    pub fn sylvester_data(&self) -> Option<&SylvesterData> {
        match &self.0.kind {
            Kind::Sylvester(s) => Some(s),
            _ => None,
        }
    }
    pub fn witt_data(&self) -> Option<&WittData> {
        match &self.0.kind {
            Kind::Witt(w) => Some(w),
            _ => None,
        }
    }
    pub fn eta(&self) -> Option<&Vector> {
        self.canonical_data().map(|c| &c.eta)
    }
    pub fn ptr_eq(&self, other: &Space) -> bool {
        Arc::ptr_eq(&self.0, &other.0)
    }

    pub fn metric_matrix_kind(&self) -> MetricMatrixKind {
        match &self.0.kind {
            Kind::Grassmann | Kind::Euclidean => MetricMatrixKind::Euclidean,
            Kind::Canonical(_) => MetricMatrixKind::Diagonal,
            Kind::Sylvester(_) => MetricMatrixKind::Symmetric,
            Kind::Witt(_) => MetricMatrixKind::Witt,
        }
    }
    pub fn metric_matrix(&self) -> &Mat {
        &self.0.metric
    }
    pub fn metric_matrix_inverse(&self) -> &Mat {
        &self.0.metric_inv
    }
    pub fn get_metric_matrix(&self) -> Mat {
        self.0.metric.clone()
    }
    pub fn get_metric_matrix_inverse(&self) -> Mat {
        self.0.metric_inv.clone()
    }
    /// (sign, log|det|, value) of the metric matrix.
    pub fn metric_matrix_determinant(&self) -> (i32, f64, f64) {
        match &self.0.kind {
            Kind::Grassmann | Kind::Euclidean => (1, 0.0, 1.0),
            Kind::Canonical(c) => {
                let z = self.0.tol.zero;
                let mut sign = 1;
                let mut log_abs = 0.0;
                for &d in c.eta.iter() {
                    if d.abs() <= z {
                        return (0, f64::NEG_INFINITY, 0.0);
                    }
                    if d < 0.0 {
                        sign = -sign;
                    }
                    log_abs += d.abs().ln();
                }
                (sign, log_abs, sign as f64 * log_abs.exp())
            }
            Kind::Sylvester(s) => {
                let (sign, log_abs, _) = s.base.metric_matrix_determinant();
                if sign == 0 {
                    return (0, f64::NEG_INFINITY, 0.0);
                }
                let la = log_abs + s.s.iter().map(|x| x.ln()).sum::<f64>();
                (sign, la, sign as f64 * la.exp())
            }
            Kind::Witt(w) => {
                if w.q % 2 == 0 {
                    (1, 0.0, 1.0)
                } else {
                    (-1, 0.0, -1.0)
                }
            }
        }
    }
    pub fn metric_entry_scale(&self) -> f64 {
        self.0.metric_entry_scale
    }
    pub fn metric_rank(&self) -> usize {
        self.0.metric_rank
    }
    pub fn is_degenerate(&self) -> bool {
        match &self.0.kind {
            Kind::Grassmann | Kind::Euclidean => false,
            _ => self.0.is_degenerate,
        }
    }
    pub fn is_positive_definite(&self) -> bool {
        match &self.0.kind {
            Kind::Grassmann | Kind::Euclidean => true,
            Kind::Canonical(c) => c.is_positive_definite,
            Kind::Sylvester(s) => s.base.is_positive_definite(),
            Kind::Witt(w) => w.q == 0,
        }
    }
    pub fn is_negative_definite(&self) -> bool {
        match &self.0.kind {
            Kind::Grassmann | Kind::Euclidean => false,
            Kind::Canonical(c) => c.is_negative_definite,
            Kind::Sylvester(s) => s.base.is_negative_definite(),
            Kind::Witt(w) => w.p == 0,
        }
    }
    pub fn is_definite(&self) -> bool {
        match &self.0.kind {
            Kind::Grassmann | Kind::Euclidean => true,
            Kind::Canonical(c) => c.is_definite,
            Kind::Sylvester(s) => s.base.is_definite(),
            Kind::Witt(w) => w.q == 0 || w.p == 0,
        }
    }
    pub fn is_euclidean(&self) -> bool {
        match &self.0.kind {
            Kind::Grassmann | Kind::Euclidean => true,
            Kind::Canonical(c) => c.is_euclidean,
            Kind::Sylvester(s) => s.base.is_euclidean() && s.is_unit_scaling,
            Kind::Witt(w) => w.q == 0,
        }
    }
    pub fn is_non_euclidean(&self) -> bool {
        !self.is_euclidean()
    }
    pub fn is_galilean(&self) -> bool {
        match &self.0.kind {
            Kind::Grassmann | Kind::Euclidean | Kind::Witt(_) => false,
            Kind::Canonical(c) => c.is_galilean,
            Kind::Sylvester(s) => match &s.pattern {
                Some(p) if !p.is_empty() => p[p.len() - 1] == 0 && p[..p.len() - 1].iter().all(|&x| x == 1),
                _ => false,
            },
        }
    }
    pub fn is_minkowski(&self) -> bool {
        match &self.0.kind {
            Kind::Grassmann | Kind::Euclidean => false,
            Kind::Canonical(c) => c.is_minkowski,
            Kind::Sylvester(s) => match &s.pattern {
                Some(p) if !p.is_empty() => p[p.len() - 1] == -1 && p[..p.len() - 1].iter().all(|&x| x == 1),
                _ => false,
            },
            Kind::Witt(w) => w.r == 0 && w.p == 0 && self.0.n == 1,
        }
    }
    pub fn is_pseudo_euclidean(&self) -> bool {
        match &self.0.kind {
            Kind::Grassmann | Kind::Euclidean | Kind::Witt(_) => true,
            Kind::Canonical(c) => c.is_pseudo_euclidean,
            Kind::Sylvester(s) => s.base.is_pseudo_euclidean(),
        }
    }
    pub fn is_canonical(&self) -> bool {
        match &self.0.kind {
            Kind::Grassmann | Kind::Euclidean | Kind::Canonical(_) => true,
            Kind::Sylvester(s) => s.pattern.is_some(),
            Kind::Witt(w) => w.r == 0,
        }
    }
    pub fn is_diagonal(&self) -> bool {
        match &self.0.kind {
            Kind::Grassmann | Kind::Euclidean | Kind::Canonical(_) => true,
            Kind::Sylvester(s) => s.is_diagonal,
            Kind::Witt(w) => w.r == 0,
        }
    }
    pub fn is_non_euclidean_diagonal(&self) -> bool {
        self.is_diagonal() && !self.is_euclidean()
    }
    pub fn is_non_diagonal(&self) -> bool {
        !self.is_diagonal()
    }
    /// (p, q, r).
    pub fn signature(&self) -> (usize, usize, usize) {
        let n = self.0.n;
        match &self.0.kind {
            Kind::Grassmann | Kind::Euclidean => (n, 0, 0),
            Kind::Canonical(c) => {
                let p = c.eta.iter().filter(|&&x| x > 0.0).count();
                let q = c.eta.iter().filter(|&&x| x < 0.0).count();
                (p, q, n - p - q)
            }
            Kind::Sylvester(s) => s.base.signature(),
            Kind::Witt(w) => (w.p, w.q, 0),
        }
    }
    pub fn has_minkowski_signature(&self) -> bool {
        let (p, q, r) = self.signature();
        q == 1 && r == 0 && p >= 1
    }
    pub fn has_galilean_signature(&self) -> bool {
        let (p, q, r) = self.signature();
        q == 0 && r == 1 && p >= 1
    }
    pub fn is_valid(&self) -> bool {
        match &self.0.kind {
            Kind::Grassmann | Kind::Euclidean | Kind::Witt(_) => true,
            Kind::Canonical(c) => c.eta.iter().all(|&x| x == 0.0 || x == 1.0 || x == -1.0),
            Kind::Sylvester(s) => {
                let m = &self.0.metric;
                s.base.is_valid() && mat::all_finite(m) && mat::max_abs(&(m - m.transpose())) <= self.0.tol.zero * 1.0f64.max(mat::max_abs(m))
            }
        }
    }

    /// `is_same_metric`.
    pub fn is_same_metric(&self, other: &Space) -> bool {
        if self.ptr_eq(other) {
            return true;
        }
        let n = self.0.n;
        match &self.0.kind {
            Kind::Grassmann => other.is_grassmann() && other.dimensions() == n,
            Kind::Euclidean => matches!(other.0.kind, Kind::Euclidean) && other.dimensions() == n,
            Kind::Canonical(c) => {
                if other.is_grassmann() || other.dimensions() != n {
                    return false;
                }
                if let Kind::Canonical(o) = &other.0.kind {
                    return c.eta == o.eta;
                }
                let a = &self.0.metric;
                let b = &other.0.metric;
                let max_diff = mat::max_abs(&(a - b));
                let max_abs = mat::max_abs(a).max(mat::max_abs(b));
                max_diff <= self.0.tol.equivalence * 1.0f64.max(max_abs)
            }
            Kind::Sylvester(_) => {
                if other.is_grassmann() || other.dimensions() != n {
                    return false;
                }
                let a = &self.0.metric;
                let b = &other.0.metric;
                let max_diff = mat::max_abs(&(a - b));
                let max_abs = mat::max_abs(a).max(mat::max_abs(b));
                max_diff <= self.0.tol.equivalence * 1.0f64.max(max_abs)
            }
            Kind::Witt(w) => match &other.0.kind {
                Kind::Witt(o) => o.p == w.p && o.q == w.q,
                _ => false,
            },
        }
    }

    pub fn metric_matrix_item(&self, i: usize, j: usize) -> f64 {
        self.0.metric[(i, j)]
    }
    pub fn metric_matrix_diagonal_item(&self, i: usize) -> f64 {
        self.0.metric[(i, i)]
    }
    pub fn get_metric_matrix_diagonal(&self) -> Vector {
        self.0.metric.diagonal()
    }

    // ------------------------------------------------------------ metric application
    pub fn get_metric_weighted_vector(&self, v: &Vector) -> Vector {
        match &self.0.kind {
            Kind::Grassmann | Kind::Euclidean => v.clone(),
            Kind::Canonical(c) => {
                if c.is_euclidean {
                    v.clone()
                } else {
                    v.component_mul(&c.eta)
                }
            }
            Kind::Sylvester(_) => U::symmetric_multiply_vec(&self.0.metric, v),
            Kind::Witt(w) => witt_apply_metric_rows_vec(v, w.r, w.tail_sign),
        }
    }
    pub fn get_metric_weighted_column_vectors(&self, m: &Mat) -> Mat {
        let n = self.0.n;
        match &self.0.kind {
            Kind::Grassmann | Kind::Euclidean => m.clone(),
            Kind::Canonical(c) => {
                if c.is_euclidean {
                    return m.clone();
                }
                let mut out = m.clone();
                for i in 0..n {
                    let e = c.eta[i];
                    for j in 0..m.ncols() {
                        out[(i, j)] = if e == 0.0 {
                            0.0
                        } else if e > 0.0 {
                            m[(i, j)]
                        } else {
                            -m[(i, j)]
                        };
                    }
                }
                out
            }
            Kind::Sylvester(_) => {
                if m.ncols() == 0 {
                    return Mat::zeros(n, 0);
                }
                U::symmetric_multiply(&self.0.metric, m)
            }
            Kind::Witt(w) => witt_apply_metric_rows(m, w.r, w.tail_sign),
        }
    }

    pub fn inner_product(&self, u: &Vector, v: &Vector) -> Result<f64> {
        let n = self.0.n;
        if u.len() != n || v.len() != n {
            return value_err("Vector dimension mismatch.");
        }
        Ok(match &self.0.kind {
            Kind::Grassmann | Kind::Euclidean => U::dot(u, v),
            Kind::Canonical(c) => {
                if c.is_euclidean {
                    U::dot(u, v)
                } else if c.is_definite {
                    U::diagonal_dot(u, v, &c.eta)
                } else {
                    U::diagonal_dot2(u, v, &c.eta)
                }
            }
            Kind::Sylvester(_) => U::dot(u, &U::symmetric_multiply_vec(&self.0.metric, v)),
            Kind::Witt(w) => U::dot(u, &U::apply_witt_metric(v, w.r, w.tail_sign)),
        })
    }
    pub fn norm_squared(&self, v: &Vector) -> Result<f64> {
        self.inner_product(v, v)
    }
    pub fn distance_squared(&self, u: &Vector, v: &Vector) -> Result<f64> {
        let n = self.0.n;
        if u.len() != n || v.len() != n {
            return value_err("Vector dimension mismatch.");
        }
        Ok(match &self.0.kind {
            Kind::Grassmann | Kind::Euclidean => {
                let w = u - v;
                U::dot(&w, &w)
            }
            Kind::Canonical(c) => {
                if !c.is_definite {
                    U::diagonal_distance_squared2(u, v, &c.eta)
                } else {
                    let w = u - v;
                    if c.is_euclidean {
                        U::dot(&w, &w)
                    } else {
                        U::diagonal_dot(&w, &w, &c.eta)
                    }
                }
            }
            Kind::Sylvester(_) => {
                let w = u - v;
                U::dot(&w, &U::symmetric_multiply_vec(&self.0.metric, &w))
            }
            Kind::Witt(wd) => {
                let w = u - v;
                U::dot(&w, &U::apply_witt_metric(&w, wd.r, wd.tail_sign))
            }
        })
    }
    pub fn distance(&self, u: &Vector, v: &Vector) -> Result<f64> {
        Ok(self.distance_squared(u, v)?.abs().sqrt())
    }
    pub fn norm(&self, v: &Vector) -> Result<f64> {
        Ok(self.norm_squared(v)?.abs().sqrt())
    }
    pub fn inverse_pseudoscalar_weight(&self) -> f64 {
        let n = self.0.n;
        match &self.0.kind {
            Kind::Grassmann | Kind::Euclidean => {
                if U::reverse_is_negative_of_grade(n) {
                    -1.0
                } else {
                    1.0
                }
            }
            Kind::Witt(w) => {
                let det_inverse = if w.q & 1 == 0 { 1.0 } else { -1.0 };
                if U::reverse_is_negative_of_grade(n) {
                    -det_inverse
                } else {
                    det_inverse
                }
            }
            _ => {
                let (_, _, value) = self.metric_matrix_determinant();
                let det_inverse = if value != 0.0 { 1.0 / value } else { f64::INFINITY };
                if U::reverse_is_negative_of_grade(n) {
                    -det_inverse
                } else {
                    det_inverse
                }
            }
        }
    }
    pub fn is_null_vector(&self, v: &Vector) -> Result<bool> {
        if v.len() != self.0.n {
            return value_err("Vector dimension mismatch.");
        }
        if self.is_grassmann() {
            return Ok(U::safe_norm(v) <= self.0.tol.zero);
        }
        let e2 = U::dot(v, v);
        let zero = self.0.tol.zero;
        if self.is_euclidean() {
            return Ok(e2 <= zero * zero);
        }
        if e2 <= zero * zero {
            return Ok(true);
        }
        Ok(self.inner_product(v, v)?.abs() <= self.0.tol.equivalence * self.metric_entry_scale() * e2)
    }
    pub fn basis_vector(&self, i: usize) -> Result<Vector> {
        if i >= self.0.n {
            return Err(crate::NugaError::Index(format!("{i}")));
        }
        let mut e = Vector::zeros(self.0.n);
        e[i] = 1.0;
        Ok(e)
    }
    pub fn basis_column_vectors(&self, indices: &[usize]) -> Result<Mat> {
        let n = self.0.n;
        if indices.iter().any(|&i| i >= n) {
            return Err(crate::NugaError::Index(format!("{indices:?}")));
        }
        let mut m = Mat::zeros(n, indices.len());
        for (c, &r) in indices.iter().enumerate() {
            m[(r, c)] = 1.0;
        }
        Ok(m)
    }

    /// `get_metric_coordinate_transform`: L with M = L^T L for positive definite metrics.
    pub fn get_metric_coordinate_transform(&self) -> Option<Mat> {
        let n = self.0.n;
        match &self.0.kind {
            Kind::Grassmann | Kind::Euclidean => Some(mat::eye(n)),
            Kind::Canonical(c) => {
                if c.is_positive_definite {
                    Some(mat::eye(n))
                } else {
                    None
                }
            }
            Kind::Sylvester(s) => s.mct.clone(),
            Kind::Witt(_) => {
                if self.is_positive_definite() {
                    Some(mat::eye(n))
                } else {
                    None
                }
            }
        }
    }

    // ------------------------------------------------------------ Sylvester / Witt coordinate maps
    pub fn map_vector_to_base_space(&self, v: &Vector) -> Vector {
        match &self.0.kind {
            Kind::Sylvester(s) => &s.to_base * v,
            Kind::Witt(w) => witt_to_canonical_vec(v, w.r, w.t),
            _ => v.clone(),
        }
    }
    pub fn map_vector_from_base_space(&self, v: &Vector) -> Vector {
        match &self.0.kind {
            Kind::Sylvester(s) => &s.from_base * v,
            Kind::Witt(w) => canonical_to_witt_vec(v, w.r, w.t),
            _ => v.clone(),
        }
    }
    pub fn map_column_vectors_to_base_space(&self, m: &Mat) -> Mat {
        match &self.0.kind {
            Kind::Sylvester(s) => &s.to_base * m,
            Kind::Witt(w) => witt_to_canonical(m, w.r, w.t),
            _ => m.clone(),
        }
    }
    pub fn map_column_vectors_from_base_space(&self, m: &Mat) -> Mat {
        match &self.0.kind {
            Kind::Sylvester(s) => &s.from_base * m,
            Kind::Witt(w) => canonical_to_witt(m, w.r, w.t),
            _ => m.clone(),
        }
    }
    /// Operator `A` in this space -> `T A T^-1` in the base (canonical) space.
    pub fn map_operator_to_base_space(&self, m: &Mat) -> Mat {
        match &self.0.kind {
            Kind::Sylvester(s) => &s.to_base * m * &s.from_base,
            Kind::Witt(w) => {
                let rows = witt_to_canonical(m, w.r, w.t);
                witt_to_canonical(&rows.transpose(), w.r, w.t).transpose()
            }
            _ => m.clone(),
        }
    }
    pub fn map_operator_from_base_space(&self, m: &Mat) -> Mat {
        match &self.0.kind {
            Kind::Sylvester(s) => &s.from_base * m * &s.to_base,
            Kind::Witt(w) => {
                let rows = canonical_to_witt(m, w.r, w.t);
                canonical_to_witt(&rows.transpose(), w.r, w.t).transpose()
            }
            _ => m.clone(),
        }
    }
    pub fn map_bilinear_form_to_base_space(&self, m: &Mat) -> Mat {
        match &self.0.kind {
            Kind::Sylvester(s) => &s.from_base_t * m * &s.from_base,
            _ => self.map_operator_to_base_space(m),
        }
    }
    pub fn map_bilinear_form_from_base_space(&self, m: &Mat) -> Mat {
        match &self.0.kind {
            Kind::Sylvester(s) => &s.to_base_t * m * &s.to_base,
            _ => self.map_operator_from_base_space(m),
        }
    }
    pub fn map_bivector_to_base_space(&self, b: &Mat) -> Mat {
        match &self.0.kind {
            Kind::Sylvester(s) => &s.to_base * b * &s.to_base_t,
            _ => self.map_operator_to_base_space(b),
        }
    }
    pub fn map_bivector_from_base_space(&self, b: &Mat) -> Mat {
        match &self.0.kind {
            Kind::Sylvester(s) => &s.from_base * b * &s.from_base_t,
            _ => self.map_operator_from_base_space(b),
        }
    }
    /// Base canonical space of a Sylvester or Witt space (`base_metric_space` / `canonical_space`).
    pub fn base_metric_space(&self) -> Option<Space> {
        match &self.0.kind {
            Kind::Sylvester(s) => Some(s.base.clone()),
            Kind::Witt(w) => Some(w.canonical.clone()),
            _ => None,
        }
    }
    /// Witt: M·X applied to the rows.
    pub fn right_multiply_by_metric(&self, m: &Mat) -> Mat {
        match &self.0.kind {
            Kind::Witt(w) => witt_apply_metric_rows(&m.transpose(), w.r, w.tail_sign).transpose(),
            _ => m * &self.0.metric,
        }
    }
    pub fn enforce_witt_metric_skew_symmetry(&self, generator: &Mat) -> Mat {
        let k = self.right_multiply_by_metric(generator);
        let k = (&k - k.transpose()) * 0.5;
        self.right_multiply_by_metric(&k)
    }
    pub fn get_hadamard_matrix(&self) -> Option<Mat> {
        let w = self.witt_data()?;
        let n = self.0.n;
        let (r, t) = (w.r, w.t);
        let mut h = Mat::zeros(n, n);
        for c in 0..r {
            h[(2 * c, c)] = INV_SQRT2;
            h[(2 * c + 1, c)] = INV_SQRT2;
        }
        for c in 0..t {
            h[(2 * r + c, r + c)] = 1.0;
        }
        for c in 0..r {
            h[(2 * c, r + t + c)] = INV_SQRT2;
            h[(2 * c + 1, r + t + c)] = -INV_SQRT2;
        }
        Some(h)
    }

    // ------------------------------------------------------------ conversions
    pub fn to_euclidean_space(&self) -> Result<Space> {
        if !self.is_euclidean() {
            return crate::error::runtime_err("The metric is not Euclidean.");
        }
        Space::euclidean_with(self.0.n, Some(self.0.tol))
    }
    pub fn to_canonical_space(&self) -> Result<Space> {
        match &self.0.kind {
            Kind::Grassmann | Kind::Euclidean => Space::canonical_euclidean(self.0.n),
            Kind::Canonical(_) => Ok(self.clone()),
            Kind::Sylvester(s) => Ok(s.base.clone()),
            Kind::Witt(w) => Ok(w.canonical.clone()),
        }
    }
    pub fn to_sylvester_space(&self, orthogonal_matrix: Option<&Mat>) -> Result<Space> {
        let n = self.0.n;
        match &self.0.kind {
            Kind::Grassmann | Kind::Euclidean | Kind::Canonical(_) => {
                let base = self.to_canonical_space()?;
                let q = orthogonal_matrix.cloned().unwrap_or_else(|| mat::eye(n));
                Space::sylvester_from_frame(&base, &q)
            }
            Kind::Sylvester(s) => match orthogonal_matrix {
                None => Ok(self.clone()),
                Some(u) => Space::sylvester_from_parts(&s.base, s.s.as_slice(), &(u * &s.q), Some(self.0.tol)),
            },
            Kind::Witt(w) => {
                let base = w.canonical.clone();
                match orthogonal_matrix {
                    None => Space::sylvester_from_frame(&base, &self.get_hadamard_matrix().unwrap()),
                    Some(u) => {
                        if u.shape() != (n, n) {
                            return value_err("Orthogonal matrix must match the space dimensions.");
                        }
                        let (r, t) = (w.r, w.t);
                        let mut q = Mat::zeros(n, n);
                        for c in 0..r {
                            let a = u.column(2 * c);
                            let b = u.column(2 * c + 1);
                            q.set_column(c, &((a + b) * INV_SQRT2));
                            q.set_column(r + t + c, &((a - b) * INV_SQRT2));
                        }
                        for c in 0..t {
                            q.set_column(r + c, &u.column(2 * r + c));
                        }
                        Space::sylvester_from_frame(&base, &q)
                    }
                }
            }
        }
    }
}

impl PartialEq for Space {
    fn eq(&self, other: &Self) -> bool {
        self.is_same_metric(other)
    }
}

pub fn is_square_orthogonal(q: &Mat, tol: f64) -> bool {
    let n = q.nrows();
    if q.shape() != (n, n) || !mat::all_finite(q) {
        return false;
    }
    mat::max_abs(&(q.transpose() * q - mat::eye(n))) <= tol
}

// ---------------------------------------------------------------- Witt helpers

pub fn witt_to_canonical(x: &Mat, r: usize, t: usize) -> Mat {
    let mut y = x.clone();
    for c in 0..x.ncols() {
        for i in 0..r {
            let a = x[(2 * i, c)];
            let b = x[(2 * i + 1, c)];
            y[(i, c)] = (a + b) * INV_SQRT2;
            y[(r + t + i, c)] = (a - b) * INV_SQRT2;
        }
        for i in 0..t {
            y[(r + i, c)] = x[(2 * r + i, c)];
        }
    }
    y
}
pub fn canonical_to_witt(x: &Mat, r: usize, t: usize) -> Mat {
    let mut y = x.clone();
    for c in 0..x.ncols() {
        for i in 0..r {
            let a = x[(i, c)];
            let b = x[(r + t + i, c)];
            y[(2 * i, c)] = (a + b) * INV_SQRT2;
            y[(2 * i + 1, c)] = (a - b) * INV_SQRT2;
        }
        for i in 0..t {
            y[(2 * r + i, c)] = x[(r + i, c)];
        }
    }
    y
}
pub fn witt_to_canonical_vec(v: &Vector, r: usize, t: usize) -> Vector {
    let m = Mat::from_column_slice(v.len(), 1, v.as_slice());
    witt_to_canonical(&m, r, t).column(0).into_owned()
}
pub fn canonical_to_witt_vec(v: &Vector, r: usize, t: usize) -> Vector {
    let m = Mat::from_column_slice(v.len(), 1, v.as_slice());
    canonical_to_witt(&m, r, t).column(0).into_owned()
}
pub fn witt_apply_metric_rows(x: &Mat, r: usize, tail_sign: f64) -> Mat {
    let mut y = x.clone();
    for c in 0..x.ncols() {
        for i in 0..r {
            y[(2 * i, c)] = x[(2 * i + 1, c)];
            y[(2 * i + 1, c)] = x[(2 * i, c)];
        }
        if tail_sign < 0.0 {
            for i in (2 * r)..x.nrows() {
                y[(i, c)] = -x[(i, c)];
            }
        }
    }
    y
}
pub fn witt_apply_metric_rows_vec(v: &Vector, r: usize, tail_sign: f64) -> Vector {
    let m = Mat::from_column_slice(v.len(), 1, v.as_slice());
    witt_apply_metric_rows(&m, r, tail_sign).column(0).into_owned()
}
