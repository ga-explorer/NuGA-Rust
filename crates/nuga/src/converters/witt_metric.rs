//! Exact coordinate converter between the Witt, canonical (metric) and Sylvester
//! representations of one non-degenerate quadratic space of signature (p, q)
//! (port of `converters/witt_metric.py`).
//!
//! Witt coordinates `(e0, f0, e1, f1, …, u0, …)`; metric coordinates
//! `(s0 … s_{r−1}, u0 … u_{t−1}, tau0 … tau_{r−1})`; Sylvester coordinates equal Witt coordinates.
use crate::error::{NugaError, Result};
use crate::kernels::utils::INV_SQRT2;
use crate::mat::{Mat, Vector};
use crate::spaces::Space;
use crate::tolerances::Tolerances;
use crate::{Bivector, Similitude, Subspace};

#[derive(Clone)]
pub struct WittMetricConverter {
    pub base_witt_space: Space,
    pub base_metric_space: Space,
    pub base_quadratic_space: Space,
    p: usize,
    q: usize,
    r: usize,
    t: usize,
    ts: usize,
    n: usize,
}

fn value(m: String) -> NugaError {
    NugaError::Value(m)
}

impl WittMetricConverter {
    pub fn euclidean(n: usize, tol: Option<Tolerances>) -> Result<Self> {
        Self::new(n, 0, tol)
    }
    pub fn anti_euclidean(n: usize, tol: Option<Tolerances>) -> Result<Self> {
        Self::new(0, n, tol)
    }
    pub fn minkowski(n: usize, tol: Option<Tolerances>) -> Result<Self> {
        if n < 2 {
            return Err(value("Minkowski space requires at least two dimensions.".into()));
        }
        Self::new(n - 1, 1, tol)
    }
    pub fn witt(p: usize, q: usize, tol: Option<Tolerances>) -> Result<Self> {
        Self::new(p, q, tol)
    }
    pub fn new(p: usize, q: usize, tol: Option<Tolerances>) -> Result<Self> {
        if p + q < 1 {
            return Err(value("Invalid signature.".into()));
        }
        let tol = tol.map(|t| t.set_dimensions(p + q));
        let base_witt_space = Space::witt_with(p, q, tol)?;
        let base_metric_space = base_witt_space.to_canonical_space()?;
        let base_quadratic_space = base_witt_space.to_sylvester_space(None)?;
        let r = p.min(q);
        let t = p.abs_diff(q);
        Ok(Self { base_witt_space, base_metric_space, base_quadratic_space, p, q, r, t, ts: r + t, n: p + q })
    }
    pub fn dimensions(&self) -> usize {
        self.n
    }
    pub fn positive_dimensions(&self) -> usize {
        self.p
    }
    pub fn negative_dimensions(&self) -> usize {
        self.q
    }

    fn check_vector(&self, v: &Vector) -> Result<()> {
        if v.len() != self.n {
            return Err(value(format!("Vector dimension ({}) must match space dimension ({}).", v.len(), self.n)));
        }
        Ok(())
    }
    fn check_rows(&self, m: &Mat) -> Result<()> {
        if m.nrows() != self.n {
            return Err(value(format!("Column-vector matrix must have {} rows.", self.n)));
        }
        Ok(())
    }
    fn check_square(&self, m: &Mat) -> Result<()> {
        if m.nrows() != self.n || m.ncols() != self.n {
            return Err(value(format!("Matrix must be square ({}x{}).", self.n, self.n)));
        }
        Ok(())
    }

    /// S x (rows of x are Witt coordinates).
    fn w2m_rows(&self, x: &Mat) -> Mat {
        let (r, t, ts) = (self.r, self.t, self.ts);
        let mut out = Mat::zeros(x.nrows(), x.ncols());
        for c in 0..x.ncols() {
            for i in 0..r {
                let (a, b) = (x[(2 * i, c)], x[(2 * i + 1, c)]);
                out[(i, c)] = (a + b) * INV_SQRT2;
                out[(ts + i, c)] = (a - b) * INV_SQRT2;
            }
            for i in 0..t {
                out[(r + i, c)] = x[(2 * r + i, c)];
            }
        }
        out
    }
    /// Sᵀ x.
    fn m2w_rows(&self, x: &Mat) -> Mat {
        let (r, t, ts) = (self.r, self.t, self.ts);
        let mut out = Mat::zeros(x.nrows(), x.ncols());
        for c in 0..x.ncols() {
            for i in 0..r {
                let (s, tau) = (x[(i, c)], x[(ts + i, c)]);
                out[(2 * i, c)] = (s + tau) * INV_SQRT2;
                out[(2 * i + 1, c)] = (s - tau) * INV_SQRT2;
            }
            for i in 0..t {
                out[(2 * r + i, c)] = x[(r + i, c)];
            }
        }
        out
    }
    fn col(v: &Vector) -> Mat {
        Mat::from_column_slice(v.len(), 1, v.as_slice())
    }

    // vectors
    pub fn witt_to_metric_vector(&self, v: &Vector) -> Result<Vector> {
        self.check_vector(v)?;
        Ok(self.w2m_rows(&Self::col(v)).column(0).into_owned())
    }
    pub fn metric_to_witt_vector(&self, v: &Vector) -> Result<Vector> {
        self.check_vector(v)?;
        Ok(self.m2w_rows(&Self::col(v)).column(0).into_owned())
    }
    pub fn witt_to_quadratic_vector(&self, v: &Vector) -> Vector {
        v.clone()
    }
    pub fn quadratic_to_witt_vector(&self, v: &Vector) -> Vector {
        v.clone()
    }
    pub fn metric_to_quadratic_vector(&self, v: &Vector) -> Result<Vector> {
        self.metric_to_witt_vector(v)
    }
    pub fn quadratic_to_metric_vector(&self, v: &Vector) -> Result<Vector> {
        self.witt_to_metric_vector(v)
    }

    // column vectors
    pub fn witt_to_metric_column_vectors(&self, m: &Mat) -> Result<Mat> {
        self.check_rows(m)?;
        Ok(self.w2m_rows(m))
    }
    pub fn metric_to_witt_column_vectors(&self, m: &Mat) -> Result<Mat> {
        self.check_rows(m)?;
        Ok(self.m2w_rows(m))
    }
    pub fn witt_to_quadratic_column_vectors(&self, m: &Mat) -> Mat {
        m.clone()
    }
    pub fn quadratic_to_witt_column_vectors(&self, m: &Mat) -> Mat {
        m.clone()
    }
    pub fn metric_to_quadratic_column_vectors(&self, m: &Mat) -> Result<Mat> {
        self.metric_to_witt_column_vectors(m)
    }
    pub fn quadratic_to_metric_column_vectors(&self, m: &Mat) -> Result<Mat> {
        self.witt_to_metric_column_vectors(m)
    }

    // two-sided matrices
    /// X_m = S X_w Sᵀ (rows first, then columns).
    pub fn witt_to_metric_matrix(&self, m: &Mat) -> Result<Mat> {
        self.check_square(m)?;
        if self.r == 0 {
            return Ok(m.clone());
        }
        let temp = self.w2m_rows(m);
        Ok(self.w2m_rows(&temp.transpose()).transpose())
    }
    pub fn metric_to_witt_matrix(&self, m: &Mat) -> Result<Mat> {
        self.check_square(m)?;
        if self.r == 0 {
            return Ok(m.clone());
        }
        let temp = self.m2w_rows(m);
        Ok(self.m2w_rows(&temp.transpose()).transpose())
    }
    pub fn witt_to_quadratic_matrix(&self, m: &Mat) -> Mat {
        m.clone()
    }
    pub fn quadratic_to_witt_matrix(&self, m: &Mat) -> Mat {
        m.clone()
    }
    pub fn metric_to_quadratic_matrix(&self, m: &Mat) -> Result<Mat> {
        self.metric_to_witt_matrix(m)
    }
    pub fn quadratic_to_metric_matrix(&self, m: &Mat) -> Result<Mat> {
        self.witt_to_metric_matrix(m)
    }

    // bivector coefficient matrices
    /// C_m = S C_w Sᵀ using the 2×2 block formulas (0.5 × four-term sums).
    pub fn witt_to_metric_bivector_coefficients(&self, cw: &Mat) -> Result<Mat> {
        self.check_square(cw)?;
        let (r, t, ts) = (self.r, self.t, self.ts);
        let mut cm = Mat::zeros(self.n, self.n);
        let (e, f) = (|i: usize| 2 * i, |i: usize| 2 * i + 1);
        let (tw, tm) = (|i: usize| 2 * r + i, |i: usize| r + i);
        let (sp, tl) = (|i: usize| i, |i: usize| ts + i);
        for i in 0..r {
            for j in 0..r {
                let (c00, c01, c10, c11) = (cw[(e(i), e(j))], cw[(e(i), f(j))], cw[(f(i), e(j))], cw[(f(i), f(j))]);
                cm[(sp(i), sp(j))] = 0.5 * (c00 + c01 + c10 + c11);
                cm[(sp(i), tl(j))] = 0.5 * (c00 - c01 + c10 - c11);
                cm[(tl(i), sp(j))] = 0.5 * (c00 + c01 - c10 - c11);
                cm[(tl(i), tl(j))] = 0.5 * (c00 - c01 - c10 + c11);
            }
            for j in 0..t {
                let (c0, c1) = (cw[(e(i), tw(j))], cw[(f(i), tw(j))]);
                cm[(sp(i), tm(j))] = (c0 + c1) * INV_SQRT2;
                cm[(tl(i), tm(j))] = (c0 - c1) * INV_SQRT2;
                let (c0, c1) = (cw[(tw(j), e(i))], cw[(tw(j), f(i))]);
                cm[(tm(j), sp(i))] = (c0 + c1) * INV_SQRT2;
                cm[(tm(j), tl(i))] = (c0 - c1) * INV_SQRT2;
            }
        }
        for i in 0..t {
            for j in 0..t {
                cm[(tm(i), tm(j))] = cw[(tw(i), tw(j))];
            }
        }
        Ok(cm)
    }
    /// C_w = Sᵀ C_m S using the 2×2 block formulas.
    pub fn metric_to_witt_bivector_coefficients(&self, cm: &Mat) -> Result<Mat> {
        self.check_square(cm)?;
        let (r, t, ts) = (self.r, self.t, self.ts);
        let mut cw = Mat::zeros(self.n, self.n);
        let (e, f) = (|i: usize| 2 * i, |i: usize| 2 * i + 1);
        let (tw, tm) = (|i: usize| 2 * r + i, |i: usize| r + i);
        let (sp, tl) = (|i: usize| i, |i: usize| ts + i);
        for i in 0..r {
            for j in 0..r {
                let (s_s, s_t, t_s, t_t) = (cm[(sp(i), sp(j))], cm[(sp(i), tl(j))], cm[(tl(i), sp(j))], cm[(tl(i), tl(j))]);
                cw[(e(i), e(j))] = 0.5 * (s_s + s_t + t_s + t_t);
                cw[(e(i), f(j))] = 0.5 * (s_s - s_t + t_s - t_t);
                cw[(f(i), e(j))] = 0.5 * (s_s + s_t - t_s - t_t);
                cw[(f(i), f(j))] = 0.5 * (s_s - s_t - t_s + t_t);
            }
            for j in 0..t {
                let (c0, c1) = (cm[(sp(i), tm(j))], cm[(tl(i), tm(j))]);
                cw[(e(i), tw(j))] = (c0 + c1) * INV_SQRT2;
                cw[(f(i), tw(j))] = (c0 - c1) * INV_SQRT2;
                let (c0, c1) = (cm[(tm(j), sp(i))], cm[(tm(j), tl(i))]);
                cw[(tw(j), e(i))] = (c0 + c1) * INV_SQRT2;
                cw[(tw(j), f(i))] = (c0 - c1) * INV_SQRT2;
            }
        }
        for i in 0..t {
            for j in 0..t {
                cw[(tw(i), tw(j))] = cm[(tm(i), tm(j))];
            }
        }
        Ok(cw)
    }

    // objects
    pub fn witt_to_metric_subspace(&self, s: &Subspace) -> Result<Subspace> {
        if !s.base_space().ptr_eq(&self.base_witt_space) {
            return Err(value("Subspace does not belong to the base Witt space.".into()));
        }
        self.base_metric_space.subspace(&self.witt_to_metric_column_vectors(s.basis_matrix())?, s.weight(), true)
    }
    pub fn metric_to_witt_subspace(&self, s: &Subspace) -> Result<Subspace> {
        if !s.base_space().ptr_eq(&self.base_metric_space) {
            return Err(value("Subspace does not belong to the base metric space.".into()));
        }
        self.base_witt_space.subspace(&self.metric_to_witt_column_vectors(s.basis_matrix())?, s.weight(), true)
    }
    pub fn witt_to_metric_bivector(&self, b: &Bivector) -> Result<Bivector> {
        if !b.base_space().ptr_eq(&self.base_witt_space) {
            return Err(value("Bivector does not belong to the base Witt space.".into()));
        }
        self.base_metric_space.bivector_from_coefficients_matrix(&self.witt_to_metric_bivector_coefficients(b.coefficients_matrix())?)
    }
    pub fn metric_to_witt_bivector(&self, b: &Bivector) -> Result<Bivector> {
        if !b.base_space().ptr_eq(&self.base_metric_space) {
            return Err(value("Bivector does not belong to the base metric space.".into()));
        }
        self.base_witt_space.bivector_from_coefficients_matrix(&self.metric_to_witt_bivector_coefficients(b.coefficients_matrix())?)
    }
    pub fn witt_to_quadratic_bivector(&self, b: &Bivector) -> Result<Bivector> {
        self.base_quadratic_space.bivector_from_coefficients_matrix(b.coefficients_matrix())
    }
    pub fn quadratic_to_witt_bivector(&self, b: &Bivector) -> Result<Bivector> {
        self.base_witt_space.bivector_from_coefficients_matrix(b.coefficients_matrix())
    }
    pub fn witt_to_metric_similitude(&self, s: &Similitude) -> Result<Similitude> {
        if !s.space().ptr_eq(&self.base_witt_space) {
            return Err(value("Similitude does not belong to the base Witt space.".into()));
        }
        self.base_metric_space.similitude(&self.witt_to_metric_column_vectors(s.reflection_vectors_matrix())?, s.scaling_factor())
    }
    pub fn metric_to_witt_similitude(&self, s: &Similitude) -> Result<Similitude> {
        if !s.space().ptr_eq(&self.base_metric_space) {
            return Err(value("Similitude does not belong to the base metric space.".into()));
        }
        self.base_witt_space.similitude(&self.metric_to_witt_column_vectors(s.reflection_vectors_matrix())?, s.scaling_factor())
    }
}
