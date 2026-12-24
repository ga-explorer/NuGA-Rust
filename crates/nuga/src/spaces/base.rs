//! Port of `spaces/quadratic_base.py`, `spaces/quadratic.py` and the algorithmic parts of
//! `spaces/grassmann.py`, `spaces/euclidean.py`, `spaces/canonical.py`,
//! `spaces/sylvester.py`, `spaces/witt.py`.
use super::{Kind, Space};
use crate::bivectors::{plane_exponential::{PlaneExponential, PlaneExponentialKind}, Bivector};
use crate::error::{runtime_err, value_err, warn, NugaError, Result};
use crate::kernels::orthogonal::{log_of_plane_isometry, log_of_small_isometry};
use crate::kernels::{linalg as la, reflections, utils as U};
use crate::mat::{self, Mat, Vector};
use crate::rng::Rng;
use crate::similitudes::Similitude;
use crate::subspaces::Subspace;
use crate::tolerances::MACHINE_EPSILON;

const RANDOM_NORMAL_CONDITIONING_RATIO: f64 = 0.01;
const RANDOM_NORMAL_MAX_DRAWS: usize = 100;
const RANDOM_SIMILITUDE_MAX_RESTARTS: usize = 50;
const RANDOM_NORMAL_RETAINED_FRACTION: f64 = 0.01;

fn nearest_orthogonal_matrix(m: &Mat) -> Mat {
    let s = mat::svd_full(m);
    &s.u * &s.vt
}

fn submatrix_determinant(a: &Mat, idx: &[usize]) -> f64 {
    if idx.is_empty() {
        return 1.0;
    }
    let sub = Mat::from_fn(idx.len(), idx.len(), |i, j| a[(idx[i], idx[j])]);
    mat::det(&sub)
}

/// Canonical `project_generator_in_place`.
pub fn project_generator_in_place(values: &mut Mat, eta: &Vector, dim: usize) {
    for j in 0..dim {
        let dj = eta[j];
        if dj == 0.0 {
            for i in 0..dim {
                values[(i, j)] = 0.0;
            }
            continue;
        }
        values[(j, j)] = 0.0;
        for i in (j + 1)..dim {
            let di = eta[i];
            if di == 0.0 {
                continue;
            }
            let skew_val = 0.5 * (values[(i, j)] * di - values[(j, i)] * dj);
            values[(i, j)] = skew_val * di;
            values[(j, i)] = -skew_val * dj;
        }
    }
}

pub fn exp_of_projected_generator(projected: &Mat, definite: bool) -> Result<Mat> {
    if definite {
        la::exp_of_skew_symmetric(&la::enforce_skew_symmetry(projected))
    } else {
        Ok(mat::expm(projected))
    }
}

pub fn random_metric_orthogonal_matrix(rng: &mut Rng, eta: &Vector) -> Result<Mat> {
    let n = eta.len();
    let mut g = la::random_skew_matrix(rng, n, -1.0, 1.0);
    for j in 0..n {
        for i in 0..n {
            g[(i, j)] *= eta[j];
        }
        if eta[j] == 0.0 {
            for i in 0..n {
                g[(i, j)] = 0.0;
            }
        }
    }
    project_generator_in_place(&mut g, eta, n);
    let definite = eta.iter().all(|&x| x > 0.0) || eta.iter().all(|&x| x < 0.0);
    exp_of_projected_generator(&g, definite)
}

fn log_of_metric_orthogonal(rotor: &Mat) -> Result<Mat> {
    let log = mat::logm(rotor).map_err(|_| NugaError::Runtime("The isometry has no real logarithm (not in the identity component's exp image).".into()))?;
    if !mat::all_finite(&log) {
        return runtime_err("The isometry has no real logarithm (not in the identity component's exp image).");
    }
    Ok(log)
}

fn half_skew_part(l: &Mat) -> Mat {
    let n = l.nrows();
    let mut c = Mat::zeros(n, n);
    for i in 0..n {
        for j in 0..i {
            let v = 0.5 * (l[(i, j)] - l[(j, i)]);
            c[(i, j)] = v;
            c[(j, i)] = -v;
        }
    }
    c
}

/// Grassmann `to_exact_skew`: lower triangle mirrored with a sign.
pub fn to_exact_skew(c: &Mat) -> Mat {
    let lower = mat::tril(c, -1);
    &lower - lower.transpose()
}

impl Space {
    // ============================================================ Gram / isometry checks
    pub fn get_metric_gram_matrix(&self, b: &Mat) -> Result<Mat> {
        if b.nrows() != self.dimensions() {
            return value_err("Basis row count must match the space dimensions.");
        }
        if b.ncols() == 0 {
            return Ok(Mat::zeros(0, 0));
        }
        if self.is_euclidean() {
            return Ok(U::symmetric_gram(b, b));
        }
        Ok(U::symmetric_gram(b, &self.get_metric_weighted_column_vectors(b)))
    }

    fn gram_matches_euclidean(&self, a: &Mat, sign: f64) -> bool {
        let n = self.dimensions();
        let norms = U::column_norms(a);
        let tol = self.metric_check_tolerance();
        let g = U::lane_dot_matrix(a, a);
        for i in 0..n {
            for j in 0..=i {
                let expected = if i == j { sign } else { 0.0 };
                let bound = tol * expected.abs().max(norms[i] * norms[j]);
                if !((g[(i, j)] - expected).abs() <= bound) {
                    return false;
                }
            }
        }
        true
    }

    fn gram_matches_metric(&self, a: &Mat, sign: f64) -> bool {
        let n = self.dimensions();
        let ma = self.get_metric_weighted_column_vectors(a);
        let norms = U::column_norms(a);
        let tol = self.metric_check_tolerance();
        let mu = self.metric_entry_scale();
        let g = U::lane_dot_matrix(a, &ma);
        let m = self.metric_matrix();
        for i in 0..n {
            for j in 0..=i {
                let expected = sign * m[(i, j)];
                let bound = tol * expected.abs().max(mu * norms[i] * norms[j]);
                if !((g[(i, j)] - expected).abs() <= bound) {
                    return false;
                }
            }
        }
        true
    }

    /// Grassmann `gram_matches_grassmann` (all entries, plain product).
    fn gram_matches_grassmann(&self, a: &Mat, sign: f64) -> bool {
        let n = self.dimensions();
        let norms = U::column_norms(a);
        let g = a.transpose() * a;
        let tol = self.metric_check_tolerance();
        for i in 0..n {
            for j in 0..n {
                let expected = if i == j { sign } else { 0.0 };
                let bound = tol * expected.abs().max(norms[i] * norms[j]);
                if !((g[(i, j)] - expected).abs() <= bound) {
                    return false;
                }
            }
        }
        true
    }

    pub fn is_metric_isometry(&self, a: &Mat) -> bool {
        let n = self.dimensions();
        if a.shape() != (n, n) {
            return false;
        }
        if self.is_grassmann() {
            return self.gram_matches_grassmann(a, 1.0);
        }
        if self.is_euclidean() {
            self.gram_matches_euclidean(a, 1.0)
        } else {
            self.gram_matches_metric(a, 1.0)
        }
    }
    pub fn is_isometry(&self, a: &Mat) -> bool {
        self.is_metric_isometry(a)
    }
    pub fn is_anti_isometry(&self, a: &Mat) -> bool {
        let n = self.dimensions();
        if a.shape() != (n, n) {
            return false;
        }
        if self.is_grassmann() {
            return self.gram_matches_grassmann(a, -1.0);
        }
        if self.is_euclidean() {
            self.gram_matches_euclidean(a, -1.0)
        } else {
            self.gram_matches_metric(a, -1.0)
        }
    }

    fn check_column_gram(&self, b: &Mat, pseudo: bool, euclidean: bool) -> bool {
        let k = b.ncols();
        let norms = U::column_norms(b);
        let tol = self.metric_check_tolerance();
        let (g, mu) = if self.is_grassmann() {
            (b.transpose() * b, 1.0)
        } else if euclidean {
            (if k > 0 { U::lane_dot_matrix(b, b) } else { Mat::zeros(0, 0) }, 1.0)
        } else {
            let mb = self.get_metric_weighted_column_vectors(b);
            (if k > 0 { U::lane_dot_matrix(b, &mb) } else { Mat::zeros(0, 0) }, self.metric_entry_scale())
        };
        for i in 0..k {
            let scale = mu * norms[i] * norms[i];
            let gi = g[(i, i)];
            if pseudo {
                let abs_g = gi.abs();
                let is_null = abs_g <= tol * scale;
                let is_unit = (abs_g - 1.0).abs() <= tol * 1.0f64.max(scale);
                if !is_null && !is_unit {
                    return false;
                }
            } else if !((gi - 1.0).abs() <= tol * 1.0f64.max(scale)) {
                return false;
            }
            for j in 0..i {
                if !(g[(i, j)].abs() <= tol * mu * norms[i] * norms[j]) {
                    return false;
                }
            }
        }
        true
    }
    pub fn is_metric_orthonormal(&self, b: &Mat) -> bool {
        if b.nrows() != self.dimensions() {
            return false;
        }
        self.check_column_gram(b, false, self.is_euclidean())
    }
    pub fn is_orthonormal(&self, b: &Mat) -> bool {
        self.is_metric_orthonormal(b)
    }
    pub fn is_metric_pseudo_orthonormal(&self, b: &Mat) -> bool {
        if b.nrows() != self.dimensions() {
            return false;
        }
        self.check_column_gram(b, true, self.is_euclidean())
    }

    fn square_matrix<'a>(&self, a: &'a Mat) -> Result<&'a Mat> {
        let n = self.dimensions();
        if a.shape() != (n, n) {
            return value_err("Matrix must be square and match the space dimensions.");
        }
        Ok(a)
    }

    /// (error, sigma) such that A^T M A ≈ sigma M.
    pub fn get_similarity_map_ratio(&self, matrix: &Mat) -> Result<(f64, f64)> {
        let a = self.square_matrix(matrix)?;
        let n = self.dimensions();
        if self.is_grassmann() {
            let gram = U::symmetrize(&(a.transpose() * a));
            let diag: Vec<f64> = (0..n).map(|i| gram[(i, i)]).collect();
            let numerator = U::neumaier_sum(&diag);
            let sigma = numerator / n as f64;
            return Ok((mat::fro(&(gram - mat::eye(n) * sigma)), sigma));
        }
        if self.is_euclidean() {
            return self.get_euclidean_similarity_map_ratio(a);
        }
        let ma = self.get_metric_weighted_column_vectors(a);
        let g0 = U::lane_dot_matrix(a, &ma);
        let gram = mat::tril(&g0, 0) + mat::tril(&g0, -1).transpose();
        let m = self.metric_matrix();
        let mut num = Vec::new();
        let mut den = Vec::new();
        for i in 0..n {
            for j in 0..=i {
                let mult = if i == j { 1.0 } else { 2.0 };
                num.push(mult * gram[(i, j)] * m[(i, j)]);
                den.push(mult * m[(i, j)] * m[(i, j)]);
            }
        }
        let numerator = U::neumaier_sum(&num);
        let denominator = U::neumaier_sum(&den);
        if !(denominator > 0.0) {
            return Ok((U::dot_slices(gram.as_slice(), gram.as_slice()).sqrt(), 1.0));
        }
        let sigma = numerator / denominator;
        let r = &gram - m * sigma;
        Ok((r.iter().map(|x| x * x).sum::<f64>().sqrt(), sigma))
    }
    pub fn get_euclidean_similarity_map_ratio(&self, matrix: &Mat) -> Result<(f64, f64)> {
        let a = self.square_matrix(matrix)?;
        let n = self.dimensions();
        let g0 = U::lane_dot_matrix(a, a);
        let gram = mat::tril(&g0, 0) + mat::tril(&g0, -1).transpose();
        let diag: Vec<f64> = (0..n).map(|i| gram[(i, i)]).collect();
        let numerator = U::neumaier_sum(&diag);
        let denominator = U::neumaier_sum(&vec![1.0; n]);
        if !(denominator > 0.0) {
            return Ok((U::dot_slices(gram.as_slice(), gram.as_slice()).sqrt(), 1.0));
        }
        let sigma = numerator / denominator;
        let r = &gram - mat::eye(n) * sigma;
        Ok((r.iter().map(|x| x * x).sum::<f64>().sqrt(), sigma))
    }
    /// `is_similarity_map` -> (is_similarity, sigma).
    pub fn is_similarity_map(&self, a: &Mat) -> Result<(bool, f64)> {
        let frob_sq: f64 = a.iter().map(|x| x * x).sum();
        if self.is_grassmann() || self.is_euclidean() {
            let (error, sigma) = if self.is_grassmann() { self.get_similarity_map_ratio(a)? } else { self.get_euclidean_similarity_map_ratio(a)? };
            let scale = (sigma.abs() * (self.dimensions() as f64).sqrt()).max(frob_sq);
            return Ok((error <= self.metric_check_tolerance() * scale.max(5e-324), sigma));
        }
        let (error, sigma) = self.get_similarity_map_ratio(a)?;
        let metric_frobenius = mat::fro(self.metric_matrix());
        let scale = (sigma.abs() * metric_frobenius).max(self.metric_entry_scale() * frob_sq);
        Ok((error <= self.metric_check_tolerance() * scale.max(5e-324), sigma))
    }
    pub fn is_similarity(&self, a: &Mat) -> Result<(bool, f64)> {
        self.is_similarity_map(a)
    }
    pub fn estimate_similarity_scale_squared(&self, matrix: &Mat) -> Result<f64> {
        let a = self.square_matrix(matrix)?;
        let n = self.dimensions();
        if self.is_grassmann() {
            let terms: Vec<f64> = (0..n).map(|j| a.column(j).iter().map(|x| x * x).sum()).collect();
            return Ok(U::neumaier_sum(&terms) / n as f64);
        }
        if self.is_euclidean() {
            let terms: Vec<f64> = (0..n).map(|i| U::dot(&a.column(i).into_owned(), &a.column(i).into_owned())).collect();
            return Ok(U::neumaier_sum(&terms) / n as f64);
        }
        let rank = self.metric_rank();
        if rank == 0 {
            return Ok(f64::NAN);
        }
        let ma = self.get_metric_weighted_column_vectors(a);
        let inverse = self.metric_matrix_inverse();
        let mut terms = Vec::new();
        for i in 0..n {
            let ai = a.column(i).into_owned();
            let mii = inverse[(i, i)];
            if mii != 0.0 {
                terms.push(mii * U::dot(&ai, &ma.column(i).into_owned()));
            }
            for j in 0..i {
                let mij = inverse[(i, j)];
                if mij == 0.0 {
                    continue;
                }
                terms.push(2.0 * mij * U::dot(&ai, &ma.column(j).into_owned()));
            }
        }
        Ok(U::neumaier_sum(&terms) / rank as f64)
    }
    pub fn estimate_similarity_scale(&self, a: &Mat) -> Result<f64> {
        let s2 = self.estimate_similarity_scale_squared(a)?;
        Ok(if s2.is_finite() && s2 > 0.0 { s2.sqrt() } else { f64::NAN })
    }
    pub fn is_bivector_exp(&self, a: &Mat) -> bool {
        self.is_metric_isometry(a) && self.is_isometry_in_exp_image(a)
    }
    pub fn is_metric_skew_symmetric(&self, a: &Mat) -> bool {
        let n = self.dimensions();
        if a.shape() != (n, n) {
            return false;
        }
        if self.is_euclidean() {
            return U::is_near_skew_symmetric(a, self.tolerances().zero);
        }
        U::is_near_skew_symmetric(&self.get_metric_weighted_column_vectors(a), self.tolerances().zero)
    }
    pub fn is_skew_symmetric(&self, a: &Mat) -> bool {
        self.is_metric_skew_symmetric(a)
    }

    // ============================================================ exp image
    pub(crate) fn is_isometry_in_exp_image_core(&self, a: &Mat, definite: bool) -> bool {
        let n = self.dimensions();
        if a.shape() != (n, n) {
            return false;
        }
        if definite {
            return mat::det(a) > 0.0;
        }
        if !mat::all_finite(a) {
            return false;
        }
        let a_norm = mat::fro(a);
        let (t, _) = match la::real_schur(a) {
            Ok(x) => x,
            Err(_) => return false, // no Schur form -> cannot certify membership in the exp image
        };
        let sizes = la::elementary_block_sizes(&t);
        let mut determinant_sign = 1;
        let mut negatives: Vec<f64> = Vec::new();
        let mut off_block_sq = 0.0;
        let mut k = 0;
        for size in sizes {
            let end = k + size;
            for i in k..end {
                for j in end..n {
                    off_block_sq += t[(i, j)] * t[(i, j)];
                }
            }
            if size == 1 {
                let lam = t[(k, k)];
                if lam == 0.0 {
                    return false;
                }
                if lam < 0.0 {
                    determinant_sign = -determinant_sign;
                    negatives.push(lam);
                }
                k = end;
                continue;
            }
            let (ta, tb, tc, td) = (t[(k, k)], t[(k, k + 1)], t[(k + 1, k)], t[(k + 1, k + 1)]);
            let mid = 0.5 * (ta + td);
            let half = 0.5 * (ta - td);
            let disc = half * half + tb * tc;
            if disc < 0.0 {
                k = end;
                continue;
            }
            let root = disc.sqrt();
            for lam in [mid + root, mid - root] {
                if lam == 0.0 {
                    return false;
                }
                if lam < 0.0 {
                    determinant_sign = -determinant_sign;
                    negatives.push(lam);
                }
            }
            k = end;
        }
        if determinant_sign < 0 {
            return false;
        }
        if negatives.is_empty() {
            return true;
        }
        negatives.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let defect_tolerance = 4.0 * (MACHINE_EPSILON * a_norm * off_block_sq).cbrt();
        let mut start = 0;
        while start < negatives.len() {
            let mut end = start + 1;
            while end < negatives.len()
                && (negatives[end] - negatives[end - 1]).abs() <= (self.tolerances().geometric * 1.0f64.max(negatives[end].abs())).max(defect_tolerance)
            {
                end += 1;
            }
            if (end - start) % 2 != 0 {
                return false;
            }
            start = end;
        }
        true
    }

    pub fn is_isometry_in_exp_image(&self, a: &Mat) -> bool {
        let n = self.dimensions();
        match self.kind() {
            Kind::Grassmann | Kind::Euclidean => a.shape() == (n, n) && mat::det(a) > 0.0,
            Kind::Canonical(c) => {
                if c.is_definite {
                    return self.is_isometry_in_exp_image_core(a, true);
                }
                if a.shape() != (n, n) {
                    return false;
                }
                let tol = self.metric_check_tolerance();
                let mut positive = Vec::new();
                let mut negative = Vec::new();
                for r in 0..n {
                    if c.eta[r] > 0.0 {
                        positive.push(r);
                        continue;
                    }
                    if c.eta[r] < 0.0 {
                        negative.push(r);
                        continue;
                    }
                    let col = a.column(r);
                    let norm_sq: f64 = col.iter().map(|x| x * x).sum();
                    let mut delta = col.into_owned();
                    delta[r] -= 1.0;
                    if !(delta.norm() <= tol * 1.0f64.max(norm_sq.sqrt())) {
                        return false;
                    }
                }
                if positive.is_empty() || negative.is_empty() {
                    let non_radical = if positive.is_empty() { &negative } else { &positive };
                    return non_radical.is_empty() || submatrix_determinant(a, non_radical) > 0.0;
                }
                if !(submatrix_determinant(a, &positive) > 0.0) || !(submatrix_determinant(a, &negative) > 0.0) {
                    return false;
                }
                self.is_isometry_in_exp_image_core(a, false)
            }
            Kind::Sylvester(s) => s.base.is_isometry_in_exp_image(&self.map_operator_to_base_space(a)),
            Kind::Witt(w) => {
                if w.r == 0 {
                    return self.is_isometry_in_exp_image_core(a, true);
                }
                w.canonical.is_isometry_in_exp_image(&self.map_operator_to_base_space(a))
            }
        }
    }

    // ============================================================ generators and logarithms
    /// Canonical `exp_of_generator_core`.
    pub fn exp_of_generator_core(&self, generator: &Mat) -> Result<Mat> {
        match self.kind() {
            Kind::Canonical(c) => {
                let mut projected = generator.clone();
                project_generator_in_place(&mut projected, &c.eta, self.dimensions());
                exp_of_projected_generator(&projected, c.is_definite)
            }
            _ => self.exp_of_isometry_generator_core(generator),
        }
    }

    pub fn exp_of_isometry_generator_core(&self, generator: &Mat) -> Result<Mat> {
        match self.kind() {
            Kind::Grassmann | Kind::Euclidean => la::exp_of_skew_symmetric(&la::enforce_skew_symmetry(generator)),
            Kind::Canonical(_) => self.exp_of_generator_core(generator),
            Kind::Sylvester(s) => Ok(self.map_operator_from_base_space(&s.base.exp_of_generator_core(&self.map_operator_to_base_space(generator))?)),
            Kind::Witt(w) => Ok(self.map_operator_from_base_space(&w.canonical.exp_of_generator_core(&self.map_operator_to_base_space(generator))?)),
        }
    }

    /// Grassmann `validate_bivector_matrix`.
    pub fn validate_bivector_matrix(&self, c: &Mat) -> Result<Mat> {
        let n = self.dimensions();
        if c.shape() != (n, n) {
            return value_err(format!("Bivector coefficient matrix must be {n}x{n}."));
        }
        if !U::is_near_skew_symmetric(c, self.tolerances().equivalence) {
            return value_err("Bivector coefficient matrix must be finite and skew-symmetric.");
        }
        Ok(c.clone())
    }

    pub fn bivector_isometry_generator_from_coefficients_matrix(&self, c: &Mat) -> Result<Mat> {
        match self.kind() {
            Kind::Grassmann | Kind::Euclidean => Ok(to_exact_skew(&self.base_grassmann_space().validate_bivector_matrix(c)?)),
            Kind::Canonical(cd) => {
                let mut out = c.clone();
                for j in 0..c.ncols() {
                    let e = cd.eta[j];
                    for i in 0..c.nrows() {
                        out[(i, j)] = if e == 0.0 { 0.0 } else { c[(i, j)] * e };
                    }
                }
                Ok(out)
            }
            Kind::Sylvester(_) => Ok(c * self.metric_matrix()),
            Kind::Witt(_) => Ok(self.right_multiply_by_metric(c)),
        }
    }

    pub fn bivector_coefficients_from_isometry_generator_matrix(&self, l: &Mat) -> Result<Mat> {
        let n = self.dimensions();
        if l.shape() != (n, n) {
            return value_err("Matrix must be square and match the metric space dimensions.");
        }
        match self.kind() {
            Kind::Grassmann | Kind::Euclidean => Ok(half_skew_part(l)),
            Kind::Canonical(cd) => {
                let eta = &cd.eta;
                let mut c = Mat::zeros(n, n);
                for j in 0..n {
                    let ej = eta[j];
                    for i in 0..j {
                        let ei = eta[i];
                        let cij = if ei != 0.0 && ej != 0.0 {
                            0.5 * (ej * l[(i, j)] - ei * l[(j, i)])
                        } else if ej != 0.0 {
                            ej * l[(i, j)]
                        } else if ei != 0.0 {
                            -ei * l[(j, i)]
                        } else {
                            0.0
                        };
                        c[(i, j)] = cij;
                        c[(j, i)] = -cij;
                    }
                }
                Ok(c)
            }
            Kind::Sylvester(s) => Ok(self.map_bivector_from_base_space(&s.base.bivector_coefficients_from_isometry_generator_matrix(&self.map_operator_to_base_space(l))?)),
            Kind::Witt(_) => {
                let k = self.right_multiply_by_metric(l);
                let mut c = (&k - k.transpose()) * 0.5;
                for i in 0..n {
                    c[(i, i)] = 0.0;
                }
                for i in 0..n {
                    for j in (i + 1)..n {
                        c[(j, i)] = -c[(i, j)];
                    }
                }
                Ok(c)
            }
        }
    }

    /// Grassmann `bivector_matrix_from_rotor_matrix`.
    pub fn bivector_matrix_from_rotor_matrix(&self, rotor: &Mat) -> Result<Mat> {
        la::log_of_orthogonal(rotor)
    }

    fn log_of_radical_fixing_isometry(&self, rotor: &Mat) -> Result<Mat> {
        let dim = self.dimensions();
        let eta = &self.canonical_data().unwrap().eta;
        let non_radical: Vec<usize> = (0..dim).filter(|&i| eta[i] != 0.0).collect();
        let radical: Vec<usize> = (0..dim).filter(|&i| eta[i] == 0.0).collect();
        let (m, z) = (non_radical.len(), radical.len());
        let tolerance = self.metric_check_tolerance() * 1.0f64.max(mat::fro(rotor));
        for &r in &radical {
            for i in 0..dim {
                let expected = if i == r { 1.0 } else { 0.0 };
                if !((rotor[(i, r)] - expected).abs() <= tolerance) {
                    return runtime_err("The isometry does not fix the radical (null) subspace pointwise; it has no bivector logarithm.");
                }
            }
        }
        let mut result = Mat::zeros(dim, dim);
        if m == 0 {
            return Ok(result);
        }
        let qr_ = Mat::from_fn(m, m, |i, j| rotor[(non_radical[i], non_radical[j])]);
        let qeta: Vec<f64> = non_radical.iter().map(|&i| eta[i]).collect();
        let qspace = Space::canonical_with(&qeta, Some(self.tolerances()))?;
        let k = qspace.bivector_isometry_generator_matrix_from_rotor_matrix(&qr_)?;
        for (a, &i) in non_radical.iter().enumerate() {
            for (b, &j) in non_radical.iter().enumerate() {
                result[(i, j)] = k[(a, b)];
            }
        }
        if z == 0 {
            return Ok(result);
        }
        let w = Mat::from_fn(z, m, |i, j| rotor[(radical[i], non_radical[j])]);
        if mat::fro(&w) == 0.0 {
            return Ok(result);
        }
        let mut aug = Mat::zeros(2 * m, 2 * m);
        aug.view_mut((0, 0), (m, m)).copy_from(&k);
        for i in 0..m {
            aug[(i, m + i)] = 1.0;
        }
        let e = mat::expm(&aug);
        let phi = e.view((0, m), (m, m)).into_owned();
        let ell = mat::solve(&phi.transpose(), &w.transpose())?.transpose();
        for (a, &i) in radical.iter().enumerate() {
            for (b, &j) in non_radical.iter().enumerate() {
                result[(i, j)] = ell[(a, b)];
            }
        }
        Ok(result)
    }

    pub fn bivector_isometry_generator_matrix_from_rotor_matrix(&self, rotor: &Mat) -> Result<Mat> {
        let dim = self.dimensions();
        if rotor.shape() != (dim, dim) {
            return value_err("Rotor matrix must be square and match the space dimensions.");
        }
        match self.kind() {
            Kind::Grassmann | Kind::Euclidean => la::log_of_orthogonal(rotor),
            Kind::Canonical(c) => {
                if c.is_positive_definite || c.is_negative_definite {
                    return Ok(la::enforce_skew_symmetry(&la::log_of_orthogonal(rotor)?));
                }
                if !c.is_pseudo_euclidean {
                    return self.log_of_radical_fixing_isometry(rotor);
                }
                let eta = &c.eta;
                let mut l = None;
                if eta.iter().all(|&x| x != 0.0) {
                    let skew = Mat::from_fn(dim, dim, |i, j| 0.5 * (rotor[(i, j)] - eta[i] * eta[j] * rotor[(j, i)]));
                    l = log_of_small_isometry(&skew, rotor).or_else(|| log_of_plane_isometry(&skew, rotor));
                }
                let l = match l {
                    Some(l) => l,
                    None => log_of_metric_orthogonal(rotor)?,
                };
                let mut projected = Mat::zeros(dim, dim);
                for j in 0..dim {
                    let ej = eta[j];
                    if ej == 0.0 {
                        continue;
                    }
                    for i in 0..dim {
                        let ei = eta[i];
                        let lij = l[(i, j)];
                        projected[(i, j)] = if ei == 0.0 { lij } else { 0.5 * (lij - ei * ej * l[(j, i)]) };
                    }
                }
                Ok(projected)
            }
            Kind::Sylvester(s) => Ok(self.map_operator_from_base_space(&s.base.bivector_isometry_generator_matrix_from_rotor_matrix(&self.map_operator_to_base_space(rotor))?)),
            Kind::Witt(w) => {
                let canonical_log = w.canonical.bivector_isometry_generator_matrix_from_rotor_matrix(&self.map_operator_to_base_space(rotor))?;
                Ok(self.enforce_witt_metric_skew_symmetry(&self.map_operator_from_base_space(&canonical_log)))
            }
        }
    }

    pub fn bivector_coefficients_matrix_from_rotor_matrix(&self, rotor: &Mat) -> Result<Mat> {
        self.bivector_coefficients_from_isometry_generator_matrix(&self.bivector_isometry_generator_matrix_from_rotor_matrix(rotor)?)
    }

    // ============================================================ frames
    pub fn get_reciprocal_frame(&self, f: &Mat) -> Result<Mat> {
        let gram = self.get_metric_gram_matrix(f)?;
        let rank = self.tolerances().rank;
        let product = |q: &Mat| self.inverse_gram_product(q);
        let metric_product: Option<&dyn Fn(&Mat) -> Option<Mat>> =
            if self.is_grassmann() || self.is_euclidean() { None } else { Some(&product) };
        if let Some(x) = la::reciprocal_frame(f, rank, metric_product) {
            return Ok(x);
        }
        Ok(f * la::symmetric_pseudo_inverse(&gram, rank))
    }
    /// `Q (QᵀMQ)⁻¹` for orthonormal Q, or `None` if the Gram matrix is singular to tolerance.
    fn inverse_gram_product(&self, q: &Mat) -> Option<Mat> {
        let (lam, v) = mat::eigh(&U::symmetrize(&self.get_metric_gram_matrix(q).ok()?));
        let largest = lam.iter().fold(0.0, |m: f64, x| m.max(x.abs()));
        let threshold = self.tolerances().rank * self.metric_entry_scale().max(largest);
        if !lam.iter().all(|x| x.abs() > threshold) {
            return None;
        }
        let inverse = Vector::from_iterator(lam.len(), lam.iter().map(|x| 1.0 / x));
        Some(mat::scale_cols(&(q * &v), &inverse) * v.transpose())
    }

    pub fn validate_frame_pair(&self, a: &Mat, b: &Mat) -> Result<()> {
        let n = self.dimensions();
        if a.nrows() != n || b.nrows() != n {
            return value_err("Frame row count must match the space dimensions.");
        }
        if a.ncols() != b.ncols() {
            return value_err("Frames must have the same column count.");
        }
        Ok(())
    }
    fn frames_agree(&self, a: &Mat, b: &Mat) -> bool {
        mat::fro(&(b - a)) <= self.tolerances().geometric * 1.0f64.max(mat::fro(a))
    }

    pub fn align_bases(&self, s: &Mat, t: &Mat) -> Result<(Mat, Mat)> {
        if self.is_euclidean() {
            return la::align_orthonormal_frame(s, t, self.tolerances().zero);
        }
        let m = self.get_optimal_frame_isometry_matrix(s, t, None)?;
        Ok((&m * s, m))
    }

    pub fn get_optimal_subspace_rotation_matrix(&self, a: &Mat, b: &Mat) -> Result<Mat> {
        if self.is_euclidean() {
            return Ok(la::optimal_euclidean_subspace_rotation_of_frames(a, b));
        }
        let qa = la::orthonormalize_columns(a);
        let qb = la::orthonormalize_columns(b);
        let svd = mat::svd_full(&(qa.transpose() * &qb));
        self.get_optimal_frame_rotation_matrix_via_newton(&(&qa * &svd.u), &(&qb * svd.vt.transpose()))
    }

    pub fn get_optimal_frame_rotation_matrix(&self, a: &Mat, b: &Mat, weights: Option<&Vector>) -> Result<Mat> {
        if self.is_grassmann() {
            self.validate_frame_pair(a, b)?;
            if self.frames_agree(a, b) {
                return Ok(mat::eye(self.dimensions()));
            }
            return Ok(la::optimal_euclidean_frame_rotation(a, b));
        }
        if self.is_euclidean() {
            return Ok(la::optimal_euclidean_frame_rotation_weighted(a, b, weights));
        }
        if self.is_positive_definite() {
            return match self.get_metric_coordinate_transform() {
                None => Ok(la::optimal_euclidean_frame_rotation_weighted(a, b, weights)),
                Some(lt) => {
                    let r = la::optimal_euclidean_frame_rotation_weighted(&(&lt * a), &(&lt * b), weights);
                    mat::solve(&lt, &(r * &lt))
                }
            };
        }
        self.get_optimal_frame_rotation_matrix_via_newton(a, b)
    }

    pub fn get_optimal_frame_isometry_matrix(&self, a: &Mat, b: &Mat, weights: Option<&Vector>) -> Result<Mat> {
        if self.is_grassmann() {
            self.validate_frame_pair(a, b)?;
            if self.frames_agree(a, b) {
                return Ok(mat::eye(self.dimensions()));
            }
            return Ok(la::optimal_euclidean_frame_isometry(a, b));
        }
        if self.is_euclidean() {
            return Ok(la::optimal_euclidean_frame_isometry_weighted(a, b, weights));
        }
        if self.is_positive_definite() {
            return match self.get_metric_coordinate_transform() {
                None => Ok(la::optimal_euclidean_frame_isometry_weighted(a, b, weights)),
                Some(lt) => {
                    let r = la::optimal_euclidean_frame_isometry_weighted(&(&lt * a), &(&lt * b), weights);
                    mat::solve(&lt, &(r * &lt))
                }
            };
        }
        self.get_optimal_frame_isometry_matrix_via_newton(a, b)
    }

    pub fn get_optimal_frame_rotation_matrix_via_newton(&self, a: &Mat, b: &Mat) -> Result<Mat> {
        if self.is_euclidean() {
            self.validate_frame_pair(a, b)?;
            if self.frames_agree(a, b) {
                return Ok(mat::eye(self.dimensions()));
            }
            return Ok(la::optimal_euclidean_frame_rotation(a, b));
        }
        self.optimal_frame_isometry_via_newton_core(a, b, true)
    }
    pub fn get_optimal_frame_isometry_matrix_via_newton(&self, a: &Mat, b: &Mat) -> Result<Mat> {
        if self.is_euclidean() {
            self.validate_frame_pair(a, b)?;
            if self.frames_agree(a, b) {
                return Ok(mat::eye(self.dimensions()));
            }
            return Ok(la::optimal_euclidean_frame_isometry(a, b));
        }
        self.optimal_frame_isometry_via_newton_core(a, b, false)
    }

    fn euclidean_fallback(a: &Mat, b: &Mat, proper: bool) -> Mat {
        if proper {
            la::optimal_euclidean_frame_rotation(a, b)
        } else {
            la::optimal_euclidean_frame_isometry(a, b)
        }
    }

    fn optimal_frame_isometry_via_newton_core(&self, a: &Mat, b: &Mat, proper_rotation: bool) -> Result<Mat> {
        let n = self.dimensions();
        self.validate_frame_pair(a, b)?;
        if mat::fro(&(b - a)) <= self.tolerances().geometric * 1.0f64.max(mat::fro(a)) {
            return Ok(mat::eye(n));
        }
        let metric = self.metric_matrix().clone();
        if self.is_degenerate() {
            return self.optimal_frame_isometry_degenerate(a, b, proper_rotation);
        }
        let attempt = || -> Result<Mat> {
            let reciprocal_a = self.get_reciprocal_frame(a)?;
            let xa = b * (reciprocal_a.transpose() * &metric);
            if a.ncols() < n {
                let euclidean_map = Self::euclidean_fallback(a, b, proper_rotation);
                let (completion, flip_normal) = self.try_metric_complement_completion(a, b, &euclidean_map)?;
                if let Some(completion) = completion {
                    let mut x = &xa + completion;
                    if proper_rotation {
                        if let Some(fnormal) = flip_normal {
                            if !(mat::det(&x) > 0.0) {
                                x = &x * self.metric_reflection_matrix(&fnormal)?;
                            }
                        }
                    }
                    Ok(x)
                } else {
                    let reciprocal_b = self.get_reciprocal_frame(b)?;
                    let projector_a = a * (reciprocal_a.transpose() * &metric);
                    let projector_b = b * (reciprocal_b.transpose() * &metric);
                    let identity = mat::eye(n);
                    Ok(&xa + (&identity - projector_b) * &euclidean_map * (&identity - projector_a))
                }
            } else {
                Ok(xa)
            }
        };
        let x = match attempt() {
            Ok(x) if mat::all_finite(&x) => x,
            _ => b * mat::pinv_default(a),
        };
        let polar = self.nearest_metric_isometry_by_newton(&x);
        match polar {
            None => {
                let fallback = Self::euclidean_fallback(a, b, proper_rotation);
                if !self.is_metric_isometry(&fallback) {
                    warn("The metric-polar Newton iteration did not converge; returning the Euclidean optimal map, which is not a metric isometry of this space.");
                }
                Ok(fallback)
            }
            Some(polar) => {
                if proper_rotation && self.is_definite() && !(mat::det(&polar) > 0.0) {
                    return self.nearest_definite_rotation(&x);
                }
                Ok(polar)
            }
        }
    }

    fn optimal_frame_isometry_degenerate(&self, a: &Mat, b: &Mat, proper_rotation: bool) -> Result<Mat> {
        let n = self.dimensions();
        let metric = self.metric_matrix();
        let (evals, vecs) = mat::eigh(&((metric + metric.transpose()) * 0.5));
        let emax = evals.iter().fold(0.0f64, |a, x| a.max(x.abs()));
        let cutoff = self.tolerances().rank * 1.0f64.max(emax);
        let nondeg: Vec<usize> = (0..n).filter(|&i| evals[i].abs() > cutoff).collect();
        let deg: Vec<usize> = (0..n).filter(|&i| !(evals[i].abs() > cutoff)).collect();
        let vn = mat::cols(&vecs, &nondeg);
        let vr = mat::cols(&vecs, &deg);
        let sqrt_d = Vector::from_iterator(nondeg.len(), nondeg.iter().map(|&i| evals[i].abs().sqrt()));
        let nn = nondeg.len();
        let r = n - nn;
        let t = mat::vstack(&[&mat::scale_rows(&vn.transpose(), &sqrt_d), &vr.transpose()], n);
        let t_inv = mat::hstack(&[&mat::scale_cols(&vn, &sqrt_d.map(|x| 1.0 / x)), &vr], n);
        let ya = &t * a;
        let yb = &t * b;
        let block = if nn > 0 {
            let signs: Vec<f64> = nondeg.iter().map(|&i| mat::sign(evals[i])).collect();
            let sub = Space::canonical_with(&signs, Some(self.tolerances().set_dimensions(nn)))?;
            let ya_n = mat::row_range(&ya, 0, nn);
            let yb_n = mat::row_range(&yb, 0, nn);
            if proper_rotation {
                sub.get_optimal_frame_rotation_matrix(&ya_n, &yb_n, None)?
            } else {
                sub.get_optimal_frame_isometry_matrix(&ya_n, &yb_n, None)?
            }
        } else {
            Mat::zeros(0, 0)
        };
        let mut rows = Mat::zeros(r, n);
        for i in 0..r {
            rows[(i, nn + i)] = 1.0;
        }
        let diff = mat::row_range(&yb, nn, n) - mat::row_range(&ya, nn, n);
        let correction = &diff * mat::pinv(&ya, self.tolerances().rank);
        let mut candidate = rows + correction;
        let y_block = candidate.view((0, nn), (r, r)).into_owned();
        let y_ok = r == 0 || (mat::cond(&y_block) < 1.0 / self.tolerances().rank && (!proper_rotation || mat::det(&y_block) > 0.0));
        if !y_ok {
            let x_part = if nn > 0 { &diff * mat::pinv(&mat::row_range(&ya, 0, nn), self.tolerances().rank) } else { Mat::zeros(r, 0) };
            candidate = mat::hstack(&[&x_part, &mat::eye(r)], r);
        }
        let mut q_y = Mat::zeros(n, n);
        if nn > 0 {
            q_y.view_mut((0, 0), (nn, nn)).copy_from(&block);
        }
        if r > 0 {
            q_y.view_mut((nn, 0), (r, n)).copy_from(&candidate);
        }
        Ok(t_inv * q_y * t)
    }

    fn try_metric_complement_completion(&self, fa: &Mat, fb: &Mat, euclidean_map: &Mat) -> Result<(Option<Mat>, Option<Vector>)> {
        let ca = self.metric_orthonormal_complement(fa)?;
        let cb = self.metric_orthonormal_complement(fb)?;
        let (Some((pa, na)), Some((pb, nb))) = (ca, cb) else {
            return Ok((None, None));
        };
        if pa.ncols() != pb.ncols() || na.ncols() != nb.ncols() {
            return Ok((None, None));
        }
        let n = self.dimensions();
        let mut completion = Mat::zeros(n, n);
        let mut flip_normal = None;
        if pa.ncols() > 0 {
            let u = nearest_orthogonal_matrix(&(pb.transpose() * (euclidean_map * &pa)));
            completion += &pb * u * self.get_metric_weighted_column_vectors(&pa).transpose();
            flip_normal = Some(pa.column(pa.ncols() - 1).into_owned());
        }
        if na.ncols() > 0 {
            let v = nearest_orthogonal_matrix(&(nb.transpose() * (euclidean_map * &na)));
            completion -= &nb * v * self.get_metric_weighted_column_vectors(&na).transpose();
            if flip_normal.is_none() {
                flip_normal = Some(na.column(na.ncols() - 1).into_owned());
            }
        }
        Ok((Some(completion), flip_normal))
    }

    fn metric_orthonormal_complement(&self, frame: &Mat) -> Result<Option<(Mat, Mat)>> {
        let n = self.dimensions();
        let k = frame.ncols();
        if k == 0 || k >= n {
            return Ok(None);
        }
        let svd = mat::svd_full(&self.get_metric_weighted_column_vectors(frame).transpose());
        let s = &svd.s;
        if !(s[0] > 0.0) || !(s[k - 1] > self.tolerances().rank * s[0]) {
            return Ok(None);
        }
        let m = n - k;
        let complement = svd.vt.rows(k, n - k).transpose();
        let (evals, evecs) = mat::eigh(&self.get_metric_gram_matrix(&complement)?);
        let vectors = &complement * evecs;
        let max_abs = if m > 0 { evals.iter().fold(0.0f64, |a, x| a.max(x.abs())) } else { 0.0 };
        let mut pos = Vec::new();
        let mut neg = Vec::new();
        for i in 0..m {
            let lam = evals[i];
            if !(lam.abs() > self.tolerances().rank * 1.0f64.max(max_abs)) {
                return Ok(None);
            }
            let column = vectors.column(i) / lam.abs().sqrt();
            if lam > 0.0 {
                pos.push(column);
            } else {
                neg.push(column);
            }
        }
        Ok(Some((mat::column_stack(&pos, n), mat::column_stack(&neg, n))))
    }

    fn metric_reflection_matrix(&self, w: &Vector) -> Result<Mat> {
        let mw = self.get_metric_weighted_vector(w);
        Ok(mat::eye(self.dimensions()) - mat::outer(w, &mw) * (2.0 / self.inner_product(w, w)?))
    }

    fn nearest_definite_rotation(&self, x: &Mat) -> Result<Mat> {
        let n = self.dimensions();
        let sign = if self.is_positive_definite() { 1.0 } else { -1.0 };
        let lower = mat::cholesky(&(self.metric_matrix() * sign))?;
        let x_tilde = mat::solve(&lower, &(x.transpose() * &lower))?.transpose();
        let svd = mat::svd_full(&x_tilde);
        let mut correction = mat::eye(n);
        if mat::det(&(&svd.u * &svd.vt)) < 0.0 {
            correction[(n - 1, n - 1)] = -1.0;
        }
        let rotation_tilde = &svd.u * correction * &svd.vt;
        mat::solve(&lower.transpose(), &(rotation_tilde * lower.transpose()))
    }

    fn nearest_metric_isometry_by_newton(&self, x: &Mat) -> Option<Mat> {
        let max_iterations = 30;
        let n = self.dimensions();
        let metric = self.metric_matrix();
        let metric_inverse = self.metric_matrix_inverse();
        let mut q = x.clone();
        let mut previous_difference = f64::INFINITY;
        let mut scaling_active = true;
        for iteration in 0..max_iterations {
            if !mat::all_finite(&q) {
                return None;
            }
            let lu = mat::Lu::new(&q);
            let pivots: Vec<f64> = lu.u_diag().iter().map(|x| x.abs()).collect();
            if !pivots.iter().all(|&p| p > 0.0 && p.is_finite()) {
                return None;
            }
            let log_abs_det: f64 = pivots.iter().map(|p| p.ln()).sum();
            let q_inverse = lu.solve(&mat::eye(n)).ok()?;
            let q_norm = mat::l1_norm(&q);
            let q_inverse_norm = mat::l1_norm(&q_inverse);
            if !q_inverse_norm.is_finite() || q_norm * q_inverse_norm > 1.0 / MACHINE_EPSILON {
                return None;
            }
            let adjoint_inverse = metric_inverse * (q_inverse.transpose() * metric);
            let mut mu = 1.0;
            if scaling_active {
                mu = (-log_abs_det / n as f64).exp();
                if !mu.is_finite() || (mu - 1.0).abs() <= self.tolerances().equivalence {
                    mu = 1.0;
                    scaling_active = false;
                }
            }
            let nxt = (&q * mu + adjoint_inverse * (1.0 / mu)) * 0.5;
            let difference = mat::fro(&(&nxt - &q));
            if !difference.is_finite() {
                return None;
            }
            if difference <= self.tolerances().convergence * 1.0f64.max(mat::fro(&nxt)) {
                return Some(nxt);
            }
            if difference >= previous_difference && iteration > 5 {
                return if self.is_metric_isometry(&nxt) { Some(nxt) } else { None };
            }
            previous_difference = difference;
            q = nxt;
        }
        if self.is_metric_isometry(&q) {
            Some(q)
        } else {
            None
        }
    }

    // ============================================================ similitude factories
    pub fn similitude(&self, normals: &Mat, scaling_factor: f64) -> Result<Similitude> {
        Similitude::new(self, normals, scaling_factor)
    }
    pub fn identity_similitude(&self, scaling_factor: f64) -> Result<Similitude> {
        self.similitude(&Mat::zeros(self.dimensions(), 0), scaling_factor)
    }

    fn from_grassmann_similitude(&self, s: &Similitude) -> Result<Similitude> {
        self.similitude(s.reflection_vectors_matrix(), s.scaling_factor())
    }

    /// Canonical `similitude_from_isometry_core` (no isometry check).
    pub fn similitude_from_isometry_core(&self, isometry: &Mat, scale: f64) -> Result<Similitude> {
        let eta: Vec<f64> = match self.kind() {
            Kind::Canonical(c) => c.eta.iter().copied().collect(),
            _ => vec![1.0; self.dimensions()],
        };
        // The similitude constructor of a canonical space rejects normals that are null to its tolerance.
        let null_tolerance = if matches!(self.kind(), Kind::Canonical(_)) { self.tolerances().zero } else { 0.0 };
        let refl = reflections::factorize_isometry_into_reflections(isometry, &eta, self.dimensions(), null_tolerance)?;
        if refl.is_empty() {
            return self.identity_similitude(scale);
        }
        self.similitude(&mat::column_stack(&refl, self.dimensions()), scale)
    }

    fn from_base_similitude(&self, canon: &Similitude) -> Result<Similitude> {
        let normals = canon.reflection_vectors_matrix();
        if normals.ncols() == 0 {
            return self.identity_similitude(canon.scaling_factor());
        }
        self.similitude(&self.map_column_vectors_from_base_space(normals), canon.scaling_factor())
    }

    /// Similitude `s·A` of a metric isometry A, with the smallest number of reflections (see `kernels::reflections`).
    pub fn similitude_from_isometry_matrix(&self, a: &Mat, scaling_factor: f64) -> Result<Similitude> {
        let n = self.dimensions();
        if a.shape() != (n, n) {
            return value_err("Matrix must be square and match the metric space dimensions.");
        }
        if !scaling_factor.is_finite() {
            return value_err("Scaling factor must be finite.");
        }
        match self.kind() {
            Kind::Grassmann => {
                if !self.is_isometry(a) {
                    return value_err("Matrix must be orthogonal to decompose into Grassmann reflections.");
                }
                self.similitude_from_isometry_core(a, scaling_factor)
            }
            Kind::Euclidean => self.from_grassmann_similitude(&self.base_grassmann_space().similitude_from_isometry_matrix(a, scaling_factor)?),
            Kind::Canonical(_) => {
                if !self.is_metric_isometry(a) {
                    return value_err("Matrix is not a metric isometry of this space.");
                }
                self.similitude_from_isometry_core(a, scaling_factor)
            }
            Kind::Sylvester(s) => {
                if !self.is_metric_isometry(a) {
                    return value_err("Matrix is not a metric isometry of this space.");
                }
                self.from_base_similitude(&s.base.similitude_from_isometry_core(&self.map_operator_to_base_space(a), scaling_factor)?)
            }
            Kind::Witt(w) => {
                if !self.is_metric_isometry(a) {
                    return value_err("Matrix is not a metric isometry of this space.");
                }
                self.from_base_similitude(&w.canonical.similitude_from_isometry_core(&self.map_operator_to_base_space(a), scaling_factor)?)
            }
        }
    }

    pub fn similitude_from_similarity_matrix(&self, a: &Mat) -> Result<Similitude> {
        let n = self.dimensions();
        if a.shape() != (n, n) {
            return value_err("Matrix must be square and match the space dimensions.");
        }
        let s2 = self.estimate_similarity_scale_squared(a)?;
        if !s2.is_finite() || !(s2 > 0.0) {
            return value_err("Matrix is not a similarity of this metric (s² is not positive).");
        }
        let s = s2.sqrt();
        let iso = if s == 1.0 { a.clone() } else { a / s };
        self.similitude_from_isometry_matrix(&iso, s)
    }

    /// Grassmann `similitude_from_skew_planes`.
    pub fn similitude_from_skew_planes(&self, planes: &[la::SkewPlane], scale: f64) -> Result<Similitude> {
        let mut cols = Vec::new();
        for p in planes {
            if !p.w.is_finite() {
                return value_err("Plane weight must be finite.");
            }
            let (s, c) = ((0.25 * p.w).sin(), (0.25 * p.w).cos());
            cols.push(&p.u1 * c - &p.u2 * s);
            cols.push(&p.u1 * c + &p.u2 * s);
        }
        self.similitude(&mat::column_stack(&cols, self.dimensions()), scale)
    }

    pub fn similitude_from_bivector_coefficients_matrix(&self, c0: &Mat) -> Result<Similitude> {
        let dim = self.dimensions();
        if c0.shape() != (dim, dim) {
            return value_err("Bivector matrix must match the space dimensions.");
        }
        match self.kind() {
            Kind::Grassmann => self.similitude_from_bivector_matrix(c0),
            Kind::Euclidean => self.from_grassmann_similitude(&self.base_grassmann_space().similitude_from_bivector_matrix(c0)?),
            _ => {
                if !U::is_near_skew_symmetric(c0, self.tolerances().zero) {
                    return value_err("Input matrix is not skew-symmetric");
                }
                let c = la::enforce_skew_symmetry(c0);
                let generator = self.bivector_isometry_generator_from_coefficients_matrix(&c)?;
                match self.kind() {
                    Kind::Canonical(_) => self.similitude_from_isometry_core(&self.exp_of_generator_core(&generator)?, 1.0),
                    Kind::Sylvester(s) => {
                        let rotor = s.base.exp_of_generator_core(&self.map_operator_to_base_space(&generator))?;
                        self.from_base_similitude(&s.base.similitude_from_isometry_core(&rotor, 1.0)?)
                    }
                    Kind::Witt(w) => {
                        let rotor = w.canonical.exp_of_generator_core(&self.map_operator_to_base_space(&generator))?;
                        self.from_base_similitude(&w.canonical.similitude_from_isometry_core(&rotor, 1.0)?)
                    }
                    _ => unreachable!(),
                }
            }
        }
    }

    pub fn similitude_from_bivector_isometry_generator_matrix(&self, l: &Mat) -> Result<Similitude> {
        let dim = self.dimensions();
        match self.kind() {
            Kind::Grassmann => self.similitude_from_bivector_matrix(l),
            Kind::Euclidean => self.from_grassmann_similitude(&self.base_grassmann_space().similitude_from_bivector_matrix(l)?),
            _ => {
                if l.shape() != (dim, dim) {
                    return value_err("Matrix must be square and match the metric space dimensions.");
                }
                if !self.is_metric_skew_symmetric(l) {
                    return value_err("Matrix is not a bivector isometry generator (metric skew-symmetric) of this space.");
                }
                match self.kind() {
                    Kind::Canonical(_) => self.similitude_from_isometry_core(&self.exp_of_generator_core(l)?, 1.0),
                    Kind::Sylvester(s) => {
                        let rotor = s.base.exp_of_generator_core(&self.map_operator_to_base_space(l))?;
                        self.from_base_similitude(&s.base.similitude_from_isometry_core(&rotor, 1.0)?)
                    }
                    Kind::Witt(w) => {
                        let rotor = w.canonical.exp_of_generator_core(&self.map_operator_to_base_space(l))?;
                        self.from_base_similitude(&w.canonical.similitude_from_isometry_core(&rotor, 1.0)?)
                    }
                    _ => unreachable!(),
                }
            }
        }
    }

    /// Grassmann `similitude_from_bivector_matrix`; quadratic spaces route to the generator form.
    pub fn similitude_from_bivector_matrix(&self, b: &Mat) -> Result<Similitude> {
        if !self.is_grassmann() {
            return self.similitude_from_bivector_isometry_generator_matrix(b);
        }
        let n = self.dimensions();
        if b.shape() != (n, n) {
            return value_err("Bivector matrix must match the space dimensions.");
        }
        if !U::is_near_skew_symmetric(b, self.tolerances().zero) {
            return value_err("Not a valid skew-symmetric matrix.");
        }
        let rotor = la::exp_of_skew_symmetric(&la::enforce_skew_symmetry(b))?;
        self.similitude_from_isometry_core(&rotor, 1.0)
    }

    /// `similitude_from_bivector(bivector_object, s)`.
    pub fn similitude_from_bivector(&self, b: &Bivector, scaling_factor: f64) -> Result<Similitude> {
        if !scaling_factor.is_finite() {
            return value_err("Scaling factor must be finite.");
        }
        if !self.is_same_metric(b.base_space()) {
            return value_err("Bivector must belong to the same metric space.");
        }
        if self.is_grassmann() {
            return self.similitude_from_skew_planes(&b.canonical_plane_list()?, scaling_factor);
        }
        let s = self.similitude_from_bivector_coefficients_matrix(b.coefficients_matrix())?;
        if scaling_factor == 1.0 {
            Ok(s)
        } else {
            s.with_scaling_factor(scaling_factor)
        }
    }

    /// `similitude_from_bivector(two_blade_subspace, s)`.
    pub fn similitude_from_blade(&self, blade: &Subspace, scaling_factor: f64) -> Result<Similitude> {
        if blade.subspace_dimensions() != 2 {
            return runtime_err("Bivector must have exactly grade 2.");
        }
        if !scaling_factor.is_finite() {
            return value_err("Scaling factor must be finite.");
        }
        let w = blade.weight();
        if !w.is_finite() {
            return value_err("Bivector weight must be finite.");
        }
        if w == 0.0 {
            return self.identity_similitude(scaling_factor);
        }
        let basis = blade.basis_matrix();
        if self.is_grassmann() {
            let mut e1 = basis.column(0).into_owned();
            let mut e2 = basis.column(1).into_owned();
            let un = U::safe_norm(&e1);
            if !(un > 0.0) {
                return self.identity_similitude(scaling_factor);
            }
            e1 /= un;
            for _ in 0..2 {
                let d = U::dot(&e1, &e2);
                e2 -= &e1 * d;
            }
            let vn = U::safe_norm(&e2);
            if !(vn > 0.0) {
                return self.identity_similitude(scaling_factor);
            }
            e2 /= vn;
            let angle = w * un * vn;
            if !angle.is_finite() {
                return Err(NugaError::Overflow("exp of the bivector overflows double precision.".into()));
            }
            let (s, c) = ((0.25 * angle).sin(), (0.25 * angle).cos());
            let normals = mat::column_stack(&[&e1 * c - &e2 * s, &e1 * c + &e2 * s], self.dimensions());
            return self.similitude(&normals, scaling_factor);
        }
        let u = basis.column(0).into_owned();
        let v = basis.column(1).into_owned();
        let g11 = self.inner_product(&u, &u)?;
        let g12 = self.inner_product(&u, &v)?;
        let g22 = self.inner_product(&v, &v)?;
        let euclidean_scale = U::dot(&u, &u) + U::dot(&v, &v);
        let plane = PlaneExponential::analyze(g11, g12, g22, euclidean_scale, self.metric_entry_scale(), w)?;
        match plane.kind {
            PlaneExponentialKind::Identity => self.identity_similitude(scaling_factor),
            PlaneExponentialKind::ReflectionPair => {
                let normals = mat::column_stack(&[&u * plane.n1u + &v * plane.n1v, &u * plane.n2u + &v * plane.n2v], self.dimensions());
                self.similitude(&normals, scaling_factor)
            }
            PlaneExponentialKind::ClosedForm => {
                let rotor = self.plane_exponential_matrix(&u, &v, g11, g12, g22, w, plane.f1, plane.f2);
                self.similitude_from_isometry_matrix(&rotor, scaling_factor)
            }
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn plane_exponential_matrix(&self, u: &Vector, v: &Vector, g11: f64, g12: f64, g22: f64, weight: f64, f1: f64, f2: f64) -> Mat {
        let mu = self.get_metric_weighted_vector(u);
        let mv = self.get_metric_weighted_vector(v);
        let a1 = f1 * weight;
        let a2 = f2 * weight * weight;
        let p = &mv * a1 + (&mv * g12 - &mu * g22) * a2;
        let q = -&mu * a1 - (&mv * g11 - &mu * g12) * a2;
        mat::eye(self.dimensions()) + mat::outer(u, &p) + mat::outer(v, &q)
    }

    /// `rotation(plane, angle)`.
    pub fn rotation(&self, plane: &Subspace, angle: f64) -> Result<Similitude> {
        if plane.subspace_dimensions() != 2 {
            return value_err(format!("Rotation requires a grade-2 subspace (a plane). Received grade-{}.", plane.subspace_dimensions()));
        }
        if plane.space_dimensions() != self.dimensions() {
            return value_err("Plane space dimension must match ambient space dimension.");
        }
        match self.kind() {
            Kind::Grassmann => {
                let biv = self.subspace(plane.basis_matrix(), -angle, true)?;
                self.similitude_from_blade(&biv, 1.0)
            }
            Kind::Euclidean => {
                let g = self.base_grassmann_space();
                self.from_grassmann_similitude(&g.rotation(&plane.base_grassmann_subspace(), angle)?)
            }
            _ => crate::error::Result::Err(NugaError::NotImplemented("rotation is defined for Grassmann and Euclidean spaces".into())),
        }
    }
    fn compose_applied_in_order(&self, factors: &[Similitude]) -> Result<Similitude> {
        let mut scale = 1.0;
        let mut blocks: Vec<Mat> = Vec::new();
        for f in factors {
            scale *= f.scaling_factor();
            if f.reflection_vectors_matrix().ncols() > 0 {
                blocks.push(f.reflection_vectors_matrix().clone());
            }
        }
        if blocks.is_empty() {
            return self.identity_similitude(scale);
        }
        blocks.reverse();
        let refs: Vec<&Mat> = blocks.iter().collect();
        self.similitude(&mat::hstack(&refs, self.dimensions()), scale)
    }
    pub fn composite_rotation(&self, pairs: &[(Subspace, f64)]) -> Result<Similitude> {
        if pairs.is_empty() {
            return value_err("At least one (plane, angle) pair is required to construct a composite rotation.");
        }
        let mut factors = Vec::new();
        for (i, (plane, angle)) in pairs.iter().enumerate() {
            if plane.subspace_dimensions() != 2 {
                return value_err(format!("Plane at index {i} requires grade 2."));
            }
            factors.push(self.rotation(plane, *angle)?);
        }
        self.compose_applied_in_order(&factors)
    }
    pub fn reflection(&self, sub: &Subspace) -> Result<Similitude> {
        if sub.space_dimensions() != self.dimensions() {
            return value_err("Subspace dimension must match ambient space dimension.");
        }
        let n = self.dimensions();
        let k = sub.subspace_dimensions();
        if k == n {
            return self.similitude(&Mat::zeros(n, 0), 1.0);
        }
        if k == 0 {
            return self.similitude(&mat::eye(n), 1.0);
        }
        if self.is_grassmann() || self.is_euclidean() {
            let g = self.base_grassmann_space();
            let gs = g.subspace(sub.basis_matrix(), sub.weight(), true)?;
            return self.similitude(gs.ga_dual(1.0)?.basis_matrix(), 1.0);
        }
        crate::error::Result::Err(NugaError::NotImplemented("reflection is defined for Grassmann and Euclidean spaces".into()))
    }
    pub fn composite_reflection(&self, subs: &[Subspace]) -> Result<Similitude> {
        if subs.is_empty() {
            return value_err("At least one subspace is required to construct a composite reflection.");
        }
        let f: Result<Vec<Similitude>> = subs.iter().map(|s| self.reflection(s)).collect();
        self.compose_applied_in_order(&f?)
    }

    // ============================================================ bivector factories
    pub fn bivector(&self, c: &Mat) -> Result<Bivector> {
        Bivector::new(self, c)
    }
    pub fn bivector_from_coefficients_matrix(&self, c: &Mat) -> Result<Bivector> {
        Bivector::new(self, c)
    }
    pub fn bivector_from_isometry_generator_matrix(&self, l: &Mat) -> Result<Bivector> {
        self.bivector(&self.bivector_coefficients_from_isometry_generator_matrix(l)?)
    }
    pub fn bivector_from_rotor_matrix(&self, rotor: &Mat) -> Result<Bivector> {
        if self.is_grassmann() {
            return self.bivector(&self.bivector_matrix_from_rotor_matrix(rotor)?);
        }
        self.bivector(&self.bivector_coefficients_matrix_from_rotor_matrix(rotor)?)
    }
    pub fn bivector_from_rotor_similitude(&self, s: &Similitude) -> Result<Bivector> {
        if !s.is_proper_rotation() {
            return value_err("Similitude must be a proper rotation to be mapped to a bivector.");
        }
        let g = s.get_logarithm_matrix()?;
        if self.is_grassmann() {
            return self.bivector(&g);
        }
        self.bivector(&self.bivector_coefficients_from_isometry_generator_matrix(&g)?)
    }
    pub fn zero_bivector(&self) -> Result<Bivector> {
        let n = self.dimensions();
        self.bivector(&Mat::zeros(n, n))
    }
    pub fn bivector_from_outer_product(&self, a: &Vector, b: &Vector) -> Result<Bivector> {
        let n = self.dimensions();
        if a.len() != n || b.len() != n {
            return value_err("Vector dimensions must match the space dimensions.");
        }
        self.bivector(&(mat::outer(a, b) - mat::outer(b, a)))
    }
    pub fn bivector_from_subspace(&self, s: &Subspace) -> Result<Bivector> {
        if s.subspace_dimensions() != 2 {
            return value_err("Subspace must be exactly grade 2 (a 2-blade) to be converted to a bivector.");
        }
        let u = s.basis_matrix().column(0).into_owned();
        let v = s.basis_matrix().column(1).into_owned();
        self.bivector(&((mat::outer(&u, &v) - mat::outer(&v, &u)) * s.weight()))
    }
    pub fn bivector_from_subspace_sum(&self, blades: &[Subspace]) -> Result<Bivector> {
        let n = self.dimensions();
        let mut total = Mat::zeros(n, n);
        for b in blades {
            total += self.bivector_from_subspace(b)?.coefficients_matrix();
        }
        self.bivector(&total)
    }

    // ============================================================ random generators
    pub fn random_bivector_matrix(&self, rng: &mut Rng, lo: f64, hi: f64) -> Result<Mat> {
        self.random_bivector_isometry_generator_matrix(rng, lo, hi)
    }
    pub fn random_bivector_isometry_generator_matrix(&self, rng: &mut Rng, lo: f64, hi: f64) -> Result<Mat> {
        let n = self.dimensions();
        match self.kind() {
            Kind::Grassmann | Kind::Euclidean => Ok(la::random_skew_matrix(rng, n, lo, hi)),
            Kind::Canonical(_) => self.bivector_isometry_generator_from_coefficients_matrix(&la::random_skew_matrix(rng, n, lo, hi)),
            Kind::Sylvester(s) => Ok(self.map_operator_from_base_space(&s.base.random_bivector_isometry_generator_matrix(rng, lo, hi)?)),
            Kind::Witt(_) => Ok(self.right_multiply_by_metric(&la::random_skew_matrix(rng, n, lo, hi))),
        }
    }
    pub fn random_orthonormal_matrix(&self, rng: &mut Rng) -> Result<Mat> {
        let n = self.dimensions();
        match self.kind() {
            Kind::Grassmann | Kind::Euclidean => random_metric_orthogonal_matrix(rng, &Vector::from_element(n, 1.0)),
            Kind::Canonical(c) => random_metric_orthogonal_matrix(rng, &c.eta),
            Kind::Sylvester(s) => Ok(self.map_operator_from_base_space(&s.base.random_orthonormal_matrix(rng)?)),
            Kind::Witt(w) => Ok(self.map_operator_from_base_space(&w.canonical.random_orthonormal_matrix(rng)?)),
        }
    }
    pub fn random_bivector(&self, rng: &mut Rng, lo: f64, hi: f64) -> Result<Bivector> {
        self.bivector(&la::random_skew_matrix(rng, self.dimensions(), lo, hi))
    }
    pub fn random_scalar(&self, rng: &mut Rng, lo: f64, hi: f64) -> Result<Subspace> {
        self.scalar(rng.uniform(lo, hi))
    }
    pub fn random_vector(&self, rng: &mut Rng, lo: f64, hi: f64) -> Result<Subspace> {
        let w = rng.uniform(lo, hi);
        self.vector(&la::random_vector(rng, self.dimensions(), w), 1.0)
    }
    pub fn random_bivector_subspace(&self, rng: &mut Rng, lo: f64, hi: f64) -> Result<Subspace> {
        let w = rng.uniform(lo, hi);
        self.subspace(&la::random_orthogonal_matrix(rng, self.dimensions(), Some(2)), w, true)
    }
    pub fn random_hyperplane(&self, rng: &mut Rng, lo: f64, hi: f64) -> Result<Subspace> {
        let w = rng.uniform(lo, hi);
        self.hyperplane_from_normal(&la::random_vector(rng, self.dimensions(), 1.0), w)
    }
    pub fn random_subspace(&self, grade: usize, rng: &mut Rng, lo: f64, hi: f64) -> Result<Subspace> {
        if grade > self.dimensions() {
            return value_err("grade out of range");
        }
        let w = rng.uniform(lo, hi);
        match grade {
            0 => self.scalar(w),
            1 => self.vector(&la::random_vector(rng, self.dimensions(), w), 1.0),
            _ => self.subspace(&la::random_orthogonal_matrix(rng, self.dimensions(), Some(grade)), w, true),
        }
    }
    pub fn random_similitude(&self, rng: &mut Rng, k: usize, scale: f64) -> Result<Similitude> {
        let dim = self.dimensions();
        if k < 1 || k > dim {
            return value_err("k must be between 1 and the space dimensions.");
        }
        if self.is_grassmann() {
            let mut normals = Mat::zeros(dim, k);
            for i in 0..k {
                let mut accepted = false;
                for _ in 0..RANDOM_NORMAL_MAX_DRAWS {
                    let mut v = Vector::from_iterator(dim, (0..dim).map(|_| rng.random() * 2.0 - 1.0));
                    let n0 = U::safe_norm(&v);
                    if !(n0 > 0.0) {
                        continue;
                    }
                    for _ in 0..2 {
                        for p in 0..i {
                            let np = normals.column(p).into_owned();
                            let d = U::dot(&v, &np);
                            v -= np * d;
                        }
                    }
                    let nv = U::safe_norm(&v);
                    if !(nv > RANDOM_NORMAL_RETAINED_FRACTION * n0) {
                        continue;
                    }
                    normals.set_column(i, &(v / nv));
                    accepted = true;
                    break;
                }
                if !accepted {
                    return runtime_err("Failed to generate well-conditioned, mutually orthogonal normals.");
                }
            }
            return self.similitude(&normals, scale);
        }
        let rank = self.metric_rank();
        if k > rank {
            return value_err(format!("A metric of rank {rank} has at most {rank} mutually orthogonal non-null vectors (k = {k})."));
        }
        for _ in 0..RANDOM_SIMILITUDE_MAX_RESTARTS {
            if let Some(normals) = self.try_random_orthogonal_normals(rng, k)? {
                return self.similitude(&normals, scale);
            }
        }
        runtime_err("Failed to generate well-conditioned, mutually metric-orthogonal non-null normals.")
    }
    fn try_random_orthogonal_normals(&self, rng: &mut Rng, k: usize) -> Result<Option<Mat>> {
        let dim = self.dimensions();
        let mut normals = Mat::zeros(dim, k);
        let mut norm_sqs = vec![0.0; k];
        for i in 0..k {
            let mut valid = false;
            for _ in 0..RANDOM_NORMAL_MAX_DRAWS {
                let mut v = Vector::from_iterator(dim, (0..dim).map(|_| rng.random() * 2.0 - 1.0));
                for _ in 0..2 {
                    for j in 0..i {
                        let vj = normals.column(j).into_owned();
                        let tau = self.inner_product(&v, &vj)? / norm_sqs[j];
                        v -= vj * tau;
                    }
                }
                let sq_norm = self.norm_squared(&v)?;
                let en = U::dot(&v, &v).sqrt();
                let wn = self.get_metric_weighted_vector(&v).norm();
                if !(en > 0.0) || !(sq_norm.abs() > RANDOM_NORMAL_CONDITIONING_RATIO * en * wn) {
                    continue;
                }
                let col = v * (1.0 / sq_norm.abs().sqrt());
                norm_sqs[i] = self.norm_squared(&col)?;
                normals.set_column(i, &col);
                valid = true;
                break;
            }
            if !valid {
                return Ok(None);
            }
        }
        Ok(Some(normals))
    }
    pub fn random_similitude_with_log(&self, rng: &mut Rng, reflection_count: usize, scaling_factor: f64) -> Result<Similitude> {
        if reflection_count % 2 == 1 {
            return value_err("Reflection count must be even to guarantee a proper rotation.");
        }
        if scaling_factor <= 0.0 {
            return value_err("Scaling factor must be strictly positive to ensure a real logarithm.");
        }
        let n = self.dimensions();
        let mut normals = Mat::zeros(n, reflection_count);
        for j in 0..reflection_count {
            loop {
                let v = Vector::from_iterator(n, (0..n).map(|_| rng.random() * 2.0 - 1.0));
                let nsq = v.dot(&v);
                if nsq > self.tolerances().geometric {
                    normals.set_column(j, &(v / nsq.sqrt()));
                    break;
                }
            }
        }
        self.similitude(&normals, scaling_factor)
    }

    // ============================================================ affine helpers (Grassmann / Euclidean)
    pub fn subspace_from_points(&self, points: &[Vector], subspace_dimension: usize, weight: f64) -> Result<Subspace> {
        let data = mat::column_stack(points, points.first().map(|p| p.len()).unwrap_or(self.dimensions()));
        let svd = mat::svd_full(&data);
        if subspace_dimension > svd.u.ncols() {
            return value_err("Requested dimension exceeds data rank/dimension.");
        }
        self.subspace(&svd.u.columns(0, subspace_dimension).into_owned(), weight, true)
    }
    pub fn get_affine_flat_attitude_center(&self, points: &[Vector]) -> Result<(Subspace, Vector)> {
        if points.is_empty() {
            return value_err("Point set cannot be empty.");
        }
        if points.len() == 1 {
            return Ok((self.scalar(1.0)?, points[0].clone()));
        }
        let mut center = Vector::zeros(points[0].len());
        for p in points {
            center += p;
        }
        center /= points.len() as f64;
        let centered: Vec<Vector> = points.iter().map(|p| p - &center).collect();
        let sub = Subspace::from_vectors(self, &centered, 1.0, false)?;
        Ok((sub, center))
    }
    pub fn get_affine_flat_normal_distance(&self, points: &[Vector]) -> Result<(Subspace, f64)> {
        let (sub, center) = self.get_affine_flat_attitude_center(points)?;
        let normal = sub.ga_dual(1.0)?;
        let dv = normal.project_vector(&center)?;
        let mut dist = dv.norm();
        if dist > self.tolerances().zero && normal.subspace_dimensions() > 0 && dv.dot(&normal.basis_matrix().column(0)) < 0.0 {
            dist = -dist;
        }
        Ok((normal, dist))
    }
    pub fn get_subspace_sphere(&self, points: &[Vector]) -> Result<(Subspace, Vector, f64)> {
        if points.is_empty() {
            return value_err("Point set cannot be empty.");
        }
        let m = points.len() - 1;
        if m == 0 {
            return Ok((self.scalar(1.0)?, points[0].clone(), 0.0));
        }
        let p0 = &points[0];
        let xs: Vec<Vector> = points[1..].iter().map(|p| p - p0).collect();
        let n = p0.len();
        let a = Mat::from_fn(m, n, |i, j| 2.0 * xs[i][j]);
        let b = Vector::from_iterator(m, xs.iter().map(|x| x.dot(x)));
        let c_local = mat::pinv_default(&a) * b;
        let radius = c_local.norm();
        Ok((Subspace::from_vectors(self, &xs, 1.0, false)?, c_local + p0, radius))
    }

    pub fn to_ga_text(&self, v: &Vector) -> Result<String> {
        Ok(self.vector(v, 1.0)?.to_ga_text(None))
    }
}
