//! Port of `nuga/similitudes/*`: a similitude stored as an ordered product of reflections
//! (hyperplane normals) times a scaling factor. One [`Similitude`] type covers the
//! Grassmann and quadratic families.
use crate::bivectors::Bivector;
use crate::error::{runtime_err, value_err, NugaError, Result};
use crate::kernels::accuracy as A;
use crate::kernels::utils as U;
use crate::mat::{self, Mat, Vector};
use crate::spaces::{factories::Eigenspace, Space};
use crate::subspaces::Subspace;
use std::sync::Arc;

/// `math.frexp(m)[1] - 1` for finite positive `m`.
fn frexp_exp_minus_one(m: f64) -> i32 {
    let bits = m.to_bits();
    let exp = ((bits >> 52) & 0x7ff) as i32;
    if exp == 0 {
        // subnormal
        let lz = (bits & ((1u64 << 52) - 1)).leading_zeros() as i32 - 12;
        -1022 - lz - 1
    } else {
        exp - 1023
    }
}

fn ldexp(x: f64, e: i32) -> f64 {
    // exact power-of-two scaling, split to avoid overflow of 2^e.
    let mut x = x;
    let mut e = e;
    while e > 1000 {
        x *= 2f64.powi(1000);
        e -= 1000;
    }
    while e < -1000 {
        x *= 2f64.powi(-1000);
        e += 1000;
    }
    x * 2f64.powi(e)
}

fn scale_unit(normals: &Mat) -> Result<Mat> {
    let mut unit = normals.clone();
    for r in 0..normals.ncols() {
        let col = normals.column(r);
        let m = col.iter().map(|x| x.abs()).fold(0.0, f64::max);
        if !(m > 0.0) {
            return runtime_err(format!("Normal vector at index {r} is zero. Reflections along zero vectors are undefined."));
        }
        let e = frexp_exp_minus_one(m);
        for i in 0..normals.nrows() {
            unit[(i, r)] = ldexp(normals[(i, r)], -e);
        }
    }
    Ok(unit)
}

pub struct SimilitudeInner {
    space: Space,
    normals: Mat,
    scale: f64,
    unit: Mat,
    conormals: Mat,
    norms_sq: Vec<f64>,
}

/// `s · n_1 n_2 … n_k` acting by successive hyperplane reflections.
#[derive(Clone)]
pub struct Similitude(Arc<SimilitudeInner>);

impl std::fmt::Debug for Similitude {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "Similitude(n={}, reflections={}, scale={})", self.space_dimensions(), self.count(), self.0.scale)
    }
}

impl Similitude {
    pub fn new(space: &Space, normal_vectors: &Mat, scaling_factor: f64) -> Result<Similitude> {
        if !scaling_factor.is_finite() {
            return value_err("Scaling factor must be finite.");
        }
        let n = space.dimensions();
        let m = if normal_vectors.len() == 0 { Mat::zeros(n, normal_vectors.ncols()) } else { normal_vectors.clone() };
        if m.nrows() != n {
            return value_err(format!("Normal vectors matrix has {} rows but the space has {} dimensions.", m.nrows(), n));
        }
        let k = m.ncols();
        if space.is_grassmann() {
            if !mat::all_finite(&m) {
                return runtime_err("Normal vector contains NaN/Infinity.");
            }
            let unit = scale_unit(&m)?;
            let norms_sq = (0..k).map(|r| A::compensated_dot(unit.column(r).as_slice(), unit.column(r).as_slice())).collect();
            return Ok(Similitude(Arc::new(SimilitudeInner { space: space.clone(), normals: m, scale: scaling_factor, conormals: unit.clone(), unit, norms_sq })));
        }
        // validate_and_weight_normals
        if let Some(bad) = (0..k).find(|&r| !m.column(r).iter().all(|x| x.is_finite())) {
            return runtime_err(format!("Normal vector at index {bad} contains NaN/Infinity."));
        }
        let unit = if n == 0 { m.clone() } else { scale_unit(&m)? };
        let co = if k == 0 || space.is_euclidean() { unit.clone() } else { space.get_metric_weighted_column_vectors(&unit) };
        let mu = space.metric_entry_scale();
        let zero = space.tolerances().zero;
        let mut norms_sq = Vec::with_capacity(k);
        for r in 0..k {
            let u = unit.column(r).into_owned();
            let ns = A::compensated_dot(u.as_slice(), co.column(r).as_slice());
            let en = U::safe_norm(&u);
            if !ns.is_finite() || !(ns.abs() / en / en > zero * mu) {
                return runtime_err(format!("Normal vector at index {r} is null/light-like or zero. Reflections along null vectors are undefined."));
            }
            norms_sq.push(ns);
        }
        Ok(Similitude(Arc::new(SimilitudeInner { space: space.clone(), normals: m, scale: scaling_factor, unit, conormals: co, norms_sq })))
    }

    fn is_quadratic(&self) -> bool {
        !self.0.space.is_grassmann()
    }
    pub fn base_space(&self) -> &Space {
        &self.0.space
    }
    pub fn space(&self) -> &Space {
        &self.0.space
    }
    pub fn reflection_vectors_matrix(&self) -> &Mat {
        &self.0.normals
    }
    pub fn scaling_factor(&self) -> f64 {
        self.0.scale
    }
    pub fn space_dimensions(&self) -> usize {
        self.0.normals.nrows()
    }
    pub fn count(&self) -> usize {
        self.0.normals.ncols()
    }
    pub fn len(&self) -> usize {
        self.count()
    }
    pub fn is_empty(&self) -> bool {
        self.count() == 0
    }
    pub fn norms_squared(&self) -> &[f64] {
        &self.0.norms_sq
    }
    pub fn is_proper_rotation(&self) -> bool {
        self.count() % 2 == 0
    }
    fn check_same(&self, other: &Space, msg: &str) -> Result<()> {
        if !self.0.space.is_same_metric(other) {
            return value_err(msg.to_string());
        }
        Ok(())
    }

    fn map_columns(&self, m: &Mat, scale: f64) -> Mat {
        A::map_columns(m, &self.0.unit, &self.0.conormals, &self.0.norms_sq, scale)
    }
    pub fn get_reflection_vectors_matrix(&self) -> Mat {
        self.0.normals.clone()
    }
    pub fn get_reflection_vector(&self, i: usize) -> Vector {
        self.0.normals.column(i).into_owned()
    }
    pub fn map_vector(&self, v: &Vector) -> Result<Vector> {
        U::check_len(v, self.space_dimensions())?;
        Ok(A::apply_versor_in_place(v, &self.0.unit, &self.0.conormals, &self.0.norms_sq, self.0.scale))
    }
    pub fn map_column_vectors(&self, m: &Mat) -> Result<Mat> {
        mat::check_shape(m, Some(self.space_dimensions()), None)?;
        Ok(self.map_columns(m, self.0.scale))
    }
    pub fn get_isometry_matrix(&self) -> Mat {
        self.map_columns(&mat::eye(self.space_dimensions()), 1.0)
    }
    pub fn get_similarity_matrix(&self) -> Result<Mat> {
        let r = self.get_isometry_matrix();
        Ok(if self.0.scale == 1.0 { r } else { r * self.0.scale })
    }
    pub fn count_negative_norm_reflections(&self) -> usize {
        self.0.norms_sq.iter().filter(|&&x| x < 0.0).count()
    }
    pub fn is_in_identity_component(&self) -> bool {
        if self.is_quadratic() {
            self.count() % 2 == 0 && self.count_negative_norm_reflections() % 2 == 0
        } else {
            self.count() % 2 == 0
        }
    }
    pub fn is_scaled_rotation(&self) -> bool {
        self.0.scale > 0.0 && self.0.scale.is_finite() && self.is_in_identity_component()
    }
    pub fn is_rotation(&self) -> bool {
        (self.0.scale - 1.0).abs() <= self.0.space.tolerances().zero && self.is_scaled_rotation()
    }
    pub fn has_bivector_logarithm(&self) -> bool {
        if !self.is_scaled_rotation() {
            return false;
        }
        if !self.is_quadratic() {
            return true;
        }
        let sp = &self.0.space;
        if sp.is_positive_definite() || sp.is_negative_definite() {
            return self.is_in_identity_component() && mat::det(&self.get_isometry_matrix()) > 0.0;
        }
        let rotor = self.get_isometry_matrix();
        let Ok(log) = self.get_logarithm_matrix() else { return false };
        let Ok(back) = sp.exp_of_isometry_generator_core(&log) else { return false };
        let scale = rotor.norm().max(1.0);
        (back - &rotor).norm() <= sp.tolerances().geometric * scale
    }
    pub fn get_primary_rotation_angle(&self) -> f64 {
        if self.count() % 2 == 1 {
            return f64::NAN;
        }
        let n = self.space_dimensions();
        if n <= 1 {
            return 0.0;
        }
        if n <= 3 {
            let r = self.get_isometry_matrix();
            if n == 2 {
                return (0.5 * (r[(1, 0)] - r[(0, 1)])).atan2(0.5 * (r[(0, 0)] + r[(1, 1)])).abs();
            }
            let sx = r[(2, 1)] - r[(1, 2)];
            let sy = r[(0, 2)] - r[(2, 0)];
            let sz = r[(1, 0)] - r[(0, 1)];
            let s = 0.5 * (sx * sx + sy * sy + sz * sz).sqrt();
            let c = 0.5 * (r[(0, 0)] + r[(1, 1)] + r[(2, 2)] - 1.0);
            return s.atan2(c);
        }
        match self.get_logarithm_matrix() {
            Ok(b) => mat::singular_values(&b)[0],
            Err(NugaError::Runtime(_)) | Err(NugaError::Value(_)) => std::f64::consts::PI,
            Err(_) => std::f64::consts::PI,
        }
    }
    pub fn get_logarithm_matrix(&self) -> Result<Mat> {
        if !self.is_scaled_rotation() {
            return runtime_err("A real bivector logarithm needs a positive scaling factor and a transformation in the identity component.");
        }
        if self.is_quadratic() {
            self.0.space.bivector_isometry_generator_matrix_from_rotor_matrix(&self.get_isometry_matrix())
        } else {
            self.0.space.bivector_matrix_from_rotor_matrix(&self.get_isometry_matrix())
        }
    }
    pub fn get_logarithm_bivector(&self) -> Result<Bivector> {
        if self.is_quadratic() {
            self.0.space.bivector_from_isometry_generator_matrix(&self.get_logarithm_matrix()?)
        } else {
            self.0.space.bivector(&self.get_logarithm_matrix()?)
        }
    }
    pub fn get_reflection_hyperplane(&self, index: usize) -> Result<Subspace> {
        self.0.space.subspace(&mat::col_range(&self.0.normals, index, index + 1), 1.0, false)?.ga_undual(1.0)
    }
    pub fn get_reflection_hyperplanes(&self) -> Result<Vec<Subspace>> {
        (0..self.count()).map(|i| self.get_reflection_hyperplane(i)).collect()
    }
    pub fn normalize_reflections(&self) -> Result<Similitude> {
        let d = Vector::from_iterator(self.count(), self.0.norms_sq.iter().map(|x| 1.0 / x.abs().sqrt()));
        self.0.space.similitude(&mat::scale_cols(&self.0.unit, &d), self.0.scale)
    }
    pub fn reflect_in_hyperplane(&self, normal: &Vector) -> Result<Similitude> {
        if normal.len() != self.space_dimensions() {
            return value_err("Normal vector dimension must match the space dimension.");
        }
        let refl = self.0.space.similitude(&Mat::from_column_slice(normal.len(), 1, normal.as_slice()), 1.0)?;
        self.0.space.similitude(&refl.map_columns(&self.0.normals, 1.0), self.0.scale)
    }
    pub fn reflect_in_subspace(&self, sub: &Subspace) -> Result<Similitude> {
        self.check_same(sub.base_space(), "Subspace must belong to the same metric space.")?;
        let k = sub.subspace_dimensions();
        if k == 0 || k == self.space_dimensions() {
            return self.0.space.similitude(&self.0.normals, self.0.scale);
        }
        if sub.is_null() {
            return runtime_err("Reflection in a null (degenerate) subspace is not an isometry.");
        }
        self.0.space.similitude(&sub.reflect_column_vectors(&self.0.normals)?, self.0.scale)
    }
    pub fn with_scaling_factor(&self, s: f64) -> Result<Similitude> {
        self.0.space.similitude(&self.0.normals, s)
    }
    pub fn map_subspace(&self, sub: &Subspace) -> Result<Subspace> {
        self.check_same(sub.base_space(), "Subspace must belong to the same metric space.")?;
        let b = sub.basis_matrix();
        let k = b.ncols();
        if k > 0 && self.0.scale == 0.0 {
            return self.0.space.scalar_zero();
        }
        let mapped = self.map_column_vectors(b)?;
        let result = self.0.space.subspace(&mapped, sub.weight(), false)?;
        if result.subspace_dimensions() == k {
            Ok(result)
        } else {
            self.0.space.scalar_zero()
        }
    }
    pub fn map_bivector(&self, b: &Bivector) -> Result<Bivector> {
        self.check_same(b.base_space(), "Bivector must belong to the same metric space.")?;
        let c = A::map_bivector(b.coefficients_matrix(), &self.0.unit, &self.0.conormals, &self.0.norms_sq, self.0.scale);
        self.0.space.bivector_from_coefficients_matrix(&c)
    }
    pub fn map_similitude(&self, t: &Similitude) -> Result<Similitude> {
        self.check_same(&t.0.space, "Different metrics")?;
        if self.0.scale == 0.0 {
            return Err(NugaError::Value("The similitude has a zero scaling factor and is not invertible.".into()));
        }
        self.0.space.similitude(&self.map_columns(&t.0.normals, 1.0), t.0.scale)
    }
    pub fn compose(&self, other: &Similitude) -> Result<Similitude> {
        self.check_same(&other.0.space, "Cannot compose maps from different metric spaces.")?;
        let n = self.space_dimensions();
        self.0.space.similitude(&mat::hstack(&[&self.0.normals, &other.0.normals], n), self.0.scale * other.0.scale)
    }
    pub fn get_inverse(&self) -> Result<Similitude> {
        if self.0.scale == 0.0 {
            return Err(NugaError::Value("The similitude has a zero scaling factor and is not invertible.".into()));
        }
        let k = self.count();
        let rev: Vec<usize> = (0..k).rev().collect();
        self.0.space.similitude(&mat::cols(&self.0.normals, &rev), 1.0 / self.0.scale)
    }
    pub fn divide(&self, other: &Similitude) -> Result<Similitude> {
        self.compose(&other.get_inverse()?)
    }

    // ---------------------------------------------------------------- spectral structure
    fn is_real_eigenvalue(&self, re: f64, im: f64) -> bool {
        im.abs() <= self.0.space.tolerances().zero * re.hypot(im).max(1.0)
    }
    pub fn get_standard_eigenspaces(&self) -> Result<Vec<Eigenspace>> {
        self.0.space.get_standard_eigenspaces(&self.get_isometry_matrix())
    }
    pub fn get_generalized_eigenspaces(&self) -> Result<Vec<Eigenspace>> {
        self.0.space.get_generalized_eigenspaces(&self.get_isometry_matrix())
    }
    pub fn get_invariant_vector_subspaces(&self) -> Result<Vec<Subspace>> {
        let mut out = vec![];
        for e in self.get_standard_eigenspaces()? {
            if !self.is_real_eigenvalue(e.re, e.im) {
                continue;
            }
            if e.subspace.subspace_dimensions() > 1 {
                out.extend(e.subspace.basis_vectors_as_subspaces()?);
            } else {
                out.push(e.subspace);
            }
        }
        Ok(out)
    }
    fn split_into_invariant_planes(&self, mapm: &Mat, basis: &Mat, planes: &mut Vec<Subspace>) -> Result<()> {
        let (n, m) = basis.shape();
        let tol = self.0.space.tolerances();
        let seed_tol = (n as f64 * f64::EPSILON).max(tol.rank);
        let mut seeds: Vec<Vector> = (0..m).map(|c| basis.column(c).into_owned()).collect();
        for _ in 0..m / 2 {
            let norms: Vec<f64> = seeds.iter().map(|s| s.norm()).collect();
            let mut idx = 0;
            for i in 1..norms.len() {
                if norms[i] > norms[idx] {
                    idx = i;
                }
            }
            let best = norms[idx];
            if !(best > seed_tol) {
                return runtime_err("Could not split the eigenspace into invariant planes (dependent basis).");
            }
            let u1 = &seeds[idx] / best;
            let y = mapm * &u1;
            let yn = y.norm();
            let mut u2 = y.clone();
            for _ in 0..2 {
                u2 = &u2 - &u1 * u1.dot(&u2);
            }
            let u2n = u2.norm();
            if !(u2n > seed_tol * yn) {
                return runtime_err("Degenerate invariant plane (x and Ax are parallel).");
            }
            u2 /= u2n;
            let au2 = mapm * &u2;
            let res = &au2 - &u1 * u1.dot(&au2) - &u2 * u2.dot(&au2);
            if !(res.norm() <= tol.geometric * au2.norm().max(yn)) {
                return runtime_err("The eigenspace is not semisimple; it has no splitting into invariant planes.");
            }
            planes.push(self.0.space.subspace(&mat::column_stack(&[u1.clone(), u2.clone()], n), 1.0, true)?);
            for s in seeds.iter_mut() {
                for _ in 0..2 {
                    *s = &*s - &u1 * u1.dot(s);
                    *s = &*s - &u2 * u2.dot(s);
                }
            }
        }
        Ok(())
    }
    pub fn get_invariant_bivector_subspaces(&self) -> Result<Vec<Subspace>> {
        let mut planes = vec![];
        let iso = self.get_isometry_matrix();
        for e in self.0.space.get_standard_eigenspaces(&iso)? {
            if self.is_real_eigenvalue(e.re, e.im) {
                continue;
            }
            let d = e.subspace.subspace_dimensions();
            if d % 2 == 1 {
                return runtime_err("Complex eigenvalue subspace must be even-dimensional.");
            }
            if d == 2 {
                planes.push(e.subspace);
                continue;
            }
            self.split_into_invariant_planes(&iso, e.subspace.basis_matrix(), &mut planes)?;
        }
        Ok(planes)
    }
    /// `get_eigenvectors()`: list of `((re, im), vector)`; complex pairs give real and imaginary parts.
    pub fn get_eigenvectors(&self) -> Result<Vec<((f64, f64), Vector)>> {
        let mut result = vec![];
        let m = self.get_isometry_matrix();
        for e in self.0.space.get_standard_eigenspaces(&m)? {
            let b = e.subspace.basis_matrix();
            if self.is_real_eigenvalue(e.re, e.im) {
                for i in 0..b.ncols() {
                    result.push(((e.re, e.im), b.column(i).into_owned()));
                }
                continue;
            }
            if b.ncols() % 2 == 1 {
                return runtime_err("Expected an even-dimensional subspace for complex eigenvalues.");
            }
            let plane_bases: Vec<Mat> = if b.ncols() == 2 {
                vec![b.clone()]
            } else {
                let mut planes = vec![];
                self.split_into_invariant_planes(&m, b, &mut planes)?;
                planes.iter().map(|p| p.basis_matrix().clone()).collect()
            };
            for lb in plane_bases {
                let r = lb.transpose() * &m * &lb;
                let (r11, r12, r21, r22) = (r[(0, 0)], r[(0, 1)], r[(1, 0)], r[(1, 1)]);
                let a = 0.5 * (r11 + r22);
                let h = 0.5 * (r11 - r22);
                let bb = (-(h.mul_add(h, r12 * r21))).max(0.0).sqrt();
                let (mut vr, mut vi) = if r12.abs() >= r21.abs() { (Vector::from_vec(vec![r12, -h]), Vector::from_vec(vec![0.0, bb])) } else { (Vector::from_vec(vec![h, r21]), Vector::from_vec(vec![bb, 0.0])) };
                let nrm = (vr.dot(&vr) + vi.dot(&vi)).sqrt();
                if nrm > 0.0 {
                    vr /= nrm;
                    vi /= nrm;
                }
                result.push(((a, bb), &lb * vr));
                result.push(((a, -bb), &lb * vi));
            }
        }
        Ok(result)
    }
    pub fn is_invariant_subspace(&self, sub: &Subspace) -> Result<bool> {
        self.check_same(sub.base_space(), "Subspace must belong to the same metric space.")?;
        let (k, n) = (sub.subspace_dimensions(), self.space_dimensions());
        if k == 0 || k == n {
            return Ok(true);
        }
        let q = sub.basis_matrix();
        let mq = self.map_columns(q, 1.0);
        let rej = &mq - q * (q.transpose() * &mq);
        Ok(rej.norm() <= self.0.space.tolerances().geometric * mq.norm())
    }
}
