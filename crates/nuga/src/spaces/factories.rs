//! Port of `nuga/spaces/_factories.py` (`BladeFactoryMixin`, `EigenspaceMixin`) plus the
//! per-family `scalar` / `pseudoscalar` / `_create_subspace` / `basis_column_vectors`.
use super::spectral as sp;
use super::Space;
use crate::error::{runtime_err, value_err, Result};
use crate::kernels::linalg as la;
use crate::kernels::utils as U;
use crate::mat::{self, Mat, Vector};
use crate::subspaces::Subspace;

/// An eigenvalue `re + i·im` and its (generalized / standard) eigenspace.
#[derive(Clone)]
pub struct Eigenspace {
    pub re: f64,
    pub im: f64,
    pub subspace: Subspace,
}

impl Space {
    pub fn subspace(&self, basis: &Mat, weight: f64, assume_orthonormal: bool) -> Result<Subspace> {
        Subspace::new(self, basis, weight, assume_orthonormal)
    }
    /// `subspace(other_subspace)` overload: re-home a blade in this space.
    pub fn subspace_like(&self, other: &Subspace) -> Result<Subspace> {
        Subspace::new(self, other.basis_matrix(), other.weight(), true)
    }
    pub fn subspace_from_vectors(&self, vectors: &[Vector], weight: f64, assume_orthonormal: bool) -> Result<Subspace> {
        Subspace::from_vectors(self, vectors, weight, assume_orthonormal)
    }
    pub fn subspace_from_rows(&self, rows: &Mat, weight: f64, assume_orthonormal: bool) -> Result<Subspace> {
        self.subspace(&rows.transpose(), weight, assume_orthonormal)
    }
    pub fn subspace_from_columns(&self, cols: &Mat, weight: f64, assume_orthonormal: bool) -> Result<Subspace> {
        self.subspace(cols, weight, assume_orthonormal)
    }

    /// `subspace_from_blade_terms({indices: coefficient})`.
    pub fn subspace_from_blade_terms(&self, blade_terms: &[(Vec<usize>, f64)]) -> Result<Subspace> {
        let n = self.dimensions();
        let tol = self.tolerances().zero;
        let mut terms: Vec<(Vec<usize>, f64)> = vec![];
        let mut k: isize = -1;
        for (key, value) in blade_terms {
            let mut idx = key.clone();
            idx.sort_unstable();
            if value.abs() <= tol {
                continue;
            }
            if let Some(&last) = idx.last() {
                if last >= n {
                    return value_err(format!("IndexSet {:?} contains indices outside the valid range [0, {}].", idx, n as isize - 1));
                }
            }
            let grade = idx.len() as isize;
            if k < 0 {
                k = grade;
            } else if grade != k {
                return value_err(format!("Mixed-grade multivectors are not supported. Expected grade {k}, found grade {grade}."));
            }
            match terms.iter_mut().find(|(kk, _)| *kk == idx) {
                Some(e) => e.1 += value,
                None => terms.push((idx, *value)),
            }
        }
        if terms.is_empty() {
            return self.scalar_zero();
        }
        let k = k as usize;
        if k == 0 {
            return self.scalar(terms.iter().map(|t| t.1).sum());
        }
        // max() keeps the first maximal key in insertion order.
        let mut pivot = 0;
        for (i, t) in terms.iter().enumerate() {
            if t.1.abs() > terms[pivot].1.abs() {
                pivot = i;
            }
        }
        let (pivot_key, p_s) = (terms[pivot].0.clone(), terms[pivot].1);
        if p_s.abs() <= tol {
            return self.scalar_zero();
        }
        if k == 1 {
            let mut v = Vector::zeros(n);
            for (idx, c) in &terms {
                v[idx[0]] = *c;
            }
            return self.vector(&v, 1.0);
        }
        if k == n {
            return self.pseudoscalar(p_s);
        }
        let get = |key: &Vec<usize>| terms.iter().find(|(kk, _)| kk == key).map(|t| t.1).unwrap_or(0.0);
        let s_arr = pivot_key.clone();
        let mut basis = Mat::zeros(n, k);
        for c in 0..k {
            basis[(s_arr[c], c)] = 1.0;
        }
        for r in 0..n {
            if s_arr.contains(&r) {
                continue;
            }
            for c in 0..k {
                let s_c = s_arr[c];
                let mut t_key: Vec<usize> = s_arr.iter().copied().filter(|&x| x != s_c).collect();
                t_key.push(r);
                t_key.sort_unstable();
                let j = (0..k).filter(|&i| i != c && s_arr[i] < r).count();
                let sign = if (c as isize - j as isize) & 1 == 0 { 1.0 } else { -1.0 };
                basis[(r, c)] = sign * get(&t_key) / p_s;
            }
        }
        self.subspace(&basis, p_s, false)
    }

    /// `vector(v, weight=...)`; shorter vectors are zero-padded like Python.
    pub fn vector(&self, v: &Vector, weight: f64) -> Result<Subspace> {
        let n = self.dimensions();
        if v.len() > n {
            return runtime_err(format!("Vector dimension ({}) cannot exceed space dimension ({}).", v.len(), n));
        }
        let mut full = Vector::zeros(n);
        full.rows_mut(0, v.len()).copy_from(v);
        let norm = full.norm();
        if norm <= self.tolerances().zero {
            return self.vector_zero();
        }
        let b = Mat::from_column_slice(n, 1, (full / norm).as_slice());
        self.subspace(&b, weight * norm, true)
    }
    pub fn vector_from_slice(&self, v: &[f64]) -> Result<Subspace> {
        self.vector(&Vector::from_column_slice(v), 1.0)
    }
    pub fn vector_zero(&self) -> Result<Subspace> {
        self.subspace(&Mat::zeros(self.dimensions(), 0), 0.0, true)
    }
    pub fn basis_subspace(&self, indices: &[usize], weight: f64) -> Result<Subspace> {
        self.subspace(&self.basis_column_vectors(indices)?, weight, true)
    }
    /// All basis blades of one grade (`basis_subspaces(grade)`), or every grade if `None`.
    pub fn basis_subspaces(&self, grade: Option<usize>) -> Result<Vec<Subspace>> {
        let n = self.dimensions();
        let Some(g) = grade else {
            let mut out = vec![];
            for g in 0..=n {
                out.extend(self.basis_subspaces(Some(g))?);
            }
            return Ok(out);
        };
        if g > n {
            return Ok(vec![]);
        }
        if g == 0 {
            return Ok(vec![self.scalar(1.0)?]);
        }
        if g == n {
            return Ok(vec![self.pseudoscalar(1.0)?]);
        }
        let mut out = vec![];
        for idx in combinations(n, g) {
            out.push(self.basis_subspace(&idx, 1.0)?);
        }
        Ok(out)
    }
    pub fn bivector_subspace(&self, v1: &Vector, v2: &Vector, weight: f64) -> Result<Subspace> {
        self.subspace(&mat::column_stack(&[v1.clone(), v2.clone()], self.dimensions()), weight, false)
    }
    pub fn bivector_subspace_2d(&self, xy: f64) -> Result<Subspace> {
        if self.dimensions() != 2 {
            return runtime_err("space must be 2-dimensional");
        }
        self.pseudoscalar(xy)
    }
    pub fn bivector_subspace_3d(&self, xy: f64, xz: f64, yz: f64) -> Result<Subspace> {
        if self.dimensions() != 3 {
            return runtime_err("space must be 3-dimensional");
        }
        self.hyperplane_from_normal(&Vector::from_vec(vec![yz, -xz, xy]), 1.0)
    }
    pub fn trivector_3d(&self, s: f64) -> Result<Subspace> {
        if self.dimensions() != 3 {
            return runtime_err("space must be 3-dimensional");
        }
        self.pseudoscalar(s)
    }
    pub fn bivector_subspace_from_matrix(&self, b: &Mat) -> Result<Subspace> {
        let n = self.dimensions();
        mat::check_shape(b, Some(n), Some(n))?;
        if n < 2 {
            return runtime_err("A bivector requires at least two dimensions.");
        }
        if !U::is_near_skew_symmetric(b, self.tolerances().zero) {
            return value_err("Bivector matrix must be skew-symmetric.");
        }
        // argmax over upper.T in C order == column-major scan of upper → (r, c) = (row, col) of upper.
        let mut best = (0usize, 0usize);
        let mut max_val = -1.0;
        for c in 0..n {
            for r in 0..n {
                let v = if c > r { b[(r, c)].abs() } else { 0.0 };
                // upper.T flattened in C order iterates (c, r) with r fastest
                if v > max_val {
                    max_val = v;
                    best = (r, c);
                }
            }
        }
        let (r, c) = best;
        if max_val <= self.tolerances().zero {
            return self.basis_subspace(&[0, 1], 0.0);
        }
        let mut first = b.column(r).into_owned();
        let mut second = b.column(c).into_owned();
        first /= U::dot(&first, &first).sqrt();
        for _ in 0..2 {
            let d = U::dot(&first, &second);
            second -= &first * d;
        }
        let norm_v = U::dot(&second, &second).sqrt();
        if !(norm_v > 0.0) {
            return value_err("Bivector matrix is numerically degenerate.");
        }
        second /= norm_v;
        let weight = U::dot(&first, &(b * &second));
        let residual = b - (mat::outer(&first, &second) - mat::outer(&second, &first)) * weight;
        if !(residual.norm() <= self.tolerances().geometric.max(64.0 * f64::EPSILON * n as f64) * b.norm()) {
            return value_err("Bivector matrix is not simple (not a 2-blade); it cannot be represented by a subspace.");
        }
        self.subspace(&mat::column_stack(&[first, second], n), weight, true)
    }
    pub fn hyperplane_from_normal(&self, normal: &Vector, weight: f64) -> Result<Subspace> {
        let n = self.dimensions();
        U::check_len(normal, n)?;
        let mag = normal.norm();
        if mag < self.tolerances().zero {
            return self.subspace(&mat::col_range(&mat::eye(n), 0, n.saturating_sub(1)), 0.0, true);
        }
        let final_weight = weight * mag;
        let u = normal / mag;
        let sign = if u[n - 1] >= 0.0 { 1.0 } else { -1.0 };
        let mut v = u.clone();
        v[n - 1] += sign;
        let vsq = v.dot(&v);
        let h = mat::eye(n) - mat::outer(&v, &v) * (2.0 / vsq);
        let mut basis = mat::col_range(&h, 0, n - 1);
        if n > 1 {
            basis.column_mut(0).scale_mut(sign);
        }
        self.subspace(&basis, final_weight, true)
    }
    pub fn hyperplane_from_euclidean_normal(&self, normal: &Vector, weight: f64) -> Result<Subspace> {
        self.hyperplane_from_normal(normal, weight)
    }
    pub fn scalar(&self, weight: f64) -> Result<Subspace> {
        self.subspace(&Mat::zeros(self.dimensions(), 0), weight, true)
    }
    pub fn scalar_zero(&self) -> Result<Subspace> {
        self.scalar(0.0)
    }
    pub fn pseudoscalar(&self, weight: f64) -> Result<Subspace> {
        self.subspace(&mat::eye(self.dimensions()), weight, true)
    }
    pub fn concatenate_bases(&self, subspaces: &[&Subspace]) -> Result<Mat> {
        if subspaces.is_empty() {
            return value_err("At least one subspace is required.");
        }
        for s in subspaces {
            if s.space_dimensions() != self.dimensions() {
                return value_err("All subspaces must belong to the same ambient space.");
            }
        }
        let blocks: Vec<&Mat> = subspaces.iter().map(|s| s.basis_matrix()).collect();
        Ok(mat::hstack(&blocks, self.dimensions()))
    }

    // ---------------------------------------------------------------- EigenspaceMixin
    fn add_or_merge(&self, result: &mut Vec<Eigenspace>, re: f64, im: f64, basis: &Mat) -> Result<()> {
        if let Some(e) = result.iter_mut().find(|e| e.re == re && e.im == im) {
            let merged = mat::hstack(&[e.subspace.basis_matrix(), basis], self.dimensions());
            e.subspace = self.subspace(&merged, 1.0, false)?;
        } else {
            result.push(Eigenspace { re, im, subspace: self.subspace(basis, 1.0, true)? });
        }
        Ok(())
    }

    /// Euclidean spaces delegate to the base Grassmann space (`EuclideanSubspace.get_invariant_eigenspaces`).
    pub fn get_invariant_eigenspaces(&self, linear_map: &Mat) -> Result<Vec<Eigenspace>> {
        if self.is_euclidean() && !self.is_grassmann() {
            let eig = self.base_grassmann_space().get_generalized_eigenspaces(linear_map)?;
            return eig
                .into_iter()
                .map(|e| Ok(Eigenspace { re: e.re, im: e.im, subspace: self.subspace_like(&e.subspace)? }))
                .collect();
        }
        self.get_generalized_eigenspaces(linear_map)
    }

    pub fn get_generalized_eigenspaces(&self, a: &Mat) -> Result<Vec<Eigenspace>> {
        let n = a.nrows();
        if a.ncols() != n {
            return value_err("Matrix must be square");
        }
        let mut result = vec![];
        if n == 0 {
            return Ok(result);
        }
        let spec = sp::analyze_spectrum(a, &self.tolerances())?;
        if spec.a_norm == 0.0 {
            result.push(Eigenspace { re: 0.0, im: 0.0, subspace: self.subspace(&mat::eye(n), 1.0, true)? });
            return Ok(result);
        }
        for cl in 0..spec.cluster_count {
            let cluster = sp::summarize_cluster(&spec, cl);
            let mut basis = None;
            if spec.is_block_diagonal {
                basis = Some(sp::schur_columns(&spec, &cluster));
            } else if cluster.reorderable {
                if let Some((b, _)) = sp::try_leading_invariant_subspace(&spec, &cluster) {
                    basis = Some(b);
                }
            }
            let basis = basis.unwrap_or_else(|| sp::generalized_eigenspace_basis(&spec.a, cluster.re, cluster.im, cluster.multiplicity));
            self.add_or_merge(&mut result, cluster.re, cluster.im, &basis)?;
        }
        Ok(result)
    }

    fn standard_eigenspace_basis(&self, spec: &sp::SpectralAnalysis, cluster: &sp::SpectralCluster, scale: f64) -> Mat {
        let n = spec.a.nrows();
        let is_real = cluster.im == 0.0;
        if spec.is_block_diagonal {
            return sp::schur_columns(spec, cluster);
        }
        if cluster.reorderable {
            if let Some((basis, t11)) = sp::try_leading_invariant_subspace(spec, cluster) {
                let m = cluster.multiplicity;
                let shifted = &t11 - mat::eye(m) * cluster.re;
                let p = if is_real { shifted } else { &shifted * &shifted + mat::eye(m) * (cluster.im * cluster.im) };
                let threshold = 10.0 * self.tolerances().rank * if is_real { scale } else { scale * scale };
                return basis * sp::small_null_space_basis(&p, threshold);
            }
        }
        let full = &spec.a - mat::eye(n) * cluster.re;
        let q = if is_real { full } else { &full * &full + mat::eye(n) * (cluster.im * cluster.im) };
        la::null_space_basis(&q, self.tolerances().rank)
    }

    pub fn get_standard_eigenspaces(&self, a: &Mat) -> Result<Vec<Eigenspace>> {
        let n = a.nrows();
        if a.ncols() != n {
            return value_err("Matrix must be square.");
        }
        let mut results = vec![];
        if n == 0 {
            return Ok(results);
        }
        let spec = sp::analyze_spectrum(a, &self.tolerances())?;
        if spec.a_norm == 0.0 {
            results.push(Eigenspace { re: 0.0, im: 0.0, subspace: self.subspace(&mat::eye(n), 1.0, true)? });
            return Ok(results);
        }
        let scale = spec.t_scale.max(1.0);
        for cl in 0..spec.cluster_count {
            let cluster = sp::summarize_cluster(&spec, cl);
            let basis = self.standard_eigenspace_basis(&spec, &cluster, scale);
            let single = sp::cluster_spread(&spec, &cluster) <= 0.001 * scale;
            if single && basis.ncols() > 0 && sp::invariance_residual(&spec.a, &basis) <= self.tolerances().geometric {
                self.add_or_merge(&mut results, cluster.re, cluster.im, &basis)?;
                continue;
            }
            for &s in &cluster.entries {
                let e = spec.entries[s];
                let member = sp::SpectralCluster { multiplicity: e.size, re: e.re, im: e.im, reorderable: false, entries: vec![s] };
                let mb = self.standard_eigenspace_basis(&spec, &member, scale);
                if mb.ncols() > 0 {
                    self.add_or_merge(&mut results, e.re, e.im, &mb)?;
                }
            }
        }
        Ok(results)
    }
}

/// `itertools.combinations(range(n), k)` in lexicographic order.
pub fn combinations(n: usize, k: usize) -> Vec<Vec<usize>> {
    let mut out = vec![];
    if k > n {
        return out;
    }
    let mut idx: Vec<usize> = (0..k).collect();
    loop {
        out.push(idx.clone());
        let mut i = k;
        loop {
            if i == 0 {
                return out;
            }
            i -= 1;
            if idx[i] != i + n - k {
                break;
            }
            if i == 0 && idx[0] == n - k {
                return out;
            }
        }
        idx[i] += 1;
        for j in i + 1..k {
            idx[j] = idx[j - 1] + 1;
        }
    }
}
