//! Port of `nuga/kernels/reflections.py`: factorisation of a metric isometry into the smallest number of reflections.
//!
//! The kernel is shared by every space. It works in canonical coordinates, where the metric is `M = diag(η)` with entries
//! ±1 and 0, and it returns normals with `A = H(n0) H(n1) ...`.
//!
//! **How many reflections are needed.** Let `r = rank(A - I)`, and let `d` be the dimension of the part of `im(A - I)` that
//! lies in the radical of the metric. The smallest number of reflections is `r + d`, or `r + d + 2` if A ≠ I and the span of
//! the normals is totally isotropic. For a non-degenerate metric `d = 0`, and this is Scherk's theorem, the sharp form of the
//! Cartan–Dieudonné theorem. The minimum is at most the dimension n, with one exception: a translation along a null
//! direction in the signature (1, 1, 1) needs 4 reflections, with n = 3.
//!
//! **Algorithm.**
//!
//! 1. *Elimination.* The normal `A e_j - e_j` maps `A e_j` to `e_j` and lowers the rank of `A - I` by one. The column with
//!    the best pivot is used in each step. This is always sufficient for a definite metric.
//! 2. *Schur form.* If a pivot is almost null, the kernel uses `A = I - U S⁻¹ Uᵀ M`, where U is an orthonormal basis of the
//!    span of the normals and `S + Sᵀ = Uᵀ M U`. A basis in which S is triangular consists of reflection normals. The real
//!    Schur form gives such a basis up to 2×2 blocks, and each block is split into two normals.
//! 3. *Two more reflections.* If the map cannot be reproduced accurately, or if S is skew, one reflection in a basis vector
//!    is split off first. This is only done while the number of reflections stays at most n.
//!
//! The product of the normals is compared with A before a result of an indefinite or degenerate metric is accepted.
use crate::error::{runtime_err, value_err, Result};
use crate::kernels::schur::real_schur;
use crate::mat::{self, Mat, Vector};
use crate::rng::Rng;
use crate::tolerances::MACHINE_EPSILON;

const MIXING_TRIES: usize = 12;
const MAX_SPLIT_VECTORS: usize = 8;

/// Normals `n0, n1, ...` with `A = H(n0) H(n1) ...` for an isometry A of `diag(η)`.
///
/// The list has the smallest possible length, unless that would lose accuracy and a longer list with at most `dim` normals
/// does not. It is longer than `dim` only if no shorter list reproduces A to about `√ε·‖A‖`. Normals with
/// `|⟨n, n⟩| <= null_tolerance·‖n‖²` are not used, because similitudes reject them.
///
/// Returns a runtime error if A does not fix the radical pointwise or is not an isometry.
pub fn factorize_isometry_into_reflections(a_in: &Mat, eta: &[f64], dim: usize, null_tolerance: f64) -> Result<Vec<Vector>> {
    if !a_in.iter().all(|x| x.is_finite()) {
        return value_err("Matrix contains NaN or infinity.");
    }
    let sqrt_epsilon = MACHINE_EPSILON.sqrt();
    let regular: Vec<usize> = (0..dim).filter(|&i| eta[i] != 0.0).collect();
    let radical: Vec<usize> = (0..dim).filter(|&i| eta[i] == 0.0).collect();
    let mut a = a_in.clone();

    for &j in &radical {
        let mut deviation = a.column(j).into_owned();
        let size = deviation.norm();
        deviation[j] -= 1.0;
        if deviation.norm() > sqrt_epsilon * size.max(1.0) {
            return runtime_err("Cannot decompose isometry: it does not fix the radical (null) subspace pointwise; such maps are not products of reflections.");
        }
    }
    if regular.is_empty() {
        return Ok(Vec::new());
    }
    for &j in &radical {
        a.column_mut(j).fill(0.0);
        a[(j, j)] = 1.0;
    }

    // Rescaling the radical coordinates is a symmetry of the metric. It keeps far translations well scaled.
    let mut radical_scale = 1.0f64;
    for &i in &radical {
        for &j in &regular {
            radical_scale = radical_scale.max(a[(i, j)].abs());
        }
    }
    for &i in &radical {
        for &j in &regular {
            a[(i, j)] /= radical_scale;
        }
    }

    // The deviation of the columns from ⟨a_j, a_j⟩ = η_j measures the errors of the input.
    let mut norm_sq = 1.0f64;
    let mut defect = 0.0f64;
    for &j in &regular {
        let column = a.column(j);
        norm_sq = norm_sq.max(column.norm_squared());
        let metric_sq: f64 = column.iter().zip(eta).map(|(x, e)| e * (x * x)).sum();
        defect = defect.max((metric_sq - eta[j]).abs());
    }
    let norm = norm_sq.sqrt();
    let size = dim as f64;
    let noise = 2.0 * size.sqrt() * defect / norm;
    let tolerance = 8.0 * MACHINE_EPSILON * size * norm + noise;
    let accepted_error = ((16.0 * MACHINE_EPSILON * size * norm + 4.0 * noise) * norm).min(1e-2 * norm);

    let eliminated = eliminate(a.clone(), eta, tolerance, (1.0 / norm).min(0.1));
    let is_definite = eta.iter().all(|&e| e > 0.0) || eta.iter().all(|&e| e < 0.0);
    let mut normals = match eliminated {
        Some(normals) if is_definite => normals,
        candidate => {
            let mut search = Search {
                a: &a,
                eta,
                norm,
                accepted_error,
                weights: eta.iter().map(|&e| null_tolerance * if e == 0.0 { radical_scale * radical_scale } else { 1.0 }).collect(),
                normals: None,
                error: f64::INFINITY,
                has_null_normals: false,
            };
            search.offer(candidate);
            search.run(tolerance, sqrt_epsilon * norm, dim);
            // For norm > 1e12 the rounding errors allow any result, so an error above 1% of the norm is never accepted.
            let limit = (1e-4 * norm).max(100.0 * accepted_error).min(1e-2 * norm);
            match search.normals {
                Some(normals) if search.error <= limit => normals,
                _ if norm * norm * MACHINE_EPSILON > 1.0 => {
                    return runtime_err(format!(
                        "Cannot decompose isometry: its condition number (about {:.1e}) exceeds 1/ε, so it cannot be factorized into reflections in double precision.",
                        norm * norm
                    ));
                }
                None if search.has_null_normals => {
                    return runtime_err("Cannot decompose isometry: a reflection normal is null to working precision, for example because of a very long translation.");
                }
                _ => return runtime_err("Cannot decompose isometry: the input is not a metric isometry."),
            }
        }
    };

    if radical_scale != 1.0 {
        for v in &mut normals {
            for &i in &radical {
                v[i] *= radical_scale;
            }
        }
    }
    Ok(normals)
}

/// `⟨u, v⟩` for the metric `diag(η)`.
fn metric_dot(u: &Vector, v: &Vector, eta: &[f64]) -> f64 {
    u.iter().zip(v.iter()).zip(eta).map(|((x, y), e)| e * x * y).sum()
}

/// Largest entry of `|H(n0) H(n1) ... - A|`.
fn product_error(normals: &[Vector], eta: &[f64], a: &Mat) -> f64 {
    let n = eta.len();
    let mut p = mat::eye(n);
    for v in normals.iter().rev() {
        let q = metric_dot(v, v, eta);
        if q == 0.0 {
            return f64::INFINITY;
        }
        let covector = Vector::from_iterator(n, v.iter().zip(eta).map(|(x, e)| x * e));
        for mut column in p.column_iter_mut() {
            let factor = -2.0 / q * covector.dot(&column);
            column.axpy(factor, v, 1.0);
        }
    }
    let mut error = 0.0f64;
    for (x, y) in p.iter().zip(a.iter()) {
        let difference = (x - y).abs();
        if !difference.is_finite() {
            return f64::INFINITY;
        }
        error = error.max(difference);
    }
    error
}

/// Pivoted reduction to the identity with one reflection per step.
///
/// Returns None if the best pivot is almost null, that is, if `|⟨n, n⟩| < min_quality·‖n‖²`.
fn eliminate(mut a: Mat, eta: &[f64], tolerance: f64, min_quality: f64) -> Option<Vec<Vector>> {
    let n = eta.len();
    let mut active: Vec<usize> = (0..n).filter(|&i| eta[i] != 0.0).collect();
    let radical: Vec<usize> = (0..n).filter(|&i| eta[i] == 0.0).collect();
    let mut normals = Vec::new();
    while !active.is_empty() {
        let mut largest_size = 0.0f64;
        let mut largest_regular_size = 0.0f64;
        let (mut pivot, mut best_score) = (0, -1.0);
        let (mut head, mut q, mut size) = (0.0, 0.0, 0.0);
        for (t, &j) in active.iter().enumerate() {
            let mut regular_euclid = 0.0;
            let mut tail_metric = 0.0;
            for &i in &active {
                if i != j {
                    let square = a[(i, j)] * a[(i, j)];
                    regular_euclid += square;
                    tail_metric += eta[i] * square;
                }
            }
            let radical_euclid: f64 = radical.iter().map(|&i| a[(i, j)] * a[(i, j)]).sum();
            // a_jj - 1, without cancellation for a_jj near 1: η_j (a_jj² - 1) = -tail_metric.
            let x = a[(j, j)];
            let head_j = if x > 0.0 { -eta[j] * tail_metric / (x + 1.0) } else { x - 1.0 };
            let q_j = eta[j] * head_j * head_j + tail_metric;
            let regular_size = head_j * head_j + regular_euclid;
            let size_j = regular_size + radical_euclid;
            largest_size = largest_size.max(size_j);
            largest_regular_size = largest_regular_size.max(regular_size);
            let score = if size_j > tolerance * tolerance { q_j * q_j / size_j } else { 0.0 };
            if score > best_score {
                (pivot, best_score, head, q, size) = (t, score, head_j, q_j, size_j);
            }
        }
        if largest_size.sqrt() <= tolerance {
            return Some(normals);
        }
        if q == 0.0 || !(q.abs() >= min_quality * size) {
            // What is left may be a translation x + z ⟨w, x⟩, which is a product of two reflections.
            if radical.len() == 1 && largest_regular_size <= tolerance * tolerance {
                let z = radical[0];
                let mut w = Vector::zeros(n);
                for &j in &active {
                    w[j] = a[(z, j)] * eta[j];
                }
                let qw = metric_dot(&w, &w, eta);
                if qw.abs() >= min_quality * w.norm_squared() {
                    let scale = 1.0 / qw.abs().sqrt();
                    let mut first = w * scale;
                    let mut second = first.clone();
                    first[z] = 0.25 * qw * scale;
                    second[z] = -0.25 * qw * scale;
                    normals.push(first);
                    normals.push(second);
                    return Some(normals);
                }
            }
            return None;
        }

        let j = active.remove(pivot);
        let scale = 1.0 / q.abs().sqrt();
        let mut v = Vector::zeros(n);
        for &i in active.iter().chain(&radical) {
            v[i] = a[(i, j)] * scale;
        }
        v[j] = head * scale;
        let factor = -2.0f64.copysign(q);
        for &c in &active {
            let overlap = eta[j] * v[j] * a[(j, c)] + active.iter().map(|&i| eta[i] * v[i] * a[(i, c)]).sum::<f64>();
            let tau = factor * overlap;
            for &i in active.iter().chain(&radical) {
                a[(i, c)] += tau * v[i];
            }
        }
        normals.push(v);
    }
    Some(normals)
}

/// The matrix E with `A = I - E M` whose row space and column space are both the span of the normals.
///
/// For a non-degenerate metric it is `(I - A) M`. The radical columns of E are not determined by A. They follow from the
/// extension of A to an isometry of a larger, non-degenerate space. The free skew part of that extension is chosen so that
/// the rank of E is as small as possible.
fn wall_matrix(a: &Mat, eta: &[f64], tolerance: f64) -> Mat {
    let n = eta.len();
    let w: Vec<usize> = (0..n).filter(|&i| eta[i] != 0.0).collect();
    let z: Vec<usize> = (0..n).filter(|&i| eta[i] == 0.0).collect();
    let mut result = Mat::zeros(n, n);
    for &j in &w {
        for &i in &w {
            result[(i, j)] = (if i == j { 1.0 - a[(i, j)] } else { -a[(i, j)] }) * eta[j];
        }
    }
    if z.is_empty() {
        return result;
    }
    let b = Mat::from_fn(w.len(), w.len(), |i, j| a[(w[i], w[j])]);
    let c = Mat::from_fn(z.len(), w.len(), |i, j| a[(z[i], w[j])]);
    let ce = Mat::from_fn(z.len(), w.len(), |i, j| c[(i, j)] * eta[w[j]]);
    let g = &b * ce.transpose();
    let mut corner = (&ce * c.transpose()) * 0.5;
    if z.len() > 1 {
        let y = Mat::from_fn(w.len(), w.len(), |i, j| result[(w[i], w[j])]);
        let svd = mat::svd_accurate(&y);
        if svd.s[0] > 0.0 {
            // The pseudoinverse of y times g, where singular values below the tolerance count as zero.
            let mut x = svd.u.transpose() * &g;
            for (mut row, &sigma) in x.row_iter_mut().zip(&svd.s) {
                row *= if sigma > tolerance.min(svd.s[0]) { 1.0 / sigma } else { 0.0 };
            }
            let k = &ce * (svd.vt.transpose() * x);
            corner -= (&k - k.transpose()) * 0.5;
        }
    }
    for (iz, &i) in z.iter().enumerate() {
        for (jw, &j) in w.iter().enumerate() {
            result[(i, j)] = -ce[(iz, jw)];
            result[(j, i)] = g[(jw, iz)];
        }
        for (jz, &j) in z.iter().enumerate() {
            result[(i, j)] = corner[(iz, jz)];
        }
    }
    result
}

/// Columns c1, c2 with `c2ᵀ S c1 = 0` for a 2×2 block S, chosen to keep `|cᵀ S c|/‖c‖²` large; None if S is skew.
fn split_block(s: &Mat) -> Option<[[f64; 2]; 2]> {
    let det = s[(0, 0)] * s[(1, 1)] - s[(0, 1)] * s[(1, 0)];
    let v = mat::eigh(s).1; // eigenvectors of the symmetric part
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let (v0, v1) = ([v[(0, 0)], v[(1, 0)]], [v[(0, 1)], v[(1, 1)]]);
    let combine = |x: f64, p: [f64; 2], y: f64, q: [f64; 2]| [x * p[0] + y * q[0], x * p[1] + y * q[1]];
    let mut candidates = vec![v0, v1, [1.0, 0.0], [0.0, 1.0], combine(h, v0, h, v1), combine(h, v0, -h, v1)];
    // The directions with ‖S c‖² = |det S| give two pivots of the same size.
    let (g, u) = mat::eigh(&(s.transpose() * s - mat::eye(2) * det.abs()));
    if g[0] < 0.0 && 0.0 < g[1] {
        let (x, y) = (g[1].sqrt(), (-g[0]).sqrt());
        let r = x.hypot(y);
        let (u0, u1) = ([u[(0, 0)], u[(1, 0)]], [u[(0, 1)], u[(1, 1)]]);
        candidates.push(combine(x / r, u0, y / r, u1));
        candidates.push(combine(x / r, u0, -y / r, u1));
    }
    let apply = |c: [f64; 2]| [s[(0, 0)] * c[0] + s[(0, 1)] * c[1], s[(1, 0)] * c[0] + s[(1, 1)] * c[1]];
    let mut best = 0.0;
    let mut chosen = None;
    for c in candidates {
        let sc = apply(c);
        let pivot = (c[0] * sc[0] + c[1] * sc[1]).abs();
        let norm_sq = sc[0] * sc[0] + sc[1] * sc[1];
        let quality = if norm_sq > 0.0 { pivot.min(det.abs() * pivot / norm_sq) } else { 0.0 };
        if quality > best {
            best = quality;
            chosen = Some(c);
        }
    }
    chosen.map(|c| {
        let sc = apply(c);
        let r = sc[0].hypot(sc[1]);
        [c, [sc[1] / r, -sc[0] / r]]
    })
}

/// Normals from the real Schur form of S, or of S⁻¹ if `is_inverse`; None if a block is skew.
fn schur_normals(basis: &Mat, matrix: &Mat, is_inverse: bool) -> Option<Vec<Vector>> {
    let (t, q) = real_schur(matrix).ok()?;
    let vectors = basis * q;
    let k = t.nrows();
    let mut normals = Vec::with_capacity(k);
    let mut i = 0;
    while i < k {
        if i + 1 < k && t[(i + 1, i)] != 0.0 {
            let mut block = t.view((i, i), (2, 2)).into_owned();
            if is_inverse {
                block = mat::inv(&block).ok()?;
            }
            for c in split_block(&block)? {
                normals.push(vectors.column(i) * c[0] + vectors.column(i + 1) * c[1]);
            }
            i += 2;
        } else {
            normals.push(vectors.column(i).into_owned());
            i += 1;
        }
    }
    Some(normals)
}

/// Keeps the most accurate factorisation found so far.
struct Search<'a> {
    a: &'a Mat,
    eta: &'a [f64],
    norm: f64,
    accepted_error: f64,
    /// Null tolerance times the weights of the Euclidean norm in the original scale of the radical coordinates.
    weights: Vec<f64>,
    normals: Option<Vec<Vector>>,
    error: f64,
    has_null_normals: bool,
}

impl Search<'_> {
    fn is_done(&self) -> bool {
        self.error <= self.accepted_error
    }

    fn offer(&mut self, normals: Option<Vec<Vector>>) {
        let Some(normals) = normals else { return };
        if normals.iter().any(|v| !(metric_dot(v, v, self.eta).abs() > metric_dot(v, v, &self.weights))) {
            self.has_null_normals = true;
            return;
        }
        let error = product_error(&normals, self.eta, self.a);
        if error < self.error {
            self.error = error;
            self.normals = Some(normals);
        }
    }

    fn run(&mut self, tolerance: f64, coarse_tolerance: f64, dim: usize) {
        if !self.is_done() {
            self.add_schur(self.a, None, tolerance, dim);
        }
        if !self.is_done() {
            self.add_split(tolerance, dim);
        }
        if !self.is_done() && !(self.error <= coarse_tolerance) {
            // Treat smaller deviations from the identity as zero, and only then allow more than n reflections.
            self.add_schur(self.a, None, coarse_tolerance, dim);
            if !(self.error <= coarse_tolerance) {
                self.add_split(tolerance, dim + 2);
            }
        }
    }

    /// Offers `first` followed by the normals of b, if there are at most `limit` of them.
    fn add_schur(&mut self, b: &Mat, first: Option<&Vector>, tolerance: f64, limit: usize) {
        let with_first = |normals: Vec<Vector>| -> Vec<Vector> { first.cloned().into_iter().chain(normals).collect() };
        let e = wall_matrix(b, self.eta, tolerance);
        let svd = mat::svd_accurate(&e);
        let rank = svd.s.iter().filter(|&&x| x > tolerance).count();
        if rank + usize::from(first.is_some()) > limit {
            return;
        }
        if rank == 0 {
            self.offer(Some(with_first(Vec::new())));
            return;
        }
        let u = mat::col_range(&svd.u, 0, rank);
        let s_inverse = u.transpose() * &e * &u;
        let Ok(s) = mat::inv(&s_inverse) else { return };
        // The symmetric part of S is known. Using it removes the errors that small rotation angles amplify.
        let mu = Mat::from_fn(u.nrows(), rank, |i, j| self.eta[i] * u[(i, j)]);
        let s = (&s - s.transpose() + u.transpose() * mu) * 0.5;
        if !mat::all_finite(&s) {
            return;
        }
        for is_inverse in [self.norm > 2.0, self.norm <= 2.0] {
            let normals = schur_normals(&u, if is_inverse { &s_inverse } else { &s }, is_inverse);
            self.offer(normals.map(&with_first));
            if self.is_done() {
                return;
            }
        }
        if rank <= 2 {
            return;
        }
        // A skew block is mixed with the other blocks by splitting off a general normal first.
        let mut rng = Rng::new(0);
        for _ in 0..MIXING_TRIES {
            let mut c = Vector::from_fn(rank, |_, _| rng.standard_normal());
            c /= c.norm();
            let sc = &s * &c;
            if c.dot(&sc).abs() < 1e-3 / self.norm {
                continue;
            }
            let frame = Mat::from_columns(&[&sc / sc.norm()]);
            let y = mat::col_range(&mat::complete_orthonormal(&frame), 1, rank);
            let normals = schur_normals(&(&u * &y), &(y.transpose() * &s * &y), false);
            self.offer(normals.map(|rest| with_first(std::iter::once(&u * &c).chain(rest).collect())));
            if self.is_done() {
                return;
            }
        }
    }

    /// Splits off a reflection in a basis vector, then factorises the rest.
    fn add_split(&mut self, tolerance: f64, limit: usize) {
        let n = self.eta.len();
        for j in (0..n).filter(|&j| self.eta[j] != 0.0).take(MAX_SPLIT_VECTORS) {
            let mut v = Vector::zeros(n);
            v[j] = 1.0;
            let mut b = self.a.clone();
            b.row_mut(j).neg_mut();
            self.add_schur(&b, Some(&v), tolerance, limit);
            if self.is_done() {
                return;
            }
        }
    }
}
