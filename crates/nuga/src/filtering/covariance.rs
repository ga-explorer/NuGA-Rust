//! Covariances as square roots, and the conditioning that every filter of this module uses (port of `filtering/covariance.py`).
//!
//! An uncertain quantity is written as `x = x̂ + S u + D c`. The numbers u have the mean 0 and the variance 1 and are independent. The
//! numbers c are completely unknown. `S Sᵀ` is the covariance. A measurement is a linear condition on u and c, and orthogonal
//! transformations of u remove the part that it determines. No covariance is subtracted, so the result cannot lose its positive sign.
use super::noise_estimation::NoiseEstimate;
use crate::error::{value_err, Result};
use crate::mat::{self, Mat, Vector};

const RANK_TOLERANCE: f64 = 1e-14;
const CONTRADICTION: f64 = 1e-8;

/// A lower triangular matrix with at most n columns and the same product `S Sᵀ`.
pub(crate) fn compress(root: &Mat) -> Mat {
    let (n, k) = root.shape();
    if n == 0 || k == 0 {
        return Mat::zeros(n, 0);
    }
    let (_, mut r) = mat::qr(&root.transpose());
    for i in 0..r.nrows() {
        if r[(i, i)] < 0.0 {
            r.row_mut(i).neg_mut();
        }
    }
    r.transpose()
}
pub(crate) fn row_norms(a: &Mat) -> Vector {
    Vector::from_fn(a.nrows(), |i, _| a.row(i).norm())
}
pub(crate) fn block_diag(parts: &[&Mat]) -> Mat {
    let mut out = Mat::zeros(parts.iter().map(|p| p.nrows()).sum(), parts.iter().map(|p| p.ncols()).sum());
    let (mut i, mut j) = (0, 0);
    for p in parts {
        out.view_mut((i, j), p.shape()).copy_from(p);
        i += p.nrows();
        j += p.ncols();
    }
    out
}
fn divide_rows(a: &Mat, d: &Vector) -> Mat {
    Mat::from_fn(a.nrows(), a.ncols(), |i, j| a[(i, j)] / d[i])
}
/// The unknown directions without the rows that are only rounding errors. `size` has the size of the numbers whose sum is a row. A later measurement
/// would count such a row as a direction that it sees.
fn without_rounding(mut unknown: Mat, size: &Vector) -> Mat {
    for i in 0..unknown.nrows() {
        if unknown.row(i).norm() <= 1e-13 * size[i] {
            unknown.row_mut(i).fill(0.0);
        }
    }
    unknown
}
/// Solves `L x = b` with a lower triangular matrix.
pub(crate) fn solve_lower(l: &Mat, b: &Mat) -> Mat {
    let mut x = b.clone();
    for i in 0..l.nrows() {
        for j in 0..x.ncols() {
            let mut v = x[(i, j)];
            for k in 0..i {
                v -= l[(i, k)] * x[(k, j)];
            }
            x[(i, j)] = v / l[(i, i)];
        }
    }
    x
}

/// Householder QR with column pivoting: `a[:, order] = q r` with a square q.
pub(crate) fn pivoted_qr(a: &Mat) -> (Mat, Mat, Vec<usize>) {
    let (m, n) = a.shape();
    let (mut r, mut q) = (a.clone(), mat::eye(m));
    let mut order: Vec<usize> = (0..n).collect();
    for k in 0..m.min(n) {
        let size = |r: &Mat, j: usize| r.view((k, j), (m - k, 1)).norm();
        let mut best = k;
        for j in k + 1..n {
            if size(&r, j) > size(&r, best) * (1.0 + 1e-14) {
                best = j;
            }
        }
        r.swap_columns(k, best);
        order.swap(k, best);
        let alpha = size(&r, k);
        if alpha == 0.0 {
            break;
        }
        let mut v: Vector = r.view((k, k), (m - k, 1)).column(0).into_owned();
        v[0] += alpha.copysign(v[0]);
        let vv = v.norm_squared();
        for j in k..n {
            let f = 2.0 * v.dot(&r.view((k, j), (m - k, 1)).column(0)) / vv;
            for i in 0..m - k {
                r[(k + i, j)] -= f * v[i];
            }
        }
        for i in k + 1..m {
            r[(i, k)] = 0.0;
        }
        for i in 0..m {
            let f = 2.0 * (0..m - k).map(|j| q[(i, k + j)] * v[j]).sum::<f64>() / vv;
            for j in 0..m - k {
                q[(i, k + j)] -= f * v[j];
            }
        }
    }
    (q, r, order)
}

/// A covariance, stored as a square root S with `P = S Sᵀ`, and directions D about which nothing is known.
#[derive(Debug, Clone, PartialEq)]
pub struct Covariance {
    root: Mat,
    unknown: Mat,
    /// The parts that come from a noise estimate, as pairs of the estimate and the matrix M of the part `M Σ Mᵀ`. A filter uses them to improve the
    /// estimates.
    sources: Vec<(NoiseEstimate, Mat)>,
}

/// Values that describe a covariance of n coordinates: a [`Covariance`], a matrix, a list of variances, one variance, `()` for zero, or a
/// [`NoiseEstimate`].
pub trait IntoCovariance {
    fn into_covariance(self, dimension: usize) -> Result<Covariance>;
    /// The number of coordinates of a noise that is repeated for each object.
    #[doc(hidden)]
    fn object_dimension(&self) -> Option<usize> {
        None
    }
}
fn sized(p: Covariance, dimension: usize) -> Result<Covariance> {
    if p.dimension() != dimension {
        return value_err(format!("expected a covariance of {dimension} coordinates, not of {}", p.dimension()));
    }
    Ok(p)
}
impl IntoCovariance for () {
    fn into_covariance(self, n: usize) -> Result<Covariance> {
        Ok(Covariance::zero(n))
    }
}
impl IntoCovariance for Covariance {
    fn into_covariance(self, n: usize) -> Result<Covariance> {
        sized(self, n)
    }
}
impl IntoCovariance for &Covariance {
    fn into_covariance(self, n: usize) -> Result<Covariance> {
        sized(self.clone(), n)
    }
}
impl IntoCovariance for &Mat {
    fn into_covariance(self, n: usize) -> Result<Covariance> {
        sized(Covariance::from_matrix(self)?, n)
    }
}
impl IntoCovariance for f64 {
    fn into_covariance(self, n: usize) -> Result<Covariance> {
        vec![self; n].as_slice().into_covariance(n)
    }
}
impl IntoCovariance for &[f64] {
    fn into_covariance(self, n: usize) -> Result<Covariance> {
        if self.iter().any(|v| *v < 0.0) {
            return value_err("a variance must not be negative");
        }
        sized(Covariance::from_deviations(&self.iter().map(|v| v.sqrt()).collect::<Vec<_>>())?, n)
    }
}

impl Covariance {
    /// The covariance `S Sᵀ` with unknown directions, the columns of a matrix.
    pub fn new(root: Mat, unknown: Mat) -> Result<Self> {
        if unknown.nrows() != root.nrows() {
            return value_err("the unknown directions need one row for each coordinate");
        }
        if !mat::all_finite(&root) || !mat::all_finite(&unknown) {
            return value_err("the root must be finite");
        }
        Ok(Self { root, unknown, sources: vec![] })
    }
    pub fn from_root(root: Mat) -> Result<Self> {
        let n = root.nrows();
        Self::new(root, Mat::zeros(n, 0))
    }
    /// The covariance with a symmetric positive semidefinite matrix.
    pub fn from_matrix(p: &Mat) -> Result<Self> {
        let n = p.nrows();
        if p.ncols() != n {
            return value_err("a covariance must be a square matrix");
        }
        let unit: Vec<f64> = (0..n).map(|i| if p[(i, i)] > 0.0 { p[(i, i)].sqrt() } else { 1.0 }).collect();
        let scaled = Mat::from_fn(n, n, |i, j| p[(i, j)] / unit[i] / unit[j]);
        if !(&scaled - scaled.transpose()).iter().all(|x| x.abs() <= 1e-8) {
            return value_err("a covariance must be symmetric");
        }
        let (values, vectors) = mat::eigh(&((&scaled + scaled.transpose()) * 0.5));
        let largest = values.iter().fold(1.0f64, |m, v| m.max(*v));
        if values.iter().any(|v| *v < -1e-10 * largest) {
            return value_err("a covariance must not have negative eigenvalues");
        }
        // An eigenvalue below the rounding error of the matrix is zero.
        let size = |v: f64| if v > 1e-15 * n as f64 { v.sqrt() } else { 0.0 };
        Self::from_root(compress(&Mat::from_fn(n, n, |i, j| unit[i] * vectors[(i, j)] * size(values[j]))))
    }
    /// Independent coordinates with these standard deviations.
    pub fn from_deviations(deviations: &[f64]) -> Result<Self> {
        if deviations.iter().any(|v| *v < 0.0) {
            return value_err("a standard deviation must not be negative");
        }
        Self::from_root(mat::diag(&Vector::from_column_slice(deviations)))
    }
    /// The covariance of an exact quantity.
    pub fn zero(dimension: usize) -> Self {
        Self { root: Mat::zeros(dimension, 0), unknown: Mat::zeros(dimension, 0), sources: vec![] }
    }
    /// Nothing is known about any coordinate.
    pub fn unknown_all(dimension: usize) -> Self {
        Self::unknown_in(&mat::eye(dimension))
    }
    /// Nothing is known about the given directions (the columns of a matrix). The rest is exact.
    pub fn unknown_in(directions: &Mat) -> Self {
        Self { root: Mat::zeros(directions.nrows(), 0), unknown: directions.clone(), sources: vec![] }
    }

    /// The covariance `S Sᵀ` that is the part `M Σ Mᵀ` of an estimate.
    pub(crate) fn with_source(root: Mat, estimate: NoiseEstimate, matrix: Mat) -> Self {
        Self { unknown: Mat::zeros(root.nrows(), 0), root, sources: vec![(estimate, matrix)] }
    }
    pub(crate) fn sources(&self) -> &[(NoiseEstimate, Mat)] {
        &self.sources
    }
    /// The covariance with the present values of the estimates, if all its parts come from them.
    pub(crate) fn refreshed(&self) -> Self {
        let parts: Vec<Mat> = self.sources.iter().map(|(e, m)| m * e.root()).collect();
        Self { root: compress(&mat::hstack(&parts.iter().collect::<Vec<_>>(), self.dimension())), ..self.clone() }
    }
    /// The same covariance without a connection to a noise estimate.
    pub fn fixed(&self) -> Self {
        Self { root: self.root.clone(), unknown: self.unknown.clone(), sources: vec![] }
    }

    pub fn root(&self) -> &Mat {
        &self.root
    }
    pub fn unknown(&self) -> &Mat {
        &self.unknown
    }
    pub fn dimension(&self) -> usize {
        self.root.nrows()
    }
    /// False if nothing is known about some direction.
    pub fn is_finite(&self) -> bool {
        self.unknown.ncols() == 0
    }
    /// `S Sᵀ`. An error if a direction is unknown.
    pub fn matrix(&self) -> Result<Mat> {
        if !self.is_finite() {
            return value_err("the covariance has directions about which nothing is known");
        }
        Ok(&self.root * self.root.transpose())
    }
    /// The standard deviation of each coordinate, infinite if an unknown direction moves it.
    pub fn deviations(&self) -> Vector {
        let size = row_norms(&self.unknown);
        let limit = 1e-12 * size.iter().copied().fold(0.0, f64::max);
        row_norms(&self.root).zip_map(&size, |d, s| if s > limit { f64::INFINITY } else { d })
    }
    /// A matrix W with `|W e|² = eᵀ P⁻¹ e`. It has no rows for unknown directions, which count as zero. An error if some direction is
    /// exact.
    pub fn whitening(&self) -> Result<Mat> {
        let n = self.dimension();
        let exact = || value_err("an exact direction has no weight");
        let size = row_norms(&mat::hstack(&[&self.root, &self.unknown], n));
        if n == 0 || size.iter().any(|s| *s == 0.0) {
            return exact();
        }
        let (s, d) = (divide_rows(&self.root, &size), divide_rows(&self.unknown, &size));
        let mut rest = mat::eye(n);
        if d.ncols() > 0 {
            let svd = mat::svd_full_accurate(&d);
            let rank = svd.s.iter().filter(|t| **t > 1e-13).count();
            rest = mat::col_range(&svd.u, rank, n).transpose();
        }
        let root = compress(&(&rest * s));
        let k = rest.nrows();
        if root.ncols() < k || k > 0 && *mat::singular_values(&root).last().unwrap() <= 1e-13 {
            return exact();
        }
        let w = solve_lower(&root, &rest);
        Ok(Mat::from_fn(k, n, |i, j| w[(i, j)] / size[j]))
    }

    /// The covariance of `F x`.
    pub fn map(&self, f: &Mat) -> Self {
        let mut unknown = f * &self.unknown;
        if unknown.ncols() > 0 && unknown.nrows() > 0 {
            // The directions that F removes, or that become dependent, leave the list.
            let size = (f.abs() * self.unknown.abs()).norm();
            let svd = mat::svd_full_accurate(&unknown);
            let rank = svd.s.iter().filter(|s| **s > 1e-13 * size).count();
            if rank < unknown.ncols() {
                unknown = Mat::from_fn(unknown.nrows(), rank, |i, j| svd.u[(i, j)] * svd.s[j]);
            }
            unknown = without_rounding(unknown, &(f.abs() * row_norms(&self.unknown)));
        } else {
            unknown = Mat::zeros(f.nrows(), 0);
        }
        Self { root: compress(&(f * &self.root)), unknown, sources: self.sources.iter().map(|(e, m)| (e.clone(), f * m)).collect() }
    }
    /// The covariance of the image of a random vector under an outermorphism. It is [`map`](Self::map) for its matrix.
    pub fn map_using(&self, f: &crate::Outermorphism) -> Self {
        self.map(f.matrix())
    }
    /// The covariance of the sum of two independent quantities.
    pub fn plus(&self, other: &Self) -> Self {
        let n = self.dimension();
        let mut unknown = mat::hstack(&[&self.unknown, &other.unknown], n);
        if !self.is_finite() && !other.is_finite() {
            unknown = Self::unknown_in(&unknown).map(&mat::eye(n)).unknown;
        }
        Self { root: compress(&mat::hstack(&[&self.root, &other.root], n)), unknown, sources: [&self.sources[..], &other.sources].concat() }
    }
    /// The covariance of some of the coordinates.
    pub fn block(&self, rows: &[usize]) -> Self {
        self.map(&Mat::from_fn(rows.len(), self.dimension(), |i, j| (rows[i] == j) as u8 as f64))
    }
    /// The covariance of independent quantities, one after the other.
    pub fn join(parts: &[&Self]) -> Self {
        let n = parts.iter().map(|p| p.dimension()).sum();
        let (mut sources, mut start) = (vec![], 0);
        for p in parts {
            for (e, m) in &p.sources {
                let mut whole = Mat::zeros(n, m.ncols());
                whole.rows_mut(start, m.nrows()).copy_from(m);
                sources.push((e.clone(), whole));
            }
            start += p.dimension();
        }
        Self {
            sources,
            root: block_diag(&parts.iter().map(|p| &p.root).collect::<Vec<_>>()),
            unknown: block_diag(&parts.iter().map(|p| &p.unknown).collect::<Vec<_>>()),
        }
    }
    /// `eᵀ P⁻¹ e`. Unknown directions count as zero. The result is infinite if the error leaves the range of P.
    pub fn normalized_square(&self, error: &Vector) -> f64 {
        let n = self.dimension();
        Conditioning::new(self, &mat::eye(n), &Self::zero(n)).and_then(|c| c.whiten(error, Some(&error.abs()))).map_or(f64::INFINITY, |y| y.norm_squared())
    }
    pub(crate) fn rows(&self, rows: &[usize]) -> Self {
        let sources = self.sources.iter().map(|(e, m)| (e.clone(), m.select_rows(rows))).collect();
        Self { root: self.root.select_rows(rows), unknown: self.unknown.select_rows(rows), sources }
    }
    /// The covariance after a multiplication of each coordinate by a factor, with the rows of the present root.
    pub(crate) fn scale_rows(&self, factors: &Vector) -> Self {
        let scaled = |m: &Mat| mat::scale_rows(m, factors);
        Self { root: scaled(&self.root), unknown: scaled(&self.unknown), sources: self.sources.iter().map(|(e, m)| (e.clone(), scaled(m))).collect() }
    }
}

/// The measurement `z = H x + v` of `x = x̂ + S u + D c`.
pub(crate) struct Conditioning {
    scale: Vector,
    first: Option<Mat>,
    rest: Mat,
    order: Vec<usize>,
    pub rank: usize,
    unknown_rank: usize,
    /// The transpose of the triangular factor, a lower triangular matrix.
    triangle: Mat,
    others: Mat,
    along: Mat,
    pub posterior: Covariance,
    log_volume: f64,
}
impl Conditioning {
    pub fn new(prior: &Covariance, h: &Mat, noise: &Covariance) -> Result<Self> {
        Self::with_shared(prior, h, noise, None)
    }
    /// `shared` is the derivative of the measurement by the numbers u, if the noise shares them with the state. Then H is used only for
    /// the unknown directions and for the size of the numbers.
    pub fn with_shared(prior: &Covariance, h: &Mat, noise: &Covariance, shared: Option<&Mat>) -> Result<Self> {
        if !noise.is_finite() {
            return value_err("the noise must have a finite covariance");
        }
        let (n, m, r) = (prior.dimension(), h.nrows(), &noise.root);
        let mut s = mat::hstack(&[&prior.root, &Mat::zeros(n, r.ncols())], n);
        // Rows of size 1. The size is the one before any cancellation, so a small remainder counts as zero.
        let (seen_part, size) = match shared {
            None => (h * &prior.root, h.abs() * row_norms(&prior.root)),
            Some(x) => (x.clone(), row_norms(x)),
        };
        let mut a = mat::hstack(&[&seen_part, r], m);
        let size = size + row_norms(r);
        let size_d = h.abs() * row_norms(&prior.unknown);
        let mut b = h * &prior.unknown;
        let seen: Vec<bool> = (0..m).map(|i| b.row(i).norm() > 1e-12 * size_d[i]).collect();
        let scale = Vector::from_fn(m, |i, _| {
            let v = if seen[i] { size_d[i] } else { size[i] };
            if v > 0.0 { v } else { 1.0 }
        });
        for i in (0..m).filter(|i| !seen[*i]) {
            b.row_mut(i).fill(0.0);
        }
        a = divide_rows(&a, &scale);
        b = divide_rows(&b, &scale);
        let (mut first, mut rest, mut unknown, mut unknown_rank, mut log_volume) = (None, mat::eye(m), prior.unknown.clone(), 0, 0.0);
        if seen.iter().any(|x| *x) {
            let d = mat::svd_full_accurate(&b);
            let rank = d.s.iter().filter(|t| **t > 1e-12).count();
            let v = d.vt.transpose();
            let back = Mat::from_fn(v.nrows(), rank, |i, j| v[(i, j)] / d.s[j]);
            let k = &unknown * back * mat::col_range(&d.u, 0, rank).transpose();
            rest = mat::col_range(&d.u, rank, m).transpose();
            s -= &k * &a;
            a = &rest * a;
            unknown = without_rounding(&unknown * mat::col_range(&v, rank, v.ncols()), &row_norms(&unknown));
            log_volume += d.s.iter().take(rank).map(|t| t.ln()).sum::<f64>();
            unknown_rank = rank;
            first = Some(k);
        }
        let k = a.ncols();
        let (q, rr, order) = pivoted_qr(&a.transpose());
        let rank = (0..k.min(a.nrows())).filter(|i| rr[(*i, *i)].abs() > RANK_TOLERANCE * k.max(m) as f64).count();
        let used: Vec<usize> = if first.is_some() || rank == m { (0..m).collect() } else { order[..rank].to_vec() };
        log_volume += (0..rank).map(|i| rr[(i, i)].abs().ln()).sum::<f64>() + used.iter().map(|i| scale[*i].ln()).sum::<f64>();
        Ok(Self {
            scale,
            first,
            rest,
            rank,
            unknown_rank,
            triangle: rr.view((0, 0), (rank, rank)).transpose(),
            others: rr.view((0, rank), (rank, rr.ncols() - rank)).transpose(),
            along: &s * mat::col_range(&q, 0, rank),
            posterior: Covariance { root: compress(&(&s * mat::col_range(&q, rank, k))), unknown, sources: vec![] },
            order,
            log_volume,
        })
    }
    /// The innovation in units of its standard deviations. An error if exact parts of the measurement contradict each other or the state.
    /// `size` has the size of the numbers whose difference is the innovation.
    pub fn whiten(&self, innovation: &Vector, size: Option<&Vector>) -> Result<Vector> {
        let columns = Mat::from_column_slice(innovation.len(), 1, innovation.as_slice());
        let size = size.map(|s| Mat::from_column_slice(s.len(), 1, s.as_slice()));
        Ok(self.whiten_columns(&columns, size.as_ref())?.column(0).into_owned())
    }
    /// The columns of the matrix are separate innovations.
    pub fn whiten_columns(&self, innovation: &Mat, size: Option<&Mat>) -> Result<Mat> {
        let e = (&self.rest * divide_rows(innovation, &self.scale)).select_rows(&self.order);
        let y = solve_lower(&self.triangle, &mat::row_range(&e, 0, self.rank));
        let left = mat::row_range(&e, self.rank, e.nrows()) - &self.others * &y;
        if left.nrows() > 0 {
            let full = size.map_or_else(|| innovation.abs(), |s| s + innovation.abs());
            let full = divide_rows(&full, &self.scale);
            for j in 0..left.ncols() {
                if left.column(j).amax() > CONTRADICTION * full.column(j).norm() {
                    return value_err("an exact measurement contradicts the state or another exact measurement");
                }
            }
        }
        Ok(y)
    }
    /// The change of the estimate.
    pub fn shift(&self, innovation: &Vector, whitened: &Vector) -> Vector {
        let d = &self.along * whitened;
        self.first.as_ref().map_or(d.clone(), |k| d + k * innovation.component_div(&self.scale))
    }
    /// The matrix K with `shift = K · innovation`.
    pub fn gain(&self) -> Mat {
        let (n, m) = (self.along.nrows(), self.scale.len());
        let mut k = self.first.clone().unwrap_or_else(|| Mat::zeros(n, m));
        if self.rank > 0 {
            k += &self.along * solve_lower(&self.triangle, &self.rest.select_rows(&self.order[..self.rank]));
        }
        Mat::from_fn(n, m, |i, j| k[(i, j)] / self.scale[j])
    }
    /// The matrix W with `whiten(e) = W e`. `Wᵀ W` is the inverse of the covariance S of the innovation, without the directions about which nothing was
    /// known before.
    pub fn whitening_matrix(&self) -> Mat {
        let w = solve_lower(&self.triangle, &self.rest.select_rows(&self.order[..self.rank]));
        Mat::from_fn(self.rank, self.scale.len(), |i, j| w[(i, j)] / self.scale[j])
    }
    /// The logarithm of the density of the measurement. A direction about which nothing was known before has no finite density. Its
    /// infinite constant is left out.
    pub fn log_likelihood(&self, whitened: &Vector) -> f64 {
        let freedom = (self.rank + self.unknown_rank) as f64;
        -0.5 * (whitened.norm_squared() + freedom * (2.0 * std::f64::consts::PI).ln()) - self.log_volume
    }
}
