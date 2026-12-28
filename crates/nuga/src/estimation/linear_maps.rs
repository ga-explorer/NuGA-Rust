//! Fits of linear maps, affine maps, homographies and cameras to measured points and lines (port of `estimation/linear_maps.py`).
use super::least_squares::{least_squares, LeastSquaresOptions};
use crate::error::{value_err, Result};
use crate::filtering::consistency::chi_squared_quantile;
use crate::calculus::spaces::SubspaceTangent;
use crate::filtering::{Covariance, Gaussian, IntoCovariance, RobustLoss, StateSpace, SubspaceStates};
use crate::geometry::{PGaGeometricSpace, PGaProjectiveMap};
use crate::mat::{self, Mat, Vector};
use crate::{Outermorphism, Space, Subspace};

const GOLDEN: f64 = 0.6180339887498949;

/// A fitted map `M`, which is an [`Outermorphism`] or a [`PGaProjectiveMap`], and its uncertainty.
#[derive(Debug, Clone)]
pub struct MapFitResult<M> {
    pub map: M,
    /// The covariance of the numbers of the matrix, row by row. It is singular if the matrix has fixed numbers or a fixed norm. It holds NaN if
    /// the data have no redundancy and no standard deviation was given.
    pub covariance: Mat,
    /// The differences between the image of each source point and its target, one column for each point.
    pub residuals: Mat,
    /// The distances of the two measured points of each line from the image of the source line, one column for each line.
    pub line_residuals: Mat,
    /// The weights of the robust loss, first for the points and then for the lines. A wrong measurement has a weight near 0.
    pub weights: Vec<f64>,
    /// The standard deviation of a measured number with the weight 1: the given one, or the one that the residuals show.
    pub standard_deviation: f64,
    pub is_converged: bool,
    pub iterations: usize,
}
impl<M> MapFitResult<M> {
    /// The root of the sum of the squared residuals, without weights.
    pub fn error(&self) -> f64 {
        self.residuals.norm().hypot(self.line_residuals.norm())
    }
}
impl MapFitResult<Outermorphism> {
    pub fn matrix(&self) -> &Mat {
        self.map.matrix()
    }
    /// The covariance of the image of an exact point, because of the uncertainty of the map.
    pub fn point_covariance(&self, point: &[f64]) -> Result<Mat> {
        let (m, n) = self.matrix().shape();
        if point.len() != n {
            return value_err(format!("Expected a point with {n} coordinates."));
        }
        let j = Mat::from_fn(m, m * n, |i, k| if k / n == i { point[k % n] } else { 0.0 });
        Ok(&j * &self.covariance * j.transpose())
    }
    /// The image of a subspace and its covariance, because of the uncertainty of the map and of the subspace.
    ///
    /// The result has the coordinates of [`SubspaceStates`] in the output space, whose metric must be positive definite. `covariance` is the one of
    /// the subspace in the same kind of coordinates in the input space, or `()` if the subspace is exact. The two errors are independent.
    pub fn subspace_covariance(&self, subspace: &Subspace, covariance: impl IntoCovariance) -> Result<Gaussian<SubspaceStates>> {
        blade_covariance(&self.map, &self.covariance, subspace, covariance)
    }
}
impl MapFitResult<PGaProjectiveMap> {
    /// The matrix of the map. The one of a homography or a camera has the norm 1, and the depths of the points are positive.
    pub fn matrix(&self) -> &Mat {
        self.map.matrix()
    }
    /// The covariance of the image of an exact point, because of the uncertainty of the map.
    pub fn point_covariance(&self, point: &[f64]) -> Result<Mat> {
        let n = self.matrix().ncols() - 1;
        if point.len() != n {
            return value_err(format!("Expected a point with {n} coordinates."));
        }
        let x = Vector::from_iterator(n + 1, point.iter().copied().chain([1.0]));
        let j = point_rows(self.matrix(), &x).1;
        Ok(&j * &self.covariance * j.transpose())
    }
    /// The image of a subspace and its covariance, because of the uncertainty of the map and of the subspace.
    ///
    /// The subspaces belong to Euclidean spaces of homogeneous coordinates: a point x is the vector `(x, 1)`, and a line is the span of two of them.
    /// The result has the coordinates of [`SubspaceStates`]. `covariance` is the one of the subspace in the same kind of coordinates, or `()` if the
    /// subspace is exact. The two errors are independent.
    pub fn subspace_covariance(&self, subspace: &Subspace, covariance: impl IntoCovariance) -> Result<Gaussian<SubspaceStates>> {
        let (m, n) = self.matrix().shape();
        let f = Outermorphism::from_matrix(&Space::euclidean(n)?, self.matrix(), Some(&Space::euclidean(m)?))?;
        blade_covariance(&f, &self.covariance, subspace, covariance)
    }
}
fn blade_covariance(f: &Outermorphism, map_covariance: &Mat, blade: &Subspace, covariance: impl IntoCovariance) -> Result<Gaussian<SubspaceStates>> {
    if !mat::all_finite(map_covariance) {
        return value_err("The covariance of the map is not known. Give the standard deviation of the measurements.");
    }
    let (a, q, k) = (f.matrix(), blade.basis_matrix(), blade.subspace_dimensions());
    let ((m, n), image, columns) = (a.shape(), f.map_subspace(blade)?, a * q);
    let (states, source) = (SubspaceStates::new(f.output_space(), k)?, SubspaceStates::new(f.input_space(), k)?);
    let rates = |changes: &[Mat]| {
        let t = SubspaceTangent::from_frame(image.clone(), blade.weight(), &columns, changes, &vec![0.0; changes.len()])?;
        Ok::<_, crate::NugaError>(states.read_rates(&t)?.1)
    };
    // The columns A q change by e_i q[j, :] for the number a[i, j].
    let by_map: Vec<Mat> = (0..m * n).map(|e| Mat::from_fn(m, k, |i, c| if i == e / n { q[(e % n, c)] } else { 0.0 })).collect();
    let by_blade: Vec<Mat> = source.with_rates(blade, &mat::eye(source.dimension()))?.basis_rates().iter().map(|d| a * d).collect();
    let result = Covariance::from_matrix(map_covariance)?.map(&rates(&by_map)?);
    let result = result.plus(&covariance.into_covariance(source.dimension())?.map(&rates(&by_blade)?));
    Gaussian::new(states, image, result)
}

// ----------------------------------------------------------------------------------------------------------- the residuals

/// The numbers of a matrix, row by row.
fn numbers(a: &Mat) -> Vector {
    Vector::from_iterator(a.len(), a.transpose().iter().copied())
}
fn matrix_of(a: &Vector, shape: (usize, usize)) -> Mat {
    Mat::from_row_slice(shape.0, shape.1, a.as_slice())
}
/// The image of a homogeneous point and its derivatives by the numbers of the matrix.
fn point_rows(a: &Mat, x: &Vector) -> (Vector, Mat) {
    let h = a * x;
    let (q, n) = (h.len() - 1, x.len());
    let u = Vector::from_fn(q, |i, _| h[i] / h[q]);
    // The change of the image is the change of h[..q] minus u times the one of the depth, divided by the depth.
    let j = Mat::from_fn(q, a.len(), |i, k| {
        let factor = if k / n == q { -u[i] } else if k / n == i { 1.0 } else { 0.0 };
        factor / h[q] * x[k % n]
    });
    (u, j)
}
/// The distances of two measured points from the image of the line x ∧ y, and their derivatives.
fn line_rows(a: &Mat, x: &Vector, y: &Vector, ends: &[Vector; 2]) -> (Vector, Mat) {
    let (p, q) = (a * x, a * y);
    let line = p.cross(&q);
    let size = line[0].hypot(line[1]);
    let distances = Vector::from_fn(2, |e, _| ends[e].dot(&line) / size);
    let unit = Vector::from_vec(vec![line[0] / size, line[1] / size, 0.0]);
    let n = x.len();
    let mut j = Mat::zeros(2, a.len());
    for (e, end) in ends.iter().enumerate() {
        let d = (end - &unit * distances[e]) / size;
        let (by_p, by_q) = (q.cross(&d), d.cross(&p));
        for k in 0..a.len() {
            j[(e, k)] = by_p[k / n] * x[k % n] + by_q[k / n] * y[k % n];
        }
    }
    (distances, j)
}

/// The points, the lines with two points each, and their weights. All matrices have one column for each point.
struct Measured<'a> {
    source: &'a Mat,
    target: &'a Mat,
    lines: (&'a Mat, &'a Mat),
    target_lines: (&'a Mat, &'a Mat),
    weights: Vec<f64>,
}
/// Points and lines in coordinates in which their centre is 0 and their size is about 1.
struct Data {
    to_source: Mat,
    to_target: Mat,
    x: Vec<Vector>,
    u: Vec<Vector>,
    /// The two points of each line, and the two measured ones.
    lines: Vec<([Vector; 2], [Vector; 2])>,
    scale: f64,
    weights: Vec<f64>,
    sizes: Vec<usize>,
    count: usize,
    shape: (usize, usize),
}
fn normalization(parts: &[&Mat], is_centered: bool) -> Result<Mat> {
    let n = parts[0].nrows();
    let x = mat::hstack(parts, n);
    let center = if is_centered { x.column_mean() } else { Vector::zeros(n) };
    let size = (x.column_iter().map(|c| (c - &center).norm_squared()).sum::<f64>() / x.ncols() as f64 / n as f64).sqrt();
    if !(size > 0.0 && size.is_finite()) {
        return value_err("The data must be finite, and they must not all be the same point.");
    }
    let mut t = mat::eye(n + 1) / size;
    (0..n).for_each(|i| t[(i, n)] = -center[i] / size);
    t[(n, n)] = 1.0;
    Ok(t)
}
/// The transformed homogeneous coordinates of the points in the columns.
fn homogeneous(t: &Mat, x: &Mat) -> Vec<Vector> {
    x.column_iter().map(|c| t * Vector::from_iterator(c.len() + 1, c.iter().copied().chain([1.0]))).collect()
}
impl Data {
    fn new(m: &Measured, is_centered: bool) -> Result<Self> {
        let (n, q) = (m.source.nrows(), m.target.nrows());
        let to_source = normalization(&[m.source, m.lines.0, m.lines.1], is_centered)?;
        let to_target = normalization(&[m.target, m.target_lines.0, m.target_lines.1], is_centered)?;
        let pairs = |t: &Mat, (a, b): (&Mat, &Mat)| homogeneous(t, a).into_iter().zip(homogeneous(t, b)).map(|(a, b)| [a, b]).collect::<Vec<_>>();
        let lines: Vec<_> = pairs(&to_source, m.lines).into_iter().zip(pairs(&to_target, m.target_lines)).collect();
        let sizes = [vec![q; m.source.ncols()], vec![2; lines.len()]].concat();
        Ok(Self {
            x: homogeneous(&to_source, m.source),
            u: homogeneous(&to_target, m.target).into_iter().map(|u| u.rows(0, q).into_owned()).collect(),
            lines,
            scale: to_target[(0, 0)],
            weights: m.weights.clone(),
            count: sizes.iter().sum(),
            sizes,
            shape: (q + 1, n + 1),
            to_source,
            to_target,
        })
    }
    fn is_finite(&self) -> bool {
        let ends = self.lines.iter().flat_map(|(a, b)| a.iter().chain(b));
        self.x.iter().chain(&self.u).chain(ends).all(|v| v.iter().all(|x| x.is_finite()))
    }
    /// For each object the rows of the linear equations `R vec(A) = 0`, divided by their standard deviations.
    fn equations(&self) -> Result<Vec<Mat>> {
        let (q, n) = (self.shape.0 - 1, self.shape.1);
        let mut result: Vec<Mat> = vec![];
        for ((x, u), w) in self.x.iter().zip(&self.u).zip(&self.weights) {
            let factor = |i: usize, k: usize| if k / n == q { u[i] } else if k / n == i { -1.0 } else { 0.0 };
            result.push(Mat::from_fn(q, (q + 1) * n, |i, k| w.sqrt() * (factor(i, k) * x[k % n])));
        }
        for ((points, ends), w) in self.lines.iter().zip(&self.weights[self.x.len()..]) {
            let line = ends[0].cross(&ends[1]);
            let size = line[0].hypot(line[1]);
            if !(size > 0.0) {
                return value_err("The two measured points of a line must be different.");
            }
            result.push(Mat::from_fn(2, 3 * n, |e, k| w.sqrt() / size * (line[k / n] * points[e][k % n])));
        }
        Ok(result)
    }
    /// The residuals and their derivatives in standard deviations, for each object.
    fn residuals(&self, a: &Mat) -> Vec<(Vector, Mat)> {
        let points = self.x.iter().zip(&self.u).map(|(x, u)| {
            let (v, j) = point_rows(a, x);
            (v - u, j)
        });
        let lines = self.lines.iter().map(|(points, ends)| line_rows(a, &points[0], &points[1], ends));
        points.chain(lines).zip(&self.weights).map(|((r, j), w)| (r * w.sqrt(), j * w.sqrt())).collect()
    }
}

// -------------------------------------------------------------------------------------------------------------- the method

/// The kind of matrix that a fit looks for.
enum MapFamily {
    /// Matrices `[[L, t], [0, 1]]`, where t is 0 for a linear map. `free` has one column for each free number.
    Linear { free: Mat, fixed: Vector },
    /// Matrices of norm 1.
    Projective,
}
impl MapFamily {
    fn linear(shape: (usize, usize), has_translation: bool) -> Self {
        let (q, n) = (shape.0 - 1, shape.1 - 1);
        let size = shape.0 * shape.1;
        let columns: Vec<usize> = (0..size).filter(|k| k / (n + 1) < q && (k % (n + 1) < n || has_translation)).collect();
        Self::Linear { free: mat::cols(&mat::eye(size), &columns), fixed: Vector::from_fn(size, |k, _| (k == size - 1) as u8 as f64) }
    }
    fn count(&self, shape: (usize, usize)) -> usize {
        match self {
            Self::Linear { free, .. } => free.ncols(),
            Self::Projective => shape.0 * shape.1 - 1,
        }
    }
    /// The steps that keep the kind of the matrix, in the columns.
    fn basis(&self, a: &Mat) -> Mat {
        match self {
            Self::Linear { free, .. } => free.clone(),
            // An orthonormal basis of the steps that keep the norm: the columns of a reflection.
            Self::Projective => {
                let v = numbers(a);
                let p = v.iamax();
                let mut w = v.clone();
                w[p] += 1f64.copysign(v[p]);
                (mat::eye(v.len()) - &w * (w.transpose() * (2.0 / w.norm_squared()))).remove_column(p)
            }
        }
    }
    fn solve(&self, equations: &[&Mat], shape: (usize, usize)) -> Option<Mat> {
        let size = shape.0 * shape.1;
        let rows = mat::vstack(equations, size);
        match self {
            Self::Linear { free, fixed } => {
                let (d, rank) = super::minimum_norm_solution(&(&rows * free), &-(&rows * fixed), 1e-12);
                (rank == free.ncols()).then(|| matrix_of(&(fixed + free * d), shape))
            }
            Self::Projective => {
                // Zero rows make the matrix square, so that the last singular vector exists.
                let missing = size.saturating_sub(rows.nrows());
                let d = mat::svd_accurate(&mat::vstack(&[&rows, &Mat::zeros(missing, size)], size));
                (d.s[size - 2] > 1e-12 * d.s[0]).then(|| matrix_of(&d.vt.row(size - 1).transpose(), shape))
            }
        }
    }
    fn move_by(&self, a: &Mat, step: &Vector) -> Mat {
        let b = a + matrix_of(&(self.basis(a) * step), a.shape());
        match self {
            Self::Linear { .. } => b,
            Self::Projective => &b / b.norm(),
        }
    }
}

/// Residuals whose sum of squares is the loss, and their derivatives.
fn robust(r: &Vector, rates: Option<&Mat>, deviation: f64, loss: Option<RobustLoss>) -> (Vector, Option<Mat>) {
    let (r, rates) = (r / deviation, rates.map(|j| j / deviation));
    let Some(loss) = loss else { return (r, rates) };
    let (s, m) = (r.norm_squared(), r.len());
    let weight = loss.weight(s, m);
    if s < 1e-14 {
        let k = weight.sqrt();
        return (r * k, rates.map(|j| j * k));
    }
    let cost = loss.cost(s, m);
    let k = (cost / s).sqrt();
    // The derivative of k by s is (w s - ρ) / (2 k s²).
    let rates = rates.map(|j| &j * k + &r * ((r.transpose() * &j) * ((weight * s - cost) / (k * s * s))));
    (r * k, rates)
}
fn median(mut x: Vec<f64>) -> f64 {
    if x.iter().any(|v| v.is_nan()) {
        return f64::NAN;
    }
    x.sort_by(f64::total_cmp);
    let n = x.len();
    if n % 2 == 1 { x[n / 2] } else { 0.5 * (x[n / 2 - 1] + x[n / 2]) }
}

/// How a fit treats the errors and when it stops.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MapFitOptions {
    /// Without a loss, all errors have a normal distribution. A loss, such as [`RobustLoss::student_t`], limits the influence of wrong
    /// measurements. The fit then starts from [`start_count`](Self::start_count) small sets of the data and takes the best one.
    pub loss: Option<RobustLoss>,
    /// The standard deviation of a measured number with the weight 1. If it is not given, the fit estimates it from the residuals.
    pub standard_deviation: Option<f64>,
    pub start_count: usize,
    pub max_iterations: usize,
    pub tolerance: f64,
}
impl Default for MapFitOptions {
    fn default() -> Self {
        Self { loss: None, standard_deviation: None, start_count: 200, max_iterations: 100, tolerance: 1e-10 }
    }
}

const UNDETERMINED: &str = "The data do not determine the map, for example because the points lie in a plane or on a line.";

/// A fit in the coordinates of [`Data`].
struct Fit {
    matrix: Mat,
    covariance: Mat,
    weights: Vec<f64>,
    deviation: f64,
    iterations: usize,
    is_converged: bool,
}
fn fit(data: &Data, family: &MapFamily, options: &MapFitOptions, deviation: Option<f64>) -> Result<Fit> {
    let (loss, unknown) = (options.loss, family.count(data.shape));
    if data.count < unknown {
        return value_err(format!("The map has {unknown} unknown numbers, but the data have only {}.", data.count));
    }
    if !data.is_finite() {
        return value_err("The data must be finite.");
    }
    let equations = data.equations()?;
    let units = data.sizes.iter().map(|m| Ok(chi_squared_quantile(0.5, *m)?.sqrt())).collect::<Result<Vec<f64>>>()?;
    let redundancy = data.count - unknown;
    // The standard deviation that explains the median of the errors, which up to half of the data cannot spoil.
    let median_deviation = |a: &Mat| {
        let lengths = data.residuals(a).iter().zip(&units).map(|(r, u)| r.0.norm() / u).collect();
        (median(lengths) * (data.count as f64 / redundancy.max(1) as f64).sqrt()).max(1e-12)
    };
    let quality = |a: &Mat, loss: RobustLoss| {
        let r = data.residuals(a);
        if r.iter().any(|x| x.0.iter().any(|v| !v.is_finite())) {
            return f64::INFINITY;
        }
        match deviation {
            None => median_deviation(a),
            Some(sigma) => r.iter().map(|x| loss.cost(x.0.norm_squared() / (sigma * sigma), x.0.len())).sum(),
        }
    };
    let mut start = family.solve(&equations.iter().collect::<Vec<_>>(), data.shape);
    if let Some(loss) = loss {
        // Small sets of objects, of which some have no wrong measurement. The numbers are the same in every language.
        let mut best = start.as_ref().map_or(f64::INFINITY, |a| quality(a, loss));
        let mut k = 0u64;
        for _ in 0..options.start_count {
            let (mut chosen, mut count) = (vec![], 0);
            while count < unknown {
                k += 1;
                let i = (equations.len() as f64 * ((k * k) as f64 * GOLDEN % 1.0)) as usize;
                if !chosen.contains(&i) {
                    chosen.push(i);
                    count += data.sizes[i];
                }
            }
            if let Some(candidate) = family.solve(&chosen.iter().map(|i| &equations[*i]).collect::<Vec<_>>(), data.shape) {
                let value = quality(&candidate, loss);
                if start.is_none() || value < best {
                    (start, best) = (Some(candidate), value);
                }
            }
        }
    }
    let Some(mut a) = start else { return value_err(UNDETERMINED) };
    let minimize = |a: Mat, sigma: f64| {
        let evaluate = |a: &Mat| {
            let basis = family.basis(a);
            let parts: Vec<_> = data.residuals(a).iter().map(|(r, j)| robust(r, Some(&(j * &basis)), sigma, loss)).collect();
            let r = Vector::from_iterator(data.count, parts.iter().flat_map(|p| p.0.iter().copied()));
            Ok((r, mat::vstack(&parts.iter().filter_map(|p| p.1.as_ref()).collect::<Vec<_>>(), unknown)))
        };
        let residuals = |a: &Mat| {
            let parts: Vec<_> = data.residuals(a).iter().map(|(r, _)| robust(r, None, sigma, loss).0).collect();
            Ok(Vector::from_iterator(data.count, parts.iter().flat_map(|p| p.iter().copied())))
        };
        let limits = LeastSquaresOptions {
            max_iterations: options.max_iterations,
            tolerance: options.tolerance,
            size: (data.count as f64).sqrt() / sigma,
        };
        least_squares(evaluate, residuals, |a, d| Ok(family.move_by(a, d)), a, limits)
    };
    let (mut sigma, mut iterations, mut is_converged);
    if loss.is_none() || deviation.is_some() {
        sigma = deviation.unwrap_or(1.0);
        let result = minimize(a, if loss.is_none() { 1.0 } else { sigma })?;
        (a, iterations, is_converged) = (result.state, result.iterations, result.is_converged);
    } else {
        (sigma, iterations, is_converged) = (median_deviation(&a), 0, false);
        for _ in 0..20 {
            let result = minimize(a, sigma)?;
            let last = sigma;
            (a, iterations, is_converged) = (result.state, iterations + result.iterations, result.is_converged);
            sigma = median_deviation(&a);
            if (sigma - last).abs() <= 1e-6 * last {
                break;
            }
        }
    }
    let r = data.residuals(&a);
    if loss.is_none() && deviation.is_none() {
        sigma = if redundancy > 0 { (r.iter().map(|x| x.0.norm_squared()).sum::<f64>() / redundancy as f64).sqrt() } else { f64::NAN };
    }
    let weight = |x: &Vector| loss.map_or(1.0, |loss| loss.weight(x.norm_squared() / (sigma * sigma), x.len()));
    let weights: Vec<f64> = r.iter().map(|x| weight(&x.0)).collect();
    let basis = family.basis(&a);
    let parts: Vec<Mat> = r.iter().zip(&weights).map(|(x, w)| &x.1 * &basis * w.sqrt()).collect();
    let d = mat::svd_accurate(&mat::vstack(&parts.iter().collect::<Vec<_>>(), unknown));
    if !(d.s[unknown - 1] > 1e-11 * d.s[0]) {
        return value_err(UNDETERMINED);
    }
    if redundancy == 0 && deviation.is_none() {
        sigma = f64::NAN;
    }
    let root = basis * mat::scale_cols(&d.vt.transpose(), &Vector::from_fn(unknown, |i, _| sigma / d.s[i]));
    Ok(Fit { matrix: a, covariance: &root * root.transpose(), weights, deviation: sigma, iterations, is_converged })
}

fn solve<M>(data: &Data, family: &MapFamily, options: &MapFitOptions, build: impl FnOnce(Mat, Mat) -> Result<(M, Mat)>) -> Result<MapFitResult<M>> {
    if options.standard_deviation.is_some_and(|s| !(s > 0.0)) {
        return value_err("The standard deviation must be positive.");
    }
    let mut result = fit(data, family, options, options.standard_deviation.map(|s| s * data.scale))?;
    let is_projective = matches!(family, MapFamily::Projective);
    if is_projective {
        let last = result.matrix.row(result.matrix.nrows() - 1).transpose();
        let sum: f64 = data.x.iter().chain(data.lines.iter().flat_map(|l| &l.0)).map(|x| x.dot(&last)).map(|h| if h == 0.0 { 0.0 } else { h.signum() }).sum();
        if sum < 0.0 {
            result.matrix.neg_mut();
        }
    }
    let back = mat::inv(&data.to_target)?;
    let mut matrix = &back * &result.matrix * &data.to_source;
    let mut turn = back.kronecker(&data.to_source.transpose());
    if is_projective {
        let size = matrix.norm();
        matrix /= size;
        let v = numbers(&matrix);
        turn = (&turn - &v * (v.transpose() * &turn)) / size;
    }
    let covariance = &turn * &result.covariance * turn.transpose();
    let r = data.residuals(&result.matrix);
    let unweighted: Vec<Vector> = r.iter().zip(&data.weights).map(|(x, w)| &x.0 / (w.sqrt() * data.scale)).collect();
    let (map, covariance) = build(matrix, (&covariance + covariance.transpose()) * 0.5)?;
    let points = data.x.len();
    Ok(MapFitResult {
        map,
        covariance,
        residuals: mat::column_stack(&unweighted[..points], data.shape.0 - 1),
        line_residuals: mat::column_stack(&unweighted[points..], 2),
        weights: result.weights,
        standard_deviation: result.deviation / data.scale,
        is_converged: result.is_converged,
        iterations: result.iterations,
    })
}

// ----------------------------------------------------------------------------------------------------------- the interface

fn check_rows(x: &Mat, n: usize, name: &str) -> Result<()> {
    if x.nrows() != n {
        return value_err(format!("The {name} must have columns of {n} numbers."));
    }
    Ok(())
}
fn check_weights(weights: Option<&[f64]>, count: usize) -> Result<Vec<f64>> {
    let w = weights.map_or_else(|| vec![1.0; count], |w| w.to_vec());
    if w.len() != count || !w.iter().all(|x| *x > 0.0 && x.is_finite()) {
        return value_err("Expected one positive weight for each object.");
    }
    Ok(w)
}

/// The linear map that takes the columns of `source` to the ones of `target` with the smallest errors.
///
/// The errors are differences of coordinates in the output space. `weights` has one number for each column.
///
/// ```
/// use nuga::estimation::{fit_outermorphism, MapFitOptions};
/// use nuga::{mat::from_row_slice, Space};
/// // Measured images of four vectors. The last one is wrong.
/// let source = from_row_slice(2, 6, &[1.0, 0.0, 1.0, 2.0, -1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 3.0]);
/// let target = from_row_slice(2, 6, &[2.0, 0.0, 2.0, 4.0, -2.0, 9.0, 0.0, 3.0, 3.0, 3.0, 3.0, 0.0]);
/// let options = MapFitOptions { loss: Some(nuga::filtering::RobustLoss::student_t(4.0)?), standard_deviation: Some(0.01), ..Default::default() };
/// let fit = fit_outermorphism(&Space::euclidean(2)?, &source, &target, None, None, &options)?;
/// assert!((fit.map.determinant()? - 6.0).abs() < 1e-3 && fit.weights[5] < 1e-3);
/// # Ok::<(), nuga::NugaError>(())
/// ```
pub fn fit_outermorphism(
    input_space: &Space, source: &Mat, target: &Mat, output_space: Option<&Space>, weights: Option<&[f64]>, options: &MapFitOptions,
) -> Result<MapFitResult<Outermorphism>> {
    let output = output_space.unwrap_or(input_space);
    let (q, n) = (output.dimensions(), input_space.dimensions());
    check_rows(source, n, "source")?;
    check_rows(target, q, "target")?;
    if source.ncols() != target.ncols() || source.ncols() == 0 {
        return value_err("Every source needs one target.");
    }
    let (none, no_target) = (Mat::zeros(n, 0), Mat::zeros(q, 0));
    let measured =
        Measured { source, target, lines: (&none, &none), target_lines: (&no_target, &no_target), weights: check_weights(weights, source.ncols())? };
    let data = Data::new(&measured, false)?;
    let keep: Vec<usize> = (0..q).flat_map(|i| (0..n).map(move |j| i * (n + 1) + j)).collect();
    solve(&data, &MapFamily::linear(data.shape, false), options, |a, c| {
        let map = Outermorphism::from_matrix(input_space, &a.view((0, 0), (q, n)).into_owned(), output_space)?;
        Ok((map, Mat::from_fn(keep.len(), keep.len(), |i, j| c[(keep[i], keep[j])])))
    })
}

/// The points and lines of a fit. The matrices have one column for each point.
///
/// The target i belongs to the source i. A line is given by two of its points, which are the columns with the same number in the two matrices of a
/// pair. The measured points of a line need not be the images of the given ones. Lines need a plane as the output space.
#[derive(Debug, Clone, Copy, Default)]
pub struct MapFitData<'a> {
    pub points: Option<(&'a Mat, &'a Mat)>,
    pub source_lines: Option<(&'a Mat, &'a Mat)>,
    pub target_lines: Option<(&'a Mat, &'a Mat)>,
    pub weights: Option<&'a [f64]>,
    pub line_weights: Option<&'a [f64]>,
}
impl<'a> MapFitData<'a> {
    /// Points and their images.
    pub fn from_points(source: &'a Mat, target: &'a Mat) -> Self {
        Self { points: Some((source, target)), ..Default::default() }
    }
    /// The same data together with lines and their images.
    pub fn with_lines(self, source: (&'a Mat, &'a Mat), target: (&'a Mat, &'a Mat)) -> Self {
        Self { source_lines: Some(source), target_lines: Some(target), ..self }
    }
}

/// Least-squares fits of affine maps, homographies and cameras.
///
/// The map is a homography if the spaces have the same dimension, and a camera if the output space has one dimension less. An affine fit finds an
/// affine map between any two spaces. The errors are distances in the output space.
///
/// ```
/// use nuga::estimation::{MapFitData, ProjectiveMapFit};
/// use nuga::{geometry::PGaGeometricSpace, mat::from_row_slice};
/// let plane = PGaGeometricSpace::create(2)?;
/// let source = from_row_slice(2, 5, &[0.0, 1.0, 1.0, 0.0, 0.5, 0.0, 0.0, 1.0, 1.0, 0.25]);
/// let h = plane.homography(&from_row_slice(3, 3, &[1.2, 0.1, 3.0, -0.2, 0.9, 1.0, 0.1, 0.05, 1.0]), None)?;
/// let target = h.map_points(&source)?;
/// let fit = ProjectiveMapFit::new(&plane, None).fit(&MapFitData::from_points(&source, &target))?;
/// assert!((fit.matrix() * h.matrix().norm() - h.matrix()).norm() < 1e-10);
/// # Ok::<(), nuga::NugaError>(())
/// ```
#[derive(Clone)]
pub struct ProjectiveMapFit {
    pub input_space: PGaGeometricSpace,
    pub output_space: PGaGeometricSpace,
    pub is_affine: bool,
    pub options: MapFitOptions,
}
impl ProjectiveMapFit {
    /// A fit of homographies or cameras. Without an output space, the map goes from a space to itself.
    pub fn new(input_space: &PGaGeometricSpace, output_space: Option<&PGaGeometricSpace>) -> Self {
        Self {
            input_space: input_space.clone(),
            output_space: output_space.unwrap_or(input_space).clone(),
            is_affine: false,
            options: MapFitOptions::default(),
        }
    }
    /// A fit of affine maps.
    pub fn affine(input_space: &PGaGeometricSpace, output_space: Option<&PGaGeometricSpace>) -> Self {
        Self { is_affine: true, ..Self::new(input_space, output_space) }
    }
    pub fn with_options(mut self, options: MapFitOptions) -> Self {
        self.options = options;
        self
    }
    /// The map that fits points and lines together.
    pub fn fit(&self, data: &MapFitData) -> Result<MapFitResult<PGaProjectiveMap>> {
        let (n, q) = (self.input_space.euclidean_space_base.dimensions(), self.output_space.euclidean_space_base.dimensions());
        let (none, no_target) = (Mat::zeros(n, 0), Mat::zeros(q, 0));
        let (source, target) = data.points.unwrap_or((&none, &no_target));
        check_rows(source, n, "source")?;
        check_rows(target, q, "target")?;
        let (lines, target_lines) = (data.source_lines.unwrap_or((&none, &none)), data.target_lines.unwrap_or((&no_target, &no_target)));
        for (pair, size) in [(lines, n), (target_lines, q)] {
            if pair.0.nrows() != size || pair.0.shape() != pair.1.shape() {
                return value_err(format!("The lines must have two points with {n} coordinates, and the measured lines two points with {q}."));
            }
        }
        let count = lines.0.ncols();
        if source.ncols() != target.ncols() || count != target_lines.0.ncols() || source.ncols() + count == 0 {
            return value_err("Every source needs one target.");
        }
        if count > 0 && q != 2 {
            return value_err("Lines need a plane as the output space.");
        }
        let weights = [check_weights(data.weights, source.ncols())?, check_weights(data.line_weights, count)?].concat();
        let data = Data::new(&Measured { source, target, lines, target_lines, weights }, true)?;
        let family = if self.is_affine { MapFamily::linear(data.shape, true) } else { MapFamily::Projective };
        solve(&data, &family, &self.options, |a, c| Ok((PGaProjectiveMap::new(&self.input_space, &self.output_space, &a)?, c)))
    }
}
