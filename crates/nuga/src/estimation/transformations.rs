//! Fits of motors, similarities and conformal maps to measured objects (port of `estimation/transformations.py`).
//!
//! Each step multiplies the transformation by the exponential of a small bivector, so the result is always a valid versor. The residuals are
//! Euclidean distances and differences of unit directions.
use super::least_squares::{least_squares, minimum_norm_solution, LeastSquaresOptions, LeastSquaresResult};
use crate::calculus::spaces::SimilitudeTangent;
use crate::error::{value_err, Result};
use crate::filtering::{Gaussian, MotorStates, Numbers, StateSpace, VersorGroup};
use crate::geometry::motions::row;
use crate::geometry::{EuclideanMotion, MotionModel, TransformationGroup, VelocityField};
use crate::mat::{self, Mat, Vector};
use crate::Similitude;

/// The result of a transformation fit.
#[derive(Debug, Clone)]
pub struct TransformationFitResult {
    /// The versor in the space of the fit.
    pub transformation: Similitude,
    /// The errors of the single coordinates, distances or directions, multiplied by the roots of the weights.
    pub residuals: Vector,
    /// A fit that does not converge returns the best transformation that it found.
    pub is_converged: bool,
    /// The number of steps from the best start.
    pub iterations: usize,
}
impl TransformationFitResult {
    /// The root of the sum of the squared residuals.
    pub fn error(&self) -> f64 {
        self.residuals.norm()
    }
}

// ------------------------------------------------------------------------------------------------------- maps and generators

/// The generator of a step on the null coordinates (v, w, s) of `v + w e_o + s e_∞`.
fn generator_matrix(f: &VelocityField, d: &Vector) -> Mat {
    let c = f.combined(d);
    let n = c.linear.ncols();
    let mut m = Mat::zeros(n + 2, n + 2);
    m.view_mut((0, 0), (n, n)).copy_from(&c.angular[0]);
    for i in 0..n {
        (m[(i, n)], m[(n + 1, i)]) = (c.linear[(0, i)], c.linear[(0, i)]);
        (m[(i, n + 1)], m[(n, i)]) = (c.special[(0, i)], c.special[(0, i)]);
    }
    (m[(n, n)], m[(n + 1, n + 1)]) = (-c.scale[0], c.scale[0]);
    m
}
/// The coordinates of a generator of a similarity on the null coordinates, the inverse of [`generator_matrix`].
fn read_generator(f: &VelocityField, m: &Mat) -> Vector {
    let n = m.nrows() - 2;
    let (a, w) = (m.view((0, n), (n, 1)), m.view((0, 0), (n, n)));
    Vector::from_fn(f.count(), |k, _| (f.linear.row(k) * a)[(0, 0)] + f.angular[k].dot(&w) / 2.0 + f.scale[k] * m[(n + 1, n + 1)])
}
/// The adjoint of a matrix in the metric of the null coordinates. It is the inverse of a conformal map.
fn metric_transpose(m: &Mat) -> Mat {
    let n = m.nrows() - 2;
    let (partner, sign) = (|i: usize| if i < n { i } else { 2 * n + 1 - i }, |i: usize| if i < n { 1.0 } else { -1.0 });
    Mat::from_fn(n + 2, n + 2, |i, j| sign(i) * sign(j) * m[(partner(j), partner(i))])
}
/// The matrix of `x ↦ s R x + t` on the null coordinates.
fn similarity(s: f64, r: &Mat, t: &Vector) -> Mat {
    let n = t.len();
    let mut m = Mat::zeros(n + 2, n + 2);
    m.view_mut((0, 0), (n, n)).copy_from(r);
    m.view_mut((0, n), (n, 1)).copy_from(&(t / s));
    m.view_mut((n + 1, 0), (1, n)).copy_from(&(t.transpose() * r));
    m[(n, n)] = 1.0 / s;
    m[(n + 1, n)] = t.norm_squared() / (2.0 * s);
    m[(n + 1, n + 1)] = s;
    m
}
fn decoded_similarity(m: &Mat) -> EuclideanMotion {
    let n = m.nrows() - 2;
    let w = m[(n, n)];
    EuclideanMotion { rotation: m.view((0, 0), (n, n)).into_owned(), translation: m.view((0, n), (n, 1)).column(0) / w, scaling_factor: 1.0 / w }
}

// ------------------------------------------------------------------------------------------------------------ pairs of objects

#[derive(Clone)]
enum Kind {
    Points,
    /// The radii of the sources and of the targets.
    Spheres(Vector, Vector),
    /// Lines or planes: the sources and the targets have unit directions d and e.
    Directed { d: Option<Mat>, e: Mat, factor: f64, is_line: bool },
}
/// Points, which can have a radius or a direction, and their targets, as columns.
#[derive(Clone)]
struct Pairs {
    x: Mat,
    y: Mat,
    roots: Vector,
    kind: Kind,
}
fn shifted(x: &Mat, origin: &Vector, unit: f64) -> Mat {
    Mat::from_fn(x.nrows(), x.ncols(), |i, j| (x[(i, j)] - origin[i]) / unit)
}
impl Pairs {
    fn weights(&self) -> Vector {
        self.roots.map(|r| r * r)
    }
    fn size(&self) -> f64 {
        let w = self.weights();
        let points: f64 = (0..w.len()).map(|j| w[j] * (self.x.column(j).norm_squared() + self.y.column(j).norm_squared())).sum();
        (points
            + match &self.kind {
                Kind::Points => 0.0,
                Kind::Spheres(_, s) => self.roots.component_mul(s).norm_squared(),
                Kind::Directed { .. } => w.sum(),
            })
        .sqrt()
    }
    /// The pairs in coordinates near the origin with size 1. The weight of the directions belongs to the original length unit.
    fn in_unit(&self, x0: &Vector, y0: &Vector, unit: f64) -> Self {
        let kind = match &self.kind {
            Kind::Points => Kind::Points,
            Kind::Spheres(r, s) => Kind::Spheres(r / unit, s / unit),
            Kind::Directed { d, e, factor, is_line } => Kind::Directed { d: d.clone(), e: e.clone(), factor: factor / unit, is_line: *is_line },
        };
        Self { x: shifted(&self.x, x0, unit), y: shifted(&self.y, y0, unit), roots: self.roots.clone(), kind }
    }
    /// The images of the points, or of the centres of spheres, and their weights.
    fn images(&self, m: &Mat) -> (Mat, Vector) {
        let n = self.x.nrows();
        let z = m * lifted(&self.x, if let Kind::Spheres(r, _) = &self.kind { Some(r) } else { None });
        let w = z.row(n).transpose();
        (Mat::from_fn(n, z.ncols(), |i, j| z[(i, j)] / w[j]), w)
    }
    /// The residuals, and their derivatives by the generators f.
    fn residuals(&self, m: &Mat, f: Option<&VelocityField>) -> (Vector, Option<Mat>) {
        let (n, count) = self.x.shape();
        let (y, w) = self.images(m);
        let point = |i: usize| mat::col(&y, i);
        let mut values: Vec<f64> = vec![];
        let mut rates: Vec<Mat> = vec![];
        let mut add = |value: Vector, rate: Option<Mat>, root: f64| {
            values.extend(value.iter().map(|x| x * root));
            rates.extend(rate.map(|r| r * root));
        };
        match &self.kind {
            Kind::Points => {
                for i in 0..count {
                    add(point(i) - self.y.column(i), f.map(|f| velocities(f, &point(i))), self.roots[i]);
                }
            }
            Kind::Spheres(r, s) => {
                let radius = |i: usize| r[i] / w[i].abs();
                // The image sphere of a conformal map has the centre velocity v(c) − ½ r² b and the radius rate (λ − b·c) r.
                for i in 0..count {
                    let rate = f.map(|f| velocities(f, &point(i)) - f.special.transpose() * (0.5 * radius(i).powi(2)));
                    add(point(i) - self.y.column(i), rate, self.roots[i]);
                }
                for i in 0..count {
                    let rate = f.map(|f| Mat::from_fn(1, f.count(), |_, k| radius(i) * (f.scale[k] - row(&f.special, k).dot(&point(i)))));
                    add(Vector::from_element(1, radius(i) - s[i]), rate, self.roots[i]);
                }
            }
            Kind::Directed { d, e, factor, is_line } => {
                for i in 0..count {
                    let part = |z: Mat| counting_part(e, *is_line, i, z);
                    let offset = Mat::from_column_slice(n, 1, (point(i) - self.y.column(i)).as_slice());
                    add(mat::col(&part(offset), 0), f.map(|f| part(velocities(f, &point(i)))), self.roots[i]);
                }
                if let Some(d) = d {
                    let d = m.view((0, 0), (n, n)) * d;
                    for i in 0..count {
                        let rate = f.map(|f| mat::column_stack(&f.angular.iter().map(|w| w * d.column(i)).collect::<Vec<_>>(), n));
                        add(d.column(i) - e.column(i), rate, factor * self.roots[i]);
                    }
                }
            }
        }
        (Vector::from_vec(values), f.map(|f| mat::vstack(&rates.iter().collect::<Vec<_>>(), f.count())))
    }
    fn starts(&self, group: TransformationGroup) -> Result<Vec<Mat>> {
        let w = self.weights();
        match &self.kind {
            Kind::Points => {
                let mut list = vec![best_similarity(&self.x, &self.y, &w, group, None)];
                list.extend(self.projective_start(group));
                Ok(list)
            }
            Kind::Spheres(r, s) => Ok(vec![best_similarity(&self.x, &self.y, &w, group, Some((r, s)))]),
            Kind::Directed { d, e, .. } => {
                let n = self.x.nrows();
                let rotations = match d {
                    _ if group == TransformationGroup::Translation => vec![mat::eye(n)],
                    Some(d) => vec![nearest_rotation(&(mat::scale_cols(e, &w) * d.transpose()))],
                    None => rotation_set(n, 12),
                };
                Ok(rotations.iter().map(|r| self.with_rotation(r, group)).collect())
            }
        }
    }
    /// The best translation and scaling factor for a rotation. The residuals are linear in both.
    fn with_rotation(&self, r: &Mat, group: TransformationGroup) -> Mat {
        let n = self.x.nrows();
        let Kind::Directed { e, is_line, .. } = &self.kind else { unreachable!() };
        if group == TransformationGroup::Rotation {
            return similarity(1.0, r, &Vector::zeros(n));
        }
        let (z, scales) = (r * &self.x, group == TransformationGroup::Similarity);
        let (mut a, mut b) = (vec![], vec![]);
        for i in 0..z.ncols() {
            let column = |m: &Mat| m.columns(i, 1).into_owned();
            let zi = column(&z);
            let lhs = if scales { mat::hstack(&[&mat::eye(n), &zi], n) } else { mat::eye(n) };
            let rhs = if scales { column(&self.y) } else { column(&self.y) - &zi };
            a.push(counting_part(e, *is_line, i, lhs) * self.roots[i]);
            b.push(counting_part(e, *is_line, i, rhs) * self.roots[i]);
        }
        let stack = |x: &[Mat]| mat::vstack(&x.iter().collect::<Vec<_>>(), x[0].ncols());
        let (u, _) = minimum_norm_solution(&stack(&a), &mat::col(&stack(&b), 0), 1e-10);
        similarity(if scales && u[n] > 1e-3 { u[n] } else { 1.0 }, r, &u.rows(0, n).into_owned())
    }
    /// A conformal map from the linear conditions Y ∼ M X on the null coordinates.
    fn projective_start(&self, group: TransformationGroup) -> Option<Mat> {
        let (n, k) = self.x.shape();
        if group != TransformationGroup::Conformal || k * (n + 1) < (n + 2) * (n + 2) - 1 {
            return None;
        }
        let (x, y) = (lifted(&self.x, None), lifted(&self.y, None));
        // The projector out of Y must vanish on M X.
        let rows: Vec<Mat> = (0..k).map(|i| {
            let (x, y) = (mat::col(&x, i), mat::col(&y, i));
            let across = mat::eye(n + 2) - &y * y.transpose() / y.norm_squared();
            (x.transpose() * (self.roots[i] / x.norm())).kronecker(&across)
        }).collect();
        let d = mat::svd_full(&mat::vstack(&rows.iter().collect::<Vec<_>>(), (n + 2) * (n + 2)));
        let last: Vec<f64> = d.vt.row(d.vt.nrows() - 1).iter().copied().collect();
        let mut m = Mat::from_column_slice(n + 2, n + 2, &last);
        let size = (metric_transpose(&m) * &m).trace() / (n + 2) as f64;
        if !(size > 0.0) {
            return None;
        }
        m /= size.sqrt();
        if (&m * &x).row(n).sum() < 0.0 {
            m = -m;
        }
        // Newton steps to the nearest matrix that keeps the metric
        for _ in 0..30 {
            if !mat::all_finite(&m) || !(mat::cond(&m) <= 1e8) {
                return None;
            }
            let step = (metric_transpose(&mat::inv(&m).ok()?) - &m) * 0.5;
            m += &step;
            if step.norm() <= 1e-14 * m.norm() {
                return Some(m);
            }
        }
        None
    }
}
fn lifted(x: &Mat, radii: Option<&Vector>) -> Mat {
    let n = x.nrows();
    Mat::from_fn(n + 2, x.ncols(), |i, j| match i {
        i if i < n => x[(i, j)],
        i if i == n => 1.0,
        _ => (x.column(j).norm_squared() - radii.map_or(0.0, |r| r[j] * r[j])) / 2.0,
    })
}
/// The velocity of a point for each generator, as columns.
fn velocities(f: &VelocityField, y: &Vector) -> Mat {
    let columns: Vec<Vector> = (0..f.count()).map(|k| {
        let b = row(&f.special, k);
        let along = b.dot(y);
        row(&f.linear, k) + &f.angular[k] * y + y * f.scale[k] + b * (y.norm_squared() / 2.0) - y * along
    }).collect();
    mat::column_stack(&columns, y.len())
}
/// The part of the columns of z that counts for the target i: across a line, or along the normal of a plane.
fn counting_part(e: &Mat, is_line: bool, i: usize, z: Mat) -> Mat {
    let e = e.columns(i, 1);
    let along = e.transpose() * &z;
    if is_line { &z - e * along } else { along }
}

// -------------------------------------------------------------------------------------------------------------------- starts

/// The rotation R with the largest `tr(Rᵀ M)`.
fn nearest_rotation(m: &Mat) -> Mat {
    let mut d = mat::svd_full(m);
    if mat::det(&d.u) * mat::det(&d.vt) < 0.0 {
        let last = d.u.ncols() - 1;
        d.u.column_mut(last).neg_mut();
    }
    d.u * d.vt
}
/// The optimal translation, rotation, rigid motion or similarity between points.
fn best_similarity(x: &Mat, y: &Mat, w: &Vector, group: TransformationGroup, radii: Option<(&Vector, &Vector)>) -> Mat {
    let (n, total) = (x.nrows(), w.sum());
    let mean = |x: &Mat| if group == TransformationGroup::Rotation { Vector::zeros(n) } else { x * w / total };
    let (a, b) = (mean(x), mean(y));
    if group == TransformationGroup::Translation {
        return similarity(1.0, &mat::eye(n), &(b - a));
    }
    let (p, q) = (shifted(x, &a, 1.0), shifted(y, &b, 1.0));
    let m = mat::scale_cols(&q, w) * p.transpose();
    let (rotation, mut scale) = (nearest_rotation(&m), 1.0);
    if group.has_scale() {
        let (mut top, mut bottom) = (rotation.dot(&m), p.column_iter().zip(w.iter()).map(|(p, w)| w * p.norm_squared()).sum::<f64>());
        if let Some((r, s)) = radii {
            top += (0..w.len()).map(|i| w[i] * r[i] * s[i]).sum::<f64>();
            bottom += (0..w.len()).map(|i| w[i] * r[i] * r[i]).sum::<f64>();
        }
        if top > 0.0 && bottom > 0.0 {
            scale = top / bottom;
        }
    }
    let t = b - &rotation * a * scale;
    similarity(scale, &rotation, &t)
}
/// The identity and a fixed set of rotations that covers the group.
fn rotation_set(n: usize, count: usize) -> Vec<Mat> {
    if n == 2 {
        return (0..6).map(|k| {
            let (s, c) = (std::f64::consts::PI / 3.0 * k as f64).sin_cos();
            Mat::from_row_slice(2, 2, &[c, -s, s, c])
        }).collect();
    }
    let mut result = vec![mat::eye(n)];
    if n == 1 {
        return result;
    }
    // The fractions of k² φ look random, and every language gives the same numbers.
    let number = |k: usize| {
        let k = (k + 1) as f64;
        (k * k * 0.618_033_988_749_894_9) % 1.0 - 0.5
    };
    for i in 0..count - 1 {
        // The candidate farthest from the rotations so far
        let mut best: Option<(f64, Mat)> = None;
        for j in 0..20 {
            let c = nearest_rotation(&Mat::from_fn(n, n, |a, b| number((20 * i + j) * n * n + a * n + b)));
            let near = result.iter().map(|r| c.dot(r)).fold(f64::NEG_INFINITY, f64::max);
            if best.as_ref().is_none_or(|b| near < b.0) {
                best = Some((near, c));
            }
        }
        result.push(best.unwrap().1);
    }
    result
}

// ------------------------------------------------------------------------------------------------------------------ the fits

/// The residuals of an uncertain estimate.
#[derive(Clone)]
struct Prior<G: MotionModel> {
    estimate: Gaussian<MotorStates<G>>,
    factor: Mat,
}
impl<G: MotionModel> Prior<G> {
    /// The residuals, and their derivatives by a velocity of the world.
    fn residuals(&self, versor: &Similitude, with_rates: bool) -> Result<(Vector, Option<Mat>)> {
        let (s, mean) = (self.estimate.states(), self.estimate.mean());
        let d = s.difference(mean, versor)?;
        if !with_rates {
            return Ok((&self.factor * d, None));
        }
        let mut rates = mat::inv(&s.move_derivative(mean, &d)?)?;
        if s.side() == Some(crate::filtering::ErrorSide::Body) {
            rates *= s.adjoint_matrix(&versor.get_inverse()?)?;
        }
        Ok((&self.factor * d, Some(&self.factor * rates)))
    }
}

/// Least-squares fits of the transformations of a group in a geometric space.
///
/// A PGA space has the translations, the rotations about the origin and the rigid motions. A conformal space has all groups. Points and
/// directions are the columns of matrices. The target j belongs to the source j.
///
/// Without a start, the fits of points, spheres, lines and planes start from a closed-form estimate. The fits of points to planes and of a
/// function choose the best `start_count` rotations of a fixed set, start from each of them and return the best result.
///
/// ```
/// use nuga::estimation::TransformationFit;
/// use nuga::geometry::{PGaGeometricSpace, TransformationGroup};
/// use nuga::mat::from_row_slice;
/// let pga = PGaGeometricSpace::create(3)?;
/// let fit = TransformationFit::new(&pga, TransformationGroup::Rigid)?;
/// let source = from_row_slice(3, 4, &[0., 1., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1.]);
/// let target = source.map(|x| x + 2.0);
/// let result = fit.points(&source, &target, None, None)?;
/// assert!((pga.decode_motion(&result.transformation)?.translation[0] - 2.0).abs() < 1e-12);
/// # Ok::<(), nuga::NugaError>(())
/// ```
#[derive(Clone)]
pub struct TransformationFit<G: MotionModel> {
    model: G,
    group: TransformationGroup,
    max_iterations: usize,
    tolerance: f64,
    start_count: usize,
    fields: VelocityField,
    prior: Option<Prior<G>>,
}
impl<G: MotionModel> TransformationFit<G> {
    pub fn new(model: &G, group: TransformationGroup) -> Result<Self> {
        if group.has_scale() && !model.is_conformal() {
            return value_err("PGA versors are Euclidean motions. Use a conformal space for this group.");
        }
        let fields = VelocityField::of_group(group, model.euclidean().dimensions());
        Ok(Self { model: model.clone(), group, max_iterations: 100, tolerance: 1e-10, start_count: 8, fields, prior: None })
    }
    /// Sets the limit of the iterations, and the fraction of the residuals that a converged fit can still explain.
    pub fn with_limits(mut self, max_iterations: usize, tolerance: f64) -> Self {
        (self.max_iterations, self.tolerance) = (max_iterations, tolerance);
        self
    }
    pub fn with_start_count(mut self, count: usize) -> Self {
        self.start_count = count.max(1);
        self
    }
    /// States what is known about the transformation before the fit, for the same space and group.
    ///
    /// Its error in standard deviations joins the residuals as the last ones, so the weights of the objects should be the inverse variances of
    /// their coordinates. The covariance can have unknown directions but no exact ones.
    pub fn with_prior(mut self, prior: &Gaussian<MotorStates<G>>) -> Result<Self> {
        let s = prior.states();
        if s.group() != self.group || !s.model().blade_space().is_same_metric(self.model.blade_space()) {
            return value_err("the prior must be an uncertain versor of the space and the group of the fit");
        }
        self.prior = Some(Prior { factor: prior.covariance().whitening()?, estimate: prior.clone() });
        Ok(self)
    }

    fn n(&self) -> usize {
        self.model.euclidean().dimensions()
    }
    fn pairs(&self, x: &Mat, y: &Mat, weights: Option<&[f64]>, kind: Kind) -> Result<Pairs> {
        let k = x.ncols();
        for m in [Some(x), Some(y)].into_iter().chain(match &kind {
            Kind::Directed { d, e, .. } => [d.as_ref(), Some(e)],
            _ => [None, None],
        }).flatten() {
            if m.nrows() != self.n() || m.ncols() == 0 {
                return value_err(format!("expected {} numbers for each object", self.n()));
            }
            if m.ncols() != k {
                return value_err("the source and the target need the same number of objects");
            }
        }
        let w = weights.map_or(Vector::from_element(k, 1.0), Vector::from_column_slice);
        if w.len() != k || w.iter().any(|w| !(*w >= 0.0)) || w.iter().all(|w| *w == 0.0) {
            return value_err("expected one weight for each pair, at least one of them positive");
        }
        if let Kind::Spheres(r, s) = &kind {
            if r.len() != k || s.len() != k {
                return value_err("the source and the target need the same number of objects");
            }
            if r.iter().chain(s.iter()).any(|r| !(*r >= 0.0)) {
                return value_err("a radius must not be negative");
            }
        }
        Ok(Pairs { x: x.clone(), y: y.clone(), roots: w.map(f64::sqrt), kind })
    }
    /// Moves points to points. The residuals are the coordinates of the differences.
    pub fn points(&self, source: &Mat, target: &Mat, weights: Option<&[f64]>, start: Option<&Similitude>) -> Result<TransformationFitResult> {
        self.fit(self.pairs(source, target, weights, Kind::Points)?, start)
    }
    /// Moves points to hyperplanes. The residuals are the signed distances. A plane has any of its points and a normal of any length.
    pub fn points_to_planes(
        &self, points: &Mat, plane_points: &Mat, plane_normals: &Mat, weights: Option<&[f64]>, start: Option<&Similitude>,
    ) -> Result<TransformationFitResult> {
        let kind = Kind::Directed { d: None, e: unit_columns(plane_normals)?, factor: 1.0, is_line: false };
        self.fit(self.pairs(points, plane_points, weights, kind)?, start)
    }
    /// Moves lines to lines, given as a pair of points and directions.
    ///
    /// The residuals are the vector from the target line to the moved source point, and the difference of the unit directions times the root of
    /// `direction_weight`. The directions have an orientation.
    pub fn lines(
        &self, source: (&Mat, &Mat), target: (&Mat, &Mat), weights: Option<&[f64]>, direction_weight: f64, start: Option<&Similitude>,
    ) -> Result<TransformationFitResult> {
        self.directed(source, target, weights, direction_weight, true, start)
    }
    /// Moves hyperplanes to hyperplanes, given as a pair of points and normals.
    ///
    /// The residuals are the distance from the moved source point to the target plane, and the difference of the unit normals times the root of
    /// `normal_weight`. The normals have an orientation.
    pub fn planes(
        &self, source: (&Mat, &Mat), target: (&Mat, &Mat), weights: Option<&[f64]>, normal_weight: f64, start: Option<&Similitude>,
    ) -> Result<TransformationFitResult> {
        self.directed(source, target, weights, normal_weight, false, start)
    }
    fn directed(
        &self, (x, d): (&Mat, &Mat), (y, e): (&Mat, &Mat), weights: Option<&[f64]>, weight: f64, is_line: bool, start: Option<&Similitude>,
    ) -> Result<TransformationFitResult> {
        let kind = Kind::Directed { d: Some(unit_columns(d)?), e: unit_columns(e)?, factor: weight.sqrt(), is_line };
        self.fit(self.pairs(x, y, weights, kind)?, start)
    }
    /// Moves spheres to spheres, given as a pair of centres and radii. The residuals are the differences of the centres and of the radii.
    pub fn spheres(
        &self, source: (&Mat, &[f64]), target: (&Mat, &[f64]), weights: Option<&[f64]>, start: Option<&Similitude>,
    ) -> Result<TransformationFitResult> {
        let kind = Kind::Spheres(Vector::from_column_slice(source.1), Vector::from_column_slice(target.1));
        self.fit(self.pairs(source.0, target.0, weights, kind)?, start)
    }

    fn fit(&self, pairs: Pairs, start: Option<&Similitude>) -> Result<TransformationFitResult> {
        use TransformationGroup::*;
        let (group, n) = (self.group, self.n());
        if group == Conformal && matches!(pairs.kind, Kind::Directed { .. }) {
            return value_err("a conformal map does not keep lines and planes");
        }
        // Coordinates near the origin with size 1 keep the equations well conditioned.
        let (mut x0, mut y0, mut unit) = (Vector::zeros(n), Vector::zeros(n), 1.0);
        if matches!(group, Rigid | Similarity | Conformal) {
            let w = pairs.weights();
            let w = &w / w.sum();
            (x0, y0) = (&pairs.x * &w, &pairs.y * &w);
            let spread = shifted(&pairs.y, &y0, 1.0).column_iter().zip(w.iter()).map(|(y, w)| w * y.norm_squared()).sum::<f64>().sqrt();
            if spread > 1e-8 * (1.0 + y0.norm()) {
                unit = spread;
            }
        }
        let (to_local, back) = (similarity(1.0 / unit, &mat::eye(n), &(-&x0 / unit)), similarity(unit, &mat::eye(n), &y0));
        let local = pairs.in_unit(&x0, &y0, unit);
        let localized = |versor: &Similitude| Ok(metric_transpose(&back) * self.to_null(versor)? * metric_transpose(&to_local));
        let mut list = match start {
            Some(x) => vec![localized(x)?],
            None => local.starts(group)?,
        };
        let mut size = pairs.size() / unit;
        let mut turn = Mat::zeros(0, 0);
        if let Some(p) = &self.prior {
            if start.is_none() {
                list.push(localized(p.estimate.mean())?);
            }
            size = size.hypot((p.factor.nrows() as f64).sqrt() / unit);
            // The generators of the steps in the coordinates of the world
            let count = self.fields.count();
            let columns: Vec<Vector> = (0..count).map(|k| {
                let e = Vector::from_fn(count, |i, _| (i == k) as u8 as f64);
                read_generator(&self.fields, &(&back * generator_matrix(&self.fields, &e) * metric_transpose(&back)))
            }).collect();
            turn = mat::column_stack(&columns, count);
        }
        let evaluate = |m: &Mat, with_rates: bool| -> Result<(Vector, Option<Mat>)> {
            let (r, j) = local.residuals(m, with_rates.then_some(&self.fields));
            let Some(p) = &self.prior else { return Ok((r, j)) };
            let (r2, j2) = p.residuals(&self.from_null(&(&back * m * &to_local))?, with_rates)?;
            let r = Vector::from_iterator(r.len() + r2.len(), r.iter().copied().chain(r2.iter().map(|x| x / unit)));
            Ok((r, j.zip(j2).map(|(j, j2)| mat::vstack(&[&j, &(j2 * &turn / unit)], self.fields.count()))))
        };
        let step = |m: &Mat, d: &Vector| -> Result<Mat> {
            let m = mat::expm(&generator_matrix(&self.fields, d)) * m;
            if group != Conformal {
                return Ok(m);
            }
            // A map that moves some points nearly to infinity has large entries, and it cannot be stored accurately.
            if !(m.norm() <= 1e5) {
                return value_err("the step leaves the maps that can be stored");
            }
            // A Newton step to the nearest matrix that keeps the metric removes the rounding errors.
            let error = mat::eye(n + 2) - metric_transpose(&m) * &m;
            Ok(&m + &m * error * 0.5)
        };
        let best = self.best_fit(evaluate, step, list, size)?;
        Ok(TransformationFitResult {
            transformation: self.from_null(&(&back * &best.state * &to_local))?,
            residuals: best.residuals * unit,
            is_converged: best.is_converged,
            iterations: best.iterations,
        })
    }
    fn best_fit<X>(
        &self, evaluate: impl Fn(&X, bool) -> Result<(Vector, Option<Mat>)>, step: impl Fn(&X, &Vector) -> Result<X>, mut list: Vec<X>, size: f64,
    ) -> Result<LeastSquaresResult<X>> {
        if list.len() > self.start_count {
            let mut rated: Vec<(f64, X)> = list.into_iter().map(|x| Ok((evaluate(&x, false)?.0.norm(), x))).collect::<Result<_>>()?;
            rated.sort_by(|a, b| a.0.total_cmp(&b.0));
            list = rated.into_iter().take(self.start_count).map(|x| x.1).collect();
        }
        let options = LeastSquaresOptions { max_iterations: self.max_iterations, tolerance: self.tolerance, size };
        let mut best: Option<LeastSquaresResult<X>> = None;
        for start in list {
            let both = |x: &X| evaluate(x, true).map(|(r, j)| (r, j.unwrap()));
            let r = least_squares(both, |x| Ok(evaluate(x, false)?.0), &step, start, options)?;
            if best.as_ref().is_none_or(|b| !b.error().is_finite() || r.error() < b.error() * (1.0 - 1e-12)) {
                best = Some(r);
            }
            if best.as_ref().is_some_and(|b| b.is_converged && b.error() <= 1e-13 * size) {
                break;
            }
        }
        Ok(best.unwrap())
    }
    fn to_null(&self, versor: &Similitude) -> Result<Mat> {
        if self.group == TransformationGroup::Conformal {
            return self.model.null_matrix(versor);
        }
        let m = self.model.motion_of(versor)?;
        Ok(similarity(m.scaling_factor, &m.rotation, &m.translation))
    }
    fn from_null(&self, m: &Mat) -> Result<Similitude> {
        use TransformationGroup::*;
        if self.group == Conformal {
            return self.model.from_null_matrix(m);
        }
        let mut motion = decoded_similarity(m);
        match self.group {
            Translation => motion.rotation = mat::eye(self.n()),
            Rotation => motion.translation = Vector::zeros(self.n()),
            _ => {}
        }
        if self.group != Similarity {
            motion.scaling_factor = 1.0;
        }
        self.model.motion(&motion)
    }
    /// Minimises the sum of the squares of the numbers that a function of the versor returns.
    ///
    /// The function gets the versor with its rates and returns numbers with rates.
    pub fn by_function(&self, function: impl Fn(&SimilitudeTangent) -> Result<Numbers>, start: Option<&Similitude>) -> Result<TransformationFitResult> {
        let evaluate = |versor: &Similitude, _: bool| {
            let y = function(&self.model.with_velocity_field(versor, &self.fields)?)?;
            let Some(p) = &self.prior else { return Ok((y.value, Some(y.rates))) };
            let (r, j) = p.residuals(versor, true)?;
            let y = Numbers::join(&[&y, &Numbers::new(r, j.unwrap())?]);
            Ok((y.value, Some(y.rates)))
        };
        let step = |versor: &Similitude, d: &Vector| {
            let rate = self.model.with_velocity_field(versor, &self.fields.combined(d))?;
            self.model.blade_space().bivector(&rate.bivector_rates()[0])?.exp()?.compose(versor)
        };
        let turned = |rotation| self.model.motion(&EuclideanMotion { rotation, ..EuclideanMotion::identity(self.n()) });
        let list = match (start, &self.prior) {
            (Some(x), _) => vec![x.clone()],
            (None, prior) => {
                let rotations = if self.group == TransformationGroup::Translation { vec![mat::eye(self.n())] } else { rotation_set(self.n(), 12) };
                let mut list = rotations.into_iter().map(turned).collect::<Result<Vec<_>>>()?;
                list.extend(prior.iter().map(|p| p.estimate.mean().clone()));
                list
            }
        };
        let mut size = 0.0f64;
        for x in &list {
            size = size.max(evaluate(x, false)?.0.norm());
        }
        let best = self.best_fit(evaluate, step, list, size)?;
        Ok(TransformationFitResult { transformation: best.state, residuals: best.residuals, is_converged: best.is_converged, iterations: best.iterations })
    }
}
fn unit_columns(x: &Mat) -> Result<Mat> {
    let mut m = x.clone();
    for mut c in m.column_iter_mut() {
        let size = c.norm();
        if !(size > 0.0) {
            return value_err("a direction must not be zero");
        }
        c /= size;
    }
    Ok(m)
}
