//! Versors, blades and decoders of the geometric spaces for arguments with rates (port of `geometry/_rates.py`).
//!
//! The value of a result comes from the method of the geometric space. For encoders and versors the rates come from the velocity field of
//! the moving object. The general outer product would give the same rates with a larger error, because the vectors of an object far from
//! the origin are nearly parallel.
use std::f64::consts::PI;

use super::cga::CGaGeometricSpace;
use super::motions::{axis_rotation, compose_fields, plane_reflection, plane_rotation, row, rows, unit, EuclideanMotion, MotionModel, VelocityField};
use super::pga::PGaGeometricSpace;
use super::rounds::NullCoordinates;
use super::vectors::PolarAngle;
use crate::calculus::spaces::{IntoTangent, ScalarLike, SimilitudeTangent, SubspaceTangent, VectorTangent};
use crate::calculus::ScalarJet;
use crate::error::{value_err, Result};
use crate::mat::{self, Mat, Vector};
use crate::{Similitude, Space, Subspace};

/// The versors, blades and decoders of a geometric space for arguments that carry rates along `count` directions.
///
/// Positions and directions are vectors of the Euclidean space, plain or as a `VectorTangent`. Numbers and angles are plain or a
/// `ScalarJet`. Blades are plain or a `SubspaceTangent`. Plain arguments count as constants.
///
/// ```
/// use nuga::calculus::spaces::jacobian;
/// use nuga::geometry::{PGaCalculus, PGaGeometricSpace};
/// use nuga::Vector;
/// let pga = PGaGeometricSpace::create(3)?;
/// // How the point of a line nearest to the origin moves with a point of the line
/// let j = jacobian(
///     |p| {
///         let g = PGaCalculus::new(&pga, p.count());
///         g.decode_center(&g.line(p, &Vector::from_vec(vec![0.0, 0.0, 1.0]), 1.0)?, &Vector::zeros(3))
///     },
///     &nuga::calculus::spaces::SpaceVector::new(&pga.euclidean_space_base, &[1.0, 2.0, 5.0])?,
/// )?;
/// assert!((j[(0, 0)] - 1.0).abs() < 1e-14 && j[(2, 2)].abs() < 1e-14);
/// # Ok::<(), nuga::NugaError>(())
/// ```
#[derive(Clone)]
pub struct GeometryCalculus<G: MotionModel> {
    space: G,
    count: usize,
}
pub type PGaCalculus = GeometryCalculus<PGaGeometricSpace>;
pub type CGaCalculus = GeometryCalculus<CGaGeometricSpace>;

/// A value and its rates, one row for each direction.
type Rated = (Vector, Mat);

fn three(v: &Vector) -> Result<[f64; 3]> {
    match v.as_slice() {
        [x, y, z] => Ok([*x, *y, *z]),
        _ => value_err(format!("expected a 3-vector, got {} entries", v.len())),
    }
}
fn relative((w, dw): (f64, Vec<f64>)) -> Result<Vec<f64>> {
    if w == 0.0 && dw.iter().any(|d| *d != 0.0) {
        return value_err("the derivative of a zero blade has no factored form");
    }
    Ok(dw.iter().map(|d| if w == 0.0 { 0.0 } else { d / w }).collect())
}
fn sum(a: &[f64], b: &[f64]) -> Vec<f64> {
    a.iter().zip(b).map(|(x, y)| x + y).collect()
}
/// A basis vector and its multiples that cancel the rates ds of the offsets.
///
/// The offsets of planes far from the origin are large, and so are their rates. The span of the blade contains a vector with a large
/// offset, so a multiple of it can take their place. This changes the rates only inside the span. Without it, the projection out of the
/// span would lose digits.
fn largest_offset(offsets: &Vector, usable: impl Fn(usize) -> bool) -> Option<usize> {
    let size = |j: usize| if usable(j) { offsets[j].abs() } else { 0.0 };
    (0..offsets.len()).max_by(|a, b| size(*a).total_cmp(&size(*b))).filter(|j| size(*j) > 0.5)
}

impl<G: MotionModel> GeometryCalculus<G> {
    pub fn new(space: &G, count: usize) -> Self {
        Self { space: space.clone(), count }
    }
    /// The geometric space.
    pub fn space(&self) -> &G {
        &self.space
    }
    /// The number of directions.
    pub fn count(&self) -> usize {
        self.count
    }
    fn n(&self) -> usize {
        self.space.euclidean().dimensions()
    }
    fn vector(&self, x: impl IntoTangent<VectorTangent>) -> Result<Rated> {
        let t = x.into_tangent(self.space.euclidean(), self.count)?;
        Ok((t.value().clone(), t.rates().clone()))
    }
    fn number(&self, x: impl ScalarLike) -> Result<(f64, Vec<f64>)> {
        x.value_and_rates(self.count)
    }
    fn blade(&self, x: impl IntoTangent<SubspaceTangent>) -> Result<SubspaceTangent> {
        x.into_tangent(self.space.euclidean(), self.count)
    }
    /// A blade of the geometric space.
    fn element(&self, x: impl IntoTangent<SubspaceTangent>) -> Result<SubspaceTangent> {
        x.into_tangent(self.space.blade_space(), self.count)
    }
    fn tangent(&self, value: Vector, rates: Mat) -> Result<VectorTangent> {
        VectorTangent::new(self.space.euclidean(), value, rates)
    }
    /// The angular rates that turn the span of a blade.
    fn spin(&self, attitude: &SubspaceTangent) -> Vec<Mat> {
        let q = attitude.value().basis_matrix();
        attitude.basis_rates().iter().map(|n| n * q.transpose() - q * n.transpose()).collect()
    }
    fn still(&self) -> Vec<Mat> {
        vec![Mat::zeros(self.n(), self.n()); self.count]
    }
    /// The versor whose map moves the points with a velocity field.
    pub fn with_velocity_field(&self, versor: &Similitude, field: &VelocityField) -> Result<SimilitudeTangent> {
        self.space.with_velocity_field(versor, field)
    }

    // ------------------------------------------------------------------------------------------------------------ versors
    pub fn translation(&self, a: impl IntoTangent<VectorTangent>) -> Result<SimilitudeTangent> {
        let (a, da) = self.vector(a)?;
        let value = self.space.motion(&EuclideanMotion { rotation: mat::eye(a.len()), translation: a, scaling_factor: 1.0 })?;
        self.with_velocity_field(&value, &VelocityField::of_linear(da))
    }
    fn plane(&self, normal: impl IntoTangent<VectorTangent>, distance: impl ScalarLike) -> Result<(Mat, Vector, VelocityField)> {
        let ((n, dn), (d, dd)) = (self.vector(normal)?, self.number(distance)?);
        let s = self.space.plane_sign();
        plane_reflection(&n, &dn, s * d, &dd.iter().map(|x| s * x).collect::<Vec<_>>())
    }
    /// The reflection in a plane, with the sign convention of the space for the distance.
    pub fn hyper_plane_reflection(&self, normal: impl IntoTangent<VectorTangent>, distance: impl ScalarLike) -> Result<SimilitudeTangent> {
        let normal = normal.into_tangent(self.space.euclidean(), self.count)?;
        let value = self.space.plain_plane_reflection(normal.value().as_slice(), self.number(&distance)?.0)?;
        self.with_velocity_field(&value, &self.plane(normal, distance)?.2)
    }
    pub fn point_reflection(&self, point: impl IntoTangent<VectorTangent>) -> Result<SimilitudeTangent> {
        let (p, dp) = self.vector(point)?;
        self.with_velocity_field(&self.space.plain_point_reflection(p.as_slice())?, &VelocityField::of_linear(dp * 2.0))
    }
    fn turn_2d(&self, angle: impl ScalarLike) -> Result<(Mat, Vec<Mat>)> {
        let (t, dt) = self.number(angle)?;
        let e = |i: usize| Vector::from_fn(2, |j, _| if i == j { 1.0 } else { 0.0 });
        let zero = Mat::zeros(self.count, 2);
        plane_rotation(&e(0), &zero, &e(1), &zero, t, &dt, 0.0)
    }
    pub fn euclidean_rotation_around_point_2d(&self, point: impl IntoTangent<VectorTangent>, angle: impl ScalarLike) -> Result<SimilitudeTangent> {
        let (p, dp) = self.vector(point)?;
        let [x, y] = p.as_slice() else { return value_err("this method is only valid for 2D Euclidean spaces") };
        let value = self.space.plain_rotation_2d(&[*x, *y], PolarAngle::new(self.number(&angle)?.0))?;
        let (r, w) = self.turn_2d(angle)?;
        self.with_velocity_field(&value, &VelocityField::about_point(w, &r, &p, &dp))
    }
    fn turn_3d(&self, axis: &Rated, angle: impl ScalarLike) -> Result<(Mat, Vec<Mat>)> {
        three(&axis.0)?;
        let (t, dt) = self.number(angle)?;
        axis_rotation(&axis.0, &axis.1, t, &dt, self.space.blade_space().tolerances().zero)
    }
    pub fn euclidean_rotation_around_axis_3d(
        &self, point: impl IntoTangent<VectorTangent>, axis: impl IntoTangent<VectorTangent>, angle: impl ScalarLike,
    ) -> Result<SimilitudeTangent> {
        let (p, a) = (self.vector(point)?, self.vector(axis)?);
        let value = self.space.plain_rotation_3d(&three(&p.0)?, &three(&a.0)?, PolarAngle::new(self.number(&angle)?.0))?;
        let (r, w) = self.turn_3d(&a, angle)?;
        self.with_velocity_field(&value, &VelocityField::about_point(w, &r, &p.0, &p.1))
    }
    pub fn screw_motion_3d(
        &self, point: impl IntoTangent<VectorTangent>, axis: impl IntoTangent<VectorTangent>, angle: impl ScalarLike, distance: impl ScalarLike,
    ) -> Result<SimilitudeTangent> {
        let (p, a, (h, dh)) = (self.vector(point)?, self.vector(axis)?, self.number(distance)?);
        let value = self.space.plain_screw_motion(&three(&p.0)?, &three(&a.0)?, PolarAngle::new(self.number(&angle)?.0), h)?;
        let (r, w) = self.turn_3d(&a, angle)?;
        let (d, dd) = unit(&a.0, &a.1, 0.0)?;
        let step = dd * h + Vector::from_vec(dh) * d.transpose();
        self.with_velocity_field(&value, &VelocityField::about_point(w, &r, &p.0, &p.1).after_translation(&(d * h), &step))
    }
    /// A rotation of the Euclidean space, with the scaling factor 1, as a versor of the model.
    pub fn euclidean_rotation(&self, rotation: impl IntoTangent<SimilitudeTangent>) -> Result<SimilitudeTangent> {
        let r = rotation.into_tangent(self.space.euclidean(), self.count)?;
        let value = self.space.motion(&EuclideanMotion { rotation: r.value().get_isometry_matrix(), translation: Vector::zeros(self.n()), scaling_factor: 1.0 })?;
        self.with_velocity_field(&value, &VelocityField::of_angular(r.bivector_rates().to_vec(), self.n()))
    }
    /// The half turn about a line in three dimensions.
    pub fn line_reflection_3d(&self, point: impl IntoTangent<VectorTangent>, direction: impl IntoTangent<VectorTangent>) -> Result<SimilitudeTangent> {
        let (p, a) = (self.vector(point)?, self.vector(direction)?);
        let value = self.space.plain_line_reflection(&three(&p.0)?, &three(&a.0)?)?;
        let (r, w) = self.turn_3d(&a, PI)?;
        self.with_velocity_field(&value, &VelocityField::about_point(w, &r, &p.0, &p.1))
    }
    /// The reflection in a plane followed by a translation along the plane.
    pub fn glide_reflection(
        &self, normal: impl IntoTangent<VectorTangent>, distance: impl ScalarLike, translation: impl IntoTangent<VectorTangent>,
    ) -> Result<SimilitudeTangent> {
        let normal = normal.into_tangent(self.space.euclidean(), self.count)?;
        let (t, dt) = self.vector(translation)?;
        let (n, dn) = (normal.value(), normal.rates());
        let size = n.norm() * mat::max_abs(&dt) + t.norm() * mat::max_abs(dn);
        if (dn * &t + &dt * n).amax() > 1e-8 * size {
            return value_err("the translation must stay orthogonal to the plane normal");
        }
        let value = self.space.plain_glide_reflection(n.as_slice(), self.number(&distance)?.0, t.as_slice())?;
        self.with_velocity_field(&value, &self.plane(&normal, distance)?.2.after_translation(&t, &dt))
    }
    /// The motor that moves an oriented plane to another one.
    pub fn motor_to_align_planes(
        &self, normal_a: impl IntoTangent<VectorTangent>, distance_a: impl ScalarLike, normal_b: impl IntoTangent<VectorTangent>, distance_b: impl ScalarLike,
    ) -> Result<SimilitudeTangent> {
        let e = self.space.euclidean();
        let (mut a, mut b) = (normal_a.into_tangent(e, self.count)?, normal_b.into_tangent(e, self.count)?);
        let jet = |x: (f64, Vec<f64>)| ScalarJet::from_rates(x.0, &x.1);
        let (mut x, mut y) = (jet(self.number(distance_a)?), jet(self.number(distance_b)?));
        let value = self.space.plain_align_planes(a.value().as_slice(), x.value(), b.value().as_slice(), y.value())?;
        if self.space.is_conformal() {
            (x, y) = (&x / a.norm()?, &y / b.norm()?);
            (a, b) = (a.divide(a.norm()?)?, b.divide(b.norm()?)?);
        }
        let bisector = a.add(&b)?;
        if bisector.value().norm() <= self.space.blade_space().tolerances().geometric.sqrt() {
            return value_err("the motor that aligns two opposite planes jumps, so it has no derivative");
        }
        let (_, _, first) = self.plane(&a, &x)?;
        let (r, t, second) = self.plane(&bisector, &x + &y)?;
        self.with_velocity_field(&value, &compose_fields(&second, &r, &t, &first))
    }

    // ------------------------------------------------------------------------------------------------- points of flats
    /// The rates of the attitude of the differences of points and an origin.
    fn frame_of_points(&self, points: &[Rated], attitude: &Subspace, origin: &Rated) -> Result<SubspaceTangent> {
        let (n, k) = (self.n(), points.len());
        let q = attitude.basis_matrix();
        let x = Mat::from_fn(n, k, |i, j| points[j].0[i] - origin.0[i]);
        let f = q.transpose() * &x;
        let (inverse, volume) = (mat::pinv_default(&f), mat::pinv_default(&x));
        let dx: Vec<Mat> = (0..self.count).map(|p| Mat::from_fn(n, k, |i, j| points[j].1[(p, i)] - origin.1[(p, i)])).collect();
        let size = dx.iter().map(mat::max_abs).fold(0.0, f64::max);
        let (mut weights, mut basis) = (vec![], vec![]);
        for d in &dx {
            let across = d - q * (q.transpose() * d);
            let rate = &across * &inverse;
            if mat::max_abs(&(&rate * &f - across)) > 1e-8 * size {
                return value_err("the points leave the common flat, whose dimension changes in this direction");
            }
            // The weight is the volume of the differences, the product of their singular values.
            weights.push((&volume * d).trace());
            basis.push(rate);
        }
        SubspaceTangent::new(attitude, weights, basis)
    }
    fn attitude_center(&self, points: &[VectorTangent]) -> Result<(SubspaceTangent, VectorTangent)> {
        let values = points.iter().map(|p| self.vector(p)).collect::<Result<Vec<_>>>()?;
        let (attitude, center) = self.space.euclidean().get_affine_flat_attitude_center(&values.iter().map(|v| v.0.clone()).collect::<Vec<_>>())?;
        let dcenter = values.iter().fold(Mat::zeros(self.count, self.n()), |s, v| s + &v.1) / values.len() as f64;
        let origin = (center, dcenter);
        let a = if attitude.subspace_dimensions() == 0 { self.blade(&attitude)? } else { self.frame_of_points(&values, &attitude, &origin)? };
        Ok((a, self.tangent(origin.0, origin.1)?))
    }
}

// -------------------------------------------------------------------------------------------------------------------- PGA

impl GeometryCalculus<PGaGeometricSpace> {
    /// The rates of a PGA blade, a product of planes `n + δ e_0`, that turns about a moving point.
    fn moved(&self, value: Subspace, point: &Rated, angular: &[Mat], rho: Vec<f64>) -> Result<SubspaceTangent> {
        let q = value.basis_matrix().clone();
        let (n, k) = (self.n(), q.ncols());
        if k == 0 {
            return SubspaceTangent::new(&value, rho, vec![q; self.count]);
        }
        let v = q.rows(0, n).into_owned();
        let offsets = q.row(n).transpose();
        let pivot = largest_offset(&offsets, |_| true);
        let mut rho = rho;
        let mut rates = vec![];
        for p in 0..self.count {
            let mut x = Mat::zeros(n + 1, k);
            let mut dv = &angular[p] * &v;
            let ds = v.transpose() * (&angular[p] * &point.0 - row(&point.1, p));
            if let Some(j) = pivot {
                let factors = ds / offsets[j];
                rho[p] += factors[j];
                dv -= v.column(j) * factors.transpose();
            } else {
                x.set_row(n, &ds.transpose());
            }
            x.rows_mut(0, n).copy_from(&dv);
            rates.push(x);
        }
        let w = value.weight();
        SubspaceTangent::from_frame(value, w, &q, &rates, &rho)
    }
    /// The vector `w (n + δ e_0)`.
    fn plane_vector(&self, normal: Rated, last: (f64, Vec<f64>), weight: (f64, Vec<f64>)) -> Result<SubspaceTangent> {
        let n = self.n();
        let v = normal.0.insert_row(n, last.0);
        let dv = Mat::from_fn(self.count, n + 1, |p, j| if j < n { normal.1[(p, j)] } else { last.1[p] });
        let v = VectorTangent::new(&self.space.galilean_space_base, Vector::from_column_slice(v.as_slice()), dv)?;
        SubspaceTangent::from_vectors(&[v], ScalarJet::from_rates(weight.0, &weight.1))
    }
    pub fn point(&self, position: impl IntoTangent<VectorTangent>, weight: impl ScalarLike) -> Result<SubspaceTangent> {
        let (x, w) = (self.vector(position)?, self.number(weight)?);
        self.moved(self.space.point(x.0.as_slice(), w.0)?, &x, &self.still(), relative(w)?)
    }
    pub fn hyper_plane(&self, normal: impl IntoTangent<VectorTangent>, distance: impl ScalarLike, weight: impl ScalarLike) -> Result<SubspaceTangent> {
        self.plane_vector(self.vector(normal)?, self.number(distance)?, self.number(weight)?)
    }
    /// An ideal point.
    pub fn direction(&self, direction: impl IntoTangent<VectorTangent>, weight: impl ScalarLike) -> Result<SubspaceTangent> {
        self.hyper_plane(direction, 0.0, weight)?.hodge_dual()
    }
    /// A flat through a centre with a Euclidean attitude.
    pub fn flat(
        &self, center: impl IntoTangent<VectorTangent>, attitude: impl IntoTangent<SubspaceTangent>, weight: impl ScalarLike,
    ) -> Result<SubspaceTangent> {
        let (c, a, w) = (self.vector(center)?, self.blade(attitude)?, self.number(weight)?);
        let value = self.space.flat(c.0.as_slice(), a.value(), w.0)?;
        self.moved(value, &c, &self.spin(&a), sum(a.weight_rates(), &relative(w)?))
    }
    pub fn line(
        &self, position: impl IntoTangent<VectorTangent>, direction: impl IntoTangent<VectorTangent>, weight: impl ScalarLike,
    ) -> Result<SubspaceTangent> {
        self.flat(position, direction.into_tangent(self.space.euclidean(), self.count)?.to_subspace()?, weight)
    }
    /// A line of the three-dimensional space from its direction and its moment.
    pub fn line_from_plucker(
        &self, direction: impl IntoTangent<VectorTangent>, moment: impl IntoTangent<VectorTangent>, weight: impl ScalarLike,
    ) -> Result<SubspaceTangent> {
        let ((d, dd), (m, dm)) = (self.vector(direction)?, self.vector(moment)?);
        three(&d)?;
        let s = d.norm_squared();
        if s < self.space.tolerances().geometric {
            return value_err("Direction cannot be zero.");
        }
        let p = d.cross(&m) / s;
        let dp = rows(self.count, 3, |k| {
            let r = row(&dd, k);
            (r.cross(&m) + d.cross(&row(&dm, k))) / s - &p * (2.0 * r.dot(&d) / s)
        });
        self.line(self.tangent(p, dp)?, self.tangent(d, dd)?, weight)
    }
    /// The flat through points in general position. Its weight is the volume of the differences of the points.
    pub fn flat_from_points(&self, points: &[VectorTangent]) -> Result<SubspaceTangent> {
        let (attitude, center) = self.attitude_center(points)?;
        self.flat(center, attitude, 1.0)
    }
    /// The point of a flat nearest to a probe point.
    pub fn decode_center(&self, flat: impl IntoTangent<SubspaceTangent>, probe_point: impl IntoTangent<VectorTangent>) -> Result<VectorTangent> {
        let (f, (x, dx)) = (self.element(flat)?, self.vector(probe_point)?);
        let point = self.space.decode_center(f.value(), Some(x.as_slice()))?;
        if f.subspace_dimensions() == 0 {
            return self.tangent(point, dx);
        }
        // y = x - A z with (AᵀA) z = Aᵀx + δ.
        let n = self.n();
        let split = |m: &Mat| (m.rows(0, n).into_owned(), Vector::from_column_slice(m.row(n).transpose().as_slice()));
        let (a, d) = split(f.value().basis_matrix());
        let g = a.transpose() * &a;
        let z = mat::solve_vec(&g, &(a.transpose() * &x + d))?;
        let mut rates = Mat::zeros(self.count, n);
        for (k, dq) in f.basis_rates().iter().enumerate() {
            let (da, dd) = split(dq);
            let (step, inside) = (row(&dx, k), da.transpose() * &a);
            let right = da.transpose() * &x + a.transpose() * &step + dd - (&inside + inside.transpose()) * &z;
            rates.set_row(k, &(step - da * &z - &a * mat::solve_vec(&g, &right)?).transpose());
        }
        self.tangent(point, rates)
    }
    /// The weighted Euclidean attitude of a flat.
    pub fn decode_attitude(&self, flat: impl IntoTangent<SubspaceTangent>) -> Result<SubspaceTangent> {
        let f = self.element(flat)?;
        let value = self.space.decode_attitude(f.value())?;
        let (n, k) = (self.n(), f.subspace_dimensions());
        if k == 0 {
            return SubspaceTangent::new(&value, f.weight_rates().to_vec(), vec![Mat::zeros(n, n); self.count]);
        }
        let part = |m: &Mat| m.rows(0, n).into_owned();
        let a = part(f.value().basis_matrix());
        let w = f.value().weight();
        let star = self.space.euclidean_space_base.subspace(&a, w, false)?;
        let rates: Vec<Mat> = f.basis_rates().iter().map(part).collect();
        SubspaceTangent::from_frame(star, w, &a, &rates, f.weight_rates())?.ga_undual()?.times(PGaGeometricSpace::parity(n - k))
    }
    /// The position of a finite point.
    pub fn decode_point(&self, point: impl IntoTangent<SubspaceTangent>) -> Result<VectorTangent> {
        let p = self.element(point)?;
        self.space.decode_point(p.value())?;
        self.decode_center(p, &Vector::zeros(self.n()))
    }
    /// The weighted direction of an ideal point.
    pub fn decode_direction(&self, point: impl IntoTangent<SubspaceTangent>) -> Result<VectorTangent> {
        let p = self.element(point)?;
        let value = self.space.decode_direction(p.value())?;
        self.tangent(value, p.hodge_undual()?.to_vector()?.rates().columns(0, self.n()).into_owned())
    }
    /// Unit normal, distance and weight of a finite hyperplane.
    pub fn decode_hyper_plane(&self, plane: impl IntoTangent<SubspaceTangent>) -> Result<(VectorTangent, ScalarJet, ScalarJet)> {
        let p = self.element(plane)?;
        self.space.decode_hyper_plane(p.value())?;
        let v = p.to_vector()?;
        let normal = v.part(self.space.euclidean(), 0..self.n())?;
        let size = normal.norm()?;
        Ok((normal.divide(&size)?, v.get(self.n()) / &size, size))
    }
    /// Unit direction, moment and weight of a finite line of the three-dimensional space.
    pub fn decode_line_3d(&self, line: impl IntoTangent<SubspaceTangent>) -> Result<(VectorTangent, VectorTangent, ScalarJet)> {
        let l = self.element(line)?;
        self.space.decode_line_3d(l.value())?;
        let direction = self.decode_attitude(&l)?.to_vector()?;
        let size = direction.norm()?;
        let d = direction.divide(&size)?;
        let c = self.decode_center(&l, &Vector::zeros(3))?;
        let rates = rows(self.count, 3, |k| row(c.rates(), k).cross(d.value()) + c.value().cross(&row(d.rates(), k)));
        let moment = self.tangent(c.value().cross(d.value()), rates)?;
        Ok((d, moment, size))
    }
}

// -------------------------------------------------------------------------------------------------------------------- CGA

fn null(v: Mat, w: Vector, s: Vector) -> NullCoordinates {
    NullCoordinates { euclidean: v, weights: w, infinities: s }
}
fn turned(c: NullCoordinates, turn: &Mat) -> NullCoordinates {
    null(c.euclidean * turn, turn.transpose() * c.weights, turn.transpose() * c.infinities)
}

impl GeometryCalculus<CGaGeometricSpace> {
    /// The rates of a CGA blade that turns about a point while the point moves.
    ///
    /// `dsquare` has the rates of ρ² for a direct round `(e_o + c + ½(|c|² + ρ²) e_∞) ∧ …`.
    fn moved(
        &self, value: Subspace, point: &Rated, angular: &[Mat], rho: Vec<f64>, dsquare: Option<&[f64]>, contains_infinity: bool,
    ) -> Result<SubspaceTangent> {
        let q = value.basis_matrix().clone();
        let k = q.ncols();
        if k == 0 {
            return SubspaceTangent::new(&value, rho, vec![q; self.count]);
        }
        let NullCoordinates { euclidean: v, weights: w, infinities: s } = self.space.to_null_coordinates(&q);
        let arm = &v - &point.0 * w.transpose();
        let inside = q.transpose() * self.space.null_vectors().1;
        let pivot = largest_offset(&s, |j| w[j] == 0.0);
        let mut rho = rho;
        let mut rates = vec![];
        for p in 0..self.count {
            let dp = row(&point.1, p);
            let mut dv = &angular[p] * &arm + &dp * w.transpose();
            let mut ds = v.transpose() * &dp - arm.transpose() * (&angular[p] * &point.0);
            if let Some(d) = dsquare {
                ds += &w * (0.5 * d[p]);
            }
            if contains_infinity {
                // A flat contains e_∞, so the offsets change only the weight.
                rho[p] += ds.dot(&inside);
                ds.fill(0.0);
            } else if let Some(j) = pivot {
                let factors = &ds / s[j];
                rho[p] += factors[j];
                dv -= v.column(j) * factors.transpose();
                ds.fill(0.0);
            }
            rates.push(self.space.from_null_coordinates(&null(dv, Vector::zeros(k), ds)));
        }
        let c = value.weight();
        SubspaceTangent::from_frame(value, c, &q, &rates, &rho)
    }
    /// The rates of a CGA blade `w (v + … + s e_∞)` of grade 1 whose e_o coefficient is constant.
    fn null_vector(&self, value: Subspace, weight: (f64, Vec<f64>), dv: &Mat, ds: &Vector) -> Result<SubspaceTangent> {
        let w = weight.0;
        let a = value.to_vector()? / if w != 0.0 { w } else { 1.0 };
        let rates: Vec<Mat> = (0..self.count)
            .map(|p| self.space.from_null_coordinates(&null(dv.row(p).transpose().clone_owned().reshape_generic(nalgebra::Dyn(self.n()), nalgebra::Dyn(1)), Vector::zeros(1), Vector::from_element(1, ds[p]))))
            .collect();
        SubspaceTangent::from_frame(value, w, &mat::column_stack(&[a.clone()], a.len()), &rates, &relative(weight)?)
    }
    fn similarity(&self, value: &Similitude, angular: Vec<Mat>, scale: Vec<f64>) -> Result<SimilitudeTangent> {
        self.with_velocity_field(value, &VelocityField { angular, scale, ..VelocityField::zero(self.count, self.n()) })
    }

    // ------------------------------------------------------------------------------------------------------------ versors
    pub fn transversion(&self, a: impl IntoTangent<VectorTangent>) -> Result<SimilitudeTangent> {
        let (a, da) = self.vector(a)?;
        let field = VelocityField { special: da * 2.0, ..VelocityField::zero(self.count, self.n()) };
        self.with_velocity_field(&self.space.transversion(a.as_slice())?, &field)
    }
    /// `x ↦ c + s (x - c)`
    pub fn scaling(&self, center: impl IntoTangent<VectorTangent>, factor: impl ScalarLike) -> Result<SimilitudeTangent> {
        let ((x, dx), (s, ds)) = (self.vector(center)?, self.number(factor)?);
        let value = self.space.scaling(Some(x.as_slice()), s)?;
        let scale: Vec<f64> = ds.iter().map(|d| d / s).collect();
        let linear = dx * (1.0 - s) - Vector::from_column_slice(&scale) * x.transpose();
        self.with_velocity_field(&value, &VelocityField { linear, scale, ..VelocityField::zero(self.count, self.n()) })
    }
    /// A similitude `x ↦ s R x` of the Euclidean space as a versor of the model.
    pub fn euclidean_similitude(&self, similitude: impl IntoTangent<SimilitudeTangent>) -> Result<SimilitudeTangent> {
        let f = similitude.into_tangent(self.space.euclidean(), self.count)?;
        self.similarity(&self.space.euclidean_similitude(f.value())?, f.bivector_rates().to_vec(), f.scale_rates().to_vec())
    }
    pub fn euclidean_rotation_2d(&self, angle: impl ScalarLike) -> Result<SimilitudeTangent> {
        let value = self.space.euclidean_rotation_2d(PolarAngle::new(self.number(&angle)?.0))?;
        self.similarity(&value, self.turn_2d(angle)?.1, vec![0.0; self.count])
    }
    pub fn euclidean_rotation_3d(&self, axis: impl IntoTangent<VectorTangent>, angle: impl ScalarLike) -> Result<SimilitudeTangent> {
        let a = self.vector(axis)?;
        let value = self.space.euclidean_rotation_3d(a.0.as_slice(), PolarAngle::new(self.number(&angle)?.0))?;
        self.similarity(&value, self.turn_3d(&a, angle)?.1, vec![0.0; self.count])
    }
    /// The rotation by an angle in the plane of u and v, from u towards v.
    pub fn euclidean_rotation_from_vectors(
        &self, u: impl IntoTangent<VectorTangent>, v: impl IntoTangent<VectorTangent>, angle: impl ScalarLike,
    ) -> Result<SimilitudeTangent> {
        let ((u, du), (v, dv), (t, dt)) = (self.vector(u)?, self.vector(v)?, self.number(angle)?);
        let value = self.space.euclidean_rotation_from_vectors(u.as_slice(), v.as_slice(), PolarAngle::new(t))?;
        self.similarity(&value, plane_rotation(&u, &du, &v, &dv, t, &dt, self.space.tolerances().zero)?.1, vec![0.0; self.count])
    }
    pub fn spherical_inversion(&self, center: impl IntoTangent<VectorTangent>, squared_radius: impl ScalarLike) -> Result<SimilitudeTangent> {
        let ((x, dx), (r, dr)) = (self.vector(center)?, self.number(squared_radius)?);
        let value = self.space.spherical_inversion(x.as_slice(), r)?;
        let sphere = self.conformal_vector(&x, &dx, 1.0, 0.5 * (x.norm_squared() - r), &(&dx * &x - Vector::from_vec(dr) * 0.5))?;
        let t = SimilitudeTangent::from_normals(&[sphere], 1.0)?;
        SimilitudeTangent::new(&value, t.scale_rates().to_vec(), t.bivector_rates().to_vec())
    }
    /// The vector `v + w e_o + s e_∞` for a constant w.
    fn conformal_vector(&self, v: &Vector, dv: &Mat, w: f64, s: f64, ds: &Vector) -> Result<VectorTangent> {
        let write = |v: Vector, w: f64, s: f64| {
            let n = v.len();
            Vector::from_column_slice(self.space.from_null_coordinates(&null(mat::column_stack(&[v], n), Vector::from_element(1, w), Vector::from_element(1, s))).as_slice())
        };
        let m = self.space.minkowski_space_base();
        VectorTangent::new(m, write(v.clone(), w, s), rows(self.count, m.dimensions(), |k| write(row(dv, k), 0.0, ds[k])))
    }

    // ----------------------------------------------------------------------------------------------------------- encoders
    pub fn point(&self, point: impl IntoTangent<VectorTangent>, weight: impl ScalarLike) -> Result<SubspaceTangent> {
        let ((x, dx), w) = (self.vector(point)?, self.number(weight)?);
        self.null_vector(self.space.point(x.as_slice(), w.0)?, w, &dx, &(&dx * &x))
    }
    pub fn ipns_hyper_plane(&self, normal: impl IntoTangent<VectorTangent>, distance: impl ScalarLike, weight: impl ScalarLike) -> Result<SubspaceTangent> {
        let ((x, dx), (d, dd), w) = (self.vector(normal)?, self.number(distance)?, self.number(weight)?);
        self.null_vector(self.space.ipns_hyper_plane(x.as_slice(), d, w.0)?, w, &dx, &Vector::from_vec(dd))
    }
    pub fn ipns_hyper_sphere(
        &self, center: impl IntoTangent<VectorTangent>, squared_radius: impl ScalarLike, weight: impl ScalarLike,
    ) -> Result<SubspaceTangent> {
        let ((x, dx), (r, dr), w) = (self.vector(center)?, self.number(squared_radius)?, self.number(weight)?);
        self.null_vector(self.space.ipns_hyper_sphere(x.as_slice(), r, w.0)?, w, &dx, &(&dx * &x - Vector::from_vec(dr) * 0.5))
    }
    pub fn opns_direction(&self, attitude: impl IntoTangent<SubspaceTangent>, weight: impl ScalarLike) -> Result<SubspaceTangent> {
        let (a, w) = (self.blade(attitude)?, self.number(weight)?);
        let origin = (Vector::zeros(self.n()), Mat::zeros(self.count, self.n()));
        let value = self.space.opns_direction(a.value(), w.0)?;
        self.moved(value, &origin, &self.spin(&a), sum(a.weight_rates(), &relative(w)?), None, false)
    }
    /// The flat `P ∧ E ∧ e_∞`. Its `ga_dual` is the IPNS form.
    pub fn opns_flat(
        &self, center: impl IntoTangent<VectorTangent>, attitude: impl IntoTangent<SubspaceTangent>, weight: impl ScalarLike,
    ) -> Result<SubspaceTangent> {
        let (c, a, w) = (self.vector(center)?, self.blade(attitude)?, self.number(weight)?);
        let value = self.space.opns_flat(c.0.as_slice(), a.value(), w.0)?;
        self.moved(value, &c, &self.spin(&a), sum(a.weight_rates(), &relative(w)?), None, true)
    }
    /// The point pair, circle or sphere with a centre, the attitude of its flat, and a squared radius.
    pub fn opns_round(
        &self, center: impl IntoTangent<VectorTangent>, attitude: impl IntoTangent<SubspaceTangent>, squared_radius: impl ScalarLike, weight: impl ScalarLike,
    ) -> Result<SubspaceTangent> {
        let (c, a, (r, dr), w) = (self.vector(center)?, self.blade(attitude)?, self.number(squared_radius)?, self.number(weight)?);
        let value = self.space.opns_round(c.0.as_slice(), a.value(), r, w.0)?;
        self.moved(value, &c, &self.spin(&a), sum(a.weight_rates(), &relative(w)?), Some(&dr), false)
    }
    pub fn opns_flat_from_points(&self, points: &[VectorTangent]) -> Result<SubspaceTangent> {
        let (attitude, center) = self.attitude_center(points)?;
        self.opns_flat(center, attitude, 1.0)
    }
    /// The round through k + 1 points of a k-dimensional flat.
    pub fn opns_round_from_points(&self, points: &[VectorTangent]) -> Result<SubspaceTangent> {
        let values = points.iter().map(|p| self.vector(p)).collect::<Result<Vec<_>>>()?;
        let (attitude, center, radius) = self.space.euclidean().get_subspace_sphere(&values.iter().map(|v| v.0.clone()).collect::<Vec<_>>())?;
        let k = attitude.subspace_dimensions();
        if values.len() != k + 1 {
            return value_err("the sphere through points has a derivative only for k + 1 points in general position");
        }
        let (p0, dp0) = values[0].clone();
        if k == 0 {
            return self.opns_round(self.tangent(center, dp0)?, &attitude, 0.0, 1.0);
        }
        let frame = self.frame_of_points(&values[1..], &attitude, &values[0])?;
        // The centre c = p₀ + Q y satisfies xᵢ·(c - p₀) = ½|xᵢ|² for the differences xᵢ.
        let n = self.n();
        let x = Mat::from_fn(k, n, |i, j| values[i + 1].0[j] - p0[j]);
        let (arm, q) = (&center - &p0, attitude.basis_matrix());
        let y = q.transpose() * &arm;
        let (mut dc, mut dr) = (dp0.clone(), vec![]);
        for p in 0..self.count {
            let dx = Mat::from_fn(k, n, |i, j| values[i + 1].1[(p, j)] - dp0[(p, j)]);
            let turned = &frame.basis_rates()[p] * &y;
            let right = Vector::from_fn(k, |i, _| dx.row(i).dot(&x.row(i))) - &dx * &arm - &x * &turned;
            let darm = turned + q * mat::solve_vec(&(&x * q), &right)?;
            dr.push(2.0 * darm.dot(&arm));
            let moved = dc.row(p) + darm.transpose();
            dc.set_row(p, &moved);
        }
        self.opns_round(self.tangent(center, dc)?, frame, ScalarJet::from_rates(radius * radius, &dr), 1.0)
    }

    // ----------------------------------------------------------------------------------------------------------- decoders
    /// The parts v, w and s of a vector `v + w e_o + s e_∞`.
    fn null_parts(&self, x: &VectorTangent) -> Result<(VectorTangent, ScalarJet, ScalarJet)> {
        let c = self.space.to_null_coordinates(&mat::column_stack(&[x.value().clone()], x.value().len()));
        let d = self.space.to_null_coordinates(&x.rates().transpose());
        let v = self.tangent(Vector::from_column_slice(c.euclidean.as_slice()), d.euclidean.transpose())?;
        Ok((v, ScalarJet::from_rates(c.weights[0], d.weights.as_slice()), ScalarJet::from_rates(c.infinities[0], d.infinities.as_slice())))
    }
    /// The point of a flat nearest to a probe point.
    pub fn decode_opns_flat_center(&self, flat: impl IntoTangent<SubspaceTangent>, probe_point: impl IntoTangent<VectorTangent>) -> Result<VectorTangent> {
        let (f, (x, dx)) = (self.element(flat)?, self.vector(probe_point)?);
        let value = self.space.decode_opns_flat_center(f.value(), Some(x.as_slice()))?;
        let probe = self.conformal_vector(&x, &dx, 1.0, 0.5 * x.norm_squared(), &(&dx * &x))?;
        let (v, w, _) = self.null_parts(&f.project_vector(probe)?)?;
        self.tangent(value, v.divide(w)?.rates().clone())
    }
    /// The weighted Euclidean attitude of a flat.
    pub fn decode_opns_flat_attitude(&self, flat: impl IntoTangent<SubspaceTangent>) -> Result<SubspaceTangent> {
        let f = self.element(flat)?;
        let value = self.space.decode_opns_flat_vga_attitude(f.value())?;
        // The attitude is, up to a sign, what the contractions with e_∞ and e_o leave.
        let (eo, ei) = self.space.null_vectors();
        let b = f.vector_left_contraction(&ei)?.vector_left_contraction(&eo)?;
        self.euclidean_part(value, &b)
    }
    /// The rates of the Euclidean part of a blade, for a value that is known up to rounding and a sign.
    fn euclidean_part(&self, value: Subspace, blade: &SubspaceTangent) -> Result<SubspaceTangent> {
        if blade.subspace_dimensions() == 0 {
            return SubspaceTangent::new(&value, blade.weight_rates().to_vec(), vec![Mat::zeros(self.n(), 0); self.count]);
        }
        let v = self.space.to_null_coordinates(blade.value().basis_matrix()).euclidean;
        let dv: Vec<Mat> = blade.basis_rates().iter().map(|x| self.space.to_null_coordinates(x).euclidean).collect();
        let part = SubspaceTangent::from_frame(value.clone(), value.weight() / (value.basis_matrix().transpose() * &v).determinant(), &v, &dv, blade.weight_rates())?;
        Ok(part)
    }
    /// Centre and squared radius of a point pair, circle or sphere.
    pub fn decode_opns_round(&self, round: impl IntoTangent<SubspaceTangent>) -> Result<(VectorTangent, ScalarJet)> {
        let blade = self.element(round)?;
        let plain = self.space.decode_opns_round_center_and_squared_radius(blade.value())?;
        let c = self.space.to_null_coordinates(blade.value().basis_matrix());
        let (k, norm) = (c.weights.len(), c.weights.norm());
        let positive = c.weights[0] >= 0.0;
        let mut h = c.weights.clone();
        h[0] += if positive { norm } else { -norm };
        let turn = mat::eye(k) - &h * h.transpose() * (2.0 / h.norm_squared());
        let NullCoordinates { euclidean: v, infinities: s, .. } = turned(c, &turn);
        let w0 = if positive { -norm } else { norm };
        let (p, z) = (v.column(0) / w0, s[0] / w0);
        let (d, delta) = (v.columns(1, k - 1).into_owned(), s.rows(1, k - 1).into_owned());
        let gram = d.transpose() * &d;
        // c = p + D y with (DᵀD) y = δ - Dᵀp. The rates of the columns of D lose their part with a weight.
        let y = if k > 1 { mat::solve_vec(&gram, &(&delta - d.transpose() * &p))? } else { Vector::zeros(0) };
        let offset = &d * &y;
        let (mut dcenter, mut dsquare) = (Mat::zeros(self.count, self.n()), vec![]);
        for (i, x) in blade.basis_rates().iter().enumerate() {
            let NullCoordinates { euclidean: dv, weights: dw, infinities: ds } = turned(self.space.to_null_coordinates(x), &turn);
            let dp = dv.column(0) / w0 - &p * (dw[0] / w0);
            let dz = ds[0] / w0 - dw[0] / w0 * z;
            let mut rate = dp.clone();
            let mut across = Vector::zeros(self.n());
            if k > 1 {
                let r = dw.rows(1, k - 1) / w0;
                let dd = dv.columns(1, k - 1) - v.column(0) * r.transpose();
                let ddelta = ds.rows(1, k - 1) - &r * s[0];
                let inside = dd.transpose() * &d;
                let right = ddelta - dd.transpose() * &p - d.transpose() * &dp - (&inside + inside.transpose()) * &y;
                across = dd * &y + &d * mat::solve_vec(&gram, &right)?;
                rate += &across;
            }
            dcenter.set_row(i, &rate.transpose());
            dsquare.push(2.0 * (across.dot(&offset) - dp.dot(&p) + dz));
        }
        Ok((self.tangent(plain.center, dcenter)?, ScalarJet::from_rates(plain.squared_radius, &dsquare)))
    }
    /// The weighted attitude of the flat that contains a round.
    pub fn decode_opns_round_attitude(&self, round: impl IntoTangent<SubspaceTangent>) -> Result<SubspaceTangent> {
        let b = self.element(round)?;
        let value = self.space.decode_opns_round_vga_attitude(b.value())?;
        self.euclidean_part(value, &b.vector_left_contraction(&self.space.null_vectors().1)?)
    }
    /// Normal and distance of an IPNS hyperplane `n + δ e_∞`.
    pub fn decode_ipns_hyper_plane(&self, plane: impl IntoTangent<SubspaceTangent>) -> Result<(VectorTangent, ScalarJet)> {
        let (v, _, s) = self.null_parts(&self.element(plane)?.to_vector()?)?;
        Ok((v, s))
    }
    /// Centre and squared radius of an IPNS hypersphere.
    pub fn decode_ipns_hyper_sphere(&self, sphere: impl IntoTangent<SubspaceTangent>) -> Result<(VectorTangent, ScalarJet)> {
        let s = self.element(sphere)?;
        let plain = self.space.decode_ipns_hyper_sphere_center_and_squared_radius(s.value())?;
        let (v, w, z) = self.null_parts(&s.to_vector()?)?;
        let y = v.divide(&w)?;
        let r = y.dot(&y)? - (z / w) * 2.0;
        Ok((self.tangent(plain.center, y.rates().clone())?, ScalarJet::from_rates(plain.squared_radius, &r.coefficients()[1..])))
    }
    fn distance(&self, squared: ScalarJet, point: &VectorTangent) -> Result<ScalarJet> {
        // Below this size only rounding errors decide the direction to the point.
        if squared.value() <= (self.space.tolerances().geometric * point.value().norm().max(1.0)).powi(2) {
            return value_err("the distance has no derivative where it is zero");
        }
        Ok(squared.sqrt())
    }
    pub fn opns_flat_distance_to_point(&self, flat: impl IntoTangent<SubspaceTangent>, point: impl IntoTangent<VectorTangent>) -> Result<ScalarJet> {
        let p = point.into_tangent(self.space.euclidean(), self.count)?;
        let d = p.sub(self.decode_opns_flat_center(flat, &p)?)?;
        self.distance(d.dot(&d)?, &p)
    }
    pub fn opns_round_distance_to_point(&self, round: impl IntoTangent<SubspaceTangent>, point: impl IntoTangent<VectorTangent>) -> Result<ScalarJet> {
        let (b, p) = (self.element(round)?, point.into_tangent(self.space.euclidean(), self.count)?);
        let (center, square) = self.decode_opns_round(&b)?;
        let x = p.sub(center)?;
        let along = self.decode_opns_round_attitude(&b)?.project_vector(&x)?;
        let across = x.sub(&along)?;
        let length = self.distance(along.dot(&along)?, &p)?;
        let rest = if square.value() > 0.0 { length - square.sqrt() } else { length };
        self.distance(across.dot(&across)? + &rest * &rest, &p)
    }
}

// ----------------------------------------------------------------------------------------------------------------- models

impl MotionModel for PGaGeometricSpace {
    fn euclidean(&self) -> &Space {
        &self.euclidean_space_base
    }
    fn blade_space(&self) -> &Space {
        &self.galilean_space_base
    }
    fn is_conformal(&self) -> bool {
        false
    }
    fn motion(&self, m: &EuclideanMotion) -> Result<Similitude> {
        if m.scaling_factor != 1.0 {
            return value_err("PGA versors are Euclidean motions, without scaling");
        }
        self.translation(m.translation.as_slice())?.compose(&self.euclidean_rotation(&m.rotation)?)
    }
    fn motion_of(&self, versor: &Similitude) -> Result<EuclideanMotion> {
        self.decode_motion(versor)
    }
    fn with_velocity_field(&self, versor: &Similitude, field: &VelocityField) -> Result<SimilitudeTangent> {
        let n = self.euclidean_space_base.dimensions();
        let rates = field
            .angular
            .iter()
            .enumerate()
            .map(|(k, a)| {
                let mut w = Mat::zeros(n + 1, n + 1);
                w.view_mut((0, 0), (n, n)).copy_from(a);
                for i in 0..n {
                    w[(i, n)] = field.linear[(k, i)];
                    w[(n, i)] = -field.linear[(k, i)];
                }
                w
            })
            .collect();
        SimilitudeTangent::new(versor, vec![0.0; field.count()], rates)
    }
    fn velocity_field(&self, versor: &SimilitudeTangent) -> Result<VelocityField> {
        let n = self.euclidean_space_base.dimensions();
        let w = versor.bivector_rates();
        Ok(VelocityField {
            linear: Mat::from_fn(w.len(), n, |k, i| w[k][(i, n)]),
            angular: w.iter().map(|x| x.view((0, 0), (n, n)).into_owned()).collect(),
            ..VelocityField::zero(w.len(), n)
        })
    }
    fn null_matrix(&self, versor: &Similitude) -> Result<Mat> {
        Ok(similarity_matrix(&self.decode_motion(versor)?))
    }
    fn from_null_matrix(&self, _: &Mat) -> Result<Similitude> {
        value_err("PGA versors are Euclidean motions")
    }
    fn plane_sign(&self) -> f64 {
        -1.0
    }
    fn plain_plane_reflection(&self, normal: &[f64], distance: f64) -> Result<Similitude> {
        self.hyper_plane_reflection(normal, distance)
    }
    fn plain_point_reflection(&self, point: &[f64]) -> Result<Similitude> {
        self.point_reflection(point)
    }
    fn plain_rotation_2d(&self, point: &[f64; 2], angle: PolarAngle) -> Result<Similitude> {
        self.euclidean_rotation_around_point_2d(point, angle)
    }
    fn plain_rotation_3d(&self, point: &[f64; 3], axis: &[f64; 3], angle: PolarAngle) -> Result<Similitude> {
        self.euclidean_rotation_around_axis_3d(point, axis, angle)
    }
    fn plain_screw_motion(&self, point: &[f64; 3], axis: &[f64; 3], angle: PolarAngle, distance: f64) -> Result<Similitude> {
        self.screw_motion_3d(point, axis, angle, distance)
    }
    fn plain_line_reflection(&self, point: &[f64; 3], direction: &[f64; 3]) -> Result<Similitude> {
        self.line_reflection_3d(point, direction)
    }
    fn plain_glide_reflection(&self, normal: &[f64], distance: f64, translation: &[f64]) -> Result<Similitude> {
        self.glide_reflection(normal, distance, translation)
    }
    fn plain_align_planes(&self, a: &[f64], distance_a: f64, b: &[f64], distance_b: f64) -> Result<Similitude> {
        self.motor_to_align_planes(a, distance_a, b, distance_b)
    }
}

/// The matrix of `x ↦ s R x + t` on the null coordinates (v, w, s).
pub(crate) fn similarity_matrix(motion: &EuclideanMotion) -> Mat {
    let EuclideanMotion { rotation: r, translation: t, scaling_factor: s } = motion;
    let n = t.len();
    let mut m = Mat::zeros(n + 2, n + 2);
    m.view_mut((0, 0), (n, n)).copy_from(r);
    let last = r.transpose() * t;
    for i in 0..n {
        m[(i, n)] = t[i] / s;
        m[(n + 1, i)] = last[i];
    }
    m[(n, n)] = 1.0 / s;
    m[(n + 1, n)] = 0.5 * t.norm_squared() / s;
    m[(n + 1, n + 1)] = *s;
    m
}

impl MotionModel for CGaGeometricSpace {
    fn euclidean(&self) -> &Space {
        self.euclidean_space_base()
    }
    fn blade_space(&self) -> &Space {
        self.minkowski_space_base()
    }
    fn is_conformal(&self) -> bool {
        true
    }
    fn motion(&self, m: &EuclideanMotion) -> Result<Similitude> {
        let rigid = self.translation(m.translation.as_slice())?.compose(&self.euclidean_rotation(&m.rotation)?)?;
        if m.scaling_factor == 1.0 { Ok(rigid) } else { rigid.compose(&self.scaling(None, m.scaling_factor)?) }
    }
    fn motion_of(&self, versor: &Similitude) -> Result<EuclideanMotion> {
        self.decode_motion(versor)
    }
    fn with_velocity_field(&self, versor: &Similitude, field: &VelocityField) -> Result<SimilitudeTangent> {
        let n = self.euclidean_space_base().dimensions();
        let basis = self.null_basis();
        let (eye, eo, ei) = (basis.columns(0, n).into_owned(), basis.column(n).into_owned(), basis.column(n + 1).into_owned());
        let rates = (0..field.count())
            .map(|k| {
                let half = &eye * &field.angular[k] * eye.transpose() * 0.5 - &eye * row(&field.linear, k) * ei.transpose()
                    - &eye * row(&field.special, k) * eo.transpose() + &eo * ei.transpose() * field.scale[k];
                &half - half.transpose()
            })
            .collect();
        SimilitudeTangent::new(versor, vec![0.0; field.count()], rates)
    }
    fn velocity_field(&self, versor: &SimilitudeTangent) -> Result<VelocityField> {
        let n = self.euclidean_space_base().dimensions();
        let inside = self.minkowski_space_base().metric_matrix() * self.null_basis();
        let mut f = VelocityField::zero(versor.count(), n);
        for (k, l) in versor.bivector_rates().iter().enumerate() {
            let c = self.to_null_coordinates(&(l * &inside));
            f.linear.set_row(k, &c.euclidean.column(n).transpose());
            f.special.set_row(k, &c.euclidean.column(n + 1).transpose());
            let w = c.euclidean.columns(0, n);
            f.angular[k] = (w - w.transpose()) * 0.5;
            f.scale[k] = -c.weights[n];
        }
        Ok(f)
    }
    fn null_matrix(&self, versor: &Similitude) -> Result<Mat> {
        let c = self.to_null_coordinates(&(versor.get_isometry_matrix() * self.null_basis()));
        Ok(null_rows(&c))
    }
    fn from_null_matrix(&self, m: &Mat) -> Result<Similitude> {
        let n = self.euclidean_space_base().dimensions();
        let inside = m * null_rows(&self.to_null_coordinates(&mat::eye(n + 2)));
        let back = null(inside.rows(0, n).into_owned(), row(&inside, n), row(&inside, n + 1));
        self.minkowski_space_base().similitude_from_isometry_matrix(&self.from_null_coordinates(&back), 1.0)
    }
    fn plane_sign(&self) -> f64 {
        1.0
    }
    fn plain_plane_reflection(&self, normal: &[f64], distance: f64) -> Result<Similitude> {
        self.hyper_plane_reflection(normal, distance)
    }
    fn plain_point_reflection(&self, point: &[f64]) -> Result<Similitude> {
        self.point_reflection(point)
    }
    fn plain_rotation_2d(&self, point: &[f64; 2], angle: PolarAngle) -> Result<Similitude> {
        self.euclidean_rotation_around_point_2d(point, angle)
    }
    fn plain_rotation_3d(&self, point: &[f64; 3], axis: &[f64; 3], angle: PolarAngle) -> Result<Similitude> {
        self.euclidean_rotation_around_axis_3d(point, axis, angle)
    }
    fn plain_screw_motion(&self, point: &[f64; 3], axis: &[f64; 3], angle: PolarAngle, distance: f64) -> Result<Similitude> {
        self.screw_motion_3d(point, axis, angle, distance)
    }
    fn plain_line_reflection(&self, point: &[f64; 3], direction: &[f64; 3]) -> Result<Similitude> {
        self.pga_line_reflection_3d(point, direction)
    }
    fn plain_glide_reflection(&self, normal: &[f64], distance: f64, translation: &[f64]) -> Result<Similitude> {
        self.pga_glide_reflection(normal, distance, translation)
    }
    fn plain_align_planes(&self, a: &[f64], distance_a: f64, b: &[f64], distance_b: f64) -> Result<Similitude> {
        self.pga_motor_to_align_planes(a, distance_a, b, distance_b)
    }
}
fn null_rows(c: &NullCoordinates) -> Mat {
    let k = c.weights.len();
    mat::vstack(&[&c.euclidean, &Mat::from_row_slice(1, k, c.weights.as_slice()), &Mat::from_row_slice(1, k, c.infinities.as_slice())], k)
}
