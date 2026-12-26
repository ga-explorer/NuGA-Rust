//! Velocities of moving points, and Euclidean motions with their rates (port of `geometry/motions.py`).
//!
//! A map of the Euclidean space that changes with a parameter moves its image points with a velocity field. For a conformal map the
//! field at the image point y is `v(y) = a + Ω y + λ y + ½|y|² b - (b·y) y` with a vector a, a skew-symmetric matrix Ω, a number λ and
//! a vector b. Rigid motions have λ = 0 and b = 0. CGA and PGA store the same field as different bivectors.
use crate::calculus::spaces::SimilitudeTangent;
use crate::error::{value_err, Result};
use crate::mat::{self, Mat, Vector};
use crate::{Similitude, Space};

use super::vectors::PolarAngle;

/// The map `x ↦ s R x + t`.
#[derive(Debug, Clone)]
pub struct EuclideanMotion {
    pub rotation: Mat,
    pub translation: Vector,
    pub scaling_factor: f64,
}

impl EuclideanMotion {
    /// The map that moves no point.
    pub fn identity(n: usize) -> Self {
        Self { rotation: mat::eye(n), translation: Vector::zeros(n), scaling_factor: 1.0 }
    }
    /// The image of a point.
    pub fn map_point(&self, x: &Vector) -> Vector {
        &self.rotation * x * self.scaling_factor + &self.translation
    }
}

/// The groups of transformations of the Euclidean space.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum TransformationGroup {
    Translation,
    /// Rotations about the origin.
    Rotation,
    /// Rotations and translations.
    Rigid,
    /// Rigid motions and scalings.
    Similarity,
    /// All maps that keep angles.
    Conformal,
}
impl TransformationGroup {
    pub fn has_scale(self) -> bool {
        matches!(self, Self::Similarity | Self::Conformal)
    }
}
impl std::str::FromStr for TransformationGroup {
    type Err = crate::NugaError;
    fn from_str(s: &str) -> Result<Self> {
        Ok(match s {
            "translation" => Self::Translation,
            "rotation" => Self::Rotation,
            "rigid" => Self::Rigid,
            "similarity" => Self::Similarity,
            "conformal" => Self::Conformal,
            _ => return value_err("the group must be one of translation, rotation, rigid, similarity, conformal"),
        })
    }
}

/// The velocity fields of several directions. `linear` and `special` have a row for each direction.
#[derive(Debug, Clone)]
pub struct VelocityField {
    pub linear: Mat,
    pub angular: Vec<Mat>,
    pub scale: Vec<f64>,
    pub special: Mat,
}
impl VelocityField {
    /// The field of points that do not move, for p directions in n dimensions.
    pub fn zero(p: usize, n: usize) -> Self {
        Self { linear: Mat::zeros(p, n), angular: vec![Mat::zeros(n, n); p], scale: vec![0.0; p], special: Mat::zeros(p, n) }
    }
    pub fn of_linear(linear: Mat) -> Self {
        Self { linear: linear.clone(), ..Self::zero(linear.nrows(), linear.ncols()) }
    }
    pub fn of_angular(angular: Vec<Mat>, n: usize) -> Self {
        Self { angular: angular.clone(), ..Self::zero(angular.len(), n) }
    }
    /// The generators of a group: translations, the planes (1,2), (1,3), …, (2,3), …, the scaling, and the special conformal maps.
    pub fn of_group(group: TransformationGroup, n: usize) -> Self {
        let pairs: Vec<(usize, usize)> = if group == TransformationGroup::Translation {
            vec![]
        } else {
            (0..n).flat_map(|i| (i + 1..n).map(move |j| (i, j))).collect()
        };
        let shifts = if group == TransformationGroup::Rotation { 0 } else { n };
        let specials = if group == TransformationGroup::Conformal { n } else { 0 };
        let mut f = Self::zero(shifts + pairs.len() + group.has_scale() as usize + specials, n);
        for i in 0..shifts {
            f.linear[(i, i)] = 1.0;
        }
        for (k, (i, j)) in pairs.iter().enumerate() {
            f.angular[shifts + k][(*i, *j)] = -1.0;
            f.angular[shifts + k][(*j, *i)] = 1.0;
        }
        if group.has_scale() {
            f.scale[shifts + pairs.len()] = 1.0;
        }
        let p = f.count();
        for i in 0..specials {
            f.special[(p - n + i, i)] = 1.0;
        }
        f
    }
    /// The field of a step d in these generators, with one direction.
    pub fn combined(&self, d: &Vector) -> Self {
        let n = self.linear.ncols();
        let angular = self.angular.iter().zip(d.iter()).fold(Mat::zeros(n, n), |m, (w, x)| m + w * *x);
        let scale = self.scale.iter().zip(d.iter()).map(|(s, x)| s * x).sum();
        let one_row = |m: &Mat| rows(1, n, |_| m.tr_mul(d));
        Self { linear: one_row(&self.linear), angular: vec![angular], scale: vec![scale], special: one_row(&self.special) }
    }
    /// The field of the map followed by the translation by t, for a field without special part.
    pub fn after_translation(mut self, t: &Vector, dt: &Mat) -> Self {
        for (k, w) in self.angular.iter().enumerate() {
            let step = dt.row(k) - (w * t).transpose() - t.transpose() * self.scale[k];
            let row = self.linear.row(k) + step;
            self.linear.set_row(k, &row);
        }
        self
    }
    /// The field of the rotation R about the point p, with `R' = Ω R`.
    pub(crate) fn about_point(angular: Vec<Mat>, rotation: &Mat, p: &Vector, dp: &Mat) -> Self {
        let rp = rotation * p;
        let mut dt = dp - dp * rotation.transpose();
        for (k, w) in angular.iter().enumerate() {
            let row = dt.row(k) - (w * &rp).transpose();
            dt.set_row(k, &row);
        }
        Self::of_angular(angular, p.len()).after_translation(&(p - rp), &dt)
    }
    /// The number of directions.
    pub fn count(&self) -> usize {
        self.scale.len()
    }
}

/// The velocity of a moving body: the velocity field `v(x) = a + Ω x + λ x`.
///
/// `linear` is the velocity of the point at the origin, `angular` the skew-symmetric matrix Ω and `scale` the relative rate λ of the
/// lengths. In three dimensions the field with λ = 0 is a screw.
#[derive(Debug, Clone)]
pub struct RigidVelocity {
    pub linear: Vector,
    pub angular: Mat,
    pub scale: f64,
}
impl RigidVelocity {
    pub fn new(linear: Vector, angular: Mat, scale: f64) -> Result<Self> {
        if angular.shape() != (linear.len(), linear.len()) {
            return value_err("the angular part must be a square matrix of the size of the linear part");
        }
        Ok(Self { linear, angular, scale })
    }
    /// The velocity of the point of the body that is at this position now.
    pub fn at(&self, x: &Vector) -> Vector {
        &self.linear + &self.angular * x + x * self.scale
    }
    /// `√(½ Σ Ωᵢⱼ²)`, the usual angular speed in two and three dimensions.
    pub fn angular_speed(&self) -> f64 {
        self.angular.norm() / 2f64.sqrt()
    }
    /// The vector ω with `Ω x = ω × x`, in three dimensions.
    pub fn angular_velocity(&self) -> Result<Vector> {
        if self.linear.len() != 3 {
            return value_err("this quantity is defined in three dimensions only");
        }
        let w = &self.angular;
        Ok(Vector::from_vec(vec![w[(2, 1)], w[(0, 2)], w[(1, 0)]]))
    }
    /// The advance along the screw axis for each radian. Infinite for a translation.
    pub fn pitch(&self) -> Result<f64> {
        let w = self.angular_velocity()?;
        let s = w.norm_squared();
        Ok(if s > 0.0 {
            w.dot(&self.linear) / s
        } else if self.linear.iter().any(|x| *x != 0.0) {
            f64::INFINITY
        } else {
            0.0
        })
    }
    /// The point of the screw axis nearest to the origin.
    pub fn axis_point(&self) -> Result<Vector> {
        let w = self.angular_velocity()?;
        let s = w.norm_squared();
        if !(s > 0.0) {
            return value_err("a translation has no screw axis at a finite position");
        }
        Ok(w.cross(&self.linear) / s)
    }
    /// The same velocity in the coordinates of the body, whose position is `x ↦ s R x + t`.
    pub fn in_body(&self, motion: &EuclideanMotion) -> Self {
        let r = motion.rotation.transpose();
        Self { linear: &r * self.at(&motion.translation) / motion.scaling_factor, angular: &r * &self.angular * &motion.rotation, scale: self.scale }
    }
}

// --------------------------------------------------------------------------------------------------------- rotations and planes

pub(crate) fn row(m: &Mat, k: usize) -> Vector {
    m.row(k).transpose()
}
pub(crate) fn rows(p: usize, n: usize, f: impl Fn(usize) -> Vector) -> Mat {
    let mut m = Mat::zeros(p, n);
    for k in 0..p {
        m.set_row(k, &f(k).transpose());
    }
    m
}
fn wedge(a: &Vector, b: &Vector) -> Mat {
    a * b.transpose() - b * a.transpose()
}
fn versed(angle: f64) -> f64 {
    2.0 * (0.5 * angle).sin().powi(2)
}

/// The rotation by an angle in the plane of u and v, from u towards v, and its angular rates `R' = Ω R`.
pub(crate) fn plane_rotation(u: &Vector, du: &Mat, v: &Vector, dv: &Mat, angle: f64, dangle: &[f64], tolerance: f64) -> Result<(Mat, Vec<Mat>)> {
    let b = wedge(v, u);
    let size = b.norm() / 2f64.sqrt();
    if !(size > tolerance) {
        return value_err("the vectors must span a plane");
    }
    let j = b / size;
    let (s, versed) = (angle.sin(), versed(angle));
    let r = mat::eye(u.len()) + &j * s + &j * &j * versed;
    let rates = (0..dangle.len())
        .map(|k| {
            let mut dj = (wedge(&row(dv, k), u) + wedge(v, &row(du, k))) / size;
            dj -= &j * (0.5 * dj.dot(&j));
            let djj = &dj * &j + &j * &dj;
            // The part of dR that moves the angle is θ'·J·R, so only the rate of the plane goes through Rᵀ.
            let w = (dj * s + djj * versed) * r.transpose();
            &j * dangle[k] + (&w - w.transpose()) * 0.5
        })
        .collect();
    Ok((r, rates))
}
/// The right-handed rotation about an axis in three dimensions, and its angular rates.
pub(crate) fn axis_rotation(axis: &Vector, daxis: &Mat, angle: f64, dangle: &[f64], tolerance: f64) -> Result<(Mat, Vec<Mat>)> {
    let (d, dd) = unit(axis, daxis, tolerance)?;
    let (s, versed) = (angle.sin(), versed(angle));
    let k = cross_matrix(&d);
    let rates = (0..dangle.len())
        .map(|i| {
            let x = row(&dd, i);
            cross_matrix(&(&d * dangle[i] + &x * s + d.cross(&x) * versed))
        })
        .collect();
    Ok((mat::eye(3) + &k * s + &k * &k * versed, rates))
}
/// A vector divided by its length, and its rates.
pub(crate) fn unit(a: &Vector, da: &Mat, tolerance: f64) -> Result<(Vector, Mat)> {
    let size = a.norm();
    if !(size > tolerance) {
        return value_err("a direction must not be zero");
    }
    let d = a / size;
    let dd = da / size;
    let along = &dd * &d;
    Ok((d.clone(), dd - along * d.transpose()))
}
/// The matrix of `x ↦ w × x`.
pub(crate) fn cross_matrix(w: &Vector) -> Mat {
    Mat::from_row_slice(3, 3, &[0.0, -w[2], w[1], w[2], 0.0, -w[0], -w[1], w[0], 0.0])
}
/// The reflection in the plane `n·x = δ`: its matrix, its translation part and its velocity field.
pub(crate) fn plane_reflection(normal: &Vector, dnormal: &Mat, distance: f64, ddistance: &[f64]) -> Result<(Mat, Vector, VelocityField)> {
    let size = normal.norm();
    if size == 0.0 {
        return value_err("Plane normal cannot be zero.");
    }
    let n = normal / size;
    let d = distance / size;
    let p = ddistance.len();
    let mut field = VelocityField::zero(p, n.len());
    for k in 0..p {
        let dn = row(dnormal, k) / size;
        let along = dn.dot(&n);
        let dn = dn - &n * along;
        let dd = ddistance[k] / size - along * d;
        field.linear.set_row(k, &((&n * dd - &dn * d) * 2.0).transpose());
        field.angular[k] = wedge(&dn, &n) * 2.0;
    }
    Ok((mat::eye(n.len()) - &n * n.transpose() * 2.0, &n * (2.0 * d), field))
}
/// The field of the motion `x ↦ R (M₁ x) + t`, where the second motion has the rotation R and the translation t.
pub(crate) fn compose_fields(second: &VelocityField, rotation: &Mat, translation: &Vector, first: &VelocityField) -> VelocityField {
    let (p, n) = first.linear.shape();
    let turned: Vec<Mat> = first.angular.iter().map(|w| rotation * w * rotation.transpose()).collect();
    let linear = rows(p, n, |k| row(&second.linear, k) + rotation * row(&first.linear, k) - &turned[k] * translation);
    let angular = turned.iter().zip(&second.angular).map(|(a, b)| a + b).collect();
    VelocityField { linear, angular, ..VelocityField::zero(p, n) }
}

/// What the projective and the conformal models of Euclidean geometry have in common: versors of motions, and their velocity fields.
pub trait MotionModel: Clone {
    /// The space of the points.
    fn euclidean(&self) -> &Space;
    /// The space of the blades and the versors.
    fn blade_space(&self) -> &Space;
    /// True for a conformal model, which also has scaling and conformal maps.
    fn is_conformal(&self) -> bool;
    /// The versor of `x ↦ s R x + t`. A PGA versor needs s = 1.
    fn motion(&self, motion: &EuclideanMotion) -> Result<Similitude>;
    /// The map of a versor of a similarity.
    fn motion_of(&self, versor: &Similitude) -> Result<EuclideanMotion>;
    /// A versor whose map moves the points with a velocity field.
    fn with_velocity_field(&self, versor: &Similitude, field: &VelocityField) -> Result<SimilitudeTangent>;
    /// The velocity field of a versor.
    fn velocity_field(&self, versor: &SimilitudeTangent) -> Result<VelocityField>;
    /// The matrix of a versor on the null coordinates (v, w, s) of the conformal vectors `v + w e_o + s e_∞`.
    fn null_matrix(&self, versor: &Similitude) -> Result<Mat>;
    /// The versor of a matrix on the null coordinates. Only for a conformal model.
    fn from_null_matrix(&self, m: &Mat) -> Result<Similitude>;

    #[doc(hidden)]
    fn plane_sign(&self) -> f64;
    #[doc(hidden)]
    fn plain_plane_reflection(&self, normal: &[f64], distance: f64) -> Result<Similitude>;
    #[doc(hidden)]
    fn plain_point_reflection(&self, point: &[f64]) -> Result<Similitude>;
    #[doc(hidden)]
    fn plain_rotation_2d(&self, point: &[f64; 2], angle: PolarAngle) -> Result<Similitude>;
    #[doc(hidden)]
    fn plain_rotation_3d(&self, point: &[f64; 3], axis: &[f64; 3], angle: PolarAngle) -> Result<Similitude>;
    #[doc(hidden)]
    fn plain_screw_motion(&self, point: &[f64; 3], axis: &[f64; 3], angle: PolarAngle, distance: f64) -> Result<Similitude>;
    #[doc(hidden)]
    fn plain_line_reflection(&self, point: &[f64; 3], direction: &[f64; 3]) -> Result<Similitude>;
    #[doc(hidden)]
    fn plain_glide_reflection(&self, normal: &[f64], distance: f64, translation: &[f64]) -> Result<Similitude>;
    #[doc(hidden)]
    fn plain_align_planes(&self, a: &[f64], distance_a: f64, b: &[f64], distance_b: f64) -> Result<Similitude>;

    /// The velocity of a moving body along a direction, counted from 1, from its versor with rates. The result is in the fixed frame,
    /// or in the frame of the body.
    fn get_velocity(&self, versor: &SimilitudeTangent, direction: usize, in_body: bool) -> Result<RigidVelocity> {
        let f = self.velocity_field(versor)?;
        let k = direction - 1;
        let size = f.linear.row(k).amax().max(f.angular[k].amax()).max(f.scale[k].abs()).max(f.special.row(k).amax());
        if f.special.row(k).amax() > self.blade_space().tolerances().geometric * size {
            return value_err("the map does not stay a Euclidean similarity in this direction");
        }
        let v = RigidVelocity::new(row(&f.linear, k), f.angular[k].clone(), f.scale[k])?;
        Ok(if in_body { v.in_body(&self.motion_of(versor.value())?) } else { v })
    }
}
