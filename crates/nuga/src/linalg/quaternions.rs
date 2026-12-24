//! Quaternions as rotors of 3-D space, and dual quaternions for rigid motions, points, lines and planes (port of
//! `nuga/linalg/quaternions.py`).
//!
//! Conventions (those of the C# library, so stored components can be exchanged):
//!
//! * A [`Quaternion`] is stored as (w, x, y, z). The rotation by θ about the unit axis n (right-hand rule) is
//!   `(cos θ/2, −sin θ/2 · n)`: the imaginary part is the bivector part of a geometric-algebra rotor. This is the
//!   conjugate of the convention of most graphics libraries.
//! * The real part of a [`DualQuaternion`] motion is `(cos θ/2, +sin θ/2 · n)`, the usual convention for rigid motions.
//!   [`DualQuaternion::rotation`] returns the rotation as a [`Quaternion`].
//! * The plain arrays `[w, x, y, z]` that [`crate::geometry`] takes have the usual sign `+sin θ/2 · n`. The `From`
//!   conversions between them and the types of this module conjugate where that is needed.
use crate::algebra::{GeometricAlgebra, Multivector};
use crate::error::{value_err, Result};
use crate::geometry::vectors::{DualQuaternion as MotorParts, Quaternion as PlainQuaternion};
use crate::mat::{Mat, Vector};
use std::ops::{Add, Mul, Neg, Sub};

pub const DEFAULT_TOLERANCE: f64 = 1e-12;

type V3 = [f64; 3];

fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn scale(a: V3, s: f64) -> V3 {
    a.map(|x| x * s)
}
fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn norm(a: V3) -> f64 {
    a[0].hypot(a[1]).hypot(a[2])
}
fn unit(v: V3, what: &str) -> Result<V3> {
    let n = norm(v);
    if n == 0.0 {
        return value_err(format!("The {what} must not be zero."));
    }
    Ok(v.map(|x| x / n))
}
/// sin x / x.
fn sinc(x: f64) -> f64 {
    if x == 0.0 {
        1.0
    } else {
        x.sin() / x
    }
}

/// w + x i + y j + z k.
///
/// With the rotor convention of this type the product `a * b` rotates by a first and then by b, which is what
/// `a.then(b)` says in words. (The real parts of [`DualQuaternion`] compose the other way round.)
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Quaternion {
    pub w: f64,
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

impl Quaternion {
    pub const IDENTITY: Self = Quaternion::new(1.0, 0.0, 0.0, 0.0);
    pub const ZERO: Self = Quaternion::new(0.0, 0.0, 0.0, 0.0);

    pub const fn new(w: f64, x: f64, y: f64, z: f64) -> Self {
        Quaternion { w, x, y, z }
    }
    /// `scalar + v_x i + v_y j + v_z k`.
    pub fn from_scalar_vector(scalar: f64, v: V3) -> Self {
        Self::new(scalar, v[0], v[1], v[2])
    }
    /// Right-handed rotation by `angle` (radians) about `axis`.
    pub fn from_axis_angle(axis: V3, angle: f64) -> Result<Self> {
        let (s, c) = (angle / 2.0).sin_cos();
        Ok(Self::from_scalar_vector(c, scale(unit(axis, "axis")?, -s)))
    }
    /// The rotation about `v` by its length in radians.
    pub fn from_rotation_vector(v: V3) -> Self {
        let half = norm(v) / 2.0;
        Self::from_scalar_vector(half.cos(), scale(v, -0.5 * sinc(half)))
    }
    /// From a 3 × 3 rotation matrix (Shepperd's method); the sign is chosen so that w ≥ 0.
    pub fn from_matrix(m: &Mat) -> Result<Self> {
        if m.shape() != (3, 3) {
            return value_err("A 3 × 3 matrix is required.");
        }
        let candidates = [m.trace(), m[(0, 0)], m[(1, 1)], m[(2, 2)]];
        let k = (1..4).fold(0, |best, i| if candidates[i] > candidates[best] { i } else { best });
        let mut q = [0.0; 4];
        if k == 0 {
            q = [1.0 + candidates[0], m[(1, 2)] - m[(2, 1)], m[(2, 0)] - m[(0, 2)], m[(0, 1)] - m[(1, 0)]];
        } else {
            let i = k - 1;
            let (j, l) = ((i + 1) % 3, (i + 2) % 3);
            q[0] = m[(j, l)] - m[(l, j)];
            q[1 + i] = 1.0 + m[(i, i)] - m[(j, j)] - m[(l, l)];
            q[1 + j] = m[(i, j)] + m[(j, i)];
            q[1 + l] = m[(i, l)] + m[(l, i)];
        }
        let q = Self::new(q[0], q[1], q[2], q[3]).normalized()?;
        Ok(if q.w < 0.0 { -q } else { q })
    }
    /// Roll about z first, then pitch about x, then yaw about y.
    pub fn from_yaw_pitch_roll(yaw: f64, pitch: f64, roll: f64) -> Self {
        let about = |v: V3| Self::from_rotation_vector(v);
        about([0.0, 0.0, roll]) * about([pitch, 0.0, 0.0]) * about([0.0, yaw, 0.0])
    }
    /// The shortest rotation that takes the direction of `source` to that of `target`.
    ///
    /// Opposite vectors are rotated by a half-turn about an axis orthogonal to `source`.
    pub fn between(source: V3, target: V3) -> Result<Self> {
        let (a, b) = (unit(source, "source vector")?, unit(target, "target vector")?);
        // half-angle from the two diagonals of the rhombus: accurate for nearly equal and nearly opposite vectors
        let (plus, minus) = (norm(add(a, b)), norm(sub(b, a)));
        let mut n = cross(a, if plus >= minus { sub(b, a) } else { add(b, a) });
        if norm(n) == 0.0 {
            let k = (1..3).fold(0, |best, i| if a[i].abs() < a[best].abs() { i } else { best });
            let mut e = [0.0; 3];
            e[k] = 1.0;
            n = cross(a, e);
        }
        let h = plus.hypot(minus);
        Ok(Self::from_scalar_vector(plus / h, scale(n, -minus / norm(n) / h)))
    }

    /// The part (x, y, z).
    pub fn vector(&self) -> V3 {
        [self.x, self.y, self.z]
    }
    /// (w, x, y, z).
    pub fn to_array(&self) -> [f64; 4] {
        [self.w, self.x, self.y, self.z]
    }
    /// The Euclidean inner product of the four components.
    pub fn dot(&self, o: &Self) -> f64 {
        self.w * o.w + self.x * o.x + self.y * o.y + self.z * o.z
    }
    /// The Euclidean length of the four components.
    pub fn norm(&self) -> f64 {
        self.w.hypot(norm(self.vector()))
    }
    /// True if the difference has at most the length `tolerance`.
    pub fn is_near(&self, o: &Self, tolerance: f64) -> bool {
        (*self - *o).norm() <= tolerance
    }
    /// Compares two rotations: q and −q are the same one.
    pub fn is_same_rotation(&self, o: &Self, tolerance: f64) -> Result<bool> {
        let (a, b) = (self.normalized()?, o.normalized()?);
        Ok((a - b).norm().min((a + b).norm()) <= tolerance)
    }
    /// `w − x i − y j − z k`.
    pub fn conjugate(&self) -> Self {
        Self::new(self.w, -self.x, -self.y, -self.z)
    }
    /// `conjugate / norm²`.
    pub fn inverse(&self) -> Result<Self> {
        let n = self.norm();
        if n == 0.0 {
            return value_err("The zero quaternion has no inverse.");
        }
        Ok(self.conjugate() * (1.0 / n) * (1.0 / n))
    }
    /// The quaternion divided by its norm.
    pub fn normalized(&self) -> Result<Self> {
        let n = self.norm();
        if n == 0.0 {
            return value_err("The zero quaternion cannot be normalized.");
        }
        Ok(*self * (1.0 / n))
    }

    // ---- rotations

    /// The 3 × 3 rotation matrix (the quaternion need not be normalized).
    pub fn to_matrix(&self) -> Result<Mat> {
        let [w, x, y, z] = self.normalized()?.to_array();
        #[rustfmt::skip]
        let m = [
            1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y + w * z), 2.0 * (x * z - w * y),
            2.0 * (x * y - w * z), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z + w * x),
            2.0 * (x * z + w * y), 2.0 * (y * z - w * x), 1.0 - 2.0 * (x * x + y * y),
        ];
        Ok(Mat::from_row_slice(3, 3, &m))
    }
    /// The rotated vector.
    pub fn rotate(&self, v: V3) -> Result<V3> {
        let r = self.to_matrix()? * Vector::from_column_slice(&v);
        Ok([r[0], r[1], r[2]])
    }
    /// This rotation followed by another one.
    pub fn then(&self, next: Self) -> Self {
        *self * next
    }
    /// The angle in [0, 2π) and unit axis; the identity gives angle 0 and the axis (1, 1, 1)/√3.
    pub fn angle_and_axis(&self) -> (f64, V3) {
        let v = scale(self.vector(), -1.0);
        let s = norm(v);
        if s == 0.0 {
            return (0.0, [1.0 / 3f64.sqrt(); 3]);
        }
        (2.0 * s.atan2(self.w), v.map(|x| x / s))
    }
    /// axis · angle in radians, for the equivalent rotation by at most π.
    pub fn to_rotation_vector(&self) -> V3 {
        let (angle, axis) = if self.w >= 0.0 { *self } else { -*self }.angle_and_axis();
        scale(axis, angle)
    }
    /// Normalized linear interpolation along the shorter arc.
    pub fn lerp(&self, o: &Self, t: f64) -> Result<Self> {
        (*self * (1.0 - t) + *o * if self.dot(o) >= 0.0 { t } else { -t }).normalized()
    }
    /// Interpolation of two unit quaternions at constant speed along the shorter arc.
    pub fn slerp(&self, o: &Self, t: f64) -> Result<Self> {
        let c = self.dot(o);
        let (o, c) = if c < 0.0 { (-*o, -c) } else { (*o, c) };
        let perp = o - *self;
        let perp = perp - *self * perp.dot(self);
        let s = perp.norm();
        if s == 0.0 {
            return Ok(*self);
        }
        let (sin, cos) = (t * s.atan2(c)).sin_cos();
        (*self * cos + perp * (sin / s)).normalized()
    }
    /// The rotor w + z e₁₂ + x e₂₃ + y e₃₁ of the 3-D Euclidean algebra.
    ///
    /// For a unit quaternion, `R v R̃` with this rotor equals [`Self::rotate`].
    pub fn to_multivector(&self) -> Multivector {
        let terms = [(0, self.w), (0b011, self.z), (0b110, self.x), (0b101, -self.y)];
        GeometricAlgebra::euclidean().multivector_from_terms(terms).expect("the blades are in range")
    }
}

impl Neg for Quaternion {
    type Output = Self;
    fn neg(self) -> Self {
        Self::new(-self.w, -self.x, -self.y, -self.z)
    }
}
impl Add for Quaternion {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        Self::new(self.w + o.w, self.x + o.x, self.y + o.y, self.z + o.z)
    }
}
impl Sub for Quaternion {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        Self::new(self.w - o.w, self.x - o.x, self.y - o.y, self.z - o.z)
    }
}
impl Mul<f64> for Quaternion {
    type Output = Self;
    fn mul(self, s: f64) -> Self {
        Self::new(self.w * s, self.x * s, self.y * s, self.z * s)
    }
}
/// The Hamilton product.
impl Mul for Quaternion {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        let ([a, b, c, d], [e, f, g, h]) = (self.to_array(), o.to_array());
        Self::new(a * e - b * f - c * g - d * h, a * f + b * e + c * h - d * g, a * g - b * h + c * e + d * f, a * h + b * g - c * f + d * e)
    }
}
/// The same rotation as a plain array for [`crate::geometry`], whose sign is `+sin θ/2`: the conjugate.
impl From<Quaternion> for PlainQuaternion {
    fn from(q: Quaternion) -> Self {
        q.conjugate().to_array()
    }
}
/// The same rotation from a plain array with the sign `+sin θ/2`: the conjugate.
impl From<PlainQuaternion> for Quaternion {
    fn from([w, x, y, z]: PlainQuaternion) -> Self {
        Quaternion::new(w, -x, -y, -z)
    }
}

/// real + ε dual.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DualNumber {
    pub real: f64,
    pub dual: f64,
}

/// Rotation by `angle` about the line through `point` with direction `axis`, with translation `pitch · angle` along it.
/// A pure translation has angle 0, infinite pitch and its length in `distance`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ScrewParameters {
    pub axis: V3,
    pub angle: f64,
    pub pitch: f64,
    pub point: V3,
    pub distance: f64,
}

/// real + ε dual.
///
/// | object | parts |
/// |---|---|
/// | motion | real = unit quaternion, dual = ½ t · real |
/// | point | real = weight w, dual = w·position (imaginary part) |
/// | line | real = direction v, dual = moment m = p × v (Plücker) |
/// | plane | real = normal n, dual = d (scalar): points with n·x + d = 0 |
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DualQuaternion {
    pub real: Quaternion,
    pub dual: Quaternion,
}

fn pure(v: V3) -> Quaternion {
    Quaternion::from_scalar_vector(0.0, v)
}
fn real(w: f64) -> Quaternion {
    Quaternion::new(w, 0.0, 0.0, 0.0)
}

impl DualQuaternion {
    /// The motion that moves nothing.
    pub const IDENTITY: Self = DualQuaternion::new(Quaternion::IDENTITY, Quaternion::ZERO);

    pub const fn new(real: Quaternion, dual: Quaternion) -> Self {
        DualQuaternion { real, dual }
    }
    /// The point `position / weight`: like homogeneous coordinates, the position is not multiplied.
    pub fn point(position: V3, weight: f64) -> Self {
        Self::new(real(weight), pure(position))
    }
    /// Plücker coordinates; direction and moment must be orthogonal.
    pub fn line(direction: V3, moment: V3) -> Result<Self> {
        if dot(direction, moment).abs() > 1e-9 * norm(direction) * norm(moment) {
            return value_err("The direction and moment of a line must be orthogonal.");
        }
        Ok(Self::new(pure(direction), pure(moment)))
    }
    /// The line from the position p to the position q.
    pub fn line_through(p: V3, q: V3) -> Result<Self> {
        let d = sub(q, p);
        Self::line(d, cross(p, d))
    }
    /// {x : normal·x + d = 0}.
    pub fn plane(normal: V3, d: f64) -> Self {
        Self::new(pure(normal), real(d))
    }
    /// The motion x ↦ x + t.
    pub fn translation(t: V3) -> Self {
        Self::new(Quaternion::IDENTITY, pure(scale(t, 0.5)))
    }
    /// The motion x ↦ rotation(x) + translation.
    pub fn motion(translation: V3, rotation: Quaternion) -> Result<Self> {
        let r = rotation.normalized()?.conjugate();
        Ok(Self::new(r, pure(scale(translation, 0.5)) * r))
    }
    /// From a 4 × 4 rigid transformation acting on column vectors.
    pub fn from_matrix(m: &Mat) -> Result<Self> {
        if m.shape() != (4, 4) {
            return value_err("A 4 × 4 matrix is required.");
        }
        Self::motion([m[(0, 3)], m[(1, 3)], m[(2, 3)]], Quaternion::from_matrix(&m.view((0, 0), (3, 3)).into_owned())?)
    }
    /// Rotation about the line (point, axis) with translation `pitch · angle` along it.
    pub fn screw(axis: V3, angle: f64, pitch: f64, point: V3) -> Result<Self> {
        let n = unit(axis, "axis")?;
        let m = cross(point, n);
        let dist = pitch * angle / 2.0;
        let (s, c) = (angle / 2.0).sin_cos();
        Ok(Self::new(Quaternion::from_scalar_vector(c, scale(n, s)), Quaternion::from_scalar_vector(-dist * s, add(scale(n, dist * c), scale(m, s)))))
    }

    // ---- algebra

    /// The product with a dual number.
    pub fn times_dual_number(&self, o: DualNumber) -> Self {
        Self::new(self.real * o.real, self.real * o.dual + self.dual * o.real)
    }
    /// The parts exchanged (the "dual" of the C# library).
    pub fn swapped(&self) -> Self {
        Self::new(self.dual, self.real)
    }
    /// Both quaternion parts conjugated: the inverse of a unit motion.
    pub fn conjugate(&self) -> Self {
        Self::new(self.real.conjugate(), self.dual.conjugate())
    }
    /// The dual part negated.
    pub fn dual_conjugate(&self) -> Self {
        Self::new(self.real, -self.dual)
    }
    /// Both conjugations together.
    pub fn combined_conjugate(&self) -> Self {
        Self::new(self.real.conjugate(), -self.dual.conjugate())
    }
    /// The norm as a [`DualNumber`].
    pub fn norm(&self) -> DualNumber {
        let r = self.real.norm();
        DualNumber { real: r, dual: if r == 0.0 { 0.0 } else { self.real.dot(&self.dual) / r } }
    }
    /// The scalar product as a [`DualNumber`].
    pub fn scalar_product(&self, o: &Self) -> DualNumber {
        DualNumber { real: self.real.dot(&o.real), dual: self.real.dot(&o.dual) + self.dual.dot(&o.real) }
    }
    /// The dual cross product of two lines: the vector part of the product.
    pub fn screw_product(&self, o: &Self) -> Self {
        let p = *self * *o;
        Self::new(pure(p.real.vector()), pure(p.dual.vector()))
    }
    /// The inverse for the product; the real part must not vanish.
    pub fn inverse(&self) -> Result<Self> {
        let r = self.real.inverse()?;
        Ok(Self::new(r, -(r * self.dual * r)))
    }
    /// Unit real part, with the dual part made orthogonal to it.
    pub fn normalized(&self) -> Result<Self> {
        let q = self.divided_by_real_norm("The real part is zero.")?;
        Ok(Self::new(q.real, q.dual - q.real * q.real.dot(&q.dual)))
    }
    /// A line with unit direction, or a plane with unit normal.
    pub fn normalized_flat(&self) -> Result<Self> {
        self.divided_by_real_norm("The direction or normal is zero.")
    }
    fn divided_by_real_norm(&self, message: &str) -> Result<Self> {
        let n = self.real.norm();
        if n == 0.0 {
            return value_err(message);
        }
        Ok(*self * (1.0 / n))
    }
    /// The logarithm of a motion (two pure quaternions), for the rotation by at most π.
    pub fn log(&self) -> Result<Self> {
        let q = self.normalized()?;
        let q = if q.real.w < 0.0 { -q } else { q };
        let (r, d, c) = (q.real.vector(), q.dual.vector(), q.real.w);
        let s = norm(r);
        let h = s.atan2(c);
        let h2 = h * h;
        let k = if s == 0.0 { 1.0 } else { h / s };
        let factor = if h < 0.1 {
            // series of (1 − h cot h)/sin²h, whose closed form cancels
            k * k * (1.0 / 3.0 + h2 * (1.0 / 45.0 + h2 * (2.0 / 945.0 + h2 * (1.0 / 4725.0 + h2 * 2.0 / 93555.0))))
        } else {
            (1.0 - k * c) / (s * s)
        };
        Ok(Self::new(pure(scale(r, k)), pure(sub(scale(d, k), scale(r, q.dual.w * factor)))))
    }
    /// The exponential of a pure dual quaternion.
    pub fn exp(&self) -> Self {
        let (a, b) = (self.real.vector(), self.dual.vector());
        let h = norm(a);
        let h2 = h * h;
        let k = sinc(h);
        let factor = if h < 0.1 { -1.0 / 3.0 + h2 * (1.0 / 30.0 + h2 * (-1.0 / 840.0 + h2 / 45360.0)) } else { (h.cos() - k) / h2 };
        let ab = dot(a, b);
        Self::new(Quaternion::from_scalar_vector(h.cos(), scale(a, k)), Quaternion::from_scalar_vector(-ab * k, add(scale(b, k), scale(a, ab * factor))))
    }
    /// `exp(t · log)`: the fraction t of the screw motion.
    pub fn power(&self, t: f64) -> Result<Self> {
        Ok((self.log()? * t).exp())
    }

    // ---- motions

    /// True for a unit real part and a dual part orthogonal to it.
    pub fn is_motion(&self, tolerance: f64) -> bool {
        (self.real.norm() - 1.0).abs() <= tolerance && self.real.dot(&self.dual).abs() <= tolerance
    }
    /// The rotation part, in the convention of [`Quaternion`].
    pub fn rotation(&self) -> Result<Quaternion> {
        Ok(self.real.normalized()?.conjugate())
    }
    /// The translation t of x ↦ R x + t.
    pub fn translation_vector(&self) -> Result<V3> {
        let n = self.real.norm();
        if n == 0.0 {
            return value_err("The real part is zero.");
        }
        Ok((self.dual * (2.0 / n) * (self.real.conjugate() * (1.0 / n))).vector())
    }
    /// The 4 × 4 matrix of the motion, acting on column vectors.
    pub fn to_matrix(&self) -> Result<Mat> {
        let (r, t) = (self.rotation()?.to_matrix()?, self.translation_vector()?);
        Ok(Mat::from_fn(4, 4, |i, j| match (i, j) {
            (3, 3) => 1.0,
            (3, _) => 0.0,
            (_, 3) => t[i],
            _ => r[(i, j)],
        }))
    }
    /// The moved position.
    pub fn transform_position(&self, p: V3) -> Result<V3> {
        Ok(add(self.transform_vector(p)?, self.translation_vector()?))
    }
    /// The rotated free vector.
    pub fn transform_vector(&self, v: V3) -> Result<V3> {
        self.rotation()?.rotate(v)
    }
    /// Moves a line.
    pub fn transform_line(&self, line: &Self) -> Self {
        *self * *line * self.conjugate()
    }
    /// Moves a plane.
    pub fn transform_plane(&self, plane: &Self) -> Self {
        *self * *plane * self.combined_conjugate()
    }
    /// Moves a point given as a dual quaternion.
    pub fn transform_point(&self, point: &Self) -> Self {
        *self * *point * self.combined_conjugate()
    }
    /// Axis, angle in [0, π], pitch, the axis point nearest to the origin, and the distance along the axis.
    pub fn screw_parameters(&self) -> Result<ScrewParameters> {
        let q = if self.real.w < 0.0 { -*self } else { *self };
        let t = q.translation_vector()?;
        let r = q.real.normalized()?;
        let s = norm(r.vector());
        let angle = 2.0 * s.atan2(r.w);
        if angle < DEFAULT_TOLERANCE {
            let length = norm(t);
            let (axis, pitch) = if length > 0.0 { (t.map(|x| x / length), f64::INFINITY) } else { ([0.0; 3], 0.0) };
            return Ok(ScrewParameters { axis, angle: 0.0, pitch, point: [0.0; 3], distance: length });
        }
        let axis = r.vector().map(|x| x / s);
        let along = dot(axis, t);
        let perp = sub(t, scale(axis, along));
        let point = scale(add(perp, scale(cross(axis, perp), r.w / s)), 0.5);
        Ok(ScrewParameters { axis, angle, pitch: along / angle, point, distance: along })
    }
    /// Normalized linear interpolation (dual linear blending of two motions).
    pub fn lerp(&self, o: &Self, t: f64) -> Result<Self> {
        blend(&[*self, *o], &[1.0 - t, t])
    }
    /// Screw interpolation: constant-speed motion along the screw from this motion to the other.
    pub fn sclerp(&self, o: &Self, t: f64) -> Result<Self> {
        (*self * (self.conjugate() * *o).power(t)?).normalized()
    }

    // ---- geometry

    /// Reflects a point in this plane.
    pub fn reflect_point(&self, p: &Self) -> Result<Self> {
        let n = self.normalized_flat()?;
        Ok(-(n * p.conjugate() * n))
    }
    /// Reflects a plane in this plane.
    pub fn reflect_plane(&self, plane: &Self) -> Result<Self> {
        self.reflect_point(plane)
    }
    /// Reflects a line in this plane.
    pub fn reflect_line(&self, line: &Self) -> Result<Self> {
        let n = self.normalized_flat()?;
        Ok(n * line.combined_conjugate() * n.conjugate())
    }
    /// The position of a point.
    pub fn position(&self) -> Result<V3> {
        if self.real.w == 0.0 {
            return value_err("A point at infinity has no position.");
        }
        Ok(self.dual.vector().map(|x| x / self.real.w))
    }
}

impl Neg for DualQuaternion {
    type Output = Self;
    fn neg(self) -> Self {
        Self::new(-self.real, -self.dual)
    }
}
impl Add for DualQuaternion {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        Self::new(self.real + o.real, self.dual + o.dual)
    }
}
impl Sub for DualQuaternion {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        Self::new(self.real - o.real, self.dual - o.dual)
    }
}
impl Mul<f64> for DualQuaternion {
    type Output = Self;
    fn mul(self, s: f64) -> Self {
        Self::new(self.real * s, self.dual * s)
    }
}
impl Mul for DualQuaternion {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        Self::new(self.real * o.real, self.real * o.dual + self.dual * o.real)
    }
}
/// The rotation and translation that `motor_from_dual_quaternion_3d` takes. Both types keep the real part with the usual
/// sign, so the components are the same.
impl From<DualQuaternion> for MotorParts {
    fn from(q: DualQuaternion) -> Self {
        MotorParts { real: q.real.to_array(), dual: q.dual.to_array() }
    }
}
impl From<MotorParts> for DualQuaternion {
    fn from(q: MotorParts) -> Self {
        let f = |[w, x, y, z]: [f64; 4]| Quaternion::new(w, x, y, z);
        DualQuaternion::new(f(q.real), f(q.dual))
    }
}

/// Normalized weighted sum of motions, with antipodal representatives flipped to agree.
pub fn blend(motions: &[DualQuaternion], weights: &[f64]) -> Result<DualQuaternion> {
    if motions.len() != weights.len() {
        return value_err("Motions and weights must have the same length.");
    }
    let mut total = DualQuaternion::new(Quaternion::ZERO, Quaternion::ZERO);
    for (q, &w) in motions.iter().zip(weights) {
        total = total + if total.real.dot(&q.real) >= 0.0 { *q } else { -*q } * w;
    }
    total.normalized()
}

// ---------------------------------------------------------------- incidence of points, lines and planes

/// The line through two (weighted) points.
pub fn join_points(p: &DualQuaternion, q: &DualQuaternion) -> Result<DualQuaternion> {
    let (a, b) = (p.dual.vector(), q.dual.vector());
    DualQuaternion::line(sub(scale(b, p.real.w), scale(a, q.real.w)), cross(a, b))
}
/// The plane that contains a line and a point.
pub fn join_line_point(line: &DualQuaternion, p: &DualQuaternion) -> DualQuaternion {
    let (v, m, x) = (line.real.vector(), line.dual.vector(), p.dual.vector());
    DualQuaternion::plane(add(cross(v, x), scale(m, p.real.w)), -dot(m, x))
}
/// The line in which two planes meet.
pub fn meet_planes(a: &DualQuaternion, b: &DualQuaternion) -> Result<DualQuaternion> {
    let (n1, n2) = (a.real.vector(), b.real.vector());
    DualQuaternion::line(cross(n1, n2), sub(scale(n2, a.dual.w), scale(n1, b.dual.w)))
}
/// The point in which a line meets a plane.
pub fn meet_line_plane(line: &DualQuaternion, plane: &DualQuaternion) -> Result<DualQuaternion> {
    let (v, m, n) = (line.real.vector(), line.dual.vector(), plane.real.vector());
    let w = dot(v, n);
    if w.abs() <= DEFAULT_TOLERANCE * norm(v) * norm(n) {
        return value_err("The line and plane are parallel and do not intersect.");
    }
    Ok(DualQuaternion::point(sub(cross(n, m), scale(v, plane.dual.w)), w))
}
/// The line through a point orthogonal to a plane.
pub fn perpendicular_line(p: &DualQuaternion, plane: &DualQuaternion) -> Result<DualQuaternion> {
    let n = plane.real.vector();
    DualQuaternion::line(scale(n, p.real.w), cross(p.dual.vector(), n))
}
/// The plane through a point orthogonal to a line.
pub fn perpendicular_plane(p: &DualQuaternion, line: &DualQuaternion) -> DualQuaternion {
    let v = line.real.vector();
    DualQuaternion::plane(scale(v, p.real.w), -dot(v, p.dual.vector()))
}
/// The point of a line or plane nearest to the origin.
pub fn closest_point_to_origin(flat: &DualQuaternion) -> DualQuaternion {
    let (n, m) = (flat.real.vector(), flat.dual.vector());
    let is_line = m.iter().any(|&x| x != 0.0) || flat.dual.w == 0.0;
    DualQuaternion::point(if is_line { cross(n, m) } else { scale(n, -flat.dual.w) }, dot(n, n))
}
/// The distance of two points.
pub fn distance_point_point(p: &DualQuaternion, q: &DualQuaternion) -> Result<f64> {
    Ok(norm(sub(p.position()?, q.position()?)))
}
/// The distance of a point from a line.
pub fn distance_point_line(p: &DualQuaternion, line: &DualQuaternion) -> Result<f64> {
    let v = line.real.vector();
    Ok(norm(sub(cross(p.position()?, v), line.dual.vector())) / norm(v))
}
/// The distance of a point from a plane.
pub fn distance_point_plane(p: &DualQuaternion, plane: &DualQuaternion) -> Result<f64> {
    let n = plane.real.vector();
    Ok((dot(n, p.position()?) + plane.dual.w).abs() / norm(n))
}
/// The distance of two lines, also for parallel ones.
pub fn distance_line_line(a: &DualQuaternion, b: &DualQuaternion) -> Result<f64> {
    let (a, b) = (a.normalized_flat()?, b.normalized_flat()?);
    let (v1, v2, m1, m2) = (a.real.vector(), b.real.vector(), a.dual.vector(), b.dual.vector());
    let sine = norm(cross(v1, v2));
    if sine > DEFAULT_TOLERANCE {
        return Ok((dot(v1, m2) + dot(v2, m1)).abs() / sine);
    }
    Ok(norm(sub(m1, scale(m2, 1f64.copysign(dot(v1, v2))))))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn near(a: V3, b: V3) -> bool {
        norm(sub(a, b)) < 1e-14
    }

    #[test]
    fn rotations_follow_the_rotor_convention() {
        let q = Quaternion::from_axis_angle([0.0, 0.0, 2.0], std::f64::consts::FRAC_PI_2).unwrap();
        assert!(q.z < 0.0);
        assert!(near(q.rotate([1.0, 0.0, 0.0]).unwrap(), [0.0, 1.0, 0.0]));
        let p = Quaternion::from_axis_angle([1.0, 0.0, 0.0], 0.7).unwrap();
        let v = [0.3, -1.2, 0.8];
        assert!(near(q.then(p).rotate(v).unwrap(), p.rotate(q.rotate(v).unwrap()).unwrap()));
        assert!(Quaternion::from_matrix(&q.to_matrix().unwrap()).unwrap().is_near(&q, 1e-15));
        // the same sandwich product as the rotor of the geometric algebra
        let ga = GeometricAlgebra::euclidean();
        let r = q.then(p).to_multivector();
        let image = r.gp(&ga.vector(&v).unwrap()).unwrap().gp(&r.reverse()).unwrap();
        assert!(near([0, 1, 2].map(|i| image.get(&[i])), q.then(p).rotate(v).unwrap()));
    }

    #[test]
    fn plain_arrays_describe_the_same_rotation() {
        let q = Quaternion::from_axis_angle([1.0, -2.0, 0.5], 1.1).unwrap();
        let plain: PlainQuaternion = q.into();
        assert!((crate::geometry::vectors::quaternion_rotation_matrix(&plain) - q.to_matrix().unwrap()).norm() < 1e-15);
        assert_eq!(Quaternion::from(plain), q);
        let m = DualQuaternion::motion([1.0, 2.0, 3.0], q).unwrap();
        let parts = MotorParts::from(m);
        assert!(near(parts.get_translation(), [1.0, 2.0, 3.0]));
        assert_eq!(DualQuaternion::from(parts), m);
    }

    #[test]
    fn motions_have_logarithms_and_screws() {
        for angle in [0.0, 1e-9, 0.05, 1.0, 3.0] {
            let m = DualQuaternion::screw([1.0, 1.0, 0.0], angle, 0.4, [0.0, 0.5, 2.0]).unwrap();
            let back = m.log().unwrap().exp();
            assert!((back.real - m.real).norm() + (back.dual - m.dual).norm() < 1e-14, "{angle}");
            let half = m.power(0.5).unwrap();
            assert!(((half * half).dual - m.dual).norm() < 1e-14);
        }
        let m = DualQuaternion::screw([0.0, 0.0, 1.0], 1.0, 0.4, [1.0, 2.0, 0.0]).unwrap();
        let s = m.screw_parameters().unwrap();
        assert!((s.angle - 1.0).abs() < 1e-15 && (s.pitch - 0.4).abs() < 1e-15 && near(s.point, [1.0, 2.0, 0.0]));
    }

    #[test]
    fn incidence_of_points_lines_and_planes() {
        let (p, q) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let line = DualQuaternion::line_through(p, q).unwrap();
        assert!((distance_point_line(&DualQuaternion::point([0.0; 3], 1.0), &line).unwrap() - 0.5f64.sqrt()).abs() < 1e-15);
        let plane = join_line_point(&line, &DualQuaternion::point([0.0, 0.0, 1.0], 1.0));
        assert!(distance_point_plane(&DualQuaternion::point(p, 1.0), &plane).unwrap() < 1e-15);
        let x_axis = DualQuaternion::line_through([0.0; 3], [2.0, 0.0, 0.0]).unwrap();
        assert!(near(meet_line_plane(&x_axis, &plane).unwrap().position().unwrap(), p));
        assert!(near(closest_point_to_origin(&plane).position().unwrap(), [1.0 / 3.0; 3]));
        assert!(meet_line_plane(&x_axis, &DualQuaternion::plane([0.0, 0.0, 1.0], 1.0)).is_err());
    }
}
