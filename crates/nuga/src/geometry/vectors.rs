//! Small stand-ins for the C# `Float64` value types (port of `geometry/_vectors.py`).
//! A quaternion is `[w, x, y, z]`.
use crate::error::{NugaError, Result};
use crate::mat::{Mat, Vector};

pub fn vec_n(v: &[f64], n: usize) -> Result<Vector> {
    if v.len() != n {
        return Err(NugaError::Value(format!("expected a {}-vector, got {} entries", n, v.len())));
    }
    Ok(Vector::from_column_slice(v))
}

/// `LinFloat64PolarAngle`: an angle in radians.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PolarAngle {
    pub radians_value: f64,
}
impl PolarAngle {
    pub fn new(r: f64) -> Self {
        PolarAngle { radians_value: r }
    }
    pub fn half_polar_angle(&self) -> (f64, f64) {
        let h = 0.5 * self.radians_value;
        (h.cos(), h.sin())
    }
    pub fn cos(&self) -> f64 {
        self.radians_value.cos()
    }
    pub fn sin(&self) -> f64 {
        self.radians_value.sin()
    }
}

pub type Quaternion = [f64; 4];

pub fn quaternion_multiply(a: &Quaternion, b: &Quaternion) -> Quaternion {
    let [w1, x1, y1, z1] = *a;
    let [w2, x2, y2, z2] = *b;
    [
        w1 * w2 - x1 * x2 - y1 * y2 - z1 * z2,
        w1 * x2 + x1 * w2 + y1 * z2 - z1 * y2,
        w1 * y2 - x1 * z2 + y1 * w2 + z1 * x2,
        w1 * z2 + x1 * y2 - y1 * x2 + z1 * w2,
    ]
}
pub fn quaternion_conjugate(q: &Quaternion) -> Quaternion {
    [q[0], -q[1], -q[2], -q[3]]
}
fn qnorm(q: &Quaternion) -> f64 {
    // np.linalg.norm of a 4-vector: sqrt(sum of squares)
    (q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]).sqrt()
}
/// Rotation matrix of a quaternion after normalisation.
pub fn quaternion_rotation_matrix(q: &Quaternion) -> Mat {
    let n = qnorm(q);
    let (w, x, y, z) = (q[0] / n, q[1] / n, q[2] / n, q[3] / n);
    Mat::from_row_slice(3, 3, &[
        1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - z * w), 2.0 * (x * z + y * w),
        2.0 * (x * y + z * w), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - x * w),
        2.0 * (x * z - y * w), 2.0 * (y * z + x * w), 1.0 - 2.0 * (x * x + y * y),
    ])
}

/// `LinFloat64DualQuaternion` q_r + ε q_d of a rigid motion (rotation first, then translation).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DualQuaternion {
    pub real: Quaternion,
    pub dual: Quaternion,
}
impl DualQuaternion {
    pub fn from_rotation_translation(rotation: &Quaternion, translation: &[f64; 3]) -> Self {
        let n = qnorm(rotation);
        let r = [rotation[0] / n, rotation[1] / n, rotation[2] / n, rotation[3] / n];
        let t = [0.0, translation[0], translation[1], translation[2]];
        let d = quaternion_multiply(&t, &r);
        DualQuaternion { real: r, dual: [0.5 * d[0], 0.5 * d[1], 0.5 * d[2], 0.5 * d[3]] }
    }
    /// Rotate by `rotation`, then translate by `translation`.
    pub fn from_translation_rotation(translation: &[f64; 3], rotation: &Quaternion) -> Self {
        Self::from_rotation_translation(rotation, translation)
    }
    pub fn get_rotation(&self) -> Quaternion {
        self.real
    }
    pub fn get_translation(&self) -> [f64; 3] {
        let r = self.real;
        let rr = r[0] * r[0] + r[1] * r[1] + r[2] * r[2] + r[3] * r[3];
        let t = quaternion_multiply(&self.dual, &quaternion_conjugate(&r));
        [2.0 * t[1] / rr, 2.0 * t[2] / rr, 2.0 * t[3] / rr]
    }
}
