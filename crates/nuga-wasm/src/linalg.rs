//! WASM bindings for quaternions, dual quaternions and factorizations of matrices into elementary maps
//! (Rust module `nuga::linalg`, NuGApy `nuga.linalg`).
//!
//! Quaternions cross the boundary as `[w, x, y, z]` and dual quaternions as eight numbers, real part first. The
//! convention is that of `LinFloat64Quaternion`: the quaternion of a rotation by θ about n is cos(θ/2) − sin(θ/2) n.
use nuga::linalg::quaternions as dq;
use nuga::linalg::{self, DirectedMap, DualQuaternion, ElementaryMap, MapSequence, Quaternion};
use nuga::Mat;
use wasm_bindgen::prelude::*;

use crate::{je, mat, rows, JsResult};

fn quat(v: &[f64]) -> JsResult<Quaternion> {
    match *v {
        [w, x, y, z] => Ok(Quaternion { w, x, y, z }),
        _ => Err(JsError::new("ValueError: expected a quaternion [w, x, y, z]")),
    }
}
fn v3(v: &[f64]) -> JsResult<[f64; 3]> {
    v.try_into().map_err(|_| JsError::new("ValueError: expected a 3-vector"))
}
fn dual(v: &[f64]) -> JsResult<DualQuaternion> {
    if v.len() != 8 {
        return Err(JsError::new("ValueError: expected a dual quaternion of 8 numbers"));
    }
    Ok(DualQuaternion { real: quat(&v[..4])?, dual: quat(&v[4..])? })
}
fn dual_out(d: DualQuaternion) -> Vec<f64> {
    [d.real.to_array(), d.dual.to_array()].concat()
}
fn q_out(q: nuga::Result<Quaternion>) -> JsResult<Vec<f64>> {
    Ok(q.map_err(je)?.to_array().to_vec())
}
fn d_out(d: nuga::Result<DualQuaternion>) -> JsResult<Vec<f64>> {
    Ok(dual_out(d.map_err(je)?))
}

#[wasm_bindgen(js_name = quaternionFromAxisAngle)]
pub fn quaternion_from_axis_angle(axis: &[f64], angle: f64) -> JsResult<Vec<f64>> {
    q_out(Quaternion::from_axis_angle(v3(axis)?, angle))
}
#[wasm_bindgen(js_name = quaternionFromMatrix)]
pub fn quaternion_from_matrix(m: &[f64]) -> JsResult<Vec<f64>> {
    q_out(Quaternion::from_matrix(&mat(m, 3, 3)?))
}
#[wasm_bindgen(js_name = quaternionFromYawPitchRoll)]
pub fn quaternion_from_yaw_pitch_roll(yaw: f64, pitch: f64, roll: f64) -> Vec<f64> {
    Quaternion::from_yaw_pitch_roll(yaw, pitch, roll).to_array().to_vec()
}
#[wasm_bindgen(js_name = quaternionBetween)]
pub fn quaternion_between(source: &[f64], target: &[f64]) -> JsResult<Vec<f64>> {
    q_out(Quaternion::between(v3(source)?, v3(target)?))
}
#[wasm_bindgen(js_name = quaternionMultiply)]
pub fn quaternion_multiply(a: &[f64], b: &[f64]) -> JsResult<Vec<f64>> {
    Ok((quat(a)? * quat(b)?).to_array().to_vec())
}
#[wasm_bindgen(js_name = quaternionInverse)]
pub fn quaternion_inverse(q: &[f64]) -> JsResult<Vec<f64>> {
    q_out(quat(q)?.inverse())
}
#[wasm_bindgen(js_name = quaternionNormalized)]
pub fn quaternion_normalized(q: &[f64]) -> JsResult<Vec<f64>> {
    q_out(quat(q)?.normalized())
}
#[wasm_bindgen(js_name = quaternionToMatrix)]
pub fn quaternion_to_matrix(q: &[f64]) -> JsResult<Vec<f64>> {
    Ok(rows(&quat(q)?.to_matrix().map_err(je)?))
}
/// Rotate N packed 3-vectors.
#[wasm_bindgen(js_name = quaternionRotate)]
pub fn quaternion_rotate(q: &[f64], points: &[f64]) -> JsResult<Vec<f64>> {
    let q = quat(q)?;
    map_points(points, |p| q.rotate(p))
}
/// `[angle, x, y, z]` of the rotation axis.
#[wasm_bindgen(js_name = quaternionAngleAxis)]
pub fn quaternion_angle_axis(q: &[f64]) -> JsResult<Vec<f64>> {
    let (angle, a) = quat(q)?.angle_and_axis();
    Ok(vec![angle, a[0], a[1], a[2]])
}
#[wasm_bindgen(js_name = quaternionSlerp)]
pub fn quaternion_slerp(a: &[f64], b: &[f64], t: f64) -> JsResult<Vec<f64>> {
    q_out(quat(a)?.slerp(&quat(b)?, t))
}

fn map_points(points: &[f64], f: impl Fn([f64; 3]) -> nuga::Result<[f64; 3]>) -> JsResult<Vec<f64>> {
    if points.len() % 3 != 0 {
        return Err(JsError::new("ValueError: expected packed 3-vectors"));
    }
    let mut out = Vec::with_capacity(points.len());
    for p in points.chunks_exact(3) {
        out.extend(f([p[0], p[1], p[2]]).map_err(je)?);
    }
    Ok(out)
}

#[wasm_bindgen(js_name = dualQuaternionPoint)]
pub fn dual_quaternion_point(p: &[f64]) -> JsResult<Vec<f64>> {
    Ok(dual_out(DualQuaternion::point(v3(p)?, 1.0)))
}
#[wasm_bindgen(js_name = dualQuaternionLineThrough)]
pub fn dual_quaternion_line_through(p: &[f64], q: &[f64]) -> JsResult<Vec<f64>> {
    d_out(DualQuaternion::line_through(v3(p)?, v3(q)?))
}
#[wasm_bindgen(js_name = dualQuaternionPlane)]
pub fn dual_quaternion_plane(normal: &[f64], d: f64) -> JsResult<Vec<f64>> {
    Ok(dual_out(DualQuaternion::plane(v3(normal)?, d)))
}
/// Rotate, then translate.
#[wasm_bindgen(js_name = dualQuaternionMotion)]
pub fn dual_quaternion_motion(translation: &[f64], rotation: &[f64]) -> JsResult<Vec<f64>> {
    d_out(DualQuaternion::motion(v3(translation)?, quat(rotation)?))
}
#[wasm_bindgen(js_name = dualQuaternionFromMatrix)]
pub fn dual_quaternion_from_matrix(m: &[f64]) -> JsResult<Vec<f64>> {
    d_out(DualQuaternion::from_matrix(&mat(m, 4, 4)?))
}
#[wasm_bindgen(js_name = dualQuaternionScrew)]
pub fn dual_quaternion_screw(axis: &[f64], angle: f64, pitch: f64, point: &[f64]) -> JsResult<Vec<f64>> {
    d_out(DualQuaternion::screw(v3(axis)?, angle, pitch, v3(point)?))
}
#[wasm_bindgen(js_name = dualQuaternionMultiply)]
pub fn dual_quaternion_multiply(a: &[f64], b: &[f64]) -> JsResult<Vec<f64>> {
    Ok(dual_out(dual(a)? * dual(b)?))
}
#[wasm_bindgen(js_name = dualQuaternionInverse)]
pub fn dual_quaternion_inverse(a: &[f64]) -> JsResult<Vec<f64>> {
    d_out(dual(a)?.inverse())
}
#[wasm_bindgen(js_name = dualQuaternionNormalized)]
pub fn dual_quaternion_normalized(a: &[f64]) -> JsResult<Vec<f64>> {
    d_out(dual(a)?.normalized())
}
#[wasm_bindgen(js_name = dualQuaternionLog)]
pub fn dual_quaternion_log(a: &[f64]) -> JsResult<Vec<f64>> {
    d_out(dual(a)?.log())
}
#[wasm_bindgen(js_name = dualQuaternionExp)]
pub fn dual_quaternion_exp(a: &[f64]) -> JsResult<Vec<f64>> {
    Ok(dual_out(dual(a)?.exp()))
}
#[wasm_bindgen(js_name = dualQuaternionPower)]
pub fn dual_quaternion_power(a: &[f64], t: f64) -> JsResult<Vec<f64>> {
    d_out(dual(a)?.power(t))
}
#[wasm_bindgen(js_name = dualQuaternionSclerp)]
pub fn dual_quaternion_sclerp(a: &[f64], b: &[f64], t: f64) -> JsResult<Vec<f64>> {
    d_out(dual(a)?.sclerp(&dual(b)?, t))
}
/// Weighted blend of K packed motions (K×8).
#[wasm_bindgen(js_name = dualQuaternionBlend)]
pub fn dual_quaternion_blend(motions: &[f64], weights: &[f64]) -> JsResult<Vec<f64>> {
    let motions = motions.chunks(8).map(dual).collect::<JsResult<Vec<_>>>()?;
    d_out(linalg::blend(&motions, weights))
}
#[wasm_bindgen(js_name = dualQuaternionToMatrix)]
pub fn dual_quaternion_to_matrix(a: &[f64]) -> JsResult<Vec<f64>> {
    Ok(rows(&dual(a)?.to_matrix().map_err(je)?))
}
#[wasm_bindgen(js_name = dualQuaternionRotation)]
pub fn dual_quaternion_rotation(a: &[f64]) -> JsResult<Vec<f64>> {
    q_out(dual(a)?.rotation())
}
#[wasm_bindgen(js_name = dualQuaternionTranslation)]
pub fn dual_quaternion_translation(a: &[f64]) -> JsResult<Vec<f64>> {
    Ok(dual(a)?.translation_vector().map_err(je)?.to_vec())
}
/// Move N packed positions.
#[wasm_bindgen(js_name = dualQuaternionTransformPositions)]
pub fn dual_quaternion_transform_positions(a: &[f64], points: &[f64]) -> JsResult<Vec<f64>> {
    let a = dual(a)?;
    map_points(points, |p| a.transform_position(p))
}
#[wasm_bindgen(js_name = dualQuaternionTransformLine)]
pub fn dual_quaternion_transform_line(a: &[f64], line: &[f64]) -> JsResult<Vec<f64>> {
    Ok(dual_out(dual(a)?.transform_line(&dual(line)?)))
}
#[wasm_bindgen(js_name = dualQuaternionTransformPlane)]
pub fn dual_quaternion_transform_plane(a: &[f64], plane: &[f64]) -> JsResult<Vec<f64>> {
    Ok(dual_out(dual(a)?.transform_plane(&dual(plane)?)))
}
/// `[axis (3), angle, pitch, point (3), distance]` of a rigid motion.
#[wasm_bindgen(js_name = dualQuaternionScrewParameters)]
pub fn dual_quaternion_screw_parameters(a: &[f64]) -> JsResult<Vec<f64>> {
    let s = dual(a)?.screw_parameters().map_err(je)?;
    let mut out = s.axis.to_vec();
    out.extend([s.angle, s.pitch]);
    out.extend(s.point);
    out.push(s.distance);
    Ok(out)
}
/// Position of a point.
#[wasm_bindgen(js_name = dualQuaternionPosition)]
pub fn dual_quaternion_position(a: &[f64]) -> JsResult<Vec<f64>> {
    Ok(dual(a)?.position().map_err(je)?.to_vec())
}
#[wasm_bindgen(js_name = dualQuaternionMeetPlanes)]
pub fn dual_quaternion_meet_planes(a: &[f64], b: &[f64]) -> JsResult<Vec<f64>> {
    d_out(dq::meet_planes(&dual(a)?, &dual(b)?))
}
#[wasm_bindgen(js_name = dualQuaternionMeetLinePlane)]
pub fn dual_quaternion_meet_line_plane(line: &[f64], plane: &[f64]) -> JsResult<Vec<f64>> {
    d_out(dq::meet_line_plane(&dual(line)?, &dual(plane)?))
}
#[wasm_bindgen(js_name = dualQuaternionJoinLinePoint)]
pub fn dual_quaternion_join_line_point(line: &[f64], point: &[f64]) -> JsResult<Vec<f64>> {
    Ok(dual_out(dq::join_line_point(&dual(line)?, &dual(point)?)))
}
#[wasm_bindgen(js_name = dualQuaternionDistance)]
pub fn dual_quaternion_distance(kind: &str, a: &[f64], b: &[f64]) -> JsResult<f64> {
    let (a, b) = (dual(a)?, dual(b)?);
    match kind {
        "point-point" => dq::distance_point_point(&a, &b),
        "point-line" => dq::distance_point_line(&a, &b),
        "point-plane" => dq::distance_point_plane(&a, &b),
        "line-line" => dq::distance_line_line(&a, &b),
        _ => return Err(JsError::new(&format!("ValueError: unknown distance {kind:?}"))),
    }
    .map_err(je)
}

/// An ordered product of plane rotations and directional scalings of ℝⁿ; the first map is applied first.
#[wasm_bindgen]
pub struct WMapSequence {
    inner: MapSequence,
}

#[wasm_bindgen]
impl WMapSequence {
    /// `kind` is `rotations`, `orthogonal`, `reflections` or `scalings`.
    pub fn factor(kind: &str, matrix: &[f64], n: usize, tolerance: Option<f64>) -> JsResult<WMapSequence> {
        let m: Mat = mat(matrix, n, n)?;
        let tolerance = tolerance.unwrap_or(MapSequence::TOLERANCE);
        let inner = match kind {
            "rotations" => MapSequence::rotations(&m, tolerance),
            "orthogonal" => MapSequence::orthogonal(&m, tolerance),
            "reflections" => MapSequence::reflections(&m, tolerance),
            "scalings" => MapSequence::scalings(&m),
            _ => return Err(JsError::new(&format!("ValueError: unknown factorization {kind:?}"))),
        };
        Ok(WMapSequence { inner: inner.map_err(je)? })
    }
    pub fn dimension(&self) -> usize {
        self.inner.dimension()
    }
    pub fn count(&self) -> usize {
        self.inner.len()
    }
    /// Map `i`: `[0, angle, u_1..u_n, v_1..v_n]` for a rotation, `[1, factor, d_1..d_n]` for a scaling.
    pub fn item(&self, i: usize) -> JsResult<Vec<f64>> {
        let map = self.inner.maps().get(i).ok_or_else(|| JsError::new("IndexError: map index out of range"))?;
        Ok(match map {
            ElementaryMap::Rotation(r) => [&[0.0, r.angle], r.u.as_slice(), r.v.as_slice()].concat(),
            ElementaryMap::Scaling(s) => [&[1.0, s.factor()], s.direction().as_slice()].concat(),
        })
    }
    #[wasm_bindgen(js_name = toMatrix)]
    pub fn to_matrix(&self) -> Vec<f64> {
        rows(&self.inner.to_matrix())
    }
    pub fn inverse(&self) -> JsResult<WMapSequence> {
        Ok(WMapSequence { inner: self.inner.inverse().map_err(je)? })
    }
    #[wasm_bindgen(js_name = toReflections)]
    pub fn to_reflections(&self) -> JsResult<WMapSequence> {
        Ok(WMapSequence { inner: self.inner.to_reflections().map_err(je)? })
    }
    pub fn reduced(&self) -> JsResult<WMapSequence> {
        Ok(WMapSequence { inner: self.inner.reduced().map_err(je)? })
    }
}

/// The frame a fraction `t` of the way from `a` to `b` along the shortest rotation (n×k orthonormal columns).
#[wasm_bindgen(js_name = interpolateOrthonormalFrames)]
pub fn interpolate_orthonormal_frames(a: &[f64], b: &[f64], n: usize, k: usize, t: f64) -> JsResult<Vec<f64>> {
    Ok(rows(&linalg::interpolate_orthonormal_frames(&mat(a, n, k)?, &mat(b, n, k)?, t).map_err(je)?))
}
