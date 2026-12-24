//! Numerical algorithms on bivectors of Euclidean algebras (port of `algebra/bivectors.py`).
use nalgebra::Vector3;

use super::algebra::GeometricAlgebra;
use super::basis::Blade;
use super::maps::{MapSequence, Versor};
use super::multivector::Multivector;
use crate::error::{value_err, Result};
use crate::kernels::linalg as la;
use crate::mat::{self, Mat, Vector};

const CONGRUENCE_TOLERANCE: f64 = 1e-8;

/// A term `weight · u ∧ v` of a bivector, with orthonormal u and v and a positive weight.
#[derive(Debug, Clone)]
pub struct BivectorPlane {
    pub u: Vector,
    pub v: Vector,
    pub weight: f64,
}

/// `B = Σ w_p u_p ∧ v_p` in mutually orthogonal planes (Euclidean metric). The planes commute, so `exp(B)` is the product
/// of the exponentials of the terms.
pub fn invariant_planes(bivector: &Multivector) -> Result<Vec<BivectorPlane>> {
    let planes = la::skew_planes(&bivector.to_skew_matrix(None)?, None)?;
    Ok(planes.into_iter().map(|p| BivectorPlane { u: p.u1, v: p.u2, weight: p.w }).collect())
}

/// Smallest distance between two eigenvalues `±i w` of the skew matrix of a bivector. A small value means that its
/// invariant planes are not well determined.
pub fn clustering_index(bivector: &Multivector) -> Result<f64> {
    let a = bivector.to_skew_matrix(None)?;
    let n = a.nrows();
    // The real form [[0, -A], [A, 0]] of the Hermitian matrix iA has each of its eigenvalues twice.
    let mut h = Mat::zeros(2 * n, 2 * n);
    h.view_mut((n, 0), (n, n)).copy_from(&a);
    h.view_mut((0, n), (n, n)).copy_from(&-&a);
    let mut w = mat::eigvalsh(&h);
    w.sort_by(f64::total_cmp);
    Ok((1..n).map(|i| w[2 * i] - w[2 * i - 1]).fold(f64::INFINITY, f64::min))
}

/// True if only terms `e_i ∧ e_{i+1}` are present.
pub fn is_near_tridiagonal(bivector: &Multivector, tolerance: f64) -> bool {
    bivector.indexed_terms().iter().all(|(idx, v)| v.abs() <= tolerance || (idx.len() == 2 && idx[1] == idx[0] + 1))
}

/// `(T, Q)` with an orthogonal matrix Q and a bivector T with only terms `e_i ∧ e_{i+1}`, such that the outermorphism of
/// Q maps T to B.
pub fn tridiagonalize(bivector: &Multivector) -> Result<(Multivector, Mat)> {
    let a = bivector.to_skew_matrix(None)?;
    let n = a.nrows();
    let (q, h) = if n > 2 { nalgebra::linalg::Hessenberg::new(a).unpack() } else { (mat::eye(n), a) };
    let mut t = Mat::zeros(n, n);
    for i in 1..n {
        let d = 0.5 * (h[(i - 1, i)] - h[(i, i - 1)]);
        t[(i - 1, i)] = d;
        t[(i, i - 1)] = -d;
    }
    Ok((bivector.algebra().bivector(&t)?, q))
}

/// Closed form of `exp(B)` for a bivector of 4D Euclidean space.
///
/// The self-dual part of B, on the basis `(e01 + e23, e02 - e13, e03 + e12)`, commutes with the anti-self-dual part, and
/// each exponential is, up to an idempotent factor, that of a quaternion.
pub fn exp_bivector_4d(bivector: &Multivector) -> Result<Multivector> {
    let (p, m) = split(&coefficients_4d(bivector)?);
    let (np, nm) = (p.norm(), m.norm());
    let factor = |n: f64| if n == 0.0 { 0.5 } else { 0.5 * n.sin() / n };
    let (s, d) = (0.5 * (np + nm), 0.5 * (np - nm));
    let mut terms = bivector_4d_terms(&join(&(p * factor(np)), &(m * factor(nm))));
    terms.push((0, s.cos() * d.cos()));
    terms.push((0b1111, s.sin() * d.sin()));
    bivector.algebra().multivector_from_terms(terms)
}

/// Two simple rotors of 4D Euclidean space that together rotate `source` onto `target`.
///
/// The bivectors must be congruent up to their length, or an error is returned. The self-dual and anti-self-dual parts
/// are aligned as 3D vectors, which stays accurate for nearly equal and nearly opposite bivectors.
pub fn align_bivectors_4d(source: &Multivector, target: &Multivector) -> Result<MapSequence> {
    let parts = |x: &Multivector| {
        let b = coefficients_4d(x)?;
        let size = b.iter().map(|v| v * v).sum::<f64>().sqrt();
        if !(size > 0.0) || !size.is_finite() {
            return value_err("the bivectors must be finite and non-zero");
        }
        Ok(split(&b.map(|v| v / size)))
    };
    let ((p1, m1), (p2, m2)) = (parts(source)?, parts(target)?);
    if [(p1, p2), (m1, m2)].iter().any(|(a, b)| (a.norm() - b.norm()).abs() > CONGRUENCE_TOLERANCE) {
        return value_err("no rotation takes the first bivector to the second one");
    }
    // The products of the self-dual basis elements have the opposite handedness of the anti-self-dual ones.
    let (axis_p, angle_p) = axis_angle(p2, p1);
    let (axis_m, angle_m) = axis_angle(m1, m2);
    let algebra: &GeometricAlgebra = source.algebra();
    MapSequence::from_versors(
        [1.0, -1.0]
            .iter()
            .map(|sign| {
                let half: f64 = 0.25 * (angle_p + sign * angle_m);
                let plane = algebra.multivector_from_terms(bivector_4d_terms(&join(&(axis_p * 0.5), &(axis_m * 0.5 * *sign))))?;
                Versor::rotor(&plane.times(half.sin()).add_scalar(half.cos()))
            })
            .collect::<Result<Vec<_>>>()?,
    )
}

const PLANES_4D: [[usize; 2]; 6] = [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]];

fn coefficients_4d(b: &Multivector) -> Result<[f64; 6]> {
    if b.span_dimension() > 4 || !b.is_k_vector(2) {
        return value_err("expected a bivector of 4D space");
    }
    for i in 0..b.algebra().dimension().unwrap_or(4).min(4) {
        if b.algebra().square(i)? != 1.0 {
            return value_err("this algorithm needs a Euclidean metric");
        }
    }
    Ok(PLANES_4D.map(|p| b.get(&p)))
}

fn bivector_4d_terms(b: &[f64; 6]) -> Vec<(Blade, f64)> {
    PLANES_4D.iter().zip(b).map(|(p, &v)| (1 << p[0] | 1 << p[1], v)).collect()
}

fn split(b: &[f64; 6]) -> (Vector3<f64>, Vector3<f64>) {
    (Vector3::new(b[0] + b[5], b[1] - b[4], b[2] + b[3]), Vector3::new(b[0] - b[5], b[1] + b[4], b[2] - b[3]))
}

fn join(p: &Vector3<f64>, m: &Vector3<f64>) -> [f64; 6] {
    [p[0] + m[0], p[1] + m[1], p[2] + m[2], p[2] - m[2], m[1] - p[1], p[0] - m[0]]
}

/// Unit axis and angle of a 3D rotation from the direction of u to that of v.
fn axis_angle(u: Vector3<f64>, v: Vector3<f64>) -> (Vector3<f64>, f64) {
    let (nu, nv) = (u.norm(), v.norm());
    // Parts this small are rounding noise in a unit bivector and need no rotation.
    if nu <= CONGRUENCE_TOLERANCE || nv <= CONGRUENCE_TOLERANCE {
        return (Vector3::x(), 0.0);
    }
    let (u, v) = (u / nu, v / nv);
    let c = u.dot(&v);
    let angle = u.cross(&v).norm().atan2(c);
    // The short sum or difference keeps the axis orthogonal to nearly parallel vectors.
    let mut axis = u.cross(&if c < 0.0 { v + u } else { v - u });
    if !(axis.norm() > 0.0) {
        let mut e = Vector3::zeros();
        e[u.iamin()] = 1.0;
        axis = u.cross(&e);
    }
    (axis / axis.norm(), angle)
}
