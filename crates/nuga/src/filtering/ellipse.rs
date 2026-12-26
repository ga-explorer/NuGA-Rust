//! The ellipse of an uncertain phasor (port of `filtering/ellipse.py`).
use super::consistency::incomplete_gamma;
use super::covariance::{Covariance, IntoCovariance};
use crate::error::{value_err, Result};
use crate::mat::{self, Mat, Vector};
use crate::symmetry::Complex;
use std::f64::consts::PI;

/// The ellipse that `Re(z e^{iθ})` runs through for growing θ, with the errors of its shape and position.
///
/// The ellipse is `a cos(θ + φ) u + b sin(θ + φ) v` with the semi-axes a ≥ b and orthonormal vectors u and v, so the point turns from u to v. The
/// deviations are of first order in the errors. The ones of values that are not defined are infinite.
///
/// ```
/// use nuga::{filtering::UncertainEllipse, symmetry::Complex};
/// let ellipse = UncertainEllipse::new(&[Complex::new(2.0, 0.0), Complex::new(0.0, -1.0)], 1e-4)?;
/// assert!((ellipse.semi_major - 2.0).abs() < 1e-12 && (ellipse.semi_minor - 1.0).abs() < 1e-12);
/// assert_eq!(ellipse.turning_sense()?, 1);
/// # Ok::<(), nuga::NugaError>(())
/// ```
#[derive(Debug, Clone)]
pub struct UncertainEllipse {
    /// The phasor z in ℂⁿ.
    pub phasor: Vec<Complex>,
    /// The covariance of the 2n numbers (Re z, Im z).
    pub covariance: Covariance,
    pub semi_major: f64,
    pub semi_minor: f64,
    /// The vector u.
    pub major_axis: Vector,
    /// The vector v.
    pub minor_axis: Vector,
    /// The angle φ.
    pub phase: f64,
    /// The covariance of (a, b).
    pub axes_covariance: Covariance,
    /// The standard deviation of φ in radians.
    pub phase_deviation: f64,
    /// The standard deviation of the angle of u in the plane, in radians.
    pub direction_deviation: f64,
    /// The largest standard deviations of the angles by which u and v leave the plane, in radians. For n = 2 they are zero.
    pub tilt_deviations: [f64; 2],
    /// False if the semi-axes differ by less than `limit` standard deviations. For a circle, u and φ are arbitrary.
    pub has_axes: bool,
    /// False if b is less than `limit` standard deviations. For a line, the plane and the sense of the rotation are arbitrary.
    pub has_plane: bool,
    tilts: [Mat; 2],
}
impl UncertainEllipse {
    pub fn new(phasor: &[Complex], covariance: impl IntoCovariance) -> Result<Self> {
        Self::with_limit(phasor, covariance, 3.0)
    }
    /// `limit` is the number of standard deviations from which an axis counts as known.
    pub fn with_limit(z: &[Complex], covariance: impl IntoCovariance, limit: f64) -> Result<Self> {
        let n = z.len();
        if n < 2 {
            return value_err("an ellipse needs at least two dimensions");
        }
        let p = covariance.into_covariance(2 * n)?;
        if z.iter().all(|x| x.norm() == 0.0) {
            return value_err("the phasor is zero");
        }
        let square: Complex = z.iter().map(|x| x * x).sum();
        let mut phase = if square.norm() > 1e-14 * z.iter().map(|x| x.norm_sqr()).sum::<f64>() { 0.5 * square.arg() } else { 0.0 };
        let mut w: Vec<Complex> = z.iter().map(|x| x * Complex::from_polar(1.0, -phase)).collect();
        let largest = w.iter().map(|x| x.re).fold(f64::NEG_INFINITY, f64::max);
        if largest < -w.iter().map(|x| x.re).fold(f64::INFINITY, f64::min) {
            phase += if phase <= 0.0 { PI } else { -PI };
            w.iter_mut().for_each(|x| *x = -*x);
        }
        let (re, im) = (Vector::from_fn(n, |i, _| w[i].re), Vector::from_fn(n, |i, _| w[i].im));
        let (a, mut b) = (re.norm(), im.norm());
        let u = re / a;
        // Any direction will do for the second axis of a line.
        let v = if b > 1e-14 * a {
            im / -b
        } else {
            b = 0.0;
            Vector::from_fn(n, |i, _| (i == u.iamin()) as u8 as f64)
        };
        let v = (&v - &u * u.dot(&v)).normalize();
        let rest = if n == 3 {
            mat::column_stack(&[u.cross(&v)], 3).transpose()
        } else {
            mat::col_range(&mat::svd_full_accurate(&mat::column_stack(&[u.clone(), v.clone()], n)).u, 2, n).transpose()
        };
        // The parts of dw = e^{-iφ} dz along u, v and the normal directions, as functions of (Re dz, Im dz).
        let (s, c) = phase.sin_cos();
        let row = |x: &Vector| Mat::from_row_slice(1, n, x.as_slice());
        let along_real = |x: &Mat| mat::hstack(&[&(x * c), &(x * s)], x.nrows());
        let along_imaginary = |x: &Mat| mat::hstack(&[&(x * -s), &(x * c)], x.nrows());
        let deviation = |row: Mat| p.map(&row).deviations()[0];
        let sizes = mat::vstack(&[&along_real(&row(&u)), &-along_imaginary(&row(&v))], 2 * n);
        let has_axes = a - b > limit * deviation(mat::row_range(&sizes, 0, 1) - mat::row_range(&sizes, 1, 2));
        let has_plane = b > limit * deviation(mat::row_range(&sizes, 1, 2));
        let (across, along, d) = (along_real(&row(&v)), along_imaginary(&row(&u)), a * a - b * b);
        let tilts = [along_real(&rest) / a, if has_plane { along_imaginary(&rest) / -b } else { Mat::zeros(0, 2 * n) }];
        let largest = |t: &Mat| {
            let r = p.map(t);
            if !r.is_finite() { f64::INFINITY } else { mat::norm2(r.root()) }
        };
        Ok(Self {
            semi_major: a,
            semi_minor: b,
            axes_covariance: p.map(&sizes),
            phase_deviation: if has_axes { deviation((&along * a - &across * b) / d) } else { f64::INFINITY },
            direction_deviation: if has_axes { deviation((&across * a - &along * b) / d) } else { f64::INFINITY },
            tilt_deviations: if n == 2 { [0.0; 2] } else { [largest(&tilts[0]), if has_plane { largest(&tilts[1]) } else { f64::INFINITY }] },
            phasor: z.to_vec(),
            covariance: p,
            major_axis: u,
            minor_axis: v,
            phase,
            has_axes,
            has_plane,
            tilts,
        })
    }
    /// For n = 3, the unit vector around which the point turns counterclockwise.
    pub fn plane_normal(&self) -> Result<Vector> {
        if self.phasor.len() != 3 {
            return value_err("a plane has one normal vector only in three dimensions");
        }
        Ok(self.major_axis.cross(&self.minor_axis))
    }
    /// The covariance of [`UncertainEllipse::plane_normal`], if the plane is defined.
    pub fn normal_covariance(&self) -> Result<Covariance> {
        if self.phasor.len() != 3 || !self.has_plane {
            return value_err("the normal vector is not defined");
        }
        Ok(self.covariance.map(&(-&self.major_axis * &self.tilts[0] - &self.minor_axis * &self.tilts[1])))
    }
    /// For n = 2, +1 if the point turns counterclockwise and −1 if it turns clockwise.
    pub fn turning_sense(&self) -> Result<i32> {
        if self.phasor.len() != 2 {
            return value_err("the sense of a rotation has a sign only in two dimensions. See plane_normal and minor_axis.");
        }
        let (u, v) = (&self.major_axis, &self.minor_axis);
        Ok(if u[0] * v[1] - u[1] * v[0] > 0.0 { 1 } else { -1 })
    }
    /// For n = 2, the probability that [`UncertainEllipse::turning_sense`] is right.
    pub fn sense_probability(&self) -> f64 {
        let d = self.axes_covariance.deviations()[1];
        if d == 0.0 {
            return if self.semi_minor > 0.0 { 1.0 } else { 0.5 };
        }
        0.5 * (1.0 + incomplete_gamma(0.5, 0.5 * (self.semi_minor / d).powi(2)).0)
    }
}
