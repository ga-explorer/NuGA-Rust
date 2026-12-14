//! Port of `geometry/cga_components.py`: the Euclidean decomposition of a CGA blade.
use crate::error::{NugaError, Result};
use crate::mat::Vector;
use crate::spaces::Space;
use crate::tolerances::Tolerances;
use crate::Subspace;

use super::cga::CGaGeometricSpace;
use super::CGaBladeKind;

pub const DEFAULT_TOLERANCE: f64 = 1e-12;
const GOLDEN_RATIO: f64 = 1.6180339887498949;

fn is_near_equal_vectors(a: &Vector, b: &Vector, tol: f64) -> bool {
    if a.len() != b.len() {
        return false;
    }
    (a - b).norm() <= tol
}

/// `statistics.NormalDist().inv_cdf` (Wichura AS241), bit-compatible with CPython.
pub fn normal_inv_cdf(p: f64) -> f64 {
    let q = p - 0.5;
    if q.abs() <= 0.425 {
        let r = 0.180625 - q * q;
        let num = (((((((2.5090809287301226727e+3 * r + 3.3430575583588128105e+4) * r + 6.7265770927008700853e+4) * r
            + 4.5921953931549871457e+4) * r + 1.3731693765509461125e+4) * r + 1.9715909503065514427e+3) * r
            + 1.3314166789178437745e+2) * r + 3.3871328727963666080e+0) * q;
        let den = ((((((5.2264952788528545610e+3 * r + 2.8729085735721942674e+4) * r + 3.9307895800092710610e+4) * r
            + 2.1213794301586595867e+4) * r + 5.3941960214247511077e+3) * r + 6.8718700749205790830e+2) * r
            + 4.2313330701600911252e+1) * r + 1.0;
        return num / den;
    }
    let mut r = if q <= 0.0 { p } else { 1.0 - p };
    r = (-r.ln()).sqrt();
    let (num, den);
    if r <= 5.0 {
        r -= 1.6;
        num = ((((((7.74545014278341407640e-4 * r + 2.27238449892691845833e-2) * r + 2.41780725177450611770e-1) * r
            + 1.27045825245236838258e+0) * r + 3.64784832476320460504e+0) * r + 5.76949722146069140550e+0) * r
            + 4.63033784615654529590e+0) * r + 1.42343711074968357734e+0;
        den = ((((((1.05075007164441684324e-9 * r + 5.47593808499534494600e-4) * r + 1.51986665636164571966e-2) * r
            + 1.48103976427480074590e-1) * r + 6.89767334985100004550e-1) * r + 1.67638483018380384940e+0) * r
            + 2.05319162663775882187e+0) * r + 1.0;
    } else {
        r -= 5.0;
        num = ((((((2.01033439929228813265e-7 * r + 2.71155556874348757815e-5) * r + 1.24266094738807843860e-3) * r
            + 2.65321895265761230930e-2) * r + 2.96560571828504891230e-1) * r + 1.78482653991729133580e+0) * r
            + 5.46378491116411436990e+0) * r + 6.65790464350110377720e+0;
        den = ((((((2.04426310338993978564e-15 * r + 1.42151175831644588870e-7) * r + 1.84631831751005468180e-5) * r
            + 7.86869131145613259100e-4) * r + 1.48753612908506148525e-2) * r + 1.36929880922735805310e-1) * r
            + 5.99832206555887937690e-1) * r + 1.0;
    }
    let x = num / den;
    if q < 0.0 { -x } else { x }
}

/// Immutable Euclidean decomposition (kind, weighted attitude or normal, centre, squared radius).
#[derive(Clone)]
pub struct CGaBladeComponents {
    pub cga_space: CGaGeometricSpace,
    pub kind: CGaBladeKind,
    subspace_base: Subspace,
    is_attitude: bool,
    pub center: Vector,
    pub squared_radius: f64,
}

impl CGaBladeComponents {
    pub fn new(cga: &CGaGeometricSpace, kind: CGaBladeKind, subspace_base: Subspace, is_attitude: bool, center: Vector, squared_radius: f64) -> Self {
        Self { cga_space: cga.clone(), kind, subspace_base, is_attitude, center, squared_radius }
    }
    fn zero_center(cga: &CGaGeometricSpace) -> Vector {
        Vector::zeros(cga.euclidean_space_base().dimensions())
    }
    pub fn direction_from_attitude(cga: &CGaGeometricSpace, s: Subspace) -> Self {
        Self::new(cga, CGaBladeKind::Direction, s, true, Self::zero_center(cga), 0.0)
    }
    pub fn direction_from_normal(cga: &CGaGeometricSpace, s: Subspace) -> Self {
        Self::new(cga, CGaBladeKind::Direction, s, false, Self::zero_center(cga), 0.0)
    }
    pub fn flat_from_attitude(cga: &CGaGeometricSpace, s: Subspace, center: Vector) -> Self {
        Self::new(cga, CGaBladeKind::Flat, s, true, center, 0.0)
    }
    pub fn flat_from_normal(cga: &CGaGeometricSpace, s: Subspace, center: Vector) -> Self {
        Self::new(cga, CGaBladeKind::Flat, s, false, center, 0.0)
    }
    pub fn tangent_from_attitude(cga: &CGaGeometricSpace, s: Subspace, center: Vector) -> Self {
        Self::new(cga, CGaBladeKind::Tangent, s, true, center, 0.0)
    }
    pub fn tangent_from_normal(cga: &CGaGeometricSpace, s: Subspace, center: Vector) -> Self {
        Self::new(cga, CGaBladeKind::Tangent, s, false, center, 0.0)
    }
    pub fn round_from_attitude(cga: &CGaGeometricSpace, s: Subspace, center: Vector, squared_radius: f64) -> Self {
        Self::new(cga, CGaBladeKind::Round, s, true, center, squared_radius)
    }
    pub fn round_from_normal(cga: &CGaGeometricSpace, s: Subspace, center: Vector, squared_radius: f64) -> Self {
        Self::new(cga, CGaBladeKind::Round, s, false, center, squared_radius)
    }

    // ---------------------------------------------------------------- properties
    pub fn euclidean_space_base(&self) -> &Space {
        self.cga_space.euclidean_space_base()
    }
    pub fn minkowski_space_base(&self) -> &Space {
        self.cga_space.minkowski_space_base()
    }
    pub fn tolerances(&self) -> Tolerances {
        self.minkowski_space_base().tolerances()
    }
    pub fn signed_radius(&self) -> f64 {
        if self.squared_radius < 0.0 { -(-self.squared_radius).sqrt() } else { self.squared_radius.sqrt() }
    }
    pub fn real_radius(&self) -> f64 {
        self.squared_radius.abs().sqrt()
    }
    pub fn is_direction(&self) -> bool {
        self.kind == CGaBladeKind::Direction
    }
    pub fn is_flat(&self) -> bool {
        self.kind == CGaBladeKind::Flat
    }
    pub fn is_tangent(&self) -> bool {
        self.kind == CGaBladeKind::Tangent
    }
    pub fn is_round(&self) -> bool {
        self.kind == CGaBladeKind::Round
    }
    pub fn is_real_round(&self) -> bool {
        self.is_round() && self.squared_radius >= 0.0
    }
    pub fn is_imaginary_round(&self) -> bool {
        self.is_round() && self.squared_radius < 0.0
    }
    pub fn is_valid(&self) -> bool {
        if self.kind != CGaBladeKind::Round && self.squared_radius != 0.0 {
            return false;
        }
        self.squared_radius.is_finite()
    }

    // ---------------------------------------------------------------- comparison
    pub fn is_same_as(&self, c: &CGaBladeComponents, normalize: bool, tolerance: f64) -> Result<bool> {
        Ok(c.kind == self.kind
            && is_near_equal_vectors(&c.center, &self.center, tolerance)
            && (c.squared_radius - self.squared_radius).abs() <= tolerance
            && c.get_vga_attitude(normalize)?.is_same_subspace(&self.get_vga_attitude(normalize)?))
    }
    pub fn is_same_as_unoriented(&self, c: &CGaBladeComponents, normalize: bool) -> Result<bool> {
        let tol = self.tolerances().equivalence;
        Ok(c.kind == self.kind
            && is_near_equal_vectors(&c.center, &self.center, tol)
            && (c.squared_radius - self.squared_radius).abs() <= tol
            && c.get_vga_attitude(normalize)?.is_same_unoriented_subspace(&self.get_vga_attitude(normalize)?))
    }
    pub fn is_attitude_same_as(&self, attitude: &Subspace, normalize: bool) -> Result<bool> {
        let mut a = attitude.clone();
        if normalize {
            let w = a.magnitude();
            if !(w.abs() <= self.tolerances().zero) {
                a = a.divide(w)?;
            }
        }
        Ok(self.get_vga_attitude(normalize)?.is_same_subspace(&a))
    }

    // ---------------------------------------------------------------- weight, attitude, normal
    pub fn get_weight(&self) -> f64 {
        self.subspace_base.magnitude()
    }
    pub fn normalize(&self) -> Result<CGaBladeComponents> {
        let w = self.get_weight();
        let sub = if w.abs() <= self.tolerances().zero { self.subspace_base.clone() } else { self.subspace_base.divide(w)? };
        Ok(Self::new(&self.cga_space, self.kind, sub, self.is_attitude, self.center.clone(), self.squared_radius))
    }
    pub fn get_vga_attitude(&self, normalize: bool) -> Result<Subspace> {
        if normalize {
            let w = self.get_weight();
            if !(w.abs() <= self.tolerances().zero) {
                return if self.is_attitude { self.subspace_base.divide(w) } else { self.subspace_base.ga_undual(1.0 / w) };
            }
        }
        if self.is_attitude { Ok(self.subspace_base.clone()) } else { self.subspace_base.ga_undual(1.0) }
    }
    pub fn get_cga_attitude(&self, normalize: bool) -> Result<Subspace> {
        self.cga_space.euclidean_subspace(&self.get_vga_attitude(normalize)?, false)
    }
    pub fn get_vga_normal(&self, normalize: bool) -> Result<Subspace> {
        if normalize {
            let w = self.get_weight();
            if !(w.abs() <= self.tolerances().zero) {
                return if self.is_attitude { self.subspace_base.ga_dual(1.0 / w) } else { self.subspace_base.divide(w) };
            }
        }
        if self.is_attitude { self.subspace_base.ga_dual(1.0) } else { Ok(self.subspace_base.clone()) }
    }
    pub fn get_cga_normal(&self, normalize: bool) -> Result<Subspace> {
        self.cga_space.euclidean_subspace(&self.get_vga_normal(normalize)?, false)
    }

    // ---------------------------------------------------------------- re-encoding
    pub fn get_opns_direction_blade(&self) -> Result<Subspace> {
        self.cga_space.opns_direction(&self.get_vga_attitude(false)?, 1.0)
    }
    pub fn get_opns_tangent_blade(&self) -> Result<Subspace> {
        self.cga_space.opns_tangent(self.center.as_slice(), &self.get_vga_attitude(false)?, 1.0)
    }
    pub fn get_opns_flat_blade(&self) -> Result<Subspace> {
        self.cga_space.opns_flat(self.center.as_slice(), &self.get_vga_attitude(false)?, 1.0)
    }
    pub fn get_opns_round_blade(&self, squared_radius: Option<f64>) -> Result<Subspace> {
        let sq = squared_radius.unwrap_or(self.squared_radius);
        self.cga_space.opns_round(self.center.as_slice(), &self.get_vga_attitude(false)?, sq, 1.0)
    }
    pub fn get_ipns_direction_blade(&self) -> Result<Subspace> {
        self.cga_space.ipns_direction(&self.get_vga_attitude(false)?, 1.0)
    }
    pub fn get_ipns_tangent_blade(&self) -> Result<Subspace> {
        self.cga_space.ipns_tangent(self.center.as_slice(), &self.get_vga_attitude(false)?, 1.0)
    }
    pub fn get_ipns_flat_blade(&self) -> Result<Subspace> {
        self.cga_space.ipns_flat(self.center.as_slice(), &self.get_vga_attitude(false)?, 1.0)
    }
    pub fn get_ipns_round_blade(&self, squared_radius: Option<f64>) -> Result<Subspace> {
        let sq = squared_radius.unwrap_or(self.squared_radius);
        self.cga_space.ipns_round(self.center.as_slice(), &self.get_vga_attitude(false)?, sq, 1.0)
    }

    // ---------------------------------------------------------------- points
    pub fn get_point_pair_endpoints(&self) -> Result<(Vector, Vector)> {
        if !matches!(self.kind, CGaBladeKind::Round | CGaBladeKind::Tangent) {
            return Err(NugaError::Runtime("Endpoints are defined only for point pairs (grade-1 rounds or tangents).".into()));
        }
        let att = self.get_vga_attitude(false)?;
        if att.subspace_dimensions() != 1 {
            return Err(NugaError::Runtime("Endpoints are defined only for point pairs (1-dimensional attitude).".into()));
        }
        let radius = self.real_radius();
        if self.kind == CGaBladeKind::Tangent || radius <= self.tolerances().zero {
            return Ok((self.center.clone(), self.center.clone()));
        }
        if self.is_imaginary_round() {
            return Err(NugaError::Runtime("An imaginary point pair has no real endpoints.".into()));
        }
        let scale = if att.weight() < 0.0 { -radius } else { radius };
        let offset = att.basis_vector(0) * scale;
        Ok((&self.center + &offset, &self.center - &offset))
    }
    fn check_radius(r: Option<f64>, real: f64, zero: f64) -> Result<f64> {
        let r = r.unwrap_or(if real < zero { 1.0 } else { real });
        if !r.is_finite() {
            return Err(NugaError::Value("Radius cannot be NaN or infinite.".into()));
        }
        Ok(r)
    }
    fn combine(&self, basis: &[Vector], r: f64, coeffs: impl Fn(usize) -> f64) -> Vector {
        let mut p = self.center.clone();
        for (j, b) in basis.iter().enumerate() {
            let c = r * coeffs(j);
            if c == 0.0 {
                continue;
            }
            p += b * c;
        }
        p
    }
    pub fn get_supporting_simplex_points(&self, simplex_radius: Option<f64>) -> Result<Vec<Vector>> {
        let simplex_radius = Self::check_radius(simplex_radius, self.real_radius(), self.tolerances().zero)?;
        let att = self.get_vga_attitude(false)?;
        let k = att.subspace_dimensions();
        if k == 0 {
            return Ok(vec![self.center.clone()]);
        }
        let r = simplex_radius.abs();
        let num = k + 1;
        let basis: Vec<Vector> = (0..k).map(|j| att.basis_vector(j)).collect();
        let mut coords = vec![vec![0.0; k]; num];
        let mut remaining = 1.0f64;
        for j in 0..k {
            let dj = remaining.max(0.0).sqrt();
            let cj = dj / (k - j) as f64;
            coords[j][j] = dj;
            for row in coords.iter_mut().skip(j + 1) {
                row[j] = -cj;
            }
            remaining -= cj * cj;
        }
        Ok((0..num).map(|i| self.combine(&basis, r, |j| coords[i][j])).collect())
    }
    pub fn get_supporting_points(&self, point_count: usize, radius: Option<f64>) -> Result<Vec<Vector>> {
        let radius = Self::check_radius(radius, self.real_radius(), self.tolerances().zero)?;
        if point_count < 1 {
            return Err(NugaError::Value("Point count must be at least 1.".into()));
        }
        let att = self.get_vga_attitude(false)?;
        let k = att.subspace_dimensions();
        let radius = radius.abs();
        if k == 0 || radius <= self.tolerances().zero {
            return Ok(vec![self.center.clone(); point_count]);
        }
        if point_count == k + 1 {
            return self.get_supporting_simplex_points(Some(radius));
        }
        if point_count < 2 {
            return Err(NugaError::Value(
                "Point count must be at least 2 for dimensions >= 1 when not forming a minimal simplex.".into(),
            ));
        }
        let basis: Vec<Vector> = (0..k).map(|j| att.basis_vector(j)).collect();
        let mut local = vec![0.0; k];
        let mut points = Vec::with_capacity(point_count);
        let pi = std::f64::consts::PI;
        for i in 0..point_count {
            match k {
                1 => {
                    local[0] = if self.kind == CGaBladeKind::Round && self.squared_radius > 0.0 {
                        if i % 2 == 0 { 1.0 } else { -1.0 }
                    } else {
                        -1.0 + 2.0 * i as f64 / (point_count - 1) as f64
                    };
                }
                2 => {
                    let a = 2.0 * pi * i as f64 / point_count as f64;
                    local[0] = a.cos();
                    local[1] = a.sin();
                }
                3 => {
                    let cos_phi = 1.0 - 2.0 * (i as f64 + 0.5) / point_count as f64;
                    let sin_phi = (1.0 - cos_phi * cos_phi).max(0.0).sqrt();
                    let theta = 2.0 * pi * i as f64 / GOLDEN_RATIO;
                    local[0] = sin_phi * theta.cos();
                    local[1] = sin_phi * theta.sin();
                    local[2] = cos_phi;
                }
                _ => Self::fill_quasi_uniform_sphere_point(&mut local, i),
            }
            points.push(self.combine(&basis, radius, |j| local[j]));
        }
        Ok(points)
    }
    fn next_prime(p: u64) -> u64 {
        let mut c = p + 1;
        loop {
            let mut is_prime = c >= 2;
            let mut d = 2;
            while d * d <= c && is_prime {
                if c % d == 0 {
                    is_prime = false;
                }
                d += 1;
            }
            if is_prime {
                return c;
            }
            c += 1;
        }
    }
    /// Halton point (first k primes) through the inverse normal CDF, normalised onto S^(k−1).
    fn fill_quasi_uniform_sphere_point(local: &mut [f64], index: usize) {
        let mut norm_sq = 0.0;
        let mut prime = 1u64;
        for x in local.iter_mut() {
            prime = Self::next_prime(prime);
            let (mut u, mut f, mut m) = (0.0, 1.0, index as u64 + 1);
            while m > 0 {
                f /= prime as f64;
                u += f * (m % prime) as f64;
                m /= prime;
            }
            let u = u.clamp(1e-12, 1.0 - 1e-12);
            let z = normal_inv_cdf(u);
            *x = z;
            norm_sq += z * z;
        }
        let n = norm_sq.sqrt();
        if n > 0.0 {
            for x in local.iter_mut() {
                *x /= n;
            }
        } else {
            local.iter_mut().for_each(|x| *x = 0.0);
            local[0] = 1.0;
        }
    }

    pub fn kind_name(&self) -> &'static str {
        match self.kind {
            CGaBladeKind::Direction => "Direction",
            CGaBladeKind::Flat => "Flat",
            CGaBladeKind::Tangent => "Tangent",
            CGaBladeKind::Round => "Round",
            CGaBladeKind::Undefined => "Undefined",
        }
    }
    pub fn to_string(&self) -> Result<String> {
        Ok(format!(
            "Euclidean Components of {}\n   Squared Radius: {:?}\n           Center: {}\nWeighted Attitude: {}\n",
            self.kind_name(),
            self.squared_radius,
            self.euclidean_space_base().to_ga_text(&self.center)?,
            self.get_vga_attitude(false)?.to_ga_text(None)
        ))
    }
}
