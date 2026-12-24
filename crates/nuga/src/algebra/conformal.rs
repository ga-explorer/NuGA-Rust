//! Conformal space on sparse multivectors (port of `algebra/conformal.py`, C# `XGaFloat64ConformalSpace`).
//!
//! The metric is that of [`GeometricAlgebra::conformal`]: `e0² = -1`, `e1² = +1`, and the Euclidean basis vectors are
//! `e2, e3, ...`. With the origin `o = (e0 - e1)/2` and infinity `∞ = e0 + e1`, `o · ∞ = -1`:
//!
//! * point `P = x + ½ x² ∞ + o`, a null vector with `P · Q = -½ |p - q|²`;
//! * sphere `S = c + ½ (c² - ρ²) ∞ + o`;
//! * hyperplane `Π = n + δ ∞`.
//!
//! These are *IPNS* elements: `X · P = 0` for the points on them. *OPNS* elements (`X ∧ P = 0`) are outer products of
//! points, and of ∞ for flats. `to_opns` and `to_ipns` convert between the two by duality.
//!
//! [`crate::geometry`] has larger models of conformal geometry on top of the quadratic spaces, with encoders and decoders
//! for all kinds of blades. They use the coordinate order `(x, e₊, e₋)` or `(e_o, e_∞, x)`.
use super::algebra::GeometricAlgebra;
use super::multivector::Multivector;
use crate::error::{value_err, Result};
use crate::mat::Vector;

/// The conformal model of an n-dimensional Euclidean space.
#[derive(Debug, Clone)]
pub struct ConformalSpace {
    pub euclidean_dimension: usize,
    pub algebra: GeometricAlgebra,
    pub origin: Multivector,
    pub infinity: Multivector,
}

impl ConformalSpace {
    pub fn new(euclidean_dimension: usize) -> Result<Self> {
        let algebra = GeometricAlgebra::conformal();
        algebra.size(Some(euclidean_dimension + 2))?;
        let (origin, infinity) = (algebra.vector(&[0.5, -0.5])?, algebra.vector(&[1.0, 1.0])?);
        Ok(ConformalSpace { euclidean_dimension, algebra, origin, infinity })
    }
    /// The number of basis vectors, `n + 2`.
    pub fn dimension(&self) -> usize {
        self.euclidean_dimension + 2
    }
    /// Euclidean coordinates, filled with zeros to the full dimension.
    fn coordinates(&self, x: &[f64]) -> Result<Vector> {
        let n = self.euclidean_dimension;
        if x.len() > n {
            return value_err(format!("expected at most {n} coordinates"));
        }
        Ok(Vector::from_fn(n, |i, _| x.get(i).copied().unwrap_or(0.0)))
    }
    fn conformal_vector(&self, e0: f64, e1: f64, x: &Vector) -> Result<Multivector> {
        let mut c = vec![e0, e1];
        c.extend_from_slice(x.as_slice());
        self.algebra.vector(&c)
    }

    // ------------------------------------------------------------------- encoders

    /// A Euclidean vector on the basis `e2, e3, ...`.
    pub fn euclidean_vector(&self, x: &[f64]) -> Result<Multivector> {
        self.conformal_vector(0.0, 0.0, &self.coordinates(x)?)
    }
    /// A Euclidean multivector with its basis moved from `e0, e1, ...` to `e2, e3, ...`.
    pub fn euclidean_blade(&self, blade: &Multivector) -> Result<Multivector> {
        if blade.span_dimension() > self.euclidean_dimension {
            return value_err("the blade uses more basis vectors than the Euclidean space has");
        }
        self.algebra.multivector_from_terms(blade.terms().iter().map(|&(k, v)| (k << 2, v)))
    }
    /// `x + ½ x² ∞ + o`.
    pub fn point(&self, position: &[f64]) -> Result<Multivector> {
        self.sphere(position, 0.0)
    }
    /// IPNS hypersphere; a negative `squared_radius` gives an imaginary sphere.
    pub fn sphere(&self, center: &[f64], squared_radius: f64) -> Result<Multivector> {
        let c = self.coordinates(center)?;
        let s = c.dot(&c) - squared_radius;
        self.conformal_vector(0.5 * (s + 1.0), 0.5 * (s - 1.0), &c)
    }
    /// IPNS hyperplane `n + δ ∞` of the points with `n · x = δ`.
    pub fn hyperplane(&self, normal: &[f64], distance: f64) -> Result<Multivector> {
        self.conformal_vector(distance, distance, &self.coordinates(normal)?)
    }
    fn check_points(&self, points: &[Vector]) -> Result<Vec<Vector>> {
        if points.is_empty() || points.len() > self.euclidean_dimension + 1 {
            return value_err("wrong number of points");
        }
        points.iter().map(|p| self.coordinates(p.as_slice())).collect()
    }
    /// OPNS round `P_1 ∧ ... ∧ P_k`: a point pair, circle, sphere, ..., through the points.
    ///
    /// It is computed as `P_1 ∧ (P_2 - P_1) ∧ ...` with the differences of the coordinates taken before they are squared,
    /// which keeps the accuracy for points that are close to each other and far from the origin.
    pub fn round_through(&self, points: &[Vector]) -> Result<Multivector> {
        let x = self.check_points(points)?;
        x[1..].iter().try_fold(self.point(x[0].as_slice())?, |result, y| {
            let d = y - &x[0];
            let s = 0.5 * d.dot(&(y + &x[0]));
            result.op(&self.conformal_vector(s, s, &d)?)
        })
    }
    /// OPNS flat `P_1 ∧ ... ∧ P_k ∧ ∞`: a line, plane, ..., through the points.
    pub fn flat_through(&self, points: &[Vector]) -> Result<Multivector> {
        let x = self.check_points(points)?;
        let start = self.conformal_vector(0.5, -0.5, &x[0])?;
        x[1..].iter().try_fold(start, |result, y| result.op(&self.euclidean_vector((y - &x[0]).as_slice())?))?.op(&self.infinity)
    }
    /// OPNS flat `P ∧ E ∧ ∞` through a point, with the direction of a Euclidean blade.
    pub fn flat(&self, position: &[f64], direction_blade: &Multivector) -> Result<Multivector> {
        self.conformal_vector(0.5, -0.5, &self.coordinates(position)?)?.op(&self.direction(direction_blade)?)
    }
    /// OPNS direction `E ∧ ∞`.
    pub fn direction(&self, direction_blade: &Multivector) -> Result<Multivector> {
        self.euclidean_blade(direction_blade)?.op(&self.infinity)
    }
    /// `X ⌋ I`.
    pub fn to_opns(&self, ipns: &Multivector) -> Result<Multivector> {
        ipns.undual(Some(self.dimension()))
    }
    /// `X ⌋ I⁻¹`.
    pub fn to_ipns(&self, opns: &Multivector) -> Result<Multivector> {
        opns.dual(Some(self.dimension()))
    }

    // ------------------------------------------------------------------- decoders

    /// `-∞ · X`, the coefficient of the origin.
    pub fn weight(&self, vector: &Multivector) -> f64 {
        vector.get(&[0]) - vector.get(&[1])
    }
    fn euclidean_part(&self, vector: &Multivector) -> Result<Vector> {
        Ok(vector.to_vector(Some(self.dimension()))?.rows(2, self.euclidean_dimension).into_owned())
    }
    fn nonzero_weight(&self, vector: &Multivector) -> Result<f64> {
        let w = self.weight(vector);
        if w == 0.0 {
            return value_err("the element has weight zero, so it has no finite position");
        }
        Ok(w)
    }
    /// Position of a point or centre of an IPNS sphere, whatever its weight.
    pub fn center(&self, sphere_or_point: &Multivector) -> Result<Vector> {
        Ok(self.euclidean_part(sphere_or_point)? / self.nonzero_weight(sphere_or_point)?)
    }
    /// ρ² of an IPNS sphere, negative for an imaginary one.
    pub fn squared_radius(&self, sphere: &Multivector) -> Result<f64> {
        // S·S = w²ρ². The squares of the coordinates on e0 and e1 grow like |c|⁴ and nearly cancel, so their difference is
        // used in the factored form (S0 - S1)(S0 + S1) with S0 - S1 = w.
        let w = self.nonzero_weight(sphere)?;
        let e = self.euclidean_part(sphere)?;
        Ok((e.dot(&e) / w - (sphere.get(&[0]) + sphere.get(&[1]))) / w)
    }
    /// `sqrt(|ρ²|)` of an IPNS sphere.
    pub fn radius(&self, sphere: &Multivector) -> Result<f64> {
        Ok(self.squared_radius(sphere)?.abs().sqrt())
    }
    /// Normal n of an IPNS hyperplane `n + δ ∞`.
    pub fn normal(&self, hyperplane: &Multivector) -> Result<Vector> {
        self.euclidean_part(hyperplane)
    }
    /// Signed distance `δ / |n|`.
    pub fn distance_from_origin(&self, hyperplane: &Multivector) -> Result<f64> {
        Ok(0.5 * (hyperplane.get(&[0]) + hyperplane.get(&[1])) / self.normal(hyperplane)?.norm())
    }
    /// `-2 P · Q` for points of any weight.
    pub fn squared_distance(&self, point1: &Multivector, point2: &Multivector) -> Result<f64> {
        Ok(-2.0 * point1.sp(point2)? / (self.nonzero_weight(point1)? * self.nonzero_weight(point2)?))
    }
}
