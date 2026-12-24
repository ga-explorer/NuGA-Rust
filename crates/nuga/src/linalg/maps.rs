//! Rotations, reflections and directional scalings of ℝⁿ stored by their planes and directions (port of
//! `nuga/linalg/maps.py`).
//!
//! Applying a map costs O(n) per vector instead of the O(n²) of a matrix. Orthogonal matrices are factored through
//! [`OrthogonalMatrixDecomposition`], any other square matrix through its SVD.
use crate::error::{value_err, Result};
use crate::kernels::orthogonal::OrthogonalMatrixDecomposition;
use crate::mat::{self, Mat, Vector};

fn unit(v: &[f64], what: &str) -> Result<Vector> {
    let scale = v.iter().fold(0.0f64, |a, x| if x.is_nan() { f64::NAN } else { a.max(x.abs()) });
    if scale == 0.0 || !scale.is_finite() || v.iter().any(|x| !x.is_finite()) {
        return value_err(format!("The {what} must be finite and not zero."));
    }
    let v = Vector::from_iterator(v.len(), v.iter().map(|x| x / scale));
    let norm = v.norm();
    Ok(v / norm)
}

/// The unit component of v orthogonal to the unit vector u, or `None` when it is lost in rounding errors.
fn orthogonal_unit(u: &Vector, v: &Vector) -> Option<Vector> {
    let mut r = v - u * u.dot(v);
    let norm = r.norm();
    if norm <= 4e-16 * v.norm() {
        return None;
    }
    r /= norm;
    r -= u * u.dot(&r);
    let norm = r.norm();
    Some(r / norm)
}

fn axis(n: usize, i: usize) -> Vector {
    Vector::from_fn(n, |k, _| if k == i { 1.0 } else { 0.0 })
}

/// The first index of the smallest value.
fn argmin(values: impl Iterator<Item = f64>) -> usize {
    values.enumerate().fold((0, f64::INFINITY), |b, (i, x)| if x < b.1 { (i, x) } else { b }).0
}

/// The angle in [0, π] of two vectors, accurate also near 0 and π (Kahan's formula).
pub fn angle_between(u: &[f64], v: &[f64]) -> Result<f64> {
    if u.len() != v.len() {
        return value_err("The vectors must have the same dimension.");
    }
    let (u, v) = (unit(u, "vector")?, unit(v, "vector")?);
    Ok(2.0 * (&u - &v).norm().atan2((&u + &v).norm()))
}

/// (cos θ/2, sin θ/2) for θ ∈ [0, 2π) given by its cosine and sine, without cancellation.
pub fn half_angle(cos: f64, sin: f64) -> (f64, f64) {
    if cos >= 0.0 {
        let c = (0.5 * (1.0 + cos)).sqrt();
        let c = if sin >= 0.0 { c } else { -c };
        return (c, sin / (2.0 * c));
    }
    let s = (0.5 * (1.0 - cos)).sqrt();
    (sin / (2.0 * s), s)
}

/// The interface of the maps in this module.
pub trait DirectedMap: Sized + Clone {
    /// The dimension n of the space.
    fn dimension(&self) -> usize;
    /// Maps one vector. Panics if its length is not `dimension()`, as matrix products do.
    fn apply(&self, x: &Vector) -> Vector;
    /// The inverse map; an error for a scaling by 0.
    fn inverse(&self) -> Result<Self>;
    /// True when the determinant is negative.
    fn swaps_handedness(&self) -> bool;
    /// This map as a sequence.
    fn to_sequence(&self) -> MapSequence;
    /// Maps every column of a matrix.
    fn apply_columns(&self, x: &Mat) -> Mat {
        let mut out = x.clone();
        for j in 0..x.ncols() {
            out.set_column(j, &self.apply(&mat::col(x, j)));
        }
        out
    }
    /// The matrix of the map.
    fn to_matrix(&self) -> Mat {
        self.apply_columns(&mat::eye(self.dimension()))
    }
    /// This map followed by another one.
    fn then(&self, next: &impl DirectedMap) -> Result<MapSequence> {
        let mut maps = self.to_sequence().maps;
        maps.extend(next.to_sequence().maps);
        if next.dimension() != self.dimension() {
            return value_err("All maps must act on the same space.");
        }
        MapSequence::new(self.dimension(), maps)
    }
}

/// The rotation in the oriented plane (u, v), u and v orthonormal, that turns u towards v by `angle`.
#[derive(Debug, Clone, PartialEq)]
pub struct PlanarRotation {
    pub u: Vector,
    pub v: Vector,
    pub angle: f64,
}

impl PlanarRotation {
    /// The rotation in the plane of a and b, from a towards b; by default by the angle between them, so a turns into b.
    ///
    /// Opposite vectors turn by π in an arbitrary plane through a, and parallel vectors give the identity.
    pub fn from_spanning_vectors(a: &[f64], b: &[f64], angle: Option<f64>) -> Result<Self> {
        if a.len() != b.len() || a.len() < 2 {
            return value_err("Two vectors of the same dimension n ≥ 2 are required.");
        }
        let (a, b) = (unit(a, "source vector")?, unit(b, "target vector")?);
        let v = orthogonal_unit(&a, &b)
            .or_else(|| orthogonal_unit(&a, &axis(a.len(), argmin(a.iter().map(|x| x.abs())))))
            .expect("the axis least aligned with a unit vector is not parallel to it");
        let angle = match angle {
            Some(t) => t,
            None => angle_between(a.as_slice(), b.as_slice())?,
        };
        Ok(PlanarRotation { u: a, v, angle })
    }
    /// The rotation in the coordinate plane (eᵢ, eⱼ) of ℝⁿ (a Givens rotation).
    pub fn from_axes(n: usize, i: usize, j: usize, angle: f64) -> Result<Self> {
        if i == j {
            return value_err("The axes must be different.");
        }
        if i >= n || j >= n {
            return Err(crate::NugaError::Index(format!("The axes must be below {n}.")));
        }
        Ok(PlanarRotation { u: axis(n, i), v: axis(n, j), angle })
    }
    /// The rotation in the same plane by another angle.
    pub fn with_angle(&self, angle: f64) -> Self {
        PlanarRotation { u: self.u.clone(), v: self.v.clone(), angle }
    }
    /// The orthogonal projection on the plane of rotation.
    pub fn project(&self, x: &Vector) -> Vector {
        &self.u * x.dot(&self.u) + &self.v * x.dot(&self.v)
    }
    /// The two hyperplane reflections whose product is this rotation.
    pub fn reflections(&self) -> [DirectionalScaling; 2] {
        let (s, c) = (self.angle / 2.0).sin_cos();
        let second = &self.u * c + &self.v * s;
        let norm = second.norm();
        [DirectionalScaling { direction: self.u.clone(), factor: -1.0 }, DirectionalScaling { direction: second / norm, factor: -1.0 }]
    }
    /// Turns the plane and the angle of this rotation into those of `target` for t from 0 to 1.
    pub fn interpolate_to(&self, target: &PlanarRotation, t: f64) -> Result<Self> {
        let first = Self::from_spanning_vectors(self.u.as_slice(), target.u.as_slice(), None)?;
        let mut second = Self::from_spanning_vectors(first.apply(&self.v).as_slice(), target.v.as_slice(), None)?;
        let n = self.dimension();
        // `second` fixes target.u only if its plane is orthogonal to it (it matters for opposite vectors)
        if second.v.dot(&target.u).abs() > 1e-12 && n > 2 {
            let mut order: Vec<usize> = (0..n).collect();
            order.sort_by(|&i, &j| (target.u[i].abs() + target.v[i].abs()).total_cmp(&(target.u[j].abs() + target.v[j].abs())));
            if let Some(normal) = order.iter().find_map(|&i| reject(&axis(n, i), &[&target.u, &second.u])) {
                second.v = normal;
            }
        }
        let move_part = |x: &Vector| second.with_angle(t * second.angle).apply(&first.with_angle(t * first.angle).apply(x));
        let u = unit(move_part(&self.u).as_slice(), "direction")?;
        let v = orthogonal_unit(&u, &move_part(&self.v)).expect("a rotation keeps the frame orthonormal");
        Ok(PlanarRotation { u, v, angle: (1.0 - t) * self.angle + t * target.angle })
    }
}

fn reject(e: &Vector, basis: &[&Vector]) -> Option<Vector> {
    let n = e.len();
    let q = mat::qr(&Mat::from_fn(n, basis.len(), |i, j| basis[j][i])).0;
    let mut r = e - &q * (q.transpose() * e);
    if r.norm() < 1e-3 {
        return None;
    }
    r -= &q * (q.transpose() * &r);
    let norm = r.norm();
    Some(r / norm)
}

impl DirectedMap for PlanarRotation {
    fn dimension(&self) -> usize {
        self.u.len()
    }
    fn apply(&self, x: &Vector) -> Vector {
        let (a, b) = (x.dot(&self.u), x.dot(&self.v));
        let (s, h) = (self.angle.sin(), (self.angle / 2.0).sin());
        let versine = 2.0 * h * h;
        x + &self.u * (-versine * a - s * b) + &self.v * (s * a - versine * b)
    }
    fn inverse(&self) -> Result<Self> {
        Ok(self.with_angle(-self.angle))
    }
    fn swaps_handedness(&self) -> bool {
        false
    }
    fn to_sequence(&self) -> MapSequence {
        MapSequence { dimension: self.dimension(), maps: vec![self.clone().into()] }
    }
}

/// Multiplies the component along a unit direction by `factor` and keeps the orthogonal complement. A factor of -1 is
/// the reflection in the hyperplane orthogonal to the direction.
#[derive(Debug, Clone, PartialEq)]
pub struct DirectionalScaling {
    direction: Vector,
    factor: f64,
}

impl DirectionalScaling {
    /// The direction is normalized; it must not be zero.
    pub fn new(direction: &[f64], factor: f64) -> Result<Self> {
        Ok(DirectionalScaling { direction: unit(direction, "direction")?, factor })
    }
    /// The reflection in the hyperplane orthogonal to `normal` (`HyperplaneReflection` in NuGApy).
    pub fn reflection(normal: &[f64]) -> Result<Self> {
        Self::new(normal, -1.0)
    }
    /// The unit direction; for a reflection, the normal of its hyperplane.
    pub fn direction(&self) -> &Vector {
        &self.direction
    }
    pub fn factor(&self) -> f64 {
        self.factor
    }
    pub fn is_reflection(&self) -> bool {
        self.factor == -1.0
    }
}

impl DirectedMap for DirectionalScaling {
    fn dimension(&self) -> usize {
        self.direction.len()
    }
    fn apply(&self, x: &Vector) -> Vector {
        x + &self.direction * ((self.factor - 1.0) * x.dot(&self.direction))
    }
    fn inverse(&self) -> Result<Self> {
        if self.factor == 0.0 {
            return value_err("A scaling by 0 has no inverse.");
        }
        Ok(DirectionalScaling { direction: self.direction.clone(), factor: 1.0 / self.factor })
    }
    fn swaps_handedness(&self) -> bool {
        self.factor < 0.0
    }
    fn to_sequence(&self) -> MapSequence {
        MapSequence { dimension: self.dimension(), maps: vec![self.clone().into()] }
    }
}

/// One map of a [`MapSequence`].
#[derive(Debug, Clone, PartialEq)]
pub enum ElementaryMap {
    Rotation(PlanarRotation),
    Scaling(DirectionalScaling),
}
impl From<PlanarRotation> for ElementaryMap {
    fn from(m: PlanarRotation) -> Self {
        ElementaryMap::Rotation(m)
    }
}
impl From<DirectionalScaling> for ElementaryMap {
    fn from(m: DirectionalScaling) -> Self {
        ElementaryMap::Scaling(m)
    }
}

impl DirectedMap for ElementaryMap {
    fn dimension(&self) -> usize {
        match self {
            ElementaryMap::Rotation(m) => m.dimension(),
            ElementaryMap::Scaling(m) => m.dimension(),
        }
    }
    fn apply(&self, x: &Vector) -> Vector {
        match self {
            ElementaryMap::Rotation(m) => m.apply(x),
            ElementaryMap::Scaling(m) => m.apply(x),
        }
    }
    fn inverse(&self) -> Result<Self> {
        Ok(match self {
            ElementaryMap::Rotation(m) => m.inverse()?.into(),
            ElementaryMap::Scaling(m) => m.inverse()?.into(),
        })
    }
    fn swaps_handedness(&self) -> bool {
        matches!(self, ElementaryMap::Scaling(m) if m.factor < 0.0)
    }
    fn to_sequence(&self) -> MapSequence {
        MapSequence { dimension: self.dimension(), maps: vec![self.clone()] }
    }
}

/// Maps applied one after the other, in list order.
#[derive(Debug, Clone, PartialEq)]
pub struct MapSequence {
    dimension: usize,
    maps: Vec<ElementaryMap>,
}

impl MapSequence {
    pub fn new(dimension: usize, maps: Vec<ElementaryMap>) -> Result<Self> {
        if maps.iter().any(|m| m.dimension() != dimension) {
            return value_err("All maps must act on the same space.");
        }
        Ok(MapSequence { dimension, maps })
    }

    // ---- factorizations

    /// A rotation matrix as rotations in mutually orthogonal planes.
    pub fn rotations(matrix: &Mat, tolerance: f64) -> Result<Self> {
        let d = Self::decompose(matrix, tolerance)?;
        if d.reflection_normal.is_some() {
            return value_err("The matrix has determinant −1, so it is not a rotation.");
        }
        Ok(Self::from_decomposition(&d))
    }
    /// An orthogonal matrix as rotations in orthogonal planes and at most one reflection.
    pub fn orthogonal(matrix: &Mat, tolerance: f64) -> Result<Self> {
        Ok(Self::from_decomposition(&Self::decompose(matrix, tolerance)?))
    }
    /// An orthogonal matrix as the smallest number of hyperplane reflections (Cartan–Dieudonné).
    pub fn reflections(matrix: &Mat, tolerance: f64) -> Result<Self> {
        Self::orthogonal(matrix, tolerance)?.to_reflections()
    }
    /// Any square matrix as directional scalings.
    ///
    /// A symmetric matrix gives its eigenvalues and eigenvectors. Any other matrix is R·P with P symmetric and R
    /// orthogonal; the scalings of P are followed by the reflections of R.
    pub fn scalings(m: &Mat) -> Result<Self> {
        if !m.is_square() {
            return value_err("The matrix must be square.");
        }
        let n = m.nrows();
        let scaling = |v: Vector, s: f64| (s != 1.0).then(|| ElementaryMap::from(DirectionalScaling { direction: &v / v.norm(), factor: s }));
        if mat::max_abs(&(m - m.transpose())) <= 1e-15 * mat::fro(m) {
            let (values, vectors) = mat::eigh(m);
            return Self::new(n, (0..n).filter_map(|i| scaling(mat::col(&vectors, i), values[i])).collect());
        }
        let svd = mat::svd_full(m);
        let mut maps: Vec<_> = (0..n).filter_map(|i| scaling(svd.vt.row(i).transpose(), svd.s[i])).collect();
        maps.extend(Self::reflections(&(&svd.u * &svd.vt), Self::TOLERANCE)?.maps);
        Self::new(n, maps)
    }

    /// The default tolerance on the entries of `MᵀM - I` for orthogonal matrices.
    pub const TOLERANCE: f64 = 1e-10;

    fn decompose(m: &Mat, tolerance: f64) -> Result<OrthogonalMatrixDecomposition> {
        if !m.is_square() || !(mat::max_abs(&(m.transpose() * m - mat::eye(m.nrows()))) <= tolerance) {
            return value_err("The matrix is not orthogonal.");
        }
        OrthogonalMatrixDecomposition::new(m)
    }
    fn from_decomposition(d: &OrthogonalMatrixDecomposition) -> Self {
        let mut maps: Vec<ElementaryMap> = d.planes.iter().map(|p| PlanarRotation { u: p.u.clone(), v: p.v.clone(), angle: p.angle() }.into()).collect();
        if let Some(n) = &d.reflection_normal {
            maps.push(DirectionalScaling { direction: n / n.norm(), factor: -1.0 }.into());
        }
        MapSequence { dimension: d.dimensions, maps }
    }

    pub fn maps(&self) -> &[ElementaryMap] {
        &self.maps
    }
    pub fn len(&self) -> usize {
        self.maps.len()
    }
    /// True for the identity without any map.
    pub fn is_empty(&self) -> bool {
        self.maps.is_empty()
    }
    /// Every rotation replaced by its two reflections.
    pub fn to_reflections(&self) -> Result<Self> {
        let mut maps = vec![];
        for m in &self.maps {
            match m {
                ElementaryMap::Rotation(r) => maps.extend(r.reflections().map(ElementaryMap::from)),
                ElementaryMap::Scaling(s) if s.is_reflection() => maps.push(m.clone()),
                _ => return value_err("Only rotations and reflections can be written as reflections."),
            }
        }
        Self::new(self.dimension, maps)
    }
    /// An equal sequence with the fewest planes: at most n/2 rotations and one reflection (orthogonal maps only).
    pub fn reduced(&self) -> Result<Self> {
        Self::orthogonal(&self.to_matrix(), Self::TOLERANCE)
    }
}

impl DirectedMap for MapSequence {
    fn dimension(&self) -> usize {
        self.dimension
    }
    fn apply(&self, x: &Vector) -> Vector {
        self.maps.iter().fold(x.clone(), |x, m| m.apply(&x))
    }
    fn inverse(&self) -> Result<Self> {
        Ok(MapSequence { dimension: self.dimension, maps: self.maps.iter().rev().map(|m| m.inverse()).collect::<Result<_>>()? })
    }
    fn swaps_handedness(&self) -> bool {
        self.maps.iter().filter(|m| m.swaps_handedness()).count() % 2 == 1
    }
    fn to_sequence(&self) -> MapSequence {
        self.clone()
    }
}

/// Turns an orthonormal frame (columns, n × k) into another one along the rotation planes between them.
///
/// For k = n the frames must have the same handedness. t = 0 gives the first frame and t = 1 the second.
pub fn interpolate_orthonormal_frames(a: &Mat, b: &Mat, t: f64) -> Result<Mat> {
    if a.shape() != b.shape() || a.ncols() > a.nrows() {
        return value_err("The frames must have the same shape.");
    }
    let (n, k) = a.shape();
    let relative = if k < n {
        // complete both frames so that the relative map is a rotation that moves as little as possible
        let qa = mat::col_range(&mat::complete_orthonormal(a), k, n);
        let mut qb = mat::col_range(&mat::complete_orthonormal(b), k, n);
        let svd = mat::svd_full(&(qb.transpose() * &qa));
        qb = &qb * &svd.u * &svd.vt;
        let (full_a, mut full_b) = (mat::hstack(&[a, &qa], n), mat::hstack(&[b, &qb], n));
        if mat::det(&(&full_b * full_a.transpose())) < 0.0 {
            // flip the least aligned complement direction (last singular vector)
            let last = svd.vt.row(n - k - 1).transpose();
            qb -= mat::outer(&(&qb * &last), &last) * 2.0;
            full_b = mat::hstack(&[b, &qb], n);
        }
        full_b * full_a.transpose()
    } else {
        b * a.transpose()
    };
    let mut sequence = MapSequence::rotations(&relative, MapSequence::TOLERANCE)?;
    for m in &mut sequence.maps {
        if let ElementaryMap::Rotation(r) = m {
            r.angle *= t;
        }
    }
    Ok(sequence.apply_columns(a))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kernels::linalg::random_orthogonal_matrix;
    use crate::rng::Rng;

    #[test]
    fn factorizations_reproduce_the_matrix() {
        let mut rng = Rng::new(3);
        for n in 1..8 {
            let q = random_orthogonal_matrix(&mut rng, n, None);
            let s = MapSequence::orthogonal(&q, 1e-10).unwrap();
            assert!((s.to_matrix() - &q).norm() < 1e-13 * n as f64);
            assert_eq!(s.swaps_handedness(), mat::det(&q) < 0.0);
            assert!((s.to_reflections().unwrap().to_matrix() - &q).norm() < 1e-13 * n as f64);
            assert!((s.inverse().unwrap().to_matrix() - q.transpose()).norm() < 1e-13 * n as f64);
            let m = Mat::from_fn(n, n, |_, _| rng.standard_normal());
            assert!((MapSequence::scalings(&m).unwrap().to_matrix() - &m).norm() < 1e-12 * m.norm());
        }
    }

    #[test]
    fn spanning_vectors_and_opposite_vectors() {
        let (a, b) = ([1.0, 2.0, -0.5, 3.0], [0.3, -1.0, 2.0, 1.0]);
        let r = PlanarRotation::from_spanning_vectors(&a, &b, None).unwrap();
        let (a, b) = (Vector::from_row_slice(&a), Vector::from_row_slice(&b));
        assert!((r.apply(&a) / a.norm() - &b / b.norm()).norm() < 1e-15 * 4.0);
        let half = PlanarRotation::from_spanning_vectors(a.as_slice(), (-&a).as_slice(), None).unwrap();
        assert!((half.apply(&a) + &a).norm() < 1e-14);
        let middle = r.interpolate_to(&half, 1.0).unwrap();
        assert!((middle.to_matrix() - half.to_matrix()).norm() < 1e-14 * 4.0);
        assert!(PlanarRotation::from_spanning_vectors(&[0.0, 0.0], &[1.0, 0.0], None).is_err());
    }

    #[test]
    fn frames_are_interpolated_through_orthonormal_frames() {
        let mut rng = Rng::new(5);
        for (n, k) in [(3, 1), (5, 2), (5, 4), (4, 3)] {
            let a = random_orthogonal_matrix(&mut rng, n, Some(k));
            let b = random_orthogonal_matrix(&mut rng, n, Some(k));
            for (t, target) in [(0.0, Some(&a)), (0.4, None), (1.0, Some(&b))] {
                let f = interpolate_orthonormal_frames(&a, &b, t).unwrap();
                assert!((f.transpose() * &f - mat::eye(k)).norm() < 1e-13);
                if let Some(x) = target {
                    assert!((f - x).norm() < 1e-13);
                }
            }
        }
    }
}
