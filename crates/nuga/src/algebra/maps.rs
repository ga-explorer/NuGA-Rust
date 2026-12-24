//! Linear maps on multivectors: outermorphisms, versors, rotors, reflectors and projectors (port of `algebra/maps.py`).
//!
//! All maps are immutable and implement [`MultivectorMap`]: `apply` maps a multivector, `to_matrix` gives the n×n matrix
//! of the map on vectors, and [`MapSequence`] applies maps one after the other.
use std::collections::HashMap;
use std::sync::{Arc, Mutex};

use super::algebra::GeometricAlgebra;
use super::basis::{self, Blade};
use super::multivector::Multivector;
use crate::error::{value_err, Result};
use crate::kernels::utils as U;
use crate::mat::{self, Mat, Vector};
use crate::spaces::Space;

/// A linear map of the multivectors of an algebra.
pub trait MultivectorMap: Send + Sync {
    fn algebra(&self) -> &GeometricAlgebra;

    /// The image of a multivector.
    fn apply(&self, x: &Multivector) -> Result<Multivector>;

    /// The versor of the map, if it is a versor or a sequence of versors.
    fn versor(&self) -> Option<Versor> {
        None
    }

    /// Image of a vector given and returned as an array of the same length.
    fn map_vector(&self, coordinates: &[f64]) -> Result<Vector> {
        self.apply(&self.algebra().vector(coordinates)?)?.to_vector(Some(coordinates.len()))
    }

    /// Matrix of the map on the first n basis vectors; column i is the image of `e_i`.
    fn to_matrix(&self, n: Option<usize>) -> Result<Mat> {
        let n = self.algebra().size(n)?;
        let columns = (0..n).map(|i| self.apply(&self.algebra().vector_term(i, 1.0)?)?.to_vector(Some(n))).collect::<Result<Vec<_>>>()?;
        Ok(mat::column_stack(&columns, n))
    }

    /// The `2ⁿ` square matrix of the map on arrays of [`Multivector::to_array`].
    fn to_multivector_matrix(&self, n: Option<usize>) -> Result<Mat> {
        let n = self.algebra().size(n)?;
        if n > 12 {
            return value_err("multivector matrices are limited to 12 basis vectors");
        }
        let mut m = Mat::zeros(1 << n, 1 << n);
        for k in 0..1usize << n {
            let image = self.apply(&self.algebra().wrap(vec![(k as Blade, 1.0)]))?;
            m.column_mut(k).copy_from_slice(&image.to_array(Some(n))?);
        }
        Ok(m)
    }

    /// True if the image of every basis blade has the grade of the blade.
    fn is_grade_preserving(&self, n: Option<usize>, tolerance: f64) -> Result<bool> {
        for k in 0..1u128 << self.algebra().size(n)? {
            let image = self.apply(&self.algebra().wrap(vec![(k, 1.0)]))?;
            if !image.part(|b, _| basis::grade_of(b) != basis::grade_of(k)).is_near_zero(tolerance) {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

type Image = Box<dyn Fn(&[usize]) -> Result<Multivector> + Send + Sync>;

/// Images of basis blades that are computed on first use and kept.
struct BladeImages {
    image: Image,
    cache: Mutex<HashMap<Blade, Arc<Multivector>>>,
}
impl BladeImages {
    fn new(image: Image) -> Self {
        BladeImages { image, cache: Mutex::default() }
    }
    fn lookup(&self, blade: Blade) -> Option<Arc<Multivector>> {
        self.cache.lock().unwrap().get(&blade).cloned()
    }
    fn keep(&self, blade: Blade, image: Multivector) -> Arc<Multivector> {
        let image = Arc::new(image);
        self.cache.lock().unwrap().insert(blade, image.clone());
        image
    }
}

/// `Σ x_A f(e_A)`.
fn apply_by_blades(algebra: &GeometricAlgebra, x: &Multivector, image: impl Fn(Blade) -> Result<Arc<Multivector>>) -> Result<Multivector> {
    let mut terms = vec![];
    for &(k, v) in x.terms() {
        terms.extend(image(k)?.terms().iter().map(|&(t, w)| (t, v * w)));
    }
    algebra.multivector_from_terms(terms)
}

/// A linear map given by a function from basis blades (index lists) to their images.
pub struct LinearMap {
    algebra: GeometricAlgebra,
    images: BladeImages,
}

impl LinearMap {
    pub fn new(algebra: impl Into<GeometricAlgebra>, image: impl Fn(&[usize]) -> Result<Multivector> + Send + Sync + 'static) -> Self {
        LinearMap { algebra: algebra.into(), images: BladeImages::new(Box::new(image)) }
    }
    /// From stored images of basis blades; all other blades map to 0.
    pub fn from_images(algebra: impl Into<GeometricAlgebra>, images: HashMap<Vec<usize>, Multivector>) -> Self {
        let algebra = algebra.into();
        let zero = algebra.zero();
        Self::new(&algebra, move |idx| Ok(images.get(idx).cloned().unwrap_or_else(|| zero.clone())))
    }
    /// Every basis blade is multiplied by `factor(indices)`.
    pub fn diagonal(algebra: impl Into<GeometricAlgebra>, factor: impl Fn(&[usize]) -> f64 + Send + Sync + 'static) -> Self {
        let algebra = algebra.into();
        let a = algebra.clone();
        Self::new(&algebra, move |idx| a.blade_term(idx, factor(idx)))
    }
    /// The identity map.
    pub fn identity(algebra: impl Into<GeometricAlgebra>) -> Self {
        Self::diagonal(algebra, |_| 1.0)
    }
}

impl MultivectorMap for LinearMap {
    fn algebra(&self) -> &GeometricAlgebra {
        &self.algebra
    }
    fn apply(&self, x: &Multivector) -> Result<Multivector> {
        apply_by_blades(&self.algebra, x, |b| match self.images.lookup(b) {
            Some(image) => Ok(image),
            None => Ok(self.images.keep(b, (self.images.image)(&basis::indices_of(b))?)),
        })
    }
}

/// The extension `f(a ∧ b) = f(a) ∧ f(b)` of a linear map on vectors.
pub struct Outermorphism {
    algebra: GeometricAlgebra,
    matrix: Option<Mat>,
    images: BladeImages,
}

impl Outermorphism {
    /// From a matrix whose columns are the images of the basis vectors.
    pub fn new(algebra: impl Into<GeometricAlgebra>, matrix: &Mat) -> Self {
        let algebra = algebra.into();
        let (a, m) = (algebra.clone(), matrix.clone());
        let image: Image = Box::new(move |idx| if idx[0] < m.ncols() { a.vector(m.column(idx[0]).as_slice()) } else { Ok(a.zero()) });
        Outermorphism { algebra, matrix: Some(matrix.clone()), images: BladeImages::new(image) }
    }
    /// From a function of a basis index that gives the image vector.
    pub fn from_function(algebra: impl Into<GeometricAlgebra>, image: impl Fn(usize) -> Result<Multivector> + Send + Sync + 'static) -> Self {
        Outermorphism { algebra: algebra.into(), matrix: None, images: BladeImages::new(Box::new(move |idx| image(idx[0]))) }
    }
    fn blade_image(&self, blade: Blade) -> Result<Arc<Multivector>> {
        if let Some(image) = self.images.lookup(blade) {
            return Ok(image);
        }
        let image = match basis::grade_of(blade) {
            0 => self.algebra.scalar(1.0),
            1 => (self.images.image)(&[blade.trailing_zeros() as usize])?,
            _ => {
                let last: Blade = 1 << (127 - blade.leading_zeros());
                self.blade_image(blade ^ last)?.op(&*self.blade_image(last)?)?
            }
        };
        Ok(self.images.keep(blade, image))
    }
    /// The outermorphism of the transposed matrix (the adjoint in the Euclidean metric).
    pub fn transpose(&self) -> Result<Self> {
        Ok(Self::new(&self.algebra, &self.to_matrix(None)?.transpose()))
    }
    /// `f(I) = det(f) I`. For a matrix the LU determinant is used.
    pub fn determinant(&self, n: Option<usize>) -> Result<f64> {
        let m = self.to_matrix(n)?;
        if m.nrows() != m.ncols() {
            return value_err("the determinant needs a square matrix");
        }
        Ok(if m.is_empty() { 1.0 } else { mat::det(&m) })
    }
    /// Matrix of the map on k-vectors, with the basis blades in the order of ascending bit masks.
    pub fn compound_matrix(&self, grade: usize, n: Option<usize>) -> Result<Mat> {
        let n = self.algebra.size(n)?;
        let blades: Vec<Blade> = (0..1 << n).filter(|&k| basis::grade_of(k) == grade).collect();
        let mut m = Mat::zeros(blades.len(), blades.len());
        for (j, &b) in blades.iter().enumerate() {
            for &(k, v) in self.blade_image(b)?.terms() {
                if let Ok(i) = blades.binary_search(&k) {
                    m[(i, j)] = v;
                }
            }
        }
        Ok(m)
    }
}

impl MultivectorMap for Outermorphism {
    fn algebra(&self) -> &GeometricAlgebra {
        &self.algebra
    }
    fn apply(&self, x: &Multivector) -> Result<Multivector> {
        apply_by_blades(&self.algebra, x, |b| self.blade_image(b))
    }
    fn to_matrix(&self, n: Option<usize>) -> Result<Mat> {
        if let (Some(m), None) = (&self.matrix, n) {
            return Ok(m.clone());
        }
        let n = self.algebra.size(n)?;
        let columns = (0..n).map(|i| self.blade_image(1 << i)?.to_vector(Some(n))).collect::<Result<Vec<_>>>()?;
        Ok(mat::column_stack(&columns, n))
    }
}

/// Maps applied one after the other; the first map in the list acts first.
#[derive(Clone)]
pub struct MapSequence {
    maps: Vec<Arc<dyn MultivectorMap>>,
}

impl MapSequence {
    pub fn new(maps: Vec<Arc<dyn MultivectorMap>>) -> Result<Self> {
        let Some(first) = maps.first() else { return value_err("a map sequence needs at least one map") };
        if maps.iter().any(|m| m.algebra() != first.algebra()) {
            return value_err("all maps must belong to the same algebra");
        }
        Ok(MapSequence { maps })
    }
    pub fn from_versors(versors: impl IntoIterator<Item = Versor>) -> Result<Self> {
        Self::new(versors.into_iter().map(|v| Arc::new(v) as Arc<dyn MultivectorMap>).collect())
    }
    pub fn maps(&self) -> &[Arc<dyn MultivectorMap>] {
        &self.maps
    }
    pub fn len(&self) -> usize {
        self.maps.len()
    }
    /// Always false: a sequence has at least one map.
    pub fn is_empty(&self) -> bool {
        self.maps.is_empty()
    }
    /// `x` and its image after each map.
    pub fn intermediate(&self, x: &Multivector) -> Result<Vec<Multivector>> {
        let mut out = vec![x.clone()];
        for m in &self.maps {
            out.push(m.apply(&out[out.len() - 1])?);
        }
        Ok(out)
    }
    /// The single versor of a sequence of versors or rotors.
    pub fn to_versor(&self) -> Result<Versor> {
        match self.versor() {
            Some(v) => Ok(v),
            None => value_err("the sequence has maps that are not versors"),
        }
    }
}

impl MultivectorMap for MapSequence {
    fn algebra(&self) -> &GeometricAlgebra {
        self.maps[0].algebra()
    }
    fn apply(&self, x: &Multivector) -> Result<Multivector> {
        self.maps.iter().try_fold(x.clone(), |x, m| m.apply(&x))
    }
    fn versor(&self) -> Option<Versor> {
        let versors = self.maps.iter().map(|m| m.versor()).collect::<Option<Vec<_>>>()?;
        let product = self.algebra().geometric_product(versors.iter().rev().map(|v| &v.multivector)).ok()?;
        let kind = versors.iter().map(|v| v.kind).min()?;
        Versor::with_kind(&product, kind).ok()
    }
}

/// The three kinds of versors, from the most general to the most special one.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum VersorKind {
    /// Any product V of invertible vectors, acting by the twisted sandwich `x -> V x̂ V⁻¹`.
    Versor,
    /// An even versor S acting by `x -> S x ~S`: a rotation times the scaling factor `S ~S`.
    ScalingRotor,
    /// An even versor R with `R ~R = 1`, acting by `x -> R x ~R`.
    Rotor,
}

/// A product V of invertible vectors, acting by a sandwich product (Python `Versor`, `ScalingRotor` and `Rotor`).
///
/// A single vector v gives `-v x v⁻¹`, the reflection in the hyperplane orthogonal to v. The rotor factories that take
/// vectors or angles use Euclidean lengths and angles. [`rotor_from_bivector`](Self::rotor_from_bivector) uses the metric
/// of the algebra.
#[derive(Debug, Clone)]
pub struct Versor {
    multivector: Multivector,
    inverse: Multivector,
    kind: VersorKind,
}

/// `A x B` without the grades that x does not have. A versor maps grade k to grade k; other grades hold only rounding
/// errors.
fn sandwich(left: &Multivector, x: &Multivector, right: &Multivector) -> Result<Multivector> {
    let grades = x.grades(0.0);
    Ok(left.gp(x)?.gp(right)?.part(|b, _| grades.contains(&basis::grade_of(b))))
}

impl Versor {
    /// A versor of the general kind.
    pub fn new(multivector: &Multivector) -> Result<Self> {
        Self::with_kind(multivector, VersorKind::Versor)
    }
    /// A versor of the given kind. The multivector is not checked; see [`is_valid`](Self::is_valid).
    pub fn with_kind(multivector: &Multivector, kind: VersorKind) -> Result<Self> {
        let inverse = if kind == VersorKind::Rotor { multivector.reverse() } else { multivector.versor_inverse()? };
        Ok(Versor { multivector: multivector.clone(), inverse, kind })
    }
    /// The multivector R as a rotor, which must satisfy `R ~R = 1`.
    pub fn rotor(multivector: &Multivector) -> Result<Self> {
        Self::with_kind(multivector, VersorKind::Rotor)
    }
    /// The multivector S as a scaling rotor.
    pub fn scaling_rotor(multivector: &Multivector) -> Result<Self> {
        Self::with_kind(multivector, VersorKind::ScalingRotor)
    }
    /// `v_1 v_2 ... v_k`; the reflection of the last vector acts first.
    pub fn from_vectors(vectors: &[Multivector]) -> Result<Self> {
        match vectors.first() {
            Some(first) => Self::new(&first.algebra().geometric_product(vectors)?),
            None => value_err("a versor needs at least one vector; use Versor::identity_rotor for the identity"),
        }
    }
    /// A versor of an orthogonal map given by its matrix, for an orthonormal metric (diagonal 1, -1, 0). It is a rotor if
    /// the map is a proper rotation.
    pub fn from_matrix(algebra: impl Into<GeometricAlgebra>, matrix: &Mat) -> Result<Self> {
        let algebra = algebra.into();
        let g = algebra.metric_matrix(Some(matrix.nrows()))?;
        if (0..g.nrows()).any(|i| (0..g.ncols()).any(|j| i != j && g[(i, j)] != 0.0)) {
            return value_err("the basis of the algebra is not orthonormal");
        }
        let similitude = Space::canonical(g.diagonal().as_slice())?.similitude_from_isometry_matrix(matrix, 1.0)?;
        let normals = similitude.reflection_vectors_matrix();
        let v = algebra.geometric_product(&algebra.vectors(normals)?)?;
        let is_rotor = normals.ncols() % 2 == 0 && v.norm_squared() > 0.0;
        Self::with_kind(&v, if is_rotor { VersorKind::Rotor } else { VersorKind::Versor })
    }
    /// The rotor 1.
    pub fn identity_rotor(algebra: impl Into<GeometricAlgebra>) -> Self {
        let one = algebra.into().scalar(1.0);
        Versor { multivector: one.clone(), inverse: one, kind: VersorKind::Rotor }
    }

    /// `exp(B/2)`: the isometry generated by B, the same map as `space.similitude_from_bivector(B)`.
    pub fn rotor_from_bivector(bivector: &Multivector) -> Result<Self> {
        if !bivector.is_k_vector(2) {
            return value_err("a rotor is the exponential of a grade-2 multivector");
        }
        Self::rotor(&bivector.times(0.5).exp()?)
    }
    /// `cos(θ/2) + sin(θ/2) P` with the 2-blade `plane` scaled to a unit blade P. For `P = v ∧ u` it turns u towards v by
    /// θ.
    pub fn rotor_from_angle(angle: f64, plane: &Multivector) -> Result<Self> {
        let (sin, cos) = (0.5 * angle).sin_cos();
        Self::rotor(&plane.enormalized()?.times(sin).add_scalar(cos))
    }
    /// `cos(θ/2) + sin(θ/2) e_i e_j`, which maps `e_i` to `cos θ e_i - sin θ e_j`.
    pub fn givens_rotor(algebra: impl Into<GeometricAlgebra>, i: usize, j: usize, angle: f64) -> Result<Self> {
        Self::rotor_from_angle(angle, &algebra.into().blade_term(&[i, j], 1.0)?)
    }
    /// Takes the direction of `source` to that of `target` in their plane.
    ///
    /// For opposite vectors the plane is not determined. The normal is then chosen orthogonal to `source` and to the
    /// `fixed` vectors, which must be orthonormal and orthogonal to `source`.
    pub fn rotor_from_two_vectors(source: &Multivector, target: &Multivector, fixed: &[Multivector]) -> Result<Self> {
        let (cos_half, sin_half, plane) = rotation_half_angle_and_plane(source, target, fixed)?;
        Self::rotor(&plane.times(sin_half).add_scalar(cos_half))
    }
    /// One rotor per vector that together take an orthonormal frame to another one.
    pub fn rotors_from_frames(source: &[Multivector], target: &[Multivector]) -> Result<MapSequence> {
        if source.len() != target.len() || source.is_empty() {
            return value_err("the frames must have the same positive number of vectors");
        }
        let mut vectors = source.to_vec();
        let mut rotors = vec![];
        for i in 0..target.len() {
            let r = Self::rotor_from_two_vectors(&vectors[i], &target[i], &target[..i])?;
            vectors = vectors.iter().map(|v| r.apply(v)).collect::<Result<_>>()?;
            rotors.push(r);
        }
        MapSequence::from_versors(rotors)
    }
    /// The scaling rotor that takes the direction of `source` to that of `target` in their plane (Euclidean angles). By
    /// default the scaling factor is `|target| / |source|`, so that `source` maps to `target`.
    pub fn scaling_rotor_from_two_vectors(source: &Multivector, target: &Multivector, scaling_factor: Option<f64>) -> Result<Self> {
        let f = scaling_factor.unwrap_or_else(|| target.enorm() / source.enorm());
        if !(f > 0.0) {
            return value_err("the scaling factor of a rotor must be positive");
        }
        Self::rotor_from_two_vectors(source, target, &[])?.with_scaling(f)
    }

    pub fn multivector(&self) -> &Multivector {
        &self.multivector
    }
    pub fn kind(&self) -> VersorKind {
        self.kind
    }
    /// The versor of the inverse map.
    pub fn inverse(&self) -> Self {
        Versor { multivector: self.inverse.clone(), inverse: self.multivector.clone(), kind: self.kind }
    }
    /// `V ~V`.
    pub fn scaling_factor(&self) -> f64 {
        self.multivector.norm_squared()
    }
    /// The scaling rotor `sqrt(factor) V`.
    pub fn with_scaling(&self, factor: f64) -> Result<Self> {
        Self::scaling_rotor(&self.multivector.times(factor.sqrt()))
    }
    /// The rotor without the scaling.
    pub fn without_scaling(&self) -> Result<Self> {
        let f = self.scaling_factor();
        if !(f > 0.0) {
            return value_err("S ~S is not positive");
        }
        Self::rotor(&self.multivector.divide(f.sqrt()))
    }
    /// `(θ, P)` of a simple rotor `cos(θ/2) + sin(θ/2) P`, with θ in [0, 2π).
    pub fn angle_and_plane(&self) -> (f64, Multivector) {
        let p = self.multivector.grade(2);
        let s = p.enorm();
        (2.0 * s.atan2(self.multivector.scalar_part()), if s > 0.0 { p.divide(s) } else { p })
    }
    /// True if the multivector satisfies the defining property of its kind.
    pub fn is_valid(&self, tolerance: f64) -> bool {
        let m = &self.multivector;
        match self.kind {
            VersorKind::Versor => m.is_versor(tolerance),
            VersorKind::ScalingRotor => m.is_even() && m.is_versor(tolerance),
            VersorKind::Rotor => m.is_even() && m.gp(&m.reverse()).is_ok_and(|p| p.add_scalar(-1.0).is_near_zero(tolerance)),
        }
    }
}

impl MultivectorMap for Versor {
    fn algebra(&self) -> &GeometricAlgebra {
        self.multivector.algebra()
    }
    fn apply(&self, x: &Multivector) -> Result<Multivector> {
        match self.kind {
            VersorKind::Versor if self.multivector.is_odd() => sandwich(&self.multivector, &x.grade_involution(), &self.inverse),
            VersorKind::Versor | VersorKind::Rotor => sandwich(&self.multivector, x, &self.inverse),
            VersorKind::ScalingRotor => sandwich(&self.multivector, x, &self.multivector.reverse()),
        }
    }
    fn versor(&self) -> Option<Versor> {
        Some(self.clone())
    }
}

/// `x -> v x v⁻¹`, the reflection in the line of a vector v. Note the sign difference with `Versor::new(v)`, which
/// reflects in the hyperplane orthogonal to v.
pub struct Reflector {
    vector: Multivector,
    inverse: Multivector,
}
impl Reflector {
    pub fn new(vector: &Multivector) -> Result<Self> {
        if !vector.is_k_vector(1) {
            return value_err("a reflector needs a vector");
        }
        Ok(Reflector { vector: vector.clone(), inverse: vector.versor_inverse()? })
    }
    pub fn vector(&self) -> &Multivector {
        &self.vector
    }
}
impl MultivectorMap for Reflector {
    fn algebra(&self) -> &GeometricAlgebra {
        self.vector.algebra()
    }
    fn apply(&self, x: &Multivector) -> Result<Multivector> {
        sandwich(&self.vector, x, &self.inverse)
    }
}

/// The orthogonal projection `x -> (x ⌋ A⁻¹) ⌋ A` on a non-null blade A.
pub struct Projector {
    blade: Multivector,
    inverse: Multivector,
}
impl Projector {
    pub fn new(blade: &Multivector) -> Result<Self> {
        Ok(Projector { blade: blade.clone(), inverse: blade.versor_inverse()? })
    }
    pub fn blade(&self) -> &Multivector {
        &self.blade
    }
}
impl MultivectorMap for Projector {
    fn algebra(&self) -> &GeometricAlgebra {
        self.blade.algebra()
    }
    fn apply(&self, x: &Multivector) -> Result<Multivector> {
        x.lcp(&self.inverse)?.lcp(&self.blade)
    }
}

/// `x - (x · u) u` in the Euclidean metric, for a unit vector u.
fn reject_from(x: &Multivector, u: &Multivector) -> Result<Multivector> {
    x.sub(&u.times(x.esp(u)?))
}

/// A unit vector orthogonal to the given orthonormal vectors (Euclidean metric).
pub fn euclidean_unit_normal(vectors: &[Multivector]) -> Result<Multivector> {
    let Some(first) = vectors.first() else { return value_err("at least one vector is required") };
    let algebra = first.algebra();
    let n = vectors.iter().map(|v| v.span_dimension()).max().unwrap_or(0);
    let weight = |k: usize| U::neumaier_sum(&vectors.iter().map(|v| v.get(&[k]).powi(2)).collect::<Vec<_>>());
    let (mut k, mut least) = (0, f64::INFINITY);
    for i in 0..algebra.dimension().unwrap_or(n) {
        let w = weight(i);
        if w < least {
            (k, least) = (i, w);
        }
    }
    if least > 1.0 - 1.0 / (2 * n + 2) as f64 {
        if algebra.dimension().is_some() {
            return value_err("the vectors span the whole space, so they have no normal");
        }
        k = n;
    }
    let mut normal = algebra.vector_term(k, 1.0)?;
    for _ in 0..2 {
        for v in vectors {
            normal = reject_from(&normal, v)?;
        }
    }
    normal.enormalized()
}

/// `(cos θ/2, sin θ/2, P)` of the rotation from the direction of `source` to that of `target`.
///
/// The angle comes from atan2, so it is accurate for nearly parallel and nearly opposite vectors.
pub fn rotation_half_angle_and_plane(source: &Multivector, target: &Multivector, fixed: &[Multivector]) -> Result<(f64, f64, Multivector)> {
    let (a, b) = (source.enorm(), target.enorm());
    if !(a > 0.0 && b > 0.0 && a.is_finite() && b.is_finite()) {
        return value_err("the source and target vectors must be finite and non-zero");
    }
    let (u, v) = (source.divide(a), target.divide(b));
    let c = v.esp(&u)?;
    let mut normal = if c < 0.0 { v.add(&u)? } else { v.sub(&u)? };
    for _ in 0..2 {
        normal = reject_from(&normal, &u)?;
    }
    let size = normal.enorm();
    if size > 0.0 {
        normal = reject_from(&normal.divide(size), &u)?.enormalized()?;
    } else if c > 0.0 {
        return Ok((1.0, 0.0, source.algebra().zero()));
    } else {
        let mut others = vec![u.clone()];
        others.extend_from_slice(fixed);
        normal = euclidean_unit_normal(&others)?;
    }
    let half = 0.5 * v.esp(&normal)?.atan2(c);
    Ok((half.cos(), half.sin(), normal.op(&u)?))
}

/// `f = Q ∘ R` with a versor Q of reflections and an upper triangular R with a non-negative diagonal.
///
/// Q is `None` when no reflection is needed. The reflections are Euclidean.
pub fn householder_qr(outermorphism: &Outermorphism, n: Option<usize>) -> Result<(Option<Versor>, Outermorphism)> {
    let mut r = outermorphism.to_matrix(n)?;
    let algebra = &outermorphism.algebra;
    let (rows, cols) = r.shape();
    let mut normals = vec![];
    for i in 0..rows.min(cols) {
        let mut x = r.view((i, i), (rows - i, 1)).column(0).into_owned();
        let rest = x.rows(1, rows - i - 1).norm();
        let size = x[0].hypot(rest);
        // x[0] - |x| without cancellation
        x[0] = if x[0] > 0.0 { -rest * (rest / (x[0] + size)) } else { x[0] - size };
        let length = x.norm();
        if length > 0.0 {
            let mut u = Vector::zeros(rows);
            u.rows_mut(i, rows - i).copy_from(&(x / length));
            let overlap = r.transpose() * &u;
            r -= mat::outer(&u, &overlap) * 2.0;
            normals.push(algebra.vector(u.as_slice())?);
        }
        r[(i, i)] = size;
        r.view_mut((i + 1, i), (rows - i - 1, 1)).fill(0.0);
    }
    let versor = if normals.is_empty() { None } else { Some(Versor::from_vectors(&normals)?) };
    Ok((versor, Outermorphism::new(algebra, &r)))
}
