//! Generators of linear flows, extended to blades and multivectors (port of `outermorphisms/derivation.py`).
use super::outermorphism::{binomial, index_sets, same_metric, Outermorphism, MAX_COMPOUND_ENTRIES};
use crate::algebra::basis::Blade;
use crate::algebra::convert::check_metric;
use crate::algebra::{GeometricAlgebra, Multivector};
use crate::calculus::spaces::SubspaceTangent;
use crate::error::{value_err, Result};
use crate::kernels::linalg::{eigenvalues, matrix_exponential};
use crate::mat::{self, Mat, Vector};
use crate::{Bivector, Space, Subspace};

/// The terms of the derivation of a basis blade: pairs of a basis blade and its coefficient.
fn replacements(blade: Blade, matrix: &Mat) -> Vec<(Blade, f64)> {
    let (n, mut terms) = (matrix.nrows(), vec![]);
    for j in (0..n).filter(|j| blade >> j & 1 == 1) {
        // The vector j is replaced by its image. The parts of the image along the other vectors of the blade vanish.
        let rest = blade ^ (1 << j);
        for i in (0..n).filter(|i| rest >> i & 1 == 0 && matrix[(*i, j)] != 0.0) {
            let between = rest & ((1 << i.max(j)) - 1) & !((1 << i.min(j)) - 1);
            terms.push((rest | (1 << i), if between.count_ones() % 2 == 1 { -1.0 } else { 1.0 } * matrix[(i, j)]));
        }
    }
    terms
}

/// The extension `D(a ∧ b) = D(a) ∧ b + a ∧ D(b)` of a linear operator `x ↦ D x`.
///
/// It is the velocity of a flow: if vectors move by `x' = D x`, every blade, bivector and multivector X moves by `X' = D(X)`, and
/// [`exp(t)`](Self::exp) is the operator that moves them by the time t. The object cannot be changed.
///
/// ```
/// use nuga::{mat::from_row_slice, OuterDerivation, Space};
/// // A flow that shears the plane while it shrinks it
/// let flow = OuterDerivation::from_matrix(&Space::euclidean(2)?, &from_row_slice(2, 2, &[-0.1, 1.0, 0.0, -0.1]))?;
/// let later = flow.exp(3.0)?;
/// assert!((later.determinant()? - (3.0 * flow.trace()?).exp()).abs() < 1e-14);
/// # Ok::<(), nuga::NugaError>(())
/// ```
#[derive(Debug, Clone)]
pub struct OuterDerivation(Outermorphism);

impl OuterDerivation {
    /// The derivation with a given matrix D.
    pub fn from_matrix(space: &Space, matrix: &Mat) -> Result<Self> {
        Ok(Self(Outermorphism::operator(space, matrix.clone(), None)?))
    }
    /// The derivation `x ↦ B·x` of a bivector. Its flow is the rotation `exp(t B)`.
    pub fn from_bivector(bivector: &Bivector) -> Result<Self> {
        Ok(Self(Outermorphism::from_bivector(bivector)?))
    }
    pub fn space(&self) -> &Space {
        self.0.input_space()
    }
    /// The matrix D.
    pub fn matrix(&self) -> &Mat {
        self.0.matrix()
    }
    /// The outermorphism of the same operator. It has the same effect on vectors but not on other objects.
    pub fn to_outermorphism(&self) -> Outermorphism {
        self.0.clone()
    }
    fn check(&self, space: &Space) -> Result<()> {
        if !same_metric(self.space(), space) {
            return value_err("The object must belong to the space of the derivation.");
        }
        Ok(())
    }

    // --------------------------------------------------------------------------------------------- maps of objects

    /// `D x`.
    pub fn map_vector(&self, vector: &Vector) -> Result<Vector> {
        self.0.map_vector(vector)
    }
    /// The bivector with the coefficients `D C + C Dᵀ`.
    pub fn map_bivector(&self, bivector: &Bivector) -> Result<Bivector> {
        self.check(bivector.base_space())?;
        let x = self.matrix() * bivector.coefficients_matrix();
        self.space().bivector_from_coefficients_matrix(&(&x - x.transpose()))
    }
    /// The derivation of a multivector of `GeometricAlgebra::from_space(space)`.
    pub fn map_multivector(&self, multivector: &Multivector) -> Result<Multivector> {
        check_metric(multivector, self.space())?;
        let terms = multivector.terms().iter().flat_map(|(blade, value)| replacements(*blade, self.matrix()).into_iter().map(move |(b, c)| (b, c * value)));
        GeometricAlgebra::from_space(self.space()).multivector_from_terms(terms)
    }
    /// A blade with its rate `D(B)`, as a tangent with one direction.
    ///
    /// The derivation of a blade is not a blade in general, so the rate consists of the relative rate of the weight and the motion of the basis.
    pub fn rate_of(&self, subspace: &Subspace) -> Result<SubspaceTangent> {
        self.check(subspace.base_space())?;
        let q = subspace.basis_matrix();
        let x = self.matrix() * q;
        let inside = q.transpose() * &x;
        SubspaceTangent::new(subspace, vec![inside.trace()], vec![x - q * inside])
    }

    // -------------------------------------------------------------------------------------------------- operations

    /// The flow `exp(t D)`, which moves every object by the time t.
    pub fn exp(&self, time: f64) -> Result<Outermorphism> {
        let d = self.matrix() * time;
        Outermorphism::operator(self.space(), matrix_exponential(&d)?, Some(matrix_exponential(&-d)?))
    }
    /// The flow from the time `start` to `end` of a derivation that depends on the time: the map Φ with `X(end) = Φ(X(start))` for `X' = D(t)(X)`.
    ///
    /// Each step uses the Magnus expansion of fourth order: D at two times and one commutator. The error falls as `steps⁻⁴`. If all D(t) generate
    /// isometries, the result is an isometry for any number of steps.
    pub fn magnus_exp(derivation: impl Fn(f64) -> Result<Self>, start: f64, end: f64, steps: usize) -> Result<Outermorphism> {
        if steps == 0 {
            return value_err("Expected at least one step.");
        }
        let times: Vec<f64> = (0..=steps).map(|i| if i == steps { end } else { start + (end - start) * i as f64 / steps as f64 }).collect();
        Self::magnus(derivation, &times)
    }
    /// [`magnus_exp`](Self::magnus_exp) from the first to the last of the given times, for a derivation that is known at these times.
    ///
    /// Between the samples it is a cubic polynomial through the four nearest ones, so the error falls with the fourth power of their distance. The
    /// times must increase.
    pub fn magnus_exp_of_samples(times: &[f64], derivations: &[Self]) -> Result<Outermorphism> {
        let n = times.len();
        if n < 2 || derivations.len() != n || !times.windows(2).all(|t| t[0] < t[1]) {
            return value_err("Expected at least two samples with increasing times.");
        }
        derivations.iter().try_for_each(|d| derivations[0].check(d.space()))?;
        let interpolated = |time: f64| {
            let count = n.min(4);
            let interval = times.partition_point(|t| *t < time).saturating_sub(1).min(n - 2);
            let first = interval.saturating_sub(1).min(n - count);
            let nodes = first..first + count;
            let mut matrix = Mat::zeros(derivations[0].matrix().nrows(), derivations[0].matrix().ncols());
            for i in nodes.clone() {
                let factor: f64 = nodes.clone().filter(|j| *j != i).map(|j| (time - times[j]) / (times[i] - times[j])).product();
                matrix += derivations[i].matrix() * factor;
            }
            Self::from_matrix(derivations[0].space(), &matrix)
        };
        Self::magnus(interpolated, times)
    }
    fn magnus(derivation: impl Fn(f64) -> Result<Self>, times: &[f64]) -> Result<Outermorphism> {
        let mut result: Option<Outermorphism> = None;
        for t in times.windows(2) {
            let (h, middle, root) = (t[1] - t[0], 0.5 * (t[0] + t[1]), 3.0f64.sqrt());
            let (first, second) = (derivation(middle - h * root / 6.0)?, derivation(middle + h * root / 6.0)?);
            let (a, b) = (first.matrix(), second.matrix());
            let step = Self::from_matrix(first.space(), &((a + b) * (0.5 * h) + (b * a - a * b) * (root / 12.0 * h * h)))?.exp(1.0)?;
            result = Some(match result {
                None => step,
                Some(before) => step.compose(&before)?,
            });
        }
        result.map_or_else(|| value_err("Expected at least one step."), Ok)
    }
    /// The derivation `D E - E D`.
    pub fn commutator(&self, other: &Self) -> Result<Self> {
        self.check(other.space())?;
        let (d, e) = (self.matrix(), other.matrix());
        Self::from_matrix(self.space(), &(d * e - e * d))
    }
    pub fn add(&self, other: &Self) -> Result<Self> {
        self.check(other.space())?;
        Self::from_matrix(self.space(), &(self.matrix() + other.matrix()))
    }
    pub fn sub(&self, other: &Self) -> Result<Self> {
        self.add(&other.negative()?)
    }
    pub fn negative(&self) -> Result<Self> {
        self.times(-1.0)
    }
    pub fn times(&self, factor: f64) -> Result<Self> {
        Self::from_matrix(self.space(), &(self.matrix() * factor))
    }
    pub fn divide(&self, factor: f64) -> Result<Self> {
        Self::from_matrix(self.space(), &(self.matrix() / factor))
    }

    // -------------------------------------------------------------------------------------------------- properties

    /// The relative rate of the volume, `D(I) = tr(D) I`.
    pub fn trace(&self) -> Result<f64> {
        self.0.trace()
    }
    /// The self-adjoint part, which changes lengths and angles (the rate of strain). The metric must not be degenerate.
    pub fn symmetric_part(&self) -> Result<Self> {
        Ok(Self(self.0.symmetric_part()?))
    }
    /// The bivector of the skew-adjoint part, which is the angular velocity. The metric must not be degenerate.
    pub fn skew_bivector(&self) -> Result<Bivector> {
        self.0.skew_bivector()
    }
    /// True if the flow keeps all inner products.
    pub fn generates_isometries(&self) -> bool {
        self.0.is_skew_adjoint()
    }
    /// The matrix of the derivation on k-vectors. The basis blades are in the order of ascending bit masks.
    pub fn compound_matrix(&self, grade: usize) -> Result<Mat> {
        let n = self.matrix().nrows();
        if binomial(n, grade).powi(2) > MAX_COMPOUND_ENTRIES {
            return value_err("The compound matrix is too large.");
        }
        let blades: Vec<Blade> = index_sets(n, grade).iter().map(|c| c.iter().map(|i| 1 << i).sum()).collect();
        let mut result = Mat::zeros(blades.len(), blades.len());
        for (column, blade) in blades.iter().enumerate() {
            for (image, factor) in replacements(*blade, self.matrix()) {
                // The basis blades are sorted, and the image has the same grade.
                result[(blades.partition_point(|b| *b < image), column)] += factor;
            }
        }
        Ok(result)
    }
}

pub(super) fn principal_logarithm(f: &Outermorphism) -> Result<Mat> {
    let a = f.matrix();
    if !f.is_invertible() {
        return value_err("The map is singular, so it has no logarithm.");
    }
    let one = mat::eye(a.nrows());
    // Rounding errors split a double eigenvalue into a pair with a distance of about the root of the precision.
    if eigenvalues(a)?.iter().any(|(re, im)| *re <= 0.0 && im.abs() <= 1e-7 * re.hypot(*im)) {
        if let Some(similitude) = f.try_to_similitude() {
            if let Ok(rotation) = similitude.get_logarithm_matrix() {
                return Ok(rotation + one * similitude.scaling_factor().ln());
            }
        }
        return value_err("The map has a negative eigenvalue, so it has no principal logarithm.");
    }
    let size = mat::max_abs(a);
    let result = mat::logm(&(a / size)).and_then(|x| {
        // The many square roots add rounding errors. This step removes most of them, because exp(-X/2) A exp(-X/2) is then near the identity.
        let back = matrix_exponential(&(&x * -0.5))?;
        Ok(&x + (&back * (a / size) * back - &one) + &one * size.ln())
    });
    let result = result.ok().filter(mat::all_finite);
    let is_accurate = |x: &Mat| matrix_exponential(x).is_ok_and(|e| (e - a).norm() <= 1e-6 * a.norm());
    match result.filter(is_accurate) {
        Some(result) => Ok(result),
        None => value_err("The logarithm of the map is not accurate, because the map is nearly singular or has a nearly negative eigenvalue."),
    }
}
