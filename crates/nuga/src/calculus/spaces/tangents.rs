//! Vectors, bivectors, blades and similitudes of the quadratic spaces together with their first derivatives (port of
//! `calculus/spaces/tangents.py`).
//!
//! A tangent holds an object of the library and its rates along one or more directions. Its methods have the names of the methods
//! of the library objects. The value always comes from the library, and the rates follow from exact rules. Arguments that are plain
//! library objects, vectors or numbers count as constants.
use super::super::scalar_jet::ScalarJet;
use super::geodesics::{distance_rates, karcher_mean_rates, slerp_rates};
use super::matrix_functions::{adjugate_and_determinant, exponential_rates, logarithm_derivative, logarithm_rates, skew_part, trace_of_product};
use super::rates::{complement_basis, QuadraticSimilitudeRate, QuadraticSubspaceRate};
use crate::error::{value_err, Result};
use crate::kernels::utils::reverse_is_negative_of_grade;
use crate::mat::{self, Mat, Vector};
use crate::{Bivector, Similitude, Space, Subspace};

/// A residual above this fraction of its terms means that the rates break a condition that the operation needs.
const COMPATIBILITY: f64 = 1e-8;

/// A constant number, or one with rates.
pub trait ScalarLike {
    fn value_and_rates(&self, count: usize) -> Result<(f64, Vec<f64>)>;
}
impl ScalarLike for f64 {
    fn value_and_rates(&self, count: usize) -> Result<(f64, Vec<f64>)> {
        Ok((*self, vec![0.0; count]))
    }
}
impl ScalarLike for ScalarJet {
    fn value_and_rates(&self, count: usize) -> Result<(f64, Vec<f64>)> {
        if self.coefficients().len() != count + 1 {
            return value_err("the scalar has rates for a different number of directions");
        }
        Ok((self.value(), self.coefficients()[1..].to_vec()))
    }
}
impl<S: ScalarLike> ScalarLike for &S {
    fn value_and_rates(&self, count: usize) -> Result<(f64, Vec<f64>)> {
        (*self).value_and_rates(count)
    }
}

/// An object that can be used where a tangent is expected: the tangent itself, or a library object, which counts as a constant.
pub trait IntoTangent<T> {
    fn into_tangent(self, space: &Space, count: usize) -> Result<T>;
}
macro_rules! into_tangent {
    ($tangent:ident, $object:ident, |$space:ident, $x:ident, $count:ident| $constant:expr) => {
        impl IntoTangent<$tangent> for &$tangent {
            fn into_tangent(self, space: &Space, count: usize) -> Result<$tangent> {
                if self.count() != count {
                    return value_err("the operands have rates for different numbers of directions");
                }
                if !self.space().is_same_metric(space) {
                    return value_err("the operands belong to spaces with different metrics");
                }
                Ok(self.clone())
            }
        }
        impl IntoTangent<$tangent> for $tangent {
            fn into_tangent(self, space: &Space, count: usize) -> Result<$tangent> {
                (&self).into_tangent(space, count)
            }
        }
        impl IntoTangent<$tangent> for &$object {
            fn into_tangent(self, $space: &Space, $count: usize) -> Result<$tangent> {
                let $x = self;
                $constant
            }
        }
    };
}
into_tangent!(VectorTangent, Vector, |space, x, count| VectorTangent::new(space, x.clone(), Mat::zeros(count, x.len())));
into_tangent!(BivectorTangent, Bivector, |_space, x, count| BivectorTangent::new(x, vec![Mat::zeros(x.dimensions(), x.dimensions()); count]));
into_tangent!(SubspaceTangent, Subspace, |_space, x, count| Ok(SubspaceTangent::constant(x, count)));
into_tangent!(SimilitudeTangent, Similitude, |_space, x, count| {
    let n = x.space_dimensions();
    SimilitudeTangent::new(x, vec![0.0; count], vec![Mat::zeros(n, n); count])
});

fn sum(a: &[f64], b: &[f64]) -> Vec<f64> {
    a.iter().zip(b).map(|(x, y)| x + y).collect()
}
fn wedge(a: &Vector, b: &Vector) -> Mat {
    a * b.transpose() - b * a.transpose()
}
fn row(m: &Mat, i: usize) -> Vector {
    m.row(i).transpose()
}

// ------------------------------------------------------------------------------------------------------------- vectors

/// A vector of a quadratic space and its rates, one row for each direction.
#[derive(Clone, Debug)]
pub struct VectorTangent {
    space: Space,
    value: Vector,
    rates: Mat,
}
impl VectorTangent {
    pub fn new(space: &Space, value: Vector, rates: Mat) -> Result<Self> {
        if value.len() != space.dimensions() || rates.ncols() != space.dimensions() {
            return value_err("a vector and each of its rates need one entry per dimension");
        }
        Ok(Self { space: space.clone(), value, rates })
    }
    /// A vector from its components.
    pub fn from_components(space: &Space, components: &[ScalarJet]) -> Result<Self> {
        let p = components.first().map_or(1, |c| c.coefficients().len() - 1);
        let mut rates = Mat::zeros(p, components.len());
        for (i, c) in components.iter().enumerate() {
            rates.set_column(i, &Vector::from_vec(c.value_and_rates(p)?.1));
        }
        Self::new(space, Vector::from_iterator(components.len(), components.iter().map(ScalarJet::value)), rates)
    }
    pub fn space(&self) -> &Space {
        &self.space
    }
    pub fn value(&self) -> &Vector {
        &self.value
    }
    pub fn rates(&self) -> &Mat {
        &self.rates
    }
    /// The number of directions.
    pub fn count(&self) -> usize {
        self.rates.nrows()
    }
    /// The rate along direction k, counted from 1.
    pub fn derivative(&self, k: usize) -> Vector {
        row(&self.rates, k - 1)
    }
    /// Component i, counted from 0.
    pub fn get(&self, i: usize) -> ScalarJet {
        ScalarJet::from_rates(self.value[i], self.rates.column(i).as_slice())
    }
    pub fn components(&self) -> Vec<ScalarJet> {
        (0..self.value.len()).map(|i| self.get(i)).collect()
    }
    /// Some of the components as a vector of another space.
    pub(crate) fn part(&self, space: &Space, entries: std::ops::Range<usize>) -> Result<Self> {
        let value = self.value.rows(entries.start, entries.len()).into_owned();
        Self::new(space, value, self.rates.columns(entries.start, entries.len()).into_owned())
    }
    fn lift(&self, x: impl IntoTangent<Self>) -> Result<Self> {
        x.into_tangent(&self.space, self.count())
    }
    fn with(&self, value: Vector, rates: Mat) -> Self {
        Self { space: self.space.clone(), value, rates }
    }
    pub fn add(&self, other: impl IntoTangent<Self>) -> Result<Self> {
        let o = self.lift(other)?;
        Ok(self.with(&self.value + o.value, &self.rates + o.rates))
    }
    pub fn sub(&self, other: impl IntoTangent<Self>) -> Result<Self> {
        self.add(self.lift(other)?.negative())
    }
    pub fn negative(&self) -> Self {
        self.with(-&self.value, -&self.rates)
    }
    pub fn times(&self, s: impl ScalarLike) -> Result<Self> {
        let (v, d) = s.value_and_rates(self.count())?;
        Ok(self.with(&self.value * v, &self.rates * v + Vector::from_vec(d) * self.value.transpose()))
    }
    pub fn divide(&self, s: impl ScalarLike) -> Result<Self> {
        self.times(reciprocal(s, self.count())?)
    }
    /// `A x` for a constant matrix. A rectangular matrix maps to another Euclidean space.
    pub fn map_using(&self, a: &Mat) -> Result<Self> {
        let space = if a.nrows() != self.space.dimensions() && self.space.is_euclidean() { Space::euclidean(a.nrows())? } else { self.space.clone() };
        Self::new(&space, a * &self.value, &self.rates * a.transpose())
    }
    /// The metric inner product.
    pub fn inner_product(&self, other: impl IntoTangent<Self>) -> Result<ScalarJet> {
        let o = self.lift(other)?;
        let (ma, mb) = (self.space.get_metric_weighted_vector(&self.value), self.space.get_metric_weighted_vector(&o.value));
        Ok(ScalarJet::from_rates(self.space.inner_product(&self.value, &o.value)?, (&self.rates * mb + o.rates * ma).as_slice()))
    }
    pub fn norm_squared(&self) -> Result<ScalarJet> {
        let mv = self.space.get_metric_weighted_vector(&self.value);
        Ok(ScalarJet::from_rates(self.space.norm_squared(&self.value)?, (&self.rates * mv * 2.0).as_slice()))
    }
    /// `√|x·x|`.
    pub fn norm(&self) -> Result<ScalarJet> {
        Ok(self.norm_squared()?.abs().sqrt())
    }
    /// The Euclidean dot product of the components.
    pub fn dot(&self, other: impl IntoTangent<Self>) -> Result<ScalarJet> {
        let o = self.lift(other)?;
        Ok(ScalarJet::from_rates(self.value.dot(&o.value), (&self.rates * &o.value + &o.rates * &self.value).as_slice()))
    }
    /// The vector as a blade of grade 1.
    pub fn to_subspace(&self) -> Result<SubspaceTangent> {
        SubspaceTangent::from_vectors(std::slice::from_ref(self), 1.0)
    }
    /// `x ∧ y` as a bivector.
    pub fn outer_product(&self, other: impl IntoTangent<Self>) -> Result<BivectorTangent> {
        let o = self.lift(other)?;
        let rates = (0..self.count()).map(|p| wedge(&row(&self.rates, p), &o.value) + wedge(&self.value, &row(&o.rates, p))).collect();
        BivectorTangent::new(&self.space.bivector_from_outer_product(&self.value, &o.value)?, rates)
    }
}
fn reciprocal(s: impl ScalarLike, count: usize) -> Result<ScalarJet> {
    let (v, d) = s.value_and_rates(count)?;
    Ok(ScalarJet::from_rates(v, &d).recip())
}

// ----------------------------------------------------------------------------------------------------------- bivectors

/// A bivector of a quadratic space and the rates of its coefficient matrix.
#[derive(Clone, Debug)]
pub struct BivectorTangent {
    value: Bivector,
    rates: Vec<Mat>,
}
impl BivectorTangent {
    pub fn new(value: &Bivector, rates: Vec<Mat>) -> Result<Self> {
        let n = value.dimensions();
        if rates.iter().any(|r| r.shape() != (n, n)) {
            return value_err("each rate needs the shape of the coefficient matrix");
        }
        Ok(Self { value: value.clone(), rates: rates.iter().map(skew_part).collect() })
    }
    pub fn space(&self) -> &Space {
        self.value.base_space()
    }
    pub fn value(&self) -> &Bivector {
        &self.value
    }
    pub fn rates(&self) -> &[Mat] {
        &self.rates
    }
    /// The number of directions.
    pub fn count(&self) -> usize {
        self.rates.len()
    }
    /// The rate along direction k, counted from 1.
    pub fn derivative(&self, k: usize) -> Result<Bivector> {
        self.space().bivector(&self.rates[k - 1])
    }
    fn lift(&self, x: impl IntoTangent<Self>) -> Result<Self> {
        x.into_tangent(self.space(), self.count())
    }
    fn generator_rates(&self) -> Vec<Mat> {
        self.rates.iter().map(|r| r * self.space().metric_matrix()).collect()
    }
    /// The coefficient of `e_i ∧ e_j`.
    pub fn coefficient(&self, i: usize, j: usize) -> ScalarJet {
        ScalarJet::from_rates(self.value.coefficients_matrix()[(i, j)], &self.rates.iter().map(|r| r[(i, j)]).collect::<Vec<_>>())
    }
    pub fn add(&self, other: impl IntoTangent<Self>) -> Result<Self> {
        let o = self.lift(other)?;
        Self::new(&self.value.add(&o.value)?, self.rates.iter().zip(&o.rates).map(|(a, b)| a + b).collect())
    }
    pub fn subtract(&self, other: impl IntoTangent<Self>) -> Result<Self> {
        let o = self.lift(other)?;
        Self::new(&self.value.subtract(&o.value)?, self.rates.iter().zip(&o.rates).map(|(a, b)| a - b).collect())
    }
    pub fn negative(&self) -> Result<Self> {
        self.times(-1.0)
    }
    pub fn times(&self, s: impl ScalarLike) -> Result<Self> {
        let (v, d) = s.value_and_rates(self.count())?;
        Self::new(&self.value.times(v)?, self.rates.iter().zip(d).map(|(r, d)| r * v + self.value.coefficients_matrix() * d).collect())
    }
    pub fn divide(&self, s: impl ScalarLike) -> Result<Self> {
        self.times(reciprocal(s, self.count())?)
    }
    /// `A C Aᵀ` for a constant matrix.
    pub fn map_using(&self, a: &Mat) -> Result<Self> {
        Self::new(&self.value.map_using(a)?, self.rates.iter().map(|r| a * r * a.transpose()).collect())
    }
    pub fn map_using_similitude(&self, s: impl IntoTangent<SimilitudeTangent>) -> Result<Self> {
        s.into_tangent(self.space(), self.count())?.map_bivector(self)
    }
    /// The derivative of the library method with the same name.
    pub fn commutator(&self, other: impl IntoTangent<Self>) -> Result<Self> {
        let o = self.lift(other)?;
        let m = self.space().metric_matrix();
        let (a, b) = (self.value.coefficients_matrix(), o.value.coefficients_matrix());
        let rates = self.rates.iter().zip(&o.rates).map(|(da, db)| {
            let left = da * m * b + a * m * db;
            &left - left.transpose()
        });
        Self::new(&self.value.commutator(&o.value)?, rates.collect())
    }
    pub fn inner_product(&self, other: impl IntoTangent<Self>) -> Result<ScalarJet> {
        let o = self.lift(other)?;
        let (l1, l2) = (self.value.generator_matrix(), o.value.generator_matrix());
        let rates: Vec<f64> = self.generator_rates().iter().zip(o.generator_rates())
            .map(|(d1, d2)| -0.5 * (trace_of_product(d1, l2) + trace_of_product(l1, &d2))).collect();
        Ok(ScalarJet::from_rates(self.value.inner_product(&o.value)?, &rates))
    }
    pub fn norm_squared(&self) -> ScalarJet {
        let l = self.value.generator_matrix();
        let rates: Vec<f64> = self.generator_rates().iter().map(|d| -trace_of_product(l, d)).collect();
        ScalarJet::from_rates(self.value.norm_squared(), &rates)
    }
    pub fn magnitude(&self) -> ScalarJet {
        self.norm_squared().abs().sqrt()
    }
    /// `C M x`.
    pub fn apply_matrix(&self, vector: impl IntoTangent<VectorTangent>) -> Result<VectorTangent> {
        let x = vector.into_tangent(self.space(), self.count())?;
        let mut rates = &x.rates * self.value.generator_matrix().transpose();
        for (p, d) in self.generator_rates().iter().enumerate() {
            let turned = d * &x.value;
            for i in 0..turned.len() {
                rates[(p, i)] += turned[i];
            }
        }
        VectorTangent::new(self.space(), self.value.apply_matrix(&x.value)?, rates)
    }
    pub fn left_contraction_with_vector(&self, vector: impl IntoTangent<VectorTangent>) -> Result<VectorTangent> {
        Ok(self.apply_matrix(vector)?.negative())
    }
    pub fn right_contraction_with_vector(&self, vector: impl IntoTangent<VectorTangent>) -> Result<VectorTangent> {
        self.apply_matrix(vector)
    }
    /// The exponential, a similitude with scaling factor 1.
    pub fn exp(&self) -> Result<SimilitudeTangent> {
        let w = exponential_rates(self.value.generator_matrix(), &self.rates)?;
        SimilitudeTangent::new(&self.value.exp()?, vec![0.0; self.count()], w)
    }
    /// The similitude with the matrix `(1 + L)⁻¹ (1 - L)` of `get_cayley_transform_rotor`.
    pub fn cayley(&self) -> Result<SimilitudeTangent> {
        let value = self.space().similitude_from_isometry_matrix(&self.value.get_cayley_transform_rotor()?, 1.0)?;
        let z = mat::inv(&(mat::eye(self.value.dimensions()) + self.value.generator_matrix()))?;
        SimilitudeTangent::new(&value, vec![0.0; self.count()], self.rates.iter().map(|r| &z * r * z.transpose() * -2.0).collect())
    }
    /// The invariant planes of a bivector of a Euclidean space.
    ///
    /// A plane has a derivative only if its angular velocity differs from all others and from zero. If two are equal, every pair of
    /// planes in their sum is invariant, which is an error.
    pub fn get_invariant_subspaces(&self) -> Result<Vec<SubspaceTangent>> {
        if !(self.space().is_grassmann() || self.space().is_euclidean()) {
            return value_err("the derivatives of invariant planes are available in Euclidean spaces only");
        }
        self.plane_tangents(&self.value.get_invariant_subspaces()?)
    }
    pub(crate) fn plane_tangents(&self, planes: &[Subspace]) -> Result<Vec<SubspaceTangent>> {
        let size = planes.iter().fold(0.0f64, |m, b| m.max(b.weight().abs()));
        let turn = mat::from_row_slice(2, 2, &[0.0, 1.0, -1.0, 0.0]);
        let mut out = vec![];
        for (i, a) in planes.iter().enumerate() {
            let (qa, wa) = (a.basis_matrix(), a.weight());
            let (mut rho, mut basis) = (vec![], vec![]);
            for r in &self.rates {
                let d = -(r * qa);
                let mut n = Mat::zeros(d.nrows(), 2);
                let mut rest = d.clone();
                for (j, b) in planes.iter().enumerate() {
                    let (qb, wb) = (b.basis_matrix(), b.weight());
                    let db = qb.transpose() * &d;
                    rest -= qb * &db;
                    if i == j {
                        continue;
                    }
                    let gap = (wa.abs() - wb.abs()) * (wa.abs() + wb.abs());
                    if gap.abs() <= 1e-10 * size * size {
                        return value_err("an invariant plane has no derivative where two angular velocities coincide");
                    }
                    // A Z - Z T = D with A² = -ω_b² and T² = -ω_a² gives (ω_a² - ω_b²) Z = A D + D T.
                    n += qb * (&turn * &db * wb + &db * &turn * wa) / gap;
                }
                n += rest * &turn / wa;
                rho.push(qa.column(0).dot(&(r * qa.column(1))) / wa);
                basis.push(n);
            }
            out.push(SubspaceTangent::new(a, rho, basis)?);
        }
        Ok(out)
    }
}

// -------------------------------------------------------------------------------------------------------------- blades

/// The pseudo-inverse of a symmetric matrix, its rates for a constant rank, and a basis of the null space.
fn pinv_rates(g: &Mat, dg: &[Mat], tolerance: f64) -> (Mat, Vec<Mat>, Mat) {
    let (lam, v) = mat::eigh(g);
    let (big, small): (Vec<usize>, Vec<usize>) = (0..lam.len()).partition(|&i| lam[i].abs() > tolerance);
    let vb = mat::cols(&v, &big);
    let scaled = Mat::from_fn(g.nrows(), big.len(), |i, j| vb[(i, j)] / lam[big[j]]);
    let inverse = scaled * vb.transpose();
    let null = mat::cols(&v, &small);
    let z = &null * null.transpose();
    let rates = dg.iter().map(|d| {
        let mut r = -(&inverse * d * &inverse);
        if null.ncols() > 0 {
            r += &inverse * &inverse * d * &z + &z * d * &inverse * &inverse;
        }
        r
    });
    (inverse.clone(), rates.collect(), null)
}

const NO_BLADE: &str = "the result is the zero blade, where the direction of the subspace has no derivative";

/// A blade `w · q_1 ∧ … ∧ q_k` and its rates.
///
/// [`weight_rates`](Self::weight_rates) has the relative rates ρ of the weight, one for each direction, and
/// [`basis_rates`](Self::basis_rates) the n×k matrices N with `Qᵀ N = 0`. [`QuadraticSubspaceRate`] describes both.
#[derive(Clone, Debug)]
pub struct SubspaceTangent {
    value: Subspace,
    weight_rates: Vec<f64>,
    basis_rates: Vec<Mat>,
}
impl SubspaceTangent {
    pub fn new(value: &Subspace, weight_rates: Vec<f64>, basis_rates: Vec<Mat>) -> Result<Self> {
        if weight_rates.len() != basis_rates.len() {
            return value_err("the weight and the basis have rates for different numbers of directions");
        }
        if basis_rates.iter().any(|n| n.shape() != value.basis_matrix().shape()) {
            return value_err("each basis rate needs the shape of the basis matrix");
        }
        Ok(Self { value: value.clone(), weight_rates, basis_rates })
    }
    fn wrap(value: Subspace, weight_rates: Vec<f64>, basis_rates: Vec<Mat>) -> Self {
        Self { value, weight_rates, basis_rates }
    }
    pub(crate) fn constant(value: &Subspace, count: usize) -> Self {
        let (n, k) = value.basis_matrix().shape();
        Self::wrap(value.clone(), vec![0.0; count], vec![Mat::zeros(n, k); count])
    }
    /// `weight · x_1 ∧ … ∧ x_k`.
    pub fn from_vectors(vectors: &[VectorTangent], weight: impl ScalarLike) -> Result<Self> {
        let Some(lead) = vectors.first() else { return value_err("at least one vector is needed") };
        let vs = vectors.iter().map(|v| lead.lift(v)).collect::<Result<Vec<_>>>()?;
        let (w, dw) = weight.value_and_rates(lead.count())?;
        let n = lead.space.dimensions();
        let a = Mat::from_fn(n, vs.len(), |i, j| vs[j].value[i]);
        let da: Vec<Mat> = (0..lead.count()).map(|p| Mat::from_fn(n, vs.len(), |i, j| vs[j].rates[(p, i)])).collect();
        Self::from_frame(lead.space.subspace(&a, w, false)?, w, &a, &da, &Self::relative(w, &dw)?)
    }
    /// A number as a blade of grade 0.
    pub fn scalar(space: &Space, value: &ScalarJet) -> Result<Self> {
        let rates = &value.coefficients()[1..];
        Ok(Self::wrap(space.scalar(value.value())?, Self::relative(value.value(), rates)?, vec![Mat::zeros(space.dimensions(), 0); rates.len()]))
    }
    fn relative(w: f64, dw: &[f64]) -> Result<Vec<f64>> {
        if w == 0.0 {
            if dw.iter().any(|d| *d != 0.0) {
                return value_err("the derivative of a zero blade has no factored form");
            }
            return Ok(vec![0.0; dw.len()]);
        }
        Ok(dw.iter().map(|d| d / w).collect())
    }
    /// The rates of `c · a_1 ∧ … ∧ a_k` from the rates da of the columns and the relative rates rho of c.
    ///
    /// The rates N and ρ are relative to the weight w of the blade. For nearly dependent columns w has a large relative error, so the
    /// adjugate is divided by the stored weight instead of a new determinant. This keeps w·N and w·ρ accurate.
    pub(crate) fn from_frame(value: Subspace, c: f64, a: &Mat, da: &[Mat], rho: &[f64]) -> Result<Self> {
        let k = a.ncols();
        if value.subspace_dimensions() != k || value.weight() == 0.0 {
            return value_err(NO_BLADE);
        }
        let q = value.basis_matrix().clone();
        // The columns of X = dA (QᵀA)⁻¹ are the rates of the columns of Q, up to a constant change of basis. The columns are scaled
        // to length 1, so that the products of their lengths cannot overflow.
        let sizes = Mat::from_fn(1, k, |_, j| a.column(j).norm());
        let unit = Mat::from_fn(a.nrows(), k, |i, j| a[(i, j)] / sizes[(0, j)]);
        let (adjugate, det) = adjugate_and_determinant(&(q.transpose() * unit))?;
        let factor = sizes.iter().product::<f64>() * c / value.weight();
        let solve = Mat::from_fn(k, k, |i, j| adjugate[(i, j)] * (factor / sizes[(0, i)]));
        let (mut weights, mut basis) = (vec![], vec![]);
        for (d, r) in da.iter().zip(rho) {
            let x = d * &solve;
            let inside = q.transpose() * &x;
            weights.push(r * (det * factor) + inside.trace());
            basis.push(x - &q * inside);
        }
        Ok(Self::wrap(value, weights, basis))
    }

    pub fn space(&self) -> &Space {
        self.value.space()
    }
    pub fn value(&self) -> &Subspace {
        &self.value
    }
    pub fn weight_rates(&self) -> &[f64] {
        &self.weight_rates
    }
    pub fn basis_rates(&self) -> &[Mat] {
        &self.basis_rates
    }
    /// The number of directions.
    pub fn count(&self) -> usize {
        self.weight_rates.len()
    }
    pub fn subspace_dimensions(&self) -> usize {
        self.value.subspace_dimensions()
    }
    pub fn grade(&self) -> usize {
        self.value.subspace_dimensions()
    }
    /// The weight. Its sign depends on the orientation of the stored basis.
    pub fn weight(&self) -> ScalarJet {
        let w = self.value.weight();
        ScalarJet::from_rates(w, &self.weight_rates.iter().map(|r| r * w).collect::<Vec<_>>())
    }
    /// The rate along direction k, counted from 1.
    pub fn derivative(&self, k: usize) -> QuadraticSubspaceRate {
        QuadraticSubspaceRate::wrap(&self.value, self.weight_rates[k - 1], self.basis_rates[k - 1].clone())
    }
    fn constant_result(&self, value: Subspace) -> Self {
        Self::constant(&value, self.count())
    }
    fn lift(&self, x: impl IntoTangent<Self>) -> Result<Self> {
        x.into_tangent(self.space(), self.count())
    }
    fn vector(&self, x: impl IntoTangent<VectorTangent>) -> Result<VectorTangent> {
        x.into_tangent(self.space(), self.count())
    }
    /// The same rates for a blade that differs by a constant factor.
    fn with(&self, value: Subspace) -> Self {
        Self::wrap(value, self.weight_rates.clone(), self.basis_rates.clone())
    }
    /// The same rates for the same blade with a different orthonormal basis.
    fn rebase(&self, value: Subspace) -> Self {
        let turn = self.value.basis_matrix().transpose() * value.basis_matrix();
        let basis = self.basis_rates.iter().map(|n| n * &turn).collect();
        Self::wrap(value, self.weight_rates.clone(), basis)
    }

    // ------------------------------------------------------------------------------------------ weight and involutions

    pub fn times(&self, s: impl ScalarLike) -> Result<Self> {
        let (v, d) = s.value_and_rates(self.count())?;
        Ok(Self::wrap(self.value.times(v)?, sum(&self.weight_rates, &Self::relative(v, &d)?), self.basis_rates.clone()))
    }
    pub fn divide(&self, s: impl ScalarLike) -> Result<Self> {
        self.times(reciprocal(s, self.count())?)
    }
    pub fn negative(&self) -> Result<Self> {
        Ok(self.with(self.value.negative()?))
    }
    pub fn with_weight(&self, w: impl ScalarLike) -> Result<Self> {
        let (v, d) = w.value_and_rates(self.count())?;
        Ok(Self::wrap(self.value.with_weight(v)?, Self::relative(v, &d)?, self.basis_rates.clone()))
    }
    pub fn ga_reverse(&self) -> Result<Self> {
        Ok(self.with(self.value.ga_reverse(1.0)?))
    }
    pub fn ga_grade_involution(&self) -> Result<Self> {
        Ok(self.with(self.value.ga_grade_involution(1.0)?))
    }
    pub fn ga_clifford_conjugate(&self) -> Result<Self> {
        Ok(self.with(self.value.ga_clifford_conjugate(1.0)?))
    }
    /// The inverse, an error for a null blade.
    pub fn ga_inverse(&self) -> Result<Self> {
        let value = self.value.ga_inverse(1.0)?;
        // The relative rate of the squared magnitude is 2ρ + 2 tr(G⁻¹ QᵀMN).
        let mut rho: Vec<f64> = self.weight_rates.iter().map(|r| -r).collect();
        if self.grade() > 0 {
            let mq = self.space().metric_matrix() * self.value.basis_matrix();
            let inverse = mat::inv(&(self.value.basis_matrix().transpose() * &mq))?;
            for (r, n) in rho.iter_mut().zip(&self.basis_rates) {
                *r -= 2.0 * trace_of_product(&inverse, &(mq.transpose() * n));
            }
        }
        Ok(Self::wrap(value, rho, self.basis_rates.clone()))
    }

    // --------------------------------------------------------------------------------------------------------- numbers

    /// The scalar product of two blades. It has a derivative at zero as well.
    pub fn inner_product(&self, other: impl IntoTangent<Self>) -> Result<ScalarJet> {
        let o = self.lift(other)?;
        let k = self.grade();
        if k != o.grade() {
            return Ok(ScalarJet::from_rates(0.0, &vec![0.0; self.count()]));
        }
        let (cross, dcross) = self.cross(&o);
        let (adj, det) = adjugate_and_determinant(&cross)?;
        let w = self.value.weight() * o.value.weight() * if reverse_is_negative_of_grade(k) { -1.0 } else { 1.0 };
        let rates: Vec<f64> = (0..self.count())
            .map(|p| w * ((self.weight_rates[p] + o.weight_rates[p]) * det + trace_of_product(&adj, &dcross[p]))).collect();
        Ok(ScalarJet::from_rates(self.value.inner_product(&o.value)?, &rates))
    }
    /// `A ∗ Ã`.
    pub fn magnitude_squared(&self) -> Result<ScalarJet> {
        let s = self.inner_product(self)?;
        let sign = if reverse_is_negative_of_grade(self.grade()) { -1.0 } else { 1.0 };
        Ok(ScalarJet::from_rates(self.value.magnitude_squared(), &s.coefficients()[1..].iter().map(|c| c * sign).collect::<Vec<_>>()))
    }
    pub fn magnitude(&self) -> Result<ScalarJet> {
        Ok(self.magnitude_squared()?.abs().sqrt())
    }
    pub fn divide_by_magnitude(&self) -> Result<Self> {
        self.divide(self.magnitude()?)
    }
    /// The scalar `A²`.
    pub fn squared(&self) -> Result<ScalarJet> {
        Ok(ScalarJet::from_rates(self.value.squared(), &self.inner_product(self)?.coefficients()[1..]))
    }
    /// The vector of a blade of grade 1.
    pub fn to_vector(&self) -> Result<VectorTangent> {
        let v = self.value.to_vector()?;
        let w = self.value.weight();
        let rates = Mat::from_fn(self.count(), v.len(), |p, i| self.weight_rates[p] * v[i] + w * self.basis_rates[p][(i, 0)]);
        VectorTangent::new(self.space(), v, rates)
    }
    /// The number of a blade of grade 0.
    pub fn to_scalar(&self) -> Result<ScalarJet> {
        if self.grade() > 0 {
            return value_err("the blade is not a scalar");
        }
        Ok(self.weight())
    }
    /// The bivector of a blade of grade 2.
    pub fn to_bivector(&self) -> Result<BivectorTangent> {
        let value = self.space().bivector_from_subspace(&self.value)?;
        let (a, b) = (mat::col(self.value.basis_matrix(), 0), mat::col(self.value.basis_matrix(), 1));
        let rates = self.basis_rates.iter().zip(&self.weight_rates)
            .map(|(n, r)| value.coefficients_matrix() * *r + (wedge(&mat::col(n, 0), &b) + wedge(&a, &mat::col(n, 1))) * self.value.weight());
        BivectorTangent::new(&value, rates.collect())
    }

    // -------------------------------------------------------------------------------------------------------- products

    /// The outer product with a blade.
    pub fn ga_op(&self, other: impl IntoTangent<Self>) -> Result<Self> {
        let o = self.lift(other)?;
        let (ka, kb) = (self.grade(), o.grade());
        let value = self.value.ga_op(&o.value)?;
        let rho = sum(&self.weight_rates, &o.weight_rates);
        if ka == 0 || kb == 0 {
            return Ok(Self::wrap(value, rho, if ka == 0 { o.basis_rates } else { self.basis_rates.clone() }));
        }
        let n = self.space().dimensions();
        if ka + kb > n {
            return Ok(self.constant_result(value));
        }
        let a = mat::hstack(&[self.value.basis_matrix(), o.value.basis_matrix()], n);
        let da: Vec<Mat> = self.basis_rates.iter().zip(&o.basis_rates).map(|(x, y)| mat::hstack(&[x, y], n)).collect();
        Self::from_frame(value, self.value.weight() * o.value.weight(), &a, &da, &rho)
    }
    pub fn outer_product(&self, other: impl IntoTangent<Self>) -> Result<Self> {
        self.ga_op(other)
    }
    /// The outer product with a vector.
    pub fn outer_product_with_vector(&self, v: impl IntoTangent<VectorTangent>) -> Result<Self> {
        self.ga_op(self.vector(v)?.to_subspace()?)
    }
    /// `K = Q_AᵀMQ_B` and its rates.
    fn cross(&self, o: &Self) -> (Mat, Vec<Mat>) {
        let m = self.space().metric_matrix();
        let (qa, qb) = (self.value.basis_matrix(), o.value.basis_matrix());
        let mb = m * qb;
        let rates = self.basis_rates.iter().zip(&o.basis_rates).map(|(na, nb)| na.transpose() * &mb + qa.transpose() * (m * nb));
        (qa.transpose() * &mb, rates.collect())
    }
    /// `A ⌋ B`.
    pub fn left_contraction(&self, other: impl IntoTangent<Self>) -> Result<Self> {
        let o = self.lift(other)?;
        let (ka, kb) = (self.grade(), o.grade());
        let value = self.value.left_contraction(&o.value)?;
        let mut rho = sum(&self.weight_rates, &o.weight_rates);
        if ka > kb {
            return Ok(self.constant_result(value));
        }
        if ka == 0 {
            return Ok(Self::wrap(value, rho, o.basis_rates));
        }
        if ka == kb {
            return Self::scalar(self.space(), &self.inner_product(&o)?);
        }
        Self::require(&value, kb - ka)?;
        let (k, dk) = self.cross(&o);
        let inverse = mat::pinv_accurate(&k, 1e-15);
        let qb = o.value.basis_matrix();
        let y = qb.transpose() * value.basis_matrix();
        let basis = o.basis_rates.iter().zip(&dk).map(|(n, d)| n * &y - qb * (&inverse * (d * &y))).collect();
        rho.iter_mut().zip(&dk).for_each(|(r, d)| *r += trace_of_product(&inverse, d));
        Ok(Self::wrap(value, rho, basis))
    }
    /// `A ⌊ B`.
    pub fn right_contraction(&self, other: impl IntoTangent<Self>) -> Result<Self> {
        let o = self.lift(other)?;
        let (ka, kb) = (self.grade(), o.grade());
        let value = self.value.right_contraction(&o.value)?;
        let mut rho = sum(&self.weight_rates, &o.weight_rates);
        if ka < kb {
            return Ok(self.constant_result(value));
        }
        if kb == 0 {
            return Ok(Self::wrap(value, rho, self.basis_rates.clone()));
        }
        if ka == kb {
            return Self::scalar(self.space(), &self.inner_product(&o)?);
        }
        Self::require(&value, ka - kb)?;
        let (k, dk) = self.cross(&o);
        let inverse = mat::pinv_accurate(&k, 1e-15);
        let qa = self.value.basis_matrix();
        let y = qa.transpose() * value.basis_matrix();
        let basis = self.basis_rates.iter().zip(&dk).map(|(n, d)| n * &y - qa * (inverse.transpose() * (d.transpose() * &y))).collect();
        rho.iter_mut().zip(&dk).for_each(|(r, d)| *r += trace_of_product(&inverse, d));
        Ok(Self::wrap(value, rho, basis))
    }
    fn require(value: &Subspace, k: usize) -> Result<()> {
        if value.subspace_dimensions() != k || value.weight() == 0.0 { value_err(NO_BLADE) } else { Ok(()) }
    }
    pub fn symmetric_inner_product(&self, other: impl IntoTangent<Self>) -> Result<Self> {
        let o = self.lift(other)?;
        if self.grade() <= o.grade() { self.left_contraction(o) } else { self.right_contraction(o) }
    }
    /// `v ⌋ A`.
    pub fn vector_left_contraction(&self, v: impl IntoTangent<VectorTangent>) -> Result<Self> {
        let x = self.vector(v)?;
        if self.grade() == 0 {
            return Ok(self.constant_result(self.space().scalar(0.0)?));
        }
        Ok(x.to_subspace()?.left_contraction(self)?.rebase(self.value.vector_left_contraction(&x.value)?))
    }
    /// `A ⌊ v`.
    pub fn vector_right_contraction(&self, v: impl IntoTangent<VectorTangent>) -> Result<Self> {
        let x = self.vector(v)?;
        if self.grade() == 0 {
            return Ok(self.constant_result(self.space().scalar(0.0)?));
        }
        Ok(self.right_contraction(x.to_subspace()?)?.rebase(self.value.vector_right_contraction(&x.value)?))
    }

    // ----------------------------------------------------------------------------------------------------------- duals

    /// The Euclidean complement of the blade with basis q and basis rates n.
    fn hodge(value: Subspace, q: &Mat, n: &[Mat], rho: Vec<f64>) -> Self {
        let basis = n.iter().map(|n| -(q * (n.transpose() * value.basis_matrix()))).collect();
        Self::wrap(value, rho, basis)
    }
    /// Basis, basis rates and relative weight rates of the image under the metric matrix.
    fn metric_image(&self) -> Result<(Mat, Vec<Mat>, Vec<f64>)> {
        if self.space().is_euclidean() || self.space().is_grassmann() || self.grade() == 0 {
            return Ok((self.value.basis_matrix().clone(), self.basis_rates.clone(), self.weight_rates.clone()));
        }
        let m = self.space().metric_matrix();
        let a = m * self.value.basis_matrix();
        let image = self.space().subspace(&a, self.value.weight(), false)?;
        let da: Vec<Mat> = self.basis_rates.iter().map(|n| m * n).collect();
        let t = Self::from_frame(image, self.value.weight(), &a, &da, &self.weight_rates)?;
        Ok((t.value.basis_matrix().clone(), t.basis_rates, t.weight_rates))
    }
    pub fn ga_undual(&self) -> Result<Self> {
        let (q, n, rho) = self.metric_image()?;
        Ok(Self::hodge(self.value.ga_undual(1.0)?, &q, &n, rho))
    }
    pub fn ga_dual(&self) -> Result<Self> {
        let (q, n, rho) = self.metric_image()?;
        Ok(Self::hodge(self.value.ga_dual(1.0)?, &q, &n, rho))
    }
    pub fn hodge_dual(&self) -> Result<Self> {
        Ok(Self::hodge(self.value.hodge_dual(1.0)?, self.value.basis_matrix(), &self.basis_rates, self.weight_rates.clone()))
    }
    pub fn hodge_undual(&self) -> Result<Self> {
        Ok(Self::hodge(self.value.hodge_undual(1.0)?, self.value.basis_matrix(), &self.basis_rates, self.weight_rates.clone()))
    }
    /// The metric complement with a given weight.
    pub fn complement(&self, new_scale: impl ScalarLike) -> Result<Self> {
        let (q, n, _) = self.metric_image()?;
        Self::hodge(self.value.complement(1.0)?, &q, &n, vec![0.0; self.count()]).times(new_scale)
    }

    // ------------------------------------------------------------------------------------------------------------ maps

    /// The image under a constant matrix.
    pub fn map_using(&self, a: &Mat) -> Result<Self> {
        let da: Vec<Mat> = self.basis_rates.iter().map(|n| a * n).collect();
        Self::from_frame(self.value.map_using(a)?, self.value.weight(), &(a * self.value.basis_matrix()), &da, &self.weight_rates)
    }
    pub fn map_using_similitude(&self, s: impl IntoTangent<SimilitudeTangent>) -> Result<Self> {
        s.into_tangent(self.space(), self.count())?.map_subspace(self)
    }

    // ----------------------------------------------------------------------------------------------------- projections

    /// The metric projection of the columns of x and its rates.
    fn project_columns(&self, x: &Mat, dx: &[Mat]) -> Result<(Mat, Vec<Mat>)> {
        let q = self.value.basis_matrix();
        let (n, k) = q.shape();
        if k == 0 {
            return Ok((x * 0.0, dx.iter().map(|d| d * 0.0).collect()));
        }
        if k == n {
            return Ok((x.clone(), dx.to_vec()));
        }
        let pairs = self.basis_rates.iter().zip(dx);
        if self.space().is_euclidean() || self.space().is_grassmann() {
            let c = q.transpose() * x;
            let y = q * &c;
            let off = x - &y;
            return Ok((y, pairs.map(|(dq, dx)| dq * &c + q * (dq.transpose() * &off + q.transpose() * dx)).collect()));
        }
        let m = self.space().metric_matrix();
        let mq = m * q;
        let dg: Vec<Mat> = self.basis_rates.iter().map(|dq| {
            let half = mq.transpose() * dq;
            &half + half.transpose()
        }).collect();
        let g = q.transpose() * &mq;
        let scale = mat::max_abs(m).max(mat::max_abs(&g));
        let (inverse, dinverse, null) = pinv_rates(&((&g + g.transpose()) * 0.5), &dg, self.value.tolerances().rank * scale);
        if null.ncols() > 0 {
            let mx = mq.transpose() * x;
            let c = &inverse * &mx;
            self.check_null_part(m, &mq, &dg, &null)?;
            let rates = pairs.zip(&dinverse)
                .map(|((dq, dx), di)| dq * &c + q * (di * &mx + &inverse * (dq.transpose() * (m * x) + mq.transpose() * dx)));
            return Ok((q * &c, rates.collect()));
        }
        // With an orthonormal basis W of the image M·Q the projection is Q (WᵀQ)⁻¹ Wᵀ. The condition number of WᵀQ is smaller than
        // that of the Gram matrix QᵀMQ.
        let (w, dw, _) = self.metric_image()?;
        let cross = mat::inv(&(w.transpose() * q))?;
        let c = &cross * (w.transpose() * x);
        let y = q * &c;
        let off = x - &y;
        let rates = pairs.zip(&dw).map(|((dq, dx), dw)| dq * &c + q * (&cross * (dw.transpose() * &off + w.transpose() * (dx - dq * &c))));
        Ok((y.clone(), rates.collect()))
    }
    fn check_null_part(&self, m: &Mat, mq: &Mat, dg: &[Mat], null: &Mat) -> Result<()> {
        let left = mat::pinv_accurate(mq, 1e-12);
        let size = mat::max_abs(m) * self.basis_rates.iter().map(mat::max_abs).fold(0.0, f64::max);
        for (n, d) in self.basis_rates.iter().zip(dg) {
            let moved = m * n * null;
            let rest = &moved - mq * (&left * &moved);
            if mat::max_abs(&rest).max(mat::max_abs(&(null.transpose() * d * null))) > COMPATIBILITY * size {
                return value_err("the projection onto a null blade has no derivative in a direction that leaves the null blades");
            }
        }
        Ok(())
    }
    pub fn project_vector(&self, vector: impl IntoTangent<VectorTangent>) -> Result<VectorTangent> {
        let x = self.vector(vector)?;
        let column = Mat::from_column_slice(x.value.len(), 1, x.value.as_slice());
        let dx: Vec<Mat> = (0..self.count()).map(|p| x.rates.rows(p, 1).transpose()).collect();
        let (_, dy) = self.project_columns(&column, &dx)?;
        let rates = Mat::from_fn(self.count(), x.value.len(), |p, i| dy[p][(i, 0)]);
        VectorTangent::new(self.space(), self.value.project_vector(&x.value)?, rates)
    }
    pub fn reject_vector(&self, vector: impl IntoTangent<VectorTangent>) -> Result<VectorTangent> {
        let x = self.vector(vector)?;
        x.sub(self.project_vector(&x)?)
    }
    pub fn reflect_vector(&self, vector: impl IntoTangent<VectorTangent>) -> Result<VectorTangent> {
        let x = self.vector(vector)?;
        self.project_vector(&x)?.times(2.0)?.sub(x)
    }
    /// The image of a blade under `inside·P + outside·1`.
    fn map_basis(&self, o: &Self, value: Subspace, inside: f64, outside: f64) -> Result<Self> {
        let q = o.value.basis_matrix();
        let (y, dy) = self.project_columns(q, &o.basis_rates)?;
        let da: Vec<Mat> = dy.iter().zip(&o.basis_rates).map(|(d, n)| d * inside + n * outside).collect();
        Self::from_frame(value, o.value.weight(), &(y * inside + q * outside), &da, &o.weight_rates)
    }
    /// The projection of another blade onto this one.
    pub fn project_subspace(&self, projected: impl IntoTangent<Self>) -> Result<Self> {
        let o = self.lift(projected)?;
        self.map_basis(&o, self.value.project_subspace(&o.value)?, 1.0, 0.0)
    }
    /// The rejection of another blade from this one.
    pub fn reject_subspace(&self, rejected: impl IntoTangent<Self>) -> Result<Self> {
        let o = self.lift(rejected)?;
        self.map_basis(&o, self.value.reject_subspace(&o.value)?, -1.0, 1.0)
    }
    /// The reflection of another blade in this one.
    pub fn reflect_subspace(&self, reflected: impl IntoTangent<Self>) -> Result<Self> {
        let o = self.lift(reflected)?;
        self.map_basis(&o, self.value.reflect_subspace(&o.value)?, 2.0, -1.0)
    }
    pub fn reflect_in_subspace(&self, mirror: impl IntoTangent<Self>) -> Result<Self> {
        self.lift(mirror)?.reflect_subspace(self)
    }
    fn signed_reflection(&self, mirror: Self, grade: usize) -> Result<Self> {
        let r = self.reflect_in_subspace(mirror)?;
        if grade % 2 == 1 { r.negative() } else { Ok(r) }
    }
    pub fn opns_reflect_in_opns_subspace(&self, mirror: impl IntoTangent<Self>) -> Result<Self> {
        self.reflect_in_subspace(mirror)
    }
    pub fn opns_reflect_in_ipns_subspace(&self, mirror: impl IntoTangent<Self>) -> Result<Self> {
        self.signed_reflection(self.lift(mirror)?, self.grade())
    }
    pub fn ipns_reflect_in_opns_subspace(&self, mirror: impl IntoTangent<Self>) -> Result<Self> {
        let m = self.lift(mirror)?;
        let grade = m.grade() + self.space().dimensions();
        self.signed_reflection(m, grade)
    }
    pub fn ipns_reflect_in_ipns_subspace(&self, mirror: impl IntoTangent<Self>) -> Result<Self> {
        let m = self.lift(mirror)?;
        let grade = m.grade() + self.grade();
        self.signed_reflection(m, grade)
    }
    fn subtract_normal(&self, v: &VectorTangent, factor: f64, value: Subspace) -> Result<Self> {
        let size = v.value.norm();
        let x = &v.value / size;
        let m = self.space().metric_matrix();
        let q = self.value.basis_matrix();
        let mx = m * &x;
        let square = x.dot(&mx);
        let c = q.transpose() * &mx / square;
        let a = q - &x * c.transpose() * factor;
        let da: Vec<Mat> = self.basis_rates.iter().enumerate().map(|(p, dq)| {
            let dx = row(&v.rates, p) / size;
            let dc = (q.transpose() * (m * &dx) + dq.transpose() * &mx - &c * (2.0 * dx.dot(&mx))) / square;
            dq - (&dx * c.transpose() + &x * dc.transpose()) * factor
        }).collect();
        Self::from_frame(value, self.value.weight(), &a, &da, &self.weight_rates)
    }
    /// The reflection in the hyperplane with a given normal, an error for a null normal.
    pub fn reflect_in_hyper_plane(&self, normal: impl IntoTangent<VectorTangent>) -> Result<Self> {
        let v = self.vector(normal)?;
        self.subtract_normal(&v, 2.0, self.value.reflect_in_hyper_plane(&v.value)?)
    }
    pub fn project_on_hyper_plane(&self, normal: impl IntoTangent<VectorTangent>) -> Result<Self> {
        let v = self.vector(normal)?;
        self.subtract_normal(&v, 1.0, self.value.project_on_hyper_plane(&v.value)?)
    }

    // -------------------------------------------------------------------------------------------------------- addition

    /// The sum of two blades of the same grade.
    ///
    /// The sum of two blades is a blade for the grades 0, 1, n-1 and n. For the other grades both blades must have the same span, and
    /// must keep it.
    pub fn add_subspace(&self, other: impl IntoTangent<Self>) -> Result<Self> {
        self.combine(self.lift(other)?, 1.0)
    }
    pub fn subtract_subspace(&self, other: impl IntoTangent<Self>) -> Result<Self> {
        self.combine(self.lift(other)?, -1.0)
    }
    fn combine(&self, o: Self, sign: f64) -> Result<Self> {
        let value = if sign > 0.0 { self.value.add_subspace(&o.value)? } else { self.value.subtract_subspace(&o.value)? };
        if self.value.weight() == 0.0 {
            return if sign > 0.0 { Ok(o) } else { o.negative() };
        }
        if o.value.weight() == 0.0 {
            return Ok(self.clone());
        }
        let (k, n) = (self.grade(), self.space().dimensions());
        Self::require(&value, k)?;
        if k == 1 {
            let v = self.to_vector()?.add(o.to_vector()?.times(sign)?)?;
            let da: Vec<Mat> = (0..self.count()).map(|p| v.rates.rows(p, 1).transpose()).collect();
            return Self::from_frame(value, 1.0, &Mat::from_column_slice(n, 1, v.value.as_slice()), &da, &vec![0.0; self.count()]);
        }
        if k + 1 == n && k > 1 {
            let line = self.hodge_dual()?.to_vector()?.add(o.hodge_dual()?.to_vector()?.times(sign)?)?.to_subspace()?;
            return Ok(Self::hodge(value, line.value.basis_matrix(), &line.basis_rates, line.weight_rates));
        }
        let qc = value.basis_matrix();
        let (ta, tb) = (self.value.basis_matrix().transpose() * qc, o.value.basis_matrix().transpose() * qc);
        if k > 0 && k < n {
            let gap = self.basis_rates.iter().zip(&o.basis_rates).map(|(a, b)| mat::max_abs(&(a * &ta - b * &tb))).fold(0.0, f64::max);
            let size = self.basis_rates.iter().chain(&o.basis_rates).map(mat::max_abs).fold(0.0, f64::max);
            if gap > COMPATIBILITY * size {
                return value_err("the sum does not stay a blade, because the two spans move apart");
            }
        }
        let orientation = |t: &Mat| if k > 0 { mat::det(t).signum() } else { 1.0 };
        let (wa, wb) = (self.value.weight() * orientation(&ta), sign * o.value.weight() * orientation(&tb));
        let rho = self.weight_rates.iter().zip(&o.weight_rates).map(|(a, b)| (wa * a + wb * b) / value.weight()).collect();
        let basis = self.basis_rates.iter().map(|n| n * &ta).collect();
        Ok(Self::wrap(value.clone(), rho, basis))
    }

    // --------------------------------------------------------------------------------------------------- join and meet

    /// The rates of an orthonormal basis q of the span of several subspaces with given bases and rates.
    fn span_rates(q: &Mat, parts: &[(Mat, Vec<Mat>)]) -> Result<Vec<Mat>> {
        let rows = q.nrows();
        let blocks: Vec<Mat> = parts.iter().map(|(b, _)| q.transpose() * b).collect();
        let f = mat::hstack(&blocks.iter().collect::<Vec<_>>(), q.ncols());
        let right = mat::pinv_accurate(&f, 1e-15);
        let size = parts.iter().flat_map(|p| &p.1).map(mat::max_abs).fold(0.0, f64::max);
        (0..parts[0].1.len()).map(|p| {
            let d = mat::hstack(&parts.iter().map(|b| &b.1[p]).collect::<Vec<_>>(), rows);
            let d = &d - q * (q.transpose() * &d);
            let n = &d * &right;
            if mat::max_abs(&(&n * &f - d)) > COMPATIBILITY * size {
                return value_err("the dimension of the join or the meet changes in this direction, so it has no derivative");
            }
            Ok(n)
        }).collect()
    }
    /// The span of two subspaces, with weight 1. Its dimension must stay the same along the directions.
    pub fn join(&self, other: impl IntoTangent<Self>) -> Result<Self> {
        let o = self.lift(other)?;
        let value = self.value.join(&o.value)?;
        let zero = vec![0.0; self.count()];
        if self.grade() == 0 || o.grade() == 0 {
            return Ok(Self::wrap(value, zero, if o.grade() == 0 { self.basis_rates.clone() } else { o.basis_rates }));
        }
        let parts = [self, &o].map(|t| (t.value.basis_matrix().clone(), t.basis_rates.clone()));
        let n = Self::span_rates(value.basis_matrix(), &parts)?;
        Ok(Self::wrap(value, zero, n))
    }
    /// The intersection of two subspaces, with weight 1. Its dimension must stay the same along the directions.
    pub fn meet(&self, other: impl IntoTangent<Self>) -> Result<Self> {
        let o = self.lift(other)?;
        let value = self.value.meet(&o.value)?;
        // The complement of the meet is the join of the complements.
        let v = complement_basis(value.basis_matrix());
        if value.subspace_dimensions() == 0 || v.ncols() == 0 {
            return Ok(self.constant_result(value));
        }
        let parts = [self, &o].map(|t| {
            let b = t.value.basis_matrix();
            let c = complement_basis(b);
            let rates = t.basis_rates.iter().map(|n| -(b * (n.transpose() * &c))).collect();
            (c, rates)
        });
        let basis = Self::span_rates(&v, &parts)?.iter().map(|dv| -(&v * (dv.transpose() * value.basis_matrix()))).collect();
        Ok(Self::wrap(value.clone(), vec![0.0; self.count()], basis))
    }

    // ---------------------------------------------------------------------------------------------------------- angles

    /// The metric principal angles, in the order of the library method.
    ///
    /// A single angle has a derivative only where it is different from the others, from zero and from a right angle. Zero angles that
    /// every pair of subspaces of these dimensions has keep the rate zero.
    pub fn get_principal_angles(&self, other: impl IntoTangent<Self>) -> Result<Vec<ScalarJet>> {
        let o = self.lift(other)?;
        let values = self.value.get_principal_angles(&o.value)?;
        let zero = vec![0.0; self.count()];
        if self.grade() == 0 || o.grade() == 0 {
            return Ok(values.iter().map(|v| ScalarJet::from_rates(*v, &zero)).collect());
        }
        let (a, b) = self.euclidean_pair(&o)?;
        let (qa, qb) = (a.value.basis_matrix(), b.value.basis_matrix());
        let d = mat::svd_full_accurate(&(qa.transpose() * qb));
        let count = values.len();
        let fixed = (self.grade() + o.grade()).saturating_sub(self.space().dimensions());
        let descending = count > 1 && values[0] > values[count - 1];
        let at = |j: usize| if descending { values[count - 1 - j] } else { values[j] };
        let mut out = vec![];
        for i in 0..count {
            // from the smallest angle to the largest
            let value = at(i);
            if i < fixed {
                out.push(ScalarJet::from_rates(value, &zero));
                continue;
            }
            let (ui, vi) = (mat::col(&d.u, i), row(&d.vt, i));
            let (p, q) = (qa * &ui, qb * &vi);
            let (e, f) = (&q - qa * (qa.transpose() * &q), &p - qb * (qb.transpose() * &p));
            let sine = e.norm();
            let near = (i > 0 && (value - at(i - 1)).abs() <= 1e-10) || (i + 1 < count && (value - at(i + 1)).abs() <= 1e-10);
            if sine <= 1e-10 || d.s[i] <= 1e-10 || near {
                return value_err("a principal angle has no derivative at zero, at a right angle, or where two angles coincide");
            }
            let other_sine = f.norm();
            let rates: Vec<f64> = a.basis_rates.iter().zip(&b.basis_rates)
                .map(|(na, nb)| -((na * &ui).dot(&e) / sine + (nb * &vi).dot(&f) / other_sine)).collect();
            out.push(ScalarJet::from_rates(value, &rates));
        }
        if descending {
            out.reverse();
        }
        Ok(out)
    }
    /// Both blades in coordinates with the metric 1 or -1.
    fn euclidean_pair(&self, other: &Self) -> Result<(Self, Self)> {
        let space = self.space();
        if space.is_euclidean() || space.is_grassmann() {
            return Ok((self.clone(), other.clone()));
        }
        if !space.is_definite() {
            return value_err("the derivatives of principal angles are available for definite metrics only");
        }
        let sign = if space.is_positive_definite() { 1.0 } else { -1.0 };
        let factor = mat::cholesky(&(space.metric_matrix() * sign))?.transpose();
        Ok((self.euclidean_image(&factor)?, other.euclidean_image(&factor)?))
    }
    /// The blade in the coordinates `factor · x`, where the metric is Euclidean.
    fn euclidean_image(&self, factor: &Mat) -> Result<Self> {
        let a = factor * self.value.basis_matrix();
        let da: Vec<Mat> = self.basis_rates.iter().map(|n| factor * n).collect();
        Self::from_frame(self.space().subspace(&a, 1.0, false)?, 1.0, &a, &da, &vec![0.0; self.count()])
    }

    // ------------------------------------------------------------------------------------------------------- geodesics

    /// The root of the mean square of the principal angles. Equal angles and zero angles cause no problem.
    ///
    /// It is an error where the distance is zero or an angle is a right angle.
    pub fn get_geodesic_distance(&self, other: impl IntoTangent<Self>) -> Result<ScalarJet> {
        let o = self.lift(other)?;
        let value = self.value.get_geodesic_distance(&o.value)?;
        if self.grade() == 0 || o.grade() == 0 {
            return Ok(ScalarJet::from_rates(value, &vec![0.0; self.count()]));
        }
        let (a, b) = self.euclidean_pair(&o)?;
        Ok(ScalarJet::from_rates(value, &distance_rates(&a, &b, value)?))
    }
    /// The interpolation of the library method. The number t can have rates as well.
    pub fn slerp(&self, target: impl IntoTangent<Self>, t: impl ScalarLike) -> Result<Self> {
        let o = self.lift(target)?;
        let (v, dt) = t.value_and_rates(self.count())?;
        let value = self.value.slerp(&o.value, v)?;
        if !(0.0..=1.0).contains(&v) {
            // the library method returns one of the ends
            let end = if v < 0.0 { self } else { &o };
            return Ok(if end.grade() > 0 { end.rebase(value) } else { end.clone() });
        }
        let (rho, n) = slerp_rates(self, &o, v, &dt, &value)?;
        Ok(Self::wrap(value, rho, n))
    }
    /// The mean of several blades, as the library method.
    pub fn get_karcher_mean(&self, subspaces: &[Self], max_iterations: usize) -> Result<Self> {
        let blades = subspaces.iter().map(|b| self.lift(b)).collect::<Result<Vec<_>>>()?;
        let value = self.value.get_karcher_mean(&blades.iter().map(|b| b.value.clone()).collect::<Vec<_>>(), max_iterations)?;
        let (rho, n) = karcher_mean_rates(&blades, &value)?;
        Ok(Self::wrap(value, rho, n))
    }
}

// -------------------------------------------------------------------------------------------------------- similitudes

/// A similitude `S = s·R` and its rates: `S' = (σ + W M) S`.
///
/// [`scale_rates`](Self::scale_rates) has the relative rates σ, one for each direction, and [`bivector_rates`](Self::bivector_rates)
/// the skew-symmetric matrices W. [`QuadraticSimilitudeRate`] describes both.
#[derive(Clone, Debug)]
pub struct SimilitudeTangent {
    value: Similitude,
    scale_rates: Vec<f64>,
    bivector_rates: Vec<Mat>,
}
impl SimilitudeTangent {
    pub fn new(value: &Similitude, scale_rates: Vec<f64>, bivector_rates: Vec<Mat>) -> Result<Self> {
        let n = value.space_dimensions();
        if scale_rates.len() != bivector_rates.len() || bivector_rates.iter().any(|w| w.shape() != (n, n)) {
            return value_err("each direction needs a number and a matrix of the size of the space");
        }
        Ok(Self { value: value.clone(), scale_rates, bivector_rates: bivector_rates.iter().map(skew_part).collect() })
    }
    /// The product of the reflections with the given normals.
    pub fn from_normals(normals: &[VectorTangent], scaling_factor: impl ScalarLike) -> Result<Self> {
        let Some(lead) = normals.first() else { return value_err("at least one normal is needed") };
        let vs = normals.iter().map(|v| lead.lift(v)).collect::<Result<Vec<_>>>()?;
        let (s, ds) = scaling_factor.value_and_rates(lead.count())?;
        if s == 0.0 {
            return value_err("a similitude needs a scaling factor other than zero");
        }
        let space = &lead.space;
        let n = space.dimensions();
        let value = space.similitude(&Mat::from_fn(n, vs.len(), |i, j| vs[j].value[i]), s)?;
        let m = space.metric_matrix();
        let mut w = vec![Mat::zeros(n, n); lead.count()];
        // The velocity of H·S is W_H + H W_S Hᵀ, so the last normal comes first. A skew W has mᵀWm = 0, and for H = 1 - f x mᵀ this
        // leaves H W Hᵀ = W + f (x aᵀ - a xᵀ) with a = W m. No term has f², which would lose digits for a nearly null normal.
        for v in vs.iter().rev() {
            // The scale is a power of two, so x has no rounding error. The method of the space keeps the square of a nearly null
            // vector accurate.
            let size = 2f64.powi(v.value.amax().log2().floor() as i32 + 1);
            let x = &v.value / size;
            let mx = m * &x;
            let f = 2.0 / space.norm_squared(&x)?;
            for (p, w) in w.iter_mut().enumerate() {
                let half = (row(&v.rates, p) / size - &*w * &mx) * (&x * f).transpose();
                *w += &half - half.transpose();
            }
        }
        Self::new(&value, ds.iter().map(|d| d / s).collect(), w)
    }
    pub fn space(&self) -> &Space {
        self.value.base_space()
    }
    pub fn value(&self) -> &Similitude {
        &self.value
    }
    pub fn scale_rates(&self) -> &[f64] {
        &self.scale_rates
    }
    pub fn bivector_rates(&self) -> &[Mat] {
        &self.bivector_rates
    }
    /// The number of directions.
    pub fn count(&self) -> usize {
        self.scale_rates.len()
    }
    pub fn scaling_factor(&self) -> ScalarJet {
        let s = self.value.scaling_factor();
        ScalarJet::from_rates(s, &self.scale_rates.iter().map(|r| r * s).collect::<Vec<_>>())
    }
    /// The rate along direction k, counted from 1.
    pub fn derivative(&self, k: usize) -> QuadraticSimilitudeRate {
        QuadraticSimilitudeRate::wrap(&self.value, self.scale_rates[k - 1], self.bivector_rates[k - 1].clone())
    }
    fn lift(&self, x: impl IntoTangent<Self>) -> Result<Self> {
        x.into_tangent(self.space(), self.count())
    }
    /// `σ + W M` for each direction.
    fn velocity(&self) -> Vec<Mat> {
        let one = mat::eye(self.value.space_dimensions());
        self.scale_rates.iter().zip(&self.bivector_rates).map(|(s, w)| &one * *s + w * self.space().metric_matrix()).collect()
    }
    /// `S₁ S₂`, which applies S₂ first.
    pub fn compose(&self, other: impl IntoTangent<Self>) -> Result<Self> {
        let o = self.lift(other)?;
        let r = self.value.get_isometry_matrix();
        let w = self.bivector_rates.iter().zip(&o.bivector_rates).map(|(a, b)| a + &r * b * r.transpose()).collect();
        Self::new(&self.value.compose(&o.value)?, sum(&self.scale_rates, &o.scale_rates), w)
    }
    pub fn divide(&self, other: impl IntoTangent<Self>) -> Result<Self> {
        self.compose(self.lift(other)?.get_inverse()?)
    }
    pub fn get_inverse(&self) -> Result<Self> {
        let value = self.value.get_inverse()?;
        let r = value.get_isometry_matrix();
        let w = self.bivector_rates.iter().map(|w| -(&r * w * r.transpose())).collect();
        Self::new(&value, self.scale_rates.iter().map(|s| -s).collect(), w)
    }
    pub fn with_scaling_factor(&self, s: impl ScalarLike) -> Result<Self> {
        let (v, d) = s.value_and_rates(self.count())?;
        if v == 0.0 {
            return value_err("a similitude needs a scaling factor other than zero");
        }
        Self::new(&self.value.with_scaling_factor(v)?, d.iter().map(|d| d / v).collect(), self.bivector_rates.clone())
    }
    /// `S T S⁻¹`.
    pub fn map_similitude(&self, transformation: impl IntoTangent<Self>) -> Result<Self> {
        let o = self.lift(transformation)?;
        let value = self.value.map_similitude(&o.value)?;
        let (r, r2) = (self.value.get_isometry_matrix(), value.get_isometry_matrix());
        let w = self.bivector_rates.iter().zip(&o.bivector_rates)
            .map(|(a, b)| a + &r * b * r.transpose() - &r2 * a * r2.transpose()).collect();
        Self::new(&value, o.scale_rates, w)
    }
    /// The bivector B with `exp(B) = R`, for a similitude in the image of the exponential. It is an error at a half turn, where the
    /// logarithm jumps.
    pub fn get_logarithm_bivector(&self) -> Result<BivectorTangent> {
        let value = self.value.get_logarithm_bivector()?;
        let mut generator = value.generator_matrix().clone();
        let r = self.value.get_isometry_matrix();
        // In a dense metric the stored logarithm can have an error of some tens of eps. One Newton step removes it from the rates. For
        // a boost with a large R the residual has no accurate digits, so the step is left out.
        if !self.space().is_euclidean() && mat::inf_norm(&r) < 10.0 {
            generator += logarithm_derivative(&generator, &(r - mat::expm(&generator)))?;
        }
        BivectorTangent::new(&value, logarithm_rates(&generator, &self.bivector_rates)?)
    }
    pub fn map_vector(&self, vector: impl IntoTangent<VectorTangent>) -> Result<VectorTangent> {
        let x = vector.into_tangent(self.space(), self.count())?;
        let y = self.value.map_vector(&x.value)?;
        let mut rates = &x.rates * self.value.get_similarity_matrix()?.transpose();
        for (p, v) in self.velocity().iter().enumerate() {
            let turned = v * &y;
            for i in 0..y.len() {
                rates[(p, i)] += turned[i];
            }
        }
        VectorTangent::new(self.space(), y, rates)
    }
    pub fn map_subspace(&self, subspace: impl IntoTangent<SubspaceTangent>) -> Result<SubspaceTangent> {
        let x = subspace.into_tangent(self.space(), self.count())?;
        let a = self.value.map_column_vectors(x.value.basis_matrix())?;
        let s = self.value.get_similarity_matrix()?;
        let da: Vec<Mat> = self.velocity().iter().zip(&x.basis_rates).map(|(v, n)| v * &a + &s * n).collect();
        SubspaceTangent::from_frame(self.value.map_subspace(&x.value)?, x.value.weight(), &a, &da, &x.weight_rates)
    }
    pub fn map_bivector(&self, bivector: impl IntoTangent<BivectorTangent>) -> Result<BivectorTangent> {
        let b = bivector.into_tangent(self.space(), self.count())?;
        let value = self.value.map_bivector(&b.value)?;
        let s = self.value.get_similarity_matrix()?;
        let rates = self.velocity().into_iter().zip(&b.rates).map(|(v, r)| {
            let half = v * value.coefficients_matrix();
            &s * r * s.transpose() + &half - half.transpose()
        });
        BivectorTangent::new(&value, rates.collect())
    }
}
