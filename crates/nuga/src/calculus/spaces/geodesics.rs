//! Geodesics between the subspaces of a space with a positive definite metric, with derivatives (port of
//! `calculus/spaces/geodesics.py`).
//!
//! The direction of a geodesic is a bivector W: the curve `exp(tW) A exp(-tW)` turns the blade A along the shortest path. Such a
//! bivector is tangent at A, which means that each of its planes has one vector in A and one vector orthogonal to A.
//!
//! Each function works on plain objects of the library and on tangents (see [`Turning`]); with tangents the result has rates. The
//! functions use the metric of the space. `slerp` and `get_karcher_mean` of the library use the Euclidean metric of the coordinates,
//! and so do their derivatives.
use super::super::scalar_jet::ScalarJet;
use super::matrix_functions::exponential_rates;
use super::rates::{complement_basis, QuadraticSubspaceRate};
use super::tangents::{BivectorTangent, SimilitudeTangent, SubspaceTangent};
use crate::error::{value_err, Result};
use crate::mat::{self, Mat};
use crate::{Bivector, Similitude, Space, Subspace};

const RIGHT_ANGLE: f64 = 1e-10;

fn sinc(x: f64) -> f64 {
    if x == 0.0 { 1.0 } else { x.sin() / x }
}

// ------------------------------------------------------------------------------------- formulas for orthonormal bases

/// The matrix H with `QᵀH = 0` for which the rotation by `W = H Qᵀ - Q Hᵀ` takes span Q to span Q₂.
struct Logarithm {
    q: Mat,
    q2: Mat,
    matrix: Mat,
    is_same_orientation: bool,
}
fn angle_ratio(sine: f64, cosine: f64) -> f64 {
    if sine > 0.0 { sine.atan2(cosine) / sine } else { 1.0 }
}
impl Logarithm {
    fn new(q: &Mat, q2: &Mat) -> Result<Self> {
        let d = mat::svd_full_accurate(&(q.transpose() * q2));
        if d.s.last().is_some_and(|c| *c <= RIGHT_ANGLE) {
            return value_err("a principal angle is a right angle, so the shortest geodesic is not unique");
        }
        let start = q * &d.u;
        let end = q2 * d.vt.transpose();
        let mut across = Mat::from_fn(q.nrows(), q.ncols(), |i, j| end[(i, j)] - start[(i, j)] * d.s[j]);
        for (j, mut c) in across.column_iter_mut().enumerate() {
            c *= angle_ratio(c.norm(), d.s[j]);
        }
        let same = q.ncols() == 0 || mat::det(&d.u) * mat::det(&d.vt) > 0.0;
        Ok(Self { q: q.clone(), q2: q2.clone(), matrix: across * d.u.transpose(), is_same_orientation: same })
    }
    fn generator(&self) -> Mat {
        let half = &self.matrix * self.q.transpose();
        &half - half.transpose()
    }
    /// The function f of the root of the curvature operator of the geodesic, for matrices x with `Qᵀx = 0`.
    ///
    /// In the singular vectors of H the operator acts on the symmetric and antisymmetric parts of x. Its eigenvalues are the
    /// differences and the sums of the principal angles.
    fn jacobi(&self, xs: &[Mat], f: impl Fn(f64) -> f64) -> Vec<Mat> {
        let (n, k) = self.matrix.shape();
        if n * k == 0 {
            return xs.to_vec();
        }
        let d = mat::svd_full_accurate(&self.matrix);
        let s = |j: usize| d.s.get(j).copied().unwrap_or(0.0);
        xs.iter().map(|x| {
            let y = d.u.transpose() * x * d.vt.transpose();
            let inner = Mat::from_fn(n, k, |i, j| {
                if i >= k {
                    return y[(i, j)] * f(s(j));
                }
                let mirrored = if j < n { y[(j, i)] } else { 0.0 };
                let both = 0.5 * (y[(i, j)] + mirrored);
                both * f(s(i) - s(j)) + (y[(i, j)] - both) * f(s(i) + s(j))
            });
            &d.u * inner * &d.vt
        }).collect()
    }
    /// The rates of Q₂, turned back along the geodesic to Q.
    fn pull_back(&self, n2: &[Mat]) -> Vec<Mat> {
        let w = self.generator();
        let across = self.q2.transpose() * mat::expm(&w) * &self.q;
        let back = mat::expm(&-w);
        n2.iter().map(|n| {
            let x = &back * n * &across;
            &x - &self.q * (self.q.transpose() * &x)
        }).collect()
    }
    /// The rates of W when the bases have the rates n1 and n2.
    fn generator_rates(&self, n1: &[Mat], n2: &[Mat]) -> Vec<Mat> {
        let w = self.generator();
        // The turn moves Q with the rates n1. The logarithm turns with it.
        let turns: Vec<Mat> = n1.iter().map(|n| n * self.q.transpose() - &self.q * n.transpose()).collect();
        let rest: Vec<Mat> = n2.iter().zip(&turns).map(|(n, t)| {
            let r = n - t * &self.q2;
            &r - &self.q2 * (self.q2.transpose() * &r)
        }).collect();
        let dh = self.jacobi(&self.pull_back(&rest), |x| 1.0 / sinc(x));
        dh.iter().zip(&turns).map(|(d, t)| {
            let half = d * self.q.transpose() + t * &w;
            &half - half.transpose()
        }).collect()
    }
}

// ------------------------------------------------------------------------------------------ coordinates with metric 1

/// Coordinates `F x` with `FᵀF = M`, where the metric is Euclidean.
#[derive(Debug, Clone)]
pub(crate) struct Coordinates {
    pub space: Space,
    pub factor: Option<(Mat, Mat)>,
}
impl Coordinates {
    pub fn new(space: &Space) -> Result<Self> {
        let plain = space.is_grassmann() || space.is_euclidean();
        if !plain && !space.is_positive_definite() {
            return value_err("the geodesics between subspaces need a positive definite metric");
        }
        let factor = if plain {
            None
        } else {
            let f = mat::cholesky(space.metric_matrix())?.transpose();
            let inverse = mat::inv(&f)?;
            Some((f, inverse))
        };
        Ok(Self { space: space.clone(), factor })
    }
    /// An orthonormal basis, its rates, and the sign of its orientation.
    pub fn image(&self, value: &Subspace, n: &[Mat]) -> Result<(Mat, Vec<Mat>, f64)> {
        let q = value.basis_matrix();
        let sign = 1f64.copysign(value.weight());
        let Some((f, _)) = &self.factor else { return Ok((q.clone(), n.to_vec(), sign)) };
        if q.ncols() == 0 {
            return Ok((q.clone(), n.to_vec(), sign));
        }
        let (q, r) = mat::qr(&(f * q));
        let inverse = mat::inv(&r)?;
        let n = n.iter().map(|n| {
            let x = f * n * &inverse;
            &x - &q * (q.transpose() * &x)
        }).collect();
        let turned = (0..r.nrows()).map(|i| r[(i, i)]).product::<f64>();
        Ok((q, n, sign * 1f64.copysign(turned)))
    }
    pub fn generator(&self, value: &Bivector, rates: &[Mat]) -> (Mat, Vec<Mat>) {
        let map = |x: &Mat| self.factor.as_ref().map_or(x.clone(), |(f, _)| f * x * f.transpose());
        (map(value.coefficients_matrix()), rates.iter().map(map).collect())
    }
    pub fn back(&self, x: &Mat) -> Mat {
        self.factor.as_ref().map_or(x.clone(), |(_, g)| g * x * g.transpose())
    }
    /// The bivector with a generator and its rates.
    pub fn bivector(&self, w: &Mat, rates: &[Mat]) -> Result<BivectorTangent> {
        let w = self.back(w);
        BivectorTangent::new(&self.space.bivector(&((&w - w.transpose()) * 0.5))?, rates.iter().map(|r| self.back(r)).collect())
    }
}

/// `P W (1-P) + (1-P) W P` for the projection P onto span Q, and its rates.
fn tangent_part(q: &Mat, n: &[Mat], w: &Mat, dw: &[Mat]) -> (Mat, Vec<Mat>) {
    let half = w * q;
    let part = (&half - q * (q.transpose() * &half)) * q.transpose();
    let p = q * q.transpose();
    let rates = n.iter().zip(dw).map(|(n, dw)| {
        let dp = n * q.transpose() + q * n.transpose(); // P' = N Qᵀ + Q Nᵀ
        let rate = dw * &p + w * &dp;
        let rate = &rate - &p * &rate - &dp * (w * &p);
        &rate - rate.transpose()
    });
    (&part - part.transpose(), rates.collect())
}

// ----------------------------------------------------------------------------------------------------------- functions

/// Plain objects, or objects with rates. The functions of this module give results of the same kind as their arguments.
pub trait Turning: Sized {
    type Bivector;
    type Similitude;
    type Number;
    #[doc(hidden)]
    fn blade(&self) -> Result<SubspaceTangent>;
    #[doc(hidden)]
    fn from_blade(x: SubspaceTangent) -> Self;
    #[doc(hidden)]
    fn turn(x: &Self::Bivector) -> Result<BivectorTangent>;
    #[doc(hidden)]
    fn from_turn(x: BivectorTangent) -> Self::Bivector;
    #[doc(hidden)]
    fn number(x: ScalarJet) -> Self::Number;
}
impl Turning for Subspace {
    type Bivector = Bivector;
    type Similitude = Similitude;
    type Number = f64;
    fn blade(&self) -> Result<SubspaceTangent> {
        Ok(SubspaceTangent::constant(self, 0))
    }
    fn from_blade(x: SubspaceTangent) -> Self {
        x.value().clone()
    }
    fn turn(x: &Bivector) -> Result<BivectorTangent> {
        BivectorTangent::new(x, vec![])
    }
    fn from_turn(x: BivectorTangent) -> Bivector {
        x.value().clone()
    }
    fn number(x: ScalarJet) -> f64 {
        x.value()
    }
}
impl Turning for SubspaceTangent {
    type Bivector = BivectorTangent;
    type Similitude = SimilitudeTangent;
    type Number = ScalarJet;
    fn blade(&self) -> Result<SubspaceTangent> {
        Ok(self.clone())
    }
    fn from_blade(x: SubspaceTangent) -> Self {
        x
    }
    fn turn(x: &BivectorTangent) -> Result<BivectorTangent> {
        Ok(x.clone())
    }
    fn from_turn(x: BivectorTangent) -> BivectorTangent {
        x
    }
    fn number(x: ScalarJet) -> ScalarJet {
        x
    }
}
fn check(start: &SubspaceTangent, space: &Space, count: usize) -> Result<Coordinates> {
    if start.count() != count {
        return value_err("the operands have rates for different numbers of directions");
    }
    if !start.space().is_same_metric(space) {
        return value_err("the operands belong to spaces with different metrics");
    }
    Coordinates::new(start.space())
}

fn tangent_of(start: &SubspaceTangent, change: &BivectorTangent) -> Result<BivectorTangent> {
    let c = check(start, change.space(), change.count())?;
    let (q, n, _) = c.image(start.value(), start.basis_rates())?;
    let (w, dw) = c.generator(change.value(), change.rates());
    let (w, dw) = tangent_part(&q, &n, &w, &dw);
    c.bivector(&w, &dw)
}

/// The part of a change that turns the blade `start`, as a bivector that is tangent at `start`.
pub fn tangent_bivector<T: Turning>(start: &T, change: &T::Bivector) -> Result<T::Bivector> {
    Ok(T::from_turn(tangent_of(&start.blade()?, &T::turn(change)?)?))
}
/// The part of the rate of a blade that turns the blade, as a tangent bivector.
pub fn tangent_bivector_of_rate(change: &QuadraticSubspaceRate) -> Result<Bivector> {
    let c = Coordinates::new(change.subspace().space())?;
    let (q, n, _) = c.image(change.subspace(), std::slice::from_ref(change.basis_rate()))?;
    let half = &n[0] * q.transpose();
    Ok(c.bivector(&(&half - half.transpose()), &[])?.value().clone())
}

/// The tangent bivector W at `start` for which `exp(W)` turns the span of `start` to the span of `target`.
///
/// The planes of W are the principal planes of the two subspaces, and their angles are the principal angles. The weights have no
/// influence, but both blades need the same orientation. It is an error at a right angle, where the shortest geodesic is not unique.
pub fn geodesic_logarithm<T: Turning>(start: &T, target: &T) -> Result<T::Bivector> {
    let (a, b) = (start.blade()?, target.blade()?);
    let c = check(&a, b.space(), b.count())?;
    let (q, n, sign) = c.image(a.value(), a.basis_rates())?;
    let (q2, n2, sign2) = c.image(b.value(), b.basis_rates())?;
    if q.shape() != q2.shape() {
        return value_err("a geodesic needs two subspaces with the same dimension");
    }
    let log = Logarithm::new(&q, &q2)?;
    if q.ncols() > 0 && log.is_same_orientation != (sign == sign2) {
        return value_err("the blades have opposite orientations. Use the negative of one of them.");
    }
    Ok(T::from_turn(c.bivector(&log.generator(), &log.generator_rates(&n, &n2))?))
}
/// The blade `exp(W) A exp(-W)` at the end of the geodesic from A = `start`. W is the tangent part of `direction`.
pub fn geodesic_exponential<T: Turning>(start: &T, direction: &T::Bivector) -> Result<T> {
    let a = start.blade()?;
    let moved = tangent_of(&a, &T::turn(direction)?)?.exp()?.map_subspace(&a)?;
    Ok(T::from_blade(moved))
}
/// The tangent bivector `moved` after its parallel transport along the geodesic `geodesic_exponential(start, tW)` from t = 0 to
/// t = 1.
pub fn parallel_transport<T: Turning>(start: &T, direction: &T::Bivector, moved: &T::Bivector) -> Result<T::Bivector> {
    let a = start.blade()?;
    let rotor = tangent_of(&a, &T::turn(direction)?)?.exp()?;
    Ok(T::from_turn(rotor.map_bivector(tangent_of(&a, &T::turn(moved)?)?)?))
}
/// The curvature of the manifold of subspaces at `start` in the plane of the tangent bivectors a and b.
///
/// The length of a tangent bivector is the root of the sum of the squared angles, so the planes in a space of dimension n have
/// curvatures from 0 to 2, and the lines have the curvature 1.
pub fn sectional_curvature<T: Turning>(start: &T, a: &T::Bivector, b: &T::Bivector) -> Result<T::Number> {
    let (start, a, b) = (start.blade()?, T::turn(a)?, T::turn(b)?);
    let c = check(&start, a.space(), a.count())?;
    check(&start, b.space(), b.count())?;
    let (q, n, _) = c.image(start.value(), start.basis_rates())?;
    let part = |x: &BivectorTangent| {
        let (w, dw) = c.generator(x.value(), x.rates());
        tangent_part(&q, &n, &w, &dw)
    };
    let ((x, dx), (y, dy)) = (part(&a), part(&b));
    let (size, size_b) = (0.5 * x.norm_squared(), 0.5 * y.norm_squared());
    // The curvature does not change if a multiple of a is added to b, so the factor counts as a constant.
    let factor = if size > 0.0 { 0.5 * x.dot(&y) / size } else { 0.0 };
    let y = y - &x * factor;
    let size2 = 0.5 * y.norm_squared();
    if size == 0.0 || size_b == 0.0 || size2 <= 1e-24 * size_b {
        return value_err("the curvature needs two independent tangent bivectors");
    }
    let bracket = &x * &y - &y * &x;
    let value = 0.5 * bracket.norm_squared() / (size * size2);
    let rates: Vec<f64> = dx.iter().zip(&dy).map(|(dx, dy)| {
        let dy = dy - dx * factor;
        let change = dx * &y + &x * &dy;
        let change = &change - change.transpose();
        bracket.dot(&change) / (size * size2) - value * (x.dot(dx) / size + y.dot(&dy) / size2)
    }).collect();
    Ok(T::number(ScalarJet::from_rates(value, &rates)))
}

// ------------------------------------------------------------------------------------- derivatives of library methods

/// The rates of `a.slerp(b, t)`: the relative rates of the weight and the rates of the basis.
pub(super) fn slerp_rates(a: &SubspaceTangent, b: &SubspaceTangent, t: f64, dt: &[f64], value: &Subspace) -> Result<(Vec<f64>, Vec<Mat>)> {
    let zero = a.value().tolerances().zero;
    let [sa, sb] = [a, b].map(|x| x.value().weight().abs().max(zero));
    let growth = (sb / sa).ln();
    let rho = (0..dt.len()).map(|p| (1.0 - t) * a.weight_rates()[p] + t * b.weight_rates()[p] + dt[p] * growth).collect();
    if a.grade() == 0 {
        return Ok((rho, a.basis_rates().to_vec()));
    }
    let q = a.value().basis_matrix();
    let log = Logarithm::new(q, b.value().basis_matrix())?;
    let w = log.generator();
    let dw: Vec<Mat> = log.generator_rates(a.basis_rates(), b.basis_rates()).iter().zip(dt).map(|(r, d)| r * t + &w * *d).collect();
    let turned = &w * t;
    let end = mat::expm(&turned);
    let moved = &end * q;
    let v = value.basis_matrix();
    let n = exponential_rates(&turned, &dw)?.into_iter().zip(a.basis_rates()).map(|(r, n)| {
        let x = (r * &moved + &end * n) * (moved.transpose() * v);
        &x - v * (v.transpose() * &x)
    });
    Ok((rho, n.collect()))
}

/// The rates of `a.get_geodesic_distance(b)`.
pub(super) fn distance_rates(a: &SubspaceTangent, b: &SubspaceTangent, value: f64) -> Result<Vec<f64>> {
    if value == 0.0 {
        return value_err("the distance has no derivative where it is zero");
    }
    let (qa, qb) = (a.value().basis_matrix(), b.value().basis_matrix());
    let d = mat::svd_full_accurate(&(qa.transpose() * qb));
    let k = d.s.len();
    if d.s[k - 1] <= RIGHT_ANGLE {
        return value_err("the distance has no derivative where a principal angle is a right angle");
    }
    let u = d.u.columns(0, k).into_owned();
    let v = d.vt.rows(0, k).transpose();
    let mut total = vec![0.0; a.count()];
    for (q, n, own, other) in [(qa, a.basis_rates(), &u, qb * &v), (qb, b.basis_rates(), &v, qa * &u)] {
        let turned = q * own;
        let mut across = Mat::from_fn(q.nrows(), k, |i, j| other[(i, j)] - turned[(i, j)] * d.s[j]);
        for (j, mut c) in across.column_iter_mut().enumerate() {
            c *= angle_ratio(c.norm(), d.s[j]);
        }
        total.iter_mut().zip(n).for_each(|(t, n)| *t -= (n * own).dot(&across));
    }
    let scale = value * qa.ncols().max(qb.ncols()) as f64;
    Ok(total.iter().map(|t| t / scale).collect())
}

/// The rates of the Karcher mean of several blades. The sum of the logarithms at the mean stays zero.
pub(super) fn karcher_mean_rates(blades: &[SubspaceTangent], value: &Subspace) -> Result<(Vec<f64>, Vec<Mat>)> {
    if value.subspace_dimensions() == 0 {
        // the library returns the first of several scalars
        return Ok((blades[0].weight_rates().to_vec(), blades[0].basis_rates().to_vec()));
    }
    let count = blades[0].count();
    let total: f64 = blades.iter().map(|b| b.value().weight().abs()).sum();
    let rho = (0..count).map(|p| blades.iter().map(|b| b.value().weight().abs() * b.weight_rates()[p]).sum::<f64>() / total).collect();
    let q = value.basis_matrix();
    let (n, k) = q.shape();
    if k == n {
        return Ok((rho, vec![Mat::zeros(n, k); count]));
    }
    let v = complement_basis(q);
    let m = (n - k) * k;
    let units: Vec<Mat> = (0..m).map(|i| {
        let mut e = Mat::zeros(n - k, k);
        e[i] = 1.0;
        &v * e
    }).collect();
    let (mut matrix, mut right, mut balance) = (Mat::zeros(m, m), Mat::zeros(m, count), Mat::zeros(n, k));
    for b in blades {
        let log = Logarithm::new(q, b.value().basis_matrix())?;
        balance += &log.matrix;
        for (target, xs) in [
            (&mut matrix, log.jacobi(&units, |x| x.cos() / sinc(x))),
            (&mut right, log.jacobi(&log.pull_back(b.basis_rates()), |x| 1.0 / sinc(x))),
        ] {
            for (j, x) in xs.iter().enumerate() {
                let c = v.transpose() * x;
                for i in 0..m {
                    target[(i, j)] += c[i];
                }
            }
        }
    }
    if balance.norm() > 1e-7 * blades.len() as f64 {
        return value_err("the iteration for the mean did not converge, so the mean has no derivative");
    }
    if mat::cond(&matrix) > 1e10 {
        return value_err("the mean is not unique, so it has no derivative");
    }
    let x = if count > 0 { mat::solve(&matrix, &right)? } else { right };
    Ok((rho, (0..count).map(|p| &v * Mat::from_column_slice(n - k, k, x.column(p).as_slice())).collect()))
}
