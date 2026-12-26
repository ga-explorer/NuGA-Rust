//! Flats, rounds and subspaces fitted to data points, with derivatives by the points (port of `estimation/fitted_objects.py`).
use super::least_squares::{least_squares, minimum_norm_solution, LeastSquaresOptions};
use crate::calculus::spaces::{complement_basis, SubspaceTangent, VectorTangent};
use crate::calculus::ScalarJet;
use crate::error::{value_err, Result};
use crate::mat::{self, Mat, Vector};
use crate::{Space, Subspace};

/// Two parts of the data with a relative difference below this limit are not separated.
const SEPARATION: f64 = 1e-10;

/// The points as the columns of a matrix, and their rates.
#[doc(hidden)]
#[derive(Debug, Clone)]
pub struct FitData {
    x: Mat,
    dx: Vec<Mat>,
    space: Space,
}

/// Data points: a matrix with the points as columns, or a list of [`VectorTangent`], for which the results have rates.
pub trait FitPoints {
    type Vector;
    type Blade;
    type Number;
    #[doc(hidden)]
    fn data(&self) -> Result<FitData>;
    #[doc(hidden)]
    fn vector_result(space: &Space, x: Vector, dx: Vec<Vector>) -> Result<Self::Vector>;
    #[doc(hidden)]
    fn blade_result(space: &Space, q: &Mat, n: &[Mat]) -> Result<Self::Blade>;
    #[doc(hidden)]
    fn number_result(x: f64, dx: &[f64]) -> Self::Number;
}
impl FitPoints for Mat {
    type Vector = Vector;
    type Blade = Subspace;
    type Number = f64;
    fn data(&self) -> Result<FitData> {
        Ok(FitData { x: self.clone(), dx: vec![], space: Space::euclidean(self.nrows())? })
    }
    fn vector_result(_: &Space, x: Vector, _: Vec<Vector>) -> Result<Vector> {
        Ok(x)
    }
    fn blade_result(space: &Space, q: &Mat, _: &[Mat]) -> Result<Subspace> {
        space.subspace(q, 1.0, false)
    }
    fn number_result(x: f64, _: &[f64]) -> f64 {
        x
    }
}
impl FitPoints for [VectorTangent] {
    type Vector = VectorTangent;
    type Blade = SubspaceTangent;
    type Number = ScalarJet;
    fn data(&self) -> Result<FitData> {
        let Some(first) = self.first() else { return value_err("expected at least one point") };
        let (space, count) = (first.space().clone(), first.count());
        let n = space.dimensions();
        if self.iter().any(|x| x.count() != count || x.value().len() != n) {
            return value_err("the points have rates for different numbers of directions");
        }
        if space.metric_matrix() != &mat::eye(n) {
            return value_err("the fits need points of a Euclidean space");
        }
        let x = mat::column_stack(&self.iter().map(|x| x.value().clone()).collect::<Vec<_>>(), n);
        let dx = (0..count).map(|k| Mat::from_fn(n, self.len(), |i, j| self[j].rates()[(k, i)])).collect();
        Ok(FitData { x, dx, space })
    }
    fn vector_result(space: &Space, x: Vector, dx: Vec<Vector>) -> Result<VectorTangent> {
        let rates = Mat::from_fn(dx.len(), x.len(), |k, i| dx[k][i]);
        VectorTangent::new(space, x, rates)
    }
    fn blade_result(space: &Space, q: &Mat, n: &[Mat]) -> Result<SubspaceTangent> {
        let a = space.subspace(q, 1.0, false)?;
        let turn = q.transpose() * a.basis_matrix();
        SubspaceTangent::new(&a, vec![0.0; n.len()], n.iter().map(|m| m * &turn).collect())
    }
    fn number_result(x: f64, dx: &[f64]) -> ScalarJet {
        ScalarJet::from_rates(x, dx)
    }
}
impl FitPoints for Vec<VectorTangent> {
    type Vector = VectorTangent;
    type Blade = SubspaceTangent;
    type Number = ScalarJet;
    fn data(&self) -> Result<FitData> {
        self.as_slice().data()
    }
    fn vector_result(space: &Space, x: Vector, dx: Vec<Vector>) -> Result<VectorTangent> {
        <[VectorTangent]>::vector_result(space, x, dx)
    }
    fn blade_result(space: &Space, q: &Mat, n: &[Mat]) -> Result<SubspaceTangent> {
        <[VectorTangent]>::blade_result(space, q, n)
    }
    fn number_result(x: f64, dx: &[f64]) -> ScalarJet {
        <[VectorTangent]>::number_result(x, dx)
    }
}
fn read<P: FitPoints + ?Sized>(points: &P, weights: Option<&[f64]>) -> Result<(FitData, Vector)> {
    let d = points.data()?;
    if d.x.ncols() == 0 {
        return value_err("expected at least one point");
    }
    if !mat::all_finite(&d.x) {
        return value_err("expected finite points");
    }
    let w = weights.map_or(Vector::from_element(d.x.ncols(), 1.0), Vector::from_column_slice);
    if w.len() != d.x.ncols() || w.iter().any(|w| !(*w >= 0.0)) || w.iter().all(|w| *w == 0.0) {
        return value_err("expected one weight for each point, at least one of them positive");
    }
    Ok((d, w))
}
fn minus_column(x: &Mat, c: &Vector) -> Mat {
    let mut y = x.clone();
    y.column_iter_mut().for_each(|mut y| y -= c);
    y
}

/// The main left singular vectors of a matrix, the sum of the other squared singular values, and the rates of both.
struct Main {
    q: Mat,
    n: Vec<Mat>,
    error: f64,
    derror: Vec<f64>,
}
/// The derivative needs only a separation of the kept part from the other part. Equal singular values inside one part cause no problem, because
/// the subspace does not depend on the choice of their vectors.
fn main_directions(a: &Mat, da: &[Mat], k: usize) -> Result<Main> {
    let n = a.nrows();
    if k > n {
        return value_err(format!("the dimension must be from 0 to {n}"));
    }
    let d = mat::svd_full_accurate(a);
    let s = |i: usize| d.s.get(i).copied().unwrap_or(0.0);
    let inside = 0 < k && k < n;
    if inside && s(k - 1) - s(k) <= SEPARATION * s(0) {
        return value_err("the kept part and the other part of the data are not separated, so the best subspace is not unique");
    }
    let (kept, other) = (oriented(mat::col_range(&d.u, 0, k)), mat::col_range(&d.u, k, n));
    // The rates of A Aᵀ between the two parts, divided by the differences of its eigenvalues.
    let (ak, ao) = (kept.transpose() * a, other.transpose() * a);
    let rate = |d: &Mat| {
        if !inside {
            return Mat::zeros(n, k);
        }
        let m = other.transpose() * d * ak.transpose() + &ao * d.transpose() * &kept;
        &other * Mat::from_fn(n - k, k, |i, j| m[(i, j)] / ((s(j) - s(k + i)) * (s(j) + s(k + i))))
    };
    Ok(Main {
        n: da.iter().map(rate).collect(),
        error: (k..n).map(|i| s(i) * s(i)).sum(),
        derror: da.iter().map(|d| 2.0 * ao.dot(&(other.transpose() * d))).collect(),
        q: kept,
    })
}
/// The basis with an orientation that depends only on its span: a large k×k minor of the matrix is positive.
fn oriented(mut q: Mat) -> Mat {
    let k = q.ncols();
    if k == 0 {
        return q;
    }
    let (mut rows, mut rest) = (vec![], q.clone());
    for _ in 0..k {
        // The row that is farthest from the span of the rows so far.
        let sizes: Vec<f64> = rest.row_iter().map(|r| r.norm_squared()).collect();
        let largest = sizes.iter().copied().fold(0.0, f64::max);
        let i = sizes.iter().position(|s| *s > (1.0 - 1e-8) * largest).unwrap_or(0);
        rows.push(i);
        let e = rest.row(i).transpose() / sizes[i].sqrt();
        rest = &rest - (&rest * &e) * e.transpose();
    }
    rows.sort();
    if mat::det(&q.select_rows(&rows)) < 0.0 {
        q.column_mut(k - 1).neg_mut();
    }
    q
}

/// The result of [`principal_subspace`].
pub struct SubspaceFit<P: FitPoints + ?Sized> {
    pub subspace: P::Blade,
    /// The sum of the squared distances.
    pub squared_error: P::Number,
}
/// The subspace through the origin that is closest to the points.
///
/// It is an error if the singular values number `dimension` and `dimension + 1` are equal, where the best subspace is not unique.
pub fn principal_subspace<P: FitPoints + ?Sized>(points: &P, dimension: usize) -> Result<SubspaceFit<P>> {
    let (d, _) = read(points, None)?;
    let m = main_directions(&d.x, &d.dx, dimension)?;
    Ok(SubspaceFit { subspace: P::blade_result(&d.space, &m.q, &m.n)?, squared_error: P::number_result(m.error, &m.derror) })
}

/// The result of [`fit_flat`].
pub struct FlatFit<P: FitPoints + ?Sized> {
    /// The weighted mean of the points.
    pub center: P::Vector,
    /// The directions of the flat, as a unit blade.
    pub attitude: P::Blade,
    /// The weighted sum of the squared distances.
    pub squared_error: P::Number,
}
/// The flat with the smallest sum of squared distances: a line for the dimension 1, a plane for 2.
///
/// With a list of [`VectorTangent`], the result has rates, so the function shows how the flat changes when its points move. It is an error if the
/// points do not decide the direction of the flat.
///
/// ```
/// use nuga::estimation::fit_flat;
/// use nuga::mat::from_row_slice;
/// let points = from_row_slice(3, 3, &[0.0, 1.0, 2.0, 0.1, 0.9, 2.0, 0.0, 0.1, -0.1]);
/// let line = fit_flat(&points, 1, None)?;
/// assert!((line.center[0] - 1.0).abs() < 1e-12);
/// # Ok::<(), nuga::NugaError>(())
/// ```
pub fn fit_flat<P: FitPoints + ?Sized>(points: &P, dimension: usize, weights: Option<&[f64]>) -> Result<FlatFit<P>> {
    let (d, w) = read(points, weights)?;
    let share = &w / w.sum();
    let roots = w.map(f64::sqrt);
    let center = &d.x * &share;
    let dcenter: Vec<Vector> = d.dx.iter().map(|x| x * &share).collect();
    let rest: Vec<Mat> = d.dx.iter().zip(&dcenter).map(|(x, c)| mat::scale_cols(&minus_column(x, c), &roots)).collect();
    let m = main_directions(&mat::scale_cols(&minus_column(&d.x, &center), &roots), &rest, dimension)?;
    Ok(FlatFit {
        center: P::vector_result(&d.space, center, dcenter)?,
        attitude: P::blade_result(&d.space, &m.q, &m.n)?,
        squared_error: P::number_result(m.error, &m.derror),
    })
}

// ------------------------------------------------------------------------------------------------------------------ rounds

/// The sum of the squared distances `½ Σ w ((ρ − r)² + h²)` to a round in the flat c + span Q as a function of c, Q and r. ρ is the distance from
/// c in the flat, and h is the distance from the flat. Its rates belong to the steps c + dc, Q + V D and r + dr, where V is a basis of the
/// complement of Q. The entries of D are in the order of its columns.
struct Round<'a> {
    x: &'a Mat,
    w: &'a Vector,
    c: Vector,
    q: Mat,
    r: f64,
    v: Mat,
    /// Coordinates in the flat and across it.
    a: Mat,
    b: Mat,
    rho: Vector,
    u: Mat,
}
impl<'a> Round<'a> {
    fn new(x: &'a Mat, w: &'a Vector, c: Vector, q: Mat, r: f64) -> Result<Self> {
        let v = complement_basis(&q);
        let y = minus_column(x, &c);
        let (a, b) = (q.transpose() * &y, v.transpose() * &y);
        let rho = Vector::from_iterator(a.ncols(), a.column_iter().map(|a| a.norm()));
        if rho.iter().any(|x| *x == 0.0) {
            return value_err("a point is at the centre of the round");
        }
        let u = mat::scale_cols(&a, &rho.map(|x| 1.0 / x));
        Ok(Self { x, w, c, q, r, v, a, b, rho, u })
    }
    fn sizes(&self) -> (usize, usize) {
        self.q.shape()
    }
    /// The rates of a for the point i: dc, then the matrix D.
    fn flat_rates(&self, i: usize) -> Mat {
        let (n, k) = self.sizes();
        let across = mat::eye(k).kronecker(&self.b.column(i).transpose());
        mat::hstack(&[&-self.q.transpose(), &across], k).columns(0, n + (n - k) * k).into_owned()
    }
    fn residuals(&self) -> Vector {
        let (n, k) = self.sizes();
        let step = n - k + 1;
        Vector::from_fn(step * self.w.len(), |j, _| {
            let i = j / step;
            self.w[i].sqrt() * if j % step == 0 { self.rho[i] - self.r } else { self.b[(j % step - 1, i)] }
        })
    }
    fn jacobian(&self) -> Mat {
        let (n, k) = self.sizes();
        let (p, step) = (n + (n - k) * k, n - k + 1);
        let mut j = Mat::zeros(step * self.w.len(), p + 1);
        for i in 0..self.w.len() {
            let root = self.w[i].sqrt();
            let first = self.u.column(i).transpose() * self.flat_rates(i);
            j.view_mut((i * step, 0), (1, p)).copy_from(&(first * root));
            j[(i * step, p)] = -root;
            j.view_mut((i * step + 1, 0), (n - k, n)).copy_from(&(self.v.transpose() * -root));
            let turned = self.a.column(i).transpose().kronecker(&mat::eye(n - k)) * -root;
            j.view_mut((i * step + 1, n), (n - k, (n - k) * k)).copy_from(&turned);
        }
        j
    }
    fn gradient(&self) -> Vector {
        self.jacobian().transpose() * self.residuals()
    }
    /// The second derivatives of `½ Σ w (|y|² − 2 r ρ + r²)`.
    fn hessian(&self) -> Mat {
        let (n, k) = self.sizes();
        let l = (n - k) * k;
        let p = n + l;
        let (mut second, mut drho) = (Mat::zeros(p, p), Vector::zeros(p));
        for i in 0..self.w.len() {
            let (w, rho, u) = (self.w[i], self.rho[i], mat::col(&self.u, i));
            let da = self.flat_rates(i);
            let g = da.transpose() * &u;
            let side = &da - &u * g.transpose();
            second += side.transpose() * &side * (w / rho);
            // u·a'' = −2 (V D u)·dc − ρ |D u|²
            let mixed = u.transpose().kronecker(&self.v) * w;
            let mut upper = second.view_mut((0, n), (n, l));
            upper -= &mixed;
            let mut lower = second.view_mut((n, 0), (l, n));
            lower -= mixed.transpose();
            let mut corner = second.view_mut((n, n), (l, l));
            corner -= (&u * u.transpose()).kronecker(&mat::eye(n - k)) * (w * rho);
            drho += g * w;
        }
        let total = self.w.sum();
        let mut h = Mat::zeros(p + 1, p + 1);
        h.view_mut((0, 0), (p, p)).copy_from(&(second * -self.r));
        h.view_mut((0, p), (p, 1)).copy_from(&-&drho);
        h.view_mut((p, 0), (1, p)).copy_from(&-drho.transpose());
        h[(p, p)] = total;
        for j in 0..n {
            h[(j, j)] += total;
        }
        (&h + h.transpose()) * 0.5
    }
    /// The rates of the gradient when the points move and the round stays.
    fn gradient_rates(&self, dx: &Mat) -> Vector {
        let (n, k) = self.sizes();
        let l = (n - k) * k;
        let mut out = Vector::zeros(n + l + 1);
        for i in 0..self.w.len() {
            let (w, u, moved) = (self.w[i], mat::col(&self.u, i), mat::col(dx, i));
            let shift = self.q.transpose() * &moved;
            let radial = shift.dot(&u);
            // The mixed rates of ρ: u·(Dᵀ Vᵀ x') and the parts across u
            let mut second = self.flat_rates(i).transpose() * (shift - &u * radial) * (w / self.rho[i]);
            let turned = u.kronecker(&(self.v.transpose() * &moved)) * w;
            let mut lower = second.rows_mut(n, l);
            lower += turned;
            let mut head = out.rows_mut(0, n + l);
            head -= second * self.r;
            let mut head = out.rows_mut(0, n);
            head -= moved * w;
            out[n + l] -= w * radial;
        }
        out
    }
    fn unflatten(&self, d: &[f64]) -> Mat {
        let (n, k) = self.sizes();
        Mat::from_column_slice(n - k, k, &d[n..n + (n - k) * k])
    }
    fn moved(&self, d: &Vector) -> Result<Self> {
        // QR of Q + V D keeps the orientation, because its diagonal entries can be made positive.
        let (mut q, t) = mat::qr(&(&self.q + &self.v * self.unflatten(d.as_slice())));
        for (j, mut c) in q.column_iter_mut().enumerate() {
            if t[(j, j)] < 0.0 {
                c.neg_mut();
            }
        }
        let n = self.c.len();
        Self::new(self.x, self.w, &self.c + d.rows(0, n), q, self.r + d[d.len() - 1])
    }
}

/// The result of [`fit_round`].
pub struct RoundFit<P: FitPoints + ?Sized> {
    pub center: P::Vector,
    /// The directions of the flat that contains the round, as a unit blade.
    pub attitude: P::Blade,
    pub radius: P::Number,
    /// The weighted sum of the squared distances.
    pub squared_error: P::Number,
    pub is_converged: bool,
}
/// The round with the smallest sum of squared distances to the points.
///
/// `dimension` is the dimension of the flat that contains the round: 2 for a circle, 3 for a sphere. It is an error if the points do not decide the
/// round.
pub fn fit_round<P: FitPoints + ?Sized>(points: &P, dimension: usize, weights: Option<&[f64]>) -> Result<RoundFit<P>> {
    let (d, w) = read(points, weights)?;
    let (n, k) = (d.x.nrows(), dimension);
    if !(1..=n).contains(&k) {
        return value_err(format!("the dimension must be from 1 to {n}"));
    }
    let undecided = || value_err("the points do not decide the round");
    let total = w.sum();
    let origin = &d.x * &w / total;
    let centered = minus_column(&d.x, &origin);
    let unit = (centered.column_iter().zip(w.iter()).map(|(x, w)| w * x.norm_squared()).sum::<f64>() / total).sqrt();
    if unit == 0.0 {
        return undecided();
    }
    let (x, roots) = (centered / unit, w.map(f64::sqrt));
    let q = main_directions(&mat::scale_cols(&x, &roots), &[], k)?.q;
    // The start is linear: 2 c·a + (r² − c²) = a² for the coordinates a in the flat.
    let a = q.transpose() * &x;
    let m = a.ncols();
    let lhs = Mat::from_fn(m, k + 1, |i, j| roots[i] * if j < k { 2.0 * a[(j, i)] } else { 1.0 });
    let rhs = Vector::from_fn(m, |i, _| roots[i] * a.column(i).norm_squared());
    let (s, rank) = minimum_norm_solution(&lhs, &rhs, 1e-10);
    if rank != k + 1 {
        return undecided();
    }
    let c = s.rows(0, k).into_owned();
    let start = Round::new(&x, &w, &q * &c, q, (s[k] + c.norm_squared()).max(0.0).sqrt())?;
    let options = LeastSquaresOptions { size: total.sqrt(), ..Default::default() };
    let result = least_squares(|f: &Round| Ok((f.residuals(), f.jacobian())), |f| Ok(f.residuals()), |f, d| f.moved(d), start, options)?;
    let mut best = result.state;
    for _ in 0..2 {
        // Newton steps give the last digits.
        let h = best.hessian();
        let values = mat::eigvalsh(&h);
        if !(values[0] > SEPARATION * values[values.len() - 1]) {
            return undecided();
        }
        best = best.moved(&-mat::solve_vec(&h, &best.gradient())?)?;
    }
    let h = best.hessian();
    let rates: Vec<Vector> = d.dx.iter().map(|dx| Ok(-mat::solve_vec(&h, &best.gradient_rates(&(dx / unit)))?)).collect::<Result<_>>()?;
    // The gradient by the round is zero, so only the points change the error: Σ w ((ρ − r) u·Qᵀx' + b·Vᵀx').
    let toward = &best.q * mat::scale_cols(&best.u, &best.rho.map(|x| x - best.r)) + &best.v * &best.b;
    let toward = mat::scale_cols(&toward, &(&w * (2.0 * unit)));
    let derror: Vec<f64> = d.dx.iter().map(|dx| toward.dot(dx)).collect();
    // The rates are for the coordinates with the unit 1/unit, and the origin stays fixed.
    let turns: Vec<Mat> = rates.iter().map(|s| &best.v * best.unflatten(s.as_slice())).collect();
    let dradius: Vec<f64> = rates.iter().map(|s| unit * s[s.len() - 1]).collect();
    Ok(RoundFit {
        center: P::vector_result(&d.space, origin + &best.c * unit, rates.iter().map(|s| s.rows(0, n) * unit).collect())?,
        attitude: P::blade_result(&d.space, &best.q, &turns)?,
        radius: P::number_result(unit * best.r, &dradius),
        squared_error: P::number_result(unit * unit * best.residuals().norm_squared(), &derror),
        is_converged: result.is_converged,
    })
}
