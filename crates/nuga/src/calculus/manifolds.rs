//! Curved surfaces of any dimension as vector manifolds: tangent spaces, derivatives of fields, and curvature (port of
//! `calculus/manifolds.py`).
//!
//! The definitions are those of Hestenes and Sobczyk, *Clifford Algebra to Geometric Calculus*, chapters 4 and 5. A surface is
//! given by a parametrisation or by equations, and every quantity belongs to one of its points.
//!
//! ```
//! use nuga::algebra::GeometricAlgebra;
//! use nuga::calculus::{MultivectorJet, VectorManifold};
//! let ga = GeometricAlgebra::from_signature(3, 0, 0)?;
//! let sphere = VectorManifold::from_equations(|x: &MultivectorJet| Ok(vec![x.sp(x)? - 1.0]), None);
//! let p = sphere.at(&ga.vector(&[0.0, 0.0, 1.0])?)?;
//! let t = p.tangent_vectors()?;
//! assert!((p.sectional_curvature(&t[0], &t[1])? - 1.0).abs() < 1e-14);
//! # Ok::<(), nuga::NugaError>(())
//! ```
//!
//! The results are exact up to rounding. The metric can be indefinite, but the tangent space must not contain a null vector that
//! is orthogonal to it. The cost grows as 2ⁿ, because fields are multivectors.
use super::multivector_jet::MultivectorJet;
use super::operators::{MultivectorResult, Part};
use super::scalar_jet::ScalarJet;
use super::truncation::Truncation;
use crate::algebra::{GeometricAlgebra, Multivector};
use crate::error::{value_err, Result};
use crate::mat::{self, Mat, Vector};

const SINGULAR: f64 = 1e-12;

fn is_singular(a: &Mat) -> bool {
    let s = mat::singular_values(a);
    !s.is_empty() && !(s[s.len() - 1] > SINGULAR * s[0])
}
fn space_dimension(x: &Multivector, n: Option<usize>) -> Result<usize> {
    let Some(d) = n.or(x.algebra().dimension()) else { return value_err("the algebra has no fixed dimension; pass n") };
    if !x.is_k_vector(1) && !x.is_zero() {
        return value_err("the points of a surface are vectors");
    }
    Ok(d)
}
/// A gram matrix divided by the sizes of its vectors.
fn scaled(gram: &Mat, size: &[f64]) -> Mat {
    Mat::from_fn(gram.nrows(), gram.ncols(), |i, j| gram[(i, j)] / (size[i] * size[j]))
}
/// The unit vector orthogonal to m - 1 columns, or the frame of all orthogonal directions.
fn orthogonal_complement(columns: &Mat) -> Mat {
    let q = mat::qr(columns).0;
    let full = mat::complete_orthonormal(&q);
    mat::col_range(&full, columns.ncols(), columns.nrows())
}

/// A surface given by a function of its coordinates.
pub struct ParametricManifold<F> {
    f: F,
    dimension: usize,
    n: Option<usize>,
}
/// A surface on which a function is constant.
pub struct ImplicitManifold<F> {
    f: F,
    n: Option<usize>,
}
/// The factories of the surfaces in the vectors of a geometric algebra.
pub struct VectorManifold;

impl VectorManifold {
    /// The surface of the vectors `f(u_1, …, u_m)`. `n` is the dimension of the space, if the algebra has none.
    pub fn from_parametrization<F: Fn(&[ScalarJet]) -> Result<MultivectorJet>>(f: F, dimension: usize, n: Option<usize>) -> Result<ParametricManifold<F>> {
        if dimension < 1 {
            return value_err("the surface needs at least one dimension");
        }
        Ok(ParametricManifold { f, dimension, n })
    }
    /// The surface on which every number in `f(x)` is constant. Each number lowers the dimension of the surface by one, and the
    /// gradients must be independent.
    pub fn from_equations<F: Fn(&MultivectorJet) -> Result<Vec<ScalarJet>>>(f: F, n: Option<usize>) -> ImplicitManifold<F> {
        ImplicitManifold { f, n }
    }
}

impl<F: Fn(&[ScalarJet]) -> Result<MultivectorJet>> ParametricManifold<F> {
    /// The geometry at the point with these coordinates.
    pub fn at(&self, u: &[f64]) -> Result<ManifoldPoint> {
        let m = self.dimension;
        if u.len() != m {
            return value_err(format!("expected {m} coordinates"));
        }
        let truncation = Truncation::multilinear(2)?;
        let jet = |i: usize, j: usize| {
            let arguments: Vec<ScalarJet> =
                u.iter().enumerate().map(|(k, &c)| ScalarJet::wrap(&truncation, vec![c, (k == i) as u8 as f64, (k == j) as u8 as f64, 0.0])).collect();
            (self.f)(&arguments)
        };
        let mut position = None;
        let (mut tangents, mut curves, mut size) = (vec![], vec![Vector::zeros(0); m * m], 0);
        for i in 0..m {
            for j in i..m {
                let r = jet(i, j)?;
                if position.is_none() {
                    size = space_dimension(r.value(), self.n)?;
                    position = Some(r.value().clone());
                }
                if i == j {
                    tangents.push(r.derivative(1).to_vector(Some(size))?);
                }
                let c = r.derivative(3).to_vector(Some(size))?;
                curves[i * m + j] = c.clone();
                curves[j * m + i] = c;
            }
        }
        ManifoldPoint::new(position.unwrap(), mat::column_stack(&tangents, size), curves, Some(u.to_vec()))
    }
}

impl<F: Fn(&MultivectorJet) -> Result<Vec<ScalarJet>>> ImplicitManifold<F> {
    /// The geometry at the point x. The surface goes through the given point, so the constants are the values of f there.
    pub fn at(&self, x: &Multivector) -> Result<ManifoldPoint> {
        let size = space_dimension(x, self.n)?;
        let algebra = x.algebra();
        let metric = algebra.metric_matrix(Some(size))?;
        let values = (self.f)(&MultivectorJet::from_directions(x, &algebra.vectors(&mat::eye(size))?)?)?;
        let c = values.len();
        let slopes = Mat::from_fn(c, size, |i, k| values[i].derivative(k + 1));
        if c >= size {
            return value_err("there are too many equations for a surface");
        }
        let scale: Vec<f64> = slopes.row_iter().map(|r| r.norm()).collect();
        if scale.contains(&0.0) || is_singular(&Mat::from_fn(c, size, |i, k| slopes[(i, k)] / scale[i])) {
            return value_err("the gradients of the equations are zero or dependent, so the surface has no tangent space");
        }
        if is_singular(&metric) {
            return value_err("the curvature of a surface needs a metric that is not degenerate");
        }
        let normals = mat::solve(&metric, &slopes.transpose())?;
        let mut tangents = orthogonal_complement(&slopes.transpose());
        let m = size - c;
        if mat::det(&mat::hstack(&[&normals, &tangents], size)) < 0.0 {
            tangents.column_mut(m - 1).neg_mut();
        }
        // A curve in the surface has f'' = 0, so the normal part of its acceleration follows from the second derivatives.
        let gram = &slopes * &normals;
        if is_singular(&scaled(&gram, &scale)) {
            return value_err("the tangent space contains a null vector that is orthogonal to it");
        }
        let weights = -(&normals * mat::inv(&gram)?);
        let truncation = Truncation::multilinear(2)?;
        let vectors = algebra.vectors(&tangents)?;
        let mut curves = vec![Vector::zeros(0); m * m];
        for i in 0..m {
            for j in i..m {
                let r = (self.f)(&MultivectorJet::new(&truncation, vec![x.clone(), vectors[i].clone(), vectors[j].clone(), algebra.zero()])?)?;
                let curve = &weights * Vector::from_iterator(c, r.iter().map(|v| v.derivative(3)));
                curves[i * m + j] = curve.clone();
                curves[j * m + i] = curve;
            }
        }
        ManifoldPoint::new(x.clone(), tangents, curves, None)
    }
}

/// The principal curvatures of a hypersurface, from the largest to the smallest.
#[derive(Clone, Debug)]
pub struct PrincipalCurvatures {
    pub values: Vec<f64>,
    /// The orthogonal unit vectors of the principal directions.
    pub directions: Vec<Multivector>,
}

/// The tangent space and the curvature of a surface at one point.
///
/// Arguments that are vectors are projected onto the tangent space first. A field is a function of the position vector x; on a
/// surface with a parametrisation the `..._of_coordinates` methods take functions of the coordinates.
#[derive(Clone, Debug)]
pub struct ManifoldPoint {
    position: Multivector,
    coordinates: Option<Vec<f64>>,
    t: Mat,
    n: usize,
    m: usize,
    metric: Mat,
    gram: Mat,
    inverse: Mat,
    reciprocal: Mat,
    /// Christoffel symbols: `christoffel[k][(i, j)]`.
    christoffel: Vec<Mat>,
    /// The second fundamental form: vector `second[i * m + j]`.
    second: Vec<Vector>,
    curves: Vec<Vector>,
    volume: f64,
    tangent_blade: Multivector,
    blade_inverse: Multivector,
}

impl ManifoldPoint {
    fn new(position: Multivector, t: Mat, curves: Vec<Vector>, coordinates: Option<Vec<f64>>) -> Result<Self> {
        let algebra = position.algebra().clone();
        let (n, m) = t.shape();
        let metric = algebra.metric_matrix(Some(n))?;
        let gram = t.transpose() * &metric * &t;
        let size: Vec<f64> = t.column_iter().map(|c| c.norm()).collect();
        if size.contains(&0.0) || is_singular(&Mat::from_fn(n, m, |i, j| t[(i, j)] / size[j])) {
            return value_err("the tangent vectors are dependent at this point, so the surface has no tangent space there");
        }
        if is_singular(&scaled(&gram, &size)) {
            return value_err("the tangent space contains a null vector that is orthogonal to it");
        }
        let gram = (&gram + gram.transpose()) * 0.5;
        let inverse = mat::inv(&gram)?;
        let inverse = (&inverse + inverse.transpose()) * 0.5;
        let reciprocal = &t * &inverse;
        // The tangent parts of the accelerations are the Christoffel symbols, the normal parts the second fundamental form.
        let raise = (&metric * &reciprocal).transpose();
        let components: Vec<Vector> = curves.iter().map(|c| &raise * c).collect();
        let christoffel = (0..m).map(|k| Mat::from_fn(m, m, |i, j| components[i * m + j][k])).collect();
        let second = curves.iter().zip(&components).map(|(c, k)| c - &t * k).collect();
        let volume = mat::det(&gram).abs().sqrt();
        let tangent_blade = algebra.outer_product(&algebra.vectors(&t)?)?.divide(volume);
        let blade_inverse = tangent_blade.reverse().divide(tangent_blade.norm_squared());
        Ok(ManifoldPoint { position, coordinates, t, n, m, metric, gram, inverse, reciprocal, christoffel, second, curves, volume, tangent_blade, blade_inverse })
    }

    // ------------------------------------------------------------------------------------------------ tangent space

    pub fn position(&self) -> &Multivector {
        &self.position
    }
    pub fn algebra(&self) -> &GeometricAlgebra {
        self.position.algebra()
    }
    /// The dimension of the surface.
    pub fn dimension(&self) -> usize {
        self.m
    }
    /// The unit blade of the tangent space, with the orientation of the coordinates. For equations it has the orientation in which
    /// the gradients and the tangent blade together give the orientation of the space.
    pub fn tangent_blade(&self) -> &Multivector {
        &self.tangent_blade
    }
    /// A basis of the tangent space: the derivatives by the coordinates, or for equations an orthonormal basis in the Euclidean
    /// metric.
    pub fn tangent_vectors(&self) -> Result<Vec<Multivector>> {
        self.algebra().vectors(&self.t)
    }
    /// The reciprocal vectors of [`tangent_vectors`](Self::tangent_vectors).
    pub fn reciprocal_vectors(&self) -> Result<Vec<Multivector>> {
        self.algebra().vectors(&self.reciprocal)
    }
    /// The metric of the surface in the basis [`tangent_vectors`](Self::tangent_vectors).
    pub fn gram_matrix(&self) -> &Mat {
        &self.gram
    }
    fn normal_vector(&self) -> Result<Vector> {
        if self.m + 1 != self.n {
            return value_err("only a hypersurface has one normal");
        }
        // The Euclidean complement of the tangent vectors is M N.
        let q = mat::col(&orthogonal_complement(&self.t), 0);
        let v = mat::solve_vec(&self.metric, &q)?;
        let v = &v / v.dot(&(&self.metric * &v)).abs().sqrt();
        let frame = mat::hstack(&[&Mat::from_column_slice(self.n, 1, v.as_slice()), &self.t], self.n);
        Ok(if mat::det(&frame) < 0.0 { -v } else { v })
    }
    /// The unit normal N of a hypersurface. `N ∧ tangent_blade` has the orientation of the space.
    pub fn normal(&self) -> Result<Multivector> {
        self.vector(&self.normal_vector()?)
    }
    /// The projection of a multivector onto the tangent space.
    pub fn project(&self, a: &Multivector) -> Result<Multivector> {
        a.lcp(&self.tangent_blade)?.gp(&self.blade_inverse)
    }
    /// The components of the tangent part of a vector in the basis of the tangent vectors.
    fn components(&self, a: &Multivector) -> Result<Vector> {
        Ok(self.reciprocal.transpose() * (&self.metric * a.to_vector(Some(self.n))?))
    }
    fn vector(&self, x: &Vector) -> Result<Multivector> {
        self.algebra().vector(x.as_slice())
    }

    // -------------------------------------------------------------------------------------------- derivatives of fields

    /// The field on a curve or surface in the manifold. `first` has pairs of a coefficient and a tangent vector.
    fn position_jet(&self, truncation: &Truncation, first: &[(usize, usize)], mixed: Option<&Vector>) -> Result<MultivectorJet> {
        let mut c = vec![self.algebra().zero(); truncation.size()];
        c[0] = self.position.clone();
        for &(index, i) in first {
            c[index] = self.vector(&mat::col(&self.t, i))?;
        }
        if let Some(v) = mixed {
            c[3] = self.vector(v)?;
        }
        MultivectorJet::new(truncation, c)
    }
    fn coordinate_jets(&self, truncation: &Truncation, first: &[(usize, usize)]) -> Result<Vec<ScalarJet>> {
        let Some(u) = &self.coordinates else { return value_err("a surface given by equations has no coordinates") };
        Ok(u.iter()
            .enumerate()
            .map(|(k, &v)| {
                let mut c = vec![0.0; truncation.size()];
                c[0] = v;
                for &(index, i) in first {
                    c[index] = (k == i) as u8 as f64;
                }
                ScalarJet::wrap(truncation, c)
            })
            .collect())
    }
    fn along_all(&self) -> (Truncation, Vec<(usize, usize)>) {
        (Truncation::directions(self.m), (0..self.m).map(|i| (i + 1, i)).collect())
    }
    fn rates<R: MultivectorResult>(&self, r: R) -> Vec<Multivector> {
        (1..=self.m).map(|k| R::as_multivector(self.algebra(), r.derivative_of(k))).collect()
    }
    fn position_rates<R: MultivectorResult>(&self, field: impl Fn(&MultivectorJet) -> Result<R>) -> Result<Vec<Multivector>> {
        let (truncation, first) = self.along_all();
        Ok(self.rates(field(&self.position_jet(&truncation, &first, None)?)?))
    }
    fn coordinate_rates<R: MultivectorResult>(&self, field: impl Fn(&[ScalarJet]) -> Result<R>) -> Result<Vec<Multivector>> {
        let (truncation, first) = self.along_all();
        Ok(self.rates(field(&self.coordinate_jets(&truncation, &first)?)?))
    }
    fn along(&self, rates: &[Multivector], a: &Multivector, covariant: bool) -> Result<Multivector> {
        let mut total = self.algebra().zero();
        for (c, d) in self.components(a)?.iter().zip(rates) {
            total = total.add(&d.times(*c))?;
        }
        if covariant { self.project(&total) } else { Ok(total) }
    }
    fn contracted(&self, rates: &[Multivector], part: Part, covariant: bool) -> Result<Multivector> {
        let mut total = self.algebra().zero();
        for (up, d) in self.reciprocal_vectors()?.iter().zip(rates) {
            total = total.add(&match part {
                Part::Full => up.gp(d)?,
                Part::Inner => up.lcp(d)?,
                Part::Outer => up.op(d)?,
            })?;
        }
        if covariant { self.project(&total) } else { Ok(total) }
    }
    /// `a·∂F`, the derivative of a field along a tangent vector. With `covariant` it is projected onto the tangent space.
    pub fn directional_derivative<R: MultivectorResult>(&self, field: impl Fn(&MultivectorJet) -> Result<R>, a: &Multivector, covariant: bool) -> Result<Multivector> {
        self.along(&self.position_rates(field)?, a, covariant)
    }
    pub fn directional_derivative_of_coordinates<R: MultivectorResult>(&self, field: impl Fn(&[ScalarJet]) -> Result<R>, a: &Multivector, covariant: bool) -> Result<Multivector> {
        self.along(&self.coordinate_rates(field)?, a, covariant)
    }
    /// `∂F = Σ x^i ∂_i F` for the tangent vectors x_i of the surface and their reciprocal vectors, or its inner or outer part. With
    /// `covariant` the result is projected onto the tangent space, which gives the derivative ∇F of a field in the surface.
    pub fn vector_derivative<R: MultivectorResult>(&self, field: impl Fn(&MultivectorJet) -> Result<R>, part: Part, covariant: bool) -> Result<Multivector> {
        self.contracted(&self.position_rates(field)?, part, covariant)
    }
    pub fn vector_derivative_of_coordinates<R: MultivectorResult>(&self, field: impl Fn(&[ScalarJet]) -> Result<R>, part: Part, covariant: bool) -> Result<Multivector> {
        self.contracted(&self.coordinate_rates(field)?, part, covariant)
    }
    /// The gradient of a function with real values, a tangent vector.
    pub fn gradient(&self, field: impl Fn(&MultivectorJet) -> Result<ScalarJet>) -> Result<Multivector> {
        self.vector_derivative(field, Part::Full, false)
    }
    /// `∇·F`, the covariant divergence of a field in the surface.
    pub fn divergence<R: MultivectorResult>(&self, field: impl Fn(&MultivectorJet) -> Result<R>) -> Result<Multivector> {
        self.vector_derivative(field, Part::Inner, true)
    }
    /// `∇∧F`, the covariant curl of a field in the surface.
    pub fn curl<R: MultivectorResult>(&self, field: impl Fn(&MultivectorJet) -> Result<R>) -> Result<Multivector> {
        self.vector_derivative(field, Part::Outer, true)
    }
    /// `∇·∇F`, the Laplacian of the covariant derivative. For a function with real values this is the Laplace-Beltrami operator, and
    /// the result has only a scalar part. The multivectors of the field must belong to the surface.
    pub fn laplacian<R: MultivectorResult>(&self, field: impl Fn(&MultivectorJet) -> Result<R>) -> Result<Multivector> {
        self.laplacian_of(|t, i, j| field(&self.position_jet(t, &[(1, i), (2, j)], Some(&self.curves[i * self.m + j]))?))
    }
    pub fn laplacian_of_coordinates<R: MultivectorResult>(&self, field: impl Fn(&[ScalarJet]) -> Result<R>) -> Result<Multivector> {
        self.laplacian_of(|t, i, j| field(&self.coordinate_jets(t, &[(1, i), (2, j)])?))
    }
    fn laplacian_of<R: MultivectorResult>(&self, evaluate: impl Fn(&Truncation, usize, usize) -> Result<R>) -> Result<Multivector> {
        let (m, algebra) = (self.m, self.algebra());
        let truncation = Truncation::multilinear(2)?;
        let mut first = vec![];
        let mut total = algebra.zero();
        for i in 0..m {
            for j in i..m {
                let r = evaluate(&truncation, i, j)?;
                let weight = self.inverse[(i, j)] * if i == j { 1.0 } else { 2.0 };
                total = total.add(&R::as_multivector(algebra, r.derivative_of(3)).times(weight))?;
                if i == j {
                    first.push(R::as_multivector(algebra, r.derivative_of(1)));
                }
            }
        }
        for (k, d) in first.iter().enumerate() {
            total = total.sub(&d.times(self.christoffel[k].dot(&self.inverse)))?;
        }
        if first.iter().all(|d| d.is_k_vector(0)) && total.is_k_vector(0) {
            return Ok(total);
        }
        // The projection turns with the tangent space: P ∂_i (P ∂_j F) = P ∂_i ∂_j F + P (∂_i P) ∂_j F.
        let square = self.tangent_blade.norm_squared();
        for i in 0..m {
            let mut up = algebra.zero();
            for (j, d) in first.iter().enumerate() {
                up = up.add(&d.times(self.inverse[(i, j)]))?;
            }
            let rate = self.blade_rate(&Vector::from_fn(m, |k, _| (k == i) as u8 as f64))?;
            total = total.add(&up.lcp(&rate)?.gp(&self.blade_inverse)?)?;
            total = total.add(&up.lcp(&self.tangent_blade)?.gp(&rate.reverse().divide(square))?)?;
        }
        self.project(&total)
    }
    /// `Σ_i a_i second[i, j]` as column j.
    fn turned(&self, a: &Vector) -> Mat {
        let mut out = Mat::zeros(self.n, self.m);
        for j in 0..self.m {
            for i in 0..self.m {
                out.column_mut(j).axpy(a[i], &self.second[i * self.m + j], 1.0);
            }
        }
        out
    }
    /// The derivative of the unit tangent blade along the tangent vector with components a.
    fn blade_rate(&self, a: &Vector) -> Result<Multivector> {
        let turned = self.turned(a);
        let mut total = self.algebra().zero();
        for j in 0..self.m {
            let mut columns = self.t.clone();
            columns.set_column(j, &turned.column(j));
            total = total.add(&self.algebra().outer_product(&self.algebra().vectors(&columns)?)?)?;
        }
        Ok(total.divide(self.volume))
    }

    // ------------------------------------------------------------------------------------------------------ curvature

    fn form(&self, x: &Vector, y: &Vector) -> Vector {
        self.turned(x) * y
    }
    fn normal_form(&self, v: &Vector) -> Mat {
        let lowered = &self.metric * v;
        Mat::from_fn(self.m, self.m, |i, j| self.second[i * self.m + j].dot(&lowered))
    }
    fn normal_or(&self, normal: Option<&Multivector>) -> Result<Vector> {
        match normal {
            None => self.normal_vector(),
            Some(v) => v.to_vector(Some(self.n)),
        }
    }
    /// The normal part of the derivative along a of a tangent field with the value b. It is symmetric.
    pub fn second_fundamental_form(&self, a: &Multivector, b: &Multivector) -> Result<Multivector> {
        self.vector(&self.form(&self.components(a)?, &self.components(b)?))
    }
    /// `S(a) = I⁻¹ a·∂I` for the unit tangent blade I: the angular velocity of the tangent space along a. The second fundamental form
    /// of a and b is `b·S(a)`.
    pub fn shape_bivector(&self, a: &Multivector) -> Result<Multivector> {
        Ok(self.blade_inverse.gp(&self.blade_rate(&self.components(a)?)?)?.grade(2))
    }
    /// The tangent part of `-a·∂N` for a field N of normal vectors, by default the unit normal of a hypersurface. Its inner product
    /// with a tangent vector b is `N·second_fundamental_form(a, b)`.
    pub fn shape_operator(&self, a: &Multivector, normal: Option<&Multivector>) -> Result<Multivector> {
        self.vector(&(&self.reciprocal * (self.normal_form(&self.normal_or(normal)?) * self.components(a)?)))
    }
    /// The eigenvalues and eigenvectors of the shape operator. The metric of the surface must be positive definite.
    pub fn principal_curvatures(&self, normal: Option<&Multivector>) -> Result<PrincipalCurvatures> {
        let v = self.normal_or(normal)?;
        if mat::eigvalsh(&self.gram)[0] <= 0.0 {
            return value_err("the principal curvatures need a surface with a positive definite metric");
        }
        let factor = mat::cholesky(&self.inverse)?;
        let (mut values, axes) = mat::eigh(&(factor.transpose() * self.normal_form(&v) * &factor));
        values.reverse();
        let mut directions = self.algebra().vectors(&(&self.t * (factor * axes)))?;
        directions.reverse();
        Ok(PrincipalCurvatures { values, directions })
    }
    fn trace(&self) -> Vector {
        let mut total = Vector::zeros(self.n);
        for i in 0..self.m {
            for j in 0..self.m {
                total.axpy(self.inverse[(i, j)], &self.second[i * self.m + j], 1.0);
            }
        }
        total
    }
    /// The mean of the second fundamental form, a normal vector. It is zero on a minimal surface.
    pub fn mean_curvature_vector(&self) -> Result<Multivector> {
        self.vector(&(self.trace() / self.m as f64))
    }
    /// The mean of the principal curvatures.
    pub fn mean_curvature(&self, normal: Option<&Multivector>) -> Result<f64> {
        Ok((self.trace() / self.m as f64).dot(&(&self.metric * self.normal_or(normal)?)))
    }
    /// The Riemann curvature as a linear map Ω of bivectors: `(∇_a ∇_b - ∇_b ∇_a) c = Ω(a∧b)·c` for constant coordinates. On a
    /// sphere with the radius r it is `a∧b / r²`.
    pub fn curvature_bivector(&self, a: &Multivector, b: &Multivector) -> Result<Multivector> {
        let (x, y) = (self.turned(&self.components(a)?), self.turned(&self.components(b)?));
        let w = x.transpose() * &self.metric * y;
        let w = &self.reciprocal * (&w - w.transpose()) * self.reciprocal.transpose();
        self.algebra().bivector(&((&w - w.transpose()) * 0.5))
    }
    /// The curvature of the surface in the plane of two tangent vectors. For a surface of dimension 2 it is the Gaussian curvature.
    pub fn sectional_curvature(&self, a: &Multivector, b: &Multivector) -> Result<f64> {
        let (x, y) = (self.components(a)?, self.components(b)?);
        let (xx, xy, yy) = (self.form(&x, &x), self.form(&x, &y), self.form(&y, &y));
        let g = &self.gram;
        let area = x.dot(&(g * &x)) * y.dot(&(g * &y)) - x.dot(&(g * &y)).powi(2);
        if area.abs() <= SINGULAR * x.norm_squared() * y.norm_squared() * mat::max_abs(g).powi(2) {
            return value_err("the sectional curvature needs two vectors that span a plane that is not degenerate");
        }
        Ok((xx.dot(&(&self.metric * yy)) - xy.dot(&(&self.metric * &xy))) / area)
    }
    fn ricci(&self) -> Mat {
        let m = self.m;
        let trace = &self.metric * self.trace();
        let lowered: Vec<Vector> = self.second.iter().map(|s| &self.metric * s).collect();
        Mat::from_fn(m, m, |i, j| {
            let mut sum = trace.dot(&self.second[i * m + j]);
            for k in 0..m {
                for l in 0..m {
                    sum -= self.second[i * m + k].dot(&lowered[j * m + l]) * self.inverse[(k, l)];
                }
            }
            sum
        })
    }
    /// The Ricci curvature `Ric(a, b)`.
    pub fn ricci_curvature(&self, a: &Multivector, b: &Multivector) -> Result<f64> {
        Ok(self.components(a)?.dot(&(self.ricci() * self.components(b)?)))
    }
    /// The trace of the Ricci curvature. For a surface of dimension 2 it is twice the Gaussian curvature.
    pub fn scalar_curvature(&self) -> f64 {
        self.ricci().dot(&self.inverse)
    }
}
