//! Differential forms: an alternating form at every point of a flat space (port of `forms/differential.py`).
use std::fmt;
use std::sync::Arc;

use super::alternating::{constants, hodge, inverse_metric_rows, lower, raise, volume_components, AlternatingForm};
use crate::algebra::{GeometricAlgebra, Multivector};
use crate::calculus::integration::{AdaptiveOptions, IntegralEstimate, IntegrationDomain, Order, QuadratureRule};
use crate::calculus::operators::{directional, Evaluation};
use crate::calculus::{higher_differential, outermorphism, IntoJet, MultivectorJet, ScalarJet, Truncation};
use crate::error::{value_err, Result};
use crate::mat;

type Field = Arc<dyn Fn(&MultivectorJet) -> Result<MultivectorJet> + Send + Sync>;

/// An alternating form of a fixed degree at every point.
///
/// The components are a function of the position vector on [`MultivectorJet`]s, as for the operators of [`crate::calculus`]. So the exterior derivative is
/// exact, and it can be applied again. A clone shares the function.
///
/// The exterior derivative, the wedge product, the pullback and the integral do not need a metric. Only the codifferential, the Laplacian, the Hodge dual and
/// the conversions from and to fields do. Forms have up to 2ⁿ components, so they are for small dimensions.
///
/// ```
/// use nuga::algebra::GeometricAlgebra;
/// use nuga::calculus::{integration::IntegrationDomain, MultivectorJet};
/// use nuga::forms::DifferentialForm;
/// let ga = GeometricAlgebra::from_signature(2, 0, 0)?;
/// // x dy − y dx is twice the area by Stokes' theorem
/// let form = DifferentialForm::from_functions(&ga, 1, vec![(vec![0], Box::new(|x| Ok(-x.get(&[1])))), (vec![1], Box::new(|x| Ok(x.get(&[0]))))])?;
/// let axes = [ga.vector(&[2.0, 0.0])?, ga.vector(&[0.0, 1.0])?];
/// let ellipse = IntegrationDomain::curve(move |t| MultivectorJet::combination(&[t.cos(), t.sin()], &axes), 0.0, 2.0 * std::f64::consts::PI, true)?;
/// assert!((form.integrate(&ellipse, 8)? - 4.0 * std::f64::consts::PI).abs() < 1e-12);
/// # Ok::<(), nuga::NugaError>(())
/// ```
#[derive(Clone)]
pub struct DifferentialForm {
    algebra: GeometricAlgebra,
    degree: usize,
    components: Field,
}
impl fmt::Debug for DifferentialForm {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "DifferentialForm(degree={}, dimension={})", self.degree, self.dimension())
    }
}

/// A function of the position with real values.
pub type ScalarField = Box<dyn Fn(&MultivectorJet) -> Result<ScalarJet> + Send + Sync>;

fn units(algebra: &GeometricAlgebra) -> Result<Vec<Multivector>> {
    algebra.vectors(&mat::eye(algebra.dimension().unwrap_or(0)))
}
fn contracted(a: &Multivector, b: &MultivectorJet) -> Result<MultivectorJet> {
    b.map(|c| a.elcp(c))
}

impl DifferentialForm {
    // ------------------------------------------------------------------------------------------------------ factories

    /// `components(x)` returns the components of the form at x as the coefficients of a k-vector, see [`AlternatingForm`].
    pub fn new(algebra: impl Into<GeometricAlgebra>, degree: usize, components: impl Fn(&MultivectorJet) -> Result<MultivectorJet> + Send + Sync + 'static) -> Result<Self> {
        let algebra = algebra.into();
        let Some(n) = algebra.dimension() else { return value_err("differential forms need an algebra with a fixed dimension") };
        if degree > n {
            return value_err("the degree is between 0 and the dimension");
        }
        Ok(DifferentialForm { algebra, degree, components: Arc::new(components) })
    }
    /// A function with real values as a form of degree 0.
    pub fn function(algebra: impl Into<GeometricAlgebra>, f: impl Fn(&MultivectorJet) -> Result<ScalarJet> + Send + Sync + 'static) -> Result<Self> {
        let algebra = algebra.into();
        let ga = algebra.clone();
        Self::new(algebra, 0, move |x| Ok(MultivectorJet::from_scalar_jet(&ga, &f(x)?)))
    }
    /// The same form at every point.
    pub fn constant(form: &AlternatingForm) -> Result<Self> {
        let c = form.components().clone();
        Self::new(form.algebra(), form.degree(), move |x| Ok(x.constant_like(&c)))
    }
    /// `Σ f_ij…(x) dx^i ∧ dx^j ∧ …` from the functions f.
    pub fn from_functions(algebra: impl Into<GeometricAlgebra>, degree: usize, components: Vec<(Vec<usize>, ScalarField)>) -> Result<Self> {
        let algebra = algebra.into();
        let blades = components.iter().map(|(i, _)| Ok(AlternatingForm::from_components(&algebra, degree, &[(i.as_slice(), 1.0)])?.components().clone())).collect::<Result<Vec<_>>>()?;
        Self::new(algebra, degree, move |x| {
            let mut total = x.scalar_like(0.0);
            for (blade, (_, f)) in blades.iter().zip(&components) {
                total = total.add(&x.constant_like(blade).times_jet(&f(x)?)?)?;
            }
            Ok(total)
        })
    }
    /// The form of a field of k-vectors by the inner product. For a vector field F it is `v ↦ F·v`, and its integral along a curve is the work of F.
    pub fn from_field(algebra: impl Into<GeometricAlgebra>, degree: usize, field: impl Fn(&MultivectorJet) -> Result<MultivectorJet> + Send + Sync + 'static) -> Result<Self> {
        Self::new(algebra, degree, move |x| lower(&field(x)?))
    }
    /// The form of degree n − 1 whose integral over a hypersurface is the flux of a vector field. `∫_∂V flux = ∫_V ∂·F vol`.
    ///
    /// A surface has the orientation of its normal N if N followed by its tangent vectors has the orientation of the space.
    pub fn flux(algebra: impl Into<GeometricAlgebra>, field: impl Fn(&MultivectorJet) -> Result<MultivectorJet> + Send + Sync + 'static) -> Result<Self> {
        let algebra = algebra.into();
        let volume = volume_components(&algebra)?;
        let n = algebra.dimension().unwrap_or(0);
        Self::new(algebra, n - 1, move |x| field(x)?.elcp(&volume))
    }

    // -------------------------------------------------------------------------------------------------- values, algebra

    pub fn algebra(&self) -> &GeometricAlgebra {
        &self.algebra
    }
    /// The dimension of the curves, surfaces or solids that the form is for.
    pub fn degree(&self) -> usize {
        self.degree
    }
    fn dimension(&self) -> usize {
        self.algebra.dimension().unwrap_or(0)
    }
    /// The components at a point that carries derivatives.
    pub fn components(&self, x: &MultivectorJet) -> Result<MultivectorJet> {
        (self.components)(x)
    }
    /// The components at x, a k-vector.
    fn components_at(&self, x: &Multivector) -> Result<Multivector> {
        higher_differential(|y| self.components(y), x, x, 0)
    }
    /// The form at a point.
    pub fn at(&self, x: &Multivector) -> Result<AlternatingForm> {
        AlternatingForm::new(self.components_at(x)?, self.degree)
    }
    fn with(&self, degree: usize, components: impl Fn(&Self, &MultivectorJet) -> Result<MultivectorJet> + Send + Sync + 'static) -> Self {
        let this = self.clone();
        DifferentialForm { algebra: self.algebra.clone(), degree, components: Arc::new(move |x| components(&this, x)) }
    }
    fn zero(&self, degree: usize) -> Self {
        let zero = self.algebra.zero();
        self.with(degree, move |_, x| Ok(x.constant_like(&zero)))
    }
    pub fn add(&self, other: &Self) -> Result<Self> {
        if other.algebra.dimension() != self.algebra.dimension() || other.degree != self.degree {
            return value_err("the forms have different degrees or dimensions");
        }
        let other = other.clone();
        Ok(self.with(self.degree, move |a, x| a.components(x)?.add(&other.components(x)?)))
    }
    pub fn sub(&self, other: &Self) -> Result<Self> {
        self.add(&other.times(-1.0))
    }
    pub fn times(&self, factor: f64) -> Self {
        self.with(self.degree, move |a, x| Ok(a.components(x)?.times(factor)))
    }
    /// The product with a function of the position that has real values.
    pub fn times_function(&self, factor: impl Fn(&MultivectorJet) -> Result<ScalarJet> + Send + Sync + 'static) -> Self {
        self.with(self.degree, move |a, x| a.components(x)?.times_jet(&factor(x)?))
    }
    /// `α ∧ β`.
    pub fn wedge(&self, other: &Self) -> Self {
        let k = self.degree + other.degree;
        if k > self.dimension() {
            return self.zero(self.dimension());
        }
        let other = other.clone();
        self.with(k, move |a, x| a.components(x)?.op(&other.components(x)?))
    }
    /// `ι_F ω` for a vector field.
    pub fn interior(&self, field: impl Fn(&MultivectorJet) -> Result<MultivectorJet> + Send + Sync + 'static) -> Result<Self> {
        if self.degree == 0 {
            return value_err("a form of degree 0 has no interior product");
        }
        Ok(self.with(self.degree - 1, move |a, x| field(x)?.elcp(&a.components(x)?)))
    }

    // ------------------------------------------------------------------------------------------------------ derivatives

    /// `dω`. By Stokes' theorem its integral over a domain is the integral of ω over the boundary. `d(dω) = 0`.
    pub fn exterior_derivative(&self) -> Result<Self> {
        if self.degree == self.dimension() {
            return Ok(self.zero(self.degree));
        }
        let basis = units(&self.algebra)?;
        Ok(self.with(self.degree + 1, move |a, x| {
            let mut total = x.scalar_like(0.0);
            for (e, r) in basis.iter().zip(directional(|y| a.components(y), x, &basis)?) {
                total = total.add(&r.map(|c| e.op(c))?)?;
            }
            Ok(total)
        }))
    }
    /// `δω`, of degree k − 1. For the form of a vector field F it is `−∂·F`. It is the adjoint of d.
    pub fn codifferential(&self) -> Result<Self> {
        if self.degree == 0 {
            return Ok(self.zero(0));
        }
        let (basis, rows) = (units(&self.algebra)?, inverse_metric_rows(&self.algebra)?);
        Ok(self.with(self.degree - 1, move |a, x| {
            let mut total = x.scalar_like(0.0);
            for (up, r) in rows.iter().zip(directional(|y| a.components(y), x, &basis)?) {
                total = total.sub(&contracted(up, &r)?)?;
            }
            Ok(total)
        }))
    }
    /// `∂²ω = −(dδ + δd)ω`, the Laplacian of every component. It has the sign of the usual Laplacian of functions.
    pub fn laplacian(&self) -> Result<Self> {
        if self.degree == 0 {
            return Ok(self.exterior_derivative()?.codifferential()?.times(-1.0));
        }
        let mut total = self.codifferential()?.exterior_derivative()?;
        if self.degree < self.dimension() {
            total = total.add(&self.exterior_derivative()?.codifferential()?)?;
        }
        Ok(total.times(-1.0))
    }
    /// `⋆ω`, see [`AlternatingForm::hodge_dual`].
    pub fn hodge_dual(&self) -> Self {
        self.with(self.dimension() - self.degree, |a, x| hodge(&a.components(x)?))
    }
    /// The field of k-vectors whose [`from_field`](Self::from_field) is ω.
    pub fn to_field(&self) -> impl Fn(&MultivectorJet) -> Result<MultivectorJet> + Send + Sync + 'static {
        let this = self.clone();
        move |x| raise(&this.components(x)?)
    }
    /// `f*ω` along a map `y ↦ f(y)` from the given algebra or space, such as a change of coordinates. The integral of `f*ω` over a domain is the integral of ω
    /// over the image of the domain.
    pub fn pull_back(&self, map: impl Fn(&MultivectorJet) -> Result<MultivectorJet> + Send + Sync + 'static, algebra: impl Into<GeometricAlgebra>) -> Result<Self> {
        let algebra = algebra.into();
        let Some(m) = algebra.dimension().filter(|m| self.degree <= *m) else {
            return value_err("the pullback is zero, because the degree is larger than the dimension of the space of y");
        };
        let (this, n, basis, truncation) = (self.clone(), self.dimension(), units(&algebra)?, Truncation::directions(m));
        Self::new(algebra, self.degree, move |y| {
            let terms = basis.iter().enumerate().map(|(i, d)| (i + 1, d as &dyn IntoJet)).collect();
            let r = Evaluation::new(|y| map(&y[0]), &truncation, &[(y, terms)])?;
            let columns = (1..=m).map(|k| r.derivative::<MultivectorJet>(k)).collect::<Result<Vec<_>>>()?;
            let units = constants(y, &basis);
            let mut rows = vec![];
            for i in 0..n {
                let mut row = y.scalar_like(0.0);
                for (e, c) in units.iter().zip(&columns) {
                    row = row.add(&e.times_jet(&c.get(&[i]))?)?;
                }
                rows.push(row);
            }
            outermorphism(&rows, &this.components(&r.derivative::<MultivectorJet>(0)?)?)
        })
    }

    // -------------------------------------------------------------------------------------------------------- integrals

    fn check_domain(&self, domain: &IntegrationDomain) -> Result<()> {
        if domain.dimension() != self.degree || domain.algebra().dimension() != self.algebra.dimension() {
            return value_err(format!("a form of degree {0} needs a domain with {0} dimensions in the same space", self.degree));
        }
        Ok(())
    }
    /// `∫ ω` over an oriented domain with the dimension of the degree.
    pub fn integrate(&self, domain: &IntegrationDomain, order: impl Into<Order>) -> Result<f64> {
        self.check_domain(domain)?;
        domain.integrate_directed(|x, blade| self.components_at(x)?.reverse().esp(blade), order)
    }
    /// The integral with an error estimate.
    pub fn integrate_adaptive(&self, domain: &IntegrationDomain, options: &AdaptiveOptions) -> Result<IntegralEstimate> {
        self.check_domain(domain)?;
        domain.integrate_directed_adaptive(|x, blade| self.components_at(x)?.reverse().esp(blade), options)
    }
    /// Whether `dω` is zero at the given points, relative to the size of ω and its derivatives. This is a test at these points and not a proof.
    pub fn is_closed(&self, points: &[Multivector], tolerance: f64) -> Result<bool> {
        let basis = units(&self.algebra)?;
        for x in points {
            let (mut total, mut size) = (self.algebra.zero(), self.components_at(x)?.enorm());
            for (e, r) in basis.iter().zip(directional(|y| self.components(y), x, &basis)?) {
                total = total.add(&e.op(&r)?)?;
                size += r.enorm();
            }
            if !(total.enorm() <= tolerance * size) {
                return Ok(false);
            }
        }
        Ok(true)
    }
    /// A form α with `dα = ω` for a closed form ω, by the formula of Poincaré. For the form of a conservative field it is the potential with the value 0 at the
    /// center.
    ///
    /// ω must be closed and smooth on all segments from the center to the points of interest. α is an integral over the segment with `order` Gauss nodes, for
    /// example 16, so it is exact if the components are polynomials with a degree up to `2·order − k`.
    pub fn potential(&self, center: &Multivector, order: usize) -> Result<Self> {
        if self.degree == 0 {
            return value_err("a form of degree 0 has no potential");
        }
        let (center, rule) = (center.clone(), QuadratureRule::gauss_legendre(order)?);
        Ok(self.with(self.degree - 1, move |a, x| {
            let d = x.sub(&center)?;
            let mut total = x.scalar_like(0.0);
            for (t, w) in rule.nodes.iter().zip(&rule.weights) {
                let value = a.components(&d.times(t[0]).add(&center)?)?;
                total = total.add(&d.elcp(&value)?.times(w * t[0].powi(a.degree as i32 - 1)))?;
            }
            Ok(total)
        }))
    }
}
