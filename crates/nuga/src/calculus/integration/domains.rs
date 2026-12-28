//! Oriented curves, surfaces and solids as domains of integration (port of `calculus/integration/domains.py`).
use std::collections::HashMap;
use std::fmt;
use std::sync::Arc;

use super::quadrature::QuadratureRule;
use crate::algebra::{GeometricAlgebra, Multivector};
use crate::calculus::{MultivectorJet, ScalarJet, Truncation};
use crate::error::{value_err, Result};
use crate::forms::BilinearForm;
use crate::mat::{self, Mat, Vector};
use crate::Space;

/// The number of Gauss nodes for every coordinate, or one number for each of them. A periodic coordinate gets four times as many nodes at equal distances.
///
/// The methods take any `impl Into<Order>`, such as `8` or `[32, 8]`. 8 is a good first choice.
#[derive(Clone, Debug)]
pub enum Order {
    All(usize),
    Each(Vec<usize>),
}
impl From<usize> for Order {
    fn from(n: usize) -> Self {
        Order::All(n)
    }
}
impl<const N: usize> From<[usize; N]> for Order {
    fn from(n: [usize; N]) -> Self {
        Order::Each(n.to_vec())
    }
}
impl From<&[usize]> for Order {
    fn from(n: &[usize]) -> Self {
        Order::Each(n.to_vec())
    }
}
impl Order {
    fn counts(&self, m: usize) -> Result<Vec<usize>> {
        match self {
            Order::All(n) => Ok(vec![*n; m]),
            Order::Each(n) if n.len() == m => Ok(n.clone()),
            _ => value_err(format!("expected one order for each of the {m} coordinates")),
        }
    }
    fn largest(&self) -> usize {
        match self {
            Order::All(n) => *n,
            Order::Each(n) => n.iter().copied().max().unwrap_or(0),
        }
    }
}

/// The values of a function that can be integrated: numbers, multivectors, matrices and pairs of these.
pub trait IntegralValue: Clone {
    fn plus(&self, other: &Self) -> Result<Self>;
    fn scaled(&self, s: f64) -> Self;
    /// The size that the error of an adaptive integral is compared with.
    fn size(&self) -> f64;
}
impl IntegralValue for f64 {
    fn plus(&self, other: &Self) -> Result<Self> {
        Ok(self + other)
    }
    fn scaled(&self, s: f64) -> Self {
        self * s
    }
    fn size(&self) -> f64 {
        self.abs()
    }
}
impl IntegralValue for Multivector {
    fn plus(&self, other: &Self) -> Result<Self> {
        self.add(other)
    }
    fn scaled(&self, s: f64) -> Self {
        self.times(s)
    }
    fn size(&self) -> f64 {
        self.enorm()
    }
}
impl IntegralValue for Mat {
    fn plus(&self, other: &Self) -> Result<Self> {
        if self.shape() != other.shape() {
            return value_err("the function returns matrices of different shapes");
        }
        Ok(self + other)
    }
    fn scaled(&self, s: f64) -> Self {
        self * s
    }
    fn size(&self) -> f64 {
        self.norm()
    }
}
impl<A: IntegralValue, B: IntegralValue> IntegralValue for (A, B) {
    fn plus(&self, other: &Self) -> Result<Self> {
        Ok((self.0.plus(&other.0)?, self.1.plus(&other.1)?))
    }
    fn scaled(&self, s: f64) -> Self {
        (self.0.scaled(s), self.1.scaled(s))
    }
    fn size(&self) -> f64 {
        self.0.size().hypot(self.1.size())
    }
}

/// An integral with an estimate of its error.
#[derive(Clone, Debug)]
pub struct IntegralEstimate<V = f64> {
    pub value: V,
    /// The estimated error. It compares every piece with its parts, so it is usually much larger than the real error.
    pub error: f64,
    /// The number of points at which the function was evaluated.
    pub evaluations: usize,
    /// Whether the estimated error is within the tolerance.
    pub converged: bool,
}
/// The tolerances of an adaptive integral.
#[derive(Clone, Debug)]
pub struct AdaptiveOptions {
    pub relative_tolerance: f64,
    pub absolute_tolerance: f64,
    pub order: Order,
    pub max_evaluations: usize,
}
impl Default for AdaptiveOptions {
    fn default() -> Self {
        AdaptiveOptions { relative_tolerance: 1e-10, absolute_tolerance: 1e-14, order: Order::All(8), max_evaluations: 200_000 }
    }
}

type Parametrization = Arc<dyn Fn(&[ScalarJet]) -> Result<MultivectorJet> + Send + Sync>;

/// One oriented piece.
#[derive(Clone)]
struct Cell {
    algebra: GeometricAlgebra,
    sign: f64,
    shape: Shape,
}
#[derive(Clone)]
enum Shape {
    /// The image of a box `[0, 1]^m` or of the simplex `u_i ≥ 0, Σ u_i ≤ 1`. The coordinates of the parametrization are `base + basis·u`.
    Mapped { map: Parametrization, base: Vector, basis: Mat, is_simplex: bool, periodic: Vec<bool> },
    /// A flat simplex with the given corners, one in each row.
    Flat(Vec<Vec<f64>>),
}

fn vector_value(x: &Multivector) -> Result<()> {
    if x.is_k_vector(1) { Ok(()) } else { value_err("the points of a domain are vectors") }
}
fn alternate(i: usize) -> f64 {
    if i % 2 == 0 { 1.0 } else { -1.0 }
}
fn without<T: Clone>(v: &[T], i: usize) -> Vec<T> {
    v.iter().enumerate().filter(|(j, _)| *j != i).map(|(_, x)| x.clone()).collect()
}
/// The two parts of a simplex that is cut in the middle of its longest edge.
fn halves(corners: &[Vec<f64>]) -> [Vec<Vec<f64>>; 2] {
    let (mut longest, mut edge) = (-1.0, (0, 0));
    for i in 0..corners.len() {
        for j in i + 1..corners.len() {
            let size: f64 = corners[i].iter().zip(&corners[j]).map(|(a, b)| (a - b) * (a - b)).sum();
            if size > longest {
                (longest, edge) = (size, (i, j));
            }
        }
    }
    let (i, j) = edge;
    let middle: Vec<f64> = corners[i].iter().zip(&corners[j]).map(|(a, b)| 0.5 * (a + b)).collect();
    let (mut a, mut b) = (corners.to_vec(), corners.to_vec());
    a[j] = middle.clone();
    b[i] = middle;
    [a, b]
}
/// The corners of a simplex of parameters, and the inverse.
fn corners_of(base: &Vector, basis: &Mat) -> Vec<Vec<f64>> {
    std::iter::once(base.as_slice().to_vec()).chain((0..basis.ncols()).map(|j| (base + basis.column(j)).as_slice().to_vec())).collect()
}
fn base_and_basis(corners: &[Vec<f64>]) -> (Vector, Mat) {
    let basis = Mat::from_fn(corners[0].len(), corners.len() - 1, |i, j| corners[j + 1][i] - corners[0][i]);
    (Vector::from_column_slice(&corners[0]), basis)
}

impl Cell {
    fn dimension(&self) -> usize {
        match &self.shape {
            Shape::Mapped { basis, .. } => basis.ncols(),
            Shape::Flat(corners) => corners.len() - 1,
        }
    }
    fn with(&self, sign: f64, shape: Shape) -> Cell {
        Cell { algebra: self.algebra.clone(), sign, shape }
    }
    fn flat_blade(&self, corners: &[Vec<f64>]) -> Result<Multivector> {
        let mut blade = self.algebra.scalar(self.sign);
        for c in &corners[1..] {
            let edge: Vec<f64> = c.iter().zip(&corners[0]).map(|(a, b)| a - b).collect();
            blade = blade.op(&self.algebra.vector(&edge)?)?;
        }
        Ok(blade)
    }
    /// The sum of `w f(x, blade)` for the position, the oriented blade of the tangent vectors and the weight at every node, and the number of nodes.
    fn integral<V: IntegralValue>(&self, f: &dyn Fn(&Multivector, &Multivector) -> Result<V>, order: &Order) -> Result<(V, usize)> {
        let m = self.dimension();
        let mut total: Option<V> = None;
        let mut add = |x: &Multivector, blade: &Multivector, w: f64| -> Result<()> {
            let v = f(x, blade)?.scaled(w);
            total = Some(match &total {
                None => v,
                Some(t) => t.plus(&v)?,
            });
            Ok(())
        };
        let count;
        match &self.shape {
            Shape::Mapped { map, base, basis, is_simplex, periodic } => {
                let rule = if m == 0 {
                    QuadratureRule::product(&[])
                } else if *is_simplex {
                    QuadratureRule::simplex(m, order.largest())?
                } else {
                    let each = order.counts(m)?.into_iter().zip(periodic);
                    QuadratureRule::product(&each.map(|(n, p)| if *p { QuadratureRule::periodic(4 * n) } else { QuadratureRule::gauss_legendre(n) }).collect::<Result<Vec<_>>>()?)
                };
                let truncation = Truncation::directions(m);
                for (u, w) in rule.nodes.iter().zip(&rule.weights) {
                    let at = base + basis * Vector::from_column_slice(u);
                    let arguments = (0..at.len()).map(|i| ScalarJet::new(&truncation, std::iter::once(at[i]).chain(basis.row(i).iter().copied()).collect()));
                    let x = map(&arguments.collect::<Result<Vec<_>>>()?)?;
                    vector_value(x.value())?;
                    let mut blade = self.algebra.scalar(self.sign);
                    for i in 1..=m {
                        blade = blade.op(&x.derivative(i))?;
                    }
                    add(x.value(), &blade, *w)?;
                }
                count = rule.weights.len();
            }
            Shape::Flat(corners) => {
                let blade = self.flat_blade(corners)?;
                let rule = if m == 0 { QuadratureRule::product(&[]) } else { QuadratureRule::simplex(m, order.largest())? };
                for (u, w) in rule.nodes.iter().zip(&rule.weights) {
                    let x: Vec<f64> = (0..corners[0].len()).map(|i| corners[0][i] + (0..m).map(|j| u[j] * (corners[j + 1][i] - corners[0][i])).sum::<f64>()).collect();
                    add(&self.algebra.vector(&x)?, &blade, *w)?;
                }
                count = rule.weights.len();
            }
        }
        Ok((total.expect("a rule has at least one node"), count))
    }
    fn faces(&self) -> Vec<Cell> {
        let m = self.dimension();
        match &self.shape {
            Shape::Flat(corners) => (0..=m).map(|i| self.with(self.sign * alternate(i), Shape::Flat(without(corners, i)))).collect(),
            Shape::Mapped { map, base, basis, is_simplex: true, .. } => {
                let corners = corners_of(base, basis);
                (0..=m)
                    .map(|i| {
                        let (base, basis) = base_and_basis(&without(&corners, i));
                        self.with(self.sign * alternate(i), Shape::Mapped { map: map.clone(), base, basis, is_simplex: m > 2, periodic: vec![false; m - 1] })
                    })
                    .collect()
            }
            Shape::Mapped { map, base, basis, periodic, .. } => {
                let mut out = vec![];
                for i in (0..m).filter(|&i| !periodic[i]) {
                    // The two faces of a periodic coordinate are the same and have opposite signs.
                    for (sign, base) in [(1.0, base + basis.column(i)), (-1.0, base.clone())] {
                        let shape = Shape::Mapped { map: map.clone(), base, basis: basis.clone().remove_column(i), is_simplex: false, periodic: without(periodic, i) };
                        out.push(self.with(sign * self.sign * alternate(i), shape));
                    }
                }
                out
            }
        }
    }
    fn split(&self) -> Vec<Cell> {
        let m = self.dimension();
        match &self.shape {
            Shape::Flat(corners) => halves(corners).map(|c| self.with(self.sign, Shape::Flat(c))).into(),
            Shape::Mapped { map, base, basis, is_simplex: true, periodic } => halves(&corners_of(base, basis))
                .map(|c| {
                    let (base, basis) = base_and_basis(&c);
                    self.with(self.sign, Shape::Mapped { map: map.clone(), base, basis, is_simplex: true, periodic: periodic.clone() })
                })
                .into(),
            Shape::Mapped { map, base, basis, .. } => {
                let half = basis * 0.5;
                (0..1usize << m)
                    .map(|k| {
                        let corner = Vector::from_fn(m, |i, _| (k >> (m - 1 - i) & 1) as f64);
                        self.with(self.sign, Shape::Mapped { map: map.clone(), base: base + &half * corner, basis: half.clone(), is_simplex: false, periodic: vec![false; m] })
                    })
                    .collect()
            }
        }
    }
}

/// A sum of oriented pieces of the same dimension: points, curves, surfaces or solids in the vectors of an algebra.
///
/// The domains can be added, subtracted and reversed. [`reversed`](Self::reversed) reverses the orientation. The order of the parameters of a piece gives its
/// orientation, and [`boundary`](Self::boundary) has the orientation of Stokes' theorem.
#[derive(Clone)]
pub struct IntegrationDomain {
    cells: Vec<Cell>,
}
impl fmt::Debug for IntegrationDomain {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "IntegrationDomain(dimension={}, pieces={})", self.dimension(), self.cells.len())
    }
}

impl IntegrationDomain {
    fn new(cells: Vec<Cell>) -> Result<Self> {
        if cells.is_empty() {
            return value_err("a domain needs at least one piece");
        }
        if cells.iter().any(|c| c.dimension() != cells[0].dimension() || c.algebra != cells[0].algebra) {
            return value_err("the pieces of a domain have the same dimension and the same algebra");
        }
        Ok(IntegrationDomain { cells })
    }

    // ------------------------------------------------------------------------------------------------------ factories

    /// The points `f(u_1, …, u_m)` for coordinates between the given bounds. [`MultivectorJet::combination`] makes the vector.
    ///
    /// `periodic` says which coordinates close on themselves, as an angle does. They have no boundary. An empty list means none. `is_simplex` keeps only the
    /// points with `Σ (u_i − a_i)/(b_i − a_i) ≤ 1`.
    pub fn from_parametrization(
        f: impl Fn(&[ScalarJet]) -> Result<MultivectorJet> + Send + Sync + 'static, bounds: &[(f64, f64)], periodic: &[bool], is_simplex: bool,
    ) -> Result<Self> {
        let m = bounds.len();
        let periodic = if periodic.is_empty() { vec![false; m] } else { periodic.to_vec() };
        if m == 0 || periodic.len() != m || bounds.iter().any(|b| !b.0.is_finite() || !b.1.is_finite()) {
            return value_err("expected two finite bounds for each coordinate, and one periodic flag for each");
        }
        if is_simplex && periodic.contains(&true) {
            return value_err("a simplex has no periodic coordinates");
        }
        let truncation = Truncation::directions(0);
        let first = f(&bounds.iter().map(|b| ScalarJet::constant(&truncation, b.0)).collect::<Vec<_>>())?;
        vector_value(first.value())?;
        let base = Vector::from_fn(m, |i, _| bounds[i].0);
        let basis = mat::diag(&Vector::from_fn(m, |i, _| bounds[i].1 - bounds[i].0));
        Self::new(vec![Cell { algebra: first.algebra().clone(), sign: 1.0, shape: Shape::Mapped { map: Arc::new(f), base, basis, is_simplex, periodic } }])
    }
    /// The curve `f(t)` from start to end.
    pub fn curve(f: impl Fn(&ScalarJet) -> Result<MultivectorJet> + Send + Sync + 'static, start: f64, end: f64, periodic: bool) -> Result<Self> {
        Self::from_parametrization(move |u| f(&u[0]), &[(start, end)], &[periodic], false)
    }
    /// The point, segment, triangle, tetrahedron … with the given corners, in this order.
    pub fn simplex(points: &[Multivector]) -> Result<Self> {
        let Some(first) = points.first() else { return value_err("a simplex needs at least one corner") };
        Self::mesh(first.algebra(), &coordinates(points)?, &[(0..points.len()).collect::<Vec<_>>()])
    }
    /// The segments from each point to the next one.
    pub fn polyline(points: &[Multivector], closed: bool) -> Result<Self> {
        let n = points.len();
        if n < 2 {
            return value_err("a polyline needs at least two points");
        }
        let segments: Vec<[usize; 2]> = (0..if closed { n } else { n - 1 }).map(|i| [i, (i + 1) % n]).collect();
        Self::mesh(points[0].algebra(), &coordinates(points)?, &segments)
    }
    /// The box with the given corner and edges, such as a rectangle or a brick. The edges need not be orthogonal.
    pub fn parallelepiped(corner: &Multivector, edges: &[Multivector]) -> Result<Self> {
        let (corner, axes) = (corner.clone(), edges.to_vec());
        Self::from_parametrization(move |u| MultivectorJet::combination(u, &axes)?.add(&corner), &vec![(0.0, 1.0); edges.len()], &[], false)
    }
    /// A mesh of segments, triangles or tetrahedra. `points` has the coordinates of one point in each row, and `simplices` the numbers of the corners of each
    /// element. The order of the corners gives the orientation.
    pub fn mesh(algebra: impl Into<GeometricAlgebra>, points: &Mat, simplices: &[impl AsRef<[usize]>]) -> Result<Self> {
        let algebra = algebra.into();
        if !mat::all_finite(points) {
            return value_err("the coordinates of the points must be finite");
        }
        let mut cells = vec![];
        for s in simplices {
            let s = s.as_ref();
            if s.is_empty() || s.iter().enumerate().any(|(k, i)| *i >= points.nrows() || s[..k].contains(i)) {
                return value_err(format!("{s:?} is not a list of different numbers of points"));
            }
            let corners: Vec<Vec<f64>> = s.iter().map(|&i| points.row(i).iter().copied().collect()).collect();
            cells.push(Cell { algebra: algebra.clone(), sign: 1.0, shape: Shape::Flat(corners) });
        }
        Self::new(cells)
    }

    // ----------------------------------------------------------------------------------------------------- properties

    /// The algebra of the points.
    pub fn algebra(&self) -> &GeometricAlgebra {
        &self.cells[0].algebra
    }
    /// 0 for points, 1 for curves, 2 for surfaces and 3 for solids.
    pub fn dimension(&self) -> usize {
        self.cells[0].dimension()
    }
    /// The number of pieces.
    pub fn count(&self) -> usize {
        self.cells.len()
    }
    /// Both domains together.
    pub fn add(&self, other: &Self) -> Result<Self> {
        Self::new([self.cells.as_slice(), &other.cells].concat())
    }
    /// This domain and the other one with the opposite orientation.
    pub fn sub(&self, other: &Self) -> Result<Self> {
        self.add(&other.reversed())
    }
    /// The same points with the opposite orientation.
    pub fn reversed(&self) -> Self {
        IntegrationDomain { cells: self.cells.iter().map(|c| c.with(-c.sign, c.shape.clone())).collect() }
    }
    /// The oriented boundary, or None if the domain has none. Elements of a mesh lose the faces that they share.
    pub fn boundary(&self) -> Option<Self> {
        if self.dimension() == 0 {
            return None;
        }
        let mut out = vec![];
        // Faces with the same corners in space are the same, also if they come from different meshes.
        let mut shared: Vec<(f64, Cell, f64)> = vec![];
        let mut position: HashMap<Vec<Vec<u64>>, usize> = HashMap::new();
        for face in self.cells.iter().flat_map(Cell::faces) {
            let Shape::Flat(corners) = &face.shape else {
                out.push(face);
                continue;
            };
            let mut key: Vec<Vec<u64>> = corners.iter().map(|c| c.iter().map(|x| (x + 0.0).to_bits()).collect()).collect();
            let inversions = (0..key.len()).flat_map(|i| (i + 1..key.len()).map(move |j| (i, j))).filter(|&(i, j)| key[i] > key[j]).count();
            key.sort_unstable();
            let sign = face.sign * alternate(inversions);
            let i = *position.entry(key).or_insert_with(|| {
                shared.push((0.0, face, alternate(inversions)));
                shared.len() - 1
            });
            shared[i].0 += sign;
        }
        for (count, face, parity) in shared {
            for _ in 0..count.abs().round() as usize {
                out.push(face.with(count.signum() * parity, face.shape.clone()));
            }
        }
        if out.is_empty() { None } else { Some(IntegrationDomain { cells: out }) }
    }
    /// All segments from a point to this domain. The cone of a closed surface with outward orientation is the solid inside: parts that the segments cover twice
    /// have opposite signs, so the apex can be anywhere.
    ///
    /// For a domain D with a dimension above 0 the boundary of the cone is D minus the cone of the boundary of D.
    pub fn cone(&self, apex: &Multivector) -> Result<Self> {
        let mut cells = vec![];
        for c in &self.cells {
            let shape = match &c.shape {
                Shape::Flat(corners) => {
                    let mut all = vec![apex.to_vector(Some(corners[0].len()))?.as_slice().to_vec()];
                    all.extend_from_slice(corners);
                    Shape::Flat(all)
                }
                Shape::Mapped { is_simplex: true, .. } => return value_err("the cone of a curved simplex is not available; use a box of parameters"),
                Shape::Mapped { map, base, basis, periodic, .. } => {
                    let (n, m) = basis.shape();
                    let (map, apex) = (map.clone(), apex.clone());
                    let mut wide = Mat::zeros(n + 1, m + 1);
                    wide[(0, 0)] = 1.0;
                    wide.view_mut((1, 1), (n, m)).copy_from(basis);
                    Shape::Mapped {
                        map: Arc::new(move |u| map(&u[1..])?.sub(&apex)?.times_jet(&u[0])?.add(&apex)),
                        base: base.clone().insert_row(0, 0.0),
                        basis: wide,
                        is_simplex: false,
                        periodic: std::iter::once(false).chain(periodic.iter().copied()).collect(),
                    }
                }
            };
            cells.push(c.with(c.sign, shape));
        }
        Self::new(cells)
    }

    // ------------------------------------------------------------------------------------------------------ integrals

    /// `∫ f(x) |dX|`, the integral of a field with the length, area or volume.
    ///
    /// The size of a piece is always positive, so the orientation does not matter. For the boundary points of a curve, use
    /// [`integrate_directed`](Self::integrate_directed).
    pub fn integrate<V: IntegralValue>(&self, f: impl Fn(&Multivector) -> Result<V>, order: impl Into<Order>) -> Result<V> {
        self.integrate_directed(|x, blade| Ok(f(x)?.scaled(blade.norm())), order)
    }
    /// `∫ f(x, dX)` of a function that is linear in the directed measure dX, a blade of the tangent space.
    ///
    /// Examples are `|x, dx| force(x)?.sp(dx)` for the work of a force and `|x, ds| ds.gp(&field(x)?)`. The fundamental theorem says that the integral of
    /// `f(x, dS)` over the boundary is the integral of `Σ_i ∂_i f(x, e^i ⌋ dX)` over the domain, where the derivative ∂_i does not act on dX. For points, dX
    /// is the sign of the point.
    pub fn integrate_directed<V: IntegralValue>(&self, f: impl Fn(&Multivector, &Multivector) -> Result<V>, order: impl Into<Order>) -> Result<V> {
        let order = order.into();
        let mut total = self.cells[0].integral(&f, &order)?.0;
        for c in &self.cells[1..] {
            total = total.plus(&c.integral(&f, &order)?.0)?;
        }
        Ok(total)
    }
    /// As [`integrate`](Self::integrate), with pieces that are cut until the estimated error is within the tolerance. Use it for functions that change fast in a
    /// small region or that are not smooth.
    pub fn integrate_adaptive<V: IntegralValue>(&self, f: impl Fn(&Multivector) -> Result<V>, options: &AdaptiveOptions) -> Result<IntegralEstimate<V>> {
        self.integrate_directed_adaptive(|x, blade| Ok(f(x)?.scaled(blade.norm())), options)
    }
    /// As [`integrate_directed`](Self::integrate_directed), with pieces that are cut until the estimated error is within the tolerance.
    pub fn integrate_directed_adaptive<V: IntegralValue>(
        &self, f: impl Fn(&Multivector, &Multivector) -> Result<V>, options: &AdaptiveOptions,
    ) -> Result<IntegralEstimate<V>> {
        struct Group<V> {
            error: f64,
            total: V,
            children: Vec<(Cell, V)>,
        }
        if self.dimension() == 0 {
            let value = self.integrate_directed(f, options.order.clone())?;
            return Ok(IntegralEstimate { value, error: 0.0, evaluations: self.count(), converged: true });
        }
        let mut evaluations = 0;
        let mut refine = |cell: &Cell, value: &V| -> Result<(Group<V>, usize)> {
            let mut children = vec![];
            let mut total: Option<V> = None;
            for c in cell.split() {
                let (v, n) = c.integral(&f, &options.order)?;
                evaluations += n;
                total = Some(match total {
                    None => v.clone(),
                    Some(t) => t.plus(&v)?,
                });
                children.push((c, v));
            }
            let total = total.unwrap();
            let error = total.plus(&value.scaled(-1.0))?.size();
            if !error.is_finite() {
                return value_err("the function has values that are not finite");
            }
            Ok((Group { error, total, children }, evaluations))
        };
        let (mut groups, mut first, mut count) = (vec![], 0, 0);
        for cell in &self.cells {
            let (v, n) = cell.integral(&f, &options.order)?;
            first += n;
            let (group, n) = refine(cell, &v)?;
            groups.push(group);
            count = n;
        }
        loop {
            let mut value = groups[0].total.clone();
            for g in &groups[1..] {
                value = value.plus(&g.total)?;
            }
            let error: f64 = groups.iter().map(|g| g.error).sum();
            let converged = error <= options.absolute_tolerance.max(options.relative_tolerance * value.size());
            if converged || first + count >= options.max_evaluations {
                return Ok(IntegralEstimate { value, error, evaluations: first + count, converged });
            }
            // Cut all pieces with an error near the largest one, so that the sum above is not computed for each of them.
            groups.sort_by(|a, b| b.error.total_cmp(&a.error));
            let limit = 0.25 * groups[0].error;
            let (mut kept, mut added) = (vec![], vec![]);
            for g in groups {
                if g.error >= limit && first + count < options.max_evaluations {
                    for (c, v) in &g.children {
                        let (group, n) = refine(c, v)?;
                        added.push(group);
                        count = n;
                    }
                } else {
                    kept.push(g);
                }
            }
            kept.append(&mut added);
            groups = kept;
        }
    }

    // ----------------------------------------------------------------------------------------------- sizes and moments

    /// The length, area or volume. For points it is their number.
    pub fn measure(&self, order: impl Into<Order>) -> Result<f64> {
        self.integrate(|_| Ok(1.0), order)
    }
    /// `∫ dX`. For a plane area it is the area times the unit bivector of the plane, and for a closed surface it is zero.
    pub fn directed_measure(&self, order: impl Into<Order>) -> Result<Multivector> {
        self.integrate_directed(|_, blade| Ok(blade.clone()), order)
    }
    /// The mass, the centroid and the second moments. The density is a function of the position, by default 1.
    ///
    /// `signed` counts the volume of the pieces with the opposite orientation as negative, as the cone of a closed surface needs it. The domain must then have
    /// the dimension of the space.
    pub fn moments(&self, density: Option<&dyn Fn(&Multivector) -> Result<f64>>, signed: bool, order: impl Into<Order>) -> Result<Moments> {
        let ga = self.algebra().clone();
        let Some(n) = ga.dimension() else { return value_err("the moments need an algebra with a fixed dimension") };
        if signed && self.dimension() != n {
            return value_err("signed moments need a domain with the dimension of the space");
        }
        let metric = ga.metric_matrix(None)?;
        let scale = mat::det(&metric).abs().sqrt();
        if density.is_none() && self.dimension() > 0 && self.cells.iter().all(|c| matches!(c.shape, Shape::Flat(_))) {
            return self.mesh_moments(signed, &metric, scale);
        }
        let top: Vec<usize> = (0..n).collect();
        let total = self.integrate_directed(
            |x, blade| {
                let mut w = if signed { blade.get(&top) * scale } else { blade.norm() };
                if let Some(density) = density {
                    w *= density(x)?;
                }
                let v = x.to_vector(Some(n))?.insert_row(n, 1.0);
                Ok(&v * v.transpose() * w)
            },
            order,
        )?;
        Moments::of(ga, &total)
    }
    /// `∫ x xᵀ` over a simplex with the corners v_i and the size V is `V (Σ v_i v_iᵀ + s sᵀ) / ((m + 1)(m + 2))` with `s = Σ v_i`.
    fn mesh_moments(&self, signed: bool, metric: &Mat, scale: f64) -> Result<Moments> {
        let (n, m) = (metric.nrows(), self.dimension());
        let mut total = Mat::zeros(n + 1, n + 1);
        for c in &self.cells {
            let Shape::Flat(corners) = &c.shape else { unreachable!() };
            if corners[0].len() != n {
                return value_err("the points do not have the dimension of the algebra");
            }
            let edges = base_and_basis(corners).1;
            let size = if signed { mat::det(&edges) * c.sign * scale } else { mat::det(&(edges.transpose() * metric * &edges)).abs().sqrt() };
            let x = Mat::from_fn(n + 1, m + 1, |i, j| if i < n { corners[j][i] } else { 1.0 });
            let s = x.column_sum();
            total += (&x * x.transpose() + &s * s.transpose()) * size;
        }
        let factorial: f64 = (1..=m).map(|i| i as f64).product();
        Moments::of(self.algebra().clone(), &(total / (factorial * ((m + 1) * (m + 2)) as f64)))
    }
}

fn coordinates(points: &[Multivector]) -> Result<Mat> {
    let n = points[0].algebra().dimension().unwrap_or_else(|| points.iter().map(Multivector::span_dimension).max().unwrap_or(0));
    let rows = points.iter().map(|p| {
        vector_value(p)?;
        Ok(p.to_vector(Some(n))?.as_slice().to_vec())
    });
    Ok(mat::from_rows(&rows.collect::<Result<Vec<_>>>()?))
}

/// The mass, the centroid and the second moments of a domain.
#[derive(Clone, Debug)]
pub struct Moments {
    pub algebra: GeometricAlgebra,
    /// `∫ ρ |dX|`: the length, area or volume if the density is 1.
    pub mass: f64,
    /// The centre of mass.
    pub centroid: Multivector,
    /// The matrix `∫ ρ (x − c)(x − c)ᵀ |dX|` for the centroid c.
    pub second_moment: Mat,
}
impl Moments {
    fn of(algebra: GeometricAlgebra, total: &Mat) -> Result<Self> {
        let n = total.nrows() - 1;
        let mass = total[(n, n)];
        if !(mass.abs() > 1e-14 * mat::max_abs(total)) {
            return value_err("the mass is zero, so there is no centroid");
        }
        let c = total.view((0, n), (n, 1)).column(0) / mass;
        let s = total.view((0, 0), (n, n)) - &c * c.transpose() * mass;
        Ok(Moments { centroid: algebra.vector(c.as_slice())?, algebra, mass, second_moment: (&s + s.transpose()) * 0.5 })
    }
    /// The matrix `∫ ρ (x − p)(x − p)ᵀ |dX|` for any point p.
    pub fn second_moment_about(&self, point: &Multivector) -> Result<Mat> {
        let d = self.centroid.sub(point)?.to_vector(Some(self.second_moment.nrows()))?;
        Ok(&self.second_moment + &d * d.transpose() * self.mass)
    }
    /// The inertia as a [`BilinearForm`] J of a Euclidean space with three dimensions: `J(ω, ω)/2` is the energy of the rotation with the angular velocity ω
    /// about the point, by default the centroid.
    pub fn inertia(&self, space: &Space, point: Option<&Multivector>) -> Result<BilinearForm> {
        if self.second_moment.nrows() != 3 || self.algebra.metric_matrix(None)? != mat::eye(3) {
            return value_err("the inertia for an axis exists in three Euclidean dimensions; use second_moment in other spaces");
        }
        let s = self.second_moment_about(point.unwrap_or(&self.centroid))?;
        BilinearForm::from_matrix(space, &(mat::eye(3) * s.trace() - s))
    }
}
