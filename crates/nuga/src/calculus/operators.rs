//! Derivatives of functions of multivectors (port of `calculus/operators.py`).
//!
//! The definitions are those of Hestenes and Sobczyk, *Clifford Algebra to Geometric Calculus*, chapter 2, and of Hitzer,
//! *Multivector Differential Calculus* (2002). `A ∗ B` is the scalar part of `A B`.
//!
//! The functions given to these operators take [`MultivectorJet`] arguments and return a [`Result`] with a jet, a number that
//! carries derivatives ([`ScalarJet`]), or a tuple or vector of these. Constants inside the function are plain multivectors;
//! [`MultivectorJet::constant_like`] makes a constant result.
use super::multivector_jet::MultivectorJet;
use super::scalar_jet::ScalarJet;
use super::truncation::Truncation;
use crate::algebra::{blade_factors, blade_of, indices_of, GeometricAlgebra, Multivector};
use crate::error::{value_err, Result};
use crate::mat::{self, Mat};

const MAX_BLADES: usize = 1 << 14;

/// The result of a function whose derivatives are wanted.
pub trait JetResult {
    /// The result without derivatives, which is also the type of each derivative.
    type Value;
    fn value_of(&self) -> Self::Value;
    fn derivative_of(&self, k: usize) -> Self::Value;
}
impl JetResult for MultivectorJet {
    type Value = Multivector;
    fn value_of(&self) -> Multivector {
        self.value().clone()
    }
    fn derivative_of(&self, k: usize) -> Multivector {
        self.derivative(k)
    }
}
impl JetResult for ScalarJet {
    type Value = f64;
    fn value_of(&self) -> f64 {
        self.value()
    }
    fn derivative_of(&self, k: usize) -> f64 {
        self.derivative(k)
    }
}
impl<R: JetResult> JetResult for Vec<R> {
    type Value = Vec<R::Value>;
    fn value_of(&self) -> Self::Value {
        self.iter().map(R::value_of).collect()
    }
    fn derivative_of(&self, k: usize) -> Self::Value {
        self.iter().map(|r| r.derivative_of(k)).collect()
    }
}
impl<A: JetResult, B: JetResult> JetResult for (A, B) {
    type Value = (A::Value, B::Value);
    fn value_of(&self) -> Self::Value {
        (self.0.value_of(), self.1.value_of())
    }
    fn derivative_of(&self, k: usize) -> Self::Value {
        (self.0.derivative_of(k), self.1.derivative_of(k))
    }
}

/// Results that are multivectors or numbers, which the operators can multiply with blades.
pub trait MultivectorResult: JetResult {
    fn as_multivector(algebra: &GeometricAlgebra, value: Self::Value) -> Multivector;
    /// The scalar product with b.
    fn scalar_product(value: &Self::Value, b: &Multivector) -> Result<f64>;
    fn add(a: Self::Value, b: Self::Value) -> Result<Self::Value>;
    fn times(a: Self::Value, s: f64) -> Self::Value;
}
impl MultivectorResult for MultivectorJet {
    fn as_multivector(_: &GeometricAlgebra, value: Multivector) -> Multivector {
        value
    }
    fn scalar_product(value: &Multivector, b: &Multivector) -> Result<f64> {
        value.sp(b)
    }
    fn add(a: Multivector, b: Multivector) -> Result<Multivector> {
        a.add(&b)
    }
    fn times(a: Multivector, s: f64) -> Multivector {
        a.times(s)
    }
}
impl MultivectorResult for ScalarJet {
    fn as_multivector(algebra: &GeometricAlgebra, value: f64) -> Multivector {
        algebra.scalar(value)
    }
    fn scalar_product(value: &f64, b: &Multivector) -> Result<f64> {
        Ok(value * b.scalar_part())
    }
    fn add(a: f64, b: f64) -> Result<f64> {
        Ok(a + b)
    }
    fn times(a: f64, s: f64) -> f64 {
        a * s
    }
}

// ------------------------------------------------------------------------------------------------- differentials

/// `A ∗ ∂F(X)`, the derivative of F at X in the direction A.
pub fn differential<R: JetResult>(f: impl Fn(&MultivectorJet) -> Result<R>, x: &Multivector, a: &Multivector) -> Result<R::Value> {
    Ok(value_and_differential(f, x, a)?.1)
}
/// `(F(X), A ∗ ∂F(X))` from one evaluation of F.
pub fn value_and_differential<R: JetResult>(f: impl Fn(&MultivectorJet) -> Result<R>, x: &Multivector, a: &Multivector) -> Result<(R::Value, R::Value)> {
    let r = f(&MultivectorJet::variable(x, a, 1)?)?;
    Ok((r.value_of(), r.derivative_of(1)))
}
/// The value and the derivative of a function of several multivectors, each with its own direction.
pub fn value_and_differential_of_several<R: JetResult>(f: impl Fn(&[MultivectorJet]) -> Result<R>, xs: &[Multivector], directions: &[Multivector]) -> Result<(R::Value, R::Value)> {
    if xs.len() != directions.len() {
        return value_err("each argument needs a direction");
    }
    let jets = xs.iter().zip(directions).map(|(x, a)| MultivectorJet::variable(x, a, 1)).collect::<Result<Vec<_>>>()?;
    let r = f(&jets)?;
    Ok((r.value_of(), r.derivative_of(1)))
}
/// `(A ∗ ∂)^order F(X)`, the derivative of the given order along one direction.
pub fn higher_differential<R: JetResult>(f: impl Fn(&MultivectorJet) -> Result<R>, x: &Multivector, a: &Multivector, order: usize) -> Result<R::Value> {
    let r = f(&MultivectorJet::variable(x, a, order)?)?;
    Ok(if order == 0 { r.value_of() } else { r.derivative_of(order) })
}
/// `A_1∗∂ A_2∗∂ … F(X)` for different directions.
pub fn mixed_differential<R: JetResult>(f: impl Fn(&MultivectorJet) -> Result<R>, x: &Multivector, directions: &[Multivector]) -> Result<R::Value> {
    let truncation = Truncation::multilinear(directions.len())?;
    let mut c = vec![x.algebra().zero(); truncation.size()];
    c[0] = x.clone();
    for (i, d) in directions.iter().enumerate() {
        c[1 << i] = d.clone();
    }
    Ok(f(&MultivectorJet::new(&truncation, c)?)?.derivative_of(truncation.size() - 1))
}
/// `F_AB(X) = B∗∂ A∗∂ F(X)`. It is symmetric in A and B.
pub fn second_differential<R: JetResult>(f: impl Fn(&MultivectorJet) -> Result<R>, x: &Multivector, a: &Multivector, b: &Multivector) -> Result<R::Value> {
    mixed_differential(f, x, &[a.clone(), b.clone()])
}

// ------------------------------------------------------------------------------------ the multivector derivative

/// The metric that gives the reciprocal vectors of a derivative.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Pairing {
    /// The metric of the algebra. It must not be degenerate on the space of the variable.
    #[default]
    Metric,
    /// The Euclidean metric, which works for every algebra. The products still use the metric of the algebra.
    Euclidean,
}
/// The side of the reciprocal blades in [`derivative`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Side {
    #[default]
    Left,
    Right,
}
/// The part of the geometric product in [`vector_derivative`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Part {
    #[default]
    Full,
    /// `∂·F`, the left contraction.
    Inner,
    /// `∂∧F`.
    Outer,
}

/// The space of the variable of a derivative.
#[derive(Clone, Debug, Default)]
pub struct Variable {
    /// Only these grades; `None` means all.
    pub grades: Option<Vec<usize>>,
    /// Only the subspace of this blade.
    pub within: Option<Multivector>,
    /// The dimension, for an algebra without a fixed one.
    pub n: Option<usize>,
    pub pairing: Pairing,
}
impl Variable {
    /// Any multivector.
    pub fn all() -> Self {
        Self::default()
    }
    /// A k-vector.
    pub fn grade(k: usize) -> Self {
        Self::grades(&[k])
    }
    pub fn grades(ks: &[usize]) -> Self {
        Variable { grades: Some(ks.to_vec()), ..Self::default() }
    }
    pub fn within(mut self, blade: &Multivector) -> Self {
        self.within = Some(blade.clone());
        self
    }
    pub fn dimension(mut self, n: usize) -> Self {
        self.n = Some(n);
        self
    }
    pub fn pairing(mut self, pairing: Pairing) -> Self {
        self.pairing = pairing;
        self
    }
    fn vector(&self) -> Self {
        Variable { grades: Some(vec![1]), ..self.clone() }
    }
}

fn dimension(x: &Multivector, n: Option<usize>) -> Result<usize> {
    let d = x.algebra().dimension();
    let Some(n) = n.or(d) else { return value_err("the algebra has no fixed dimension; pass n") };
    if d.is_some_and(|d| n > d) || x.span_dimension() > n {
        return value_err(format!("the dimension {n} does not fit the multivector and its algebra"));
    }
    Ok(n)
}

fn gram(algebra: &GeometricAlgebra, frame: &Mat, pairing: Pairing) -> Result<Mat> {
    Ok(match pairing {
        Pairing::Euclidean => frame.transpose() * frame,
        Pairing::Metric => frame.transpose() * algebra.metric_matrix(Some(frame.nrows()))? * frame,
    })
}
/// Vectors a_i and their reciprocal vectors a^i, as columns.
fn frames(algebra: &GeometricAlgebra, n: usize, v: &Variable) -> Result<(Mat, Mat)> {
    let mut frame = match &v.within {
        None => mat::eye(n),
        Some(blade) => blade_factors(blade, 1e-10)?.1,
    };
    if frame.nrows() < n {
        frame = mat::vstack(&[&frame, &Mat::zeros(n - frame.nrows(), frame.ncols())], frame.ncols());
    }
    if frame.ncols() == 0 {
        return Ok((frame.clone(), frame));
    }
    let gram = gram(algebra, &frame, v.pairing)?;
    let s = mat::singular_values(&gram);
    if !(s[s.len() - 1] > 1e-12 * s[0]) {
        return value_err(
            "the derivative needs reciprocal vectors, which a degenerate metric does not have. Use differential() or jacobian(), or Pairing::Euclidean.",
        );
    }
    let reciprocal = mat::solve(&gram, &frame.transpose())?.transpose();
    Ok((frame, reciprocal))
}

fn grade_list(d: usize, v: &Variable) -> Vec<usize> {
    match &v.grades {
        None => (0..=d).collect(),
        Some(ks) => {
            let mut ks = ks.clone();
            ks.sort_unstable();
            ks.dedup();
            ks
        }
    }
}
/// The index lists of k different numbers below n in ascending order.
pub(crate) fn combinations(n: usize, k: usize) -> Vec<Vec<usize>> {
    let mut out = vec![vec![]];
    for step in 0..k {
        out = out.into_iter().flat_map(|c: Vec<usize>| {
            let first = c.last().map_or(0, |l| l + 1);
            (first..(n + step + 1).saturating_sub(k)).map(move |i| {
                let mut next = c.clone();
                next.push(i);
                next
            })
        }).collect();
    }
    if k > n { vec![] } else { out }
}

type BladePairs = Vec<(Multivector, Multivector)>;

fn blade_pairs(algebra: &GeometricAlgebra, n: usize, ks: &[usize], frame: &Mat, reciprocal: &Mat) -> Result<BladePairs> {
    let (lower, upper) = (algebra.vectors(frame)?, algebra.vectors(reciprocal)?);
    let mut out = vec![];
    for &k in ks {
        if k > n {
            return value_err(format!("there is no grade {k} in dimension {n}"));
        }
        for index in combinations(frame.ncols(), k) {
            let (mut low, mut up) = (algebra.scalar(1.0), algebra.scalar(1.0));
            for i in index {
                low = low.op(&lower[i])?;
                up = upper[i].op(&up)?;
            }
            out.push((low, up));
            if out.len() > MAX_BLADES {
                return value_err(format!("the variable has more than {MAX_BLADES} components; restrict its grades"));
            }
        }
    }
    Ok(out)
}

/// The basis blades `a_J` of the space of a multivector variable, each with its reciprocal blade `a^J`, so that `a^J ∗ a_K` is 1
/// for J = K and 0 otherwise.
pub fn basis_and_reciprocals(algebra: impl Into<GeometricAlgebra>, n: usize, variable: &Variable) -> Result<BladePairs> {
    let algebra = algebra.into();
    let (frame, reciprocal) = frames(&algebra, n, variable)?;
    blade_pairs(&algebra, n, &grade_list(frame.ncols(), variable), &frame, &reciprocal)
}

/// Basis blades and reciprocal blades for a sum over a basis, which does not depend on the choice of the basis.
///
/// If the metric is not diagonal and nearly degenerate, the reciprocal vectors are nearly parallel, and their outer products
/// lose digits. An orthogonal frame avoids this. `products` is the number of reciprocal blades that the sum multiplies.
fn summation_basis(algebra: &GeometricAlgebra, n: usize, variable: &Variable, products: usize) -> Result<BladePairs> {
    let (mut frame, mut reciprocal) = frames(algebra, n, variable)?;
    let ks = grade_list(frame.ncols(), variable);
    if ks.iter().copied().max().unwrap_or(0) * products > 1 {
        let g = gram(algebra, &frame, variable.pairing)?;
        if (0..g.nrows()).any(|i| (0..g.ncols()).any(|j| i != j && g[(i, j)] != 0.0)) {
            let (sizes, axes) = mat::eigh(&g);
            frame *= axes;
            reciprocal = Mat::from_fn(n, frame.ncols(), |i, j| frame[(i, j)] / sizes[j]);
        }
    }
    blade_pairs(algebra, n, &ks, &frame, &reciprocal)
}

/// The derivatives of F along several directions, from one evaluation.
fn directional<R: JetResult>(f: impl Fn(&MultivectorJet) -> Result<R>, x: &Multivector, directions: &[Multivector]) -> Result<Vec<R::Value>> {
    if directions.is_empty() {
        return Ok(vec![]);
    }
    let r = f(&MultivectorJet::from_directions(x, directions)?)?;
    Ok((1..=directions.len()).map(|k| r.derivative_of(k)).collect())
}

fn sum_over_basis<R: MultivectorResult>(
    f: impl Fn(&MultivectorJet) -> Result<R>, x: &Multivector, variable: &Variable, term: impl Fn(&Multivector, R::Value) -> Result<Multivector>,
) -> Result<Multivector> {
    let basis = summation_basis(x.algebra(), dimension(x, variable.n)?, variable, 1)?;
    let low: Vec<Multivector> = basis.iter().map(|b| b.0.clone()).collect();
    let mut total = x.algebra().zero();
    for ((_, up), d) in basis.iter().zip(directional(f, x, &low)?) {
        total = total.add(&term(up, d)?)?;
    }
    Ok(total)
}

/// The multivector derivative `∂F(X) = Σ a^J (a_J ∗ ∂F)`.
///
/// The result depends on the space that X can vary in, see [`Variable`]. [`Side::Right`] puts the reciprocal blades to the right
/// of F, which is `Ḟ ∂̇`. A degenerate metric has no reciprocal vectors, which is an error; [`Pairing::Euclidean`] uses those of
/// the Euclidean metric instead.
pub fn derivative<R: MultivectorResult>(f: impl Fn(&MultivectorJet) -> Result<R>, x: &Multivector, variable: &Variable, side: Side) -> Result<Multivector> {
    sum_over_basis(f, x, variable, |up, d| {
        let d = R::as_multivector(x.algebra(), d);
        if side == Side::Left { up.gp(&d) } else { d.gp(up) }
    })
}
/// `∂F(x)` for a vector variable, or its inner or outer part. The grades in `variable` are not used.
pub fn vector_derivative<R: MultivectorResult>(f: impl Fn(&MultivectorJet) -> Result<R>, x: &Multivector, part: Part, variable: &Variable) -> Result<Multivector> {
    if !x.is_k_vector(1) {
        return value_err("x must be a vector");
    }
    sum_over_basis(f, x, &variable.vector(), |up, d| {
        let d = R::as_multivector(x.algebra(), d);
        match part {
            Part::Full => up.gp(&d),
            Part::Inner => up.lcp(&d),
            Part::Outer => up.op(&d),
        }
    })
}
/// `∂φ(x)` of a function with real values and a vector variable.
pub fn gradient(f: impl Fn(&MultivectorJet) -> Result<ScalarJet>, x: &Multivector, variable: &Variable) -> Result<Multivector> {
    vector_derivative(f, x, Part::Full, variable)
}
/// `∂·F(x)`, by the left contraction. It lowers every grade by one.
pub fn divergence<R: MultivectorResult>(f: impl Fn(&MultivectorJet) -> Result<R>, x: &Multivector, variable: &Variable) -> Result<Multivector> {
    vector_derivative(f, x, Part::Inner, variable)
}
/// `∂∧F(x)`. It raises every grade by one.
pub fn curl<R: MultivectorResult>(f: impl Fn(&MultivectorJet) -> Result<R>, x: &Multivector, variable: &Variable) -> Result<Multivector> {
    vector_derivative(f, x, Part::Outer, variable)
}
/// `∂²F(x)` for a vector variable. It keeps the grades of F.
pub fn laplacian<R: MultivectorResult>(f: impl Fn(&MultivectorJet) -> Result<R>, x: &Multivector, variable: &Variable) -> Result<R::Value> {
    if !x.is_k_vector(1) {
        return value_err("x must be a vector");
    }
    let n = dimension(x, variable.n)?;
    let (frame, reciprocal) = frames(x.algebra(), n, variable)?;
    if frame.ncols() == 0 {
        return value_err("the Laplacian needs at least one dimension");
    }
    // ∂² = Σ g^{ij} a_i·∂ a_j·∂. In the eigenvectors of g^{ij} only second derivatives along one direction are left.
    let (weights, vectors) = mat::eigh(&gram(x.algebra(), &reciprocal, variable.pairing)?);
    let directions = frame * vectors;
    let mut total: Option<R::Value> = None;
    for (j, w) in weights.iter().enumerate() {
        let u = x.algebra().vector(directions.column(j).as_slice())?;
        let term = R::times(higher_differential(&f, x, &u, 2)?, *w);
        total = Some(match total {
            None => term,
            Some(t) => R::add(t, term)?,
        });
    }
    Ok(total.unwrap())
}
/// The adjoint `F̄(B) = ∂F ∗ B` of the differential, for which `B ∗ F(A) = F̄(B) ∗ A`.
pub fn adjoint<R: MultivectorResult>(f: impl Fn(&MultivectorJet) -> Result<R>, x: &Multivector, b: &Multivector, variable: &Variable) -> Result<Multivector> {
    sum_over_basis(f, x, variable, |up, d| Ok(up.times(R::scalar_product(&d, b)?)))
}

/// `(1/r!) ∂_r ∧ … ∧ ∂_1 F(a_1, …, a_r)` of a function of r vectors.
///
/// For `F = L(a_1 ∧ … ∧ a_r)` with a linear L, this is the derivative of L by an r-vector. The cost grows as n^r.
pub fn simplicial_derivative<R: MultivectorResult>(f: impl Fn(&[MultivectorJet]) -> Result<R>, vectors: &[Multivector], n: Option<usize>, pairing: Pairing) -> Result<Multivector> {
    let r = vectors.len();
    if r == 0 {
        return value_err("the function needs at least one vector");
    }
    let algebra = vectors[0].algebra();
    let n = dimension(&vectors[0], n)?;
    let basis = summation_basis(algebra, n, &Variable::grade(1).pairing(pairing), r)?;
    let truncation = Truncation::multilinear(r)?;
    let mut total = algebra.zero();
    let mut index = vec![0usize; r];
    'all: loop {
        if (0..r).all(|i| !index[..i].contains(&index[i])) {
            // Equal indices would give the outer product of equal reciprocal vectors, which is zero.
            let mut jets = Vec::with_capacity(r);
            let mut up = algebra.scalar(1.0);
            for (i, &j) in index.iter().enumerate() {
                let mut c = vec![algebra.zero(); truncation.size()];
                c[0] = vectors[i].clone();
                c[1 << i] = basis[j].0.clone();
                jets.push(MultivectorJet::new(&truncation, c)?);
                up = basis[j].1.op(&up)?;
            }
            let d = R::as_multivector(algebra, f(&jets)?.derivative_of(truncation.size() - 1));
            total = total.add(&up.gp(&d)?)?;
        }
        for i in (0..r).rev() {
            index[i] += 1;
            if index[i] < n {
                continue 'all;
            }
            index[i] = 0;
        }
        break;
    }
    Ok(total.divide((1..=r).map(|i| i as f64).product()))
}

/// The matrix of a differential. `matrix[(i, j)]` is the coefficient of `output_blades[i]` in the derivative along
/// `input_blades[j]`. Blades are lists of basis indices.
#[derive(Clone, Debug)]
pub struct Jacobian {
    pub matrix: Mat,
    pub output_blades: Vec<Vec<usize>>,
    pub input_blades: Vec<Vec<usize>>,
}

/// The matrix of the differential in the basis blades of the given grades (`None`: all). It exists for every metric.
pub fn jacobian<R: MultivectorResult>(
    f: impl Fn(&MultivectorJet) -> Result<R>, x: &Multivector, grades: Option<&[usize]>, output_grades: Option<&[usize]>, n: Option<usize>,
) -> Result<Jacobian> {
    let n = dimension(x, n)?;
    let blades = |g: Option<&[usize]>| -> Vec<Vec<usize>> {
        let v = Variable { grades: g.map(<[usize]>::to_vec), ..Variable::default() };
        grade_list(n, &v).into_iter().flat_map(|k| combinations(n, k)).collect()
    };
    let (inputs, outputs) = (blades(grades), blades(output_grades));
    if inputs.len() > MAX_BLADES {
        return value_err(format!("the variable has more than {MAX_BLADES} components; restrict its grades"));
    }
    let directions = inputs.iter().map(|c| x.algebra().blade_term(c, 1.0)).collect::<Result<Vec<_>>>()?;
    let columns = directional(f, x, &directions)?;
    let position = outputs.iter().enumerate().map(|(i, c)| Ok((blade_of(c)?.1, i))).collect::<Result<std::collections::HashMap<_, _>>>()?;
    let mut m = Mat::zeros(outputs.len(), inputs.len());
    for (j, d) in columns.into_iter().enumerate() {
        for &(b, v) in R::as_multivector(x.algebra(), d).terms() {
            match position.get(&b) {
                Some(&i) => m[(i, j)] = v,
                None if output_grades.is_none() => return value_err(format!("the result has the blade {:?} outside dimension {n}", indices_of(b))),
                None => {}
            }
        }
    }
    Ok(Jacobian { matrix: m, output_blades: outputs, input_blades: inputs })
}
