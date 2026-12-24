//! The geometric algebra object: a metric plus factories for its elements (port of `algebra/algebra.py`, C#
//! `XGaFloat64Processor`).
use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};
use std::sync::{Arc, Mutex};

use super::basis::{self, Blade, Product, MAX_BASIS_VECTORS};
use super::form::QuadraticForm;
use super::multivector::Multivector;
use crate::error::{NugaError, Result};
use crate::kernels::utils as U;
use crate::mat::{Mat, Vector};
use crate::rng::Rng;
use crate::spaces::Space;

/// Terms of a multivector: blades in ascending order with non-zero coefficients.
pub(crate) type Terms = Vec<(Blade, f64)>;

/// Largest number of basis vectors for products that are accumulated in a dense array.
const MAX_DENSE_BITS: usize = 16;

struct Inner {
    form: Option<QuadraticForm>,
    unbounded: (usize, usize),
    negative: Blade,
    null: Blade,
    /// Squares of the basis vectors other than 1, -1 and 0.
    scaled: Vec<(usize, f64)>,
    /// Products of basis blades for a metric that is not diagonal.
    blade_products: Mutex<HashMap<(Blade, Blade), Arc<Terms>>>,
}

/// A geometric (Clifford) algebra with sparse multivectors. Immutable and cheap to clone.
///
/// There are two kinds of metric:
///
/// * [`GeometricAlgebra::new`]`(q, r)` has **no fixed number** of basis vectors, as in the C# library: indices
///   `0 .. q-1` square to -1, `q .. q+r-1` square to 0, and all others (up to index 127) to +1. Memory and time depend
///   only on the number of stored terms.
/// * [`from_signature`](Self::from_signature), [`from_diagonal`](Self::from_diagonal),
///   [`from_metric`](Self::from_metric) and [`from_space`](Self::from_space) have a fixed dimension and any symmetric
///   metric matrix, in the coordinate order of the rest of the crate (positive directions first). The metric does not
///   have to be diagonal: coefficients refer to the *outer-product* basis, and the geometric product follows from
///   `e_i X = e_i ∧ X + e_i ⌋ X`.
///
/// Two algebras are equal if their metrics are equal, and only then can their elements be combined.
#[derive(Clone)]
pub struct GeometricAlgebra(Arc<Inner>);

impl PartialEq for GeometricAlgebra {
    fn eq(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.0, &other.0) || (self.0.form == other.0.form && self.0.unbounded == other.0.unbounded)
    }
}

impl std::fmt::Debug for GeometricAlgebra {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match &self.0.form {
            None => write!(f, "GeometricAlgebra(q={}, r={})", self.0.unbounded.0, self.0.unbounded.1),
            Some(form) => {
                let s = form.signature();
                write!(f, "GeometricAlgebra(p={}, q={}, r={})", s.p, s.q, s.r)
            }
        }
    }
}

impl From<&GeometricAlgebra> for GeometricAlgebra {
    fn from(algebra: &GeometricAlgebra) -> Self {
        algebra.clone()
    }
}
impl From<&QuadraticForm> for GeometricAlgebra {
    fn from(form: &QuadraticForm) -> Self {
        GeometricAlgebra::from_form(form)
    }
}
impl From<&Space> for GeometricAlgebra {
    fn from(space: &Space) -> Self {
        GeometricAlgebra::from_space(space)
    }
}

/// The mask of the `n` lowest bits.
fn low_bits(n: usize) -> Blade {
    if n >= MAX_BASIS_VECTORS { Blade::MAX } else { (1 << n) - 1 }
}

impl GeometricAlgebra {
    // ------------------------------------------------------------------ factories

    /// An algebra without a fixed dimension: `q` negative basis vectors, then `r` null ones, then positive ones.
    pub fn new(q: usize, r: usize) -> Result<Self> {
        if q + r > MAX_BASIS_VECTORS {
            return Err(NugaError::Value(format!("at most {MAX_BASIS_VECTORS} basis vectors are supported")));
        }
        Ok(Self::unbounded(q, r))
    }

    fn unbounded(q: usize, r: usize) -> Self {
        let negative = low_bits(q);
        GeometricAlgebra(Arc::new(Inner {
            form: None,
            unbounded: (q, r),
            negative,
            null: low_bits(q + r) ^ negative,
            scaled: vec![],
            blade_products: Mutex::default(),
        }))
    }

    /// The algebra of a [`QuadraticForm`], in the same coordinates.
    pub fn from_form(form: &QuadraticForm) -> Self {
        let (mut negative, mut null, mut scaled) = (0, 0, vec![]);
        if form.is_diagonal() {
            for (i, &d) in form.metric().diagonal().iter().enumerate().take(MAX_BASIS_VECTORS) {
                if d == -1.0 {
                    negative |= 1 << i;
                } else if d == 0.0 {
                    null |= 1 << i;
                } else if d != 1.0 {
                    scaled.push((i, d));
                }
            }
        }
        GeometricAlgebra(Arc::new(Inner { form: Some(form.clone()), unbounded: (0, 0), negative, null, scaled, blade_products: Mutex::default() }))
    }

    /// Any symmetric metric matrix.
    pub fn from_metric(metric: &Mat) -> Result<Self> {
        Ok(Self::from_form(&QuadraticForm::new(metric, None)?))
    }

    /// Metric `diag(diagonal)` with any real entries.
    pub fn from_diagonal(diagonal: &[f64]) -> Result<Self> {
        Ok(Self::from_form(&QuadraticForm::from_diagonal(diagonal, None)?))
    }

    /// Metric `diag(+1 * p, -1 * q, 0 * r)`.
    pub fn from_signature(p: usize, q: usize, r: usize) -> Result<Self> {
        Ok(Self::from_form(&QuadraticForm::from_signature(p, q, r)?))
    }

    /// The algebra of a quadratic space, in the same coordinates.
    pub fn from_space(space: &Space) -> Self {
        let n = space.dimensions();
        let metric = if space.is_grassmann() { Mat::identity(n, n) } else { space.metric_matrix().clone() };
        Self::from_form(&QuadraticForm::new(&metric, None).expect("the metric of a space is symmetric"))
    }

    /// All basis vectors square to +1, without a fixed dimension.
    pub fn euclidean() -> Self {
        Self::unbounded(0, 0)
    }

    /// `e0² = 0`, all others +1.
    pub fn projective() -> Self {
        Self::unbounded(0, 1)
    }

    /// `e0² = -1`, all others +1. See [`super::ConformalSpace`].
    pub fn conformal() -> Self {
        Self::unbounded(1, 0)
    }

    // ----------------------------------------------------------------- properties

    /// The bilinear form of an algebra of fixed dimension.
    pub fn form(&self) -> Result<&QuadraticForm> {
        self.0.form.as_ref().ok_or_else(|| NugaError::Value("this algebra has an unbounded number of basis vectors and no metric matrix".into()))
    }

    /// Number of basis vectors, or `None` if it is not fixed.
    pub fn dimension(&self) -> Option<usize> {
        self.0.form.as_ref().map(|f| f.dimension())
    }

    /// True if the metric is diagonal in the basis.
    pub fn is_orthogonal(&self) -> bool {
        self.0.form.as_ref().is_none_or(|f| f.is_diagonal())
    }

    /// Metric of the first n basis vectors. `None` stands for all of them, here and in the other methods.
    pub fn metric_matrix(&self, n: Option<usize>) -> Result<Mat> {
        let n = self.size(n)?;
        if let Some(form) = &self.0.form {
            return Ok(form.metric().view((0, 0), (n, n)).into_owned());
        }
        Ok(Mat::from_fn(n, n, |i, j| if i == j { self.blade_square(1 << i) } else { 0.0 }))
    }

    /// `e_i²`.
    pub fn square(&self, i: usize) -> Result<f64> {
        self.check_index(i)?;
        Ok(match &self.0.form {
            Some(form) => form.metric()[(i, i)],
            None => self.blade_square(1 << i),
        })
    }

    pub(crate) fn size(&self, n: Option<usize>) -> Result<usize> {
        let d = self.dimension();
        let limit = d.unwrap_or(MAX_BASIS_VECTORS).min(MAX_BASIS_VECTORS);
        let Some(n) = n.or(d) else {
            return Err(NugaError::Value("give the number of basis vectors, because this algebra has no fixed dimension".into()));
        };
        if n > limit {
            return Err(NugaError::Value(format!("the number of basis vectors {n} is not between 0 and {limit}")));
        }
        Ok(n)
    }

    pub(crate) fn check_index(&self, i: usize) -> Result<()> {
        let limit = self.dimension().unwrap_or(MAX_BASIS_VECTORS).min(MAX_BASIS_VECTORS);
        if i >= limit {
            return Err(NugaError::Index(format!("basis index {i} out of range for dimension {limit}")));
        }
        Ok(())
    }

    // ------------------------------------------------------------------- elements

    /// From an array of `2ⁿ` coefficients indexed by the bit mask of the blade.
    pub fn multivector(&self, coefficients: &[f64]) -> Result<Multivector> {
        Multivector::new(self, coefficients)
    }

    /// From `(blade, coefficient)` pairs with bit-mask blades. Repeated blades are added.
    pub fn multivector_from_terms(&self, terms: impl IntoIterator<Item = (Blade, f64)>) -> Result<Multivector> {
        Multivector::from_terms(self, terms)
    }

    /// The multivector 0.
    pub fn zero(&self) -> Multivector {
        self.wrap(vec![])
    }

    /// A scalar as a multivector.
    pub fn scalar(&self, value: f64) -> Multivector {
        self.wrap(vec![(0, value)])
    }

    /// The vector with the given coordinates.
    pub fn vector(&self, coordinates: &[f64]) -> Result<Multivector> {
        self.size(Some(coordinates.len()))?;
        Ok(self.wrap(coordinates.iter().enumerate().map(|(i, &c)| (1 << i, c)).collect()))
    }

    /// One vector for each column of a matrix.
    pub fn vectors(&self, matrix: &Mat) -> Result<Vec<Multivector>> {
        matrix.column_iter().map(|c| self.vector(c.as_slice())).collect()
    }

    /// `value * e_i`.
    pub fn vector_term(&self, i: usize, value: f64) -> Result<Multivector> {
        self.blade_term(&[i], value)
    }

    /// `value * e_{i1} ∧ e_{i2} ∧ ...` for indices in the order given.
    pub fn blade_term(&self, indices: &[usize], value: f64) -> Result<Multivector> {
        for &i in indices {
            self.check_index(i)?;
        }
        let (sign, blade) = basis::blade_of(indices)?;
        Ok(self.wrap(if sign == 0 { vec![] } else { vec![(blade, sign as f64 * value)] }))
    }

    /// From a skew matrix C, `Σ_{i<j} C[i, j] e_i ∧ e_j`.
    pub fn bivector(&self, matrix: &Mat) -> Result<Multivector> {
        let n = matrix.nrows();
        if n != matrix.ncols() {
            return Err(NugaError::Value("a bivector needs a square skew-symmetric matrix".into()));
        }
        let limit = 1e-12 * crate::mat::max_abs(matrix).max(1.0);
        if (matrix + matrix.transpose()).iter().any(|x| x.abs() > limit) {
            return Err(NugaError::Value("matrix is not skew-symmetric".into()));
        }
        self.size(Some(n))?;
        let mut terms = vec![];
        for j in 0..n {
            for i in 0..j {
                terms.push(((1 << i) | (1 << j), 0.5 * (matrix[(i, j)] - matrix[(j, i)])));
            }
        }
        Multivector::from_terms(self, terms)
    }

    /// `e_0 ∧ ... ∧ e_{n-1}`.
    pub fn pseudoscalar(&self, n: Option<usize>) -> Result<Multivector> {
        Ok(self.wrap(vec![(low_bits(self.size(n)?), 1.0)]))
    }

    /// `I⁻¹`; an error for a degenerate metric.
    pub fn pseudoscalar_inverse(&self, n: Option<usize>) -> Result<Multivector> {
        self.pseudoscalar(n)?.versor_inverse()
    }

    /// The wedge of all factors, 1 for an empty list.
    pub fn outer_product<'a>(&self, factors: impl IntoIterator<Item = &'a Multivector>) -> Result<Multivector> {
        factors.into_iter().try_fold(self.scalar(1.0), |x, f| x.op(f))
    }

    /// The geometric product of all factors, 1 for an empty list.
    pub fn geometric_product<'a>(&self, factors: impl IntoIterator<Item = &'a Multivector>) -> Result<Multivector> {
        factors.into_iter().try_fold(self.scalar(1.0), |x, f| x.gp(f))
    }

    // --------------------------------------------------------------------- random

    /// A vector with coordinates uniform on [-1, 1].
    pub fn random_vector(&self, rng: &mut Rng, n: Option<usize>) -> Result<Multivector> {
        let n = self.size(n)?;
        self.vector(Vector::from_fn(n, |_, _| rng.uniform(-1.0, 1.0)).as_slice())
    }

    /// All coefficients of one grade, uniform on [-1, 1]. Not a blade in general.
    pub fn random_k_vector(&self, rng: &mut Rng, grade: usize, n: Option<usize>) -> Result<Multivector> {
        let blades = crate::spaces::factories::combinations(self.size(n)?, grade);
        self.multivector_from_terms(blades.iter().map(|c| (c.iter().fold(0, |b, &i| b | 1 << i), rng.uniform(-1.0, 1.0))))
    }

    /// The outer product of random vectors.
    pub fn random_blade(&self, rng: &mut Rng, grade: usize, n: Option<usize>) -> Result<Multivector> {
        let factors = (0..grade).map(|_| self.random_vector(rng, n)).collect::<Result<Vec<_>>>()?;
        self.outer_product(&factors)
    }

    /// All coefficients of all grades uniform on [-1, 1].
    pub fn random_multivector(&self, rng: &mut Rng, n: Option<usize>) -> Result<Multivector> {
        let n = self.size(n)?;
        super::multivector::check_dense(n)?;
        self.multivector(&(0..1usize << n).map(|_| rng.uniform(-1.0, 1.0)).collect::<Vec<_>>())
    }

    // ----------------------------------------------------------- product kernels

    /// Wrap terms that are known to be valid and sorted; exact zeros are removed.
    pub(crate) fn wrap(&self, mut terms: Terms) -> Multivector {
        terms.retain(|t| t.1 != 0.0);
        Multivector::raw(self.clone(), terms)
    }

    /// Terms of a product. `commuting` keeps only the pairs of basis blades that commute (`Some(true)`) or anti-commute
    /// (`Some(false)`), which gives the anti-commutator and the commutator without cancellation.
    pub(crate) fn terms_product(&self, kind: Product, a: &Terms, b: &Terms, euclidean: bool, commuting: Option<bool>) -> Terms {
        if a.is_empty() || b.is_empty() {
            return vec![];
        }
        if !euclidean && kind != Product::Op && !self.is_orthogonal() {
            return self.general_product(kind, a, b);
        }
        if kind == Product::Sp {
            return self.scalar_product(a, b, euclidean);
        }
        let metric_free = euclidean || kind == Product::Op;
        let bits = bit_length(a).max(bit_length(b));
        if bits <= 64 {
            self.orthogonal_product::<u64>(kind, a, b, metric_free, commuting, bits)
        } else {
            self.orthogonal_product::<u128>(kind, a, b, metric_free, commuting, bits)
        }
    }

    fn orthogonal_product<W: Word>(&self, kind: Product, a: &Terms, b: &Terms, metric_free: bool, commuting: Option<bool>, bits: usize) -> Terms {
        let (negative, null) = if metric_free { (W::ZERO, W::ZERO) } else { (W::cut(self.0.negative), W::cut(self.0.null)) };
        let scaled: &[(usize, f64)] = if metric_free { &[] } else { &self.0.scaled };
        let right: Vec<(W, f64)> = b.iter().map(|&(k, v)| (W::cut(k), v)).collect();
        let mut out = Accumulator::new(bits, a.len() * b.len());
        for &(ka, va) in a {
            let ia = W::cut(ka);
            let mask = W::cut(basis::swap_parity_mask(ka));
            for &(ib, vb) in &right {
                let common = ia.and(ib);
                let keep = match kind {
                    Product::Gp => true,
                    Product::Op => common == W::ZERO,
                    Product::Lcp => common == ia,
                    Product::Rcp => common == ib,
                    Product::Sp => ia == ib,
                    Product::Fdp => common == ia || common == ib,
                    Product::Hip => ia != W::ZERO && ib != W::ZERO && (common == ia || common == ib),
                };
                if !keep || common.and(null) != W::ZERO {
                    continue;
                }
                if let Some(commuting) = commuting {
                    let anti = (ia.ones() * ib.ones() + common.ones()) & 1 == 1;
                    if commuting == anti {
                        continue;
                    }
                }
                let mut v = va * vb;
                if mask.and(ib).xor(common.and(negative)).ones() & 1 == 1 {
                    v = -v;
                }
                for &(i, d) in scaled {
                    if common.bit(i) {
                        v *= d;
                    }
                }
                out.add(ia.xor(ib).wide(), v);
            }
        }
        out.finish()
    }

    fn scalar_product(&self, a: &Terms, b: &Terms, euclidean: bool) -> Terms {
        let mut values = vec![];
        let mut j = 0;
        for &(k, va) in a {
            while j < b.len() && b[j].0 < k {
                j += 1;
            }
            if j < b.len() && b[j].0 == k {
                let w = basis::reverse_sign(basis::grade_of(k));
                values.push(va * b[j].1 * if euclidean { w } else { w * self.blade_square(k) });
            }
        }
        vec![(0, U::neumaier_sum(&values))]
    }

    /// Product of the squares of the basis vectors of a blade, for a diagonal metric.
    fn blade_square(&self, blade: Blade) -> f64 {
        if blade & self.0.null != 0 {
            return 0.0;
        }
        let sign = if basis::grade_of(blade & self.0.negative) % 2 == 1 { -1.0 } else { 1.0 };
        self.0.scaled.iter().filter(|(i, _)| blade >> i & 1 == 1).fold(sign, |w, (_, d)| w * d)
    }

    // A metric that is not diagonal

    fn general_product(&self, kind: Product, a: &Terms, b: &Terms) -> Terms {
        let mut out = Accumulator::new(bit_length(a).max(bit_length(b)).max(self.dimension().unwrap_or(0)), a.len() * b.len());
        let mut cache = self.0.blade_products.lock().unwrap();
        for &(ia, va) in a {
            for &(ib, vb) in b {
                let grade = basis::product_grade(kind, basis::grade_of(ia), basis::grade_of(ib));
                if grade.is_none() && kind != Product::Gp {
                    continue;
                }
                let w = va * vb;
                for &(k, c) in self.blade_product(ia, ib, &mut cache).iter() {
                    if grade.is_none_or(|g| basis::grade_of(k) == g) {
                        out.add(k, w * c);
                    }
                }
            }
        }
        out.finish()
    }

    /// `e_i ⌋ e_B`.
    fn contract_basis_vector(&self, i: usize, blade: Blade) -> Terms {
        let metric = self.0.form.as_ref().expect("a general metric has a form").metric();
        let mut sign = 1.0;
        let mut out = vec![];
        for b in basis::iterate_indices(blade) {
            let m = metric[(i, b)];
            if m != 0.0 {
                out.push((blade ^ (1 << b), sign * m));
            }
            sign = -sign;
        }
        out
    }

    /// `e_A e_B` by the recursion `(e_i ∧ R) X = e_i (R X) - (e_i ⌋ R) X`.
    fn blade_product(&self, a: Blade, b: Blade, cache: &mut HashMap<(Blade, Blade), Arc<Terms>>) -> Arc<Terms> {
        if a == 0 {
            return Arc::new(vec![(b, 1.0)]);
        }
        if b == 0 {
            return Arc::new(vec![(a, 1.0)]);
        }
        if let Some(hit) = cache.get(&(a, b)) {
            return hit.clone();
        }
        let i = a.trailing_zeros() as usize;
        let low: Blade = 1 << i;
        let rest = a ^ low;
        let mut out = Accumulator::new(MAX_BASIS_VECTORS, 0);
        for &(k, c) in self.blade_product(rest, b, cache).iter() {
            if k & low == 0 {
                out.add(k | low, basis::op_sign(low, k) as f64 * c);
            }
            for (t, m) in self.contract_basis_vector(i, k) {
                out.add(t, m * c);
            }
        }
        for (r, m) in self.contract_basis_vector(i, rest) {
            for &(t, c) in self.blade_product(r, b, cache).iter() {
                out.add(t, -m * c);
            }
        }
        let mut terms = out.finish();
        terms.retain(|t| t.1 != 0.0);
        let terms = Arc::new(terms);
        cache.insert((a, b), terms.clone());
        terms
    }
}

/// One more than the largest basis index in use.
pub(crate) fn bit_length(terms: &Terms) -> usize {
    terms.last().map_or(0, |t| MAX_BASIS_VECTORS - t.0.leading_zeros() as usize)
}

/// Bit masks of 64 or 128 bits: 64-bit words make the inner loop of the products faster.
trait Word: Copy + PartialEq {
    const ZERO: Self;
    fn cut(b: Blade) -> Self;
    fn wide(self) -> Blade;
    fn and(self, o: Self) -> Self;
    fn xor(self, o: Self) -> Self;
    fn ones(self) -> u32;
    fn bit(self, i: usize) -> bool;
}
macro_rules! word {
    ($t:ty) => {
        impl Word for $t {
            const ZERO: Self = 0;
            fn cut(b: Blade) -> Self {
                b as $t
            }
            fn wide(self) -> Blade {
                self as Blade
            }
            fn and(self, o: Self) -> Self {
                self & o
            }
            fn xor(self, o: Self) -> Self {
                self ^ o
            }
            fn ones(self) -> u32 {
                self.count_ones()
            }
            fn bit(self, i: usize) -> bool {
                (self as Blade) >> i & 1 == 1
            }
        }
    };
}
word!(u64);
word!(u128);

/// Multiplicative hash for bit masks; the default hasher of the standard library is several times slower.
#[derive(Default)]
struct BladeHasher(u64);
impl Hasher for BladeHasher {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.write_u128(b as u128);
        }
    }
    fn write_u128(&mut self, x: u128) {
        let x = (x as u64) ^ ((x >> 64) as u64).rotate_left(32) ^ self.0;
        let h = x.wrapping_mul(0x9E37_79B9_7F4A_7C15);
        self.0 = h ^ (h >> 32);
    }
}

/// Sums of coefficients by blade: a dense array if the product fills enough of it, else a hash map.
enum Accumulator {
    Dense(Vec<f64>),
    Sparse(HashMap<Blade, f64, BuildHasherDefault<BladeHasher>>),
}
impl Accumulator {
    fn new(bits: usize, pairs: usize) -> Self {
        if bits <= MAX_DENSE_BITS && (1usize << bits) <= 8 * pairs.max(4) {
            Accumulator::Dense(vec![0.0; 1 << bits])
        } else {
            Accumulator::Sparse(HashMap::default())
        }
    }
    #[inline]
    fn add(&mut self, blade: Blade, v: f64) {
        match self {
            Accumulator::Dense(c) => c[blade as usize] += v,
            Accumulator::Sparse(m) => *m.entry(blade).or_insert(0.0) += v,
        }
    }
    fn finish(self) -> Terms {
        match self {
            Accumulator::Dense(c) => c.into_iter().enumerate().filter(|t| t.1 != 0.0).map(|(k, v)| (k as Blade, v)).collect(),
            Accumulator::Sparse(m) => {
                let mut t: Terms = m.into_iter().collect();
                t.sort_unstable_by_key(|t| t.0);
                t
            }
        }
    }
}
