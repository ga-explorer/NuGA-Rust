//! Dense multivectors in the Clifford algebra of a [`QuadraticForm`] (port of
//! `clifford/multivector.py`). 2ⁿ coefficients on the outer-product basis; coefficient k
//! multiplies e_A where A are the set bits of k (0-based). The geometric product table is built
//! with the Chevalley recursion, so non-diagonal metrics need no change of basis.
use std::sync::Arc;

use crate::error::{NugaError, Result};
use crate::mat::{Mat, Vector};

use super::form::QuadraticForm;

pub const MAX_DIMENSION: usize = 7;

fn grade_of(mask: usize) -> usize {
    mask.count_ones() as usize
}
fn bits(mut mask: usize) -> Vec<usize> {
    let (mut out, mut i) = (vec![], 0);
    while mask != 0 {
        if mask & 1 == 1 {
            out.push(i);
        }
        mask >>= 1;
        i += 1;
    }
    out
}
/// Sign of sorting the concatenated index lists of blades a then b.
fn reorder_sign(mut a: usize, b: usize) -> f64 {
    a >>= 1;
    let mut swaps = 0u32;
    while a != 0 {
        swaps += (a & b).count_ones();
        a >>= 1;
    }
    if swaps & 1 == 1 { -1.0 } else { 1.0 }
}

/// Per-space tables: geometric/outer products as t[a][k][c] = coefficient of e_k in e_a e_c.
pub struct Algebra {
    pub n: usize,
    pub size: usize,
    metric: Mat,
    pub grades: Vec<usize>,
    pub reverse_signs: Vec<f64>,
    pub involution_signs: Vec<f64>,
    outer: Vec<f64>,
    geometric: Vec<f64>,
}

impl Algebra {
    fn new(space: &QuadraticForm) -> Result<Self> {
        let n = space.dimension();
        if n > MAX_DIMENSION {
            return Err(NugaError::Value(format!("dense multivectors support dimension <= {}, got {}", MAX_DIMENSION, n)));
        }
        let size = 1usize << n;
        let grades: Vec<usize> = (0..size).map(grade_of).collect();
        let reverse_signs = grades.iter().map(|&g| if (g * g.saturating_sub(1) / 2) & 1 == 1 { -1.0 } else { 1.0 }).collect();
        let involution_signs = grades.iter().map(|&g| if g & 1 == 1 { -1.0 } else { 1.0 }).collect();
        let mut alg = Algebra { n, size, metric: space.metric().clone(), grades, reverse_signs, involution_signs, outer: vec![], geometric: vec![] };
        alg.outer = alg.build_outer();
        alg.geometric = alg.build_geometric();
        Ok(alg)
    }
    #[inline]
    fn at(&self, a: usize, k: usize, c: usize) -> usize {
        (a * self.size + k) * self.size + c
    }
    fn build_outer(&self) -> Vec<f64> {
        let size = self.size;
        let mut t = vec![0.0; size * size * size];
        for a in 0..size {
            for c in 0..size {
                if a & c == 0 {
                    t[self.at(a, a | c, c)] = reorder_sign(a, c);
                }
            }
        }
        t
    }
    /// e_i ⌋ e_A as (coefficient, blade) terms.
    fn vector_left_contraction(&self, i: usize, mask: usize) -> Vec<(f64, usize)> {
        let mut terms = vec![];
        for (j, b) in bits(mask).into_iter().enumerate() {
            let m = self.metric[(i, b)];
            if m != 0.0 {
                terms.push((if j % 2 == 1 { -m } else { m }, mask ^ (1 << b)));
            }
        }
        terms
    }
    /// e_i X for every column of x (size × size, rows are blades), row-major.
    fn vector_times(&self, i: usize, x: &[f64]) -> Vec<f64> {
        let size = self.size;
        let mut out = vec![0.0; size * size];
        let bit = 1usize << i;
        for mask in 0..size {
            let row = &x[mask * size..(mask + 1) * size];
            if row.iter().all(|&v| v == 0.0) {
                continue;
            }
            if mask & bit == 0 {
                let s = reorder_sign(bit, mask);
                let dst = (mask | bit) * size;
                for c in 0..size {
                    out[dst + c] += s * row[c];
                }
            }
            for (coef, target) in self.vector_left_contraction(i, mask) {
                for c in 0..size {
                    out[target * size + c] += coef * row[c];
                }
            }
        }
        out
    }
    fn build_geometric(&self) -> Vec<f64> {
        let size = self.size;
        let mut left: Vec<Vec<f64>> = vec![vec![0.0; size * size]; size];
        for k in 0..size {
            left[0][k * size + k] = 1.0;
        }
        for mask in 1..size {
            let low = mask.trailing_zeros() as usize;
            let rest = mask ^ (1 << low);
            let mut m = self.vector_times(low, &left[rest]);
            for (coef, target) in self.vector_left_contraction(low, rest) {
                for (d, s) in m.iter_mut().zip(left[target].iter()) {
                    *d -= coef * s;
                }
            }
            left[mask] = m;
        }
        left.concat()
    }
    /// einsum("a,akc,c->k").
    fn product(&self, table: &[f64], x: &[f64], y: &[f64]) -> Vec<f64> {
        let size = self.size;
        let mut out = vec![0.0; size];
        for a in 0..size {
            let xa = x[a];
            if xa == 0.0 {
                continue;
            }
            for k in 0..size {
                let row = &table[self.at(a, k, 0)..self.at(a, k, 0) + size];
                let mut s = 0.0;
                for c in 0..size {
                    s += row[c] * y[c];
                }
                out[k] += xa * s;
            }
        }
        out
    }
}

fn algebra(space: &QuadraticForm) -> Result<Arc<Algebra>> {
    space.0.algebra.get_or_init(|| Algebra::new(space).map(Arc::new)).clone()
}

/// An immutable element of the Clifford algebra Cl(V, Q).
#[derive(Clone)]
pub struct Multivector {
    space: QuadraticForm,
    alg: Arc<Algebra>,
    c: Arc<[f64]>,
}

impl std::fmt::Debug for Multivector {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.repr())
    }
}

impl Multivector {
    pub fn new(space: &QuadraticForm, coefficients: &[f64]) -> Result<Self> {
        let alg = algebra(space)?;
        if coefficients.len() != alg.size {
            return Err(NugaError::Value(format!("expected {} coefficients, got shape ({},)", alg.size, coefficients.len())));
        }
        Ok(Multivector { space: space.clone(), alg, c: coefficients.into() })
    }
    fn make(&self, c: Vec<f64>) -> Self {
        Multivector { space: self.space.clone(), alg: self.alg.clone(), c: c.into() }
    }

    // factories
    pub fn zero(space: &QuadraticForm) -> Result<Self> {
        Self::new(space, &vec![0.0; 1 << space.dimension()])
    }
    pub fn scalar(space: &QuadraticForm, value: f64) -> Result<Self> {
        let mut c = vec![0.0; 1 << space.dimension()];
        c[0] = value;
        Self::new(space, &c)
    }
    pub fn vector(space: &QuadraticForm, coordinates: &[f64]) -> Result<Self> {
        let n = space.dimension();
        if coordinates.len() != n {
            return Err(NugaError::Value(format!("expected {} coordinates, got shape ({},)", n, coordinates.len())));
        }
        let mut c = vec![0.0; 1 << n];
        for i in 0..n {
            c[1 << i] = coordinates[i];
        }
        Self::new(space, &c)
    }
    /// weight · e_{i1} ∧ e_{i2} ∧ … for indices in the order given.
    pub fn basis_blade(space: &QuadraticForm, indices: &[usize], weight: f64) -> Result<Self> {
        let mut seen = std::collections::HashSet::new();
        if !indices.iter().all(|i| seen.insert(*i)) {
            return Self::zero(space);
        }
        let (mut mask, mut sign) = (0usize, 1.0);
        for &i in indices {
            if i >= space.dimension() {
                return Err(NugaError::Index(format!("basis index {} out of range for dimension {}", i, space.dimension())));
            }
            sign *= reorder_sign(mask, 1 << i);
            mask |= 1 << i;
        }
        let mut c = vec![0.0; 1 << space.dimension()];
        c[mask] = sign * weight;
        Self::new(space, &c)
    }
    pub fn pseudoscalar(space: &QuadraticForm) -> Result<Self> {
        let idx: Vec<usize> = (0..space.dimension()).collect();
        Self::basis_blade(space, &idx, 1.0)
    }

    // properties
    pub fn space(&self) -> &QuadraticForm {
        &self.space
    }
    pub fn coefficients(&self) -> &[f64] {
        &self.c
    }
    pub fn scalar_part(&self) -> f64 {
        self.c[0]
    }
    pub fn vector_part(&self) -> Vector {
        Vector::from_iterator(self.alg.n, (0..self.alg.n).map(|i| self.c[1 << i]))
    }
    /// Grades with a coefficient whose magnitude exceeds tol.
    pub fn grades(&self, tol: f64) -> Vec<usize> {
        let mut g: Vec<usize> = (0..self.alg.size).filter(|&k| self.c[k].abs() > tol).map(|k| self.alg.grades[k]).collect();
        g.sort_unstable();
        g.dedup();
        g
    }

    // unary
    pub fn grade(&self, k: usize) -> Self {
        self.make((0..self.alg.size).map(|i| if self.alg.grades[i] == k { self.c[i] } else { 0.0 }).collect())
    }
    pub fn reverse(&self) -> Self {
        self.make(self.c.iter().zip(&self.alg.reverse_signs).map(|(a, s)| s * a).collect())
    }
    pub fn grade_involution(&self) -> Self {
        self.make(self.c.iter().zip(&self.alg.involution_signs).map(|(a, s)| s * a).collect())
    }
    pub fn clifford_conjugate(&self) -> Self {
        self.reverse().grade_involution()
    }
    /// ⟨X X̃⟩₀; equals Q(v) for a vector v.
    pub fn norm_squared(&self) -> Result<f64> {
        Ok(self.geometric_product(&self.reverse())?.scalar_part())
    }
    /// X̃ / (X X̃) when X X̃ is a non-zero scalar.
    pub fn inverse(&self) -> Result<Self> {
        let rev = self.reverse();
        let prod = self.geometric_product(&rev)?;
        let s = prod.scalar_part();
        let tol = self.space.tolerances();
        let scale = 1f64.max(prod.c.iter().fold(0f64, |a, x| a.max(x.abs())));
        if s.abs() <= tol.zero * scale || prod.c[1..].iter().any(|x| x.abs() > tol.equivalence * scale) {
            return Err(NugaError::Value("multivector is not an invertible versor (X ~X is not a non-zero scalar)".into()));
        }
        Ok(rev.times(1.0 / s))
    }

    // binary
    pub fn geometric_product(&self, other: &Self) -> Result<Self> {
        self.check_same_space(other)?;
        Ok(self.make(self.alg.product(&self.alg.geometric, &self.c, &other.c)))
    }
    pub fn outer_product(&self, other: &Self) -> Result<Self> {
        self.check_same_space(other)?;
        Ok(self.make(self.alg.product(&self.alg.outer, &self.c, &other.c)))
    }
    /// A ⌋ B = Σ_{r ≤ s} ⟨A_r B_s⟩_{s−r}.
    pub fn left_contraction(&self, other: &Self) -> Result<Self> {
        self.graded_product(other, |r, s| if s >= r { Some(s - r) } else { None })
    }
    /// A ⌊ B = Σ_{r ≥ s} ⟨A_r B_s⟩_{r−s}.
    pub fn right_contraction(&self, other: &Self) -> Result<Self> {
        self.graded_product(other, |r, s| if r >= s { Some(r - s) } else { None })
    }
    pub fn scalar_product(&self, other: &Self) -> Result<f64> {
        Ok(self.geometric_product(other)?.scalar_part())
    }
    /// (AB − BA) / 2.
    pub fn commutator(&self, other: &Self) -> Result<Self> {
        Ok(self.geometric_product(other)?.sub(&other.geometric_product(self)?)?.times(0.5))
    }
    pub fn add(&self, other: &Self) -> Result<Self> {
        self.check_same_space(other)?;
        Ok(self.make(self.c.iter().zip(other.c.iter()).map(|(a, b)| a + b).collect()))
    }
    pub fn sub(&self, other: &Self) -> Result<Self> {
        self.check_same_space(other)?;
        Ok(self.make(self.c.iter().zip(other.c.iter()).map(|(a, b)| a - b).collect()))
    }
    pub fn add_scalar(&self, s: f64) -> Self {
        let mut c = self.c.to_vec();
        c[0] += s;
        self.make(c)
    }
    pub fn neg(&self) -> Self {
        self.make(self.c.iter().map(|a| -a).collect())
    }
    pub fn times(&self, s: f64) -> Self {
        self.make(self.c.iter().map(|a| a * s).collect())
    }
    pub fn divide(&self, s: f64) -> Self {
        self.make(self.c.iter().map(|a| a / s).collect())
    }
    /// `np.allclose(a, b, rtol, atol)` on the coefficients, same space.
    pub fn isclose(&self, other: &Self, rtol: f64, atol: f64) -> bool {
        self.space == other.space && self.c.iter().zip(other.c.iter()).all(|(a, b)| (a - b).abs() <= atol + rtol * b.abs())
    }
    pub fn exactly_equals(&self, other: &Self) -> bool {
        self.space == other.space && self.c == other.c
    }

    /// `Multivector(1*e0 + 2*e01 …)` with Python's `%g` numbers.
    pub fn repr(&self) -> String {
        let mut terms = vec![];
        for (k, &c) in self.c.iter().enumerate() {
            if c != 0.0 {
                let name = if k == 0 { String::new() } else { format!("e{}", bits(k).iter().map(|i| i.to_string()).collect::<String>()) };
                let num = crate::subspaces::fmt_g6(c);
                terms.push(if name.is_empty() { num } else { format!("{}*{}", num, name) });
            }
        }
        format!("Multivector({})", if terms.is_empty() { "0".to_string() } else { terms.join(" + ") })
    }

    fn check_same_space(&self, other: &Self) -> Result<()> {
        if self.space != other.space {
            return Err(NugaError::Value("multivectors belong to different quadratic spaces".into()));
        }
        Ok(())
    }
    fn graded_product(&self, other: &Self, target: impl Fn(usize, usize) -> Option<usize>) -> Result<Self> {
        self.check_same_space(other)?;
        let n = self.alg.n;
        let mut out = vec![0.0; self.alg.size];
        for r in 0..=n {
            let a = self.grade(r);
            if a.c.iter().all(|&x| x == 0.0) {
                continue;
            }
            for s in 0..=n {
                let Some(k) = target(r, s) else { continue };
                let b = other.grade(s);
                if b.c.iter().any(|&x| x != 0.0) {
                    let p = a.geometric_product(&b)?.grade(k);
                    for (o, v) in out.iter_mut().zip(p.c.iter()) {
                        *o += v;
                    }
                }
            }
        }
        Ok(self.make(out))
    }
}

/// One multivector per coordinate row.
pub fn vectors(space: &QuadraticForm, rows: &[Vec<f64>]) -> Result<Vec<Multivector>> {
    rows.iter().map(|r| Multivector::vector(space, r)).collect()
}
