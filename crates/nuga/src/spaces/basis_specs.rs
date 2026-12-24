//! Named bases: labels for LaTeX and text output, and the change between the metric basis and the display basis (port
//! of `nuga/spaces/basis_specs.py`).
//!
//! The conformal display basis is (e_o, e₁, …, e_n, e_∞), with e_o = ½(e₋ − e₊) and e_∞ = e₋ + e₊ in terms of the basis
//! (e₁, …, e_n, e₊, e₋) that stores the metric, as in [`crate::geometry`].
use super::Space;
use crate::algebra::{from_subspace, GeometricAlgebra, Multivector};
use crate::error::{value_err, Result};
use crate::mat::{self, Mat};
use crate::subspaces::{fmt_g, Subspace};

/// (forward, inverse) coordinate maps between (e₁…e_n, e₊, e₋) and (e_o, e₁…e_n, e_∞).
pub fn cga_basis_matrices(n: usize) -> (Mat, Mat) {
    let (mut forward, mut inverse) = (Mat::zeros(n + 2, n + 2), Mat::zeros(n + 2, n + 2));
    for k in 0..n {
        forward[(k + 1, k)] = 1.0;
        inverse[(k, k + 1)] = 1.0;
    }
    (forward[(0, n)], forward[(n + 1, n)]) = (-1.0, 0.5);
    (forward[(0, n + 1)], forward[(n + 1, n + 1)]) = (1.0, 0.5);
    (inverse[(n, 0)], inverse[(n + 1, 0)]) = (-0.5, 0.5);
    (inverse[(n, n + 1)], inverse[(n + 1, n + 1)]) = (1.0, 1.0);
    (forward, inverse)
}

/// A canonical space with the names of its display basis (`QuadraticSpaceBasisSpecs`).
#[derive(Debug, Clone)]
pub struct BasisSpecs {
    pub space: Space,
    pub euclidean_space: Space,
    pub latex_labels: Vec<String>,
    pub text_labels: Vec<String>,
    pub basis_map: Mat,
    pub basis_map_inverse: Mat,
}

impl BasisSpecs {
    /// Euclidean space of n ≥ 2 dimensions, labels 1…n.
    pub fn vga(n: usize) -> Result<Self> {
        if n < 2 {
            return value_err("At least two dimensions are required.");
        }
        let labels: Vec<String> = (1..=n).map(|i| i.to_string()).collect();
        Ok(BasisSpecs {
            space: Space::canonical_euclidean(n)?,
            euclidean_space: Space::euclidean(n)?,
            latex_labels: labels.clone(),
            text_labels: labels,
            basis_map: mat::eye(n),
            basis_map_inverse: mat::eye(n),
        })
    }
    /// Conformal space of n ≥ 4 dimensions (n − 2 Euclidean ones), shown in the null basis (e_o, …, e_∞), or with
    /// `orthogonal` in the basis (…, e₊, e₋).
    pub fn cga(n: usize, orthogonal: bool) -> Result<Self> {
        if n < 4 {
            return value_err("At least four dimensions are required.");
        }
        let labels = |first: Option<&str>, last: &[&str]| -> Vec<String> {
            first.map(str::to_string).into_iter().chain((1..=n - 2).map(|i| i.to_string())).chain(last.iter().map(|s| s.to_string())).collect()
        };
        let (latex_labels, text_labels, (basis_map, basis_map_inverse)) = if orthogonal {
            (labels(None, &["+", "-"]), labels(None, &["+", "-"]), (mat::eye(n), mat::eye(n)))
        } else {
            (labels(Some("o"), &[r"\infty"]), labels(Some("o"), &["∞"]), cga_basis_matrices(n - 2))
        };
        Ok(BasisSpecs { space: Space::canonical_minkowski(n)?, euclidean_space: Space::euclidean(n - 2)?, latex_labels, text_labels, basis_map, basis_map_inverse })
    }
    /// The dimension n of the space.
    pub fn dimension(&self) -> usize {
        self.space.dimensions()
    }

    /// Coefficients in the display basis with the indices of their blade, ordered by grade.
    ///
    /// The algebra of `x` must have the metric of `space`. Coefficients up to `tolerance` times the largest one are
    /// dropped.
    pub fn display_terms(&self, x: &Multivector, tolerance: f64) -> Result<Vec<(Vec<usize>, f64)>> {
        let n = self.dimension();
        if x.span_dimension() > n {
            return value_err(format!("The multivector must lie in a space of {n} dimensions."));
        }
        let changed;
        let x = if self.basis_map == mat::eye(n) {
            x
        } else {
            let plain = GeometricAlgebra::euclidean();
            let columns = plain.vectors(&self.basis_map)?;
            let mut total = plain.zero();
            for (indices, value) in x.indexed_terms() {
                total = total.add(&plain.outer_product(indices.iter().map(|&i| &columns[i]))?.times(value))?;
            }
            changed = total;
            &changed
        };
        let terms = x.indexed_terms();
        let limit = tolerance * terms.iter().fold(0.0f64, |a, t| a.max(t.1.abs()));
        let mut kept: Vec<_> = terms.into_iter().filter(|t| t.1.abs() > limit).collect();
        kept.sort_by(|a, b| (a.0.len(), &a.0).cmp(&(b.0.len(), &b.0)));
        Ok(kept)
    }
    /// [`Self::display_terms`] of a subspace of `space`.
    pub fn display_terms_of_subspace(&self, x: &Subspace, tolerance: f64) -> Result<Vec<(Vec<usize>, f64)>> {
        self.display_terms(&from_subspace(x)?, tolerance)
    }
    /// LaTeX text in the display basis; see [`Self::display_terms`] for the arguments.
    pub fn to_latex(&self, x: &Multivector, tolerance: f64) -> Result<String> {
        let blade = |idx: &[usize]| format!(r"\boldsymbol{{e}}_{{{}}}", self.names(&self.latex_labels, idx).join(","));
        self.format(x, tolerance, blade, |m, e| format!(r"{m}\times10^{{{e}}}"), "")
    }
    /// Plain text in the display basis; see [`Self::display_terms`] for the arguments.
    pub fn to_text(&self, x: &Multivector, tolerance: f64) -> Result<String> {
        let blade = |idx: &[usize]| format!("<{}>", self.names(&self.text_labels, idx).join(", "));
        self.format(x, tolerance, blade, |m, e| format!("{m} * 10^{e}"), "<>")
    }

    fn names<'a>(&self, labels: &'a [String], indices: &[usize]) -> Vec<&'a str> {
        indices.iter().map(|&i| labels[i].as_str()).collect()
    }
    fn format(&self, x: &Multivector, tolerance: f64, blade: impl Fn(&[usize]) -> String, power: impl Fn(&str, i32) -> String, scalar_suffix: &str) -> Result<String> {
        let mut text = String::new();
        for (idx, value) in self.display_terms(x, tolerance)? {
            match (text.is_empty(), value < 0.0) {
                (true, true) => text.push('-'),
                (true, false) => {}
                (false, true) => text.push_str(" - "),
                (false, false) => text.push_str(" + "),
            }
            if !idx.is_empty() && value.abs() == 1.0 {
                text.push_str(&blade(&idx));
                continue;
            }
            let number = fmt_g(value.abs(), 8, true);
            text.push_str(&match number.split_once('E') {
                Some((mantissa, exponent)) => power(mantissa, exponent.parse().unwrap_or(0)),
                None => number,
            });
            if idx.is_empty() {
                text.push_str(scalar_suffix);
            } else {
                text.push(' ');
                text.push_str(&blade(&idx));
            }
        }
        Ok(if text.is_empty() { "0".into() } else { text })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn text_and_latex() {
        let s = BasisSpecs::vga(3).unwrap();
        let ga = GeometricAlgebra::euclidean();
        let x = ga.multivector_from_terms([(0, 2.0), (0b001, -1.0), (0b011, 1.5e-12)]).unwrap();
        assert_eq!(s.to_text(&x, 0.0).unwrap(), "2<> - <1> + 1.5 * 10^-12 <1, 2>");
        assert_eq!(s.to_latex(&x, 0.0).unwrap(), r"2 - \boldsymbol{e}_{1} + 1.5\times10^{-12} \boldsymbol{e}_{1,2}");
        assert_eq!(s.to_text(&x, 1e-10).unwrap(), "2<> - <1>");
        assert_eq!(s.to_text(&ga.zero(), 0.0).unwrap(), "0");
    }

    #[test]
    fn conformal_basis() {
        let (forward, inverse) = cga_basis_matrices(3);
        assert_eq!(&forward * &inverse, mat::eye(5));
        let s = BasisSpecs::cga(5, false).unwrap();
        let ga = GeometricAlgebra::from_space(&s.space);
        let e = |j: usize| ga.vector(mat::col(&inverse, j).as_slice()).unwrap();
        assert_eq!(s.to_text(&e(4), 0.0).unwrap(), "<∞>");
        assert_eq!(s.to_latex(&e(0).op(&e(4)).unwrap(), 0.0).unwrap(), r"\boldsymbol{e}_{o,\infty}");
        assert_eq!(BasisSpecs::cga(5, true).unwrap().to_text(&ga.vector_term(4, 1.0).unwrap(), 0.0).unwrap(), "<->");
        let point = ga.vector(&[1.0, 2.0, 3.0, 6.5, 7.5]).unwrap();
        assert_eq!(s.to_text(&point, 0.0).unwrap(), "<o> + <1> + 2 <2> + 3 <3> + 7 <∞>");
        assert!(BasisSpecs::cga(3, false).is_err());
    }
}
