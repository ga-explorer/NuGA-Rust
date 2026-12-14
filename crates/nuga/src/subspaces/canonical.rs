//! Port of `nuga/subspaces/canonical.py` (CGA text output and e_o / e_inf scalars) and
//! `nuga/subspaces/sylvester.py` (metric-orthogonal basis).
use super::{fmt_g, Subspace};
use crate::error::{runtime_err, Result};
use crate::kernels::utils as U;
use crate::mat::Mat;

impl Subspace {
    fn cga_indices(&self) -> (usize, usize) {
        let n = self.space_dimensions();
        (n - 2, n - 1)
    }
    pub fn get_cga_vector_eo_scalar(&self) -> Result<f64> {
        if !self.is_vector() {
            return runtime_err("Subspace is not a vector.");
        }
        if self.space().is_euclidean() {
            return Ok(0.0);
        }
        let (ep, en) = self.cga_indices();
        if self.space().is_minkowski() {
            let b = self.basis_matrix();
            return Ok(self.weight() * (b[(en, 0)] - b[(ep, 0)]));
        }
        runtime_err("The space is not a Minkowski (conformal) space.")
    }
    pub fn get_cga_vector_ei_scalar(&self) -> Result<f64> {
        if !self.is_vector() {
            return runtime_err("Subspace is not a vector.");
        }
        if self.space().is_euclidean() {
            return Ok(0.0);
        }
        let (ep, en) = self.cga_indices();
        if self.space().is_minkowski() {
            let b = self.basis_matrix();
            return Ok(self.weight() * (b[(en, 0)] + b[(ep, 0)]) / 2.0);
        }
        runtime_err("The space is not a Minkowski (conformal) space.")
    }
    fn epn_subscripts(&self) -> Vec<String> {
        let n = self.space_dimensions();
        let mut subs: Vec<String> = (1..=n).map(|i| i.to_string()).collect();
        subs[n - 2] = "p".into();
        subs[n - 1] = "n".into();
        subs
    }
    pub fn to_cga_epn_text(&self) -> String {
        self.to_ga_text(Some(&self.epn_subscripts()))
    }
    pub fn to_cga_epn_latex(&self) -> String {
        self.to_ga_latex(Some(&self.epn_subscripts()))
    }
    fn eoi_terms(&self) -> Result<Vec<(Vec<usize>, f64)>> {
        if !self.space().is_minkowski() {
            return runtime_err("The space is not a Minkowski (conformal) space.");
        }
        let n = self.space_dimensions();
        let (plus, minus) = (n - 2, n - 1);
        let z = self.tolerances().zero;
        let mut new: Vec<(Vec<usize>, f64)> = vec![];
        let mut add = |mut key: Vec<usize>, value: f64| {
            key.sort_unstable();
            let pos = new.iter().position(|(k, _)| *k == key);
            let v = pos.map(|p| new[p].1).unwrap_or(0.0) + value;
            match pos {
                Some(p) if v.abs() <= z => {
                    new.remove(p);
                }
                Some(p) => new[p].1 = v,
                None if v.abs() <= z => {}
                None => new.push((key, v)),
            }
        };
        for (key, coeff) in self.get_ga_basis_scalar_dictionary(1.0) {
            let has_plus = key.contains(&plus);
            let has_minus = key.contains(&minus);
            let euclid: Vec<usize> = key.iter().copied().filter(|&i| i != plus && i != minus).collect();
            let with = |extra: &[usize]| {
                let mut k = euclid.clone();
                k.extend_from_slice(extra);
                k
            };
            match (has_plus, has_minus) {
                (false, false) => add(euclid.clone(), coeff),
                (true, false) => {
                    add(with(&[plus]), -coeff);
                    add(with(&[minus]), 0.5 * coeff);
                }
                (false, true) => {
                    add(with(&[plus]), coeff);
                    add(with(&[minus]), 0.5 * coeff);
                }
                (true, true) => add(with(&[plus, minus]), -coeff),
            }
        }
        let mut terms: Vec<(Vec<usize>, f64)> = new.into_iter().filter(|(_, v)| v.abs() > z).collect();
        terms.sort_by(|a, b| (a.0.len(), &a.0).cmp(&(b.0.len(), &b.0)));
        Ok(terms)
    }
    fn format_number(&self, value: f64, latex: bool) -> String {
        if value.is_nan() {
            return "\\text{NaN}".into();
        }
        if value.is_infinite() {
            return "\\infty".into();
        }
        let eq = self.tolerances().equivalence;
        if (value - value.round()).abs() <= eq {
            return format!("{}", value.round() as i64);
        }
        if latex {
            for (num, den) in [(1, 2), (1, 4), (3, 4), (1, 3), (2, 3), (1, 6), (5, 6)] {
                if (value - num as f64 / den as f64).abs() <= eq {
                    return format!("\\frac{{{num}}}{{{den}}}");
                }
            }
            for den in 2..21 {
                let num = (value * den as f64).round();
                if (value - num / den as f64).abs() <= eq && num.abs() > self.tolerances().zero {
                    return if (num - 1.0).abs() <= eq { format!("\\frac{{1}}{{{den}}}") } else { format!("\\frac{{{:?}}}{{{den}}}", num) };
                }
            }
        }
        fmt_g(value, 6, true)
    }
    fn eoi_string(&self, latex: bool) -> Result<String> {
        let terms = self.eoi_terms()?;
        if terms.is_empty() {
            return Ok("0".into());
        }
        let n = self.space_dimensions();
        let eq = self.tolerances().equivalence;
        let mut parts = String::new();
        for (t, (key, c)) in terms.iter().enumerate() {
            let a = c.abs();
            let prefix = if t == 0 {
                if *c < 0.0 {
                    "-"
                } else {
                    ""
                }
            } else if *c < 0.0 {
                " - "
            } else {
                " + "
            };
            if key.is_empty() {
                parts += &format!("{prefix}{}", self.format_number(a, latex));
                continue;
            }
            let coeff = if (a - 1.0).abs() < eq { String::new() } else { self.format_number(a, latex) + " " };
            let names: Vec<String> = key
                .iter()
                .map(|&idx| {
                    if idx == n - 2 {
                        "o".to_string()
                    } else if idx == n - 1 {
                        if latex { "\\infty".to_string() } else { "∞".to_string() }
                    } else {
                        (idx + 1).to_string()
                    }
                })
                .collect();
            let blade = if latex { format!("\\boldsymbol{{e}}_{{{}}}", names.join(",")) } else { format!("<{}>", names.join(",")) };
            parts += &format!("{prefix}{coeff}{blade}");
        }
        Ok(if parts.is_empty() { "0".into() } else { parts })
    }
    pub fn to_cga_eoi_text(&self) -> Result<String> {
        self.eoi_string(false)
    }
    pub fn to_cga_eoi_latex(&self) -> Result<String> {
        self.eoi_string(true)
    }

    /// `SylvesterSubspace.get_metric_orthogonal_basis`.
    pub fn get_metric_orthogonal_basis(&self) -> Mat {
        if self.space().is_euclidean() {
            return self.basis_matrix().clone();
        }
        let (_, w) = crate::mat::eigh(&U::symmetrize(&self.metric_gram_matrix()));
        self.basis_matrix() * w
    }
}
