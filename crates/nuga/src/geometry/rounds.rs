//! Orthonormal bases of conformal rounds and tangents, and the centre and squared radius of such a basis (port of
//! `nuga/geometry/_rounds.py`). Shared by the canonical `(e₊, e₋)` and the Witt `(e_o, e_∞)` models.
//!
//! Every vector of the span is `w·e_o + v + s·e_∞` with a Euclidean part v. The span has one direction P with a nonzero
//! weight w, and k - 1 directions `dᵢ + δᵢ·e_∞` with zero weight. The centre c satisfies `c·dᵢ = δᵢ`, and `c - p` lies in
//! the span of the dᵢ, where `p = v/w` for P. The squared radius is `|c - p|² - P²/w²` for a direct (OPNS) blade and its
//! negative for a dual one.
//!
//! If all basis vectors had a weight, the rounding errors of their coefficients would become errors of about `ε·|c|²`
//! relative to c. [`create_basis`] puts the weight in one vector only and makes that vector as short as possible, so
//! rounds far from the origin keep their accuracy.
use crate::error::{runtime_err, Result};
use crate::mat::{self, Mat, Vector};
use crate::tolerances::MACHINE_EPSILON;

/// The Euclidean parts and the coefficients of `e_o` and `e_∞` of a set of columns.
pub struct NullCoordinates {
    pub euclidean: Mat,
    pub weights: Vector,
    pub infinities: Vector,
}

/// Basis of `(e_o + c + ½(|c|² + ρ²) e_∞) ∧ T_c[E]`, orthonormal in the Euclidean metric of the coordinates.
///
/// `attitude` holds an orthonormal basis of E in its columns. The last two arguments are the Euclidean squared norms of
/// the coordinates of `e_o` and `e_∞`. The second result is the factor between the blade and the wedge of the basis
/// vectors.
pub fn create_basis(center: &Vector, attitude: &Mat, squared_radius: f64, origin_squared_norm: f64, infinity_squared_norm: f64) -> (NullCoordinates, f64) {
    let (n, k) = (center.len(), attitude.ncols());
    let mut a = attitude.rows(0, n).into_owned();
    let y = a.transpose() * center;
    let mut p = center - &a * &y;
    let mut factor = 1.0;

    // Rotate the attitude basis so that only its first vector a has a component along c: c·a = pivot.
    let mut pivot = if k == 1 { y[0] } else { y.norm() };
    if k > 1 && pivot > 0.0 {
        if y[0] >= 0.0 {
            pivot = -pivot;
        }
        let mut h = y.clone();
        h[0] -= pivot;
        let scaled = &h * (2.0 / h.dot(&h));
        let ah = &a * &h;
        a -= mat::outer(&ah, &scaled);
        factor = -1.0;
    }

    // P = e_o + c⊥ + ½(|c|² + ρ²)·e_∞ + pivot·a, minus its projection on the translated vector a + pivot·e_∞.
    let translated_squared = 1.0 + infinity_squared_norm * pivot * pivot;
    let infinity = 0.5 * (p.dot(&p) - pivot * pivot + squared_radius) / translated_squared;
    let (mut weights, mut infinities) = (Vector::zeros(k + 1), Vector::zeros(k + 1));
    if k > 0 {
        let translated = translated_squared.sqrt();
        p -= a.column(0) * (infinity * infinity_squared_norm * pivot);
        a.column_mut(0).unscale_mut(translated);
        infinities[1] = pivot / translated;
        factor *= translated;
    }
    let norm = (origin_squared_norm + infinity_squared_norm * infinity * infinity + p.dot(&p)).sqrt();
    weights[0] = 1.0 / norm;
    infinities[0] = infinity / norm;
    let mut euclidean = Mat::zeros(n, k + 1);
    euclidean.set_column(0, &(p / norm));
    euclidean.columns_mut(1, k).copy_from(&a);
    (NullCoordinates { euclidean, weights, infinities }, factor * norm)
}

/// Centre c and ρ² of the blade, where ρ² has the sign for a direct (OPNS) blade.
///
/// A tangent of grade 1 is a null vector, so `w = |v|²/(2s)` gives its weight without cancellation when the point is far
/// from the origin. `is_tangent` allows this and returns `ρ² = 0`.
pub fn decode(basis: &NullCoordinates, is_tangent: bool) -> Result<(Vector, f64)> {
    let NullCoordinates { euclidean, weights, infinities } = basis;
    let k = euclidean.ncols();
    let norm = weights.norm();
    // The coefficients of a unit vector have rounding errors of about ε, so a smaller weight carries no information.
    if !(norm > 64.0 * MACHINE_EPSILON) || !norm.is_finite() {
        return runtime_err("Degenerate round: ∞⌋X vanishes, so the blade has no centre.");
    }

    // The reflection H = I - 2hhᵀ/(hᵀh) maps the weights to (∓norm, 0, ..., 0). The same H acts on the columns.
    let mut w = if weights[0] >= 0.0 { -norm } else { norm };
    let mut h = weights.clone();
    h[0] -= w;
    let scaled = &h * (2.0 / h.dot(&h));
    let v = euclidean - mat::outer(&(euclidean * &h), &scaled);
    let s = infinities - &scaled * infinities.dot(&h);

    let v0 = v.column(0).into_owned();
    let square = v0.dot(&v0);
    if is_tangent && k == 1 && s[0].abs() > w.abs() {
        w = square / (2.0 * s[0]);
    }
    let point = v0 / w;
    let point_square = square / w / w - 2.0 * (s[0] / w);
    if k == 1 {
        return Ok((point, if is_tangent { 0.0 } else { -point_square }));
    }

    // c = p + D·(DᵀD)⁻¹·(δ - Dᵀp) through D = QR: c - p = Q·R⁻ᵀ·(δ - Dᵀp).
    let d = v.columns(1, k - 1).into_owned();
    let (q, r) = mat::qr(&d);
    let rhs = s.rows(1, k - 1) - d.transpose() * &point;
    let Some(x) = r.transpose().solve_lower_triangular(&rhs) else {
        return runtime_err("Degenerate round: the directions of the blade are dependent.");
    };
    let offset = q * x;
    let squared_radius = if is_tangent { 0.0 } else { offset.dot(&offset) - point_square };
    Ok((point + offset, squared_radius))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn far_rounds_keep_center_and_radius() {
        let attitude = mat::qr(&Mat::from_row_slice(3, 2, &[1.0, 0.2, -0.4, 0.9, 0.3, 0.5])).0;
        for distance in [0.0, 1.0, 1e3, 1e5] {
            for squared_radius in [0.7, -0.4] {
                for (o, i) in [(0.5, 2.0), (1.0, 1.0)] {
                    let center = Vector::from_vec(vec![0.6, -0.64, 0.48]) * distance;
                    let (basis, _) = create_basis(&center, &attitude, squared_radius, o, i);
                    let (c, r) = decode(&basis, false).unwrap();
                    assert!((c - &center).norm() <= 1e-14 * (1.0 + distance));
                    assert!((r - squared_radius).abs() <= 1e-13 * (1.0 + distance * distance));
                }
            }
        }
    }
}
