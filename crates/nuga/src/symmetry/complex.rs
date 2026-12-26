//! Dense linear algebra for small complex matrices: eigenvalues of any matrix, and an accurate singular value decomposition.
use super::kernels::{CMat, Complex};
use crate::error::{runtime_err, value_err, Result};
use crate::mat::{self, Mat};

const ZERO: Complex = Complex::new(0.0, 0.0);
const ONE: Complex = Complex::new(1.0, 0.0);

pub(crate) fn ceye(n: usize) -> CMat {
    CMat::identity(n, n)
}
/// `Re + i Im`.
pub(crate) fn complex_of(re: &Mat, im: &Mat) -> CMat {
    re.zip_map(im, Complex::new)
}
pub(crate) fn cmax_abs(a: &CMat) -> f64 {
    a.iter().fold(0.0, |m, z| z.norm().max(m))
}
pub(crate) fn csolve(a: &CMat, b: &CMat) -> Result<CMat> {
    match a.clone().lu().solve(b) {
        Some(x) => Ok(x),
        None => value_err("Singular matrix"),
    }
}
/// The matrix with the given blocks, row by row.
pub(crate) fn cblocks(rows: &[&[&CMat]]) -> CMat {
    let (r, c) = (rows.iter().map(|x| x[0].nrows()).sum(), rows[0].iter().map(|b| b.ncols()).sum());
    let (mut out, mut i) = (CMat::zeros(r, c), 0);
    for row in rows {
        let mut j = 0;
        for b in row.iter() {
            out.view_mut((i, j), b.shape()).copy_from(b);
            j += b.ncols();
        }
        i += row[0].nrows();
    }
    out
}
/// The eigenvalues of a Hermitian matrix in growing order.
pub(crate) fn hermitian_eigenvalues(a: &CMat) -> Vec<f64> {
    // Each one appears twice in the real form.
    mat::eigvalsh(&super::kernels::realify(&((a + a.adjoint()) * Complex::from(0.5)))).into_iter().step_by(2).collect()
}

/// `a = u diag(s) vᴴ` with r = min(rows, columns) singular values, largest first. The columns of `u` (or of `v` for a wide matrix) that belong to
/// zeros are zero.
pub(crate) struct ComplexSvd {
    pub u: CMat,
    pub s: Vec<f64>,
    pub v: CMat,
}
/// One-sided Jacobi rotations, which find small singular values accurately.
pub(crate) fn csvd(a: &CMat) -> ComplexSvd {
    let (m, n) = a.shape();
    if m < n {
        let d = csvd(&a.adjoint());
        return ComplexSvd { u: d.v, s: d.s, v: d.u };
    }
    let (mut w, mut v) = (a.clone(), ceye(n));
    for _ in 0..60 {
        let mut largest = 0.0f64;
        for p in 0..n {
            for q in p + 1..n {
                let (x, y, z) = (w.column(p).norm_squared(), w.column(q).norm_squared(), w.column(p).dotc(&w.column(q)));
                let size = z.norm();
                if size <= 1e-16 * (x * y).sqrt() || size < 1e-290 {
                    continue;
                }
                largest = largest.max(size / (x * y).sqrt());
                let (phase, zeta) = (z / size, (y - x) / (2.0 * size));
                let t = if zeta >= 0.0 { 1.0 } else { -1.0 } / (zeta.abs() + (1.0 + zeta * zeta).sqrt());
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = c * t;
                for part in [&mut w, &mut v] {
                    for i in 0..part.nrows() {
                        let (f, g) = (part[(i, p)], part[(i, q)] * phase.conj());
                        part[(i, p)] = f * c - g * s;
                        part[(i, q)] = f * s + g * c;
                    }
                }
            }
        }
        if largest < 1e-15 {
            break;
        }
    }
    let size: Vec<f64> = w.column_iter().map(|c| c.norm()).collect();
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|i, j| size[*j].total_cmp(&size[*i]));
    ComplexSvd {
        u: CMat::from_fn(m, n, |i, j| if size[order[j]] > 0.0 { w[(i, order[j])] / size[order[j]] } else { ZERO }),
        s: order.iter().map(|i| size[*i]).collect(),
        v: CMat::from_fn(n, n, |i, j| v[(i, order[j])]),
    }
}
/// The largest singular value.
pub(crate) fn cnorm2(a: &CMat) -> f64 {
    csvd(a).s.first().copied().unwrap_or(0.0)
}

/// The eigenvalues of a square matrix, by the QR algorithm with shifts.
pub(crate) fn ceigenvalues(a: &CMat) -> Result<Vec<Complex>> {
    let n = a.nrows();
    let mut h = a.clone();
    if !h.iter().all(|z| z.re.is_finite() && z.im.is_finite()) {
        return value_err("the matrix must be finite");
    }
    // Hessenberg form, by reflections
    for k in 0..n.saturating_sub(2) {
        let mut v = h.view((k + 1, k), (n - k - 1, 1)).into_owned();
        let size = v.norm();
        if size == 0.0 {
            continue;
        }
        let head = v[0];
        v[0] += if head.norm() > 0.0 { head / head.norm() } else { ONE } * size;
        let v = &v / Complex::from(v.norm());
        let two = Complex::from(2.0);
        let left = &v * (v.adjoint() * h.rows(k + 1, n - k - 1)) * two;
        let mut part = h.rows_mut(k + 1, n - k - 1);
        part -= left;
        let right = (h.columns(k + 1, n - k - 1) * &v) * v.adjoint() * two;
        let mut part = h.columns_mut(k + 1, n - k - 1);
        part -= right;
    }
    let mut result = vec![];
    let (mut end, mut count) = (n, 0);
    while end > 0 {
        let mut start = end - 1;
        while start > 0 {
            let near = h[(start, start)].norm() + h[(start - 1, start - 1)].norm();
            if h[(start, start - 1)].norm() <= 1e-16 * if near > 0.0 { near } else { 1.0 } {
                h[(start, start - 1)] = ZERO;
                break;
            }
            start -= 1;
        }
        if start == end - 1 {
            result.push(h[(start, start)]);
            (end, count) = (end - 1, 0);
            continue;
        }
        count += 1;
        if count > 300 {
            return runtime_err("the eigenvalues did not converge");
        }
        // The eigenvalue of the last 2 × 2 block that is nearer to the last entry
        let (a, b, c, d) = (h[(end - 2, end - 2)], h[(end - 2, end - 1)], h[(end - 1, end - 2)], h[(end - 1, end - 1)]);
        let half = (a - d) * 0.5;
        let root = (half * half + b * c).sqrt();
        let root = if (half + root).norm() >= (half - root).norm() { half + root } else { half - root };
        let mut shift = if root.norm() > 0.0 { d - b * c / root } else { d };
        if count % 12 == 0 {
            shift += Complex::from(h[(end - 1, end - 2)].norm());
        }
        let mut turns = vec![];
        for i in start..end {
            h[(i, i)] -= shift;
        }
        for k in start..end - 1 {
            let (x, y) = (h[(k, k)], h[(k + 1, k)]);
            let r = x.norm().hypot(y.norm());
            let (c, s) = if r > 0.0 { (x / r, y / r) } else { (ONE, ZERO) };
            for j in k..end {
                let (f, g) = (h[(k, j)], h[(k + 1, j)]);
                h[(k, j)] = c.conj() * f + s.conj() * g;
                h[(k + 1, j)] = c * g - s * f;
            }
            turns.push((c, s));
        }
        for (i, (c, s)) in turns.into_iter().enumerate() {
            let k = start + i;
            for j in start..(k + 2).min(end) {
                let (f, g) = (h[(j, k)], h[(j, k + 1)]);
                h[(j, k)] = f * c + g * s;
                h[(j, k + 1)] = g * c.conj() - f * s.conj();
            }
        }
        for i in start..end {
            h[(i, i)] += shift;
        }
    }
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::Rng;

    fn random(rng: &mut Rng, m: usize, n: usize) -> CMat {
        CMat::from_fn(m, n, |_, _| Complex::new(rng.standard_normal(), rng.standard_normal()))
    }

    #[test]
    fn singular_values_and_eigenvalues() {
        let mut rng = Rng::new(5);
        for (m, n) in [(1, 1), (4, 4), (6, 3), (3, 5)] {
            let a = random(&mut rng, m, n);
            let d = csvd(&a);
            let s = CMat::from_fn(d.s.len(), d.s.len(), |i, j| if i == j { d.s[i].into() } else { ZERO });
            assert!((&d.u * s * d.v.adjoint() - &a).norm() < 1e-13);
        }
        for n in 1..9 {
            let v = random(&mut rng, n, n);
            let values: Vec<Complex> = (0..n).map(|i| Complex::from_polar(1.0 + (i / 2) as f64, i as f64)).collect();
            let a = &v * CMat::from_diagonal(&nalgebra::DVector::from_vec(values.clone())) * csolve(&v, &ceye(n)).unwrap();
            let found = ceigenvalues(&a).unwrap();
            assert_eq!(found.len(), n);
            for x in values {
                assert!(found.iter().any(|y| (x - y).norm() < 1e-10), "{n}: {x} {found:?}");
            }
        }
        // A cyclic shift, whose first shift is zero
        let p = CMat::from_fn(5, 5, |i, j| if i == (j + 1) % 5 { ONE } else { ZERO });
        assert!(ceigenvalues(&p).unwrap().iter().all(|z| (z.powi(5) - ONE).norm() < 1e-13));
    }
}
