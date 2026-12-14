//! Port of `nuga/kernels/accuracy.py`: error-free transformations and compensated
//! reflection application.
use crate::mat::{Mat, Vector};

const SPLITTER: f64 = 134217729.0;

#[inline]
pub fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let bv = s - a;
    let e = (a - (s - bv)) + (b - bv);
    (s, e)
}

#[inline]
fn split(a: f64) -> (f64, f64) {
    let c = SPLITTER * a;
    let hi = c - (c - a);
    (hi, a - hi)
}

/// Dekker two-product (no FMA, matches the Python vectorised kernel bit for bit).
#[inline]
pub fn two_product(a: f64, b: f64) -> (f64, f64) {
    let p = a * b;
    let (ah, al) = split(a);
    let (bh, bl) = split(b);
    let e = ah * bh - p + ah * bl + al * bh + al * bl;
    (p, e)
}

pub fn compensated_dot(a: &[f64], b: &[f64]) -> f64 {
    let n = a.len();
    let mut p = vec![0.0; n];
    let mut pe = vec![0.0; n];
    for i in 0..n {
        let (x, e) = two_product(a[i], b[i]);
        p[i] = x;
        pe[i] = e;
    }
    csum(&p, &pe)
}

/// NumPy pairwise summation (`np.sum` of a 1-D contiguous float64 array).
pub fn np_sum(v: &[f64]) -> f64 {
    pairwise_sum(v)
}

fn pairwise_sum(a: &[f64]) -> f64 {
    let n = a.len();
    if n < 8 {
        let mut res = 0.0;
        for &x in a {
            res += x;
        }
        // NumPy starts from -0.0 for n < 8? It starts with 0. and adds; keep 0.
        return res;
    } else if n <= 128 {
        let mut r = [0.0f64; 8];
        r.copy_from_slice(&a[0..8]);
        let mut i = 8;
        while i < n - (n % 8) {
            for k in 0..8 {
                r[k] += a[i + k];
            }
            i += 8;
        }
        let mut res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
        while i < n {
            res += a[i];
            i += 1;
        }
        return res;
    }
    let mut n2 = n / 2;
    n2 -= n2 % 8;
    pairwise_sum(&a[..n2]) + pairwise_sum(&a[n2..])
}

fn csum(p: &[f64], pe: &[f64]) -> f64 {
    let mut s = 0.0;
    let mut comp = np_sum(pe);
    for &v in p {
        let t = s + v;
        let bv = t - s;
        comp += (s - (t - bv)) + (v - bv);
        s = t;
    }
    s + comp
}

/// Applies the reflection sequence (last normal first) to a vector with compensation.
pub fn apply_versor_in_place(x0: &Vector, normals: &Mat, co_normals: &Mat, norms_sq: &[f64], scale: f64) -> Vector {
    let n = x0.len();
    let mut x = x0.clone();
    let mut err = Vector::zeros(n);
    for r in (0..norms_sq.len()).rev() {
        x += &err;
        err.fill(0.0);
        let co = co_normals.column(r);
        let dot = compensated_dot(x.as_slice(), co.as_slice());
        if dot == 0.0 {
            continue;
        }
        let tau = -2.0 * dot / norms_sq[r];
        for i in 0..n {
            let (p, pe) = two_product(tau, normals[(i, r)]);
            let (s, se) = two_sum(x[i], p);
            x[i] = s;
            err[i] = pe + se;
        }
    }
    if scale != 1.0 {
        return (x + err) * scale;
    }
    x + err
}

/// Column-wise version of [`apply_versor_in_place`] (same arithmetic as NuGApy's
/// vectorised `map_columns`; works on contiguous column slices).
pub fn map_columns(m: &Mat, normals: &Mat, co_normals: &Mat, norms_sq: &[f64], scale: f64) -> Mat {
    let mut x = m.clone();
    if x.ncols() == 0 || norms_sq.is_empty() {
        return if scale != 1.0 { x * scale } else { x };
    }
    let (rows, k) = x.shape();
    let mut err = vec![0.0; rows * k];
    let mut p = vec![0.0; rows];
    let mut pe = vec![0.0; rows];
    let xs = x.as_mut_slice();
    for r in (0..norms_sq.len()).rev() {
        let nr = &normals.as_slice()[r * rows..(r + 1) * rows];
        let co = &co_normals.as_slice()[r * rows..(r + 1) * rows];
        let inv = -2.0 / norms_sq[r];
        for (xc, ec) in xs.chunks_exact_mut(rows).zip(err.chunks_exact_mut(rows)) {
            for i in 0..rows {
                xc[i] += ec[i];
                let (a, b) = two_product(xc[i], co[i]);
                p[i] = a;
                pe[i] = b;
            }
            let dots = csum(&p, &pe);
            let tau = -2.0 * dots / norms_sq[r];
            let _ = inv;
            for i in 0..rows {
                let (pp, ppe) = two_product(nr[i], tau);
                let (s, se) = two_sum(xc[i], pp);
                xc[i] = s;
                ec[i] = ppe + se;
            }
        }
    }
    for (xi, ei) in xs.iter_mut().zip(err.iter()) {
        *xi += ei;
    }
    if scale != 1.0 {
        x * scale
    } else {
        x
    }
}

pub fn enforce_skew_symmetry_zero_diag(b: &Mat) -> Mat {
    let mut a = (b - b.transpose()) * 0.5;
    for i in 0..a.nrows().min(a.ncols()) {
        a[(i, i)] = 0.0;
    }
    a
}

/// Maps a bivector coefficient matrix through the reflection sequence.
pub fn map_bivector(b0: &Mat, normals: &Mat, co_normals: &Mat, norms_sq: &[f64], scale: f64) -> Mat {
    let mut b = enforce_skew_symmetry_zero_diag(b0);
    for r in (0..norms_sq.len()).rev() {
        let normal = normals.column(r).into_owned();
        let co = co_normals.column(r).into_owned();
        let c = -2.0 / norms_sq[r];
        let p = &b * &co;
        if !p.iter().any(|x| *x != 0.0) {
            continue;
        }
        let upd = &p * normal.transpose() - &normal * p.transpose();
        b = &b + upd * c;
        b = crate::mat::skew_from_upper(&b);
    }
    let s2 = scale * scale;
    if s2 != 1.0 {
        b * s2
    } else {
        b
    }
}
