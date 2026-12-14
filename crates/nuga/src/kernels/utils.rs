//! Port of `nuga/kernels/utils.py`: deterministic lane-ordered and compensated kernels.
use crate::error::{value_err, Result};
use crate::mat::{Mat, Vector};

pub const MACHINE_EPSILON: f64 = 2.220446049250313e-16;
pub const INV_SQRT2: f64 = 0.7071067811865476;

/// Four-lane reduction of a product vector (bit-identical to the Python `lane_reduce`).
pub fn lane_reduce(p: &[f64]) -> f64 {
    let n = p.len();
    let m = n / 4;
    let mut total;
    if m > 0 {
        let mut lanes = [0.0f64; 4];
        for g in 0..m {
            for l in 0..4 {
                if g == 0 {
                    lanes[l] = p[l];
                } else {
                    lanes[l] += p[4 * g + l];
                }
            }
        }
        for l in lanes.iter_mut() {
            *l += 0.0;
        }
        total = lanes[0] + lanes[1] + (lanes[2] + lanes[3]);
    } else {
        total = 0.0;
    }
    for x in p.iter().skip(4 * m) {
        total += *x;
    }
    total
}

/// `lane_dot_matrix(x, y)`: (k1 x k2) matrix of lane-ordered column dot products.
pub fn lane_dot_matrix(x: &Mat, y: &Mat) -> Mat {
    let n = x.nrows();
    let k1 = x.ncols();
    let k2 = y.ncols();
    let mut out = Mat::zeros(k1, k2);
    let mut buf = vec![0.0; n];
    for i in 0..k1 {
        let xi = x.column(i);
        for j in 0..k2 {
            let yj = y.column(j);
            for r in 0..n {
                buf[r] = xi[r] * yj[r];
            }
            out[(i, j)] = lane_reduce(&buf);
        }
    }
    out
}

pub fn dot(a: &Vector, b: &Vector) -> f64 {
    let p: Vec<f64> = a.iter().zip(b.iter()).map(|(x, y)| x * y).collect();
    lane_reduce(&p)
}
pub fn dot_slices(a: &[f64], b: &[f64]) -> f64 {
    let p: Vec<f64> = a.iter().zip(b.iter()).map(|(x, y)| x * y).collect();
    lane_reduce(&p)
}

pub fn diagonal_dot(a: &Vector, b: &Vector, d: &Vector) -> f64 {
    let p: Vec<f64> = (0..a.len()).map(|i| a[i] * (d[i] * b[i])).collect();
    lane_reduce(&p)
}

pub fn apply_witt_metric(x: &Vector, null_pairs: usize, tail_sign: f64) -> Vector {
    let mut y = x.clone();
    let p = 2 * null_pairs;
    let mut i = 0;
    while i < p {
        y[i] = x[i + 1];
        y[i + 1] = x[i];
        i += 2;
    }
    for i in p..x.len() {
        y[i] = tail_sign * x[i];
    }
    y
}

/// `q * d @ q.T`, symmetrised.
pub fn symmetric_congruence(q: &Mat, d: &Vector) -> Mat {
    let r = crate::mat::scale_cols(q, d) * q.transpose();
    symmetrize(&r)
}

/// Copies the lower triangle onto the upper triangle.
pub fn symmetrize(a: &Mat) -> Mat {
    let mut out = a.clone();
    let n = a.nrows();
    for i in 0..n {
        for j in (i + 1)..n {
            out[(i, j)] = a[(j, i)];
        }
    }
    out
}

pub fn column_norms(a: &Mat) -> Vector {
    Vector::from_iterator(a.ncols(), (0..a.ncols()).map(|j| a.column(j).iter().map(|x| x * x).sum::<f64>().sqrt()))
}

pub fn max_abs(v: &[f64]) -> f64 {
    let mut m = 0.0f64;
    for &x in v {
        if x.is_nan() {
            return f64::NAN;
        }
        if x.abs() > m {
            m = x.abs();
        }
    }
    m
}

pub fn is_near_skew_symmetric(a: &Mat, relative_tolerance: f64) -> bool {
    let m = max_abs(a.as_slice());
    if !m.is_finite() {
        return false;
    }
    if m == 0.0 {
        return true;
    }
    let n = a.nrows();
    if a.ncols() != n {
        return false;
    }
    for i in 0..n {
        for j in 0..n {
            if !((a[(i, j)] + a[(j, i)]).abs() <= relative_tolerance * m) {
                return false;
            }
        }
    }
    true
}

pub fn neumaier_sum(values: &[f64]) -> f64 {
    let mut s = 0.0;
    let mut c = 0.0;
    for &v in values {
        let t = s + v;
        if f64::abs(s) >= f64::abs(v) {
            c += s - t + v;
        } else {
            c += v - t + s;
        }
        s = t;
    }
    s + c
}

pub fn determinant_2x2_symmetric(a: f64, d: f64, b: f64) -> f64 {
    let w = b * b;
    let e = (-b).mul_add(b, w);
    let f = a.mul_add(d, -w);
    f + e
}

pub fn sinc(x: f64) -> f64 {
    if x == 0.0 {
        1.0
    } else {
        x.sin() / x
    }
}

pub fn sinhc(x: f64) -> f64 {
    if x == 0.0 {
        return 1.0;
    }
    let s = x.sinh();
    if s.is_infinite() {
        return f64::INFINITY;
    }
    s / x
}

pub fn safe_norm(x: &Vector) -> f64 {
    let s = x.dot(x);
    if s.is_finite() && s > 1e-280 {
        return s.sqrt();
    }
    let scale = max_abs(x.as_slice());
    if !(scale > 0.0) || !scale.is_finite() {
        return scale;
    }
    let r = x / scale;
    scale * r.dot(&r).sqrt()
}

/// Lower-triangle-mirrored Gram `B^T (MB)` computed by `lane_dot_matrix(mb, b)`.
pub fn symmetric_gram(b: &Mat, mb: &Mat) -> Mat {
    let k = b.ncols();
    if k == 0 {
        return Mat::zeros(0, 0);
    }
    let full = lane_dot_matrix(mb, b);
    let mut out = full.clone();
    for i in 0..k {
        for j in (i + 1)..k {
            out[(i, j)] = full[(j, i)];
        }
    }
    out
}

pub fn symmetric_outer_gram(b: &Mat) -> Mat {
    symmetrize(&(b * b.transpose()))
}

/// Gaussian elimination with partial pivoting returning (sign, log|det|).
pub fn determinant_sign_in_place(m: &Mat, pivot_tolerance: f64) -> (i32, f64) {
    let mut a = m.clone();
    let n = a.nrows();
    let mut sign = 1;
    let mut log_abs = 0.0;
    for col in 0..n {
        let mut p = col;
        let mut best = f64::NEG_INFINITY;
        for r in col..n {
            let v = a[(r, col)].abs();
            if v > best || (best.is_nan()) {
                best = v;
                p = r;
            }
        }
        let piv = a[(p, col)].abs();
        if !(piv > pivot_tolerance) {
            return (0, f64::NEG_INFINITY);
        }
        if p != col {
            for c in col..n {
                a.swap((col, c), (p, c));
            }
            sign = -sign;
        }
        let pivot = a[(col, col)];
        log_abs += pivot.abs().ln();
        if pivot < 0.0 {
            sign = -sign;
        }
        for r in (col + 1)..n {
            let f = a[(r, col)] / pivot;
            for c in (col + 1)..n {
                a[(r, c)] -= f * a[(col, c)];
            }
        }
    }
    (sign, log_abs)
}

pub fn two_product(a: f64, b: f64) -> (f64, f64) {
    let p = a * b;
    (p, a.mul_add(b, -p))
}

pub fn diagonal_dot2(a: &Vector, b: &Vector, d: &Vector) -> f64 {
    let mut s = 0.0;
    let mut c = 0.0;
    for i in 0..a.len() {
        let db = d[i] * b[i];
        let p = a[i] * db;
        let pe = a[i].mul_add(db, -p);
        let nxt = s + p;
        let z = nxt - s;
        c += s - (nxt - z) + (p - z) + pe;
        s = nxt;
    }
    s + c
}

pub fn dot2(a: &[f64], b: &[f64]) -> f64 {
    let mut s = 0.0;
    let mut c = 0.0;
    for i in 0..a.len() {
        let p = a[i] * b[i];
        let pe = a[i].mul_add(b[i], -p);
        let nxt = s + p;
        let z = nxt - s;
        c += s - (nxt - z) + (p - z) + pe;
        s = nxt;
    }
    s + c
}

pub fn diagonal_distance_squared2(a: &Vector, b: &Vector, d: &Vector) -> f64 {
    let mut s = 0.0;
    let mut c = 0.0;
    for i in 0..a.len() {
        let di = d[i];
        if di == 0.0 {
            continue;
        }
        let ai = a[i];
        let mb = -b[i];
        let x = ai + mb;
        let z0 = x - ai;
        let xe = ai - (x - z0) + (mb - z0);
        let mut sq = x * x;
        let mut sqe = x.mul_add(x, -sq) + 2.0 * x * xe;
        if di < 0.0 {
            sq = -sq;
            sqe = -sqe;
        }
        let nxt = s + sq;
        let z = nxt - s;
        c += s - (nxt - z) + (sq - z) + sqe;
        s = nxt;
    }
    s + c
}

pub fn reverse_is_negative_of_grade(grade: usize) -> bool {
    grade % 4 >= 2
}

pub fn cross_product(a: &Mat, x: &Mat) -> Mat {
    if a.ncols() == 0 || x.ncols() == 0 {
        return Mat::zeros(a.ncols(), x.ncols());
    }
    lane_dot_matrix(a, x)
}

pub fn symmetric_congruence_lane(q: &Mat, d: &Vector) -> Mat {
    let n = q.nrows();
    if n == 0 {
        return Mat::zeros(0, 0);
    }
    let scaled = crate::mat::scale_cols(q, d);
    let full = lane_dot_matrix(&scaled.transpose(), &q.transpose());
    let mut out = full.clone();
    for i in 0..n {
        for j in (i + 1)..n {
            out[(i, j)] = full[(j, i)];
        }
    }
    out
}

/// `symmetric_multiply(m, x)` for a vector x: lane-ordered `m @ x` (row i = sum_j m[j,i] x[j]).
pub fn symmetric_multiply_vec(m: &Mat, x: &Vector) -> Vector {
    let n = m.ncols();
    let mut out = Vector::zeros(n);
    let mut buf = vec![0.0; x.len()];
    for i in 0..n {
        for j in 0..x.len() {
            buf[j] = m[(j, i)] * x[j];
        }
        out[i] = lane_reduce(&buf);
    }
    out
}
pub fn symmetric_multiply(m: &Mat, x: &Mat) -> Mat {
    lane_dot_matrix(m, x)
}

pub fn cs_exp(x: f64) -> f64 {
    x.exp()
}
pub fn cs_cosh(x: f64) -> f64 {
    x.cosh()
}
pub fn cs_sinh(x: f64) -> f64 {
    x.sinh()
}

/// `as_vector(v, n)` length check.
pub fn check_len(v: &Vector, n: usize) -> Result<()> {
    if v.len() != n {
        return value_err("Vector dimension mismatch.");
    }
    Ok(())
}
