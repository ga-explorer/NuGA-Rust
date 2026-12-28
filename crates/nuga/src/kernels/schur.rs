//! Real Schur decomposition in LAPACK form (`scipy.linalg.schur(output="real")`), block
//! standardisation (`dlanv2`) and reordering (`dtrsen` / `dtrexc`).
use crate::error::{runtime_err, Result};
use crate::mat::{complete_orthonormal, Mat};
use crate::tolerances::MACHINE_EPSILON;

#[inline]
fn hypot(a: f64, b: f64) -> f64 {
    a.hypot(b)
}

#[inline]
fn sign_of(a: f64, b: f64) -> f64 {
    // Fortran SIGN(a, b)
    if b >= 0.0 || (b == 0.0 && b.is_sign_positive()) {
        a.abs()
    } else {
        -a.abs()
    }
}

/// LAPACK `dlanv2`: Schur factorisation of a real 2x2 nonsymmetric matrix in standard form.
/// Returns (a, b, c, d, cs, sn).
pub fn dlanv2(mut a: f64, mut b: f64, mut c: f64, mut d: f64) -> (f64, f64, f64, f64, f64, f64) {
    let eps = MACHINE_EPSILON * 0.5;
    let multpl = 4.0;
    let mut cs;
    let mut sn;
    if c == 0.0 {
        cs = 1.0;
        sn = 0.0;
    } else if b == 0.0 {
        cs = 0.0;
        sn = 1.0;
        let temp = d;
        d = a;
        a = temp;
        b = -c;
        c = 0.0;
    } else if (a - d) == 0.0 && sign_of(1.0, b) != sign_of(1.0, c) {
        cs = 1.0;
        sn = 0.0;
    } else {
        let temp = a - d;
        let mut p = 0.5 * temp;
        let bcmax = b.abs().max(c.abs());
        let bcmis = b.abs().min(c.abs()) * sign_of(1.0, b) * sign_of(1.0, c);
        let scale = p.abs().max(bcmax);
        let mut z = p / scale * p + bcmax / scale * bcmis;
        if z >= multpl * eps {
            z = p + sign_of(scale.sqrt() * z.sqrt(), p);
            a = d + z;
            d -= bcmax / z * bcmis;
            let tau = hypot(c, z);
            cs = z / tau;
            sn = c / tau;
            b -= c;
            c = 0.0;
        } else {
            let sigma = b + c;
            let tau = hypot(sigma, temp);
            cs = (0.5 * (1.0 + sigma.abs() / tau)).sqrt();
            sn = -(p / (tau * cs)) * sign_of(1.0, sigma);
            let aa = a * cs + b * sn;
            let bb = -a * sn + b * cs;
            let cc = c * cs + d * sn;
            let dd = -c * sn + d * cs;
            a = aa * cs + cc * sn;
            b = bb * cs + dd * sn;
            c = -aa * sn + cc * cs;
            d = -bb * sn + dd * cs;
            let temp = 0.5 * (a + d);
            a = temp;
            d = temp;
            if c != 0.0 {
                if b != 0.0 {
                    if sign_of(1.0, b) == sign_of(1.0, c) {
                        let sab = b.abs().sqrt();
                        let sac = c.abs().sqrt();
                        p = sign_of(sab * sac, c);
                        let tau = 1.0 / (b + c).abs().sqrt();
                        a = temp + p;
                        d = temp - p;
                        b -= c;
                        c = 0.0;
                        let cs1 = sab * tau;
                        let sn1 = sac * tau;
                        let temp2 = cs * cs1 - sn * sn1;
                        sn = cs * sn1 + sn * cs1;
                        cs = temp2;
                    }
                } else {
                    b = -c;
                    c = 0.0;
                    let temp2 = cs;
                    cs = -sn;
                    sn = temp2;
                }
            }
        }
    }
    (a, b, c, d, cs, sn)
}

/// Applies a plane rotation to rows k, k+1 of t (columns `cols`): x' = cs x + sn y, y' = cs y - sn x.
fn rot_rows(t: &mut Mat, k: usize, cols: std::ops::Range<usize>, cs: f64, sn: f64) {
    for j in cols {
        let x = t[(k, j)];
        let y = t[(k + 1, j)];
        t[(k, j)] = cs * x + sn * y;
        t[(k + 1, j)] = cs * y - sn * x;
    }
}
fn rot_cols(t: &mut Mat, k: usize, rows: std::ops::Range<usize>, cs: f64, sn: f64) {
    for i in rows {
        let x = t[(i, k)];
        let y = t[(i, k + 1)];
        t[(i, k)] = cs * x + sn * y;
        t[(i, k + 1)] = cs * y - sn * x;
    }
}

/// Standardises the 2x2 diagonal block starting at k (in place on t and q).
fn standardize_block(t: &mut Mat, q: &mut Mat, k: usize) {
    let n = t.nrows();
    let (a, b, c, d, cs, sn) = dlanv2(t[(k, k)], t[(k, k + 1)], t[(k + 1, k)], t[(k + 1, k + 1)]);
    t[(k, k)] = a;
    t[(k, k + 1)] = b;
    t[(k + 1, k)] = c;
    t[(k + 1, k + 1)] = d;
    if k + 2 < n {
        rot_rows(t, k, (k + 2)..n, cs, sn);
    }
    rot_cols(t, k, 0..k, cs, sn);
    let qn = q.nrows();
    rot_cols(q, k, 0..qn, cs, sn);
}

/// Real Schur form `a = q t q^T` with LAPACK conventions: t quasi upper triangular,
/// 2x2 blocks only for complex pairs and in standard form (equal diagonal, b c < 0).
///
/// nalgebra's double-shift QR iteration has no iteration cap of its own when `max_niter`
/// is 0, and on nearly-block-diagonal inputs (e.g. rotations whose fixed subspace is the
/// identity plus rounding noise) the subdiagonal entries can hover just above the
/// deflation threshold forever, so an unlimited call can spin without returning. To keep
/// that from happening, each attempt gets a finite iteration budget; if it runs out, the
/// deflation tolerance is relaxed and the attempt is retried, which deflates exactly the
/// rounding-noise entries the iteration was stalling on.
///
/// For some matrices, such as a cyclic permutation, the shifts of the iteration change nothing at all. The last attempts therefore work on `H a H`
/// with a reflection H, which has the same eigenvalues but not this structure.
pub fn real_schur(a: &Mat) -> Result<(Mat, Mat)> {
    let n = a.nrows();
    if n == 0 {
        return Ok((Mat::zeros(0, 0), Mat::zeros(0, 0)));
    }
    if n == 1 {
        return Ok((a.clone(), Mat::identity(1, 1)));
    }
    // 40 n^2 sweeps is far above what a converging input needs (the whole test suite
    // stays below ~n iterations) and still bounded, so a pathological input errors
    // out instead of hanging.
    let max_niter = 40 * n * n;
    let mut last_eps = MACHINE_EPSILON * 0.5;
    let (mut schur, mut reflection) = (None, None);
    for &eps_mult in &[0.5, 1.0, 2.0, 4.0, 8.0] {
        let eps = MACHINE_EPSILON * eps_mult;
        last_eps = eps;
        if let Some(s) = nalgebra::linalg::Schur::try_new(a.clone(), eps, max_niter) {
            schur = Some(s);
            break;
        }
    }
    if schur.is_none() {
        let v = nalgebra::DVector::from_fn(n, |i, _| 1.0 / (i as f64 + std::f64::consts::SQRT_2));
        let h = Mat::identity(n, n) - &v * v.transpose() * (2.0 / v.norm_squared());
        let turned = &h * a * &h;
        schur = [0.5, 2.0, 8.0].iter().find_map(|m| nalgebra::linalg::Schur::try_new(turned.clone(), MACHINE_EPSILON * m, max_niter));
        reflection = Some(h);
    }
    let schur = match schur {
        Some(s) => s,
        None => {
            return runtime_err(format!(
                "Real Schur decomposition did not converge: the QR iteration made no \
                 progress within {max_niter} iterations, even at tolerance {last_eps}."
            ));
        }
    };
    let (mut q, mut t) = schur.unpack();
    if let Some(h) = reflection {
        q = h * q;
    }
    clean_quasi_triangular(&mut t);
    // standardise 2x2 blocks
    let mut i = 0;
    while i < n {
        if i + 1 < n && t[(i + 1, i)] != 0.0 {
            standardize_block(&mut t, &mut q, i);
            if t[(i + 1, i)] == 0.0 {
                i += 1; // split into two real eigenvalues
            } else {
                i += 2;
            }
        } else {
            i += 1;
        }
    }
    Ok((t, q))
}

/// Zeroes everything below the first subdiagonal and negligible subdiagonal entries.
fn clean_quasi_triangular(t: &mut Mat) {
    let n = t.nrows();
    let scale = crate::mat::max_abs(t);
    for j in 0..n {
        for i in (j + 2)..n {
            t[(i, j)] = 0.0;
        }
    }
    for i in 0..n.saturating_sub(1) {
        let sub = t[(i + 1, i)].abs();
        let local = t[(i, i)].abs() + t[(i + 1, i + 1)].abs();
        let reference = if local > 0.0 { local } else { scale };
        if sub <= MACHINE_EPSILON * reference {
            t[(i + 1, i)] = 0.0;
        }
    }
    // a nonzero subdiagonal pair i, i+1 (3x3 unconverged block) cannot happen with a converged
    // Schur form; break such chains defensively at the smaller entry.
    let mut i = 0;
    while i + 2 < n {
        if t[(i + 1, i)] != 0.0 && t[(i + 2, i + 1)] != 0.0 {
            if t[(i + 1, i)].abs() < t[(i + 2, i + 1)].abs() {
                t[(i + 1, i)] = 0.0;
            } else {
                t[(i + 2, i + 1)] = 0.0;
            }
        }
        i += 1;
    }
}

/// Sizes of the diagonal blocks of a quasi-triangular t.
pub fn block_sizes(t: &Mat) -> Vec<usize> {
    let n = t.nrows();
    let mut sizes = Vec::new();
    let mut i = 0;
    while i < n {
        if i + 1 < n && t[(i + 1, i)] != 0.0 {
            sizes.push(2);
            i += 2;
        } else {
            sizes.push(1);
            i += 1;
        }
    }
    sizes
}

/// Swaps adjacent diagonal blocks of sizes n1 (at j) and n2 (at j + n1) — LAPACK `dlaexc`.
fn swap_blocks(t: &mut Mat, q: &mut Mat, j: usize, n1: usize, n2: usize) -> Result<()> {
    let n = t.nrows();
    if n1 == 1 && n2 == 1 {
        let t11 = t[(j, j)];
        let t22 = t[(j + 1, j + 1)];
        let f = t[(j, j + 1)];
        let g = t22 - t11;
        // dlartg(f, g): cs f + sn g = r, -sn f + cs g = 0
        let (cs, sn) = if g == 0.0 {
            (1.0, 0.0)
        } else if f == 0.0 {
            (0.0, 1.0)
        } else {
            let r = f.hypot(g);
            (f / r, g / r)
        };
        if j + 2 < n {
            rot_rows(t, j, (j + 2)..n, cs, sn);
        }
        rot_cols(t, j, 0..j, cs, sn);
        t[(j, j)] = t22;
        t[(j + 1, j + 1)] = t11;
        let qn = q.nrows();
        rot_cols(q, j, 0..qn, cs, sn);
        return Ok(());
    }
    let m = n1 + n2;
    let d = t.view((j, j), (m, m)).into_owned();
    let dnorm = crate::mat::max_abs(&d);
    let t11 = d.view((0, 0), (n1, n1)).into_owned();
    let t12 = d.view((0, n1), (n1, n2)).into_owned();
    let t22 = d.view((n1, n1), (n2, n2)).into_owned();
    // Solve T11 X - X T22 = T12 (Kronecker form, size n1*n2 <= 4).
    let sz = n1 * n2;
    let mut kmat = Mat::zeros(sz, sz);
    let mut rhs = crate::mat::Vector::zeros(sz);
    // vec(X) column-major: index = r + c*n1
    for c in 0..n2 {
        for r in 0..n1 {
            let row = r + c * n1;
            rhs[row] = t12[(r, c)];
            for k in 0..n1 {
                kmat[(row, k + c * n1)] += t11[(r, k)];
            }
            for k in 0..n2 {
                kmat[(row, r + k * n1)] -= t22[(k, c)];
            }
        }
    }
    let x = match crate::mat::solve_vec(&kmat, &rhs) {
        Ok(x) => x,
        Err(_) => return runtime_err("Schur reordering failed (block swap rejected)."),
    };
    // Invariant subspace for T22's eigenvalues: columns of [-X; I]
    let mut v = Mat::zeros(m, n2);
    for c in 0..n2 {
        for r in 0..n1 {
            v[(r, c)] = -x[r + c * n1];
        }
        v[(n1 + c, c)] = 1.0;
    }
    let (qthin, _) = crate::mat::qr(&v);
    let qs = complete_orthonormal(&qthin);
    let d_new = qs.transpose() * &d * &qs;
    // check the (2,1) block (n1 x n2 at rows n2.., cols ..n2)
    let mut lower = 0.0f64;
    for r in n2..m {
        for c in 0..n2 {
            lower = lower.max(d_new[(r, c)].abs());
        }
    }
    if lower > 10.0 * MACHINE_EPSILON * dnorm.max(f64::MIN_POSITIVE) * 10.0 {
        return runtime_err("Schur reordering failed (block swap rejected).");
    }
    // apply to full t and q
    let rows_block = t.view((j, 0), (m, n)).into_owned();
    let new_rows = qs.transpose() * rows_block;
    t.view_mut((j, 0), (m, n)).copy_from(&new_rows);
    let cols_block = t.view((0, j), (n, m)).into_owned();
    let new_cols = cols_block * &qs;
    t.view_mut((0, j), (n, m)).copy_from(&new_cols);
    for r in n2..m {
        for c in 0..n2 {
            t[(j + r, j + c)] = 0.0;
        }
    }
    let qn = q.nrows();
    let qcols = q.view((0, j), (qn, m)).into_owned();
    let new_q = qcols * &qs;
    q.view_mut((0, j), (qn, m)).copy_from(&new_q);
    // zero strictly-below-subdiagonal entries inside the block, re-standardise
    for c in 0..m {
        for r in (c + 2)..m {
            t[(j + r, j + c)] = 0.0;
        }
    }
    if n2 == 2 {
        standardize_block(t, q, j);
    } else {
        t[(j + 1, j)] = 0.0;
    }
    if n1 == 2 {
        standardize_block(t, q, j + n2);
    } else if j + n2 >= 1 && n2 == 1 && m > 1 {
        // the 1x1 block at j + n2 is decoupled from its upper neighbour
        t[(j + n2, j + n2 - 1)] = 0.0;
    }
    Ok(())
}

/// Reorders the real Schur form so that the blocks with `select[start]` come first
/// (`dtrsen`, job N). A 2x2 block is selected if either of its rows is selected.
/// Returns (qs, ts) like the Python `order_real_schur`, plus the selected dimension.
pub fn order_real_schur(t0: &Mat, q0: &Mat, select: &[bool]) -> Result<(Mat, Mat, usize)> {
    let n = t0.nrows();
    let mut t = t0.clone();
    let mut q = q0.clone();
    let mut sel = select.to_vec();
    let mut i = 0;
    while i < n {
        if i + 1 < n && t[(i + 1, i)] != 0.0 {
            let flag = sel[i] || sel[i + 1];
            sel[i] = flag;
            sel[i + 1] = flag;
            i += 2;
        } else {
            i += 1;
        }
    }
    let total_selected = sel.iter().filter(|&&s| s).count();
    let mut guard = 0;
    loop {
        guard += 1;
        if guard > 4 * n * n + 16 {
            return runtime_err("Schur reordering failed (block swap rejected).");
        }
        let sizes = block_sizes(&t);
        let mut starts = Vec::with_capacity(sizes.len());
        let mut s = 0;
        for &z in &sizes {
            starts.push(s);
            s += z;
        }
        let mut swapped = false;
        for b in 0..sizes.len().saturating_sub(1) {
            let a0 = starts[b];
            let b0 = starts[b + 1];
            if !sel[a0] && sel[b0] {
                let (na, nb) = (sizes[b], sizes[b + 1]);
                swap_blocks(&mut t, &mut q, a0, na, nb)?;
                for r in a0..(a0 + nb) {
                    sel[r] = true;
                }
                for r in (a0 + nb)..(a0 + na + nb) {
                    sel[r] = false;
                }
                swapped = true;
                break;
            }
        }
        if !swapped {
            break;
        }
    }
    Ok((q, t, total_selected))
}

/// `scipy.linalg.schur(a, output="real", sort=pred)`: returns (t, z, sdim).
pub fn sorted_real_schur(a: &Mat, pred: impl Fn(f64, f64) -> bool) -> Result<(Mat, Mat, usize)> {
    let (t, q) = real_schur(a)?;
    let n = t.nrows();
    let mut select = vec![false; n];
    let mut i = 0;
    while i < n {
        if i + 1 < n && t[(i + 1, i)] != 0.0 {
            let re = t[(i, i)];
            let im = (t[(i, i + 1)].abs()).sqrt() * (t[(i + 1, i)].abs()).sqrt();
            let s = pred(re, im) || pred(re, -im);
            select[i] = s;
            select[i + 1] = s;
            i += 2;
        } else {
            select[i] = pred(t[(i, i)], 0.0);
            i += 1;
        }
    }
    let (qs, ts, sdim) = order_real_schur(&t, &q, &select)?;
    Ok((ts, qs, sdim))
}
