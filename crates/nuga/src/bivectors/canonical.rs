//! Port of `nuga/bivectors/canonical.py`: commuting-plane decomposition of a bivector in a
//! diagonal (canonical) metric.
//!
//! Deviation from Python: `np.linalg.eig` (complex eigenvectors) in `_try_decompose_spectral`
//! is replaced by invariant subspaces from a reordered real Schur form. The planes span the
//! same invariant subspaces; plane order may differ.
use crate::error::{runtime_err, warn, Result};
use crate::kernels::linalg::{self as la, SkewPlane};
use crate::kernels::schur;
use crate::mat::{self, Mat, Vector};
use crate::spaces::Space;

const REL: f64 = 1e-9;
const EPS_TINY: f64 = 5e-324;

fn plane(u1: Vector, u2: Vector, w: f64) -> SkewPlane {
    SkewPlane { u1, u2, w }
}

fn scale_columns(a: &Mat, d: &Vector) -> Mat {
    mat::scale_cols(a, d)
}

fn wedge(u1: &Vector, u2: &Vector) -> Mat {
    mat::outer(u1, u2) - mat::outer(u2, u1)
}

fn try_orthonormal_plane(a: &Vector, b: &Vector, weight: f64, rel: f64) -> Option<SkewPlane> {
    let a_norm = a.norm();
    if !(a_norm > 0.0) || !a_norm.is_finite() {
        return None;
    }
    let e1 = a / a_norm;
    let b_norm = b.norm().max(EPS_TINY);
    let mut perp = b - &e1 * e1.dot(b);
    perp = &perp - &e1 * e1.dot(&perp);
    let rho = perp.norm();
    if !(rho > rel * b_norm) {
        return None;
    }
    Some(plane(e1, perp / rho, weight * a_norm * rho))
}

fn canonicalize_planes(planes: Vec<SkewPlane>, c_norm: f64) -> Result<Vec<SkewPlane>> {
    let floor = REL * c_norm;
    let mut result = vec![];
    for p in planes {
        if !p.w.is_finite() {
            return runtime_err("Canonical plane weight is NaN or infinity.");
        }
        if p.w.abs() <= floor {
            continue;
        }
        if let Some(q) = try_orthonormal_plane(&p.u1, &p.u2, p.w, REL) {
            result.push(q);
            continue;
        }
        let wedge_norm = p.w.abs() * p.u1.norm() * p.u2.norm();
        if wedge_norm > floor {
            return runtime_err("Canonical plane could not be orthonormalised above round-off.");
        }
    }
    Ok(result)
}

fn try_add_rank_two_plane(block: &Mat, c_norm: f64, planes: &mut Vec<SkewPlane>) -> bool {
    let svd = mat::svd_full(block);
    let rank = svd.s.iter().filter(|&&s| s > 1e-9 * c_norm).count();
    if rank == 0 {
        return true;
    }
    if rank != 2 {
        return false;
    }
    let p = svd.u.column(0).into_owned();
    let q = svd.u.column(1).into_owned();
    let w = p.dot(&(block * &q));
    planes.push(plane(p, q, w));
    true
}

fn jacobi_eigen(sym: &Mat) -> (Vec<f64>, Mat) {
    let n = sym.nrows();
    let mut a = sym.clone();
    let mut v = mat::eye(n);
    for _ in 0..100 {
        let mut off = 0.0;
        for p in 0..n {
            for q in p + 1..n {
                off += a[(p, q)] * a[(p, q)];
            }
        }
        if off <= 1e-300 {
            break;
        }
        for p in 0..n {
            for q in p + 1..n {
                if a[(p, q)] == 0.0 {
                    continue;
                }
                let theta = (a[(q, q)] - a[(p, p)]) / (2.0 * a[(p, q)]);
                let t = if theta.abs() > 1e150 { 0.5 / theta } else { (if theta >= 0.0 { 1.0 } else { -1.0 }) / (theta.abs() + (theta * theta + 1.0).sqrt()) };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                let akp = a.column(p).into_owned();
                let akq = a.column(q).into_owned();
                a.set_column(p, &(&akp * c - &akq * s));
                a.set_column(q, &(&akp * s + &akq * c));
                let apk = a.row(p).into_owned();
                let aqk = a.row(q).into_owned();
                a.set_row(p, &(&apk * c - &aqk * s));
                a.set_row(q, &(&apk * s + &aqk * c));
                let vkp = v.column(p).into_owned();
                let vkq = v.column(q).into_owned();
                v.set_column(p, &(&vkp * c - &vkq * s));
                v.set_column(q, &(&vkp * s + &vkq * c));
            }
        }
    }
    ((0..n).map(|i| a[(i, i)]).collect(), v)
}

fn null_block_planes(c0: &Mat, eta: &Vector, c_norm: f64) -> Result<Option<Vec<SkewPlane>>> {
    let n = c0.nrows();
    let mut planes = vec![];
    let svd0 = mat::svd_full(c0);
    let rank0 = svd0.s.iter().filter(|&&s| s > REL * c_norm).count();
    if rank0 == 0 {
        return Ok(Some(planes));
    }
    if rank0 == 2 {
        let p = svd0.u.column(0).into_owned();
        let q = svd0.u.column(1).into_owned();
        let w = p.dot(&(c0 * &q));
        planes.push(plane(p, q, w));
        return Ok(Some(planes));
    }
    let g0 = scale_columns(c0, eta);
    let gsvd = mat::svd_full(&g0);
    let g_max = gsvd.s.iter().copied().fold(0.0, f64::max);
    let k = gsvd.s.iter().filter(|&&s| s > REL * g_max).count();
    if k > 0 {
        let hb = mat::col_range(&gsvd.u, 0, k);
        let uc = hb.transpose() * &g0;
        let mp = mat::diag(&eta.map(|x| if x != 0.0 { 1.0 / x } else { 0.0 }));
        let gram = &uc * &mp * uc.transpose();
        let (lam, q) = jacobi_eigen(&gram);
        let lambda_max = lam.iter().map(|x| x.abs()).fold(0.0, f64::max);
        if lam.iter().any(|x| x.abs() <= REL * lambda_max) {
            return Ok(None);
        }
        let sq = Vector::from_iterator(k, lam.iter().map(|x| x.abs().sqrt()));
        let t = scale_columns(&q, &sq);
        let s = mat::scale_rows(&q.transpose(), &sq.map(|x| 1.0 / x));
        let heads = &hb * t;
        let u_matrix = uc.transpose() * s.transpose();
        let partners = &mp * u_matrix;
        for j in 0..k {
            let h = heads.column(j).into_owned();
            let v = partners.column(j).into_owned();
            let h_norm = h.norm();
            match try_orthonormal_plane(&(&h / h_norm), &v, h_norm, REL) {
                Some(p) => planes.push(p),
                None => return Ok(None),
            }
        }
    }
    let mut remainder = c0.clone();
    for p in &planes {
        remainder -= wedge(&p.u1, &p.u2) * p.w;
    }
    if scale_columns(&remainder, eta).norm() > 1e-9 * c_norm {
        return Ok(None);
    }
    let _ = n;
    planes.extend(la::skew_planes(&remainder, None)?);
    Ok(Some(planes))
}

pub(crate) fn verify_invariant_commuting(l: &Mat, planes: &[SkewPlane], eta: &Vector, l_norm: f64) -> bool {
    let n = l.nrows();
    let mut factors = vec![];
    for p in planes {
        let basis = mat::column_stack(&[p.u1.clone(), p.u2.clone()], n);
        let lq = l * &basis;
        if (&lq - &basis * (basis.transpose() * &lq)).norm() > 1e-8 * l_norm {
            return false;
        }
        let b = mat::column_stack(&[eta.component_mul(&p.u2) * p.w, -eta.component_mul(&p.u1) * p.w], n);
        factors.push((basis, b));
    }
    let scale = l_norm * l_norm;
    for i in 0..factors.len() {
        let (a_i, b_i) = &factors[i];
        for j in i + 1..factors.len() {
            let (a_j, b_j) = &factors[j];
            let k_ij = b_i.transpose() * a_j;
            let k_ji = b_j.transpose() * a_i;
            if (&k_ij * &k_ji).trace().abs() > 1e-8 * scale {
                return false;
            }
            let (_, ra) = mat::qr(&mat::hstack(&[a_i, a_j], n));
            let (_, rb) = mat::qr(&mat::hstack(&[b_j, b_i], n));
            let mut middle = Mat::zeros(4, 4);
            middle.view_mut((0, 0), (2, 2)).copy_from(&k_ij);
            middle.view_mut((2, 2), (2, 2)).copy_from(&(-&k_ji));
            if (ra * middle * rb.transpose()).norm() > 1e-8 * scale {
                return false;
            }
        }
    }
    true
}

fn cluster_values(values: &[f64], tolerance: f64) -> Vec<f64> {
    let mut v = values.to_vec();
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let mut groups: Vec<Vec<f64>> = vec![];
    for x in v {
        if let Some(g) = groups.last_mut() {
            if (x - g[g.len() - 1]).abs() <= tolerance {
                g.push(x);
                continue;
            }
        }
        groups.push(vec![x]);
    }
    groups.iter().map(|g| g.iter().sum::<f64>() / g.len() as f64).collect()
}

/// Eigenvalues (re, im) of a general real matrix from its real Schur form.
pub(crate) fn eigenvalues(a: &Mat) -> Vec<(f64, f64)> {
    if a.nrows() == 0 {
        return vec![];
    }
    let (t, _) = match schur::real_schur(a) {
        Ok(x) => x,
        Err(_) => return vec![], // no Schur form -> no eigenvalues; callers treat this as "cannot decompose"
    };
    let mut out = vec![];
    let mut k = 0;
    for s in schur::block_sizes(&t) {
        if s == 1 {
            out.push((t[(k, k)], 0.0));
        } else {
            let (a, b, c, d) = (t[(k, k)], t[(k, k + 1)], t[(k + 1, k)], t[(k + 1, k + 1)]);
            let mid = 0.5 * (a + d);
            let disc = 0.25 * (a - d) * (a - d) + b * c;
            if disc >= 0.0 {
                out.push((mid + disc.sqrt(), 0.0));
                out.push((mid - disc.sqrt(), 0.0));
            } else {
                out.push((mid, (-disc).sqrt()));
                out.push((mid, -(-disc).sqrt()));
            }
        }
        k += s;
    }
    out
}

fn try_decompose_metric_commuting(c: &Mat, eta: &Vector, c_norm: f64) -> Result<Option<Vec<SkewPlane>>> {
    let n = c.nrows();
    let identity = mat::eye(n);
    let nilpotency_rel = 64.0 * n as f64 * f64::EPSILON;
    let l = scale_columns(c, eta);
    let s = &l * &l;
    let s_scale = (if n > 0 { mat::singular_values(&s).iter().copied().fold(0.0, f64::max) } else { 0.0 }).max(EPS_TINY);
    let s_unit = &s / s_scale;
    let mut powers = vec![identity.clone()];
    let mut ranks: Vec<usize> = vec![];
    let mut power = identity.clone();
    for _ in 1..n + 2 {
        power = &power * &s_unit;
        powers.push(power.clone());
        ranks.push(mat::singular_values(&power).iter().filter(|&&x| x > nilpotency_rel).count());
        if ranks.len() >= 2 && ranks[ranks.len() - 1] == ranks[ranks.len() - 2] {
            break;
        }
    }
    let mut idx = 0;
    while idx + 1 < ranks.len() && ranks[idx] != ranks[idx + 1] {
        idx += 1;
    }
    let r = ranks[idx];
    let sk = mat::svd_full(&powers[idx + 1]);
    let mut basis = Mat::zeros(n, n);
    let mut kernel_only = Mat::zeros(n, n);
    for j in 0..n - r {
        let kv = sk.vt.row(r + j).transpose();
        basis.set_column(j, &kv);
        kernel_only.set_column(j, &kv);
    }
    for j in 0..r {
        basis.set_column(n - r + j, &sk.u.column(j));
    }
    let basis_inverse = mat::inv(&basis)?;
    let p0 = &kernel_only * &basis_inverse;
    let pr = &identity - &p0;
    let mut nonzero_projectors = vec![];
    if r > 0 {
        let s_in_basis = &basis_inverse * &s * &basis;
        let sr = s_in_basis.view((n - r, n - r), (r, r)).into_owned();
        let coupling = s_in_basis.view((0, n - r), (n - r, r)).norm() + s_in_basis.view((n - r, 0), (r, n - r)).norm();
        if coupling > 1e-8 * s_scale {
            return Ok(None);
        }
        let ev = eigenvalues(&sr);
        if ev.iter().any(|e| e.1.abs() > 1e-7 * s_scale) {
            return Ok(None);
        }
        let mus = cluster_values(&ev.iter().map(|e| e.0).collect::<Vec<_>>(), REL * s_scale);
        for &lam in &mus {
            let mut proj = pr.clone();
            for &mu in &mus {
                if mu != lam {
                    proj = proj * (&s - &identity * mu) * (1.0 / (lam - mu));
                }
            }
            nonzero_projectors.push(proj);
        }
    }
    let mut planes: Vec<SkewPlane> = vec![];
    for proj in &nonzero_projectors {
        if !try_add_rank_two_plane(&(proj * c * proj.transpose()), c_norm, &mut planes) {
            return Ok(None);
        }
    }
    match null_block_planes(&(&p0 * c * p0.transpose()), eta, c_norm)? {
        None => return Ok(None),
        Some(np) => planes.extend(np),
    }
    planes.retain(|p| !(p.w.abs() <= REL * c_norm));
    let mut residual = c.clone();
    for p in &planes {
        residual -= wedge(&p.u1, &p.u2) * p.w;
    }
    if residual.norm() > 1e-9 * c_norm {
        return Ok(None);
    }
    let l_norm = l.norm().max(EPS_TINY);
    Ok(if verify_invariant_commuting(&l, &planes, eta, l_norm) { Some(planes) } else { None })
}

fn orthonormal_columns(a: &Mat, rel: f64) -> Mat {
    if a.ncols() == 0 {
        return Mat::zeros(a.nrows(), 0);
    }
    let svd = mat::svd_thin(a);
    if svd.s.is_empty() || !(svd.s[0] > 0.0) {
        return Mat::zeros(a.nrows(), 0);
    }
    let keep: Vec<usize> = (0..svd.s.len()).filter(|&i| svd.s[i] > rel * svd.s[0]).collect();
    mat::cols(&svd.u, &keep)
}

fn metric_orthogonal_complement_in(w: &Mat, b: &Mat, eta: &Vector) -> Mat {
    let cross = b.transpose() * mat::scale_rows(w, eta);
    if cross.len() == 0 {
        return w.clone();
    }
    let svd = mat::svd_full(&cross);
    let rank = if svd.s.is_empty() { 0 } else { svd.s.iter().filter(|&&s| s > 1e-10 * svd.s[0].max(EPS_TINY)).count() };
    orthonormal_columns(&(w * mat::row_range(&svd.vt, rank, svd.vt.nrows()).transpose()), 1e-10)
}

fn metric_projected_block(c: &Mat, b: &Mat, eta: &Vector) -> Result<Mat> {
    let mb = mat::scale_rows(b, eta);
    let gram = b.transpose() * &mb;
    let proj = b * mat::solve(&gram, &mb.transpose())?;
    Ok(&proj * c * proj.transpose())
}

fn try_decompose_spectral(c: &Mat, eta: &Vector, c_norm: f64) -> Result<Option<Vec<SkewPlane>>> {
    let n = c.nrows();
    let l = scale_columns(c, eta);
    let s = &l * &l;
    let s_scale = if n > 0 { mat::norm2(&s) } else { 0.0 };
    let mut planes: Vec<SkewPlane> = vec![];
    let (kernel, rest) = if !(s_scale > 0.0) {
        (mat::eye(n), Mat::zeros(n, 0))
    } else {
        let tau0 = 1e-7 * s_scale;
        let (_, z, k0) = match schur::sorted_real_schur(&s, |re, im| re.hypot(im) <= tau0) {
            Ok(x) => x,
            Err(_) => return Ok(None),
        };
        let kernel = mat::col_range(&z, 0, k0);
        let rest = if k0 > 0 { metric_orthogonal_complement_in(&mat::eye(n), &kernel, eta) } else { mat::eye(n) };
        if kernel.ncols() + rest.ncols() != n {
            return Ok(None);
        }
        (kernel, rest)
    };
    if rest.ncols() > 0 {
        let a = rest.transpose() * &s * &rest;
        let evals = eigenvalues(&a);
        let tol = 1e-8 * s_scale;
        let is_real: Vec<bool> = evals.iter().map(|e| e.1.abs() <= tol).collect();
        let mut real_idx: Vec<usize> = (0..evals.len()).filter(|&j| is_real[j]).collect();
        real_idx.sort_by(|&i, &j| evals[i].0.partial_cmp(&evals[j].0).unwrap());
        if real_idx.len() % 2 == 1 {
            return Ok(None);
        }
        let mut groups: Vec<(bool, Vec<usize>)> = vec![];
        for pair in real_idx.chunks(2) {
            let centre = 0.5 * (evals[pair[0]].0 + evals[pair[1]].0);
            if let Some((true, last)) = groups.last_mut() {
                let last_centre = last.iter().map(|&j| evals[j].0).sum::<f64>() / last.len() as f64;
                if (centre - last_centre).abs() <= tol.max(1e-8 * centre.abs()) {
                    last.extend_from_slice(pair);
                    continue;
                }
            }
            groups.push((true, pair.to_vec()));
        }
        let mut used = vec![false; evals.len()];
        let complex_idx: Vec<usize> = (0..evals.len()).filter(|&j| !is_real[j]).collect();
        for &idx in &complex_idx {
            if used[idx] {
                continue;
            }
            let (er, ei) = evals[idx];
            let mag = er.hypot(ei);
            let members: Vec<usize> = complex_idx
                .iter()
                .copied()
                .filter(|&j| {
                    let (r, i) = evals[j];
                    !used[j] && (r - er).hypot(i - ei).min((r - er).hypot(i + ei)) <= tol.max(1e-8 * mag)
                })
                .collect();
            for &m in &members {
                used[m] = true;
            }
            groups.push((false, members));
        }
        for (real_group, members) in groups {
            if real_group {
                let lo = members.iter().map(|&j| evals[j].0).fold(f64::INFINITY, f64::min);
                let hi = members.iter().map(|&j| evals[j].0).fold(f64::NEG_INFINITY, f64::max);
                let slack = tol.max(1e-8 * lo.abs().max(hi.abs()));
                let (_, zg, kg) = match schur::sorted_real_schur(&a, |re, im| im.abs() <= tol && re >= lo - slack && re <= hi + slack) {
                    Ok(x) => x,
                    Err(_) => return Ok(None),
                };
                if kg != members.len() {
                    return Ok(None);
                }
                let mut space = orthonormal_columns(&(&rest * mat::col_range(&zg, 0, kg)), 1e-10);
                if space.ncols() != members.len() {
                    return Ok(None);
                }
                while space.ncols() >= 2 {
                    let gram = space.transpose() * mat::scale_rows(&space, eta);
                    let (gvals, gvecs) = mat::eigh(&((&gram + gram.transpose()) * 0.5));
                    let mut pick = 0;
                    for i in 1..gvals.len() {
                        if gvals[i].abs() > gvals[pick].abs() {
                            pick = i;
                        }
                    }
                    if !(gvals[pick].abs() > 1e-10) {
                        return Ok(None);
                    }
                    let v = &space * gvecs.column(pick);
                    let lv = &l * &v;
                    let pl = mat::column_stack(&[v, lv], n);
                    let pg = pl.transpose() * mat::scale_rows(&pl, eta);
                    if !(mat::det(&pg).abs() > 1e-12 * pg.norm().powi(2)) {
                        return Ok(None);
                    }
                    let block = metric_projected_block(c, &pl, eta)?;
                    if !try_add_rank_two_plane(&block, c_norm, &mut planes) {
                        return Ok(None);
                    }
                    space = metric_orthogonal_complement_in(&space, &pl, eta);
                }
                if space.ncols() == 1 {
                    return Ok(None);
                }
            } else {
                let targets: Vec<(f64, f64)> = members.iter().map(|&j| evals[j]).collect();
                let pick = |re: f64, im: f64| targets.iter().any(|&(r, i)| (re - r).hypot(im - i) <= tol.max(1e-8 * r.hypot(i)) || (re - r).hypot(im + i) <= tol.max(1e-8 * r.hypot(i)));
                let (_, zg, kg) = match schur::sorted_real_schur(&a, |re, im| im.abs() > tol && pick(re, im)) {
                    Ok(x) => x,
                    Err(_) => return Ok(None),
                };
                let block_basis = orthonormal_columns(&(&rest * mat::col_range(&zg, 0, kg)), 1e-10);
                let block = metric_projected_block(c, &block_basis, eta)?;
                planes.extend(la::skew_planes(&block, None)?);
            }
        }
    }
    if kernel.ncols() > 0 {
        let block = metric_projected_block(c, &kernel, eta)?;
        if !try_add_rank_two_plane(&block, c_norm, &mut planes) {
            planes.extend(la::skew_planes(&block, None)?);
        }
    }
    let mut residual = c.clone();
    for p in &planes {
        residual -= wedge(&p.u1, &p.u2) * p.w;
    }
    if residual.norm() > 1e-9 * c_norm {
        return Ok(None);
    }
    Ok(Some(planes))
}

/// `CanonicalBivector._compute_canonical_planes`.
pub fn compute_canonical_planes(space: &Space, c0: &Mat) -> Result<Vec<SkewPlane>> {
    let c = la::enforce_skew_symmetry(c0);
    let c_norm = c.norm();
    if !c_norm.is_finite() {
        return runtime_err("Bivector coefficients contain NaN or infinity.");
    }
    if c_norm == 0.0 {
        return Ok(vec![]);
    }
    let use_euclidean_form = space.dimensions() <= 3 || space.is_positive_definite() || space.is_negative_definite();
    let raw = if use_euclidean_form {
        la::skew_planes(&c, None)?
    } else {
        let eta = space.get_metric_matrix_diagonal();
        let mut raw = None;
        if !space.is_degenerate() {
            raw = try_decompose_spectral(&c, &eta, c_norm)?;
        }
        if raw.is_none() {
            raw = try_decompose_metric_commuting(&c, &eta, c_norm)?;
        }
        let raw = match raw {
            Some(r) => r,
            None => la::skew_planes(&c, None)?,
        };
        let l = scale_columns(&c, &eta);
        if !verify_invariant_commuting(&l, &raw, &eta, l.norm().max(EPS_TINY)) {
            warn("This bivector has no decomposition into mutually commuting real blades in this metric (or it could not be computed): the returned blades sum to the bivector but do not commute, so the product of their exponentials differs from its exponential.");
        }
        raw
    };
    canonicalize_planes(raw, c_norm)
}
