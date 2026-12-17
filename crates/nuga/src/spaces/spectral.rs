//! Port of the spectral helpers in `nuga/spaces/grassmann.py`
//! (`analyze_spectrum`, `summarize_cluster`, `schur_columns`, ...).
use crate::error::{value_err, Result};
use crate::kernels::schur;
use crate::mat::{self, Mat};
use crate::tolerances::Tolerances;

#[derive(Debug, Clone, Copy)]
pub struct SpectralEntry {
    pub start: isize,
    pub size: usize,
    pub re: f64,
    pub im: f64,
    pub block_index: usize,
}

#[derive(Debug, Clone)]
pub struct SpectralCluster {
    pub multiplicity: usize,
    pub re: f64,
    pub im: f64,
    pub reorderable: bool,
    pub entries: Vec<usize>,
}

#[derive(Debug, Clone)]
pub struct SpectralAnalysis {
    pub a: Mat,
    pub a_norm: f64,
    pub t: Mat,
    pub q: Mat,
    pub t_scale: f64,
    pub entries: Vec<SpectralEntry>,
    pub cluster: Vec<isize>,
    pub cluster_count: usize,
    pub is_block_diagonal: bool,
    pub base_tolerance: f64,
}

pub fn generalized_eigenspace_basis(a: &Mat, re: f64, im: f64, multiplicity: usize) -> Mat {
    let n = a.nrows();
    if multiplicity >= n {
        return mat::eye(n);
    }
    let shifted = a - mat::eye(n) * re;
    let (p, max_power) = if im == 0.0 {
        (shifted, multiplicity)
    } else {
        (&shifted * &shifted + mat::eye(n) * (im * im), (multiplicity / 2).max(1))
    };
    let mut power = p.clone();
    let mut exponent = 1;
    loop {
        let svd = mat::svd_full(&power);
        let largest = svd.s[0].max(5e-324);
        let converged = svd.s[n - multiplicity] <= 1e-8 * largest;
        if converged || exponent >= max_power {
            return mat::row_range(&svd.vt, n - multiplicity, n).transpose();
        }
        power = &power * &p;
        let norm = (0..n).map(|i| power.row(i).iter().map(|x| x.abs()).sum::<f64>()).fold(0.0, f64::max);
        if norm > 0.0 && norm.is_finite() {
            power /= norm;
        }
        exponent += 1;
    }
}

pub fn invariance_residual(a: &Mat, basis: &Mat) -> f64 {
    let ab = a * basis;
    let coords = basis.transpose() * &ab;
    (&ab - basis * coords).norm() / a.norm().max(1.0)
}

pub fn small_null_space_basis(p: &Mat, threshold: f64) -> Mat {
    let m = p.ncols();
    let svd = mat::svd_full(p);
    let mut rank = 0;
    while rank < svd.s.len() && svd.s[rank] > threshold {
        rank += 1;
    }
    mat::row_range(&svd.vt, rank, m).transpose()
}

pub fn analyze_spectrum(linear_map: &Mat, tol: &Tolerances) -> Result<SpectralAnalysis> {
    let a = linear_map.clone();
    let n = a.nrows();
    let a_norm = a.norm();
    if !a_norm.is_finite() {
        return value_err("Matrix contains NaN or infinity.");
    }
    if a_norm == 0.0 {
        return Ok(SpectralAnalysis {
            t: a.clone(),
            a,
            a_norm: 0.0,
            q: mat::eye(n),
            t_scale: 0.0,
            entries: vec![],
            cluster: vec![],
            cluster_count: 0,
            is_block_diagonal: true,
            base_tolerance: 0.0,
        });
    }
    let (t, q) = schur::real_schur(&a)?;
    let t_scale = mat::max_abs(&t);
    let sizes = schur::block_sizes(&t);
    let mut starts = Vec::with_capacity(sizes.len());
    let mut acc = 0;
    for s in &sizes {
        starts.push(acc);
        acc += s;
    }
    let nb = sizes.len();
    let mut row_coupling = vec![0.0; nb];
    let mut col_coupling = vec![0.0; nb];
    let mut off_block_sq = 0.0;
    for b in 0..nb {
        let s0 = starts[b];
        let end = s0 + sizes[b];
        let mut row_sq = 0.0;
        for i in s0..end {
            for j in end..n {
                row_sq += t[(i, j)] * t[(i, j)];
            }
        }
        let mut col_sq = 0.0;
        for i in 0..s0 {
            for j in s0..end {
                col_sq += t[(i, j)] * t[(i, j)];
            }
        }
        row_coupling[b] = row_sq.sqrt();
        col_coupling[b] = col_sq.sqrt();
        off_block_sq += row_sq;
    }
    let eps = f64::EPSILON;
    let mut entries = Vec::new();
    let mut requires_general = false;
    let mut within_nonnormal_sq = 0.0;
    for b in 0..nb {
        let k = starts[b];
        if sizes[b] == 1 {
            entries.push(SpectralEntry { start: k as isize, size: 1, re: t[(k, k)], im: 0.0, block_index: b });
            continue;
        }
        let (ta, tb, tc, td) = (t[(k, k)], t[(k, k + 1)], t[(k + 1, k)], t[(k + 1, k + 1)]);
        let mid = 0.5 * (ta + td);
        let half = 0.5 * (ta - td);
        let disc = half * half + tb * tc;
        if disc < 0.0 {
            let skew_dep = tb + tc;
            within_nonnormal_sq += skew_dep * skew_dep + (ta - td) * (ta - td);
            let im = (-disc).sqrt();
            let coupling = tb.abs() + tc.abs();
            let defect = 4.0 * mat::cbrt(eps * a_norm * coupling * coupling);
            entries.push(SpectralEntry { start: k as isize, size: 2, re: mid, im: if 2.0 * im <= defect { 0.0 } else { im }, block_index: b });
        } else {
            let root = disc.sqrt();
            entries.push(SpectralEntry { start: -1, size: 1, re: mid + root, im: 0.0, block_index: b });
            entries.push(SpectralEntry { start: -1, size: 1, re: mid - root, im: 0.0, block_index: b });
            requires_general = true;
        }
    }
    let rho = entries.iter().map(|e| e.re.hypot(e.im)).fold(0.0, f64::max);
    let base_tol = tol.equivalence * rho.max(1.0);
    let linked = |e1: &SpectralEntry, e2: &SpectralEntry| -> bool {
        let distance = (e1.re - e2.re).abs().max((e1.im - e2.im).abs());
        if distance <= base_tol {
            return true;
        }
        let coupling = if e1.block_index == e2.block_index {
            let k = starts[e1.block_index];
            t[(k, k + 1)].abs() + t[(k + 1, k)].abs()
        } else {
            let (first, second) = if e1.block_index < e2.block_index { (e1.block_index, e2.block_index) } else { (e2.block_index, e1.block_index) };
            row_coupling[first].max(col_coupling[second])
        };
        distance <= 4.0 * mat::cbrt(eps * a_norm * coupling * coupling)
    };
    let mut cluster = vec![-1isize; entries.len()];
    let mut count = 0usize;
    for s in 0..entries.len() {
        if cluster[s] >= 0 {
            continue;
        }
        cluster[s] = count as isize;
        let mut stack = vec![s];
        while let Some(cur) = stack.pop() {
            for c in 0..entries.len() {
                if cluster[c] >= 0 || !linked(&entries[cur], &entries[c]) {
                    continue;
                }
                cluster[c] = count as isize;
                stack.push(c);
            }
        }
        count += 1;
    }
    let mut is_block_diag = false;
    if !requires_general {
        let normal_tol = (1000.0 * eps * n as f64).max(tol.equivalence) * a_norm.max(1.0);
        is_block_diag = (off_block_sq + within_nonnormal_sq).sqrt() <= normal_tol;
    }
    Ok(SpectralAnalysis { a, a_norm, t, q, t_scale, entries, cluster, cluster_count: count, is_block_diagonal: is_block_diag, base_tolerance: base_tol })
}

pub fn cluster_spread(spec: &SpectralAnalysis, cluster: &SpectralCluster) -> f64 {
    let mut spread: f64 = 0.0;
    for &s in &cluster.entries {
        let e = &spec.entries[s];
        spread = spread.max((e.re - cluster.re).abs()).max((e.im - cluster.im).abs());
    }
    spread
}

pub fn summarize_cluster(spec: &SpectralAnalysis, index: usize) -> SpectralCluster {
    let mut members = vec![];
    let (mut mult, mut w_re, mut w_im, mut complex_dim) = (0usize, 0.0, 0.0, 0usize);
    let mut has_real = false;
    let mut reorderable = true;
    for (s, e) in spec.entries.iter().enumerate() {
        if spec.cluster[s] != index as isize {
            continue;
        }
        members.push(s);
        mult += e.size;
        w_re += e.re * e.size as f64;
        if e.im == 0.0 {
            has_real = true;
        } else {
            w_im += e.im * e.size as f64;
            complex_dim += e.size;
        }
        if e.start < 0 {
            reorderable = false;
        }
    }
    let re = w_re / mult as f64;
    let mut im = if has_real || complex_dim == 0 { 0.0 } else { w_im / complex_dim as f64 };
    if im <= spec.base_tolerance {
        im = 0.0;
    }
    SpectralCluster { multiplicity: mult, re, im, reorderable, entries: members }
}

pub fn schur_columns(spec: &SpectralAnalysis, cluster: &SpectralCluster) -> Mat {
    let mut cols = vec![];
    for &s in &cluster.entries {
        let e = &spec.entries[s];
        for c in e.start as usize..e.start as usize + e.size {
            cols.push(c);
        }
    }
    mat::cols(&spec.q, &cols)
}

pub fn try_leading_invariant_subspace(spec: &SpectralAnalysis, cluster: &SpectralCluster) -> Option<(Mat, Mat)> {
    let n = spec.t.nrows();
    let m = cluster.multiplicity;
    let mut select = vec![false; n];
    for &s in &cluster.entries {
        select[spec.entries[s].start as usize] = true;
    }
    let (qs, ts, _) = schur::order_real_schur(&spec.t, &spec.q, &select).ok()?;
    Some((mat::col_range(&qs, 0, m), ts.view((0, 0), (m, m)).into_owned()))
}
