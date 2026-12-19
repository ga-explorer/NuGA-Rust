//! Port of NuGApy's `nuga.signals.vector_signals`: batched polar scale-rotations, the vector-valued (VV)
//! convolution of Dalal & Sandoval and planar Fourier transforms over a Euclidean space.
//!
//! Arrays are flat row-major `f64` slices with explicit sizes: a signal of `T` vectors of R^n is `T·n` values,
//! a sequence of `n×n` matrices is `T·n·n` values, a set of planes `(u, w)` is `P·2·n` values. Complex results
//! come back as separate real and imaginary arrays. Conventions (see the Python module for the full text):
//!
//! * `reference` is the index `r` of the reference axis `e = e_r` (Dalal: `e_1`, i.e. `0`).
//! * Polar rotation of `x ≠ 0`: `c = x̂·e`, `s = |x̂ - c e|`, `b = (x̂ - c e)/s`,
//!   `M = I + (c-1)(e eᵀ + b bᵀ) + s(b eᵀ - e bᵀ)` (the smallest rotation taking `e` to `x̂`); the polar
//!   similitude is `v ↦ |x| M v`, i.e. `space.similitude([m, e], |x|)` with `m = cos(θ/2) e + sin(θ/2) b`
//!   (NuGA applies the last normal first).
//! * Status codes: [`POLAR_REGULAR`], [`POLAR_ZERO`], [`POLAR_ALIGNED`], [`POLAR_ANTIPODAL`]; antipodal samples
//!   follow an [`Antipodal`] policy.
//! * Transforms: `X(ω) = Σ_k z(t_k) e^{-iω t_k} Δt`, `t_k = t0 + kΔt`, `z = x·u + i x·w`.
use crate::error::{value_err, Result};
use crate::kernels::fft::{fft, fftfreq, next_pow2};
use crate::{Bivector, Mat, Similitude, Space};
use std::f64::consts::PI;

pub const POLAR_REGULAR: i8 = 0;
pub const POLAR_ZERO: i8 = 1;
pub const POLAR_ALIGNED: i8 = 2;
pub const POLAR_ANTIPODAL: i8 = 3;
pub const DEFAULT_ANTIPODAL_TOLERANCE: f64 = 1e-12;
/// Above `T·L` (with `min(T, L) > 32`) `ConvMethod::Auto` switches to FFTs (same rule as NuGApy).
pub const FFT_CROSSOVER: usize = 4096;

/// What to do with a sample along `-e`, where the polar rotation has no unique plane.
#[derive(Debug, Clone, PartialEq)]
pub enum Antipodal {
    /// The sample contributes nothing (it is counted in [`VvConvolution::antipodal_count`]).
    Skip,
    /// Return a `ValueError`.
    Raise,
    /// Rotate by π in the plane `e ∧ p` (`p` must not be parallel to `e`).
    Fallback(Vec<f64>),
}

/// Evaluation method of the convolutions.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ConvMethod {
    Auto,
    Direct,
    Fft,
}

impl ConvMethod {
    pub fn parse(s: &str) -> Result<ConvMethod> {
        match s {
            "auto" => Ok(ConvMethod::Auto),
            "direct" => Ok(ConvMethod::Direct),
            "fft" => Ok(ConvMethod::Fft),
            _ => value_err("method must be \"auto\", \"direct\" or \"fft\"."),
        }
    }
    pub fn name(self) -> &'static str {
        match self {
            ConvMethod::Auto => "auto",
            ConvMethod::Direct => "direct",
            ConvMethod::Fft => "fft",
        }
    }
    fn resolve(self, t: usize, l: usize) -> ConvMethod {
        match self {
            ConvMethod::Auto => {
                if t.min(l) > 32 && t * l > FFT_CROSSOVER {
                    ConvMethod::Fft
                } else {
                    ConvMethod::Direct
                }
            }
            m => m,
        }
    }
}

// ------------------------------------------------------------------------------------------ validation
fn check_signal(x: &[f64], n: usize, name: &str) -> Result<usize> {
    if n < 1 {
        return value_err(format!("{name} must have at least one coordinate."));
    }
    if x.len() % n != 0 {
        return value_err(format!("{name} must be a (T, n) array of vectors; got {} values for n = {n}.", x.len()));
    }
    if !x.iter().all(|v| v.is_finite()) {
        return value_err(format!("{name} contains NaN or infinity."));
    }
    Ok(x.len() / n)
}

fn check_reference(reference: usize, n: usize) -> Result<()> {
    if reference >= n {
        return value_err(format!("reference index {reference} is out of range for dimension {n}."));
    }
    Ok(())
}

fn check_step(dt: f64) -> Result<f64> {
    if !(dt.is_finite() && dt > 0.0) {
        return value_err("dt must be a positive finite number.");
    }
    Ok(dt)
}

// ------------------------------------------------------------------------------------------ polar data
/// Polar data of a batch of vectors, one entry per sample.
#[derive(Debug, Clone)]
pub struct PolarDecomposition {
    pub reference: usize,
    pub dimensions: usize,
    /// `|x|`
    pub magnitudes: Vec<f64>,
    /// `c = cos θ`
    pub cosines: Vec<f64>,
    /// `s = sin θ ≥ 0`
    pub sines: Vec<f64>,
    /// `θ ∈ [0, π]`
    pub angles: Vec<f64>,
    /// `b` (unit, ⊥ e), `T·n` values; zero rows where undefined
    pub plane_vectors: Vec<f64>,
    pub status: Vec<i8>,
}

impl PolarDecomposition {
    pub fn count(&self) -> usize {
        self.magnitudes.len()
    }
    /// Plane vector `b` of sample `k` (zero where undefined).
    pub fn plane_vector(&self, k: usize) -> &[f64] {
        &self.plane_vectors[k * self.dimensions..(k + 1) * self.dimensions]
    }
}

/// Magnitude, angle from `e_reference` and rotation-plane vector of each row of `x` (`T·n` values).
///
/// `s` comes from the off-reference coordinates (`|x_⊥| / |x|`, no cancellation of `1 + c`); every row is
/// scaled by its largest coordinate first, so tiny and huge vectors neither underflow nor overflow.
pub fn polar_decomposition(x: &[f64], n: usize, reference: usize, antipodal_tolerance: f64, zero_tolerance: f64) -> Result<PolarDecomposition> {
    let t = check_signal(x, n, "x")?;
    check_reference(reference, n)?;
    if !(antipodal_tolerance >= 0.0 && zero_tolerance >= 0.0) {
        return value_err("Tolerances must be non-negative.");
    }
    let mut pd = PolarDecomposition {
        reference,
        dimensions: n,
        magnitudes: vec![0.0; t],
        cosines: vec![1.0; t],
        sines: vec![0.0; t],
        angles: vec![0.0; t],
        plane_vectors: vec![0.0; t * n],
        status: vec![POLAR_REGULAR; t],
    };
    for k in 0..t {
        let row = &x[k * n..(k + 1) * n];
        let scale = row.iter().fold(0.0f64, |m, v| m.max(v.abs()));
        let safe = if scale > 0.0 { scale } else { 1.0 };
        let mut mag2 = 0.0;
        let mut perp2 = 0.0;
        for (i, v) in row.iter().enumerate() {
            let u = v / safe;
            mag2 += u * u;
            if i != reference {
                perp2 += u * u;
            }
        }
        let mag_u = mag2.sqrt();
        let perp_u = perp2.sqrt();
        let mag = mag_u * scale;
        if !(mag > zero_tolerance) {
            pd.status[k] = POLAR_ZERO;
            pd.magnitudes[k] = 0.0;
            continue;
        }
        let c = ((row[reference] / safe) / mag_u).clamp(-1.0, 1.0);
        let s = (perp_u / mag_u).clamp(0.0, 1.0);
        pd.magnitudes[k] = mag;
        if s <= antipodal_tolerance {
            if c > 0.0 {
                pd.status[k] = POLAR_ALIGNED;
                pd.cosines[k] = 1.0;
                pd.angles[k] = 0.0;
            } else {
                pd.status[k] = POLAR_ANTIPODAL;
                pd.cosines[k] = -1.0;
                pd.angles[k] = PI;
            }
            pd.sines[k] = 0.0;
            continue;
        }
        pd.cosines[k] = c;
        pd.sines[k] = s;
        pd.angles[k] = s.atan2(c);
        let b = &mut pd.plane_vectors[k * n..(k + 1) * n];
        for i in 0..n {
            b[i] = if i == reference { 0.0 } else { (row[i] / safe) / perp_u };
        }
    }
    Ok(pd)
}

/// `(c, s, b, active)` per sample with the antipodal policy applied.
struct Resolved {
    c: Vec<f64>,
    s: Vec<f64>,
    b: Vec<f64>,
    active: Vec<bool>,
}

fn resolve(pd: &PolarDecomposition, antipodal: &Antipodal) -> Result<Resolved> {
    let n = pd.dimensions;
    let mut out = Resolved { c: pd.cosines.clone(), s: pd.sines.clone(), b: pd.plane_vectors.clone(), active: pd.status.iter().map(|&s| s != POLAR_ZERO).collect() };
    let mut fallback: Option<Vec<f64>> = None;
    if let Antipodal::Fallback(p) = antipodal {
        if p.len() != n || !p.iter().all(|v| v.is_finite()) {
            return value_err("The antipodal fallback vector must be a finite vector of the space.");
        }
        let mut q = p.clone();
        q[pd.reference] = 0.0;
        let nq = q.iter().map(|v| v * v).sum::<f64>().sqrt();
        if !(nq > 0.0) {
            return value_err("The antipodal fallback vector must not be parallel to the reference axis.");
        }
        fallback = Some(q.iter().map(|v| v / nq).collect());
    }
    for k in 0..pd.count() {
        if pd.status[k] != POLAR_ANTIPODAL {
            continue;
        }
        match antipodal {
            Antipodal::Raise => return value_err(format!("Sample {k} points along -e_{}: the polar rotation has no unique plane.", pd.reference)),
            Antipodal::Skip => out.active[k] = false,
            Antipodal::Fallback(_) => {
                out.b[k * n..(k + 1) * n].copy_from_slice(fallback.as_ref().unwrap());
                out.c[k] = -1.0;
                out.s[k] = 0.0;
            }
        }
    }
    Ok(out)
}

/// `T·n·n` row-major matrices `M_k` of the polar rotations (zero for samples that do not contribute).
pub fn polar_rotation_matrices(pd: &PolarDecomposition, antipodal: &Antipodal) -> Result<Vec<f64>> {
    let rs = resolve(pd, antipodal)?;
    let (n, r) = (pd.dimensions, pd.reference);
    let mut out = vec![0.0; pd.count() * n * n];
    for k in 0..pd.count() {
        if !rs.active[k] {
            continue;
        }
        let (c, s, b) = (rs.c[k], rs.s[k], &rs.b[k * n..(k + 1) * n]);
        let m = &mut out[k * n * n..(k + 1) * n * n];
        for i in 0..n {
            let ei = if i == r { 1.0 } else { 0.0 };
            for j in 0..n {
                let ej = if j == r { 1.0 } else { 0.0 };
                let id = if i == j { 1.0 } else { 0.0 };
                m[i * n + j] = id + (c - 1.0) * (ei * ej + b[i] * b[j]) + s * (b[i] * ej - ei * b[j]);
            }
        }
    }
    Ok(out)
}

/// `T·n·n` similarity matrices `|x_k| M_k` (Dalal's scale-rotation).
pub fn polar_similarity_matrices(pd: &PolarDecomposition, antipodal: &Antipodal) -> Result<Vec<f64>> {
    let mut m = polar_rotation_matrices(pd, antipodal)?;
    let nn = pd.dimensions * pd.dimensions;
    for k in 0..pd.count() {
        for v in &mut m[k * nn..(k + 1) * nn] {
            *v *= pd.magnitudes[k];
        }
    }
    Ok(m)
}

/// Reflection normals `[m_k, e]` (NuGA column order, `T·2·n` values), scaling factors `|x_k|` and the
/// samples that contribute. `m = cos(θ/2) e + sin(θ/2) b` is accurate for every `θ`.
pub fn polar_reflection_normals(pd: &PolarDecomposition, antipodal: &Antipodal) -> Result<(Vec<f64>, Vec<f64>, Vec<bool>)> {
    let rs = resolve(pd, antipodal)?;
    let (n, r) = (pd.dimensions, pd.reference);
    let mut normals = vec![0.0; pd.count() * 2 * n];
    for k in 0..pd.count() {
        let mut theta = rs.s[k].atan2(rs.c[k]);
        if pd.status[k] == POLAR_ANTIPODAL && rs.active[k] {
            theta = PI;
        }
        let (ch, sh) = ((theta / 2.0).cos(), (theta / 2.0).sin());
        let row = &mut normals[k * 2 * n..(k + 1) * 2 * n];
        for i in 0..n {
            let ei = if i == r { 1.0 } else { 0.0 };
            row[i] = ch * ei + sh * rs.b[k * n + i];
            row[n + i] = ei;
        }
    }
    Ok((normals, pd.magnitudes.clone(), rs.active))
}

/// The polar similitudes as NuGA [`Similitude`] objects of the Euclidean `space` (`None` where undefined).
pub fn polar_similitudes(space: &Space, pd: &PolarDecomposition, antipodal: &Antipodal) -> Result<Vec<Option<Similitude>>> {
    if !space.is_euclidean() {
        return value_err("Polar similitudes are defined for Euclidean spaces only.");
    }
    let n = pd.dimensions;
    if space.dimensions() != n {
        return value_err(format!("x has vectors of dimension {n}; expected {}.", space.dimensions()));
    }
    let (normals, scaling, active) = polar_reflection_normals(pd, antipodal)?;
    (0..pd.count())
        .map(|k| {
            if !active[k] {
                return Ok(None);
            }
            let row = &normals[k * 2 * n..(k + 1) * 2 * n];
            let m = Mat::from_fn(n, 2, |i, j| row[j * n + i]);
            space.similitude(&m, scaling[k]).map(Some)
        })
        .collect()
}

// ------------------------------------------------------------------------------------------ batched maps
/// Pairwise scale-rotations `|x_k| R_{x_k}(v_k)`. `v` holds `T·n` values, or `n` values used for every sample.
pub fn scale_rotate_batch(pd: &PolarDecomposition, v: &[f64], antipodal: &Antipodal) -> Result<Vec<f64>> {
    let (n, r, t) = (pd.dimensions, pd.reference, pd.count());
    let broadcast = v.len() == n && t != 1;
    if !broadcast {
        let tv = check_signal(v, n, "v")?;
        if tv != t {
            return value_err("x and v must have the same number of samples.");
        }
    } else if !v.iter().all(|q| q.is_finite()) {
        return value_err("v contains NaN or infinity.");
    }
    let rs = resolve(pd, antipodal)?;
    let mut out = vec![0.0; t * n];
    for k in 0..t {
        if !rs.active[k] {
            continue;
        }
        let vk = if broadcast { v } else { &v[k * n..(k + 1) * n] };
        let b = &rs.b[k * n..(k + 1) * n];
        let (c, s) = (rs.c[k], rs.s[k]);
        let va = vk[r];
        let vb: f64 = vk.iter().zip(b).map(|(p, q)| p * q).sum();
        let k1 = va * (c - 1.0) - vb * s;
        let k2 = va * s + vb * (c - 1.0);
        let o = &mut out[k * n..(k + 1) * n];
        for i in 0..n {
            o[i] = vk[i] + k2 * b[i];
        }
        o[r] += k1;
        for q in o.iter_mut() {
            *q *= pd.magnitudes[k];
        }
    }
    Ok(out)
}

/// One similitude per sample from reflection normals (`T·K·n` values; the last normal of each row is applied
/// first, as in `space.similitude`); `scaling` has `T` values or one. Normals need not be unit.
pub fn map_vectors_by_reflections_batch(normals: &[f64], k_count: usize, scaling: &[f64], v: &[f64], n: usize) -> Result<Vec<f64>> {
    let t = check_signal(v, n, "v")?;
    if normals.len() != t * k_count * n {
        return value_err("normals must be a (T, K, n) array.");
    }
    if !(scaling.len() == t || scaling.len() == 1) {
        return value_err("scaling must have one value or one per sample.");
    }
    if !normals.iter().chain(scaling).all(|q| q.is_finite()) {
        return value_err("normals and scaling must be finite.");
    }
    let mut out = v.to_vec();
    for k in 0..t {
        let o = &mut out[k * n..(k + 1) * n];
        for j in (0..k_count).rev() {
            let m = &normals[(k * k_count + j) * n..(k * k_count + j + 1) * n];
            let mm: f64 = m.iter().map(|q| q * q).sum();
            if !(mm > 0.0) {
                return value_err("A reflection normal is zero.");
            }
            let d = o.iter().zip(m).map(|(p, q)| p * q).sum::<f64>() / mm;
            for i in 0..n {
                o[i] -= 2.0 * d * m[i];
            }
        }
        let sc = if scaling.len() == 1 { scaling[0] } else { scaling[k] };
        for q in o.iter_mut() {
            *q *= sc;
        }
    }
    Ok(out)
}

// ------------------------------------------------------------------------------------------ convolution
/// Causal convolution `y_k = Δt Σ_j S_j h_{k-j}` of `T` matrices (`T·n·n`) with `L` vectors (`L·n`, from
/// `t = 0`); returns `(y (T·n), method used)`. The FFT path computes the `n²` scalar convolutions with
/// transforms of length `≥ T + L - 1`.
pub fn matrix_sequence_convolve(s: &[f64], h: &[f64], n: usize, dt: f64, method: ConvMethod) -> Result<(Vec<f64>, ConvMethod)> {
    if n < 1 || s.len() % (n * n) != 0 {
        return value_err("s must be a (T, n, n) array.");
    }
    if !s.iter().all(|v| v.is_finite()) {
        return value_err("s contains NaN or infinity.");
    }
    let t = s.len() / (n * n);
    let l = check_signal(h, n, "h")?;
    let d = check_step(dt)?;
    if t == 0 {
        return Ok((vec![], ConvMethod::Direct));
    }
    let used = method.resolve(t, l);
    let mut y = vec![0.0; t * n];
    if used == ConvMethod::Direct {
        for j in 0..l.min(t) {
            let hj = &h[j * n..(j + 1) * n];
            for k in j..t {
                let sm = &s[(k - j) * n * n..(k - j + 1) * n * n];
                let yk = &mut y[k * n..(k + 1) * n];
                for a in 0..n {
                    let row = &sm[a * n..(a + 1) * n];
                    let mut acc = 0.0;
                    for b in 0..n {
                        acc += row[b] * hj[b];
                    }
                    yk[a] += acc;
                }
            }
        }
    } else {
        let p = next_pow2(t + l - 1);
        // transforms of the components of h
        let mut hf: Vec<(Vec<f64>, Vec<f64>)> = Vec::with_capacity(n);
        for b in 0..n {
            let (mut re, mut im) = (vec![0.0; p], vec![0.0; p]);
            for j in 0..l {
                re[j] = h[j * n + b];
            }
            fft(&mut re, &mut im, false);
            hf.push((re, im));
        }
        for a in 0..n {
            let (mut accr, mut acci) = (vec![0.0; p], vec![0.0; p]);
            // two real sequences per complex transform: S_ab1 + i S_ab2
            let mut b = 0;
            while b < n {
                let b2 = if b + 1 < n { Some(b + 1) } else { None };
                let (mut re, mut im) = (vec![0.0; p], vec![0.0; p]);
                for k in 0..t {
                    re[k] = s[k * n * n + a * n + b];
                    if let Some(b2) = b2 {
                        im[k] = s[k * n * n + a * n + b2];
                    }
                }
                fft(&mut re, &mut im, false);
                for q in 0..p {
                    // split Z = F{u} + i F{v} into F{u}, F{v} with the conjugate symmetry of real sequences
                    let qc = (p - q) % p;
                    let (zr, zi, cr, ci) = (re[q], im[q], re[qc], -im[qc]);
                    let (ur, ui) = (0.5 * (zr + cr), 0.5 * (zi + ci));
                    accr[q] += ur * hf[b].0[q] - ui * hf[b].1[q];
                    acci[q] += ur * hf[b].1[q] + ui * hf[b].0[q];
                    if let Some(b2) = b2 {
                        let (vr, vi) = (0.5 * (zi - ci), -0.5 * (zr - cr));
                        accr[q] += vr * hf[b2].0[q] - vi * hf[b2].1[q];
                        acci[q] += vr * hf[b2].1[q] + vi * hf[b2].0[q];
                    }
                }
                b += 2;
            }
            fft(&mut accr, &mut acci, true);
            for k in 0..t {
                y[k * n + a] = accr[k];
            }
        }
    }
    for v in y.iter_mut() {
        *v *= d;
    }
    Ok((y, used))
}

/// Output of [`vv_convolve`].
#[derive(Debug, Clone)]
pub struct VvConvolution {
    /// `T·n` output on the grid of `x`
    pub y: Vec<f64>,
    pub zero_count: usize,
    pub antipodal_count: usize,
    pub method: ConvMethod,
}

/// Dalal's VV convolution (4.29f): `y_k = Δt Σ_j |x_j| R_{x_j}(h_{k-j})`, `x` as `T·n`, `h = T{e δ}` as `L·n`
/// from `t = 0`; direct `O(T L n)` or FFT `O(n² (T+L) log(T+L))`.
#[allow(clippy::too_many_arguments)]
pub fn vv_convolve(x: &[f64], h: &[f64], n: usize, dt: f64, reference: usize, method: ConvMethod, antipodal: &Antipodal, antipodal_tolerance: f64, zero_tolerance: f64) -> Result<VvConvolution> {
    let pd = polar_decomposition(x, n, reference, antipodal_tolerance, zero_tolerance)?;
    let l = check_signal(h, n, "h")?;
    let d = check_step(dt)?;
    let t = pd.count();
    let used = method.resolve(t, l);
    let zero_count = pd.status.iter().filter(|&&s| s == POLAR_ZERO).count();
    let antipodal_count = pd.status.iter().filter(|&&s| s == POLAR_ANTIPODAL).count();
    if used == ConvMethod::Fft {
        let sm = polar_similarity_matrices(&pd, antipodal)?;
        let (y, _) = matrix_sequence_convolve(&sm, h, n, d, ConvMethod::Fft)?;
        return Ok(VvConvolution { y, zero_count, antipodal_count, method: ConvMethod::Fft });
    }
    let rs = resolve(&pd, antipodal)?;
    let r = reference;
    let mut y = vec![0.0; t * n];
    for j in 0..t {
        if !rs.active[j] {
            continue;
        }
        let (c, s, mag) = (rs.c[j], rs.s[j], pd.magnitudes[j]);
        let b = &rs.b[j * n..(j + 1) * n];
        let m = l.min(t - j);
        for q in 0..m {
            let hv = &h[q * n..(q + 1) * n];
            let va = hv[r];
            let vb: f64 = hv.iter().zip(b).map(|(p, w)| p * w).sum();
            let k1 = va * (c - 1.0) - vb * s;
            let k2 = va * s + vb * (c - 1.0);
            let yk = &mut y[(j + q) * n..(j + q + 1) * n];
            for i in 0..n {
                yk[i] += mag * (hv[i] + k2 * b[i] + if i == r { k1 } else { 0.0 });
            }
        }
    }
    for v in y.iter_mut() {
        *v *= d;
    }
    Ok(VvConvolution { y, zero_count, antipodal_count, method: ConvMethod::Direct })
}

/// The VV convolution at selected output indices only (`indices.len()·n` values).
#[allow(clippy::too_many_arguments)]
pub fn vv_convolve_at(x: &[f64], h: &[f64], n: usize, dt: f64, indices: &[usize], reference: usize, antipodal: &Antipodal, antipodal_tolerance: f64, zero_tolerance: f64) -> Result<Vec<f64>> {
    let t = check_signal(x, n, "x")?;
    let l = check_signal(h, n, "h")?;
    let d = check_step(dt)?;
    if indices.iter().any(|&k| k >= t) {
        return value_err("An output index is out of range.");
    }
    let mut out = vec![0.0; indices.len() * n];
    for (q, &k) in indices.iter().enumerate() {
        let j0 = (k + 1).saturating_sub(l);
        let xs = &x[j0 * n..(k + 1) * n];
        let hs: Vec<f64> = (j0..=k).flat_map(|j| h[(k - j) * n..(k - j + 1) * n].iter().copied()).collect();
        let pd = polar_decomposition(xs, n, reference, antipodal_tolerance, zero_tolerance)?;
        let terms = scale_rotate_batch(&pd, &hs, antipodal)?;
        for (m, v) in terms.iter().enumerate() {
            out[q * n + m % n] += v;
        }
        for v in &mut out[q * n..(q + 1) * n] {
            *v *= d;
        }
    }
    Ok(out)
}

// ------------------------------------------------------------------------------------------ planes and spectra
/// Dalal's canonical TOPs `e_{2k-1} e_{2k}` as `⌈n/2⌉·2·n` values; for odd `n` the last entry is `(e_n, 0)`.
pub fn canonical_planes(n: usize) -> Result<Vec<f64>> {
    if n < 1 {
        return value_err("The dimension must be positive.");
    }
    let p = n.div_ceil(2);
    let mut planes = vec![0.0; p * 2 * n];
    for k in 0..p {
        planes[k * 2 * n + 2 * k] = 1.0;
        if 2 * k + 1 < n {
            planes[k * 2 * n + n + 2 * k + 1] = 1.0;
        }
    }
    Ok(planes)
}

/// Invariant planes (`P·2·n`) and rates (`P`) of a bivector, from `decompose_to_blades`.
pub fn invariant_planes(bivector: &Bivector) -> Result<(Vec<f64>, Vec<f64>)> {
    let blades = bivector.decompose_to_blades()?;
    let mut planes = vec![];
    let mut rates = vec![];
    for bl in &blades {
        let m = bl.basis_matrix();
        let n = m.nrows();
        for j in 0..2 {
            for i in 0..n {
                planes.push(m[(i, j)]);
            }
        }
        rates.push(bl.weight());
    }
    Ok((planes, rates))
}

fn check_planes(planes: &[f64], n: usize) -> Result<usize> {
    if planes.len() % (2 * n) != 0 {
        return value_err(format!("planes must be a (P, 2, {n}) array of (u, w) pairs."));
    }
    if !planes.iter().all(|v| v.is_finite()) {
        return value_err("planes contain NaN or infinity.");
    }
    let p = planes.len() / (2 * n);
    for k in 0..p {
        let u = &planes[k * 2 * n..k * 2 * n + n];
        let w = &planes[k * 2 * n + n..(k + 1) * 2 * n];
        let nu: f64 = u.iter().map(|v| v * v).sum();
        let nw: f64 = w.iter().map(|v| v * v).sum();
        let uw: f64 = u.iter().zip(w).map(|(a, b)| a * b).sum();
        if (nu - 1.0).abs() > 1e-9 || uw.abs() > 1e-9 || !(nw == 0.0 || (nw - 1.0).abs() <= 1e-9) {
            return value_err(format!("Plane {k} is not an orthonormal pair (u, w) (w may be zero for a line)."));
        }
    }
    Ok(p)
}

fn planes_or_canonical(planes: Option<&[f64]>, n: usize) -> Result<Vec<f64>> {
    match planes {
        Some(p) => {
            check_planes(p, n)?;
            Ok(p.to_vec())
        }
        None => canonical_planes(n),
    }
}

/// Complex planar components `z_p(t_k) = x_k·u_p + i x_k·w_p` as `(re, im)`, each `P·T` (plane-major).
pub fn planar_components(x: &[f64], n: usize, planes: Option<&[f64]>) -> Result<(Vec<f64>, Vec<f64>)> {
    let t = check_signal(x, n, "x")?;
    let pl = planes_or_canonical(planes, n)?;
    let p = pl.len() / (2 * n);
    let (mut re, mut im) = (vec![0.0; p * t], vec![0.0; p * t]);
    for q in 0..p {
        let u = &pl[q * 2 * n..q * 2 * n + n];
        let w = &pl[q * 2 * n + n..(q + 1) * 2 * n];
        for k in 0..t {
            let row = &x[k * n..(k + 1) * n];
            re[q * t + k] = row.iter().zip(u).map(|(a, b)| a * b).sum();
            im[q * t + k] = row.iter().zip(w).map(|(a, b)| a * b).sum();
        }
    }
    Ok((re, im))
}

/// Planar spectra `X_p(ω) = Σ_k z_p(t_k) e^{-iω t_k} Δt` at arbitrary frequencies, `(re, im)` each `P·W`.
/// The phasor `e^{-iωt_k}` is advanced by a recurrence and re-seeded exactly every 64 samples.
pub fn planar_spectra(x: &[f64], n: usize, dt: f64, t0: f64, omegas: &[f64], planes: Option<&[f64]>) -> Result<(Vec<f64>, Vec<f64>)> {
    let (zr, zi) = planar_components(x, n, planes)?;
    let d = check_step(dt)?;
    if !t0.is_finite() || !omegas.iter().all(|v| v.is_finite()) {
        return value_err("omegas and t0 must be finite.");
    }
    let t = x.len() / n;
    let p = if t == 0 { planes_or_canonical(planes, n)?.len() / (2 * n) } else { zr.len() / t };
    let wn = omegas.len();
    let (mut re, mut im) = (vec![0.0; p * wn], vec![0.0; p * wn]);
    for (wi, &om) in omegas.iter().enumerate() {
        let (sc, ss) = ((om * d).cos(), -(om * d).sin());
        let (mut c, mut s) = (0.0, 0.0);
        let mut acc = vec![(0.0, 0.0); p];
        for k in 0..t {
            if k % 64 == 0 {
                let a = -om * (t0 + d * k as f64);
                c = a.cos();
                s = a.sin();
            }
            for q in 0..p {
                let (a, b) = (zr[q * t + k], zi[q * t + k]);
                acc[q].0 += a * c - b * s;
                acc[q].1 += a * s + b * c;
            }
            let c2 = c * sc - s * ss;
            s = s * sc + c * ss;
            c = c2;
        }
        for q in 0..p {
            re[q * wn + wi] = acc[q].0 * d;
            im[q * wn + wi] = acc[q].1 * d;
        }
    }
    Ok((re, im))
}

/// Planar spectra on the DFT grid `ω_q = 2π q/(T Δt)` (FFT order): `(omegas (T), re (P·T), im (P·T))`.
pub fn planar_spectra_dft(x: &[f64], n: usize, dt: f64, t0: f64, planes: Option<&[f64]>) -> Result<(Vec<f64>, Vec<f64>, Vec<f64>)> {
    let (mut zr, mut zi) = planar_components(x, n, planes)?;
    let d = check_step(dt)?;
    let t = x.len() / n;
    let omegas: Vec<f64> = fftfreq(t, d).into_iter().map(|f| 2.0 * PI * f).collect();
    if t == 0 {
        return Ok((omegas, zr, zi));
    }
    let p = zr.len() / t;
    for q in 0..p {
        let (r, i) = (&mut zr[q * t..(q + 1) * t], &mut zi[q * t..(q + 1) * t]);
        fft(r, i, false);
        for k in 0..t {
            let a = -omegas[k] * t0;
            let (c, s) = (d * a.cos(), d * a.sin());
            let (x0, y0) = (r[k], i[k]);
            r[k] = x0 * c - y0 * s;
            i[k] = x0 * s + y0 * c;
        }
    }
    Ok((omegas, zr, zi))
}

/// Inverse of [`planar_spectra_dft`]: `x_k = Σ_p (u_p Re z_p + w_p Im z_p)` (`T·n` values).
#[allow(clippy::too_many_arguments)]
pub fn planar_inverse_dft(re: &[f64], im: &[f64], t: usize, dt: f64, t0: f64, planes: Option<&[f64]>, n: usize) -> Result<Vec<f64>> {
    let pl = planes_or_canonical(planes, n)?;
    let p = pl.len() / (2 * n);
    if re.len() != p * t || im.len() != p * t {
        return value_err("spectra and planes disagree on the number of planes.");
    }
    let d = check_step(dt)?;
    let omegas: Vec<f64> = fftfreq(t, d).into_iter().map(|f| 2.0 * PI * f).collect();
    let mut x = vec![0.0; t * n];
    for q in 0..p {
        let (mut r, mut i) = (re[q * t..(q + 1) * t].to_vec(), im[q * t..(q + 1) * t].to_vec());
        for k in 0..t {
            let a = omegas[k] * t0;
            let (c, s) = (a.cos() / d, a.sin() / d);
            let (x0, y0) = (r[k], i[k]);
            r[k] = x0 * c - y0 * s;
            i[k] = x0 * s + y0 * c;
        }
        fft(&mut r, &mut i, true);
        let u = &pl[q * 2 * n..q * 2 * n + n];
        let w = &pl[q * 2 * n + n..(q + 1) * 2 * n];
        for k in 0..t {
            for j in 0..n {
                x[k * n + j] += u[j] * r[k] + w[j] * i[k];
            }
        }
    }
    Ok(x)
}

/// Dalal's sandwich transform (5.1) in the plane `j = u ∧ w` (`plane` = `2·n` values), as `W·n` vectors:
/// `u Re Z(ω) + w Im Z(ω) + Σ_k x_{⊥,k} Δt`.
pub fn sandwich_fourier_transform(x: &[f64], n: usize, dt: f64, t0: f64, plane: &[f64], omegas: &[f64]) -> Result<Vec<f64>> {
    let t = check_signal(x, n, "x")?;
    if plane.len() != 2 * n {
        return value_err(format!("planes must be a (P, 2, {n}) array of (u, w) pairs."));
    }
    check_planes(plane, n)?;
    let (u, w) = (&plane[..n], &plane[n..]);
    if w.iter().map(|v| v * v).sum::<f64>() == 0.0 {
        return value_err("The sandwich transform needs a plane (w must be a unit vector).");
    }
    let (zr, zi) = planar_spectra(x, n, dt, t0, omegas, Some(plane))?;
    let mut dc = vec![0.0; n];
    for k in 0..t {
        let row = &x[k * n..(k + 1) * n];
        let (a, b): (f64, f64) = (row.iter().zip(u).map(|(p, q)| p * q).sum(), row.iter().zip(w).map(|(p, q)| p * q).sum());
        for j in 0..n {
            dc[j] += row[j] - a * u[j] - b * w[j];
        }
    }
    let mut out = vec![0.0; omegas.len() * n];
    for q in 0..omegas.len() {
        for j in 0..n {
            out[q * n + j] = zr[q] * u[j] + zi[q] * w[j] + dc[j] * dt;
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::Rng;

    fn randn(rng: &mut Rng, m: usize) -> Vec<f64> {
        (0..m).map(|_| rng.standard_normal()).collect()
    }

    #[test]
    fn polar_rotation_takes_e_to_x_and_is_orthogonal() {
        let mut rng = Rng::new(1);
        for n in [2usize, 3, 4, 6] {
            for r in [0usize, 1] {
                let x = randn(&mut rng, 30 * n);
                let pd = polar_decomposition(&x, n, r, DEFAULT_ANTIPODAL_TOLERANCE, 0.0).unwrap();
                let m = polar_rotation_matrices(&pd, &Antipodal::Skip).unwrap();
                for k in 0..30 {
                    let mk = &m[k * n * n..(k + 1) * n * n];
                    let xn = pd.magnitudes[k];
                    for i in 0..n {
                        assert!((mk[i * n + r] - x[k * n + i] / xn).abs() < 1e-14);
                        for j in 0..n {
                            let g: f64 = (0..n).map(|q| mk[q * n + i] * mk[q * n + j]).sum();
                            assert!((g - if i == j { 1.0 } else { 0.0 }).abs() < 1e-14);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn batched_maps_agree_with_similitudes() {
        let mut rng = Rng::new(2);
        for n in [2usize, 3, 5] {
            let space = Space::euclidean(n).unwrap();
            let x = randn(&mut rng, 10 * n);
            let v = randn(&mut rng, 10 * n);
            let pd = polar_decomposition(&x, n, 0, DEFAULT_ANTIPODAL_TOLERANCE, 0.0).unwrap();
            let batch = scale_rotate_batch(&pd, &v, &Antipodal::Skip).unwrap();
            let sims = polar_similitudes(&space, &pd, &Antipodal::Skip).unwrap();
            let (normals, scaling, _) = polar_reflection_normals(&pd, &Antipodal::Skip).unwrap();
            let refl = map_vectors_by_reflections_batch(&normals, 2, &scaling, &v, n).unwrap();
            for k in 0..10 {
                let one = sims[k].as_ref().unwrap().map_vector(&crate::Vector::from_column_slice(&v[k * n..(k + 1) * n])).unwrap();
                for i in 0..n {
                    assert!((batch[k * n + i] - one[i]).abs() < 1e-13);
                    assert!((refl[k * n + i] - one[i]).abs() < 1e-13);
                }
            }
        }
    }

    #[test]
    fn convolution_methods_agree_and_reduce_to_complex_convolution() {
        let mut rng = Rng::new(3);
        let (t, l, dt) = (150usize, 90usize, 0.01);
        let x = randn(&mut rng, 2 * t);
        let h = randn(&mut rng, 2 * l);
        let a = vv_convolve(&x, &h, 2, dt, 0, ConvMethod::Direct, &Antipodal::Skip, 1e-12, 0.0).unwrap();
        let b = vv_convolve(&x, &h, 2, dt, 0, ConvMethod::Fft, &Antipodal::Skip, 1e-12, 0.0).unwrap();
        assert_eq!(vv_convolve(&x, &h, 2, dt, 0, ConvMethod::Auto, &Antipodal::Skip, 1e-12, 0.0).unwrap().method, ConvMethod::Fft);
        for k in 0..t {
            let (mut zr, mut zi) = (0.0, 0.0);
            for j in (k + 1).saturating_sub(l)..=k {
                let (p, q) = (x[2 * j], x[2 * j + 1]);
                let (u, v) = (h[2 * (k - j)], h[2 * (k - j) + 1]);
                zr += (p * u - q * v) * dt;
                zi += (p * v + q * u) * dt;
            }
            assert!((a.y[2 * k] - zr).abs() < 1e-12 && (a.y[2 * k + 1] - zi).abs() < 1e-12);
            assert!((b.y[2 * k] - zr).abs() < 1e-12 && (b.y[2 * k + 1] - zi).abs() < 1e-12);
        }
        for n in [3usize, 4] {
            let x = randn(&mut rng, n * 80);
            let h = randn(&mut rng, n * 70);
            let a = vv_convolve(&x, &h, n, 0.05, 0, ConvMethod::Direct, &Antipodal::Skip, 1e-12, 0.0).unwrap();
            let b = vv_convolve(&x, &h, n, 0.05, 0, ConvMethod::Fft, &Antipodal::Skip, 1e-12, 0.0).unwrap();
            let at = vv_convolve_at(&x, &h, n, 0.05, &[0, 41, 79], 0, &Antipodal::Skip, 1e-12, 0.0).unwrap();
            for (i, (p, q)) in a.y.iter().zip(&b.y).enumerate() {
                assert!((p - q).abs() < 1e-11, "n={n} i={i}");
            }
            for (q, k) in [0usize, 41, 79].iter().enumerate() {
                for i in 0..n {
                    assert!((at[q * n + i] - a.y[k * n + i]).abs() < 1e-12);
                }
            }
        }
    }

    #[test]
    fn degenerate_samples() {
        let x = [0.0, 0.0, 0.0, 2.0, 0.0, 0.0, -3.0, 0.0, 0.0, 1.0, 1e-200, 0.0];
        let pd = polar_decomposition(&x, 3, 0, DEFAULT_ANTIPODAL_TOLERANCE, 0.0).unwrap();
        assert_eq!(pd.status, vec![POLAR_ZERO, POLAR_ALIGNED, POLAR_ANTIPODAL, POLAR_ALIGNED]);
        let v = [0.3, -0.2, 0.9];
        let y = scale_rotate_batch(&pd, &v, &Antipodal::Skip).unwrap();
        assert_eq!(&y[0..3], &[0.0, 0.0, 0.0]);
        assert!((y[3] - 0.6).abs() < 1e-15 && y[6] == 0.0);
        assert!(scale_rotate_batch(&pd, &v, &Antipodal::Raise).is_err());
        let f = scale_rotate_batch(&pd, &v, &Antipodal::Fallback(vec![0.0, 0.0, 1.0])).unwrap();
        assert!((f[6] + 0.9).abs() < 1e-15 && (f[7] + 0.6).abs() < 1e-15 && (f[8] + 2.7).abs() < 1e-15);
        let big = [1e300, 2e300, 0.0];
        let pb = polar_decomposition(&big, 3, 0, 1e-12, 0.0).unwrap();
        assert!(pb.magnitudes[0].is_finite() && pb.status[0] == POLAR_REGULAR);
    }

    #[test]
    fn dft_round_trip_and_direct_spectra() {
        let mut rng = Rng::new(4);
        for n in [3usize, 4] {
            let t = 60;
            let x = randn(&mut rng, t * n);
            let (om, re, im) = planar_spectra_dft(&x, n, 0.1, -1.7, None).unwrap();
            let (dr, di) = planar_spectra(&x, n, 0.1, -1.7, &om, None).unwrap();
            for i in 0..re.len() {
                assert!((re[i] - dr[i]).abs() < 1e-11 && (im[i] - di[i]).abs() < 1e-11);
            }
            let back = planar_inverse_dft(&re, &im, t, 0.1, -1.7, None, n).unwrap();
            for i in 0..x.len() {
                assert!((back[i] - x[i]).abs() < 1e-12);
            }
        }
    }
}
