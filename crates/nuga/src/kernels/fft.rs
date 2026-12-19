//! Discrete Fourier transforms for `crate::signals` (no external FFT crate, so the WASM build stays small).
//!
//! `fft` follows `numpy.fft.fft` / `ifft`: forward `X_q = Σ_k x_k e^{-2πi qk/N}`, inverse divided by `N`.
//! Power-of-two lengths use an iterative radix-2 transform whose twiddles are evaluated directly (not by
//! recurrence), so the error grows like `O(ε log N)`; other lengths use Bluestein's chirp-z algorithm with the
//! chirp phase reduced exactly (`k² mod 2N`) before evaluating the sine and cosine.
use std::f64::consts::PI;

/// Smallest power of two `>= m` (1 for `m = 0`).
pub fn next_pow2(m: usize) -> usize {
    m.max(1).next_power_of_two()
}

fn radix2(re: &mut [f64], im: &mut [f64], inverse: bool) {
    let n = re.len();
    if n <= 1 {
        return;
    }
    // bit reversal
    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while j & bit != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j |= bit;
        if i < j {
            re.swap(i, j);
            im.swap(i, j);
        }
    }
    let sign = if inverse { 1.0 } else { -1.0 };
    // twiddles for the largest stage; smaller stages take every (n/len)-th one
    let half = n / 2;
    let (wr, wi): (Vec<f64>, Vec<f64>) = (0..half).map(|k| {
        let a = 2.0 * PI * (k as f64) / (n as f64);
        (a.cos(), sign * a.sin())
    }).unzip();
    let mut len = 2;
    while len <= n {
        let step = n / len;
        let h = len / 2;
        for start in (0..n).step_by(len) {
            for k in 0..h {
                let (c, s) = (wr[k * step], wi[k * step]);
                let (a, b) = (start + k, start + k + h);
                let tr = re[b] * c - im[b] * s;
                let ti = re[b] * s + im[b] * c;
                re[b] = re[a] - tr;
                im[b] = im[a] - ti;
                re[a] += tr;
                im[a] += ti;
            }
        }
        len <<= 1;
    }
}

fn bluestein(re: &mut [f64], im: &mut [f64], inverse: bool) {
    let n = re.len();
    let m = next_pow2(2 * n - 1);
    let sign = if inverse { 1.0 } else { -1.0 };
    // w_k = e^{sign·iπ k²/n}, with k² reduced mod 2n so the angle stays small and exact
    let two_n = 2 * n as u128;
    let (cr, ci): (Vec<f64>, Vec<f64>) = (0..n).map(|k| {
        let q = ((k as u128 * k as u128) % two_n) as f64;
        let a = PI * q / (n as f64);
        (a.cos(), sign * a.sin())
    }).unzip();
    let (mut ar, mut ai) = (vec![0.0; m], vec![0.0; m]);
    for k in 0..n {
        ar[k] = re[k] * cr[k] - im[k] * ci[k];
        ai[k] = re[k] * ci[k] + im[k] * cr[k];
    }
    let (mut br, mut bi) = (vec![0.0; m], vec![0.0; m]);
    br[0] = cr[0];
    bi[0] = -ci[0];
    for k in 1..n {
        br[k] = cr[k];
        bi[k] = -ci[k];
        br[m - k] = cr[k];
        bi[m - k] = -ci[k];
    }
    radix2(&mut ar, &mut ai, false);
    radix2(&mut br, &mut bi, false);
    for k in 0..m {
        let (x, y) = (ar[k] * br[k] - ai[k] * bi[k], ar[k] * bi[k] + ai[k] * br[k]);
        ar[k] = x;
        ai[k] = y;
    }
    radix2(&mut ar, &mut ai, true);
    let inv_m = 1.0 / m as f64;
    for k in 0..n {
        let (x, y) = (ar[k] * inv_m, ai[k] * inv_m);
        re[k] = x * cr[k] - y * ci[k];
        im[k] = x * ci[k] + y * cr[k];
    }
}

/// In-place DFT of any length. `inverse = true` gives `numpy.fft.ifft` (divided by the length).
pub fn fft(re: &mut [f64], im: &mut [f64], inverse: bool) {
    assert_eq!(re.len(), im.len(), "fft: real and imaginary parts differ in length");
    let n = re.len();
    if n <= 1 {
        return;
    }
    if n.is_power_of_two() {
        radix2(re, im, inverse);
    } else {
        bluestein(re, im, inverse);
    }
    if inverse {
        let s = 1.0 / n as f64;
        for v in re.iter_mut().chain(im.iter_mut()) {
            *v *= s;
        }
    }
}

/// `numpy.fft.fftfreq(n, d)`: sample frequencies (cycles per unit) in FFT order.
pub fn fftfreq(n: usize, d: f64) -> Vec<f64> {
    let nf = n as f64 * d;
    (0..n).map(|q| {
        let k = if q < n.div_ceil(2) { q as f64 } else { q as f64 - n as f64 };
        k / nf
    }).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn naive(re: &[f64], im: &[f64], inverse: bool) -> (Vec<f64>, Vec<f64>) {
        let n = re.len();
        let sign = if inverse { 1.0 } else { -1.0 };
        let mut out = (vec![0.0; n], vec![0.0; n]);
        for q in 0..n {
            for k in 0..n {
                let a = sign * 2.0 * PI * ((q * k) % n) as f64 / n as f64;
                out.0[q] += re[k] * a.cos() - im[k] * a.sin();
                out.1[q] += re[k] * a.sin() + im[k] * a.cos();
            }
            if inverse {
                out.0[q] /= n as f64;
                out.1[q] /= n as f64;
            }
        }
        out
    }

    #[test]
    fn matches_the_naive_dft_for_all_lengths() {
        let mut rng = crate::rng::Rng::new(7);
        for n in [1usize, 2, 3, 5, 8, 12, 17, 64, 100, 127] {
            let re: Vec<f64> = (0..n).map(|_| rng.standard_normal()).collect();
            let im: Vec<f64> = (0..n).map(|_| rng.standard_normal()).collect();
            for inverse in [false, true] {
                let (er, ei) = naive(&re, &im, inverse);
                let (mut r, mut i) = (re.clone(), im.clone());
                fft(&mut r, &mut i, inverse);
                for q in 0..n {
                    assert!((r[q] - er[q]).abs() < 1e-11 && (i[q] - ei[q]).abs() < 1e-11, "n={n} q={q}");
                }
            }
        }
    }

    #[test]
    fn fftfreq_matches_numpy() {
        assert_eq!(fftfreq(5, 0.5), vec![0.0, 0.4, 0.8, -0.8, -0.4]);
        assert_eq!(fftfreq(4, 1.0), vec![0.0, 0.25, -0.5, -0.25]);
    }
}
