//! Small linear-algebra kernels shared by the symmetry-operator modules (port of `nuga/symmetry/_kernels.py`).
use crate::kernels::fft::fft;
use crate::mat::{self, Mat, Vector};
use nalgebra::{DMatrix, DVector};
use std::f64::consts::PI;

pub type Complex = nalgebra::Complex<f64>;
/// A dense complex matrix, column-major like [`Mat`].
pub type CMat = DMatrix<Complex>;
pub type CVector = DVector<Complex>;

pub const I: Complex = Complex::new(0.0, 1.0);
pub const ONE: Complex = Complex::new(1.0, 0.0);
pub const ZERO: Complex = Complex::new(0.0, 0.0);

/// tr(AᵀB) = Σ AᵢⱼBᵢⱼ, the inner product in which a group average is an orthogonal projection (Theorem 2).
pub fn frobenius_inner(a: &Mat, b: &Mat) -> f64 {
    a.dot(b)
}

/// [A, X] = AX − XA.
pub fn commutator(a: &Mat, x: &Mat) -> Mat {
    a * x - x * a
}

/// C_X = Xᵀ ⊗ I − I ⊗ X, whose null space is {vec(A) : AX = XA} for the column-major vec(A).
pub fn commutation_constraint(x: &Mat) -> Mat {
    let eye = mat::eye(x.nrows());
    x.transpose().kronecker(&eye) - eye.kronecker(x)
}

/// Orthonormal null-space basis (as columns) of a symmetric positive semidefinite matrix.
pub fn null_space_of_symmetric_psd(m: &Mat, relative_tolerance: f64) -> Mat {
    let (values, vectors) = mat::eigh(m);
    let scale = values.iter().fold(1.0f64, |a, x| a.max(x.abs()));
    mat::cols(&vectors, &(0..values.len()).filter(|&i| values[i].abs() <= relative_tolerance * scale).collect::<Vec<_>>())
}

pub fn to_complex(m: &Mat) -> CMat {
    m.map(|x| Complex::new(x, 0.0))
}
pub fn real_part(m: &CMat) -> Mat {
    m.map(|z| z.re)
}
pub fn imaginary_part(m: &CMat) -> Mat {
    m.map(|z| z.im)
}

/// The block matrix [[A, B], [C, D]].
pub fn block(a: &Mat, b: &Mat, c: &Mat, d: &Mat) -> Mat {
    let (r, s) = a.shape();
    let mut m = Mat::zeros(r + c.nrows(), s + b.ncols());
    m.view_mut((0, 0), (r, s)).copy_from(a);
    m.view_mut((0, s), b.shape()).copy_from(b);
    m.view_mut((r, 0), c.shape()).copy_from(c);
    m.view_mut((r, s), d.shape()).copy_from(d);
    m
}

/// The real matrix [[Re M, −Im M], [Im M, Re M]] acting on (Re u, Im u).
pub fn realify(m: &CMat) -> Mat {
    let (re, im) = (real_part(m), imaginary_part(m));
    block(&re, &-&im, &im, &re)
}

/// Inverse of [`realify`].
pub fn unrealify(m: &Mat) -> CMat {
    let (r, c) = (m.nrows() / 2, m.ncols() / 2);
    CMat::from_fn(r, c, |i, j| Complex::new(m[(i, j)], m[(r + i, j)]))
}

/// Number of singular values above `relative_tolerance · max(1, σ₁)`.
pub fn complex_rank(m: &CMat, relative_tolerance: f64) -> usize {
    // every singular value of M appears twice in its realification
    let s = mat::singular_values(&realify(m));
    let limit = relative_tolerance * s.first().copied().unwrap_or(0.0).max(1.0);
    s.iter().filter(|&&x| x > limit).count() / 2
}

/// Σ aᵢbᵢ, without conjugation (Theorems 6(d) and 10).
pub fn bilinear_dot(a: &CVector, b: &CVector) -> Complex {
    a.iter().zip(b.iter()).map(|(x, y)| x * y).sum()
}

/// exp(2πj·e/order) with the integer exponent reduced modulo `order` first.
pub fn unit_root(order: usize, exponent: i64) -> Complex {
    let e = exponent.rem_euclid(order as i64);
    let (s, c) = (2.0 * PI * e as f64 / order as f64).sin_cos();
    Complex::new(c, s)
}

/// The columns transformed by `numpy.fft.fft` (or `ifft`), with the factor 1/T of the inverse only.
pub fn fft_columns(x: &CMat, inverse: bool) -> CMat {
    let mut out = x.clone();
    for mut column in out.column_iter_mut() {
        let mut re: Vec<f64> = column.iter().map(|z| z.re).collect();
        let mut im: Vec<f64> = column.iter().map(|z| z.im).collect();
        fft(&mut re, &mut im, inverse);
        for (z, (&a, &b)) in column.iter_mut().zip(re.iter().zip(&im)) {
            *z = Complex::new(a, b);
        }
    }
    out
}
pub fn fft_vector(x: &CVector, inverse: bool) -> CVector {
    let m = fft_columns(&CMat::from_column_slice(x.len(), 1, x.as_slice()), inverse);
    m.column(0).into_owned()
}

/// (Re z, Im z) of a phasor vector.
pub fn to_realified(z: &CVector) -> Vector {
    Vector::from_iterator(2 * z.len(), z.iter().map(|c| c.re).chain(z.iter().map(|c| c.im)))
}

/// A matrix with standard normal entries.
pub fn standard_normal(rng: &mut crate::rng::Rng, rows: usize, cols: usize) -> Mat {
    Mat::from_fn(rows, cols, |_, _| rng.standard_normal())
}
