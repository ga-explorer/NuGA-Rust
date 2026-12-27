//! Affine maps, homographies and pinhole cameras of PGA (port of `geometry/projective_maps.py`).
use super::pga::PGaGeometricSpace;
use crate::calculus::spaces::SubspaceTangent;
use crate::error::{value_err, Result};
use crate::mat::{self, Mat, Vector};
use crate::outermorphisms::{Mappable, Outermorphism};
use crate::{Similitude, Space, Subspace};

/// The parts of a camera `(u, 1) ∝ K (R x + t)`.
#[derive(Debug, Clone)]
pub struct CameraParameters {
    /// The upper triangular matrix K, with a positive diagonal and the last number 1.
    pub calibration: Mat,
    /// The orthogonal matrix R. Its determinant is 1 for a camera of the three-dimensional space.
    pub rotation: Mat,
    /// The vector t.
    pub translation: Vector,
}

/// A flat with or without rates: a [`Subspace`] or a [`SubspaceTangent`].
pub trait Flat: Mappable + Clone {
    #[doc(hidden)]
    fn dual(&self) -> Result<Self>;
    #[doc(hidden)]
    fn undual(&self) -> Result<Self>;
    #[doc(hidden)]
    fn blade(&self) -> &Subspace;
    #[doc(hidden)]
    fn zero(space: &Space, count: usize) -> Result<Self>;
    #[doc(hidden)]
    fn directions(&self) -> usize;
}
impl Flat for Subspace {
    fn dual(&self) -> Result<Self> {
        self.hodge_dual(1.0)
    }
    fn undual(&self) -> Result<Self> {
        self.hodge_undual(1.0)
    }
    fn blade(&self) -> &Subspace {
        self
    }
    fn zero(space: &Space, _: usize) -> Result<Self> {
        space.scalar_zero()
    }
    fn directions(&self) -> usize {
        0
    }
}
impl Flat for SubspaceTangent {
    fn dual(&self) -> Result<Self> {
        self.hodge_dual()
    }
    fn undual(&self) -> Result<Self> {
        self.hodge_undual()
    }
    fn blade(&self) -> &Subspace {
        self.value()
    }
    fn zero(space: &Space, count: usize) -> Result<Self> {
        Ok(Self::constant(&space.scalar_zero()?, count))
    }
    fn directions(&self) -> usize {
        self.count()
    }
}

/// A map of points between two Euclidean spaces that takes flats to flats, such as an affine map or a camera.
///
/// The matrix A maps the homogeneous coordinates (x, 1) of a point. A rigid motion is also a motor, which is the better choice for it.
/// Affine maps, homographies and cameras are not versors, so they are outermorphisms here. The methods of [`PGaGeometricSpace`] create them.
///
/// PGA has two forms of a flat. In the main form the vectors are planes, and [`map_flat`](Self::map_flat) maps the blades of `point`, `line`,
/// `hyper_plane` and `flat`. In the dual form the vectors are points, and [`map_dual_flat`](Self::map_dual_flat) maps the blades of
/// `dual_point`, `dual_line`, `dual_hyper_plane` and `dual_flat`. Both keep the join of flats. The weight of an image point is multiplied by its
/// homogeneous coordinate, which is the depth for a camera.
///
/// ```
/// use nuga::{geometry::PGaGeometricSpace, mat::from_row_slice};
/// let space = PGaGeometricSpace::create(3)?;
/// let k = from_row_slice(3, 3, &[800.0, 0.0, 320.0, 0.0, 800.0, 240.0, 0.0, 0.0, 1.0]);
/// let camera = space.pinhole_camera(&k, None, Some(&[0.0, 0.0, 4.0]), None)?;
/// let image = camera.map_flat(&space.point(&[0.5, -0.25, 1.0], 1.0)?)?;
/// let u = camera.output_space().decode_point(&image)?;
/// assert!((u[0] - 400.0).abs() < 1e-10 && (u[1] - 200.0).abs() < 1e-10);
/// # Ok::<(), nuga::NugaError>(())
/// ```
#[derive(Clone)]
pub struct PGaProjectiveMap {
    input_space: PGaGeometricSpace,
    output_space: PGaGeometricSpace,
    outermorphism: Outermorphism,
}
impl std::fmt::Debug for PGaProjectiveMap {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "PGaProjectiveMap({} -> {})", self.matrix().ncols() - 1, self.matrix().nrows() - 1)
    }
}
impl PGaProjectiveMap {
    pub fn new(input_space: &PGaGeometricSpace, output_space: &PGaGeometricSpace, matrix: &Mat) -> Result<Self> {
        let outermorphism = Outermorphism::from_matrix(&input_space.galilean_space_base, matrix, Some(&output_space.galilean_space_base))?;
        Ok(Self { input_space: input_space.clone(), output_space: output_space.clone(), outermorphism })
    }
    pub fn input_space(&self) -> &PGaGeometricSpace {
        &self.input_space
    }
    pub fn output_space(&self) -> &PGaGeometricSpace {
        &self.output_space
    }
    /// The map of the dual form, whose vectors are homogeneous points.
    pub fn outermorphism(&self) -> &Outermorphism {
        &self.outermorphism
    }
    /// The matrix A.
    pub fn matrix(&self) -> &Mat {
        self.outermorphism.matrix()
    }
    /// True if finite points have finite images.
    pub fn is_affine(&self) -> bool {
        let a = self.matrix();
        let (m, n) = (a.nrows() - 1, a.ncols() - 1);
        (0..n).all(|j| a[(m, j)] == 0.0) && a[(m, n)] != 0.0
    }

    // --------------------------------------------------------------------------------------------------------- points

    fn homogeneous_images(&self, points: &Mat) -> Result<Mat> {
        let n = self.matrix().ncols() - 1;
        if points.nrows() != n {
            return value_err(format!("expected columns of {n} numbers"));
        }
        let mut h = self.matrix().columns(0, n) * points;
        h.column_iter_mut().for_each(|mut c| c += self.matrix().column(n));
        Ok(h)
    }
    /// The images of points, which are the columns of a matrix.
    pub fn map_points(&self, points: &Mat) -> Result<Mat> {
        let h = self.homogeneous_images(points)?;
        let (q, zero) = (h.nrows() - 1, self.input_space.tolerances().zero);
        if h.column_iter().any(|c| c[q].abs() <= zero * c.norm()) {
            return value_err("the image of a point lies at infinity");
        }
        Ok(Mat::from_fn(q, h.ncols(), |i, j| h[(i, j)] / h[(q, j)]))
    }
    /// The image of one point.
    pub fn map_point(&self, point: &[f64]) -> Result<Vector> {
        Ok(self.map_points(&Mat::from_column_slice(point.len(), 1, point))?.column(0).into_owned())
    }
    /// The last homogeneous coordinate of the image of each point. A camera sees a point if its depth is positive.
    pub fn depths(&self, points: &Mat) -> Result<Vector> {
        let h = self.homogeneous_images(points)?;
        Ok(h.row(h.nrows() - 1).transpose())
    }

    // ---------------------------------------------------------------------------------------------------------- flats

    /// The image of a point, line or other flat in the main form, where vectors are planes. The flat can have rates.
    pub fn map_flat<F: Flat>(&self, flat: &F) -> Result<F> {
        let image = self.outermorphism.map(&flat.dual()?)?;
        if image.blade().is_zero() { F::zero(&self.output_space.galilean_space_base, flat.directions()) } else { image.undual() }
    }
    /// The image of a flat in the dual form, where vectors are points.
    pub fn map_dual_flat<F: Flat>(&self, dual_flat: &F) -> Result<F> {
        self.outermorphism.map(dual_flat)
    }
    /// All points whose image lies in a flat, in the main form: the line of sight of an image point, or the plane of an image line.
    pub fn pull_back_flat<F: Flat>(&self, flat: &F) -> Result<F> {
        self.outermorphism.transpose()?.map(flat)
    }
    /// All points whose image lies in a flat, in the dual form.
    pub fn pull_back_dual_flat<F: Flat>(&self, dual_flat: &F) -> Result<F> {
        let image = self.outermorphism.transpose()?.map(&dual_flat.undual()?)?;
        if image.blade().is_zero() { F::zero(&self.input_space.galilean_space_base, dual_flat.directions()) } else { image.dual() }
    }
    /// The centre of a camera, which is the only point without an image.
    pub fn center(&self) -> Result<Vector> {
        let kernel = self.outermorphism.kernel()?;
        if kernel.subspace_dimensions() != 1 {
            return value_err("Only a camera has a centre.");
        }
        let c = kernel.basis_matrix();
        let n = c.nrows() - 1;
        if c[n].abs() <= self.input_space.tolerances().zero {
            return value_err("The centre lies at infinity, so this is a parallel projection.");
        }
        Ok(Vector::from_fn(n, |i, _| c[i] / c[n]))
    }

    // ---------------------------------------------------------------------------------------------------------- parts

    /// The matrix L of an affine map `x ↦ L x + t`, as a map between the Euclidean spaces.
    ///
    /// Its stretches, polar decomposition and pseudoinverse exist, but not those of the whole map, because the metric of PGA is degenerate.
    pub fn linear_part(&self) -> Result<Outermorphism> {
        if !self.is_affine() {
            return value_err("Only an affine map has a linear part.");
        }
        let a = self.matrix();
        let (m, n) = (a.nrows() - 1, a.ncols() - 1);
        let linear = a.view((0, 0), (m, n)) / a[(m, n)];
        Outermorphism::from_matrix(&self.input_space.euclidean_space_base, &linear, Some(&self.output_space.euclidean_space_base))
    }
    /// The calibration K, the rotation R and the translation t of a camera, for example of a fitted one.
    pub fn camera_parameters(&self) -> Result<CameraParameters> {
        let mut p = self.matrix().clone();
        let n = p.nrows();
        if p.ncols() != n + 1 {
            return value_err("Only a camera has a calibration.");
        }
        p /= p.norm();
        if n % 2 == 1 && mat::det(&mat::col_range(&p, 0, n)) < 0.0 {
            p.neg_mut();
        }
        // The factorization M = K R comes from the QR factorization of the matrix with the opposite order of rows and columns.
        let (q, r) = mat::qr(&Mat::from_fn(n, n, |i, j| p[(n - 1 - j, i)]));
        let sign = |i: usize| if r[(n - 1 - i, n - 1 - i)] < 0.0 { -1.0 } else { 1.0 };
        let k = Mat::from_fn(n, n, |i, j| if i <= j { r[(n - 1 - j, n - 1 - i)] * sign(j) } else { 0.0 });
        let rotation = Mat::from_fn(n, n, |i, j| q[(j, n - 1 - i)] * sign(i));
        let least = (0..n).map(|i| k[(i, i)]).fold(f64::INFINITY, f64::min);
        if least <= self.input_space.tolerances().rank * mat::max_abs(&k) {
            return value_err("This camera is a parallel projection, which has no calibration matrix.");
        }
        let translation = mat::solve_vec(&k, &p.column(n).into_owned())?;
        Ok(CameraParameters { calibration: &k / k[(n - 1, n - 1)], rotation, translation })
    }
    /// The versor with the same effect on points, or None if the map is not a rigid motion or reflection.
    pub fn try_to_motor(&self) -> Result<Option<Similitude>> {
        let a = self.matrix();
        if !self.is_affine() || !a.is_square() {
            return Ok(None);
        }
        let linear = self.linear_part()?;
        if !linear.is_isometry() {
            return Ok(None);
        }
        let n = a.nrows() - 1;
        let t: Vec<f64> = (0..n).map(|i| a[(i, n)] / a[(n, n)]).collect();
        Ok(Some(self.output_space.translation(&t)?.compose(&self.output_space.euclidean_rotation(linear.matrix())?)?))
    }
    /// The affine map between this one at `t = 0` and another one at `t = 1`. See [`Outermorphism::interpolate`].
    pub fn interpolate(&self, other: &Self, t: f64) -> Result<Self> {
        if !(self.is_affine() && other.is_affine()) {
            return value_err("Only affine maps can be interpolated, because the matrix of a homography has no fixed factor.");
        }
        let normalized = |m: &Self| {
            let a = m.matrix();
            let last = a[(a.nrows() - 1, a.ncols() - 1)];
            Outermorphism::from_matrix(&m.input_space.galilean_space_base, &(a / last), Some(&m.output_space.galilean_space_base))
        };
        let mut a = normalized(self)?.interpolate(&normalized(other)?, t)?.matrix().clone();
        let (m, n) = (a.nrows() - 1, a.ncols() - 1);
        a.row_mut(m).fill(0.0);
        a[(m, n)] = 1.0;
        Self::new(&self.input_space, &self.output_space, &a)
    }

    // ----------------------------------------------------------------------------------------------------- operations

    /// The map "first `first`, then this one".
    pub fn compose(&self, first: &Self) -> Result<Self> {
        if first.matrix().nrows() != self.matrix().ncols() {
            return value_err("The output space of the first map must be the input space of the second one.");
        }
        Self::new(&first.input_space, &self.output_space, &(self.matrix() * first.matrix()))
    }
    /// The inverse map, or an error if there is none.
    pub fn inverse(&self) -> Result<Self> {
        Self::new(&self.output_space, &self.input_space, self.outermorphism.inverse()?.matrix())
    }
}

/// The matrix `[[L, t], [0, 1]]`.
fn affine_matrix(n: usize, linear: Option<&Mat>, translation: Option<&[f64]>, rows: Option<usize>) -> Result<Mat> {
    let one = mat::eye(n);
    let a = linear.unwrap_or(&one);
    let m = a.nrows();
    if a.ncols() != n || rows.is_some_and(|r| r != m) {
        return value_err("The linear part must have one column for each input dimension and one row for each output dimension.");
    }
    if translation.is_some_and(|t| t.len() != m) {
        return value_err(format!("The translation must have {m} coordinates."));
    }
    let mut result = Mat::zeros(m + 1, n + 1);
    result.view_mut((0, 0), (m, n)).copy_from(a);
    for (i, x) in translation.unwrap_or(&[]).iter().enumerate() {
        result[(i, n)] = *x;
    }
    result[(m, n)] = 1.0;
    Ok(result)
}

/// Affine maps, homographies and cameras.
impl PGaGeometricSpace {
    fn n(&self) -> usize {
        self.euclidean_space_base.dimensions()
    }
    /// The map `x ↦ L x + t`. L need not be invertible or square. Without L or t, it is the identity or 0.
    pub fn affine_map(&self, linear: Option<&Mat>, translation: Option<&[f64]>, output_space: Option<&Self>) -> Result<PGaProjectiveMap> {
        let matrix = affine_matrix(self.n(), linear, translation, output_space.map(|s| s.n()))?;
        PGaProjectiveMap::new(self, &self.or_of_dimensions(output_space, matrix.nrows() - 1)?, &matrix)
    }
    /// The map of a versor. With it, a motor can be combined with a camera or an affine map.
    pub fn motor_map(&self, motor: &Similitude) -> Result<PGaProjectiveMap> {
        let motion = self.decode_motion(motor)?;
        self.affine_map(Some(&motion.rotation), Some(motion.translation.as_slice()), None)
    }
    /// The map `(x, 1) ↦ H (x, 1)` of homogeneous coordinates, for an invertible matrix H.
    pub fn homography(&self, matrix: &Mat, output_space: Option<&Self>) -> Result<PGaProjectiveMap> {
        let result = PGaProjectiveMap::new(self, output_space.unwrap_or(self), matrix)?;
        if !result.outermorphism.is_invertible() {
            return value_err("The matrix of a homography must be invertible.");
        }
        Ok(result)
    }
    /// The camera `(u, 1) ∝ K (R x + t)`, which maps to a space with one dimension less.
    ///
    /// R and t take the coordinates of the world to those of the camera, which looks along its last axis. K is the calibration matrix.
    pub fn pinhole_camera(
        &self, calibration: &Mat, rotation: Option<&Mat>, translation: Option<&[f64]>, image_space: Option<&Self>,
    ) -> Result<PGaProjectiveMap> {
        let n = self.n();
        if n < 2 || calibration.shape() != (n, n) {
            return value_err(format!("The calibration matrix must have the size {n}×{n}."));
        }
        let matrix = calibration * affine_matrix(n, rotation, translation, Some(n))?.rows(0, n);
        let result = PGaProjectiveMap::new(self, &self.or_of_dimensions(image_space, n - 1)?, &matrix)?;
        if result.outermorphism.rank() < n {
            return value_err("The calibration and the rotation must be invertible.");
        }
        Ok(result)
    }
    fn or_of_dimensions(&self, space: Option<&Self>, n: usize) -> Result<Self> {
        match space {
            Some(space) => Ok(space.clone()),
            None if n == self.n() => Ok(self.clone()),
            None => Self::create(n),
        }
    }
}
