//! Port of `outermorphisms/outermorphism.py`.
use std::collections::HashMap;
use std::fmt;
use std::sync::{Arc, OnceLock};

use super::{BoostAndRotation, OuterDerivation, OutermorphismKind, OutermorphismSvd, PolarDecomposition};
use crate::algebra::basis::Blade;
use crate::algebra::convert::check_metric;
use crate::algebra::{self, GeometricAlgebra, Multivector, MultivectorMap};
use crate::calculus::spaces::matrix_functions::adjugate_and_determinant;
use crate::calculus::spaces::{BivectorTangent, SubspaceTangent, VectorTangent};
use crate::error::{runtime_err, value_err, Result};
use crate::kernels::accuracy::compensated_dot;
use crate::kernels::determinants::{frexp, ldexp, DeterminantData};
use crate::kernels::linalg::{eigenvalues, random_orthogonal_matrix};
use crate::kernels::utils::column_norms;
use crate::mat::{self, Lu, Mat, Svd, Vector};
use crate::rng::Rng;
use crate::spaces::factories::Eigenspace;
use crate::spaces::Family;
use crate::subspaces::{determinant_data, orthonormalize_image};
use crate::{Bivector, Similitude, Space, Subspace};

pub(super) const MAX_COMPOUND_ENTRIES: f64 = 4e6;

/// Whether two spaces, possibly of different families, have the same dimension and metric matrix.
pub(crate) fn same_metric(a: &Space, b: &Space) -> bool {
    if a.ptr_eq(b) {
        return true;
    }
    if a.dimensions() != b.dimensions() || a.is_grassmann() || b.is_grassmann() {
        return false;
    }
    let (m, k) = (a.metric_matrix(), b.metric_matrix());
    mat::max_abs(&(m - k)) <= a.tolerances().equivalence * mat::max_abs(m).max(mat::max_abs(k))
}
pub(crate) fn require_same_metric(input: &Space, output: Option<&Space>) -> Result<()> {
    match output {
        Some(output) if !same_metric(input, output) => value_err("The two spaces need the same dimension and the same metric matrix."),
        _ => Ok(()),
    }
}

/// The orthonormal basis and the weight of `weight · a_1 ∧ … ∧ a_k`, or None if it counts as zero.
///
/// The exact result does not depend on the order of the rows. With the largest rows first, the factorization stays accurate if the rows
/// have very different sizes.
fn sorted_image(mapped: &Mat, weight: f64, floor: f64) -> Option<(Mat, f64)> {
    let sizes: Vec<f64> = mapped.row_iter().map(|r| r.amax()).collect();
    let mut order: Vec<usize> = (0..sizes.len()).collect();
    order.sort_by(|i, j| sizes[*j].total_cmp(&sizes[*i]));
    let sorted = Mat::from_fn(mapped.nrows(), mapped.ncols(), |i, j| mapped[(order[i], j)]);
    let (q, w) = orthonormalize_image(&sorted, weight, floor)?;
    let mut back = Mat::zeros(q.nrows(), q.ncols());
    for (i, &k) in order.iter().enumerate() {
        back.set_row(k, &q.row(i));
    }
    Some((back, w))
}
/// The columns in the order of a factorization with column pivoting. A column is negated if this keeps the orientation.
fn pivoted_columns(a: &Mat) -> Mat {
    let mut a = a.clone();
    let mut rest = &a / mat::max_abs(&a);
    for i in 0..a.ncols() {
        let mut j = i;
        for c in i + 1..a.ncols() {
            if rest.column(c).norm() > rest.column(j).norm() {
                j = c;
            }
        }
        if j != i {
            rest.swap_columns(i, j);
            a.swap_columns(i, j);
            a.column_mut(j).neg_mut();
        }
        let size = rest.column(i).norm();
        if size > 0.0 {
            let u = rest.column(i) / size;
            let along = u.transpose() * &rest;
            rest -= u * along;
        }
    }
    a
}
/// The blade `weight · (A q_1) ∧ … ∧ (A q_k)` of `space` for orthonormal columns q. Lengths up to `floor` count as zero.
fn blade_image(space: &Space, matrix: &Mat, basis: &Mat, weight: f64, floor: f64) -> Result<Subspace> {
    let k = basis.ncols();
    if k == 0 {
        return space.scalar(weight);
    }
    if k > matrix.nrows() {
        return space.scalar_zero();
    }
    let (mut mapped, mut weight) = (None, weight);
    if floor == 0.0 && k > 1 {
        let sizes: Vec<f64> = matrix.column_iter().map(|c| c.amax()).collect();
        let (least, most) = sizes.iter().fold((f64::INFINITY, 0.0f64), |(l, m), s| (l.min(*s), m.max(*s)));
        if 0.0 < 100.0 * least && 100.0 * least < most {
            // The columns of A have very different sizes, so the vectors A q can be nearly parallel to the largest one. A second basis
            // of the blade with the sizes in it keeps the small ones. Powers of 2 are exact.
            let exponents: Vec<i32> = sizes.iter().map(|s| frexp(*s).1).collect();
            let scaled = Mat::from_fn(basis.nrows(), k, |i, j| ldexp(basis[(i, j)], exponents[i]));
            if let Some((q, w)) = sorted_image(&pivoted_columns(&scaled), weight, 0.0).filter(|(_, w)| w.is_finite() && *w != 0.0) {
                mapped = Some(Mat::from_fn(matrix.nrows(), matrix.ncols(), |i, j| ldexp(matrix[(i, j)], -exponents[j])) * q);
                weight = w;
            }
        }
    }
    let mapped = mapped.unwrap_or_else(|| matrix * basis);
    if !mat::all_finite(&mapped) {
        return value_err("The image of the blade is not finite.");
    }
    match sorted_image(&mapped, weight, floor) {
        None => space.scalar_zero(),
        Some((q, w)) if w.is_finite() => space.subspace(&q, w, true),
        Some(_) => space.subspace(&mapped, weight, false),
    }
}
/// `(B, r, c)` with `a = 2^r B 2^c` for the integers r of the rows and c of the columns, so that B has entries up to 1.
fn equilibrated(a: &Mat) -> (Mat, Vec<i32>, Vec<i32>) {
    let r: Vec<i32> = a.row_iter().map(|x| frexp(x.amax()).1).collect();
    let b = Mat::from_fn(a.nrows(), a.ncols(), |i, j| ldexp(a[(i, j)], -r[i]));
    let c: Vec<i32> = b.column_iter().map(|x| frexp(x.amax()).1).collect();
    (Mat::from_fn(a.nrows(), a.ncols(), |i, j| ldexp(b[(i, j)], -c[j])), r, c)
}
fn skew(x: &Mat) -> Mat {
    (x - x.transpose()) * 0.5
}
/// `(T, T⁻¹)` for coordinates in which the metric is diagonal with first the entries 1, then −1, then 0.
fn canonical_coordinates(space: &Space) -> (Mat, Mat) {
    let one = mat::eye(space.dimensions());
    if space.family() == Family::Euclidean {
        return (one.clone(), one);
    }
    let canonical = space.base_metric_space().unwrap_or_else(|| space.clone());
    let (to, back) = (space.map_column_vectors_to_base_space(&one), space.map_column_vectors_from_base_space(&one));
    let place = |i: &usize| {
        let eta = canonical.metric_matrix()[(*i, *i)];
        if eta > 0.0 { 0 } else if eta < 0.0 { 1 } else { 2 }
    };
    let mut order: Vec<usize> = (0..space.dimensions()).collect();
    order.sort_by_key(place);
    (Mat::from_fn(one.nrows(), one.ncols(), |i, j| to[(order[i], j)]), mat::cols(&back, &order))
}
/// `(T, T⁻¹)` for coordinates in which the metric is the identity.
pub(crate) fn orthonormal_coordinates(space: &Space) -> Result<(Mat, Mat)> {
    if !space.is_positive_definite() {
        return value_err("This needs positive definite metrics in both spaces. In PGA it exists for the linear part of an affine map.");
    }
    Ok(canonical_coordinates(space))
}
/// A matrix with the given matrices as blocks on the diagonal.
fn blocks<'a>(matrices: impl Iterator<Item = &'a Mat> + Clone) -> Mat {
    let (rows, columns) = matrices.clone().fold((0, 0), |(r, c), a| (r + a.nrows(), c + a.ncols()));
    let (mut result, mut r, mut c) = (Mat::zeros(rows, columns), 0, 0);
    for a in matrices {
        result.view_mut((r, c), a.shape()).copy_from(a);
        (r, c) = (r + a.nrows(), c + a.ncols());
    }
    result
}
/// The sets of k indices below `size`, in the order of ascending bit masks.
pub(super) fn index_sets(size: usize, k: usize) -> Vec<Vec<usize>> {
    if k > size {
        return vec![];
    }
    let (mut result, mut c) = (vec![], (0..k).collect::<Vec<_>>());
    loop {
        result.push(c.clone());
        // The first index that can grow. The ones before it start again.
        let Some(p) = (0..k).find(|&p| c[p] + 1 < if p + 1 < k { c[p + 1] } else { size }) else { return result };
        c[p] += 1;
        (0..p).for_each(|i| c[i] = i);
    }
}
pub(super) fn binomial(n: usize, k: usize) -> f64 {
    if k > n { 0.0 } else { (0..k.min(n - k)).fold(1.0, |b, i| b * (n - i) as f64 / (i + 1) as f64) }
}
/// The power of a square matrix by repeated squaring.
fn matrix_power(a: &Mat, mut exponent: u64) -> Mat {
    let (mut result, mut base) = (mat::eye(a.nrows()), a.clone());
    while exponent > 0 {
        if exponent & 1 == 1 {
            result = &result * &base;
        }
        exponent >>= 1;
        if exponent > 0 {
            base = &base * &base;
        }
    }
    result
}

struct Inner {
    input: Space,
    output: Space,
    matrix: Mat,
    inverse: Option<Mat>,
    svd: OnceLock<Svd>,
    rank: OnceLock<usize>,
    is_isometry: OnceLock<bool>,
    similarity_factor: OnceLock<Option<f64>>,
    determinant: OnceLock<DeterminantData>,
    metric_svd: OnceLock<Arc<OutermorphismSvd>>,
    factors: OnceLock<(Lu, Vec<i32>, Vec<i32>)>,
}

/// The extension `f(a ∧ b) = f(a) ∧ f(b)` of the linear map `x ↦ A x` from an input space to an output space.
///
/// [`matrix`](Self::matrix) is the m×n matrix A, where m is the dimension of the output space and n the one of the input space. The object
/// cannot be changed, and a clone shares its data. [`map`](Self::map) maps every kind of object, and `g.compose(&f)` is the map "first f,
/// then g".
///
/// A blade whose image has a smaller dimension maps to the zero blade. If A has full column rank, no blade maps to zero.
///
/// A map from a space to itself is an operator. Methods such as [`trace`](Self::trace), [`power`](Self::power) and [`log`](Self::log) exist
/// only for operators, and return an error for other maps.
///
/// ```
/// use nuga::{mat::from_row_slice, Outermorphism, Space};
/// // A projection of the three-dimensional space on a plane, with different scales
/// let f = Outermorphism::from_matrix(&Space::euclidean(3)?, &from_row_slice(2, 3, &[2.0, 0.0, 0.0, 0.0, 3.0, 0.0]), Some(&Space::euclidean(2)?))?;
/// let area = f.input_space().subspace(&nuga::mat::eye(3).columns(0, 2).into_owned(), 1.0, true)?;
/// assert!((f.map(&area)?.weight() - 6.0).abs() < 1e-14);
/// assert_eq!(f.kernel()?.subspace_dimensions(), 1);
/// # Ok::<(), nuga::NugaError>(())
/// ```
#[derive(Clone)]
pub struct Outermorphism(Arc<Inner>);

impl fmt::Debug for Outermorphism {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let (m, n) = self.matrix().shape();
        write!(f, "Outermorphism({:?}({n}) -> {:?}({m}))", self.0.input.family(), self.0.output.family())
    }
}

/// An object that [`Outermorphism::map`] can map: a vector, a matrix of column vectors, a subspace, a bivector, a multivector or a tangent.
pub trait Mappable: Sized {
    fn image(&self, f: &Outermorphism) -> Result<Self>;
}
macro_rules! mappable {
    ($($object:ty => $method:ident),* $(,)?) => {
        $(impl Mappable for $object {
            fn image(&self, f: &Outermorphism) -> Result<Self> {
                f.$method(self)
            }
        })*
    };
}
mappable!(
    Vector => map_vector, Mat => map_column_vectors, Subspace => map_subspace, Bivector => map_bivector, Multivector => map_multivector,
    VectorTangent => map_vector_tangent, SubspaceTangent => map_subspace_tangent, BivectorTangent => map_bivector_tangent,
);

impl Outermorphism {
    // ---------------------------------------------------------------------------------------------------- factories

    /// The map with a given matrix.
    ///
    /// `inverse` is the matrix A⁻¹ if it is known. The factories give it for reflections, similitudes and similar maps, so that these count
    /// as invertible however badly their matrix is scaled.
    pub fn new(input_space: &Space, output_space: &Space, matrix: Mat, inverse: Option<Mat>) -> Result<Self> {
        let (m, n) = (output_space.dimensions(), input_space.dimensions());
        if input_space.is_grassmann() || output_space.is_grassmann() {
            return value_err("An outermorphism needs quadratic spaces. Use a Euclidean space instead of a Grassmann space.");
        }
        if matrix.shape() != (m, n) {
            return value_err(format!(
                "The matrix needs the size {m}×{n}, one row for each output dimension and one column for each input dimension."
            ));
        }
        if !mat::all_finite(&matrix) {
            return value_err("The matrix must be finite.");
        }
        if inverse.as_ref().is_some_and(|b| m != n || b.shape() != (n, m)) {
            return value_err("Only a square matrix has an inverse, and the inverse has the same size.");
        }
        Ok(Self(Arc::new(Inner {
            input: input_space.clone(),
            output: output_space.clone(),
            matrix,
            inverse,
            svd: OnceLock::new(),
            rank: OnceLock::new(),
            is_isometry: OnceLock::new(),
            similarity_factor: OnceLock::new(),
            determinant: OnceLock::new(),
            metric_svd: OnceLock::new(),
            factors: OnceLock::new(),
        })))
    }
    /// The same space for both sides if the spaces are equal, so that the map counts as an operator.
    pub(super) fn create(input: &Space, output: Option<&Space>, matrix: Mat, inverse: Option<Mat>) -> Result<Self> {
        let output = output.filter(|o| !(o.family() == input.family() && same_metric(input, o))).unwrap_or(input);
        Self::new(input, output, matrix, inverse)
    }
    /// The operator of a space.
    pub(super) fn operator(space: &Space, matrix: Mat, inverse: Option<Mat>) -> Result<Self> {
        Self::new(space, space, matrix, inverse)
    }
    /// The map with a given matrix. Without `output_space` it maps the space to itself.
    pub fn from_matrix(input_space: &Space, matrix: &Mat, output_space: Option<&Space>) -> Result<Self> {
        Self::create(input_space, output_space, matrix.clone(), None)
    }
    /// The map that takes the basis vector i to `images[i]`.
    pub fn from_images(input_space: &Space, images: &[Vector], output_space: Option<&Space>) -> Result<Self> {
        let m = output_space.unwrap_or(input_space).dimensions();
        if images.iter().any(|v| v.len() != m) {
            return value_err(format!("Each image needs {m} coordinates."));
        }
        Self::create(input_space, output_space, mat::column_stack(images, m), None)
    }
    /// The map that takes the columns of one matrix to those of another one, in the sense of least squares.
    ///
    /// If the input vectors do not span the space, the directions orthogonal to them (Euclidean) map to 0.
    pub fn from_frames(input_space: &Space, input_frame: &Mat, output_frame: &Mat, output_space: Option<&Space>) -> Result<Self> {
        if input_frame.ncols() != output_frame.ncols() {
            return value_err("The two frames need the same number of vectors.");
        }
        Self::create(input_space, output_space, output_frame * mat::pinv_accurate(input_frame, input_space.tolerances().rank), None)
    }
    /// The identity, also between two space families with the same metric matrix.
    pub fn identity(space: &Space, output_space: Option<&Space>) -> Result<Self> {
        Self::scaling(space, 1.0, output_space)
    }
    /// `x ↦ factor · x`. A blade of grade k is multiplied by `factorᵏ`.
    pub fn scaling(space: &Space, factor: f64, output_space: Option<&Space>) -> Result<Self> {
        require_same_metric(space, output_space)?;
        let one = mat::eye(space.dimensions());
        Self::create(space, output_space, &one * factor, (factor != 0.0).then(|| one / factor))
    }
    /// The output coordinate i is the input coordinate `indices[i]`.
    pub fn coordinate_selection(input_space: &Space, indices: &[usize], output_space: &Space) -> Result<Self> {
        let (m, n) = (output_space.dimensions(), input_space.dimensions());
        if indices.len() != m {
            return value_err("Expected one index for each output dimension.");
        }
        if indices.iter().any(|i| *i >= n) {
            return value_err("An index is larger than the number of input dimensions.");
        }
        Self::create(input_space, Some(output_space), Mat::from_fn(m, n, |i, j| (indices[i] == j) as u8 as f64), None)
    }
    /// The input coordinate i becomes the output coordinate `indices[i]`. The other ones are 0.
    pub fn coordinate_embedding(input_space: &Space, indices: &[usize], output_space: &Space) -> Result<Self> {
        let (m, n) = (output_space.dimensions(), input_space.dimensions());
        if indices.len() != n || indices.iter().enumerate().any(|(k, i)| indices[..k].contains(i)) {
            return value_err("Expected a different index for each input dimension.");
        }
        if indices.iter().any(|i| *i >= m) {
            return value_err("An index is larger than the number of output dimensions.");
        }
        Self::create(input_space, Some(output_space), Mat::from_fn(m, n, |i, j| (indices[j] == i) as u8 as f64), None)
    }
    /// The matrix `s·R` of a similitude as an outermorphism.
    pub fn from_similitude(similitude: &Similitude, output_space: Option<&Space>) -> Result<Self> {
        let space = similitude.base_space();
        require_same_metric(space, output_space)?;
        let inverse = if similitude.scaling_factor() == 0.0 { None } else { Some(similitude.get_inverse()?.get_similarity_matrix()?) };
        Self::create(space, output_space, similitude.get_similarity_matrix()?, inverse)
    }
    /// The skew-adjoint operator `x ↦ B·x` of a bivector. See [`OuterDerivation`] for the rotation that it generates.
    pub fn from_bivector(bivector: &Bivector) -> Result<Self> {
        Self::operator(bivector.base_space(), bivector.generator_matrix().clone(), None)
    }
    /// An isometry from a small canonical space whose image is a given subspace.
    ///
    /// The small space has the dimension and the signature of the subspace, and its pseudoscalar maps to a positive multiple of the blade. In a
    /// positive definite subspace the matrix is `Q L⁻ᵀ` for the stored basis Q and the Cholesky factor L of `Qᵀ M Q`.
    pub fn subspace_embedding(subspace: &Subspace) -> Result<Self> {
        let (space, q) = (subspace.base_space(), subspace.basis_matrix());
        let k = q.ncols();
        if k == 0 {
            return value_err("A scalar spans no subspace.");
        }
        let g = q.transpose() * space.get_metric_weighted_column_vectors(q);
        let g = (&g + g.transpose()) * 0.5;
        let zero = space.tolerances().rank * space.metric_entry_scale();
        let (values, vectors) = mat::eigh(&g);
        let (eta, mut basis) = if values[0] > zero {
            (vec![1.0; k], mat::solve(&mat::cholesky(&g)?, &q.transpose())?.transpose())
        } else {
            let sign: Vec<f64> = values.iter().map(|v| if v.abs() <= zero { 0.0 } else { v.signum() }).collect();
            let mut order: Vec<usize> = (0..k).collect();
            order.sort_by_key(|i| if sign[*i] > 0.0 { 0 } else if sign[*i] < 0.0 { 1 } else { 2 });
            let mut turn = mat::cols(&vectors, &order);
            if mat::det(&turn) < 0.0 {
                turn.column_mut(k - 1).neg_mut();
            }
            let units = Vector::from_fn(k, |i, _| if sign[order[i]] == 0.0 { 1.0 } else { 1.0 / values[order[i]].abs().sqrt() });
            (order.iter().map(|i| sign[*i]).collect(), q * mat::scale_cols(&turn, &units))
        };
        if subspace.weight() < 0.0 {
            basis.column_mut(k - 1).neg_mut();
        }
        Self::create(&Space::canonical(&eta)?, Some(space), basis, None)
    }
    /// The map `(x_1, x_2, …) ↦ (f_1(x_1), f_2(x_2), …)`, whose matrix has the matrices of the maps as blocks.
    ///
    /// The spaces must have the metrics of the maps as blocks. Without spaces, all maps must be between Euclidean spaces.
    pub fn direct_sum(maps: &[&Self], input_space: Option<&Space>, output_space: Option<&Space>) -> Result<Self> {
        if maps.is_empty() {
            return value_err("Expected at least one map.");
        }
        let join = |space: Option<&Space>, parts: Vec<&Space>| -> Result<Space> {
            let Some(space) = space else {
                if parts.iter().any(|p| p.family() != Family::Euclidean) {
                    return value_err("The direct sum needs the two spaces if a space is not Euclidean.");
                }
                return Space::euclidean(parts.iter().map(|p| p.dimensions()).sum());
            };
            let expected = blocks(parts.iter().map(|p| p.metric_matrix()));
            let bound = space.tolerances().equivalence * space.metric_entry_scale();
            if expected.shape() != space.metric_matrix().shape() || !(mat::max_abs(&(space.metric_matrix() - expected)) <= bound) {
                return value_err("The metric of the space must consist of the metrics of the maps.");
            }
            Ok(space.clone())
        };
        let input = join(input_space, maps.iter().map(|f| f.input_space()).collect())?;
        let output = join(output_space, maps.iter().map(|f| f.output_space()).collect())?;
        let inverses: Option<Vec<&Mat>> = maps.iter().map(|f| f.0.inverse.as_ref()).collect();
        Self::create(&input, Some(&output), blocks(maps.iter().map(|f| f.matrix())), inverses.map(|i| blocks(i.iter().copied())))
    }
    /// The reflection `x - 2 (x·n)/(n·n) n` in the hyperplane with the normal n.
    pub fn hyperplane_reflection(space: &Space, normal: &[f64], output_space: Option<&Space>) -> Result<Self> {
        Self::subtract_normal(space, normal, 2.0, output_space)
    }
    /// The projection `x - (x·n)/(n·n) n` on the hyperplane with the normal n.
    pub fn hyperplane_projection(space: &Space, normal: &[f64], output_space: Option<&Space>) -> Result<Self> {
        Self::subtract_normal(space, normal, 1.0, output_space)
    }
    fn subtract_normal(space: &Space, normal: &[f64], factor: f64, output_space: Option<&Space>) -> Result<Self> {
        require_same_metric(space, output_space)?;
        if normal.len() != space.dimensions() {
            return value_err(format!("Expected a vector with {} coordinates.", space.dimensions()));
        }
        let size = normal.iter().fold(0.0f64, |s, x| if x.is_nan() { f64::NAN } else { s.max(x.abs()) });
        if !(size > 0.0 && size.is_finite()) || normal.iter().any(|x| !x.is_finite()) {
            return value_err("Normal vector must be non-zero and finite.");
        }
        let e = 1 - frexp(size).1;
        let n = Vector::from_iterator(normal.len(), normal.iter().map(|x| ldexp(*x, e)));
        let m = space.get_metric_weighted_vector(&n);
        let square = compensated_dot(n.as_slice(), m.as_slice());
        if !(square.abs() > space.tolerances().zero * space.metric_entry_scale() * n.norm_squared()) {
            return runtime_err("The normal is a null vector, so it defines no reflection or projection.");
        }
        let a = mat::eye(n.len()) - &n * (m * (factor / square)).transpose();
        let inverse = (factor == 2.0).then(|| a.clone());
        Self::create(space, output_space, a, inverse)
    }
    /// The metric projection P on a subspace that is not null.
    pub fn subspace_projection(subspace: &Subspace, output_space: Option<&Space>) -> Result<Self> {
        Self::of_subspace(subspace, output_space, 1.0, 0.0)
    }
    /// The rejection `1 - P` from a subspace that is not null.
    pub fn subspace_rejection(subspace: &Subspace, output_space: Option<&Space>) -> Result<Self> {
        Self::of_subspace(subspace, output_space, -1.0, 1.0)
    }
    /// The reflection `2 P - 1` in a subspace that is not null. It keeps the vectors of the subspace.
    pub fn subspace_reflection(subspace: &Subspace, output_space: Option<&Space>) -> Result<Self> {
        Self::of_subspace(subspace, output_space, 2.0, -1.0)
    }
    fn of_subspace(subspace: &Subspace, output_space: Option<&Space>, a: f64, b: f64) -> Result<Self> {
        let space = subspace.base_space();
        require_same_metric(space, output_space)?;
        if subspace.is_null() {
            return runtime_err("The subspace is null (its metric is degenerate), so it defines no projection or reflection.");
        }
        let matrix = subspace.get_projection_matrix() * a + mat::eye(space.dimensions()) * b;
        let inverse = (a == 2.0).then(|| matrix.clone());
        Self::create(space, output_space, matrix, inverse)
    }
    /// A random map with given stretches between spaces with positive definite metrics.
    ///
    /// There is one number for each dimension of the smaller space. Two orthonormal frames are drawn, one for each space.
    pub fn random_with_singular_values(rng: &mut Rng, input_space: &Space, singular_values: &[f64], output_space: Option<&Space>) -> Result<Self> {
        let target = output_space.unwrap_or(input_space);
        let k = singular_values.len();
        if k != input_space.dimensions().min(target.dimensions()) || !singular_values.iter().all(|s| *s >= 0.0 && s.is_finite()) {
            return value_err("Expected one non-negative number for each dimension of the smaller space.");
        }
        let (to_in, from_out) = (orthonormal_coordinates(input_space)?.0, orthonormal_coordinates(target)?.1);
        let mut frame = |space: &Space| random_orthogonal_matrix(rng, space.dimensions(), Some(k));
        let (u, v) = (frame(target), frame(input_space));
        let matrix = from_out * mat::scale_cols(&u, &Vector::from_column_slice(singular_values)) * (v.transpose() * to_in);
        Self::create(input_space, output_space, matrix, None)
    }
    /// The mean of invertible maps between the same two spaces.
    ///
    /// It is the map m for which the weighted sum of the logarithms of `m⁻¹ f_i` is 0. For two maps it is [`interpolate`](Self::interpolate) at the
    /// relative weight of the second one. The mean of isometries is an isometry, the one of similitudes is a similitude, and the mean does not
    /// depend on the observer. It is an error if the maps are too far apart. Without `weights` all maps count the same.
    pub fn mean(maps: &[&Self], weights: Option<&[f64]>) -> Result<Self> {
        super::means::mean(maps, weights)
    }
    /// An isometry between two spaces with the same signature, such as the canonical and the Witt layout of CGA.
    ///
    /// It goes through the canonical coordinates of both spaces, so it agrees with [`crate::converters`].
    pub fn change_of_coordinates(input_space: &Space, output_space: &Space) -> Result<Self> {
        if input_space.signature() != output_space.signature() {
            return value_err("The two spaces have different signatures, so there is no isometry between them.");
        }
        let ((to_in, from_in), (to_out, from_out)) = (canonical_coordinates(input_space), canonical_coordinates(output_space));
        Self::create(input_space, Some(output_space), from_out * to_in, Some(from_in * to_out))
    }
    /// From an outermorphism of multivectors whose algebra has the metric of the space.
    pub fn from_multivector_outermorphism(outermorphism: &algebra::Outermorphism, space: &Space) -> Result<Self> {
        let n = space.dimensions();
        if outermorphism.algebra().metric_matrix(Some(n))? != *space.metric_matrix() {
            return value_err("The algebra and the space have different metrics.");
        }
        Self::operator(space, outermorphism.to_matrix(Some(n))?, None)
    }

    // --------------------------------------------------------------------------------------------------- properties

    pub fn input_space(&self) -> &Space {
        &self.0.input
    }
    pub fn output_space(&self) -> &Space {
        &self.0.output
    }
    /// The m×n matrix A.
    pub fn matrix(&self) -> &Mat {
        &self.0.matrix
    }
    /// True if the map goes from a space to itself.
    pub fn is_operator(&self) -> bool {
        self.0.input.ptr_eq(&self.0.output)
    }
    /// The space of an operator.
    fn operator_space(&self) -> Result<&Space> {
        if !self.is_operator() {
            return value_err("This needs an operator, which is a map from a space to itself.");
        }
        Ok(&self.0.input)
    }
    fn size(&self) -> f64 {
        self.0.matrix.norm()
    }
    fn svd(&self) -> &Svd {
        self.0.svd.get_or_init(|| mat::svd_full_accurate(&self.0.matrix))
    }
    /// The number of singular values above the rank tolerance times the largest one.
    pub fn rank(&self) -> usize {
        *self.0.rank.get_or_init(|| {
            if self.0.inverse.is_some() {
                return self.0.matrix.ncols();
            }
            let s = &self.svd().s;
            s.iter().filter(|x| **x > self.0.input.tolerances().rank * s[0]).count()
        })
    }
    /// True if only 0 maps to 0.
    pub fn is_injective(&self) -> bool {
        self.rank() == self.0.matrix.ncols()
    }
    /// True if the images fill the output space.
    pub fn is_surjective(&self) -> bool {
        self.rank() == self.0.matrix.nrows()
    }
    pub fn is_invertible(&self) -> bool {
        self.0.matrix.is_square() && self.is_injective()
    }
    /// The subspace of the input space that maps to 0, with weight 1. It is the scalar 1 if there is none.
    pub fn kernel(&self) -> Result<Subspace> {
        let (n, r) = (self.0.matrix.ncols(), self.rank());
        if r == n {
            return self.0.input.scalar(1.0);
        }
        self.0.input.subspace(&mat::row_range(&self.svd().vt, r, n).transpose(), 1.0, true)
    }
    /// The subspace of all images, with weight 1. It is the scalar 1 for the zero map.
    pub fn image(&self) -> Result<Subspace> {
        match self.rank() {
            0 => self.0.output.scalar(1.0),
            r => self.0.output.subspace(&mat::col_range(&self.svd().u, 0, r), 1.0, true),
        }
    }

    // ---------------------------------------------------------------------------------------------- classification

    /// The number c with `Aᵀ M_out A = c M_in`, or None. With `square` only this number is tested.
    fn similarity(&self, square: Option<f64>) -> Option<f64> {
        let (a, expected) = (self.matrix(), self.0.input.metric_matrix());
        let gram = a.transpose() * self.0.output.get_metric_weighted_column_vectors(a);
        let norms = column_norms(a);
        let size = &norms * norms.transpose() * self.0.output.metric_entry_scale();
        let square = square.unwrap_or_else(|| {
            // Weights that make the rounding errors of all entries equal.
            let (mut total, mut product) = (0.0, 0.0);
            for ((g, e), s) in gram.iter().zip(expected.iter()).zip(size.iter()) {
                if *e != 0.0 && *s > 0.0 {
                    total += (e / s).powi(2);
                    product += (g / s) * (e / s);
                }
            }
            if total > 0.0 { product / total } else { 0.0 }
        });
        let bound = self.0.input.metric_check_tolerance();
        let is_near = |((g, e), s): ((&f64, &f64), &f64)| (g - square * e).abs() <= bound * (square * e).abs().max(*s);
        gram.iter().zip(expected.iter()).zip(size.iter()).all(is_near).then_some(square)
    }
    fn has_same_metric(&self) -> bool {
        same_metric(&self.0.input, &self.0.output)
    }
    /// True if the map keeps all inner products, `Aᵀ M_out A = M_in`. The matrix need not be square.
    pub fn is_isometry(&self) -> bool {
        *self.0.is_isometry.get_or_init(|| self.similarity(Some(1.0)).is_some())
    }
    /// The number s > 0 for which `A / s` keeps all inner products, or None.
    pub fn get_similarity_factor(&self) -> Option<f64> {
        *self.0.similarity_factor.get_or_init(|| self.similarity(None).filter(|c| *c > 0.0).map(f64::sqrt))
    }
    /// True if the map keeps all inner products up to a common positive factor. The spaces can be different.
    pub fn is_similarity(&self) -> bool {
        self.get_similarity_factor().is_some()
    }
    /// True if the map is invertible and both spaces are the same, which means that their metric matrices are equal.
    ///
    /// This is an automorphism of the vector space. [`is_similitude`](Self::is_similitude) and [`is_isometry`](Self::is_isometry) also test the
    /// inner products.
    pub fn is_automorphism(&self) -> bool {
        self.has_same_metric() && self.is_invertible()
    }
    /// True if there is a similitude with the same matrix, so that [`to_similitude`](Self::to_similitude) works.
    pub fn is_similitude(&self) -> bool {
        self.has_same_metric() && self.is_similarity() && self.is_invertible()
    }
    /// True for an isometry of a space with the determinant 1, which is a product of an even number of reflections.
    pub fn is_rotation(&self) -> bool {
        self.has_same_metric() && self.is_isometry() && self.is_orientation_preserving()
    }
    /// True if the determinant is positive. The input and the output space need the same dimension.
    pub fn is_orientation_preserving(&self) -> bool {
        self.is_invertible() && self.determinant_data().sign() > 0
    }
    /// True if every vector maps to 0.
    pub fn is_zero(&self) -> bool {
        self.0.matrix.iter().all(|x| *x == 0.0)
    }
    /// True if the map is `x ↦ c x` between spaces with the same metric matrix.
    pub fn is_scaling(&self) -> bool {
        self.has_same_metric() && self.is_multiple_of_identity(self.0.matrix.trace() / self.0.matrix.nrows() as f64)
    }
    /// True if the map is `x ↦ x` between spaces with the same metric matrix.
    pub fn is_identity(&self) -> bool {
        self.has_same_metric() && self.is_multiple_of_identity(1.0)
    }
    fn is_multiple_of_identity(&self, factor: f64) -> bool {
        let a = self.matrix();
        self.is_near(&(a - mat::eye(a.nrows()) * factor), factor.abs().max(mat::max_abs(a)))
    }
    fn is_near(&self, difference: &Mat, size: f64) -> bool {
        difference.norm() <= self.0.input.tolerances().geometric * size
    }
    /// All properties of the map in one step. The single tests share their results, so this costs little more than one of them.
    ///
    /// The last six properties, from `PROJECTION` on, are only found for operators.
    pub fn classify(&self) -> OutermorphismKind {
        use OutermorphismKind as K;
        let mut tests = vec![
            (K::ZERO, self.is_zero()),
            (K::INJECTIVE, self.is_injective()),
            (K::SURJECTIVE, self.is_surjective()),
            (K::INVERTIBLE, self.is_invertible()),
            (K::AUTOMORPHISM, self.is_automorphism()),
            (K::ORIENTATION_PRESERVING, self.is_orientation_preserving()),
            (K::SIMILARITY, self.is_similarity()),
            (K::ISOMETRY, self.is_isometry()),
            (K::SIMILITUDE, self.is_similitude()),
            (K::ROTATION, self.is_rotation()),
            (K::SCALING, self.is_scaling()),
            (K::IDENTITY, self.is_identity()),
        ];
        if self.is_operator() {
            tests.extend([
                (K::PROJECTION, self.is_projection()),
                (K::ORTHOGONAL_PROJECTION, self.is_orthogonal_projection()),
                (K::INVOLUTION, self.is_involution()),
                (K::SELF_ADJOINT, self.is_self_adjoint()),
                (K::SKEW_ADJOINT, self.is_skew_adjoint()),
                (K::NORMAL, !self.0.input.is_degenerate() && self.is_normal().unwrap_or(false)),
            ]);
        }
        tests.into_iter().filter(|t| t.1).fold(K::NONE, |all, t| all | t.0)
    }
    /// The similitude of the input space with the same matrix, or None if there is none.
    ///
    /// Both spaces need the same metric matrix, but not the same family.
    pub fn try_to_similitude(&self) -> Option<Similitude> {
        if !self.is_similitude() {
            return None;
        }
        self.0.input.similitude_from_similarity_matrix(self.matrix()).ok()
    }
    /// The similitude of the input space with the same matrix, or an error if there is none.
    pub fn to_similitude(&self) -> Result<Similitude> {
        match self.try_to_similitude() {
            Some(similitude) => Ok(similitude),
            None => value_err("The map is not a similitude. Use nearest_similitude for an approximation."),
        }
    }
    /// The similitude `s R` with the smallest error `Σ |f(e_i) - s R e_i|²` over an orthonormal basis.
    ///
    /// It is a reflection or rotoreflection if the determinant is negative. Both spaces need the same positive definite metric.
    pub fn nearest_similitude(&self) -> Result<Similitude> {
        require_same_metric(&self.0.input, Some(&self.0.output))?;
        let polar = self.polar_decomposition()?;
        let factor = polar.stretch.trace()? / self.0.matrix.nrows() as f64;
        if !(factor > 0.0) {
            return value_err("The zero map has no nearest similitude.");
        }
        self.0.input.similitude_from_isometry_matrix(polar.isometry.matrix(), factor)
    }

    // ------------------------------------------------------------------------------------------------ determinants

    fn require_square(&self) -> Result<()> {
        if !self.0.matrix.is_square() {
            return value_err("Only a map between spaces of the same dimension has a determinant.");
        }
        Ok(())
    }
    /// The determinant of a square matrix.
    fn determinant_data(&self) -> &DeterminantData {
        self.0.determinant.get_or_init(|| {
            let (b, r, c) = equilibrated(self.matrix());
            let d = determinant_data(&b, 0.0);
            DeterminantData::with_exponent(d.mantissa(), d.exponent() + r.iter().chain(&c).map(|e| *e as i64).sum::<i64>())
        })
    }
    /// The number with `f(I) = det(f) I'` for the pseudoscalars I and I' of the coordinates of both spaces.
    pub fn determinant(&self) -> Result<f64> {
        self.require_square()?;
        Ok(self.determinant_data().value())
    }
    /// The sign of the determinant and the logarithm of its absolute value, which cannot overflow.
    pub fn sign_and_log_determinant(&self) -> Result<(f64, f64)> {
        self.require_square()?;
        let d = self.determinant_data();
        Ok((d.sign() as f64, d.log_abs()))
    }
    /// The map with the matrix `adj(A)`, where `A adj(A) = det(A)`. It also exists for a singular map.
    ///
    /// Its transpose maps the coefficients of a hyperplane, up to a factor, as [`inverse_transpose`](Self::inverse_transpose) does.
    pub fn adjugate(&self) -> Result<Self> {
        self.require_square()?;
        let (b, r, c) = equilibrated(self.matrix());
        let (adjugate, total) = (adjugate_and_determinant(&b)?.0, r.iter().sum::<i32>() + c.iter().sum::<i32>());
        let matrix = Mat::from_fn(b.nrows(), b.ncols(), |i, j| ldexp(adjugate[(i, j)], total - c[i] - r[j]));
        Self::create(&self.0.output, Some(&self.0.input), matrix, None)
    }
    /// The factor of the metric volume in a subspace: a length for a vector, an area for a 2-blade, and so on.
    ///
    /// Without a subspace it is the factor of the whole input space. The subspace must not be null.
    pub fn volume_factor(&self, subspace: Option<&Subspace>) -> Result<f64> {
        let blade = match subspace {
            Some(blade) => blade.clone(),
            None => self.0.input.pseudoscalar(1.0)?,
        };
        self.check_input(blade.base_space())?;
        if blade.is_zero() || blade.is_null() {
            return value_err("The subspace has no volume, because it is zero or null.");
        }
        Ok(self.map_subspace(&blade)?.magnitude() / blade.magnitude())
    }

    // ---------------------------------------------------------------------------------------------- decompositions

    /// The principal directions and stretches. Both metrics must be positive definite.
    pub fn singular_value_decomposition(&self) -> Result<Arc<OutermorphismSvd>> {
        if let Some(d) = self.0.metric_svd.get() {
            return Ok(d.clone());
        }
        let d = Arc::new(OutermorphismSvd::of(self)?);
        Ok(self.0.metric_svd.get_or_init(|| d).clone())
    }
    /// The parts `f = isometry ∘ stretch`.
    ///
    /// It exists for every map between spaces with positive definite metrics. For other metrics it needs an invertible map, and it need not
    /// exist: the method returns an error then.
    pub fn polar_decomposition(&self) -> Result<PolarDecomposition> {
        super::decompositions::polar_decomposition(self)
    }
    /// The largest factor by which the map stretches a vector. Both metrics must be positive definite.
    pub fn norm(&self) -> Result<f64> {
        Ok(self.singular_value_decomposition()?.singular_values[0])
    }
    /// The largest stretch divided by the smallest one. It is infinite if a direction maps to 0.
    pub fn condition_number(&self) -> Result<f64> {
        Ok(self.singular_value_decomposition()?.condition_number())
    }
    /// The largest factor for the volume of a k-blade divided by the smallest one. It is infinite if a k-blade maps to 0.
    pub fn condition_number_of_grade(&self, grade: usize) -> Result<f64> {
        self.singular_value_decomposition()?.condition_number_of_grade(grade)
    }
    /// `sqrt(Σ log² s_i)` for the stretches s_i: the size of the logarithm of the stretch (the Hencky strain).
    ///
    /// It is 0 for an isometry, and f and its inverse have the same distance. It is infinite if a vector maps to 0. Both metrics must be positive
    /// definite.
    pub fn distance_to_isometry(&self) -> Result<f64> {
        let svd = self.singular_value_decomposition()?;
        let is_injective = svd.rank() == self.matrix().ncols();
        Ok(if is_injective { svd.singular_values.map(f64::ln).norm() } else { f64::INFINITY })
    }
    /// The nearest map whose image has at most `rank` dimensions. Both metrics must be positive definite.
    pub fn low_rank_approximation(&self, rank: usize) -> Result<Self> {
        self.singular_value_decomposition()?.truncate(rank)
    }
    /// The map that takes y to the shortest x for which `f(x)` is as near as possible to y.
    ///
    /// Lengths are those of the two metrics, so a metric can hold the weights of measurements. `rank` keeps only the largest stretches, which
    /// suppresses noise. The metrics must be positive definite, except for an invertible map, whose inverse this is.
    pub fn pseudoinverse(&self, rank: Option<usize>) -> Result<Self> {
        if rank.is_none() && self.is_invertible() {
            return self.inverse();
        }
        self.singular_value_decomposition()?.pseudoinverse(rank)
    }
    /// The vector x with `f(x) = y`, for an invertible map.
    ///
    /// This is more accurate than [`inverse`](Self::inverse) and keeps its factorization for the next vector.
    pub fn solve(&self, y: &Vector) -> Result<Vector> {
        Ok(mat::col(&self.solve_many(&Mat::from_column_slice(y.len(), 1, y.as_slice()))?, 0))
    }
    /// [`solve`](Self::solve) for the columns of a matrix.
    pub fn solve_many(&self, y: &Mat) -> Result<Mat> {
        self.check_rows(y)?;
        if !self.is_invertible() {
            return value_err("The map is not invertible. Use solve_least_squares.");
        }
        if let Some(inverse) = &self.0.inverse {
            return Ok(inverse * y);
        }
        let (lu, r, c) = self.0.factors.get_or_init(|| {
            let (b, r, c) = equilibrated(self.matrix());
            (Lu::new(&b), r, c)
        });
        let x = lu.solve(&Mat::from_fn(y.nrows(), y.ncols(), |i, j| ldexp(y[(i, j)], -r[i])))?;
        Ok(Mat::from_fn(x.nrows(), x.ncols(), |i, j| ldexp(x[(i, j)], -c[i])))
    }
    /// The shortest x for which `f(x)` is as near as possible to y, for each column y of a matrix.
    ///
    /// Lengths are those of the two metrics, as in [`pseudoinverse`](Self::pseudoinverse), so the output metric can hold the weights of
    /// measurements.
    pub fn solve_least_squares(&self, y: &Mat) -> Result<Mat> {
        self.check_rows(y)?;
        if self.is_invertible() { self.solve_many(y) } else { Ok(self.singular_value_decomposition()?.solve(y)) }
    }
    fn check_rows(&self, y: &Mat) -> Result<()> {
        if y.nrows() != self.matrix().nrows() {
            return value_err(format!("Expected vectors with {} coordinates.", self.matrix().nrows()));
        }
        Ok(())
    }
    /// The map limited to a subspace, in coordinates of the subspace.
    ///
    /// The spaces of the result are the small spaces of [`subspace_embedding`](Self::subspace_embedding). With `output_subspace` the images are
    /// projected on this subspace, which must not be null. Nothing is lost if it contains them.
    pub fn restrict(&self, input_subspace: Option<&Subspace>, output_subspace: Option<&Subspace>) -> Result<Self> {
        let result = match input_subspace {
            Some(subspace) => self.compose(&Self::subspace_embedding(subspace)?)?,
            None => self.clone(),
        };
        match output_subspace {
            None => Ok(result),
            Some(subspace) if subspace.is_null() => value_err("The subspace is null (its metric is degenerate), so it defines no projection."),
            Some(subspace) => Self::subspace_embedding(subspace)?.adjoint()?.compose(&result),
        }
    }
    /// The map `f exp(t log(f⁻¹ g))`, which is f at `t = 0` and g at `t = 1`. Both maps must be invertible.
    ///
    /// It is an error if `f⁻¹ g` has no real logarithm, for example if the determinants have different signs.
    pub fn interpolate(&self, other: &Self, t: f64) -> Result<Self> {
        self.compose(&self.inverse()?.compose(other)?.fractional_power(t)?)
    }

    // --------------------------------------------------------------------------------------------- maps of objects

    /// The image of a vector, a matrix of column vectors, a subspace, a bivector, a multivector or a tangent.
    pub fn map<T: Mappable>(&self, x: &T) -> Result<T> {
        x.image(self)
    }
    fn check_input(&self, space: &Space) -> Result<()> {
        if !same_metric(&self.0.input, space) {
            return value_err("The object must belong to the input space.");
        }
        Ok(())
    }
    /// `A x`.
    pub fn map_vector(&self, vector: &Vector) -> Result<Vector> {
        if vector.len() != self.0.matrix.ncols() {
            return value_err(format!("Expected a vector with {} coordinates.", self.0.matrix.ncols()));
        }
        Ok(self.matrix() * vector)
    }
    /// The images of the columns of a matrix.
    pub fn map_column_vectors(&self, vectors: &Mat) -> Result<Mat> {
        if vectors.nrows() != self.0.matrix.ncols() {
            return value_err(format!("Expected a matrix with {} rows.", self.0.matrix.ncols()));
        }
        Ok(self.matrix() * vectors)
    }
    pub fn map_vector_tangent(&self, vector: &VectorTangent) -> Result<VectorTangent> {
        self.check_input(vector.space())?;
        VectorTangent::new(&self.0.output, self.matrix() * vector.value(), vector.rates() * self.matrix().transpose())
    }
    /// The image of a blade, with its weight and orientation.
    pub fn map_subspace(&self, subspace: &Subspace) -> Result<Subspace> {
        self.check_input(subspace.base_space())?;
        // Lengths up to this number are rounding errors of a map that loses a dimension.
        let floor = if self.is_injective() { 0.0 } else { self.0.input.tolerances().rank * self.size() };
        blade_image(&self.0.output, self.matrix(), subspace.basis_matrix(), subspace.weight(), floor)
    }
    pub fn map_subspace_tangent(&self, subspace: &SubspaceTangent) -> Result<SubspaceTangent> {
        let (value, a) = (subspace.value(), self.matrix());
        let rates: Vec<Mat> = subspace.basis_rates().iter().map(|n| a * n).collect();
        SubspaceTangent::from_frame(self.map_subspace(value)?, value.weight(), &(a * value.basis_matrix()), &rates, subspace.weight_rates())
    }
    /// The bivector with the coefficients `A C Aᵀ`.
    pub fn map_bivector(&self, bivector: &Bivector) -> Result<Bivector> {
        self.check_input(bivector.base_space())?;
        self.0.output.bivector_from_coefficients_matrix(&self.skew_image(bivector.coefficients_matrix()))
    }
    fn skew_image(&self, coefficients: &Mat) -> Mat {
        skew(&(self.matrix() * coefficients * self.matrix().transpose()))
    }
    pub fn map_bivector_tangent(&self, bivector: &BivectorTangent) -> Result<BivectorTangent> {
        BivectorTangent::new(&self.map_bivector(bivector.value())?, bivector.rates().iter().map(|r| self.skew_image(r)).collect())
    }
    /// The image of a multivector of `GeometricAlgebra::from_space(input_space)` in the algebra of the output space.
    pub fn map_multivector(&self, multivector: &Multivector) -> Result<Multivector> {
        check_metric(multivector, &self.0.input)?;
        let algebra = GeometricAlgebra::from_space(&self.0.output);
        let (images, mut blades) = (algebra.vectors(self.matrix())?, HashMap::from([(0, algebra.scalar(1.0))]));
        let mut terms: Vec<(Blade, f64)> = vec![];
        for &(blade, value) in multivector.terms() {
            // The image of a blade comes from the one without its last vector. All of these are kept.
            let (mut known, mut missing) = (blade, vec![]);
            while !blades.contains_key(&known) {
                let last = Blade::BITS - 1 - known.leading_zeros();
                missing.push(last);
                known ^= 1 << last;
            }
            while let Some(last) = missing.pop() {
                let image = blades[&known].op(&images[last as usize])?;
                known |= 1 << last;
                blades.insert(known, image);
            }
            terms.extend(blades[&blade].terms().iter().map(|(b, w)| (*b, value * w)));
        }
        algebra.multivector_from_terms(terms)
    }
    /// The normal of the image of a hyperplane. See [`inverse_adjoint`](Self::inverse_adjoint).
    pub fn map_hyperplane_normal(&self, normal: &Vector) -> Result<Vector> {
        self.inverse_adjoint()?.map_vector(normal)
    }
    /// The dual blade of the image of a subspace that is given by its dual blade (IPNS). See [`inverse_adjoint`](Self::inverse_adjoint).
    pub fn map_dual_subspace(&self, dual_blade: &Subspace) -> Result<Subspace> {
        self.inverse_adjoint()?.map_subspace(dual_blade)
    }
    /// The subspace of all x whose image lies in a given subspace of the output space.
    ///
    /// For a camera the result is the line of sight of an image point, or the plane of an image line. It contains the kernel of the map. As a
    /// blade it is linear in the given one, and for a square matrix it is `det(A) f⁻¹(B)`. It is the zero blade if the image of the map and the
    /// subspace together do not span the output space. No metric is used.
    pub fn pull_back(&self, subspace: &Subspace) -> Result<Subspace> {
        if !same_metric(&self.0.output, subspace.base_space()) {
            return value_err("The object must belong to the output space.");
        }
        let image = self.transpose()?.map_subspace(&subspace.hodge_dual(1.0)?)?;
        if image.is_zero() { self.0.input.scalar_zero() } else { image.hodge_undual(1.0) }
    }

    // -------------------------------------------------------------------------------------------------- operations

    /// The map "first `first`, then this one".
    pub fn compose(&self, first: &Self) -> Result<Self> {
        if !same_metric(&self.0.input, &first.0.output) {
            return value_err("The output space of the first map must be the input space of the second one.");
        }
        let inverse = self.0.inverse.as_ref().zip(first.0.inverse.as_ref()).map(|(b, a)| a * b);
        Self::create(&first.0.input, Some(&self.0.output), self.matrix() * first.matrix(), inverse)
    }
    /// The inverse map, or an error if there is none.
    pub fn inverse(&self) -> Result<Self> {
        if !self.is_invertible() {
            return value_err("The map is not invertible.");
        }
        let inverse = match &self.0.inverse {
            Some(inverse) => inverse.clone(),
            None => {
                let (b, r, c) = equilibrated(self.matrix());
                let inverse = mat::inv(&b)?;
                Mat::from_fn(b.nrows(), b.ncols(), |i, j| ldexp(inverse[(i, j)], -c[i] - r[j]))
            }
        };
        Self::create(&self.0.output, Some(&self.0.input), inverse, Some(self.matrix().clone()))
    }
    /// The map with the matrix `Aᵀ`. It uses no metric. See [`adjoint`](Self::adjoint) for the map that depends on the metrics.
    pub fn transpose(&self) -> Result<Self> {
        Self::create(&self.0.output, Some(&self.0.input), self.matrix().transpose(), self.0.inverse.as_ref().map(|b| b.transpose()))
    }
    /// The map `f̄` with `f(X)·Y = X·f̄(Y)` for all blades. Its matrix is `M_in⁻¹ Aᵀ M_out`.
    ///
    /// It is an error if the metric of the input space is degenerate, as in PGA. [`transpose`](Self::transpose) exists in every metric.
    pub fn adjoint(&self) -> Result<Self> {
        let (x, y) = (&self.0.input, &self.0.output);
        let inverse = match &self.0.inverse {
            Some(b) if !y.is_degenerate() => Some(Self::adjoint_matrix(y, x, b)?),
            _ => None,
        };
        Self::create(y, Some(x), Self::adjoint_matrix(x, y, self.matrix())?, inverse)
    }
    fn adjoint_matrix(input: &Space, output: &Space, matrix: &Mat) -> Result<Mat> {
        if input.is_degenerate() {
            return value_err(
                "A map from a space with a degenerate metric has no adjoint. Use transpose, or inverse_transpose for the hyperplanes of PGA.",
            );
        }
        Ok(input.metric_matrix_inverse() * output.get_metric_weighted_column_vectors(matrix).transpose())
    }
    /// The map with the matrix `A⁻ᵀ`, which maps the coefficients p of a hyperplane `pᵀ x = 0`.
    ///
    /// The vectors of PGA are such coefficients, so this is the map of planes, lines and points in PGA if A maps homogeneous points.
    pub fn inverse_transpose(&self) -> Result<Self> {
        self.inverse()?.transpose()
    }
    /// The map `f̄⁻¹`. If n is a normal of a hyperplane, then `f̄⁻¹(n)` is one of the image of the hyperplane, and dual (IPNS) blades map in the
    /// same way. The metric of the output space must not be degenerate. For an isometry this is f itself.
    pub fn inverse_adjoint(&self) -> Result<Self> {
        self.inverse()?.adjoint()
    }
    /// The matrix of the map on k-vectors. The basis blades are in the order of ascending bit masks.
    pub fn compound_matrix(&self, grade: usize) -> Result<Mat> {
        let (m, n) = self.matrix().shape();
        if binomial(m, grade) * binomial(n, grade) > MAX_COMPOUND_ENTRIES {
            return value_err("The compound matrix is too large.");
        }
        // The minors of the columns J come from those of J without its last column, by expansion along this column.
        let mut minors: HashMap<Vec<usize>, Vec<f64>> = HashMap::from([(vec![], vec![1.0])]);
        for k in 1..=grade {
            let position: HashMap<Vec<usize>, usize> = index_sets(m, k - 1).into_iter().enumerate().map(|(i, c)| (c, i)).collect();
            let removed = |c: &Vec<usize>, p: usize| position[&c.iter().enumerate().filter(|e| e.0 != p).map(|e| *e.1).collect::<Vec<_>>()];
            let rows: Vec<(Vec<usize>, Vec<usize>)> = index_sets(m, k).into_iter().map(|c| ((0..k).map(|p| removed(&c, p)).collect(), c)).collect();
            minors = index_sets(n, k)
                .into_iter()
                .map(|columns| {
                    let (last, before) = (columns[k - 1], &minors[&columns[..k - 1]]);
                    let minor = |(removed, row): &(Vec<usize>, Vec<usize>)| {
                        let term = |p: usize| if (k - 1 - p) % 2 == 1 { -1.0 } else { 1.0 } * self.matrix()[(row[p], last)] * before[removed[p]];
                        (0..k).map(term).sum::<f64>()
                    };
                    let values = rows.iter().map(minor).collect();
                    (columns, values)
                })
                .collect();
        }
        let (columns, count) = (index_sets(n, grade), index_sets(m, grade).len());
        Ok(Mat::from_fn(count, columns.len(), |i, j| minors[&columns[j]][i]))
    }

    // --------------------------------------------------------------------------------------------------- operators

    /// The same map as an outermorphism of multivectors in `GeometricAlgebra::from_space(space)`.
    pub fn to_multivector_outermorphism(&self) -> Result<algebra::Outermorphism> {
        Ok(algebra::Outermorphism::new(GeometricAlgebra::from_space(self.operator_space()?), self.matrix()))
    }
    /// The map applied `exponent` times. A negative exponent needs an inverse.
    pub fn power(&self, exponent: i32) -> Result<Self> {
        let space = self.operator_space()?;
        let (base, k) = (if exponent < 0 { self.inverse()? } else { self.clone() }, exponent.unsigned_abs() as u64);
        Self::operator(space, matrix_power(base.matrix(), k), base.0.inverse.as_ref().map(|b| matrix_power(b, k)))
    }
    /// The subspaces that the map keeps, by eigenvalue. A complex pair has one real subspace.
    pub fn get_invariant_eigenspaces(&self) -> Result<Vec<Eigenspace>> {
        self.operator_space()?.get_invariant_eigenspaces(self.matrix())
    }
    /// True if `f(f(x)) = f(x)`. It is false for a map between different spaces, as all tests of operators.
    pub fn is_projection(&self) -> bool {
        let (a, size) = (self.matrix(), self.size());
        self.is_operator() && self.is_near(&(a * a - a), size.max(size * size))
    }
    /// True if `f(f(x)) = x`, as for every reflection.
    pub fn is_involution(&self) -> bool {
        let a = self.matrix();
        self.is_operator() && self.is_near(&(a * a - mat::eye(a.nrows())), self.size().powi(2).max(1.0))
    }
    /// True for a projection along the directions that are orthogonal to its image.
    pub fn is_orthogonal_projection(&self) -> bool {
        self.is_projection() && self.is_self_adjoint()
    }
    fn has_symmetry(&self, sign: f64) -> bool {
        if !self.is_operator() {
            return false;
        }
        let g = self.0.input.get_metric_weighted_column_vectors(self.matrix());
        self.is_near(&(&g - g.transpose() * sign), self.0.input.metric_entry_scale() * self.size())
    }
    /// True if `f(x)·y = x·f(y)`. This also has a meaning in a degenerate metric.
    pub fn is_self_adjoint(&self) -> bool {
        self.has_symmetry(1.0)
    }
    /// True if `f(x)·y = -x·f(y)`, so that the map is `x ↦ B·x` for a bivector B.
    pub fn is_skew_adjoint(&self) -> bool {
        self.has_symmetry(-1.0)
    }
    /// True if the map commutes with its adjoint. The metric must not be degenerate.
    pub fn is_normal(&self) -> Result<bool> {
        self.operator_space()?;
        let adjoint = self.adjoint()?;
        let (a, b) = (self.matrix(), adjoint.matrix());
        Ok(self.is_near(&(a * b - b * a), a.norm() * b.norm()))
    }

    /// The smallest `k > 0` with `fᵏ = 1`, or None if there is none up to `max_order`.
    pub fn get_order(&self, max_order: usize) -> Result<Option<usize>> {
        self.operator_space()?;
        let (a, size) = (self.matrix(), self.size());
        // All powers of a map of finite order are bounded, so an eigenvalue with another size settles it.
        if eigenvalues(a)?.iter().any(|(re, im)| (re.hypot(*im) - 1.0).abs() > 1e-3) {
            return Ok(None);
        }
        let (one, mut power, mut largest) = (mat::eye(a.nrows()), a.clone(), size);
        for k in 1..=max_order {
            if self.is_near(&(&power - &one), (largest * size).max(1.0)) {
                return Ok(Some(k));
            }
            power *= a;
            largest = largest.max(power.norm());
        }
        Ok(None)
    }
    /// True if the map returns to the identity after at most 120 steps. See [`get_order`](Self::get_order).
    pub fn is_finite_order(&self) -> bool {
        self.get_order(120).is_ok_and(|k| k.is_some())
    }
    /// The same map for another observer, `g ∘ f ∘ g⁻¹` for an invertible map g from this space to the one of the observer.
    pub fn conjugate_by(&self, change: &Self) -> Result<Self> {
        change.compose(self)?.compose(&change.inverse()?)
    }
    /// The parts `f = boost ∘ rotation` for an observer in a space with one time dimension.
    ///
    /// `observer` is the vector of the time axis. The rotation keeps this vector, and the boost turns it into its image. f must be an isometry that
    /// does not reverse the time direction.
    pub fn boost_and_rotation(&self, observer: &Vector) -> Result<BoostAndRotation> {
        super::decompositions::boost_and_rotation(self, self.operator_space()?, observer)
    }
    /// The map `f / |det f|^(1/n)`, whose determinant is 1 or −1. In mechanics it is the isochoric part of a deformation.
    pub fn volume_preserving_part(&self) -> Result<Self> {
        let space = self.operator_space()?;
        let (sign, size) = self.sign_and_log_determinant()?;
        if sign == 0.0 {
            return value_err("The map is singular, so it has no volume-preserving part.");
        }
        let factor = (-size / self.matrix().nrows() as f64).exp();
        Self::operator(space, self.matrix() * factor, self.0.inverse.as_ref().map(|b| b / factor))
    }

    // -------------------------------------------------------------------------------------------------- invariants

    /// The sum of the eigenvalues.
    pub fn trace(&self) -> Result<f64> {
        self.operator_space()?;
        Ok(self.matrix().trace())
    }
    /// The traces of the map on the k-vectors for `k = 0, …, n`, which do not depend on the coordinates.
    ///
    /// The first ones are 1 and the trace, and the last one is the determinant. They are the coefficients in `det(1 + t f) = Σ c_k tᵏ`.
    pub fn characteristic_coefficients(&self) -> Result<Vec<f64>> {
        self.operator_space()?;
        let n = self.matrix().nrows();
        // The sums stay accurate if the eigenvalues come by size, because the largest products then come last.
        let mut values = eigenvalues(self.matrix())?;
        values.sort_by(|a, b| a.0.hypot(a.1).total_cmp(&b.0.hypot(b.1)));
        let mut c = vec![(0.0, 0.0); n + 1];
        c[0].0 = 1.0;
        for (re, im) in values {
            for k in (0..n).rev() {
                let (x, y) = c[k];
                c[k + 1] = (c[k + 1].0 + (re * x - im * y), c[k + 1].1 + (re * y + im * x));
            }
        }
        let mut result: Vec<f64> = c.iter().map(|z| z.0).collect();
        result[n] = self.determinant()?;
        Ok(result)
    }
    /// The self-adjoint part `(f + f̄)/2`. The metric must not be degenerate.
    pub fn symmetric_part(&self) -> Result<Self> {
        Self::operator(self.operator_space()?, (self.matrix() + self.adjoint()?.matrix()) * 0.5, None)
    }
    /// The part `(f - f̄)/2`, which is `x ↦ B·x` for the bivector B of [`skew_bivector`](Self::skew_bivector).
    pub fn skew_part(&self) -> Result<Self> {
        Self::operator(self.operator_space()?, (self.matrix() - self.adjoint()?.matrix()) * 0.5, None)
    }
    /// The bivector B with `f(x) = S(x) + B·x` for the self-adjoint part S.
    pub fn skew_bivector(&self) -> Result<Bivector> {
        self.operator_space()?.bivector_from_isometry_generator_matrix(self.skew_part()?.matrix())
    }

    // ---------------------------------------------------------------------------------------- logarithm and powers

    /// The principal logarithm: the derivation D with `exp(D) = f`.
    ///
    /// It is an error if a real eigenvalue is negative or 0, because there is no principal logarithm then. A rotation by 180° is an exception,
    /// because the logarithm of a similitude covers it.
    pub fn log(&self) -> Result<OuterDerivation> {
        OuterDerivation::from_matrix(self.operator_space()?, &super::derivation::principal_logarithm(self)?)
    }
    /// The map `exp(p log f)`. The square root is the one for `p = 1/2`. See [`power`](Self::power) for integers.
    pub fn fractional_power(&self, exponent: f64) -> Result<Self> {
        self.log()?.exp(exponent)
    }
}
