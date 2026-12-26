//! The symmetry that a set of markers gives to the error of a measured pose (port of `filtering/pose_symmetry.py`).
use super::covariance::{Covariance, IntoCovariance};
use super::states::StateSpace;
use super::versor_states::MotorStates;
use crate::error::{value_err, Result};
use crate::geometry::motions::MotionModel;
use crate::mat::{self, Mat, Vector};
use crate::rng::Rng;
use crate::symmetry::{FiniteMatrixGroup, ModeDecomposition};
use std::collections::HashSet;
use std::sync::Arc;

/// The orthogonal matrices, also with reflections, that map a set of points to itself.
///
/// The matrices leave the origin where it is, so subtract the centre of the points first. `kinds` are labels, and only points with the same label can
/// change places. `tolerance` is relative to the largest distance from the origin; a usual value is 1e-9.
///
/// If the points do not span the space, the matrices also act on the directions that are orthogonal to all points. There, the result contains the
/// signed permutations of an orthonormal basis, which have the same invariant matrices as all rotations.
pub fn marker_symmetries(markers: &[Vector], kinds: Option<&[i64]>, tolerance: f64) -> Result<Vec<Mat>> {
    let Some(first) = markers.first() else { return value_err("at least one marker is needed") };
    let (n, count) = (first.len(), markers.len());
    if markers.iter().any(|m| m.len() != n) || kinds.is_some_and(|k| k.len() != count) {
        return value_err("the markers need the same dimension, and one label for each");
    }
    let lengths: Vec<f64> = markers.iter().map(|m| m.norm()).collect();
    let largest = lengths.iter().copied().fold(0.0, f64::max);
    let limit = tolerance * largest;
    let same = |i: usize, j: usize| kinds.is_none_or(|k| k[i] == k[j]);
    // Points that span the same space as all points. The ones with the fewest possible images come first.
    let images: Vec<Vec<usize>> = (0..count).map(|i| (0..count).filter(|j| same(i, *j) && (lengths[i] - lengths[*j]).abs() <= limit).collect()).collect();
    let mut order: Vec<usize> = (0..count).collect();
    order.sort_by_key(|i| images[*i].len());
    let (mut chosen, mut basis) = (vec![], Mat::zeros(n, 0));
    for i in order {
        let rest = &markers[i] - &basis * basis.tr_mul(&markers[i]);
        if rest.norm() > limit.max(1e-6 * lengths[i]) {
            chosen.push(i);
            basis = mat::hstack(&[&basis, &mat::column_stack(&[rest.normalize()], n)], n);
        }
    }
    let k = chosen.len();
    let across = if k == 0 { mat::eye(n) } else { mat::col_range(&mat::svd_full_accurate(&basis).u, k, n) };
    let turns = signed_permutations(&across);
    let points = |indices: &[usize]| mat::column_stack(&indices.iter().map(|i| markers[*i].clone()).collect::<Vec<_>>(), n);
    let back = if k == 0 { Mat::zeros(0, n) } else { mat::pinv_accurate(&points(&chosen), 1e-13) };
    let is_symmetry = |r: &Mat| {
        (0..count).all(|i| {
            let moved = r * &markers[i];
            let distances: Vec<f64> = markers.iter().map(|m| (&moved - m).norm()).collect();
            let j = (0..count).fold(0, |b, j| if distances[j] < distances[b] { j } else { b });
            distances[j] <= 10.0 * limit && same(i, j)
        })
    };
    let (mut found, mut stack) = (vec![], vec![vec![]]);
    while let Some(targets) = stack.pop() {
        let t: Vec<usize> = targets;
        if t.len() < k {
            let i = chosen[t.len()];
            let fits = |j: usize| chosen.iter().zip(&t).all(|(a, b)| (markers[i].dot(&markers[*a]) - markers[j].dot(&markers[*b])).abs() <= 2.0 * limit * largest);
            stack.extend(images[i].iter().rev().filter(|j| fits(**j)).map(|j| [t.clone(), vec![*j]].concat()));
            continue;
        }
        let mut r = Mat::zeros(n, n);
        if k > 0 {
            // The orthogonal matrix that maps the chosen points to their images.
            let d = mat::svd_full_accurate(&(points(&t) * &back));
            r = mat::col_range(&d.u, 0, k) * mat::row_range(&d.vt, 0, k);
        }
        if is_symmetry(&r) {
            found.extend(turns.iter().map(|t| &r + t));
        }
    }
    Ok(found)
}
/// The signed permutations of the orthonormal columns of a matrix, and zero on the other directions.
fn signed_permutations(across: &Mat) -> Vec<Mat> {
    let (n, k) = across.shape();
    let mut orders: Vec<Vec<usize>> = vec![vec![]];
    for _ in 0..k {
        orders = orders.iter().flat_map(|o| (0..k).filter(|i| !o.contains(i)).map(|i| [o.clone(), vec![i]].concat())).collect();
    }
    let signs = |bits: usize| Vector::from_fn(k, |i, _| if bits >> i & 1 == 1 { -1.0 } else { 1.0 });
    let turn = |o: &[usize], bits: usize| mat::scale_cols(&mat::cols(across, o), &signs(bits)) * across.transpose();
    if k == 0 {
        return vec![Mat::zeros(n, n)];
    }
    orders.iter().flat_map(|o| (0..1 << k).map(|bits| turn(o, bits)).collect::<Vec<_>>()).collect()
}

/// The symmetry of the error of a pose that is measured with a set of points.
///
/// An isometry that maps the set of points to itself acts on the velocities of the body. If the errors of the points are equal in all directions, then
/// the information of the measurement commutes with this action. So entries of the covariance are zero, and others are equal, for every size of the
/// errors and every pose.
#[derive(Debug, Clone)]
pub struct PoseSymmetry {
    /// The fixed point of the symmetries: the mean of the markers, or the origin for a group without translations.
    pub center: Vector,
    /// The orthogonal matrices that map the markers to themselves.
    pub rotations: Vec<Mat>,
    /// The matrix of the change of coordinates to the velocity of the point `center`.
    pub to_center: Mat,
    /// The modes of the coordinates at the centre.
    pub modes: ModeDecomposition,
    /// True for the entries of a covariance at the centre that can be different from zero.
    pub pattern: Vec<Vec<bool>>,
}
impl PoseSymmetry {
    /// For a pose with the error on the body side, `markers` are points of the body in its own coordinates, which a fixed sensor measures. For the
    /// world side, they are fixed points in the coordinates of the world, which a sensor on the body measures. `kinds` are labels. Give points with
    /// different variances different labels.
    pub fn new<G: MotionModel>(states: &MotorStates<G>, markers: &[Vector], kinds: Option<&[i64]>) -> Result<Self> {
        let (f, d, n) = (states.fields(), states.dimension(), states.model().euclidean().dimensions());
        if markers.is_empty() || markers.iter().any(|m| m.len() != n) {
            return value_err("the markers have the wrong dimension");
        }
        let has_linear = f.linear.iter().any(|x| *x != 0.0);
        let mut center = Vector::zeros(n);
        if has_linear {
            center = markers.iter().sum::<Vector>() / markers.len() as f64;
        }
        let rotations = marker_symmetries(&markers.iter().map(|m| m - &center).collect::<Vec<_>>(), kinds, 1e-9)?;
        let linear = |a: usize| f.linear.row(a).transpose();
        let mut to_center = mat::eye(d);
        if has_linear {
            to_center += Mat::from_fn(d, d, |a, b| linear(a).dot(&(&f.angular[b] * &center + &center * f.scale[b])));
        }
        let action = |r: &Mat| {
            let turned: Vec<(Vector, Mat)> = (0..d).map(|b| (r * linear(b), r * &f.angular[b] * r.transpose())).collect();
            Mat::from_fn(d, d, |a, b| linear(a).dot(&turned[b].0) + 0.5 * f.angular[a].dot(&turned[b].1) + f.scale[a] * f.scale[b])
        };
        let group = FiniteMatrixGroup::new(format!("symmetry of {} markers", markers.len()), few_generators(rotations.iter().map(action).collect()))?;
        let modes = ModeDecomposition::new(Arc::new(group))?;
        let mut rng = Rng::new(1);
        let generic = Mat::from_fn(d, d, |_, _| rng.uniform(-1.0, 1.0));
        let generic = modes.group().average_of_checked(&(&generic + generic.transpose()));
        let pattern = (0..d).map(|i| (0..d).map(|j| generic[(i, j)].abs() > 1e-9).collect()).collect();
        Ok(Self { center, rotations, to_center, modes, pattern })
    }
    /// The covariance of the coordinates at the centre of the markers.
    pub fn center_covariance(&self, covariance: impl IntoCovariance) -> Result<Covariance> {
        Ok(covariance.into_covariance(self.to_center.nrows())?.map(&self.to_center))
    }
    /// The largest entry of a covariance at the centre that does not have the symmetry, relative to its largest entry.
    pub fn defect(&self, covariance: impl IntoCovariance) -> Result<f64> {
        Ok(self.modes.defect(&self.center_covariance(covariance)?.matrix()?))
    }
    /// The nearest covariance at the centre with the symmetry, in the coordinates of the states.
    pub fn average(&self, covariance: impl IntoCovariance) -> Result<Covariance> {
        let mean = self.modes.group().average_of_checked(&self.center_covariance(covariance)?.matrix()?);
        Ok(Covariance::from_matrix(&mean)?.map(&mat::inv(&self.to_center)?))
    }
}
/// Some of the matrices of a finite group that generate all of it.
fn few_generators(matrices: Vec<Mat>) -> Vec<Mat> {
    let key = |m: &Mat| m.iter().map(|x| (x * 1e6).round() as i64).collect::<Vec<_>>();
    let one = mat::eye(matrices[0].nrows());
    let (mut result, mut known) = (vec![], HashSet::from([key(&one)]));
    for m in matrices {
        if known.contains(&key(&m)) {
            continue;
        }
        result.push(m);
        known = HashSet::from([key(&one)]);
        let mut new = vec![one.clone()];
        while let Some(x) = new.pop() {
            new.extend(result.iter().map(|g| g * &x).filter(|y| known.insert(key(y))));
        }
    }
    if result.is_empty() { vec![one] } else { result }
}
