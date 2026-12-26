//! States that are subspaces, or subspaces with a velocity, and pairs of states (port of `filtering/subspace_states.py`).
use super::covariance::block_diag;
use super::states::StateSpace;
use crate::calculus::spaces::{geodesic_exponential, geodesic_logarithm, parallel_transport, BivectorTangent, Coordinates, SubspaceTangent};
use crate::error::{value_err, Result};
use crate::mat::{self, Mat, Vector};
use crate::{Bivector, Space, Subspace};

/// Subspaces of one dimension in a space with a positive definite metric.
///
/// A change is a tangent bivector. Its coordinates are the angles from each vector of an orthonormal basis of the subspace to each vector of an
/// orthonormal basis of the complement. The bases belong to the blade object, so two covariances can be compared only for the same blade.
#[derive(Debug, Clone)]
pub struct SubspaceStates {
    k: usize,
    n: usize,
    coordinates: Coordinates,
}
/// An orthonormal basis of a blade, one of the complement, and the sign of the orientation.
struct Bases {
    q: Mat,
    across: Mat,
    sign: f64,
}
fn skew(half: Mat) -> Mat {
    &half - half.transpose()
}
impl SubspaceStates {
    pub fn new(space: &Space, dimension: usize) -> Result<Self> {
        let n = space.dimensions();
        if dimension == 0 || dimension >= n {
            return value_err("the subspace must have a dimension between 0 and the dimension of the space");
        }
        Ok(Self { k: dimension, n, coordinates: Coordinates::new(space)? })
    }
    pub fn space(&self) -> &Space {
        &self.coordinates.space
    }
    pub fn subspace_dimension(&self) -> usize {
        self.k
    }
    /// The map to coordinates with the Euclidean metric, and its inverse.
    pub(super) fn factor(&self) -> Option<&(Mat, Mat)> {
        self.coordinates.factor.as_ref()
    }
    /// Orthonormal bases of a blade and of its complement.
    pub(super) fn frame(&self, x: &Subspace) -> Result<(Mat, Mat)> {
        self.bases(x).map(|b| (b.q, b.across))
    }
    /// The coordinates of a change as a matrix from the basis of the subspace to the one of the complement.
    pub(super) fn step(&self, change: &Vector) -> Mat {
        Mat::from_fn(self.n - self.k, self.k, |i, j| change[i * self.k + j])
    }
    fn bases(&self, x: &Subspace) -> Result<Bases> {
        let (q, _, sign) = self.coordinates.image(x, &[])?;
        let across = mat::householder_complement(&q);
        Ok(Bases { q, across, sign })
    }
    /// The generators of the tangent bivectors whose coordinates are the columns of a matrix.
    fn generators(&self, b: &Bases, rates: &Mat) -> Vec<Mat> {
        rates.column_iter().map(|d| {
            skew(&b.across * self.step(&d.into_owned()) * b.q.transpose())
        }).collect()
    }
    fn read_turns(&self, b: &Bases, turns: &[Mat]) -> Mat {
        self.read_steps(b, &turns.iter().map(|w| w * &b.q).collect::<Vec<_>>())
    }
    fn read_steps(&self, b: &Bases, steps: &[Mat]) -> Mat {
        let mut out = Mat::zeros(self.dimension(), steps.len());
        for (c, n) in steps.iter().enumerate() {
            let m = b.across.transpose() * n;
            for i in 0..self.n - self.k {
                for j in 0..self.k {
                    out[(i * self.k + j, c)] = m[(i, j)];
                }
            }
        }
        out
    }
    fn plain_generator(&self, b: &Bivector) -> Mat {
        self.coordinates.generator(b, &[]).0
    }
    /// The tangent bivector at a blade with these coordinates.
    pub fn change_bivector(&self, x: &Subspace, change: &Vector) -> Result<Bivector> {
        let w = self.generators(&self.bases(x)?, &column(change)).remove(0);
        Ok(self.coordinates.bivector(&w, &[])?.value().clone())
    }
    /// The coordinates of the tangent part of a bivector at a blade.
    pub fn change_coordinates(&self, x: &Subspace, bivector: &Bivector) -> Result<Vector> {
        Ok(mat::col(&self.read_turns(&self.bases(x)?, &[self.plain_generator(bivector)]), 0))
    }
    /// The blade with the orientation of a reference blade.
    pub fn aligned(&self, x: &Subspace, reference: &Subspace) -> Result<Subspace> {
        if self.has_same_orientation(x, reference)? { Ok(x.clone()) } else { x.negative() }
    }
    /// The blade with rates, with the orientation of a reference blade.
    pub fn aligned_tangent(&self, x: &SubspaceTangent, reference: &Subspace) -> Result<SubspaceTangent> {
        if self.has_same_orientation(x.value(), reference)? { Ok(x.clone()) } else { x.negative() }
    }
    fn has_same_orientation(&self, x: &Subspace, y: &Subspace) -> Result<bool> {
        let (a, b) = (self.bases(x)?, self.bases(y)?);
        Ok(mat::det(&(a.q.transpose() * &b.q)) * a.sign * b.sign >= 0.0)
    }
    /// The matrix that takes the coordinates at a blade x to those at another blade y of the same subspace.
    fn frame_change(&self, x: &Subspace, y: &Subspace) -> Result<Mat> {
        let (a, b) = (self.bases(x)?, self.bases(y)?);
        Ok((b.across.transpose() * &a.across).kronecker(&(b.q.transpose() * &a.q)))
    }
    fn directed(&self, x: &Subspace, change: &Vector, rates: &Mat) -> Result<BivectorTangent> {
        let b = self.bases(x)?;
        self.coordinates.bivector(&self.generators(&b, &column(change))[0], &self.generators(&b, rates))
    }
    /// The rates of a tangent bivector relative to the bases, which turn with the subspace.
    fn turned_rates(&self, b: &Bases, bivector: &BivectorTangent, turns: &[Mat]) -> Mat {
        let (w, dw) = self.coordinates.generator(bivector.value(), bivector.rates());
        self.read_turns(b, &dw.iter().zip(turns).map(|(d, t)| d - (t * &w - &w * t)).collect::<Vec<_>>())
    }
}
fn column(change: &Vector) -> Mat {
    Mat::from_column_slice(change.len(), 1, change.as_slice())
}
impl StateSpace for SubspaceStates {
    type State = Subspace;
    type Tangent = SubspaceTangent;
    fn dimension(&self) -> usize {
        self.k * (self.n - self.k)
    }
    fn check(&self, x: Subspace) -> Result<Subspace> {
        if x.grade() != self.k || x.weight() == 0.0 {
            return value_err(format!("expected a subspace of dimension {}", self.k));
        }
        Ok(x)
    }
    fn move_by(&self, x: &Subspace, change: &Vector) -> Result<Subspace> {
        geodesic_exponential(x, &self.change_bivector(x, change)?)
    }
    fn difference(&self, x: &Subspace, y: &Subspace) -> Result<Vector> {
        self.change_coordinates(x, &geodesic_logarithm(x, y)?)
    }
    fn with_rates(&self, x: &Subspace, rates: &Mat) -> Result<SubspaceTangent> {
        let bases = self.bases(x)?;
        let mut n: Vec<Mat> = self.generators(&bases, rates).iter().map(|w| w * &bases.q).collect();
        if let Some((f, inverse)) = &self.coordinates.factor {
            // The basis is F⁻¹ q r with the triangular matrix r of the change of basis.
            let b = x.basis_matrix();
            let r = bases.q.transpose() * f * b;
            for m in &mut n {
                let y = inverse * (&*m * &r);
                *m = &y - b * (b.transpose() * &y);
            }
        }
        SubspaceTangent::new(x, vec![0.0; n.len()], n)
    }
    fn read_rates(&self, x: &SubspaceTangent) -> Result<(Subspace, Mat)> {
        let (_, n, _) = self.coordinates.image(x.value(), x.basis_rates())?;
        Ok((x.value().clone(), self.read_steps(&self.bases(x.value())?, &n)))
    }
    fn move_derivative(&self, x: &Subspace, change: &Vector) -> Result<Mat> {
        let one = mat::eye(self.dimension());
        let start = SubspaceTangent::constant(x, self.dimension());
        Ok(self.read_rates(&geodesic_exponential(&start, &self.directed(x, change, &one)?)?)?.1)
    }
    fn move_derivative_at(&self, x: &Subspace, change: &Vector, end: &Subspace) -> Result<Mat> {
        Ok(self.frame_change(&self.move_by(x, change)?, end)? * self.move_derivative(x, change)?)
    }
    fn start_derivative(&self, x: &Subspace, change: &Vector) -> Result<Mat> {
        let one = mat::eye(self.dimension());
        let end = SubspaceTangent::constant(&self.move_by(x, change)?, self.dimension());
        let way = geodesic_logarithm(&self.with_rates(x, &one)?, &end)?;
        let bases = self.bases(x)?;
        Ok(self.turned_rates(&bases, &way, &self.generators(&bases, &one)))
    }
}

/// A subspace and the velocity with which it turns, as a pair of a blade and a tangent bivector.
///
/// Both parts of a change have the coordinates of [`SubspaceStates`]. The velocity follows the subspace by parallel transport.
#[derive(Debug, Clone)]
pub struct SubspaceMotionStates {
    subspaces: SubspaceStates,
}
impl SubspaceMotionStates {
    pub fn new(space: &Space, dimension: usize) -> Result<Self> {
        Ok(Self { subspaces: SubspaceStates::new(space, dimension)? })
    }
    pub fn subspaces(&self) -> &SubspaceStates {
        &self.subspaces
    }
}
/// The upper and the lower part of a vector or a matrix.
fn halves(x: &Mat) -> (Mat, Mat) {
    let k = x.nrows() / 2;
    (mat::row_range(x, 0, k), mat::row_range(x, k, 2 * k))
}
fn vector_halves(x: &Vector) -> (Vector, Vector) {
    let k = x.len() / 2;
    (x.rows(0, k).into_owned(), x.rows(k, k).into_owned())
}
impl StateSpace for SubspaceMotionStates {
    type State = (Subspace, Bivector);
    type Tangent = (SubspaceTangent, BivectorTangent);
    fn dimension(&self) -> usize {
        2 * self.subspaces.dimension()
    }
    fn check(&self, (blade, velocity): Self::State) -> Result<Self::State> {
        let p = &self.subspaces;
        let velocity = p.change_bivector(&blade, &p.change_coordinates(&blade, &velocity)?)?;
        Ok((p.check(blade)?, velocity))
    }
    fn move_by(&self, (blade, velocity): &Self::State, change: &Vector) -> Result<Self::State> {
        let (p, (d, u)) = (&self.subspaces, vector_halves(change));
        let way = p.change_bivector(blade, &d)?;
        let end = geodesic_exponential(blade, &way)?;
        let turned = parallel_transport(blade, &way, &velocity.add(&p.change_bivector(blade, &u)?)?)?;
        let turned = p.change_bivector(&end, &p.change_coordinates(&end, &turned)?)?;
        Ok((end, turned))
    }
    fn difference(&self, (blade, velocity): &Self::State, (blade2, velocity2): &Self::State) -> Result<Vector> {
        let p = &self.subspaces;
        let back = parallel_transport(blade2, &geodesic_logarithm(blade2, blade)?, velocity2)?;
        let more = p.change_coordinates(blade, &back)? - p.change_coordinates(blade, velocity)?;
        Ok(joined(&p.difference(blade, blade2)?, &more))
    }
    fn with_rates(&self, (blade, velocity): &Self::State, rates: &Mat) -> Result<Self::Tangent> {
        let (p, (d, u)) = (&self.subspaces, halves(rates));
        let (w, bases) = (p.plain_generator(velocity), p.bases(blade)?);
        let dw: Vec<Mat> = p.generators(&bases, &u).iter().zip(p.generators(&bases, &d)).map(|(m, t)| m + &t * &w - &w * &t).collect();
        Ok((p.with_rates(blade, &d)?, p.coordinates.bivector(&w, &dw)?))
    }
    fn read_rates(&self, (blade, velocity): &Self::Tangent) -> Result<(Self::State, Mat)> {
        let p = &self.subspaces;
        let (x, d) = p.read_rates(blade)?;
        let bases = p.bases(&x)?;
        let u = p.turned_rates(&bases, velocity, &p.generators(&bases, &d));
        Ok(((x, velocity.value().clone()), mat::vstack(&[&d, &u], d.ncols())))
    }
    fn move_derivative(&self, (blade, velocity): &Self::State, change: &Vector) -> Result<Mat> {
        let (p, (d, u), (one, other)) = (&self.subspaces, vector_halves(change), halves(&mat::eye(self.dimension())));
        let (way, more) = (p.directed(blade, &d, &one)?, p.directed(blade, &u, &other)?);
        let start = SubspaceTangent::constant(blade, self.dimension());
        let end = geodesic_exponential(&start, &way)?;
        Ok(self.read_rates(&(end, parallel_transport(&start, &way, &more.add(velocity)?)?))?.1)
    }
    fn move_derivative_at(&self, x: &Self::State, change: &Vector, end: &Self::State) -> Result<Mat> {
        let p = &self.subspaces;
        let turn = p.frame_change(&p.move_by(&x.0, &vector_halves(change).0)?, &end.0)?;
        Ok(mat::eye(2).kronecker(&turn) * self.move_derivative(x, change)?)
    }
    fn start_derivative(&self, x: &Self::State, change: &Vector) -> Result<Mat> {
        let (p, blade) = (&self.subspaces, &x.0);
        let k = p.dimension();
        let (end, velocity) = self.move_by(x, change)?;
        let (one, end) = (mat::eye(k), SubspaceTangent::constant(&end, k));
        let velocity = BivectorTangent::new(&velocity, vec![Mat::zeros(p.n, p.n); k])?;
        let back = parallel_transport(&end, &geodesic_logarithm(&end, &p.with_rates(blade, &one)?)?, &velocity)?;
        let bases = p.bases(blade)?;
        let left = [p.start_derivative(blade, &vector_halves(change).0)?, p.turned_rates(&bases, &back, &p.generators(&bases, &one))];
        let left = mat::vstack(&[&left[0], &left[1]], k);
        Ok(mat::hstack(&[&left, &mat::vstack(&[&Mat::zeros(k, k), &-one], k)], 2 * k))
    }
}
fn joined(a: &Vector, b: &Vector) -> Vector {
    Vector::from_iterator(a.len() + b.len(), a.iter().chain(b.iter()).copied())
}

/// Two states together. Three or more states are nested pairs.
impl<A: StateSpace, B: StateSpace> StateSpace for (A, B) {
    type State = (A::State, B::State);
    type Tangent = (A::Tangent, B::Tangent);
    fn dimension(&self) -> usize {
        self.0.dimension() + self.1.dimension()
    }
    fn check(&self, (x, y): Self::State) -> Result<Self::State> {
        Ok((self.0.check(x)?, self.1.check(y)?))
    }
    fn move_by(&self, x: &Self::State, change: &Vector) -> Result<Self::State> {
        let (d, u) = split(&self.0, change);
        Ok((self.0.move_by(&x.0, &d)?, self.1.move_by(&x.1, &u)?))
    }
    fn difference(&self, x: &Self::State, y: &Self::State) -> Result<Vector> {
        Ok(joined(&self.0.difference(&x.0, &y.0)?, &self.1.difference(&x.1, &y.1)?))
    }
    fn with_rates(&self, x: &Self::State, rates: &Mat) -> Result<Self::Tangent> {
        let k = self.0.dimension();
        Ok((self.0.with_rates(&x.0, &mat::row_range(rates, 0, k))?, self.1.with_rates(&x.1, &mat::row_range(rates, k, rates.nrows()))?))
    }
    fn read_rates(&self, x: &Self::Tangent) -> Result<(Self::State, Mat)> {
        let ((a, d), (b, u)) = (self.0.read_rates(&x.0)?, self.1.read_rates(&x.1)?);
        if d.ncols() != u.ncols() {
            return value_err("the states have rates for different numbers of directions");
        }
        Ok(((a, b), mat::vstack(&[&d, &u], d.ncols())))
    }
    fn move_derivative(&self, x: &Self::State, change: &Vector) -> Result<Mat> {
        let (d, u) = split(&self.0, change);
        Ok(block_diag(&[&self.0.move_derivative(&x.0, &d)?, &self.1.move_derivative(&x.1, &u)?]))
    }
    fn move_derivative_at(&self, x: &Self::State, change: &Vector, end: &Self::State) -> Result<Mat> {
        let (d, u) = split(&self.0, change);
        Ok(block_diag(&[&self.0.move_derivative_at(&x.0, &d, &end.0)?, &self.1.move_derivative_at(&x.1, &u, &end.1)?]))
    }
    fn start_derivative(&self, x: &Self::State, change: &Vector) -> Result<Mat> {
        let (d, u) = split(&self.0, change);
        Ok(block_diag(&[&self.0.start_derivative(&x.0, &d)?, &self.1.start_derivative(&x.1, &u)?]))
    }
    fn is_flat(&self) -> bool {
        self.0.is_flat() && self.1.is_flat()
    }
}
fn split<A: StateSpace>(first: &A, change: &Vector) -> (Vector, Vector) {
    let k = first.dimension();
    (change.rows(0, k).into_owned(), change.rows(k, change.len() - k).into_owned())
}
