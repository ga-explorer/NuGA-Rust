//! The kinds of states that a filter can estimate (port of `filtering/states.py`).
//!
//! A state space gives coordinates to the small changes of a state. The covariance of a `Gaussian` belongs to these coordinates.
use crate::calculus::spaces::VectorTangent;
use crate::calculus::ScalarJet;
use crate::error::{value_err, Result};
use crate::mat::{self, Mat, Vector};
use crate::Space;

/// The side on which the error of a versor acts.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ErrorSide {
    /// `X = X̂ exp(δ)`
    Body,
    /// `X = exp(δ) X̂`
    World,
}

/// States with coordinates for their small changes.
///
/// Functions of states take and return tangents: a state with its rates along some directions. For plain states the number of directions is
/// zero, so one function serves the filters with derivatives and those with sample points.
pub trait StateSpace: Clone {
    type State: Clone;
    /// A state with its rates.
    type Tangent;

    /// The number of coordinates of a change.
    fn dimension(&self) -> usize;
    /// The state after a change.
    fn move_by(&self, x: &Self::State, change: &Vector) -> Result<Self::State>;
    /// The change from x to y. An error if it is not unique.
    fn difference(&self, x: &Self::State, y: &Self::State) -> Result<Vector>;
    /// The state with its rates. Each column of `rates` has the coordinates of one direction.
    fn with_rates(&self, x: &Self::State, rates: &Mat) -> Result<Self::Tangent>;
    /// The state and the coordinates of its rates, the inverse of [`Self::with_rates`].
    fn read_rates(&self, x: &Self::Tangent) -> Result<(Self::State, Mat)>;
    /// The matrix J with `move(x, change + ε) = move(move(x, change), J ε)` to first order.
    fn move_derivative(&self, x: &Self::State, change: &Vector) -> Result<Mat>;
    /// [`Self::move_derivative`] with the coordinates of the result at `end`, another object for `move(x, change)`. The coordinates of a
    /// subspace belong to the blade object.
    fn move_derivative_at(&self, x: &Self::State, change: &Vector, _end: &Self::State) -> Result<Mat> {
        self.move_derivative(x, change)
    }
    /// The derivative of `difference(x, y)` when x moves and y stays, at `y = move(x, change)`.
    fn start_derivative(&self, x: &Self::State, change: &Vector) -> Result<Mat>;
    /// The state in the form that the other methods expect.
    fn check(&self, x: Self::State) -> Result<Self::State> {
        Ok(x)
    }
    /// True if the changes are added.
    fn is_flat(&self) -> bool {
        false
    }
    /// For versors, the same states with the error on a side, and the matrix that converts the coordinates at x to that side.
    fn on_side(&self, _x: &Self::State, _side: ErrorSide) -> Result<(Self, Mat)> {
        value_err("this operation needs an uncertain versor")
    }
    /// For versors, the side of the error.
    fn side(&self) -> Option<ErrorSide> {
        None
    }
}

// ----------------------------------------------------------------------------------------------------------- vectors

/// Vectors, whose changes are added.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct VectorStates {
    dimension: usize,
}

/// Numbers with their rates: the derivative matrix has one row for each number and one column for each direction.
#[derive(Debug, Clone, PartialEq)]
pub struct Numbers {
    pub value: Vector,
    pub rates: Mat,
}
impl Numbers {
    pub fn new(value: Vector, rates: Mat) -> Result<Self> {
        if value.len() != rates.nrows() {
            return value_err("the derivative needs one row for each number");
        }
        Ok(Self { value, rates })
    }
    /// Numbers without rates, for a number of directions.
    pub fn constant(value: &[f64], count: usize) -> Self {
        Self { value: Vector::from_column_slice(value), rates: Mat::zeros(value.len(), count) }
    }
    /// The number of directions.
    pub fn count(&self) -> usize {
        self.rates.ncols()
    }
    /// One number as a jet.
    pub fn jet(&self, i: usize) -> ScalarJet {
        ScalarJet::from_rates(self.value[i], &self.rates.row(i).iter().copied().collect::<Vec<_>>())
    }
    pub fn jets(&self) -> Vec<ScalarJet> {
        (0..self.value.len()).map(|i| self.jet(i)).collect()
    }
    pub fn from_jets(jets: &[ScalarJet]) -> Self {
        let count = jets.first().map_or(0, |j| j.coefficients().len() - 1);
        Self {
            value: Vector::from_iterator(jets.len(), jets.iter().map(ScalarJet::value)),
            rates: Mat::from_fn(jets.len(), count, |i, p| jets[i].coefficients()[p + 1]),
        }
    }
    /// The numbers as a vector of a space with its rates.
    pub fn to_tangent(&self, space: &Space) -> Result<VectorTangent> {
        VectorTangent::new(space, self.value.clone(), self.rates.transpose())
    }
    /// The linear image `A x + b`.
    pub fn linear(&self, matrix: &Mat, offset: &Vector) -> Self {
        Self { value: matrix * &self.value + offset, rates: matrix * &self.rates }
    }
    /// The numbers one after the other.
    pub fn join(parts: &[&Self]) -> Self {
        let values: Vec<f64> = parts.iter().flat_map(|p| p.value.iter().copied()).collect();
        let count = parts.first().map_or(0, |p| p.count());
        Self { value: Vector::from_vec(values), rates: mat::vstack(&parts.iter().map(|p| &p.rates).collect::<Vec<_>>(), count) }
    }
    pub(crate) fn rows(&self, rows: &[usize]) -> Self {
        Self { value: self.value.select_rows(rows), rates: self.rates.select_rows(rows) }
    }
}
impl From<&VectorTangent> for Numbers {
    fn from(x: &VectorTangent) -> Self {
        Self { value: x.value().clone(), rates: x.rates().transpose() }
    }
}

impl VectorStates {
    pub fn new(dimension: usize) -> Self {
        Self { dimension }
    }
}
impl StateSpace for VectorStates {
    type State = Vector;
    type Tangent = Numbers;
    fn dimension(&self) -> usize {
        self.dimension
    }
    fn check(&self, x: Vector) -> Result<Vector> {
        if x.len() != self.dimension {
            return value_err(format!("expected {} numbers", self.dimension));
        }
        Ok(x)
    }
    fn move_by(&self, x: &Vector, change: &Vector) -> Result<Vector> {
        Ok(x + change)
    }
    fn difference(&self, x: &Vector, y: &Vector) -> Result<Vector> {
        Ok(y - x)
    }
    fn with_rates(&self, x: &Vector, rates: &Mat) -> Result<Numbers> {
        Numbers::new(x.clone(), rates.clone())
    }
    fn read_rates(&self, x: &Numbers) -> Result<(Vector, Mat)> {
        Ok((self.check(x.value.clone())?, x.rates.clone()))
    }
    fn move_derivative(&self, _: &Vector, _: &Vector) -> Result<Mat> {
        Ok(mat::eye(self.dimension))
    }
    fn start_derivative(&self, _: &Vector, _: &Vector) -> Result<Mat> {
        Ok(-mat::eye(self.dimension))
    }
    fn is_flat(&self) -> bool {
        true
    }
}
