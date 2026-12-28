//! The mean of several linear maps (port of `outermorphisms/means.py`).
use super::derivation::principal_logarithm;
use super::outermorphism::{same_metric, Outermorphism};
use crate::error::{value_err, Result};
use crate::filtering::gaussian::weighted_mean;
use crate::filtering::VersorStates;
use crate::kernels::linalg::matrix_exponential;
use crate::mat::{Mat, Vector};
use crate::Similitude;

const ROUNDING: f64 = 1e-14;
const STALLED: f64 = 1e-9;
const MAX_ITERATIONS: usize = 200;

/// The mean of the versors, with the geometric mean of the scaling factors. None if the space or the maps do not allow it.
fn mean_of_similitudes(maps: &[&Outermorphism], w: &Vector) -> Option<Outermorphism> {
    let space = maps[0].input_space();
    let versors: Vec<Similitude> = maps.iter().map(|f| f.try_to_similitude()).collect::<Option<_>>()?;
    let unit = |v: &Similitude| space.similitude_from_isometry_matrix(&v.get_isometry_matrix(), 1.0).ok();
    let units: Vec<Similitude> = versors.iter().map(unit).collect::<Option<_>>()?;
    let (mean, changes) = weighted_mean(&VersorStates::new(space), &units, w).ok()?;
    // The columns are the changes to the units times the roots of their weights.
    if (&changes * w.map(f64::sqrt)).norm() > STALLED * changes.norm().max(ROUNDING) {
        return None;
    }
    let factor = w.iter().zip(&versors).map(|(k, v)| k * v.scaling_factor().ln()).sum::<f64>().exp();
    let result = Outermorphism::from_similitude(&space.similitude_from_isometry_matrix(&mean.get_isometry_matrix(), factor).ok()?, None).ok()?;
    Outermorphism::create(space, Some(maps[0].output_space()), result.matrix().clone(), Some(result.inverse().ok()?.matrix().clone())).ok()
}

pub(super) fn mean(maps: &[&Outermorphism], weights: Option<&[f64]>) -> Result<Outermorphism> {
    let Some(first) = maps.first() else { return value_err("The mean needs at least one map.") };
    let w = weights.map_or_else(|| Vector::repeat(maps.len(), 1.0), Vector::from_column_slice);
    let total = w.sum();
    if w.len() != maps.len() || !w.iter().all(|x| *x >= 0.0) || !(total > 0.0 && total.is_finite()) {
        return value_err("Expected one weight for each map. The weights must not be negative.");
    }
    let w = w / total;
    let (x, y) = (first.input_space(), first.output_space());
    if !maps.iter().all(|f| same_metric(f.input_space(), x) && same_metric(f.output_space(), y)) {
        return value_err("The maps must have the same input space and the same output space.");
    }
    if !maps.iter().all(|f| f.is_invertible()) {
        return value_err("All maps must be invertible.");
    }
    if let Some(result) = mean_of_similitudes(maps, &w) {
        return Ok(result);
    }
    let (mut m, mut last) = (maps[w.imax()].clone(), f64::INFINITY);
    for _ in 0..MAX_ITERATIONS {
        let (mut step, mut size) = (Mat::zeros(x.dimensions(), x.dimensions()), 0.0f64);
        for (k, f) in w.iter().zip(maps) {
            let log = principal_logarithm(&Outermorphism::operator(x, m.solve_many(f.matrix())?, None)?)?;
            size = size.max(log.norm());
            step += log * *k;
        }
        let change = step.norm();
        // The logarithms have rounding errors, so the steps stop to become smaller at some point.
        if change <= ROUNDING * size || (change <= STALLED * size.max(1.0) && change >= last) {
            return Ok(m);
        }
        m = Outermorphism::create(x, Some(y), m.matrix() * matrix_exponential(&step)?, None)?;
        last = change;
    }
    value_err("The iteration for the mean did not converge, because the maps are too far apart.")
}
