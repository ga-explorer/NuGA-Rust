//! Port of `nuga/bivectors/plane_exponential.py`.
use crate::error::{value_err, Result};
use crate::kernels::utils as U;

pub const NEAR_NULL_PLANE_RATIO: f64 = 1.0 / 32.0;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PlaneExponentialKind {
    Identity,
    ReflectionPair,
    ClosedForm,
}

#[derive(Debug, Clone, Copy)]
pub struct PlaneExponential {
    pub kind: PlaneExponentialKind,
    pub n1u: f64,
    pub n1v: f64,
    pub n2u: f64,
    pub n2v: f64,
    pub f1: f64,
    pub f2: f64,
}

impl PlaneExponential {
    fn of(kind: PlaneExponentialKind) -> Self {
        PlaneExponential { kind, n1u: 0.0, n1v: 0.0, n2u: 0.0, n2v: 0.0, f1: 0.0, f2: 0.0 }
    }

    pub fn analyze(g11: f64, g12: f64, g22: f64, euclidean_scale: f64, metric_entry_scale: f64, weight: f64) -> Result<Self> {
        if ![g11, g12, g22, weight].iter().all(|x| x.is_finite()) {
            return value_err("Bivector basis or weight is not finite.");
        }
        if weight == 0.0 || !(euclidean_scale > 0.0) {
            return Ok(Self::of(PlaneExponentialKind::Identity));
        }
        let det = U::determinant_2x2_symmetric(g11, g22, g12);
        let elliptic = det > 0.0;
        let mean = 0.5 * (g11 + g22);
        let radius = (0.5 * (g11 - g22)).hypot(g12);
        let pivot_first = mean >= 0.0;
        let lambda_p = if pivot_first { mean + radius } else { mean - radius };
        if !(lambda_p.abs() > NEAR_NULL_PLANE_RATIO * metric_entry_scale * euclidean_scale) {
            let phi = weight.abs() * det.abs().sqrt();
            let f1 = if elliptic { U::sinc(phi) } else { U::sinhc(phi) };
            let half = if elliptic { U::sinc(0.5 * phi) } else { U::sinhc(0.5 * phi) };
            let f2 = 0.5 * half * half;
            if !f1.is_finite() || !f2.is_finite() {
                return value_err("exp of the bivector overflows double precision.");
            }
            return Ok(PlaneExponential { f1, f2, ..Self::of(PlaneExponentialKind::ClosedForm) });
        }
        let theta = 0.5 * (2.0 * g12).atan2(g11 - g22);
        let (s, c) = theta.sin_cos();
        let (pu, pv, qu, qv, orientation) = if pivot_first { (c, s, -s, c, 1.0) } else { (-s, c, c, s, -1.0) };
        let r_p = lambda_p.abs().sqrt();
        let sigma_p = if lambda_p > 0.0 { 1.0 } else { -1.0 };
        let half_angle = 0.25 * orientation * weight * det.abs().sqrt();
        let (ch, sc) = if elliptic { (half_angle.cos(), U::sinc(half_angle)) } else { (U::cs_cosh(half_angle), U::sinhc(half_angle)) };
        let kappa = sigma_p * 0.25 * orientation * weight * r_p * sc;
        let head_u = ch * pu / r_p;
        let head_v = ch * pv / r_p;
        let (n1u, n1v, n2u, n2v) = (head_u - kappa * qu, head_v - kappa * qv, head_u + kappa * qu, head_v + kappa * qv);
        if ![n1u, n1v, n2u, n2v].iter().all(|x| x.is_finite()) {
            return value_err("exp of the bivector overflows double precision.");
        }
        Ok(PlaneExponential { kind: PlaneExponentialKind::ReflectionPair, n1u, n1v, n2u, n2v, f1: 0.0, f2: 0.0 })
    }
}
