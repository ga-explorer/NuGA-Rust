//! Port of `nuga/tolerances.py`.
pub const MACHINE_EPSILON: f64 = 2.220446049250313e-16;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Tolerances {
    pub dimensions: usize,
    pub zero: f64,
    pub geometric: f64,
    pub equivalence: f64,
    pub convergence: f64,
    pub rank: f64,
}

impl Default for Tolerances {
    fn default() -> Self {
        Tolerances { dimensions: 1, zero: 1e-12, geometric: 1e-9, equivalence: 1e-10, convergence: 1e-13, rank: 1e-10 }
    }
}

impl Tolerances {
    pub fn from_dimensions(dimensions: usize, zero_tolerance: Option<f64>) -> Self {
        let mut t = Tolerances { dimensions, ..Default::default() };
        if let Some(z) = zero_tolerance {
            t.zero = z;
        }
        t
    }
    pub fn set_dimensions(&self, dimensions: usize) -> Self {
        Tolerances { dimensions, ..*self }
    }
    pub fn is_valid(&self) -> bool {
        [self.zero, self.geometric, self.equivalence, self.convergence, self.rank]
            .iter()
            .all(|v| v.is_finite() && *v > 0.0)
    }
    pub fn metric_check_tolerance(&self, n: Option<usize>) -> f64 {
        let n = n.unwrap_or(self.dimensions);
        self.geometric.max(64.0 * MACHINE_EPSILON * (n.max(1) as f64))
    }
}

/// Tolerances of the quadratic forms of `nuga/algebra`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CliffordTolerances {
    pub zero: f64,
    pub equivalence: f64,
}

impl Default for CliffordTolerances {
    fn default() -> Self {
        CliffordTolerances { zero: 1e-12, equivalence: 1e-10 }
    }
}

impl CliffordTolerances {
    pub fn from_dimensions(n: usize) -> Self {
        let scale = n.max(1) as f64;
        CliffordTolerances { zero: 1e-12 * scale, equivalence: 1e-10 * scale }
    }
}
