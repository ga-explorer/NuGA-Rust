//! Quadrature rules for intervals, boxes, periodic coordinates and simplices (port of `calculus/integration/quadrature.py`).
use crate::error::{value_err, Result};

/// Points and weights of an integral over a box `[0, 1]^m` or over the simplex `u_i ≥ 0, Σ u_i ≤ 1`. All weights are positive.
#[derive(Clone, Debug)]
pub struct QuadratureRule {
    /// The coordinates of every node.
    pub nodes: Vec<Vec<f64>>,
    /// One weight for each node.
    pub weights: Vec<f64>,
}

/// The Legendre polynomial of degree n and its derivative.
fn legendre(n: usize, x: f64) -> (f64, f64) {
    let (mut a, mut b) = (1.0, x);
    for k in 2..=n {
        let k = k as f64;
        (a, b) = (b, ((2.0 * k - 1.0) * x * b - (k - 1.0) * a) / k);
    }
    (b, n as f64 * (x * b - a) / (x * x - 1.0))
}

impl QuadratureRule {
    /// The rule of Gauss and Legendre on [0, 1]. It is exact for polynomials up to the degree `2·count − 1`.
    pub fn gauss_legendre(count: usize) -> Result<Self> {
        if !(1..=1000).contains(&count) {
            return value_err("the number of nodes must be between 1 and 1000");
        }
        let (mut nodes, mut weights) = (vec![vec![0.0]; count], vec![0.0; count]);
        for i in 0..count.div_ceil(2) {
            let mut x = (std::f64::consts::PI * (i as f64 + 0.75) / (count as f64 + 0.5)).cos();
            for _ in 0..100 {
                let (p, d) = legendre(count, x);
                x -= p / d;
                if (p / d).abs() <= 1e-15 {
                    break;
                }
            }
            if 2 * i + 1 == count {
                x = 0.0;
            }
            let d = legendre(count, x).1;
            nodes[i][0] = 0.5 * (1.0 - x);
            nodes[count - 1 - i][0] = 0.5 * (1.0 + x);
            weights[i] = 1.0 / ((1.0 - x * x) * d * d);
            weights[count - 1 - i] = weights[i];
        }
        Ok(QuadratureRule { nodes, weights })
    }
    /// Equal weights at equal distances, for a function whose period is the interval. It is exact for trigonometric polynomials up to the degree
    /// `count − 1`, and it converges faster than any power for a smooth function.
    pub fn periodic(count: usize) -> Result<Self> {
        if count == 0 {
            return value_err("the rule needs at least one node");
        }
        let n = count as f64;
        Ok(QuadratureRule { nodes: (0..count).map(|i| vec![(i as f64 + 0.5) / n]).collect(), weights: vec![1.0 / n; count] })
    }
    /// The rule on the product of the domains. The first coordinate changes slowest.
    pub fn product(rules: &[Self]) -> Self {
        let mut out = QuadratureRule { nodes: vec![vec![]], weights: vec![1.0] };
        for r in rules {
            let (mut nodes, mut weights) = (vec![], vec![]);
            for (x, w) in out.nodes.iter().zip(&out.weights) {
                for (y, v) in r.nodes.iter().zip(&r.weights) {
                    nodes.push([x.as_slice(), y].concat());
                    weights.push(w * v);
                }
            }
            out = QuadratureRule { nodes, weights };
        }
        out
    }
    /// A rule on the simplex with `count^dimension` nodes, exact for polynomials up to the total degree `2·count − dimension`.
    ///
    /// It is the Gauss rule of a box that is mapped to the simplex, so the nodes are not symmetric in the corners.
    pub fn simplex(dimension: usize, count: usize) -> Result<Self> {
        if dimension == 0 {
            return value_err("a simplex needs at least one dimension");
        }
        let mut rule = Self::product(&vec![Self::gauss_legendre(count)?; dimension]);
        for (x, w) in rule.nodes.iter_mut().zip(&mut rule.weights) {
            let mut rest = 1.0;
            for u in x {
                let scale = rest;
                rest *= 1.0 - *u;
                *u *= scale;
                *w *= scale;
            }
        }
        Ok(rule)
    }
}
