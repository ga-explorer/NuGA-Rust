//! Replays results of NuGApy: a JSON file has a list of cases `{"name", "in", "out"}`.
#![allow(dead_code)]
use std::cell::RefCell;
use std::collections::BTreeSet;

use nuga::algebra::Multivector;
use nuga::calculus::spaces::*;
use nuga::calculus::ScalarJet;
use nuga::{Bivector, Mat, Similitude, Subspace, Vector};
use serde_json::Value;

pub struct Case {
    pub name: String,
    input: Value,
    out: Value,
    seen: RefCell<BTreeSet<String>>,
    failures: RefCell<Vec<String>>,
}

/// Calls `run` for every case of a file, and fails if a result differs, or if an expected result was not compared.
pub fn replay(file: &str, run: impl Fn(&Case)) {
    let path = format!("{}/../../fixtures/{file}.json", env!("CARGO_MANIFEST_DIR"));
    let cases: Vec<Value> = serde_json::from_str(&std::fs::read_to_string(&path).expect(&path)).unwrap();
    let mut failures = vec![];
    for (i, c) in cases.into_iter().enumerate() {
        let case = Case {
            name: c["name"].as_str().unwrap().to_string(),
            input: c["in"].clone(),
            out: c["out"].clone(),
            seen: Default::default(),
            failures: Default::default(),
        };
        run(&case);
        let seen = case.seen.borrow();
        let missing: Vec<&String> = case.out.as_object().unwrap().keys().filter(|k| !seen.contains(*k)).collect();
        failures.extend(case.failures.borrow().iter().map(|f| format!("case {i} {}: {f}", case.name)));
        if !missing.is_empty() {
            failures.push(format!("case {i} {}: not compared: {missing:?}", case.name));
        }
    }
    assert!(failures.is_empty(), "{} differences\n{}", failures.len(), failures.join("\n"));
}

pub fn flat(v: &Value) -> Vec<f64> {
    match v {
        Value::Array(a) => a.iter().flat_map(flat).collect(),
        Value::Object(o) => o.values().flat_map(flat).collect(),
        Value::Number(x) => vec![x.as_f64().unwrap()],
        Value::Bool(b) => vec![*b as u8 as f64],
        Value::Null => vec![f64::NAN],
        Value::String(_) => vec![],
    }
}
pub fn matrix(v: &Value) -> Mat {
    let rows: Vec<Vec<f64>> = v.as_array().unwrap().iter().map(flat).collect();
    let n = rows.first().map_or(0, Vec::len);
    Mat::from_fn(rows.len(), n, |i, j| rows[i][j])
}

/// The space of a description `{"kind", …}`.
pub fn space(v: &Value) -> nuga::Space {
    use nuga::Space;
    let sizes: Vec<usize> = flat(&v["signature"]).iter().map(|x| *x as usize).collect();
    match v["kind"].as_str().unwrap() {
        "euclidean" => Space::euclidean(v["n"].as_u64().unwrap() as usize),
        "signature" => Space::canonical_from_signature(sizes[0], sizes[1], sizes[2], None),
        "witt" => Space::witt(sizes[0], sizes[1]),
        "metric" => Space::sylvester_from_metric(&matrix(&v["metric"])),
        kind => panic!("unknown space {kind}"),
    }
    .unwrap()
}
fn collect_matrices(v: &Value, out: &mut Vec<Mat>) {
    if v[0][0].is_array() {
        v.as_array().unwrap().iter().for_each(|x| collect_matrices(x, out));
    } else {
        out.push(matrix(v));
    }
}

impl Case {
    /// The matrices of a stack of any depth.
    pub fn matrices(&self, key: &str) -> Vec<Mat> {
        let mut out = vec![];
        collect_matrices(self.get(key), &mut out);
        out
    }
    pub fn get(&self, key: &str) -> &Value {
        assert!(!self.input[key].is_null(), "no input {key}");
        &self.input[key]
    }
    pub fn has(&self, key: &str) -> bool {
        !self.input[key].is_null()
    }
    pub fn expects(&self, key: &str) -> bool {
        !self.out[key].is_null()
    }
    pub fn number(&self, key: &str) -> f64 {
        self.get(key).as_f64().unwrap()
    }
    pub fn integer(&self, key: &str) -> usize {
        self.get(key).as_u64().unwrap() as usize
    }
    pub fn text(&self, key: &str) -> &str {
        self.get(key).as_str().unwrap()
    }
    pub fn list(&self, key: &str) -> Vec<f64> {
        flat(self.get(key))
    }
    pub fn vector(&self, key: &str) -> Vector {
        Vector::from_vec(self.list(key))
    }
    pub fn matrix(&self, key: &str) -> Mat {
        matrix(self.get(key))
    }
    /// Compares a result, relative to its largest expected number or 1.
    pub fn check(&self, key: &str, actual: impl Plain, tolerance: f64) {
        self.seen.borrow_mut().insert(key.to_string());
        let (actual, expected) = (actual.plain(), flat(&self.out[key]));
        let scale = expected.iter().filter(|x| x.is_finite()).fold(1.0f64, |m, x| m.max(x.abs()));
        let error = actual.iter().zip(&expected).map(|(a, b)| if a == b || a.is_nan() && b.is_nan() { 0.0 } else { (a - b).abs() / scale }).fold(0.0, f64::max);
        if actual.len() != expected.len() || !(error <= tolerance) {
            let head = |v: &[f64]| format!("{:?}{}", &v[..v.len().min(8)], if v.len() > 8 { "…" } else { "" });
            self.failures.borrow_mut().push(format!("{key}: error {error:.2e}, {} numbers {} instead of {} {}", actual.len(), head(&actual), expected.len(), head(&expected)));
        }
    }
    /// As `check`, for a result that is an error in NuGApy when the expected value is the string "error".
    pub fn check_result<T: Plain>(&self, key: &str, actual: nuga::Result<T>, tolerance: f64) {
        match (self.out[key].as_str() == Some("error"), actual) {
            (true, Err(_)) => {
                self.seen.borrow_mut().insert(key.to_string());
            }
            (true, Ok(_)) => self.failures.borrow_mut().push(format!("{key}: an error was expected")),
            (false, Ok(value)) => self.check(key, value, tolerance),
            (false, Err(e)) => self.failures.borrow_mut().push(format!("{key}: {e}")),
        }
    }
}

/// The numbers of a result, matrices by rows.
pub trait Plain {
    fn plain(&self) -> Vec<f64>;
}
impl Plain for f64 {
    fn plain(&self) -> Vec<f64> {
        vec![*self]
    }
}
impl Plain for bool {
    fn plain(&self) -> Vec<f64> {
        vec![*self as u8 as f64]
    }
}
impl Plain for usize {
    fn plain(&self) -> Vec<f64> {
        vec![*self as f64]
    }
}
impl Plain for Mat {
    fn plain(&self) -> Vec<f64> {
        self.transpose().as_slice().to_vec()
    }
}
impl Plain for Vector {
    fn plain(&self) -> Vec<f64> {
        self.as_slice().to_vec()
    }
}
impl Plain for Multivector {
    fn plain(&self) -> Vec<f64> {
        self.to_array(None).unwrap()
    }
}
impl Plain for Similitude {
    fn plain(&self) -> Vec<f64> {
        self.get_similarity_matrix().unwrap().plain()
    }
}
impl Plain for Bivector {
    fn plain(&self) -> Vec<f64> {
        self.coefficients_matrix().plain()
    }
}
/// A blade as its grade and its coordinates in the exterior algebra.
impl Plain for Subspace {
    fn plain(&self) -> Vec<f64> {
        let x = nuga::algebra::from_subspace(self).unwrap();
        let mut out = vec![self.grade() as f64];
        out.extend(x.to_array(Some(self.space().dimensions())).unwrap());
        out
    }
}
impl<T: Plain> Plain for Vec<T> {
    fn plain(&self) -> Vec<f64> {
        self.iter().flat_map(T::plain).collect()
    }
}
impl<T: Plain> Plain for [T] {
    fn plain(&self) -> Vec<f64> {
        self.iter().flat_map(T::plain).collect()
    }
}
impl<T: Plain + ?Sized> Plain for &T {
    fn plain(&self) -> Vec<f64> {
        (**self).plain()
    }
}
impl<A: Plain, B: Plain> Plain for (A, B) {
    fn plain(&self) -> Vec<f64> {
        let mut out = self.0.plain();
        out.extend(self.1.plain());
        out
    }
}

macro_rules! plain_parts {
    ($($type:ty: |$x:ident| $parts:expr;)*) => { $(impl Plain for $type {
        fn plain(&self) -> Vec<f64> {
            let $x = self;
            $parts.concat()
        }
    })* };
}
plain_parts! {
    ScalarJet: |x| [x.coefficients()];
    VectorTangent: |x| [x.value().plain(), x.rates().plain()];
    BivectorTangent: |x| [x.value().plain(), x.rates().to_vec().plain()];
    SubspaceTangent: |x| [x.value().plain(), (1..=x.count()).map(|k| x.derivative(k)).collect::<Vec<_>>().plain()];
    SimilitudeTangent: |x| [x.value().plain(), (1..=x.count()).map(|k| x.derivative(k)).collect::<Vec<_>>().plain()];
    QuadraticSubspaceRate: |x| [x.to_multivector().unwrap().to_array(Some(x.subspace().space_dimensions())).unwrap()];
    QuadraticSimilitudeRate: |x| [x.similarity_matrix_rate().unwrap().plain()];
}
