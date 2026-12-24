//! Python-equivalence fixture runner (feature `harness`).
//!
//! `tools/gen_fixtures.py` records NuGApy outputs for seeded inputs; [`check_case`] replays one
//! case through this crate and compares every recorded value. The same code runs natively
//! (`cargo test --test equivalence`), in WASM (`checkCases` in the TypeScript package) and on
//! the website's equivalence page, so all three report identical numbers.
use crate::spaces::factories::combinations;
use crate::{Mat, Result, Space, Subspace, Vector};
use serde_json::{json, Map, Value};

mod operators;

/// Default relative tolerance: `|rust - python| <= RTOL * max(1, max|python|)`.
pub const RTOL: f64 = 1e-8;

fn num(v: &Value) -> f64 {
    match v {
        Value::Number(n) => n.as_f64().unwrap_or(f64::NAN),
        Value::String(s) if s == "NaN" => f64::NAN,
        Value::String(s) if s == "Infinity" => f64::INFINITY,
        Value::String(s) if s == "-Infinity" => f64::NEG_INFINITY,
        _ => f64::NAN,
    }
}
fn fnum(x: f64) -> Value {
    if x.is_nan() {
        json!("NaN")
    } else if x.is_infinite() {
        json!(if x > 0.0 { "Infinity" } else { "-Infinity" })
    } else {
        json!(x)
    }
}
fn vecv(v: &Value) -> Vector {
    Vector::from_vec(v.as_array().map(|a| a.iter().map(num).collect()).unwrap_or_default())
}
/// Row-major nested list → matrix. `rows_hint` covers the `n x 0` case (empty rows).
fn matv(v: &Value, rows_hint: usize) -> Mat {
    let rows = v.as_array().cloned().unwrap_or_default();
    if rows.is_empty() {
        return Mat::zeros(rows_hint, 0);
    }
    let r = rows.len();
    let c = rows[0].as_array().map(|a| a.len()).unwrap_or(0);
    Mat::from_fn(r, c, |i, j| num(&rows[i][j]))
}
fn jm(m: &Mat) -> Value {
    Value::Array((0..m.nrows()).map(|i| Value::Array((0..m.ncols()).map(|j| fnum(m[(i, j)])).collect())).collect())
}
fn jv(v: &Vector) -> Value {
    Value::Array(v.iter().map(|&x| fnum(x)).collect())
}
fn plucker(s: &Subspace, n: usize) -> Value {
    let k = s.subspace_dimensions();
    let d = s.get_ga_basis_scalar_dictionary(1.0);
    let coords: Vec<Value> = combinations(n, k).into_iter().map(|c| fnum(d.iter().find(|(kk, _)| *kk == c).map(|t| t.1).unwrap_or(0.0))).collect();
    json!({"grade": k, "coords": coords})
}
fn err_value(e: &crate::NugaError) -> Value {
    json!({"error": format!("{:?}", e).split('(').next().unwrap_or("Error"), "message": e.to_string()})
}
fn wrap(r: Result<Value>) -> Value {
    r.unwrap_or_else(|e| err_value(&e))
}

pub fn build_space(spec: &Value) -> Result<Space> {
    let f = spec["family"].as_str().unwrap_or("");
    let n = spec["n"].as_u64().unwrap_or(0) as usize;
    match f {
        "grassmann" => Space::grassmann(n),
        "euclidean" => Space::euclidean(n),
        "canonical" => Space::canonical(vecv(&spec["eta"]).as_slice()),
        "sylvester" => {
            let m = &spec["metric"];
            Space::sylvester_from_metric(&matv(m, 0))
        }
        "witt" => Space::witt(spec["p"].as_u64().unwrap_or(0) as usize, spec["q"].as_u64().unwrap_or(0) as usize),
        other => Err(crate::NugaError::Value(format!("unknown family {other}"))),
    }
}

/// Evaluate one fixture case with this crate. Returns the same shape as the Python `out`.
pub fn evaluate(case: &Value) -> Value {
    let space = match build_space(&case["space"]) {
        Ok(s) => s,
        Err(e) => return err_value(&e),
    };
    let n = space.dimensions();
    let inp = &case["in"];
    let op = case["op"].as_str().unwrap_or("");
    let r: Result<Value> = (|| -> Result<Value> {
        Ok(match op {
            "space.inner_product" => {
                let (u, v) = (vecv(&inp["u"]), vecv(&inp["v"]));
                json!({"value": fnum(space.inner_product(&u, &v)?), "nsq_u": fnum(space.norm_squared(&u)?)})
            }
            "space.inverse_pseudoscalar_weight" => json!({"value": fnum(space.inverse_pseudoscalar_weight())}),
            "subspace.basic" => {
                let s = space.subspace(&matv(&inp["basis"], n), num(&inp["weight"]), false)?;
                json!({"blade": plucker(&s, n), "magnitude_squared": fnum(s.magnitude_squared()), "squared": fnum(s.squared()),
                       "projection": jm(&s.get_projection_matrix()), "is_null": s.is_null()})
            }
            "subspace.project" => {
                let s = space.subspace(&matv(&inp["basis"], n), num(&inp["weight"]), false)?;
                let x = vecv(&inp["x"]);
                json!({"project": jv(&s.project_vector(&x)?), "reject": jv(&s.reject_vector(&x)?)})
            }
            "subspace.dual" => {
                let s = space.subspace(&matv(&inp["basis"], n), num(&inp["weight"]), false)?;
                json!({"dual": wrap(s.ga_dual(1.0).map(|d| plucker(&d, n))), "undual": plucker(&s.ga_undual(1.0)?, n),
                       "complement": plucker(&s.complement(1.0)?, n), "hodge": plucker(&s.hodge_dual(1.0)?, n)})
            }
            "subspace.text" => {
                let s = space.subspace(&matv(&inp["basis"], n), num(&inp["weight"]), false)?;
                json!({"text": s.to_ga_text(None)})
            }
            "subspace.binary" => {
                let a = space.subspace(&matv(&inp["a"], n), num(&inp["wa"]), false)?;
                let b = space.subspace(&matv(&inp["b"], n), num(&inp["wb"]), false)?;
                json!({"op": plucker(&a.ga_op(&b)?, n), "lcp": plucker(&a.left_contraction(&b)?, n), "rcp": plucker(&a.right_contraction(&b)?, n),
                       "sp": fnum(a.inner_product(&b)?), "join_proj": jm(&a.join(&b)?.get_projection_matrix()), "meet_proj": jm(&a.meet(&b)?.get_projection_matrix())})
            }
            "subspace.angles" => {
                let a = space.subspace(&matv(&inp["a"], n), 1.0, false)?;
                let b = space.subspace(&matv(&inp["b"], n), 1.0, false)?;
                let mut ang = a.get_principal_angles(&b)?;
                ang.sort_by(|x, y| x.partial_cmp(y).unwrap_or(std::cmp::Ordering::Equal));
                json!({"angles": Value::Array(ang.into_iter().map(fnum).collect()), "gap": fnum(a.get_gap_distance(&b)?), "geodesic": fnum(a.get_geodesic_distance(&b)?)})
            }
            "bivector.basic" => {
                let b = space.bivector(&matv(&inp["c"], n))?;
                let x = vecv(&inp["x"]);
                json!({"norm_squared": fnum(b.norm_squared()), "generator": jm(b.generator_matrix()), "exp": jm(&b.exp_as_matrix()?),
                       "exp_sim": jm(&b.exp()?.get_isometry_matrix()), "apply": jv(&b.apply_exponential(0.7, &x)?),
                       "project": jv(&b.project_vector(&x)?), "pfaffian": fnum(b.pfaffian_value()), "simple": b.is_simple_blade()})
            }
            "bivector.blades" => {
                let b = space.bivector(&matv(&inp["c"], n))?;
                let blades = b.decompose_to_blades()?;
                let mut sum = Mat::zeros(n, n);
                for s in &blades {
                    sum += s.get_bivector_matrix()?;
                }
                json!({"sum": jm(&sum), "count": blades.len()})
            }
            "bivector.binary" => {
                let (ca, cb) = (matv(&inp["a"], n), matv(&inp["b"], n));
                let (a, b) = (space.bivector(&ca)?, space.bivector(&cb)?);
                json!({"inner": fnum(a.inner_product(&b)?), "commutator": jm(a.commutator(&b)?.coefficients_matrix()),
                       "bch": jm(space.bivector(&(&ca * 0.3))?.bch_combinator(&space.bivector(&(&cb * 0.3))?)?.coefficients_matrix())})
            }
            "similitude.basic" => {
                let s = space.similitude(&matv(&inp["normals"], n), num(&inp["s"]))?;
                let y = vecv(&inp["y"]);
                let sb = space.subspace(&matv(&inp["sb"], n), 1.0, false)?;
                json!({"iso": jm(&s.get_isometry_matrix()), "map": jv(&s.map_vector(&y)?), "inv_iso": jm(&s.get_inverse()?.get_isometry_matrix()),
                       "map_sub": plucker(&s.map_subspace(&sb)?, n), "identity": s.is_in_identity_component(),
                       "map_biv": jm(s.map_bivector(&space.bivector(&matv(&inp["c"], n))?)?.coefficients_matrix())})
            }
            "similitude.log" => json!({"log_gen": jm(&space.bivector(&matv(&inp["c"], n))?.exp()?.get_logarithm_matrix()?)}),
            "space.from_isometry" => {
                let rot = space.bivector(&matv(&inp["c"], n))?.exp_as_matrix()?;
                json!({"iso": jm(&space.similitude_from_isometry_matrix(&rot, 1.0)?.get_isometry_matrix())})
            }
            other => return operators::evaluate(other, inp, &space).unwrap_or_else(|| extended(other, inp, n)),
        })
    })();
    wrap(r)
}

/// Result of comparing one case.
#[derive(Debug, Clone)]
pub struct CaseReport {
    pub id: String,
    pub op: String,
    pub pass: bool,
    /// Largest relative error over every compared number (0 for exact matches).
    pub max_rel_error: f64,
    pub detail: String,
}

fn max_abs_json(v: &Value) -> f64 {
    match v {
        Value::Array(a) => a.iter().map(max_abs_json).fold(0.0, f64::max),
        Value::Object(o) => o.values().map(max_abs_json).fold(0.0, f64::max),
        Value::Number(_) | Value::String(_) => {
            let x = num(v);
            if x.is_finite() {
                x.abs()
            } else {
                0.0
            }
        }
        _ => 0.0,
    }
}

fn compare(path: &str, exp: &Value, got: &Value, scale: f64, rtol: f64, worst: &mut f64, problems: &mut Vec<String>) {
    match (exp, got) {
        (Value::Object(e), _) if e.contains_key("error") => {
            if !got.get("error").is_some() {
                problems.push(format!("{path}: Python raised {} but Rust returned a value", e["error"]));
            }
        }
        (_, Value::Object(g)) if g.contains_key("error") => {
            problems.push(format!("{path}: Rust raised {}: {}", g["error"], g.get("message").and_then(|m| m.as_str()).unwrap_or("")));
        }
        (Value::Object(e), Value::Object(g)) => {
            let local = max_abs_json(exp).max(1.0);
            for (k, ev) in e {
                if k == "message" {
                    continue;
                }
                match g.get(k) {
                    Some(gv) => compare(&format!("{path}.{k}"), ev, gv, local, rtol, worst, problems),
                    None => problems.push(format!("{path}.{k}: missing in Rust output")),
                }
            }
        }
        (Value::Array(e), Value::Array(g)) => {
            if e.len() != g.len() {
                problems.push(format!("{path}: length {} (Python) vs {} (Rust)", e.len(), g.len()));
                return;
            }
            for (i, (ev, gv)) in e.iter().zip(g).enumerate() {
                compare(&format!("{path}[{i}]"), ev, gv, scale, rtol, worst, problems);
            }
        }
        (Value::Bool(a), Value::Bool(b)) => {
            if a != b {
                problems.push(format!("{path}: {a} (Python) vs {b} (Rust)"));
            }
        }
        (Value::String(a), Value::String(b)) if !matches!(a.as_str(), "NaN" | "Infinity" | "-Infinity") => {
            if a != b {
                problems.push(format!("{path}: {a:?} (Python) vs {b:?} (Rust)"));
            }
        }
        _ => {
            let (a, b) = (num(exp), num(got));
            if a.is_nan() && b.is_nan() || a == b {
                return;
            }
            let rel = (a - b).abs() / scale;
            if rel > *worst || rel.is_nan() {
                *worst = if rel.is_nan() { f64::INFINITY } else { rel };
            }
            // Principal angles come from acos/asin near ±1, where a round-off δ in the cosine
            // becomes ~sqrt(2δ) in the angle: both libraries only determine them to ~sqrt(eps).
            let tol = if path.contains(".angles") || path.contains(".geodesic") || path.contains(".gap") { rtol.max(1e-6) } else { rtol };
            if !(rel <= tol) {
                problems.push(format!("{path}: {a} (Python) vs {b} (Rust), rel err {rel:.2e}"));
            }
        }
    }
}

/// Replay one case and compare it with the recorded Python output.
pub fn check_case(case: &Value, rtol: f64) -> CaseReport {
    let got = evaluate(case);
    let exp = &case["out"];
    let mut worst = 0.0;
    let mut problems = vec![];
    compare("out", exp, &got, max_abs_json(exp).max(1.0), rtol, &mut worst, &mut problems);
    CaseReport {
        id: case["id"].as_str().unwrap_or("").to_string(),
        op: case["op"].as_str().unwrap_or("").to_string(),
        pass: problems.is_empty(),
        max_rel_error: worst,
        detail: problems.into_iter().take(4).collect::<Vec<_>>().join("; "),
    }
}

/// Check a whole fixture document; returns a JSON summary (used by WASM and the website).
pub fn check_document(doc_json: &str, rtol: f64) -> String {
    let doc: Value = match serde_json::from_str(doc_json) {
        Ok(v) => v,
        Err(e) => return json!({"error": e.to_string()}).to_string(),
    };
    let cases = doc["cases"].as_array().cloned().unwrap_or_default();
    let reports: Vec<CaseReport> = cases.iter().map(|c| check_case(c, rtol)).collect();
    let mut by_op: Map<String, Value> = Map::new();
    for r in &reports {
        let e = by_op.entry(r.op.clone()).or_insert_with(|| json!({"cases": 0, "passed": 0, "max_rel_error": 0.0}));
        e["cases"] = json!(e["cases"].as_u64().unwrap() + 1);
        if r.pass {
            e["passed"] = json!(e["passed"].as_u64().unwrap() + 1);
        }
        let m = e["max_rel_error"].as_f64().unwrap_or(0.0).max(r.max_rel_error);
        e["max_rel_error"] = fnum(m);
    }
    let failures: Vec<Value> = reports.iter().filter(|r| !r.pass).map(|r| json!({"id": r.id, "detail": r.detail})).collect();
    let mut errs: Vec<f64> = reports.iter().map(|r| r.max_rel_error).filter(|e| e.is_finite()).collect();
    errs.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let median = errs.get(errs.len() / 2).copied().unwrap_or(0.0);
    json!({
        "cases": reports.len(),
        "passed": reports.iter().filter(|r| r.pass).count(),
        "median_rel_error": fnum(median),
        "max_rel_error": fnum(errs.last().copied().unwrap_or(0.0)),
        "by_op": by_op,
        "failures": failures,
    })
    .to_string()
}

// ============================================================================ extended modules
use crate::algebra::{Multivector, QuadraticForm};
use crate::converters::witt_metric::WittMetricConverter;
use crate::converters::{BilinearSpaceConverter, SymmetricToDiagonalConverter, SymmetricToEuclideanConverter, SymmetricToInertiaConverter};
use crate::geometry::{AffineSubspace, CGaBladeComponents, CGaBladeKind, CGaGeometricSpace, CanonicalCGaGeometricSpace, PGaGeometricSpace, PolarAngle, WittCGaGeometricSpace};

fn kind_name(k: CGaBladeKind) -> &'static str {
    match k {
        CGaBladeKind::Direction => "Direction",
        CGaBladeKind::Tangent => "Tangent",
        CGaBladeKind::Flat => "Flat",
        CGaBladeKind::Round => "Round",
        CGaBladeKind::Undefined => "Undefined",
    }
}
fn decode_record(c: &CGaBladeComponents, n: usize) -> Result<Value> {
    Ok(json!({"kind": kind_name(c.kind), "center": jv(&c.center), "squared_radius": fnum(c.squared_radius),
              "attitude": plucker(&c.get_vga_attitude(false)?, n), "weight": fnum(c.get_weight())}))
}
fn vs(v: &Value) -> Vec<f64> {
    vecv(v).as_slice().to_vec()
}
fn jf(v: &[f64]) -> Value {
    Value::Array(v.iter().map(|&x| fnum(x)).collect())
}
fn rows(v: &Value) -> Vec<Vector> {
    v.as_array().map(|a| a.iter().map(vecv).collect()).unwrap_or_default()
}
fn arr3(v: &[f64]) -> [f64; 3] {
    [v[0], v[1], v[2]]
}
fn sorted_diag(m: &Mat) -> Value {
    let mut d: Vec<f64> = (0..m.nrows()).map(|i| m[(i, i)]).collect();
    d.sort_by(|a, b| a.partial_cmp(b).unwrap());
    jf(&d)
}

fn extended(op: &str, inp: &Value, n: usize) -> Result<Value> {
    let e = Space::euclidean(n)?;
    let cga = || -> Result<CGaGeometricSpace> {
        if inp["layout"].as_str() == Some("witt") { WittCGaGeometricSpace::create(n) } else { CanonicalCGaGeometricSpace::create(n) }
    };
    Ok(match op {
        "cga.encode" => {
            let g = cga()?;
            let m = n + 2;
            let (c, r2) = (vs(&inp["c"]), num(&inp["r2"]));
            let a = e.subspace(&matv(&inp["att"], n), num(&inp["w"]), false)?;
            json!({"point": plucker(&g.point(&c, 1.0)?, m), "sphere": plucker(&g.ipns_hyper_sphere(&c, r2, 1.0)?, m),
                   "opns_round": plucker(&g.opns_round(&c, &a, r2, 1.0)?, m), "ipns_round": plucker(&g.ipns_round(&c, &a, r2, 1.0)?, m),
                   "opns_flat": plucker(&g.opns_flat(&c, &a, 1.0)?, m), "ipns_flat": plucker(&g.ipns_flat(&c, &a, 1.0)?, m),
                   "opns_tangent": plucker(&g.opns_tangent(&c, &a, 1.0)?, m), "opns_direction": plucker(&g.opns_direction(&a, 1.0)?, m)})
        }
        "cga.decode" => {
            let g = cga()?;
            let m = n + 2;
            let (c, r2, x) = (vs(&inp["c"]), num(&inp["r2"]), vs(&inp["x"]));
            let a = e.subspace(&matv(&inp["att"], n), num(&inp["w"]), false)?;
            let mut r = Map::new();
            let blades: Vec<(&str, Subspace, bool)> = vec![
                ("opns_round", g.opns_round(&c, &a, r2, 1.0)?, false),
                ("ipns_round", g.ipns_round(&c, &a, r2, 1.0)?, true),
                ("opns_flat", g.opns_flat(&c, &a, 1.0)?, false),
                ("ipns_flat", g.ipns_flat(&c, &a, 1.0)?, true),
                ("opns_tangent", g.opns_tangent(&c, &a, 1.0)?, false),
                ("ipns_tangent", g.ipns_tangent(&c, &a, 1.0)?, true),
                ("opns_direction", g.opns_direction(&a, 1.0)?, false),
            ];
            for (name, b, ipns) in &blades {
                let d = if *ipns { g.decode_ipns_blade(b, None) } else { g.decode_opns_blade(b, None) };
                r.insert(name.to_string(), wrap(d.and_then(|d| decode_record(&d, n))));
                r.insert(format!("{name}_kind"), json!(kind_name(g.get_blade_kind(b))));
                let w = if *ipns { g.decode_ipns_blade_weight(b) } else { g.decode_opns_blade_weight(b) };
                r.insert(format!("{name}_weight"), wrap(w.map(fnum)));
            }
            r.insert("sphere".into(), wrap(g.decode_ipns_hyper_sphere(&g.ipns_hyper_sphere(&c, r2, 1.0)?).and_then(|d| decode_record(&d, n))));
            let rb = g.opns_round(&c, &a, r2, 1.0)?;
            let fl = g.opns_flat(&c, &a, 1.0)?;
            r.insert("round_distance".into(), fnum(g.opns_round_distance_to_point(&rb, &x)?));
            r.insert("flat_distance".into(), fnum(g.opns_flat_distance_to_point(&fl, &x)?));
            r.insert("ipns_round_distance".into(), fnum(g.ipns_round_distance_to_point(&g.ipns_round(&c, &a, r2, 1.0)?, &x)?));
            r.insert("flat_contains_center".into(), json!(g.opns_flat_contains_point(&fl, &c)?));
            r.insert("normalized_round".into(), plucker(&g.normalize_opns_round(&rb)?, m));
            r.insert("round_to_flat".into(), plucker(&g.opns_round_to_flat(&rb)?, m));
            r.insert("round_to_direction".into(), plucker(&g.opns_round_to_direction(&rb)?, m));
            Value::Object(r)
        }
        "cga.versor" => {
            let g = cga()?;
            let (a, s, c, x, r2) = (vs(&inp["a"]), num(&inp["s"]), vs(&inp["c"]), vs(&inp["x"]), num(&inp["r2"]));
            let p = g.point(&x, 1.0)?.to_vector()?;
            let a3: Vec<f64> = a.iter().map(|v| v * 0.3).collect();
            json!({"translation": jv(&g.translation(&a)?.map_vector(&p)?), "transversion": jv(&g.transversion(&a3)?.map_vector(&p)?),
                   "scaling": jv(&g.scaling(Some(&c), s)?.map_vector(&p)?), "inversion": jv(&g.spherical_inversion(&c, r2.abs())?.map_vector(&p)?),
                   "origin_reflection": jv(&g.origin_reflection()?.map_vector(&p)?), "point_reflection": jv(&g.point_reflection(&c)?.map_vector(&p)?),
                   "hyper_plane_reflection": jv(&g.hyper_plane_reflection(&a, s)?.map_vector(&p)?)})
        }
        "cga.support" => {
            let g = CanonicalCGaGeometricSpace::create(n)?;
            let c = vs(&inp["c"]);
            let a = e.subspace(&matv(&inp["att"], n), 1.0, false)?;
            let comp = g.decode_opns_round(&g.opns_round(&c, &a, num(&inp["r2"]), 1.0)?)?;
            let pts = comp.get_supporting_points(inp["count"].as_u64().unwrap_or(0) as usize, None)?;
            let d = Mat::from_fn(n, pts.len(), |i, j| pts[j][i] - comp.center[i]);
            json!({"gram": jm(&(d.transpose() * &d)), "count": pts.len()})
        }
        "pga.basic" => {
            let g = PGaGeometricSpace::create(n)?;
            let m = n + 1;
            let (p, d, nn, dist, x) = (vs(&inp["p"]), vs(&inp["d"]), vs(&inp["nn"]), num(&inp["dist"]), vecv(&inp["x"]));
            let mut r = json!({"point": plucker(&g.point(&p, 1.0)?, m), "hyper_plane": plucker(&g.hyper_plane(&nn, dist, 1.0)?, m),
                   "line": plucker(&g.line(&p, &d, 1.0)?, m), "translation": jv(&g.translation(&d)?.map_vector(&x)?),
                   "plane_reflection": jv(&g.hyper_plane_reflection(&nn, dist)?.map_vector(&x)?),
                   "point_reflection": jv(&g.point_reflection(&p)?.map_vector(&x)?)});
            if n == 3 {
                let rot = g.euclidean_rotation_around_axis_3d(&arr3(&p), &arr3(&d), PolarAngle::new(num(&inp["ang"])))?;
                r["rotation"] = jv(&rot.map_vector(&x)?);
            }
            r
        }
        "affine.basic" => {
            let a = AffineSubspace::create_from_points(&e, &rows(&inp["pts"]), inp["k"].as_u64().unwrap_or(0) as usize)?;
            json!({"origin": jv(a.origin()), "project": jv(&a.project(&vecv(&inp["q"]))?), "proj": jm(&a.linear_subspace_base().get_projection_matrix())})
        }
        "clifford.basic" => {
            let pqr: Vec<usize> = inp["pqr"].as_array().unwrap().iter().map(|v| v.as_u64().unwrap() as usize).collect();
            let f = QuadraticForm::from_signature(pqr[0], pqr[1], pqr[2])?;
            let a = Multivector::new(&f, &vs(&inp["a"]))?;
            let b = Multivector::new(&f, &vs(&inp["b"]))?;
            let (u, v) = (vs(&inp["u"]), vs(&inp["v"]));
            let (uu, vv) = (Multivector::vector(&f, &u)?, Multivector::vector(&f, &v)?);
            let sig = f.signature();
            json!({"gp": jf(&a.geometric_product(&b)?.coefficients()?), "op": jf(&a.outer_product(&b)?.coefficients()?),
                   "lc": jf(&a.left_contraction(&b)?.coefficients()?), "rc": jf(&a.right_contraction(&b)?.coefficients()?),
                   "rev": jf(&a.reverse().coefficients()?), "sp": fnum(a.scalar_product(&b)?),
                   "versor_inv": wrap(uu.geometric_product(&vv).and_then(|w| w.inverse()?.coefficients()).map(|c| jf(&c))),
                   "signature": [sig.p, sig.q, sig.r], "norm_uv": fnum(f.bilinear_form(&u, &v)?)})
        }
        "converters.eigen" => {
            let s1 = Space::sylvester_from_metric(&matv(&inp["sym_unit"], n))?;
            let s2 = Space::sylvester_from_metric(&matv(&inp["sym_any"], n))?;
            let d = SymmetricToDiagonalConverter::new(&s1)?;
            let i = SymmetricToInertiaConverter::new(&s2)?;
            let (u, v) = (vecv(&inp["u"]), vecv(&inp["v"]));
            let (du, dv) = (d.to_diagonal_vector(&u), d.to_diagonal_vector(&v));
            let (iu, iv) = (i.to_inertia_vector(&u), i.to_inertia_vector(&v));
            json!({"diag_signature": sorted_diag(d.diagonal_space_base.metric_matrix()),
                   "diag_inner": fnum(d.diagonal_space_base.inner_product(&du, &dv)?), "diag_round": jv(&d.to_symmetric_vector(&du)),
                   "inertia_signature": sorted_diag(i.inertia_space_base.metric_matrix()),
                   "inertia_inner": fnum(i.inertia_space_base.inner_product(&iu, &iv)?), "inertia_round": jv(&i.to_symmetric_vector(&iu)),
                   "sym_inner": fnum(s2.inner_product(&u, &v)?)})
        }
        "converters.euclidean" => {
            let q = matv(&inp["q"], n);
            let s = Space::sylvester_from_metric(&(&q * q.transpose()))?;
            let c = SymmetricToEuclideanConverter::new(&s)?;
            let eu = c.to_euclidean_vector(&vecv(&inp["u"]));
            json!({"norm": fnum(eu.dot(&eu)), "round": jv(&c.to_symmetric_vector(&eu))})
        }
        "converters.bilinear" => {
            let fm = matv(&inp["fm"], n);
            let h = (&fm + fm.transpose()) / 2.0;
            let tgt = Space::sylvester_from_metric(&(Mat::identity(n, n) + (&h * &h) * 0.1))?;
            let c = BilinearSpaceConverter::new(&e, &tgt, &fm)?;
            let (u, t) = (vecv(&inp["u"]), matv(&inp["t"], n));
            json!({"to_target": jv(&c.to_target_vector(&u)), "to_source": jv(&c.to_source_vector(&u)), "is_isometry": c.is_isometry,
                   "map_t": jm(&c.map_transformation_to_target(&t)), "map_s": jm(&c.map_transformation_to_source(&t))})
        }
        "converters.witt" => {
            let w = WittMetricConverter::witt(inp["p"].as_u64().unwrap() as usize, inp["q"].as_u64().unwrap() as usize, None)?;
            let (x, mm) = (vecv(&inp["x"]), matv(&inp["m"], 0));
            json!({"w2m": jv(&w.witt_to_metric_vector(&x)?), "m2w": jv(&w.metric_to_witt_vector(&x)?),
                   "w2q": jv(&w.witt_to_quadratic_vector(&x)), "q2w": jv(&w.quadratic_to_witt_vector(&x)),
                   "w2m_mat": jm(&w.witt_to_metric_matrix(&mm)?), "m2w_mat": jm(&w.metric_to_witt_matrix(&mm)?)})
        }
        other if other.starts_with("signals.") => return signals_case(other, inp, n),
        other => return Err(crate::NugaError::NotImplemented(format!("fixture op {other}"))),
    })
}

// ============================================================================ nuga.signals
fn flat(v: &Value) -> Vec<f64> {
    match v {
        Value::Array(a) => a.iter().flat_map(flat).collect(),
        Value::Null => vec![],
        other => vec![num(other)],
    }
}
fn fv(v: &[f64]) -> Value {
    Value::Array(v.iter().map(|&x| fnum(x)).collect())
}
/// Flat row-major data → nested lists with the given shape.
fn shaped(v: &[f64], shape: &[usize]) -> Value {
    if shape.len() <= 1 {
        return fv(v);
    }
    let step: usize = shape[1..].iter().product();
    Value::Array((0..shape[0]).map(|i| shaped(&v[i * step..(i + 1) * step], &shape[1..])).collect())
}
fn antipodal_of(v: &Value) -> crate::signals::Antipodal {
    use crate::signals::Antipodal;
    match v.as_str() {
        Some("raise") => Antipodal::Raise,
        Some(_) => Antipodal::Skip,
        None => Antipodal::Fallback(flat(v)),
    }
}

fn signals_case(op: &str, inp: &Value, n: usize) -> Result<Value> {
    use crate::signals::*;
    let usz = |k: &str| inp[k].as_u64().unwrap_or(0) as usize;
    let x = flat(&inp["x"]);
    let t = if n > 0 { x.len() / n } else { 0 };
    let r = usz("reference");
    let tol = DEFAULT_ANTIPODAL_TOLERANCE;
    let planes = if inp["planes"].is_null() { None } else { Some(flat(&inp["planes"])) };
    Ok(match op {
        "signals.polar" => {
            let pd = polar_decomposition(&x, n, r, tol, 0.0)?;
            json!({"magnitudes": fv(&pd.magnitudes), "cosines": fv(&pd.cosines), "sines": fv(&pd.sines), "angles": fv(&pd.angles),
                   "plane_vectors": shaped(&pd.plane_vectors, &[t, n]), "status": pd.status.iter().map(|&s| json!(s)).collect::<Vec<_>>()})
        }
        "signals.matrices" => {
            let pd = polar_decomposition(&x, n, r, tol, 0.0)?;
            let a = antipodal_of(&inp["antipodal"]);
            json!({"rotation": shaped(&polar_rotation_matrices(&pd, &a)?, &[t, n, n]), "similarity": shaped(&polar_similarity_matrices(&pd, &a)?, &[t, n, n])})
        }
        "signals.normals" => {
            let pd = polar_decomposition(&x, n, r, tol, 0.0)?;
            let (nm, sc, act) = polar_reflection_normals(&pd, &antipodal_of(&inp["antipodal"]))?;
            json!({"normals": shaped(&nm, &[t, 2, n]), "scaling": fv(&sc), "active": act})
        }
        "signals.scale_rotate" => {
            let pd = polar_decomposition(&x, n, r, tol, 0.0)?;
            json!({"y": shaped(&scale_rotate_batch(&pd, &flat(&inp["v"]), &antipodal_of(&inp["antipodal"]))?, &[t, n])})
        }
        "signals.vv_convolve" => {
            let m = ConvMethod::parse(inp["method"].as_str().unwrap_or("auto"))?;
            let out = vv_convolve(&x, &flat(&inp["h"]), n, num(&inp["dt"]), r, m, &antipodal_of(&inp["antipodal"]), tol, 0.0)?;
            json!({"y": shaped(&out.y, &[t, n]), "zero_count": out.zero_count, "antipodal_count": out.antipodal_count, "method": out.method.name()})
        }
        "signals.vv_convolve_at" => {
            let idx: Vec<usize> = inp["indices"].as_array().map(|a| a.iter().map(|v| v.as_u64().unwrap_or(0) as usize).collect()).unwrap_or_default();
            let y = vv_convolve_at(&x, &flat(&inp["h"]), n, num(&inp["dt"]), &idx, r, &Antipodal::Skip, tol, 0.0)?;
            json!({"y": shaped(&y, &[idx.len(), n])})
        }
        "signals.map_reflections" => {
            let v = flat(&inp["v"]);
            let tv = v.len() / n;
            let normals = flat(&inp["normals"]);
            let k = if tv > 0 { normals.len() / (tv * n) } else { 0 };
            json!({"y": shaped(&map_vectors_by_reflections_batch(&normals, k, &flat(&inp["scaling"]), &v, n)?, &[tv, n])})
        }
        "signals.matrix_convolve" => {
            let s = flat(&inp["s"]);
            let m = ConvMethod::parse(inp["method"].as_str().unwrap_or("auto"))?;
            let (y, _) = matrix_sequence_convolve(&s, &flat(&inp["h"]), n, num(&inp["dt"]), m)?;
            json!({"y": shaped(&y, &[s.len() / (n * n), n])})
        }
        "signals.planar_spectra" => {
            let om = flat(&inp["omegas"]);
            let (re, im) = planar_spectra(&x, n, num(&inp["dt"]), num(&inp["t0"]), &om, planes.as_deref())?;
            let p = re.len() / om.len().max(1);
            json!({"re": shaped(&re, &[p, om.len()]), "im": shaped(&im, &[p, om.len()])})
        }
        "signals.planar_dft" => {
            let (dt, t0) = (num(&inp["dt"]), num(&inp["t0"]));
            let (om, re, im) = planar_spectra_dft(&x, n, dt, t0, planes.as_deref())?;
            let back = planar_inverse_dft(&re, &im, t, dt, t0, planes.as_deref(), n)?;
            let p = re.len() / t.max(1);
            json!({"omegas": fv(&om), "re": shaped(&re, &[p, t]), "im": shaped(&im, &[p, t]), "inverse": shaped(&back, &[t, n])})
        }
        "signals.sandwich" => {
            let om = flat(&inp["omegas"]);
            let f = sandwich_fourier_transform(&x, n, num(&inp["dt"]), num(&inp["t0"]), &flat(&inp["plane"]), &om)?;
            json!({"f": shaped(&f, &[om.len(), n])})
        }
        "signals.invariant_planes" => {
            let space = Space::euclidean(n)?;
            let (pl, rates) = invariant_planes(&space.bivector(&matv(&inp["c"], n))?)?;
            let mut order: Vec<usize> = (0..rates.len()).collect();
            order.sort_by(|&a, &b| rates[a].abs().partial_cmp(&rates[b].abs()).unwrap());
            let projections: Vec<Value> = order.iter().map(|&i| {
                let (u, w) = (&pl[i * 2 * n..i * 2 * n + n], &pl[i * 2 * n + n..(i + 1) * 2 * n]);
                let m: Vec<f64> = (0..n * n).map(|q| u[q / n] * u[q % n] + w[q / n] * w[q % n]).collect();
                shaped(&m, &[n, n])
            }).collect();
            json!({"rates": order.iter().map(|&i| fnum(rates[i].abs())).collect::<Vec<_>>(), "projections": projections})
        }
        other => return Err(crate::NugaError::NotImplemented(format!("fixture op {other}"))),
    })
}
