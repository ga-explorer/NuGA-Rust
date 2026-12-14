//! Port of `nuga/kernels/reflections.py`: factorise a metric isometry of a diagonal
//! metric into reflections (Householder-style, sequential).
use crate::error::{runtime_err, value_err, Result};
use crate::mat::{Mat, Vector};
use crate::tolerances::MACHINE_EPSILON;

pub fn factorize_isometry_into_reflections(a_in: &Mat, eta: &[f64], dim: usize) -> Result<Vec<Vector>> {
    if !a_in.iter().all(|x| x.is_finite()) {
        return value_err("Matrix contains NaN or infinity.");
    }
    let mut a = a_in.clone();
    let mut order: Vec<usize> = (0..dim).filter(|&i| eta[i] != 0.0).collect();
    let non_radical_count = order.len();
    order.extend((0..dim).filter(|&i| eta[i] == 0.0));
    let mut reflections: Vec<Vector> = Vec::new();
    let align_tolerance = 8.0 * MACHINE_EPSILON * dim as f64;
    let null_tolerance = 64.0 * MACHINE_EPSILON * dim as f64;

    let build_unit_normal = |a: &Mat, t: usize, head_value: f64, metric_norm_sq: f64| -> Vector {
        let j = order[t];
        let inv = 1.0 / metric_norm_sq.abs().sqrt();
        let mut normal = Vector::zeros(dim);
        normal[j] = head_value * inv;
        for r in (t + 1)..dim {
            let i = order[r];
            normal[i] = a[(i, j)] * inv;
        }
        normal
    };

    let apply_reflection = |a: &mut Mat, t: usize, normal: &Vector, normal_metric_sq: f64| {
        let factor = -2.0 / normal_metric_sq;
        let rows = &order[t..];
        let cols: Vec<usize> = order[t..].to_vec();
        let mut overlap = vec![0.0; cols.len()];
        for &i in rows {
            let d = eta[i];
            if d == 0.0 {
                continue;
            }
            for (c, &col) in cols.iter().enumerate() {
                let p = normal[i] * a[(i, col)];
                if d > 0.0 {
                    overlap[c] += p;
                } else {
                    overlap[c] += -p;
                }
            }
        }
        let active: Vec<usize> = (0..cols.len()).filter(|&c| overlap[c] != 0.0).collect();
        if active.is_empty() {
            return;
        }
        for &i in rows {
            let ni = normal[i];
            for &c in &active {
                let tau = factor * overlap[c];
                a[(i, cols[c])] += tau * ni;
            }
        }
    };

    let snap_column_to_unit = |a: &mut Mat, t: usize| {
        let j = order[t];
        for i in 0..dim {
            a[(i, j)] = 0.0;
        }
        a[(j, j)] = 1.0;
        for rc in (t + 1)..dim {
            a[(j, order[rc])] = 0.0;
        }
    };

    for t in 0..non_radical_count {
        let j = order[t];
        let vj = a[(j, j)];
        let eta_j = eta[j];
        let mut tail_metric = 0.0;
        let mut tail_euclid = 0.0;
        for r in (t + 1)..dim {
            let i = order[r];
            let vi = a[(i, j)];
            let vi2 = vi * vi;
            tail_euclid += vi2;
            let d = eta[i];
            if d > 0.0 {
                tail_metric += vi2;
            } else if d < 0.0 {
                tail_metric -= vi2;
            }
        }
        let dj = if vj > 0.0 { -eta_j * tail_metric / (vj + 1.0) } else { vj - 1.0 };
        let diff_euclid_sq = dj * dj + tail_euclid;
        let v_norm = (vj * vj + tail_euclid).sqrt();
        if diff_euclid_sq.sqrt() <= align_tolerance * 1.0f64.max(v_norm) {
            snap_column_to_unit(&mut a, t);
            continue;
        }
        let diff_metric = eta_j * dj * dj + tail_metric;
        let sj = if vj < 0.0 { -eta_j * tail_metric / (vj - 1.0) } else { vj + 1.0 };
        let sum_euclid_sq = sj * sj + tail_euclid;
        let sum_metric = eta_j * sj * sj + tail_metric;
        let difference_usable = diff_metric.abs() > null_tolerance * diff_euclid_sq;
        let sum_usable = sum_metric.abs() > null_tolerance * sum_euclid_sq;
        if !difference_usable && !sum_usable {
            let scale = crate::mat::max_abs(&a);
            if scale * scale * MACHINE_EPSILON > 1.0 {
                return runtime_err(format!(
                    "Cannot decompose isometry: its condition number (about {:.1e}) exceeds 1/ε, so it cannot be factorized into reflections in double precision.",
                    scale * scale
                ));
            }
            return runtime_err("Cannot decompose isometry: a column is mapped (numerically) onto a null direction; input is not a metric isometry.");
        }
        let use_difference = difference_usable
            && (!sum_usable || diff_metric.abs() >= 0.5 * diff_euclid_sq || diff_metric.abs() >= sum_metric.abs());
        if use_difference {
            let normal = build_unit_normal(&a, t, dj, diff_metric);
            apply_reflection(&mut a, t, &normal, crate::mat::sign(diff_metric));
            reflections.push(normal);
        } else {
            let normal1 = build_unit_normal(&a, t, sj, sum_metric);
            apply_reflection(&mut a, t, &normal1, crate::mat::sign(sum_metric));
            reflections.push(normal1);
            let mut normal2 = Vector::zeros(dim);
            normal2[j] = 1.0;
            apply_reflection(&mut a, t, &normal2, eta_j);
            reflections.push(normal2);
        }
        snap_column_to_unit(&mut a, t);
    }
    let radical_tolerance = MACHINE_EPSILON.sqrt();
    for t in non_radical_count..dim {
        let j = order[t];
        let column = a.column(j);
        let norm_sq: f64 = column.iter().map(|x| x * x).sum();
        let mut delta = column.into_owned();
        delta[j] -= 1.0;
        if delta.iter().map(|x| x * x).sum::<f64>().sqrt() > radical_tolerance * 1.0f64.max(norm_sq.sqrt()) {
            return runtime_err("Cannot decompose isometry: it does not fix the radical (null) subspace pointwise; such maps are not products of reflections.");
        }
    }
    Ok(reflections)
}
