//! `PGaGeometricSpace`: projective GA (dual / IPNS form) over a Galilean canonical space
//! (port of `geometry/pga.py`). Points are grade-n blades, hyperplanes are vectors n + δ e0.
use crate::error::{NugaError, Result};
use crate::mat::{self, Mat, Vector};
use crate::spaces::Space;
use crate::tolerances::Tolerances;
use crate::{Similitude, Subspace};

use super::motions::EuclideanMotion;
use super::vectors::{quaternion_rotation_matrix, DualQuaternion, PolarAngle, Quaternion};

fn value(m: impl Into<String>) -> NugaError {
    NugaError::Value(m.into())
}
fn runtime(m: impl Into<String>) -> NugaError {
    NugaError::Runtime(m.into())
}
fn dot3(a: &[f64], b: &[f64]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn norm(v: &[f64]) -> f64 {
    v.iter().map(|x| x * x).sum::<f64>().sqrt()
}

/// Unit axis d and unit u, v with (u, v, d) right-handed.
fn axis_frame_3d(a: &[f64], zero_tol: f64) -> Result<Option<([f64; 3], [f64; 3], [f64; 3])>> {
    if a.len() != 3 {
        return Err(value(format!("expected a 3-vector, got {} entries", a.len())));
    }
    let an = norm(a);
    if an < zero_tol {
        return Ok(None);
    }
    let d = [a[0] / an, a[1] / an, a[2] / an];
    let mut u = if d[0].abs() < d[1].abs() {
        if d[0].abs() < d[2].abs() { [0.0, -d[2], d[1]] } else { [-d[1], d[0], 0.0] }
    } else if d[1].abs() < d[2].abs() {
        [d[2], 0.0, -d[0]]
    } else {
        [-d[1], d[0], 0.0]
    };
    let un = norm(&u);
    u = [u[0] / un, u[1] / un, u[2] / un];
    let v = [d[1] * u[2] - d[2] * u[1], d[2] * u[0] - d[0] * u[2], d[0] * u[1] - d[1] * u[0]];
    Ok(Some((d, u, v)))
}

/// A hyperplane `n·x + δ = 0` with a unit normal, and the weight of its blade.
#[derive(Debug, Clone)]
pub struct PGaPlane {
    pub normal: Vector,
    pub origin_distance: f64,
    pub weight: f64,
}
/// A line of the three-dimensional space with a unit direction, its moment `c × d` for any point c of the line, and the weight of its blade.
#[derive(Debug, Clone)]
pub struct PGaLine {
    pub direction: Vector,
    pub moment: Vector,
    pub weight: f64,
}
/// The attitude of a flat, whose weight is the weight of the flat, and the point of the flat nearest to a probe.
#[derive(Clone)]
pub struct PGaFlat {
    pub attitude: Subspace,
    pub center: Vector,
}

#[derive(Clone)]
pub struct PGaGeometricSpace {
    pub galilean_space_base: Space,
    pub euclidean_space_base: Space,
}

impl PGaGeometricSpace {
    /// `create(n)`: PGA of ℝⁿ.
    pub fn create(n: usize) -> Result<Self> {
        Self::new(&Space::canonical_galilean(n + 1)?, &Space::euclidean(n)?)
    }
    pub fn create_from_euclidean(e: &Space) -> Result<Self> {
        Self::new(&Space::canonical_galilean(e.dimensions() + 1)?, e)
    }
    pub fn create_from_galilean(g: &Space, euclidean: Option<&Space>) -> Result<Self> {
        match euclidean {
            Some(e) => Self::new(g, e),
            None => Self::new(g, &Space::euclidean(g.dimensions() - 1)?),
        }
    }
    pub fn new(galilean: &Space, euclidean: &Space) -> Result<Self> {
        if galilean.dimensions() != euclidean.dimensions() + 1 {
            return Err(runtime("Galilean space dimensions must be Euclidean dimensions + 1."));
        }
        if !galilean.is_galilean() {
            return Err(runtime("Quadratic space has a non-Galilean signature."));
        }
        Ok(Self { galilean_space_base: galilean.clone(), euclidean_space_base: euclidean.clone() })
    }
    pub fn tolerances(&self) -> Tolerances {
        self.galilean_space_base.tolerances()
    }
    fn dim(&self) -> usize {
        self.galilean_space_base.dimensions()
    }
    fn check(&self, v: &[f64], what: &str) -> Result<()> {
        let n = self.dim() - 1;
        if v.len() != n {
            return Err(value(format!("{} dimension must be {}.", what, n)));
        }
        Ok(())
    }
    fn g(&self) -> &Space {
        &self.galilean_space_base
    }

    // ------------------------------------------------------------- elements (dual PGA / IPNS)
    pub fn e0(&self, weight: f64) -> Result<Subspace> {
        let mut v = Vector::zeros(self.dim());
        v[self.dim() - 1] = 1.0;
        self.g().vector(&v, weight)
    }
    pub fn euclidean_subspace(&self, direction: &Subspace, set_unit_weight: bool) -> Result<Subspace> {
        let b = direction.basis_matrix();
        let k = b.ncols();
        let w = if set_unit_weight { 1.0 } else { direction.weight() };
        if k == 0 {
            return self.g().scalar(w);
        }
        let mut m = Mat::zeros(self.dim(), k);
        m.view_mut((0, 0), (b.nrows(), k)).copy_from(b);
        self.g().subspace(&m, w, true)
    }
    /// (e1 − x1 e0) ∧ (e2 − x2 e0) ∧ …
    pub fn point(&self, position: &[f64], weight: f64) -> Result<Subspace> {
        self.check(position, "Position")?;
        let dim = self.dim();
        let n = dim - 1;
        let mut m = Mat::zeros(dim, n);
        for i in 0..n {
            m[(i, i)] = 1.0;
            m[(dim - 1, i)] = -position[i];
        }
        self.g().subspace(&m, weight, false)
    }
    pub fn hyper_plane(&self, normal: &[f64], origin_distance: f64, weight: f64) -> Result<Subspace> {
        self.check(normal, "Normal")?;
        let dim = self.dim();
        let mut v = Vector::zeros(dim);
        for i in 0..dim - 1 {
            v[i] = normal[i];
        }
        v[dim - 1] = origin_distance;
        self.g().vector(&v, weight)
    }
    pub fn line(&self, position: &[f64], direction: &[f64], weight: f64) -> Result<Subspace> {
        let d = self.euclidean_space_base.vector(&Vector::from_column_slice(direction), 1.0)?;
        self.flat(position, &d, weight)
    }
    /// A 3D line from Plücker coordinates (direction, moment).
    pub fn line_from_plucker(&self, direction: &[f64; 3], moment: &[f64; 3], weight: f64) -> Result<Subspace> {
        if self.dim() != 4 {
            return Err(runtime("Plücker line creation is only valid in 3D Euclidean spaces (4D PGA)."));
        }
        let (d, m) = (direction, moment);
        let dir_sq = dot3(d, d);
        if dir_sq < self.tolerances().geometric {
            return Err(value("Direction cannot be zero."));
        }
        let p = [(d[1] * m[2] - d[2] * m[1]) / dir_sq, (d[2] * m[0] - d[0] * m[2]) / dir_sq, (d[0] * m[1] - d[1] * m[0]) / dir_sq];
        self.line(&p, d, weight)
    }
    /// An ideal point: the Hodge dual of the plane through the origin with this normal.
    pub fn direction(&self, direction: &[f64], weight: f64) -> Result<Subspace> {
        self.dual_direction(direction, weight)?.hodge_dual(1.0)
    }
    pub fn ideal_line(&self, normal_direction: &[f64], weight: f64) -> Result<Subspace> {
        self.hyper_plane(normal_direction, 0.0, 1.0)?.ga_op(&self.e0(1.0)?)?.with_scaled_weight(weight)
    }
    /// A flat through `center` with Euclidean `attitude`.
    pub fn flat(&self, center: &[f64], attitude: &Subspace, weight: f64) -> Result<Subspace> {
        let dim = self.dim();
        let n = dim - 1;
        let k = attitude.subspace_dimensions();
        let parity = if k % 2 == 0 { -1.0 } else { 1.0 };
        let star = attitude.ga_dual(parity)?;
        let ks = star.subspace_dimensions();
        if ks == 0 {
            return self.g().scalar(weight * star.weight());
        }
        let a = star.basis_matrix();
        let mut m = Mat::zeros(dim, ks);
        for col in 0..ks {
            let mut dist = 0.0;
            for row in 0..n {
                m[(row, col)] = a[(row, col)];
                dist += center[row] * a[(row, col)];
            }
            m[(dim - 1, col)] = -dist;
        }
        self.g().subspace(&m, star.weight() * weight, false)
    }
    pub fn flat_from_points(&self, euclidean_space_base: &Space, points: &[Vector]) -> Result<Subspace> {
        let (attitude, center) = euclidean_space_base.get_affine_flat_attitude_center(points)?;
        self.flat(center.as_slice(), &attitude, 1.0)
    }

    // ------------------------------------------------------------- primal elements
    pub fn dual_point(&self, position: &[f64], weight: f64) -> Result<Subspace> {
        self.point(position, weight)?.hodge_dual(1.0)
    }
    pub fn dual_hyper_plane(&self, normal: &[f64], distance: f64, weight: f64) -> Result<Subspace> {
        self.hyper_plane(normal, distance, weight)?.hodge_dual(1.0)
    }
    pub fn dual_line(&self, position: &[f64], direction: &[f64], weight: f64) -> Result<Subspace> {
        self.line(position, direction, weight)?.hodge_dual(1.0)
    }
    pub fn dual_direction(&self, direction: &[f64], weight: f64) -> Result<Subspace> {
        self.check(direction, "Direction")?;
        let mut v = Vector::zeros(self.dim());
        for i in 0..self.dim() - 1 {
            v[i] = direction[i];
        }
        self.g().vector(&v, weight)
    }
    pub fn dual_flat(&self, center: &[f64], attitude: &Subspace, weight: f64) -> Result<Subspace> {
        self.flat(center, attitude, weight)?.hodge_dual(1.0)
    }

    // ------------------------------------------------------------- decoders (dual PGA / IPNS)
    /// The sign between the attitude of a flat and the normal blade that `flat` stores.
    pub(crate) fn parity(attitude_dimension: usize) -> f64 {
        if attitude_dimension % 2 == 0 { -1.0 } else { 1.0 }
    }
    /// Whether the element lies at infinity: `e_0 ∧ X = 0`, so the blade has no finite point.
    pub fn is_ideal(&self, blade: &Subspace) -> bool {
        let q = blade.basis_matrix();
        let (dim, k) = (self.dim(), q.ncols());
        if k == 0 {
            return false;
        }
        // The blade contains e_0 if the Euclidean parts of its vectors are dependent.
        let smallest = if k < dim { mat::singular_values(&q.rows(0, dim - 1).into_owned()).last().copied().unwrap_or(0.0) } else { 0.0 };
        smallest <= self.tolerances().geometric
    }
    fn check_finite(&self, blade: &Subspace) -> Result<()> {
        if self.is_ideal(blade) {
            return Err(value("the element lies at infinity, so it has no position"));
        }
        Ok(())
    }
    /// The point of a flat nearest to a probe point, or to the origin.
    pub fn decode_center(&self, flat: &Subspace, probe_point: Option<&[f64]>) -> Result<Vector> {
        let n = self.dim() - 1;
        let x = probe_point.map_or(Vector::zeros(n), Vector::from_column_slice);
        self.check(x.as_slice(), "Point")?;
        self.check_finite(flat)?;
        if flat.subspace_dimensions() == 0 {
            return Ok(x);
        }
        // The planes nⱼ·x + δⱼ = 0 of the flat are the columns of the basis.
        let b = flat.basis_matrix();
        let (a, d) = (b.rows(0, n).into_owned(), b.row(n).transpose());
        let (q, r) = mat::qr(&a);
        Ok(&x - q * mat::solve_vec(&r.transpose(), &(a.transpose() * &x + d))?)
    }
    /// The weighted Euclidean attitude of a flat, the inverse of `flat`.
    pub fn decode_attitude(&self, flat: &Subspace) -> Result<Subspace> {
        let n = self.dim() - 1;
        let k = flat.subspace_dimensions();
        if k == 0 {
            return self.euclidean_space_base.scalar(flat.weight())?.ga_undual(Self::parity(n));
        }
        self.check_finite(flat)?;
        let star = self.euclidean_space_base.subspace(&flat.basis_matrix().rows(0, n).into_owned(), flat.weight(), false)?;
        star.ga_undual(Self::parity(n - k))
    }
    /// Attitude and centre of a finite flat.
    pub fn decode_flat(&self, flat: &Subspace, probe_point: Option<&[f64]>) -> Result<PGaFlat> {
        Ok(PGaFlat { attitude: self.decode_attitude(flat)?, center: self.decode_center(flat, probe_point)? })
    }
    fn check_grade(&self, blade: &Subspace, grade: usize, what: &str) -> Result<()> {
        if blade.subspace_dimensions() != grade {
            return Err(value(format!("{what} is a blade of grade {grade}.")));
        }
        Ok(())
    }
    /// The position of a finite point.
    pub fn decode_point(&self, blade: &Subspace) -> Result<Vector> {
        self.check_grade(blade, self.dim() - 1, "A point")?;
        self.decode_center(blade, None)
    }
    /// The weighted direction of an ideal point, the inverse of `direction`.
    pub fn decode_direction(&self, blade: &Subspace) -> Result<Vector> {
        self.check_grade(blade, self.dim() - 1, "An ideal point")?;
        if !self.is_ideal(blade) {
            return Err(value("the point is finite, so it is not a direction"));
        }
        Ok(blade.hodge_undual(1.0)?.to_vector()?.rows(0, self.dim() - 1).into_owned())
    }
    /// Unit normal, distance and weight of a finite hyperplane, for `weight · (n + δ e_0)`.
    pub fn decode_hyper_plane(&self, blade: &Subspace) -> Result<PGaPlane> {
        self.check_grade(blade, 1, "A hyperplane")?;
        self.check_finite(blade)?;
        let v = blade.to_vector()?;
        let n = self.dim() - 1;
        let normal = v.rows(0, n).into_owned();
        let size = normal.norm();
        Ok(PGaPlane { normal: normal / size, origin_distance: v[n] / size, weight: size })
    }
    /// Direction, moment and weight of a finite line, the inverse of `line` and `line_from_plucker`.
    pub fn decode_line_3d(&self, blade: &Subspace) -> Result<PGaLine> {
        if self.dim() != 4 {
            return Err(runtime("Line decoding is only valid in 3D Euclidean spaces (4D PGA)."));
        }
        self.check_grade(blade, 2, "A line")?;
        let direction = self.decode_attitude(blade)?.to_vector()?;
        let size = direction.norm();
        let d = direction / size;
        Ok(PGaLine { moment: self.decode_center(blade, None)?.cross(&d), direction: d, weight: size })
    }
    /// Rotation matrix and translation of a versor. The matrix has determinant -1 for an odd versor.
    pub fn decode_motion(&self, motor: &Similitude) -> Result<EuclideanMotion> {
        let n = self.dim() - 1;
        let s = motor.get_similarity_matrix()?;
        let r = s.view((0, 0), (n, n)).into_owned();
        // The versor maps the plane n + δ e_0 to R n + (δ - R n·t) e_0.
        let t = -(&r * s.view((n, 0), (1, n)).transpose());
        Ok(EuclideanMotion { rotation: r, translation: Vector::from_column_slice(t.as_slice()), scaling_factor: 1.0 })
    }

    // ------------------------------------------------------------- versors
    fn sim(&self, normals: &Mat) -> Result<Similitude> {
        Similitude::new(self.g(), normals, 1.0)
    }
    fn identity(&self) -> Result<Similitude> {
        self.g().similitude(&Mat::zeros(self.dim(), 0), 1.0)
    }
    /// The reflection in a finite flat: in a plane, about a line, or in a point.
    pub fn reflection(&self, pga_flat: &Subspace) -> Result<Similitude> {
        if pga_flat.subspace_dimensions() == 0 {
            return self.identity();
        }
        self.check_finite(pga_flat)?;
        // The reflections in the planes of the flat commute only if their Euclidean normals are orthogonal. The columns of the basis are
        // orthogonal together with their e_0 entries, which is a different condition.
        let q = pga_flat.basis_matrix();
        let (_, r) = mat::qr(&q.rows(0, self.dim() - 1).into_owned());
        self.sim(&mat::solve(&r.transpose(), &q.transpose())?.transpose())
    }
    /// Motor exp(B) of a PGA 2-blade, read as bivector coefficients C (generator L = C M).
    pub fn motor_from_bivector(&self, pga_bivector: &Subspace) -> Result<Similitude> {
        if pga_bivector.subspace_dimensions() != 2 {
            return Err(value("Generator must be a 2-blade (bivector)."));
        }
        self.g().similitude_from_bivector_coefficients_matrix(&pga_bivector.get_bivector_matrix()?)
    }
    /// The 2-blade B with exp(B) = motor; the logarithm must be simple.
    pub fn bivector_from_motor(&self, motor: &Similitude) -> Result<Subspace> {
        let log = motor.get_logarithm_bivector()?;
        if !log.is_simple_blade() {
            return Err(value("The motor logarithm is not a simple bivector (for example a screw motion)."));
        }
        self.g().bivector_subspace_from_matrix(log.coefficients_matrix())
    }
    pub fn motor_interpolate(&self, a: &Similitude, b: &Similitude, t: f64) -> Result<Similitude> {
        if t <= 0.0 {
            return Ok(a.clone());
        }
        if t >= 1.0 {
            return Ok(b.clone());
        }
        let rel = b.compose(&a.get_inverse()?)?;
        let l = rel.get_logarithm_matrix()? * t;
        self.g().similitude_from_bivector_isometry_generator_matrix(&l)?.compose(a)
    }
    pub fn motor_look_at_3d(&self, position: &[f64; 3], target: &[f64; 3], up: &[f64; 3]) -> Result<Similitude> {
        if self.dim() != 4 {
            return Err(runtime("LookAt motor is only valid in 3D Euclidean spaces (4D PGA)."));
        }
        let (p, t, u0) = (position, target, up);
        let mut f = [t[0] - p[0], t[1] - p[1], t[2] - p[2]];
        let fnorm = dot3(&f, &f).sqrt();
        if fnorm < self.tolerances().geometric {
            return Err(value("Position and target are too close."));
        }
        f = [f[0] / fnorm, f[1] / fnorm, f[2] / fnorm];
        let mut r = [f[1] * u0[2] - f[2] * u0[1], f[2] * u0[0] - f[0] * u0[2], f[0] * u0[1] - f[1] * u0[0]];
        let rn = dot3(&r, &r).sqrt();
        if rn < self.tolerances().geometric {
            return Err(value("Up vector is parallel to forward vector."));
        }
        r = [r[0] / rn, r[1] / rn, r[2] / rn];
        let u = [r[1] * f[2] - r[2] * f[1], r[2] * f[0] - r[0] * f[2], r[0] * f[1] - r[1] * f[0]];
        let rot = Mat::from_row_slice(3, 3, &[r[0], u[0], -f[0], r[1], u[1], -f[1], r[2], u[2], -f[2]]);
        self.translation(p)?.compose(&self.euclidean_rotation(&rot)?)
    }
    pub fn translation(&self, a: &[f64]) -> Result<Similitude> {
        let an = norm(a);
        if an < self.tolerances().geometric {
            return self.identity();
        }
        let dim = self.dim();
        let n = dim - 1;
        let mut m = Mat::zeros(dim, 2);
        for i in 0..n {
            m[(i, 0)] = a[i] / an;
            m[(i, 1)] = a[i] / an;
        }
        m[(n, 1)] = 0.5 * an;
        self.g().similitude(&m, 1.0)
    }
    pub fn translation_from_points(&self, from: &[f64], to: &[f64]) -> Result<Similitude> {
        let n = self.dim() - 1;
        if from.len() != n || to.len() != n {
            return Err(value(format!("Points must have dimension {}.", n)));
        }
        let d: Vec<f64> = (0..n).map(|i| to[i] - from[i]).collect();
        self.translation(&d)
    }
    pub fn hyper_plane_reflection(&self, normal: &[f64], origin_distance: f64) -> Result<Similitude> {
        self.check(normal, "Normal")?;
        let dim = self.dim();
        let mut m = Mat::zeros(dim, 1);
        for i in 0..dim - 1 {
            m[(i, 0)] = normal[i];
        }
        m[(dim - 1, 0)] = origin_distance;
        self.sim(&m)
    }
    pub fn euclidean_rotation_around_point_2d(&self, point: &[f64; 2], angle: PolarAngle) -> Result<Similitude> {
        let dim = self.dim();
        if dim - 1 != 2 {
            return Err(runtime("This method is only valid for 2D Euclidean spaces."));
        }
        if angle.radians_value.abs() < self.tolerances().geometric {
            return self.identity();
        }
        let (c, s) = angle.half_polar_angle();
        let p = point;
        let mut m = Mat::zeros(dim, 2);
        m[(0, 1)] = 1.0;
        m[(1, 1)] = 0.0;
        m[(0, 0)] = c;
        m[(1, 0)] = s;
        m[(dim - 1, 1)] = -p[0];
        m[(dim - 1, 0)] = -(p[0] * c + p[1] * s);
        self.sim(&m)
    }
    pub fn euclidean_rotation_around_axis_3d(&self, point: &[f64; 3], axis: &[f64; 3], angle: PolarAngle) -> Result<Similitude> {
        let dim = self.dim();
        if dim - 1 != 3 {
            return Err(runtime("This method is only valid for 3D Euclidean spaces."));
        }
        if angle.radians_value.abs() < self.tolerances().geometric {
            return self.identity();
        }
        let (_, u, v) = axis_frame_3d(axis, self.tolerances().zero)?.ok_or_else(|| value("Axis direction cannot be zero."))?;
        let (c, s) = angle.half_polar_angle();
        let n1 = u;
        let n2 = [c * u[0] + s * v[0], c * u[1] + s * v[1], c * u[2] + s * v[2]];
        let mut m = Mat::zeros(dim, 2);
        for i in 0..3 {
            m[(i, 1)] = n1[i];
            m[(i, 0)] = n2[i];
        }
        m[(dim - 1, 1)] = -dot3(point, &n1);
        m[(dim - 1, 0)] = -dot3(point, &n2);
        self.sim(&m)
    }
    pub fn screw_motion_3d(&self, axis_point: &[f64; 3], axis: &[f64; 3], angle: PolarAngle, translation_distance: f64) -> Result<Similitude> {
        let dim = self.dim();
        if dim - 1 != 3 {
            return Err(runtime("Screw motion is only valid for 3D Euclidean spaces."));
        }
        let geo = self.tolerances().geometric;
        let needs_rot = angle.radians_value.abs() > geo;
        let needs_tr = translation_distance.abs() > geo;
        if !needs_rot && !needs_tr {
            return self.identity();
        }
        let (d, u, v) = axis_frame_3d(axis, self.tolerances().zero)?.ok_or_else(|| value("Axis direction cannot be zero."))?;
        let mut cols: Vec<Vector> = vec![];
        if needs_rot {
            let (c, s) = angle.half_polar_angle();
            let n1 = u;
            let n2 = [c * u[0] + s * v[0], c * u[1] + s * v[1], c * u[2] + s * v[2]];
            let mut c1 = Vector::zeros(dim);
            let mut c2 = Vector::zeros(dim);
            for i in 0..3 {
                c1[i] = n1[i];
                c2[i] = n2[i];
            }
            c1[dim - 1] = -dot3(axis_point, &n1);
            c2[dim - 1] = -dot3(axis_point, &n2);
            cols.push(c2);
            cols.push(c1);
        }
        if needs_tr {
            let mut c1 = Vector::zeros(dim);
            let mut c2 = Vector::zeros(dim);
            for i in 0..3 {
                c1[i] = d[i];
                c2[i] = d[i];
            }
            c2[dim - 1] = translation_distance / 2.0;
            cols.push(c1);
            cols.push(c2);
        }
        self.sim(&crate::mat::column_stack(&cols, dim))
    }
    pub fn euclidean_rotation(&self, r: &Mat) -> Result<Similitude> {
        let dim = self.dim();
        let n = dim - 1;
        if r.shape() != (n, n) {
            return Err(value("Rotation matrix must match Euclidean dimensions."));
        }
        let mut m = Mat::zeros(dim, dim);
        m.view_mut((0, 0), (n, n)).copy_from(r);
        m[(n, n)] = 1.0;
        self.g().similitude_from_isometry_matrix(&m, 1.0)
    }
    pub fn euclidean_rotation_from_quaternion_3d(&self, q: &Quaternion) -> Result<Similitude> {
        if self.dim() - 1 != 3 {
            return Err(runtime("This method is only valid for 3D Euclidean spaces."));
        }
        if norm(q) < self.tolerances().zero {
            return Err(value("Quaternion cannot be zero."));
        }
        self.euclidean_rotation(&quaternion_rotation_matrix(q))
    }
    pub fn motor_from_dual_quaternion_3d(&self, dq: &DualQuaternion) -> Result<Similitude> {
        let r = dq.get_rotation();
        let t = dq.get_translation();
        self.translation(&t)?.compose(&self.euclidean_rotation_from_quaternion_3d(&r)?)
    }
    pub fn point_reflection(&self, p: &[f64]) -> Result<Similitude> {
        let dim = self.dim();
        let n = dim - 1;
        if p.len() != n {
            return Err(value(format!("Point dimension must be {}.", n)));
        }
        let mut m = Mat::zeros(dim, n);
        for i in 0..n {
            m[(i, i)] = 1.0;
            m[(dim - 1, i)] = -p[i];
        }
        self.sim(&m)
    }
    pub fn line_reflection_3d(&self, point: &[f64; 3], direction: &[f64; 3]) -> Result<Similitude> {
        let dim = self.dim();
        if dim - 1 != 3 {
            return Err(runtime("Line reflection is only valid for 3D Euclidean spaces."));
        }
        let (_, u, v) = axis_frame_3d(direction, self.tolerances().zero)?.ok_or_else(|| value("Line direction cannot be zero."))?;
        let mut m = Mat::zeros(dim, 2);
        for i in 0..3 {
            m[(i, 0)] = u[i];
            m[(i, 1)] = v[i];
        }
        m[(dim - 1, 0)] = -dot3(point, &u);
        m[(dim - 1, 1)] = -dot3(point, &v);
        self.sim(&m)
    }
    pub fn glide_reflection(&self, normal: &[f64], origin_distance: f64, translation: &[f64]) -> Result<Similitude> {
        let dim = self.dim();
        let n = dim - 1;
        if normal.len() != n || translation.len() != n {
            return Err(value(format!("Vectors must have dimension {}.", n)));
        }
        let tn = norm(translation);
        let geo = self.tolerances().geometric;
        if tn < geo {
            return self.hyper_plane_reflection(normal, origin_distance);
        }
        let nt: f64 = (0..n).map(|i| normal[i] * translation[i]).sum();
        if nt.abs() > geo {
            return Err(value("Translation vector must be orthogonal to the plane normal for a proper glide reflection."));
        }
        let mut m = Mat::zeros(dim, 3);
        for i in 0..n {
            m[(i, 0)] = normal[i];
            m[(i, 1)] = translation[i] / tn;
            m[(i, 2)] = translation[i] / tn;
        }
        m[(dim - 1, 0)] = origin_distance;
        m[(dim - 1, 2)] = 0.5 * tn;
        self.sim(&m)
    }
    /// Motor mapping the oriented plane n_a + δ_a e0 onto n_b + δ_b e0 (unit normals).
    pub fn motor_to_align_planes(&self, na: &[f64], dist_a: f64, nb: &[f64], dist_b: f64) -> Result<Similitude> {
        let dim = self.dim();
        let n = dim - 1;
        if na.len() != n || nb.len() != n {
            return Err(value(format!("Normals must have dimension {}.", n)));
        }
        let bis: Vec<f64> = (0..n).map(|i| na[i] + nb[i]).collect();
        let bis_sq: f64 = bis.iter().map(|x| x * x).sum();
        let mut m = Mat::zeros(dim, 2);
        if bis_sq < self.tolerances().geometric {
            let mut ortho = vec![0.0; n];
            let mut max_idx = 0;
            for i in 1..n {
                if na[i].abs() > na[max_idx].abs() {
                    max_idx = i;
                }
            }
            ortho[(max_idx + 1) % n] = 1.0;
            let on: f64 = (0..n).map(|i| ortho[i] * na[i]).sum();
            let mut tangent: Vec<f64> = (0..n).map(|i| ortho[i] - on * na[i]).collect();
            let tn = norm(&tangent);
            tangent.iter_mut().for_each(|x| *x /= tn);
            for i in 0..n {
                m[(i, 1)] = na[i];
                m[(i, 0)] = tangent[i];
            }
            m[(dim - 1, 1)] = (dist_a - dist_b) / 2.0;
            return self.sim(&m);
        }
        let mag = bis_sq.sqrt();
        for i in 0..n {
            m[(i, 1)] = na[i];
            m[(i, 0)] = bis[i] / mag;
        }
        m[(dim - 1, 1)] = dist_a;
        m[(dim - 1, 0)] = (dist_a + dist_b) / mag;
        self.sim(&m)
    }
}
