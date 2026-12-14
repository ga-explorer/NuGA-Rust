//! `AffineSubspace`: a Euclidean linear subspace shifted by an origin (port of `geometry/affine.py`).
use crate::error::{NugaError, Result};
use crate::mat::{self, Mat, Vector};
use crate::spaces::Space;
use crate::Subspace;

#[derive(Clone)]
pub struct AffineSubspace {
    origin: Vector,
    linear: Subspace,
}

impl AffineSubspace {
    /// Affine PCA: the centroid is the origin and the SVD of the centred points gives the directions.
    pub fn create_from_points(metric: &Space, points: &[Vector], subspace_dimension: usize) -> Result<Self> {
        if points.is_empty() {
            return Err(NugaError::Value("Point set cannot be empty.".into()));
        }
        let n = points[0].len();
        let m = mat::column_stack(points, n);
        let mut centroid = Vector::zeros(n);
        for i in 0..n {
            centroid[i] = m.row(i).iter().sum::<f64>() / m.ncols() as f64;
        }
        let centered: Vec<Vector> = points.iter().map(|p| p - &centroid).collect();
        let linear = Subspace::from_points(metric, &centered, subspace_dimension, 1.0)?;
        Self::new(centroid, linear)
    }
    pub fn new(origin: Vector, linear_subspace_base: Subspace) -> Result<Self> {
        if origin.len() != linear_subspace_base.space_dimensions() {
            return Err(NugaError::Value("Origin dimension must match subspace ambient dimension.".into()));
        }
        Ok(AffineSubspace { origin, linear: linear_subspace_base })
    }
    pub fn origin(&self) -> &Vector {
        &self.origin
    }
    pub fn linear_subspace_base(&self) -> &Subspace {
        &self.linear
    }
    pub fn base_space_base(&self) -> &Space {
        self.linear.base_space()
    }
    pub fn ambient_dimension(&self) -> usize {
        self.origin.len()
    }
    pub fn subspace_dimension(&self) -> usize {
        self.linear.subspace_dimensions()
    }
    pub fn to_local_coordinates(&self, world_point: &Vector) -> Result<Vector> {
        self.linear.to_local_coordinates(&(world_point - &self.origin))
    }
    pub fn to_global_coordinates(&self, local: &Vector) -> Result<Vector> {
        Ok(&self.origin + self.linear.to_world_coordinates(local)?)
    }
    pub fn project(&self, point: &Vector) -> Result<Vector> {
        Ok(&self.origin + self.linear.project_vector(&(point - &self.origin))?)
    }
    pub fn distance_to_point(&self, p: &Vector) -> Result<f64> {
        Ok((p - self.project(p)?).norm())
    }
    /// Gap to another affine subspace.
    pub fn distance_to(&self, other: &AffineSubspace) -> Result<f64> {
        let diff = &other.origin - &self.origin;
        let union = self.linear.union(&other.linear)?;
        Ok(union.reject_vector(&diff)?.norm())
    }
    pub fn contains(&self, point: &Vector) -> Result<bool> {
        Ok(self.distance_to_point(point)? < self.linear.tolerances().geometric)
    }
    /// The common affine subspace, or `None` when the two are parallel or skew.
    pub fn intersection(&self, other: &AffineSubspace) -> Result<Option<AffineSubspace>> {
        let tol = self.linear.tolerances().geometric;
        let dim_a = self.subspace_dimension();
        let n = self.ambient_dimension();
        let b2 = -other.linear.get_basis_matrix();
        let sys = mat::hstack(&[&self.linear.get_basis_matrix(), &b2], n);
        let rhs = &other.origin - &self.origin;
        let svd = mat::svd_full(&sys);
        let (rows, cols) = sys.shape();
        let mut s_inv = Mat::zeros(cols, rows);
        if !svd.s.is_empty() {
            let rank_tol = tol * svd.s[0];
            for i in 0..svd.s.len() {
                if svd.s[i] > rank_tol {
                    s_inv[(i, i)] = 1.0 / svd.s[i];
                }
            }
        }
        let solution = svd.vt.transpose() * s_inv * svd.u.transpose() * rhs;
        let x1 = self.to_global_coordinates(&solution.rows(0, dim_a).into_owned())?;
        if other.distance_to_point(&x1)? > tol {
            return Ok(None);
        }
        Ok(Some(AffineSubspace::new(x1, self.linear.intersection(&other.linear)?)?))
    }
    pub fn translate(&self, t: &Vector) -> Result<Self> {
        Self::new(&self.origin + t, self.linear.clone())
    }
    pub fn transform(&self, rotation: &Mat, translation: &Vector) -> Result<Self> {
        Self::new(rotation * &self.origin + translation, self.linear.map_using(rotation)?)
    }
    /// The affine hull; keeps this origin.
    pub fn join(&self, other: &AffineSubspace) -> Result<Self> {
        let mut vectors = self.linear.basis_vectors();
        vectors.extend(other.linear.basis_vectors());
        vectors.push(&other.origin - &self.origin);
        let new_linear = Subspace::from_vectors(self.base_space_base(), &vectors, 1.0, false)?;
        Self::new(self.origin.clone(), new_linear)
    }
    pub fn project_clamped(&self, point: &Vector, min_local: &[f64], max_local: &[f64]) -> Result<Vector> {
        let mut local = self.to_local_coordinates(point)?;
        for i in 0..local.len() {
            if local[i] < min_local[i] {
                local[i] = min_local[i];
            } else if local[i] > max_local[i] {
                local[i] = max_local[i];
            }
        }
        self.to_global_coordinates(&local)
    }
    /// The normal space through the same origin.
    pub fn hodge_dual(&self) -> Result<Self> {
        if self.linear.subspace_dimensions() >= self.ambient_dimension() {
            return Err(NugaError::Runtime("Cannot compute dual of a full-rank space (it is empty).".into()));
        }
        Self::new(self.origin.clone(), self.linear.ga_dual(1.0)?)
    }
    pub fn is_parallel_to(&self, other: &AffineSubspace, angle_tolerance_radians: f64) -> Result<bool> {
        Ok(self.linear.get_max_principal_angle(&other.linear)? < angle_tolerance_radians)
    }
    pub fn is_orthogonal_to(&self, other: &AffineSubspace, angle_tolerance_radians: f64) -> Result<bool> {
        Ok((self.linear.get_min_principal_angle(&other.linear)? - std::f64::consts::FRAC_PI_2).abs() < angle_tolerance_radians)
    }
    pub fn repr(&self) -> String {
        let o: Vec<String> = self.origin.iter().map(|x| format!("{:?}", x)).collect();
        format!("AffineSubspace(origin=[{}], dim={})", o.join(", "), self.subspace_dimension())
    }
}
