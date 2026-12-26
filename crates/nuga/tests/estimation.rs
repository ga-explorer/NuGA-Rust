//! Fitted objects and transformations against NuGApy.
mod common;
use common::{replay, Case, Plain};
use nuga::calculus::spaces::{SimilitudeTangent, VectorTangent};
use nuga::estimation::*;
use nuga::filtering::Numbers;
use nuga::geometry::{CGaGeometricSpace, CanonicalCGaGeometricSpace, GeometryCalculus, MotionModel, PGaGeometricSpace, TransformationGroup, WittCGaGeometricSpace};
use nuga::{mat, Mat, Result, Space};

fn objects(c: &Case) {
    let (n, k) = (c.integer("n"), c.integer("k"));
    let e = Space::euclidean(n).unwrap();
    let columns = |key: &str| c.matrix(key).transpose();
    let dx = c.matrices("dx");
    let tangents = |x: &Mat| -> Vec<VectorTangent> { (0..x.ncols()).map(|i| VectorTangent::new(&e, mat::col(x, i), dx[i].clone()).unwrap()).collect() };
    let (flat, ring, w) = (columns("flat"), columns("ring"), c.list("w"));
    let w = Some(w.as_slice());
    let r = |key: &str, x: Result<Vec<f64>>| c.check_result(key, x, 1e-9);
    r("flat", fit_flat(&tangents(&flat), k, w).map(|f| (f.center, (f.attitude, f.squared_error)).plain()));
    r("flat_plain", fit_flat(&flat, k, None).map(|f| (f.center, (f.attitude, f.squared_error)).plain()));
    r("subspace", principal_subspace(&tangents(&flat), k).map(|f| (f.subspace, f.squared_error).plain()));
    r("round", fit_round(&tangents(&ring), k + 1, w).map(|f| (f.center, (f.attitude, (f.radius, (f.squared_error, f.is_converged)))).plain()));
    let plain = |x: &Mat| fit_round(x, k + 1, None).map(|f| (f.center, (f.attitude, (f.radius, (f.squared_error, f.is_converged)))).plain());
    r("round_plain", plain(&ring));
    r("few", plain(&ring.columns(0, k + 1).into_owned()));
    r("isotropic", principal_subspace(&mat::eye(n), k).map(|f| (f.subspace, f.squared_error).plain()));
}

trait Model: MotionModel {
    fn image(&self, x: &SimilitudeTangent, u: &[f64]) -> Result<VectorTangent>;
}
impl Model for PGaGeometricSpace {
    fn image(&self, x: &SimilitudeTangent, u: &[f64]) -> Result<VectorTangent> {
        GeometryCalculus::new(self, x.count()).decode_point(&x.map_subspace(&self.point(u, 1.0)?)?)
    }
}
impl Model for CGaGeometricSpace {
    fn image(&self, x: &SimilitudeTangent, u: &[f64]) -> Result<VectorTangent> {
        Ok(GeometryCalculus::new(self, x.count()).decode_ipns_hyper_sphere(&x.map_subspace(&self.point(u, 1.0)?)?)?.0)
    }
}
fn transformations<G: Model>(c: &Case, g: &G) {
    let [x, y, d, f] = ["x", "y", "d", "f"].map(|key| c.matrix(key).transpose());
    let w = c.list("w");
    let w = Some(w.as_slice());
    let group: TransformationGroup = c.text("group").parse().unwrap();
    let fit = TransformationFit::new(g, group).unwrap();
    let start = g.blade_space().similitude_from_isometry_matrix(&c.matrix("start"), 1.0).unwrap();
    let start = Some(&start);
    let r = |key: &str, q: Result<TransformationFitResult>| c.check_result(key, q.map(|q| (q.transformation, (q.residuals, q.is_converged))), 1e-7);
    r("points", fit.points(&x, &y, w, None));
    r("points_start", fit.points(&x, &y, None, start));
    r("to_planes", fit.points_to_planes(&x, &y, &f, w, None));
    r("lines", fit.lines((&x, &d), (&y, &f), w, 0.7, None));
    r("planes", fit.planes((&x, &d), (&y, &f), w, 0.7, None));
    r("spheres", fit.spheres((&x, &c.list("radii")), (&y, &c.list("images")), w, None));
    let differences = |versor: &SimilitudeTangent| {
        let parts: Vec<Numbers> = (0..4).map(|i| {
            let mut p = Numbers::from(&g.image(versor, x.column(i).as_slice())?);
            p.value -= y.column(i);
            Ok(p)
        }).collect::<Result<_>>()?;
        Ok(Numbers::join(&parts.iter().collect::<Vec<_>>()))
    };
    r("by_function", fit.by_function(differences, start));
    r("bad", fit.points(&x, &y.columns(1, y.ncols() - 1).into_owned(), None, None));
}

#[test]
fn estimation() {
    replay("estimation", |c| {
        let n = c.integer("n");
        match (c.text("kind"), c.has("model").then(|| c.text("model"))) {
            ("objects", _) => objects(c),
            (_, Some("pga")) => transformations(c, &PGaGeometricSpace::create(n).unwrap()),
            (_, Some("witt")) => transformations(c, &WittCGaGeometricSpace::create(n).unwrap()),
            _ => transformations(c, &CanonicalCGaGeometricSpace::create(n).unwrap()),
        }
    });
}
