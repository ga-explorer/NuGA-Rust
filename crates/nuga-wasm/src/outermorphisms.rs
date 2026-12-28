//! WASM bindings for linear maps between spaces, for the projective maps of PGA and for their fits (Rust modules `nuga::outermorphisms`,
//! `nuga::geometry::projective_maps` and `nuga::estimation::linear_maps`).
//!
//! N points cross as a packed N×n array. The TypeScript name of `WSpaceOutermorphism` is `SpaceOutermorphism`, because `Outermorphism` is the map
//! of multivectors of one algebra.
use js_sys::{Array, Function};
use nuga::estimation::{fit_outermorphism, MapFitData, MapFitOptions, MapFitResult, ProjectiveMapFit};
use nuga::filtering::RobustLoss;
use nuga::geometry::{PGaGeometricSpace, PGaProjectiveMap};
use nuga::outermorphisms::{BoostAndRotation, OutermorphismKind, OutermorphismSvd, PolarDecomposition};
use nuga::rng::Rng;
use nuga::symmetry::transforms::ClarkeTransform;
use nuga::{Mat, OuterDerivation, Outermorphism};
use std::sync::Arc;
use wasm_bindgen::prelude::*;

use crate::calculus::{call, returned, WBivectorTangent, WSubspaceTangent, WVectorTangent};
use crate::{je, mat, rows, vecn, JsResult, WBivector, WGaussian, WMultivector, WNoise, WPga, WSimilitude, WSpace, WSubspace};

fn columns(data: &[f64], n: usize) -> JsResult<Mat> {
    if n == 0 || data.len() % n != 0 {
        return Err(JsError::new(&format!("ValueError: expected {n} numbers for each object")));
    }
    Ok(Mat::from_column_slice(n, data.len() / n, data))
}

/// A linear map between two spaces that also maps blades, bivectors and multivectors.
#[wasm_bindgen]
pub struct WSpaceOutermorphism {
    pub(crate) inner: Outermorphism,
}
type Om = WSpaceOutermorphism;
fn om(f: nuga::Result<Outermorphism>) -> JsResult<Om> {
    Ok(WSpaceOutermorphism { inner: f.map_err(je)? })
}
fn sub(b: nuga::Result<nuga::Subspace>) -> JsResult<WSubspace> {
    Ok(WSubspace { inner: b.map_err(je)? })
}
fn sim(b: nuga::Result<nuga::Similitude>) -> JsResult<WSimilitude> {
    Ok(WSimilitude { inner: b.map_err(je)? })
}

macro_rules! simple {
    ($($js:literal $name:ident -> $out:ident;)*) => {
        #[wasm_bindgen]
        impl WSpaceOutermorphism {
            $(#[wasm_bindgen(js_name = $js)]
            pub fn $name(&self) -> simple!(@type $out) {
                simple!(@value $out self.inner.$name())
            })*
        }
    };
    (@type bool) => { bool };
    (@type flag) => { JsResult<bool> };
    (@type number) => { JsResult<f64> };
    (@type map) => { JsResult<WSpaceOutermorphism> };
    (@type blade) => { JsResult<WSubspace> };
    (@value bool $e:expr) => { $e };
    (@value flag $e:expr) => { $e.map_err(je) };
    (@value number $e:expr) => { $e.map_err(je) };
    (@value map $e:expr) => { om($e) };
    (@value blade $e:expr) => { sub($e) };
}
simple! {
    "isOperator" is_operator -> bool; "isInjective" is_injective -> bool; "isSurjective" is_surjective -> bool; "isInvertible" is_invertible -> bool;
    "isIsometry" is_isometry -> bool; "isSimilarity" is_similarity -> bool; "isAutomorphism" is_automorphism -> bool;
    "isSimilitude" is_similitude -> bool; "isRotation" is_rotation -> bool; "isOrientationPreserving" is_orientation_preserving -> bool;
    "isZero" is_zero -> bool; "isScaling" is_scaling -> bool; "isIdentity" is_identity -> bool; "isProjection" is_projection -> bool;
    "isInvolution" is_involution -> bool; "isOrthogonalProjection" is_orthogonal_projection -> bool; "isSelfAdjoint" is_self_adjoint -> bool;
    "isSkewAdjoint" is_skew_adjoint -> bool; "isNormal" is_normal -> flag;
    "determinant" determinant -> number; "trace" trace -> number; "norm" norm -> number; "conditionNumber" condition_number -> number;
    "distanceToIsometry" distance_to_isometry -> number; "isFiniteOrder" is_finite_order -> bool; "volumePreservingPart" volume_preserving_part -> map;
    "kernel" kernel -> blade; "image" image -> blade;
    "adjugate" adjugate -> map; "inverse" inverse -> map; "transpose" transpose -> map; "adjoint" adjoint -> map;
    "inverseTranspose" inverse_transpose -> map; "inverseAdjoint" inverse_adjoint -> map; "symmetricPart" symmetric_part -> map;
    "skewPart" skew_part -> map;
}

#[wasm_bindgen]
impl WSpaceOutermorphism {
    #[wasm_bindgen(js_name = fromMatrix)]
    pub fn from_matrix(input: &WSpace, output: &WSpace, matrix: &[f64]) -> JsResult<Om> {
        om(Outermorphism::from_matrix(&input.inner, &mat(matrix, output.inner.dimensions(), input.inner.dimensions())?, Some(&output.inner)))
    }
    /// The frames have k packed vectors each.
    #[wasm_bindgen(js_name = fromFrames)]
    pub fn from_frames(input: &WSpace, output: &WSpace, input_frame: &[f64], output_frame: &[f64]) -> JsResult<Om> {
        let (x, y) = (columns(input_frame, input.inner.dimensions())?, columns(output_frame, output.inner.dimensions())?);
        om(Outermorphism::from_frames(&input.inner, &x, &y, Some(&output.inner)))
    }
    pub fn scaling(input: &WSpace, output: &WSpace, factor: f64) -> JsResult<Om> {
        om(Outermorphism::scaling(&input.inner, factor, Some(&output.inner)))
    }
    #[wasm_bindgen(js_name = coordinateSelection)]
    pub fn coordinate_selection(input: &WSpace, output: &WSpace, indices: Vec<usize>) -> JsResult<Om> {
        om(Outermorphism::coordinate_selection(&input.inner, &indices, &output.inner))
    }
    #[wasm_bindgen(js_name = coordinateEmbedding)]
    pub fn coordinate_embedding(input: &WSpace, output: &WSpace, indices: Vec<usize>) -> JsResult<Om> {
        om(Outermorphism::coordinate_embedding(&input.inner, &indices, &output.inner))
    }
    #[wasm_bindgen(js_name = fromSimilitude)]
    pub fn from_similitude(similitude: &WSimilitude) -> JsResult<Om> {
        om(Outermorphism::from_similitude(&similitude.inner, None))
    }
    #[wasm_bindgen(js_name = fromBivector)]
    pub fn from_bivector(bivector: &WBivector) -> JsResult<Om> {
        om(Outermorphism::from_bivector(&bivector.inner))
    }
    #[wasm_bindgen(js_name = subspaceEmbedding)]
    pub fn subspace_embedding(subspace: &WSubspace) -> JsResult<Om> {
        om(Outermorphism::subspace_embedding(&subspace.inner))
    }
    /// The projection (1), rejection (2) or reflection (3) of a subspace.
    #[wasm_bindgen(js_name = ofSubspace)]
    pub fn of_subspace(subspace: &WSubspace, kind: u32) -> JsResult<Om> {
        om(match kind {
            1 => Outermorphism::subspace_projection(&subspace.inner, None),
            2 => Outermorphism::subspace_rejection(&subspace.inner, None),
            _ => Outermorphism::subspace_reflection(&subspace.inner, None),
        })
    }
    /// The reflection in a hyperplane, or the projection on it.
    #[wasm_bindgen(js_name = ofHyperplane)]
    pub fn of_hyperplane(space: &WSpace, normal: &[f64], is_reflection: bool) -> JsResult<Om> {
        om(if is_reflection {
            Outermorphism::hyperplane_reflection(&space.inner, normal, None)
        } else {
            Outermorphism::hyperplane_projection(&space.inner, normal, None)
        })
    }
    #[wasm_bindgen(js_name = changeOfCoordinates)]
    pub fn change_of_coordinates(input: &WSpace, output: &WSpace) -> JsResult<Om> {
        om(Outermorphism::change_of_coordinates(&input.inner, &output.inner))
    }
    #[wasm_bindgen(js_name = directSum)]
    pub fn direct_sum(first: &Om, second: &Om, input: Option<WSpace>, output: Option<WSpace>) -> JsResult<Om> {
        let spaces = [input, output].map(|s| s.map(|s| s.inner));
        om(Outermorphism::direct_sum(&[&first.inner, &second.inner], spaces[0].as_ref(), spaces[1].as_ref()))
    }
    /// The reduced Clarke transform of n channels to the planes of some pairs, or of all pairs.
    #[wasm_bindgen(js_name = clarkePlanes)]
    pub fn clarke_planes(n: usize, pairs: Vec<usize>) -> JsResult<Om> {
        om(ClarkeTransform::new(n).and_then(|c| c.get_plane_outermorphism(&pairs)))
    }

    #[wasm_bindgen(js_name = inputSpace)]
    pub fn input_space(&self) -> WSpace {
        WSpace { inner: self.inner.input_space().clone() }
    }
    #[wasm_bindgen(js_name = outputSpace)]
    pub fn output_space(&self) -> WSpace {
        WSpace { inner: self.inner.output_space().clone() }
    }
    #[wasm_bindgen(getter)]
    pub fn rows(&self) -> usize {
        self.inner.matrix().nrows()
    }
    #[wasm_bindgen(getter)]
    pub fn cols(&self) -> usize {
        self.inner.matrix().ncols()
    }
    pub fn matrix(&self) -> Vec<f64> {
        rows(self.inner.matrix())
    }
    #[wasm_bindgen(getter)]
    pub fn rank(&self) -> usize {
        self.inner.rank()
    }
    #[wasm_bindgen(js_name = similarityFactor)]
    pub fn similarity_factor(&self) -> Option<f64> {
        self.inner.get_similarity_factor()
    }
    /// The names of the properties, separated by spaces.
    pub fn classify(&self) -> String {
        OutermorphismKind::names(self.inner.classify()).join(" ")
    }
    #[wasm_bindgen(js_name = toSimilitude)]
    pub fn to_similitude(&self) -> JsResult<WSimilitude> {
        sim(self.inner.to_similitude())
    }
    #[wasm_bindgen(js_name = nearestSimilitude)]
    pub fn nearest_similitude(&self) -> JsResult<WSimilitude> {
        sim(self.inner.nearest_similitude())
    }
    #[wasm_bindgen(js_name = signAndLogDeterminant)]
    pub fn sign_and_log_determinant(&self) -> JsResult<Vec<f64>> {
        let (sign, log) = self.inner.sign_and_log_determinant().map_err(je)?;
        Ok(vec![sign, log])
    }
    #[wasm_bindgen(js_name = characteristicCoefficients)]
    pub fn characteristic_coefficients(&self) -> JsResult<Vec<f64>> {
        self.inner.characteristic_coefficients().map_err(je)
    }
    #[wasm_bindgen(js_name = volumeFactor)]
    pub fn volume_factor(&self) -> JsResult<f64> {
        self.inner.volume_factor(None).map_err(je)
    }
    #[wasm_bindgen(js_name = volumeFactorOf)]
    pub fn volume_factor_of(&self, subspace: &WSubspace) -> JsResult<f64> {
        self.inner.volume_factor(Some(&subspace.inner)).map_err(je)
    }
    pub fn svd(&self) -> JsResult<WOutermorphismSvd> {
        Ok(WOutermorphismSvd { inner: self.inner.singular_value_decomposition().map_err(je)? })
    }
    pub fn polar(&self) -> JsResult<WMapPolarDecomposition> {
        Ok(WMapPolarDecomposition { inner: self.inner.polar_decomposition().map_err(je)? })
    }
    #[wasm_bindgen(js_name = lowRankApproximation)]
    pub fn low_rank_approximation(&self, rank: usize) -> JsResult<Om> {
        om(self.inner.low_rank_approximation(rank))
    }
    pub fn pseudoinverse(&self, rank: Option<usize>) -> JsResult<Om> {
        om(self.inner.pseudoinverse(rank))
    }
    #[wasm_bindgen(js_name = restrictInput)]
    pub fn restrict_input(&self, subspace: &WSubspace) -> JsResult<Om> {
        om(self.inner.restrict(Some(&subspace.inner), None))
    }
    #[wasm_bindgen(js_name = restrictOutput)]
    pub fn restrict_output(&self, subspace: &WSubspace) -> JsResult<Om> {
        om(self.inner.restrict(None, Some(&subspace.inner)))
    }
    pub fn interpolate(&self, other: &Om, t: f64) -> JsResult<Om> {
        om(self.inner.interpolate(&other.inner, t))
    }
    pub fn compose(&self, first: &Om) -> JsResult<Om> {
        om(self.inner.compose(&first.inner))
    }
    pub fn power(&self, exponent: i32) -> JsResult<Om> {
        om(self.inner.power(exponent))
    }
    #[wasm_bindgen(js_name = fractionalPower)]
    pub fn fractional_power(&self, exponent: f64) -> JsResult<Om> {
        om(self.inner.fractional_power(exponent))
    }
    pub fn log(&self) -> JsResult<WOuterDerivation> {
        od(self.inner.log())
    }
    #[wasm_bindgen(js_name = skewBivector)]
    pub fn skew_bivector(&self) -> JsResult<WBivector> {
        Ok(WBivector { inner: self.inner.skew_bivector().map_err(je)? })
    }
    #[wasm_bindgen(js_name = compoundMatrix)]
    pub fn compound_matrix(&self, grade: usize) -> JsResult<Vec<f64>> {
        Ok(rows(&self.inner.compound_matrix(grade).map_err(je)?))
    }
    /// `[re, im, subspace, …]`
    #[wasm_bindgen(js_name = invariantEigenspaces)]
    pub fn invariant_eigenspaces(&self) -> JsResult<Array> {
        let out = Array::new();
        for e in self.inner.get_invariant_eigenspaces().map_err(je)? {
            out.push(&JsValue::from(e.re));
            out.push(&JsValue::from(e.im));
            out.push(&JsValue::from(WSubspace { inner: e.subspace }));
        }
        Ok(out)
    }

    #[wasm_bindgen(js_name = mapVectors)]
    pub fn map_vectors(&self, points: &[f64]) -> JsResult<Vec<f64>> {
        let x = columns(points, self.cols())?;
        Ok(self.inner.map(&x).map_err(je)?.as_slice().to_vec())
    }
    #[wasm_bindgen(js_name = mapSubspace)]
    pub fn map_subspace(&self, x: &WSubspace) -> JsResult<WSubspace> {
        sub(self.inner.map(&x.inner))
    }
    #[wasm_bindgen(js_name = mapBivector)]
    pub fn map_bivector(&self, x: &WBivector) -> JsResult<WBivector> {
        Ok(WBivector { inner: self.inner.map(&x.inner).map_err(je)? })
    }
    #[wasm_bindgen(js_name = mapMultivector)]
    pub fn map_multivector(&self, x: &WMultivector) -> JsResult<WMultivector> {
        Ok(WMultivector { inner: self.inner.map(&x.inner).map_err(je)? })
    }
    #[wasm_bindgen(js_name = mapVectorTangent)]
    pub fn map_vector_tangent(&self, x: &WVectorTangent) -> JsResult<WVectorTangent> {
        Ok(WVectorTangent { inner: self.inner.map(&x.inner).map_err(je)? })
    }
    #[wasm_bindgen(js_name = mapSubspaceTangent)]
    pub fn map_subspace_tangent(&self, x: &WSubspaceTangent) -> JsResult<WSubspaceTangent> {
        Ok(WSubspaceTangent { inner: self.inner.map(&x.inner).map_err(je)? })
    }
    #[wasm_bindgen(js_name = mapBivectorTangent)]
    pub fn map_bivector_tangent(&self, x: &WBivectorTangent) -> JsResult<WBivectorTangent> {
        Ok(WBivectorTangent { inner: self.inner.map(&x.inner).map_err(je)? })
    }
    #[wasm_bindgen(js_name = mapHyperplaneNormal)]
    pub fn map_hyperplane_normal(&self, normal: &[f64]) -> JsResult<Vec<f64>> {
        Ok(self.inner.map_hyperplane_normal(&vecn(normal)).map_err(je)?.as_slice().to_vec())
    }
    #[wasm_bindgen(js_name = mapDualSubspace)]
    pub fn map_dual_subspace(&self, x: &WSubspace) -> JsResult<WSubspace> {
        sub(self.inner.map_dual_subspace(&x.inner))
    }
    #[wasm_bindgen(js_name = pullBack)]
    pub fn pull_back(&self, x: &WSubspace) -> JsResult<WSubspace> {
        sub(self.inner.pull_back(&x.inner))
    }
}

#[wasm_bindgen]
impl WSpaceOutermorphism {
    pub fn copy(&self) -> Om {
        WSpaceOutermorphism { inner: self.inner.clone() }
    }
    /// The solutions of `f(x) = y` for packed vectors y.
    pub fn solve(&self, y: &[f64]) -> JsResult<Vec<f64>> {
        Ok(self.inner.solve_many(&columns(y, self.inner.output_space().dimensions())?).map_err(je)?.as_slice().to_vec())
    }
    #[wasm_bindgen(js_name = solveLeastSquares)]
    pub fn solve_least_squares(&self, y: &[f64]) -> JsResult<Vec<f64>> {
        Ok(self.inner.solve_least_squares(&columns(y, self.inner.output_space().dimensions())?).map_err(je)?.as_slice().to_vec())
    }
    #[wasm_bindgen(js_name = conditionNumberOfGrade)]
    pub fn condition_number_of_grade(&self, grade: usize) -> JsResult<f64> {
        self.inner.condition_number_of_grade(grade).map_err(je)
    }
    #[wasm_bindgen(js_name = randomWithSingularValues)]
    pub fn random_with_singular_values(seed: u32, input: &WSpace, output: &WSpace, values: &[f64]) -> JsResult<Om> {
        om(Outermorphism::random_with_singular_values(&mut Rng::new(seed as u64), &input.inner, values, Some(&output.inner)))
    }
    /// The mean of some maps, which this call takes over.
    pub fn mean(maps: Vec<WSpaceOutermorphism>, weights: Option<Vec<f64>>) -> JsResult<Om> {
        om(Outermorphism::mean(&maps.iter().map(|f| &f.inner).collect::<Vec<_>>(), weights.as_deref()))
    }
    #[wasm_bindgen(js_name = getOrder)]
    pub fn get_order(&self, max_order: usize) -> JsResult<Option<usize>> {
        self.inner.get_order(max_order).map_err(je)
    }
    #[wasm_bindgen(js_name = conjugateBy)]
    pub fn conjugate_by(&self, change: &WSpaceOutermorphism) -> JsResult<Om> {
        om(self.inner.conjugate_by(&change.inner))
    }
    #[wasm_bindgen(js_name = boostAndRotation)]
    pub fn boost_and_rotation(&self, observer: &[f64]) -> JsResult<WBoostAndRotation> {
        Ok(WBoostAndRotation { inner: self.inner.boost_and_rotation(&vecn(observer)).map_err(je)? })
    }
}
/// The parts of a Lorentz transformation for an observer.
#[wasm_bindgen]
pub struct WBoostAndRotation {
    inner: BoostAndRotation,
}
#[wasm_bindgen]
impl WBoostAndRotation {
    pub fn observer(&self) -> Vec<f64> {
        self.inner.observer.as_slice().to_vec()
    }
    pub fn boost(&self) -> Om {
        WSpaceOutermorphism { inner: self.inner.boost.clone() }
    }
    pub fn rotation(&self) -> Om {
        WSpaceOutermorphism { inner: self.inner.rotation.clone() }
    }
    #[wasm_bindgen(getter)]
    pub fn rapidity(&self) -> f64 {
        self.inner.rapidity
    }
    pub fn velocity(&self) -> Vec<f64> {
        self.inner.velocity.as_slice().to_vec()
    }
    pub fn bivector(&self) -> WBivector {
        WBivector { inner: self.inner.bivector.clone() }
    }
}

/// The principal directions and stretches of a map.
#[wasm_bindgen]
pub struct WOutermorphismSvd {
    inner: Arc<OutermorphismSvd>,
}
#[wasm_bindgen]
impl WOutermorphismSvd {
    #[wasm_bindgen(js_name = singularValues)]
    pub fn singular_values(&self) -> Vec<f64> {
        self.inner.singular_values.as_slice().to_vec()
    }
    #[wasm_bindgen(js_name = inputVectors)]
    pub fn input_vectors(&self) -> Vec<f64> {
        rows(&self.inner.input_vectors)
    }
    #[wasm_bindgen(js_name = outputVectors)]
    pub fn output_vectors(&self) -> Vec<f64> {
        rows(&self.inner.output_vectors)
    }
    #[wasm_bindgen(getter)]
    pub fn rank(&self) -> usize {
        self.inner.rank()
    }
    #[wasm_bindgen(js_name = largestGain)]
    pub fn largest_gain(&self, grade: usize) -> JsResult<f64> {
        self.inner.largest_gain(grade).map_err(je)
    }
    #[wasm_bindgen(js_name = smallestGain)]
    pub fn smallest_gain(&self, grade: usize) -> JsResult<f64> {
        self.inner.smallest_gain(grade).map_err(je)
    }
    #[wasm_bindgen(js_name = inputSubspace)]
    pub fn input_subspace(&self, grade: usize) -> JsResult<WSubspace> {
        sub(self.inner.input_subspace(grade))
    }
    #[wasm_bindgen(js_name = outputSubspace)]
    pub fn output_subspace(&self, grade: usize) -> JsResult<WSubspace> {
        sub(self.inner.output_subspace(grade))
    }
}

/// The parts of a map.
#[wasm_bindgen]
pub struct WMapPolarDecomposition {
    inner: PolarDecomposition,
}
#[wasm_bindgen]
impl WMapPolarDecomposition {
    pub fn isometry(&self) -> Om {
        WSpaceOutermorphism { inner: self.inner.isometry.clone() }
    }
    pub fn stretch(&self) -> Om {
        WSpaceOutermorphism { inner: self.inner.stretch.clone() }
    }
    #[wasm_bindgen(js_name = outputStretch)]
    pub fn output_stretch(&self) -> JsResult<Om> {
        om(self.inner.output_stretch())
    }
}

/// The generator of a linear flow.
#[wasm_bindgen]
pub struct WOuterDerivation {
    inner: OuterDerivation,
}
fn od(d: nuga::Result<OuterDerivation>) -> JsResult<WOuterDerivation> {
    Ok(WOuterDerivation { inner: d.map_err(je)? })
}
#[wasm_bindgen]
impl WOuterDerivation {
    #[wasm_bindgen(js_name = fromMatrix)]
    pub fn from_matrix(space: &WSpace, matrix: &[f64]) -> JsResult<WOuterDerivation> {
        let n = space.inner.dimensions();
        od(OuterDerivation::from_matrix(&space.inner, &mat(matrix, n, n)?))
    }
    #[wasm_bindgen(js_name = fromBivector)]
    pub fn from_bivector(bivector: &WBivector) -> JsResult<WOuterDerivation> {
        od(OuterDerivation::from_bivector(&bivector.inner))
    }
    pub fn space(&self) -> WSpace {
        WSpace { inner: self.inner.space().clone() }
    }
    pub fn matrix(&self) -> Vec<f64> {
        rows(self.inner.matrix())
    }
    #[wasm_bindgen(js_name = toOutermorphism)]
    pub fn to_outermorphism(&self) -> Om {
        WSpaceOutermorphism { inner: self.inner.to_outermorphism() }
    }
    #[wasm_bindgen(js_name = mapBivector)]
    pub fn map_bivector(&self, x: &WBivector) -> JsResult<WBivector> {
        Ok(WBivector { inner: self.inner.map_bivector(&x.inner).map_err(je)? })
    }
    #[wasm_bindgen(js_name = mapMultivector)]
    pub fn map_multivector(&self, x: &WMultivector) -> JsResult<WMultivector> {
        Ok(WMultivector { inner: self.inner.map_multivector(&x.inner).map_err(je)? })
    }
    #[wasm_bindgen(js_name = rateOf)]
    pub fn rate_of(&self, x: &WSubspace) -> JsResult<WSubspaceTangent> {
        Ok(WSubspaceTangent { inner: self.inner.rate_of(&x.inner).map_err(je)? })
    }
    pub fn exp(&self, time: f64) -> JsResult<Om> {
        om(self.inner.exp(time))
    }
    pub fn copy(&self) -> WOuterDerivation {
        WOuterDerivation { inner: self.inner.clone() }
    }
    /// The flow of a derivation that depends on the time. This call takes over the derivations that the function returns.
    #[wasm_bindgen(js_name = magnusExp)]
    pub fn magnus_exp(rate: &Function, start: f64, end: f64, steps: usize) -> JsResult<Om> {
        om(OuterDerivation::magnus_exp(|t| Ok(returned::<WOuterDerivation>(call(rate, t)?, "an OuterDerivation")?.inner), start, end, steps))
    }
    #[wasm_bindgen(js_name = magnusExpOfSamples)]
    pub fn magnus_exp_of_samples(times: &[f64], samples: Vec<WOuterDerivation>) -> JsResult<Om> {
        om(OuterDerivation::magnus_exp_of_samples(times, &samples.into_iter().map(|d| d.inner).collect::<Vec<_>>()))
    }
    pub fn commutator(&self, other: &WOuterDerivation) -> JsResult<WOuterDerivation> {
        od(self.inner.commutator(&other.inner))
    }
    pub fn add(&self, other: &WOuterDerivation) -> JsResult<WOuterDerivation> {
        od(self.inner.add(&other.inner))
    }
    pub fn times(&self, factor: f64) -> JsResult<WOuterDerivation> {
        od(self.inner.times(factor))
    }
    pub fn trace(&self) -> JsResult<f64> {
        self.inner.trace().map_err(je)
    }
    #[wasm_bindgen(js_name = symmetricPart)]
    pub fn symmetric_part(&self) -> JsResult<WOuterDerivation> {
        od(self.inner.symmetric_part())
    }
    #[wasm_bindgen(js_name = skewBivector)]
    pub fn skew_bivector(&self) -> JsResult<WBivector> {
        Ok(WBivector { inner: self.inner.skew_bivector().map_err(je)? })
    }
    #[wasm_bindgen(js_name = generatesIsometries)]
    pub fn generates_isometries(&self) -> bool {
        self.inner.generates_isometries()
    }
    #[wasm_bindgen(js_name = compoundMatrix)]
    pub fn compound_matrix(&self, grade: usize) -> JsResult<Vec<f64>> {
        Ok(rows(&self.inner.compound_matrix(grade).map_err(je)?))
    }
}

// ------------------------------------------------------------------------------------------------------- projective maps

/// An affine map, a homography or a camera.
#[wasm_bindgen]
pub struct WProjectiveMap {
    pub(crate) inner: PGaProjectiveMap,
}
type Pm = WProjectiveMap;
fn pm(f: nuga::Result<PGaProjectiveMap>) -> JsResult<Pm> {
    Ok(WProjectiveMap { inner: f.map_err(je)? })
}
fn dimensions(space: &PGaGeometricSpace) -> usize {
    space.euclidean_space_base.dimensions()
}
#[wasm_bindgen]
impl WProjectiveMap {
    pub fn affine(space: &WPga, linear: Option<Vec<f64>>, translation: Option<Vec<f64>>, output: &WPga) -> JsResult<Pm> {
        let linear = linear.map(|l| mat(&l, dimensions(&output.inner), dimensions(&space.inner))).transpose()?;
        pm(space.inner.affine_map(linear.as_ref(), translation.as_deref(), Some(&output.inner)))
    }
    #[wasm_bindgen(js_name = ofMotor)]
    pub fn of_motor(space: &WPga, motor: &WSimilitude) -> JsResult<Pm> {
        pm(space.inner.motor_map(&motor.inner))
    }
    pub fn homography(space: &WPga, matrix: &[f64], output: &WPga) -> JsResult<Pm> {
        pm(space.inner.homography(&mat(matrix, dimensions(&output.inner) + 1, dimensions(&space.inner) + 1)?, Some(&output.inner)))
    }
    pub fn camera(space: &WPga, calibration: &[f64], rotation: Option<Vec<f64>>, translation: Option<Vec<f64>>) -> JsResult<Pm> {
        let n = dimensions(&space.inner);
        let rotation = rotation.map(|r| mat(&r, n, n)).transpose()?;
        pm(space.inner.pinhole_camera(&mat(calibration, n, n)?, rotation.as_ref(), translation.as_deref(), None))
    }
    #[wasm_bindgen(js_name = inputSpace)]
    pub fn input_space(&self) -> WPga {
        WPga { inner: self.inner.input_space().clone() }
    }
    #[wasm_bindgen(js_name = outputSpace)]
    pub fn output_space(&self) -> WPga {
        WPga { inner: self.inner.output_space().clone() }
    }
    pub fn outermorphism(&self) -> Om {
        WSpaceOutermorphism { inner: self.inner.outermorphism().clone() }
    }
    #[wasm_bindgen(getter)]
    pub fn rows(&self) -> usize {
        self.inner.matrix().nrows()
    }
    #[wasm_bindgen(getter)]
    pub fn cols(&self) -> usize {
        self.inner.matrix().ncols()
    }
    pub fn matrix(&self) -> Vec<f64> {
        rows(self.inner.matrix())
    }
    #[wasm_bindgen(getter, js_name = isAffine)]
    pub fn is_affine(&self) -> bool {
        self.inner.is_affine()
    }
    #[wasm_bindgen(js_name = mapPoints)]
    pub fn map_points(&self, points: &[f64]) -> JsResult<Vec<f64>> {
        Ok(self.inner.map_points(&columns(points, self.cols() - 1)?).map_err(je)?.as_slice().to_vec())
    }
    pub fn depths(&self, points: &[f64]) -> JsResult<Vec<f64>> {
        Ok(self.inner.depths(&columns(points, self.cols() - 1)?).map_err(je)?.as_slice().to_vec())
    }
    #[wasm_bindgen(js_name = mapFlat)]
    pub fn map_flat(&self, flat: &WSubspace) -> JsResult<WSubspace> {
        sub(self.inner.map_flat(&flat.inner))
    }
    #[wasm_bindgen(js_name = mapDualFlat)]
    pub fn map_dual_flat(&self, flat: &WSubspace) -> JsResult<WSubspace> {
        sub(self.inner.map_dual_flat(&flat.inner))
    }
    #[wasm_bindgen(js_name = pullBackFlat)]
    pub fn pull_back_flat(&self, flat: &WSubspace) -> JsResult<WSubspace> {
        sub(self.inner.pull_back_flat(&flat.inner))
    }
    #[wasm_bindgen(js_name = pullBackDualFlat)]
    pub fn pull_back_dual_flat(&self, flat: &WSubspace) -> JsResult<WSubspace> {
        sub(self.inner.pull_back_dual_flat(&flat.inner))
    }
    #[wasm_bindgen(js_name = mapFlatTangent)]
    pub fn map_flat_tangent(&self, flat: &WSubspaceTangent) -> JsResult<WSubspaceTangent> {
        Ok(WSubspaceTangent { inner: self.inner.map_flat(&flat.inner).map_err(je)? })
    }
    pub fn center(&self) -> JsResult<Vec<f64>> {
        Ok(self.inner.center().map_err(je)?.as_slice().to_vec())
    }
    #[wasm_bindgen(js_name = linearPart)]
    pub fn linear_part(&self) -> JsResult<Om> {
        om(self.inner.linear_part())
    }
    /// The calibration, the rotation and the translation, one after the other.
    #[wasm_bindgen(js_name = cameraParameters)]
    pub fn camera_parameters(&self) -> JsResult<Vec<f64>> {
        let p = self.inner.camera_parameters().map_err(je)?;
        Ok([rows(&p.calibration), rows(&p.rotation), p.translation.as_slice().to_vec()].concat())
    }
    #[wasm_bindgen(js_name = tryToMotor)]
    pub fn try_to_motor(&self) -> JsResult<Option<WSimilitude>> {
        Ok(self.inner.try_to_motor().map_err(je)?.map(|inner| WSimilitude { inner }))
    }
    pub fn interpolate(&self, other: &Pm, t: f64) -> JsResult<Pm> {
        pm(self.inner.interpolate(&other.inner, t))
    }
    pub fn compose(&self, first: &Pm) -> JsResult<Pm> {
        pm(self.inner.compose(&first.inner))
    }
    pub fn inverse(&self) -> JsResult<Pm> {
        pm(self.inner.inverse())
    }
}

// ----------------------------------------------------------------------------------------------------------------- fits

enum FittedMap {
    Linear(MapFitResult<Outermorphism>),
    Projective(MapFitResult<PGaProjectiveMap>),
}
/// A fitted map with its uncertainty.
#[wasm_bindgen]
pub struct WMapFitResult {
    inner: FittedMap,
}
macro_rules! fitted {
    ($self:ident, $r:ident => $e:expr) => {
        match &$self.inner {
            FittedMap::Linear($r) => $e,
            FittedMap::Projective($r) => $e,
        }
    };
}
#[wasm_bindgen]
impl WMapFitResult {
    #[wasm_bindgen(js_name = linearMap)]
    pub fn linear_map(&self) -> Option<Om> {
        match &self.inner {
            FittedMap::Linear(r) => Some(WSpaceOutermorphism { inner: r.map.clone() }),
            _ => None,
        }
    }
    #[wasm_bindgen(js_name = projectiveMap)]
    pub fn projective_map(&self) -> Option<Pm> {
        match &self.inner {
            FittedMap::Projective(r) => Some(WProjectiveMap { inner: r.map.clone() }),
            _ => None,
        }
    }
    pub fn covariance(&self) -> Vec<f64> {
        fitted!(self, r => rows(&r.covariance))
    }
    #[wasm_bindgen(js_name = pointCovariance)]
    pub fn point_covariance(&self, point: &[f64]) -> JsResult<Vec<f64>> {
        Ok(rows(&fitted!(self, r => r.point_covariance(point)).map_err(je)?))
    }
    /// The image of a blade with its covariance.
    #[wasm_bindgen(js_name = subspaceCovariance)]
    pub fn subspace_covariance(&self, subspace: &WSubspace, covariance: &WNoise) -> JsResult<WGaussian> {
        WGaussian::of_subspace(&fitted!(self, r => r.subspace_covariance(&subspace.inner, covariance)).map_err(je)?)
    }
    pub fn residuals(&self) -> Vec<f64> {
        fitted!(self, r => r.residuals.as_slice().to_vec())
    }
    #[wasm_bindgen(js_name = lineResiduals)]
    pub fn line_residuals(&self) -> Vec<f64> {
        fitted!(self, r => r.line_residuals.as_slice().to_vec())
    }
    pub fn weights(&self) -> Vec<f64> {
        fitted!(self, r => r.weights.clone())
    }
    #[wasm_bindgen(getter, js_name = standardDeviation)]
    pub fn standard_deviation(&self) -> f64 {
        fitted!(self, r => r.standard_deviation)
    }
    #[wasm_bindgen(getter)]
    pub fn error(&self) -> f64 {
        fitted!(self, r => r.error())
    }
    #[wasm_bindgen(getter, js_name = isConverged)]
    pub fn is_converged(&self) -> bool {
        fitted!(self, r => r.is_converged)
    }
    #[wasm_bindgen(getter)]
    pub fn iterations(&self) -> usize {
        fitted!(self, r => r.iterations)
    }
}
/// The options of a fit of maps.
#[wasm_bindgen]
pub struct WMapFitOptions {
    inner: MapFitOptions,
}
#[wasm_bindgen]
impl WMapFitOptions {
    /// The loss is `[1, threshold]` for Huber's loss, where 0 is the default, or `[2, degrees of freedom]` for Student's t distribution.
    #[wasm_bindgen(constructor)]
    pub fn new(loss: Option<Vec<f64>>, standard_deviation: Option<f64>, start_count: usize, max_iterations: usize, tolerance: f64) -> JsResult<WMapFitOptions> {
        let loss = match loss.as_deref() {
            None => None,
            Some([1.0, k, ..]) if *k == 0.0 => Some(RobustLoss::huber()),
            Some([1.0, k, ..]) => Some(RobustLoss::huber_at(*k).map_err(je)?),
            Some([2.0, v, ..]) => Some(RobustLoss::student_t(*v).map_err(je)?),
            _ => return Err(JsError::new("ValueError: unknown loss")),
        };
        Ok(WMapFitOptions { inner: MapFitOptions { loss, standard_deviation, start_count, max_iterations, tolerance } })
    }
    /// The linear map between two spaces that fits some vectors.
    #[wasm_bindgen(js_name = fitLinear)]
    pub fn fit_linear(&self, input: &WSpace, output: &WSpace, source: &[f64], target: &[f64], weights: Option<Vec<f64>>) -> JsResult<WMapFitResult> {
        let (x, y) = (columns(source, input.inner.dimensions())?, columns(target, output.inner.dimensions())?);
        let r = fit_outermorphism(&input.inner, &x, &y, Some(&output.inner), weights.as_deref(), &self.inner).map_err(je)?;
        Ok(WMapFitResult { inner: FittedMap::Linear(r) })
    }
    /// An affine map, a homography or a camera from points and from lines with two points each.
    #[wasm_bindgen(js_name = fitProjective)]
    #[allow(clippy::too_many_arguments)]
    pub fn fit_projective(
        &self, input: &WPga, output: &WPga, is_affine: bool, source: &[f64], target: &[f64], starts: &[f64], ends: &[f64], target_starts: &[f64],
        target_ends: &[f64], weights: Option<Vec<f64>>, line_weights: Option<Vec<f64>>,
    ) -> JsResult<WMapFitResult> {
        let (n, q) = (dimensions(&input.inner), dimensions(&output.inner));
        let (x, y) = (columns(source, n)?, columns(target, q)?);
        let (a, b, u, v) = (columns(starts, n)?, columns(ends, n)?, columns(target_starts, q)?, columns(target_ends, q)?);
        let data = MapFitData { weights: weights.as_deref(), line_weights: line_weights.as_deref(), ..MapFitData::from_points(&x, &y) };
        let data = if a.ncols() + u.ncols() > 0 { data.with_lines((&a, &b), (&u, &v)) } else { data };
        let fit = ProjectiveMapFit { is_affine, options: self.inner, ..ProjectiveMapFit::new(&input.inner, Some(&output.inner)) };
        Ok(WMapFitResult { inner: FittedMap::Projective(fit.fit(&data).map_err(je)?) })
    }
}
