/**
 * @nuga/core — numerical geometric algebra over real quadratic spaces, in the browser.
 *
 * A TypeScript API over the Rust/WebAssembly port of NuGApy. Nothing here talks to a
 * server: every computation runs locally in WebAssembly.
 *
 * ```ts
 * import { initNuga, Space } from "@nuga/core";
 * await initNuga();
 * const R3 = Space.euclidean(3);
 * const plane = R3.subspace([[1, 0], [0, 1], [0, 0]]);       // the xy-plane (columns = basis vectors)
 * const rot = R3.rotation(plane, Math.PI / 2);                // a similitude (versor)
 * rot.mapVector([1, 0, 0]);                                   // Float64Array [0, 1, 0]
 * ```
 *
 * Conventions
 * - Vectors are `ArrayLike<number>` in, `Float64Array` out.
 * - Matrices are {@link Matrix} (row-major `Float64Array` + shape). Anything accepted as a
 *   matrix may also be given as nested arrays `number[][]` (rows).
 * - Batch methods (`mapVectors`, `projectVectors`, `applyExponentialBatch`) take N points
 *   packed as one N×n row-major array — e.g. a Three.js `BufferAttribute.array` when n = 3 —
 *   and transform all of them in a single WebAssembly call.
 * - Objects hold WebAssembly memory. It is released automatically when they are garbage
 *   collected; call `dispose()` to release it immediately in hot loops. {@link Quaternion} and
 *   {@link DualQuaternion} are plain values and need no release.
 *
 * Besides subspaces, bivectors and similitudes ({@link Space}) and conformal and projective geometry
 * ({@link Cga}, {@link Pga}) the package has full multivectors ({@link GeometricAlgebra}), quaternions and
 * matrix factorizations ({@link MapSequence}), vector signals ({@link Signals}) and symmetry-equivariant
 * operators ({@link SymmetryGroup}, {@link Symmetry}). Derivatives of functions of all these objects are in {@link Calculus} and
 * {@link SpaceCalculus}, fits of flats, spheres and motions in {@link ObjectFit} and {@link TransformationFit}, and Kalman filters for vectors,
 * versors, subspaces, poses and polyphase signals in {@link LinearKalmanFilter}, {@link KalmanFilter}, {@link MotorFilter} and
 * {@link PolyphaseTracker}. Linear maps between two spaces are in {@link SpaceOutermorphism}, their generators in {@link OuterDerivation}, affine
 * maps, homographies and cameras in {@link ProjectiveMap}, and the fits of all these maps in {@link MapFit}. {@link BilinearForm} holds inertias, stiffnesses,
 * weights and other functions of two vectors. Integrals over curves, surfaces, solids and meshes are in {@link IntegrationDomain}, and forms with their
 * exterior derivatives, pullbacks and integrals in {@link AlternatingForm} and {@link DifferentialForm}.
 */
export { Matrix, type MatrixLike, type VectorLike } from "./internal.js";
export * from "./core.js";
export * from "./calculus.js";
export * from "./integration.js";
export * from "./filtering.js";
export * from "./modes.js";
export * from "./outermorphisms.js";
export * from "./forms.js";
