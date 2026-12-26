/** Modes of a symmetry group, causal passivity, stability margins and fits (Rust modules `nuga::symmetry` and `nuga::estimation`). */
import * as W from "../wasm/nuga_wasm.js";
import { plainComplex, Similitude, Subspace } from "./core.js";
import { f64, Handle, mat, Matrix } from "./internal.js";
/** The modes of a group: every operator that commutes with the group has one block for each mode. */
export class ModeDecomposition extends Handle {
    constructor(group) {
        super(new W.WModeDecomposition(group.raw));
        this.group = group;
    }
    get count() {
        return this.raw.count;
    }
    /** The type, the number of copies and the dimension of each mode. */
    get modes() {
        const sizes = this.raw.sizes();
        return this.raw.types().map((type, i) => ({ type: type, multiplicity: sizes[4 * i], dimension: sizes[4 * i + 1], repetitions: sizes[4 * i + 3] }));
    }
    /** The dimension of the class of the operators that commute with the group. */
    get classDimension() {
        return this.raw.classDimension;
    }
    /** The projection on all copies of one mode. */
    projector(i) {
        const d = this.group.dimension;
        return mat(this.raw.projector(i), d, d);
    }
    /** The block of an operator for each mode. */
    blocks(a) {
        return this.raw.blocks(Matrix.from(a).data).map(plainComplex);
    }
    /** The largest entry that does not fit the block form. */
    defect(a) {
        return this.raw.defect(Matrix.from(a).data);
    }
    /** The likelihood-ratio test for samples (rows) with a covariance of this symmetry and the mean zero. */
    test(samples) {
        const s = Matrix.from(samples);
        const [statistic, degreesOfFreedom, pValue] = W.symmetryTest(s.data, s.cols, this.raw);
        return { statistic, degreesOfFreedom, pValue };
    }
    /** The covariance of samples (rows) with the mean zero, averaged over the group. */
    estimateCovariance(samples) {
        const s = Matrix.from(samples);
        return mat(W.estimateSymmetricCovariance(s.data, s.cols, this.group.raw), s.cols, s.cols);
    }
}
/** `x' = A x + B u, y = C x + D u` in discrete or continuous time. */
export class StateSpaceModel extends Handle {
    constructor(a, b, c, d, isDiscrete = true) {
        const [A, B, C, D] = [a, b, c, d].map(Matrix.from);
        super(new W.WStateSpaceModel(A.data, B.data, C.data, D.data, A.rows, B.cols, isDiscrete));
    }
    /** The transfer matrix at an angular frequency. */
    response(frequency) {
        return plainComplex(this.raw.response(frequency));
    }
    passivity() {
        return certificates(this.raw.passivity())[0];
    }
    /** One result for each mode of a group that acts on the ports. */
    modePassivity(modes) {
        return certificates(this.raw.modePassivity(modes.raw));
    }
}
const certificates = (f) => Array.from({ length: f.length / 3 }, (_, i) => ({ margin: f[3 * i], frequency: f[3 * i + 1], isPassive: f[3 * i + 2] === 1 }));
/** The size of the smallest complex perturbation that makes a stable loop unstable. */
export class StabilityMargin extends Handle {
    constructor(matrix, isDiscrete, modes) {
        const a = Matrix.from(matrix);
        super(new W.WStabilityMargin(a.data, a.rows, isDiscrete, modes && new W.WModeDecomposition(modes.group.raw)));
    }
    get margin() {
        return this.raw.margin;
    }
    /** The distance of the eigenvalues from the boundary of the stable region. It can be much larger than the margin. */
    get eigenvalueMargin() {
        return this.raw.eigenvalueMargin;
    }
    /** The angular frequency of the smallest perturbation. */
    get frequency() {
        return this.raw.frequency;
    }
    get isStable() {
        return this.raw.isStable;
    }
    /** True if the margin proves that the loop stays stable with this perturbation. */
    certifies(perturbation) {
        const p = Matrix.from(perturbation);
        return this.raw.certifies(p.data, p.rows);
    }
}
/** @internal */
export const packed = (p) => p instanceof Float64Array ? p : Array.isArray(p) && typeof p[0] !== "number" ? Float64Array.from(p.flatMap((v) => Array.from(v))) : f64(p);
/** The subspace, flat, circle or sphere that is closest to some points. */
export class ObjectFit extends Handle {
    constructor(raw) {
        super(raw);
    }
    /** The subspace of a dimension through the origin. */
    static subspace(points, n, dimension) {
        return new ObjectFit(W.WObjectFit.subspace(packed(points), n, dimension));
    }
    /** The line, plane or other flat of a dimension. */
    static flat(points, n, dimension, weights) {
        return new ObjectFit(W.WObjectFit.flat(packed(points), n, dimension, weights && f64(weights)));
    }
    /** A circle has the dimension 2, and a sphere of the space the dimension 3. */
    static round(points, n, dimension, weights) {
        return new ObjectFit(W.WObjectFit.round(packed(points), n, dimension, weights && f64(weights)));
    }
    get center() {
        return this.raw.center();
    }
    get attitude() {
        return new Subspace(this.raw.attitude());
    }
    get radius() {
        return this.raw.radius;
    }
    /** The sum of the squared distances. */
    get squaredError() {
        return this.raw.squaredError;
    }
}
const result = (r) => {
    const out = { transformation: new Similitude(r.transformation()), residuals: r.residuals(), error: r.error, iterations: r.iterations, isConverged: r.isConverged };
    r.free();
    return out;
};
/** Finds the motion that moves some points, lines, planes or spheres to others. */
export class TransformationFit extends Handle {
    constructor(raw) {
        super(raw);
    }
    static pga(space, group = "rigid") {
        return new TransformationFit(W.WTransformationFit.pga(space.raw, group));
    }
    static cga(space, group = "rigid") {
        return new TransformationFit(W.WTransformationFit.cga(space.raw, group));
    }
    points(source, target, weights) {
        return result(this.raw.points(packed(source), packed(target), weights && f64(weights)));
    }
    pointsToPlanes(points, planePoints, normals, weights) {
        return result(this.raw.pointsToPlanes(packed(points), packed(planePoints), packed(normals), weights && f64(weights)));
    }
    lines(points, directions, targetPoints, targetDirections, directionWeight = 1) {
        return result(this.raw.lines(packed(points), packed(directions), packed(targetPoints), packed(targetDirections), directionWeight));
    }
    planes(points, normals, targetPoints, targetNormals, normalWeight = 1) {
        return result(this.raw.planes(packed(points), packed(normals), packed(targetPoints), packed(targetNormals), normalWeight));
    }
    spheres(centers, radii, targetCenters, targetRadii) {
        return result(this.raw.spheres(packed(centers), f64(radii), packed(targetCenters), f64(targetRadii)));
    }
}
