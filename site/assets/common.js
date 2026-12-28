// Shared by every page: loads the WebAssembly module once, draws the header, turns
// <div class="play"> blocks into live, editable examples.
import * as N from "../lib/dist/index.js";
export { N };

const PAGES = [
  ["index.html", "Guide"],
  ["demos.html", "Demos"],
  ["api.html", "API"],
  ["equivalence.html", "Equivalence"],
  ["benchmarks.html", "Benchmarks"],
];

export const ready = N.initNuga(new URL("../lib/wasm/nuga_wasm_bg.wasm", import.meta.url)).then(() => {
  const s = document.querySelector("header.top .status");
  if (s) s.textContent = `WebAssembly ready · nuga ${N.version()} · runs locally`;
});

function header() {
  const here = location.pathname.split("/").pop() || "index.html";
  const h = document.createElement("header");
  h.className = "top";
  h.innerHTML = `<div class="in"><a class="brand" href="index.html">NuGA for the web</a><nav>${PAGES.map(
    ([href, label]) => `<a href="${href}"${href === here ? ' aria-current="page"' : ""}>${label}</a>`
  ).join("")}</nav><span class="status">Loading WebAssembly…</span></div>`;
  document.body.prepend(h);
}

// ---------------------------------------------------------------- value formatting
const num = (x) => {
  if (!Number.isFinite(x)) return String(x);
  if (x === 0) return "0";
  const a = Math.abs(x);
  return a >= 1e-4 && a < 1e6 ? String(+x.toPrecision(8)) : x.toExponential(5);
};
export function show(v, depth = 0) {
  if (v === undefined) return "undefined";
  if (v === null) return "null";
  if (typeof v === "number") return num(v);
  if (typeof v === "string") return v;
  if (typeof v === "boolean") return String(v);
  if (v instanceof N.Matrix) return v.toString();
  if (v instanceof N.Subspace) return `Subspace(grade ${v.grade}): ${v.toString()}`;
  if (v instanceof N.Bivector) return `Bivector\n${v.coefficients.toString()}`;
  if (v instanceof N.Similitude) return `Similitude(${v.count} reflection${v.count === 1 ? "" : "s"}, scale ${num(v.scalingFactor)})\n${v.similarityMatrix().toString()}`;
  if (v instanceof N.CgaComponents) return `${v.kind}: center ${show(v.center, 1)}, squared radius ${num(v.squaredRadius)}, attitude ${v.attitude().toString()}`;
  if (v instanceof N.Multivector) return v.toString();
  if (v instanceof N.ScalarJet) return `ScalarJet(${num(v.value)}; ${Array.from(v.rates, num).join(", ")})`;
  if (v instanceof N.MultivectorJet) return v.value.toString();
  if (v instanceof N.Covariance) return `Covariance\n${v.matrix.toString()}`;
  if (v instanceof N.Quaternion) return `Quaternion(${Array.from(v.toArray(), num).join(", ")})`;
  if (v instanceof N.DualQuaternion) return `DualQuaternion(${Array.from(v.toArray(), num).join(", ")})`;
  if (v instanceof N.Space) return `Space(${v.family}, n=${v.dimensions}, signature ${JSON.stringify(v.signature)})`;
  if (ArrayBuffer.isView(v) || Array.isArray(v)) {
    const items = Array.from(v, (x) => show(x, depth + 1));
    const flat = `[${items.join(", ")}]`;
    return flat.length < 100 || depth > 0 ? flat : `[\n  ${items.join(",\n  ")}\n]`;
  }
  if (typeof v === "object") {
    return `{ ${Object.entries(v).map(([k, x]) => `${k}: ${show(x, depth + 1)}`).join(", ")} }`;
  }
  return String(v);
}

// ---------------------------------------------------------------- playgrounds
const AsyncFunction = Object.getPrototypeOf(async function () {}).constructor;
const NAMES = ["Space", "Subspace", "Bivector", "Similitude", "Matrix", "Cga", "Pga", "GeometricAlgebra", "Multivector", "Versor", "Outermorphism", "VectorFrame",
  "ConformalSpace", "BasisSpecs", "Quaternion", "DualQuaternion", "MapSequence", "interpolateOrthonormalFrames", "Signals", "SymmetryGroup",
  "Symmetry", "HarmonicSpectrum", "RotatingFrameOperator", "ScalarJet", "jets", "MultivectorJet", "Calculus", "SpaceCalculus", "GeometryCalculus",
  "ManifoldPoint", "ModeDecomposition", "StateSpaceModel", "StabilityMargin", "ObjectFit", "TransformationFit", "Covariance", "NoiseEstimate", "fitNoise", "LinearKalmanFilter",
  "SymmetricKalmanFilter", "UpdateGeometry", "FilterStep", "SteadyResponse", "RotatingFrameFilter", "Filtering", "States", "Gaussian", "KalmanFilter",
  "SpaceOutermorphism", "IntegrationDomain", "AlternatingForm", "DifferentialForm", "OuterDerivation", "ProjectiveMap", "MapFit", "PolyphaseTracker", "uncertainEllipse", "MotorStates", "MotorFilter", "InertialFilter", "SubspaceMotionFilter", "RoundFilter", "AffineSubspace", "WittConverter", "takeWarnings", "version"];

export async function runPlayground(el) {
  const code = el.querySelector("textarea").value;
  const out = el.querySelector("output");
  out.textContent = "";
  const print = (...xs) => {
    const line = document.createElement("div");
    line.textContent = xs.map((x) => show(x)).join(" ");
    out.append(line);
  };
  const t0 = performance.now();
  try {
    await ready;
    const f = new AsyncFunction("N", "print", ...NAMES, code);
    await f(N, print, ...NAMES.map((k) => N[k]));
    const w = N.takeWarnings();
    for (const m of w) print("warning: " + m);
    const t = document.createElement("div");
    t.className = "t";
    t.textContent = `ran in ${(performance.now() - t0).toFixed(1)} ms`;
    out.append(t);
    el.dataset.ok = "1";
  } catch (e) {
    const d = document.createElement("div");
    d.className = "err";
    d.textContent = String(e && e.message ? e.message : e);
    out.append(d);
    el.dataset.ok = "0";
  }
}

function setupPlaygrounds() {
  for (const el of document.querySelectorAll(".play")) {
    const src = el.querySelector("script[type='text/plain'], pre");
    const code = (src ? src.textContent : el.textContent).replace(/^\n+|\s+$/g, "");
    el.innerHTML = `<div class="bar"><span>Live example · edit and run (Ctrl+Enter)</span><span class="sp"></span><button class="reset">Reset</button><button class="primary run">Run</button></div><textarea spellcheck="false"></textarea><output></output>`;
    const ta = el.querySelector("textarea");
    ta.value = code;
    ta.rows = Math.min(24, code.split("\n").length + 1);
    el.querySelector(".run").onclick = () => runPlayground(el);
    el.querySelector(".reset").onclick = () => { ta.value = code; runPlayground(el); };
    ta.addEventListener("keydown", (e) => {
      if (e.key === "Enter" && (e.ctrlKey || e.metaKey)) { e.preventDefault(); runPlayground(el); }
      if (e.key === "Tab") { e.preventDefault(); ta.setRangeText("  ", ta.selectionStart, ta.selectionEnd, "end"); }
    });
  }
  ready.then(async () => {
    for (const el of document.querySelectorAll(".play")) await runPlayground(el);
    document.body.dataset.playgrounds = "done";
  });
}

function setupToc() {
  const toc = document.querySelector(".toc");
  if (!toc) return;
  toc.innerHTML = [...document.querySelectorAll("main h2[id]")].map((h) => `<a href="#${h.id}">${h.textContent}</a>`).join("");
}

header();
setupToc();
setupPlaygrounds();
