// WebAssembly benchmark runner mirroring bench/spec.json. Works in Node and in the browser
// (the website's Benchmarks page imports this module and runs it live on the visitor's machine).
// Usage (Node):  node bench/bench.mjs > ../../bench/results/wasm-node.json

export const SPACES = [
  ["E3", (N) => N.Space.euclidean(3)],
  ["E5", (N) => N.Space.euclidean(5)],
  ["M5", (N) => N.Space.canonical([1, 1, 1, 1, -1])],
  ["E8", (N) => N.Space.euclidean(8)],
  ["S6", (N) => N.Space.canonical([1, 1, 1, -1, -1, -1])],
];

function rng(seed) {
  let s = seed >>> 0;
  const u = () => ((s = (s * 1664525 + 1013904223) >>> 0) / 4294967296);
  return () => {
    // Box–Muller
    const a = Math.max(u(), 1e-12), b = u();
    return Math.sqrt(-2 * Math.log(a)) * Math.cos(2 * Math.PI * b);
  };
}

const now = () => (typeof performance !== "undefined" ? performance.now() : Date.now());

function time(f, budgetMs = 20, samples = 9) {
  let iters = 1;
  for (;;) {
    const t = now();
    for (let i = 0; i < iters; i++) f();
    if (now() - t > budgetMs || iters > 1 << 22) break;
    iters *= 2;
  }
  const xs = [];
  for (let s = 0; s < samples; s++) {
    const t = now();
    for (let i = 0; i < iters; i++) f();
    xs.push(((now() - t) * 1e6) / iters);
  }
  xs.sort((a, b) => a - b);
  return xs[xs.length >> 1];
}

/** Run every op of bench/spec.json; `N` is the @nuga/core module (already initialised). */
export async function runBenchmarks(N, { onProgress, budgetMs = 20 } = {}) {
  const g = rng(7);
  const results = [];
  for (const [key, make] of SPACES) {
    const sp = make(N);
    const n = sp.dimensions;
    const k = Math.max(1, n >> 1);
    const randM = (r, c) => Array.from({ length: r }, () => Array.from({ length: c }, g));
    const a = N.Matrix.from(randM(n, k));
    const b = N.Matrix.from(randM(n, k));
    const x = Float64Array.from({ length: n }, g);
    const A = sp.subspace(a), B = sp.subspace(b), V = sp.vector(x);
    const cm = randM(n, n);
    const c = N.Matrix.from(cm.map((row, i) => row.map((_, j) => 0.4 * (cm[i][j] - cm[j][i]))));
    const normals = [];
    while (normals.length < Math.min(4, n)) {
      const v = Float64Array.from({ length: n }, g);
      let vv = 0;
      for (const t of v) vv += t * t;
      if (Math.abs(sp.normSquared(v)) > 0.1 * vv) normals.push(v);
    }
    const sim = sp.similitudeFromNormals(normals, 1);
    const rotor = sp.bivector(c).expMatrix();
    const pts = Float64Array.from({ length: 10000 * n }, g);
    const free = (o) => o && o.dispose && o.dispose();
    const ops = {
      subspace: () => free(sp.subspace(a)),
      outer_product: () => free(V.op(A)),
      left_contraction: () => free(V.lcp(A)),
      dual: () => { try { free(A.dual()); } catch { /* degenerate */ } },
      project_vector: () => A.projectVector(x),
      principal_angles: () => A.principalAngles(B),
      bivector_exp: () => { const bv = sp.bivector(c); bv.expMatrix(); bv.dispose(); },
      bivector_blades: () => { const bv = sp.bivector(c); bv.decomposeToBlades().forEach(free); bv.dispose(); },
      similitude_map_vector: () => sim.mapVector(x),
      similitude_from_isometry: () => free(sp.similitudeFromIsometryMatrix(rotor, 1)),
      map_10k_points: () => sim.mapVectors(pts),
      map_10k_points_matrix: () => sim.mapVectorsViaMatrix(pts),
    };
    for (const [op, f] of Object.entries(ops)) {
      const ns = time(f, budgetMs);
      results.push({ space: key, op, ns: Math.round(ns * 10) / 10 });
      if (onProgress) await onProgress({ space: key, op, ns });
    }
  }
  return { runner: "wasm", results };
}

// Node entry point
if (typeof process !== "undefined" && process.argv?.[1]?.endsWith("bench.mjs")) {
  const { readFile } = await import("node:fs/promises");
  const N = await import("../dist/index.js");
  await N.initNuga(await readFile(new URL("../wasm/nuga_wasm_bg.wasm", import.meta.url)));
  const r = await runBenchmarks(N);
  r.runner = "wasm-node";
  r.node = process.version;
  console.log(JSON.stringify(r));
}
