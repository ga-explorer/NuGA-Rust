import * as THREE from "three";
import { OrbitControls } from "three/addons/controls/OrbitControls.js";
import { N, ready } from "./common.js";

const css = (v) => getComputedStyle(document.documentElement).getPropertyValue(v).trim();
const $ = (id) => document.getElementById(id);
const fmt = (x, d = 4) => (Math.abs(x) < 1e-12 ? "0" : x.toFixed(d));

function makeRenderer(el) {
  const r = new THREE.WebGLRenderer({ antialias: true, alpha: true });
  r.setPixelRatio(Math.min(2, devicePixelRatio));
  el.append(r.domElement);
  const cam = new THREE.PerspectiveCamera(45, 1, 0.01, 100);
  const resize = () => {
    const w = el.clientWidth, h = Math.max(420, el.clientHeight);
    r.setSize(w, h);
    cam.aspect = w / h;
    cam.updateProjectionMatrix();
  };
  new ResizeObserver(resize).observe(el);
  resize();
  const controls = new OrbitControls(cam, r.domElement);
  controls.enableDamping = true;
  return { r, cam, controls };
}

// ------------------------------------------------------------------ 4D rotation
async function rot4d() {
  await ready;
  const el = $("rot4d-view");
  const { r, cam, controls } = makeRenderer(el);
  cam.position.set(2.2, 1.6, 2.6);
  const scene = new THREE.Scene();
  const R4 = N.Space.euclidean(4);
  let src, geom, points, B, Bdesc = "";
  const build = (n) => {
    src = new Float64Array(4 * n);
    const col = new Float32Array(3 * n);
    const c1 = new THREE.Color(css("--series-1")), c2 = new THREE.Color(css("--series-2"));
    for (let i = 0; i < n; i++) {
      const u = Math.random() * 2 * Math.PI, v = Math.random() * 2 * Math.PI, e = 1 + 0.03 * (Math.random() - 0.5);
      src.set([Math.cos(u) * e, Math.sin(u) * e, Math.cos(v) * e, Math.sin(v) * e], 4 * i);
      const c = c1.clone().lerp(c2, (Math.sin(v) + 1) / 2);
      col.set([c.r, c.g, c.b], 3 * i);
    }
    if (points) { scene.remove(points); geom.dispose(); }
    geom = new THREE.BufferGeometry();
    geom.setAttribute("position", new THREE.BufferAttribute(new Float32Array(3 * n), 3));
    geom.setAttribute("color", new THREE.BufferAttribute(col, 3));
    points = new THREE.Points(geom, new THREE.PointsMaterial({ size: 0.012, vertexColors: true }));
    scene.add(points);
  };
  const setB = () => {
    const a = +$("b-xy").value, b = +$("b-zw").value, c = +$("b-xw").value;
    for (const [id, v] of [["b-xy", a], ["b-zw", b], ["b-xw", c]]) $(id + "-v").textContent = v.toFixed(2);
    B?.dispose();
    B = R4.bivector([[0, a, 0, c], [-a, 0, 0, 0], [0, 0, 0, b], [-c, 0, -b, 0]]);
    const blades = B.decomposeToBlades();
    Bdesc = `B = ${a.toFixed(2)} e12 + ${c.toFixed(2)} e14 + ${b.toFixed(2)} e34\nsimple blade: ${B.isSimpleBlade()}\nrotation planes:\n` +
      blades.map((s) => "  " + s.toString()).join("\n");
    blades.forEach((s) => s.dispose());
  };
  build(+$("npts").value); $("npts-v").textContent = (+$("npts").value).toLocaleString();
  setB();
  for (const id of ["b-xy", "b-zw", "b-xw"]) $(id).oninput = setB;
  $("npts").oninput = () => { build(+$("npts").value); $("npts-v").textContent = (+$("npts").value).toLocaleString(); };
  let t = 0, last = performance.now(), avg = 0;
  const loop = (now) => {
    t += Math.min(0.05, (now - last) / 1000); last = now;
    const t0 = performance.now();
    const out = B.applyExponentialBatch(t, src);          // one WebAssembly call for all points
    const dt = performance.now() - t0;
    avg = avg ? 0.95 * avg + 0.05 * dt : dt;
    const pos = geom.attributes.position.array, n = src.length / 4;
    for (let i = 0; i < n; i++) {
      const w = out[4 * i + 3], s = 1 / (2.2 - w);         // perspective from the 4th axis
      pos[3 * i] = out[4 * i] * s * 1.6; pos[3 * i + 1] = out[4 * i + 2] * s * 1.6; pos[3 * i + 2] = out[4 * i + 1] * s * 1.6;
    }
    geom.attributes.position.needsUpdate = true;
    $("rot4d-read").textContent = `${Bdesc}\n\nexp(tB) on ${n.toLocaleString()} points: ${avg.toFixed(2)} ms per frame`;
    controls.update();
    r.render(scene, cam);
    requestAnimationFrame(loop);
  };
  requestAnimationFrame(loop);
}

// ------------------------------------------------------------------ boosts (D3)
async function boost() {
  await ready;
  const el = $("boost-view");
  const M = N.Space.fromSignature(1, 1);
  const events = [];
  for (let i = -4; i <= 4; i++) for (let j = -4; j <= 4; j++) if (i || j) events.push([i * 0.22, j * 0.22]);
  const src = Float64Array.from(events.flat());
  const W = () => el.clientWidth, H = 440;
  const svg = d3.select(el).append("svg").attr("height", H).style("width", "100%");
  const gAxes = svg.append("g"), gHyp = svg.append("g"), gPts = svg.append("g");
  const tip = d3.select(el).append("div").attr("class", "tip").style("opacity", 0);
  const draw = () => {
    const phi = +$("rap").value;
    $("rap-v").textContent = phi.toFixed(2);
    const B = M.bivector([[0, phi], [-phi, 0]]);
    const L = B.exp();
    const out = L.mapVectors(src);                          // [x0', t0', x1', t1', ...]
    const w = W(), s = Math.min(w, H) / 2 - 20;
    const x = d3.scaleLinear([-1.6, 1.6], [w / 2 - s, w / 2 + s]), y = d3.scaleLinear([-1.6, 1.6], [H / 2 + s, H / 2 - s]);
    gAxes.selectAll("*").remove();
    const ax = css("--border"), tx = css("--text-2");
    gAxes.append("line").attr("x1", x(-1.6)).attr("x2", x(1.6)).attr("y1", y(0)).attr("y2", y(0)).attr("stroke", ax);
    gAxes.append("line").attr("y1", y(-1.6)).attr("y2", y(1.6)).attr("x1", x(0)).attr("x2", x(0)).attr("stroke", ax);
    for (const sgn of [1, -1]) gAxes.append("line").attr("x1", x(-1.6)).attr("x2", x(1.6)).attr("y1", y(-1.6 * sgn)).attr("y2", y(1.6 * sgn))
      .attr("stroke", tx).attr("stroke-dasharray", "4 4").attr("opacity", 0.5);
    gAxes.append("text").attr("x", x(1.55)).attr("y", y(0) - 6).attr("text-anchor", "end").attr("fill", tx).attr("font-size", 12).text("x (e₁, +)");
    gAxes.append("text").attr("x", x(0) + 6).attr("y", y(1.52)).attr("fill", tx).attr("font-size", 12).text("t (e₂, −)");
    gHyp.selectAll("*").remove();
    const line = d3.line().x((d) => x(d[0])).y((d) => y(d[1]));
    for (const c of [0.3, 0.6, 0.9]) for (const [sx, sy, swap] of [[1, 1, 0], [-1, 1, 0], [1, 1, 1], [1, -1, 1]]) {
      const pts = d3.range(-1.6, 1.61, 0.04).map((u) => { const a = c * Math.cosh(u) * sx, b = c * Math.sinh(u) * sy; return swap ? [b, a] : [a, b]; });
      gHyp.append("path").attr("d", line(pts)).attr("fill", "none").attr("stroke", ax).attr("stroke-width", 1);
    }
    const data = events.map((e, i) => ({ x: out[2 * i], t: out[2 * i + 1], q: M.normSquared([e[0], e[1]]), q2: M.normSquared([out[2 * i], out[2 * i + 1]]) }));
    gPts.selectAll("circle").data(data).join("circle")
      .attr("r", 4.5).attr("cx", (d) => x(d.x)).attr("cy", (d) => y(d.t))
      .attr("fill", (d) => (d.q < 0 ? css("--series-1") : css("--series-2")))
      .attr("stroke", css("--surface")).attr("stroke-width", 1.5)
      .on("pointerenter", (ev, d) => tip.style("opacity", 1).html(`x = ${fmt(d.x)}, t = ${fmt(d.t)}<br>interval x²−t² = ${fmt(d.q2, 6)} (before: ${fmt(d.q, 6)})`))
      .on("pointermove", (ev) => { const [mx, my] = d3.pointer(ev, el); tip.style("left", mx + 12 + "px").style("top", my + 12 + "px"); })
      .on("pointerleave", () => tip.style("opacity", 0));
    let drift = 0;
    for (const d of data) drift = Math.max(drift, Math.abs(d.q2 - d.q));
    const m = L.isometryMatrix();
    $("boost-read").textContent = `isometry matrix:\n${m.toString()}\n\nlargest change of x²−t²\nover ${data.length} events: ${drift.toExponential(1)}`;
    B.dispose(); L.dispose();
  };
  $("rap").oninput = draw;
  new ResizeObserver(draw).observe(el);
}

// ------------------------------------------------------------------ plane slerp
async function slerp() {
  await ready;
  const el = $("slerp-view");
  const { r, cam, controls } = makeRenderer(el);
  cam.up.set(0, 0, 1);
  cam.position.set(2.6, -2.2, 1.6);
  const scene = new THREE.Scene();
  scene.add(new THREE.AxesHelper(1.3)); // red x, green y, blue z (math axes; z is up)
  const R3 = N.Space.euclidean(3);
  const quad = (color, opacity) => {
    const m = new THREE.Mesh(new THREE.PlaneGeometry(2, 2), new THREE.MeshBasicMaterial({ color, side: THREE.DoubleSide, transparent: true, opacity, depthWrite: false }));
    m.matrixAutoUpdate = false;
    const edge = new THREE.LineSegments(new THREE.EdgesGeometry(m.geometry), new THREE.LineBasicMaterial({ color }));
    m.add(edge);
    scene.add(m);
    return m;
  };
  const mA = quad(css("--series-1"), 0.18), mB = quad(css("--series-2"), 0.18), mT = quad(css("--series-3"), 0.35);
  const place = (mesh, sub) => {
    const b = sub.basis; // 3×2 orthonormal
    const u = new THREE.Vector3(b.get(0, 0), b.get(1, 0), b.get(2, 0)), v = new THREE.Vector3(b.get(0, 1), b.get(1, 1), b.get(2, 1));
    mesh.matrix.makeBasis(u, v, new THREE.Vector3().crossVectors(u, v));
  };
  const A = R3.subspace([[1, 0], [0, 1], [0, 0]]);
  const update = () => {
    const t = +$("t").value, tilt = +$("tilt").value;
    $("t-v").textContent = t.toFixed(2); $("tilt-v").textContent = tilt.toFixed(2) + " rad";
    const Bp = R3.subspaceFromVectors([[Math.cos(0.4), Math.sin(0.4), 0], [0, Math.cos(tilt), Math.sin(tilt)]]);
    const T = A.slerp(Bp, t);
    place(mA, A); place(mB, Bp); place(mT, T);
    const ang = A.principalAngles(Bp), angT = A.principalAngles(T);
    $("slerp-read").textContent = `principal angles A–B: ${Array.from(ang, (a) => a.toFixed(4)).join(", ")}\n` +
      `principal angles A–T: ${Array.from(angT, (a) => a.toFixed(4)).join(", ")}\n` +
      `geodesic d(A,B) = ${A.geodesicDistance(Bp).toFixed(4)}\n` +
      `d(A,T) / d(A,B) = ${(A.geodesicDistance(T) / A.geodesicDistance(Bp)).toFixed(4)}  (= t)\n\nT = ${T.toString()}`;
    Bp.dispose(); T.dispose();
  };
  $("t").oninput = update; $("tilt").oninput = update;
  update();
  const loop = () => { controls.update(); r.render(scene, cam); requestAnimationFrame(loop); };
  loop();
}


// ------------------------------------------------------------------ conformal maps (CGA)
async function conformal() {
  await ready;
  const el = $("conf-view");
  const cga = N.Cga.canonical(2);
  const L = 20, S = 240;                                   // 2·(L+1) lines × (S+1) samples
  const lines = [];
  for (let i = 0; i <= L; i++) {
    const c = -1 + (2 * i) / L;
    const v = [], h = [];
    for (let j = 0; j <= S; j++) { const u = -1 + (2 * j) / S; v.push(c, u); h.push(u, c); }
    lines.push({ dir: 0, pts: v }, { dir: 1, pts: h });
  }
  const src = Float64Array.from(lines.flatMap((l) => l.pts));
  const per = 2 * (S + 1);
  const H = 460;
  const svg = d3.select(el).append("svg").attr("height", H).style("width", "100%");
  const g = svg.append("g"), gc = svg.append("g");
  const draw = () => {
    const kind = $("conf-kind").value, s = +$("conf-s").value, cx = +$("conf-cx").value;
    $("conf-s-v").textContent = s.toFixed(2); $("conf-cx-v").textContent = cx.toFixed(2);
    let V;
    if (kind === "inv") V = cga.sphericalInversion([cx, 0.15], 0.15 + 0.6 * s);
    else if (kind === "tv") V = cga.transversion([0.9 * s, 0.4 * s * cx]);
    else V = cga.loxodromic([cx, 0], [cx + 0.01, 0.4], 1 + 2.5 * s);
    const t0 = performance.now();
    const out = cga.mapPoints(V, src);
    const dt = performance.now() - t0;
    const w = el.clientWidth, R = 2.4, sc = Math.min(w, H) / 2 - 10;
    const x = d3.scaleLinear([-R, R], [w / 2 - sc, w / 2 + sc]), y = d3.scaleLinear([-R, R], [H / 2 + sc, H / 2 - sc]);
    const ok = (a, b) => Number.isFinite(a) && Number.isFinite(b) && Math.abs(a) < 50 && Math.abs(b) < 50;
    const path = d3.line().defined((d) => ok(d[0], d[1])).x((d) => x(d[0])).y((d) => y(d[1]));
    const data = lines.map((l, k) => ({ dir: l.dir, pts: d3.range(S + 1).map((j) => [out[k * per + 2 * j], out[k * per + 2 * j + 1]]) }));
    g.selectAll("path").data(data).join("path").attr("d", (d) => path(d.pts)).attr("fill", "none")
      .attr("stroke", (d) => css(d.dir ? "--series-2" : "--series-1")).attr("stroke-width", 1.2).attr("opacity", 0.85);
    // circle through three mapped grid points, built as a CGA blade and decoded
    const i0 = (0 * (S + 1) + 120), i1 = (2 * 10 * (S + 1) + 190), i2 = (2 * 20 * (S + 1) + 50);
    const P = [i0, i1, i2].map((i) => [out[2 * i], out[2 * i + 1]]);
    gc.selectAll("*").remove();
    let msg = "";
    if (P.every((p) => ok(p[0], p[1]))) {
      const blades = P.map((p) => cga.point(p));
      const C = blades[0].op(blades[1]).op(blades[2]);
      blades.forEach((b) => b.dispose());
      try {
        const comp = cga.decodeOpns(C);
        const c = comp.center, r = Math.sqrt(Math.abs(comp.squaredRadius));
        if (comp.kind === "round" && r < 40) gc.append("circle").attr("cx", x(c[0])).attr("cy", y(c[1])).attr("r", x(r) - x(0))
          .attr("fill", "none").attr("stroke", css("--series-3")).attr("stroke-width", 2.5);
        msg = `decoded ${comp.kind}: centre (${fmt(c[0], 3)}, ${fmt(c[1], 3)}), radius ${fmt(r, 3)}`;
        comp.dispose();
      } catch (e) { msg = "three points are collinear: the blade is a line"; }
      C.dispose();
      gc.selectAll("circle.p").data(P).join("circle").attr("class", "p").attr("cx", (d) => x(d[0])).attr("cy", (d) => y(d[1])).attr("r", 5)
        .attr("fill", css("--series-3")).attr("stroke", css("--surface")).attr("stroke-width", 2);
    }
    $("conf-read").textContent = `${src.length / 2} points mapped in ${dt.toFixed(2)} ms\n${msg}`;
    V.dispose();
  };
  for (const id of ["conf-kind", "conf-s", "conf-cx"]) $(id).oninput = draw;
  new ResizeObserver(draw).observe(el);
}

rot4d(); boost(); slerp(); conformal();
