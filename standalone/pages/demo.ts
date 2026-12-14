// Example page. Copy pages/demo.ts + pages/demo.html to pages/<your-name>.ts/.html and edit.
import { loadNuga, Space, Cga } from "../src/nuga";
import * as d3 from "d3";
import * as THREE from "three";

await loadNuga();

// ---------------------------------------------------------------- 1. plain text
const R3 = Space.euclidean(3);
const xy = R3.subspace([[1, 0], [0, 1], [0, 0]]);         // columns are basis vectors
const rot = R3.rotation(xy, Math.PI / 2);
const out = document.getElementById("out")!;
out.textContent =
  `plane xy = ${xy.toString()}\n` +
  `rotation by 90° maps e1 to ${Array.from(rot.mapVector([1, 0, 0]), (x) => x.toFixed(3)).join(", ")}\n` +
  `dual of the plane = ${xy.dual().toString()}`;

// ---------------------------------------------------------------- 2. D3 + CGA
const cga = Cga.canonical(2);
const svg = d3.select("#plot");
const scale = d3.scaleLinear([-2, 2], [0, 420]);
const drawCircle = () => {
  const a = +(document.getElementById("angle") as HTMLInputElement).value;
  const pts = [[1, 0], [Math.cos(a), Math.sin(a)], [-0.5, -1]];
  const blades = pts.map((p) => cga.point(p));
  const circle = blades[0].op(blades[1]).op(blades[2]);  // OPNS circle through 3 points
  const c = cga.decodeOpns(circle);
  const r = Math.sqrt(Math.abs(c.squaredRadius));
  svg.selectAll("*").remove();
  svg.append("circle").attr("cx", scale(c.center[0])).attr("cy", scale(-c.center[1]))
    .attr("r", scale(r) - scale(0)).attr("fill", "none").attr("stroke", "#257de0").attr("stroke-width", 2);
  svg.selectAll("circle.p").data(pts).join("circle").attr("class", "p")
    .attr("cx", (p) => scale(p[0])).attr("cy", (p) => scale(-p[1])).attr("r", 5).attr("fill", "#f47230");
  for (const b of [...blades, circle]) b.dispose();      // free WebAssembly memory right away
  c.dispose();
};
document.getElementById("angle")!.addEventListener("input", drawCircle);
drawCircle();

// ---------------------------------------------------------------- 3. Three.js + batch mapping
const host = document.getElementById("scene")!;
const renderer = new THREE.WebGLRenderer({ antialias: true });
renderer.setSize(host.clientWidth, host.clientHeight);
host.append(renderer.domElement);
const scene = new THREE.Scene();
scene.background = new THREE.Color("#ffffff");
const camera = new THREE.PerspectiveCamera(50, host.clientWidth / host.clientHeight, 0.1, 100);
camera.position.set(0, 0, 4);
const N = 20000;
const src = new Float64Array(3 * N);
for (let i = 0; i < N; i++) {                               // points on a torus
  const u = Math.random() * 2 * Math.PI, v = Math.random() * 2 * Math.PI;
  src.set([(1 + 0.4 * Math.cos(v)) * Math.cos(u), (1 + 0.4 * Math.cos(v)) * Math.sin(u), 0.4 * Math.sin(v)], 3 * i);
}
const geom = new THREE.BufferGeometry();
const pos = new Float32Array(3 * N);
geom.setAttribute("position", new THREE.BufferAttribute(pos, 3));
scene.add(new THREE.Points(geom, new THREE.PointsMaterial({ color: "#00b894", size: 0.02 })));
const plane = R3.subspace([[1, 0], [0, 0.6], [0, 0.8]]);  // a tilted rotation plane
const tick = (t: number) => {
  const R = R3.rotation(plane, t / 1000);
  pos.set(R.mapVectors(src));                              // one WebAssembly call for all points
  geom.attributes.position.needsUpdate = true;
  R.dispose();
  renderer.render(scene, camera);
  requestAnimationFrame(tick);
};
requestAnimationFrame(tick);
