// Builds every page in `pages/` into ONE self-contained HTML file in `dist/`.
// Each output file contains the page's HTML, its bundled TypeScript (plus NuGA, D3, Three.js
// or anything else it imports) and the NuGA WebAssembly binary (gzip + base64), so it opens by
// double-click (file://), from an e-mail attachment or a USB stick: no server, no internet.
//
//   npm run build            build all pages once
//   npm run build -- demo    build only pages/demo.ts
//   npm run watch            rebuild whenever a file changes
import * as esbuild from "esbuild";
import { readFile, writeFile, mkdir, readdir, stat } from "node:fs/promises";
import { gzipSync } from "node:zlib";
import path from "node:path";
import { fileURLToPath } from "node:url";

const here = path.dirname(fileURLToPath(import.meta.url));
const nugaDir = path.resolve(here, "../packages/nuga");
const wasmPath = path.join(nugaDir, "wasm/nuga_wasm_bg.wasm");
const pagesDir = path.join(here, "pages");
const outDir = path.join(here, "dist");
const args = process.argv.slice(2);
const watch = args.includes("--watch");
const only = args.filter((a) => !a.startsWith("--"));

async function pageNames() {
  const names = (await readdir(pagesDir)).filter((f) => f.endsWith(".ts")).map((f) => f.slice(0, -3));
  return only.length ? names.filter((n) => only.includes(n)) : names;
}

const escapeScript = (js) => js.replace(/<\/script/gi, "<\\/script").replace(/<!--/g, "<\\!--");

async function buildPage(name) {
  const t0 = Date.now();
  const entry = path.join(pagesDir, name + ".ts");
  const htmlPath = path.join(pagesDir, name + ".html");
  const html = await readFile(htmlPath, "utf8").catch(() => {
    throw new Error(`Missing ${path.relative(here, htmlPath)}: every pages/<name>.ts needs a pages/<name>.html next to it.`);
  });
  if (!html.includes("<!-- NUGA-SCRIPT -->")) throw new Error(`${name}.html must contain the line <!-- NUGA-SCRIPT --> (where the code goes).`);
  const wasm = await readFile(wasmPath);
  const wasmB64 = gzipSync(wasm, { level: 9 }).toString("base64");
  const result = await esbuild.build({
    entryPoints: [entry],
    bundle: true,
    format: "esm",
    platform: "browser",
    target: "es2022",
    minify: true,
    write: false,
    legalComments: "none",
    alias: { "@nuga/core": path.join(nugaDir, "dist/index.js") },
    define: { NUGA_WASM_GZ_BASE64: JSON.stringify(wasmB64) },
    logLevel: "silent",
  });
  for (const w of result.warnings) if (!/import\.meta/.test(w.text)) console.warn("warning:", w.text);
  const js = result.outputFiles[0].text;
  const out = html.replace("<!-- NUGA-SCRIPT -->", () => `<script type="module">\n${escapeScript(js)}\n</script>`);
  await mkdir(outDir, { recursive: true });
  const outPath = path.join(outDir, name + ".html");
  await writeFile(outPath, out);
  const kb = ((await stat(outPath)).size / 1024).toFixed(0);
  console.log(`built ${path.relative(process.cwd(), outPath)}  (${kb} KB, ${Date.now() - t0} ms)`);
}

async function buildAll() {
  const names = await pageNames();
  if (!names.length) console.log(only.length ? `No page named ${only.join(", ")} in pages/.` : "No pages/*.ts found.");
  for (const n of names) {
    try {
      await buildPage(n);
    } catch (e) {
      console.error(`FAILED ${n}: ${e.message}`);
      if (!watch) process.exitCode = 1;
    }
  }
}

await buildAll();
if (watch) {
  const { watch: fsWatch } = await import("node:fs");
  let timer = null;
  const again = () => { clearTimeout(timer); timer = setTimeout(buildAll, 150); };
  for (const dir of [pagesDir, path.join(here, "src")]) fsWatch(dir, { recursive: true }, again);
  console.log("Watching pages/ and src/ (Ctrl+C to stop)...");
}
