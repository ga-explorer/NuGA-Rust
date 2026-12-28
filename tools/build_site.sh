#!/usr/bin/env bash
# Assembles the static user-guide website in site/ (no server code: open it with any static host).
#   tools/build_site.sh            then:  python3 -m http.server -d site 8000
set -euo pipefail
cd "$(dirname "$0")/.."
S=site
rm -rf "$S/lib" "$S/data" "$S/vendor"
mkdir -p "$S/lib/dist" "$S/lib/wasm" "$S/lib/bench" "$S/data" "$S/vendor/three/addons/controls"
cp packages/nuga/dist/*.js packages/nuga/dist/*.d.ts "$S/lib/dist/"
cp packages/nuga/wasm/nuga_wasm.js packages/nuga/wasm/nuga_wasm_bg.wasm "$S/lib/wasm/"
cp packages/nuga/bench/bench.mjs "$S/lib/bench/"
cp fixtures/equivalence.json "$S/data/"
for r in python rust wasm-node; do cp "bench/results/$r.json" "$S/data/bench-$r.json"; done
( cd "$S" && { [[ -d node_modules ]] || npm install --no-audit --no-fund >/dev/null; } )
cp "$S/node_modules/three/build/three.module.min.js" "$S/node_modules/three/build/three.core.min.js" "$S/vendor/three/"
cp "$S/node_modules/three/examples/jsm/controls/OrbitControls.js" "$S/vendor/three/addons/controls/"
cp "$S/node_modules/d3/dist/d3.min.js" "$S/vendor/"
python3 tools/gen_api.py packages/nuga/src/{internal,core,calculus,modes,outermorphisms,forms,integration,filtering}.ts "$S/data/api.json"
python3 - <<'PY'
import json
r = json.load(open("fixtures/equivalence.json"))
json.dump({"nugapy_version": r.get("nugapy_version"), "numpy": r.get("numpy"), "cases": len(r["cases"])},
          open("site/data/fixtures-meta.json", "w"))
PY
echo "Site ready in $S/ ($(du -sh $S --exclude=node_modules | cut -f1)). Preview: python3 -m http.server -d $S 8000"
