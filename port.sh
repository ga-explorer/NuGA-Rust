#!/usr/bin/env bash
# One command to bring the Rust/WASM/TypeScript port in line with the NuGApy Python sources.
#
#   ./port.sh                       # detect changes, let Claude Code update Rust, test, build
#   ./port.sh --src "/path/to/NuGApy"   # remembered for next time
#   ./port.sh --no-ai               # detect + regenerate fixtures + test + build only
#   ./port.sh --port-pending        # also ask the AI to port modules still marked "pending"
#   ./port.sh --bench               # also re-run the benchmarks
#   ./port.sh --status              # only print what changed, do nothing else
#
# Environment: NUGAPY_SRC (default below), PORT_ATTEMPTS (default 4), CLAUDE_MODEL (optional).
set -euo pipefail
cd "$(dirname "$0")"
ROOT="$(pwd)"

# Where your NuGApy checkout lives: --src beats $NUGAPY_SRC beats the path saved in .nugapy-src
SRC="${NUGAPY_SRC:-$(cat .nugapy-src 2>/dev/null || echo ../NuGApy/src)}"
USE_AI=1; PORT_PENDING=0; RUN_BENCH=0; STATUS_ONLY=0; BUILD_SITE=1
ATTEMPTS="${PORT_ATTEMPTS:-4}"
while [[ $# -gt 0 ]]; do
  case "$1" in
    --src) SRC="$2"; shift 2;;
    --no-ai) USE_AI=0; shift;;
    --port-pending) PORT_PENDING=1; shift;;
    --bench) RUN_BENCH=1; shift;;
    --no-site) BUILD_SITE=0; shift;;
    --status) STATUS_ONLY=1; shift;;
    --attempts) ATTEMPTS="$2"; shift 2;;
    -h|--help) sed -n '2,12p' "$0"; exit 0;;
    *) echo "unknown option $1" >&2; exit 2;;
  esac
done

SRC="${SRC%/}"; [[ -d "$SRC/src/nuga" ]] && SRC="$SRC/src"   # accept the repo root too
PKG="$SRC/nuga"
echo "$SRC" > .nugapy-src
WORK="$ROOT/.port-work"; mkdir -p "$WORK/logs"
LOG="$WORK/logs/$(date +%Y%m%d-%H%M%S)"; mkdir -p "$LOG"
REPORT="$ROOT/port-report.md"
step() { printf '\n\033[1;34m==> %s\033[0m\n' "$*"; echo "- $(date +%H:%M:%S) $*" >> "$LOG/steps.md"; }
fail() { printf '\n\033[1;31mFAILED: %s\033[0m\nLogs: %s\n' "$*" "$LOG" >&2; write_report "FAILED: $*"; exit 1; }

write_report() {
  {
    echo "# Port report ($(date '+%Y-%m-%d %H:%M'))"; echo
    echo "**Result:** $1"; echo
    echo "Python source: \`$SRC\`"; echo
    echo "## Module status"; echo; echo '```'; python3 tools/port_status.py --src "$PKG" 2>&1 || true; echo '```'; echo
    if [[ -f fixtures/rust_report.json ]]; then
      echo "## Equivalence (Rust vs Python)"; echo
      python3 - <<'PY'
import json; r = json.load(open("fixtures/rust_report.json"))
print(f"- cases: {r['cases']}, passed: {r['passed']}")
print(f"- median relative error: {r['median_rel_error']:.2e}, max: {r['max_rel_error']:.2e}")
for f in r.get("failures", [])[:20]: print(f"- FAIL {f}")
PY
      echo
    fi
    echo "## Steps"; echo; cat "$LOG/steps.md" 2>/dev/null || true
    echo; echo "Full logs: \`$LOG\`"
  } > "$REPORT"
}

# ---------------------------------------------------------------------------- 0. toolchain
step "Checking toolchain"
tools/setup.sh --check || fail "toolchain missing: run tools/setup.sh"
[[ -f "$PKG/__init__.py" ]] || fail "NuGApy package not found at $PKG (use --src <NuGApy>/src)"

# ---------------------------------------------------------------------------- 1. detect
step "Comparing Python sources with the last port"
python3 tools/port_status.py --src "$PKG" --json --write-tasks "$WORK/tasks" > "$WORK/status.json"
python3 tools/port_status.py --src "$PKG"
[[ $STATUS_ONLY == 1 ]] && exit 0

NEEDS=$(python3 -c "import json;print(int(json.load(open('$WORK/status.json'))['needs_work']))")
if [[ $PORT_PENDING == 1 ]]; then
  python3 - "$WORK" "$PKG" <<'PY'
import json, sys, tomllib, pathlib
work, pkg = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
st = json.load(open(work / "status.json")); mods = tomllib.load(open("PORT_MAP.toml", "rb"))["modules"]
for rel in st["pending"]:
    t = mods[rel]["rust"]
    (work / "tasks" / (rel.replace("/", "__")[:-3] + ".md")).write_text(
        f"# Port task: `{rel}` (not yet ported)\n\nPort the whole module `{pkg / rel}` into "
        + ", ".join(f"`{x}`" for x in t) + " (create the files and `mod` lines as needed), expose its "
        "public API in the WASM bindings and TypeScript wrapper, add fixture cases for it, and set its "
        "status to \"ported\" in PORT_MAP.toml.\n")
PY
  NEEDS=1
fi
TASKS=$(find "$WORK/tasks" -name "*.md" 2>/dev/null | wc -l)

run_claude() {  # $1 = prompt file, $2 = log name
  local extra=(); [[ -n "${CLAUDE_MODEL:-}" ]] && extra+=(--model "$CLAUDE_MODEL")
  claude -p "$(cat "$1")" "${extra[@]}" \
    --permission-mode acceptEdits \
    --add-dir "$SRC" \
    --allowedTools "Read" "Edit" "Write" "Glob" "Grep" \
      "Bash(cargo build:*)" "Bash(cargo test:*)" "Bash(cargo check:*)" "Bash(cargo fmt:*)" \
      "Bash(python3 tools/gen_fixtures.py:*)" "Bash(python3 tools/port_status.py:*)" \
    > "$LOG/$2.txt" 2>&1 || true
  tail -n 15 "$LOG/$2.txt"
}

# ---------------------------------------------------------------------------- 2. AI port
if [[ $NEEDS == 1 && $USE_AI == 1 && $TASKS -gt 0 ]]; then
  command -v claude >/dev/null || fail "Claude Code CLI not found (npm i -g @anthropic-ai/claude-code), or run with --no-ai"
  step "Claude Code is porting $TASKS module task(s) to Rust"
  { echo "You maintain the Rust port of the NuGApy Python library in this repository."
    echo "Read PORTING_GUIDE.md first and follow it exactly."
    echo "Work through every task file below, then run: cargo test --release --features harness -p nuga"
    echo "and fix the Rust code until it passes. Do not loosen tolerances or delete fixtures."
    echo; echo "Task files:"; for t in "$WORK"/tasks/*.md; do echo "- $t"; done; } > "$WORK/prompt.md"
  run_claude "$WORK/prompt.md" "claude-port"
elif [[ $NEEDS == 1 && $USE_AI == 0 ]]; then
  step "Python changed in $TASKS module(s); --no-ai given, so Rust is not updated (tasks in .port-work/tasks)"
fi

# ---------------------------------------------------------------------------- 3. fixtures
step "Regenerating equivalence fixtures from Python"
python3 tools/gen_fixtures.py --nugapy "$SRC" --trials 3 --out fixtures/equivalence.json > "$LOG/fixtures.txt" 2>&1 \
  || fail "fixture generation failed (see $LOG/fixtures.txt)"
python3 tools/gen_signal_fixtures.py --nugapy "$SRC" --out fixtures/signals.json >> "$LOG/fixtures.txt" 2>&1 \
  || fail "signal fixture generation failed (see $LOG/fixtures.txt)"

# ---------------------------------------------------------------------------- 4. test + repair loop
attempt=1
while true; do
  step "Rust tests, attempt $attempt"
  if cargo test --release --features harness -p nuga > "$LOG/cargo-test-$attempt.txt" 2>&1; then
    echo "Rust tests pass."; break
  fi
  tail -n 30 "$LOG/cargo-test-$attempt.txt"
  if [[ $USE_AI == 0 || $attempt -ge $ATTEMPTS ]]; then fail "Rust tests fail (see $LOG/cargo-test-$attempt.txt)"; fi
  step "Claude Code is fixing the failing tests"
  { echo "The Rust port of NuGApy fails its tests. Read PORTING_GUIDE.md, then fix the Rust code"
    echo "(never the fixtures or tolerances) until 'cargo test --release --features harness -p nuga' passes."
    [[ $TASKS -gt 0 ]] && { echo "The Python changes being ported are in:"; for t in "$WORK"/tasks/*.md; do echo "- $t"; done; }
    echo; echo "Test output (last 150 lines):"; echo '```'; tail -n 150 "$LOG/cargo-test-$attempt.txt"; echo '```'
    [[ -f fixtures/rust_report.json ]] && { echo "Failing fixture cases (first 30):"; python3 -c "import json;[print('-',f) for f in json.load(open('fixtures/rust_report.json')).get('failures',[])[:30]]"; }
  } > "$WORK/fix-prompt.md"
  run_claude "$WORK/fix-prompt.md" "claude-fix-$attempt"
  attempt=$((attempt+1))
done

# ---------------------------------------------------------------------------- 5. WASM + TS
step "Building WebAssembly package"
wasm-pack build crates/nuga-wasm --release --target web --out-dir ../../packages/nuga/wasm --out-name nuga_wasm \
  > "$LOG/wasm.txt" 2>&1 || fail "wasm build failed (see $LOG/wasm.txt)"
rm -f packages/nuga/wasm/.gitignore
step "Building TypeScript API and running JS tests"
( cd packages/nuga && { [[ -d node_modules ]] || npm install --no-audit --no-fund; } && npm run build && npm test ) \
  > "$LOG/ts.txt" 2>&1 || { tail -n 40 "$LOG/ts.txt"; fail "TypeScript build/tests failed (see $LOG/ts.txt)"; }
grep -E "^# (pass|fail)" "$LOG/ts.txt" || true

# ---------------------------------------------------------------------------- 6. bench + site
if [[ $RUN_BENCH == 1 ]]; then
  step "Benchmarks"
  python3 tools/bench_python.py --nugapy "$SRC" > "$WORK/python.json" 2>>"$LOG/bench.txt" && mv "$WORK/python.json" bench/results/python.json
  cargo run --release -q -p nuga --example bench > "$WORK/rust.json" 2>>"$LOG/bench.txt" && mv "$WORK/rust.json" bench/results/rust.json
  node packages/nuga/bench/bench.mjs > "$WORK/wasm.json" 2>>"$LOG/bench.txt" && mv "$WORK/wasm.json" bench/results/wasm-node.json
fi
if [[ $BUILD_SITE == 1 && -x tools/build_site.sh ]]; then
  step "Building the user-guide website"
  tools/build_site.sh > "$LOG/site.txt" 2>&1 || fail "site build failed (see $LOG/site.txt)"
fi

# ---------------------------------------------------------------------------- 7. record
step "Recording the new baseline"
python3 tools/port_status.py --src "$PKG" --commit
if git rev-parse --is-inside-work-tree >/dev/null 2>&1; then
  git add -A && git commit -q -m "Sync Rust port with NuGApy sources ($(date +%Y-%m-%d))" || true
fi
write_report "OK: Rust crate, WASM package and TypeScript API are in sync and pass all equivalence checks."
printf '\n\033[1;32mDone.\033[0m Report: %s\n' "$REPORT"
