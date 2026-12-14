#!/usr/bin/env bash
# Installs everything ./port.sh needs. Safe to run repeatedly.
#   tools/setup.sh           install missing tools
#   tools/setup.sh --check   only report, exit 1 if something is missing
set -uo pipefail
CHECK=0; [[ "${1:-}" == "--check" ]] && CHECK=1
[[ -f "$HOME/.cargo/env" ]] && source "$HOME/.cargo/env"
missing=0
need() { if command -v "$1" >/dev/null 2>&1; then printf '  ok   %-10s %s\n' "$1" "$($1 --version 2>/dev/null | head -1)"; else printf '  MISSING %s  (%s)\n' "$1" "$2"; missing=1; fi; }

echo "Toolchain:"
need python3 "Python 3.11+ with numpy, to run NuGApy"
need cargo   "Rust, from https://rustup.rs"
need wasm-pack "cargo install wasm-pack"
need node    "Node.js 18+"
need npm     "comes with Node.js"
python3 -c "import numpy" 2>/dev/null && echo "  ok   numpy" || { echo "  MISSING numpy (pip install numpy)"; missing=1; }
if command -v rustup >/dev/null; then
  rustup target list --installed 2>/dev/null | grep -q wasm32-unknown-unknown && echo "  ok   wasm32 target" || { echo "  MISSING wasm32 target (rustup target add wasm32-unknown-unknown)"; missing=1; }
fi
command -v claude >/dev/null && echo "  ok   claude (AI porting step)" || echo "  note: Claude Code CLI not found; ./port.sh --no-ai still works (npm i -g @anthropic-ai/claude-code)"

[[ $CHECK == 1 ]] && exit $missing
[[ $missing == 0 ]] && { echo "Everything is installed."; exit 0; }

echo; echo "Installing missing pieces..."
if ! command -v cargo >/dev/null; then
  curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal
  source "$HOME/.cargo/env"
fi
rustup target add wasm32-unknown-unknown
command -v wasm-pack >/dev/null || cargo install wasm-pack
python3 -c "import numpy" 2>/dev/null || python3 -m pip install --user numpy
command -v node >/dev/null || echo "Please install Node.js 18+ from https://nodejs.org and re-run."
exec "$0" --check
