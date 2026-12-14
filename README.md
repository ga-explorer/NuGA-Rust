# nuga-rs: NuGApy in Rust, WebAssembly and TypeScript

This folder is a port of the NuGApy Python library (numerical geometric algebra) to:

| Piece | Folder | Use it for |
|---|---|---|
| Rust crate `nuga` | `crates/nuga` | Native Rust programs, or other Rust crates |
| WebAssembly bindings | `crates/nuga-wasm` | Compiled into the browser package below |
| TypeScript package `@nuga/core` | `packages/nuga` | Browser and Node.js apps (D3, Three.js, Babylon.js, TensorFlow.js…) |
| User-guide website | `site` | Live examples, demos, equivalence check and benchmarks, all running locally |
| Update pipeline | `port.sh` | Bring the port in line with your Python code after you change it |

Everything computes the same numbers as NuGApy: 2,199 fixtures generated from the Python library pass in
Rust and in WebAssembly (median relative error 2.8e-16, largest 2.8e-8).

## You do not need to know Rust

### First time on a new computer

```bash
tools/setup.sh          # installs Rust, the WebAssembly target and wasm-pack if missing
```

You also need Python 3 with numpy (to run NuGApy and generate the fixtures), Node.js 18+, and, for the
automatic porting step, [Claude Code](https://docs.claude.com/en/docs/claude-code) signed in (`claude` on the command line).

### Every time you change NuGApy

```bash
./port.sh --src "/path/to/NuGApy"       # the path is remembered; next time just ./port.sh
```

What it does, in order:

1. Hashes every Python module and compares with `port-manifest.json` (the state of the last successful port).
2. For each changed, new or deleted module, writes a task file with the diff and the Rust files that carry it
   (mapping in `PORT_MAP.toml`).
3. Runs Claude Code headless on those tasks, following `PORTING_GUIDE.md`.
4. Regenerates the equivalence fixtures by running your Python code (`tools/gen_fixtures.py`).
5. Runs the Rust tests. If anything fails, feeds the failures back to Claude Code and tries again (4 attempts).
6. Builds the WebAssembly package and the TypeScript API, and runs the JavaScript tests (which replay the
   same fixtures through WebAssembly).
7. Rebuilds the website, records the new baseline, commits to git, and writes `port-report.md`.

If it stops, `port-report.md` and `.port-work/logs/` say where. Useful options:

```bash
./port.sh --status          # only list which Python modules changed
./port.sh --no-ai           # do everything except the AI step (e.g. to check an edit made by hand)
./port.sh --port-pending    # also port modules still marked "pending" in PORT_MAP.toml
./port.sh --bench           # also re-run the Python / Rust / WebAssembly benchmarks
```

The tests are the safety net: the AI step can only finish when the Rust code reproduces the fixtures
generated from your Python code. If you add a new feature to Python, add a case for it to
`tools/gen_fixtures.py` (and a matching entry in `crates/nuga/src/harness.rs`, which the AI step can do for you)
so that it is checked too.

## Using the TypeScript package

```ts
import { initNuga, Space } from "@nuga/core";   // or "./dist/index.js" without a bundler
await initNuga();

const R3 = Space.euclidean(3);
const plane = R3.subspace([[1, 0], [0, 1], [0, 0]]);          // columns are basis vectors
const rot = R3.rotation(plane, Math.PI / 2);
rot.mapVector([1, 0, 0]);                                      // Float64Array [0, 1, 0]
rot.mapVectors(packedXYZ);                                     // N points in one call
mesh.matrix.fromArray(rot.isometryMatrix().toHomogeneous4());  // hand to Three.js
```

The website's guide (`site/index.html`) has live, editable examples of every part of the API.
To view it: `tools/build_site.sh && python3 -m http.server -d site 8000`, then open http://localhost:8000.

## Using the Rust crate

```toml
[dependencies]
nuga = { path = "crates/nuga" }
```

See `crates/nuga/examples/quickstart.rs` (`cargo run --release -p nuga --example quickstart`):

```rust
use nuga::{Mat, Space};

fn main() -> nuga::Result<()> {
    let r3 = Space::euclidean(3)?;
    let plane = r3.subspace(&Mat::from_row_slice(3, 2, &[1., 0., 0., 1., 0., 0.]), 1.0, false)?;
    let v = r3.vector_from_slice(&[1.0, 2.0, 3.0])?;
    println!("plane = {}", plane.to_ga_text(None));
    println!("v ^ plane = {}", v.ga_op(&plane)?.to_ga_text(None));
    let rot = r3.rotation(&plane, std::f64::consts::FRAC_PI_2)?;
    println!("rotated e1 = {:?}", rot.map_vector(&nuga::Vector::from_vec(vec![1.0, 0.0, 0.0]))?.as_slice());
    Ok(())
}
```

## What is ported

Every NuGApy module is ported (see `PORT_MAP.toml`): tolerances, kernels, spaces, subspaces, bivectors,
similitudes (all five families: Grassmann, Euclidean, canonical, Sylvester, Witt), converters (bilinear,
symmetric→diagonal/Euclidean/inertia, Witt↔metric), geometry (affine subspaces, PGA, canonical and Witt CGA with
full encode/decode/versor support) and clifford (quadratic forms, dense multivectors). `validations/` is the Python
test-suite itself and is not ported; the equivalence fixtures play its role. Deliberate numerical deviations are
listed in `PORTING_GUIDE.md`.

In TypeScript the geometry is exposed as `Cga`, `CgaComponents`, `Pga`, `AffineSubspace`, `Multivector` and
`WittConverter`; `cga.mapPoints(versor, points)` applies a conformal map to a packed batch of Euclidean points.

## Layout

```
crates/nuga/src        Rust library (mirrors the Python package layout)
crates/nuga/tests      Rust tests, including the Python-equivalence test
crates/nuga-wasm       wasm-bindgen layer (JS names in camelCase)
packages/nuga          TypeScript wrapper, built JS in dist/, WebAssembly in wasm/
fixtures/              equivalence.json (from Python) and the latest Rust report
bench/                 benchmark spec and recorded results
site/                  user-guide website (static files)
tools/                 setup, fixtures, benchmarks, status, site build
```
