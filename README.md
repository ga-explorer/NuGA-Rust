# nuga-rs: NuGApy in Rust, WebAssembly and TypeScript

This folder is a port of the NuGApy Python library (numerical geometric algebra) to:

| Piece | Folder | Use it for |
|---|---|---|
| Rust crate `nuga` | `crates/nuga` | Native Rust programs, or other Rust crates |
| WebAssembly bindings | `crates/nuga-wasm` | Compiled into the browser package below |
| TypeScript package `@nuga/core` | `packages/nuga` | Browser and Node.js apps (D3, Three.js, Babylon.js, TensorFlow.js…) |
| User-guide website | `site` | Live examples, demos, equivalence check and benchmarks, all running locally |
| Update pipeline | `port.sh` | Bring the port in line with your Python code after you change it |

Everything computes the same numbers as NuGApy 0.11.0: 2,456 fixtures generated from the Python library pass in
Rust and in WebAssembly (median relative error 2.9e-16, largest 2.8e-8). Another file of reference values, computed
by the C# library NuGA.NET, passes in Rust too.

**New in 0.11.0.** Robust updates give wrong measurements a small weight, and `NoiseEstimate` finds noise covariances that are not known.
See *New in 0.11.0* below. Two errors of the filters are fixed there too.

**New in 0.10.1.** The crate now has everything of NuGApy 0.10.1 and NuGA.NET 0.10.1: geometric calculus, fits, Kalman filters
and the filters for systems with a symmetry. The table under *New in 0.10.1* below lists the modules. 189 more reference cases
from NuGApy check them in Rust. One result changes: `reflection` of a PGA flat now gives the reflection in the flat itself.
Before, it used the metric dual, which is a different flat for points and lines.

## You do not need to know Rust

### First time on a new computer

What you install depends on what you want to do:

| You want to… | You need |
|---|---|
| **A. Build single-file HTML pages** with NuGA (no server, shareable by e-mail) | Node.js only |
| **B. View the user-guide website**, demos and benchmarks | Python 3 (or Node.js) |
| **C. Update the port after changing NuGApy** (`./port.sh`) | Python 3 + numpy, Rust, wasm-pack, Node.js, Claude Code |

The compiled WebAssembly is already in `packages/nuga/wasm`, so A and B do **not** need Rust.

#### Windows 11

Open **PowerShell** (Start menu → type *PowerShell*). Unzip the project to, for example, `C:\nuga-rs`.

*A. Single-file pages (native Windows)*
```powershell
winget install OpenJS.NodeJS.LTS             # then close and reopen PowerShell
winget install Microsoft.VisualStudioCode    # optional editor
cd C:\nuga-rs\standalone
npm install
npm run build                                # creates dist\demo.html; double-click it
```
If PowerShell says *running scripts is disabled on this system*, run once:
`Set-ExecutionPolicy -Scope CurrentUser RemoteSigned`

*B. The website*
```powershell
winget install Python.Python.3.12            # then reopen PowerShell
cd C:\nuga-rs
py -m http.server -d site 8000               # open http://localhost:8000 ; Ctrl+C to stop
```

*C. The update pipeline.* `port.sh` is a bash script, so on Windows run it inside **WSL** (a Linux
environment built into Windows 11). One time, in PowerShell **as Administrator**:
```powershell
wsl --install -d Ubuntu                      # restart Windows when asked, then pick a Linux user name
```
Then open the **Ubuntu** app and follow the Linux steps below. Your Windows drives are under `/mnt`, e.g.
`cd /mnt/c/nuga-rs`, and your NuGApy folder e.g. `/mnt/c/Users/<you>/NuGApy`. (Keeping both folders inside
WSL, e.g. under `~/`, makes builds several times faster.)

#### macOS

Open **Terminal** (Applications → Utilities). Install [Homebrew](https://brew.sh) if you do not have it:
`/bin/bash -c "$(curl -fsSL https://raw.githubusercontent.com/Homebrew/install/HEAD/install.sh)"`

*A. Single-file pages*
```bash
brew install node
cd ~/nuga-rs/standalone          # wherever you unzipped it
npm install
npm run build                    # creates dist/demo.html; open it with: open dist/demo.html
```

*B. The website*
```bash
cd ~/nuga-rs
python3 -m http.server -d site 8000      # open http://localhost:8000 ; Ctrl+C to stop
```

*C. The update pipeline*
```bash
brew install python node
python3 -m pip install --user numpy
npm install -g @anthropic-ai/claude-code && claude      # sign in once, then /exit
cd ~/nuga-rs
chmod +x port.sh tools/*.sh
tools/setup.sh                   # installs Rust, the WebAssembly target and wasm-pack
./port.sh --src ~/NuGApy         # path to your NuGApy folder (remembered next time)
```

#### Linux (Ubuntu/Debian; also WSL on Windows)

*A. Single-file pages*
```bash
curl -fsSL https://deb.nodesource.com/setup_lts.x | sudo -E bash -
sudo apt-get install -y nodejs
cd ~/nuga-rs/standalone
npm install
npm run build                    # creates dist/demo.html; open with: xdg-open dist/demo.html
```
(On WSL, open the page from Windows: `explorer.exe dist/demo.html`, or copy it to `/mnt/c/...`.)

*B. The website*
```bash
cd ~/nuga-rs
python3 -m http.server -d site 8000      # open http://localhost:8000 ; Ctrl+C to stop
```

*C. The update pipeline*
```bash
sudo apt-get install -y python3 python3-pip python3-numpy build-essential curl git
npm install -g @anthropic-ai/claude-code && claude      # sign in once, then /exit
cd ~/nuga-rs
chmod +x port.sh tools/*.sh
tools/setup.sh                   # installs Rust, the WebAssembly target and wasm-pack
./port.sh --src ~/NuGApy
```
On Fedora use `sudo dnf install nodejs python3 python3-numpy gcc git` instead of the apt lines.

`tools/setup.sh --check` lists anything still missing. Without Claude Code, `./port.sh --no-ai` still
regenerates the fixtures, tests, builds and tells you which modules need updating by hand.

### Single-file HTML pages (no server)

`standalone/` turns your own HTML + TypeScript into **one** `.html` file containing NuGA, its
WebAssembly binary and any library you import (D3, Three.js…). It opens by double-click, offline, in any
modern browser; send it to anyone. After the one-time step A above:

1. Copy `standalone/pages/demo.html` and `demo.ts` to `pages/mypage.html` and `pages/mypage.ts`.
2. Edit the HTML freely; keep the line `<!-- NUGA-SCRIPT -->` just before `</body>`.
3. Start `mypage.ts` with
   ```ts
   import { loadNuga, Space, Cga } from "../src/nuga";
   await loadNuga();
   ```
   then use the NuGA API with the DOM, D3 or Three.js (the demo shows all three).
4. `npm run build -- mypage` (or `npm run watch` to rebuild on every save; press F5 in the browser).
5. Share `standalone/dist/mypage.html`.

Other libraries: `npm install <name>` in `standalone/`, then `import` it. `npm run check` type-checks your
code. Details: `standalone/README.md`.

### Every time you change NuGApy

```bash
./port.sh --src "/path/to/NuGApy"       # the path is remembered; next time just ./port.sh
```

What it does, in order:

1. Hashes every Python module and compares with `port-manifest.json` (the state of the last successful port).
2. For each changed, new or deleted module, writes a task file with the diff and the Rust files that carry it
   (mapping in `PORT_MAP.toml`).
3. Runs Claude Code headless on those tasks, following `PORTING_GUIDE.md`.
4. Regenerates the equivalence fixtures by running your Python code (`tools/gen_fixtures.py` and
   `tools/gen_signal_fixtures.py`).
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
To view it, see step B above for your operating system (run `tools/build_site.sh` first if you changed the code).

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
full encode/decode/versor support), algebra (full multivectors), linalg (quaternions and map factorizations), signals
and symmetry. `validations/` is the Python
test-suite itself and is not ported; the equivalence fixtures play its role. Deliberate numerical deviations are
listed in `PORTING_GUIDE.md`.

`signals` (NuGApy `nuga.signals`) batches whole vector-valued signals. It provides:

- polar scale-rotations `|x| X^{-1/2} v X^{1/2}` for thousands of samples in one call;
- Dalal and Sandoval's VV convolution, direct or by FFT (`n²` scalar convolutions);
- the general matrix-sequence convolution;
- planar spectra in canonical or invariant planes, the DFT and its inverse, and the sandwich transform.

It has its own fixtures, `fixtures/signals.json`, produced by `tools/gen_signal_fixtures.py`, and its own test,
`--test signals_equivalence`. In TypeScript it is the `Signals` namespace plus the `PolarDecomposition` class:

```ts
const y = Signals.scaleRotateBatch(x, h0, 3);                   // |x_k| R_{x_k}(h0) for all samples
const { y: out, method } = Signals.vvConvolve(x, h, 3, dt);     // FFT for long signals
const spec = Signals.planarSpectraDft(x, 4, dt);                // canonical TOPs e12, e34
```

In TypeScript the geometry is exposed as `Cga`, `CgaComponents`, `Pga`, `AffineSubspace` and `WittConverter`;
`cga.mapPoints(versor, points)` applies a conformal map to a packed batch of Euclidean points.

### New in 0.11.0

| Rust | TypeScript | What it is |
|---|---|---|
| `RobustLoss::huber`, `huber_at`, `student_t` | `{ kind: "huber" }`, `{ kind: "student", degreesOfFreedom: 4 }` | Wrong measurements get a small weight. Give a loss to a filter, or to one update in place of the gate probability |
| `NoiseEstimate`, `NoiseStructure` | `NoiseEstimate` | Takes the place of a noise covariance. The filter improves it with each measurement |
| `fit_noise` | `fitNoise` | The noise with the largest likelihood for recorded data |

```ts
const sensors = new NoiseEstimate(2, 1, { structure: "diagonal" });    // two variances, first guess 1
const loss = { kind: "student", groupSize: 1 } as const;               // each sensor has its own weight
const f = new LinearKalmanFilter([0], Covariance.unknown(1));
for (const z of samples) f.update(z, [[1], [1]], sensors, loss);
sensors.matrix; sensors.varianceDeviations;
```

- Student's t distribution is better if many measurements are wrong. Huber's loss has only one best state for a linear model.
- A first guess of the noise that is much too small needs many measurements to grow. Start with a value that is too large.
- **Fixed:** with a completely unknown start, a direction that no sensor had shown yet could get a wrong covariance.
- **Fixed:** if the noise of a step depends on the state, `KalmanFilter::smooth` stopped slightly beside the most probable path.

### New in 0.10.1

| Rust | TypeScript | What it is |
|---|---|---|
| `nuga::calculus` | `ScalarJet`, `jets`, `MultivectorJet`, `Calculus`, `ManifoldPoint`, `SpaceCalculus`, `VectorTangent`, `BivectorTangent`, `SubspaceTangent`, `SimilitudeTangent` | Derivatives of functions of multivectors, vectors, bivectors, blades and similitudes; geodesics; curved surfaces |
| `nuga::geometry::calculus` | `GeometryCalculus` | Points, planes, spheres and motions of PGA and CGA with their rates |
| `nuga::estimation` | `ObjectFit`, `TransformationFit` | Fits of flats, circles, spheres, motions, similarities and conformal maps |
| `nuga::filtering` | `LinearKalmanFilter`, `Covariance`, `FilterStep`, `SteadyResponse`, `KalmanFilter`, `Gaussian`, `States`, `MotorFilter`, `InertialFilter`, `RoundFilter`, `SubspaceMotionFilter`, `PolyphaseTracker`, `SymmetricKalmanFilter`, `RotatingFrameFilter`, `UpdateGeometry`, `Filtering` | Square-root Kalman filters for vectors, versors, subspaces and poses, with smoothers, steady states and consistency tests; polyphase signals; systems with a symmetry |
| `nuga::symmetry` | `ModeDecomposition`, `StateSpaceModel`, `StabilityMargin` | The modes of any group, causal passivity and safe perturbations |

```rust
use nuga::filtering::{Covariance, LinearKalmanFilter};
```
```ts
const f = new LinearKalmanFilter([0, 1], 1, { history: true });       // position and velocity
f.predict([[1, 1], [0, 1]], 0.01);                                    // F and the noise of the step
f.update([1.2], [[1, 0]], 0.1);                                       // z, H and its noise
f.mean; f.covariance.matrix; f.smooth();
```

In a function that is differentiated, numbers can be `ScalarJet` objects, so write `jets.add(a, b)` or `a.add(b)` in TypeScript.

### New in 0.6

These modules came with NuGApy 0.6, which has the features of NuGA.NET as of December 2026.

| Rust | TypeScript | What it is |
|---|---|---|
| `nuga::algebra` | `GeometricAlgebra`, `Multivector`, `Versor`, `Outermorphism`, `VectorFrame`, `ConformalSpace` | Full multivectors in any metric, also without a fixed dimension, with only the nonzero terms stored |
| `nuga::spaces::basis_specs` | `BasisSpecs` | Text and LaTeX of multivectors in a named basis |
| `nuga::linalg` | `Quaternion`, `DualQuaternion`, `MapSequence`, `interpolateOrthonormalFrames` | Rigid motions, points, lines and planes; matrices as products of rotations, reflections and scalings |
| `nuga::symmetry` | `SymmetryGroup`, `Symmetry`, `HarmonicSpectrum`, `RotatingFrameOperator` | Operators that commute with a symmetry group, and the transforms that diagonalize them |

- `nuga::clifford` is now a deprecated alias of `nuga::algebra`. `Multivector::coefficients()` returns a `Result`, because a
  sparse multivector does not always have a dense array. In TypeScript the old `Multivector` methods still work.
- A blade can use at most 128 basis vectors. Python and C# have no limit.
- **Sign of quaternions.** `linalg::Quaternion` and the TypeScript `Quaternion` follow `LinFloat64Quaternion` of NuGA.NET: a
  rotation by θ about n is `cos(θ/2) - sin(θ/2) n`. The Rust geometry methods, such as `euclidean_rotation_from_quaternion_3d`,
  take a plain `[w, x, y, z]` array with `+ sin(θ/2) n`, as NuGApy does. `From` and `Into` convert between the two types, and
  in TypeScript `conjugate()` gives the other convention, which Three.js uses.
- The accuracy fixes of NuGApy 0.6 are included: frames and projections near a degenerate position, logarithms of small
  isometries, and rounds far from the origin. The weights of frame alignment now enter as `w`, not `w²`.

## Layout

```
crates/nuga/src        Rust library (mirrors the Python package layout)
crates/nuga/tests      Rust tests, including the Python-equivalence and C# reference tests
crates/nuga-wasm       wasm-bindgen layer (JS names in camelCase)
packages/nuga          TypeScript wrapper, built JS in dist/, WebAssembly in wasm/
fixtures/              equivalence.json, signals.json and one file for each new module (from Python), reference-values.json
                       (from NuGA.NET) and the latest Rust report
bench/                 benchmark spec and recorded results
site/                  user-guide website (static files)
tools/                 setup, fixtures, benchmarks, status, site build; tools/reference/ makes the fixtures of the new modules
```
