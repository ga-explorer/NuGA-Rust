# NuGA-Rust (`nuga`, `@nuga/core`)

**Numerical geometric algebra for Rust, WebAssembly and TypeScript — over real quadratic spaces of
*any* signature.**

![Rust 2021](https://img.shields.io/badge/rust-2021%20edition-B7410E?logo=rust&logoColor=white)
![TypeScript + WebAssembly](https://img.shields.io/badge/TypeScript%20%2B-WebAssembly-3178C6?logo=typescript&logoColor=white)
![License](https://img.shields.io/badge/license-MIT-green)
![Last commit](https://img.shields.io/github/last-commit/ga-explorer/NuGA-Rust)
![Repo size](https://img.shields.io/github/repo-size/ga-explorer/NuGA-Rust)

NuGA-Rust is a Rust, WebAssembly and TypeScript library for numerical geometric algebra over real
quadratic spaces: Euclidean and anti-Euclidean, but also Lorentzian, Galilean and fully degenerate
metrics. It computes with **subspaces (blades)**, **bivectors** and **similitudes (scaled versors)**
by means of numerical linear algebra: every blade is a weighted orthonormal frame, every bivector is
a skew-symmetric coefficient matrix, and every transformation is a product of reflections.

On top of the quadratic spaces it has projective geometric algebra (PGA), conformal geometric
algebra (CGA) in two coordinate layouts, and affine subspaces. It also has full multivectors in any
metric, quaternions and dual quaternions, operators that commute with a symmetry group,
vector-valued signals, exact derivatives of functions of all these objects, fits of objects and
motions to data, and square-root Kalman filters.

NuGA-Rust is a port of [NuGApy](https://github.com/ga-explorer/NuGApy), which is itself the Python
port of the original C# library [NuGA.NET](https://github.com/ga-explorer/NuGA.NET). It computes the
same numbers, and has these pieces:

| Piece | Folder | Use it for |
|---|---|---|
| Rust crate `nuga` | `crates/nuga` | Native Rust programs, or other Rust crates |
| WebAssembly bindings | `crates/nuga-wasm` | Compiled into the browser package below |
| TypeScript package `@nuga/core` | `packages/nuga` | Browser and Node.js apps (D3, Three.js, Babylon.js, TensorFlow.js…) |
| User-guide website | `site` | Live examples, demos, equivalence check and benchmarks, all running locally |
| Single-file pages | `standalone` | Your own HTML page with NuGA inside, in one file that opens offline |
| Update pipeline | `port.sh` | Bring the port in line with your Python code after you change it |

You do not need to know Rust to use the TypeScript package, the website and the single-file pages:
the compiled WebAssembly is in the repository.

This is version **0.15.0**. NuGA-Rust is one of five libraries with the same capabilities, in C#,
Python, Julia, MATLAB and Rust/TypeScript: see [The NuGA family](#the-nuga-family).

**Contents:** [The NuGA family](#the-nuga-family) · [What's new](#whats-new-in-v0150) · [Why NuGA-Rust?](#why-nuga-rust) · [Space families](#the-space-families) · [Library map](#library-map) · [Installation](#installation) · [Quick start](#quick-start) · [Numerics](#numerics) · [Geometry](#geometry-on-top-pga-cga-and-affine-subspaces) · [Multivectors, symmetry, rigid motions](#full-multivectors-symmetry-operators-and-rigid-motions) · [Calculus and estimation](#geometric-calculus-and-estimation) · [Kalman filters](#kalman-filters) · [Symmetric systems and signals](#symmetric-systems-and-signals) · [Working in Rust and TypeScript](#working-in-rust-and-typescript) · [Conventions](#conventions) · [Tests and validations](#tests-and-validations) · [Documentation](#documentation) · [Repository layout](#repository-layout) · [Background](#background-and-related-work) · [Citation](#citation) · [License](#license)

## The NuGA family

NuGA exists for five programming environments. Choose the repository for your language:

| Library | Language | Role |
|---|---|---|
| [NuGA.NET](https://github.com/ga-explorer/NuGA.NET) | C# (.NET 10) | The original implementation. It also has extended-precision scalars, sample programs, and walkthroughs of the operator theory. |
| [NuGApy](https://github.com/ga-explorer/NuGApy) (`nuga`) | Python (NumPy and SciPy) | The Python port of NuGA.NET, now developed together with it, and the reference for the three versions below. It also has a tutorial notebook. |
| [NuGA.jl](https://github.com/ga-explorer/NuGA.jl) | Julia (no dependencies) | The Julia version, with multiple dispatch and operators such as `a ∧ b`. |
| [NuGA-MATLAB](https://github.com/ga-explorer/NuGA-MATLAB) (`+nuga`) | MATLAB (no toolboxes) | The MATLAB version, with objects that hold many items at once, and tutorial scripts. |
| [NuGA-Rust](https://github.com/ga-explorer/NuGA-Rust) (`nuga`, `@nuga/core`) **(this repository)** | Rust, WebAssembly and TypeScript | The version for native programs, browsers and Node.js, with an interactive website. |

The five libraries have the same version number, the same capabilities and similar names, and the
examples on this page give the same numbers in each of them. NuGA.NET computes a file of reference
values, and NuGApy records test cases for random inputs. The tests of the other libraries read both.

## What's new in v0.15.0

- **Integrals.** `IntegrationDomain` is an oriented curve, surface or solid, from a formula or from a
  mesh of flat pieces. It integrates numbers, multivectors and forms, and `integrate_adaptive` also
  gives an error estimate. `moments` has the mass, the centroid and the inertia. The `cone` of a
  closed surface is the solid inside, so the triangles of a surface are enough. See
  [Integrals and differential forms](#integrals-and-differential-forms).
- **Alternating forms.** `AlternatingForm` holds linear forms and forms of higher degree, with
  the wedge product, the pullback and the Hodge dual. The values and the pullback also work in PGA.
- **Differential forms.** `DifferentialForm` has an exact `exterior_derivative`, the
  Laplacian, the pullback along a map, integrals with the sign of Stokes' theorem, and the
  `potential` of a closed form.
- **Derivatives of derivatives.** The operators of the calculus can be nested, as in
  `curl(|y| curl(f, y, &all), &x, &all)`.

Version 0.14.0 introduced [bilinear forms](#bilinear-forms), the solution of equations, means and the
uncertainty of [linear maps](#linear-maps-between-spaces).

## Why NuGA-Rust?

- **Arbitrary signature, degeneracy included.** Work in the metric your problem actually lives in:
  Euclidean `R^n`, Minkowski `R^{3,1}`, the degenerate Galilean metric of PGA, or any symmetric,
  possibly singular metric matrix `M`. Null directions and semi-Euclidean signatures are regular
  cases, not error cases.
- **Numerics first.** Every algorithm carries its numerical tolerance. The accuracy-critical kernels
  (dot products, sums, norms, determinants) are compensated, small angles do not cancel, and
  determinants do not overflow.
- **Factored and full representations.** Blades and versors are stored in factored form, so the
  storage grows with `n²` and hundreds of dimensions are possible. When you need sums of different
  grades, there are sparse full multivectors in the same metric and the same coordinates, with
  conversions both ways.
- **Two coordinate layouts for CGA.** Conformal geometry works both in the canonical layout
  (`e_1..e_n, e_+, e_-`) and in the Witt layout (`e_o, -e_inf, e_1..e_n`), with validated
  conversions between them.
- **Derivatives included.** Functions of multivectors, blades, bivectors and similitudes are
  differentiated with exact rules, not with finite differences.
- **Uncertainty included.** The state of a Kalman filter can be a vector, a motor, an extended pose,
  a subspace, a circle or a sphere, with square-root covariances and smoothers.
- **Checked against the other libraries.** 2,456 test cases recorded from NuGApy pass in Rust and in
  WebAssembly (median relative error 2.9e-16, largest 2.8e-8). 189 more cases check the newer
  modules, and a file of reference values that NuGA.NET computed passes in Rust too.
- **One engine, three platforms.** The same Rust code runs in native programs, in Node.js and in the
  browser, as WebAssembly behind a typed TypeScript API.
- **Batch calls for graphics.** `mapVectors` and `mapPoints` map N packed points in one call, and
  matrices convert directly for Three.js.
- **No server needed.** The website runs locally, and `standalone/` packs your own page, NuGA and
  other libraries into one HTML file.

## The space families

Five families cover every real quadratic space, each with its space, subspace (blade), bivector and
similitude representation:

| Family | Metric | Rust | TypeScript |
|---|---|---|---|
| Grassmann | identity; the Euclidean engine behind the rest | `Space::grassmann(n)` | `Space.grassmann(n)` |
| Euclidean | identity | `Space::euclidean(n)` | `Space.euclidean(n)` |
| Canonical | diagonal η ∈ {−1, 0, +1}ⁿ (degenerate allowed) | `Space::canonical(&eta)` | `Space.canonical(eta)` |
| Sylvester | general symmetric M = Q·diag(s⊙η)·Qᵀ, also singular | `Space::sylvester_from_metric(&m)` | `Space.sylvester(m)` |
| Witt | signature (p, q) as null pairs and a definite tail | `Space::witt(p, q)` | `Space.witt(p, q)` |

The Grassmann family is the Euclidean engine behind the rest: every quadratic space has a Grassmann
space of the same dimension and tolerances, and leaves its Euclidean geometry to it. Instead of one
class for each family, the types `Space`, `Subspace`, `Bivector` and `Similitude` serve all five.

## Library map

| Part | Rust module | TypeScript |
|---|---|---|
| Spaces, blades, bivectors and similitudes of the five families | `nuga::spaces`, `subspaces`, `bivectors`, `similitudes` | `Space`, `Subspace`, `Bivector`, `Similitude` |
| Converters between metrics and coordinate layouts | `nuga::converters` | `WittConverter` |
| PGA, CGA and affine subspaces | `nuga::geometry` | `Cga`, `CgaComponents`, `Pga`, `AffineSubspace` |
| Linear maps between two spaces | `nuga::outermorphisms` | `SpaceOutermorphism`, `OuterDerivation`, `ProjectiveMap`, `MapFit` |
| Bilinear forms: inertias, stiffnesses, weights; alternating and differential forms | `nuga::forms` | `BilinearForm`, `PrincipalAxes`, `AlternatingForm`, `DifferentialForm` |
| Integrals over curves, surfaces, solids and meshes | `nuga::calculus::integration` | `IntegrationDomain`, `Moments` |
| Sparse full multivectors in any metric, rotors, versors, outermorphisms, frames | `nuga::algebra` | `GeometricAlgebra`, `Multivector`, `Versor`, `Outermorphism`, `VectorFrame`, `ConformalSpace` |
| Quaternions, dual quaternions, and linear maps stored by planes and directions | `nuga::linalg` | `Quaternion`, `DualQuaternion`, `MapSequence`, `interpolateOrthonormalFrames` |
| Geometric calculus | `nuga::calculus`, `nuga::geometry::calculus` | `ScalarJet`, `jets`, `MultivectorJet`, `Calculus`, `ManifoldPoint`, `SpaceCalculus`, `VectorTangent`, `BivectorTangent`, `SubspaceTangent`, `SimilitudeTangent`, `GeometryCalculus` |
| Fits of objects and motions, least squares for versors | `nuga::estimation` | `ObjectFit`, `TransformationFit` |
| Kalman filters, smoothers, steady states, consistency tests | `nuga::filtering` | `LinearKalmanFilter`, `Covariance`, `NoiseEstimate`, `fitNoise`, `FilterStep`, `SteadyResponse`, `KalmanFilter`, `Gaussian`, `States`, `MotorFilter`, `InertialFilter`, `RoundFilter`, `SubspaceMotionFilter`, `PolyphaseTracker`, `SymmetricKalmanFilter`, `RotatingFrameFilter`, `UpdateGeometry`, `Filtering` |
| Operators that commute with a symmetry group, their transforms, polarization, steered convolutions, passivity and stability | `nuga::symmetry` | `SymmetryGroup`, `Symmetry`, `HarmonicSpectrum`, `RotatingFrameOperator`, `ModeDecomposition`, `StateSpaceModel`, `StabilityMargin` |
| Batched scale-rotations, vector-valued convolution and planar Fourier transforms | `nuga::signals` | `Signals`, `PolarDecomposition` |
| Validations | the [equivalence fixtures](#tests-and-validations) play this role | the same fixtures |

`nuga::spaces::basis_specs` (`BasisSpecs`) writes multivectors as text and LaTeX in a named basis.
Every NuGApy module is ported, except `validations`; see `PORT_MAP.toml`. `nuga::clifford` is a
deprecated alias of `nuga::algebra`. `Multivector::coefficients()` returns a `Result`, because a
sparse multivector does not always have a dense array. In TypeScript the old `Multivector` methods
still work.

## Installation

```bash
git clone https://github.com/ga-explorer/NuGA-Rust.git
```

You can also download the repository as a ZIP file. The commands below assume that the project is in
a folder `NuGA-Rust`.

**In a Rust project**, add the crate by its path:

```toml
[dependencies]
nuga = { path = "NuGA-Rust/crates/nuga" }
```

**In a TypeScript or JavaScript project**, install the package from its folder. You need Node.js,
but not Rust:

```bash
npm install ./NuGA-Rust/packages/nuga
```

**For the other pieces**, what you install depends on what you want to do:

| You want to… | You need |
|---|---|
| **A. Build single-file HTML pages** with NuGA (no server, shareable by e-mail) | Node.js only |
| **B. View the user-guide website**, demos and benchmarks | Python 3 (or Node.js) |
| **C. Update the port after changing NuGApy** (`./port.sh`) | Python 3.13 or later with NumPy and SciPy (to run NuGApy), Rust, wasm-pack, Node.js, Claude Code |

### Windows 11

Open **PowerShell** (Start menu → type *PowerShell*). Put the project in, for example,
`C:\NuGA-Rust`.

*A. Single-file pages (native Windows)*
```powershell
winget install OpenJS.NodeJS.LTS             # then close and reopen PowerShell
winget install Microsoft.VisualStudioCode    # optional editor
cd C:\NuGA-Rust\standalone
npm install
npm run build                                # creates dist\demo.html; double-click it
```
If PowerShell says *running scripts is disabled on this system*, run once:
`Set-ExecutionPolicy -Scope CurrentUser RemoteSigned`

*B. The website*
```powershell
winget install Python.Python.3.12            # then reopen PowerShell
cd C:\NuGA-Rust
py -m http.server -d site 8000               # open http://localhost:8000 ; Ctrl+C to stop
```

*C. The update pipeline.* `port.sh` is a bash script, so on Windows run it inside **WSL** (a Linux
environment built into Windows 11). One time, in PowerShell **as Administrator**:
```powershell
wsl --install -d Ubuntu                      # restart Windows when asked, then pick a Linux user name
```
Then open the **Ubuntu** app and follow the Linux steps below. Your Windows drives are under `/mnt`,
e.g. `cd /mnt/c/NuGA-Rust`, and your NuGApy folder e.g. `/mnt/c/Users/<you>/NuGApy`. (Keeping both
folders inside WSL, e.g. under `~/`, makes builds several times faster.)

### macOS

Open **Terminal** (Applications → Utilities). Install [Homebrew](https://brew.sh) if you do not have
it:
`/bin/bash -c "$(curl -fsSL https://raw.githubusercontent.com/Homebrew/install/HEAD/install.sh)"`

*A. Single-file pages*
```bash
brew install node
cd ~/NuGA-Rust/standalone          # wherever you put it
npm install
npm run build                    # creates dist/demo.html; open it with: open dist/demo.html
```

*B. The website*
```bash
cd ~/NuGA-Rust
python3 -m http.server -d site 8000      # open http://localhost:8000 ; Ctrl+C to stop
```

*C. The update pipeline*
```bash
brew install node
curl -LsSf https://astral.sh/uv/install.sh | sh          # uv installs Python 3.13; reopen the terminal
uv venv --python 3.13 --seed ~/nuga-env
source ~/nuga-env/bin/activate                          # in every new terminal, before ./port.sh
pip install numpy scipy
npm install -g @anthropic-ai/claude-code && claude      # sign in once, then /exit
cd ~/NuGA-Rust
chmod +x port.sh tools/*.sh
tools/setup.sh                   # installs Rust, the WebAssembly target and wasm-pack
./port.sh --src ~/NuGApy         # path to your NuGApy folder (remembered next time)
```

### Linux (Ubuntu/Debian; also WSL on Windows)

*A. Single-file pages*
```bash
curl -fsSL https://deb.nodesource.com/setup_lts.x | sudo -E bash -
sudo apt-get install -y nodejs
cd ~/NuGA-Rust/standalone
npm install
npm run build                    # creates dist/demo.html; open with: xdg-open dist/demo.html
```
(On WSL, open the page from Windows: `explorer.exe dist/demo.html`, or copy it to `/mnt/c/...`.)

*B. The website*
```bash
cd ~/NuGA-Rust
python3 -m http.server -d site 8000      # open http://localhost:8000 ; Ctrl+C to stop
```

*C. The update pipeline*
```bash
sudo apt-get install -y build-essential curl git
curl -LsSf https://astral.sh/uv/install.sh | sh          # uv installs Python 3.13; reopen the terminal
uv venv --python 3.13 --seed ~/nuga-env
source ~/nuga-env/bin/activate                          # in every new terminal, before ./port.sh
pip install numpy scipy
npm install -g @anthropic-ai/claude-code && claude      # sign in once, then /exit
cd ~/NuGA-Rust
chmod +x port.sh tools/*.sh
tools/setup.sh                   # installs Rust, the WebAssembly target and wasm-pack
./port.sh --src ~/NuGApy
```
On Fedora use `sudo dnf install nodejs gcc git` instead of the apt lines.

After these steps, `tools/setup.sh --check` lists anything still missing. Without Claude Code,
`./port.sh --no-ai` still regenerates the fixtures, tests, builds and tells you which modules need
updating by hand.

## Quick start

Each example is shown in TypeScript and in Rust. The TypeScript blocks of this page form one
program, and so do the Rust blocks, which belong inside `fn main() -> nuga::Result<()>`: each one
uses the objects of the examples before it. A line with `// →` shows an expression and its value; to
print it, use `console.log` or `println!`.

### Blades, bivectors and rotors

A plane in space and its products, then a Minkowski space, a bivector exponential, and back again:

```typescript
import { initNuga, Space } from "@nuga/core";                 // or "./dist/index.js" without a bundler
await initNuga();                                              // in Node.js, pass the bytes of wasm/nuga_wasm_bg.wasm

const e3 = Space.euclidean(3);
const plane = e3.subspace([[1, 1], [0, 1], [0, 0]]);           // the span of two columns
const volume = plane.op(e3.vector([0, 0, 2]));                 // outer product
volume.weight;                                                 // → 2
plane.projectVector([1, 2, 3]);                                // → [1, 2, 0]

const space = Space.witt(3, 1);                                // signature (3, 1): one null pair + 2 tail axes
const u = [1, 2, 0.5, -1], v = [0, 1, 1, 2];
const b = space.bivector(u.map((_, i) => v.map((_, j) => 0.2 * (u[i] * v[j] - u[j] * v[i]))));   // 0.2 u ∧ v
const rotor = b.exp();                                         // a similitude (scaled versor)
space.isIsometry(rotor.isometryMatrix());                      // → true
rotor.mapVector([1, 0, 0, 0]);                                 // → [0.9747, -0.4994, -0.4614, -0.8721]
rotor.logarithm();                                             // principal logarithm, back to b
```

```rust
use nuga::{Mat, Space, Vector};
let vec = |x: &[f64]| Vector::from_row_slice(x);

let e3 = Space::euclidean(3)?;
let plane = e3.subspace(&Mat::from_row_slice(3, 2, &[1., 1., 0., 1., 0., 0.]), 1.0, false)?;     // two columns
let volume = plane.ga_op(&e3.vector_from_slice(&[0., 0., 2.])?)?;    // outer product
volume.weight();                                               // → 2
plane.project_vector(&vec(&[1., 2., 3.]))?;                    // → [1, 2, 0]

let space = Space::witt_minkowski(4)?;                         // signature (3, 1): one null pair + 2 tail axes
let b = space.bivector_from_outer_product(&(0.2 * vec(&[1., 2., 0.5, -1.])), &vec(&[0., 1., 1., 2.]))?;
let rotor = b.exp()?;                                          // a similitude (scaled versor)
space.is_metric_isometry(&rotor.get_isometry_matrix());        // → true
rotor.map_vector(&vec(&[1., 0., 0., 0.]))?;                    // → [0.9747, -0.4994, -0.4614, -0.8721]
rotor.get_logarithm_bivector()?;                               // principal logarithm, back to b
```

### Conformal geometry

Encode a sphere in the Witt layout, move it, and decode it. The canonical layout has the same
methods:

```typescript
import { Cga } from "@nuga/core";

const cga = Cga.witt(3);                                       // or Cga.canonical(3)
const ball = cga.ipnsHyperSphere([1, 2, 0], 4);                // centre (1, 2, 0), squared radius 4
cga.ipnsContainsPoint(ball, [3, 2, 0]);                        // → true
const moved = cga.translation([0, 0, 5]).mapSubspace(ball);
cga.decodeIpns(moved).center;                                  // → [1, 2, 5]
```

```rust
use nuga::geometry::WittCGaGeometricSpace;

let cga = WittCGaGeometricSpace::create(3)?;                   // or CanonicalCGaGeometricSpace::create(3)
let ball = cga.ipns_hyper_sphere(&[1., 2., 0.], 4.0, 1.0)?;    // centre (1, 2, 0), squared radius 4, weight 1
cga.ipns_round_contains_point(&ball, &[3., 2., 0.])?;          // → true
let moved = cga.translation(&[0., 0., 5.])?.map_subspace(&ball)?;
cga.decode_ipns_hyper_sphere_center(&moved)?;                  // → [1, 2, 5]
```

## Numerics

- **Tolerances.** `Tolerances` is a set of five tolerances: zero, geometric, equivalence, rank and
  convergence. Every space owns one, and you can choose it when you create the space.
- **Compensated kernels.** Dot products and sums carry their rounding errors along (error-free
  transforms), and determinants are stored as a sign and a logarithm.
- **Exponentials and logarithms.** The exponential of a bivector is the matrix exponential of
  `L = C·M`, with structured kernels for diagonal and Witt metrics. The principal logarithm is its
  inverse, in every metric family, degenerate ones included.
- **Few reflections.** The similitude of an isometry matrix has the smallest possible number of
  reflections.
- **Same results as NuGApy.** Deliberate numerical deviations are listed in `PORTING_GUIDE.md`.
- **Limit.** A blade of a full multivector can use at most 128 basis vectors. Python and C# have no
  limit.

## Geometry on top: PGA, CGA, and affine subspaces

- **Affine subspaces**: points, lines, planes and their kin, with distances and containment
  (`AffineSubspace` in both languages).
- **PGA** over the Galilean metric (Rust `PGaGeometricSpace`, TypeScript `Pga`): points, lines and
  planes, reflections and motors. The last basis vector `e_0` is the null direction, with
  `e_0² = 0`.
- **CGA** in the canonical and the Witt layout (Rust `CanonicalCGaGeometricSpace` and
  `WittCGaGeometricSpace`, TypeScript `Cga.canonical` and `Cga.witt`): encoders for directions,
  flats, tangents and rounds (OPNS and IPNS), classification and decoding, containment and
  distances, and the full conformal versor set: translations, rotations, scalings, inversions,
  reflections and loxodromic maps.
- **Converters** (Rust `SymmetricToDiagonalConverter`, `SymmetricToInertiaConverter`,
  `SymmetricToEuclideanConverter`, `BilinearSpaceConverter` and `WittMetricConverter`, TypeScript
  `WittConverter`) turn a computation in one metric into a computation in another: symmetric to
  diagonal, inertia or Euclidean coordinates, bilinear spaces, and Witt to canonical coordinates.

### Linear maps between spaces

An outermorphism extends a linear map to blades by `f(a ∧ b) = f(a) ∧ f(b)`. Use it for maps between two
spaces, and for maps that are not similitudes, such as projections and stretches.

```typescript
import { MapFit, Pga, ProjectiveMap, SpaceOutermorphism } from "@nuga/core";

const spacetime = Space.fromSignature(3, 1);
const flatten = SpaceOutermorphism.fromMatrix(spacetime, [[1, 0, 0, 1], [0, 2, 0, 0], [0, 0, 1, 1]], e3);
flatten.map([1, 2, 3, 4]);                                     // → [5, 4, 7]
flatten.map(spacetime.subspace([[1, 0], [0, 1], [0, 1], [0, 0]]));       // the image of a plane
flatten.rank;                                                  // → 3
flatten.kernel();                                              // the line of (1, 0, 1, -1)
flatten.adjoint();                                             // f(x)·y = x·f̄(y) for the metrics of both spaces
SpaceOutermorphism.hyperplaneReflection(spacetime, [1, 1, 0, 0]).determinant();    // → -1
```

```rust
use nuga::outermorphisms::Outermorphism;

let spacetime = Space::canonical(&[1., 1., 1., -1.])?;
let f = Outermorphism::from_matrix(&spacetime, &Mat::from_row_slice(3, 4, &[1., 0., 0., 1., 0., 2., 0., 0., 0., 0., 1., 1.]), Some(&e3))?;
f.map_vector(&vec(&[1., 2., 3., 4.]))?;                        // → [5, 4, 7]
f.map(&spacetime.subspace(&Mat::from_row_slice(4, 2, &[1., 0., 0., 1., 0., 1., 0., 0.]), 1.0, false)?)?;    // the image of a plane
f.rank();                                                      // → 3
f.kernel()?;                                                   // the line of (1, 0, 1, -1)
f.adjoint()?;                                                  // f(x)·y = x·f̄(y) for the metrics of both spaces
Outermorphism::hyperplane_reflection(&spacetime, &[1., 1., 0., 0.], None)?.determinant()?;    // → -1
```

A map has the decompositions of its matrix, for the metrics of its spaces, and tests for its kind:

```typescript
const sheet = SpaceOutermorphism.fromMatrix(Space.euclidean(2), [[1.2, 0.5], [0, 0.9]]);      // the deformation of a sheet
sheet.singularValueDecomposition().singularValues;             // → [1.3709, 0.7878]
sheet.determinant();                                           // → 1.08
const { isometry, stretch } = sheet.polarDecomposition();      // first the stretch, then the isometry
isometry.toSimilitude();                                       // a rotation by 13.39 degrees
[sheet.isAutomorphism(), sheet.isSimilitude(), isometry.isRotation()];   // → [true, false, true]
sheet.log().exp(0.5);                                          // the state after half of the time
```

```rust
let sheet = Outermorphism::from_matrix(&Space::euclidean(2)?, &Mat::from_row_slice(2, 2, &[1.2, 0.5, 0., 0.9]), None)?;
sheet.singular_value_decomposition()?.singular_values.clone(); // → [1.3709, 0.7878]
sheet.determinant()?;                                          // → 1.08
let parts = sheet.polar_decomposition()?;                      // first the stretch, then the isometry
parts.isometry.to_similitude()?;                               // a rotation by 13.39 degrees
(sheet.is_automorphism(), sheet.is_similitude(), parts.isometry.is_rotation());    // → (true, false, true)
sheet.log()?.exp(0.5)?;                                        // the state after half of the time
```

For PGA there are maps of points, lines and planes: `affine_map`, `homography` and `pinhole_camera` of
`PGaGeometricSpace` in Rust, and the factories of `ProjectiveMap` in TypeScript:

```typescript
const pga = Pga.create(3);
const camera = ProjectiveMap.pinholeCamera(pga, [[800, 0, 320], [0, 800, 240], [0, 0, 1]]);
camera.mapPoint([1, 0.5, 4]);                                  // → [520, 340]
const imageLine = camera.mapFlat(pga.line([1, 0.5, 4], [0, 1, 1]));      // the image of a line
camera.pullBackFlat(imageLine);                                // the plane through the camera and the line
```

```rust
use nuga::geometry::PGaGeometricSpace;

let pga = PGaGeometricSpace::create(3)?;
let calibration = Mat::from_row_slice(3, 3, &[800., 0., 320., 0., 800., 240., 0., 0., 1.]);
let camera = pga.pinhole_camera(&calibration, None, None, None)?;
camera.map_point(&[1., 0.5, 4.])?;                             // → [520, 340]
let image_line = camera.map_flat(&pga.line(&[1., 0.5, 4.], &[0., 1., 1.], 1.0)?)?;    // the image of a line
camera.pull_back_flat(&image_line)?;                           // the plane through the camera and the line
```

Maps can be found from measured data. Here a camera is found from the corners and the face centres of a
cube, seen with whole pixels (simulated data). One corner has a wrong match, which the robust loss
almost ignores:

```typescript
const original = ProjectiveMap.pinholeCamera(pga, [[800, 0, 320], [0, 800, 240], [0, 0, 1]], undefined, [0.1, -0.2, 6]);
const cube = [
  ...[-1, 1].flatMap((x) => [-1, 1].flatMap((y) => [-1, 1].map((z) => [x, y, z]))),
  [1, 0, 0], [0, 1, 0], [0, 0, 1], [-1, 0, 0], [0, -1, 0], [0, 0, -1],
];
const pixels = cube.map((x) => [...original.mapPoint(x)].map(Math.round));
pixels[3] = [pixels[3][0] + 40, pixels[3][1] - 25];            // a wrong match

const found = MapFit.camera(pga, { source: cube, target: pixels }, { loss: { kind: "student" } });
found.map.cameraParameters().calibration.get(0, 0);            // → 801.1 pixels
found.map.cameraParameters().translation;                      // → [0.111, -0.190, 6.004]
found.weights[3];                                              // → 0.00025
```

```rust
use nuga::estimation::{MapFitData, MapFitOptions, ProjectiveMapFit};
use nuga::filtering::RobustLoss;

let original = pga.pinhole_camera(&calibration, None, Some(&[0.1, -0.2, 6.]), None)?;
let mut cube: Vec<f64> = (0..8).flat_map(|k| [4, 2, 1].map(|bit| if k & bit == 0 { -1.0 } else { 1.0 })).collect();
cube.extend([1., 0., 0., 0., 1., 0., 0., 0., 1., -1., 0., 0., 0., -1., 0., 0., 0., -1.]);
let cube = Mat::from_column_slice(3, 14, &cube);
let mut pixels = original.map_points(&cube)?.map(f64::round);
pixels[(0, 3)] += 40.0;                                        // a wrong match
pixels[(1, 3)] -= 25.0;

let options = MapFitOptions { loss: Some(RobustLoss::student_t(4.0)?), ..Default::default() };
let found = ProjectiveMapFit::new(&pga, Some(&PGaGeometricSpace::create(2)?)).with_options(options).fit(&MapFitData::from_points(&cube, &pixels))?;
found.map.camera_parameters()?.calibration[(0, 0)];            // → 801.1 pixels
found.map.camera_parameters()?.translation;                    // → [0.111, -0.190, 6.004]
found.weights[3];                                              // → 0.00025
```

- In a space with an indefinite metric, some maps have no singular value decomposition or no polar
  decomposition. These methods then give an error. The metric of PGA is degenerate, so for an affine map
  use its linear part.
- Not every map has a real logarithm: a reflection has none.

### Bilinear forms

A bilinear form is a number `b(x, y)` that is linear in two vectors. Here the masses and the
stiffnesses of a building with three floors are two forms, and their common axes are the modes of its
vibration. The numbers are only an example, in tonnes and MN/m.

```ts
const floors = Space.euclidean(3);
const mass = BilinearForm.fromMatrix(floors, [[20, 0, 0], [0, 20, 0], [0, 0, 15]]);
const stiffness = BilinearForm.fromMatrix(floors, [[40, -20, 0], [-20, 35, -15], [0, -15, 15]]);
stiffness.quadratic([0.01, 0.02, 0.03]) / 2;                   // → 0.00275 MJ of energy
const modes = stiffness.principalAxes(mass);                   // K v = λ M v
modes.values.map((v) => Math.sqrt(1000 * v) / (2 * Math.PI));  // → [2.375, 6.099, 8.802] Hz

// Correlations that were measured one by one do not belong together. The nearest covariance matrix:
const measured = BilinearForm.fromMatrix(floors, [[1, 0.9, 0.2], [0.9, 1, 0.9], [0.2, 0.9, 1]]);
measured.signature();                                          // → [2, 1, 0]
measured.nearestPositive().matrix.toArray()[0];               // → [1.0407, 0.8377, 0.2407]
```

```rust
use nuga::BilinearForm;

let floors = Space::euclidean(3)?;
let mass = BilinearForm::from_matrix(&floors, &from_row_slice(3, 3, &[20., 0., 0., 0., 20., 0., 0., 0., 15.]))?;
let stiffness = BilinearForm::from_matrix(&floors, &from_row_slice(3, 3, &[40., -20., 0., -20., 35., -15., 0., -15., 15.]))?;
let energy = stiffness.quadratic(&Vector::from_vec(vec![0.01, 0.02, 0.03]))? / 2.0;            // → 0.00275 MJ
let modes = stiffness.principal_axes(Some(&mass))?;            // K v = λ M v
modes.values.iter().map(|v| (1000.0 * v).sqrt() / std::f64::consts::TAU);                      // → 2.375, 6.099, 8.802 Hz

let measured = BilinearForm::from_matrix(&floors, &from_row_slice(3, 3, &[1., 0.9, 0.2, 0.9, 1., 0.9, 0.2, 0.9, 1.]))?;
measured.signature();                                          // → (2, 1, 0)
measured.nearest_positive(0.0, None)?.matrix().row(0);         // → [1.0407, 0.8377, 0.2407]
```

- The values of a form do not depend on the metric, so it works in every space, including the one of PGA.
  The principal axes need a positive definite metric or second form.
- A bivector is a skew form. A symmetric form has no blade, which is why it has its own class.

## Full multivectors, symmetry operators, and rigid motions

Multivectors hold only their nonzero terms, in any metric, with rotors, versors, outermorphisms and
frames. The symmetry operators project a matrix on the class that commutes with a group and measure
the distance from it. Quaternions and dual quaternions describe rotations and rigid motions.

```typescript
import { DualQuaternion, GeometricAlgebra, Quaternion, SymmetryGroup } from "@nuga/core";

const ga = GeometricAlgebra.fromSignature(3);
ga.vector([1, 2, 0]).gp(ga.vector([0, 1, 3])).toString();      // → 2 + e01 + 3 e02 + 6 e12

const turn = Quaternion.fromAxisAngle([0, 0, 1], Math.PI / 2);
const identity = DualQuaternion.fromArray([1, 0, 0, 0, 0, 0, 0, 0]);
const half = identity.sclerp(DualQuaternion.motion([0, 0, 2], turn), 0.5);     // half of the screw motion
half.transformPositions([1, 0, 0]);                            // → [0.7071, 0.7071, 1]

const z = [[2, 0.5, 0.4], [0.4, 2, 0.5], [0.5, 0.4, 2.2]];
SymmetryGroup.named("cyclic-channel-shift", 3).rho(z);         // distance from the balanced operators, → 0.0435
```

```rust
use nuga::algebra::GeometricAlgebra;
use nuga::linalg::{DualQuaternion, Quaternion};
use nuga::symmetry::{self, groups::cyclic_channel_shift};

let ga = GeometricAlgebra::euclidean();
ga.vector(&[1., 2., 0.])?.gp(&ga.vector(&[0., 1., 3.])?)?;     // → 2 + e01 + 3 e02 + 6 e12

let turn = Quaternion::from_axis_angle([0., 0., 1.], std::f64::consts::FRAC_PI_2)?;
let half = DualQuaternion::IDENTITY.sclerp(&DualQuaternion::motion([0., 0., 2.], turn)?, 0.5)?;
half.transform_position([1., 0., 0.])?;                        // → [0.7071, 0.7071, 1]

let z = Mat::from_row_slice(3, 3, &[2., 0.5, 0.4, 0.4, 2., 0.5, 0.5, 0.4, 2.2]);
symmetry::rho(&z, &*cyclic_channel_shift(3)?)?;                // distance from the balanced operators, → 0.0435
```

## Geometric calculus and estimation

You write a function with the usual methods, and the library differentiates it. The first
derivatives are exact up to rounding, and there is no step size to choose.

| Task | Where |
|---|---|
| Differential, gradient, divergence, curl, Laplacian, adjoint and Jacobian matrix of functions of multivectors, to any order | `nuga::calculus`; `Calculus`, `MultivectorJet`, `ScalarJet` |
| Derivatives of functions of vectors, bivectors, blades and similitudes, in all five families; shortest paths between subspaces and parallel transport | `nuga::calculus::spaces`; `SpaceCalculus` |
| Curved surfaces: covariant derivatives, shape operator, curvature | `nuga::calculus::VectorManifold`; `ManifoldPoint` |
| Rates of points, lines, planes, circles, spheres and motions in PGA and CGA, and velocities of moving bodies | `nuga::geometry::calculus`; `GeometryCalculus` |
| Integrals over curves, surfaces, solids and meshes; alternating and differential forms | `nuga::calculus::integration`, `nuga::forms`; `IntegrationDomain`, `DifferentialForm` |
| Fits of flats, circles and spheres | `nuga::estimation::{fit_flat, fit_round}`; `ObjectFit` |
| Fits of motors, similarities and conformal maps | `TransformationFit` in both languages |
| Fits of linear maps, affine maps, homographies and cameras, from points and lines | `ProjectiveMapFit`, `fit_outermorphism`; `MapFit` |

```typescript
import { Calculus, MotorStates, SpaceCalculus, TransformationFit } from "@nuga/core";

Calculus.gradient((x) => x.norm(), ga.vector([1, 2, 2]));      // x / |x|, → (1/3, 2/3, 2/3)

// The velocity of a rotated point: the derivative by a bivector, here e0 ∧ e2 with the coordinates [0, 1, 0]
const halfSpin = e3.bivector([[0, 0, 0.5], [0, 0, 0], [-0.5, 0, 0]]);
SpaceCalculus.differential(e3, (b) => b.exp().mapVector([1, 2, 3]), halfSpin, [0, 1, 0]);   // → [2.1533, 0, -2.3159]

// The rigid motion that fits measured points best
const poses = MotorStates.pga(pga);
const points = [[0, 0, 0], [1, 0, 0], [0, 2, 0], [0, 0, 3]];
const measured = [[1, 0, 0], [1, 1, 0.01], [-1, 0, 0], [1, 0, 3]];
const fit = TransformationFit.pga(pga).points(points, measured);
poses.decode(fit.transformation).translation;                  // → [1.0005, 0.0011, 0.0025]
```

```rust
use nuga::calculus::{self, spaces, Variable};
use nuga::estimation::TransformationFit;
use nuga::geometry::TransformationGroup;

calculus::gradient(|y| y.norm(), &ga.vector(&[1., 2., 2.])?, &Variable::all().dimension(3))?;    // → (1/3, 2/3, 2/3)

// The velocity of a rotated point: the derivative by a bivector
let p = vec(&[1., 2., 3.]);
let spin = e3.bivector_from_outer_product(&vec(&[1., 0., 0.]), &vec(&[0., 0., 1.]))?;
let half_spin = e3.bivector_from_outer_product(&vec(&[0.5, 0., 0.]), &vec(&[0., 0., 1.]))?;
spaces::differential(|b| b.exp()?.map_vector(&p), &half_spin, &spin)?;    // → [2.1533, 0, -2.3159]

// The rigid motion that fits measured points best. The columns are points.
let points = Mat::from_column_slice(3, 4, &[0., 0., 0., 1., 0., 0., 0., 2., 0., 0., 0., 3.]);
let measured = Mat::from_column_slice(3, 4, &[1., 0., 0., 1., 1., 0.01, -1., 0., 0., 1., 0., 3.]);
let fit = TransformationFit::new(&pga, TransformationGroup::Rigid)?.points(&points, &measured, None, None)?;
pga.decode_motion(&fit.transformation)?.translation;           // → [1.0005, 0.0011, 0.0025]
```

In a function that is differentiated, numbers can be `ScalarJet` objects, so write `jets.add(a, b)`
or `a.add(b)` in TypeScript.

### Integrals and differential forms

An integration domain is an oriented curve, surface or solid. A differential form is a function that
such a domain can integrate: a force along a path, a flux through a surface, or a density in a solid.
The numbers of these examples are not measured.

```typescript
import { DifferentialForm, IntegrationDomain, MultivectorJet } from "@nuga/core";

const e = [[1, 0, 0], [0, 1, 0], [0, 0, 1]].map((v) => ga.vector(v));
const zero = ga.vector([0, 0, 0]);
const sum = MultivectorJet.combination;                        // numbers with derivatives times vectors
// Faraday's law for a ring of 10 cm, in a magnetic field along its axis that falls by 50π T/s
const rate = 50 * Math.PI;
const electric = DifferentialForm.fromComponents(ga, 1, [[[0], (x) => x.get(1).mul(-rate / 2)], [[1], (x) => x.get(0).mul(rate / 2)]]);
const disk = IntegrationDomain.fromParametrization(
  ([r, p]) => sum([r.mul(p.cos()), r.mul(p.sin())], e.slice(0, 2)), [[0, 0.1], [0, 2 * Math.PI]], { periodic: [false, true] });
electric.integrate(disk.boundary()!);                          // → 4.9348 V along the ring
electric.exteriorDerivative().integrate(disk);                 // → 4.9348, the same through the disk

// The area that a three-phase voltage sweeps in one period. A drop in phase 2 tilts its plane.
const shift = 2 * Math.PI / 3;
const period = IntegrationDomain.curve(
  (t) => sum([t.cos().mul(325), t.sub(shift).cos().mul(260), t.add(shift).cos().mul(325)], e), 0, 2 * Math.PI, true);
period.cone(zero).directedMeasure();                           // → 229899 e01 - 287374 e02 + 229899 e12

// Mass and inertia of a steel body from the triangles of its surface
const surface = IntegrationDomain.mesh(
  ga, [[0, 0, 0], [0.3, 0, 0], [0, 0.3, 0], [0, 0, 0.3]], [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]]);
const body = surface.cone(zero).moments({ density: () => 7850, signed: true });
body.mass;                                                     // → 35.325 kg
body.inertia(Space.euclidean(3)).matrix.toArray()[0];          // → [0.2384, 0.0397, 0.0397] kg m²
```

```rust
use nuga::calculus::integration::IntegrationDomain;
use nuga::calculus::{MultivectorJet, ScalarJet};
use nuga::forms::DifferentialForm;
use std::f64::consts::{PI, TAU};

let zero = ga.vector(&[0., 0., 0.])?;
let e = [ga.vector(&[1., 0., 0.])?, ga.vector(&[0., 1., 0.])?, ga.vector(&[0., 0., 1.])?];
// Faraday's law for a ring of 10 cm, in a magnetic field along its axis that falls by 50π T/s
let plane = e[..2].to_vec();
let field = plane.clone();
let electric = DifferentialForm::new(&ga, 1, move |x: &MultivectorJet| {
    MultivectorJet::combination(&[x.get(&[1]) * (-25. * PI), x.get(&[0]) * (25. * PI)], &field)
})?;
let disk = IntegrationDomain::from_parametrization(
    move |u: &[ScalarJet]| MultivectorJet::combination(&[&u[0] * &u[1].cos(), &u[0] * &u[1].sin()], &plane),
    &[(0., 0.1), (0., TAU)], &[false, true], false)?;
electric.integrate(&disk.boundary().unwrap(), 8)?;             // → 4.9348 V along the ring
electric.exterior_derivative()?.integrate(&disk, 8)?;          // → 4.9348, the same through the disk

// The area that a three-phase voltage sweeps in one period. A drop in phase 2 tilts its plane.
let axes = e.to_vec();
let period = IntegrationDomain::curve(
    move |t| MultivectorJet::combination(&[t.cos() * 325., (t - TAU / 3.).cos() * 260., (t + TAU / 3.).cos() * 325.], &axes),
    0., TAU, true)?;
period.cone(&zero)?.directed_measure(8)?;                      // → 229899 e01 - 287374 e02 + 229899 e12

// Mass and inertia of a steel body from the triangles of its surface
let points = from_row_slice(4, 3, &[0., 0., 0., 0.3, 0., 0., 0., 0.3, 0., 0., 0., 0.3]);
let surface = IntegrationDomain::mesh(&ga, &points, &[[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]])?;
let body = surface.cone(&zero)?.moments(Some(&|_: &_| Ok(7850.)), true, 8)?;
body.mass;                                                     // → 35.325 kg
body.inertia(&Space::euclidean(3)?, None)?.matrix().row(0);    // → [0.2384, 0.0397, 0.0397] kg m²
```

- A fixed order has no error estimate. Use the adaptive integrals for functions with peaks or corners.
- The test for a closed form looks at some points and is not a proof.
- The number of components grows as 2ⁿ, so the forms are for small dimensions.

## Kalman filters

The filters estimate moving objects from measurements with errors. The uncertainty of a motor is a
covariance of bivectors, so every estimate is again a motor. Covariances are stored as square roots.

| State | Use |
|---|---|
| Vector with linear functions; exact measurements and an unknown start are allowed | `LinearKalmanFilter` |
| Rotation, rigid motion or similarity, from points, directions, lines, planes, spheres or poses | Rust `KalmanFilter` with `MotorStates`, TypeScript `MotorFilter` |
| Rotation, velocity, position, landmarks and sensor errors of a body with an inertial sensor | `InertialFilter` |
| Subspace that turns | Rust `KalmanFilter` with `SubspaceMotionStates`, TypeScript `SubspaceMotionFilter` |
| Circle or sphere | Rust `KalmanFilter` with `RoundStates`, TypeScript `RoundFilter` |
| Large linear system with a symmetry | `SymmetricKalmanFilter` |
| Sequences, harmonics and frequency of a polyphase signal | `PolyphaseTracker` |
| System that is constant in a turning frame, such as a salient machine | `RotatingFrameFilter` |
| Your own state and functions | `KalmanFilter` |

```typescript
import { MotorFilter } from "@nuga/core";

// Deviations at the start: length 1, angles 0.7. The gate ignores outliers.
const f = new MotorFilter(poses, poses.encode(null, [0, 0, 0]), poses.covariance(1, 0.7), { gate: 0.999, history: true });
const marks = [[4, 0, 0], [0, 5, 0], [0, 0, 3], [-3, 2, 1]];   // known points of the world
f.updatePoints(marks, marks.map(([x, y, z]) => [x - 1, y, z]), 0.01, "body");    // where the body sees them
f.predictVelocity(poses.change([0.5, 0, 0], [0, 0, 0.3]), 1, poses.covariance(0.02, 0.02));
const result = f.updatePoints([marks[0]], [[2.4, -0.8, 0]], 0.01, "body");
result.isAccepted;                                             // → true
f.pose.translation;                                            // → [1.4829, 0.0694, 0.0002]
f.smooth();                                                    // the path, given all measurements
```

```rust
use nuga::filtering::*;

let poses = MotorStates::rigid(&pga)?;                         // deviations at the start: length 1, angles 0.7
let start = Gaussian::new(poses.clone(), pga.translation(&[0., 0., 0.])?, poses.covariance(1.0, 0.7, 0.0)?)?;
let mut f = KalmanFilter::new(start);
let seen = MotorMeasurements::new(&poses);
let marks = Mat::from_column_slice(3, 4, &[4., 0., 0., 0., 5., 0., 0., 0., 3., -3., 2., 1.]);    // known points of the world
let shifted = Mat::from_fn(3, 4, |i, j| marks[(i, j)] - if i == 0 { 1.0 } else { 0.0 });         // where the body sees them
f.update(&seen.points(&marks, &shifted, 0.01, Frame::Body)?)?;
f.predict_velocity(&poses.change_3d([0.5, 0., 0.], [0., 0., 0.3])?, 1.0, poses.covariance(0.02, 0.02, 0.0)?, Frame::Body)?;
let first = marks.columns(0, 1).into_owned();
let next = seen.points(&first, &Mat::from_column_slice(3, 1, &[2.4, -0.8, 0.]), 0.01, Frame::Body)?;
f.update_with(&next, UpdateMode::Iterated, Some(0.999))?.is_accepted;     // → true; an outlier is ignored
pga.decode_motion(f.estimate().mean())?.translation;           // → [1.4829, 0.0694, 0.0002]
f.smooth()?;                                                   // the path, given all measurements
```

`FilterStep` computes the steady state of a linear filter. In Rust, `simulate` tests whether the
errors of a filter have the covariance that it estimates; both languages have the consistency test
(`check_consistency`, `Filtering.checkConsistency`).

### Wrong measurements and unknown noise

New in 0.11.0. Two sensors measure the same constant value 5, and one of the 16 values is wrong. The
robust loss gives it a small weight, and the noise estimate takes the place of a noise covariance
that you do not know:

```typescript
import { Covariance, fitNoise, LinearKalmanFilter, NoiseEstimate } from "@nuga/core";

const values = [[5.1, 4.9], [5.0, 5.1], [4.9, 5.0], [5.1, 9.0], [5.0, 4.9], [4.9, 5.1], [5.1, 5.0], [5.0, 4.9]];
const noise = new NoiseEstimate(2, 1, { structure: "scale" }); // first guess: variance 1
const run = () => {
  const f = new LinearKalmanFilter([0], Covariance.unknown(1));
  for (const row of values) f.update(row, [[1], [1]], noise, { kind: "student", groupSize: 1 });   // a weight for each sensor
  return f;
};
fitNoise(run, [noise]);                                        // the most likely noise for recorded data
Math.sqrt(noise.matrix.get(0, 0));                             // → 0.1012
run().mean;                                                    // → [5.0029], not 5.25
```

```rust
let values = [[5.1, 4.9], [5.0, 5.1], [4.9, 5.0], [5.1, 9.0], [5.0, 4.9], [4.9, 5.1], [5.1, 5.0], [5.0, 4.9]];
let both = Mat::from_element(2, 1, 1.0);                       // both sensors show the state
let noise = NoiseEstimate::with_structure(2, 1.0, NoiseStructure::Scale)?;        // first guess: variance 1
let run = || {
    let mut f = LinearKalmanFilter::new(&[0.0], Covariance::unknown_all(1))?;
    for row in &values {
        f.update(row, &both, &noise, RobustLoss::student_t(4.0)?.for_each(1))?;   // a weight for each sensor
    }
    Ok::<_, nuga::NugaError>(f)
};
fit_noise(run, &[&noise])?;                                    // the most likely noise for recorded data
noise.matrix()[(0, 0)].sqrt();                                 // → 0.1012
run()?.mean()[0];                                              // → 5.0029, not 5.25
```

- With Student's t distribution, the noise is the scale matrix of the errors, not their covariance.
  Huber's loss has only one best state for a linear model.
- A first guess of the noise that is much too small needs many measurements to grow. Start with a
  value that is too large.
- `SymmetricKalmanFilter` and `RotatingFrameFilter` still need a noise that is known.

## Symmetric systems and signals

If a system does not change when its channels change places, its filters, covariances and stability
tests split into small independent parts, the modes of the symmetry group.

| Task | Use |
|---|---|
| Modes of any group, with type and multiplicity | `ModeDecomposition` |
| Filter and steady state with one small problem for each mode | `SymmetricKalmanFilter`; Rust `symmetric_steady_state`, TypeScript `Filtering.symmetricSteadyState` |
| Does a covariance have a symmetry? A better estimate from few samples | Rust `symmetry_shares`, `symmetry_test`, `estimate_symmetric_covariance` |
| Axes, plane and direction of an ellipse with errors | Rust `UncertainEllipse`, TypeScript `uncertainEllipse` |
| Wiener filters, and the frequency response of a Kalman filter | `SteadyResponse`; Rust `wiener_filter`, TypeScript `Filtering.scalarWienerFilter` |
| Passivity and the safe unbalance, without a grid of frequencies | `StateSpaceModel`, `StabilityMargin` |
| Errors of a pose that the symmetry of the markers makes independent | Rust `PoseSymmetry`, TypeScript `poseSymmetry` of `MotorStates` |
| Best linear part of a function, with its distortion | Rust `Gaussian::best_linear_part` |

Phase a of a three-phase supply falls to 40% at 0.1 s:

```typescript
import { PolyphaseTracker, StabilityMargin } from "@nuga/core";

const volts = Array.from({ length: 400 }, (_, k) => [0, 1, 2].map((p) =>
  (p === 0 && k >= 200 ? 0.4 : 1) * Math.cos(2 * Math.PI * (50 * k / 2000 - p / 3))));
const tracker = new PolyphaseTracker(2000, 50, 3, 0.0025, { amplitudeNoise: 1, history: true });
tracker.track(volts);                                          // after each sample
tracker.smooth()[300].amplitudes;                              // zero, negative, positive sequence: → 0.2, 0.2, 0.8

new StabilityMargin([[-1, 20], [0, -1]], false).margin;        // → 0.0499, but the eigenvalues are at -1
```

```rust
use nuga::symmetry::StabilityMargin;

let volts = Mat::from_fn(400, 3, |k, p| {
    let size = if p == 0 && k >= 200 { 0.4 } else { 1.0 };
    size * (2.0 * std::f64::consts::PI * (50.0 * k as f64 / 2000.0 - p as f64 / 3.0)).cos()
});
let mut tracker = PolyphaseTracker::new(PolyphaseModel::new(2000.0, &[50.0], 3, 0.0025, 1.0)?)?;
tracker.track(&volts, None)?;                                  // after each sample
tracker.smooth()?[300].amplitudes();                           // zero, negative, positive sequence: → 0.2, 0.2, 0.8

StabilityMargin::new(&Mat::from_row_slice(2, 2, &[-1., 20., 0., -1.]), false)?.margin();         // → 0.0499
```

**Vector-valued signals.** `nuga::signals` (`Signals` and `PolarDecomposition` in TypeScript) works
on whole signals:

- polar scale-rotations `|x| X^{-1/2} v X^{1/2}` for thousands of samples in one call;
- the vector-valued (VV) convolution of Dalal and Sandoval, direct or by FFT (`n²` scalar
  convolutions);
- the general matrix-sequence convolution;
- planar spectra in canonical or invariant planes, the DFT and its inverse, and the sandwich
  transform.

```ts
const y = Signals.scaleRotateBatch(x, h0, 3);                   // |x_k| R_{x_k}(h0) for all samples
const { y: out, method } = Signals.vvConvolve(x, h, 3, dt);     // FFT for long signals
const spec = Signals.planarSpectraDft(x, 4, dt);                // canonical planes e12, e34
```

## Working in Rust and TypeScript

### TypeScript in the browser

```ts
const rot = e3.rotation(e3.subspace([[1, 0], [0, 1], [0, 0]]), Math.PI / 2);
rot.mapVector([1, 0, 0]);                                      // Float64Array [0, 1, 0]
rot.mapVectors(packedXYZ);                                     // N points in one call
mesh.matrix.fromArray(rot.isometryMatrix().toHomogeneous4());  // hand to Three.js
```

`cga.mapPoints(versor, points)` applies a conformal map to a packed batch of Euclidean points. The
website's guide (`site/index.html`) has live, editable examples of every part of the API. To view
it, see step B of [Installation](#installation) for your operating system (run `tools/build_site.sh`
first if you changed the code).

### Rust quick start program

[`crates/nuga/examples/quickstart.rs`](crates/nuga/examples/quickstart.rs) is a complete program:

```bash
cargo run --release -p nuga --example quickstart
```

### Single-file HTML pages (no server)

`standalone/` turns your own HTML + TypeScript into **one** `.html` file containing NuGA, its
WebAssembly binary and any library you import (D3, Three.js…). It opens by double-click, offline, in
any modern browser; send it to anyone. After the one-time step A above:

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

Other libraries: `npm install <name>` in `standalone/`, then `import` it. `npm run check`
type-checks your code. Details: [`standalone/README.md`](standalone/README.md).

### Updating the port after a change in NuGApy

```bash
./port.sh --src "/path/to/NuGApy"       # the path is remembered; next time just ./port.sh
```

What it does, in order:

1. Hashes every Python module and compares with `port-manifest.json` (the state of the last
   successful port).
2. For each changed, new or deleted module, writes a task file with the diff and the Rust files that
   carry it
   (mapping in `PORT_MAP.toml`).
3. Runs Claude Code headless on those tasks, following `PORTING_GUIDE.md`.
4. Regenerates the equivalence fixtures by running your Python code (`tools/gen_fixtures.py` and
   `tools/gen_signal_fixtures.py`).
5. Runs the Rust tests. If anything fails, feeds the failures back to Claude Code and tries again (4
   attempts).
6. Builds the WebAssembly package and the TypeScript API, and runs the JavaScript tests (which
   replay the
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
`tools/gen_fixtures.py` (and a matching entry in `crates/nuga/src/harness.rs`, which the AI step can
do for you) so that it is checked too.

## Conventions

| | NuGA-Rust |
|---|---|
| Indices in code | from 0 |
| Basis names in text | from 0: `e01`; the canonical planes of the signals are named from 1: e12, e34 |
| Vectors | Rust: `nuga::Vector`, and a list of points is a `Mat` with one point per column. TypeScript: arrays, and a list of points is an array of points or a packed array |
| Frames of blades, reflection normals | columns of a matrix |
| Signals | T × n: rows are time samples, columns are channels |
| Composition | the right factor acts first |
| Outer product of blades | Rust `a.ga_op(&b)`, TypeScript `a.op(b)` |

**Sign of quaternions.** The quaternion types store the rotation by θ about the unit axis n as
`(cos θ/2, −sin θ/2 · n)`, the components of the rotor. This is the conjugate of the convention of
most graphics libraries. The Rust geometry methods, such as `euclidean_rotation_from_quaternion_3d`,
read a plain `[w, x, y, z]` array with `+ sin θ/2 · n`, the common convention. `From` and `Into`
convert between the two types, and in TypeScript `conjugate()` gives the other convention, which
Three.js uses. The real part of a dual quaternion motion has `+ sin θ/2 · n`, the usual convention
for rigid motions.

## Tests and validations

Run the tests of the Rust crate, and of the TypeScript package:

```bash
cargo test --release -p nuga --features harness
cd packages/nuga && npm install && npm test
```

- `fixtures/equivalence.json` (2,456 cases) and `fixtures/signals.json` hold results of NuGApy for
  random inputs. The Rust tests, the JavaScript tests and the equivalence page of the website all
  replay them.
- One more fixture file for each newer module (189 cases) covers calculus, estimation and filters.
- `fixtures/reference-values.json` holds the reference values of NuGA.NET.

`tools/gen_fixtures.py`, `tools/gen_signal_fixtures.py` and `tools/reference/` generate the fixtures
from NuGApy. The accuracy validations of the algorithms themselves are in NuGApy and NuGA.NET.

## Documentation

| Document | Contents |
|---|---|
| [User-guide website](site/index.html) | Live examples, demos, the API of the TypeScript package, equivalence check and benchmarks; view it with step B of [Installation](#installation) |
| [Single-file pages](standalone/README.md) | How to pack a page and NuGA into one HTML file |
| [Porting guide](PORTING_GUIDE.md) | Rules of the port, and deliberate numerical deviations |
| [Port map](PORT_MAP.toml) | Which Rust file carries which Python module |
| [NuGApy Math Guide](https://github.com/ga-explorer/NuGApy/blob/main/docs/NuGApy_Math_Guide.pdf) | The mathematics and the algorithms, which are the same in this port |

## Repository layout

```text
NuGA-Rust/
├─ crates/
│  ├─ nuga/src/       Rust library (mirrors the Python package layout)
│  ├─ nuga/tests/     Rust tests, including the Python-equivalence and C# reference tests
│  ├─ nuga/examples/  quickstart and benchmark programs
│  └─ nuga-wasm/      wasm-bindgen layer (JS names in camelCase)
├─ packages/nuga/     TypeScript wrapper, built JS in dist/, WebAssembly in wasm/
├─ fixtures/          equivalence.json, signals.json and one file for each newer module (from Python),
│                     reference-values.json (from NuGA.NET) and the latest Rust report
├─ bench/             benchmark spec and recorded results
├─ site/              user-guide website (static files)
├─ standalone/        builder of single-file HTML pages
├─ tools/             setup, fixtures, benchmarks, status, site build; tools/reference/ makes the
│                     fixtures of the newer modules
├─ port.sh            update pipeline
├─ PORT_MAP.toml
└─ PORTING_GUIDE.md
```

## Background and related work

The approach is a development of Chapter 5 of Daniel Fontijne's 2007 PhD thesis *Efficient
Implementation of Geometric Algebra*
([pure.uva.nl](https://pure.uva.nl/ws/files/4375498/52687_fontijne.pdf)): the multiplicative,
factorised representation of blades and versors, with `O(n²)` storage and `O(n³)` operations. NuGA
extends it to arbitrary metrics, including degenerate ones, through the isometry group: bivector
exponentials and principal logarithms take the place of versor simplification.

The only other roughly similar implementations are [TbGAL](https://github.com/Prograf-UFF/TbGAL) and
[GeometricAlgebra.jl](https://github.com/velexi-research/GeometricAlgebra.jl). The NuGApy README
[compares all of them in detail](https://github.com/ga-explorer/NuGApy#comparison-with-related-multiplicative-implementations).

## Citation

If you use NuGA-Rust in academic or scientific work, please cite the Zenodo archive of NuGApy,
https://doi.org/10.5281/zenodo.25012349:

> Ahmad Hosny Eid. (2026). *NuGApy: Numerical geometric algebra for Python — over real quadratic spaces of any signature* (v0.15.0). Zenodo. https://doi.org/10.5281/zenodo.25012349

```bibtex
@software{nugapy_25012349,
  author       = {Hosny Eid, Ahmad},
  title        = {NuGApy: Numerical geometric algebra for Python — over real quadratic spaces of any signature},
  year         = {2026},
  publisher    = {Zenodo},
  version      = {v0.15.0},
  doi          = {10.5281/zenodo.25012349},
  url          = {https://doi.org/10.5281/zenodo.25012349}
}
```

## License

Released under the [MIT License](LICENSE). Copyright (c) 2026 Ahmad Hosny Eid.
