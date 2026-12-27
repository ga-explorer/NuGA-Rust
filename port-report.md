# Port report (2026-12-27)

**Result:** OK: Rust crate, WASM package and TypeScript API follow NuGApy 0.13.0.

Python source: NuGApy 0.13.0

## Equivalence (Rust vs Python)

- fixtures of `equivalence.json`: 2456, passed: 2456
- signal fixtures (`signals.json`): 312, passed: 312
- cases of the calculus, estimation, filtering and mode modules: 189, passed: 189
- robust updates, noise estimation and linear maps: values that NuGA.NET, NuGApy and Rust share (`reference-values.json`), passed

## Steps

- The linear maps between spaces, their decompositions, the projective maps and the fits were ported by hand from NuGApy 0.12.0 and 0.13.0.
- Regenerated the equivalence fixtures from Python.
- Ran the Rust tests, built the WebAssembly package and the TypeScript API, and ran the 67 JavaScript tests.
- Built the user-guide website and recorded the new baseline.
