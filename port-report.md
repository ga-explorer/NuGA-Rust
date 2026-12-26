# Port report (2026-12-26)

**Result:** OK: Rust crate, WASM package and TypeScript API follow NuGApy 0.11.0.

Python source: NuGApy 0.11.0

## Equivalence (Rust vs Python)

- fixtures of `equivalence.json`: 2456, passed: 2456
- signal fixtures (`signals.json`): 312, passed: 312
- cases of the new modules (calculus, estimation, filtering, modes): 189, passed: 189
- robust updates and noise estimation: 1 file of values that NuGA.NET, NuGApy and Rust share (`reference-values.json`), passed

## Steps

- The calculus, estimation, filtering and mode modules were ported by hand from NuGApy 0.11.0.
- Regenerated the equivalence fixtures from Python.
- Ran the Rust tests, built the WebAssembly package and the TypeScript API, and ran the 58 JavaScript tests.
- Built the user-guide website and recorded the new baseline.
