# Port report (2026-12-28)

**Result:** OK: Rust crate, WASM package and TypeScript API follow NuGApy 0.15.0.

Python source: NuGApy 0.15.0

## Equivalence (Rust vs Python)

- fixtures of `equivalence.json`: 2456, passed: 2456
- signal fixtures (`signals.json`): 312, passed: 312
- cases of the calculus, estimation, filtering and mode modules: 189, passed: 189
- robust updates, noise estimation, linear maps, integrals and forms: values that NuGA.NET, NuGApy and Rust share (`reference-values.json`), passed

## Steps

- The linear maps between spaces, their decompositions, the projective maps and the fits were ported by hand from NuGApy 0.12.0 to 0.14.0, with the bilinear forms of 0.14.0. The nested derivatives, integrals, and alternating and differential forms of 0.15.0 were ported by hand too.
- Regenerated the equivalence fixtures from Python.
- Ran the Rust tests, built the WebAssembly package and the TypeScript API, and ran the 75 JavaScript tests.
- Built the user-guide website and recorded the new baseline.
