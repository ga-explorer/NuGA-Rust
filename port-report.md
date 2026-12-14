# Port report (2026-12-14 00:21)

**Result:** OK: Rust crate, WASM package and TypeScript API are in sync and pass all equivalence checks.

Python source: `/home/user/work/nugapy/src`

## Module status

```
       unchanged: 47 modules
Rust port is up to date with the Python sources.
```

## Equivalence (Rust vs Python)

- cases: 2325, passed: 2325
- median relative error: 2.78e-16, max: 2.81e-08

## Steps

- 00:21:01 Checking toolchain
- 00:21:01 Comparing Python sources with the last port
- 00:21:02 Regenerating equivalence fixtures from Python
- 00:21:03 Rust tests, attempt 1
- 00:21:15 Building WebAssembly package
- 00:21:15 Building TypeScript API and running JS tests
- 00:21:16 Building the user-guide website
- 00:21:16 Recording the new baseline

Full logs: `/home/user/work/nuga-rs/.port-work/logs/20261214-002101`
