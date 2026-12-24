# Port report (2026-12-24 10:09)

**Result:** OK: Rust crate, WASM package and TypeScript API are in sync and pass all equivalence checks.

Python source: `../nugapy/src`

## Module status

```
       unchanged: 74 modules
Rust port is up to date with the Python sources.
```

## Equivalence (Rust vs Python)

- cases: 2456, passed: 2456
- median relative error: 2.85e-16, max: 2.81e-08

## Steps

- 10:04:36 Checking toolchain
- 10:04:36 Comparing Python sources with the last port
- 10:04:37 Python changed in 3 module(s); --no-ai given, so Rust is not updated (tasks in .port-work/tasks)
- 10:04:37 Regenerating equivalence fixtures from Python
- 10:04:41 Rust tests, attempt 1
- 10:06:15 Building WebAssembly package
- 10:09:39 Building TypeScript API and running JS tests
- 10:09:43 Building the user-guide website
- 10:09:44 Recording the new baseline

Full logs: `.port-work/logs/20261224-100436`
