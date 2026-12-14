#!/usr/bin/env python3
"""Compare the NuGApy Python sources with the state recorded at the last successful port.

Usage:
  port_status.py --src <nugapy/src/nuga> [--json] [--write-tasks DIR] [--commit]

* Hashes every module listed in PORT_MAP.toml.
* Compares with port-manifest.json (hashes + a snapshot copy of each module in .port-snapshot/).
* Reports: changed, new (unmapped), removed, pending (not yet ported) modules.
* --write-tasks writes one Markdown task per module that needs Rust work (diff + targets).
* --commit records the current hashes and snapshot as the new baseline.
"""
from __future__ import annotations

import argparse
import difflib
import fnmatch
import hashlib
import json
import shutil
import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
MAP = ROOT / "PORT_MAP.toml"
MANIFEST = ROOT / "port-manifest.json"
SNAPSHOT = ROOT / ".port-snapshot"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_map():
    with MAP.open("rb") as fh:
        data = tomllib.load(fh)
    return data.get("modules", {}), data.get("ignore", {}).get("globs", [])


def scan(src: Path, ignore):
    out = {}
    for p in sorted(src.rglob("*.py")):
        rel = p.relative_to(src).as_posix()
        if "__pycache__" in rel:
            continue
        out[rel] = p
    ignored = {r for r in out if any(fnmatch.fnmatch(r, g) for g in ignore)}
    return out, ignored


def status(src: Path):
    modules, ignore = load_map()
    files, ignored = scan(src, ignore)
    manifest = json.loads(MANIFEST.read_text()) if MANIFEST.exists() else {"modules": {}}
    old = manifest.get("modules", {})
    rep = {"changed": [], "new": [], "removed": [], "pending": [], "unchanged": [],
           "ignored_changed": [], "src": str(src)}
    for rel, path in files.items():
        h = sha(path)
        if rel in ignored:
            if old.get(rel) and old[rel] != h:
                rep["ignored_changed"].append(rel)
            continue
        entry = modules.get(rel)
        if entry is None:
            rep["new"].append(rel)
            continue
        if entry.get("status") == "pending":
            rep["pending"].append(rel)
        elif entry.get("status") == "skip":
            continue
        elif rel not in old:
            rep["changed"].append(rel)  # never recorded: treat as changed
        elif old[rel] != h:
            rep["changed"].append(rel)
        else:
            rep["unchanged"].append(rel)
    for rel in old:
        if rel not in files:
            rep["removed"].append(rel)
    rep["needs_work"] = bool(rep["changed"] or rep["new"] or rep["removed"])
    return rep, modules, files


def unified(rel: str, path: Path) -> str:
    snap = SNAPSHOT / rel
    before = snap.read_text().splitlines(keepends=True) if snap.exists() else []
    after = path.read_text().splitlines(keepends=True)
    return "".join(difflib.unified_diff(before, after, f"a/{rel}", f"b/{rel}", n=5))


def write_tasks(rep, modules, files, outdir: Path):
    outdir.mkdir(parents=True, exist_ok=True)
    for old in outdir.glob("*.md"):
        old.unlink()
    tasks = []
    for kind in ("changed", "new", "removed"):
        for rel in rep[kind]:
            entry = modules.get(rel, {})
            targets = entry.get("rust", [])
            name = rel.replace("/", "__").replace(".py", "") + ".md"
            body = [f"# Port task: `{rel}` ({kind})", ""]
            if kind == "changed":
                body += ["The Python module changed since the last successful port.",
                         "Update the Rust code so it matches the new Python behaviour exactly.", "",
                         "Rust files that carry this module:", *[f"- `{t}`" for t in targets], "",
                         f"Full current Python source: `{files[rel]}`", "",
                         "## Diff since last port", "", "```diff", unified(rel, files[rel]) or "(no snapshot: compare the whole module with the Rust files)", "```"]
            elif kind == "new":
                body += ["This Python module is new (not in PORT_MAP.toml).",
                         "Port it into a new Rust module under `crates/nuga/src/`, wire it into `lib.rs`,",
                         "expose it in `crates/nuga-wasm/src/lib.rs` and `packages/nuga/src/index.ts` if it is",
                         "public API, and add an entry for it to `PORT_MAP.toml` with status = \"ported\".", "",
                         f"Python source: `{files[rel]}`"]
            else:
                body += ["This Python module was deleted. Remove or adapt the Rust code that carried it:",
                         *[f"- `{t}`" for t in targets], "",
                         "and drop its entry from PORT_MAP.toml."]
            (outdir / name).write_text("\n".join(body) + "\n")
            tasks.append(str(outdir / name))
    return tasks


def commit(src: Path):
    modules, ignore = load_map()
    files, _ = scan(src, ignore)
    if SNAPSHOT.exists():
        shutil.rmtree(SNAPSHOT)
    hashes = {}
    for rel, path in files.items():
        hashes[rel] = sha(path)
        dst = SNAPSHOT / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(path, dst)
    MANIFEST.write_text(json.dumps({"src": str(src), "modules": hashes}, indent=1, sort_keys=True) + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", required=True, type=Path, help="path to the nuga package (…/src/nuga)")
    ap.add_argument("--json", action="store_true")
    ap.add_argument("--write-tasks", type=Path)
    ap.add_argument("--commit", action="store_true")
    a = ap.parse_args()
    src = a.src.resolve()
    if not (src / "__init__.py").exists():
        sys.exit(f"error: {src} does not look like the nuga package (no __init__.py)")
    if a.commit:
        commit(src)
        print(f"Recorded baseline for {src}")
        return
    rep, modules, files = status(src)
    if a.write_tasks:
        rep["tasks"] = write_tasks(rep, modules, files, a.write_tasks)
    if a.json:
        print(json.dumps(rep, indent=1))
    else:
        for k in ("changed", "new", "removed", "pending", "ignored_changed"):
            if rep[k]:
                print(f"{k:>16}: " + ", ".join(rep[k]))
        print(f"{'unchanged':>16}: {len(rep['unchanged'])} modules")
        print("Rust update needed." if rep["needs_work"] else "Rust port is up to date with the Python sources.")


if __name__ == "__main__":
    main()
