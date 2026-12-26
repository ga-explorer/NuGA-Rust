"""Writing of the reference results that the tests of the Rust, Julia and MATLAB versions share.

Each generator gen_<name>.py writes <name>.json to the folder NUGA_JSON_OUT. The Rust tests read it from fixtures/, the MATLAB tests as tests/data_<name>.json,
and to_toml.py converts it for the Julia tests.
"""
import json
import os
import pathlib

import numpy as np

OUT = {
    "json": pathlib.Path(os.environ.get("NUGA_JSON_OUT", ".")),
}


def plain(x):
    """Numbers, strings, lists and dictionaries only. Matrices become lists of rows; complex numbers become [re, im]."""
    if isinstance(x, dict):
        return {k: plain(v) for k, v in x.items()}
    if isinstance(x, (bool, np.bool_)):
        return bool(x)
    if isinstance(x, (int, np.integer)):
        return int(x)
    if isinstance(x, (float, np.floating)):
        return float(x)
    if isinstance(x, (complex, np.complexfloating)):
        return [float(x.real), float(x.imag)]
    if isinstance(x, np.ndarray):
        return [plain(v) for v in x]
    if isinstance(x, (list, tuple)):
        return [plain(v) for v in x]
    return x


def write(name, cases):
    """One JSON file with a list of cases ``{"name", "in", "out"}``."""
    path = OUT["json"] / f"{name}.json"
    path.write_text(json.dumps([plain(c) for c in cases], separators=(",", ":")).replace('},{"name"', '},\n{"name"') + "\n")
    print(path, len(cases), path.stat().st_size)
