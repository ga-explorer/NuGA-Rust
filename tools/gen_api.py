#!/usr/bin/env python3
"""Extract the public TypeScript API (signatures + doc comments) for the website's API page."""
import json, re, sys
src = "\n".join(open(p).read() for p in sys.argv[1:-1])
out, cls = [], None
lines = src.splitlines()
doc = None
i = 0
while i < len(lines):
    s = lines[i].strip()
    if s.startswith("/**"):
        buf = [s]
        while not lines[i].strip().endswith("*/"):
            i += 1; buf.append(lines[i].strip())
        text = " ".join(re.sub(r"^/?\*+/?", "", b).strip() for b in buf).replace("*/", "").strip()
        doc = None if "@internal" in text else text
        i += 1; continue
    m = re.match(r"export (?:abstract )?class (\w+)", s) or re.match(r"export const (\w+) = \{$", s)
    if m:
        cls = {"kind": "class", "name": m.group(1), "doc": doc or "", "members": []}; out.append(cls); doc = None
    elif re.match(r"export (function|type|interface) ", s):
        sig = s.rstrip("{").strip()
        out.append({"kind": "top", "name": re.findall(r"(?:function|type|interface) (\w+)", s)[0], "sig": sig, "doc": doc or ""}); doc = None
        if s.startswith("export interface"):
            body = []
            while not lines[i].startswith("}"):
                i += 1; body.append(lines[i])
            out[-1]["sig"] += "\n" + "\n".join(body)
    elif cls and re.match(r"^  (static |get )?[a-zA-Z]\w*\(.*\).*\{$", lines[i]) and "protected" not in s and "private" not in s and not (doc is None and "handle: T" in s):
        if doc is not False:
            cls["members"].append({"sig": s.rstrip("{").strip(), "doc": doc or ""})
        doc = None
    elif s and not s.startswith("//") and not s.startswith("@"):
        if not s.startswith("*"): doc = None if not s.startswith("/**") else doc
    if lines[i].startswith("}"): cls = None
    i += 1
json.dump(out, open(sys.argv[-1], "w"), indent=1)
print(f"{sum(len(c.get('members', [])) for c in out)} members, {len(out)} top-level entries")
