#!/usr/bin/env python3
"""core-64 (R992): charge audit at the minimiser of the finite census floors above 1.7 that
core-32 recorded without one (c57, c59, c63, c77, c79, c90), as core-39 did for c58, c76, c94, c95.

Usage: python scripts/core64_audit.py <repo root> <out.json>. opus-5.5-high, 2026-12-17.
"""
import glob
import json
import sys
from pathlib import Path

sys.path.insert(0, sys.argv[1] + "/src")
from strings4d import core_sixtyfour as m64  # noqa: E402
from strings4d import core_thirtynine as c39  # noqa: E402
from strings4d import core_thirtytwo as m  # noqa: E402

L = Path("/home/ubuntu/work/4d-strings/local")
KEYS = ["c57|2/4/1|direct", "c59|3/2/2|direct", "c63|2/1/1|conj", "c77|2/4/6|direct",
        "c79|3/7/11|conj", "c90|5/0/8|conj"]
S = {}
for f in glob.glob(str(L / "core32/floors*.json")):
    for k, v in json.load(open(f)).items():
        if k in KEYS and "3" in v and v["3"].get("S"):
            S[k] = v["3"]["S"]
out = {}
for key in KEYS:
    lab, emb, rd = key.split("|")
    path = L / "core32/points" / f"{lab}.json"
    k = int(emb.split("/")[2])
    (a, b), i3, al, il = m.embeddings(path)[k]
    au = c39.reading_audit(path, a, b, al, i3, il, rd, S[key])
    au["core64"] = m64.audit_net(au["net"])
    out[key] = au
    Path(sys.argv[2]).write_text(json.dumps(out, indent=1, default=str))
    print(key, au["k"], au["attained"], au["quantised"], au["core64"]["index"],
          len(au["core64"]["chiral_fractional"]), flush=True)
