#!/usr/bin/env python3
"""core-64 (R993-R995): core-57 models re-read with ANY hypercharge (hidden groups free to break).

Usage: python scripts/core64_c57.py <repo root> <out.json> [max_nodes] [seconds per search]
For the 138 6A models (tests/data/core57_scan.json) and the 16 SU(5) near misses
(tests/data/core57_energy.json 'fam3'): core_sixtyfour.general_floor (three-family floor of k_Y
over every level-1 placement class, no k_Y cap) and, for the near misses, the flipped SU(5)
search (their general floor is the unbroken SU(5) 5/3 of R924, checked on the first three).
opus-5.5-high, 2026-12-17.
"""
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, sys.argv[1] + "/src")
from strings4d import core_fiftyseven as c57  # noqa: E402
from strings4d import core_fortyseven as c47  # noqa: E402
from strings4d import core_sixtyfour as m64  # noqa: E402

D = sys.argv[1] + "/tests/data/"
OUTF = sys.argv[2]
NODES = int(sys.argv[3]) if len(sys.argv) > 3 else 30000
SECS = int(sys.argv[4]) if len(sys.argv) > 4 else 0
try:
    out = json.load(open(OUTF))
except FileNotFoundError:
    out = {"sixa": {}, "near": {}}
t = time.time()
near = json.load(open(D + "core57_energy.json"))["fam3"]
for rec in near:
    key = c57.key_of(rec["W"], rec["W5"], rec["W6"])
    if key in out["near"]:
        continue
    m = c57.model_of(rec)
    blk = [b for b in c57.su5_level1(m) if b["fam"] == 3][0]
    r = {"group": rec["group"], "local_6a": rec.get("local_6a")}
    for hid in (True, False):
        sols = m64.flipped_search(m, blk["c"], blk["s"], keep_hidden=hid)
        r[f"flipped_keep_hidden_{hid}"] = {"n": len(sols), "first": sols[:2]}
    out["near"][key] = r
    json.dump(out, open(OUTF, "w"), indent=1)
    print("near", rec["group"], r["flipped_keep_hidden_True"]["n"],
          r["flipped_keep_hidden_False"]["n"],
          round(time.time() - t), flush=True)
recs = json.load(open(D + "core57_scan.json"))["models"]
# one representative per spectral class (group + sorted (p^2, mult, sector) of the massless
# states; computed once into local/core64/c57_classes.json; heuristic equivalence)
classes = json.load(open(Path(OUTF).parent / "c57_classes.json"))
for cl in classes:
    rec = recs[cl[0]]
    key = c57.key_of(rec["W"], rec["W5"], rec["W6"])
    if key in out["sixa"]:
        continue
    m = c57.model_of(rec)
    sp = c47.spectrum(m)
    r = m64.general_floor(m, max_nodes=NODES, spec=sp, seconds=SECS)
    r["group"], r["class_size"] = rec["group"], len(cl)
    out["sixa"][key] = r
    json.dump(out, open(OUTF, "w"), indent=1)
    print("6A", rec["group"], r.get("floor"), r["classes"], r["capped"],
          (r.get("audit") or {}).get("index"), round(time.time() - t), flush=True)
