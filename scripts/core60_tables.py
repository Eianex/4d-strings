"""Degree tables for core-60 (R950-): the k_Y = 5/3 point under the literature-rule brackets.

Author: opus-5.5-high (2026-12-17). Note: notes/core-60.md. Only the primes 2 and 3.

Writes tests/data/core60_tables.json: the core-40 degree tables (10bar-10, 5-5bar, up and down
Yukawas; all 238 SM-singlet Y = 0 vevs, up to 3 insertions, the core-35 cache) under the rules
"hmom", "litp" and "lit0" of core_sixty (the H and R tables are in tests/data/core40_tables.json).
Selection rules only. A few minutes with one process (nice it).
"""
from __future__ import annotations

import json
import pickle
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from strings4d import core_forty as c40  # noqa: E402
from strings4d import core_sixty as m  # noqa: E402
from strings4d import core_thirtyfive as c35  # noqa: E402

OUT = ROOT / "tests" / "data" / "core60_tables.json"
CACHE = Path("/home/ubuntu/work/4d-strings/local/core35/singlets3.pkl")
if not CACHE.parent.exists():
    CACHE = ROOT / "local" / "core35" / "singlets3.pkl"


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def main():
    t0 = time.time()
    raw, ff, st = c40.load()
    fl = c40.fields(raw, st)
    if CACHE.exists():
        sing = pickle.loads(CACHE.read_bytes())
    else:
        sing = c35.Singlets(st, 3)
    log("singlets", len(sing.idx), round(time.time() - t0))
    rules = sys.argv[1:] or ["hmom", "litp", "lit0"]
    out = json.loads(OUT.read_text()) if OUT.exists() else {"insertions": 3,
                                                            "vevs": len(sing.idx)}
    for rule in rules:
        t = m.tables(st, fl, sing, rule)
        out[rule] = t
        log(rule, {k: (v if k.startswith("mass") else "...") for k, v in t.items()},
            round(time.time() - t0))
        OUT.write_text(json.dumps(out))
    log("wrote", OUT)


if __name__ == "__main__":
    main()
