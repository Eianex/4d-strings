"""Degree tables for core-40 (R750-): flavour and doublet-triplet at the k_Y = 5/3 point.

Author: opus-5.5-high (2026-12-17). Note: notes/core-40.md. Only the primes 2 and 3.

Writes tests/data/core40_tables.json: for generic SM-singlet vevs (all 238 candidates, up to 3
insertions, the core-35 cache) and rules H and R, the mass tables (10bar-10, 5-5bar for both the
doublet and the triplet components) and the Yukawa tables (up T_i T_j H_k, down T_i F_l F_m).
Selection rules only. ~20-40 min with one process (nice it).
"""
from __future__ import annotations

import json
import pickle
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from strings4d import core_forty as m  # noqa: E402
from strings4d import core_thirtyfive as c35  # noqa: E402

OUT = ROOT / "tests" / "data" / "core40_tables.json"
CACHE = Path("/home/ubuntu/work/4d-strings/local/core35/singlets3.pkl")
if not CACHE.parent.exists():
    CACHE = ROOT / "local" / "core35" / "singlets3.pkl"


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def main():
    t0 = time.time()
    raw, ff, st = m.load()
    fl = m.fields(raw, st)
    if CACHE.exists():
        sing = pickle.loads(CACHE.read_bytes())
    else:
        sing = c35.Singlets(st, 3)
        CACHE.parent.mkdir(parents=True, exist_ok=True)
        CACHE.write_bytes(pickle.dumps(sing))
    log("singlets", len(sing.idx), round(time.time() - t0))
    out = {"insertions": 3, "vevs": len(sing.idx)}
    for rules in ("H", "R"):
        t = m.build_tables(st, fl, sing, rules=rules)
        out[rules] = t
        log(rules, {k: (v if k.startswith("mass") else "...") for k, v in t.items()},
            round(time.time() - t0))
        OUT.write_text(json.dumps(out))
    out["seconds"] = round(time.time() - t0)
    OUT.write_text(json.dumps(out))
    log("wrote", OUT)


if __name__ == "__main__":
    main()
