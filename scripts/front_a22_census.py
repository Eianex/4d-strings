#!/usr/bin/env python3
"""Front A-22 census (R1960): GUT factors of the front-a-15 Z6-II census (E lattices, 3 | D_1,
H1, one lift per gauge group) with their net families and their charged 1/3-sector states.

    OMP_NUM_THREADS=1 PYTHONPATH=src python scripts/front_a22_census.py [out.jsonl]

About half an hour with one CPU. Output: JSON lines, one per (element, plane type, group).
"""
from __future__ import annotations

import json
import sys
import time

from strings4d import front_a22 as h


def main() -> None:
    out = open(sys.argv[1] if len(sys.argv) > 1 else "front_a22_census.jsonl", "w")
    t0 = time.time()

    def progress(name, i, n, labels, coxeter):
        print(f"# {name} {i + 1}/{n} {labels} coxeter={coxeter} t={round(time.time() - t0)}",
              flush=True)
    for row in h.third_sector_rows(progress=progress):
        row["t"] = round(time.time() - t0)
        out.write(json.dumps(row, default=str) + "\n")
        out.flush()
        both = [f for f in row["factors"] if h.three_families(f) and f["third_charged"]]
        print(("BOTH " if both else "") + json.dumps(row, default=str)[:300], flush=True)


if __name__ == "__main__":
    main()
