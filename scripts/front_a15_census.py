#!/usr/bin/env python3
"""Front A-15 census (R1545): where can GUT families live among the 6A-shaped elements of the
Niemeier lattices with E components (E8^3, D16E8, A17E7, D10E7^2, A11D7E6, E6^4)?

    OMP_NUM_THREADS=1 PYTHONPATH=src python scripts/front_a15_census.py z6ii [out.jsonl]
    OMP_NUM_THREADS=1 PYTHONPATH=src python scripts/front_a15_census.py bound [out.jsonl]

Mode z6ii (R1545, front_a15.z6ii_gut_rows): only A2(2) planes (Z6-II) with 3 | D_1 and H1, the
gauge groups over the admissible lifts and, for every group with a GUT factor, the exact
spectrum of one lift and its net GUT families. Mode bound (front_a15.e_census_rows): both plane
kinds, every mu, gauge groups only (slow: about a day with one CPU; not run in full).
One CPU. Output: JSON lines.
"""
from __future__ import annotations

import json
import sys
import time

from strings4d import front_a15 as h


def main() -> None:
    mode = sys.argv[1] if len(sys.argv) > 1 else "z6ii"
    out = open(sys.argv[2] if len(sys.argv) > 2 else f"front_a15_{mode}.jsonl", "w")
    t0 = time.time()
    def progress(name, i, n, labels, coxeter):
        print(f"# {name} element {i + 1}/{n} {labels} coxeter={coxeter} "
              f"t={round(time.time() - t0)}", flush=True)
    rows = h.z6ii_gut_rows(progress=progress) if mode == "z6ii" else h.e_census_rows()
    for row in rows:
        row["t"] = round(time.time() - t0)
        out.write(json.dumps(row, default=str) + "\n")
        out.flush()
        print(json.dumps(row, default=str)[:300], flush=True)


if __name__ == "__main__":
    main()
