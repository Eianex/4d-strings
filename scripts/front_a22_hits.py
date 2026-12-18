#!/usr/bin/env python3
"""Front A-22 (R1961): the three questions of front-a-20 on census rows of
scripts/front_a22_census.py (factors with three net families and a charged 1/3 sector).

    OMP_NUM_THREADS=1 PYTHONPATH=src python scripts/front_a22_hits.py census.jsonl ROW [ROW ...]

Each row rebuilds the exact model (five to fifteen minutes with one CPU) and prints, for every
GUT reading: q1 = the three-family hypercharges as (k_Y, leak, stuck root pairs, fractional
colourless states), q2 = D-flat breaking without hypercharge (with and without the 1/3
sector), q3 = the same with cubic F-flatness, and the number of 1/3-sector fields charged under
the visible factor. Rows used in notes/front-a-22.md (the 310-row census): 29, 5, 103, 144, 132,
100, 133, 154, 189, 263, 298, 13, 37, 72, 80, 75, 70, 207, 284, 243.
"""
import json
import sys
import time

from strings4d import front_a20 as H
from strings4d import front_a22 as h


def main(path, sel):
    rows = [json.loads(line) for line in open(path)]
    for i in sel:
        row, t = rows[i], time.time()
        md = h.census_model(row)
        print(f"# row {i} {row['lattice']} {row['labels']} D1={row['d1']} "
              f"{[f[0] for f in md.grp.factors]} {len(md.fields)} fields, "
              f"built in {time.time() - t:.0f} s", flush=True)
        for name, rd in H.readings(md).items():
            q = h.three_questions(md, rd)
            print(f"  {name}: q1={q['q1']} q2={q['q2']} q2(no 1/3)={q['q2_without_third']} "
                  f"q3={q['q3']} 1/3-sector charged={q['third']} "
                  f"free directions={[y['N'].shape[1] for y in q['ys']]}",
                  flush=True)


if __name__ == "__main__":
    main(sys.argv[1], [int(t) for t in sys.argv[2:]])
