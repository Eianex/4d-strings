"""Gauge groups of all the classes of z3xz6_classes.py (task z3xz6-search): the massless vectors
do not
depend on torsion and lift. Keeps the classes with a whole A2 factor of level 2, a whole A1
factor of
level 2 and no extra gravitino in some torsion.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE CLASSES.npz CASE OUT.json
"""

import json
import sys
import time
from collections import Counter

import e6_z6i_scan as sc
import numpy as np
import z3xz6_index as zx


def shifts(row, b):
    return row[:14] @ b / 3 + row[14:28] @ b / 2, row[28:42] @ b / 3


def main(path, case, out):
    d = np.load(path)
    b, rows, t0 = d["basis"], d["rows"], time.time()
    keep, groups, stat = [], Counter(), Counter()
    for i, r in enumerate(rows):
        h, s = shifts(r, b)
        if i % 100 == 0:
            zx.free_memory()
        m = zx.Model(case, h, s, 0)
        v, neutral = m.vectors()
        comp = sc.components(v) if len(v) else []
        name = " ".join(sorted(f"{sc.label(*t[:2])}({t[2]})" for t in comp))
        groups[name] += 1
        stat["extra neutral vectors"] += neutral > 1e-6
        if "A2(2)" in name.split() and "A1(2)" in name.split():
            keep.append([i, name, float(neutral), len(m.extra_susy())])
        if i % 2000 == 0:
            print(i, len(keep), round(time.time() - t0), "s", flush=True)
    print(
        case,
        "classes",
        len(rows),
        "groups",
        len(groups),
        dict(stat),
        "kept",
        len(keep),
        "with a trivial left element",
        sum(k[3] > 0 for k in keep),
        round(time.time() - t0),
        "s",
    )
    print(Counter(k[1] for k in keep).most_common(40))
    with open(out, "w", encoding="utf8") as f:
        json.dump({"kept": keep, "groups": groups}, f)


if __name__ == "__main__":
    main(*sys.argv[1:])
