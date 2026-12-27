"""Mixed anomalies of the characters of det192_filters_masses.py with the level-1 simple factors.

Before any breaking: sum over the massless left-handed states of phase x index, for each simple
factor whose roots have phase 0. Green-Schwarz with one axion and level 1 asks one common value
modulo the order. Run: PYTHONPATH=<repo>/src:. python FILE DIR MASSES.jsonl entry ...
"""

import json
import pickle
import sys
from pathlib import Path

import det192_filters_fields as ff
import det192_filters_scan as fs
import det192_tests_rules as ru
import numpy as np

d, path, todo = sys.argv[1], sys.argv[2], {int(x) for x in sys.argv[3:]}
right, es = ru.Right(), ff.entries()
for z in open(path):
    r = json.loads(z)
    if r["entry"] not in todo:
        continue
    g = fs.Group(pickle.load((Path(d) / f"{r['entry']}.pkl").open("rb")))
    f = ff.fields(right, es[r["entry"]])
    left, comps = set(range(len(f.roots))), []
    while left:
        c = [left.pop()]
        for i in c:
            near = {j for j in left if abs(f.roots[i] @ f.roots[j]) > 1e-5}
            left -= near
            c += near
        comps.append(c)
    st = np.array([g.to(x) for x in g.rec["lab"].tolist()], dtype=object)
    rt = np.array([g.to([*map(int, x), *[0] * 9]) for x in g.rec["roots"]], dtype=object)
    for c in r["characters"]:
        for p, on, chi in c["chi"]:
            v = np.array(chi, dtype=object)
            q, qr = (np.array([int(a) % p for a in x[:, on] @ v]) for x in (st, rt))
            val = [(len(k), int(round(float(q @ (f.p @ f.roots[k[0]])**2) / 2)) % p)
                   for k in comps if not qr[k].any()]
            print(r["entry"], c["class"], "order", p, "(roots, anomaly):", val,
                  "| factors not commuting:", sum(bool(qr[k].any()) for k in comps))
