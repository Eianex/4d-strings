# ruff: noqa: E501
"""Plain numbers of 28:666 for m8_check.py: charges, roots, right labels, hypercharge, and the triality as one linear function.
Run: PYTHONPATH=<repo>/src:. python FILE OUT.json"""

import json
import sys
from fractions import Fraction as Fr

import det192_filters_fields as ff
import numpy as np
from m8_common import M8

m = M8()
lift = ff.iy.Hit.lift
b = (lift.big @ lift.proj22) * ff.iy.FLAT
gram = np.round(b @ b.T).astype(int)
lab = m.rec["lab"].astype(int)
z = m.kept[0]
val = m.phases(z, m.lab)
# the triality as u.lab / 3 mod 1 with u rational: the functional is linear on the integer label lattice
rows = [r for r in lab.tolist()] + [[*map(int, r), *[0] * 9] for r in m.rec["roots"]] + [[int(t) for t in r] for r in m.rec["rel"]] + [[0] * 28 + [6] * 3]
base, co = ff.basis(rows)


def chi(x):
    return int(sum(int(a) * c for a, c in zip(np.array(m.g.to(x), dtype=object)[z["on"]], z["chi"], strict=True)) % 3)


u = np.linalg.lstsq(np.array(base, float), np.array([chi(x) for x in base], float), rcond=None)[0]
u = [Fr(float(t)).limit_denominator(5000) for t in u]
assert all(sum(a * int(c) for a, c in zip(u, r, strict=True)) % 3 == v for r, v in zip(lab, val, strict=True))
f = m.f
out = {"model": "28:666, entry 129", "gram of L'": gram.tolist(), "fields": [[int(k), *map(int, r)] for k, r in zip(f.k, lab, strict=True)],
       "columns": "sector; 36 p.b_j (22); 6 x E6 Dynkin labels of P_R (6); 6 r (3)", "roots (36 a.b_j)": m.rec["roots"].astype(int).tolist(),
       "halves (36 h.b_j): colour 1, colour 2, weak 1, weak 2": m.rec["halves"].astype(int).tolist(),
       "Y (Y.b_j)": np.round(b @ f.y * 36).astype(int).tolist(), "Y unit": 36, "triality u": [str(t) for t in u], "relations": np.array(m.rec["rel"]).astype(int).tolist(),
       "neutral vevs (first state of each piece)": [int(m.g.states[i][0]) for i in m.neutral(z)]}
assert np.abs(b @ f.y * 36 - np.round(b @ f.y * 36)).max() < 1e-4
json.dump(out, open(sys.argv[1], "w"))
print("written", len(lab), "fields; triality functional denominators", sorted({t.denominator for t in u}))
