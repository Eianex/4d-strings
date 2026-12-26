# ruff: noqa: E501
"""lr-check: which (order, torsion) of my engine is the published label, by comparing every charge with a2cubed_check_engine.py.
Run: python FILE NAME (847A0ABC2637 or 0:2:1). The other engine is used here only."""

import sys
from collections import Counter

import a2cubed_check_models as cm
import lr_check_engine as le
import numpy as np
from a2cubed_check_engine import Model, a2cubed_right
from a2cubed_check_left import Left

name = sys.argv[1]
case, m = le.definition(name)
lat = Left(case["blocks"], case["code"], case["perm"], case["sign"])
if ":" in name:
    _, tor, order = map(int, name.split(":"))
else:
    order, tor = m["engine (order of planes, torsion)"]
R = cm.glue_vectors(lat)
R = R if order == 0 else R[[1, 0, 2]]
his = cm.Spectrum(Model(lat, a2cubed_right(), R, np.array(m["432 h"]) / 432, np.array(m["432 s"]) / 432, tor))
hc = Counter({tuple(2 * x for x in q): n for q, n in his.chiral.items() if n})
hg = Counter({tuple(2 * x for x in q): n for q, n in his.gauge.items()})
for o in (0, 1):
    for t in range(3):
        e = le.Engine(case, m["432 h"], m["432 s"], o, t).spectrum()
        g = Counter(q for q, s in e.vec if s == 1)
        c = Counter(x["q"] for x in e.chiral)
        c.subtract(g)
        c = +c
        conj = Counter({tuple(-x for x in q): n for q, n in hc.items()})
        d = [sum(((c - x) + (x - c)).values()) for x in (hc, conj)]
        print(name, "mine (order, torsion)", (o, t), "chiral", sum(c.values()), "theirs", sum(hc.values()), "charges that differ (direct, conjugate)", d, "vectors", sum(((g - hg) + (hg - g)).values()), flush=True)
