# ruff: noqa: E402, E501, I001
"""1968DD53FF16: the sets that the count calls isolated (data/relations10_counted_isolated.json) have no zero of F and D: least squares runs away, some vevs go to zero together (task relations-10).

Run: python FILE SET,SET.. STARTS      prints residual^2, the largest F and the smallest vevs after 400, 1600 and 4600 steps.  Scratch files as in relations10_point.py.
"""

import json
import sys

import numpy as np
from relations10_point import CACHE, DATA, FIELDS, LABELS, r8
from scipy.optimize import least_squares

sets = json.loads((DATA / "relations10_counted_isolated.json").read_text())["sets"]
for i in map(int, sys.argv[1].split(",")):
    p = r8.ez.problem(LABELS, sets[i][1], 1, FIELDS, CACHE, 9)
    p.g = []                                                                     # F and the 14 D only
    p.every = lambda y, p=p: type(p).every(p, y)
    n, rng, name = p.t.n, np.random.default_rng(7), [p.t.c.name[a] for a in p.t.on]
    print("set", i, "fields", n, "F", p.ne)
    for s in range(int(sys.argv[2])):
        y = np.r_[np.log(rng.uniform(0.02, 0.4, n)), rng.uniform(-np.pi, np.pi, n)]
        for k in (400, 1200, 3000):
            r = least_squares(lambda z, p=p: p.every(z)[0], y, lambda z, p=p: p.every(z)[1], xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=k, bounds=(np.r_[np.full(n, -60), np.full(n, -90)], np.r_[np.zeros(n), np.full(n, 90)]))
            y = r.x
            print("  start", s, "residual^2", f"{2 * r.cost:.1e}", {name[a]: f"{np.exp(y[a]):.0e}" for a in np.argsort(y[:n])[:9]}, flush=True)
            if 2 * r.cost < 1e-24 or r.nfev < k:
                break
