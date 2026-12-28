# ruff: noqa: E501, E741
r"""Mixed anomalies of the 648 turns with every simple gauge factor, for all strings of the class  (task relations-14, part 1)

A turn g acts on every triplet of copies with the same determinant d = det g (the points carry det^(1/3)), the superpotential turns with d, a fermion of a multiplet with d^(-1/2) more, a gaugino with d^(1/2).  So
A_G(g) = (arg d / 2) b',  b' = 2 h - sum over the triplets of 2 T, and arg d = 0, 2 pi/3, 4 pi/3: the anomaly is the same for all factors if the b' agree modulo 6 (one axion may cancel it), and absent if they vanish modulo 6.
Run: python relations14_anomaly.py SCAN2.json [OUT.json]       (SCAN2 from asym_planes_scan.py)
"""
import json
import sys
from collections import Counter

import numpy as np
from asym_planes_all import second
from asym_planes_anomaly import COXETER
from asym_planes_lattice import algebra, states


def numbers(case, x):
    r, k, T = states(case.split()[0], second(case), [np.array(v) for v in x])
    P = np.vstack([r[k == 1], T])
    A = P.sum(0)
    out = []
    for nm, S in algebra(r[k == 0]):
        out.append((nm, round(2 * COXETER[nm[0]](int(nm[1:])) - float(((P @ S[0])**2 / 2).sum()), 6)))
    return out, bool(np.abs(A).max() > 1e-6)


if __name__ == "__main__":
    c, bad, rows = Counter(), [], []
    for case, kinds in json.loads(open(sys.argv[1]).read()).items():
        for j, s in enumerate(kinds):
            b, fi = numbers(case, s["x"])
            m = {round(v % 6, 3) % 6 for _, v in b}
            c["agree" if len(m) == 1 else "differ", "all zero" if m == {0} else "", "anomalous U(1)" if fi else "no anomalous U(1)"] += 1
            rows.append([case, j, b, fi])
            if len(m) > 1:
                bad.append((case, j, b))
    print(sum(c.values()), "strings", dict(c))
    print("differ:", bad[:3])
    if len(sys.argv) > 2:
        with open(sys.argv[2], "w") as fh:
            json.dump(rows, fh)
