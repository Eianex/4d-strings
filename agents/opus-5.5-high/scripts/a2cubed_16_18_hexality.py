# ruff: noqa: E501
"""Why order 6 with full protection is not D-flat in contents 16 and 18: linear programmes on the invariant neutral fields.

For each pair (order 2, order 3) with masses, rank (3, 3, 3) and grade A or B: is D = 0 with the Fayet-Iliopoulos term possible
at all (any rank), and with how many U(1) left besides Y? A 'no' comes with y: y.q >= 0 on every field and y.xi < 0 (Farkas).
Run: python FILE DEFINITIONS.json CHECK.jsonl ROW
"""

import itertools
import sys

import a2cubed_16_18_sym as sy
import a2cubed_proton_sym as ps
import a2cubed_rank_fields as rf
import numpy as np
from scipy.optimize import linprog


def look(g, on):
    a = g.A[:, on]
    n = len(on)
    z = linprog(np.zeros(n), A_eq=a, b_eq=g.b, bounds=(0, None), method="highs")
    if z.status == 0:
        z = linprog(np.r_[-np.ones(n), np.zeros(n + 1)], A_eq=np.c_[a, a, -g.b], b_eq=np.zeros(len(a)),
                    bounds=[(0, 1)] * n + [(0, None)] * n + [(1, None)], method="highs")
        p = [i for i, y in zip(on, z.x[:n], strict=True) if y > 1e-6]
        return "D = 0 possible", g.r - int(np.linalg.matrix_rank(g.A[:, p], tol=1e-7)), "U(1) left"
    m = len(a)
    z = linprog(g.b / np.linalg.norm(g.b), A_ub=-a.T, b_ub=np.zeros(n), bounds=[(-1, 1)] * m, method="highs")
    y = z.x
    return "impossible", "certificate y.b", round(float(z.fun), 4), "least y.q", round(float((y @ a).min()), 6), "rank of the set", int(np.linalg.matrix_rank(a, tol=1e-7)), "of", g.r


def main(defs, check, row):
    o, t, _ = ps.rows(check)[int(row)]
    g = ps.Group(rf.load(defs, int(row), o, t))
    two, _ = sy.flat_all(g, g.scan(2), 2)
    three, _ = sy.flat_all(g, g.scan(3), 3)
    for a, b in itertools.product(two, three):
        x = [(a, 2), (b, 3)]
        z = g.test(x)
        if z and ps.best(z) in "AB":
            o = min(z, key=lambda q: ps.ORDER.index(q["grade"]))
            print(o["grade"], [int(v) for v in a], [int(v) for v in b], "even", len(g.even(x)), {k: v for k, v in o["phases"].items()}, sy.more(o, (2, 3)), look(g, g.even(x)), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
