# ruff: noqa: E501, E741
r"""M25: least number of vevs of every mass term and of the dangerous operators in the two vacua, by the exact right-moving rule  (task m25-paper)

"Least number" = no selection rule forbids a term with that number; cancellations between parallel vevs are NOT used (they make some of the F-terms with 2 and 3 vevs vanish).
The vevs are written with the weight states of the string (kind, copies); the dictionary with the multiplets is in KINDS of m25_paper_vacuum.py.
Run: python FILE [OUT.json]
"""
import itertools
import json
import sys
from collections import Counter

import numpy as np
from asym_planes2_orders import Orders
from asym_planes2_strings import NAME
from m25_paper_model import load

ALL, ONE, TWO = (0, 1, 2), (0,), (1, 2)
COMMON = {0: ONE, 9: ONE, 10: ONE, 36: ONE, 33: TWO, 46: TWO, 26: TWO, 45: TWO, 23: TWO, 38: TWO, 48: ONE, 50: TWO, 44: ONE, 53: ONE}
VEV = {"vacuum 1": COMMON | {21: ONE, 54: ALL}, "vacuum 2": COMMON | {21: TWO, 20: ONE, 49: TWO, 54: TWO}}


def orders(s, vev, top):
    X = s.st["N"]
    return Orders([(X[k][1], X[k][2], c) for k, v in vev.items() for c in v], top)


def table(s, o, a, b, extra=()):
    return [[-1 if (z := o([(x[1], x[2], i), (y[1], y[2], j), *extra])) is None else z for y in s.st[b] for j in range(3)] for x in s.st[a] for i in range(3)]


def least(s, o, names):
    out = {}
    for z in itertools.product(*[range(len(s.st[a])) for a in names]):
        f = [s.st[a][i] for a, i in zip(names, z, strict=True)]
        v = [k for c in itertools.product(range(3), repeat=len(names)) if (k := o([(x[1], x[2], i) for x, i in zip(f, c, strict=True)])) is not None]
        if v:
            out[" ".join(f"{a}{i}({NAME[s.st[a][i][2]]})" for a, i in zip(names, z, strict=True))] = min(v)
    return dict(sorted(out.items(), key=lambda t: t[1])[:8])


if __name__ == "__main__":
    s, _ = load(0)
    X, res = s.st["N"], {}
    for n, vev in VEV.items():
        o, big = orders(s, vev, 7), orders(s, vev, 9)
        h = s.st["H_u"][2]
        res[n] = {
            "rank of the charges on, of 15": int(np.linalg.matrix_rank(np.array([X[k][1] for k in vev]), tol=1e-6)),
            "doublets (rows a, b, B, c; columns P, h', h)": table(s, o, "L or H_d", "H_u"), "d": table(s, o, "d", "~d"),
            "Q u h (copy 0)": table(s, big, "Q", "u", [(h[1], h[2], 0)]),
            "derivatives of W by neutral fields": dict(sorted(Counter(str(o([(x[1], x[2], a)])) for x in X for a in range(3)).items())),
            "Q d L": least(s, o, ("Q", "d", "L or H_d")), "u d d": least(s, o, ("u", "d", "d")), "L L e": least(s, o, ("L or H_d", "L or H_d", "e")),
        }
        for k, v in res[n].items():
            print(n, k, *(v if isinstance(v, list) else [v]), sep="\n   ", flush=True)
    if len(sys.argv) > 1:
        with open(sys.argv[1], "w") as f:
            json.dump(res, f)
