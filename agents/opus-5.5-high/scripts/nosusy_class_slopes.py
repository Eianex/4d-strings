# ruff: noqa: E501, E741
r"""Exact one-loop slopes by number of classes, and h types of the parents, for the strings whose index allows all quark and lepton masses  (task nosusy-class).

`slopes`: lowest slope over directions with D = 0 made of one, two, three, four classes (None = no such direction).  Up to three classes the direction is flat to all orders at tree level (R9485); with four, W = a b c x may stop it.
Run: python FILE LATTICE COUNT.json OUT.json [quarks]      (quarks: every string with zero quark index)
"""
import itertools
import json
import sys
import time
from collections import Counter

import numpy as np
from higgs_zero_list import COEF, masses
from nosusy_e6_engine import Left
from nosusy_htypes_classes import slopes
from nosusy_htypes_flat import Mass
from scipy.optimize import linprog


def low(m, W):
    r = linprog(m, A_eq=np.vstack([W.T, np.ones(len(W))]), b_eq=np.r_[np.zeros(W.shape[1]), 1.], method="highs")
    return None if r.status else float(r.fun)


def study(L, V, mass):
    try:
        W, C, m, _ = masses(L, V, mass)
    except (ValueError, IndexError):                                     # no scalars
        return {"V": list(V), "slopes": [None] * 4, "scalars": 0, "negative": 0}
    out = []
    for n in range(1, 5):
        z = [low(m[k], W[k]) for c in itertools.combinations(range(4), n) for k in [np.isin(C, c)] if k.any()]
        z = [x for x in z if x is not None]
        out.append(round(min(z), 4) if z else None)
    rows, ty = slopes(L, V)
    return {"V": list(V), "slopes": out, "scalars": len(W), "negative": int((m < 0).sum()), "parents": [[a, b] for a, b, *_ in ty], "active factors": [[int(r[0]), r[1], float(r[3])] for r in rows if r[2]]}


if __name__ == "__main__":
    L, mass, t0, out = Left(sys.argv[1]), Mass(COEF), time.time(), []
    n = 1 if len(sys.argv) > 4 else 2
    todo = [r for r in json.loads(open(sys.argv[2]).read()) if any(sum(x["all"][:n]) == 0 for x in r["sols"])]
    for i, r in enumerate(todo):
        o = study(L, tuple(r["V"]), mass)
        o["both"] = any(sum(x["all"][:2]) == 0 for x in r["sols"])
        out.append(o)
        if i % 100 == 0 or i == len(todo) - 1:
            c = Counter()
            for o in out:
                for k in range(4):
                    c[o["both"], f"up to {k + 1} classes"] += all(x is None or x >= 0 for x in o["slopes"][:k + 1])
            print(i + 1, "of", len(todo), round(time.time() - t0), "s", sorted(c.items(), key=str), flush=True)
            with open(sys.argv[3], "w") as f:
                json.dump(out, f)
