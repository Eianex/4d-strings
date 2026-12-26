# ruff: noqa: B023, E501, E741
r"""Second check of the "no subset" result of E16B8B00F3E2 from data/z4r_e16b.json, with other code (task z4r-e16b).

1. Every term beyond the table is a real one: gauge charges, sectors and half turn add up, exact integers, straight from the field list.
2. The final program (supports, needed vevs, implications) has no subset with equations <= vevs - 11: HiGHS integer program instead of the tree.
Not rechecked: that each needed-vev list and implication is right, and the table of terms up to 10 vevs.
Run: python FILE PHASES.pkl
"""

import json
import pickle
import sys
from collections import Counter

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp


def main(phases):
    d, o = pickle.load(open(phases, "rb")), json.load(open("data/z4r_e16b.json"))
    from fractions import Fraction as Fr

    eta = [Fr(e) for e in o["E16B8B00F3E2"]["eta"]]
    for name, c in o["certificate, any order"].items():
        g = o["E16B8B00F3E2"]["clean gammas"][int(name.split()[1])]
        bad = 0
        for x, n, m in c["terms beyond the table: equation, vevs, multiplicities"]:
            f = Counter({int(a): b for a, b in m.items()})
            f[x] += 1
            q = sum(k * d["q"][i] for i, k in f.items())
            s = [sum(k * d["n"][i][j] for i, k in f.items()) for j in (0, 1)]
            r = [sum(k * d["r"][i][j] for i, k in f.items()) - 6 for j in range(3)]
            e = (sum((k * eta[i] for i, k in f.items()), Fr(0)) - Fr(1, 2)) % 1
            tot = sum(f.values())
            bad += bool(q.any() or s[0] % 6 or s[1] % 3 or e or tot != n + 1 or min(r) < 0 or any(z % 6 for z in r) or sum(r) != 6 * (tot - 3) or x not in g["equations"] or not set(f) - {x} <= set(g["vevs"]))
        n, X = len(g["vevs"]), g["equations"]
        sup = c["supports of the F equations (positions in vevs)"]
        rows, lo = [], []

        def row(on, off, act=None):
            r = np.zeros(n + len(X))
            r[on], r[off] = 1, -1
            if act is not None:
                r[n + act] = 1
            return r

        for j, x in enumerate(X):
            for s in sup[str(x)]:
                rows.append(row([], s, j))
                lo.append(1 - len(s))
        for h in c["a vev of each list is needed"]:
            rows.append(row(h, []))
            lo.append(1)
        for a, b in c["all of A on => some of B on"]:
            rows.append(row(b, a))
            lo.append(1 - len(a))
        r = milp(np.r_[-np.ones(n), np.ones(len(X))], constraints=LinearConstraint(np.array(rows), lo, np.inf), bounds=Bounds(0, 1), integrality=np.r_[np.ones(n), np.zeros(len(X))], options={"time_limit": 1500})
        print(name, "terms checked", len(c["terms beyond the table: equation, vevs, multiplicities"]), "bad", bad, "| least excess of the final program", None if r.x is None else round(r.fun + 11, 6), "bound", None if r.mip_dual_bound is None else round(r.mip_dual_bound + 11, 4), r.message, flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
