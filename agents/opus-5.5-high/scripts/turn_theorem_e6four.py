# ruff: noqa: E501, E741
r"""Right turn (1/6, 1/6, 1/3) with (-1)^F, no left turn, on the left lattice N(E6^4) minus an A2: every shift V of the stored list of nosusy_e6_list.py  (task turn-theorem, step 1).

Same generator as case z6i of turn_theorem_spectrum.py; the left vectors come from nosusy_e6_engine.combine.   6 V in L and V^2 in Z/3 are exactly the consistency conditions, so the list is complete for one generator of order 6.
Run: python FILE LIST.json OUT.json
"""
import json
import sys
from collections import Counter

import numpy as np
from nosusy_e6_engine import Left, combine, vec
from origin22_half import anomaly, factors, net
from origin22_points import families
from turn_theorem_spectrum import TOL, String

ST = String("z6i", np.zeros((3, 8)))
RIGHT = [[(c, k, r, b, e, -(k @ ST.x) - r @ ST.s) for c, k, r, b, e in ST.right(a)] for a in range(6)]


def sector(L, V, V2, a, only):
    """[(p, r, boson, E_R)], charged states only."""
    out, rows = [], {}
    for c, _k, r, b, e, ph in RIGHT[a]:
        if only(b, r, e):
            q = c, round(6 * e) / 6, round(36 * ph) % 36 / 36
            rows.setdefault(q, []).append((r, b, e))
    for (c, e, ph), rr in rows.items():
        for w, j in L.star:
            if j == c:
                p, pv = combine(L, V, w, a, 2 + 2 * e)
                t = pv + ph - a * V2 / 2
                p = p[np.abs(t - np.round(t)) < 1e-5]
                out += [(x, *y) for x in p for y in rr]
    return out


def study(L, V):
    V2 = float(vec(L, V) @ vec(L, V)) - ST.x @ ST.x - ST.s @ ST.s
    if sector(L, V, V2, 1, lambda b, r, e: b and e < -TOL):
        return None
    sca, fer, g = Counter(), [], []
    for a in range(6):
        for p, r, b, _e in sector(L, V, V2, a, lambda b, r, e: abs(e) < TOL):
            h = abs(r[0])
            if b and h > .6:
                g.append(p)
            elif b:
                sca[a] += 1
            elif r[0] > 0:
                fer.append((a, p))
    return fer, g, sca


if __name__ == "__main__":
    L = Left("E6E6E6A2A2")
    c, rows = Counter(), []
    for V in json.load(open(sys.argv[1]))["all"]:
        c["consistent"] += 1
        s = study(L, V)
        if s is None:
            c["tachyon"] += 1
            continue
        c["tachyon free"] += 1
        fer, g, sca = s
        n = net(fer)
        if not n:
            continue
        c["chiral"] += 1
        odd = sca[1] + sca[3] + sca[5]
        fac = factors(np.unique(np.round(np.array(g), 6), axis=0)) if g else []
        fam = families(fer, fac)
        three = any(x == 3 for y in fam.values() for x in y)
        c["no odd scalar"] += not odd
        c["net three"] += three
        c["net three, no odd scalar"] += three and not odd
        rows.append({"V": V, "group": "+".join(x for x, _ in fac), "weyl": len(fer), "scalars": dict(sca), "copies": sorted(Counter(n.values()).items()), "families": fam, "anomaly": anomaly(fer)[0]})
    print(dict(c), "largest anomaly", max(r["anomaly"] for r in rows))
    json.dump({"count": dict(c), "rows": rows}, open(sys.argv[2], "w"), default=int)
