# ruff: noqa: E501
r"""One-loop forces of the 18 three-family contents of z6ii-rest with every mass free (task z6ii-forces).

1/alpha_a(M_Z) = k_a x + [b_SM ln(M_s/M_Z) + b_S ln(M_s/m_S) + sum_j db_j ln(M_s/m_j)] / 2 pi, x = 1/alpha_st in 5..25,
M_s = 5.27e17 GeV sqrt(4 pi/x), k = (2, 2, 10/3), no string thresholds. m_S (all superpartners and the second doublet) is fixed.
Vector-like pairs weigh between m_S and M_s. A vector multiplet beyond the Standard Model, broken at a scale m_V, has eaten one pair of its
charge (removed from the pairs) and counts -2 times that pair between m_V and M_s.
Floors: colour free (2.5 TeV); d and u pairs above 1e16 GeV (the count of a2cubed-rank); every coloured pair above 1e16 GeV.
Miss = largest |difference| of 1/alpha. Reported: nothing lowered; every copy free; fewest copies lowered with a miss <= 0.5 (integer
programme for each x). The bound of "every copy free" is checked with the dual vector: min over the masses of
w.(residue), |w|_1 = 1, is a lower bound for the miss, computed by hand from w.

A vector of type L means that the weak SU(2) sits in an SU(3)_w unbroken above m_V. Every light Q then lies in an SU(3)_w multiplet with a colour
triplet, massless while SU(3)_w is unbroken: three triplet pairs weigh at most m_V. They are put at m_V as d pairs (best case), so m_V also obeys
the floor of the d pairs. Other pairs are not grouped in SU(3)_w multiplets, so these rows are still optimistic.

Input: the contents file (z6ii_forces_contents.json: pairs before breaking and charges of the extra vectors).
Run: python FILE CONTENTS.json OUT.json
"""

import json
import sys
from math import log, pi, sqrt

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

INV = np.array([1 / .118, 127.95 * .2312, 127.95 * .7688])
SM, SUSY, K = np.array([-7, -19 / 6, 41 / 6]), np.array([4, 25 / 6, 25 / 6]), np.array([2, 2, 10 / 3])
DB = {"Q": (2, 3, 1 / 3), "u": (1, 0, 8 / 3), "d": (1, 0, 2 / 3), "L": (0, 1, 1), "e": (0, 0, 2), "X": (2, 3, 25 / 3),
      "triplet": (0, 2, 0), "octet": (3, 0, 0), "sextet": (5, 0, 4 / 3)}
DB = {t: np.array(v, float) for t, v in DB.items()}
COLOUR = {"Q", "u", "d", "X", "octet", "sextet"}
XS = np.arange(5, 25.01, .25)
C28 = {"d": 9, "L": 8, "e": 7, "sextet": 1, "triplet": 1}


def setup(pairs, vecs, x, ms_, colour, below):
    """Residue, columns and largest logs. below: fermions of a pair may drop below m_S down to 1 TeV (weight 2/3)."""
    m = 5.27e17 * sqrt(4 * pi / x)
    r = (INV - K * x) * 2 * pi - SM * log(m / 91.19) - SUSY * log(m / ms_)
    names = [t for t in pairs if pairs[t]]

    def top(t):
        f = max(1e16 if colour == "d, u" and t in "du" else colour if t in COLOUR and colour != "d, u" else 0, ms_)
        return log(m / f) + (2 / 3 * log(ms_ / 1e3) if below and f == ms_ else 0)
    return m, r, names, np.array([DB[t] for t in names]).T.reshape(3, -1), np.array([top(t) for t in names]), \
        np.array([-2 * DB[v] + (3 * DB["d"] if v == "L" else 0) for v in vecs]).T.reshape(3, -1), \
        min(log(m / ms_), top("d")) if "L" in vecs else log(m / ms_)


def least_miss(pairs, vecs, ms_, colour=0., below=False, free=True):
    """(miss, x, masses): every copy free (free = False: nothing lowered, vectors at M_s)."""
    best = (99.,)
    for x in XS:
        m, r, names, a, top, v, lv = setup(pairs, vecs, x, ms_, colour, below)
        if not free:
            best = min(best, (float(np.abs(r).max() / 2 / pi), float(x)))
            continue
        n = np.array([pairs[t] for t in names])
        g, hi = np.c_[a, v], np.r_[n * top, np.full(v.shape[1], lv)]
        s = linprog(np.r_[0 * hi, 1], np.r_[np.c_[g, -np.ones(3)], np.c_[-g, -np.ones(3)]], np.r_[r, -r],
                    bounds=[*((0, h) for h in hi), (0, None)], method="highs")
        w = s.ineqlin.marginals[3:] - s.ineqlin.marginals[:3]         # sum |w| = 1; bound by hand
        low = -(w @ r) - np.maximum(-(w @ g), 0) @ hi if np.abs(w).sum() > 0 else 0
        low = max(low, w @ r - np.maximum(w @ g, 0) @ hi)
        assert abs(max(low, 0) - s.fun) < 1e-6, (low, s.fun)
        if s.fun / 2 / pi < best[0] - 1e-9:
            best = (float(s.fun / 2 / pi), float(x), {**{t: f"{pairs[t]} x {m * np.exp(-z / pairs[t]):.0e}" for t, z in zip(names, s.x, strict=False)},
                    **{"vector " + t: f"{m * np.exp(-z):.0e}" for t, z in zip(vecs, s.x[len(names):-1], strict=True)}})
    return best


def fewest(pairs, vecs, ms_, colour=0., below=False, limit=.5, fix=None):
    """(copies, miss, x, masses). The broken vectors count as one lowered copy each. fix = {type: least number lowered}."""
    best = (99, 99.)
    for x in XS:
        m, r, names, a, top, v, lv = setup(pairs, vecs, x, ms_, colour, below)
        n = np.array([pairs[t] for t in names] + [1] * v.shape[1])
        g, top, tags = np.c_[a, v], np.r_[top, np.full(v.shape[1], lv)], names + ["vector " + t for t in vecs]
        k, o = len(n), np.ones((3, 1))
        cons = [LinearConstraint(np.hstack([g, np.zeros((3, k)), -o]), -np.inf, r), LinearConstraint(np.hstack([g, np.zeros((3, k)), o]), r, np.inf),
                LinearConstraint(np.hstack([np.eye(k), -np.diag(top), np.zeros((k, 1))]), -np.inf, 0)]
        lo = np.array([(fix or {}).get(t, 0) for t in tags])
        s = milp(np.r_[np.zeros(k), np.ones(k), 1e-3], integrality=np.r_[np.zeros(k), np.ones(k), 0], constraints=cons,
                 bounds=Bounds(np.r_[np.zeros(k), lo, 0], np.r_[n * top, n, limit * 2 * pi]))
        if s.success:
            j = np.round(s.x[k:-1]).astype(int)
            got = (int(j.sum()), float(s.x[-1] / 2 / pi), float(x), {t: f"{q} x {m * np.exp(-z / q):.0e}" for t, q, z in zip(tags, j, s.x, strict=False) if q})
            best = min(best, got, key=lambda z: z[:2])
    return best if best[0] < 99 else None


def main(src, out):
    data, res = json.load(open(src, encoding="utf8")), []
    w = np.array([2, 3, -3])
    print("weights (2, 3, -3):", {t: round(float(w @ v), 6) for t, v in DB.items()}, "k", w @ K, "superpartners", w @ SUSY)
    data = [{"content": "28", "pairs": C28, "vectors": []}, *data]
    for c in data:
        p, vec = dict(c["pairs"]), c["vectors"]
        for t in vec:
            p[t] -= 1
            assert p[t] >= 0, (c["content"], t)
        rec = {"content": c["content"], "pairs after breaking": p, "extra vectors": vec, "number of pairs": sum(p.values())}
        for ms_ in (1e3, 1e10, 1e12):
            q = rec[f"m_S {ms_:.0e}"] = {"nothing lowered": least_miss(p, [], ms_, free=False)}
            for tag, col in (("colour free", 2.5e3), ("d, u >= 1e16", "d, u"), ("colour >= 1e16", 1e16)):
                for vt in ([], vec) if vec else ([],):
                    pp = p | {"d": p["d"] - 3} if vt == ["L"] else p
                    a, b = least_miss(pp, vt, ms_, col), None
                    if a[0] <= .5:
                        b = fewest(pp, vt, ms_, col)
                    q[tag + (", vectors free" if vt else "")] = {"every copy free": a, "fewest copies": b}
            if ms_ > 1e3:
                q["fermions below m_S, colour free"] = {"every copy free": least_miss(p, [], ms_, 0, True), "fewest copies": fewest(p, [], ms_, 0, True)}
        res.append(rec)
        print(c["content"], rec["number of pairs"], p, "vectors", vec)
        for k, q in rec.items():
            if k.startswith("m_S"):
                print("  ", k, "none", round(q["nothing lowered"][0], 2), *(f"| {t}: {v['every copy free'][0]:.2f} {v['fewest copies'] and v['fewest copies'][:1] + v['fewest copies'][3:]}"
                                                                         for t, v in q.items() if isinstance(v, dict)), flush=True)
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        json.dump(res, fo, indent=0)
        fo.write("\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
