# ruff: noqa: E501
"""Which entries of the mass and Yukawa matrices can exist with ANY number of vevs? (triality-bounds, files of triality_bounds_terms.py.)

A term F1 F2 (F3) v_1 ... v_k needs sum q = 0 and m_i = - sum r_B - 1 >= 0 in the three planes. If integers y (22 charges) and n_i >= 0 exist with y.q_v + n.r_v >= 0 for every invariant vev and
y.(q_1 + q_2 (+ q_3)) + n.(r_1 + r_2 (+ r_3) + 1) > 0, the term does not exist at any order, for any set of vevs with the symmetry. The integers are found by a linear programme, made
rational and checked with exact arithmetic, so `never` is exact. `open`: no such integers; the least number of vevs allowed by charges and the three m_i alone (integer programme, floating point) is given.
Matching with every entry that is not `never`: `missing at any order` is exact too. Same reductions as triality_bounds_exact.py (any mixture of light Higgses).
Run: python FILE OUT.json FILE.json ...
"""

import json
import sys
from fractions import Fraction as Fr
from math import gcd, lcm

import numpy as np
import triality_bounds_exact as tb
from scipy.optimize import Bounds, LinearConstraint, linprog, milp


def kernel(rows, n):
    """(rows, pivots) of the reduced echelon form."""
    base, piv = [], []
    for v in rows:
        for b, p in zip(base, piv, strict=True):
            if v[p]:
                v = [x - v[p] * w for x, w in zip(v, b, strict=True)]
        p = next((k for k in range(n) if v[k]), None)
        if p is None:
            continue
        v = [x / v[p] for x in v]
        for j, b in enumerate(base):
            if b[p]:
                base[j] = [x - b[p] * w for x, w in zip(b, v, strict=True)]
        base.append(v)
        piv.append(p)
    return base, piv


def certificate(a, b):
    """Integers w with a w >= 0 (all rows), last three >= 0, b w > 0; None if the linear programme has none, False if it could not be made exact."""
    n, af = len(b), np.array(a, float)
    sc = np.maximum(1, np.maximum(np.abs(af).max(0), np.abs(np.array(b, float))))
    af, bf = af / sc, np.array(b, float) / sc
    z = linprog(-bf, A_ub=-af, b_ub=np.zeros(len(af)), bounds=[*[(-1, 1)] * (n - 3), *[(0, 1)] * 3], method="highs")
    if z.status or -z.fun < 1e-9:
        return None
    zero = [[Fr(v) for v in a[i]] for i in np.flatnonzero(np.abs(af @ z.x) < 1e-9)] + [[Fr(int(k == j)) for k in range(n)] for j in range(n - 3, n) if z.x[j] < 1e-9]
    base, piv = kernel(zero, n)
    y0 = z.x / sc
    y0 = y0 / np.abs(y0).max()
    for den in (10, 10**3, 10**5, 10**7, 10**9, 10**12):
        t = [Fr(0)] * n
        for k in range(n):
            if k not in piv:
                t[k] = Fr(float(y0[k])).limit_denominator(den)
        for r, p in zip(base, piv, strict=True):
            t[p] = -sum((r[k] * t[k] for k in range(n) if k not in piv), Fr(0))
        m = lcm(*(v.denominator for v in t))
        w = [int(v * m) for v in t]
        c = gcd(*w) or 1
        w = [v // c for v in w]
        if check(a, b, w):
            return w
    return False


def check(a, b, w):
    return all(sum(x * y for x, y in zip(r, w, strict=True)) >= 0 for r in a) and min(w[-3:]) >= 0 and sum(x * y for x, y in zip(b, w, strict=True)) > 0


def shortest(a, b):
    """Least number of vevs with zero total charge and integer m_i >= 0: other rules not asked."""
    a, b = np.array(a, float), np.array(b, float)
    n, sc = len(a), np.maximum(1, np.abs(np.array(a, float)).max(0))
    q = np.c_[(a[:, :-3] / sc[:-3]).T, np.zeros((a.shape[1] - 3, 3))]
    r = np.c_[a[:, -3:].T / 6, np.eye(3)]
    z = milp(np.r_[np.ones(n), np.zeros(3)], integrality=np.ones(n + 3), bounds=Bounds(0, np.r_[np.full(n, 40), np.full(3, 60)]), options={"time_limit": 60},
             constraints=[LinearConstraint(q, -b[:-3] / sc[:-3], -b[:-3] / sc[:-3]), LinearConstraint(r, -b[-3:] / 6, -b[-3:] / 6)])
    return None if z.x is None else round(z.fun)


def main(out, *files):
    res = []
    for path in files:
        p = tb.Problem(path)
        r = p.r
        mod = [n for _, n in r["chi"]]
        a = [[*q, *v] for q, v in zip(r["q"], r["r"], strict=True)]
        ok = lambda ids, r=r, mod=mod: all(sum(r["phase"][i][k] for i in ids) % n == 0 for k, n in enumerate(mod))  # noqa: E731

        def total(ids, r=r):
            z = [[*q, *v] for q, v in (r["charge"][i] for i in ids)]
            return [sum(c) + (6 if k >= len(z[0]) - 3 else 0) for k, c in enumerate(zip(*z, strict=True))]

        t, every, cert, bad = r["types"], {}, {}, 0
        trip = [(x, y, h) for x in t["Q"] for y in t["u"] for h in r["Hu"]] + [(x, y, h) for x in t["Q"] for y in t["d"] for h in r["Hd"]] + [(x, y, h) for x in t["L"] for y in t["e"] for h in r["Hd"] if x != h]
        pair = [(x, y) for u, v in (("Qb", "Q"), ("ub", "u"), ("db", "d"), ("eb", "e"), ("Hu", "L")) for x in t[u] for y in t[v]]
        for ids in (*pair, *trip):
            if not ok(ids):
                continue
            if ids in p.ent:
                every[ids] = min(o for o, _ in p.ent[ids])
                continue
            b = total(ids)
            w = certificate(a, b)
            if w:
                cert[ids] = w
            else:
                bad += w is False
                every[ids] = None
        print(r["key"], r["class"], "fields", p.n, "entries by symmetry", len(every) + len(cert), "never at any order", len(cert), "exact certificates failed", bad, flush=True)
        q = tb.Problem(path)
        q.ent = {k: [[0, 0]] for k in every}
        rec = {"key": r["key"], "class": r["class"], "never": {" ".join(k): w for k, w in cert.items()}, "tops": {}}
        for top in p.tops:
            miss = {}
            for name, rows, cols, e, want in q.need(top, tb.ALL, 99, 99):
                live = {}
                for (x, y), z in e.items():
                    if z:
                        live.setdefault(x, []).append(y)
                miss[name] = want - tb.matching(live, rows, set(cols))
            rec["tops"][" ".join(top)] = {k: v for k, v in miss.items() if v > 0}
            print("   top", top, "missing at any order", rec["tops"][" ".join(top)], flush=True)
        rec["open"] = {" ".join(k): shortest(a, total(k)) for k, v in every.items() if v is None and len(k) == 2}
        print("   mass entries not found up to", r["K"][0], "and not excluded: least number of vevs by charges", rec["open"], flush=True)
        res.append(rec)
    json.dump(res, open(out, "w", encoding="utf8", newline="\n"), separators=(",", ":"))


if __name__ == "__main__":
    main(*sys.argv[1:])
