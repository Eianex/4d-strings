# ruff: noqa: E501, E731
r"""Pairs without a mass term up to six values: how large can the term of any order be, and do the forces still come near?  (task colour-24, step 1, last check of the best sets)

A mass term of any order with values n_i >= 0 must cancel the charges: sum n_i p_i = -(p_a + p_b).  Its size is prod (0.317 g sqrt(X_i))^n_i / (0.317 g), so the largest one is bounded by a linear programme over real n_i.
Then the free pairs of colour24_sets.py get (a) any mass up to 10 times that bound, (b) that bound within a factor 10, 100 or 1000.
Also: rank of the charges of the set against its number of values (equal: a rigid set, for which the sum rule of colour24_identity.py is exact).
Run: python FILE OUT.json SETS.json [LOOSE]
"""
import json
import sys

import numpy as np
from colour24_sets import Masses, kassign, rows
from colour24_test import Case
from forces_filter_rule import bare, top
from scipy.optimize import linprog


def costs(Z, large, eps, x):
    """[(cost, known order?)] of the pairs of every table; cost = -ln(mass / 1.94e17 g^2)."""
    C, on, g = Z.C, sorted([*large, *Z.small]), (4 * np.pi / x)**.5
    s = np.array([-np.log(.317 * g * (large[f]**.5 if f in large else eps)) for f in on])
    P, out = C.M.P, []
    for (_, A, B, m, _), old in zip(C.blocks, Z.costs(x, eps), strict=True):
        K = np.full((len(A), len(B)), 500.)
        for i, a in enumerate(A):
            for j, b in enumerate(B):
                z = linprog(np.maximum(s, 1e-3), A_eq=P[on].T, b_eq=-(P[a] + P[b]), bounds=(0, None))
                if z.status == 0:
                    K[i, j] = max(0., z.fun + np.log(.317 * g))
        new = kassign(K, m)
        out.append([(c, True) if c is not None else (float(n), False) for c, n in zip(old, new, strict=True)])
    return out


def miss(C, T, x, ms, far, free=10.):
    M0, M = 1.94e17 * 4 * np.pi / x, top(x)
    t = lambda m: max(0., np.log(M / min(max(m, ms), M)) / 2 / np.pi)
    b = []
    for c, B in zip(T, C.blocks, strict=True):
        lo = sum(t(M0 * np.exp(-z) * (free if k else far or free)) for z, k in c)
        hi = sum(t(M0 * np.exp(-z) / free) if k else t(M0 * np.exp(-z) / far) if far else t(ms) for z, k in c)
        b.append((B[4] * lo, B[4] * hi))
    r = bare(x, ms) - x * np.array([C.kY, 1, 1])
    z = linprog(np.r_[np.zeros(len(b)), 1], A_ub=np.c_[np.vstack([C.V.T, -C.V.T]), -np.ones(6)], b_ub=np.r_[r, -r], bounds=[*b, (0, None)])
    return round(float(z.fun), 2) if z.status == 0 else 99.


if __name__ == "__main__":
    R, res = rows(), []
    for s in json.load(open(sys.argv[2])):
        b = s["best"]
        if not b:
            continue
        C = Case(R[s["row"]][0] | ({"confining": []} if "LOOSE" in sys.argv else {}), {"z": s["z"], "ranks": s["ranks"]})
        L = {int(k): v for k, v in b["large"].items()}
        Z = Masses(C, L, b["small"])
        on, best = sorted([*L, *b["small"]]), {}
        for x in range(8, 30, 2):
            for eps in (b["miss, factor 10"][2],) if not b["small"] else (1e-1, 1e-2, 1e-3, 1e-4, 1e-6):
                T = costs(Z, L, eps, x)
                for nm, far in (("below the bound", None), ("factor 10", 10.), ("factor 100", 100.), ("factor 1000", 1000.)):
                    m = miss(C, T, x, b["m_S"], far)
                    if m < best.get(nm, (99.,))[0]:
                        best[nm] = (m, x, eps, {str(B[0]): [float(f"{1.94e17 * 4 * np.pi / x * np.exp(-z):.0e}") for z, k in c if not k] for B, c in zip(C.blocks, T, strict=True) if not all(k for _, k in c)})
        o = {"row": s["row"], "V": s["V"], "m_S": b["m_S"], "before": b["miss, factor 10"], "values": len(on), "rank": int(np.linalg.matrix_rank(C.M.P[on], tol=1e-6)), "after": best}
        res.append(o)
        print(o["row"], o["V"], o["m_S"], o["before"], o["values"], o["rank"], {k: v[:3] for k, v in best.items()}, flush=True)
        print("     ", best["factor 100"][3], flush=True)
        json.dump(res, open(sys.argv[1], "w"))
