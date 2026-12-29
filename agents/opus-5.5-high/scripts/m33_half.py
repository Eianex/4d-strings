# ruff: noqa: E501
"""Upper bound on the mean mass of the 32 pairs of charge 1/2 of M33 against what the forces ask  (task m33-base, step 4)

Every even neutral field on at X = 6 (D = 0 and F = 0 ignored, only the products that take the top away are off): k-th best assignment with the least order n of each entry, size 0.56^n of the unit 1.0e17 GeV (1/alpha = 24), orders to 3, order 4 taken for the rest.
Against it: least geometric mean of the 32 masses for which the forces meet (miss < 0.5) with EVERY other pair free, for each m_S.
Run: python m33_half.py CLASSES.json OUT.json
"""
import json
import sys

import numpy as np
from m32_forces import KIND, bare, top
from m33_forces import KY, N
from m33_orders import Setting, Terms
from m33_parities import TOP
from scipy.optimize import linear_sum_assignment, linprog


def asked(ms, err=.5):
    M, c, best = np.array([KIND[k] for k in N]), np.array(list(N.values()), float), 9e99
    j = list(N).index("3/6")
    for x in np.arange(1, 40, .25):
        t, r = np.log(top(x) / ms) / 2 / np.pi, bare(x, ms) - x * np.array([KY, 1, 1])
        z = linprog(-np.eye(len(N))[j], A_ub=np.vstack([M.T, -M.T]), b_ub=np.r_[r + err, -r + err], bounds=[(0, a * t) for a in c])
        if z.status == 0:
            best = min(best, float(top(x) * np.exp(2 * np.pi * z.fun / c[j])))
    return best


if __name__ == "__main__":
    out = {"asked (GeV)": {f"{ms:.0e}": float(f"{asked(ms):.2g}") for ms in (3e3, 1e7, 1e8, 1e9, 1e10, 1e11)}, "classes": []}
    print(out)
    for z, _ in json.load(open(sys.argv[1])):
        S = Setting("M33", z)
        off = {m[0] for j, m in TOP if not S.odd[j] and len(m) == 1}
        T = Terms(S, [f for f in S.neutral(keep={"none": np.zeros((1, S.w))}) if f not in off], 3)
        A, B = S.s.comp(("1", 1, 3), (0, 0), 0), S.s.comp(("1", 1, -3), (0, 0), 0)
        L = np.array([[(T.least((a, b)) or 4) if S.odd[a] == S.odd[b] else 99 for b in B] for a in A])
        i, j = linear_sum_assignment(L)
        n = [int((L[i, j] == k).sum()) for k in (1, 2, 3, 4)]
        out["classes"].append({"z": z, "pairs with least order 1, 2, 3, 4 or more": n, "mean (GeV)": float(f"{1e17 * .56**(L[i, j].mean()):.2g}")})
        print(out["classes"][-1], flush=True)
        json.dump(out, open(sys.argv[2], "w"), indent=0)
