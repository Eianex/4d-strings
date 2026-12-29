# ruff: noqa: E501, E741
r"""The relation of mass_relation.py on real strings, with values whose charges are independent  (task mass-relation, step 1)

Strings: M38 and V (18,12,72,15,52,3) (k_Y = 5/3), M37 (5/3), M34 (31/15), the k_Y = 2 daughter of M31.  Values: a corner of D = 0 inside a stored set of colour24_sets.json (seed 0, the largest corner of 300 draws; it may leave some U(1)s whole, which lambda does not see).
A corner of a linear system has independent charges, so lambda exists.  Checks, none of which uses the algebra of the report:
 a  every allowed mass term of two charged fields with up to four of these values has the size exp(-lambda(pair)), whatever the monomial;
 b  light fields: any three Q, u, d, L, e, one Hu, one Hd (20 draws);  everything else heavy, in pairs by anticolour, weak and Y;  the forces are run at one loop from the string (x = 20, exact k_Y) down to 1e9 GeV with every pair at its lambda mass
    (a formal mass: it can lie above M);  then k_Y is read back from the forces at 1e9 GeV, mu and the three determinants only;
 c  F3: sum X ln(1/v) against the colour sum.
Run: python FILE OUT.json
"""
import json
import sys

import numpy as np
from colour24_test import Terms, rows
from forces_filter_parity import load
from scipy.optimize import linprog

BM = np.array([11., 1, -3])


def corner(M, on, rng):
    """D = 0, X >= 0, sum X p = - A / 12, one corner: {field: X}, or None."""
    P = M.P[on]
    _, s, vt = np.linalg.svd(np.vstack([P, M.P.sum(0) / 12]), full_matrices=False)
    B = vt[s > 1e-7]
    b = -(M.P.sum(0) / 12) @ B.T
    r = linprog(rng.uniform(.5, 1.5, len(on)), A_eq=(P @ B.T).T, b_eq=b, bounds=[(0, 8)] * len(on), method="highs-ds")
    if r.status:
        return None
    return {i: float(x) for i, x in zip(on, r.x, strict=True) if x > 1e-7}


def one(row, r, best):
    M = load(r)
    a, P, kY = M.at, M.P, r["kY"]
    on = sorted([int(i) for i in (*best["large"], *best["small"])])
    rng, full = np.random.default_rng(0), int(np.linalg.matrix_rank(P[on], tol=1e-6))
    good = None
    for _ in range(300):
        X = corner(M, on, rng)
        if X is None:
            break
        k = np.linalg.matrix_rank(P[list(X)], tol=1e-6)
        if k == len(X) and (good is None or len(X) > len(good)):
            good = X
        if good and len(good) == full:
            break
    out = {"row": row, "V": r.get("V"), "k_Y": kY, "stored set: values, rank": [len(on), full]}
    if not good:
        return out | {"corner": None}
    X, f = good, list(good)
    x = 20.
    g = (4 * np.pi / x)**.5
    lv = np.log(.317 * g * np.sqrt(list(X.values())))
    Lam = np.linalg.pinv(P[f]) @ lv
    lam = P @ Lam                                                        # lambda of every field; parts of unbroken charges are zero
    out["corner: values, rank"] = [len(f), int(np.linalg.matrix_rank(P[f], tol=1e-6))]
    out["error of lambda(p_i) = ln v_i"] = float(np.abs(lam[f] - lv).max())
    out["X"] = [round(v, 3) for v in X.values()]
    # a: allowed terms
    T, n, w = Terms(M, f, 4), 0, 0.
    ln = dict(zip(f, lv, strict=True))
    for A, B in ((a["d"], a["~d"]), (a["u"], a["~u"]), (a["L-"], a["Hu-"]), (a["e"], a["~e"])):
        for i in A:
            for j in B:
                if A is a["L-"]:                                          # both lists name one weight of the doublet: the other component for the second
                    j = int(np.flatnonzero((np.abs(P - P[j] - M.w[0]).max(1) < 1e-6) & (np.abs(M.k - M.k[j]).max(1) < 1e-6) & (np.abs(M.h - M.h[j]).max(1) < 1e-6))[0])
                for t in T((int(i), int(j))).values():
                    for m in t:
                        n, w = n + 1, max(w, abs(sum(ln[q] for q in m) + lam[i] + lam[j]))
    out["a: mass terms, largest error of ln(mass)"] = [n, float(w)]
    # index sums from the weights of the fields themselves
    c, wk, y = np.round(P @ M.c.T).astype(int), np.round(P @ M.w[0]).astype(int), P @ M.Y
    col = [(c == (1, 0)).all(1), (c == (-1, 0)).all(1)]
    tot = np.array([(2 * y**2 * lam).sum(), lam[wk == 1].sum(), lam[col[0]].sum() + lam[col[1]].sum()])
    A = P.sum(0) @ Lam / 12
    out["index sums / level - A / 12"] = [float(v) for v in tot / [kY, 1, 1] - A]
    out["c: A / 12 + sum X ln(1/v)"] = float(A - sum(v * -ln[i] for i, v in X.items()))
    err = 0.
    lt = np.log(5.27e17 * g / 1e9)
    for _ in range(20):
        s = {q: rng.choice(a[q], 3, replace=False) for q in ("Q+", "u", "d", "L-", "e")}
        hu = rng.choice(a["Hu-"])
        hd = rng.choice([i for i in a["L-"] if i not in s["L-"]])
        l = {q: float(lam[v].sum()) for q, v in s.items()}
        U, D, E, h = l["Q+"] + l["u"] + 3 * lam[hu], l["Q+"] + l["d"] + 3 * lam[hd], l["L-"] + l["e"] + 3 * lam[hd], lam[hu] + lam[hd]
        light = np.array([l["Q+"] / 3 + 8 / 3 * l["u"] + 2 / 3 * l["d"] + l["L-"] + 2 * l["e"] + h, 3 * l["Q+"] + l["L-"] + h, 2 * l["Q+"] + l["u"] + l["d"]])
        # forces: 2 pi / alpha_a(1e9) = 2 pi k x + b ln(M / 1e9) + sum over the pairs of index ln(M / mass)
        G = 2 * np.pi * x * np.array([kY, 1, 1]) + BM * lt + (tot - light)
        P3, Pem = G[2] - BM[2] * lt, G[0] + G[1] - (BM[0] + BM[1]) * lt
        k = (8 / 3 * U + 2 / 3 * D + 2 * E - 6 * h + Pem) / (U + D - 3 * h + P3) - 1
        err = max(err, abs(k - kY))
    out["b: k_Y read back, largest error in 20 choices of the light fields"] = float(err)
    return out


if __name__ == "__main__":
    R, D, res, seen = rows(), json.load(open("../data/colour24_sets.json")), [], set()
    for l in D.values():
        for e in l:
            if e["row"] in (1, 3, 7, 10, 39) and e["best"] and e["row"] not in seen:
                z = one(e["row"], R[e["row"]][0], e["best"])
                print(json.dumps(z), flush=True)
                res.append(z)
                if z.get("X"):
                    seen.add(e["row"])
    json.dump(res, open(sys.argv[1], "w"), indent=0)
