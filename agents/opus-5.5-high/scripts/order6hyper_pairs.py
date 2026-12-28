# ruff: noqa: E501, E731, E741
r"""At which degree does each extra pair find a mass term? (task order6-hyper; the forces need light Q pairs)
Same vacua as order6hyper_fcount.py: every neutral state of class 0 that D = 0 allows is switched on.  For every (field, antifield) the least number n of switched on states with  field antifield (switched on)^n  allowed by charges, sectors, half turn and 120 degree turns (whole-number programme).
Then, for n = 0, 1, 2 ..., the largest number of pairs that the allowed entries can join (matching).  It bounds from above the number of pairs with a mass at that degree: no coefficient is used.
Run: python FILE LIVE.json OUT.json
"""

import json
import sys
from fractions import Fraction as Fr

import numpy as np
import order6_close as K
import order6_residual as R
import order6_z3z3 as z
import order6hyper_class as solver
import order6hyper_forces as F
from order6_z33_top import spec
from order6_z36_end import prep
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

PAIRS = "at most this many pairs up to degree"
SK = np.array([(0, 0), *z.SEC])
MOD = (4, 3, 3, 9, 9)
FIELDS = {"Q": (1, 0, 1, 1), "u": (0, 1, 0, -4), "d": (0, 1, 0, 2), "L": (0, 0, 1, -3), "e": (0, 0, 0, 6)}


def least(M, b):
    """Least sum n with  M n + (multiples of the colour and weak roots) = b, last five rows modulo MOD."""
    k = M.shape[1]
    A = np.c_[M, np.r_[12 * K.T.T, np.zeros((5, 3))], np.r_[np.zeros((16, 5)), -np.diag(MOD)]]
    r = milp(np.r_[np.ones(k), np.zeros(8)], constraints=LinearConstraint(A, b, b), integrality=np.ones(k + 8), bounds=Bounds(np.r_[np.zeros(k), np.full(8, -400)], np.r_[np.full(k, 60), np.full(8, 400)]), options={"time_limit": 20})
    return None if r.x is None else int(round(r.x[:k].sum()))


def pairs(e, tries=8):
    P, _ = spec(*e["id"])
    a, b = e["id"][2:4]
    if e["id"][4]:
        a, b = -a, -b
    w, J, c, S, _, _ = R.model(P, a, b, ["0"] * 16)
    Y = np.array([float(Fr(q)) for q in e["Y"]])
    v = w @ Y
    den = next(q for q in range(1, 2000) if np.abs(v * q - np.rint(v * q)).max() < 1e-7)
    rows, sing, base = prep(w, J, c, S, Y * den, den)
    so, _ = solver.solve(rows, sing, base)
    G, Ks = so["G"], so["Ks"]
    while G.shape[1] < Ks.shape[1]:
        G = np.c_[np.repeat(G, 4, 0), np.tile(np.arange(4), len(G))]
    sv, sk, si = (np.array([s[i] for s in sing]) for i in range(3))
    V = (sk + G @ Ks.T) % 4
    m = J[si, 6]
    t = (w * J[:, 6][:, None]).sum(0) / 6
    full = np.c_[np.rint(2 * w), c, SK[J[:, 0]], J[:, 3:5]].astype(int)
    d, y = np.rint(w @ K.T.T / 6).astype(int), np.rint(v).astype(int)
    best, seen = None, set()
    for g in np.argsort(-((V == 0) * m).sum(1) + ((V == 2) * m).sum(1), kind="stable"):
        on = np.nonzero(V[g] == 0)[0]
        if on.tobytes() in seen:
            continue
        s, fi = K.support(sv[on] / 12, t)
        if not fi or np.linalg.matrix_rank(sv[on[s]]) != 12:
            continue
        seen.add(on.tobytes())
        M = np.unique(full[si[on[s]]], axis=0).T.astype(float)
        out, short = {}, 0
        for k, (p, q, r, x) in FIELDS.items():
            f1 = np.nonzero((d == (p, q, r)).all(1) & (y == x))[0]
            f2 = np.nonzero((d == (q, p, r)).all(1) & (y == -x))[0]
            f1, f2 = (np.array([i for i in z1 for _ in range(int(J[i, 6]))], int) for z1 in (f1, f2))
            if not len(f2):
                continue
            memo = {}
            D = np.full((len(f1), len(f2)), 999)
            for i, u in enumerate(f1):
                for j, u2 in enumerate(f2):
                    l = tuple((full[u] + full[u2]).tolist())
                    if l not in memo:
                        memo[l] = least(M, np.r_[np.zeros(16), 2, 0, 0, 3, 3] - np.array(l))
                    D[i, j] = 999 if memo[l] is None else memo[l]
            row = {}
            for n in sorted(set(D[D < 999].tolist())):
                h = int((maximum_bipartite_matching(csr_matrix(D <= n)) >= 0).sum())
                if h > max(row.values(), default=0):
                    row[n] = h
            out[k] = {"antifields": len(f2), PAIRS: {n + 2: h for n, h in row.items()}}
            short += len(f2) - max(row.values(), default=0) - (k == "L")            # one Higgs pair stays
        if best is None or short < best[0]:
            best = short, out
        if short == 0 or len(seen) >= tries:
            break
    return {"pairs without mass term (some are swallowed by heavy gauge bosons)": best[0], **best[1], "patterns tried": len(seen)}


def one_size(r, k, ms):
    """Heuristic: coefficients 1 and one size v for every switched on state, so mass = M_s v^n.  Least miss of the three 1/alpha over x and v: (miss, x, v)."""
    H = {}
    for p in FIELDS:
        old, H[p] = 0, []
        for n, h in r.get(p, {}).get(PAIRS, {}).items():
            H[p] += [int(n) - 2] * (h - old)
            old = h
    best = (99.0, None, None)
    for x in np.arange(1, 25.01, 0.25):
        inv, big = F.light(x, ms)
        cap = np.log(big / ms)
        for lv in np.arange(0.02, 8, 0.02):
            s = sum(F.SLOPE[p] / 2 / np.pi * sum(min(cap, n * lv) for n in l) for p, l in H.items())
            q = float(np.abs(inv - s - x * np.array([1, 1, k])).max())
            if q < best[0]:
                best = q, float(x), float(np.exp(-lv))
    return [round(q, 3) for q in best]


if __name__ == "__main__":
    with open(sys.argv[1]) as fh:
        L = json.load(fh)
    res = []
    for e in L:
        if e["pairs"]["Q"] < 1:
            continue
        r = {"id": e["id"], "group": e["group"], **pairs(e)}
        r["one size for all vevs, 1 TeV: miss, x, v"] = one_size(r, float(Fr(e["k_Y"])), 1e3)
        res.append(r)
        print(r["id"], r["group"], "short", r["pairs without mass term (some are swallowed by heavy gauge bosons)"], *((k, r[k]["antifields"], r[k][PAIRS]) for k in FIELDS if k in r), "one size", r["one size for all vevs, 1 TeV: miss, x, v"], flush=True)
        with open(sys.argv[2], "w") as fh:
            fh.write(json.dumps(res, separators=(",", ":")) + "\n")
