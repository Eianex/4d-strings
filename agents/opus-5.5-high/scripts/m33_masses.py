# ruff: noqa: E501, E741
"""Forces of M33 with the masses that the orders give, not free ones  (task m33-base, step 4)

Sets of values from m33_sets.search (several seeds).  X is recentred (largest least X with D = 0, X <= 6).  Size of a term: g x product of 0.317 g sqrt(X_i) x 1.94e17 g GeV, largest term in each entry of a mass matrix, up to 8 values by enumeration;
masses: differences of the best k-assignments.  The last seed of each class is the dense set (as many values on as possible, orders to 5).  SEEDS = 0: one set with the largest number of charge 1/2 pairs heavy.  Pairs without a term up to 8 values: free between m_S and the size of the smallest term found (0.2^9).  Then every mass may move by a factor FREE up or down.
Run: python m33_masses.py CLASSES.json OUT.json SEEDS INDEX ...
"""
import json
import sys

import numpy as np
from m32_forces import KIND, bare, top
from m33_forces import KY
from m33_orders import Setting, Terms
from m33_sets import search
from scipy.optimize import linear_sum_assignment, linprog

FREE, FAR, G0 = 10., .2**9, (4 * np.pi / 24)**.5


def recentre(S, on):
    s, A = S.s, S.s.P.sum(0)
    w = np.linalg.svd(np.vstack([s.P[on], A]), full_matrices=False)
    B = w[2][w[1] > 1e-6]
    n = len(on)
    r = linprog(np.r_[np.zeros(n), -1], A_eq=np.c_[(s.P[on] @ B.T).T, np.zeros(len(B))], b_eq=-B @ A / 12, A_ub=np.c_[-np.eye(n), np.ones(n)], b_ub=np.zeros(n), bounds=[(0, 6)] * n + [(0, None)])
    if r.status:
        r = linprog(np.r_[np.zeros(n), -1], A_eq=np.c_[(s.P[on] @ B.T).T, np.zeros(len(B))], b_eq=-B @ A / 12, A_ub=np.c_[-np.eye(n), np.ones(n)], b_ub=np.zeros(n))
    return dict(zip(on, map(float, r.x[:n]), strict=True)) if r.status == 0 else None


def masses(C):
    """Costs -> costs of the masses, heaviest first (differences of the best k-assignments)."""
    m, n = C.shape
    k0, t = min(m, n), [0.]
    big = 1e4
    for k in range(1, k0 + 1):
        T = np.full((m + n - k, m + n - k), 0.)
        T[:m, :n] = C
        T[m:, n:] = big
        a, b = linear_sum_assignment(T)
        t.append(float(T[a, b].sum()))
    return np.diff(t)


def study(S, X, top_=8):
    s, on = S.s, sorted(X)
    size = {f: .317 * G0 * X[f]**.5 for f in X}
    T = Terms(S, on, top_)
    far = -np.log(FAR)

    def cost(a, b):
        if S.odd[a] != S.odd[b]:
            return 1e3
        v = [np.prod([size[f] for f in m]) for ms in T.coupled((a, b)).values() for m in ms]
        return float(-np.log(max(v))) if v else 500.
    out = {}
    H = (S.fields("Hu"), S.fields("Hd"))
    kinds = {"d": (S.fields("d", 0), S.fields("~d", 0)), "3(1/6)": (s.comp(("3", 1, 1), (1, 0), 0), s.comp(("3b", 1, -1), (-1, 0), 0)), "2(0)": (s.comp(("1", 2, 0), (0, 0), 1), s.comp(("1", 2, 0), (0, 0), -1)), "3/6": (s.comp(("1", 1, 3), (0, 0), 0), s.comp(("1", 1, -3), (0, 0), 0)), "H even": tuple([i for i in h if not S.odd[i]] for h in H), "H odd": tuple([i for i in h if S.odd[i]] for h in H)}
    for k, (A, B) in kinds.items():
        c = np.array([[cost(a, b) for b in B] for a in A]).reshape(len(A), len(B))
        m = masses(c) if c.size else np.array([])
        out[k] = [float(np.exp(-x)) if x < 100 else None for x in m]
    light = out["H even"][-1:] if out["H even"] else []
    out["H"] = out["H even"][:-1] + out["H odd"]
    out["2(0)"] = out["2(0)"][::2]
    out["mu"] = light
    out["least size used for absent terms"] = float(np.exp(-far))
    # the light pair must contain the top doublets: cost of losing row a and column b
    A, B = kinds["H even"]
    c = np.minimum(np.array([[cost(a, b) for b in B] for a in A]), 200.)
    def rest(i, j):
        r = np.delete(np.delete(c, i, 0), j, 1)
        return r[linear_sum_assignment(r)].sum()
    e = np.array([[rest(i, j) for j in range(len(B))] for i in range(len(A))])
    out["light H_u"] = {a: float(f"{np.exp(-(x - e.min())):.1g}") for a, x in zip(A, e.min(1), strict=True)}
    out["light H_d"] = {b: float(f"{np.exp(-(x - e.min())):.1g}") for b, x in zip(B, e.min(0), strict=True)}
    return out


def miss(out, ms, free=FREE, loose=()):
    best = (9e9, 0)
    for x in np.arange(2, 40, .5):
        g = (4 * np.pi / x)**.5
        M0, rows, b = 1.94e17 * g * g, [], []
        t = lambda m, x=x: max(0., np.log(top(x) / min(max(m, ms), top(x))) / 2 / np.pi)       # noqa: E731
        for k in ("d", "3(1/6)", "2(0)", "3/6", "H"):
            lo = hi = 0.
            for m in out[k]:
                a, c = (M0 * m * free, M0 * m / free) if m else (M0 * FAR * free, ms)
                lo, hi = lo + t(a), hi + t(c)
            rows.append(KIND[k])
            b.append((lo, hi) if k not in loose else (0., len(out[k]) * t(ms)))
        K, r = np.array(rows), bare(x, ms) - x * np.array([KY, 1, 1])
        z = linprog(np.r_[np.zeros(len(b)), 1], A_ub=np.c_[np.vstack([K.T, -K.T]), -np.ones(6)], b_ub=np.r_[r, -r], bounds=[*b, (0, None)])
        best = min(best, (round(float(z.fun), 2), float(x)))
    return best


if __name__ == "__main__":
    C, res = json.load(open(sys.argv[1])), []
    for i in map(int, sys.argv[4:]):
        S = Setting("M33", C[i][0])
        E = S.neutral(keep={"none": np.zeros((1, S.w))})
        W3 = [m for m in Terms(S, S.fields("N"), 3).coupled((), lo=3)[3] if not any(S.odd[f] for f in m)]
        T3 = Terms(S, E, 3)
        for seed in range(int(sys.argv[3]) + 1):
            dense = seed == int(sys.argv[3])
            r = search(S, E, W3, T3, limit=40 if dense else 12, seed=seed, dense=dense, exotic=sys.argv[3] == "0")
            if "least number heavy" not in r:
                print("class", i, "seed", seed, r["status"], flush=True)
                continue
            X = recentre(S, sorted(r["X"])) or r["X"]
            o = study(S, X, 5 if dense else 8)
            o["dense"] = dense
            o |= {"class": i, "seed": seed, "Hd even": S.fields("Hd", 0), "cover": r["least number heavy"], "X": {k: round(v, 2) for k, v in X.items()}}
            o["miss, 1/alpha"] = {f"{ms:.0e}": miss(o, ms) for ms in (3e3, 1e7, 1e9, 1e10, 1e11)}
            o["miss at 1e10 with one kind free"] = {k: miss(o, 1e10, loose=(k,)) for k in ("d", "3(1/6)", "H", "2(0)", "3/6")} | {"colour": miss(o, 1e10, loose=("d", "3(1/6)")), "2(0)+3/6": miss(o, 1e10, loose=("2(0)", "3/6"))}
            res.append(o)
            print("class", i, "seed", seed, "cover", o["cover"], "X", o["X"], flush=True)
            for k in ("d", "3(1/6)", "H", "mu", "light H_u", "light H_d", "miss, 1/alpha", "miss at 1e10 with one kind free"):
                print("    ", k, o[k], flush=True)
            print("     (1,2)_0 without term", sum(m is None for m in o["2(0)"]), "charge 1/2 without term", sum(m is None for m in o["3/6"]), flush=True)
            json.dump(res, open(sys.argv[2], "w"), separators=(",", ":"))
