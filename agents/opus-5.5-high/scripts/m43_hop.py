# ruff: noqa: E501, E741
r"""Longer search with the aim of m43_proton.py: random corners of D = 0, then jumps from the best points  (task m43-proton, step 1)

SET: dense (as many values on as possible, no lone cubic F term) or a seed of the costs of m43_proton.py.  WEIGHT 0.3 of the proton rows; WEIGHT 0: forces alone (control).
Run: python FILE OUT.json WINDOW.json log10_m_S FREE SECONDS SET SEED WEIGHT [START.json ...]
"""
import json
import sys
import time

import numpy as np
from guarded_build_sets import recentre
from guarded_build_sizes import LO, flat
from m43_proton import Bound, Couplings, String, ascend, record
from scipy.optimize import linprog

if __name__ == "__main__":
    a = sys.argv
    lms, free, T, sset, seed, W = float(a[3]), float(a[4]), float(a[5]), int(a[6].replace("dense", "0")), int(a[7]), float(a[8])
    S, ms, t0 = String(a[2]), 10**lms, time.time()
    cost = -np.ones(len(S.s.on)) if not sset else -np.random.default_rng(sset).uniform(0, 1, len(S.s.on))
    on, _ = S.s.solve(off=S.kill, limit=30, cost=cost)
    K, C, n, rng = Bound(S, on, 5), Couplings(S, on, 5), len(on), np.random.default_rng(seed)
    F = flat(S.M, on)
    A, b = F @ S.M.P[on].T, -F @ S.M.P.sum(0) / 12
    R = np.array([recentre(S.M, on)[f] for f in on])
    pool, res, k = [], [], 0

    def corner(p=.5):
        return linprog(rng.normal(size=n) * (rng.random(n) < p), A_eq=A, b_eq=b, bounds=[(LO, 6)] * n).x

    def add(o):
        pool.append((o[0], o[3]))
        pool.sort(key=lambda t: t[0])
        del pool[6:]
        if o[0] <= pool[0][0] and (not res or o[0] < res[0]["total"] - 1e-3):
            res.insert(0, {"total": o[0], "set": a[6], "seed": [seed, k], "aim free": free, "weight": W, "top share": K.share(o[3])[0]} | record(S, on, o, ms, 5))
            json.dump(res, open(a[1], "w"), separators=(",", ":"))
            r = res[0]
            print(k, round(time.time() - t0), round(o[0], 3), "share", round(r["top share"], 2), "error", [e[0] for e in r["error (free 1, 3, 10)"]], "viol", r["violations, factors (M_d floor, exchange QQQL, exchange uude, direct)"], "M_d", r["M_d even"], "a b", r["a b"], "values, free scales", r["values above 1e-6, free scales"], {q: v for q, v in r["masses"].items() if not q.startswith("(1,1) 3")}, flush=True)
    for f in a[9:]:
        for o in json.load(open(f))[:3]:
            X = np.array([o["X"].get(str(i), LO) for i in on])
            z = linprog(np.r_[np.zeros(n), np.ones(n)], A_eq=np.c_[A, np.zeros_like(A)], b_eq=b, A_ub=np.block([[np.eye(n), -np.eye(n)], [-np.eye(n), -np.eye(n)]]), b_ub=np.r_[X, -X], bounds=[(LO, 6)] * n + [(0, None)] * n)
            if z.status == 0:
                add(ascend(S.M, on, K, C, S.kY, ms, free, X=np.clip(z.x[:n], LO, 6), weight=W))
    while time.time() - t0 < T and not (res and res[0]["total"] < 1e-3):
        k += 1
        if k <= 15 or len(pool) < 3:
            X = .9 * sum(corner() for _ in range(3)) / 3 + .1 * R
        else:
            t = 10**rng.uniform(-2.5, -.2)
            X = (1 - t) * pool[min(int(rng.exponential(1.)), len(pool) - 1)][1] + t * corner()
        add(ascend(S.M, on, K, C, S.kY, ms, free, X=X, weight=W))
    print("tries", k, "best", [round(p[0], 3) for p in pool], flush=True)
