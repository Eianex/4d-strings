# ruff: noqa: E501, E741
r"""M43: from the sets of few_values_m43.py, one value in and one out at a time with the number of free scales fixed  (task m42-few-values, step 3)

A set is allowed if D = 0 (Cartan part with every X >= 1e-3; no two components of a hidden multiplet that differ by a root), no lonely F term up to DEG fields, and no U(1) left.  All swaps of one field are listed; they are tried in random order.
Quick look: error at the recentred sizes and at the end of 12 steps; full sizes (60 steps) when it is near the best one.  Aim as in m43_proton: error of the forces with a factor 3, plus 0.3 x violations of the proton.
The least found, not a proved least one.
Run: M43_GAUGINO=3000 M43_HIGGSINO=3000 python FILE OUT.json WINDOW.json log10_m_S WHOLE DEG FREE SECONDS SEED START.json [START.json ...]
"""
import json
import sys
import time

import few_values as V
import numpy as np
from few_values_ilp import Few
from guarded_build_sets import Fields
from m43_proton import Bound, Couplings, String, ascend, record
from scipy.optimize import linprog


class Swap:
    def __init__(self, S, whole, deg):
        self.S, self.M = S, S.M
        self.F = Few(S.M, Fields(S.M, S.odd), S.odd, whole, deg=deg, off=S.kill)
        self.bad = {}
        for p in self.F.bad:
            a, b = p
            self.bad.setdefault(a, set()).add(b)
            self.bad.setdefault(b, set()).add(a)
        self.q, self.b, self.at, self.memo = self.F.q, self.F.b, self.F.at, {}

    def ok(self, on):
        """Sizes in the middle, or None."""
        s = set(on)
        if any(self.bad.get(f, set()) & s for f in on):
            return None
        for ms in self.F.F.values():
            if sum(set(m) <= s for m in ms) == 1:
                return None
        n, A = len(on), self.q[[self.at[f] for f in on]].T
        z = linprog(np.r_[np.zeros(n), -1], A_eq=np.c_[A, np.zeros(len(A))], b_eq=self.b, A_ub=np.c_[-np.eye(n), np.ones(n)], b_ub=np.zeros(n), bounds=[(0, 6)] * n + [(1e-3, None)])
        if z.status or len(self.F.directions(list(on))):
            return None
        return z.x[:n]

    def free(self, on):
        return len(on) - int(np.linalg.matrix_rank(self.M.P[list(on)], tol=1e-6))

    def value(self, on, ms, steps, start=None):
        k = (tuple(on), steps)
        if k in self.memo:
            return self.memo[k]
        X = self.ok(on) if start is None else start
        if X is None:
            return None
        S = self.S
        K = Bound(S, list(on), 5)
        if any(s[3] is None for s in K.at(np.clip(X, 1e-8, 6))):
            r = None
        else:
            r = ascend(self.M, list(on), K, Couplings(S, list(on), 5), S.kY, ms, 3., steps=steps, weight=.3, X=X)
        self.memo[k] = r
        return r


if __name__ == "__main__":
    a, t0, res = sys.argv, time.time(), []
    S, ms = String(a[2]), 10**float(a[3])
    W = Swap(S, [] if a[4] == "-" else [int(i) for i in a[4].split(",")], int(a[5]))
    g, T, rng = int(a[6]), float(a[7]), np.random.default_rng(int(a[8]))
    start = [o["on"] if isinstance(o["on"], list) else sorted(int(i) for i in o["X"]) for f in a[9:] for o in json.load(open(f))["sets"] if o.get("free scales", 99) == g or o.get("values above 1e-6, free scales", [0, 99])[1] == g]
    pool = []
    for on in start:
        b = W.value(tuple(sorted(on)), ms, 12)
        if b is not None:
            pool.append((b[0], tuple(sorted(on))))
    pool.sort()
    print(len(start), "starts", [round(p[0], 2) for p in pool], round(time.time() - t0), flush=True)
    done, best = set(), 9.
    while time.time() - t0 < T and pool:
        now = pool[min(int(rng.exponential(1.)), len(pool) - 1)][1]
        out = [f for f in W.F.C if f not in now]
        moves = [(f, h) for f in out for h in now]
        for i in rng.permutation(len(moves)):
            if time.time() - t0 > T:
                break
            f, h = moves[i]
            new = tuple(sorted({*now, f} - {h}))
            if new in done:
                continue
            done.add(new)
            if W.free(new) != g:
                continue
            b = W.value(new, ms, 12)
            if b is None:
                continue
            pool = sorted([*pool, (b[0], new)])[:8]
            if b[0] < pool[0][0] + .3:
                c = W.value(new, ms, 80, np.clip(b[3], 1e-8, 6))
                if c[0] < best - 1e-3:
                    best = c[0]
                    pool = sorted([*pool, (c[0], new)])[:8]
                    r = {"free scales": g, "on": list(new), "tried": len(done), "top share": Bound(S, list(new), 5).share(c[3])[0], "F equations with two terms or more": sum(any(set(m) <= set(new) for m in l) for l in W.F.F.values()), "roots of hidden groups whole": V.unbroken(S.M, list(new))[1]} | {k: v for k, v in record(S, list(new), c, ms, 5).items() if k != "on"}
                    res.insert(0, r)
                    print(round(time.time() - t0), "tried", len(done), "best", round(best, 3), r["error (free 1, 3, 10)"], "viol", r["violations, factors (M_d floor, exchange QQQL, exchange uude, direct)"], "share", round(r["top share"], 2), "F", r["F equations with two terms or more"], r["values above 1e-6, free scales"], list(new), flush=True)
                    json.dump({"sets": res}, open(a[1], "w"), separators=(",", ":"), default=float)
                    if best < .3:
                        break
                    if (b[0], new) == pool[0] or c[0] == pool[0][0]:
                        break                                           # go on from the better one
        else:
            pool = [p for p in pool if p[1] != now]
        if best < .3:
            break
    print("tried", len(done), "best", best, flush=True)
