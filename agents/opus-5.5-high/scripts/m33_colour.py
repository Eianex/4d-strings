# ruff: noqa: E501, E741
"""How many coloured extra pairs must be heavy in M33, for the parities that keep the top light, and what that does to the forces  (task m33-base; after m34_colour.py)

Integer programme: D = 0 with the anomalous U(1), no lonely term in the cubic F equations, no product that takes the top out of the light Higgs, a field is off or has X >= X0.
Least size of a cover (rows + columns) of the mass terms of at most two values (three for the pairs of hypercharge 1/6) = least number of coloured pairs with such a mass.
Then the largest m_S for which the forces meet when h coloured pairs weigh at least M, every other mass free.
Run: python m33_colour.py CLASSES.json OUT.json      (CLASSES: [[z, ...], ...], one parity for each class)
"""
import json
import sys

import numpy as np
from m32_forces import KIND, bare, top
from m33_forces import KY
from m33_orders import Setting, Terms
from m33_parities import TOP
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import coo_matrix

X0 = .1


class Prog:
    def __init__(self, S, E, W3, xmax=30.):
        s, n = S.s, len(E)
        self.E, self.n, self.nv, self.y, self.rows, self.xmax = E, n, 2 * n, {}, [], xmax
        self.at = {f: i for i, f in enumerate(E)}
        A = s.P.sum(0)
        w = np.linalg.svd(np.vstack([s.P[E], A]), full_matrices=False)
        B = w[2][w[1] > 1e-6]
        q, b = s.P[E] @ B.T, -B @ A / 12
        for j in range(len(b)):
            self.add({n + i: q[i, j] for i in range(n)}, b[j], b[j])
        for i in range(n):
            self.add({n + i: 1, i: -xmax}, -np.inf, 0)
            self.add({n + i: 1, i: -X0}, 0, np.inf)
        F = {}
        for m in W3:
            for k in m:
                r = list(m)
                r.remove(k)
                if set(r) <= set(E):
                    F.setdefault(k, set()).add(tuple(sorted(r)))
        for ms in F.values():
            for m in ms:
                self.add({**{self.mono(x): 1 for x in ms if x != m}, self.mono(m): -1}, 0, np.inf)

    def add(self, d, a, c):
        self.rows.append((d, a, c))

    def new(self):
        self.nv += 1
        return self.nv - 1

    def mono(self, m):
        m = tuple(sorted(set(m)))
        if len(m) == 1:
            return self.at[m[0]]
        if m not in self.y:
            self.y[m] = y = self.new()
            for f in m:
                self.add({y: 1, self.at[f]: -1}, -np.inf, 0)
            self.add({y: -1, **{self.at[f]: 1 for f in m}}, -np.inf, len(m) - 1)
        return self.y[m]

    def never(self, m):
        self.add({self.mono(m): 1}, 0, 0)

    def solve(self, cost, limit=100):
        r = [(a, k, v) for a, (d, _, _) in enumerate(self.rows) for k, v in d.items()]
        M = coo_matrix(([t[2] for t in r], ([t[0] for t in r], [t[1] for t in r])), shape=(len(self.rows), self.nv)).tocsr()
        ub, integ, c = np.ones(self.nv), np.ones(self.nv), np.zeros(self.nv)
        ub[self.n:2 * self.n], integ[self.n:2 * self.n] = self.xmax, 0
        for k, v in cost.items():
            c[k] = v
        z = milp(c, constraints=LinearConstraint(M, [x[1] for x in self.rows], [x[2] for x in self.rows]), integrality=integ, bounds=Bounds(0, ub), options={"time_limit": limit})
        X = None if z.x is None else {self.E[i]: round(float(z.x[self.n + i]), 2) for i in range(self.n) if z.x[i] > .5}
        return z.status, None if z.x is None else z.fun, z.mip_dual_bound, X


def coloured(S, T, top_=2, x=True):
    s, out = S.s, {}
    L = [(a, b, top_) for a in S.fields("d") for b in S.fields("~d")]
    L += [(a, b, top_ + 1) for a in s.comp(("3", 1, 1), (1, 0), 0) for b in s.comp(("3b", 1, -1), (-1, 0), 0)] if x else []
    for a, b, n in L:
        if S.odd[a] == S.odd[b]:
            m = [m for l in T.coupled((a, b), 0, False, n).values() for m in l]
            if m:
                out[a, b] = m
    return out


def largest(h, M, err=.5):
    """Largest m_S (GeV) with miss below err when h of the five coloured pairs (d first) weigh at least M; 0 if none."""
    con = [("d", min(h, 3), True), ("3(1/6)", max(h - 3, 0), True), ("d", 3 - min(h, 3), False), ("3(1/6)", 2 - max(h - 3, 0), False), ("H", 4, False), ("2(0)", 8, False), ("3/6", 32, False)]
    con = [c for c in con if c[1]]
    K = np.array([KIND[k] for k, _, _ in con])

    def miss(ms):
        best = 9e9
        for x in np.arange(1, 40, .25):
            r = bare(x, ms) - x * np.array([KY, 1, 1])
            b = [(0, n * max(0, np.log(top(x) / (max(M, ms) if f else ms))) / 2 / np.pi) for _, n, f in con]
            best = min(best, linprog(np.r_[np.zeros(len(con)), 1], A_ub=np.c_[np.vstack([K.T, -K.T]), -np.ones(6)], b_ub=np.r_[r, -r], bounds=[*b, (0, None)]).fun)
        return best
    lo, hi = 3., 12.
    if miss(10**lo) > err:
        return 0.
    while hi - lo > .05:
        m = (lo + hi) / 2
        lo, hi = (m, hi) if miss(10**m) < err else (lo, m)
    return float(f"{10**lo:.2g}")


if __name__ == "__main__":
    out = {"forces": {}}
    for h in range(6):
        for M in (1e14, 1e15, 1e16, 1e17):
            out["forces"][f"{h} pairs at {M:.0e}"] = largest(h, M)
        print(h, "coloured pairs at 1e14, 1e15, 1e16, 1e17 GeV: largest m_S", [f"{out['forces'][f'{h} pairs at {M:.0e}']:.1e}" for M in (1e14, 1e15, 1e16, 1e17)], flush=True)
    for z, *_ in json.load(open(sys.argv[1])):
        S = Setting("M33", z)
        E = S.neutral(keep={"none": np.zeros((1, S.w))})
        T = Terms(S, S.fields("N"), 3)
        W3 = [m for m in T.coupled((), lo=3)[3] if sum(S.odd[f] for f in m) == 0]
        T = Terms(S, E, 3)
        r = {}
        for nm, x in (("d pairs", False), ("d and 1/6 pairs", True)):
            p = Prog(S, E, W3)
            for j, m in TOP:
                if not S.odd[j] and set(m) <= set(E):
                    p.never(m)
            C, v = coloured(S, T, 2, x), {}
            for (a, b), ms in C.items():
                ra, cb = v.setdefault(("r", a), p.new()), v.setdefault(("c", b), p.new())
                for m in ms:
                    p.add({p.mono(m): -1, ra: 1, cb: 1}, 0, np.inf)
            st, val, bound, X = p.solve(dict.fromkeys(v.values(), 1.))
            r[nm] = {"status": st, "least number heavy": val, "bound": bound, "X": X}
        out[str(z)] = r
        print("Hd even", S.fields("Hd", 0), "neutral", len(E), {k: (v["status"], v["least number heavy"], v["bound"]) for k, v in r.items()}, r["d and 1/6 pairs"]["X"], flush=True)
        json.dump(out, open(sys.argv[2], "w"), separators=(",", ":"))
