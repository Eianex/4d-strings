# ruff: noqa: E501, E741
r"""Least number of values more than independent charges, as an integer programme  (task m42-few-values)

One variable y_i (on / off) and one size X_i (FLOOR y_i <= X_i <= 6 y_i) for every even neutral field that is a singlet of the hidden groups kept whole.
  D = 0: Cartan part exact and linear;  the rest: two components of one hidden multiplet that differ by a root are not on together (enough, and needed when charges are independent);
  F = 0: no term of W up to DEG fields stands alone in the F equation of any even neutral field;
  no U(1) left: cuts added while one is left ('at least so many fields charged under it'), so the rank R of the charges is the largest one.
Aim: least number of values n.  Free scales = n - R.  HiGHS proves the optimum of each programme; the cuts are necessary conditions as long as no larger hidden group than the ones asked for stays whole, so the last optimum is the minimum in that class.
"""
import itertools

import few_values as V
import numpy as np
from m33_orders import Terms
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


class Few:
    def __init__(self, M, E, odd, whole=(), deg=3, floor=.01, xmax=6., off=(), clash=True):
        self.M, self.E, self.odd, self.whole = M, E, odd, list(whole)
        self.N = [int(i) for i in M.at["N"] if not odd[i]]
        self.C = [i for i in self.N if i not in off and all(np.abs(M.al[k][1] @ M.P[i]).max() < 1e-6 for k in whole)]
        self.at = {f: i for i, f in enumerate(self.C)}
        self.n = n = len(self.C)
        self.nv, self.rows, self.lo, self.hi, self.y = 2 * n, [], [], [], {}
        self.names = {}
        P, A = M.P[self.C], -M.P.sum(0) / 12
        s = np.linalg.svd(np.vstack([P, A]), full_matrices=False)
        B = s[2][s[1] > 1e-6]
        self.q, self.b = P @ B.T, B @ A
        for j in range(len(self.b)):
            self.add({n + i: self.q[i, j] for i in range(n)}, self.b[j], self.b[j])
        for i in range(n):
            self.add({n + i: 1, i: -xmax}, -np.inf, 0)
            self.add({n + i: 1, i: -floor}, 0, np.inf)
        self.bad = V.conflicts(M, self.C)
        if clash:
            for p in self.bad:
                self.add({self.at[f]: 1 for f in p}, -np.inf, 1)
        T = Terms(E, self.C, deg - 1)
        self.F = {}
        for k in self.N:
            ms = {m for l in T.coupled((k,)).values() for m in l}
            if ms:
                self.F[k] = ms
        for ms in self.F.values():
            for m in ms:
                d = {self.mono(x): 1 for x in ms if x != m}
                d[self.mono(m)] = d.get(self.mono(m), 0) - 1
                self.add(d, 0, np.inf)
        self.base = len(self.rows)

    def add(self, d, a, c):
        self.rows.append(d)
        self.lo.append(a)
        self.hi.append(c)

    def var(self):
        self.nv += 1
        return self.nv - 1

    def mono(self, m):
        m = tuple(sorted(set(m)))
        if len(m) == 1:
            return self.at[m[0]]
        if m not in self.y:
            self.y[m] = v = self.var()
            for f in m:
                self.add({v: 1, self.at[f]: -1}, -np.inf, 0)
            self.add({v: -1, **{self.at[f]: 1 for f in m}}, -np.inf, len(m) - 1)
        return self.y[m]

    def need(self, ms):
        """At least one of these monomials on."""
        self.add({self.mono(m): 1 for m in ms if set(m) <= set(self.C)}, 1, np.inf)

    def solve(self, cost=None, limit=120, xcost=0., gap=1e-6):
        """(status, dual bound, {field: X}); cost: {variable: coefficient}, default the number of values."""
        r = [(a, k, v) for a, d in enumerate(self.rows) for k, v in d.items()]
        K = coo_matrix(([t[2] for t in r], ([t[0] for t in r], [t[1] for t in r])), shape=(len(self.rows), self.nv)).tocsr()
        c, ub, integ = np.zeros(self.nv), np.ones(self.nv), np.ones(self.nv)
        for k, v in (cost or dict.fromkeys(range(self.n), 1.)).items():
            c[k] = v
        ub[self.n:2 * self.n], integ[self.n:2 * self.n] = 6., 0
        c[self.n:2 * self.n] += xcost
        z = milp(c, constraints=LinearConstraint(K, self.lo, self.hi), integrality=integ, bounds=Bounds(np.zeros(self.nv), ub), options={"time_limit": limit, "mip_rel_gap": gap})
        return z.status, z.mip_dual_bound, None if z.x is None else {self.C[i]: float(z.x[self.n + i]) for i in range(self.n) if z.x[i] > .5}

    def directions(self, on):
        """Directions of the U(1)s left by the fields on (Y, colour, weak and whole roots taken out)."""
        M, P = self.M, self.M.P[on]
        s = np.linalg.svd(np.vstack([M.P, M.g]), full_matrices=False)
        B = s[2][s[1] > 1e-6]
        free = [r for r in M.g if np.abs(P @ r).max() < 1e-6]
        s = np.linalg.svd(np.vstack([M.c, M.w, M.Y[None], P, *([np.array(free)] if free else [])]) @ B.T)
        return s[2][int((s[1] > 1e-6).sum()):] @ B

    def least(self, cost=None, limit=120, steps=200, left=0):
        """Cuts until at most `left` U(1)s are left: dict(proved, bound, X, ...)."""
        ok = True
        for i in range(steps):
            st, bd, X = self.solve(cost, limit)
            if X is None:
                return {"X": None, "status": st, "cuts": i}
            ok &= st == 0
            k = self.directions(sorted(X))
            if len(k) <= left:
                R = int(np.linalg.matrix_rank(self.M.P[sorted(X)], tol=1e-6))
                return {"X": X, "values": len(X), "rank": R, "free": len(X) - R, "proved": ok, "bound": bd, "cuts": i, "roots whole": V.unbroken(self.M, sorted(X))[1]}
            r = np.random.default_rng(i).normal(size=len(k)) @ k
            self.add({self.at[f]: 1 for f in self.C if abs(self.M.P[f] @ r) > 1e-6}, len(k) - left, np.inf)
        return {"X": None, "status": "steps"}


def subsets(M):
    al = [i for i in range(len(M.al)) if i not in (M.ic, M.iw)]
    return [c for k in range(len(al) + 1) for c in itertools.combinations(al, k)]
