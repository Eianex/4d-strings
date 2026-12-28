# ruff: noqa: E501, E741
r"""Pointed vacua: the only limit where every neutral product of vevs is small (task relations-9).

Fields on: class 0 under the order 3 symmetry that protects mu.  c_i = charges of field i (all U(1)s, the anomalous one included), T = sum of all charges; D = 0 reads  sum |v_i|^2 c_i = -T.
Small neutral products with D = 0 fixed force the point towards one where NO neutral product is on.  By Gordan's lemma the fields on there, S, are those with  y.c_i > 0  for some charge y.
Then -y.T > 0 (y contains the anomalous U(1)), and a pair (A, B) has a mass from the fields of S only if y.(c_A + c_B) < 0.
Search, no coefficient anywhere: integers for S, y and the matching of the heavy pairs class by class; D = 0 linear in |v|^2.  Whether a product exists is an integer programme on the charges (semigroup).
"""

import json

import numpy as np
from relations3_order9 import FAM, Content, L, bar
from relations4_light import NAME
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csr_matrix, lil_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

DIM3 = {(0, 0): 1, (1, 0): 3, (0, 1): 3, (1, 1): 8, (2, 0): 6, (0, 2): 6}
W = {"Q": -1, "u": 0, "d": -1, "L": 1, "e": 1, "(1, 1, 0, 0)": -4, "(0, 0, 2, 0)": 1}   # power of each mass in J at k_Y = 5/3
BIG = 200.0


def dim(t):
    return DIM3[t[0], t[1]] * (t[2] + 1)


class Case:
    """One content with one character: vevs allowed (class 0), equations (class t), heavy blocks [(kind, class, rows, columns, rank needed)]."""

    def __init__(self, c, x):
        x = np.array(x)
        self.c, f = c, c.co[:, c.free]
        self.f, self.cl = f, (f @ x + 3 * c.s * c.co[:, c.tors[0]]) % 9
        self.zero, self.tee = ([i for i in c.neu if self.cl[i] == w] for w in (0, 3))
        self.T = np.array(sum(dim(t) * v for t, v in zip(c.type, f, strict=True)))
        self.C, self.blocks = f[self.zero], []
        for k in c.kinds:
            if k == bar(k):
                a = [i for i, t in enumerate(c.type) if t == k]
                for w in sorted({min(int(self.cl[i]), int(3 - self.cl[i]) % 9) for i in a}):
                    r, s = ([i for i in a if self.cl[i] == z] for z in (w, (3 - w) % 9))
                    if min(len(r), len(s)):
                        self.blocks.append((str(k), w, r, s, min(len(r), len(s))))
                continue
            a, b = ([i for i, t in enumerate(c.type) if t == z] for z in (k, bar(k)))
            (_, ea), (_, eb) = ([(u[:, c.free] @ x + 3 * c.s * u[:, c.tors[0]]) % 9 for u in c.cols(z)] for z in (k, bar(k)))
            for w in range(0, 9, 3):
                r, s = [i for i in a if self.cl[i] == w], [i for i in b if self.cl[i] == (3 - w) % 9]
                n = min(len(r) - int((ea == w).sum()), len(s) - int((eb == (3 - w) % 9).sum()))
                if n > 0:
                    self.blocks.append((NAME.get(k, str(k)), w, r, s, n))
        self.memo = {}

    def product(self, h, on, cost=None, most=80):
        """Least cost product of the vevs ON (places in self.zero) with total charge H, or None.  Exact in the charges; the rules of the twisted sectors beyond the charges are left out (they only remove products)."""
        h, on = np.asarray(h), list(on)
        k = (tuple(h.tolist()), tuple(on))
        if cost is None and k in self.memo:
            return self.memo[k]
        out = None
        if not on:
            out = np.zeros(0) if not h.any() else None
        else:
            z = milp(np.ones(len(on)) if cost is None else cost, constraints=LinearConstraint(self.C[on].T.astype(float), h, h), integrality=np.ones(len(on)), bounds=Bounds(0, most), options={"time_limit": 5})
            if z.x is not None:
                out = np.rint(z.x).astype(int)
                assert (out @ self.C[on] == h).all()
        if cost is None:
            self.memo[k] = out
        return out

    def ranks(self, on, blocks=None):
        """[(kind, class, rank reached, rank needed)] with the fields ON alone."""
        out = []
        for k, w, r, s, n in blocks or self.blocks:
            m = np.array([[self.product(-self.f[i] - self.f[j], on) is not None for j in s] for i in r])
            out.append((k, w, int((maximum_bipartite_matching(csr_matrix(m.astype(int))) >= 0).sum()), n))
        return out

    def search(self, kinds=None, cuts=(), seconds=30, ban=(), want=None):
        """(status, S, y, |v|^2) of a pointed S with D = 0 whose charge y lets every heavy pair of KINDS be massive.  CUTS: sets of fields, at least one of which must be on."""
        n, r = self.C.shape
        bl = [b for b in self.blocks if kinds is None or b[0] in kinds]
        pairs = [(a, i, j) for a, (_, _, R, S, _) in enumerate(bl) for i in R for j in S]
        nv = r + 2 * n + len(pairs)
        rows, lo, hi = [], [], []

        def add(d, a, b):
            rows.append(d)
            lo.append(a)
            hi.append(b)
        for k in range(n):
            d = {i: float(self.C[k, i]) for i in range(r) if self.C[k, i]}
            add(d | {r + k: -BIG}, 1 - BIG, np.inf)                             # s_k = 1  ->  y.c_k >= 1
            add({r + n + k: 1.0, r + k: -500.0}, -np.inf, 0)                    # |v_k|^2 > 0 only if s_k = 1
        for i in range(r):
            add({r + n + k: float(self.C[k, i]) for k in range(n) if self.C[k, i]}, -self.T[i] / 12, -self.T[i] / 12)
        for p, (_, i, j) in enumerate(pairs):
            v = self.f[i] + self.f[j]
            add({a: float(v[a]) for a in range(r) if v[a]} | {r + 2 * n + p: BIG}, -np.inf, BIG - 1 if v.any() else BIG)
        for a, (_, _, R, S, need) in enumerate(bl):
            mine = [(p, i, j) for p, (b, i, j) in enumerate(pairs) if b == a]
            for i in R:
                add({r + 2 * n + p: 1.0 for p, x, _ in mine if x == i}, 0, 1)
            for j in S:
                add({r + 2 * n + p: 1.0 for p, _, y in mine if y == j}, 0, 1)
            add({r + 2 * n + p: 1.0 for p, _, _ in mine}, need, np.inf)
        for z in cuts:
            add({r + k: 1.0 for k in z}, 1, np.inf)
        for z in ban:
            add({r + k: 1.0 for k in z}, -np.inf, len(z) - 1)
        A = lil_matrix((len(rows), nv))
        for a, d in enumerate(rows):
            for k, v in d.items():
                A[a, k] = v
        cost = np.zeros(nv)
        cost[r : r + n] = -1.0 if want is None else want
        integ = np.r_[np.zeros(r), np.ones(n), np.zeros(n), np.ones(len(pairs))]
        z = milp(cost, constraints=LinearConstraint(A.tocsr(), lo, hi), integrality=integ, bounds=Bounds(np.r_[np.full(r, -60.0), np.zeros(2 * n + len(pairs))], np.r_[np.full(r, 60.0), np.ones(n), np.full(n, 500.0), np.ones(len(pairs))]), options={"time_limit": seconds, "mip_rel_gap": 0.3})
        if z.x is None:
            return ("none" if z.status == 2 else "undecided"), None, None, None
        y = z.x[:r]
        return "found", [k for k in range(n) if y @ self.C[k] > 1e-6], y, z.x[r + n : r + 2 * n]


def contents(cache):
    return {r["key"]: r for r in map(json.loads, open(cache))}


__all__ = ["BIG", "FAM", "Case", "Content", "L", "W", "contents"]
