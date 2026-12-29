# ruff: noqa: E501, E741
r"""Dangerous couplings in one clean vacuum: least number of neutral values for which each is allowed  (task sixth-susy, step 3)

The three light Q, u, d, e, L are odd under the parity; the even triplets d, ~d couple Q Q ~d, u e ~d, Q L d, u ~... d and give Q Q Q L and u u d e when they are exchanged.
Colour and weak components are contracted by removing the colour and weak part of the charge sum.  Allowed = left charge, right charge with picture changes, H-momentum; the size is not computed.
"""
import itertools

import numpy as np
from scipy.optimize import linprog
from sixth_susy_orders import REACH, Orders, ints


class Operators:
    def __init__(self, M, odd, on, top=5):
        self.M, self.odd, self.on = M, odd, list(on)
        self.O = Orders(M, on, top)
        S = np.vstack([M.c, M.w])
        self.out = np.eye(M.P.shape[1]) - np.linalg.pinv(S) @ S

    def pick(self, k, o):
        a = self.M.at[k]
        return a[self.odd[a] == o]

    def least(self, f):
        """(least number of values, the fields) of the singlet in the product f, or None."""
        M, n = self.M, self.O.n
        p = M.P[list(f)].sum(0) @ self.out
        for m, c, w in sorted(self.O.sums.get(tuple((-ints(p)).tolist()), []), key=lambda t: t[0]):
            v = ints(M.X[list(f)]).sum(0) + w
            if len(f) + m >= 3 and REACH.ok(v[n:n + 8], v[n + 8:]):
                return m, c
        return None

    def cone(self, f):
        """False: forbidden to all orders in this vacuum by charge conservation alone."""
        p = self.M.P[list(f)].sum(0) @ self.out
        return linprog(np.zeros(len(self.on)), A_eq=self.M.P[self.on].T, b_eq=-p, bounds=(0, None)).status == 0

    def table(self, *kinds):
        """{(fields): least} over all choices of the lists."""
        out = {}
        for f in itertools.product(*kinds):
            z = self.least(f)
            if z:
                out[tuple(int(i) for i in f)] = z[0]
        return out

    def report(self):
        """name: (combinations, allowed at all orders by charge, {order: number})."""
        p, T, F = self.pick, True, False
        Q, u, d, e, L = (p(k, T) for k in ("Q+", "u", "d", "e", "L-"))
        D, Db = p("d", F), p("~d", F)
        ops = {"u d d": (u, d, d), "Q L d": (Q, L, d), "L L e": (L, L, e),
               "Q Q ~d(even)": (Q, Q, Db), "u e ~d(even)": (u, e, Db), "Q L d(even)": (Q, L, D), "u d d(even)": (u, d, D),
               "Q Q Q L": (Q, Q, Q, L), "u u d e": (u, u, d, e)}
        out = {}
        for n, k in ops.items():
            t = self.table(*k)
            c = {}
            for v in t.values():
                c[v] = c.get(v, 0) + 1
            tot = int(np.prod([len(x) for x in k]))
            sub = list(itertools.product(*k))[:: max(1, tot // 200)]
            out[n] = {"combinations": tot, "allowed by charge (sample of 200)": round(float(np.mean([self.cone(f) for f in sub])), 2), "orders": dict(sorted(c.items()))}
        return out
