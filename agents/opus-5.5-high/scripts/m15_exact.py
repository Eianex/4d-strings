# ruff: noqa: E501
r"""W of M15 = 3D9BBDB6B447 on its 51 vevs of class 0 with everything that could be calculated, and its cheapest terms of ANY degree (task m15-exact).

problem   F and D with the calculated coefficients (data/m15_exact_coefficients.json), one drawn number per hidden invariant for the rest
Branch    for given costs of the vevs (-log of their sizes) the cheapest product that the charges allow in an equation, all degrees, by an integer programme (up to 40 of each vev); products already known are cut with their multiples.
          The rules that are not charges (half turn, hidden invariants, exact zeros of the coefficients to the degree of the list) are checked on every product found.
Used by m15_exact_zero.py, m15_exact_branch.py, m15_exact_table.py.
"""

import json

import m1_m4_vacuum as mv
import m15_exact_coefficients as mc
import numpy as np
import relations4_zero as rz
import scipy.sparse as sp
from scipy.optimize import Bounds, LinearConstraint, milp


def problem(labels, fields, cache, top=8, seed=1, on=None, gst=None):
    mc.register()
    if gst:
        mv.GST = gst
    return rz.problem(labels, on or mc.names(), top, seed, fields, cache)


class Branch:
    def __init__(self, p, rule=None):
        self.p, self.n, self.m, self.rule, self.top = p, p.t.n, p.ct.m, rule, int(p.k.max())   # RULE: generic_count_zeros.Rule
        self.names = [p.t.c.name[j] for j in p.t.on]
        self.eqs = [p.t.c.name[j] for j in p.rows]
        self.T = {f: {} for f in self.eqs}                                # {equation: {exponents: calculated (not zero)?}}
        weak = {(r["F of"], *sorted(r["vevs"])) for r in json.loads(mc.FILE.read_text())["rows"] if r["r"] is not None and abs(r["r"]) < 5 * r["error"] * (3 if r["degree"] > 6 else 1)}
        for r, e, k in zip(p.r, p.e, p.known, strict=True):               # an integral that may be zero (errors of degree 7 times three) does not count as calculated
            q = self.eqs[r], *sorted(self.names[j] for j in np.repeat(np.arange(self.n), e.astype(int)))
            self.T[self.eqs[r]][tuple(e.astype(int).tolist())] = bool(k) and q not in weak
        m, on = self.m, p.t.on
        self.mod = np.array(m.mod)
        k = np.flatnonzero(self.mod > 0)
        a = np.zeros((len(self.mod) + 3, self.n + len(k)))
        a[: len(self.mod), : self.n] = np.array(m.x[on]).T
        a[k, self.n + np.arange(len(k))] = self.mod[k]
        a[len(self.mod) :, : self.n] = m.c.r[on].T
        self.a, self.k, self.out = a, k, {}                              # OUT: products that the charges allow and another rule forbids

    def bare(self, f, cost, cuts=(), most=40):
        """Cheapest product of vevs that fills W with the field F (None: neutral product), all degrees; CUTS: products whose multiples are left out."""
        m, c, n, k = self.m, self.m.c, self.n, len(self.k)
        if f is None:
            r, top = np.zeros(len(self.mod)), np.zeros(3)
        else:
            j = c.name.index(f)
            r, top = (m.t - m.x[j]).astype(float), -6 - c.r[j]
        nb = len(cuts)
        a = [np.c_[self.a, np.zeros((len(self.a), nb * n))]]
        lo, hi = [np.r_[r, np.full(3, -np.inf)]], [np.r_[r, top if f else np.full(3, np.inf)]]
        if f is None:
            hi[0][-3:] = 0
        w = n + k
        for q, cut in enumerate(cuts):                                     # some vev has fewer powers than in CUT
            ix = np.flatnonzero(cut)
            b = np.zeros((len(ix) + 1, w + nb * n))
            for i, j in enumerate(ix):
                b[i, j], b[i, w + q * n + j] = 1, most + 1
            b[-1, w + q * n + ix] = 1
            a.append(b)
            lo.append(np.r_[np.full(len(ix), -np.inf), 1])
            hi.append(np.r_[np.array(cut)[ix] - 1 + most + 1, np.inf])
        if f is None:
            b = np.zeros((1, w + nb * n))
            b[0, :n] = 1
            a.append(b)
            lo.append([1])
            hi.append([np.inf])
        s = milp(np.r_[cost + 1e-4, np.zeros(k + nb * n)], constraints=LinearConstraint(sp.csr_matrix(np.vstack(a)), np.concatenate(lo), np.concatenate(hi)), integrality=np.ones(w + nb * n),
                 bounds=Bounds(np.r_[np.zeros(n), np.full(k, -1e4), np.zeros(nb * n)], np.r_[np.full(n, most), np.full(k, 1e4), np.ones(nb * n)]), options={"time_limit": 30})
        if s.x is None:
            return None
        e = np.round(s.x[:n]).astype(int)
        return float(e @ cost), tuple(e.tolist())

    def real(self, f, e):
        """Do all the selection rules allow this term, with a hidden invariant?  To the degree of the list: is it listed (the list knows the exact zeros); above: also the closed rule of the coefficients, 5 s each."""
        c, e = self.p.t.c, tuple(map(int, e))
        if e in self.T[f] or sum(e) < self.top:
            return e in self.T[f]
        g = [c.name.index(f), *(self.p.t.on[a] for a in np.repeat(np.arange(self.n), e))]
        if not (c.allowed(g) and (v := c.vector(g)) is not None and np.abs(v).max(initial=0) > 1e-9):
            return False
        return self.rule is None or self.rule([tuple(c.q[j].tolist()) for j in g]) != "zero"

    def least(self, f, cost, cuts=(), tries=12):
        """The same with the rules that are not charges (half turn, hidden invariants) checked; a product that fails is left out with its multiples."""
        for _ in range(tries):
            r = self.bare(f, cost, [*self.out.get(f, []), *cuts])
            if r is None or f is None or self.real(f, r[1]):
                return r
            self.out.setdefault(f, []).append(r[1])
        return None                                                        # not found: the search stopped

    def word(self, e):
        return " ".join(self.names[j] for j in np.repeat(np.arange(self.n), np.array(e, int)))

