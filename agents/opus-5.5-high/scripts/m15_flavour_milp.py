# ruff: noqa: E501, E741
r"""Is a set of demands on M15 empty?  Whole numbers decide which products lead (task m15-flavour); a "no solution" here is a certificate within the listed products, their sizes and the factors SLACK and EPS.

F      in each equation two products, neither a multiple of the other, within a factor SLACK of the largest one
order  neutral products below DRESS
b      small Yukawa of the b quark.  The cubics Q25 d39 L96 and Q64 d97 L3 have no vev, so (light part of the Higgs) x (light part of the d) must be small in both:
       A   H_d = L3  : M(L3 Hb22) <= eps M(L96 Hb22), and d97 is the heavy d: M(d39, d44, d72 with db71) <= eps M(d97 db71)
       B   H_d = L96 : M(L96 Hb22) <= eps M(L3 Hb22), and d39 is the heavy d
D is left out (or added with pieces: D=1), so an empty set stays empty with it.
Run: python FILE TERMS.pkl BRANCH EPS SECONDS [DROP,..: equations left out] [LOW] [WITHOUT order: 0]
"""

import sys
import time

import m15_flavour as mf
import numpy as np
import scipy.sparse as sp
from scipy.optimize import Bounds, LinearConstraint, milp


class Whole:
    def __init__(self, d, low=-20.0, slack=3.0, dress=0.5, roof=None):
        self.d, self.n, self.low, self.top, self.slack = d, d.n, low, np.log(roof or mf.ROOF), np.log(slack)
        self.lo, self.hi, self.z, self.R, self.rhs = [low] * d.n, [self.top] * d.n, [0] * d.n, [], []
        self.dress = dress

    def new(self, lo, hi, z=0):
        self.lo.append(lo)
        self.hi.append(hi)
        self.z.append(z)
        return len(self.lo) - 1

    def le(self, t, b):
        self.R.append(t)
        self.rhs.append(b)

    def mono(self, e, f=1.0):
        return [(int(i), f * float(e[i])) for i in np.flatnonzero(e)]

    def reach(self, tag, x, count=1, slack=0.0):
        """COUNT products of the entry at least e^X / slack."""
        e, c = self.d.e[tag], self.d.c[tag]
        zs = []
        for a, b in zip(e, c, strict=True):
            least = float(a.sum() * self.low + b)
            z = self.new(0, 1, 1)
            zs.append((z, -1.0))
            big = self.hi[x] - least
            self.le([(x, 1.0), *self.mono(a, -1.0), (z, big)], b + slack + big)
        self.le(zs, -count)
        return [z for z, _ in zs]

    def above(self, tag, x, shift=0.0):
        """every product of the entry <= X + shift"""
        for a, b in zip(self.d.e[tag], self.d.c[tag], strict=True):
            self.le([*self.mono(a), (x, -1.0)], shift - b)

    def F(self, drop=()):
        self.lead = {}
        for t in self.d.e:
            if t[0] == "F" and t[1] not in drop:
                x = self.new(-300.0, float((self.d.e[t].sum(1) * self.top + self.d.c[t]).max()))
                self.above(t, x)
                self.lead[t[1]] = self.reach(t, x, 2, self.slack)

    def order(self):
        for e in self.d.dress:
            self.le(self.mono(e), np.log(self.dress) - e.sum() * mf.GD)

    def b(self, branch, eps):
        i, j = (0, 1) if branch == "A" else (1, 0)
        x = self.new(-300.0, 5.0)
        self.above(("mass", "Hd", i, 0), x, np.log(eps))
        self.reach(("mass", "Hd", j, 0), x)
        y, k = self.new(-300.0, 5.0), 3 if branch == "A" else 0
        self.reach(("mass", "d71", k, 0), y)
        for o in range(4):
            if o != k:
                self.above(("mass", "d71", o, 0), y, np.log(eps))

    def D(self, tol=3e-3, grid=(0.01, 0.03, 0.07, 0.12, 0.18, 0.25, 0.33, 0.41)):
        """D = 0 with |v|^2 between its tangents and its chords in l."""
        g = np.r_[self.low, np.log([x for x in grid if np.log(x) < self.top - 1e-6]), self.top]
        pv = np.exp(2 * g)
        lam = []
        for i in range(self.n):
            w = [self.new(0, 1) for _ in g]
            s = [self.new(0, 1, 1) for _ in g[1:]]
            for t in (1.0, -1.0):
                self.le([(v, t) for v in w], t)
                self.le([(v, t) for v in s], t)
                self.le([*((v, t * x) for v, x in zip(w, g, strict=True)), (i, -t)], 0.0)
            for b, v in enumerate(w):
                self.le([(v, 1.0), *((s[a], -1.0) for a in (b - 1, b) if 0 <= a < len(s))], 0.0)
            lam.append(w)
        for a, b in zip(self.d.q, self.d.d0, strict=True):
            t = [(lam[i][k], float(a[i] * pv[k])) for i in np.flatnonzero(np.abs(a) > 1e-12) for k in range(len(g))]
            self.le(t, b + tol)
            self.le([(v, -x) for v, x in t], tol - b)

    def solve(self, seconds, cost=None, gap=1.0):
        r = [k for k, t in enumerate(self.R) for _ in t]
        v, a = zip(*((v, a) for t in self.R for v, a in t), strict=True)
        c = np.zeros(len(self.lo))
        for i, x in (cost or {}).items():
            c[i] = x
        s = milp(c, constraints=LinearConstraint(sp.csr_matrix((a, (r, v)), shape=(len(self.R), len(self.lo))), -np.inf, self.rhs), integrality=np.array(self.z), bounds=Bounds(self.lo, self.hi), options={"time_limit": seconds, "mip_rel_gap": gap})
        return s


def main(terms, branch, eps, seconds, drop="", low="-20", order="1", withd="0", slack="3"):
    d, t0 = mf.Data(terms), time.time()
    w = Whole(d, float(low), float(slack))
    w.F(drop.split(",") if drop else ())
    if order == "1":
        w.order()
    if branch != "0":
        w.b(branch, float(eps))
    if withd == "1":
        w.D()
    s = w.solve(float(seconds))
    print(branch, eps, "drop", drop, "low", low, "order", order, "D", withd, "slack", slack, "|", {0: "SOLUTION", 1: "time", 2: "EMPTY"}.get(s.status, s.message), "" if s.x is None else "found", f"{time.time() - t0:.0f} s, {sum(w.z)} choices", flush=True)
    return None if s.x is None else s.x[: d.n]


if __name__ == "__main__":
    main(*sys.argv[1:])
