# ruff: noqa: E501, E741
r"""Can F(88.0) of M15 = 3D9BBDB6B447 be balanced while the forces hold?  A certificate, not a search (task m15-balance).

Unknowns: l = ln |v| of the 51 vevs, p = |v|^2.  Whole numbers decide which product leads.  Every relaxation is on the side that keeps solutions, so "EMPTY" is a statement about all points:
  D       q p = d0 exactly, l <= ln(p) / 2 by tangents (the other side is left out)
  F       X_f >= every product with a calculated coefficient that is not zero; two products of the list (to degree 11, exact zeros out to degree 8, none a multiple of the other) >= X_f - h.  The other products may only help.
          h = ln of the factor allowed; or ONE common h that is minimised: e^h = how far the size law would have to be wrong
  order   neutral products below DRESS
  masses  a pair must be at least as heavy as the forces allow: one product of its entry reaches the value; the entries of a determinant by the best one
  forces  three equations of one loop within MISS of 1/alpha, x in 7.5 .. 12.5, m_S in MSR, every pair above 3 m_S; blocks that are not listed in BLOCKS may have any mass up to M_s
Sizes of coefficients: m15_flavour.law ("measured"), calculated values of F where they exist.
"""

import pickle
import time

import m15_flavour as mf
import m15_window as mw
import numpy as np
import scipy.sparse as sp
from scipy.optimize import Bounds, LinearConstraint, milp

HARD = {"T": 3, "Tb": 2, "d71": 1, "e": 3, "e75": 1, "Hu": 2, "Hd": 1, "L46": 1, "W": 1}


class Lists:
    """Products of the entries: F from the clean list to degree 11, masses from m15_flavour_terms without the exact zeros found."""

    def __init__(self, terms, t11, zeros=None):
        self.d = d = mf.Data(terms)
        self.e, self.c, self.known = {}, {}, {}
        T = pickle.load(open(t11, "rb"))
        for f, v in T.items():
            e = np.array(sorted(v, key=lambda x: (sum(x), x)), float)
            c = mf.law(e.sum(1) + 1)
            old = {tuple(map(int, x)): y for x, y in zip(d.e["F", f], d.c["F", f], strict=True)}
            self.known[f] = np.array([v[tuple(map(int, x))] for x in e])
            self.c["F", f] = np.array([old[tuple(map(int, x))] if k and tuple(map(int, x)) in old else y for x, k, y in zip(e, self.known[f], c, strict=True)])
            self.e["F", f] = e
        z = pickle.load(open(zeros, "rb")) if zeros else {}
        for t in d.e:
            if t[0] == "mass":
                k = np.setdiff1d(np.arange(len(d.e[t])), z.get(t, []))
                self.e[t], self.c[t] = d.e[t][k], d.c[t][k]

    def word(self, e):
        return " ".join(self.d.names[i] for i in np.repeat(np.arange(self.d.n), np.array(e, int)))


class Certificate:
    def __init__(self, L, low=-30.0, roof=0.5, dress=0.5, K=5.0, free_h=False, D=True):
        self.L, self.d, self.n, self.low, self.top = L, L.d, L.d.n, low, float(np.log(roof))
        self.lo, self.hi, self.z, self.R, self.rhs, self.cost, self.tag = [low] * self.n, [self.top] * self.n, [0] * self.n, [], [], {}, {}
        self.roof, self.K = roof, float(np.log(K))
        self.h = None
        if free_h:
            self.h = self.new(0.0, 60.0)
            self.cost[self.h] = 1.0
        if D:
            self.D()
        if dress:
            for e in self.d.dress:
                self.le(self.mono(e), np.log(dress) - e.sum() * mf.GD)

    def new(self, lo, hi, z=0):
        self.lo.append(lo)
        self.hi.append(hi)
        self.z.append(z)
        return len(self.lo) - 1

    def le(self, t, b):
        self.R.append(t)
        self.rhs.append(float(b))

    @staticmethod
    def mono(e, f=1.0):
        return [(int(i), f * float(e[i])) for i in np.flatnonzero(e)]

    def D(self, grid=(1e-5, 1e-4, 1e-3, 4e-3, 0.01, 0.02, 0.035, 0.06, 0.09, 0.13, 0.18, 0.25)):
        d, n = self.d, self.n
        self.p = [self.new(0.0, self.roof**2) for _ in range(n)]
        for a, b in zip(d.q, d.d0, strict=True):
            t = [(self.p[i], float(a[i])) for i in np.flatnonzero(np.abs(a) > 1e-12)]
            self.le(t, b + 1e-9)
            self.le([(v, -x) for v, x in t], -b + 1e-9)
        for i in range(n):
            for x in grid:                                                     # l <= (ln x + p / x - 1) / 2, for l above LOW
                s = 0.5 * (np.log(x) - 1)
                if s >= self.low:
                    self.le([(i, 1.0), (self.p[i], -0.5 / x)], s)

    def low_of(self, e, c):
        return float(e.sum() * self.low + c)

    def reach(self, e, c, x, count=1, slack=0.0, h=None, on=None):
        """COUNT of the products are at least X - SLACK - H (only if the binary ON is 1)."""
        zs = []
        for a, b in zip(e, c, strict=True):
            z = self.new(0, 1, 1)
            big = self.hi[x] - self.low_of(a, b)
            self.le([(x, 1.0), *self.mono(a, -1.0), (z, big), *(((h, -1.0),) if h is not None else ())], b + slack + big)
            zs.append(z)
        self.le([*((z, -1.0) for z in zs), *(((on, float(count)),) if on is not None else ())], -count if on is None else 0.0)
        return zs

    def F(self, *names):
        for f in names:
            t = "F", f
            e, c, k = self.L.e[t], self.L.c[t], self.L.known[f]
            x = self.new(-400.0, float((e.sum(1) * self.top + c)[k].max()))
            for a, b in zip(e[k], c[k], strict=True):
                self.le([*self.mono(a), (x, -1.0)], -b)
            self.tag[t] = x, self.reach(e, c, x, 2, 0.0 if self.h is not None else self.K, self.h)

    def mass(self, b):
        """S = -(sum of the logarithms of the masses of the block, units of g_st M_s): the block is at least e^-S."""
        rows = range(max(t[2] for t in self.L.e if t[0] == "mass" and t[1] == b) + 1)
        cols = range(max(t[3] for t in self.L.e if t[0] == "mass" and t[1] == b) + 1)
        size, S = HARD[b], self.new(0.0, 400.0)
        E = []
        for i in rows:
            for j in cols:
                t = "mass", b, i, j
                if not len(self.L.e.get(t, ())):
                    continue
                on = self.new(0, 1, 1)
                x = self.new(-400.0, 0.0)
                self.reach(self.L.e[t], self.L.c[t], x, on=on)
                self.le([(x, 1.0), (on, -400.0)], 0.0) if False else None
                y = self.new(-400.0, 0.0)                                       # y <= x if on, y = 0 if not
                self.le([(y, 1.0), (x, -1.0), (on, 400.0)], 400.0)
                E.append((i, j, on, y))
        self.le([(on, -1.0) for *_, on, _ in E], -size)
        self.le([(on, 1.0) for *_, on, _ in E], size)
        for k, r in ((0, rows), (1, cols)):
            for i in r:
                self.le([(q[2], 1.0) for q in E if q[k] == i], 1.0)
        self.le([(S, -1.0), *((y, -1.0) for *_, y in E)], 0.0)                    # S >= - sum of y
        self.tag["S", b] = S
        return S

    def forces(self, *blocks, miss=0.5, msr=(1e5, 6e8), xr=(0.75, 1.25)):
        ms, x = self.new(float(np.log(msr[0] / 1e8)), float(np.log(msr[1] / 1e8))), self.new(xr[0] * mw.XST, xr[1] * mw.XST)
        self.tag["ms"], self.tag["x"] = ms, x
        base, k1 = np.array(mw.balance({}, 1e8)[0], float), np.asarray(mw.rt.SUSY) / 2 / np.pi + mw.B["Q"]
        S = {}
        for b in blocks:
            S[b] = self.mass(b)
            if HARD[b] == 1:
                self.le([(S[b], 1.0), (ms, 1.0)], float(np.log(mw.MS / 3e8)) + mf.LG)
        for kind in ("d", "e", "L", "W"):
            if any(mw.BLOCKS[b][0] == kind for b in HARD if b not in blocks):
                S[kind] = self.new(0.0, 400.0)
        for a in range(3):                                                      # base - sum B S - K x + k1 ms = 0 within MISS
            t = [(ms, float(k1[a])), (x, -float(mw.rt.K[a]))]
            g = float(base[a])
            for b, s in S.items():
                f = float(mw.B[mw.BLOCKS[b][0] if b in HARD else b][a])
                t.append((s, -f))
                g += f * mf.LG * (HARD[b] if b in HARD else 0)
            self.le(t, miss - g)
            self.le([(v, -y) for v, y in t], miss + g)

    def solve(self, seconds=600, say=False):
        t0 = time.time()
        r = [k for k, t in enumerate(self.R) for _ in t]
        v, a = zip(*((v, a) for t in self.R for v, a in t), strict=True)
        c = np.zeros(len(self.lo))
        for i, x in self.cost.items():
            c[i] = x
        s = milp(c, constraints=LinearConstraint(sp.csr_matrix((a, (r, v)), shape=(len(self.R), len(self.lo))), -np.inf, self.rhs), integrality=np.array(self.z), bounds=Bounds(self.lo, self.hi), options={"time_limit": seconds, "disp": say, "mip_rel_gap": 0.02})
        self.x = s.x
        return {0: "SOLUTION", 1: "time", 2: "EMPTY"}.get(s.status, s.message), None if s.x is None else float(s.fun), getattr(s, "mip_dual_bound", None), round(time.time() - t0, 1), sum(self.z)

    def show(self):
        """Leading products of each equation in use and what the blocks weigh."""
        l = self.x[: self.n]
        out = {}
        for t, v in self.tag.items():
            if t[0] == "F":
                y = self.L.e[t] @ l + self.L.c[t]
                out[t[1]] = [(self.L.word(self.L.e[t][i]), round(float(y[i]), 1), bool(self.L.known[t[1]][i])) for i in np.argsort(-y)[:3]]
            else:
                out[t if isinstance(t, str) else t[1]] = round(float(self.x[v]), 2)
        return out
