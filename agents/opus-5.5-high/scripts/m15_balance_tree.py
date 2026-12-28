# ruff: noqa: E501, E741
r"""Exact search over the leading products of M15 (task m15-balance): a tree of linear programmes.  "EMPTY" is a certificate within the assumptions listed below; a leaf is a set of sizes that meets all of them.

Unknowns: l = ln |v| of 51 vevs, p = |v|^2, m_S, x, and S = -(sum of the logarithms of the masses) of the nine blocks of heavy pairs.  Rows in every node:
  D       q p = d0, l <= ln(p) / 2 by tangents (the other side is left out: keeps every true point)
  order   neutral products below DRESS
  forces  three equations of one loop within MISS of 1/alpha, x in XR times the value of the sizes, m_S in MSR; pairs without partner of the same charge above 3 m_S
  masses  entry y >= each of its products, S <= -(each matching)
Choices, one node each, until the solution of the programme meets them all:
  F       the largest product with a calculated coefficient needs another product of its equation, no multiple of it, at least 1 / K as large
  mass    S >= -(one matching); y <= one of its products
A node dies when its programme has no solution; no draw anywhere.  Sizes of coefficients: m15_flavour.law and the calculated values of F.
"""

import itertools
import time

import m15_flavour as mf
import m15_window as mw
import numpy as np
import scipy.sparse as sp
from m15_balance import HARD, Lists  # noqa: F401
from scipy.optimize._highspy import _core as hs

INF = hs.kHighsInf


class LP:
    """min c x, A x <= b, lo <= x <= hi, solved as its dual (165 rows whatever the number of products): a row of the programme is a column there, a new objective a new right side.
    A pool of rows enters only when a solution breaks them; the rows of the choices can be taken out again.  Unbounded dual = no solution."""

    def __init__(self):
        self.lo, self.hi, self.late, self.rhs, self.first, self.h = [], [], [], [], [], None
        self.count = self.runs = 0

    @property
    def n(self):
        return len(self.lo)

    def new(self, lo, hi):
        self.lo.append(float(lo))
        self.hi.append(float(hi))
        return self.n - 1

    @staticmethod
    def sum_(terms):
        d = {}
        for v, a in terms:
            d[v] = d.get(v, 0.0) + float(a)
        return d

    def start(self):
        self.h = h = hs._Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("threads", 1)
        n = self.n
        none = np.zeros(0)
        for _ in range(n):
            h.addRow(0.0, 0.0, 0, np.zeros(0, np.int32), none)
        for i in range(n):
            h.addCol(self.hi[i], 0.0, INF, 1, np.array([i], np.int32), np.ones(1))
            h.addCol(-self.lo[i], 0.0, INF, 1, np.array([i], np.int32), -np.ones(1))
        self.tag = [0] * (2 * n)
        for d, b, equal in self.first:
            self.column(d, b, 0, equal)
        r = [k for k, t in enumerate(self.late) for _ in t]
        self.M = sp.csr_matrix(([a for t in self.late for a in t.values()], (r, [v for t in self.late for v in t])), shape=(len(self.late), n))
        self.rhs, self.inside = np.array(self.rhs), np.zeros(len(self.late), bool)
        self.c = {}

    def column(self, d, b, tag, equal=False):
        self.h.addCol(float(b), -INF if equal else 0.0, INF, len(d), np.array(list(d), np.int32), np.array(list(d.values()), float))
        self.tag.append(tag)

    def row(self, terms, hi, tag=0, equal=False):
        if self.h is None:
            self.first.append((self.sum_(terms), hi, equal))
        else:
            self.column(self.sum_(terms), hi, tag)

    def lazy(self, terms, hi):
        self.late.append(self.sum_(terms))
        self.rhs.append(float(hi))

    def cut(self, tag):
        """Take out the rows with a tag above TAG."""
        k = [i for i, t in enumerate(self.tag) if t > tag]
        if k:
            self.h.deleteCols(len(k), np.array(k, np.int32))
            self.tag = [t for t in self.tag if t <= tag]

    def aim(self, c):
        """New objective {variable: coefficient}."""
        for v in self.c:
            if v not in c:
                self.h.changeRowBounds(v, 0.0, 0.0)
        for v, a in c.items():
            self.h.changeRowBounds(v, -float(a), -float(a))
        self.c = dict(c)

    def ok(self):
        """Is there a solution (with every row of the pool)?  The best one is in SOL."""
        if self.h is None:
            self.start()
        self.count += 1
        M = hs.HighsModelStatus
        while True:
            self.runs += 1
            self.h.run()
            s = self.h.getModelStatus()
            if s not in (M.kOptimal, M.kUnbounded):
                self.h.clearSolver()                                           # doubtful answer: once more from the start
                self.h.run()
                s = self.h.getModelStatus()
            if s == M.kUnbounded:
                return False
            assert s == M.kOptimal, s
            self.sol = np.array(self.h.getSolution().row_dual)
            v = self.M @ self.sol - self.rhs
            v[self.inside] = 0
            k = np.flatnonzero(v > 1e-7)
            if not len(k):
                return True
            for i in k[np.argsort(-v[k])[:40]]:
                self.column(self.late[i], self.rhs[i], 0)
                self.inside[i] = True


class Tree:
    def __init__(self, L, K=5.0, roof=0.5, dress=0.5, miss=0.5, msr=(1e5, 6e8), xr=(0.75, 1.25), low=-30.0, forces=True, eqs=None, blocks=tuple(HARD)):
        self.L, self.d, self.n, self.K, self.p = L, L.d, L.d.n, float(np.log(K)), LP()
        p, n, d = self.p, self.n, L.d
        self.l = [p.new(low, np.log(roof)) for _ in range(n)]
        self.v2 = [p.new(0, roof**2) for _ in range(n)]
        for a, b in zip(d.q, d.d0, strict=True):
            p.row([(self.v2[i], a[i]) for i in np.flatnonzero(np.abs(a) > 1e-12)], b, equal=True)
        for i in range(n):
            for x in np.r_[1e-5, 1e-4, 1e-3, 4e-3, 0.01, 0.02, 0.035, 0.06, 0.09, 0.13, 0.18, 0.25] * (roof / 0.5) ** 2:
                p.lazy([(i, 1.0), (self.v2[i], -0.5 / x)], 0.5 * (np.log(x) - 1))
        for e in d.dress if dress else ():
            p.lazy([(i, e[i]) for i in np.flatnonzero(e)], np.log(dress) - e.sum() * mf.GD)
        self.eqs = [t for t in L.e if t[0] == "F" and (eqs is None or t[1] in eqs)]
        self.anti = {t: [~(L.e[t] >= a).all(1) & ~(L.e[t] <= a).all(1) for a in L.e[t]] for t in self.eqs}
        self.blocks = blocks if forces else ()
        self.y, self.S = {}, {}
        if forces:
            self.forces(miss, msr, xr)
        self.path, self.seen, self.leaf, self.stop = [], 0, None, None

    def forces(self, miss, msr, xr):
        p, L = self.p, self.L
        self.ms, self.x = p.new(np.log(msr[0] / 1e8), np.log(msr[1] / 1e8)), p.new(xr[0] * mw.XST, xr[1] * mw.XST)
        for b in HARD:
            self.S[b] = p.new(0.0, 300.0)
            if b not in self.blocks:
                continue
            for t in L.e:
                if t[0] == "mass" and t[1] == b and len(L.e[t]):
                    self.y[t] = y = p.new(-600.0, 5.0)
                    for e, c in zip(L.e[t], L.c[t], strict=True):
                        p.lazy([*((i, e[i]) for i in np.flatnonzero(e)), (y, -1.0)], -c)
            for m in self.match(b):
                p.row([(self.S[b], 1.0), *((self.y[t], 1.0) for t in m)], 0.0)
            if HARD[b] == 1:
                p.row([(self.S[b], 1.0), (self.ms, 1.0)], np.log(mw.MS / 3e8) + mf.LG)
        base, k1 = np.array(mw.balance({}, 1e8)[0], float), np.asarray(mw.rt.SUSY) / 2 / np.pi + mw.B["Q"]
        for a in range(3):
            f = {b: float(mw.B[mw.BLOCKS[b][0]][a]) for b in HARD}
            g = float(base[a]) + sum(f[b] * mf.LG * HARD[b] for b in HARD)
            p.row([(self.ms, k1[a]), (self.x, -mw.rt.K[a]), *((self.S[b], -f[b]) for b in HARD)], miss - g)
            p.row([(self.ms, -k1[a]), (self.x, mw.rt.K[a]), *((self.S[b], f[b]) for b in HARD)], miss + g)

    def match(self, b):
        t = [t for t in self.L.e if t[0] == "mass" and t[1] == b and len(self.L.e[t])]
        return [m for m in itertools.combinations(t, HARD[b]) if len({x[2] for x in m}) == HARD[b] == len({x[3] for x in m})]

    # choices --------------------------------------------------------------------
    def rows_of(self, o):
        """The row of an option."""
        L = self.L
        if o[0] == "F":
            _, f, i, j = o
            t = "F", f
            a = L.e[t][i] - L.e[t][j]
            return [(int(k), a[k]) for k in np.flatnonzero(a)], self.K + L.c[t][j] - L.c[t][i]
        if o[0] == "S":
            _, b, m = o
            return [(self.S[b], -1.0), *((self.y[t], -1.0) for t in m)], 0.0
        _, t, j = o
        e = L.e[t][j]
        return [(self.y[t], 1.0), *((int(k), -e[k]) for k in np.flatnonzero(e))], L.c[t][j]

    def broken(self, x, eps=1e-6):
        """Choices that the solution X does not meet: [(size of the violation, key, options)]."""
        l, L, out = x[: self.n], self.L, []
        for t in self.eqs:
            v, k = L.e[t] @ l + L.c[t], L.known[t[1]]
            i = int(np.where(k, v, -1e9).argmax())
            o = np.flatnonzero(self.anti[t][i])
            g = v[i] - v[o].max() - self.K
            if g > eps:
                out.append((g, ("F", t[1], i), [("F", t[1], i, int(j)) for j in o]))
        for b in self.blocks:
            m = self.match(b)
            z = [sum(x[self.y[t]] for t in q) for q in m]
            g = -x[self.S[b]] - max(z)
            if g > eps:
                out.append((g, ("S", b), [("S", b, q) for q in m]))
        need = {t for o in self.path if o[0] == "S" for t in o[2]}
        for t in need:
            v = L.e[t] @ l + L.c[t]
            g = x[self.y[t]] - v.max()
            if g > eps:
                out.append((g, ("y", t), [("y", t, j) for j in range(len(v))]))
        return sorted(out, key=lambda z: -z[0])

    def alive(self, options, limit=10**9):
        """Options that leave the programme with a solution: least value of the left side of the row (the basis stays primal feasible); every solution met on the way is tried on the others."""
        out, left = [], list(options)
        rows = [self.rows_of(o) for o in left]
        good = [any(sum(a * x[v] for v, a in r) <= b + 1e-7 for x in self.pool) for r, b in rows]
        for k, (o, (r, b)) in enumerate(zip(left, rows, strict=True)):
            if not good[k]:
                c = {}
                for v, a in r:
                    c[v] = c.get(v, 0.0) + a
                self.p.aim(c)
                yes = self.p.ok()
                if yes:
                    x = self.p.sol
                    good[k] = sum(a * x[v] for v, a in r) <= b + 1e-7
                    if good[k]:
                        self.pool = [x, *self.pool[:40]]
                        for q in range(k + 1, len(left)):
                            good[q] = good[q] or sum(a * x[v] for v, a in rows[q][0]) <= rows[q][1] + 1e-7
            if good[k]:
                out.append(o)
                if len(out) >= limit:
                    break
        self.p.aim({})
        return out

    def run(self, seconds, dead=None, width=4, say=2, depth=1):
        """Depth first.  True: a leaf that meets every choice; False: EMPTY; None: out of time."""
        if self.stop is None:
            self.stop = time.time() + seconds
        if time.time() > self.stop:
            return None
        self.seen += 1
        dead = dict(dead or {})                                                # {key: options already dead above}
        while True:
            if not self.p.ok():
                return False
            x = self.p.sol
            self.pool = [x]
            br = self.broken(x)
            if not br:
                self.leaf = x
                return True
            best, forced = None, False
            for _, key, opts in br[:width]:
                opts = [o for o in opts if o not in dead.get(key, ())]
                a = self.alive(opts, 10**9 if best is None else len(best[1]))
                if best is None or len(a) < len(best[1]):
                    dead[key] = set(dead.get(key, ())) | (set(opts) - set(a))
                    best = key, a
                if len(a) == 0:
                    return False
                if len(a) == 1:                                                # no choice: put it in and look again
                    self.p.row(*self.rows_of(a[0]), tag=depth)
                    self.path.append(a[0])
                    forced = True
                    break
            if not forced:
                break
        key, a = best
        x0 = x[: self.n]
        a.sort(key=lambda o: sum(c * x0[v] for v, c in self.rows_of(o)[0] if v < self.n) - self.rows_of(o)[1])
        m = len(self.path)
        for q, o in enumerate(a):
            self.p.row(*self.rows_of(o), tag=depth + 1)
            self.path.append(o)
            if depth <= say:
                print("  " * depth, m, key, f"{q + 1}/{len(a)}", self.word(o), "nodes", self.seen, "programmes", self.p.count, f"{self.stop - time.time():.0f} s left", flush=True)
            r = self.run(seconds, dead, width, say, depth + 1)
            if r is not False:
                return r
            self.p.cut(depth)
            del self.path[m:]
        return False

    def word(self, o):
        if o[0] == "F":
            return self.L.word(self.L.e["F", o[1]][o[2]]) + " ~ " + self.L.word(self.L.e["F", o[1]][o[3]])
        if o[0] == "S":
            return str([t[1:] for t in o[2]])
        return str(o[1][1:]) + " " + self.L.word(self.L.e[o[1]][o[2]])
