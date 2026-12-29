# ruff: noqa: E501, E741
"""Which even neutral fields can be on in M34 with B + L unbroken (85 and 198 off), D = 0 and the masses asked for (task m34-base).

One integer programme.  b_i = 1: field i on; x_i = 4 pi^2 alpha' |v_i|^2 between X0 and X1.  D = 0: sum x p = - A / 12 (M34 has an anomalous U(1)).
F: in every dW/dk a term that is on needs another one of the same or lower degree that is on too (terms of W up to degree TOP).
Masses: monomials of up to MOST values; ranks by matchings.  Light Higgs: demands().
Run: python m34_sets.py
"""

import itertools

import numpy as np
from m34_bl import PAIR
from m34_engine import load
from m34_orders import Terms, cached, fields, neutral
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

X0, X1, TOP, MOST, CLEAN = 0.03, 4, 6, 4, 5


def superpotential(T, on, top=TOP):
    return {n: sorted({tuple(sorted((k, *m))) for k in on for m in T.coupled((k,), n - 1, lo=n - 1).get(n - 1, [])}) for n in range(3, top + 1)}


class Program:
    def __init__(self, s, on, W, top=TOP, count=True):
        self.s, self.on, N = s, on, len(on)
        self.at = {i: n for n, i in enumerate(on)}
        self.r, self.lo, self.hi, self.n = [], [], [], 2 * N
        self.y, self.cost = {}, {}
        P, A = s.P[on], s.P.sum(0)
        full = np.linalg.svd(s.P, full_matrices=False)
        B = full[2][full[1] > 1e-6]
        self.rank = np.linalg.matrix_rank(P, tol=1e-6)
        for b in B:
            c = P @ b
            t = -A @ b / 12
            if np.abs(c).max() > 1e-9 or abs(t) > 1e-9:
                self.add({N + i: c[i] for i in range(N) if abs(c[i]) > 1e-9}, t - 1e-7, t + 1e-7)
        for i in range(N):
            self.add({N + i: 1, i: -X1}, -np.inf, 0)
            self.add({N + i: 1, i: -X0}, 0, np.inf)
        E = []
        for k in on:
            F = {}
            for n, ms in W.items():
                if n <= top:
                    for m in ms:
                        if k in m:
                            r = list(m)
                            r.remove(k)
                            F.setdefault(n, set()).add(tuple(r))
            low = []
            for n in sorted(F):
                low += [self.mono(m) for m in sorted(F[n])]
                for m in F[n]:
                    y, c = self.mono(m), {}
                    for z in low:
                        c[z] = c.get(z, 0) + 1
                    c[y] -= 2                                            # powers: the same product can sit in two monomials
                    self.add(c, 0, np.inf)
            if count and low:
                e = self.new()
                E.append(e)
                for y in set(low):
                    self.add({e: 1, y: -1}, 0, np.inf)
        if count:
            self.add({**{e: 1 for e in E}, **{i: -1 for i in range(N)}}, -np.inf, -self.rank)
        for i, j in itertools.combinations(on, 2):
            if np.abs(s.q[i] - s.q[j]).max() < 1e-6 and np.abs(s.H[i] - s.H[j]).max() < 1e-6 and (np.abs(s.gauge - (s.P[i] - s.P[j])).max(1) < 1e-6).any():
                self.add({self.at[i]: 1, self.at[j]: 1}, -np.inf, 1)

    def new(self):
        self.n += 1
        return self.n - 1

    def add(self, c, lo, hi):
        self.r.append(c)
        self.lo.append(lo)
        self.hi.append(hi)

    def mono(self, m):
        u = tuple(sorted(set(m)))
        if len(u) == 1:
            return self.at[u[0]]
        if u not in self.y:
            y = self.y[u] = self.new()
            for i in u:
                self.add({y: 1, self.at[i]: -1}, -np.inf, 0)
            self.add({y: -1, **{self.at[i]: 1 for i in u}}, -np.inf, len(u) - 1)
        return self.y[u]

    def off(self, m):
        u = set(m)
        self.add({self.at[i]: 1 for i in u}, -np.inf, len(u) - 1)

    def matching(self, blocks, need, bonus=None):
        """blocks: {(row, column): monomials}.  need: least size of the matching; bonus {(row, column, order): cost} to prefer orders."""
        R, C, tot = {}, {}, {}
        for (a, b), ms in blocks.items():
            if () in ms:
                y = self.new()
            else:
                y = self.new()
                self.add({y: 1, **{z: -1 for z in {self.mono(m) for m in ms}}}, -np.inf, 0)
            R.setdefault(a, []).append(y)
            C.setdefault(b, []).append(y)
            tot[y] = 1
        for l in (*R.values(), *C.values()):
            self.add({y: 1 for y in l}, -np.inf, 1)
        self.add(tot, need, np.inf)

    def solve(self, cost, limit=60):
        r = [(a, b, v) for a, c in enumerate(self.r) for b, v in c.items()]
        A = coo_matrix(([t[2] for t in r], ([t[0] for t in r], [t[1] for t in r])), shape=(len(self.r), self.n)).tocsr()
        N = len(self.on)
        c = np.zeros(self.n)
        c[:N] = cost
        integ = np.ones(self.n)
        integ[N:2 * N] = 0
        ub = np.ones(self.n)
        ub[N:2 * N] = X1
        z = milp(c, constraints=LinearConstraint(A, self.lo, self.hi), integrality=integ, bounds=Bounds(0, ub), options={"time_limit": limit, "mip_rel_gap": 0.5})
        if z.x is None:
            return None, z.status
        on = [i for n, i in enumerate(self.on) if z.x[n] > 0.5]
        return on, {i: float(z.x[N + self.at[i]]) for i in on}


class Masses:
    """Monomials of every mass matrix with all candidate fields on."""

    def __init__(self, s, odd, T, most=MOST):
        f = lambda n, p: fields(s, n, odd, p)                             # noqa: E731
        t = lambda A, B, x=(), k=most: {(a, b): sorted({m for l in T.coupled((a, b, *x), k).values() for m in l}) for a in A for b in B}   # noqa: E731
        ne = lambda d: {k: v for k, v in d.items() if v}                  # noqa: E731
        self.x = ne(t(fields(s, "x"), fields(s, "~x")))
        self.e0 = ne(t(f("e", 0), f("~e", 0)))
        self.d0 = ne(t(f("d", 0), f("~d", 0)))
        self.d1 = ne(t(f("~d", 1), f("d", 1)))
        self.mu = ne(t(f("Hu", 0), f("Hd", 0), (), CLEAN))
        self.up = {h: ne(t(f("Q", 1), f("u", 1), (h,))) for h in f("Hu", 0)}
        self.down = {h: ne(t(f("Qd", 1), f("d", 1), (h,))) for h in f("Hd", 0)}
        self.lep = {h: ne(t(f("L", 1), f("e", 1), (h,))) for h in f("Hd", 0)}


def demands(p, M, HI, D5, L, e0, x, m291, up, dn, lep, hu=49, hd=165):
    """One light pair (hu, hd): no mass up to L values, none mixed up to 4; the d pair (192, 94), linked to it, none up to L - 1.  Then least ranks: e pairs, pairs of hypercharge 1/6, Higgs pair (291, 326), up, down, leptons."""
    p.matching(M.x, x)
    p.matching(M.e0, e0)
    p.matching({k: v for k, v in M.d0.items() if k[0] == 67}, 1)
    for (a, b), ms in M.mu.items():
        if a == hu or b == hd:
            for m in ms:
                if len(m) <= 4:
                    p.off(m)
    for k, most in (((hu, hd), L), ((192, 94), L - 1)):
        for n, ms in HI[k].items():
            if n <= most:
                for m in ms:
                    p.off(m)
    p.matching({(32, 164): M.mu[32, 164]}, 1)
    p.matching({(291, 326): M.mu[291, 326]}, m291)
    p.matching(M.up[hu], up)
    p.matching({**M.d1, **D5}, 4 + dn)
    p.matching(M.lep[hd], lep)


if __name__ == "__main__":
    s, odd = load()
    on = [i for i in neutral(s, odd) if i not in PAIR]
    T, T4 = Terms(s, on, 3), Terms(s, on, 4)
    W = cached("W6.pkl", lambda: superpotential(T, on))
    print("terms of W without 85, 198:", {n: len(v) for n, v in W.items()}, flush=True)
    M = cached("masses.pkl", lambda: Masses(s, odd, T))
    HI = {k: T4.coupled(k, 8) for k in ((49, 165), (192, 94))}
    # the link between the light Higgs and one d pair: every d-pair monomial times the value 115 is a mu monomial, and the other way round
    d = {tuple(sorted((*m, 115))) for ms in T4.coupled((192, 94), 7).values() for m in ms}
    m = {x for ms in HI[49, 165].values() for x in ms if 115 in x}
    print("mu(49, 165): monomials with 115", len(m), "= 115 times the d pair (192, 94):", m == d, "; without 115:", sum(115 not in x for ms in HI[49, 165].values() for x in ms), flush=True)
    D5 = {(a, b): v for a in fields(s, "Qd", odd, 1) for b in fields(s, "d", odd, 1) if (v := [m for l in T.coupled((a, b, 165), 5).values() for m in l])}
    for L in (5, 6, 7, 8):
        for a in ((2, 2, 1, 2, 2, 2), (0, 2, 1, 2, 1, 2), (2, 0, 1, 2, 2, 2), (2, 2, 0, 2, 2, 2)):
            p = Program(s, on, W, 4, False)
            demands(p, M, HI, D5, L, *a)
            r = p.solve(np.ones(len(on)), 60)
            print("no mu up to", L, "(e pairs, x pairs, second Higgs pair, up, down, lepton)", a, "->", (len(r[0]), r[0]) if r[0] else f"none (status {r[1]})", flush=True)
