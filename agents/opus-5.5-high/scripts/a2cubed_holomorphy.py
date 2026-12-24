# ruff: noqa: E501
"""Vacua of content 28 protected to all orders by one charge (a2cubed-28).

If every field with a vev has positive charge under some combination f of the 11 broken charges, no product of
vevs is neutral: W = 0 on the vacuum at every order, dW = 0 for every field with f >= 0, and a pair with
f(row) + f(column) >= 0 never gets a mass. D-flatness is possible because f contains the anomalous charge.
Mixed-integer program for f: vevs = even neutral fields with f >= d; `neg` = even neutral fields with f <= -d
(they have an F equation each: at most NEG of them); one light Higgs pair, H_u(121) in it, for ever; the other
26 pairs with f(row) + f(column) <= -d (necessary for a mass). Odd neutral fields have no F equation.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE NEG TOTAL LIMIT [YUKAWA 0/1]
"""

import sys
import time

import a2cubed_joint as jo
import a2cubed_orders as ao
import a2cubed_symmetries as sy
import a2cubed_vacua as av
import numpy as np
import scipy.sparse as ss
from scipy.optimize import Bounds, LinearConstraint, milp


class Program:
    def __init__(self, big=30.0, d=1.0):
        self.m = m = ao.Model()
        self.s = sy.Symmetries(m)
        on, chi = jo.parity(self.s)
        self.ids = [m.s[i] for i in on]
        self.x = self.s.values(chi, 2)[0]
        self.big, self.d, self.weight = big, d, 5.0
        self.kind, self.lo, self.hi, self.rows = [], [], [], []
        self.f = [self.new(0, -big, big) for _ in range(15)]
        self.c = m.free.astype(float)
        n = len(self.ids)
        self.b = [self.new(1) for _ in range(n)]
        self.v = [self.new(0, 0, np.inf) for _ in range(n)]
        for i, b, v in zip(self.ids, self.b, self.v, strict=True):
            self.add([*self.charge(i), (b, -2 * big)], d - 2 * big, np.inf)          # on: f >= d
            self.add([*self.charge(i), (b, -2 * big)], -np.inf, -d)                  # off: f <= -d
            self.add([(v, 1), (b, -300)], -np.inf, 0)
        for r in np.array([[*self.charge(k)] for k in ()]):
            assert r is None
        a, t = av.Flat(m, []).system(self.ids)
        for r, y in zip(a, t, strict=True):
            self.add([(v, z) for v, z in zip(self.v, r, strict=True)], y, y)

    def new(self, kind, lo=0.0, hi=1.0):
        self.kind.append(kind), self.lo.append(lo), self.hi.append(hi)
        return len(self.kind) - 1

    def add(self, row, lo, hi):
        self.rows.append((row, lo, hi))

    def charge(self, *fields):
        q = self.c[list(fields)].sum(0)
        return [(self.f[k], z) for k, z in enumerate(q) if z]

    def limit(self, z, *fields):
        """z = 1 only if the charge of the fields is <= -d."""
        self.add([*self.charge(*fields), (z, 3 * self.big)], -np.inf, 3 * self.big - self.d)

    def masses(self, total):
        g, x = self.m.sets(), self.x
        hp = (-x[g["Q"][0]] - x[g["u"][0]]) % 2
        self.z, by = {}, {}
        hu, hd = ([i for i in range(len(g[k])) if x[g[k][i]] == hp] for k in ("Hu+", "L-"))
        for t, (a, b) in sy.PAIRS.items():
            for i, r in enumerate(g[a]):
                for j, c in enumerate(g[b]):
                    if (x[r] + x[c]) % 2:
                        continue
                    z = self.z[t, i, j] = self.new(1)
                    self.limit(z, r, c)
                    by.setdefault((t, "r", i), []).append(z)
                    by.setdefault((t, "c", j), []).append(z)
        for zs in by.values():
            self.add([(z, 1) for z in zs], -np.inf, 1)
        n = len(hu)
        self.u, self.w = {i: self.new(1) for i in hu}, {j: self.new(1) for j in hd}
        self.add([(k, 1) for k in [*self.u.values(), *self.w.values()]], n + 1, n + 1)
        for i in hu:
            for j in hd:
                self.add([*self.charge(g["Hu+"][i], g["L-"][j]), (self.u[i], -2 * self.big),
                          (self.w[j], -2 * self.big)], self.d - 4 * self.big, np.inf)
        top = g["Hu-"].index(121)
        self.add([(self.u[top], 1)], 1, 1)
        self.add([(z, 1) for (t, i, _), z in self.z.items() if t == "Hu L" and i == top], 0, 0)
        self.add([(z, 1) for z in self.z.values()], total, np.inf)

    def yukawas(self):
        """A down-type and a lepton entry for the three families, with H_d and the L, d, e that a zero block leaves
        free: only necessary, for each Q some d and H_d in the light block with charge <= -d or a cubic."""
        g, x, m = self.m.sets(), self.x, self.m
        hp = (-x[g["Q"][0]] - x[g["u"][0]]) % 2
        hu, hd = list(self.u), list(self.w)
        assert hp is not None
        for a, b, hs, w, h in ((g["Q"], g["u"], hu, self.u, "Hu-"), (g["Q"], g["d"], hd, self.w, "L-")):
            use = {}
            for q in a:
                zs = []
                for r in b:
                    if (x[q] + x[r] + x[g[h][hs[0]]]) % 2:
                        continue
                    y = self.new(1)
                    row = [(y, -1)]
                    for k in hs:
                        z = self.new(1)
                        if not m.free[[q, r, g[h][k]]].sum(0).any() and m.fl.allowed((q, r, g[h][k])):
                            pass
                        else:
                            self.limit(z, q, r, g[h][k])
                        self.add([(z, 1), (w[k], -1)], -np.inf, 0)
                        row.append((z, 1))
                    self.add(row, 0, np.inf)
                    zs.append(y)
                    use.setdefault(r, []).append(y)
                self.add([(y, 1) for y in zs], 1, np.inf)
            for zs in use.values():
                self.add([(y, 1) for y in zs], -np.inf, 1)

    def solve(self, neg, limit):
        self.add([(b, -1) for b in self.b], -np.inf, neg - len(self.b))
        r = [(i, c, v) for i, (row, _, _) in enumerate(self.rows) for c, v in row]
        i, c, v = zip(*r, strict=True)
        a = ss.csr_matrix((v, (i, c)), (len(self.rows), len(self.kind)))
        goal = np.zeros(len(self.kind))
        goal[self.b] = -self.weight
        goal[list(self.z.values())] = -1
        return milp(goal, constraints=LinearConstraint(a, [r[1] for r in self.rows], [r[2] for r in self.rows]),
                    integrality=self.kind, bounds=Bounds(self.lo, self.hi), options={"time_limit": limit})


def main(neg=20, total=26, limit=100, yuk=1):
    t0, p = time.time(), Program()
    p.masses(int(total))
    if int(yuk):
        p.yukawas()
    r = p.solve(int(neg), float(limit))
    print("neg <=", neg, "massive pairs >=", total, r.message[-70:], round(time.time() - t0), "s")
    if r.x is None:
        return
    on = [k for k, b in enumerate(p.b) if r.x[b] > 0.5]
    print("fields with f > 0:", len(on), "f < 0:", len(p.b) - len(on), "massive pairs", round(sum(r.x[z] for z in p.z.values())),
          "charge rank", np.linalg.matrix_rank(p.m.free[[p.ids[k] for k in on]]))
    print("A", on, "\nf", np.round(r.x[p.f], 4).tolist())


if __name__ == "__main__":
    main(*sys.argv[1:])
