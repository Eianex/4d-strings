"""Three checks of reports/s5-vacua.md whose code was missing (S5c), written on top of e6_v21.py.

`b_minus_l`  section 3.1: a combination b of the U(1) with b = 1/3 on three Q, -1/3 on three u^c and
             three d^c, -1 and +1 on three L and three e^c, 0 on one pair H_u, H_d, and opposite
             values on every extra pair; then the charges of the neutral fields, and the rank that
             the neutral fields with b = 0 or even b can break with D = 0.
`mu_blocks`  section 3.2: r rows of H_u and c columns of L (r + c = one more than the block of the
             Higgs parity) without a mass term to all orders. By duality that needs a functional
             u >= 0 on the vevs with u > 0 on the block; W must keep a term (order <= 6) and
             every triplet D must find its own d^c with u <= 0 (a possible mass).
`rational`   table 2: orders of the masses of Q + Qbar and of the triplets D at the rational point
             of the torus, without moduli.
Run: python agents/opus-5.5-high/scripts/e6_s5_vacua_extra.py bl|mu|rational      (minutes)
"""

import itertools
import sys
from collections import Counter

import numpy as np
import scipy.sparse as ssp
from e6_v21 import V21, Residual, Table, Vevs, growth, vector
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

EVEN = [i for i in range(52) if i not in (7, 8, 9, 12, 13, 14, 21, 22, 23, 24, 25, 26)]


class Rows:
    """A mixed-integer program written row by row."""

    def __init__(self):
        self.r, self.c, self.v, self.lo, self.hi, self.lb, self.ub, self.kind = ([] for _ in
                                                                                 range(8))

    def var(self, n=1, low=0., high=1., kind=1):
        self.lb += [low] * n
        self.ub += [high] * n
        self.kind += [kind] * n
        return len(self.lb) - n

    def add(self, terms, low, high):
        for i, x in terms:
            if x:
                self.r.append(len(self.lo))
                self.c.append(i)
                self.v.append(float(x))
        self.lo.append(low)
        self.hi.append(high)

    def solve(self, cost, seconds):
        a = ssp.csr_matrix((self.v, (self.r, self.c)), (len(self.lo), len(self.lb)))
        return milp(cost, constraints=LinearConstraint(a, self.lo, self.hi),
                    integrality=self.kind, bounds=Bounds(self.lb, self.ub),
                    options={"time_limit": seconds, "mip_rel_gap": .5})


def roles(t, on):
    """{role: fields, one weight per multiplet}; hypercharge from ``hyper``."""
    y = t.q @ np.array(t.hyper(on)[0], float)
    c = [tuple(x) for x in t.col.tolist()]
    quark = [i for i in range(len(y)) if c[i] in ((1, 0), (-1, 0)) and t.t3[i] == 1]
    unit = np.abs(y[quark]).min()
    y = np.round(y / unit).astype(int)
    one = next(k for k, n in Counter(c[i] for i in quark for _ in range(t.n[i])
                                     if abs(y[i]) == 1).most_common(1))
    if y[next(i for i in quark if c[i] == one and abs(y[i]) == 1)] < 0:
        y = -y
    bar = tuple(-x for x in one)
    name = {"Q": (one, 1, 1), "Qb": (bar, -1, -1), "u": (bar, 0, -4), "d": (bar, 0, 2),
            "D": (one, 0, -2), "H": ((0, 0), 1, 3), "Hm": ((0, 0), -1, 3), "L": ((0, 0), -1, -3),
            "Lp": ((0, 0), 1, -3), "e": ((0, 0), 0, 6), "X": (bar, 1, 5), "Xb": (one, -1, -5),
            "O": ((1, 1), 0, 0), "Ob": ((-1, -1), 0, 0), "T": ((0, 0), 2, 0),
            "Tb": ((0, 0), -2, 0)}
    return {k: [i for i in range(len(y)) if (c[i], t.t3[i], y[i]) == v and not t.hid[i].any()
                for _ in range(t.n[i])] for k, v in name.items()}


def breaks(t, idx):
    """Rank of the charges that the fields idx can turn on with D = 0 (0: not D-flat)."""
    q, n = t.q[idx].astype(float), len(idx)
    s = linprog(np.r_[np.zeros(n), -np.ones(n), 0], A_eq=np.c_[q.T, np.zeros((14, n)), t.trace / 6],
                b_eq=np.zeros(14), A_ub=np.c_[-np.eye(n), np.eye(n), np.zeros(n)],
                b_ub=np.zeros(n), bounds=[(0, None)] * n + [(0, 1)] * n + [(1, None)])
    return 0 if s.status else int(np.linalg.matrix_rank(q[s.x[n:2 * n] > .5]))


def b_minus_l(t, m, seconds=300, big=60., seed=0):
    g = Rows()
    b = g.var(14, -10., 10., 0)

    def f(q):
        return [(b + k, float(q[k]) / 6) for k in range(14)]

    def when(q, value, j):
        g.add(f(q) + [(j, big)], -np.inf, value + big)
        g.add(f(q) + [(j, -big)], value - big, np.inf)
    for r in t.roots:
        g.add(f(r), 0, 0)
    for k, value in (("Q", 1 / 3), ("u", -1 / 3), ("e", 1.)):              # no mirrors in S5c
        for i in m[k]:
            g.add(f(t.q[i]), value, value)

    def split(xs, ys, value, higgs):
        fam = g.var(len(ys))
        g.add([(fam + j, 1) for j in range(len(ys))], 3, 3)
        hu, hd = g.var(len(xs), high=float(higgs)), g.var(len(ys), high=float(higgs))
        if higgs:
            g.add([(hu + i, 1) for i in range(len(xs))], 1, 1)
            g.add([(hd + j, 1) for j in range(len(ys))], 1, 1)
        z = g.var(len(xs) * len(ys))
        for i, x in enumerate(xs):
            g.add([(z + i * len(ys) + j, 1) for j in range(len(ys))] + [(hu + i, 1)], 1, 1)
            when(t.q[x], 0, hu + i)
            for j, y in enumerate(ys):
                when(t.q[x] + t.q[y], 0, z + i * len(ys) + j)
        for j, y in enumerate(ys):
            g.add([(z + i * len(ys) + j, 1) for i in range(len(xs))] + [(fam + j, 1), (hd + j, 1)],
                  1, 1)
            when(t.q[y], value, fam + j)
            when(t.q[y], 0, hd + j)
    split(m["D"], m["d"], -1 / 3, False)
    split(m["H"], m["L"], -1., True)
    cost = np.zeros(len(g.lb))
    cost[:14] = np.random.default_rng(seed).normal(size=14)
    s = g.solve(cost, seconds)
    if s.x is None:
        return s.message
    v = np.round(t.q[t.sing] @ s.x[:14] / 6, 4) + 0.
    zero = [i for i, x in zip(t.sing, v, strict=True) if abs(x) < 1e-3]
    two = [i for i, x in zip(t.sing, v, strict=True) if abs(x / 2 - round(x / 2)) < 1e-3]
    return {"b . Tr q": round(float(s.x[:14] @ t.trace) / 6, 6),
            "charges of the neutral fields": dict(sorted(Counter(v.tolist()).items())),
            "rank with b = 0": breaks(t, zero), "rank with b even": breaks(t, two)}


def mu_blocks(t, m, on, seconds=60, big=30.):
    """Counter of the outcomes for the vevs ``on`` (positions in the list of singlets)."""
    idx = [t.sing[i] for i in on if t.q[t.sing[i]].any()]
    res = Residual(t, idx)
    two = [k for k, n in enumerate(res.type) if n and n % 2 == 0]

    def par(i):
        c = res.cls(vector(t, i))
        return tuple(c[k] % res.type[k] for k in two)
    v, keep = Vevs(t, idx, 3), {}
    for k in range(3, 7):
        for x in v.terms((), k):
            keep[frozenset(x)] = 1
    terms = list(keep)
    h, low = m["H"], m["L"]
    groups = {}
    for i in h:
        groups.setdefault(par(i), [[], []])[0].append(i)
    for j in low:
        neg = next((p for p in groups if all((a + b) % res.type[k] == 0 for a, b, k in
                                             zip(p, par(j), two, strict=True))), None)
        if neg is not None:
            groups[neg][1].append(j)
    out, n, scale = Counter(), len(idx), 25 * big
    for rows, cols in groups.values():
        if len(rows) != len(cols):
            continue                                                        # the leptons
        for r in range(1, len(rows) + 1):
            for x, y in itertools.product(itertools.combinations(rows, r), itertools.combinations(
                    cols, len(rows) + 1 - r)):
                if any(not (t.q[i] + t.q[j]).any() for i, j in itertools.product(x, y)):
                    out["contains the special pair"] += 1
                    continue
                g = Rows()
                u = g.var(14, -big, big, 0)
                a, w = g.var(n), g.var(len(terms))
                f, c = g.var(n, 0., 1000., 0), g.var(1, 1., 1000., 0)

                def dot(q, u=u):
                    return [(u + k, float(q[k])) for k in range(14)]
                for i in range(n):
                    g.add(dot(t.q[idx[i]]) + [(a + i, -scale)], -scale, np.inf)
                    g.add([(f + i, 1), (a + i, -1000)], -np.inf, 0)
                for k in range(14):
                    g.add([(f + i, t.q[idx[i], k]) for i in range(n)] + [(c, t.trace[k] / 6)], 0, 0)
                for i, j in itertools.product(x, y):
                    g.add(dot(t.q[i] + t.q[j]), 1, np.inf)
                z = g.var(len(m["D"]) * len(m["d"]))
                for i, tri in enumerate(m["D"]):
                    g.add([(z + i * len(m["d"]) + j, 1) for j in range(len(m["d"]))], 1, 1)
                    for j, bar in enumerate(m["d"]):
                        k = z + i * len(m["d"]) + j
                        if any((e + h_) % res.type[o] for e, h_, o in zip(par(tri), par(bar), two,
                                                                          strict=True)):
                            g.ub[k] = 0
                        g.add(dot(t.q[tri] + t.q[bar]) + [(k, scale)], -np.inf, scale)
                for j in range(len(m["d"])):
                    g.add([(z + i * len(m["d"]) + j, 1) for i in range(len(m["D"]))], 0, 1)
                g.add([(w + k, 1) for k in range(len(terms))], 1, np.inf)
                for i in range(n):
                    for k, s in enumerate(terms):
                        if idx[i] in s:
                            g.add(dot(t.q[idx[i]]) + [(w + k, scale)], -np.inf, scale)
                            g.add([(a + i, 1), (w + k, -1)], 0, np.inf)
                            g.add([(f + i, 1), (w + k, -.05)], 0, np.inf)
                s = g.solve(np.zeros(len(g.lb)), seconds)
                out["infeasible" if s.status == 2 else "open" if s.x is None else "possible"] += 1
    return dict(out)


def rational(top=13, vevs=V21):
    """Orders of the masses at the rational point; the vevs are matched by charge and label."""
    t, r = Table(), Table("fields, rational point")
    key = {(int(r.a[i]), *map(int, r.q[i]), *map(int, r.lab[i])): i for i in range(len(r.q))}
    on = [key[int(t.a[j]), *map(int, t.q[j]), *map(int, t.lab[j])] for j in
          (t.sing[i] for i in vevs)]
    v, m, out = Vevs(r, on, (top + 1) // 2), roles(r, on), {}
    for x, y in (("Qb", "Q"), ("D", "d")):
        z = []
        for i in m[x]:
            z.append([])
            for j in m[y]:
                k = next((k for k in range(1, top + 1) if 1 in v.terms((i, j), k).values()), None)
                z[-1].append(k)
        out[f"{x} {y}, {len(z)} pairs: rank up to each order"] = growth(z)
    return out


def main(mode):
    t = Table()
    m = roles(t, [t.sing[i] for i in V21])
    if mode == "bl":
        for seed in range(2):
            print(b_minus_l(t, m, seed=seed), flush=True)
    elif mode == "mu":
        print(mu_blocks(t, m, EVEN), flush=True)
    else:
        print(rational(), flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
