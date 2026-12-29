# ruff: noqa: E501, E741
"""Which neutral fields can be on in M32 with D = 0, F without an unbalanced term and the masses asked for (task m32-vacuum).

One integer programme.  b_i = 1: field i is on; x_i = |v_i|^2 >= X0 b_i.  D = 0 of the commuting generators exactly; partners in one
multiplet are not on together, so the other D terms vanish.  For every neutral field k the F term dW/dk (monomials of W up to
degree 5) has no term on, or at least two.  number of F equations <= fields on - broken generators.
"""

import itertools
import pickle
import time

import numpy as np
from m32_orders import Terms, fields, load, neutral
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

X0 = 0.02


def monomials(s, on, top, path):
    """Allowed terms of W in the fields `on`, degree 3 to top."""
    try:
        return pickle.load(open(path, "rb"))
    except FileNotFoundError:
        pass
    T = Terms(s, on, top - 1)
    out = {n: set() for n in range(3, top + 1)}
    for k in on:
        for n, ms in T.coupled((k,)).items():
            out[n + 1] |= {tuple(sorted((k, *m))) for m in ms}
    pickle.dump(out, open(path, "wb"))
    return out


def derivatives(W, on, top):
    """{k: [set of fields in the monomial dW/dk]}, one entry for each different monomial."""
    out = {k: set() for k in on}
    for n, ms in W.items():
        if n <= top:
            for m in ms:
                for k in set(m):
                    r = list(m)
                    r.remove(k)
                    out[k].add(tuple(r))
    return out


class Program:
    def __init__(self, s, on, W, top, count=True):
        """count: also ask that the F equations are not more than the free directions."""
        self.s, self.on = s, on
        self.at = {i: n for n, i in enumerate(on)}
        self.rows, self.lo, self.hi, self.n = [], [], [], 2 * len(on)
        self.cost = {}
        N = len(on)
        P = s.P[on]
        q = P @ np.linalg.svd(P, full_matrices=False)[2][:np.linalg.matrix_rank(P, tol=1e-6)].T
        for a in range(q.shape[1]):
            self.add({N + i: q[i, a] for i in range(N)}, 0, 0)
        for i in range(N):
            self.add({N + i: 1, i: -1}, -np.inf, 0)
            self.add({N + i: 1, i: -X0}, 0, np.inf)
        self.y = {}
        F = derivatives(W, on, top)
        self.F = F
        E = []
        for k in on:
            M = sorted({tuple(sorted(set(m))) for m in F[k]})   # powers count as the same 0/1 product
            mult = [sum(tuple(sorted(set(m))) == u for m in F[k]) for u in M]
            ys = [self.mono(u) for u in M]
            if not M:
                continue
            for y, m in zip(ys, mult, strict=True):
                if m == 1:
                    c = {z: 1 for z in ys if z != y}
                    c[y] = -1
                    self.add(c, 0, np.inf)
            if count:
                e = self.new()
                E.append(e)
                for y in ys:
                    self.add({e: 1, y: -1}, 0, np.inf)
        if count:
            self.add({**{e: 1 for e in E}, **{i: -1 for i in range(N)}}, -np.inf, -np.linalg.matrix_rank(P, tol=1e-6))
        # partners of one multiplet
        for i, j in itertools.combinations(on, 2):
            if np.abs(s.q[i] - s.q[j]).max() < 1e-6 and np.abs(s.H[i] - s.H[j]).max() < 1e-6 and (np.abs(s.gauge - (s.P[i] - s.P[j])).max(1) < 1e-6).any():
                self.add({self.at[i]: 1, self.at[j]: 1}, -np.inf, 1)

    def new(self):
        self.n += 1
        return self.n - 1

    def add(self, c, lo, hi):
        self.rows.append(c)
        self.lo.append(lo)
        self.hi.append(hi)

    def mono(self, u):
        """0/1 variable: all fields of u on."""
        if len(u) == 1:
            return self.at[u[0]]
        if u not in self.y:
            y = self.y[u] = self.new()
            for i in u:
                self.add({y: 1, self.at[i]: -1}, -np.inf, 0)
            self.add({y: -1, **{self.at[i]: 1 for i in u}}, -np.inf, len(u) - 1)
        return self.y[u]

    def off(self, *u):
        self.add({self.at[i]: 1 for i in set(u)}, -np.inf, len(set(u)) - 1)

    def some(self, ms, least=1):
        self.add({self.mono(tuple(sorted(set(m)))): 1 for m in ms}, least, np.inf)

    def solve(self, limit=300, most=None, sign=1):
        N = len(self.on)
        if most:
            self.add({i: 1 for i in range(N)}, -np.inf, most)
        r = [(a, b, v) for a, c in enumerate(self.rows) for b, v in c.items()]
        A = coo_matrix(([t[2] for t in r], ([t[0] for t in r], [t[1] for t in r])), shape=(len(self.rows), self.n)).tocsr()
        c = np.zeros(self.n)
        c[:N] = sign
        integ = np.ones(self.n)
        integ[N:2 * N] = 0
        t = time.time()
        z = milp(c, constraints=LinearConstraint(A, self.lo, self.hi), integrality=integ, bounds=Bounds(0, 1), options={"time_limit": limit, "mip_rel_gap": 0.3})
        self.time = time.time() - t
        if z.x is None:
            return None, z.status
        return [i for n, i in enumerate(self.on) if z.x[n] > 0.5], {i: float(z.x[N + n]) for n, i in enumerate(self.on) if z.x[n] > 0.5}


def demands(p, s, odd, T, light=(192, 193), even=True, deg=4):
    """Set C (light = the two H_u of the top) and D (light = the four H_u that could be light): what is asked."""
    Hu = [156, 157, 158, 192, 193, 194]
    tab = lambda A, B, skip=(): [[m for a in A for n, ms in T.coupled((a, b)).items() if (a, b, n) not in skip for m in ms] for b in B]      # noqa: E731
    p.off(300)                                                         # 300 would pair the Q of the top with the mirror Q
    p.some([(201, 304), (202, 304)])                                   # Q pair
    for i in (113, 294, 303):                                          # odd d pair; odd Higgs and one e pair; one e pair
        p.some([(i,)])
    p.some([(162,), (163,)])                                           # Higgs pairs
    p.some([(10, 257)])
    a, t = [37, 39, 41, 70, 72, 74], [242, 240, 238] * 2
    p.some(list(zip(a, t, strict=True)))
    p.some([(x - 1, y) for x, y in zip(a, t, strict=True)])
    for c in tab((192, 193, 194), (291,), {(194, 291, 2)}):
        p.some(c)
    for h in light:                                                    # no mass between H_d 133 (bottom, tau) and the light H_u up to 4 vevs
        for n, ms in T.coupled((h, 133)).items():
            if n <= deg:
                for m in ms:
                    p.off(*m)
    assert 133 in fields(s, "Hd") and set(Hu) <= set(fields(s, "Hu"))
    for c in tab((9, 120, 159, 160, 252, 293), (11,), {(120, 11, 2)}) + tab((8,), (103,)):
        p.some(c)
    if even:
        for c in tab((132, 168, 169), (27, 60, 99)) + [[m for b in (27, 60, 99) for ms in T.coupled((a, b)).values() for m in ms] for a in (132, 168, 169)]:
            p.some(c)


if __name__ == "__main__":
    s, odd, _ = load()
    o = odd[1]
    on = neutral(s, o)
    W = monomials(s, on, 5, "/tmp/m32-vacuum/W5.pkl")
    print("terms of W by degree, all 70 fields on:", {n: len(m) for n, m in W.items()})
    T = Terms(s, on, 4)
    for name, light in (("C", (192, 193)), ("D", (192, 193, 156, 194))):
        p = Program(s, on, W, 5)
        demands(p, s, o, T, light)
        r = p.solve(400)
        print(name, len(r[0]) if r[0] else r, r[0], "seconds", round(p.time))
    from m32_physics import SETS
    for name, on1 in SETS.items():                                     # the sets of the report pass the same conditions
        for light in ((192, 193), (192, 193, 156, 194)):
            p = Program(s, on, W, 5)
            demands(p, s, o, T, light)
            for i in on:
                p.add({p.at[i]: 1}, float(i in on1), float(i in on1))
            print("set", name, "light H_u", light, "passes", p.solve(200)[0] == sorted(on1))
