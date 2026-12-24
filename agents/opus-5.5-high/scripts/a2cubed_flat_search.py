# ruff: noqa: E501
"""Search for D-flat sets of vevs that keep one H_u light and give mass to the other pairs (a2cubed-flat).

Mixed-integer program (HiGHS in scipy). Unknowns: s_i in {0, 1} (component i has a vev), |v_i|^2 >= LOW s_i with
sum |v_i|^2 q_i = -t; at most one component of each hidden doublet, so no off-diagonal D-term; a covector y with
y.q_i >= 0 on the vevs and y.(q_H + q_L) >= 1 for every L: then no neutral product of that H_u, any L and vevs
exists at any order (`protect`). For the pairs: a matching of the mass matrix by monomials whose vevs are all on.
The answer is checked outside: exact D-flatness in rationals, exact covector, numerical rank.
"""

import time
from collections import defaultdict

import a2cubed_flat_lib as fl
import a2cubed_flat_masses as fm
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

LOW, BIG = 0.05, 40.0


class Program:
    def __init__(self, f, light, on=None):
        self.f, self.light = f, light
        self.s = sorted(on or f.of["1"])
        self.nv, self.rows, self.lo, self.hi = 0, [], [], []
        self.lb, self.ub, self.int, self.cost = [], [], [], []
        n = len(self.s)
        self.on = {i: v for i, v in zip(self.s, self.add(n, 0, 1, 1), strict=True)}
        self.v = {i: v for i, v in zip(self.s, self.add(n, 0, BIG, 0), strict=True)}
        for i in self.s:
            self.row({self.v[i]: 1, self.on[i]: -BIG}, -np.inf, 0)
            self.row({self.v[i]: 1, self.on[i]: -LOW}, 0, np.inf)
        for k in range(len(f.t)):
            r = {self.v[i]: f.x[i, k] / 2592 for i in self.s}
            self.row(r, -f.t[k] / 2592, -f.t[k] / 2592)
        if f.nh:
            for a, b in f.up[3].items():
                if a in self.on and b in self.on:
                    self.row({self.on[a]: 1, self.on[b]: 1}, 0, 1)

    def add(self, n, lo, hi, integer, cost=0.0):
        out = range(self.nv, self.nv + n)
        self.nv += n
        self.lb += [lo] * n
        self.ub += [hi] * n
        self.int += [integer] * n
        self.cost += [cost] * n
        return out

    def row(self, r, lo, hi):
        self.rows.append(r)
        self.lo.append(lo)
        self.hi.append(hi)

    def protect(self, h, ls, size=6.0):
        """No mass term of h with any of ls at any order, by one covector."""
        x = self.f.x / 2592
        r = x.shape[1]
        y = self.add(r, -size, size, 0)
        big = size * np.abs(x).sum(1).max()
        for i in self.s:
            c = {y[k]: x[i, k] for k in range(r) if x[i, k]}
            self.row(c | {self.on[i]: -big}, -big, np.inf)
        for j in ls:
            c = x[h] + x[j]
            self.row({y[k]: c[k] for k in range(r) if c[k]}, 1.0, np.inf)
        self.y = y

    def forbid(self, monos):
        """Not all vevs of a monomial at once."""
        for m in {frozenset(m) for m in monos}:
            self.row({self.on[i]: 1 for i in m}, 0, len(m) - 1)

    def match(self, name, terms, skip=(), need=None, weight=0.0):
        """Matching of the pairs of one type; terms {(i, j): {k: monomials}}. need None: all columns
        of the shorter side."""
        a, b = (self.f.of[z] for z in fm.PAIRS[name])
        a, b = [i for i in a if i not in skip], [i for i in b if i not in skip]
        left, right, cols = defaultdict(dict), defaultdict(dict), []
        for (i, j), t in terms.items():
            if i not in a or j not in b:
                continue
            for k, ms in t.items():
                for m in {frozenset(m) for m in ms}:
                    if not all(z in self.on for z in m):
                        continue
                    z = self.add(1, 0, 1, 0, weight * k)[0]  # bipartite: integral vertices
                    cols.append(z)
                    left[i][z] = right[j][z] = 1
                    for s in m:
                        self.row({z: 1, self.on[s]: -1}, -np.inf, 0)
        for d in (left, right):
            for r in d.values():
                self.row(r, 0, 1)
        need = min(len(a), len(b)) if need is None else need
        self.row(dict.fromkeys(cols, 1), need, np.inf)
        return cols

    def solve(self, cost_on=None, limit=120, gap=0.05, nodes=10**6):
        c = np.array(self.cost)
        for i, w in (cost_on or {}).items():
            c[self.on[i]] += w
        ri = [i for i, r in enumerate(self.rows) for _ in r]
        ci = [k for r in self.rows for k in r]
        va = [float(v) for r in self.rows for v in r.values()]
        m = coo_matrix((va, (ri, ci)), (len(self.rows), self.nv)).tocsr()
        t0 = time.time()
        r = milp(
            c,
            constraints=LinearConstraint(m, self.lo, self.hi),
            bounds=Bounds(self.lb, self.ub),
            integrality=self.int,
            options={"time_limit": limit, "mip_rel_gap": gap, "node_limit": nodes},
        )
        self.status, self.seconds, self.x = r.status, time.time() - t0, r.x
        if r.x is None:
            return None
        return [i for i in self.s if r.x[self.on[i]] > 0.5]


def component_terms(f, on, kinds, kmax):
    """{type: {(i, j): {k: component monomials}}}."""
    m = fm.Masses(f, on, 0, ())
    mono, out = fl.Monomials(f, on, kmax), {}
    for name in kinds:
        a, b = (f.of[z] for z in fm.PAIRS[name])
        out[name] = {
            (i, j): t
            for i in a
            for j in b
            if any((t := {k: mono.allowed((i, m.low[j]), k) for k in range(1, kmax + 1)}).values())
        }
    return out


def exact_point(f, on, seed=0):
    """Exact rational |v|^2 > 0 on all of `on`: average of exact vertices; None if some vev cannot be on."""
    rng, sols = np.random.default_rng(seed), []
    left = set(on)
    for _ in range(400):
        if not left:
            break
        i = min(left)
        c = rng.random(len(on)) * 0.01
        c[on.index(i)] = -1
        r = fl.lp(f, on, c, bounds=(0, BIG))
        if r.status:
            return None
        if r.x[on.index(i)] < 1e-7:
            return None
        s = near(f, on, r.x)
        sols.append(s)
        left -= set(s)
    w = fl.Fr(1, len(sols))
    out = {}
    for s in sols:
        for i, v in s.items():
            out[i] = out.get(i, 0) + w * v
    assert fl.dflat(f, out) and set(out) == set(on)
    return out


def near(f, on, x):
    s = fl.exact(f, on, np.where(np.abs(x) < 1e-7, 0, x))
    assert s is not None
    return s


def covector(f, on, h, ls):
    """Exact integers y with y.q >= 0 on the vevs and y.(q_h + q_l) > 0 for all ls, or None."""
    x = f.x / 2592
    a = -np.vstack([x[on], np.zeros((0, x.shape[1]))])
    b = np.zeros(len(a))
    a = np.vstack([a, -(x[h] + x[ls])])
    b = np.concatenate([b, -np.ones(len(ls))])
    # y in the orthogonal complement form: minimise |y|_1 for a simple vertex
    n = x.shape[1]
    r = fl.linprog(
        np.ones(2 * n), A_ub=np.hstack([a, -a]), b_ub=b, bounds=(0, None), method="highs-ds"
    )
    if r.status:
        return None
    y = r.x[:n] - r.x[n:]
    for den in range(1, 20000):
        z = np.round(y * den).astype(np.int64)
        if np.abs(z - y * den).max() < 1e-6 * den**0.5 or den % 5040 == 0:
            if (f.x[on] @ z >= 0).all() and ((f.x[h] + f.x[ls]) @ z > 0).all():
                return z.tolist()
    return None
