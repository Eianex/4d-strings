"""Vacuum candidate V21 of S5c, checked again with code that shares nothing with e6_s5_vacua.py.

Input: data/e6_v21_fields.json, the left-handed fields of S5c at the place of the torus where the
special Higgs pair is massless (charges, H-momenta and discrete labels of e6_model_s5.py). The
rules are written again here: a term of W is a multiset of fields whose sums obey `Table.steps`.

`Table`     roles from the roots; hypercharge is DERIVED: the only U(1) that V21 leaves.
`terms`     every monomial of vevs up to a given order that completes a product (exact, by a linear
            hash of the charges and a meet in the middle); each one carries `odd` = it needs an odd
            number of plane-3 moduli.
`residual`  the full group that the vevs leave: (lattice of fields) / (rules, roots, vevs).
Run: python agents/opus-5.5-high/scripts/e6_v21.py [--save]          (no caches, about 3 minutes)
"""

import itertools
import json
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parents[1] / "data"
V21 = (2, 3, 4, 5, 6, 10, 11, 15, 16, 18, 19, 20, 28, 29, 34, 35, 36, 40, 43, 45, 46)
MOD = np.array([6, 2, 3, 2, 2, 3, 6])                       # a, b, A2, D4 v, D4 s, R3, R6
GOAL = np.array([0, 0, 0, 0, 0, 1, 4])                      # labels of a term of W


class Table:
    def __init__(self, key="fields", path=ROOT / "e6_v21_fields.json"):
        d = json.loads(Path(path).read_text())
        self.d, f = d, d[key]
        self.a, self.b, self.n = (np.array([x[i] for x in f]) for i in range(3))
        self.q, self.r, self.lab, self.p = (np.array([x[i] for x in f]) for i in range(3, 7))
        self.disc = np.c_[self.a, self.b, self.lab]
        self.gi, self.trace = np.array(d["gi"]), np.array(d["trace 6q"])
        c, w, h = (np.array(d[k]).reshape(-1, 14) for k in ("colour roots", "weak root",
                                                            "hidden roots"))
        self.roots = np.r_[c, w, h]

        def dynkin(root):
            x = 2 * self.q @ self.gi @ root / (root @ self.gi @ root)
            assert np.abs(x - np.round(x)).max() < 1e-6
            return np.round(x).astype(int)

        def simple(z):
            return next((x, y) for x, y in itertools.permutations(z, 2)
                        if (x + y).any() and x @ self.gi @ y < -1e-6)
        s = simple(c)
        self.col = np.array([dynkin(x) for x in s]).T
        self.t3 = dynkin(w[0])
        s = simple(h)
        self.hid = np.array([dynkin(x) for x in s]).T
        rng = np.random.default_rng(5)
        self.hash = rng.integers(-2**62, 2**62, 14)
        self.hq = (self.q * self.hash).sum(1)                                 # linear mod 2^64
        self.sing = [i for i in d["singlets"]] if key == "fields" else None

    def hyper(self, on):
        """All the U(1) that kill the vevs and the roots (rows), as functionals on 6q."""
        m = sp.Matrix(np.r_[self.q[list(on)], self.roots].tolist()).nullspace()
        return [np.array(x.T.tolist()[0], object) for x in m]

    def steps(self, idx):
        """Is the product of the fields idx a term of W? 0 no, 1 yes, 2 with an odd number of
        moduli. Exact: charges, H-momentum of planes 1 and 2 up to picture changes, labels."""
        idx = list(idx)
        if self.q[idx].sum(0).any():
            return 0
        r = -6 - self.r[idx, :2].sum(0)
        lab = (self.disc[idx].sum(0) - GOAL)
        if (r < 0).any() or (r % 6).any() or (lab[:6] % MOD[:6]).any() or lab[6] % 3:
            return 0
        a = set(self.a[idx])
        if len(idx) < 3 and lab[6] % 6 == 0:
            return 0
        if 1 in a or (a & {2, 4} and 3 in a):
            return 2 if lab[6] % 6 else 1
        return int(len(idx) == 3 and self.cubic(idx))

    def cubic(self, idx):
        return not (self.q[idx].sum(0).any() or self.p[idx].sum(0).any()
                    or (self.r[idx].sum(0) != -6).any() or self.a[idx].sum() % 6
                    or self.b[idx].sum() % 2)


class Vevs:
    def __init__(self, t, on, top=6):
        """on: indices of fields of t; top: largest half of a monomial."""
        self.t, self.on = t, np.array(sorted(on))
        self.half = []
        for k in range(top + 1):
            c = np.array(list(itertools.combinations_with_replacement(range(len(on)), k)),
                         dtype=np.int8).reshape(-1 if k else 1, k)
            h = t.hq[self.on][c].sum(1) if k else np.zeros(1, np.int64)
            o = np.argsort(h, kind="stable")
            self.half.append((h[o], c[o]))

    def terms(self, off, k):
        """{sorted tuple of k vevs (indices of t): 1 or 2} that complete ``off``."""
        t, out = self.t, {}
        k1 = k // 2
        (h1, c1), (h2, c2) = self.half[k1], self.half[k - k1]
        need = -h1 - (t.hq[list(off)].sum() if len(off) else 0)
        lo, hi = np.searchsorted(h2, need, "left"), np.searchsorted(h2, need, "right")
        num = hi - lo
        if not num.any():
            return out
        i = np.repeat(np.arange(len(num)), num)
        j = np.arange(len(i)) - np.repeat(np.cumsum(num) - num, num) + lo[i]
        c = np.unique(np.sort(np.c_[c1[i], c2[j]].astype(int), 1), axis=0)
        m, off = self.on[c], list(off)
        idx = np.c_[np.tile(np.array(off, int), (len(m), 1)), m]
        r = -6 - t.r[idx, :2].sum(1)
        lab = t.disc[idx].sum(1) - GOAL
        a = t.a[idx]
        kind = (a == 1).any(1) | (((a == 2) | (a == 4)).any(1) & (a == 3).any(1))
        good = (~t.q[idx].sum(1).any(1) & (r >= 0).all(1) & ~(r % 6).any(1)
                & ~(lab[:, :6] % MOD[:6]).any(1) & (lab[:, 6] % 3 == 0) & kind)
        half = lab[:, 6] % 6 != 0
        if idx.shape[1] < 3:
            good &= half
        for x in np.flatnonzero(good):
            out[tuple(sorted(m[x].tolist()))] = 2 if half[x] else 1
        if idx.shape[1] == 3:
            for x in np.flatnonzero(~good):
                if s := t.steps(idx[x]):
                    out[tuple(sorted(m[x].tolist()))] = s
        return out

    def order(self, off, top=7, start=0):
        """(lowest order, its terms) up to ``top`` vevs, or (None, {})."""
        for k in range(start, top + 1):
            if x := self.terms(off, k):
                return k, x
        return None, {}


def term_rank(z, top):
    """Generic rank of a matrix of orders (None = zero) keeping the entries of order <= top."""
    m = np.array([[0 if x is None or x > top else 1 for x in r] for r in z], float)
    return int(np.linalg.matrix_rank(m * np.random.default_rng(1).normal(size=m.shape)))


def growth(z):
    v = sorted({x for r in z for x in r if x is not None})
    out, last = {}, 0
    for k in v:
        if (r := term_rank(z, k)) > last:
            out[k], last = r, r
    return out


def dflat(t, on):
    """Exact positive solution of sum n q = -Tr q with every vev on (n in units of 1/(48 pi^2))."""
    q, n = t.q[list(on)], len(on)
    s = linprog(np.r_[np.zeros(n), -1], A_eq=np.c_[q.T, np.zeros(14)], b_eq=-t.trace,
                A_ub=np.c_[-np.eye(n), np.ones(n)], b_ub=np.zeros(n), bounds=[(0, 60)] * (n + 1))
    if s.status:
        return None
    # exact: fix all but a basis to rationals
    _, piv = sp.Matrix(q.T.tolist()).rref()
    free = [i for i in range(n) if i not in piv]
    x = {i: Fr(s.x[i]).limit_denominator(6) for i in free}
    rhs = sp.Matrix([-int(a) - sum(sp.Rational(x[i].numerator, x[i].denominator) * int(q[i, k])
                                   for i in free) for k, a in enumerate(t.trace)])
    y, par = sp.Matrix(q[list(piv)].T.tolist()).gauss_jordan_solve(rhs)
    assert not par
    x |= {i: Fr(int(v.p), int(v.q)) for i, v in zip(piv, y, strict=True)}
    assert min(x.values()) > 0
    return [x[i] for i in range(n)]


def relations(t):
    rel = [[*r, *[0] * 9] for r in t.roots.tolist()]
    rel += [[0] * 14 + [6 * (i == j) for i in range(2)] + [0] * 7 for j in range(2)]
    rel += [[0] * 16 + [int(m) * (i == j) for i in range(7)] for j, m in enumerate(MOD)]
    return rel + [[0] * 22 + [3]]                                              # moduli on


def vector(t, i):
    return [*map(int, t.q[i]), int(t.r[i, 0]), int(t.r[i, 1]), *map(int, t.disc[i])]


class Residual:
    """Characters of (lattice of all the fields and W) / (relations, vevs): what the vevs leave."""

    def __init__(self, t, on):
        from sympy.matrices.normalforms import smith_normal_decomp

        from strings4d.front_a3 import _int_row_reduce
        self.w = [0] * 14 + [-6, -6] + [int(x) for x in GOAL]
        rel = relations(t) + [vector(t, i) for i in on]
        h, _, k = _int_row_reduce(rel + [vector(t, i) for i in range(len(t.q))] + [self.w])
        self.basis = np.array(h[:k], float)
        self.inv = np.linalg.pinv(self.basis)
        h, _, r = _int_row_reduce([self.coords(v) for v in rel])
        d, _, v = smith_normal_decomp(sp.Matrix(h[:r]))
        self.v = np.array(v.tolist(), object)
        self.mod = [abs(int(d[i, i])) if i < r else 0 for i in range(k)]
        self.keep = [i for i in range(k) if self.mod[i] != 1]
        self.type = [self.mod[i] for i in self.keep]

    def coords(self, v):
        c = np.round(np.array(v, float) @ self.inv)
        assert np.abs(c @ self.basis - np.array(v, float)).max() < 1e-6
        return [int(x) for x in c]

    def cls(self, v):
        c = np.array(self.coords(v), object) @ self.v
        return tuple(int(c[i]) % self.mod[i] if self.mod[i] else int(c[i]) for i in self.keep)


# ------------------------------------------------------------------ the mirror P of plane 2
def mirror(t):
    """(partner, k): P reflects the left charge e = 6q[12] and the right A2 momentum along
    lambda_1. Every field has equal and opposite components along the two, so P is X -> -X of an
    ordinary boson: an exact symmetry at every plane-3 modulus. c(P m) = (-1)^k(m) c(m), where
    k = sum of k_i - 1/3 counts the pairs of plane-2 currents that P exchanges with a sign."""
    e = np.zeros(14)
    e[12] = 1
    q = np.round(t.q - np.outer(2 * t.q @ t.gi @ e / (e @ t.gi @ e), e)).astype(int)
    p = t.p.copy()
    p[:, 0] = -t.p[:, 0] - t.p[:, 1]
    # components: left x^2 and right y^2 (6q, 6p), opposite signs
    x = t.q @ t.gi @ e / np.sqrt(e @ t.gi @ e) / 6
    y = (2 * t.p[:, 0] + t.p[:, 1]) / 3 / np.sqrt(2 / 3) / 6
    null = np.abs(x + y).max() < 1e-9
    at = {(int(a), *map(int, u), *map(int, r), *map(int, v)): i
          for i, (a, u, r, v) in enumerate(zip(t.a, t.q, t.r, t.p, strict=True))}
    part = np.array([at.get((int(a), *map(int, u), *map(int, r), *map(int, v)), -1)
                     for a, u, r, v in zip(t.a, q, t.r, p, strict=True)])
    fix = -t.p[:, 0] / 6 + (2 * t.p[:, 0] + t.p[:, 1]) / 12               # in units of alpha_2
    return part, (-t.r[:, 1] / 6 + fix) / 3, null
