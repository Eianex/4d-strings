"""Recount of the superpotential terms of S5c with rules rebuilt from the right-moving algebra.

A term with fields f (bosonic r, right momentum p) and N-3 picture changes needs, exactly:
  sum q = 0, sum k = 0 mod 6;  n_i = -1 - sum r_i >= 0 picture changes in the planes i = 1, 2;
  sum p + (n_2 roots of A2 of height 1 mod 3) + (n_1 roots of D4 of height 1 mod 6)
        + (any number of roots of D4 of height 3 mod 6: plane 3 and its moduli) = 0.
Here d X^2 = E(a1) + E(a2) + E(-theta) in A2 and so on, so the number of roots of planes 1 and 2 is
exactly n_1, n_2 ("strict"). The rules of the repository keep only the classes of sum p and the
heights mod 3 and mod 6 ("classes"): the same equations with roots of either sign.
Subsectors: terms without theta^1 fields need theta^2 (or theta^4) and theta^3 fields ("n2" rule).
Nothing is imported from the repository; the table of fields was rebuilt by s5c_check_spectrum.py.
Run: python FILE   (terms to order 6 with the four sets of rules)
"""

import itertools
import json
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

DATA = Path(__file__).resolve().parents[1] / "data"
D = json.loads((DATA / "e6_v21_fields.json").read_text())
FIELDS, SING = D["fields"], D["singlets"]
K = np.array([x[0] for x in FIELDS])
Q = np.array([x[3] for x in FIELDS])
R = np.array([x[4] for x in FIELDS]) // 1
P = np.array([x[6] for x in FIELDS])
TRACE = np.array(D["trace 6q"])
E24 = [3, 5, 6, 7, 8, 9, 10, 11, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 31, 33, 35, 38, 39, 40]
A2 = np.array([[2, -1], [-1, 2]])
D4 = np.array([[2, -1, 0, 0], [-1, 2, -1, -1], [0, -1, 2, 0], [0, -1, 0, 2]])


def roots(c, height, h):
    out = []
    for x in itertools.product(range(-2, 3), repeat=len(c)):
        x = np.array(x)
        if x @ c @ x == 2 and (x.sum() - height) % h == 0:
            out.append(x @ c)
    return np.array(out)


B2, B1, B3 = roots(A2, 1, 3), roots(D4, 1, 6), roots(D4, 3, 6)
assert (len(B2), len(B1), len(B3)) == (3, 5, 6)
B3 = np.array([b for b in B3 if tuple(b) > tuple(-b)])


class Rules:
    """Integer program: columns = fields, then x (3 roots), y (5), z (3), sector/6, slack mod h."""

    def __init__(self, on, strict=True, n2=True):
        self.on, self.strict, self.n2 = list(on), strict, n2
        n, extra = len(self.on), 3 + 5 + 3 + 1 + 2 + 2
        a = np.zeros((14 + 1 + 2 + 2 + 4, n + extra), int)
        i = np.array(self.on, int)
        a[:14, :n], a[14, :n] = Q[i].T, K[i]
        a[14, n + 11] = -6
        a[15, :n], a[16, :n] = R[i, 0], R[i, 1]                   # 6 sum r + 6 n = -6
        a[15, n + 14], a[16, n + 15] = 6, 6                        # n_1, n_2
        a[17:19, :n], a[17:19, n:n + 3] = P[i, :2].T, 6 * B2.T
        a[19:23, :n] = P[i, 2:].T
        a[19:23, n + 3:n + 8], a[19:23, n + 8:n + 11] = 6 * B1.T, 6 * B3.T
        # sum x = n_2 + 3 s, sum y = n_1 + 6 s' (heights); s = s' = 0 and x, y >= 0 if strict
        # (height of D4 is only fixed mod 3 when the moduli of plane 3 are on)
        b = np.zeros((2, n + extra), int)
        b[0, n:n + 3], b[0, n + 15], b[0, n + 12] = 1, -1, -3
        b[1, n + 3:n + 8], b[1, n + 14], b[1, n + 13] = 1, -1, -3
        self.a, self.n = np.r_[a, b], n
        self.goal = np.zeros(25, int)
        self.goal[15] = self.goal[16] = -6
        self.kinds = np.array([K[i] == 1, (K[i] == 2) | (K[i] == 4), K[i] == 3]).astype(float)
        big = 400
        lo, hi = np.r_[np.zeros(n), np.full(extra, -big)], np.full(n + extra, big)
        lo[n + 11] = 0
        lo[n + 14:] = 0
        if strict:
            lo[n:n + 8] = 0
            lo[n + 12:n + 14] = hi[n + 12:n + 14] = 0
        self.lo, self.hi = lo, hi

    def base(self, off):
        g = self.goal.copy()
        for i in off:
            g[:14] -= Q[i]
            g[14] -= K[i]
            g[15:17] -= R[i, :2]
            g[17:23] -= P[i]
        return g

    def cases(self, off):
        have = [any(K[i] == 1 for i in off), any(K[i] in (2, 4) for i in off),
                any(K[i] == 3 for i in off)]
        if have[0] or not self.n2 or have[1] and have[2]:
            return [[]]
        return [[0], [j for j in (1, 2) if not have[j]]]

    def solve(self, off=(), sparse=False, top=None):
        """Multiplicities of the vevs in a shortest (or sparsest) completion of ``off``, or None."""
        n, m, best = self.n, self.a.shape[1], None
        for need in self.cases(off):
            b = n if sparse else 0
            cons = [LinearConstraint(np.c_[self.a, np.zeros((25, b))], *[self.base(off)] * 2)]
            one = np.r_[np.ones(n), np.zeros(m - n + b)]
            cons.append(LinearConstraint(one[None], max(0, 3 - len(off)), top or np.inf))
            for j in need:
                cons.append(LinearConstraint(np.r_[self.kinds[j], np.zeros(m - n + b)][None], 1,
                                             np.inf))
            if sparse:
                cons.append(LinearConstraint(np.c_[np.eye(n), np.zeros((n, m - n)),
                                                   -400 * np.eye(n)], -np.inf, 0))
            s = milp(np.r_[np.full(n, .001 if sparse else 1.), np.zeros(m - n), np.ones(b)],
                     constraints=cons, integrality=np.ones(m + b),
                     bounds=Bounds(np.r_[self.lo, np.zeros(b)], np.r_[self.hi, np.ones(b)]))
            assert s.status in (0, 2), s.message
            if s.x is not None and (best is None or s.fun < best[0]):
                x = np.round(s.x).astype(int)
                assert (self.a @ x[:m] == self.base(off)).all()
                best = s.fun, x[:n]
        return None if best is None else best[1]


def direct(on, top, strict, n2, off=()):
    """All the terms with at most ``top`` fields of ``on`` by plain search (second method)."""
    on, out = np.array(on), []
    rng = np.random.default_rng(3)
    w = rng.integers(-2**40, 2**40, 14)
    hq, base = Q @ w, sum(Q[i] @ w for i in off)
    for d in range(max(0, 3 - len(off)), top + 1):
        for c in itertools.combinations_with_replacement(range(len(on)), d - 1) if d else [()]:
            if not d:
                cand = [()] if base == 0 else []
            else:
                need = -base - sum(hq[on[j]] for j in c)
                cand = [(*c, j) for j in LOOK(on, hq).get(need, ()) if not c or j >= c[-1]]
            for x in cand:
                f = [*off, *(int(on[j]) for j in x)]
                if allowed(f, strict, n2):
                    out.append(x)
    return out


_CACHE = {}


def LOOK(on, hq):
    k = tuple(on)
    if k not in _CACHE:
        t = {}
        for j, i in enumerate(on):
            t.setdefault(hq[i], []).append(j)
        _CACHE[k] = t
    return _CACHE[k]


_REACH = {}


def reach(b, n):
    """Set of sums of n rows of b."""
    if (len(b), n) not in _REACH:
        s = {(0,) * b.shape[1]}
        for _ in range(n):
            s = {tuple(int(t) for t in np.array(x) + y) for x in s for y in b}
        _REACH[len(b), n] = s
    return _REACH[len(b), n]


def allowed(f, strict=True, n2=True):
    if Q[f].sum(0).any() or K[f].sum() % 6:
        return False
    n = -6 - R[f, :2].sum(0)
    if (n < 0).any() or (n % 6).any():
        return False
    s = set(K[f])
    if n2 and 1 not in s and not (s & {2, 4} and 3 in s):
        return False
    n1, n_2, p = n[0] // 6, n[1] // 6, -P[f].sum(0)
    if (p % 6).any():
        return False
    p = p // 6
    c2, c4 = p[:2] @ np.linalg.inv(A2), p[2:] @ np.linalg.inv(D4)
    if abs(np.r_[c2, c4] - np.round(np.r_[c2, c4])).max() > 1e-6:
        return False
    if not strict:
        return round(c2.sum() - n_2) % 3 == 0 and round(c4.sum() - n1) % 3 == 0
    return tuple(int(x) for x in p[:2]) in reach(B2, n_2) and int(p[3]) in {
        x[1] for x in reach(B1, n1)}


if __name__ == "__main__":
    e = [SING[i] for i in E24]
    for strict, n2 in itertools.product((False, True), (True, False)):
        x = direct(e, 6, strict, n2)
        print("strict" if strict else "classes", "n2 rule" if n2 else "no n2 rule",
              dict(Counter(map(len, x))), [[E24[j] for j in t] for t in x if len(t) == 4])
