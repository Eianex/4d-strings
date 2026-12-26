# ruff: noqa: E501
"""Integer selection rules of the rigid models T1 and T2 with the right-moving momentum (task t2-vacuum).

Every massless field is one exponential in the frame where the twist is a shift: charge q (22), H-momentum h (3), right momentum r (A2 + D4).
A term of W is a product of n fields and n - 3 picture changes; a picture change in plane i adds -e_i to h and one of the roots of grade
phi_i (3 roots of A2 for plane 2; the 5 grade-one roots of D4 for plane 1; the 6 of grade three for plane 3).  So a term is allowed iff
  sum q = 0,   sum h - (k_1, k_2, k_3) = (1, 1, 1),   sum r + sum of the k_1 + k_2 + k_3 roots = 0,   k_i >= 0.
Model holds the integer vectors (times 6), the lattice tools (hnf, member) and first(S, x): lowest degree of an allowed S^n (x None) or S^n x.
"""

import itertools
import json
from collections import defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

A2 = [(-6, 6, 0, 0, 0, 0, 0), (0, -6, 6, 0, 0, 0, 0), (6, 0, -6, 0, 0, 0, 0)]


def d4_grade(k):
    """D4 roots of phase k/6 for the grading (0, 3, 2, 1), in Cartesian sixths."""
    out = []
    for i, j in itertools.combinations(range(4), 2):
        for a, b in itertools.product((6, -6), repeat=2):
            r = [0] * 4
            r[i], r[j] = a, b
            if (3 * r[1] + 2 * r[2] + r[3]) // 6 % 6 == k:
                out.append((0, 0, 0, *r))
    return out


def hnf(rows):
    rows, out = [list(r) for r in rows], []
    for c in range(len(rows[0]) if rows else 0):
        while True:
            nz = [r for r in rows if r[c]]
            if len(nz) <= 1:
                break
            p = min(nz, key=lambda r: abs(r[c]))
            for r in rows:
                if r is not p and r[c]:
                    k = r[c] // p[c]
                    for j in range(len(r)):
                        r[j] -= k * p[j]
        if nz:
            p = nz[0]
            rows = [r for r in rows if r is not p and any(r)]
            out.append(p if p[c] > 0 else [-x for x in p])
    return out


def member(h, v):
    v = list(v)
    for p in h:
        c = next(j for j, x in enumerate(p) if x)
        if v[c] % p[c]:
            return False
        k = v[c] // p[c]
        v = [a - k * b for a, b in zip(v, p, strict=True)]
    return not any(v)


class Model:
    def __init__(self, path):
        d = json.loads(Path(path).read_text())
        self.d, self.name = d, d["model"]["kY"]
        self.fs = d["fields"]
        six = lambda z: [int(6 * Fr(x)) for x in z]  # noqa: E731
        self.v = [six(f["q"]) + six(f["h"]) + list(f["r"]) for f in self.fs]
        self.t = [f["t"] for f in self.fs]
        self.lab = [tuple(Fr(x) for x in f["sm"]) for f in self.fs]
        z = [0] * 22
        self.roots = [(1, z + [-6, 0, 0] + list(r)) for r in d4_grade(1)] + [(2, z + [0, -6, 0] + list(r)) for r in A2] + [(3, z + [0, 0, -6] + list(r)) for r in d4_grade(3)]
        self.R = [r for _, r in self.roots]
        self.W = z + [6, 6, 6] + [0] * 7
        self.gauge = [six(r) + [0] * 10 for r in d["roots"]]
        gi = np.array([[float(Fr(x)) for x in r] for r in d["gi"]])
        self.gi = gi
        e = [[Fr(x) for x in w] for w in d["colour and weak"]] + [[Fr(x) for x in d["Y"]]]
        gf = [[Fr(x) for x in r] for r in d["gi"]]
        ge = [[sum(a * b for a, b in zip(r, w, strict=True) if a and b) for r in gf] for w in e]
        self.glab = [tuple(sum((Fr(x) * y for x, y in zip(r, w, strict=True)), Fr(0)) for w in ge) for r in d["roots"]]
        self.weak = [int(6 * x) for x in e[2]] + [0] * 10
        self.ne = [i for i, x in enumerate(self.lab) if not any(x)]
        self.q = np.array([x[:22] for x in self.v], float) / 6
        self.by = defaultdict(list)
        for i, x in enumerate(self.lab):
            self.by[x].append(i)

    def add(self, *ii):
        return [sum(c) for c in zip(*(self.v[i] for i in ii), strict=True)] if ii else [0] * 32

    def allowed(self, idx, lattice=False):
        """Exact test of one product of fields (small milp over the root counts)."""
        return self.first((), idx) is not None

    def first(self, S, x=(), least=0, cap=200, limit=20, forbid=()):
        """(degree, field counts) of the lowest allowed product of x (tuple of fields) and at least `least` fields of S; None if none; exact rules."""
        S = list(S)
        cols = [self.v[i] for i in S] + self.R
        x = (x,) if isinstance(x, int) else tuple(x)
        rhs = np.array([w - a for w, a in zip(self.W, self.add(*x), strict=True)], float)
        a = np.array(cols, float).T
        n = len(S)
        tr = np.r_[[float(self.t[i]) for i in S], np.zeros(len(self.R)), -6.0]
        a = np.vstack([np.c_[a, np.zeros(32)], tr, np.r_[np.ones(n), np.zeros(len(self.R) + 1)]])
        t0 = -float(sum(self.t[i] for i in x))
        s = milp(np.r_[np.ones(n), np.zeros(len(self.R) + 1)], constraints=LinearConstraint(a, np.r_[rhs, t0, least], np.r_[rhs, t0, cap]),
                 integrality=np.ones(n + len(self.R) + 1), bounds=Bounds(0, np.r_[np.full(n, cap), np.full(len(self.R) + 1, 10 * cap)]), options={"time_limit": limit})
        if s.x is None:
            return None if s.status == 2 else ("undecided",)
        c = np.round(s.x[:n]).astype(int)
        if [sum(int(k) * self.v[i][j] for k, i in zip(c, S, strict=True)) + sum(int(k) * r[j] for k, r in zip(np.round(s.x[n:-1]), self.R, strict=True)) for j in range(32)] != [int(z) for z in rhs]:
            return ("undecided",)
        return int(c.sum()) + len(x), {i: int(k) for i, k in zip(S, c, strict=True) if k}, bool(s.status == 0)

    def generates_w(self, S):
        """Is W (or, for a neutral x, W - x) in the lattice of S and the roots?  False = no such term of any degree."""
        h = hnf([self.v[i] for i in S] + self.R)
        return member(h, self.W), [x for x in self.ne if x not in set(S) and member(h, [a - b for a, b in zip(self.W, self.v[x], strict=True)])]
