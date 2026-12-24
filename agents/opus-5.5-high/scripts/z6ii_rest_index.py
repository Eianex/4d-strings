r"""Net index of Z2 x Z6-II orbifolds of N(E6^4) with the exchange at rest on the right (z6ii-rest).

x   = (exchange nu of two E6 blocks, left shift d | nothing on the right), order 2: d in I/2.
eta = (left shift h | Z6-II rotation of the right E6), order 6: h in I/6 modulo I (I purely left).
Doubly twisted signs: torsion t with 2 t = d.h mod 1 (two values, k = 0, 1).

`conditions`  d^2 integer, 3 h^2 integer, 6 d.h integer: the twelve sectors are well defined.
`rank_kept`   0 not in P_I(L) + d. Otherwise the sector x returns eight neutral vectors, the N = 4
              quotient has left rank 22 (an ordinary Narain model) and level 2 is not real.
`table`       right-moving massless fermions of eta^b: net left-minus-right number by E6 class and
              eta phase. The rotation is written as a shift V of the right E6 currents
              (`right_shifts` of z3xz6_check_spectrum.py).
`Model.sector`  massless points of x^a eta^b with their net number.
  a = 0: pairs {p, nu p}, p in L* + b h, p^2 = 2: one state each; fixed p: phase of x must be 1.
  a = 1: p in P_I(L*) + d + b h, p^2 = 1 (eight half-integer modes; one fixed point).
The lattice points come from e6_z6i_index.py. Check: z6ii_rest_engine.py (modular engine).
"""

import json
from collections import Counter
from functools import lru_cache
from pathlib import Path

import e6_z6i_index as zi
import e6_z6i_scan as sc
import numpy as np
import z3xz6_check_spectrum as cs
import z3xz6_index as zx

EPS = 1e-6
DATA = Path(__file__).parents[1] / "data/z6ii_rest_right.json"
DEN = 72 * 72  # phases of the right states are multiples of 1/DEN


@lru_cache(None)
def right():
    """An object with only the right-moving half of z3xz6_check_spectrum.Model, Z6-II."""
    m = cs.Model.__new__(cs.Model)
    (_, v, r), = cs.right_shifts("Z6-II")[0]
    m.vr = np.array([[float(a) for a in v]])
    m.r = np.array([[float(a) for a in r]])
    return m


@lru_cache(None)
def table(b):
    """Stored result of `compute_table` (80 seconds): data/z6ii_rest_right.json."""
    return [tuple(x) for x in json.loads(DATA.read_text())[b]]


def compute_table(b):
    """[(class, phase in [0, 1), helicity, number)] of the massless right states of eta^b."""
    m = right()
    v, r = m.vr[0], m.r[0]
    out = Counter()
    for c, p, x in m.right_states((b,)):
        ph = -(p - b * v / 2) @ zi.C @ v - (x - b * r / 2) @ r
        out[c, round(ph * DEN) % DEN, float(round(2 * x[0]) / 2)] += 1
        assert abs(ph * DEN - round(ph * DEN)) < 1e-5
    return [(c, p / DEN, s, n) for (c, p, s), n in sorted(out.items())]


def near(x):
    return np.abs(x - np.round(x)) < 1e-5


def dot(a, b):
    return float(np.einsum("bi,ij,bj->", a, zi.C, b))


def conditions(d, h):
    return bool(near(dot(d, d)) and near(3 * dot(h, h)) and near(6 * dot(d, h)))


class Model:
    points = zx.Model.points
    pair = zx.Model.pair
    thirds = zx.Model.thirds

    def __init__(self, case, d, h, k=0, delta=None):
        """delta: optional order-2 neighbour of the lattice, as in e6_z6i_scan.py."""
        self.case, self.x, self.h = case, zx.vec(d), zx.vec(h)
        self.d, self.m = (None, 1) if delta is None or not np.any(delta) else (zx.vec(delta), 2)
        assert conditions(self.x, self.h), "level matching"
        self.t = dot(self.x, self.h) / 2 + k / 2
        self.r1 = zx.class_vector(case)

    def shift(self, a, b):
        return a * self.x + b * self.h

    def left(self, a, b):
        """(points, class, eta phase without the right part, copies 1, 1/2 or 0)."""
        sh = self.shift(a, b)
        kind = ("3" if b == 0 else "1") if a else ("U" if b == 0 else "2")
        q, fx = self.points(kind, sh)
        if not len(q):
            return q, np.zeros(0, int), np.zeros(0), np.zeros(0)
        c = self.thirds(self.pair(q, self.r1) - dot(sh, self.r1))
        ph = self.pair(q, self.h) - dot(sh, self.h) / 2 + a * self.t
        w = np.ones(len(q))
        if not a:
            px = self.pair(q, self.x) - b * dot(self.x, self.h) / 2 - b * self.t
            assert near(2 * px).all()  # x^2 = 1
            w = np.where(fx, near(px), 0.5)
        return q, c, ph, w

    def states(self, a, b, spin):
        """(points, number of massless states of helicity `spin`)."""
        q, c, ph, w = self.left(a, b)
        n = np.zeros(len(q))
        for cc, p, s, k in table(b):
            if s == spin:
                n += k * ((c == cc) & near(ph + p))
        return q, n * w

    def net(self, sectors=None):
        qs, ns = [], []
        for a, b in sectors or [(a, b) for a in (0, 1) for b in range(6)]:
            for s in (-0.5, 0.5):
                q, n = self.states(a, b, s)
                qs.append(sc.euclid(q[n > 0]))
                ns.append(-2 * s * n[n > 0])
        return zx.merge(np.vstack(qs), np.concatenate(ns) / 2, self.case)

    def vectors(self):
        """Charges of the massless vectors (b = 0 only: elsewhere the right side turns)."""
        out = []
        for a in (0, 1):
            q, _, ph, w = self.left(a, 0)
            ok = near(ph) & (w > 0)
            out.append(sc.euclid(q[ok]))
        r = np.round(np.vstack(out), 7) + 0.0
        zero = np.abs(r).max(1, initial=0) < EPS
        return np.unique(r[~zero], axis=0), int(zero.sum())

    def rank_kept(self):
        mod = zi.Model(self.case, self.x / 3, self.d, self.m)
        return not any(zx.zero_points(mod, k) for k in range(self.m))

    def neutral(self, a, b, spin):
        """Massless states with no charge: p = 0 and one left oscillator (14 even under nu and 8
        odd ones of weight 1; in the sectors of x the 8 of weight 1/2). Without spacetime ones."""
        sh = self.shift(a, b)
        kind, f = (("3", 3) if b == 0 else ("1", 1)) if a else (("U", 0) if b == 0 else ("2", 2))
        if f:
            mod = zi.Model(self.case, sh / f, self.d, self.m)
            if not any(zero_points(mod, k, kind, 1.0 * f) for k in range(self.m)):
                return 0
        z = np.zeros((1, 18))
        c = self.thirds(self.pair(z, self.r1) - dot(sh, self.r1))[0]
        ph = -dot(sh, self.h) / 2 + a * self.t
        n = 8
        if not a:
            px = -b * dot(self.x, self.h) / 2 - b * self.t
            n = 14 * near(px) + 8 * near(px + 0.5)
        return int(n * sum(k for cc, p, s, k in table(b)
                           if s == spin and cc == c and near(ph + p)))

    def extra_gravitini(self):
        """Sectors eta^b with p = 0 in L* + b h (left spacetime modes): possible N > 1."""
        out = []
        for b in (1, 2, 3):
            mod = zi.Model(self.case, self.shift(0, b) / 2, self.d, self.m)
            if any(zx.zero_points(mod, k, 2) for k in range(self.m)):
                out.append(b)
        return out


def zero_points(mod, k, kind, a):
    """Is p = 0 in the coset of this kind (shift a mod.h + k mod.d)? As in z3xz6_index.py."""
    s = a * mod.h + k * mod.d
    b2, b3 = zi.BLOCKS[mod.case]
    words = zi.WORDS if kind == "2" else [(c, 0, c, e) for c in range(3) for e in range(3)]
    return any(
        len(zi.exchange_pts(kind, w, s[0], 0.01)[0]) and len(b2.pts(kind, w[2], s[2], 0.01))
        and len(b3.pts(kind, w[3], s[3], 0.01)) for w in words)


if __name__ == "__main__":
    DATA.write_text(json.dumps([compute_table(b) for b in range(6)]) + "\n")
