"""Order-6 orbifolds on model dot's signed Golay lattices, read at level 2 (part 2 of dot-bridge).

Lattices: ../data/dot_signed_lattices.json, copied from origin/dot d965ba89 (the first signed Golay
neighbour "golay" and its fifteen 2-neighbours, opus_e6_signed_2neighbor.py). Gamma has signature
(22, 6). The twist is 1^14 (-1)^8 on the left and (1/6, 1/3, 1/6) on the right. Lifts to the right
fermions: susy v = (0, 1/6, -1/3, 1/6), N = 1 (this is Z6-I); nosusy v = (0, 1/6, 1/3, 7/6), dot's.

I = lattice fixed by theta (rank 14), L = purely left vectors = lattice fixed by theta^2 (rank 22),
I3 = lattice fixed by theta^3. Shifts h = h2 + h3 modulo I*, h2 in I/2, h3 in I/3, 3 h^2 integer.
Massless states, by the Hamiltonian method of verify_610_hamiltonian (no partition function):
    theta^0  p in L,        p^2 = 2     projection on theta = 1
    theta^1  p in I* + h,   p^2 = 1     D_1 copies (D_1 = 2 or 4)
    theta^2  p in L* + 2 h, p^2 = 2     (1 + t)/2 on fixed p, one state per exchanged pair;
                                        2 h2 is in I: the set depends on h3 only
    theta^3  p in I3* + 3 h, p_L^2 = 1, p_R = 0   (D_3 + 2 Re t)/3; the set depends on h2 only
t = trace of theta on the fixed points. Only charged states are kept.

Frame: colour roots a, b and weak root w of level 2 (norm 1, invariant combination of an exchanged
pair; it survives if 2 h.a is an integer, which involves h3 only) and F in I with F^2 = 4, F.h
integer, F.a = F.w = 1, F.b = 0, so that Y = F - (2a + b) 2/3 - w has k_Y = 10/3 and electric
charge + triality/3 = p.F is an integer at every mass level.

Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE NAME [LOG]
"""

import json
import sys
import time
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import verify_610_hamiltonian as vh
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from strings4d import front_a3 as fa

DATA = Path(__file__).parents[1] / "data/dot_signed_lattices.json"
PHL = [Fr(1, 2)] * 4
PHR = [Fr(1, 6), Fr(1, 3), Fr(1, 6)]
LIFT = {"susy": [Fr(0), Fr(1, 6), Fr(-1, 3), Fr(1, 6)],
        "nosusy": [Fr(0), Fr(1, 6), Fr(1, 3), Fr(7, 6)]}
EPS = 1e-6


def orbifold(name, lift, h):
    """Exact engine model (h: 28 rationals)."""
    import sympy as sp
    d = json.loads(DATA.read_text())[name]
    gl, gr, a = (sp.Matrix([[sp.Rational(x) for x in r] for r in d[k]])
                 for k in ("gram_l", "gram_r", "A"))
    return fa.Orbifold(6, gl, gr, a, list(map(Fr, h)), PHL, PHR, LIFT[lift])


def is_int(x):
    return np.abs(x - np.round(x)) < EPS


class Shell:
    """Points of a coset (rows b, metric g, positive majorant m)."""

    def __init__(self, b, g, m):
        u = np.array(fa._lll(b @ m @ b.T).tolist(), float)
        self.b = u @ b
        self.m = self.b @ m @ self.b.T
        self.co = m @ self.b.T @ np.linalg.inv(self.m)

    def pts(self, s, bound):
        c = s @ self.co
        return vh.short(self.m, c - np.round(c), bound) @ self.b


class Lattice:
    def __init__(self, name):
        self.name = name
        self.orb = orbifold(name, "susy", [0] * 28)
        self.gl, self.gr, self.a = (np.array(x.tolist(), float) for x in (
            self.orb.gram_l, self.orb.gram_r, self.orb.A))
        self.g, self.m = self.gl - self.gr, self.gl + self.gr
        bas = {k: np.array(self.orb.lats[k].basis.tolist(), float) for k in (1, 2, 3)}
        self.b, self.l = bas[1], bas[2]
        self.gi = self.b @ self.g @ self.b.T
        self.det = round(np.linalg.det(self.gi))
        assert np.abs(self.b @ self.gr).max() < EPS and np.abs(self.l @ self.gr).max() < EPS
        self.co = self.g @ self.b.T @ np.linalg.inv(self.gi)         # ambient -> basis of I
        self.ch = self.g @ self.b.T @ np.linalg.inv(self.gi) @ np.linalg.cholesky(self.gi)
        dual = {k: np.linalg.inv(x @ self.g @ x.T) @ x for k, x in bas.items()}
        self.dual = dual[1]
        self.sh = {k: Shell(dual[k], self.g, self.m) for k in dual}
        root = Shell(self.l, self.g, self.m).pts(np.zeros(28), 2.)
        self.roots = root[np.abs(self.norm(root) - 2) < EPS]
        self.fix = self.is_fixed(self.roots)
        self.osc = {k: vh.Model(self._orb(k), [0] * 14, 1) for k in LIFT}
        self.d1, self.d2, self.d3 = (round(self.osc["susy"].deg[a], 6) for a in (1, 2, 3))
        for m in self.osc.values():                       # vh assumes D_1 = 1 in Z(1, 0)
            m.k = {a: k * self.d1 for a, k in m.k.items()}
        self.right = {k: self._right(self.osc[k]) for k in LIFT}
        self.gens = self._gens()

    def _orb(self, lift):
        o = self.orb
        return fa.Orbifold(6, o.gram_l, o.gram_r, o.A, [0] * 28, PHL, PHR, LIFT[lift])

    def norm(self, x):
        return np.einsum("ni,ij,nj->n", x, self.g, x)

    def is_fixed(self, p):
        return np.abs(p @ self.a - p).max(1) < EPS

    def _right(self, m):
        """{a: [r of the massless spacetime fermions]}."""
        out = {}
        for a in range(4):
            out[a] = [r for r, e in m.right(a, 0, 0.) if abs(e) < EPS and abs(abs(r[0]) - .5) < EPS]
        return out

    def _gens(self):
        """Reflections and pairs of reflections that commute with theta, on the basis of I."""
        out = {}
        for r in self.roots:
            t = r @ self.a
            ip = r @ self.g @ t
            s = [np.eye(28) - np.outer(self.g @ x, x) for x in (r, t)]
            m = s[0] if abs(ip) > 1.5 else s[0] @ s[1] if abs(ip) < .5 else None
            if m is None:
                continue
            c = self.b @ m @ self.co
            assert np.abs(c - np.round(c)).max() < EPS
            assert np.abs(m @ self.a - self.a @ m).max() < EPS
            c = np.round(c).astype(int)
            out[c.tobytes()] = c
        out.pop(np.eye(14, dtype=int).tobytes(), None)
        out[0] = -np.eye(14, dtype=int)
        g = np.round(self.gi).astype(int)
        assert all((c @ g @ c.T == g).all() for c in out.values())
        return list(out.values())

    # ------------------------------------------------------------------ shifts
    def radical(self, p):
        """Row-reduced basis mod p of {c: c.b/p in I*}."""
        n = {2: 3, 3: 64}[p]                                     # kills the other part of I*/I
        d = p * n * np.linalg.inv(self.gi)
        assert np.abs(d - np.round(d)).max() < 1e-5, "I* is not p-elementary"
        rows = []
        for r in np.round(d).astype(int) % p:
            for t in rows:
                r = (r - r[np.flatnonzero(t)[0]] * t) % p
            if r.any():
                k = np.flatnonzero(r)[0]
                r = r * pow(int(r[k]), -1, p) % p
                rows = [(t - t[k] * r) % p for t in rows] + [r]
        return np.array(rows)

    def classes(self, p):
        """All c mod p modulo the radical, zero on its pivots."""
        rad = self.radical(p)
        piv = [int(np.flatnonzero(r)[0]) for r in rad]
        free = [i for i in range(14) if i not in piv]
        n = p ** len(free)
        e = np.zeros((n, 14), np.int32)
        e[:, free] = (np.arange(n)[:, None] // p ** np.arange(len(free))) % p
        w = np.zeros(14, int)
        w[free] = p ** np.arange(len(free))

        def index(x):
            return ((x - x[:, piv] @ rad) % p) @ w
        return e, index

    def level(self, e, p):
        """3 (c b / p)^2 integer."""
        q = np.einsum("ni,ij,nj->n", e, np.round(self.gi).astype(np.int64), e, dtype=np.int64)
        return (3 * q) % (p * p) == 0

    def h3_orbits(self):
        e, index = self.classes(3)
        n = len(e)
        lab = np.arange(n, dtype=np.int32)
        for g in self.gens:
            q = np.concatenate([index((e[i:i + 200000] @ g.astype(np.int32)) % 3)
                                for i in range(0, n, 200000)])
            m = coo_matrix((np.ones(n, np.int8), (lab, lab[q])), shape=(n, n))
            lab = connected_components(m, directed=False)[1][lab]
            first = np.full(n, n, np.int32)
            np.minimum.at(first, lab, np.arange(n, dtype=np.int32))
            lab = first[lab]
        rep, size = np.unique(lab, return_counts=True)
        ok = self.level(e[rep], 3)
        return e[rep[ok]], size[ok], index

    def h2_all(self):
        e, _ = self.classes(2)
        return e[self.level(e, 2)]

    def f_vectors(self):
        v = Shell(self.b, self.g, self.m).pts(np.zeros(28), 4.)
        return v[np.abs(self.norm(v) - 4) < EPS]

    # ------------------------------------------------------------------ states
    def gauss(self, a, k):
        return self.osc["susy"].gauss(a, k)

    def sector1(self, h):
        p = self.sh[1].pts(h, 1.)
        return p[np.abs(self.norm(p) - 1) < EPS]

    def sector2(self, h3):
        p = self.sh[2].pts(2 * h3, 2.)
        p = p[np.abs(self.norm(p) - 2) < EPS]
        return p, self.is_fixed(p)

    def sector3(self, h2):
        p = self.sh[3].pts(3 * h2, 1.)
        ok = (np.abs(p @ self.gr).max(1) < EPS) if len(p) else np.zeros(0, bool)
        p = p[ok]
        p = p[np.abs(self.norm(p) - 1) < EPS]
        assert self.is_fixed(p).all() if len(p) else True
        return p

    def weyl(self, lift, h, s2, s3, by_sector=False):
        """(charges, orthonormal; numbers) of the charged left-handed Weyl fermions, theta^0 with
        both CPT halves folded. s2 = sector2(h3), s3 = sector3(h2) (computed for a shift h2 + h3
        that may differ from h by a vector of I: the sets are the same)."""
        m, rs = self.osc[lift], self.right[lift]
        hh = h @ self.g @ h
        ch, n, sec = [], [], []

        def add(p, mult, r, a):
            ch.append(p if r[0] < 0 else -p)
            n.append(mult)
            sec.append(np.full(len(p), a))
        p, fx = self.roots, self.fix
        ph = p @ self.g @ h
        for r in rs[0]:
            if r[0] < 0:
                x = ph - r @ m.v
                add(p, np.where(fx, is_int(x), is_int(2 * x) / 2.), r, 0)
        p = self.sector1(h)
        for r in rs[1]:
            add(p, np.full(len(p), self.d1), r, 1)
        p, fx = s2
        k2 = m.k[2] * np.exp(-2j * np.pi * hh)
        t0 = k2 * self.gauss(2, p - 2 * h) * vh.e(p @ self.g @ h) if len(p) else np.zeros(0)
        for r in rs[2]:
            t = np.where(fx, (t0 * vh.e(-r @ m.v)).real, 0)
            add(p, (self.d2 + t) / 2, r, 2)
        p = s3
        k3 = m.k[3] * np.exp(-3j * np.pi * hh)
        t0 = k3 * self.gauss(3, p - 3 * h) * vh.e(p @ self.g @ h) if len(p) else np.zeros(0)
        for r in rs[3]:
            if r[0] < 0:
                add(p, (self.d3 + 2 * (t0 * vh.e(-r @ m.v)).real) / 3, r, 3)
        ch, n = np.vstack(ch), np.concatenate(n)
        assert (n > -1e-5).all()
        ch = ch @ self.ch
        keep = (n > 1e-5) & (np.abs(ch).max(1) > EPS)
        out = ch[keep], n[keep]
        return (*out, np.concatenate(sec)[keep]) if by_sector else out

    def tachyons(self, h):
        """Tachyons of the nosusy lift: theta, p^2 = 2/3 (the other sectors have the right side of
        the N = 1 theory)."""
        p = self.sh[1].pts(h, 2 / 3)
        return int(round(self.d1 * (np.abs(self.norm(p) - 2 / 3) < EPS).sum()))


def show(name):
    t0 = time.time()
    x = Lattice(name)
    print(name, "det I", x.det, "D", x.d1, x.d2, x.d3, "roots of L", len(x.roots), "fixed",
          int(x.fix.sum()), "generators", len(x.gens), {k: {a: [tuple(np.round(6 * r).astype(
              int).tolist()) for r in v] for a, v in y.items()} for k, y in x.right.items()},
          round(time.time() - t0), "s")
    ip = np.einsum("ni,ij,nj->n", x.roots, x.g, x.roots @ x.a)
    print("  p.theta(p) of the roots", Counter(np.round(ip).astype(int).tolist()))
    q = np.round(x.roots[np.abs(ip) < .5] @ (np.eye(28) + x.a) / 2 @ x.ch, 6) + 0.
    u, c = np.unique(q, axis=0, return_counts=True)
    print("  level-2 roots", len(u), "multiplicity", Counter((c // 2).tolist()))
    f = x.f_vectors()
    print("  F vectors", len(f), "h2", len(x.h2_all()), round(time.time() - t0), "s")
    r, s, _ = x.h3_orbits()
    print("  h3 orbits", len(r), "classes", s.sum(), round(time.time() - t0), "s", flush=True)
    return x


if __name__ == "__main__":
    for nm in sys.argv[1:]:
        show(nm)
