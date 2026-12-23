"""Fast net index for the right twist Z6-I with two exchanged E6 blocks (task z6i-class).

No partition functions: the net number of left-handed fermions of a charge is a sum over short
lattice vectors. Ambient left coordinates: four E6 blocks in simple-root coordinates, blocks 0 and 1
exchanged by sigma, block 3 turned by the diagram automorphism. K = the A2 of the glue with the right
side, in block 2 (case A) or 3 (case B). L = N ∩ K^perp, I = L^sigma, shift h in I'/6, optional extra
shift delta of order m (delta^2 even): N -> N' = {n.delta integer} + Z delta.

    U    x in L', x^2 = 2, x.h = tau_i mod 1:  one multiplet per plane i and state
    T2   x in L'* + 2h, x^2 = 2:               three fixed points, theta = +1, +1, -1 up to a sign
    T1   x in I'* + h, x^2 = 1:                D_1 copies
    T3   x in P_I(L') + 3h, x^2 = 1:           0 or +-1, from 3 (x - 3h)^2 / 2 + x.h mod 1
A sigma pair in U or T2 counts 3, a fixed vector 1 or 2 (1 + the sign +): that is 3/2 per vector
plus +-1/2 for fixed ones. The constants are fixed once, on one model of the exact engine; all the
other models of data/e6_next_class.json are then predictions (`check`).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE        (compares with that file)
"""

import itertools
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from functools import lru_cache
from pathlib import Path

import e6_next_class as nc
import numpy as np
from verify_610_hamiltonian import short

from strings4d import niemeier_e6 as ne

DATA = Path(__file__).parents[1] / "data/e6_next_class.json"
C = np.array(ne.E6_CARTAN.tolist(), float)
OM = np.array([float(x) for x in ne.OMEGA1])
FLIP = np.array(nc.flip().tolist(), float)
K = np.eye(6)[[1, 3]]                                     # nodes 2 and 4
GK = K @ C @ K.T
PK = np.eye(6) - C @ K.T @ np.linalg.inv(GK) @ K          # x -> x PK, onto K^perp
HF = (np.eye(6) + FLIP) / 2
EPS = 1e-6


def hnf_basis(gens, den):
    """Basis of the lattice spanned by rational rows (common denominator den)."""
    from strings4d.leech import _int_row_reduce
    h, _, r = _int_row_reduce(np.round(np.array(gens) * den).astype(int).astype(object).tolist())
    return np.array([[float(Fr(int(x), den)) for x in row] for row in h[:r]])


class Coset:
    """Short vectors of a lattice (basis rows b, E6 metric) shifted by s in its span."""

    def __init__(self, b):
        from strings4d.front_a3 import _lll
        b = np.array(b, float)
        u = np.array(_lll(b @ C @ b.T).tolist(), float)
        self.b = u @ b
        self.g = self.b @ C @ self.b.T
        self.co = C @ self.b.T @ np.linalg.inv(self.g)

    def pts(self, s, bound):
        c = s @ self.co
        x = short(self.g, c - np.floor(c), bound)
        return x @ self.b


ROOT = np.eye(6)
E_STAR = Coset(ROOT)                                       # E6 and its classes via shifts c * OM
P_LAT = Coset(hnf_basis(PK, 18))                           # projection of E6 on K^perp
perp_basis = None


def perp(basis_rows):
    """Integer vectors of E6 orthogonal to K."""
    import sympy as sp
    m = sp.Matrix(np.round(K @ C).astype(int).tolist())
    ns = [list(v) for v in m.nullspace()]
    from sympy.matrices.normalforms import smith_normal_decomp
    b = sp.Matrix(ns)
    b = b * sp.ilcm(*[x.q for x in b])
    _, _, v = smith_normal_decomp(b, domain=sp.ZZ)
    return np.array(v.inv()[:b.rows, :].tolist(), float)


Q_LAT = Coset(perp(K))                                     # E6 ∩ K^perp = A2 + A2


def class_reps_perp():
    """A vector of each class c omega in K^perp (exists for every c)."""
    out = [np.zeros(6)]
    for c in (1, 2):
        v = E_STAR.pts(c * OM, 4.1)
        out.append(next(x for x in v if np.abs(K @ C @ x).max() < EPS))
    return out


REP = class_reps_perp()
F_LAT = Coset(hnf_basis(ROOT @ HF, 18))                    # sigma projections, block 3
FP_LAT = Coset(hnf_basis(PK @ HF, 18))
FQ_LAT = Coset(hnf_basis(Q_LAT.b @ HF, 18))


class Block:
    """Point sets of a spectator block: kind = sector type, class c, shift s, cached."""

    def __init__(self, has_k, flip):
        self.k, self.f = has_k, flip
        self.cache = {}

    def pts(self, kind, c, s, bound):
        key = (kind, c, tuple(np.round(s * 1e6).astype(int)), bound)
        if key not in self.cache:
            self.cache[key] = self._pts(kind, c, s, bound)
        return self.cache[key]

    def _pts(self, kind, c, s, bound):
        if kind in ("U", "3"):                             # vectors of L
            lat, rep = (Q_LAT, REP[c]) if self.k else (E_STAR, c * OM)
            if kind == "3" and self.f:
                lat, rep = (FQ_LAT if self.k else F_LAT), rep @ HF
        elif self.f and kind == "1":
            lat, rep = (FP_LAT, c * OM @ PK @ HF) if self.k else (F_LAT, c * OM @ HF)
        else:
            lat, rep = (P_LAT, c * OM @ PK) if self.k else (E_STAR, c * OM)
        return lat.pts(rep + s, bound)


WORDS = [(a, b, (a + b) % 3, (a + 2 * b) % 3) for a in range(3) for b in range(3)]
BLOCKS = {"A": (Block(True, False), Block(False, True)), "B": (Block(False, False), Block(True, True))}
TAU, C2, C3 = 1, -1, {2: -1, 10: 1}                      # constants, fixed on the first models


def dot(x, y):
    return x @ C @ y


def frac(x):
    x = x - np.floor(x + EPS)
    return np.where(np.abs(x) < 2 * EPS, 0., x)


def exchange_pts(kind, w, s, bound):
    """(charges y1 + y2 of the exchanged pair, norm, fixed) for the class word w, shift s each."""
    if kind in ("1", "3"):                                 # (y, y), y in (E6 + c)/2 + s
        c = (w[0] + w[1]) % 3
        y = E_STAR.pts(c * OM + 2 * s, 2 * bound) / 2
        return 2 * y, 2 * np.einsum("ni,ij,nj->n", y, C, y), np.ones(len(y), bool)
    a, b = (E_STAR.pts(c * OM + s, bound) for c in w[:2])
    na, nb = (np.einsum("ni,ij,nj->n", x, C, x) for x in (a, b))
    i, j = np.nonzero(na[:, None] + nb[None] < bound + EPS)
    same = np.abs(a[i] - b[j]).max(1) < EPS if len(i) else np.zeros(0, bool)
    return a[i] + b[j], na[i] + nb[j], same


class Model:
    """Case, shift h, optional shift delta of order m; vectors in 24 ambient coordinates."""

    def __init__(self, case, h, delta=None, m=1):
        self.case, self.m, self.dd = case, m, None
        self.h = np.array(h, float).reshape(4, 6)
        self.d = np.zeros((4, 6)) if delta is None else np.array(delta, float).reshape(4, 6)

    def sector(self, a, k):
        """Arrays (charge: exchanged sum | block 2 | block 3 (sigma-projected), x.h, fixed) of the
        massless points of the sector theta^a, delta^k."""
        kind, target = {0: ("U", 2.), 1: ("1", 1.), 2: ("2", 2.), 3: ("3", 1.)}[a]
        s = a * self.h + k * self.d
        b2, b3 = BLOCKS[self.case]
        out = []
        words = [(c, 0, c, None) for c in range(3)] if a % 2 else WORDS
        for w in words:
            x, nx, fx = exchange_pts(kind, w, s[0], target)
            y = b2.pts(kind, w[2], s[2], target)
            if a % 2:
                z = np.vstack([b3.pts(kind, c, s[3], target) for c in range(3)])
                z = np.unique(np.round(z, 7) + 0., axis=0)
            else:
                z = b3.pts(kind, w[3], s[3], target)
            ny, nz = (np.einsum("ni,ij,nj->n", t, C, t) for t in (y, z))
            if not (len(x) and len(y) and len(z)):
                continue
            yz = ny[:, None] + nz[None]
            i, j = np.nonzero(yz < target + EPS)
            nyz = yz[i, j]
            p, q = np.nonzero(np.abs(nx[:, None] + nyz[None] - target) < EPS)
            if not len(p):
                continue
            x, y, z, fx = x[p], y[i[q]], z[j[q]], fx[p]
            fz = np.abs(z @ FLIP - z).max(1) < EPS
            dd = dot(x, self.d[0]) + dot(y, self.d[2]) + dot(z, self.d[3])
            dd -= sum(dot(s[t], self.d[t]) for t in range(4))
            ok = np.abs(dd - np.round(dd)) < EPS
            hh = dot(x, self.h[0]) + dot(y, self.h[2]) + dot(z, self.h[3])
            out.append((np.hstack([x, y, z @ HF])[ok], hh[ok], (fx & fz)[ok]))
        if not out:
            return np.zeros((0, 18)), np.zeros(0), np.zeros(0, bool)
        return tuple(np.concatenate(t) for t in zip(*out, strict=True))

    def d1(self):
        """D_1 = sqrt(3 * 2^8 / det I')."""
        if self.dd:
            return self.dd
        det = 768.
        if self.m > 1:                                     # index of {x.delta integer} in I
            det = det * self.index_i()**2 / self.m**2
        return round(np.sqrt(768 / det), 6)

    def index_i(self):
        b = invariant_basis(self.case)
        v = b @ np.kron(np.eye(4), C) @ self.d.ravel()
        den = [Fr(float(t)).limit_denominator(72).denominator for t in v]
        return int(np.lcm.reduce(den))

    def net(self):
        """Counter-like arrays (charges, net left-handed number) of all sectors, both signs."""
        ch, n = [], []
        for k in range(self.m):
            q, hh, fx = self.sector(0, k)
            good = np.abs(frac(2 * hh) - (TAU * Fr(1, 3)) % 1) < 1e-4
            sg = np.where(np.abs(frac(hh) - (Fr(TAU, 6)) % 1) < 1e-4, .5, -.5)
            ch.append(q[good])
            n.append((1.5 + np.where(fx, sg, 0))[good])
            q, hh, fx = self.sector(2, k)
            sg = C2 * np.cos(2 * np.pi * 3 * hh) / 2
            ch.append(q)
            n.append(1.5 + np.where(fx, sg, 0))
            q, hh, _ = self.sector(1, k)
            ch.append(q)
            n.append(np.full(len(q), self.d1()))
        q, hh, k2 = self.theta3()
        f = self.phase3(hh, k2)
        self.f3 = Counter(f.tolist())
        ch.append(q)
        n.append(np.array([C3.get(int(t), 0) for t in f], float) * self.d1() / 2)
        return np.vstack(ch), np.concatenate(n)

    def chiral(self):
        """All left-handed charged fermions without gauginos: [(charges, multiplicity)] by sector
        (U, T1, T2, T3). In T3 the state is present for the phases 1/2 and 5/6 (times D_1)."""
        out = {}
        for name in ("U", "T1", "T2", "T3"):
            out[name] = ([], [])
        for k in range(self.m):
            q, hh, fx = self.sector(0, k)
            for i, c in ((1, 2), (4, 1)):                  # e(1/6) twice, e(-1/3) once
                t = np.abs(frac(hh) - i / 6) < 1e-4
                u = ~fx & (np.abs(frac(hh + .5) - i / 6) < 1e-4)
                out["U"][0].append(q[t | u])
                out["U"][1].append(np.full((t | u).sum(), c, float) / np.where(fx, 1, 2)[t | u])
                both = t & u
                assert not both.any()
            q, hh, fx = self.sector(2, k)
            out["T2"][0].append(q)
            out["T2"][1].append(1.5 + np.where(fx, C2 * np.cos(6 * np.pi * hh) / 2, 0))
            q, hh, _ = self.sector(1, k)
            out["T1"][0].append(q)
            out["T1"][1].append(np.full(len(q), self.d1()))
        q, hh, k2 = self.theta3()
        f = self.phase3(hh, k2)
        ok = np.isin(f, (6, 10))
        out["T3"][0].append(q[ok])
        out["T3"][1].append(np.full(ok.sum(), self.d1()))
        return {k: (np.vstack(a), np.concatenate(b)) for k, (a, b) in out.items()}

    def phase3(self, hh, k2):
        hq = np.einsum("bi,ij,bj->", self.h, C, self.h)
        return np.round(12 * frac(1.5 * k2 + hh - 1.5 * hq)).astype(int) % 12

    def theta3(self):
        out = []
        for k in range(self.m):
            q, hh, _ = self.sector(3, k)
            x = np.zeros((len(q), 4, 6))
            x[:, 0] = x[:, 1] = q[:, :6] / 2
            x[:, 2], x[:, 3] = q[:, 6:12], q[:, 12:]
            x -= 3 * self.h
            out.append((q, hh, np.einsum("nbi,ij,nbj->n", x, C, x)))
        return tuple(np.concatenate(t) for t in zip(*out, strict=True))

    def roots(self):
        """Roots of the exchanged blocks that survive (level 2 currents)."""
        r = nc.ROOTS
        ok = np.abs((t := 2 * dot(r, self.h[0])) - np.round(t)) < EPS
        ok &= np.abs((t := dot(r, self.d[0])) - np.round(t)) < EPS
        return r[ok]


@lru_cache
def invariant_basis(case):
    b, _ = nc.lattice_i(nc.model(case), "Z6-I")
    return b


def labels(ch, a, b, r, f):
    """(Dynkin labels of colour, 2T, 6Y) of charges; F = (w, w; f2; 0)."""
    s = ch[:, :6]
    lab = np.stack([dot(s, a), dot(s, b), dot(s, r)], 1)
    fp = dot(s, f[:6]) + dot(ch[:, 6:12], f[12:18]) + dot(ch[:, 12:], f[18:24])
    y = 6 * fp - 4 * lab[:, 0] - 2 * lab[:, 1] - 3 * lab[:, 2]
    return np.round(lab).astype(int), y


def content(lab, y, n):
    """Net {(l1, l2, 2T, 6Y): number > 0}: highest weights of the signed weight count."""
    w = defaultdict(float)
    for (p, q, t), s, k in zip(lab.tolist(), np.round(y, 3).tolist(), n.tolist(), strict=True):
        w[p, q, t, s] += k
        w[-p, -q, -t, -s] -= k
    lower = {(0, 0): [], (1, 0): [], (0, 1): [], (2, 0): [(0, 1, 1)], (0, 2): [(1, 0, 1)],
             (1, 1): [(0, 0, 2)]}
    out = {}
    for s in {k[3] for k in w}:
        for c in ((1, 1), (2, 0), (0, 2), (1, 0), (0, 1), (0, 0)):
            for z in (3, 2, 1, 0):
                k = w.get((*c, z, s), 0)
                if abs(k) < 1e-6:
                    continue
                if k > 0:
                    out[(*c, z, int(s) if s == int(s) else s)] = round(k, 6)
                for zz in range(z, -1, -2):
                    w[(*c, zz, s)] -= k
                    for x, yy, t in lower[c]:
                        w[(x, yy, zz, s)] -= k * t
    return out


# ------------------------------------------------------------------ comparison with the engine

def stored_models():
    d = json.loads(DATA.read_text())
    for r in d["direct"] + d["order-2 quotients"]:
        if r["twist"] == "Z6-I":
            yield r


def frames(m, fs):
    """[(rank of the weak factor, a, b, r, F)] with colour a full A2 of level 2."""
    out = []
    roots = m.roots()
    x24 = [t.ravel() for t in (m.h, m.d)]
    g = np.kron(np.eye(4), C)
    good = [f for f in fs if all(abs((t := f @ g @ x) - round(t)) < EPS for x in x24)]
    left, comp = set(range(len(roots))), []
    ip = roots @ C @ roots.T
    while left:
        grp = [left.pop()]
        for i in grp:
            near = {j for j in left if abs(ip[i, j]) > .5}
            left -= near
            grp += near
        comp.append(roots[grp])
    for c in comp:
        if len(c) != 6:
            continue
        for (a, b), w in itertools.product([(p, q) for p in c for q in c if dot(p, q) == -1], comp):
            if w is c or len(w) not in (2, 6):
                continue
            for r in w:
                for f in good:
                    v = f[:6]
                    if [round(dot(v, t)) for t in (a, b, r)] == [1, 0, 1]:
                        out.append((1 if len(w) == 2 else 2, a, b, r, f))
    return out


def readings(m, fs):
    q, n = m.net()
    out = {}
    for rank, a, b, r, f in frames(m, fs):
        lab, y = labels(q, a, b, r, f)
        key = (f"A{rank}", tuple(sorted(content(lab, y, n).items())))
        out[key] = out.get(key, 0) + 1
    return out


def from_row(r):
    h = np.array([x / 18 for x in r["18 h"]])
    if "18 delta" in r:
        return Model(r["case"], h, [x / 18 for x in r["18 delta"]], 2)
    return Model(r["case"], h)


def canon(key):
    cj = tuple(sorted(((a[1], a[0], a[2], -a[3] + 0), c) for a, c in key[1]))
    return key[0], min(tuple(sorted(key[1])), cj)


def check():
    fs = {c: nc.f_vectors(nc.model(c)) for c in "AB"}
    for r in stored_models():
        m = from_row(r)
        mine = {k: v for k, v in readings(m, fs[r["case"]]).items()}
        ref = {(x["weak"], tuple(sorted((eval(a), float(c)) for a, c in x["net"].items()))): x["times"]
               for x in r["readings"]}
        mine = {(k[0], tuple((a, float(c)) for a, c in k[1])): v for k, v in mine.items()}
        # the stored rows used one ordered pair (a, b) of colour roots: a subset of the readings
        lost = {canon(x) for x in ref} - {canon(x) for x in mine}
        print(r["case"], r["group"], "D_1", m.d1(), "theta^3 phases", dict(m.f3),
              f"{len({canon(x) for x in ref})} stored readings, {len(lost)} not reproduced", lost or "",
              flush=True)


if __name__ == "__main__":
    check()
