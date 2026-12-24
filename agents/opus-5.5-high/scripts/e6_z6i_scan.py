"""Classification of the Z6-I models with two exchanged E6 blocks (task z6i-class).

A model is (case, delta, h2, h3): case A or B (plane K in block 2 or 3), an order-2 extra shift
in I/2 (or none), and h = h2 + h3 with h2 in I'/2 and h3 in I/3, I' = invariant lattice after delta.
Two shifts h that differ by v in I'* with 2 v in L'* give the same twist. The 3-part h3 lives in
F_3^14 modulo one direction and the 2-parts in finite sets, so orbits are found by exact label
propagation under G = {diagonal W(E6), Weyl elements of the blocks that commute with the twist, -1}
and the stabiliser of delta in it (random Schreier generators: at worst some orbit is split).
For each class: roots, F with F^2 = 4 and F.h integer, readings (colour a, b; weak r; F), net index
from e6_z6i_index and the Green-Schwarz identity
    sum n (q.v)^3 = v^2 sum n (q.v) / 4   for a random v.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE CASE P LOG [delta class ...] [/STEP]
(every STEP-th model); with P = 6 or -3 (order 3): LOG COUNT PER,
a random sample of COUNT extra shifts with PER h each
"""

import itertools
import json
import sys
import time
from collections import Counter
from functools import lru_cache

import e6_next_class as nc
import e6_z6i_index as zi
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

C = zi.C
CH = np.linalg.cholesky(C)
G24 = np.kron(np.eye(4), C)
EPS = 1e-6


def euclid(q):
    """Charges (exchanged sum | block 2 | block 3) -> orthonormal coordinates."""
    return np.hstack([q[:, :6] @ CH / np.sqrt(2), q[:, 6:12] @ CH, q[:, 12:] @ CH])


def proj(x):
    """Ambient 24 -> (sum, block 2, block 3 averaged)."""
    x = np.atleast_2d(x)
    return np.hstack([x[:, :6] + x[:, 6:12], x[:, 12:18], x[:, 18:] @ zi.HF])


def reflection(r):
    """Matrix of the reflection in the root r (rows = images)."""
    return np.eye(6) - np.outer(C @ r, r)


def generators(case):
    """24 x 24 matrices that commute with sigma, fix or reverse K, and preserve N."""
    out, one = [], np.eye(6)

    def add(*bl):
        m = np.zeros((24, 24))
        for i, b in enumerate(bl):
            m[6 * i:6 * i + 6, 6 * i:6 * i + 6] = b
        out.append(m)
    for i in range(6):
        s = reflection(np.eye(6)[i])
        add(s, s, one, one)
    roots = nc.ROOTS.astype(float)
    perp = np.abs(roots @ C @ zi.K.T).max(1) < EPS
    two, three = (perp, np.ones(72, bool)) if case == "A" else (np.ones(72, bool), perp)
    for r in roots[two]:
        add(one, one, reflection(r), one)
    for r in roots[three]:
        t = r @ zi.FLIP
        ip = r @ C @ t
        s = reflection(r)
        if ip > 1.5:
            add(one, one, one, s)
        elif abs(ip) < EPS:
            add(one, one, one, s @ reflection(t))
        else:
            add(one, one, one, s @ reflection(t) @ s)
    add(-one, -one, -one, -one)
    add(*[zi.FLIP] * 4)
    f = zi.FLIP
    for g in out:
        assert np.abs(g[18:, 18:] @ f - f @ g[18:, 18:]).max() < EPS
    return out


class Space:
    """I of a case, its basis, the generators in that basis, and I/p modulo the radical."""

    def __init__(self, case):
        self.case = case
        self.b, self.g = nc.lattice_i(nc.model(case), "Z6-I")
        self.co = G24 @ self.b.T @ np.linalg.inv(self.g)
        self.gens = []
        for m in generators(case):
            a = self.b @ m @ self.co
            r = np.round(a)
            if np.abs(a - r).max() < EPS and np.abs(self.b @ m - r @ self.b).max() < EPS:
                self.gens.append(r.astype(int))
        self.gens = [g for g in {g.tobytes(): g for g in self.gens}.values()]
        assert all((g @ np.round(self.g) @ g.T == np.round(self.g)).all() for g in self.gens)

    def digits(self, p):
        n = 14
        return (np.arange(p**n)[:, None] // p**np.arange(n)) % p


def orbits(elems, index, gens, p):
    """Labels of the orbits of vectors mod p (rows elems) under gens; index: rows -> position."""
    n = len(elems)
    lab = np.arange(n, dtype=np.int32)
    for g in gens:                                             # join the components with each step
        q = np.concatenate([index((elems[i:i + 200000] @ g.astype(np.int32)) % p)
                            for i in range(0, n, 200000)])
        m = coo_matrix((np.ones(n, np.int8), (lab, lab[q])), shape=(n, n))
        lab = connected_components(m, directed=False)[1][lab]
        first = np.full(n, n, np.int32)
        np.minimum.at(first, lab, np.arange(n, dtype=np.int32))
        lab = first[lab]
    return lab


def stabiliser(sp, r, e, w, p):
    """Generators (Schreier, 300 random words) of the stabiliser of the vector e[r] mod p."""
    rng = np.random.default_rng(5)
    parent, step = np.full(len(e), -1, np.int32), np.zeros(len(e), np.int8)
    parent[r], front, orbit = r, np.array([r]), [np.array([r])]
    while len(front):
        new = []
        for i, g in enumerate(sp.gens):
            j = ((e[front] @ g) % p) @ w
            ok = parent[j] < 0
            parent[j[ok]], step[j[ok]] = front[ok], i
            new.append(np.unique(j[ok]))
        front = np.concatenate(new)
        orbit.append(front)
    orbit = np.concatenate(orbit)
    inverse = [np.round(np.linalg.inv(g)).astype(int) for g in sp.gens]

    def word(j):                                           # (g, g^-1) with e[r] g = e[j]
        g = gi = np.eye(14, dtype=int)
        while j != r:
            k = step[j]
            g, gi, j = sp.gens[k] @ g, gi @ inverse[k], parent[j]
        return g, gi
    st = {}
    for _ in range(300):
        i, k = orbit[rng.integers(len(orbit))], rng.integers(len(sp.gens))
        j = int(((e[i] @ sp.gens[k]) % p) @ w)
        s = word(i)[0] @ sp.gens[k] @ word(j)[1]
        st[s.tobytes()] = s
    gens = list(st.values())[:25]
    assert all(((e[r] @ s - e[r]) % p == 0).all() for s in gens)
    return gens


def delta_classes(sp, p=2):
    """Orbits of delta = c . b / p, delta^2 even: [(c, orbit size, stabiliser)]."""
    e = sp.digits(p).astype(np.int32)
    w = p ** np.arange(14)
    lab = orbits(e, lambda x: x @ w, sp.gens, p)
    g = np.round(sp.g).astype(int)
    out = []
    for r, size in zip(*np.unique(lab, return_counts=True), strict=True):
        c = e[r].astype(int)
        if (c @ g @ c) % (2 * p):
            continue
        if (c @ g @ c) % (2 * p * p):                      # another representative mod p, if any
            c = next((x for i in range(14) for t in range(1, p) if not
                      ((x := c + p * t * np.eye(14, dtype=int)[i]) @ g @ x) % (2 * p * p)), None)
            if c is None:
                continue
        out.append((c, int(size), stabiliser(sp, r, e, w, p)))
    return out


def three_parts(sp, gens, b=None, gram=None, own=False):
    """Orbit representatives of h3 = c . b / 3 modulo I*, with 3 h3^2 integer: [(c, size)]. With
    b, gram: the lattice I' of an order-3 delta, and gens its stabiliser (matrices on I, or
    on I' if own)."""
    if b is None:
        b, gram = sp.b, sp.g
    elif not own:                                              # generators in the basis of I'
        to, back = b @ sp.co, sp.b @ G24 @ b.T @ np.linalg.inv(gram)
        new = [to @ g @ back for g in gens]
        gens = [np.round(g).astype(int) for g in new]
        assert max(np.abs(g - h).max() for g, h in zip(new, gens, strict=True)) < 1e-6
    inv = np.linalg.inv(gram)
    rad = next(np.round(3 * x).astype(int) % 3 for x in inv * 256 if np.abs(3 * x - np.round(3 * x)
               ).max() < 1e-4 and (np.round(3 * x) % 3).any())
    piv = int(np.flatnonzero(rad)[0])
    rad = rad * rad[piv] % 3                                       # rad[piv] = 1
    keep = [i for i in range(14) if i != piv]
    n = 3**13
    e = np.zeros((n, 14), np.int32)
    e[:, keep] = (np.arange(n)[:, None] // 3 ** np.arange(13)) % 3
    w = np.zeros(14, int)
    w[keep] = 3 ** np.arange(13)

    def index(x):
        return ((x - x[:, piv:piv + 1] * rad) % 3) @ w
    lab = orbits(e, index, gens, 3)
    g = np.round(gram).astype(int)
    out = []
    for r, size in zip(*np.unique(lab, return_counts=True), strict=True):
        if (e[r] @ g @ e[r]) % 3 == 0:
            out.append((e[r], int(size)))
    return out


class Lattice:
    """I', L' for a delta: 2-parts of h, F vectors, untwisted roots."""

    def __init__(self, sp, c, p=2):
        self.sp, c = sp, np.array(c)
        self.delta = c @ sp.b / p
        self.m = p if c.any() else 1
        b = sp.b
        if c.any():
            for t in (2, 3) if p == 6 else (p,):               # {n in I: n.delta integer}
                v = np.round(p * b @ G24 @ self.delta).astype(int)
                assert not (v % (p // t)).any() or p == 6
                v = v % t
                if v.any():
                    k = int(np.flatnonzero(v)[0])
                    inv = pow(int(v[k]), -1, t)
                    b = np.array([t * b[k] if i == k else x - b[k] * (o * inv % t) for i, (x, o) in
                                  enumerate(zip(b, v, strict=True))])
            b = zi.hnf_basis(np.vstack([b, self.delta]), 18)
            from strings4d.front_a3 import _lll

            b = np.array(_lll(b @ G24 @ b.T).tolist(), float) @ b
        self.b = b
        self.g = b @ G24 @ b.T
        self.det = round(np.linalg.det(self.g))
        self.dual = np.linalg.inv(self.g) @ b                      # basis of I'*
        self.model = zi.Model(sp.case, np.zeros(24), self.delta, self.m)
        self.d1 = round(np.sqrt(768 / self.det), 6)
        q, _, fx = zip(*[self.model.sector(0, k) for k in range(self.m)], strict=True)
        self.x, self.fixed = euclid(np.vstack(q)), np.concatenate(fx)
        self.qx = np.vstack(q)

    def two_parts(self):
        """h2 in I'/2 modulo {v in I'*: 2 v in L'*}, with 3 p^2 integer on I'* + h2."""
        out = []
        g = np.round(self.g).astype(int)
        # v in I'* and v in I'/2: 2 v is in I', a sublattice of L'*. So the quotient is by I'* only.
        dual2 = np.linalg.inv(self.g) * 3                          # 2-part of I'* in basis b
        d = np.round(2 * dual2).astype(int) % 2 if np.abs(2 * dual2 - np.round(2 * dual2)
                                                          ).max() < 1e-6 else None
        assert d is not None, "I'* is not 2-elementary"
        # row-reduce d over F2
        rows = []
        for r in d:
            for t in rows:
                if r[np.flatnonzero(t)[0]]:
                    r = (r + t) % 2
            if r.any():
                p = np.flatnonzero(r)[0]
                rows = [(t + r) % 2 if t[p] else t for t in rows]
                rows.append(r)
        piv = [int(np.flatnonzero(t)[0]) for t in rows]
        free = [i for i in range(14) if i not in piv]
        for k in range(2 ** len(free)):
            c = np.zeros(14, int)
            c[free] = (k >> np.arange(len(free))) & 1
            # 3 (g + h2)^2 for g in the 2-part of I'*: enough on 0, generators and pairs
            t = [c] + [c + r for r in rows]
            if all((3 * x @ g @ x) % 4 == 0 for x in t) and all(
                    (6 * r @ g @ s) % 4 == 0 for r in rows for s in rows):
                out.append(c @ self.b / 2)
        self.free = len(free)
        return out

    def f_vectors(self):
        """All F in I' with F^2 = 4, orthonormal coordinates and ambient ones."""
        from strings4d.front_a3 import _lll
        u = np.array(_lll(self.g).tolist(), float)
        v = zi.short(u @ self.g @ u.T, np.zeros(14), 4.0) @ u
        n = np.einsum("ni,ij,nj->n", v, self.g, v)
        amb = v[np.abs(n - 4) < 1e-6] @ self.b
        return amb, euclid(proj(amb))


def unbroken(lat, h):
    """Charges (orthonormal, not 0) of the massless gauge bosons. With det I' = 192 there are also
    neutral ones outside the Cartan part of I: the rank of the group is larger than 14."""
    ph = phase(lat.qx, h)
    ok = np.where(lat.fixed, np.abs(ph - np.round(ph)), np.abs(2 * ph - np.round(2 * ph)) / 2) < EPS
    ok &= np.abs(lat.x).max(1) > EPS
    return np.unique(np.round(lat.x[ok], 7), axis=0)


def unbroken_all(row):
    """Gauge bosons of a scan row, with multiplicity (a charge can be both a pair and a root)."""
    sp_, p = space(row["case"]), row["p"]
    lat = Lattice(sp_, np.round(p * np.array(row["216 delta"]) / 216 @ sp_.co).astype(int), p)
    return unbroken(lat, np.array(row["216 h"]) / 216)


def phase(q, h):
    s, y, z = h[:6], h[12:18], h[18:] @ zi.HF
    return q[:, :6] @ C @ s + q[:, 6:12] @ C @ y + q[:, 12:] @ C @ z


def label(rank, n):
    return "E6" if (rank, n) == (6, 72) else nc.name(rank, n)


def components(r):
    left, out = set(range(len(r))), []
    ip = r @ r.T
    while left:
        grp = [left.pop()]
        for i in grp:
            near = {j for j in left if abs(ip[i, j]) > EPS}
            left -= near
            grp += near
        x = r[sorted(grp)]
        top = max(np.einsum("ni,ni->n", x, x))
        out.append((np.linalg.matrix_rank(x, tol=1e-6), len(x), round(2 / top), x))
    return sorted(out, key=lambda t: t[:3])


def dominant(f, r):
    """Unique images of the rows f in the chamber of the root system r (orthonormal)."""
    if not len(r):
        return f
    v = np.random.default_rng(8).normal(size=18)
    pos = r[r @ v > 0]
    size = np.einsum("ni,ni->n", pos, pos)
    f = f.copy()
    while True:
        ip = f @ pos.T
        k = np.argmin(ip, 1)
        bad = np.flatnonzero(ip[np.arange(len(f)), k] < -EPS)
        if not len(bad):
            return np.unique(np.round(f, 6) + 0., axis=0)
        t = k[bad]
        f[bad] -= (2 * ip[bad, t] / size[t])[:, None] * pos[t]


def frames(r, f):
    """[(a, b, w, F)]: colour roots a, b and weak root w of level 2, one per orbit of the unbroken
    Weyl group: F dominant, a dominant for the stabiliser of F, b for that of F, a, and so on."""
    pos = r[r @ np.random.default_rng(8).normal(size=18) > 0]
    two = r[np.abs(np.einsum("ni,ni->n", r, r) - 1) < EPS]
    out = []

    def lead(x, sub):
        return x[(x @ sub.T > -EPS).all(1)] if len(sub) and len(x) else x
    for t in dominant(f, r) if len(two) > 7 else ():
        s0, tf = pos[np.abs(pos @ t) < EPS], two @ t
        one, zero = two[np.abs(tf - 1) < 1e-5], two[np.abs(tf) < 1e-5]
        for a in lead(one, s0):
            s1 = s0[np.abs(s0 @ a) < EPS]
            for b in lead(zero[np.abs(zero @ a + .5) < EPS], s1):
                s2 = s1[np.abs(s1 @ b) < EPS]
                ws = one[(np.abs(one @ a) < EPS) & (np.abs(one @ b) < EPS)]
                out += [(a, b, w, t) for w in lead(ws, s2)]
    return out


DEN = 2592                                                     # 2^5 3^4: see `exact`


def exact(q):
    """Integer keys DEN q of charges in simple-root coordinates (shifts are in 1/216, the projection
    on K^perp gives 1/3 and the one on the exchange 1/2). The points of block 3 are rounded to 1e-7
    in the odd sectors, so floats are not good keys: until 24 December 2026 net_index rounded the
    orthonormal charges to 1e-6 and could split one charge into two."""
    k = np.round(q * DEN)
    assert not len(q) or np.abs(q * DEN - k).max() < 2e-3, "charge not in 1/DEN"
    return k.astype(np.int64)


def net_index(m):
    """Unique charges (one of each pair +-q) and net left-handed number."""
    q, n = m.net()
    q = exact(q)
    u, inv = np.unique(np.vstack([q, -q]), axis=0, return_inverse=True)
    w = np.zeros(len(u))
    np.add.at(w, inv.ravel(), np.concatenate([n, -n]))
    keep = w > 1e-6
    assert not len(w) or np.abs(w - np.round(w)).max() < 1e-6, "index not integer"
    return euclid(u[keep] / DEN), w[keep]


def gs_defect(q, n, basis):
    """Green-Schwarz defect along a random direction of the span of I (rows of basis, ambient)."""
    v = np.random.default_rng(3).normal(size=14) @ euclid(proj(basis))
    v = v / np.linalg.norm(v)
    y = q @ v
    return abs(n @ y**3 - n @ y / 4)


FAM = {(0, 1, 1, 1): "Q", (1, 0, 0, -4): "u", (1, 0, 0, 2): "d", (0, 0, 1, -3): "L",
       (0, 0, 0, 6): "e"}


def reading(q, n, fr):
    a, b, r, f = fr
    lab = np.stack([2 * q @ a, 2 * q @ b, 2 * q @ r], 1)
    y = 6 * q @ f - 4 * lab[:, 0] - 2 * lab[:, 1] - 3 * lab[:, 2]
    return zi.content(np.round(lab).astype(int), y, n)


def bar(d):
    return {(k[1], k[0], k[2], -k[3] + 0): v for k, v in d.items()}


def canon(d):
    return min(tuple(sorted(d.items())), tuple(sorted(bar(d).items())))


@lru_cache(None)
def space(case):
    return Space(case)


def left_handed(m):
    """{sector: Counter(rounded orthonormal charge: multiplicity)} without gauginos."""
    out = {}
    for s, (q, n) in m.chiral().items():
        c = Counter()
        for x, k in zip(np.round(euclid(exact(q) / DEN), 5) + 0., n, strict=True):
            c[tuple(x)] += k
        assert all(abs(k - round(k)) < EPS for k in c.values())
        out[s] = Counter({x: round(k) for x, k in c.items() if round(k) and any(x)})
    return out


def roots_in_span(r, fr):
    """Per frame: roots in the span of the Standard Model charges. SM singlets are orthogonal to
    that span, so they never give those roots a mass: 8 or SU(5) stays unbroken."""
    a, b, w, f = (np.array(x) for x in zip(*fr, strict=True))
    y = f - (4 * a + 2 * b) / 3 - w
    ra, rb = r @ a.T, r @ b.T                              # colour: 4/3 (a a + a b + b b)
    size = 4 / 3 * (ra**2 + ra * rb + rb**2) + (r @ w.T)**2
    size += (r @ y.T)**2 / np.einsum("ni,ni->n", y, y)
    return (np.abs(size - np.einsum("ni,ni->n", r, r)[:, None]) < 1e-5).sum(0)


def weight_counts(q, n, fr):
    """Net number of the highest weight of Q, u, d, L, e per frame (equal to the net number of
    multiplets when there is nothing exotic): array frames x 5."""
    a, b, w, f = (np.array(x) for x in zip(*fr, strict=True))
    la, lb, lw = 2 * q @ a.T, 2 * q @ b.T, 2 * q @ w.T
    y = 6 * q @ f.T - 4 * la - 2 * lb - 3 * lw
    out = []
    for t in FAM:
        for s in (1, -1):
            hit = (np.abs(la - s * t[0]) + np.abs(lb - s * t[1]) + np.abs(lw - s * t[2])
                   + np.abs(y - s * t[3])) < 1e-3
            out.append(s * (n @ hit))
    out = np.round(np.array(out)).astype(int)
    return (out[::2] + out[1::2]).T


def x_charged(m, fr):
    """Left-handed multiplets with the charge of the X boson, F / 2: an adjoint of SU(5)."""
    x = fr[3] / 2
    sm = np.array(fr)
    return int(sum(n[np.abs((euclid(q) - x) @ sm.T).max(1) < 1e-4].sum()
                   for q, n in m.chiral().values()))


def breaking(lh, r, fr):
    """(SM singlet charges, roots with SM charge that survive all singlet vevs: 8 for the Standard
    Model, 20 for SU(5); rank left)."""
    a, b, w, f = fr
    y = f - (4 * a + 2 * b) / 3 - w
    sm = np.array([a, b, w, y])
    q = np.unique(np.array([x for c in lh.values() for x in c]), axis=0)
    s = q[np.abs(q @ sm.T).max(1) < 1e-4]
    if not len(s):
        return 0, len(r), 14
    # unbroken torus = orthogonal complement of the singlets; a root survives if orthogonal to all
    left = int(((np.abs(r @ s.T).max(1) < 1e-4) & (np.abs(r @ sm.T).max(1) > 1e-4)).sum())
    return len(s), left, int(14 - np.linalg.matrix_rank(s, tol=1e-4))


def models(sp, p, only=None):
    """(head, lattice, h) for every class of an order-p delta (p = 2 or 3; class 0: no delta)."""
    for i, (c, size, stab) in enumerate(delta_classes(sp, p)):
        if (only and i not in only) or (p == 3 and not c.any()):
            continue
        lat = Lattice(sp, c, p)
        h2 = lat.two_parts()
        if p == 2:                                         # -2 c in place of c: 3 h3 is in 2 I
            h3 = [-2 * x @ sp.b / 3 for x, _ in three_parts(sp, stab)]
        else:
            h3 = [x @ lat.b / 3 for x, _ in three_parts(sp, stab, lat.b, lat.g)]
        head = {"case": sp.case, "p": p, "delta class": i, "18 delta": np.round(18 * lat.delta
                ).astype(int).tolist(), "orbit": size, "det I": lat.det, "D1": lat.d1,
                "h2": len(h2), "h3 orbits": len(h3), "classes": len(h2) * len(h3)}
        yield head, lat, (x + y for y in h3 for x in h2)


def models_random(sp, p, count, per, seed=1):
    """The same for random extra shifts of order p = 3 or 6, with per random h each (not classes:
    each orbit appears with a weight proportional to its size)."""
    rng, g, i = np.random.default_rng(seed), np.round(sp.g).astype(int), 0
    while i < count:
        c = rng.integers(0, p, 14)
        if (c @ g @ c) % (2 * p * p) or not (c % 3).any() or p == 6 and not (c % 2).any():
            continue
        lat = Lattice(sp, c, p)
        h2, hs, gram = lat.two_parts(), [], np.round(lat.g).astype(int)
        while len(hs) < per:
            x = rng.integers(0, 3, 14)
            if (x @ gram @ x) % 3 == 0:
                hs.append(x @ lat.b / 3 + h2[rng.integers(len(h2))])
        head = {"case": sp.case, "p": p, "delta class": i, "18 delta": np.round(18 * lat.delta
                ).astype(int).tolist(), "det I": lat.det, "D1": lat.d1, "h2": len(h2)}
        yield head, lat, hs
        i += 1


def is_exact(d):
    """(net numbers of Q, u, d, L, e; True if there is nothing else)."""
    sm = [d.get(k, 0) - bar(d).get(k, 0) for k in FAM]
    return sm, set(d) <= {*FAM, *bar(FAM)}


def scan(case, p, log, only=None, step=1, source=None):
    sp, t0, rand, p = space(case), time.time(), p in (6, -3), abs(p)
    for head, lat, hs in source or (models_random if rand else models)(
            sp, p, *(only if rand else [only])):
        famb, feu = lat.f_vectors()
        print(json.dumps(head), len(famb), "F", round(time.time() - t0), "s", flush=True)
        stat, seen = Counter(), set()
        net, fam = ({t: Counter() for t in (True, False)} for _ in range(2))
        for h in itertools.islice(hs, 0, None, step):
            stat["models"] += 1
            fh = famb @ G24 @ h
            good = np.abs(fh - np.round(fh)) < EPS
            r = unbroken(lat, h)
            fr = frames(r, feu[good]) if good.any() else []
            if not fr:
                continue
            stat["with a frame"] += 1
            free = roots_in_span(r, fr) == 8                  # False: an SU(5) with its X bosons
            stat["with a frame outside SU(5)"] += bool(free.any())
            m = zi.Model(case, h, lat.delta, lat.m)
            m.dd = lat.d1
            q, n = net_index(m)
            assert gs_defect(q, n, sp.b) < 1e-6 * max(1, n.sum()), ("Green-Schwarz", h.tolist())
            wc = weight_counts(q, n, fr)
            same = (wc == wc[:, :1]).all(1)
            for t in (True, False):
                for k in np.unique(np.abs(wc[free == t, 0])):
                    net[t][int(k)] += 1
                for k in np.unique(np.abs(wc[same & (free == t), 0])):
                    fam[t][int(k)] += 1
            fr = [w for w, x in zip(fr, same & (np.abs(wc[:, 0]) == 3), strict=True) if x]
            if not fr:
                continue
            comp = components(r)
            name = " x ".join(f"{label(*t[:2])}_{t[2]}" for t in comp)
            for w in fr:
                kind = tuple(next(label(*t[:2]) for t in comp
                                  if np.abs(t[3] - z).max(1).min() < 1e-5) for z in (w[0], w[2]))
                con = canon(reading(q, n, w))
                if (kind, con, name) in seen:
                    continue
                seen.add((kind, con, name))
                sm, only_sm = is_exact(dict(con))
                three = only_sm and {abs(x) for x in sm} == {3.} and len(set(sm)) == 1
                stat["exact 3"] += three
                left = [breaking(left_handed(m), r, w)[1], x_charged(m, w)]
                stat["exact 3, breaks to the SM"] += three and left[0] == 8
                stat["exact 3, with an adjoint"] += three and left[1] > 0
                with open(log, "a") as fo:
                    fo.write(json.dumps({"case": case, "p": p, "delta": head["delta class"],
                             "216 h": np.round(216 * h).astype(int).tolist(),
                             "216 delta": np.round(216 * lat.delta).astype(int).tolist(),
                             "group": name, "kind": kind, "net": [[list(k), v] for k, v in con],
                             "3 families": three, "roots left": left[0], "adjoint": left[1],
                             "D1": lat.d1}) + "\n")
                if three:
                    print("  THREE", kind, name, left, flush=True)
        for t in (True, False):
            print("  ", "outside SU(5):" if t else "inside SU(5):", "models by net weight count Q",
                  dict(sorted(net[t].items())), "and with Q = u = d = L = e",
                  dict(sorted(fam[t].items())))
        print("  ", dict(stat), "distinct readings", len(seen), round(time.time() - t0), "s",
              flush=True)


if __name__ == "__main__":
    scan(sys.argv[1], int(sys.argv[2]), sys.argv[3], [int(x) for x in sys.argv[4:] if x[0] != "/"],
         next((int(x[1:]) for x in sys.argv[4:] if x[0] == "/"), 1))
