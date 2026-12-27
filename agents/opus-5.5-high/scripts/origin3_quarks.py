# ruff: noqa: E501
r"""Quark doublets of Z3 orbifolds of E8 x E8 without asking for SO(10) (task origin-3).

draw(rng, lines): 3 (V, a1, a2, a3) with the level conditions; states(w): massless net matter {weight: number}; the relative sign of the twisted sectors is fixed by the cubic law M3 = 0, which must then hold in all 16 charges.
count(...): net number N of (3, 2) for level-1 colour and weak force chosen among the unbroken roots.  All sign and multiplicity facts:
    untwisted states come three times; a fixed point f = (n1, n2, n3) gives the same states as f + k when k shifts by lattice vectors.  So with at most two independent lines N is a multiple of 3.
colour_weak(w, colour, weak, N): the whole index in the colour and weak directions through q^3 against N E4 eta^10 [th_even(0) th_odd(w) - th_odd(0) th_even(w)] (th_3 - th_3bar)(c).      Run: python FILE [DRAWS]
"""

import itertools
import sys
from collections import Counter

import numpy as np
import origin2_weights as ow
import origin3_families as fam

SIMPLE = np.array([[1, -1, 0, 0, 0, 0, 0, 0], [0, 1, -1, 0, 0, 0, 0, 0], [0, 0, 1, -1, 0, 0, 0, 0], [0, 0, 0, 1, -1, 0, 0, 0], [0, 0, 0, 0, 1, -1, 0, 0], [0, 0, 0, 0, 0, 1, -1, 0], [0, 0, 0, 0, 0, 1, 1, 0], [-0.5] * 8])
POW = 3 ** np.arange(8)
_TAB = {}


def label(v):
    return (np.rint(v @ SIMPLE.T).astype(int) % 3) @ POW


def table():
    """class of E8/3E8 -> vectors with norm <= 12."""
    if not _TAB:
        e = ow.e8_vectors(12) / 2
        lab = label(e)
        order = np.argsort(lab, kind="stable")
        e, lab = e[order], lab[order]
        cut = np.flatnonzero(np.diff(lab)) + 1
        for part, k in zip(np.split(e, cut), lab[np.r_[0, cut]], strict=True):
            _TAB[int(k)] = (part, np.rint((part**2).sum(1)).astype(int))
        assert len(_TAB) == 6561
    return _TAB


def draw(rng, lines=3):
    e = ow.e8_vectors(8) / 2
    out = []
    while len(out) < 1 + lines:
        x = np.concatenate([e[rng.integers(len(e))] * (rng.random() > 0.15) for _ in range(2)])
        if round(float(x @ x)) % 6 == 0 and all(round(float(x @ y)) % 3 == 0 for y in out):
            out.append(x)
    while len(out) < 4:
        out.append(np.zeros(16))
    return np.array(out)


def states(w):
    """(roots unbroken, p, net multiplicity) of the left-handed massless matter; the sign of the twisted part from M3 = 0."""
    t = table()
    r = fam.e8_roots()
    ph = np.rint(r @ w.T).astype(int) % 3
    line = (ph[:, 1:] == 0).all(1)
    un = r[line & (ph[:, 0] != 0)]
    mu = np.where(ph[line & (ph[:, 0] != 0), 0] == 1, 3.0, -3.0)
    keep = mu > 0
    un, mu = un[keep], mu[keep]             # the other phase is the antiparticle
    tw, mt = [np.zeros((0, 16))], [np.zeros(0)]
    for f in itertools.product((0, 1, 2), repeat=3):
        s = w[0] + np.array(f) @ w[1:]
        a, na = t[int(label(s[:8]))]
        b, nb = t[int(label(s[8:]))]
        n = na[:, None] + nb[None]
        for level, mult in ((12, 1.0), (6, 3.0)):
            i, j = np.nonzero(n == level)
            tw.append(np.c_[a[i], b[j]] / 3)
            mt.append(np.full(len(i), mult))
    tw, mt = np.concatenate(tw), np.concatenate(mt)
    z = np.random.default_rng(0).normal(size=(4, 16)) / 2
    x = (z**2).sum(1) / 24

    def cubic(p, m):
        y = p @ z.T
        return (m[:, None] * (y**3 / 6 - x * y)).sum(0)

    u, v = cubic(un, mu), cubic(tw, mt)
    s = min((1, -1), key=lambda s: np.abs(u + s * v).max())
    err = np.abs(u + s * v).max()
    return r[(ph == 0).all(1)], np.concatenate([un, tw]), np.concatenate([mu, s * mt]), float(err)


def pick(roots, rng):
    """Colour (two simple roots) and weak root inside the unbroken roots, or None."""
    for _ in range(30):
        a = roots[rng.integers(len(roots))]
        b = roots[np.rint(roots @ a) == -1]
        if not len(b):
            continue
        b = b[rng.integers(len(b))]
        c = roots[(np.rint(roots @ a) == 0) & (np.rint(roots @ b) == 0)]
        if len(c):
            return a, b, c[rng.integers(len(c))]
    return None


def count(p, m, frame):
    """Net (3, 2), net triplets (weights by highest weight)."""
    a, b, c = frame
    d = np.rint(np.c_[p @ a, p @ b, p @ c]).astype(int)
    three = (d[:, 0] == 1) & (d[:, 1] == 0)
    bar = (d[:, 0] == 0) & (d[:, 1] == 1)
    up, no = d[:, 2] == 1, d[:, 2] == 0

    def n(s):
        return float(m[s].sum())

    q = n(three & up) - n(bar & up)
    return q, 2 * q + n(three & no) - n(bar & no)


def scan(draws, lines, seed):
    rng = np.random.default_rng(seed)
    out, ex, worst, trip = Counter(), {}, 0.0, 0.0
    for _ in range(draws):
        w = draw(rng, lines)
        roots, p, m, err = states(w)
        worst = max(worst, err)
        seen = set()
        for _ in range(6):
            fr = pick(roots, rng) if len(roots) else None
            if fr is None:
                break
            q, a3 = count(p, m, fr)
            trip = max(trip, abs(a3))
            seen.add(round(abs(q)))
            ex.setdefault(round(abs(q)), (w, fr))
        out.update(seen)
    return out, ex, worst, trip


def colour_weak(w, fr, n):
    """Largest difference between the index of the model on random colour and weak directions and the universal function, relative to N; every power of z up to 7, through q^3."""
    a, b, c = fr
    z = 0.37 * (2 * a + b) / 3 + 0.21 * (a + 2 * b) / 3
    y = 0.45 * c / 2
    un, tw = fam.genus(w, z + y)
    top, deg = ow.TOP, ow.DEG
    # moments of the four theta functions, q-powers in 1/12
    def theta(vs, direction, shift):
        out = {}
        for v in vs:
            e = round(6 * float(v @ v))
            if e <= 12 * top + shift:
                out[e] = out.get(e, 0) + np.array([(v @ direction) ** j for j in range(deg)])
        return out
    r = range(-9, 10)
    tri = [i * a + j * b + (2 * a + b) / 3 for i in r for j in r]
    th3 = theta(tri, z, 0)
    odd3 = {e: np.array([2 * u if j % 2 else 0.0 for j, u in enumerate(v)]) for e, v in th3.items()}     # th_3 - th_3bar
    even, odd = theta([i * c for i in r], y, 0), theta([(i + 0.5) * c for i in r], y, 0)
    wr = {}
    for e1, u in even.items():
        for e2, v in odd.items():
            wr[e1 + e2] = wr.get(e1 + e2, 0) + u[0] * v - v[0] * u
    k = fam.mul(fam.eisenstein4(), fam.power(fam.euler(), 10))          # E4 eta^10 / q^(5/12)
    phi = np.zeros((deg, top))
    from math import comb

    for e1, u in odd3.items():
        for e2, v in wr.items():
            t = np.array([sum(comb(j, i) * u[i] * v[j - i] for i in range(j + 1)) for j in range(deg)])
            for i, x in enumerate(k):
                e = e1 + e2 + 5 + 12 * i
                assert e % 12 == 0
                if e // 12 < top:
                    phi[:, e // 12] += x * t
    best = min(np.abs(un + s * tw - g * n * phi).max() for s in (1, -1) for g in (1, -1))
    return best / np.abs(phi).max() / n


if __name__ == "__main__":
    draws = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    allx = {}
    for lines in (0, 1, 2, 3):
        o, ex, worst, trip = scan(draws, lines, lines)
        allx.update({k: v for k, v in ex.items() if k not in allx})
        print(f"lines {lines}: draws {draws} | |N| of quark doublets: models {dict(sorted(o.items()))} | M3 <= {worst:.1e} | net triplets <= {trip}", flush=True)
    for n in [k for k in sorted(allx) if k][:8]:
        w, fr = allx[n]
        print("  N =", n, "colour-weak index minus N x universal function:", f"{colour_weak(w, fr, n):.1e}", flush=True)
