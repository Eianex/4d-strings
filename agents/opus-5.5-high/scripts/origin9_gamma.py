# ruff: noqa: E501, E731, E741
r"""One lattice for every even dimension D (task origin-9): Gamma, odd unimodular of signature (26 - D, 3k), k = (10 - D)/2 internal right planes.

A vector is (p; r, h): p left charges, r (2k numbers) right momentum, h (k numbers) charge of the internal right fermions.  Norm p^2 - r^2 - h^2.
  bosons: Gamma; the parity of the norm says whether the space-time index is on (even) or off (odd).  fermions: Gamma + c/2, c a characteristic vector.
  gauge bosons p^2 = 2, R = 0 - scalars p^2 = 2, R^2 = 1 - fermions p^2 = 2, R^2 = k/4 - tachyons p^2 = 1 + R^2 with R^2 < 1.
Neighbours: for v in Gamma with R = 0 and v^2 = 0 mod 8, {x : x.v even} + Z v/2 is another string with the SAME right side.  They connect all left sides.
"""
import itertools
from collections import Counter, defaultdict

import numpy as np
from origin6_lattice import from_pari, pari, to_pari
from origin9_frozen import EPS, fac, key, pairs_triangles


def basis(left, k, glue, gens):
    """Gamma of an origin9_frozen model: glue list and gens [(v, phi, order)] (each order a power of 3 or 6; torsion chosen so that Gamma is integral)."""
    f, a = [fac(n) for n in left], fac("A2")
    nl = sum(x.n for x in f)
    n = nl + 3 * k
    sig = np.r_[np.ones(nl), -np.ones(3 * k)]
    rows = []
    o = 0
    for x in f:
        for b in x.b:
            rows.append(np.r_[np.zeros(o), b, np.zeros(n - o - x.n)])
        o += x.n
    for i in range(k):
        for b in a.b:
            z = np.zeros(n)
            z[nl + 2 * i:nl + 2 * i + 2] = b
            rows.append(z)
    rows += [np.eye(n)[nl + 2 * k + i] for i in range(k)]
    for lc, rc in glue:
        rows.append(np.concatenate([x.reps[c] for x, c in zip(f, lc, strict=True)] + [a.reps[c] for c in rc] + [np.zeros(k)]))
    b = lll(generate(np.array(rows)))
    check(b, sig)
    rho3 = a.dual.sum(0) / 3
    for v, phi, order in gens:
        t = [round(3 * (p % 1)) for p in phi]
        V = np.concatenate([*v, *[(x if x < 2 else -1) * rho3 for x in t], np.array(phi, float)])
        b = twist(b, sig, V, order)
    return b, sig, nl


def generate(rows):
    """Basis of the lattice spanned by real rows (LLL on the Euclidean Gram matrix, one row at a time)."""
    b = np.zeros((0, rows.shape[1]))
    for r in rows:
        if len(b):
            c, res = np.linalg.lstsq(b.T, r, rcond=None)[:2]
            if np.abs(c @ b - r).max() < 1e-7:
                if np.abs(c - np.round(c)).max() < 1e-6:
                    continue
                m = next(m for m in range(2, 60) if np.abs(m * c - np.round(m * c)).max() < 1e-6)
                z = np.vstack([m * np.eye(len(b), dtype=int), np.round(m * c).astype(int)[None]])
                h = from_pari(pari.mathnf(to_pari(z.T))).T.astype(float) / m
                b = h @ b
                continue
        b = np.vstack([b, r])
    return b


def lll(b):
    g = np.round((b @ b.T) * 2520).astype(int)
    return from_pari(pari.qflllgram(to_pari(g))).T.astype(float) @ b


def check(b, sig):
    g = (b * sig) @ b.T
    assert np.abs(g - np.round(g)).max() < 1e-5
    assert abs(abs(np.linalg.det(g)) - 1) < 1e-3


def twist(b, sig, V, order):
    """{x in Gamma : x.V integral} + Z (V + a), a in Gamma with a.V + V^2/2 integral."""
    x = np.round(((b * sig) @ V) * order).astype(int)
    assert np.abs(((b * sig) @ V) * order - x).max() < 1e-5, "order"
    n = len(b)
    k = from_pari(pari.matkerint(to_pari(np.r_[x, order][None])))[:n].T.astype(float)
    sub = lll(k @ b)
    V2 = V @ (sig * V)
    small = (y for w in range(4) for c in itertools.combinations(range(n), w) for s in itertools.product((-1, 1), repeat=w) for y in [sum((q * b[i] for q, i in zip(s, c, strict=True)), np.zeros(n))])
    a = next((y for y in small if abs((y * sig) @ V + V2 / 2 - round((y * sig) @ V + V2 / 2)) < 1e-6), None)
    if a is None:
        raise ValueError("level matching")
    out = lll(generate(np.vstack([sub, V + a])))
    check(out, sig)
    return out


def left_part(b, nl):
    """Basis of {x in Gamma : R = 0}."""
    d = 2520
    y = np.round((b[:, nl:] @ b[:, nl:].T) * d).astype(int)
    k = from_pari(pari.matkerint(to_pari(y))).T.astype(float)
    return lll(k @ b)


def neighbour(b, sig, nl, rng, L=None):
    L = left_part(b, nl) if L is None else L
    G = np.round(L @ L.T).astype(int)
    while True:
        c = rng.integers(0, 2, len(L))
        q = c @ G @ c
        if not c.any() or q % 4:
            continue
        if q % 8:
            w = np.nonzero((G @ c) % 2)[0]
            w = [i for i in w if G[i, i] % 4 == 2 or True]
            for i in w:
                c2 = c.copy()
                c2[i] += 2
                if (c2 @ G @ c2) % 8 == 0:
                    c = c2
                    break
            else:
                continue
        v = c @ L
        x = np.round((b * sig) @ v).astype(int) % 2
        i0 = np.nonzero(x)[0]
        if not len(i0):
            continue
        s = b.copy()
        for i in i0[1:]:
            s[i] += b[i0[0]]
        s[i0[0]] *= 2
        return lll(generate(np.vstack([s, v / 2])))


def short(b, shift, cap):
    """All x in Gamma + shift with Euclidean norm <= cap (shift = 0 or half a vector of Gamma)."""
    d = 2520
    if shift is None:
        g = np.round((b @ b.T) * d).astype(int)
        a = from_pari(pari.qfminim(to_pari(g), int(cap * d + 1), None, 0)[2]).T.astype(float)
        a = a @ b if a.size else np.zeros((0, b.shape[1]))
        return np.vstack([a, -a])
    e = lll(generate(np.vstack([b, shift])))
    v = short(e, None, cap)
    c = v @ np.linalg.inv(b)
    return v[np.abs(c - np.round(c)).max(1) > 0.1]


def characteristic(b, sig):
    g = np.round((b * sig) @ b.T).astype(int)
    o = np.diag(g) % 2
    c = np.linalg.solve(g.astype(float), o.astype(float))
    return np.round(c) @ b


def spectrum(b, sig, nl, fermions=True):
    k = (b.shape[1] - nl) // 3
    v = short(b, None, 3)
    l, r = (v[:, :nl] ** 2).sum(1), (v[:, nl:] ** 2).sum(1)
    near = lambda x, y: np.abs(x - y) < 1e-5
    out = dict(sc=v[near(l, 2) & near(r, 1)], roots=v[near(l, 2) & (r < EPS)][:, :nl], tach=v[near(l, 1 + r) & (r < 1 - 1e-5)], bad=v[(l < EPS) & near(r, 1)])
    if fermions:
        w = short(b, characteristic(b, sig) / 2, 2 + k / 4)
        l, r = (w[:, :nl] ** 2).sum(1), (w[:, nl:] ** 2).sum(1)
        out["fe"] = w[near(l, 2) & near(r, k / 4)]
        out["ino"] = w[(l < EPS) & near(r, k / 4)]
    return out


def classes(sc, nl):
    c = defaultdict(list)
    for x in sc:
        c[key(x[nl:])].append(x[:nl])
    out = {}
    for r, p in c.items():
        if tuple(-np.array(r) + 0.0) not in out:
            out[r] = np.array(p)
    return out


def grades(sc, nl):
    """Counter of (size, pairs, triangles) over the scalar classes, one of each R, -R."""
    return Counter((len(p), *pairs_triangles(p)) for p in classes(sc, nl).values())


def chirality(fe, nl):
    """Fermion hand from the norm: p^2 - R^2 is fixed, so the hand is the class of (Gamma + c/2) modulo even vectors; here by the product with a reference fermion."""
    raise NotImplementedError


def yukawa(sc, fe, nl):
    """Number of (scalar, ordered pair of fermions) with all charges adding to zero, and the scalar right parts involved."""
    s = {key(x) for x in fe}
    n = Counter()
    for x in sc:
        c = fe[np.abs(fe[:, :nl] @ x[:nl] + 1) < 1e-4]
        n[key(x[nl:])] += sum(key(-x - y) in s for y in c)
    return n
