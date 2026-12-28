# ruff: noqa: E501, E741
r"""All charge assignments of an exact Z_N that keeps p Higgs pairs massless, three plane Q (task planes-fraction).

Charges mod N.  M = rotation of the planes: Q_i has charge a_i (the common part is removed with a hypercharge rotation, whose anomalies vanish) and W has t = a_1 + a_2 + a_3.
Imposed: h_u + h_d != t for every light pair; l + h_u != t; generic up, down and charged-lepton matrices of rank 3; no zero entry in the quark mixing; from L L H_u H_u: two different neutrino splittings and no zero in the lepton mixing.
Everything else is heavy through g-invariant pairs.  Anomalies (superfield charge x, fermion x - t/2, gaugino t/2; multiplied by 2 to stay in integers):  colour = weak force mod N; with whole charges also sum z^2 = L colour, L = 2 + 2 n, k_Y = 2 L - 7/3.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE [PMAX NMAX]
"""

import functools
import itertools
import sys
import zlib
from collections import Counter

import numpy as np

EPS = 1e-7


def rnd(*k):
    r = np.random.default_rng(zlib.crc32(repr(k).encode()))
    return r.normal(size=(3, 3)) + 1j * r.normal(size=(3, 3))


@functools.lru_cache(None)
def left(rows, cols, h, t, N, tag):
    """Left rotation of the generic mass matrix row + column + h = t, or None if a mass vanishes."""
    m = np.array([[(r + c + x - t) % N == 0 for c in cols] for r in rows for x in h]).reshape(3, len(h), 3)
    if not m.any(1).all(0).all() and not m.any(1).any(0).all():
        return None
    A = sum(m[:, k] * rnd(tag, k) for k in range(len(h)))
    u, s, _ = np.linalg.svd(A)
    return u if s[-1] > EPS else None


@functools.lru_cache(None)
def quarks(a, h, t, N, tag):
    """{charges of the three antiquarks: left rotation}"""
    return {c: u for c in itertools.combinations_with_replacement(range(N), 3) if (u := left(a, c, h, t, N, tag)) is not None}


@functools.lru_cache(None)
def leptons(hu, hd, t, N, dirac=False):
    """Set of (sum l, sum e, l, e) that pass.  dirac: light right-handed neutrinos of any charge instead of L L H_u H_u."""
    out = set()
    for l in itertools.combinations_with_replacement(range(N), 3):
        if any((x + h - t) % N == 0 for x in l for h in hu):
            continue
        m = np.array([[any((x + y + h + k - t) % N == 0 for h in hu for k in hu) for y in l] for x in l])
        A = rnd("nu") * m
        A = A + A.T
        w, U = np.linalg.eigh(A @ A.conj().T)
        U = [U] if min(np.diff(w)) > EPS else []
        if dirac:
            U = list(quarks(l, hu, t, N, "n").values())
        for e, V in quarks(l, hd, t, N, "e").items():
            if any(np.abs(V.conj().T @ x).min() > EPS for x in U):
                out.add((sum(l), sum(e), l, e))
    return out


def solutions(a, N, p, dirac=False):
    """Every pattern with colour = weak force; third entry: the values of L mod N allowed by the hypercharge identity."""
    t = sum(a) % N
    for hu in itertools.combinations_with_replacement(range(N), p):
        free = [x for x in range(N) if all((x + h - t) % N for h in hu)]
        up = quarks(a, hu, t, N, "u")
        if not up:
            continue
        for hd in itertools.combinations_with_replacement(free, p):
            lep = leptons(hu, hd, t, N, dirac)
            if not lep:
                continue
            for d, D in quarks(a, hd, t, N, "d").items():
                for u, U in up.items():
                    if np.abs(U.conj().T @ D).min() < EPS:
                        continue
                    a3 = 2 * (2 * sum(a) + sum(u) + sum(d)) - 12 * t + 6 * t
                    h = 2 * (sum(hu) + sum(hd))
                    for sl, se, l, e in lep:
                        a2 = 2 * (3 * sum(a) + sl) + h - (12 + 2 * p) * t + 4 * t
                        if (a3 - a2) % (2 * N):
                            continue
                        z = 2 * (3 * sum(a) + 2 * sum(u) + sum(d) + sl + se) + h - (24 + 2 * p) * t
                        yield {"u": u, "d": d, "l": l, "e": e, "hu": hu, "hd": hd}, [L for L in range(N) if (z - L * a3) % (2 * N) == 0]


def proton(a, s, t, N):
    """(udd allowed, QLd allowed, QQQL allowed, uude allowed): some family entry, antisymmetry kept for udd and QQQL."""
    ok = lambda x: (x - t) % N == 0  # noqa: E731
    P = itertools.product
    dd = [s["d"][i] + s["d"][j] for i in range(3) for j in range(i)]
    qqq = [a[i] + a[j] + a[k] for i, j, k in P(range(3), repeat=3) if not i == j == k]
    uu = [s["u"][i] + s["u"][j] for i in range(3) for j in range(i)]
    return (any(ok(x + y) for x, y in P(s["u"], dd)), any(ok(x + y + z) for x, y, z in P(a, s["l"], s["d"])), any(ok(x + y) for x, y in P(qqq, s["l"])), any(ok(x + y + z) for x, y, z in P(uu, s["d"], s["e"])))


if __name__ == "__main__":
    pmax, nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 2, int(sys.argv[2]) if len(sys.argv) > 2 else 6
    for p in range(1, pmax + 1):
        for N in (2, 3, 4, 6, 8, 9):
            if N > nmax:
                continue
            for a in ((0, x, y) for x in range(N) for y in range(x, N)):
                tab, ex = Counter(), {}
                for s, L in solutions(a, N, p):
                    k = tuple(L), proton(a, s, sum(a) % N, N)
                    tab[k] += 1
                    ex.setdefault(k, s)
                if tab:
                    g = Counter()
                    for (L, _), c in tab.items():
                        g[L] += c
                    print("p", p, "N", N, "a", a, "t", sum(a) % N, "| L mod N allowed:", dict(g), flush=True)
                    for k in list(ex)[:4]:
                        print("     ", k, tab[k], ex[k])
