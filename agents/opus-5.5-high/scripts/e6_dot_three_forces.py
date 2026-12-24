"""One-loop couplings of the three N = 1 three-family models of e6_dot_three_models.json with a
free mass for every real extra multiplet and every kind of superpartner.

1/alpha_i(M_s) = 1/alpha_i(M_Z) - b_i(SM) ln(M_s/M_Z)/2pi - sum_j db_ij t_j,  t_j = ln(M_s/M_j)/2pi,
to be compared with k_i x, x = 1/alpha_st, M_s = 5.27e17 GeV sqrt(4 pi/x).  Y(e^c) = 1.
Method 1: linear programme for the least largest miss s.
Method 2: the reachable set plus the cube of side 2s is a zonotope; its facets are normal to the
cross products of pairs of generators, so s = max over those normals of an explicit expression.
The signed value is the miss if positive, and minus the depth inside the reachable set if negative.
Run: python FILE [samples]
"""

import sys
from fractions import Fraction as Fr
from itertools import combinations
from math import log, pi, sqrt

import numpy as np
from scipy.optimize import linprog

MZ = 91.19
INV = np.array([1 / .118, 127.95 * .2312, 127.95 * .7688])
SM = np.array([-7, -19 / 6, 41 / 6])
SPART = {  # one kind of superpartner, three generations: (db3, db2, dbY)
    "gluino": (2, 0, 0), "wino": (0, Fr(4, 3), 0), "higgsino": (0, Fr(2, 3), Fr(2, 3)),
    "H2": (0, Fr(1, 6), Fr(1, 6)), "sQ": (1, Fr(3, 2), Fr(1, 6)), "su": (Fr(1, 2), 0, Fr(4, 3)),
    "sd": (Fr(1, 2), 0, Fr(1, 3)), "sL": (0, Fr(1, 2), Fr(1, 2)), "se": (0, 0, 1)}


def pair(col, weak, y6):
    """A chiral multiplet and its conjugate; col 1 or 3, weak 1 or 2."""
    return (weak if col == 3 else 0, col if weak == 2 else 0, Fr(2 * col * weak * y6**2, 36))


OCT, TRI = (3, 0, 0), (0, 2, 0)
U, D, L, E = pair(3, 1, 4), pair(3, 1, 2), pair(1, 2, 3), pair(1, 1, 6)
HALF, NEUT = pair(1, 1, 3), pair(1, 2, 0)


def vec(states, y6):
    """Massive charged vector multiplets, each with the chiral multiplet it eats: -3 + 1."""
    return (0, 0, Fr(-2 * states * y6**2, 36))


# name: levels, {type: (number, db of one, class)}; one L pair (the Higgs pair) is in SPART.
# class: o octet, c coloured, n uncoloured, both with ordinary charge, f fractional, v vector
CASES = {
    "golay 13/3": ((2, 1, Fr(13, 3)), {"8": (3, OCT, "o"), "u": (5, U, "c"), "d": (9, D, "c"),
                   "L": (2, L, "n"), "e": (3, E, "n"), "W": (1, vec(6, 6), "v")},
                   (20, 3, Fr(79, 3))),
    "golay 5/3": ((2, 1, Fr(5, 3)), {"8": (3, OCT, "o"), "d": (3, D, "c"), "L": (2, L, "n"),
                  "T0": (9, pair(3, 1, 0), "f"), "T1/6": (2, pair(3, 1, 1), "f"),
                  "e1/6": (6, pair(1, 1, 1), "f"), "e1/2": (18, HALF, "f")}, (20, 3, Fr(74, 3))),
    "1010 14/3": ((1, 2, Fr(14, 3)), {"w": (3, TRI, "n"), "d": (3, D, "c"), "L": (16, L, "n"),
                  "e": (14, E, "n"), "W": (1, vec(6, 6), "v")}, (0, 23, 45)),
    "1010 8/3": ((1, 2, Fr(8, 3)), {"w": (3, TRI, "n"), "d": (3, D, "c"), "L": (12, L, "n"),
                 "e": (3, E, "n"), "L0": (4, NEUT, "f"), "e1/2": (24, HALF, "f"),
                 "W": (1, vec(8, 3), "v")}, (0, 23, 39)),
    "0110 17/3": ((1, 1, Fr(17, 3)), {"d": (1, D, "c"), "L": (6, L, "n"), "e": (29, E, "n"),
                  "W": (1, vec(2, 6), "v")}, (-2, 7, Fr(215, 3))),
    "0110 8/3": ((1, 1, Fr(8, 3)), {"d": (1, D, "c"), "L": (3, L, "n"), "e": (7, E, "n"),
                 "L0": (3, NEUT, "f"), "e1/2": (42, HALF, "f")}, (-2, 7, Fr(149, 3)))}


def check():
    """The types add up to the coefficients of the full spectrum (e6_dot_n1_spectrum.py)."""
    for name, (_, ex, full) in CASES.items():
        b = [sum(n * d[i] for n, d, _ in ex.values()) + (-3, 1, 11)[i] for i in range(3)]
        assert tuple(b) == full, (name, b, full)


def ms(x):
    return 5.27e17 * sqrt(4 * pi / x)


def setup(name, x, level="A", susy_hi=1e12, one_susy=False):
    """names, generators (3, n), bounds of t, and target = what the extra matter must supply."""
    k, ex, _ = CASES[name]
    m = ms(x)
    names, g, lo, hi = [], [], [], []
    for s, d in SPART.items():
        floor = 2.5e3 if level != "A" and d[0] else 1e3
        names.append(s)
        g.append(d)
        lo.append(log(m / susy_hi) / 2 / pi)
        hi.append(log(m / floor) / 2 / pi)
    if one_susy:
        g = [tuple(map(sum, zip(*g, strict=True)))]
        names, lo, hi = ["susy"], lo[:1], [min(hi)]
    for s, (n, d, c) in ex.items():
        floor = 2.5e3 if level != "A" and (c in "oc" or s[0] == "T") else 1e3
        if level == "C":
            floor = {"c": 1e16, "f": 1e12}.get(c, floor)
        names.append(s)
        g.append(tuple(n * u for u in d))
        lo.append(0.)
        hi.append(log(m / floor) / 2 / pi)
    r = INV - SM * log(m / MZ) / 2 / pi - np.array(k, float) * x
    return names, g, np.array(lo), np.array(hi), r


def lp(g, lo, hi, r):
    """Least s >= -inf cannot be had from the primal: s >= 0 here, and the masses that give it."""
    a = np.array(g, float).T
    n = a.shape[1]
    s = linprog(np.eye(n + 1)[n], np.block([[a, -np.ones((3, 1))], [-a, -np.ones((3, 1))]]),
                np.concatenate([r, -r]), bounds=[*zip(lo, hi, strict=True), (0, None)])
    assert s.status == 0
    return s.x[n], s.x[:n]


def normals(g):
    """Cross products of pairs of generators (with the three axes), exact."""
    e = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    out = set()
    for (a, b, c), (d, f, h) in combinations([*g, *e], 2):
        v = (b * h - c * f, c * d - a * h, a * f - b * d)
        t = sum(map(abs, v))
        if t:
            v = tuple(Fr(u) / t for u in v)
            out |= {v, tuple(-u for u in v)}
    return sorted(out)


def facet(g, lo, hi, r, nrm, exact=False):
    """max over normals of (lam.r - max over the box of lam.B t); second value: the normal."""
    if exact:
        lo, hi, r = ([Fr(float(u)) for u in v] for v in (lo, hi, r))
        val = []
        for v in nrm:
            p = [sum(a * b for a, b in zip(v, d, strict=True)) for d in g]
            val.append(sum(a * b for a, b in zip(v, r, strict=True)) - sum(
                max(q * a, q * b) for q, a, b in zip(p, lo, hi, strict=True)))
        i = max(range(len(val)), key=val.__getitem__)
        return float(val[i]), nrm[i]
    n = np.array(nrm, float)
    p = n @ np.array(g, float).T
    val = n @ r - np.maximum(p * lo, p * hi).sum(1)
    i = int(val.argmax())
    return val[i], nrm[i]


def scan(name, level="A", xs=None, **kw):
    xs = np.arange(1, 60, .01) if xs is None else xs
    nrm = normals(setup(name, 10., level, **kw)[1])
    v = np.array([facet(*setup(name, x, level, **kw)[1:], nrm)[0] for x in xs])
    return xs, v


def report(name, samples):
    rng = np.random.default_rng(6430)
    print("==", name)
    for level in "ABC":
        for kw in ({}, {"one_susy": True}):
            xs, v = scan(name, level, **kw)
            i = int(v.argmin())
            x = xs[i]
            names, g, lo, hi, r = setup(name, x, level, **kw)
            ex, lam = facet(g, lo, hi, r, normals(g), exact=True)
            s, t = lp(g, lo, hi, r)
            assert abs(max(ex, 0) - s) < 1e-6, (ex, s)
            ok = xs[v <= .5]
            hard = min((u for q, u in zip(xs, v, strict=True) if q >= 5), default=9)
            print(f" {level} {'one M_susy' if kw else 'free susy '} signed miss {ex:+.3f} at "
                  f"x = {x:.2f} (x >= 5: {hard:+.3f}), normal {[str(u) for u in lam]}; "
                  "within 0.5 for x in",
                  f"[{ok.min():.2f}, {ok.max():.2f}]" if len(ok) else "none",
                  "; exact at", f"[{xs[v <= 0].min():.2f}, {xs[v <= 0].max():.2f}]"
                  if (v <= 0).any() else "none")
            if not kw:
                print("    masses (LP vertex):", {a: f"{ms(x) * np.exp(-2 * pi * u):.1e}"
                                                 for a, u in zip(names, t, strict=True)})
            # random masses, uniform in the logarithm, every x: largest miss <= 0.5
            hits = tot = 0
            best = 9.
            for x in np.arange(1, 40, .25):
                names, g, lo, hi, r = setup(name, x, level, **kw)
                n = samples // 156
                t = lo + (hi - lo) * rng.random((n, len(g)))
                m = np.abs(r - t @ np.array(g, float)).max(1)
                best = min(best, m.min())
                hits = max(hits, int((m <= .5).sum()))
                tot += int((m <= .5).sum())
            print(f"    random: best {best:.2f}; largest fraction at one x {hits / n:.1e}; all x "
                  f"{tot / n / 156:.1e}")


if __name__ == "__main__":
    check()
    for c in CASES:
        report(c, int(sys.argv[1]) if len(sys.argv) > 1 else 1_560_000)
