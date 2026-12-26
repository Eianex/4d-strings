# ruff: noqa: E501
"""Abstract charge assignments against "no exact symmetry forbids mu" (mu-nogo-check). No string model.

The conditions are built from the weights (sum over fermions of phase weight(m1) weight(m2) for fluxes m1, m2), not from the
combination used in the proof. Variables modulo N: sums over families SQ, Su, SL (so family dependence is included: every value
of a sum is reached), H_u, H_d, and t = phase of the gaugino (W = 2 t). Down and lepton determinants fix Sd and Se.
Run: python FILE [NMAX]
"""

import itertools
import sys
from collections import Counter
from fractions import Fraction as Fr
from math import lcm

import numpy as np

E5 = np.eye(5, dtype=int)
CO = [E5[i] - E5[i + 1] for i in range(4)]
Y6 = np.array([-2, -2, -2, 3, 3])
A4 = np.array([[a @ b for b in CO] for a in CO])
C, WK = range(3), (3, 4)
WEIGHTS = {
    "Q": [E5[i] + E5[j] for i in C for j in WK], "u": [E5[i] + E5[j] for i, j in itertools.combinations(C, 2)],
    "e": [E5[3] + E5[4]], "d": [-E5[i] for i in C], "L": [-E5[j] for j in WK], "Hd": [-E5[j] for j in WK],
    "Hu": [E5[j] for j in WK], "g": [E5[i] - E5[j] for s in (C, WK) for i in s for j in s if i != j],
    "octet": [E5[i] - E5[j] for i in C for j in C if i != j], "triplet": [E5[3] - E5[4], E5[4] - E5[3]],
    "X": [E5[i] - E5[j] for i in C for j in WK]}  # fmt: skip
FAM = ("Q", "u", "d", "L", "e")


def form(field, m1, m2):
    return int(sum((w @ m1) * (w @ m2) for w in WEIGHTS[field]))


def conditions(fluxes):
    """Rows (flux pair): coefficients of the fields and the number m1.m2 that multiplies the common label T."""
    return [({f: form(f, a, b) for f in WEIGHTS}, int(a @ b)) for a, b in itertools.combinations_with_replacement(fluxes, 2)]


INTEGRAL = conditions(CO)  # integral charges: the whole A4 lattice
INTEGRAL_X = {f: form(f, E5[0] - E5[3], E5[1] - E5[4]) for f in WEIGHTS}
PRODUCT = conditions([CO[0], CO[1], CO[3], Y6])  # fluxes of SU(3) x SU(2) x U(1) without the Z6 quotient


def residuals(rows, x, t, n, axions="one"):
    """All conditions of the light fields x (superfield phase sums, number of fields) modulo n. T is eliminated with A3."""
    ferm = {f: s - k * t for f, (s, k) in x.items()} | {"g": t}
    val = [(sum(c[f] * v for f, v in ferm.items()), g) for c, g in rows]
    big = -val[1][0] if axions == "one" else None  # e1-e2, e2-e3 has m1.m2 = -1
    out = []
    for i, (v, g) in enumerate(val):
        if axions != "one" and not_colour(rows, i):
            continue
        out.append((v - g * (big if big is not None else -val[1][0])) % n)
    return out


def not_colour(rows, i):
    return any(rows[i][0][f] for f in ("L", "e"))


def scan(n, r_symmetry, rows=INTEGRAL, axions="one", loose=None):
    """Exhaustive over all residues. loose: matrix whose determinant is not required ("d" or "e"), or "pair": one L pair light."""
    r = np.arange(n)
    ts = range(n) if r_symmetry else [t for t in range(n) if 2 * t % n == 0]
    hit, total, first, bad = Counter(), 0, None, 0
    free = r if loose else np.zeros(1, int)
    for t in ts:
        w = 2 * t
        for hu in r:
            for hd in r:
                q, u, ell, z = np.meshgrid(r, r, r, free, indexing="ij")
                sd = 3 * w - 3 * hd - q + (z if loose == "d" else 0)
                se = 3 * w - 3 * hd - ell + (z if loose == "e" else 0)
                x = {"Q": (q, 3), "u": (u, 3), "d": (sd, 3), "L": (ell, 3), "e": (se, 3), "Hu": (hu, 1), "Hd": (hd, 1)}
                if loose == "pair":  # an extra L, Lbar pair of total phase w + z stays light: one more H_u, H_d type pair
                    x["Hu"] = (hu + z + w, 2)
                    x["Hd"] = (hd, 2)
                ok = np.ones(q.shape, bool)
                for v in residuals(rows, x, t, n, axions):
                    ok &= v == 0
                k = int(ok.sum())
                total += k
                if (hu + hd - w) % n:
                    hit[(2 * t) % n] += k
                    if (3 * w) % n == 0:
                        bad += k
                    if k and first is None:
                        i = tuple(np.argwhere(ok)[0])
                        first = {"N": n, "W": w % n, "Hu": int(hu), "Hd": int(hd), "SQ": int(q[i]), "Su": int(u[i]),
                                 "Sd": int(sd[i] % n), "SL": int(ell[i]), "Se": int(se[i] % n), "loose": int(z[i])}  # fmt: skip
                elif (3 * w) % n:
                    bad += k
    return total, {k: v for k, v in sorted(hit.items()) if v}, first, bad


def u1_sums(x):
    """T (= A3 = A2), or None if the ten conditions fail as rational numbers."""
    val = [(sum(c[f] * sum(v) for f, v in x.items()), g) for c, g in INTEGRAL]
    big = -val[1][0]
    return big if all(v == g * big for v, g in val) else None


def y_moment(x, power):
    dim = {"Q": 6, "u": 3, "d": 3, "L": 2, "e": 1, "Hu": 2, "Hd": 2}
    y = {"Q": 1, "u": -4, "d": 2, "L": -3, "e": 6, "Hu": 3, "Hd": -3}
    return sum(dim[f] * y[f] ** (3 - power) * s**power for f, v in x.items() for s in v)


def diagonal(q, ell, hd, up, down, lep):
    """Charges with H_u = 0 and diagonal Yukawas of the given depths."""
    return {"Q": [q] * 3, "u": [-q - k for k in up], "d": [-q - hd - k for k in down], "L": [ell] * 3,
            "e": [-ell - hd - k for k in lep], "Hu": [Fr(0)], "Hd": [hd]}  # fmt: skip


def x_sum(x):
    return sum(INTEGRAL_X[t] * sum(v) for t, v in x.items())


def hole():
    """One anomalous U(1), vevs of charge 2 and 3 only: products of vevs reach 0, 2, 3, 4, ... but not 1.
    Diagonal Yukawas with these depths, H_u + H_d = -1, so mu would need a product of charge 1."""
    depths = (0, 2, 3)
    pat = list(itertools.combinations_with_replacement(depths, 3))
    y = {"Q": 1, "u": -4, "d": 2, "L": -3, "e": 6, "Hu": 3, "Hd": -3}
    for up, down, lep in itertools.product(pat, repeat=3):
        if sum(lep) - sum(down) != -1:
            continue
        hd = Fr(-1)
        for q in range(-6, 7):
            f0, f1 = (x_sum(diagonal(Fr(q), Fr(t), hd, up, down, lep)) for t in (0, 1))
            if f0 == f1:
                continue
            x = diagonal(Fr(q), -f0 / (f1 - f0), hd, up, down, lep)
            big = u1_sums(x)
            if big is None or big >= 0:  # the Fayet-Iliopoulos term must be cancelled by positive charges
                continue
            a = -Fr(y_moment(x, 2)) / (2 * y_moment(x, 1))  # a shift by hypercharge removes the Y X^2 anomaly
            x = {t: [v + a * y[t] for v in vs] for t, vs in x.items()}
            assert u1_sums(x) == big and y_moment(x, 2) == 0 and x["Hu"][0] + x["Hd"][0] == -1
            m = lcm(*(v.denominator for vs in x.values() for v in vs))
            return {"depths up, down, lepton": (up, down, lep), "units of 1 /": m, "vevs": (2 * m, 3 * m),
                    **{t: [int(v * m) for v in vs] for t, vs in x.items()}, "A3 = A2 / 2T units": int(big * m)}  # fmt: skip
    return None


def main(nmax=12):
    a2, a3 = {f: form(f, CO[3], CO[3]) for f in WEIGHTS}, {f: -form(f, CO[0], CO[1]) for f in WEIGHTS}
    x = {f: form(f, E5[0] - E5[3], E5[1] - E5[4]) for f in WEIGHTS}
    print("weights (A3, A2, X, A2 / 2 - A3 + X) with A2 on the coroot:", {f: (a3[f], a2[f], x[f], a2[f] / 2 - a3[f] + x[f]) for f in WEIGHTS})
    for n in range(2, nmax + 1):
        a, b = scan(n, False), scan(n, True)
        print(f"N={n:2d} ordinary: {a[0]} solutions, mu forbidden {sum(a[1].values())}; with R: {b[0]}, forbidden by W {b[1]}, "
              f"exceptions to 'forbidden iff 3W != 0': {b[3]}; first {b[2]}", flush=True)  # fmt: skip
    print("one hypothesis dropped, ordinary symmetry (W = 0):")
    for name, kw in {"integral charges (no Z6 fluxes)": {"rows": PRODUCT}, "one universal axion": {"axions": "colour only"},
                     "down rank 3": {"loose": "d"}, "lepton rank 3": {"loose": "e"},
                     "one light Higgs pair / every pair massive": {"loose": "pair"}}.items():  # fmt: skip
        for n in range(2, 7):
            s = scan(n, False, **kw)
            print(f"  {name}: N={n} solutions {s[0]}, mu forbidden {sum(s[1].values())}, first {s[2]}", flush=True)
    print("hole in the semigroup:", hole())


if __name__ == "__main__":
    main(*map(int, sys.argv[1:]))
