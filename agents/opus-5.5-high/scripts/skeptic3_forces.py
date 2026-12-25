# ruff: noqa: E501
"""Attack on the force rule of a2cubed-rank (skeptic-3): exact weights, real minimum of the miss, missing hypotheses.

One loop. 1/alpha_i(M_Z) = k_i x + b_i logs / 2 pi, x = 1/alpha_st, M_s = 5.27e17 GeV sqrt(4 pi / x). Own numbers and code.
A massive vector multiplet counts -3 (vector) + 1 (the eaten chiral pair) = -2 times the index of a chiral pair of its charges.
Run: python FILE [RANK.json]
"""

import json
import sys
from fractions import Fraction as Fr
from math import log, pi, sqrt

import numpy as np
from scipy.optimize import linprog

MZ = 91.19
AEM, SW2, AS = 127.95, 0.23122, 0.1180
INV = np.array([1 / AS, AEM * SW2, AEM * (1 - SW2)])  # alpha_Y, not rescaled
SM = np.array([-7, -19 / 6, 41 / 6])
MSSM = np.array([-3.0, 1.0, 11.0])
TYPES = {"d": (3, 1, Fr(1, 3)), "L": (1, 2, Fr(1, 2)), "u": (3, 1, Fr(2, 3)), "e": (1, 1, Fr(1)), "Q": (3, 2, Fr(1, 6)),
         "X": (3, 2, Fr(5, 6)), "sextet": (6, 1, Fr(1, 3)), "octet": (8, 1, Fr(0)), "triplet": (1, 3, Fr(0)),
         "(3,3,1/3)": (3, 3, Fr(1, 3)), "(6,2,1/6)": (6, 2, Fr(1, 6)), "(8,2,1/2)": (8, 2, Fr(1, 2)), "(1,2,3/2)": (1, 2, Fr(3, 2))}
T3 = {1: Fr(0), 3: Fr(1, 2), 6: Fr(5, 2), 8: Fr(3)}
T2 = {1: Fr(0), 2: Fr(1, 2), 3: Fr(2)}


def beta(t):
    c, w, y = TYPES[t]
    n = 1 if t in ("octet", "triplet") else 2
    return [n * T3[c] * w, n * T2[w] * c, n * c * w * y * y]


def ms(x):
    return 5.27e17 * sqrt(4 * pi / x)


def least(content, msusy, vectors=(), k=(2, 2, 10 / 3), floor=1e3, xs=None, fixed=None):
    """Least largest miss |d(1/alpha)| over x and all masses between floor and M_s: (miss, x)."""
    names = [t for t in content if content[t]]
    best = (9e9, 0)
    for x in np.arange(2, 40, 0.25) if xs is None else xs:
        m = ms(x)
        r = INV - np.array(k) * x - SM * log(msusy / MZ) / 2 / pi - MSSM * log(m / msusy) / 2 / pi
        cols = [np.array(beta(t), float) / 2 / pi for t in names] + [-2 * np.array(beta(t), float) / 2 / pi for t in vectors]
        top = [content[t] * log(m / floor) for t in names] + [log(m / floor)] * len(vectors)
        a = np.array(cols).T.reshape(3, -1)
        n = a.shape[1]
        A = np.block([[a, -np.ones((3, 1))], [-a, -np.ones((3, 1))]])
        s = linprog([0] * n + [1], A_ub=A, b_ub=np.r_[r, -r], bounds=[(0, t) for t in top] + [(0, None)], method="highs")
        if s.x is not None and s.fun < best[0]:
            best = float(s.fun), float(x), [f"{m * np.exp(-u):.1e}" for u in s.x[len(names):n]]
    return best


def main(rank=None):
    lam = (2, 3, -3)
    print("weights (2, 3, -3):", {t: int(sum(a * b for a, b in zip(lam, beta(t), strict=True))) for t in TYPES})
    print("gluinos", 2 * 2, "winos", 3 * Fr(4, 3), "higgsinos", 3 * Fr(2, 3) - 3 * Fr(2, 3), "second doublet", Fr(1, 2) - Fr(1, 2),
          "scalars of a family", Fr(1, 3) * (2 * 4 * Fr(1, 2) + 3 * 4 * Fr(1, 2) - 3 * Fr(10, 3)))
    two = {"d": 8, "L": 7, "e": 3}
    print("content 2, least miss by superpartner scale:")
    for s in (91.19, 300, 1e3, 3e3, 1e4, 1e6, 1e8, 1e10, 1e12, 1e14):
        b = least(two, s)
        m = ms(b[1])
        an = (36 * log(m / MZ) + 8 * log(s / MZ)) / 2 / pi + float(np.dot(lam, INV)) * 1.0
        print(f"  m_S {s:8.0e}: least miss {b[0]:.2f} at x = {b[1]}, sum rule at that x: {an / 8:.2f}")
    print("same, x between 5 and 25 only:", least(two, 1e3, xs=np.arange(5, 25.1, 0.25))[:2])
    for c in ("Q", "octet", "triplet", "sextet", "(3,3,1/3)", "(6,2,1/6)", "(8,2,1/2)"):
        print("  content 2 plus one", c, [round(least({**two, c: 1}, s)[0], 2) for s in (1e3, 1e10)])
    print("levels: k_Y needed for the weights is (2 k3 + 3 k2)/3; least miss of content 2 against k_Y:")
    for ky in (2, 7 / 3, 8 / 3, 3, 10 / 3, 11 / 3, 4, 14 / 3):
        print(f"  k_Y = {ky:.3f}: {[round(least(two, s, k=(2, 2, ky))[0], 2) for s in (1e3, 1e6, 1e10)]}")
    print("content 2 plus one massive vector pair (mass free, eaten pair included):")
    for t in ("d", "L", "u", "e", "Q", "X"):
        print("  vector", t, [(round(v[0], 2), v[2]) for v in (least(two, s, vectors=(t,)) for s in (1e3, 1e10))])
    if rank:
        d = json.load(open(rank, encoding="utf8"))
        rows = []
        for r in d["larger groups, contents after breaking"]:
            left, eaten = r["pairs left"], r["eaten"]
            names = {k: v for k, v in left.items() if k in TYPES}
            other = {k: v for k, v in left.items() if k not in TYPES and v}
            w = [t for t in ("Q", "sextet", "octet", "triplet") if left.get(t)]
            rows.append((r["model"], names, other, eaten, r["miss, every copy free"], bool(w)))
        closed = [r for r in rows if r[4][0] > 0.5]
        print("larger groups:", len(rows), "| published miss above 0.5 with every mass free:", len(closed))
        for r in closed:
            vec = [t for t in r[3] if t in TYPES]
            a = least(r[1], 1e3)
            b = least(r[1], 1e3, vectors=vec)
            c = least(r[1], 1e3, vectors=vec, floor=1e12)
            print("  ", r[0], r[1], r[2], "eaten", r[3], "published", r[4], "| mine", round(a[0], 2), "| vectors free", round(b[0], 2), b[2],
                  "| all above 1e12:", round(c[0], 2), c[2])


if __name__ == "__main__":
    main(*sys.argv[1:])
