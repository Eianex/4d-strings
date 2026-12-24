"""One-loop forces with one mass per copy (not per type), for the det-192 models and content 28.

1/alpha_a(M_Z) = k_a x + [b_SM L_Z + (b_MSSM - b_SM) L_S + sum_copies db L_j + sum_V db_V L_V] / 2 pi,
L = ln(M_s / mass), x = 1/alpha_st, M_s = 5.27e17 GeV sqrt(4 pi / x), k = (2, 2, 10/3). A broken
generator multiplet enters as a massive vector multiplet, db_V = -2 T, at its mass M_V: above it the
two level-1 halves run with all their matter, and k_a x = (1 + 1) x is their sum.
Free: x >= 5, one superpartner mass 1-10 TeV, the masses of the lowered copies (coloured triplets and
(3, 2) >= 1e16 GeV, the rest >= 1 TeV). Copies not lowered sit at M_s. Data: 3 couplings - x = 2.
`least` gives the smallest number of lowered copies with a miss <= 0.5 in 1/alpha.
"""

import itertools
from math import log, pi, sqrt

import numpy as np
from scipy.optimize import linprog

LOW = np.array([1 / .118, 127.951 * .23122, 127.951 * (1 - .23122)])
SM = np.array([-7, -19 / 6, 41 / 6])
MSSM = np.array([-3, 1, 11.])
K = np.array([2, 2, 10 / 3])
DB = {"Q": (2, 3, 1 / 3), "u": (1, 0, 8 / 3), "d": (1, 0, 2 / 3), "L": (0, 1, 1), "e": (0, 0, 2),
      "octet": (3, 0, 0), "triplet": (0, 2, 0), "sextet": (5, 0, 4 / 3)}
FLOOR = {"Q": 1e16, "u": 1e16, "d": 1e16, "sextet": 1e16}
XS = np.arange(5, 26, .5)


def scale(x):
    return 5.27e17 * sqrt(4 * pi / x)


def string_mass(m, x):
    """GeV of a mass m g_st / sqrt alpha' (1 / sqrt alpha' = 1.2e18 GeV g_st)."""
    return m * 1.2e18 * 4 * pi / x


def fit(x, cols, vec):
    """Least miss: cols = [(db, L_low, L_high)], vec = [(db, L)] fixed."""
    m = scale(x)
    r = LOW - K * x - SM * log(m / 91.1876) / 2 / pi - sum(
        (np.array(d) * t for d, t in vec), np.zeros(3)) / 2 / pi
    c = [(MSSM - SM, log(m / 1e4), log(m / 1e3)), *cols]
    a = np.array([z[0] for z in c], float).T / 2 / pi
    n = len(c)
    s = linprog(np.r_[np.zeros(n), 1], np.r_[np.c_[a, -np.ones(3)], np.c_[-a, -np.ones(3)]],
                np.r_[r, -r], bounds=[*((z[1], z[2]) for z in c), (0, None)], method="highs")
    return s.x[-1], s.x[:-1]


def broken(eaten, how):
    """[(db, L)] of the broken vectors: how(type, x) = list of L for one component multiplet."""
    out = []
    for t, n in eaten.items():
        out += [(tuple(-2 * z for z in DB[t]), v) for v in how(t, n)]
    return out


def least(extra, vec, top=7, limit=.5, xs=XS):
    """(copies lowered, combination, miss, x, masses); and the miss with none."""
    names = [t for t, n in extra.items() if n]
    none = min((fit(x, [], vec(x))[0], x) for x in xs)
    for n in range(1, top + 1):
        good = []
        for c in itertools.combinations_with_replacement(names, n):
            use = {t: c.count(t) for t in set(c)}
            if any(use[t] > extra[t] for t in use):
                continue
            best = (9, 0, None)
            for x in xs:
                m = scale(x)
                cols = [(DB[t], 0, k * log(m / FLOOR.get(t, 1e3))) for t, k in use.items()]
                v, s = fit(x, cols, vec(x))
                if v < best[0] - 1e-9:
                    best = (v, x, {t: f"{k} x {m * np.exp(-z / k):.1e}" for (t, k), z in zip(
                        use.items(), s[1:], strict=True)})
            if best[0] <= limit:
                good.append((best[0], use, best[1], best[2]))
        if good:
            good.sort(key=lambda t: t[0])
            return n, len(good), good[0], none
    return None, 0, None, none


if __name__ == "__main__":
    MODELS = {
        "26:1055": ({"Q": 1, "u": 2, "d": 6, "L": 15, "e": 2, "octet": 1},
                    {"octet": 1, "triplet": 1, "L": 1, "e": 3}),
        "26:1059": ({"Q": 2, "u": 4, "d": 9, "L": 13, "e": 3, "triplet": 1},
                    {"octet": 1, "triplet": 1, "L": 1, "e": 3}),
        "25:203": ({"Q": 1, "u": 1, "d": 6, "L": 13, "e": 4, "octet": 2},
                   {"octet": 1, "triplet": 1, "Q": 1, "u": 1, "d": 1, "L": 2, "e": 4}),
        "content 28": ({"d": 9, "L": 8, "e": 7, "sextet": 1, "triplet": 1}, {}),
    }
    for name, (ex, eat) in MODELS.items():
        for ratio in (1, 10):
            print(name, "M_V = M_s /", ratio, "|", least(ex, lambda x, e=eat, q=ratio: broken(
                e, lambda t, n: [log(q)] * n)), flush=True)
