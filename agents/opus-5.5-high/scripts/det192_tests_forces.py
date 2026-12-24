"""One-loop forces with one mass per copy (not per type), for the det-192 models and content 28.

1/alpha_a(M_Z) = k_a x + [b_SM L_Z + (b_MSSM - b_SM) L_S + sum_copies db L_j + sum_V db_V L_V] / 2
pi,
L = ln(M_s / mass), x = 1/alpha_st, M_s = 5.27e17 GeV sqrt(4 pi / x), k = (2, 2, 10/3). A broken
generator multiplet enters as a massive vector multiplet, db_V = -2 T, at its mass M_V: above it the
two level-1 halves run with all their matter, and k_a x = (1 + 1) x is their sum.
Free: x >= 5, one superpartner mass 1-10 TeV, the masses of the lowered copies (coloured triplets
and
(3, 2) >= 1e16 GeV, the rest >= 1 TeV). Copies not lowered sit at M_s. Data: 3 couplings - x = 2.
`least` gives the smallest number of lowered copies with a miss <= 0.5 in 1/alpha.
"""

from math import log, pi, sqrt

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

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


def least(extra, vec, limit=.5, xs=XS):
    """(copies, {type: (copies, geometric mean of the masses)}, x) and (miss with all free, x),
    (miss with none,
        x). Integer program: a type with n lowered copies adds up to n ln(M_s / floor)."""
    names, best = [t for t, n in extra.items() if n], (99, None, None)
    none, every = (99, 0), (99, 0)
    for x in xs:
        m, v = scale(x), vec(x)
        top = {t: log(m / FLOOR.get(t, 1e3)) for t in names}
        none = min(none, (float(fit(x, [], v)[0]), float(x)))
        every = min(every, (float(fit(x, [(DB[t], 0, extra[t] * top[t]) for t in names], v)[0]),
                            float(x)))
        if every[0] > limit:
            continue
        r = LOW - K * x - SM * log(m / 91.1876) / 2 / pi - sum(
            (np.array(d) * t for d, t in v), np.zeros(3)) / 2 / pi
        k = len(names)
        a = np.array([MSSM - SM, *[DB[t] for t in names]], float).T / 2 / pi
        a = np.hstack([a, np.zeros((3, k))])
        link = np.hstack([np.zeros((k, 1)), np.eye(k), -np.diag([top[t] for t in names])])
        s = milp(np.r_[np.zeros(k + 1), np.ones(k)], integrality=np.r_[np.zeros(k + 1), np.ones(k)],
                 bounds=Bounds(np.r_[log(m / 1e4), np.zeros(2 * k)], np.r_[
                     log(m / 1e3), [extra[t] * top[t] for t in names], [extra[t] for t in names]]),
                 constraints=[LinearConstraint(a, r - limit, r + limit),
                              LinearConstraint(link, -np.inf, 0)])
        if s.success and round(s.fun) < best[0]:
            n = np.round(s.x[k + 1:]).astype(int)
            best = (round(s.fun), {t: f"{j} x {m * np.exp(-z / j):.0e}" for t, j, z in zip(
                names, n, s.x[1:k + 1], strict=True) if j}, float(x))
    return best, every, none


def natural(rec):
    """Least miss (over x and the superpartner scale) with the masses of a record of
    det192_tests_rank.py; the lightest L pair is taken as the Higgs pair."""
    best = (99, 0)
    for x in XS:
        m = scale(x)

        def ell(z, m=m, x=x):
            return min(max(log(m / max(string_mass(z, x), 1e3)), -1.5), log(m / 1e3))
        v = [(DB[t], ell(z)) for t, zs in rec["masses"].items() for z in (
            zs[:-1] if t == "L" else zs)]
        v += [(tuple(-2 * y for y in DB[t]), ell(z)) for t,
            zs in rec["vectors"].items() for z in zs]
        best = min(best, (float(fit(x, [], v)[0]), float(x)))
    return best


if __name__ == "__main__":
    import json
    import sys
    from collections import defaultdict
    recs = defaultdict(list)
    for path in sys.argv[1:]:
        for r in map(json.loads, open(path)):
            if "masses" in r:
                recs[r["row"], r["model"]].append(r)
    for name, rs in recs.items():
        ex = {t: n - (t == "L") for t, n in rs[0]["pairs"].items()}
        for lab, how in (("M_V = M_s", lambda z, x: 0.), ("M_V = M_s/10", lambda z, x: log(10)),
                         ("M_V of the vacuum", lambda z, x: log(scale(x) / string_mass(z, x)))):
            def vec(x, how=how, r=rs[0]):
                return [(tuple(-2 * y for y in DB[t]), how(z, x)) for t, zs in r["vectors"].items()
                        for z in zs]
            b, e, n = least(ex, vec)
            print(*name, f"| {lab}: none lowered {n[0]:.2f}; least copies", *b, "| all free",
                  f"{e[0]:.2f}", flush=True)
        print("   masses of the vacuum, order", rs[0]["order"], ": miss", sorted(
            round(natural(r)[0], 1) for r in rs), flush=True)
    b, e, n = least({"d": 9, "L": 8, "e": 7, "sextet": 1, "triplet": 1}, lambda x: [])
    print("content 28 | none lowered", round(n[0], 2), "least copies", *b, "| all free",
        round(e[0], 2))
