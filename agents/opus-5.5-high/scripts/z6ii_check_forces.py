# ruff: noqa: E501
r"""One-loop forces of content 3 of Z2 x Z6-II with one mass per copy (task z6ii-check).

1/alpha_a(M_Z) = k_a x + [b_SM L_Z + (b_MSSM - b_SM) L_S + sum db L] / 2 pi, L = ln(M_s / mass), x = 1/alpha_st >= 5,
M_s = 5.27e17 GeV sqrt(4 pi / x), k = (2, 2, 10/3), no string thresholds, superpartners at 1-100 TeV. No Standard
Model multiplet is eaten by the breaking (Standard Model a separate factor), so there is no vector term.
`least`: fewest copies below M_s with a miss <= 0.5; `floor` for coloured pairs, 1 TeV for the others.
Second part: masses c M_s v^k with the orders k of the D-flat sets of z6ii_check_higgs.json.
Run: python FILE
"""

import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

DATA = Path(__file__).resolve().parents[1] / "data/z6ii_check_higgs.json"
LOW = np.array([1 / .118, 127.951 * .23122, 127.951 * (1 - .23122)])
SM, MSSM = np.array([-7, -19 / 6, 41 / 6]), np.array([-3, 1, 11.])
K = np.array([2, 2, 10 / 3])
DB = {"Q": (2, 3, 1 / 3), "u": (1, 0, 8 / 3), "d": (1, 0, 2 / 3), "L": (0, 1, 1), "e": (0, 0, 2),
      "X": (2, 3, 25 / 3), "triplet": (0, 2, 0)}
N = {"Q": 2, "u": 3, "d": 11, "L": 9, "e": 7, "X": 1, "triplet": 2}
COLOUR = "QudX"
XS = np.arange(5, 26, .25)


def scale(x):
    return 5.27e17 * sqrt(4 * pi / x)


def target(x):
    return (LOW - K * x) * 2 * pi - SM * log(scale(x) / 91.1876)


def least(counts, floor, limit=.5):
    names, best, every, none = [t for t in counts if counts[t]], (99,), (99., 0), (99., 0)
    k = len(names)
    for x in XS:
        m, r = scale(x), target(x)
        top = np.array([log(m / (floor if t in COLOUR else 1e3)) for t in names])
        n = np.array([counts[t] for t in names])
        a = np.array([MSSM - SM, *[DB[t] for t in names]], float).T
        s0 = (log(m / 1e5), log(m / 1e3))
        for free, old in ((0, none), (1, every)):
            s = linprog(np.r_[np.zeros(k + 1), 1], np.r_[np.c_[a, -np.ones(3)], np.c_[-a, -np.ones(3)]],
                        np.r_[r, -r], bounds=[s0, *((0, free * z) for z in n * top), (0, None)])
            v = (s.x[-1] / 2 / pi, float(x))
            if v < old:
                none, every = (v, every) if not free else (none, v)
        s = milp(np.r_[np.zeros(k + 1), np.ones(k)], integrality=np.r_[np.zeros(k + 1), np.ones(k)],
                 bounds=Bounds(np.r_[s0[0], np.zeros(2 * k)], np.r_[s0[1], n * top, n]),
                 constraints=[LinearConstraint(np.hstack([a, np.zeros((3, k))]), r - limit * 2 * pi,
                                               r + limit * 2 * pi),
                              LinearConstraint(np.hstack([np.zeros((k, 1)), np.eye(k), -np.diag(top)]),
                                               -np.inf, 0)])
        if s.success and round(s.fun) < best[0]:
            j = np.round(s.x[k + 1:]).astype(int)
            best = (round(s.fun), {t: f"{q} x {m * np.exp(-z / q):.0e}" for t, q, z in zip(
                names, j, s.x[1:k + 1], strict=True) if q}, f"superpartners {m * np.exp(-s.x[0]):.0e}",
                f"x {x}")
    return none, every, best


def natural(orders, v, rng, draws=200):
    """Misses with masses c M_s v^k, c in [1/3, 3]; copies without a mass term are free (>= 1 TeV)."""
    out = []
    for _ in range(draws):
        w = (99., 0)
        c = {t: np.exp(rng.uniform(-log(3), log(3), N[t])) for t in N}
        for x in XS[::2]:
            m, r, free = scale(x), target(x), []
            for t in N:
                ks, last = [], 0
                for k, rk in orders[t]:
                    ks += [k] * (rk - last)
                    last = rk
                for i in range(N[t]):
                    if i < len(ks):
                        r = r - np.array(DB[t]) * max(0, -log(c[t][i] * v**ks[i]))
                    else:
                        free.append(DB[t])
            a = np.array([MSSM - SM, *free], float).T
            s = linprog(np.r_[np.zeros(a.shape[1]), 1],
                        np.r_[np.c_[a, -np.ones(3)], np.c_[-a, -np.ones(3)]], np.r_[r, -r],
                        bounds=[(log(m / 1e5), log(m / 1e3)), *[(0, log(m / 1e3))] * len(free),
                                (0, None)])
            w = min(w, (s.x[-1] / 2 / pi, float(x)))
        out.append(w[0])
    return np.round(np.percentile(out, [0, 50, 100]), 2).tolist()


def main():
    w = np.array([2, 3, -3])
    print("weights (2, 3, -3) on k, SM families:", w @ K, {t: round(float(w @ DB[t]), 6) for t in DB})
    cases = {"all pairs": N, "without the triplets": N | {"triplet": 0},
             "without Q and triplets, X kept": N | {"triplet": 0, "Q": 0},
             "without Q, triplets and X": N | {"triplet": 0, "Q": 0, "X": 0},
             "without X": N | {"X": 0}}
    for f in (1e16, 1e3):
        for lab, c in cases.items():
            none, every, best = least(c, f)
            print(f"floor {f:.0e} | {lab}: none lowered {none[0]:.2f}, all free {every[0]:.2f}, "
                  "least copies", *best, flush=True)
    rng = np.random.default_rng(0)
    for i, r in enumerate(json.loads(DATA.read_text())["sets"]):
        for v in (.1, .2, .3):
            print("set", i, "v", v, "miss min/median/max", natural(r["rank by order"], v, rng, 60),
                  flush=True)


if __name__ == "__main__":
    main()
