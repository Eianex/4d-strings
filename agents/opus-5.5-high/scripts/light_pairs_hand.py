# ruff: noqa: E501
"""Which light vector-like sets an exact order-3 symmetry that forbids mu admits, and their one-loop forces (task light-pairs, R7420-R7422).

No model is used. `check`: all ten flux conditions of g on the SU(5) weights (one universal axion at levels 2, 2, 10/3), solved over Z3 for the phases of
three equal families, H_u, H_d and the light pairs, against the closed rule. `forces`: least miss with everything else at the string scale.
Run: python FILE check | forces
"""

import itertools
import sys
from math import log, pi, sqrt

import numpy as np

E5 = np.eye(5, dtype=int)
COL, WEAK = range(3), (3, 4)
W = {"Q": [E5[a] + E5[b] for a in COL for b in WEAK], "u": [E5[a] + E5[b] for a, b in ((0, 1), (0, 2), (1, 2))], "e": [E5[3] + E5[4]],
     "d": [-E5[a] for a in COL], "L": [-E5[b] for b in WEAK], "H": [E5[b] for b in WEAK],
     "8": [E5[a] - E5[b] for a in COL for b in COL if a != b], "W": [E5[3] - E5[4], E5[4] - E5[3]]}  # zero weights do not contribute
B = [E5[i] - E5[4] for i in range(4)]
INV = {t: np.array([sum((r @ m) * (r @ n) for r in v) for m, n in itertools.combinations_with_replacement(B, 2)]) for t, v in W.items()}
AX = np.array([2 * (m @ n) for m, n in itertools.combinations_with_replacement(B, 2)])
SIGN = {"L": 1, "e": 1, "W": 1, "8": -1, "d": -1, "Q": -1, "u": 0}
XS = {"Q": 1, "u": 1, "e": 1, "W": -1, "8": -1, "d": 0, "L": 0}
KEYS = ("L", "d", "e", "Q", "u", "W", "8")
TOP = (3, 3, 3, 2, 2, 1, 1)


def rule(n, r):
    return (1 + sum(SIGN[k] * v for k, v in zip(KEYS, n, strict=True))) % 3 == 0 and sum(XS[k] * v for k, v in zip(KEYS, n, strict=True)) % 3 == r


def exact(n, w):
    """Solutions (a, b, l) with mu forbidden. Thirds; the gaugino phase t solves 2t = w: t = 2w. All light pairs have the phase sum of the Higgs pair for w = 0, 0 for w = 1."""
    t, out = 2 * w % 3, []
    for a, b, l in itertools.product(range(3), repeat=3):  # noqa: E741
        h = (a + b) % 3
        if h == w or (w and h):
            continue
        s = h
        fam = {"Q": 0, "u": w - a, "d": w - b, "L": l, "e": w - b - l}
        x = sum(3 * (v - t) * INV[k] for k, v in fam.items()) + (a - t) * INV["H"] + (b - t) * INV["L"] + t * (INV["8"] + INV["W"])
        for k, v in zip(KEYS, n, strict=True):
            x = x + v * (((s + 0) * 2 - t) if k in "W8" else (s - 2 * t)) * INV[k]  # adjoint: 2x = s, x = 2s
        if any(not ((x - c * AX) % 3).any() for c in range(3)):
            f = lambda *z, w=w: sum(z) % 3 == w  # noqa: E731
            u, d, e = -a + w, -b + w, w - b - l
            ops = {"udd": f(u, d, d), "QLd": f(l, d), "LLe": f(l, l, e), "LHu": f(l, a), "QQQL": f(l), "uude": f(u, u, d, e), "LLHuHu": f(l, l, a, a)}
            out.append(((a, b, l), " ".join(k for k, v in ops.items() if v)))
    return out


def sets():
    return [n for n in itertools.product(*(range(t + 1) for t in TOP)) if sum(n) <= 6]


def label(n):
    return "+".join(f"{v if v > 1 else ''}{k}" for k, v in zip(KEYS, n, strict=True) if v) or "none"


def check():
    bad, cnt = 0, {}
    for n in sets():
        for w in (0, 1):
            sol, r = exact(n, w), rule(n, w)
            bad += bool(sol) != r
            cnt[w] = cnt.get(w, 0) + r
            if (r or sol) and sum(n) <= 2:
                print("ordinary" if not w else "R       ", label(n), "rule", r, "(H_u, H_d, L), allowed operators:", sol)
    print("sets", len(sets()), "admitted (ordinary, R)", cnt, "disagreements with the rule", bad)


DB = {"L": (0, 1, 1), "d": (1, 0, 2 / 3), "e": (0, 0, 2), "Q": (2, 3, 1 / 3), "u": (1, 0, 8 / 3), "W": (0, 2, 0), "8": (3, 0, 0)}
MZ, OBS = 91.19, np.array([1 / 0.118, 127.95 * 0.2312, 127.95 * 0.7688])
SM, SU, K = np.array([-7, -19 / 6, 41 / 6]), np.array([-3, 1, 11.0]), np.array([2, 2, 10 / 3])


def miss(n, ms):
    """(least max |miss|, 1/alpha_st) with 1/alpha_st >= 1; M_st = 5.27e17 g_st GeV."""
    b = SU + sum(v * np.array(DB[k]) for k, v in zip(KEYS, n, strict=True))
    best = (99, 0)
    for x in np.arange(1, 30, 0.05):
        m = 5.27e17 * sqrt(4 * pi / x)
        at = OBS - SM * log(ms / MZ) / 2 / pi - b * log(m / ms) / 2 / pi
        best = min(best, (float(np.abs(at - K * x).max()), float(x)))
    return best


def forces():
    grid = 10 ** np.arange(3, 10.51, 0.5)
    res = {n: [miss(n, m) for m in grid] for n in sets()}
    ok = {n: [m for m, z in zip(grid, r, strict=True) if z[0] <= 0.5] for n, r in res.items()}
    for w, name in ((0, "ordinary"), (1, "R")):
        adm = [n for n in res if rule(n, w)]
        good = [n for n in adm if ok[n]]
        print(f"{name}: admitted {len(adm)}, forces within 0.5 for some m_S: {len(good)}")
        for n in sorted(good, key=lambda n: (sum(n), min(z[0] for z in res[n]))):
            i = min(range(len(grid)), key=lambda i: res[n][i][0])
            print(f"   {label(n):22s} m_S {min(ok[n]):.0e} to {max(ok[n]):.0e} GeV; best {res[n][i][0]:.2f} at {grid[i]:.0e}, 1/alpha_st {res[n][i][1]:.1f}")
        for n in sorted(adm, key=sum)[:12]:
            if sum(n) <= 2:
                print(f"   small set {label(n):8s}", "miss at 1e3, 1e4, 1e6, 1e8, 1e10:", [round(res[n][i][0], 2) for i in (0, 2, 6, 10, 14)])
    print("all sets:", len(res), "forces pass", sum(map(bool, ok.values())))


if __name__ == "__main__":
    {"check": check, "forces": forces}[sys.argv[1]]()
