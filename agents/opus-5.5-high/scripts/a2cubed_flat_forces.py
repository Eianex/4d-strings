# ruff: noqa: E501
"""One-loop couplings with masses M_s eps^k, one order k per copy (a2cubed-flat).

Data and formulas of e6_dot_three_forces.py: 1/alpha_i(M_s) = k_i / alpha_st, k = (2, 2, 10/3),
M_s = 5.27e17 GeV sqrt(4 pi alpha_st), minimal supersymmetric content plus the pairs, superpartners at one scale
between 1 and 10 TeV, no string thresholds. Miss = largest |difference| of 1/alpha. Pairs that no order gives
a mass sit at the scale of the superpartners.
"""

import itertools
from collections import Counter
from math import log, pi

import e6_dot_three_forces as f3
import numpy as np
from scipy.optimize import linear_sum_assignment, linprog

K = np.array([2, 2, 10 / 3])
DB = {"d": (1, 0, 2 / 3), "L": (0, 1, 1), "e": (0, 0, 2), "S": (5, 0, 8 / 3), "T": (0, 2, 0)}
SUSY = np.array([float(sum(d[i] for d in f3.SPART.values())) for i in range(3)])
XS = np.arange(1, 18, 0.1)
TEV = np.array([1e3, 2e3, 3e3, 5e3, 1e4])


def exponents(order):
    """Exponents of the singular values of a matrix with entries eps^order (0: absent) and generic
    coefficients: differences of the least weights of matchings of size 1, 2, ..."""
    a = np.array(order, float)
    a[a == 0] = np.inf
    n, m = a.shape
    big, w = 1e5, [0.0]
    for r in range(1, min(n, m) + 1):
        # dummies: n - r rows and m - r columns stay free
        c = np.full((n + m - r, m + n - r), big)
        c[:n, :m] = np.where(np.isfinite(a), a, big)
        c[:n, m:] = 0
        c[n:, :m] = 0
        i, j = linear_sum_assignment(c)
        t = c[i, j].sum()
        if t >= big / 2:
            break
        w.append(t)
    e = np.diff(w).round().astype(int).tolist()
    return e + [None] * (min(n, m) - len(e))


def need(x, susy):
    """(M_s, what the pairs must supply: sum of db ln(M_s / M) / 2 pi)."""
    m = f3.ms(x)
    r = f3.INV - f3.SM * log(m / f3.MZ) / 2 / pi - SUSY * log(m / susy) / 2 / pi
    return m, r - K * x


NEED = [(x, t, *need(x, t)) for x in XS for t in TEV]


def miss(ks, grid=None):
    """Least miss over eps, 1/alpha_st and the superpartner scale: (miss, eps, x, susy)."""
    grid = np.exp(np.linspace(log(0.01), log(0.7), 60)) if grid is None else np.array(grid)
    left, top = residual([(n, z) for n, k in ks.items() for z in k], grid)
    d = np.abs(left).max(2)
    i, j = np.unravel_index(d.argmin(), d.shape)
    return float(d[i, j]), float(grid[i]), float(NEED[j][0]), float(NEED[j][1])


def residual(copies, grid):
    """What is left to supply, [eps, (x, susy), 3], and ln(M_s / susy)."""
    top = np.array([log(m / t) for _, t, m, _ in NEED])
    out = np.repeat(np.array([r for *_, r in NEED])[None], len(grid), 0)
    for (n, z), c in Counter(copies).items():
        u = np.inf if z is None else z * np.log(1 / np.array(grid))[:, None]
        out -= c * np.minimum(u, top)[..., None] * np.array(DB[n]) / 2 / pi
    return out, top


def tuned(ks, eps_grid, limit=0.5, most=4, floor=None):
    """Least number of single copies whose mass is free (between the superpartner scale, or `floor` GeV for
    coloured pairs, and M_s) with miss <= limit; the other copies keep M_s eps^k. Returns (n, copies, miss, ...)."""
    copies = [(n, z) for n, k in ks.items() for z in k]
    kinds = sorted(set(copies), key=str)
    best = None
    for n in range(most + 1):
        for c in itertools.combinations_with_replacement(kinds, n):
            if any(c.count(q) > copies.count(q) for q in set(c)):
                continue
            left = list(copies)
            for q in c:
                left.remove(q)
            r = fit(left, [q[0] for q in c], eps_grid, floor)
            if best is None or r[0] < best[2][0]:
                best = n, c, r
        if best[2][0] <= limit:
            return best
    return best


def fit(left, free, eps_grid, floor):
    """Least miss with the copies `left` fixed and the pairs `free` at free masses."""
    rest, top = residual(left, eps_grid)
    if not free:
        d = np.abs(rest).max(2)
        i, j = np.unravel_index(d.argmin(), d.shape)
        return float(d[i, j]), float(eps_grid[i]), float(NEED[j][0]), float(NEED[j][1]), []
    a = np.array([DB[n] for n in free], float).T
    low = np.maximum(-rest, 0).max(2)
    low = np.maximum(low, (rest - a.sum(1) * top[:, None] / 2 / pi).max(2))
    best = (9e9,)
    for q in np.argsort(low, axis=None):
        i, j = np.unravel_index(q, low.shape)
        if low[i, j] >= best[0] - 1e-3:
            break
        x, t, m, _ = NEED[j]
        hi = [(log(m / floor) if floor and n in "dS" else top[j]) / 2 / pi for n in free]
        r = linprog(
            np.eye(len(free) + 1)[-1],
            np.block([[a, -np.ones((3, 1))], [-a, -np.ones((3, 1))]]),
            np.concatenate([rest[i, j], -rest[i, j]]),
            bounds=[*((0, h) for h in hi), (0, None)],
        )
        if r.x[-1] < best[0]:
            mass = [float(m * np.exp(-2 * pi * u)) for u in r.x[:-1]]
            best = float(r.x[-1]), float(eps_grid[i]), float(x), float(t), mass
    return best


if __name__ == "__main__":
    z = {n: [] for n in DB}
    print("nothing extra", miss(z, [0.1]))
    for x in (5, 8, 10, 12, 14):
        print(x, need(float(x), 2e3))
