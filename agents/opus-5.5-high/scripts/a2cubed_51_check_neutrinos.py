# ruff: noqa: E501
"""Content 51, 39 vevs: right-handed neutrinos. X(N) = 2 is needed for L H_u N; N N is then forbidden (X = 1).

Run: python FILE KMASS KYUKAWA (<= 8). Orders of N N' (X = 2 with X = 1), of L H_u N with the light L and H_u, effective ones.
"""

import itertools
import sys
from collections import Counter

import a2cubed_51_check_light as li
import a2cubed_51_check_rules as ru
import mpmath as mp
import numpy as np


def main(km=6, ky=8):
    mp.mp.dps = 150
    c, comps, x, _ = li.setup(0)
    f = ru.Finder(c, comps, 3 if max(km, ky) <= 6 else 4)
    a = [(k, i) for k, i in c.neutral.items() if x[k] == 1]
    b = [(k, i) for k, i in c.neutral.items() if x[k] == 2]
    print("neutral components with X = 1:", len(a), " X = 2:", len(b), " difference", len(b) - len(a))
    rng = np.random.default_rng(5)
    t = {}
    for (i, p), (j, q) in itertools.product(enumerate(a), enumerate(b)):
        for n in range(1, km + 1):
            r = f.terms((p[1], q[1]), n)
            if r:
                t.setdefault((i, j), {})[n] = r
    co = li.coefficients(t, rng)
    print("mass entries by lowest order", dict(sorted(Counter(min(y) for y in t.values()).items())))
    lo = li.Light(c, comps, x, 6)
    lc = lo.draw(rng)
    y = {}
    hu = c.comp((172, 0), 0, 0, -1)
    for (i, (k, p)), (j, q) in itertools.product(enumerate(lo.lg["H L"][1]), enumerate(b)):
        if x[k] != 2:
            continue
        up = c.comp(k, 0, 0, 1)
        for n in range(ky + 1):
            r = f.terms((up, hu, q[1]), n)
            if r:
                y.setdefault((i, j), {})[n] = r
        del p
    print("L H172 N lowest orders:", {(lo.lg["H L"][1][i][0][0], b[j][0]): min(z) for (i, j), z in y.items()})
    yc = li.coefficients(y, rng)
    got = []
    for v in (mp.mpf("1e-4"), mp.mpf("2e-4")):
        m = li.mat(co, (len(a), len(b)), v)
        s = li.svals(m.T)
        rk = sum(z > mp.mpf(10) ** -120 for z in s)
        n, _ = li.nulls(m, len(b) - rk)
        lt, _ = lo.light(lc, v)
        d = lt["L"].T * li.mat(yc, (14, len(b)), v) * n
        got.append((s, li.svals(d) if d.cols <= 3 else li.svals(d.T), rk))
    print("rank of the singlet mass matrix", [g[2] for g in got], "orders", li.slope(got[0][0], got[1][0]))
    print("Dirac Yukawas of the 3 light L with all massless N: effective orders", li.slope(got[0][1], got[1][1]))
    # every X-charged pair or triple really has no term: direct look at low order, all 131 neutral components
    bad = 0
    for (k, i), (m, j) in itertools.combinations_with_replacement(c.neutral.items(), 2):
        if (x[k] + x[m]) % 3:
            bad += any(f.terms((i, j), n, True) for n in range(1, 5))
    print("X-violating singlet mass terms up to order 4:", bad)


if __name__ == "__main__":
    main(*map(int, sys.argv[1:]))
