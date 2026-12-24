"""Integration-by-parts reduction of the R474 coefficient a to an absolutely convergent integral."""

from itertools import combinations

import sympy as sp


def algebra():
    u, v, z, e = sp.symbols("u v z e")
    r = (1 - u) * (1 - z * u)
    s = 1 - u - v + z * u * v
    x = 1 / u
    y = 1 / v
    assert sp.cancel(r * (x / (x - z) - x / (y * (x - 1))) - s) == 0
    q = u * r
    dlog = (
        -sp.Rational(5, 6) / u
        + sp.Rational(5, 6) / (1 - u)
        + (sp.Rational(2, 3) + e) * z / (1 - z * u)
    )
    # Weight is u^(-5/6) (1-u)^(-5/6) (1-zu)^(-2/3-e).
    dr = sp.cancel(sp.diff(q, u) + dlog * q)
    replacement = (sp.Rational(1, 2) - e - ((z + 2) / 6 - e) * u) / (sp.Rational(2, 3) - e)
    assert sp.cancel(dr - (sp.Rational(2, 3) - e) * (r - replacement)) == 0
    assert sp.cancel(replacement.subs(e, 0) - (sp.Rational(3, 4) - (z + 2) * u / 4)) == 0
    return replacement


def margins():
    # Order: 8, 10, 31, 51, 54, 65. In units 1/6.
    left = (
        sp.Matrix(
            [
                [12, 0, -4, -5, 1, -4],
                [0, 12, 2, -5, -5, -4],
                [-4, 2, 12, 2, -10, -2],
                [-5, -5, 2, 12, 0, -4],
                [1, -5, -10, 0, 12, 2],
                [-4, -4, -2, -4, 2, 12],
            ]
        )
        / 6
    )
    assert left * sp.ones(6, 1) == sp.zeros(6, 1)
    results = []
    for k in (2, 3):
        for cut in combinations(range(6), k):
            if k == 3 and 0 not in cut:
                continue

            def d(i, j, cut=cut):
                return int(i in cut and j in cut)

            # Inverse coordinate of a point with 8=1,10=infinity,31=0;
            # exact divisor orders of differences, no numeric sample.
            def up(i):
                return d(0, 2) + d(i, 1) - d(i, 2) - d(0, 1)

            def om(i):
                return d(i, 0) + d(2, 1) - d(i, 2) - d(0, 1)

            u, v, zi = up(4), up(3), up(5)
            z = -zi
            onez = om(5) - zi
            onezu = d(4, 5) + d(1, 2) - d(4, 2) - d(5, 1)
            r = om(4) + onezu
            # Bound order of S and replacement using two algebraically
            # equivalent forms; if leading terms cancel it only improves.
            s = max(min(0, u, v, z + u + v), min(om(4) + om(3), onez + u + v))
            eff = max(min(0, u, u + z), min(om(4), u + onez))
            b = 2 * (len(cut) - 1) + 2 * sum(left[i, j] for i, j in combinations(cut, 2))
            old = b - r + s
            new = b - 2 * r + s + eff
            results.append((old - sp.Rational(2, 5) * onezu, new, new - sp.Rational(2, 5) * onezu))
    assert len(results) == 25
    minima = tuple(map(min, zip(*results, strict=True)))
    assert minima == (sp.Rational(1, 15), sp.Rational(1, 3), sp.Rational(4, 15))
    return minima


if __name__ == "__main__":
    print("replacement:", algebra())
    print("minimum margins (old at epsilon 1/5, new at 0 and 1/5):", margins())
