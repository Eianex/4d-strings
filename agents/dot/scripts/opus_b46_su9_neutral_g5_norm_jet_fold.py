"""Exact sixfold projection of the two crossed marginal norm-jet directions."""

from itertools import combinations, permutations

import sympy as sp


def check():
    t, c, kappa = sp.symbols("t c kappa", real=True)
    b = (sp.S.Zero, sp.S.One, t)
    V = t * (1 - t)
    o = (1 + t) / 3
    D = 1 - t + t * t
    Q = sp.prod(z - o for z in b)
    pe = D * (c - o) + sp.Rational(9, 2) * Q
    for case, expected in (("X", (2 * pe, V)), ("Y", (0, -2 * V))):
        even, odd = 0, 0
        for i, j, k in permutations(range(3)):
            sign = (-1) ** sum(h > other for h, other in combinations((i, j, k), 2))
            v = (b[j] - b[i]) * (c - b[k]) if case == "X" else (b[k] - b[j]) * (c - b[i])
            v *= kappa - b[i]
            even += v
            odd += sign * v
        assert sp.expand(even - expected[0]) == sp.expand(odd - expected[1]) == 0
        assert not even.expand().has(kappa) and not odd.expand().has(kappa)
        print(
            case, "even", even.factor() if hasattr(even, "factor") else even, "odd", sp.factor(odd)
        )
    # Centroid replacement in the six-dimensional U bases.
    from opus_b46_su9_neutral_g5_crossed_shape_basis import BASE, A, C, X, Y

    assert (
        sp.expand(
            (A - C) * X * (X + Y) / 3 - (BASE[0][5] - BASE[0][4] + BASE[0][3] - BASE[0][2]) / 3
        )
        == 0
    )
    assert sp.expand((A - C) * (Y - X) * (X + Y) / 3 + BASE[1][4] / 3) == 0


if __name__ == "__main__":
    check()
