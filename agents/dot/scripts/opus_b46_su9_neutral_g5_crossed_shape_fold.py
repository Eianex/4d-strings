"""Sixfold cancellation of the internal Cauchy pole in the complete X/Y jet."""

from itertools import permutations

import sympy as sp
from opus_b46_su9_neutral_g5_crossed_shape_basis import BASE, A, C, X, Y

EVEN = ((2, 4, 0, 2, 0, 4), (0, 0, -2, 0, 0, 0))
ODD = ((1, 2, -2, 1, 0, 0), (2, 4, 3, 2, 6, 2))
NORM = ((2, 1), (0, -2))


def fold():
    b0, b1 = sp.symbols("b0 b1")
    bs = (b0, b1, -b0 - b1)
    D = sum((bs[i] - bs[j]) ** 2 for i, j in ((0, 1), (0, 2), (1, 2))) / 2
    Q = sp.prod(bs)
    V = (bs[1] - bs[0]) * (bs[2] - bs[0]) * (bs[1] - bs[2])
    Pe = D * C + sp.Rational(9, 2) * Q
    for k, fam in enumerate(BASE):
        for j, U in enumerate(fam):
            even = odd = 0
            for order in permutations(range(3)):
                u, v, w = [bs[i] for i in order]
                sign = (-1) ** sum(order[i] > order[j] for i, j in ((0, 1), (0, 2), (1, 2)))
                poly = ((C - (Y if k == 0 else 0)) * U).subs(
                    {X: v - u, Y: w - u, A: A - u, C: C - u}, simultaneous=True
                )
                even += poly
                odd += sign * poly
            assert sp.expand(even - (A - C) * EVEN[k][j] * Pe) == 0
            assert sp.expand(odd - (A - C) * ODD[k][j] * V) == 0
        print("XY", k, "even", EVEN[k], "odd", ODD[k], "norm", NORM[k])
    assert sp.Matrix([EVEN[0], ODD[0]]).rank() == sp.Matrix([EVEN[1], ODD[1]]).rank() == 2
    assert (
        (EVEN[0][5] - EVEN[0][4] + EVEN[0][3] - EVEN[0][2]) / 3,
        (ODD[0][5] - ODD[0][4] + ODD[0][3] - ODD[0][2]) / 3,
    ) == NORM[0]
    assert (-EVEN[1][4] / 3, -ODD[1][4] / 3) == NORM[1]


if __name__ == "__main__":
    fold()
