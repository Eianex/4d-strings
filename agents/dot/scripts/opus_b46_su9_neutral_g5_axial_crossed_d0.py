"""Exact nested Laurent witness for the missing crossed Cauchy anchors."""

from fractions import Fraction as F
from itertools import combinations

import sympy as sp
from opus_b46_su9_neutral_g5_angular_jet import LROOTS, OROOTS, context, run
from opus_b46_su9_neutral_g5_left_triple import Laurent
from opus_b46_su9_neutral_g5_right_triple import POINT

T = {0, 2, 5}
P = 1009
GRID = ((19, 5), (21, 5), (19, 7), (23, 11))
info, L, *_ = context()
f, o = (info[k] for k in ("branch_indices", "ordinary_indices"))


def red(v):
    q = F(v)
    return q.numerator * pow(q.denominator, -1, P) % P


for k, J in enumerate(((3, 17), (7, 16))):
    S = T | set(J)
    A, C = (16, 7) if k == 0 else (17, 3)
    U = S | {A, C}
    d1 = int(F(1, 2) - len(S) - sum(F(L[i, j]) for i, j in combinations(sorted(S), 2)))
    d2 = int(F(3, 2) - len(U) - sum(F(L[i, j]) for i, j in combinations(sorted(U), 2)))
    assert d1 == -9
    vals = []
    rows = []
    for a, c in GRID:
        xyz = [p - POINT[0] if i in S else p for i, p in enumerate(POINT)]
        xyz[A], xyz[C] = a, c

        def seq(m, S, U, xyz, d1, d2):
            fld = Laurent(P, 36)
            z = [fld.monomial(v, m * int(i in S) + int(i in U)) for i, v in enumerate(xyz)]
            v, u, prec = run(
                [z[i] for i in f],
                [z[i] for i in o],
                LROOTS,
                OROOTS,
                fld,
                physical=True,
                quiet=True,
                direct_walsh=True,
            )
            assert v >= m * d1 + d2

            def coefficient(power):
                assert power < prec
                return int(u[power - v]) if u and power >= v else 0

            return coefficient

        z3, z4 = (seq(m, S, U, xyz, d1, d2) for m in (3, 4))
        base = z3(3 * d1 + d2)
        assert base == z4(4 * d1 + d2)
        jet = z3(3 * (d1 + 1) + d2) - z4(4 * d1 + d2 + 3)
        ld = -sum(F(L[i, j]) * xyz[i] / xyz[j] for i in S for j in (A, C))
        n = (jet + red(ld) * base) % P
        norm = 1
        for j in (A, C):
            e = F(1, 2) + sum(F(L[i, j]) for i in S)
            assert e.denominator == 1
            norm = norm * pow(xyz[j], int(e), P) % P
        e = 1 + F(L[A, C])
        assert e.denominator == 1
        norm = norm * pow(xyz[min(A, C)] - xyz[max(A, C)], int(e), P) % P
        rows.append((1, a * pow(c, -1, P) % P, c * pow(a, -1, P) % P))
        vals.append(n * norm % P)
    ans = [int(u) % P for u in sp.Matrix(rows[:3]).inv_mod(P) * sp.Matrix(vals[:3])]
    assert sum(a * b for a, b in zip(ans, rows[-1], strict=True)) % P == vals[-1]
    print(k, "d2", d2, "coeff", ans, "Cauchy constant", sum(ans) % P, flush=True)
