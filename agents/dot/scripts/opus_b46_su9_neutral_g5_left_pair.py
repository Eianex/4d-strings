"""Exact left numerator for one physical A–C pair, with other legs fixed.

This computes all 60 bivariate coefficients over Q and one exact rank
witness; it does not calculate the physical right tensor or the amplitude.
"""

import argparse
from fractions import Fraction as F
from itertools import combinations
from json import dumps
from pathlib import Path
from time import perf_counter

import numpy as np
from flint import acb, arb, ctx, fmpq, fmpq_mat, fmpq_poly
from opus_b46_su9_neutral_g5_algebraic import Mod, run
from opus_b46_su9_neutral_g5_cauchy_boundary_ball import certify
from opus_b46_su9_neutral_g5_cauchy_table import table
from opus_b46_su9_neutral_g5_left_residues import BALANCED, ORDINARY, PRIME, unfold


class Rational:
    @staticmethod
    def c(z):
        if isinstance(z, fmpq):
            return z
        y = F(z)
        return fmpq(y.numerator, y.denominator)

    add = staticmethod(lambda x, y: x + y)
    mul = staticmethod(lambda x, y: x * y)
    div = staticmethod(lambda x, y: x / y)
    neg = staticmethod(lambda x: -x)
    det = staticmethod(lambda x: fmpq_mat(x).det() if x else fmpq(1))


b = tuple(F(2 * j - 11, 20) for j in range(12))
q = tuple(map(unfold, BALANCED))
X = tuple(map(unfold, ORDINARY))
fld = Rational()
bb = tuple(map(fld.c, b))


def left(a, c):
    """Common factors depending only on the fixed positions are omitted."""
    zs = (c, a, F(29, 20), F(19, 10), F(-13, 10), F(-8, 5))
    raw = run(b, zs, q, X, fld, physical=True, quiet=True)
    a, c = fld.c(a), fld.c(c)
    for bj in bb:
        raw *= a - bj
    for bj in bb[2:]:
        raw *= c - bj
    return raw * (a - c)


def ip(x, y):
    # Newton divided differences in-place then conversion to monomials.
    a = list(y)
    for k in range(1, len(a)):
        for j in range(len(x) - 1, k - 1, -1):
            a[j] = (a[j] - a[j - 1]) / (x[j] - x[j - k])
    p = fmpq_poly([a[-1]])
    for z, c in zip(x[-2::-1], a[-2::-1], strict=True):
        p = p * fmpq_poly([-z, 1]) + c
    return p


def coefficients():
    a = tuple(F(i, 5) for i in range(4, 10))
    c = tuple(-F(i, 20) for i in range(12, 22))
    ac = tuple(map(fld.c, a))
    cc = tuple(map(fld.c, c))
    start = perf_counter()
    ell = []
    for row in a:
        ell.append(ip(cc, [left(row, x) for x in c]))
        print(row, "interpolated", perf_counter() - start, flush=True)
    coef = [ip(ac, [p[j] for p in ell]) for j in range(10)]
    for aa, cc in ((F(17, 19), -F(21, 19)), (F(23, 18), -F(19, 25)), (F(1), -F(11, 10))):
        expected = sum(P(fld.c(aa)) * fld.c(cc) ** j for j, P in enumerate(coef))
        assert left(aa, cc) == expected
    return [[v[i] for v in coef] for i in range(6)]


def rank_witness(C):
    M = fmpq_mat(C)
    field = Mod(PRIME)
    reduced = [[field.c(F(int(v.numerator), int(v.denominator))) for v in row] for row in C]
    for cols in combinations(range(10), 6):
        w = field.det([[row[j] for j in cols] for row in reduced])
        if w:
            assert M.rank() == 6
            return cols, w
    raise AssertionError("no modular minor")


def demo():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--coefficients-out", type=Path)
    parser.add_argument(
        "--certify-constant",
        action="store_true",
        help="Arb pairing with a constant right test polynomial",
    )
    opt = parser.parse_args()
    C = coefficients()
    print("verified exact left numerator coefficients, rank 6", rank_witness(C), flush=True)
    if opt.coefficients_out:
        opt.coefficients_out.write_text(dumps([[str(v) for v in row] for row in C]) + chr(10))
    L = np.array([[float(F(int(v.numerator), int(v.denominator))) for v in row] for row in C])
    branch = list(map(float, b))
    previous = None
    for grid in ((20, 6, 64), (28, 8, 96), (32, 12, 120)):
        T, *_ = table(branch, *grid)
        V = np.einsum("mn,mnpq->pq", L, T)
        print(
            grid,
            "partial functional",
            complex(V[0, 0]),
            complex(V[2, 4]),
            complex(V[4, 8]),
            flush=True,
        )
        if previous is not None:
            err = np.linalg.norm(V - previous) / np.linalg.norm(V)
            assert err < 1e-8
        previous = V
    assert abs(V[0, 0] + 529.8719886415) < 1e-6
    if opt.certify_constant:
        ctx.prec, ctx.cap = 168, 72
        val = acb(0)
        for i, row in enumerate(C):
            part, _, _ = certify(b, (i, 0, 0, 0), c_poly=row, count=48, K=60, nquad=84)
            val += part
        print("Arb pairing with constant right test polynomial", val, flush=True)
        assert val.real < 0 and val.imag.contains(0) and val.real.rad() < arb("1e-3")


if __name__ == "__main__":
    demo()
