"""Full equal-flavour permutations and reflection on the W18 branch moduli."""

from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import prod

from flint import ctx
from opus_b46_su9_neutral_g5_algebraic import integral_frame
from opus_b46_su9_neutral_g5_branch_cutoff import brackets
from opus_b46_su9_neutral_g5_branch_reflection import left
from opus_b46_su9_neutral_g5_cauchy_ball import as_ball
from opus_b46_su9_neutral_g5_fibre_fixture import branches
from opus_b46_su9_neutral_g5_four_leg_pair import LROOTS, OROOTS

GROUPS = (tuple(range(4)), tuple(range(4, 8)), tuple(range(8, 12)))


def gauge(B):
    p, q, r = B[0], B[1], B[11]
    return tuple(
        brackets(z, p) * brackets(q, r) / (brackets(z, r) * brackets(q, p)) for z in B[2:11]
    )


def orbit(B):
    """Generically 27648 different normalized tuples, including the reflection."""
    mirror = tuple((-x.conjugate(), y.conjugate()) for x, y in B[::-1])
    perms = tuple(product(*(tuple(permutations(g)) for g in GROUPS)))
    for curve in (B, mirror):
        for p, q, r in perms:
            yield gauge(tuple(curve[i] for i in p + q + r))


def chamber(B):
    """Canonical gauge tuple; using inexact points is only a numerical classifier."""
    return min(orbit(B), key=lambda seq: tuple(v for z in seq for v in (z.real, z.imag)))


def hol_weight(B):
    return prod(
        (B[i] - B[j]) ** (-10 if (i, j) == (0, 1) else 3 if i < 2 <= j else 0)
        for i, j in combinations(range(12), 2)
    )


def check():
    ctx.prec = 220
    B = branches()
    x = tuple(
        map(as_ball, ((F(1, 3), F(1, 7)), F(2, 5), F(-1, 4), F(-2, 5), F(31, 100), F(-31, 100)))
    )
    E = integral_frame((*LROOTS, *OROOTS))
    v = (1, 2, 1, 1, 0, 1, 0, 0)
    assert sum(v) == 6 and sum(z * z for z in v) == 8
    for i, q in enumerate(E[:12]):
        assert sum(a * b for a, b in zip(v, q, strict=True)) == (-13 if i < 2 else 3)
    assert sum(a * b for a, b in zip(E[1], E[2], strict=True) if a * b > 0) % 2 == 0
    base = hol_weight(B)
    L = left(B, x) * base
    assert not L.contains(0)
    for i, j in ((0, 1), (1, 2), (10, 11)):
        C = list(B)
        C[i], C[j] = C[j], C[i]
        D = hol_weight(C)
        ratio = left(C, x) * D / L
        assert ratio.overlaps(as_ball(F(1)))
        if (i, j) == (1, 2):
            # Transfer the old even charge at b1 to b2 by the principal divisor.
            def f(z):
                return (z - B[2]) / (z - B[1])

            transport = -(f(B[0]) ** 13) * prod(f(z) ** (-3) for z in B[3:])
            assert (transport * D / base).overlaps(as_ball(F(1)))
        print("Extra generator", i, j, ratio, flush=True)
    b = tuple(
        (complex(float(z.real.mid()), float(z.imag.mid())) + (0.013j if i == 0 else 0), 1 + 0j)
        for i, z in enumerate(B)
    )
    assert len(set(orbit(b))) == 27648
    b1 = b[2], b[1], b[0], *b[3:]
    assert chamber(b) == chamber(b1)
    print("Gauged orbit constructor: 13824 flavour relabelings, 27648 with reflection.")


if __name__ == "__main__":
    check()
