"""Rational coordinates of a non-real, reflection-fixed W18 branch fibre."""

from fractions import Fraction as F

from flint import acb
from opus_b46_su9_neutral_g5_cauchy_ball import rat

X = (-118, -96, -70, -52, -28, -9)
Y = (2, 9, -6, 2, 5, -4)
BRANCHES = tuple(zip(X + tuple(-x for x in reversed(X)), Y + Y[::-1], strict=True))


def ordered_coordinates(interleaved=False):
    if not interleaved:
        return BRANCHES
    prefix = (0, 8, 2, 6, 4, 10)
    perm = prefix + tuple(11 - i for i in reversed(prefix))
    assert sorted(perm) == list(range(12))
    return tuple(BRANCHES[i] for i in perm)


def coordinates(interleaved=False):
    return tuple((F(x, 200), F(y, 100)) for x, y in ordered_coordinates(interleaved))


def branches(interleaved=False):
    return tuple(acb(rat(x), rat(y)) for x, y in coordinates(interleaved))
