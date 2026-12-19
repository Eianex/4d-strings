"""Rational coordinates of a non-real, reflection-fixed W18 branch fibre."""

from fractions import Fraction as F

from flint import acb
from opus_b46_su9_neutral_g5_cauchy_ball import rat

X = (-118, -96, -70, -52, -28, -9)
Y = (2, 9, -6, 2, 5, -4)
BRANCHES = tuple(zip(X + tuple(-x for x in reversed(X)), Y + Y[::-1], strict=True))


def coordinates():
    return tuple((F(x, 200), F(y, 100)) for x, y in BRANCHES)


def branches():
    return tuple(acb(rat(x), rat(y)) for x, y in coordinates())
