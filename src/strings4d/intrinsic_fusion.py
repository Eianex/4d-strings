"""Even-lattice test for an additive sixth grading on all dual classes (R039)."""

from itertools import product
from math import isqrt

import sympy as sp

GRAM = sp.ImmutableMatrix([[12, 0, 6], [0, 6, 0], [6, 0, 4]])
DUAL = GRAM.inv()
A = (2, 0, 1)
B = (0, 2, 0)


def grade(character, momentum):
    """Integer dual coordinates, grade in Z/6."""
    return sum(i*j for i, j in zip(character, momentum, strict=True)) % 6


def gradings():
    """All additive maps that descend modulo the lattice and mark A and B."""
    for chi in product(range(6), repeat=3):
        if grade(chi, A) != 1 or grade(chi, B) != 2:
            continue
        if all(grade(chi, row) == 0 for row in GRAM.tolist()):
            yield chi


def low_shells():
    """All dual momenta up to weight 1/2, in units of 1/12."""
    # p² <= 1 implies |p.e_i|² <= e_i², by Cauchy-Schwarz.
    bounds = [isqrt(d) for d in GRAM.diagonal()]
    for p in product(*(range(-n, n+1) for n in bounds)):
        scaled = 6*(sp.Matrix([p])*DUAL*sp.Matrix(p))[0]
        if scaled <= 6:
            yield p, scaled
