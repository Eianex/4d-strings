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


def parity_shells(n, *, spinor=False):
    """Dual of the even part of diag(3,1^n), times A2 or the spinor extension, up to h=1/2.

    Coordinates are doubled in the parity block and integral in the A2
    fundamental-weight basis or along b (ten zero entries suppressed).
    Values are (sixth label, 24 times weight).
    """
    if n < 1 or n % 2 == 0:
        raise ValueError("the marked parity character requires positive odd n")
    for a in range(-3, 4):
        # If odd, every auxiliary entry costs at least three weight units.
        if a % 2 and a*a+3*n > 12:
            continue
        for z in product(range(-2+a % 2, 3, 2), repeat=n):
            base = a*a+3*sum(x*x for x in z)
            if base > 12:
                continue
            if spinor:
                # The D10 component must vanish at this cutoff. The glue
                # then permits only integral multiples of b, of weight 1/3.
                for k in range(-1, 2):
                    weight = base+8*k*k
                    if weight <= 12:
                        yield (a, *z, k), (((a+3*sum(z))//2+2*k) % 6, weight)
                continue
            for i, j in product(range(-1, 2), repeat=2):
                weight = base+8*(i*i+i*j+j*j)
                if weight <= 12:
                    label = (a+3*sum(z))//2+2*i+4*j
                    yield (a, *z, i, j), (label % 6, weight)


def neutral_triangles(shells):
    """Unordered triples of nonzero labels with total weight one and zero momentum."""
    from itertools import combinations_with_replacement

    for p, q in combinations_with_replacement(sorted(shells), 2):
        r = tuple(-x-y for x, y in zip(p, q, strict=True))
        if r < q or r not in shells:
            continue
        triangle = (p, q, r)
        if all(shells[v][0] for v in triangle) and sum(shells[v][1] for v in triangle) == 24:
            yield triangle
