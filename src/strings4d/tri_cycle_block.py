"""Right chiral factor at the enhanced point, before integrating over the sphere."""
from itertools import combinations_with_replacement, product

import sympy as sp

# The three positive momenta are ALPHA/3. Picture changing supplies -ALPHA.
ALPHA = ((1, -1, 0), (0, 1, -1), (-1, 0, 1))


def channels():
    """All Q,U,C,H,V,V family labels and their two second-plane currents."""
    pairs = tuple(combinations_with_replacement(range(3), 2))
    for q, u, c, h in product(range(3), repeat=4):
        for v, w in pairs:
            legs = (q, u, c, h, v, w)
            diff = [legs[:3].count(i) - legs[3:].count(i) for i in range(3)]
            for pair in pairs:
                if all(diff[i] == 3*pair.count(i)-2 for i in range(3)):
                    yield legs, pair


def zeros(legs, pair):
    """External positions at which each current polynomial has a simple zero.

    Positions 0..6 are Q,U,C,H,V,V,S. Both fermionic and scalar pictures
    give 1-H_scalar + root dot momentum. See notes/tri-cycle-right.md.
    """
    second = [tuple(j for j, k in enumerate(legs) if (j < 3) != (k == i)) + (6,)
              for i in pair]
    return ((3, 4, 5), (0, 1, 2), *second)


def coefficients(groups, points):
    """Columns of four monic cubics in increasing powers of the insertion position."""
    cols = []
    for group in groups:
        a, b, c = (points[i] for i in group)
        cols.append([-a*b*c, a*b+a*c+b*c, -a-b-c, 1])
    return sp.Matrix(cols).T
