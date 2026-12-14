"""Two exact hypercharges and four singlets in the A8^3 example of #186.

Rows in the ambient Euclidean realisation, numbered from zero. Choice 0 retains the
first weak factor and conjugates colour. Choice 1 retains the other weak factor.
See notes/niemeier-a8-family.md for hypotheses of the vacuum interpretation.
"""

from collections import Counter

import sympy as sp

# Entries are 18Y. The integral lattice vector in the parent L is 6Y.
FIRST = (1, -2, 1, -2, 1, 1, -2, 1, 1,
       -2, -2, 4, -2, 1, -8, 10, -2, 1,
       1, 1, -2, 4, -2, -2, -2, -2, 4)


SECOND = (-1, -1, 2, 2, -1, -1, 2, -1, -1,
          2, -4, 2, 2, -10, -1, -1, 2, 8,
          -1, 2, -1, 2, 2, -4, -4, 2, 2)


def family_currents(choice: int) -> sp.Matrix:
    """Rows measure colour labels, weak label and six times hypercharge."""
    e = sp.eye(27)
    a, b = e.row(9) - e.row(12), e.row(12) - e.row(16)
    if choice == 0:
        return sp.Matrix.vstack(b, a, e.row(13) - e.row(17), sp.Matrix([FIRST])/3)
    if choice == 1:
        return sp.Matrix.vstack(a, b, e.row(14) - e.row(15), sp.Matrix([SECOND])/3)
    raise ValueError("choose weak factor 0 or 1")


def singlet_momenta() -> sp.Matrix:
    """Rows are the four full Cartan charges in orthonormal coordinates."""
    unit = sp.eye(27)
    return sp.Matrix.vstack(
        sp.Matrix([[0, 0, 0, 0, 1, 2, 0, -2, -1,
                    0, 0, 0, 0, -1, 1, 1, 0, -1,
                    0, 0, 0, -1, 0, 1, -1, 0, 1]]) / 3,
        unit.row(21) - unit.row(26),
        sp.Matrix([[0, 0, 0, 0, -2, -1, 0, 1, 2,
                    0, 0, 0, 0, -1, 1, 1, 0, -1,
                    0, 0, 0, -1, 0, 1, -1, 0, 1]]) / 3,
        unit.row(24) - unit.row(23),
    )


def projected_index(basis, net, choice: int):
    """Signed weight index (two colour labels, weak label, six times hypercharge).

    net maps full charge tuples (pairings against rows of basis) to multiplicities
    after removing conjugate pairs. Opposite weights are subtracted after projection.
    """
    currents = family_currents(choice)
    transform = currents * basis.T * (basis * basis.T).inv()
    if transform * basis != currents:
        raise ValueError("currents must lie in the span of the supplied basis")
    counts = Counter()
    for q, n in net.items():
        labels = tuple(transform * sp.Matrix(q))
        counts[labels] += n
        counts[tuple(-x for x in labels)] -= n
    return {k: n for k, n in counts.items() if n}
