"""Integral gluing of the four cyclotomic blocks of an order-six isometry.

Matrices act on momentum rows. Gram and kernels use the entire integral
Narain lattice, not just fixed momenta or one chiral factor.
"""

from itertools import combinations
from math import prod

from sympy import ZZ, Matrix, eye
from sympy.matrices.normalforms import smith_normal_form

from strings4d.mixed_six_modules import kernel_rows

ORDERS = (1, 2, 3, 6)


def _smith_nonunit(rows):
    return tuple(abs(int(x)) for x in smith_normal_form(rows, domain=ZZ).diagonal() if abs(x) > 1)


def cyclotomic_lattices(action):
    """Primitive lattice in each rational cyclotomic isotypic subspace."""
    i = eye(action.rows)
    if action**6 != i:
        raise ValueError("the action must have order dividing six")
    polynomials = (action - i, action + i, action**2 + action + i, action**2 - action + i)
    return {d: kernel_rows(p) for d, p in zip(ORDERS, polynomials, strict=True)}


def saturation_invariants(lattices, orders):
    """Smith factors of the saturation quotient of the sum of listed blocks."""
    return _smith_nonunit(Matrix.vstack(*(lattices[d] for d in orders)))


def discriminant_invariants(gram, rows):
    return _smith_nonunit(rows * gram * rows.T)


def cut_indices(lattices):
    """Index of the two saturated sides of each cut in the full lattice."""
    total = prod(saturation_invariants(lattices, ORDERS))
    # Exactly one of each complementary pair contains 1.
    splits = ((1, *s) for k in range(3) for s in combinations(ORDERS[1:], k))
    out = {}
    for left in splits:
        right = tuple(d for d in ORDERS if d not in left)
        n = prod(saturation_invariants(lattices, left))
        m = prod(saturation_invariants(lattices, right))
        out[left], rem = divmod(total, n * m)
        assert not rem
    return out


def moving_det(action, gram, lattices, k):
    """Absolute determinant of 1-g^k on the nonfixed rational subspace."""
    parts = [lattices[d] for d in ORDERS if k % d and lattices[d].rows]
    if not parts:
        return 1
    moving = Matrix.vstack(*parts)
    pairing = moving * gram * moving.T
    i = eye(action.rows)
    return abs((moving * (i - action**k) * gram * moving.T * pairing.inv()).det())
