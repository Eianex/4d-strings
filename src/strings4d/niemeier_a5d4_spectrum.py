"""Charge-refined spectrum of the D4-plane A5^4 D4 example."""

import sympy as sp

from .niemeier_a5d4 import (
    A5_BASIS,
    GluedA5D4,
    colour_example_shift,
    d4_plane,
    pure_left_roots,
)
from .niemeier_e6_shift import shift_counts
from .z6ii_chirality import invariant_basis
from .z6ii_spectrum import untwisted_counts


def colour_model():
    """The right-only twist and its order-six left phase in lattice coordinates."""
    plane = d4_plane()
    model = GluedA5D4(plane, sp.eye(24))
    basis, gram = invariant_basis(model, 1)
    left = basis[:, :24]
    pairings = model.form[:24, :24] * left.T
    shift = colour_example_shift()
    coefficients = 6 * shift * pairings * gram.inv()
    if any(not coefficient.is_integer for coefficient in coefficients):
        raise ArithmeticError("the sixth power of the phase is not trivial")
    return model, tuple(int(x) for x in coefficients)


def colour_spectrum(model, phase) -> dict[int, dict]:
    """Fermion counts at both helicities and exact gauge charges in each sector.

    Uses modular transport rounded to integer multiplicities with the
    tolerance in niemeier_e6_shift.shift_counts.
    """
    plane = sp.Matrix.vstack(model.ku, model.kw)
    counts = {0: untwisted_counts(model, phase, pure_left_roots(plane))}
    counts.update({k: shift_counts(model, phase, k) for k in (1, 2, 3)})
    return counts


def simple_gauge_roots() -> tuple[sp.Matrix, ...]:
    """Simple roots of the two colour A2's and of the residual A1 in D4."""
    roots = []
    for start in (10, 15):
        for a, b in ((0, 3), (3, 5)):
            root = sp.zeros(1, 24)
            for i in range(a, b):
                root[start+i] = 1
            roots.append(root)
    root = sp.zeros(1, 24)
    root[22] = 1
    return (*roots, root)


def gauge_labels(momentum: sp.Matrix) -> tuple[tuple, tuple, sp.Rational]:
    """Two A2 Dynkin label pairs and one A1 Dynkin label for a root-coordinate vector."""
    first, second = (momentum[:, s:s+5] * A5_BASIS for s in (10, 15))
    p = tuple((v[0] - v[3], v[3] - v[5]) for v in (first, second))
    return *p, 2 * momentum[22] - momentum[21]
