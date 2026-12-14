"""Invariant current-current directions and the first-order obstruction."""

from collections import Counter

import sympy as sp

from strings4d.niemeier_a5d4 import (
    LEFT_FORM,
    GluedA5D4,
    diagonal_example_shift,
    diagonal_plane,
)
from strings4d.niemeier_a5d4_ascents import projected_ascents
from strings4d.niemeier_a5d4_cubic import RIGHT_PHASE_SIXTHS, PhaseVertices
from strings4d.niemeier_a5d4_deformation import invariant_marginals, marginal_momentum_counts


def test_invariant_marginals_and_absence_of_first_order_charge_support():
    model = GluedA5D4(diagonal_plane(), sp.eye(24))
    shift = diagonal_example_shift()
    covector = LEFT_FORM * shift.T
    frames = invariant_marginals()
    assert Counter(m.sixth_phase for m in frames) == {1: 2, 2: 4, 3: 8, 4: 4, 5: 2}
    for m in frames:
        phase = sp.Rational(m.sixth_phase, 6)
        assert all((sp.Matrix([p]) * covector)[0] % 1 == phase for p in m.left)
        assert all(sp.Rational(sum(a*b for a, b in zip(p, RIGHT_PHASE_SIXTHS, strict=True)), 36)
                   % 1 == phase for p in m.right)

    vertices = PhaseVertices(model, shift)
    groups = tuple(projected_ascents(vertices, vertices.matter_vertices(k), k) for k in (1, 2, 3))
    assert marginal_momentum_counts(groups) == {
        "terms": 6048,
        "second_order": 504,
        "second_order_new": 480,
    }
