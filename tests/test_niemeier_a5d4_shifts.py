"""Fixed-plane spectra and the colour selection in the diagonal A5^4 D4 model."""

from collections import Counter

import sympy as sp

from strings4d.leech_plane import D4_BASIS
from strings4d.niemeier_a5d4 import GluedA5D4, diagonal_example_shift, diagonal_plane
from strings4d.niemeier_a5d4_cubic import PhaseVertices
from strings4d.niemeier_a5d4_shifts import (
    ShiftSpectrum,
    colour_shift_counts,
    diagonal_rotation,
    diagonal_shift_spectrum,
)
from strings4d.z6ii_chirality import invariant_basis, shift_cosets


def test_all_level_matched_shifts_preserve_colour_only_in_the_zero_coset():
    model = diagonal_rotation()
    basis, gram = invariant_basis(model, 1)
    assert gram == sp.Matrix([
        [18, 6, 0, 0, 39, 0],
        [6, 12, 6, 0, 12, 0],
        [0, 6, 4, 0, 0, 0],
        [0, 0, 0, 2, -1, 0],
        [39, 12, 0, -1, 88, -1],
        [0, 0, 0, 0, -1, 2],
    ])
    assert basis[:, 20:24] * D4_BASIS == sp.zeros(6, 2).row_join(
        sp.Matrix([[0, 0], [0, 0], [0, 0], [1, -1], [-1, 0], [1, 1]])
    )
    assert colour_shift_counts(model) == {
        (1, True): 432, (2, False): 864, (3, False): 3456, (6, False): 6912,
    }
    assert Counter(next(k for k in (1, 2, 3, 6) if all((k*x).is_integer for x in c))
                   for c in shift_cosets(model)) == {1: 1, 2: 2, 3: 8, 6: 16}


def test_mixed_interaction_and_its_loss_in_representatives_of_each_order():
    model = diagonal_rotation()
    basis, _ = invariant_basis(model, 1)
    start = PhaseVertices(GluedA5D4(diagonal_plane(), sp.eye(24)), diagonal_example_shift())
    cases = (
        ((0, 0, 0, 0, 0, 0), ShiftSpectrum(1, 12, (72, 54, 72, 36, 0), 108, 72, False, True)),
        ((0, 0, 0, 0, 3, 0), ShiftSpectrum(2, 8, (48, 42, 64, 48, 0), 48, 48, True, True)),
        ((0, 0, 1, 0, 0, 2), ShiftSpectrum(3, 2, (90, 9, 62, 0, 0), 0, 0, True, False)),
        ((0, 0, 1, 0, 1, 2), ShiftSpectrum(6, 0, (72, 0, 56, 9, 0), 0, 0, True, False)),
    )
    for coefficients, expected in cases:
        phase = start.shifted(sp.Matrix([coefficients]) * basis[:, :24] / 6)
        assert diagonal_shift_spectrum(phase, expected.order) == expected
