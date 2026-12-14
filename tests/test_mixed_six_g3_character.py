from fractions import Fraction as Q

from strings4d.mixed_six_g3_character import eta_leading_phase, neutral_half_turn_character
from strings4d.z6ii_chirality import invariant_basis, model, shift_cosets


def test_neutral_half_turn_exact_character_for_all_shift_cosets():
    m = model(1728)
    _, gram = invariant_basis(m, 1)
    shifts = tuple(shift_cosets(m).values())
    assert len(shifts) == 9
    assert neutral_half_turn_character(gram, shifts) == (Q(2, 3), Q(5, 6))
    alt = ((0, 1, 4, 0, 0, 0), (0, 1, 4, 0, 0, 2))
    assert neutral_half_turn_character(gram, alt) == (Q(2, 3), Q(5, 6))


def test_eta_multiplier_oriented_primitive_cusp():
    assert [eta_leading_phase(ell) for ell in (1, 2, 3, 6)] == [
        (Q(-1, 8), 1),
        (Q(-3, 16), 2),
        (Q(-5, 24), 1),
        (Q(-11, 48), 2),
    ]
