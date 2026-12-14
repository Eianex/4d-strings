"""Exact charge shells separating a bare primitive oscillator from chirality."""

from collections import Counter
from fractions import Fraction

import pytest

from strings4d.mixed_six_anomaly import (
    charged_half_turn_exponents,
    fixed_charge_shell,
    g3_fixed_massless_fibre,
)
from strings4d.mixed_six_g3_character import neutral_half_turn_character
from strings4d.mixed_six_z6ii import right_ground_charges
from strings4d.z6ii_chirality import invariant_basis, model, shift_cosets


@pytest.fixture(scope="module")
def shifted_leech():
    m = model(1728)
    return m, shift_cosets(m)


def test_all_primitive_massless_charge_shells_and_left_oscillator_budgets(shifted_leech):
    m, cosets = shifted_leech
    assert len(cosets) == 9
    basis, gram = invariant_basis(m, 1)
    assert gram.is_positive_definite
    assert basis.rows == 6 and not any(basis[:, 24:])
    for key, a in cosets.items():
        shell = fixed_charge_shell(m, 1, a, Fraction(1, 3))
        count = Counter(Fraction(n) for n in shell.values())
        if any(key):
            assert count == {Fraction(1, 3): 27}
            assert all(tuple(-x for x in q) not in shell for q in shell)
        else:
            assert count == {Fraction(1, 3): 18, 0: 1}
            assert all(tuple(-x for x in q) in shell for q in shell)


def test_uncharged_orbifold_has_no_chiral_index_from_charged_half_turn_momenta(shifted_leech):
    m, _ = shifted_leech
    a = (0,) * 6
    half_fibre = g3_fixed_massless_fibre(m, a)
    charged = [q for q in half_fibre if any(q)]
    assert len(charged) == 18
    assert all(half_fibre[q] == 2 for q in charged)
    _, gram = invariant_basis(m, 1)
    # Both traces have real part 1/2, so the two helicities each project with multiplicity one.
    assert Counter(
        tuple(map(Fraction, exp)) for _, exp in charged_half_turn_exponents(gram, a, charged)
    ) == {(Fraction(1, 6), Fraction(5, 6)): 18}
    assert fixed_charge_shell(m, 2, a, Fraction(2, 3)) == {(0,) * 6: 0}


def test_neutral_oscillator_phase_counts_for_the_trivial_shift(shifted_leech):
    m, _ = shifted_leech
    _, gram = invariant_basis(m, 1)
    assert neutral_half_turn_character(gram, [(0,) * 6]) == (Fraction(2, 3), Fraction(5, 6))
    # With the chosen right NS weight, g^3 bare phases are zeta^3 and zeta^5.
    powers = (1, 1, 3, 3, 3, 3, 5, 5)
    assert Counter((phase, sum((phase + g) % 6 == 0 for g in powers)) for phase in (3, 5)) == {
        (3, 4): 1,
        (5, 2): 1,
    }
    # The right R/NS ground states relevant to physical polarizations just
    # saturate the massless budget, so a right momentum cannot compensate.
    for k in (1, 2, 3):
        for spin, weight in (("R", Fraction(5, 8)), ("NS", Fraction(1, 2))):
            states = right_ground_charges(k, spin)
            assert states and all(h == weight for _, h in states)
