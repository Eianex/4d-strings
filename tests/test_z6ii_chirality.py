"""Tests for notes/z6ii-chirality.md (src/strings4d/z6ii_chirality.py). Exact arithmetic."""

from collections import Counter

import pytest
import sympy as sp

from strings4d.leech import ELEMENT_6A, cycle_shape
from strings4d.z6ii_chirality import (
    LEFT_VACUUM,
    admissible_shifts,
    fixed_massless,
    g_sector_charges,
    invariant_basis,
    is_hamming_333,
    left_vacuum,
    model,
    multiple_of_dual_in_fixed,
    required_g3_charges,
    right_massless_states,
    shift_cosets,
    shifts_level_matched_in_g_sector,
)


def test_vacuum_energies_and_right_movers():
    cyc = cycle_shape(ELEMENT_6A)
    assert {k: left_vacuum(cyc, k) for k in (1, 2, 3)} == LEFT_VACUUM
    # theta: one NS + one R state (a single chiral multiplet); theta^2, theta^3: both helicities
    helicities = {k: sorted(s[0] for s in right_massless_states(k)) for k in (1, 2, 3)}
    assert helicities[1] == [0, sp.Rational(1, 2)]
    assert helicities[2] == helicities[3] == [-sp.Rational(1, 2), 0, 0, sp.Rational(1, 2)]


def test_first_class_is_never_chiral():
    m = model(15552)
    assert shifts_level_matched_in_g_sector(m) == (15552, 0)     # every such shift lies in I*
    assert len(admissible_shifts(m)) == 15552
    for k in (2, 3):
        assert multiple_of_dual_in_fixed(m, k)
        assert fixed_massless(m, k) == [0]                        # only the neutral p = 0
    s = g_sector_charges(m)
    assert len(s) == 72 and {tuple(-x for x in v) for v in s} == set(s)


@pytest.fixture(scope="module")
def second():
    return model(1728)


def test_second_class_admits_nine_shift_cosets(second):
    assert len(admissible_shifts(second)) == 15552
    cos = shift_cosets(second)
    assert len(cos) == 9
    assert all(3 * x % 1 == 0 for key in cos for x in key)          # Z3 x Z3


def test_second_class_shift_gives_a_chiral_27(second):
    _, g1 = invariant_basis(second, 1)
    for key, a in shift_cosets(second).items():
        s = g_sector_charges(second, a)
        if not any(key):
            assert len(s) == 18
            continue
        assert len(s) == 27 and not {tuple(-x for x in v) for v in s} & set(s)
        assert is_hamming_333(second, s)
        assert fixed_massless(second, 2, a) == []                  # g^2: vector-like
        assert fixed_massless(second, 3, a) == [0] + [1] * 18


def test_anomaly_cancellation_fixes_the_g3_chirality(second):
    gi = invariant_basis(second, 1)[1].inv()
    a = next(a for key, a in shift_cosets(second).items() if any(key))
    s = [sp.Matrix([c]) for c in g_sector_charges(second, a)]
    req = required_g3_charges(second, a, d1=3)
    assert len(req) == 9
    # each required charge is -3u for a triplet weight u: <v, w> = -1/3 on 9 of the 27, 1/6 on 18
    for v in req:
        assert Counter((v * gi * w.T)[0] for w in s) == {sp.Rational(-1, 3): 9,
                                                         sp.Rational(1, 6): 18}
