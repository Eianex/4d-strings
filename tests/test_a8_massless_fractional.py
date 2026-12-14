"""Fractionally charged states of the A8^3 model that no SM-neutral vacuum can lift.

opus-5.5-high, 2026-12-14; notes/a8-massless-fractional.md. With k_Y = 5/3 (Astra's FIRST or
SECOND), 134 colour singlets have fractional electric charge. A mass term needs the summed gauge
charges of the pair to lie in the span of the vev charges. In Astra's four-singlet vacuum 90 of the
134 have no such partner (massless to all orders). Allowing a vev for every one of the 75
SM-neutral components leaves a rank-5 unbroken Cartan (SM Cartan + one U(1)_X) and 4 fractional
weights still unpaired: an SU(2)_L doublet with Y = 1/6 and two singlets with Q = -2/3, 1/3.
"""

import sys
from collections import Counter
from pathlib import Path

import sympy as sp

from strings4d.a8_charge_quantisation import (
    colour_kind,
    electric_charge,
    massless_states,
    sm_neutral,
    unpaired_fractional,
)
from strings4d.a8_family import FIRST, SECOND, singlet_momenta

E = sp.eye(27)
READINGS = (
    (sp.Matrix([FIRST]) / 18, E.row(13) - E.row(17)),
    (sp.Matrix([SECOND]) / 18, E.row(14) - E.row(15)),
)


def test_fractional_states_without_mass_partners():
    sys.path.insert(0, str(Path(__file__).parent))
    import test_a8_colour_dynamics as cd

    sf, v = cd._model()
    states, basis = massless_states(sf, v)
    s4 = [singlet_momenta().row(i) for i in range(4)]
    r = sp.Rational
    for y, w in READINGS:
        lone = unpaired_fractional(states, basis, s4, y, w)
        assert len(lone) == 90
        assert Counter(abs(electric_charge(states[i], y, w)) for i in lone) == {
            r(1, 6): 48, r(1, 3): 26, r(1, 2): 8, r(2, 3): 8}
        neutral = sm_neutral(states, y, w)
        assert len(neutral) == 75
        span = sp.Matrix.hstack(*[basis * s.T for s in s4 + neutral])
        assert span.rank() == 17 and basis.rows == 22
        lone = unpaired_fractional(states, basis, s4 + neutral, y, w)
        charges = sorted(electric_charge(states[i], y, w) for i in lone)
        assert charges == [r(-2, 3), r(-1, 3), r(1, 3), r(2, 3)]
        weak = sorted((electric_charge(states[i], y, w), (w * states[i].T)[0]) for i in lone)
        # an SU(2)_L doublet (2/3, -1/3) with Y = 1/6 and two SU(2)_L singlets
        assert weak == [(r(-2, 3), 0), (r(-1, 3), -1), (r(1, 3), 0), (r(2, 3), 1)]


def test_no_diagonal_weak_group_gives_one_family():
    """Coloured matter is one copy each of (3,1,2'), (3,1,1), (3b,2,1), (3b,1,1).

    Under SU(2)_diag in SU(2) x SU(2)' both (3,2_d)_y and (3b,2_d)_y' are doublets: one net family
    would need (3b,2_d) to cancel (3,2_d)_{1/6}, leaving no quark doublet. So SU(2)_L must be one of
    the two factors (the readings FIRST/SECOND, related by theta).
    """
    sys.path.insert(0, str(Path(__file__).parent))
    import test_a8_colour_dynamics as cd

    sf, v = cd._model()
    states, _ = massless_states(sf, v)
    w1, w2 = READINGS[0][1], READINGS[1][1]
    kinds = Counter(
        (colour_kind(p), (w1 * p.T)[0], (w2 * p.T)[0]) for p in states if colour_kind(p) != "1"
    )
    assert kinds == {
        ("3", 0, -1): 3, ("3", 0, 0): 3, ("3", 0, 1): 3,
        ("3b", -1, 0): 3, ("3b", 0, 0): 3, ("3b", 1, 0): 3,
    }


def test_su5_hypercharge_inside_copy_one_fails():
    """The SU(5)-type hypercharge of copy 1 (-1/3 on colour, +1/2 on SU(2)_L) has k_Y = 5/3 and lies
    in the gauge Cartan, but it is anomalous (Y.T = 8) and the shifted twisted momenta give 109
    fractionally charged colour singlets: the usual GUT quantisation argument fails for them."""
    sys.path.insert(0, str(Path(__file__).parent))
    import test_a8_colour_dynamics as cd
    from strings4d.a8_charge_quantisation import charge_defects

    sf, v = cd._model()
    states, basis = massless_states(sf, v)
    r = sp.Rational
    y = sp.zeros(1, 27)
    for i in (9, 12, 16):
        y[i] = r(-1, 3)
    for i in (13, 17):
        y[i] = r(1, 2)
    assert 2 * (y * y.T)[0] == r(5, 3)
    assert sp.Matrix.vstack(basis, y).rank() == basis.rank() == 22
    trace = -12 * sp.ones(1, 4) * singlet_momenta()
    assert (y * trace.T)[0] == 8
    assert len(charge_defects(states, y, READINGS[0][1], "3b")) == 109
