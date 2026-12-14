"""The generic charge screen reproduces the A8^3 results (opus-5.5-high, 2026-12-14).

Astra's FIRST/SECOND: k_Y = 5/3, not anomalous, 134 fractional singlets, 4 unpaired with all
SM-neutral vevs (fails). SU(5)-type hypercharge of copy 1: anomalous (Y.T = 8), 109 fractional.
"""

import sys
from collections import Counter
from pathlib import Path

import sympy as sp

from strings4d.a8_charge_quantisation import COLOUR, massless_states
from strings4d.a8_family import FIRST, SECOND, singlet_momenta
from strings4d.charge_screen import screen, triality

E = sp.eye(27)
R = sp.Rational


def test_screen_on_a8():
    sys.path.insert(0, str(Path(__file__).parent))
    import test_a8_colour_dynamics as cd

    sf, v = cd._model()
    states, basis = massless_states(sf, v)
    trace = -12 * sp.ones(1, 4) * singlet_momenta()
    assert Counter(triality(p, COLOUR) for p in states) == {0: 220, 1: 9, 2: 9}
    for y, w in ((sp.Matrix([FIRST]) / 18, E.row(13) - E.row(17)),
                 (sp.Matrix([SECOND]) / 18, E.row(14) - E.row(15))):
        res = screen(states, basis, y, w, COLOUR, trace)
        assert res.k_y == R(5, 3) and res.anomaly == 0
        assert sum(res.fractional.values()) == 134
        assert sorted(res.unpaired.elements()) == [R(-2, 3), R(-1, 3), R(1, 3), R(2, 3)]
        assert not res.passes
    y = sp.zeros(1, 27)
    for i in (9, 12, 16):
        y[i] = R(-1, 3)
    for i in (13, 17):
        y[i] = R(1, 2)
    res = screen(states, basis, y, E.row(13) - E.row(17), COLOUR, trace)
    assert res.k_y == R(5, 3) and res.anomaly == 8 and sum(res.fractional.values()) == 109
    assert not res.passes



def test_screen_on_e6_left_right():
    """E6^4 left-right coset (notes/niemeier-e6-z6ii.md section 3e): both hypercharges pass the
    screen (k_Y = 5/3, Tr Y = 0, 110 fractional weights including hidden-charged ones, none
    unpaired once the SM-neutral fields take vevs). The model fails on the FI vacuum instead."""
    from strings4d.niemeier_e6 import LEFT_FORM
    from strings4d.niemeier_e6_diag import left_handed_states, model
    from strings4d.niemeier_e6_shift import simple_roots, unbroken_factors

    m, _, s, sec = model((0, 0, 0, 1, 2, 3))
    st = left_handed_states(m, s, sec)
    g = sp.Matrix(LEFT_FORM)
    fac = unbroken_factors(m, s)

    def rt(v):
        return sp.Matrix([[int(round(x)) for x in v]])

    colour = sp.Matrix.vstack(*[rt(v) for v in simple_roots(fac[1][1])])
    weak = rt(simple_roots(fac[0][1])[0])
    states = [p for p, _, _, n in st for _ in range(n)]
    trace = sum(states, sp.zeros(1, 24))
    h = R(1, 2)
    for y in ([0, 0, 0, h, 0, 0] + [-h, R(-2, 3), -1, R(-4, 3), -1, -h] + [0] * 12,
              [0, 0, 0, h, 0, 0] + [0, R(-1, 6), 0, R(-1, 3), -h, -h] + [0] * 12):
        res = screen(states, sp.eye(24), sp.Matrix([y]), weak, colour, trace, form=g)
        assert res.k_y == R(5, 3) and res.anomaly == 0
        assert res.fractional == {h: 44, R(1, 6): 60, R(5, 6): 6}
        assert not res.unpaired and res.passes
