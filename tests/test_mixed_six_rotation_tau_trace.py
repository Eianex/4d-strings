from collections import Counter
from fractions import Fraction as Q
from itertools import product

from strings4d.mixed_six_rotation_tau_trace import (
    crossed_tau_modular_phase,
    inverse_eta_at_tau_half_cusp,
    quantum_extension_index,
    selected_half_tau_exponents,
    tau_neutral_half_trace,
    tau_three_leg_charge,
)


def test_tau_trace_at_half_turn_cusp():
    assert inverse_eta_at_tau_half_cusp({1: 6, 2: -1, 6: 3}) == (Q(1, 3), 4, -Q(5, 12))
    assert inverse_eta_at_tau_half_cusp({1: 5, 2: 1, 3: -1, 6: 1}) == (Q(1, 2), 4, -Q(1, 6))
    assert (tau_neutral_half_trace(1), tau_neutral_half_trace(-1)) == (Q(1, 6), Q(5, 6))
    for k in (1, 2):
        for s in (-1, 1):
            bare, d4, a2 = selected_half_tau_exponents(s, k)
            assert bare == Q(-s - k, 3) % 1
            assert (d4 + a2 - 2 * bare) % 1 == 0


def test_nontrivial_order_three_ordinary_extension():
    for k in (1, 2):
        assert quantum_extension_index(6, 3, 2 * k) == (9, 18)
        assert Q(k * (1 + 2 + 3), 9) % 1 == Q(2 * k, 3) % 1


def test_crossed_torus_multipliers_and_neutrality():
    hist = Counter(2 * (a * a - a * b + b * b) % 9 for a, b in product(range(9), repeat=2))
    assert tuple(hist[i] for i in range(9)) == (9, 0, 18, 0, 0, 18, 18, 0, 18)
    assert {(j, s): crossed_tau_modular_phase(s, j) for j in (1, 2) for s in (-1, 1)} == {
        (1, -1): Q(2, 3),
        (1, 1): Q(0),
        (2, -1): Q(0),
        (2, 1): Q(1, 3),
    }
    assert all(tau_three_leg_charge(s, j) == 0 for j in (1, 2) for s in (-1, 1))
