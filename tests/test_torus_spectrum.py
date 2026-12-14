from fractions import Fraction
from math import gcd

from strings4d.torus_spectrum import (
    State,
    internal_traces,
    permutation_invariants,
    physical_levels,
    raw_ns_vacuum_by_order,
    scalar_invariants,
)


def test_projected_lowest_levels_after_gso():
    expected_ns = (
        [(24, 92), (40, 1212)],
        [(24, 1), (32, 60)],
        [(40, 318), (56, 4896)],
        [(24, 10), (32, 72)],
        [(40, 318), (56, 4896)],
        [(24, 1), (32, 60)],
    )
    expected_rr_ground_counts = (90, 1, 1, 10, 1, 1)
    for a, expected in enumerate(expected_ns):
        assert sorted(physical_levels(a, ramond=False).items())[:2] == expected
        assert min(physical_levels(a, ramond=True).items()) == (24, expected_rr_ground_counts[a])


def test_pre_gso_and_unprojected_ns_levels():
    expected_raw_energies = (0, 40, 72, 32, 72, 40)
    expected_scalar_counts = (1, 17, 170, 6, 170, 17)
    expected_group_counts = (1, 9, 90, 6, 90, 9)
    for a in range(6):
        ordinary, exchange = internal_traces(a, ramond=False)
        assert min(state.left_weight + state.right_weight for state in ordinary) == (
            expected_raw_energies[a]
        )
        scalar = scalar_invariants(ordinary)
        projected = permutation_invariants(scalar, scalar_invariants(exchange))
        minimum = min(state.left_weight + state.right_weight for state in scalar)
        assert min(state.left_weight + state.right_weight for state in projected) == minimum
        scalar_count = sum(count for state, count in scalar.items()
                           if state.left_weight + state.right_weight == minimum)
        group_count = sum(count for state, count in projected.items()
                          if state.left_weight + state.right_weight == minimum)
        assert scalar_count == expected_scalar_counts[a]
        assert group_count == expected_group_counts[a]
    assert raw_ns_vacuum_by_order() == {1: 1, 2: 1, 3: 2, 6: 2}


def weighted_multiplicity(a: int, state: State) -> Fraction:
    """Evaluate the real character sum with the trial weights 1/order."""
    ordinary, exchange = internal_traces(a, ramond=False, bound=max(state[:2]))
    coefficients = [0, 0, 0]
    for b in range(6):
        trace = exchange if b % 2 else ordinary
        residue = b * (state.left_charge + state.right_charge) % 3
        coefficients[residue] += gcd(a, b, 6) * trace[state]
    assert coefficients[1] == coefficients[2]
    # ω+ω²=-1 and the vacuum normalization has numerator 15.
    return Fraction(coefficients[0] - coefficients[1], 15)


def test_trial_weights_give_fractional_multiplicities_in_an_ordinary_trace():
    low_ns = sum(weighted_multiplicity(a, State(8, 8, q, q))
                 for a in range(6) for q in (-2, 2))
    assert low_ns == Fraction(76, 15)
    charge_one = State(24, 24, 6, 6)
    assert sum(weighted_multiplicity(a, charge_one) for a in range(6)) == Fraction(182, 3)
    group_count = 0
    for a in range(6):
        ordinary, exchange = internal_traces(a, ramond=False, bound=24)
        projected = permutation_invariants(scalar_invariants(ordinary), scalar_invariants(exchange))
        group_count += projected[charge_one]
    assert group_count == 49


def test_internal_charge_and_spin_before_gso():
    for a in range(6):
        for ramond in (False, True):
            ordinary, exchange = internal_traces(a, ramond)
            projected = permutation_invariants(
                scalar_invariants(ordinary), scalar_invariants(exchange))
            for (lh, rh, lq, rq), count in projected.items():
                assert count > 0
                assert lq % 6 == rq % 6 == 3 * ramond
                spin_parity = 0 if ramond else ((lq + rq) // 6) % 2
                assert (lh - rh) % 48 == 24 * spin_parity


def test_no_local_holomorphic_spin_seven_sixths_current():
    # A zero-momentum external NS dressing contributes a half-integer on the left.
    right_vacuum = 0
    target_weight = 56
    for a in range(6):
        ordinary, _ = internal_traces(a, ramond=False, bound=target_weight)
        for state in ordinary:
            if state.right_weight == right_vacuum:
                assert (target_weight - state.left_weight) % 24 != 0
