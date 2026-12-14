"""Exact character inversion and oscillator factors for the neutral channel."""

from fractions import Fraction

from strings4d.mixed_six_neutral import projection, shifted_shell
from strings4d.mixed_six_ward import (
    admissible_ground_multiplicities,
    projected_ward_squared,
    ward_orbit_signs,
)
from strings4d.mixed_six_z6ii import symmetric_block_norm


def test_ground_character_from_six_projected_states():
    counts = admissible_ground_multiplicities(6)
    assert counts == ((0,1,1),(1,1,0))
    assert {n3 for _,n3,_ in counts} == {1}
    assert not admissible_ground_multiplicities(5)


def test_same_sign_ward_terms_and_optimal_strength():
    ground, oscillator, total = ward_orbit_signs()
    assert tuple(a*b for a,b in zip(ground,oscillator,strict=True)) == total
    for p,norm in shifted_shell((1,1,1)):
        minus_norm = norm-symmetric_block_norm(projection(p))
        assert minus_norm == Fraction(1,3)
        assert projected_ward_squared(minus_norm) == Fraction(4,3)


def test_opus_phase_trace_reconstruction_at_p_zero():
    from cmath import exp, pi

    from strings4d.mixed_six_ward import ground_character_from_first_trace

    # Charge-resolved coefficient at (-5/12, 1/12), before the oscillator.
    trace = complex(-0.5000000008970152,-0.8660254030944258)
    z = exp(2j*pi/6)
    assert abs(trace-z**4) < 2e-9
    assert ground_character_from_first_trace(trace) == (0,1,1)
    assert ground_character_from_first_trace(trace.conjugate()) == (1,1,0)
