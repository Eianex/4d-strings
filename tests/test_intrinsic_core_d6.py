"""R165-R168: the D = 6 branch without F (intrinsic-4D chain, astra's #130 continued).
See notes/intrinsic-core-d6.md. Exact arithmetic. Only the primes 2 and 3."""

from fractions import Fraction as F

from strings4d.frame_shapes import fixed_points, order
from strings4d.intrinsic_core_d6 import (
    a2prime_dimension,
    carrier_census,
    d6_left_shapes,
    frame_from_traces,
    in_gso_group,
    labelled_symmetries,
    left_untwisted_sectors,
    lg_exponents,
    one_prime_fidelity_survivors,
    p1_total_census,
    spectral_flow_weight,
    twining_frames,
    twining_index,
)

SIX_A = {1: 2, 2: 2, 3: 2, 6: 2}
SIX_CARRIERS = [(1, 6, 22), (1, 10, 10), (2, 4, 10), (4, 4, 4), (1, 1, 2, 10), (1, 1, 4, 4)]


def test_d6_left_shapes_and_fidelity():
    """R165: P1 shapes with m_1 >= 4 (A3 on W allows D = 6) and their left-untwisted sectors."""
    sh = d6_left_shapes()
    assert sorted(tuple(sorted(s.items())) for s in sh) == [
        ((1, 4), (2, 2), (4, 4)), ((1, 6), (3, 6)), ((1, 8), (2, 8)), ((1, 24),)]
    unt = {order(s): left_untwisted_sectors(s) for s in sh}
    assert unt == {1: [1, 2, 3, 4, 5], 2: [2, 4], 3: [3], 4: [4, 8]}
    # every one of them violates F, and 6A itself (m_1 = 2) satisfies it
    assert all(unt.values()) and left_untwisted_sectors(SIX_A) == []
    assert all(fixed_points(s) >= 4 for s in sh)


def test_p1_for_the_whole_twist_is_f():
    """R165: P1 read with the order of the whole twist, lcm(N_L, 6), leaves only 6A."""
    assert p1_total_census(6) == [SIX_A]


def test_right_side_c6_is_k3():
    """R166: at c = 6 the spectral-flow operator has h = 1 (a current: N = 4), and the six
    Gepner carriers have Witten index 24 (K3, not T^4)."""
    assert spectral_flow_weight(F(6)) == 1 and spectral_flow_weight(F(9)) == F(3, 2)
    for lv in SIX_CARRIERS:
        ks = lg_exponents(lv, 2)
        assert twining_index(ks, [F(0)] * len(ks)) == 24


def test_twining_formula_on_symplectic_automorphisms():
    """Validation: Nikulin/Mukai traces 8, 6, 4, 2 and the full 6A trace vector."""
    q = [4, 4, 4, 4]
    assert twining_index(q, [F(1, 2), F(1, 2), 0, 0]) == 8
    assert twining_index(q, [F(1, 4), F(3, 4), 0, 0]) == 4
    assert twining_index([3] * 6, [F(1, 3), F(2, 3), 0, 0, 0, 0]) == 6
    sextic = lg_exponents((4, 4, 4), 2)
    assert sextic == [6, 6, 6, 2]
    tr = [twining_index(sextic, [F(k, 6), F(-k, 6) % 1, 0, 0]) for k in range(1, 7)]
    assert tr == [2, 6, 8, 6, 2, 24] and frame_from_traces(tr) == SIX_A


def test_carrier_census_c6():
    """R166: S keeps all six; det g = 1 keeps four; faithful order 6 keeps two."""
    cen = carrier_census(6)
    assert cen["channel"] == cen["S"] == SIX_CARRIERS
    assert cen["det"] == [(1, 6, 22), (1, 10, 10), (2, 4, 10), (4, 4, 4)]
    assert cen["faithful"] == [(1, 10, 10), (4, 4, 4)]


def test_twining_frames_of_the_label_symmetry():
    """R166: det-one label symmetries act on the 24 RR ground states as 6A (faithful) or as
    1^8 2^8 (order-3 part inside the GSO group)."""
    two_a = ((1, 8), (2, 8))
    six_a = tuple(sorted(SIX_A.items()))
    for lv in SIX_CARRIERS:
        det_frames = {(fa, fr) for det, fa, fr in twining_frames(lv) if det}
        if lv in [(1, 10, 10), (4, 4, 4)]:
            assert det_frames == {(True, six_a), (False, two_a)}
        elif lv in [(1, 6, 22), (2, 4, 10)]:
            assert det_frames == {(False, two_a)}
        else:
            assert det_frames == set()


def test_carrier_census_c9_survives():
    """R166 control: the refinement does not touch D = 4 (95 -> 94 -> 82 -> 48)."""
    cen = carrier_census(9)
    assert [len(cen[k]) for k in ("channel", "S", "det", "faithful")] == [95, 94, 82, 48]


def test_principles():
    """R167: A2' on the right K3 gives D = 4 for both surviving carriers; F cannot be weakened to
    one prime."""
    assert a2prime_dimension((1, 10, 10)) == {4}
    assert a2prime_dimension((4, 4, 4)) == {4}
    one = one_prime_fidelity_survivors()
    assert {order(s) for s in one["2"]} == {2, 4}
    assert {order(s) for s in one["3"]} == {3}


def test_unfaithful_carriers_have_order_three_part_in_the_gso_group():
    """R166: in (1,6,22) and (2,4,10) every det-one label symmetry has g^2 in <J>."""
    for lv in [(1, 6, 22), (2, 4, 10)]:
        ks = lg_exponents(lv, 2)
        dets = [ph for _, ph, det, _ in labelled_symmetries(lv, 2) if det]
        assert dets and all(in_gso_group(ks, [(2 * p) % 1 for p in ph]) for ph in dets)
