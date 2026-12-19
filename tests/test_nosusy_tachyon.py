"""Tests for strings4d.nosusy_tachyon (R365-R369, notes/nosusy-tachyon.md).

Fast tests take about a minute on 2 shared CPUs; the full massless supertrace of the order-12
model (R368, about 2-5 min) runs only with STRINGS4D_SLOW=1.
"""

import os
from fractions import Fraction as F

import pytest

from strings4d.nosusy_tachyon import (
    B1_NAMES,
    CHOICE_HHT,
    HALF_HALF_THIRD,
    PLANES,
    Z6II_H_DELTA,
    Z12_DELTA,
    Spec,
    _choice_key,
    all_lifts_supersymmetric,
    coprime_sector,
    gravitino_free,
    left_only_norms,
    lift_table,
    massless_supertrace,
    right_levels,
    right_minimum,
    shift_classes,
    shift_sector_norms,
    theta_level_offsets,
    trace,
    untwisted_insertion_str,
    z6ii_h_sector,
)

ZERO = F(0)


def test_r365_spin_lifts():
    # Z6-II: every Spin lift of g keeps a supercharge (the -1/2 plane absorbs (-1)^F)
    assert all_lifts_supersymmetric(PLANES["Z6II"])
    assert lift_table(PLANES["Z6II"], (1, 0, 0, 0)) == lift_table(PLANES["Z6II"], (0, 0, 0, 0))
    # Z6-I and the T4 twist: g (-1)^F keeps none (only its even powers are supersymmetric)
    assert lift_table(PLANES["Z6I"], (1, 0, 0, 0)) == {1: 0, 2: 2, 3: 4, 4: 2, 5: 0}
    assert lift_table(PLANES["T4"], (1, 0, 0, 0))[1] == 0
    # the sibling's (1/2, 1/2, 1/3): N = 0 already, and (-1)^F changes nothing
    assert lift_table(HALF_HALF_THIRD, (0, 0, 0, 0))[1] == 0
    assert all_lifts_supersymmetric(HALF_HALF_THIRD) is False


def test_r366_right_levels():
    u = Spec().u  # Z6-I with (-1)^F
    assert right_levels(u, 1)[F(-1, 6)] == {"NS": 1, "R": 0}
    assert right_levels(u, 5)[F(-1, 6)] == {"NS": 1, "R": 0}
    assert all(right_minimum(u, k) == 0 for k in (0, 2, 3, 4))
    assert right_levels(u, 3)[ZERO] == {"NS": 2, "R": 2}  # theta^3: no tachyon, Str_R = 0
    z = Spec(planes=PLANES["Z6II"]).u  # Z6-II: no negative level in any cyclic sector
    assert all(right_minimum(z, k) == 0 for k in range(6))


def test_r366_z6i_order6_tachyon_and_shift_obstruction():
    s = Spec()
    assert gravitino_free(s) and not gravitino_free(Spec(w=(0, 0, 0, 0)))
    assert theta_level_offsets(s) == {ZERO}
    r = coprime_sector(s, 1, F(-1, 6), check_words=False)
    assert r["consistent"] and r["integral"]
    assert list(r["invariant"].values()) == [1]  # one tachyon in theta (and its conjugate)
    # order-6 shifts outside B1*: delta^2 residues mod 1/3 never cancel
    a = shift_classes(B1_NAMES[0], 6)
    d = shift_classes(B1_NAMES[1], 6)
    assert {k[0] for k in a} == {F(1, 9)} and {k[0] for k in d} == {F(1, 6)}
    assert all((x + y) % F(1, 3) != 0 for x in (ZERO, F(1, 9)) for y in (ZERO, F(1, 6))
               if (x, y) != (ZERO, ZERO))


def test_r367_half_half_third_theta2_tachyon():
    s = Spec(planes=HALF_HALF_THIRD, w=(0, 0, 0, 0))
    assert right_levels(s.u, 2)[F(-1, 3)] == {"NS": 1, "R": 0}
    hk = _choice_key(CHOICE_HHT)
    assert left_only_norms(2, (ZERO,) * 6, F(1, 2), hk) == {ZERO: 1, F(1, 3): 24}
    zs = [sum(trace(s, 2, l, F(-1, 3)).values()) for l in (1, 3, 5)]  # noqa: E741
    assert all(abs(z + 1) < 1e-8 for z in zs)
    d2 = 3  # NSV degeneracy of theta^2 (det'(1 - g^2) / |I_2*/I_2| = 9)
    assert (3 * d2 + round(sum(zs).real)) // 6 == 1


def test_r368_z12_theta_sectors_tachyon_free():
    s = Spec(delta=Z12_DELTA, order=12)
    assert theta_level_offsets(s) == {ZERO}
    assert gravitino_free(s)
    assert shift_sector_norms(s) == {}  # B1 + 6 delta: no norm <= 2 (stays rootless)
    assert [k for k in range(12) if right_minimum(s.u, k) < 0] == [1, 5, 7, 11]
    t = coprime_sector(s, 1, F(-1, 6), check_words=False)
    assert t["consistent"] and t["integral"] and t["invariant"] == {}
    m = coprime_sector(s, 1, ZERO, check_words=False)
    assert m["consistent"] and m["integral"]
    inv = m["invariant"].values()
    assert sum(v for v in inv if v > 0) == 40 and -sum(v for v in inv if v < 0) == 20


def test_r368_untwisted_insertion_crosscheck():
    s = Spec()
    assert abs(sum(trace(s, 0, 1, ZERO).values()) - untwisted_insertion_str(s, 1)) < 1e-8
    assert abs(untwisted_insertion_str(s, 3)) < 1e-9


def test_r369_z6ii_times_z2():
    good = [z6ii_h_sector(k, Z6II_H_DELTA) for k in range(6)]
    assert all(not r["candidates"] for r in good)
    assert all(r["offsets"] == {ZERO} for r in good[1:])
    bad = z6ii_h_sector(0, (ZERO, F(1, 2), ZERO, ZERO, ZERO, ZERO))
    assert bad["candidates"] == [F(-1, 2)]


@pytest.mark.skipif(os.environ.get("STRINGS4D_SLOW") != "1",
                    reason="a few minutes on 2 shared CPUs (STRINGS4D_SLOW=1)")
def test_r368_massless_supertrace_slow():
    assert massless_supertrace(Spec(w=(0, 0, 0, 0)))["nB_minus_nF"] == 0
    assert massless_supertrace(Spec())["nB_minus_nF"] == 0
    r = massless_supertrace(Spec(delta=Z12_DELTA, order=12))
    assert r["nB_minus_nF"] == 48
