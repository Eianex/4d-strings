"""Tests for strings4d.front_b32 (notes/front-b-32.md, R1720-R1727).

Fast tests take about 1 minute with one CPU; the model B sector table (about 30 s more, the full
front-a-5 spectrum) needs STRINGS4D_SLOW=1."""

import os
from fractions import Fraction as Fr

import pytest

from strings4d import front_b32 as m

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="slow")
HALF = Fr(1, 2)


def test_r1720_heisenberg_charge_is_sector_mod_3():
    h = m.heisenberg_charges()
    assert h["order3"] and h["no_fixed_vector"] and h["1+t+t2=0"] and h["integral"]
    assert h["multiplier"] == {1: 1, 2: 2, 4: 1, 5: 2}
    assert h["pairing_nonzero"]
    assert h["det(1-theta^3)"] == 0                     # theta^3 = 1 on H: no fixed points


def test_r1721_only_theta_carries_chiral_fixed_points_in_z6ii():
    tab = m.sector_table(m.Z6_II)
    assert tab[1]["helicities"] == (HALF,) and tab[5]["helicities"] == (-HALF,)
    for k in (0, 2, 3, 4):
        assert tab[k]["helicities"] == (-HALF, HALF)
    assert tab[2]["fixed_planes"] == (2,) and tab[4]["fixed_planes"] == (2,)   # the 1/2-plane
    assert tab[3]["fixed_planes"] == (1,)                                      # the 1/3-plane
    assert [tab[k]["heisenberg"] for k in range(6)] == [0, 1, 2, 0, 1, 2]
    c = m.chiral_fixed_point_charges(m.Z6_II)
    assert c["by_sector"] == {1: 1, 5: 1} and c["charges"] == [1]
    assert not m.chiral_antitriplet_possible(m.Z6_II)


def test_r1721_z6i_has_both_heisenberg_charges():
    c = m.chiral_fixed_point_charges(m.Z6_I)
    assert c["single_helicity"] == [1, 2, 4, 5]
    assert c["by_sector"] == {1: 1, 2: 2, 4: 2, 5: 1}
    assert m.chiral_antitriplet_possible(m.Z6_I)
    assert m.sector_table(m.Z6_I)[2]["helicities"] == (HALF,)   # same helicity as theta (R1443)


def test_r1722_so8_reps_have_triality_zero():
    s = m.so8_triality_check()
    assert s["hom_error_vector"] < 1e-9 and s["hom_error_spinor"] < 1e-9
    assert s["lambda2"] == {1.0: 8, 2.0: 20}             # 28 = 8 + 10 + 10bar (C2 = 1, 2, 2)
    assert abs(s["centre_on_3"] - complex(-0.5, 3 ** 0.5 / 2)) < 1e-3   # omega on the 3
    assert s["centre_on_8v_error"] < 1e-3
    assert s["centre_on_spinors_error"] < 1e-3            # 8_s, 8_c: triality 0 too
    assert s["spinors_commute_with_chirality"] < 1e-9


def test_r1723_triality_zero_anomalies_divisible_by_9():
    assert (m.su3_anomaly(1, 0), m.su3_anomaly(2, 0), m.su3_anomaly(3, 0)) == (1, 7, 27)
    assert m.su3_anomaly(1, 1) == 0 and m.su3_anomaly(0, 3) == -27
    r = m.triality_zero_anomalies(9)
    assert r["formula_ok"] and r["all_div_9"] and len(r["anomalies"]) == 34
    # and conversely: a non-zero triality never gives a multiple of 9 here
    assert all(m.su3_anomaly(p, q) % 9 for p in range(8) for q in range(8) if (p - q) % 3)


def test_r1724_sector_triality_matches_the_computed_leech_spectrum():
    assert m.sector_triality(m.Z6_II) == {0: 0, 1: 1, 2: 2, 3: 0, 4: 1, 5: 2}
    d = m.leech_colour_by_sector()
    assert d["theta2_conjugate"] and d["D_squared"] == 9
    assert d["untwisted_28"] == {0: (8, 1.0), 2: (10, 2.0), 4: (10, 2.0)}


def test_r1727_yukawa_triple_is_one_sixth_one_third_one_half():
    assert m.yukawa_sector_triples() == [(1, 2, 3), (3, 4, 5)]


@SLOW
def test_r1726_model_b_has_a_chiral_one_third_sector_slow():
    r = m.model_b_sector_colour()
    assert r["N"] == 1 and r["closure"] < 1e-10
    s2 = r["per_sector"][2]
    assert s2.get("(3b,2)") == 3                       # the three quark doublets
    assert s2.get("(3b,1)", 0) + s2.get("(3,1)", 0) > 0
    assert r["per_sector"][1] == {}
