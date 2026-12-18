"""Tests for strings4d.front_b33 (notes/front-b-33.md, R1730-R1736).

Fast tests take about 1 minute with one CPU (the lattice pieces). The exact-engine tests (cyclic
closure, the theta^2 sector under G, the naive seed, the Yukawa channels) take about 4 minutes
more and need STRINGS4D_SLOW=1."""

import os
from fractions import Fraction as Fr

import pytest

from strings4d import front_b12 as f12
from strings4d import front_b33 as m

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="slow")
HALF = Fr(1, 2)


def test_r1730_sign_involutions_never_rotate_the_half_plane_alone():
    p = m.pieces()
    assert p["identity"] and p["rank"] == 28
    c = m.involution_census()
    assert c["n"] == 32
    assert not c["wr_separate"]                       # 1/6- and 1/2-planes flip together
    assert set(c["by_right"]) == {(1, 1, 1), (1, -1, 1), (-1, 1, -1), (-1, -1, -1)}
    assert c["separating_helicities"] == {(-1, 1, -1): 8}     # only theta^3_R
    assert sorted(c["generators"]) == sorted([("B10", "K0"), ("B11", "B12", "K1", "K2"), ("H",),
                                              ("WL60", "WLm0"), ("WR1", "WR3")])


def test_r1731_k_is_theta3_on_the_left():
    k = m.k_checks()
    assert all(k.values()), k


def test_r1735_heisenberg_yukawa_is_unique_and_rank_three():
    h = m.heisenberg_yukawa()
    assert len(h) == 9
    assert all(v == {"dim": 1, "ranks": [3]} for v in h.values())
    assert f12.heisenberg_invariants((1, 2, 0)) == 1


def test_r1735_right_twists_and_h_momentum():
    assert m.right_twist_triples() == [(1, 2, 3), (1, 5, 0), (4, 2, 0), (4, 5, 3)]
    assert ((1, 2), 3) in f12.h_momentum_channels()[(1, 2, 3)]


@SLOW
def test_r1731_cyclic_subgroups_close_slow():
    assert m.engine(1).closure_defect() < 1e-6
    assert m.engine(2).closure_defect() < 1e-6


@SLOW
def test_r1732_theta2_becomes_chiral_slow():
    g = m.chirality_summary(m.theta2_sector())
    assert g["charges"] == 6 and g["single_helicity"] == 6
    assert g["by_helicity"] == {HALF: 4, -HALF: 2}
    assert g["multiplicities"] == [3] and g["fermions"] == 18 and g["scalars"] == 18
    z6 = m.chirality_summary(m.theta2_sector_z6())
    assert z6["charges"] == 6 and z6["single_helicity"] == 0 and z6["fermions"] == 36


@SLOW
def test_r1734_naive_seed_is_consistent_but_wrong_slow():
    s = m.seed_support_test()
    assert s["closure_theta"] < 1e-6 and s["closure_theta3"] < 1e-6
    assert s["orbit_sizes"] == (48, 6)
    assert s["outside"] > 0 and s["inside"] < s["cyclic_keys"]


@SLOW
def test_r1735_yukawa_channels_slow():
    y = m.yukawa_channels()
    assert y["helicity"] == -HALF and y["n_q"] == 27 and y["n_uc"] == 2
    assert y["channels"] == 14 and y["antiquarks_coupled"] == 2 and y["quarks_coupled"] == 12
