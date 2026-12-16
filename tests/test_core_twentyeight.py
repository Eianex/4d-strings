"""Tests for core_twentyeight (notes/core-28.md, R550-). Fast subset (frozen E7-point data)."""

from __future__ import annotations

from fractions import Fraction as F

import numpy as np

from strings4d import core_twentyeight as c


def test_r550_data_and_h_momenta():
    """347 chiral multiplets at the E7 point; H-momenta of the sectors; textbook Z6-II cubics
    pass the exact H rule, theta^2 theta^2 theta^2 does not."""
    d = c.data()
    assert len(d["labels"]) == 347
    assert c.r_b(1) == (F(1, 6), F(1, 3), F(1, 2))
    assert c.r_b(2) == (F(1, 3), F(2, 3), F(0))
    assert c.r_b(3) == (F(1, 2), F(0), F(1, 2))
    assert c.r_b(4) == (F(2, 3), F(1, 3), F(0))
    assert c.r_b(0, 2) == (0, 1, 0)
    ok = [([0, 0, 0], [c.r_b(0, 1), c.r_b(0, 2), c.r_b(0, 3)]),
          ([1, 2, 3], [c.r_b(1), c.r_b(2), c.r_b(3)]),
          ([0, 2, 4], [c.r_b(0, 3), c.r_b(2), c.r_b(4)]),
          ([0, 3, 3], [c.r_b(0, 2), c.r_b(3), c.r_b(3)]),
          ([1, 1, 4], [c.r_b(1), c.r_b(1), c.r_b(4)])]
    for ks, rbs in ok:
        assert c.h_rule(ks, rbs)
    assert not c.h_rule([2, 2, 2], [c.r_b(2)] * 3)
    assert not c.h_rule([0, 0, 0], [c.r_b(0, 1)] * 3)
    # quartic: one picture-changing unit, only in a plane with >= 3 twisted fields
    assert c.h_rule([1, 1, 2, 2], [c.r_b(1), c.r_b(1), c.r_b(2), c.r_b(2)])


def test_r551_fi_singlets_impossible_exact():
    """FI cancellation with singlets of all of g0 is impossible: exact Farkas certificate."""
    f = c.farkas_certificate()
    assert f["ok"] and f["n_candidates"] == 42


def test_r551_rounding_artefact_and_family_vacuum():
    """Keeping su(3)_c x su(3)_F x su(2)_L the FI term CAN be cancelled (R524 said no: its LP
    used charges rounded to 6 decimals). The vacuum below (6 hidden-su(2) doublets, weights
    12) is exactly D-flat, conflict-free, F-flat to degree 8 with the H rule and keeps
    su(3)_c x su(3)_F x su(2)_L."""
    vevs = [3, 9, 35, 305, 309, 329]
    chk = c.exact_check(vevs, np.full(6, 12.0))
    assert chk["exact"]
    assert not c.conflicts(vevs)
    assert all(c.irrep_type(c.data()["labels"][i])[c.COLOUR] == "1" for i in vevs)
    assert not c.f_sources(vevs, 8, "H")
    u = c.unbroken(vevs)
    assert u["factors"][c.COLOUR][1] == 3 and u["factors"][c.FAMILY][1] == 3
    assert u["factors"][c.SU2L][1] == 1


def test_r550_cubics_survive_h_rule():
    """The cubic sources that killed R524's conflict-free vertices are E1 E2 E3, E3 T2 T4,
    T1 T2 T3 and E2 T3 T3 terms: they pass the H-momentum rule (no artefact)."""
    d = c.data()
    ks = [int(k) for k in d["sector"]]
    e = {j: next(i for i in range(len(ks)) if ks[i] == 0 and d["plane"][i] == j)
         for j in (1, 2, 3)}
    assert c.h_rule([0, 0, 0], [c.r_b(0, j) for j in (1, 2, 3)])
    assert e[1] != e[2]
