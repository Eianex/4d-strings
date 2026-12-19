"""Tests for strings4d.front_b30 (notes/front-b-30.md, R1700-R1707).

Fast tests take about 2 minutes with one CPU (the Lie algebra at P* and two sectors of the exact
engine); the scan of the locus B^2 needs STRINGS4D_SLOW=1 (about 4 minutes)."""

import os
from fractions import Fraction as Fr

import pytest

from strings4d import front_b27 as b27
from strings4d import front_b30 as m

HALF = Fr(1, 2)


def test_r1700_theta2_sector_is_vectorlike():
    s = m.twisted_summary()
    assert s["theta_charges"] == 27
    assert s["theta_profile"] == {((-HALF, 3),): 27}          # one helicity, multiplicity D_1 = 3
    assert s["theta2_charges"] == 6
    assert s["theta2_profile"] == {((-HALF, 3), (HALF, 3)): 6}
    assert s["theta2_vectorlike"] and s["theta2_same_left"]


def test_r1701_untwisted_28_is_8_10_10bar():
    u = m.untwisted_su3f()
    assert u["theta_invariance_error"] < 1e-8
    sp_ = u["spaces"]
    assert set(sp_) == {0, 2, 4}
    assert sp_[0][0] == 8 and abs(sp_[0][1] - 1) < 1e-3 and sp_[0][2] < 1e-3
    for j in (2, 4):
        assert sp_[j][0] == 10 and abs(sp_[j][1] - 2) < 1e-3 and sp_[j][2] < 1e-3


def test_r1701_pauli_triplets_and_cubic_index():
    for sign in (1, -1):
        rho, err = m.pauli_triplet(sign)
        assert rho.shape == (8, 3, 3) and err < 1e-8
    r = m.cubic_index_ratios()
    for sign in (1, -1):
        for j in (2, 4):
            assert abs(abs(r[sign][j]) - 27) < 1e-3
        assert r[sign][2].real * r[sign][4].real < 0          # 10 and 10bar
    assert r[1][4].real * r[-1][4].real < 0                    # the two Pauli triplets are 3, 3bar


def test_r1702_theta3_at_pstar_is_su3f_singlet():
    t = m.theta3_pstar()
    assert t["rank_M3"] == 16 and t["rank_X"] == 14
    assert t["count"] == 247 and t["norms"] == {1: 246, 0: 1}
    assert t["D4F_norms"] == {0: 247}


def test_r1703_su3f_anomaly_cancels_27_against_10bar():
    a = m.su3f_anomaly()
    parts, total = a[1]
    assert parts == {"theta": 27, "untwisted": -27, "theta2_theta4": 0, "theta3": 0}
    assert total == 0
    assert a[-1][1] == 54


def test_r1704_locus_point_has_su3w_and_three_33():
    p = m.locus_point()
    assert p["n_roots"] == 72 and p["dim"] == 22 and p["derived"] == 16
    assert p["dim0"] == 14 and p["derived0"] == 8 and p["su3F"] == 1
    assert p["lone_su2"] == [] and len(p["hexagons"]) == 1
    assert set(p["hexagons"][0]) == set(b27._root_weights()["B"])
    assert p["triangles"] == [3]
    tri = m.theta_triangles(p["hexagons"][0])
    assert len(set().union(*tri)) == 9                        # 3 x (3, 3); 18 x (3, 1) remain
    st2 = b27.sector_supports()["theta2"]
    assert not any(b27._add(q, w) in st2 for q in st2 for w in p["hexagons"][0])


def test_r1705_no_linear_hypercharge():
    h = m.hypercharge_search()
    assert h["tried"] == 120 and h["solutions"] == 0
    for w in b27._root_weights()["B"]:
        assert len(m.doublets(w)) == 3


def test_r1706_family_structure():
    f = m.family_structure()
    assert f["values_per_plane"] == [3, 3, 3] and f["product"]


@pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="slow: class-0 window + scan")
def test_r1704_scan_su3f_locus_slow():
    sub = {w for v in b27._root_weights().values() for w in v}
    res = m.scan_su3f_locus(1, 8)
    assert len(res) == 8
    assert all(p["su3F"] == 1 and p["lone_su2"] == [] for p in res)
    assert all(set(w) <= sub for p in res for w in p["hexagons"])
    assert any(3 in p["triangles"] for p in res)
