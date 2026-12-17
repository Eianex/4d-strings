"""Tests for front A-sixth (notes/front-a-sixth.md, R1600-R1608). The fast ones take about 15 s;
the exact Z6/Z12 partition functions and the model-B spectrum need STRINGS4D_SLOW=1 (minutes)."""
import os
from fractions import Fraction as Fr

import pytest

from strings4d import front_a5 as f
from strings4d import front_a_sixth as s

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="slow")


def test_r1600_the_sixth_is_a_z2_anomaly():
    # V^2 = 1/6 mod 1/3: the order-2 subgroup <g^3> (1/2 sector) fails, the order-3 one is fine
    for k in range(3):
        sp_ = s.anomaly_split(Fr(1, 6) + Fr(k, 3))
        assert sp_[2] == Fr(1, 2) and sp_[3] == 0 and sp_[6] == Fr(1, 2)
    # as a Z12 element the same norm is consistent in every cyclic subgroup
    assert all(x == 0 for x in s.anomaly_split(Fr(1, 6), 12).values())
    # the hypercharge element exp(2 pi i Y) itself carries the 1/6: Y^2 = 1/2 + 1/3 = 5/6
    norms = s.sm_element_norms()
    assert norms[f.hypercharge_element()] == 24
    assert sorted(norms.values()) == [0] * 6 + [24] * 6


@SLOW
def test_r1600_engine_z2_anomaly():
    d = s.sector_anomaly()
    assert d["Z2"] > 1 and d["Z6"] > 1 and d["Z3"] < 1e-10


def test_r1601_order12_census():
    for name in ("P1", "P2"):
        c = s.order12_census(name)
        assert {k for k in c if k[0] == 6} == {(6, 24, "odd")}       # R1295: always 1/6 off
        ok = {k: v for k, v in c.items() if k[0] == 12 and k[1] % 24 == 0}
        assert ok == {(12, 0, "mixed"): 279936, (12, 24, "mixed"): 279936}
    for a5, d4 in s.Z12_REPS.values():
        assert f.fast_order("d4", a5, d4) == 12 and s.z12_level_matched(a5, d4)
        assert f.orthogonal_to_plane("d4", a5, d4) and f.sm_pattern(a5[3]) is not None
    assert len(s.sm_block_classes()) == 48


@SLOW
def test_r1601_z12_models_are_consistent():
    for key in ("P1_0", "P2_24"):
        r = s.z12_report(*s.Z12_REPS[key])
        assert r["closure"] < 1e-10 and r["N"] == 1 and r["tachyons"] == 0
        assert r["Q"] == 0
        assert r["per_sector"][6] == {"(1,2)": 2, "(3,2)": 1, "(3b,2)": 1}


@SLOW
def test_r1608_kneser_neighbour_is_a5_4_d4_again():
    r = s.neighbour_roots(*s.Z12_REPS["P1_0"])
    # 144 roots = Coxeter number 6 (A5^4 D4 or D4^6); the 128 old ones contain A5^3, so A5^4 D4
    assert r == {"W^2": 132, "old": 128, "new": 16}


@SLOW
def test_r1602_z12_scan_sample():
    classes = s.sm_block_classes()
    for key in sorted(classes)[:3]:
        a5, d4 = s.shortest_completion("P1", classes[key])
        r = s.z12_report(a5, d4, closure=False)
        assert r["N"] == 1 and r["Q"] == 0 and r["net"] == {"(1,1)": 138}


def test_r1603_dead_ends():
    assert s.right_shift_is_conjugation() == 12                 # (1 - theta_R) invertible
    scan = s.plane_scan_p1(bound=2)
    glued = [p for p in scan if p[2]]
    assert {p[0] for p in glued} == {(-2, 0, 1, 1), (0, -2, 1, 1), (0, 2, 1, 1), (2, 0, 1, 1)}
    assert all(p[3] == 0 for p in glued)                         # no level-matched lift
    assert any(p[3] for p in scan) and all(not p[2] for p in scan if p[3])
    assert not s.d4_has_a2_plus_a1()                             # D4^6 cannot hold SU(3) x SU(2)
    for name in ("P1", "P2"):
        shape = s.frame_shape(name)
        assert shape == {1: 2, 2: 2, 3: 2, 6: 2}
        assert all(s.balanced(shape).values())


def test_r1604_k_y_ladder():
    assert s.k_y_formula(2, 0) == Fr(5, 3)                       # SU(5): Z is a root
    assert s.k_y_formula(6, 1) == Fr(25, 3)                      # model B
    assert s.k_y_formula(4, 2) == 3                              # front-a-6 reading
    lad = s.k_y_ladder()
    assert lad[0][:2] == [Fr(5, 3), Fr(17, 3)] and lad[1][:3] == [Fr(1, 3), Fr(13, 3), Fr(25, 3)]
    for h, ks in lad.items():
        for k in ks:
            assert (k - Fr(5, 3) + Fr(4 * h, 3)) % 4 == 0           # k_Y = 5/3 - 4h/3 mod 4
            assert (k / 2) % Fr(1, 3) == Fr(1, 6)                     # always the sixth


def test_r1605_charge_vector_in_the_lattice():
    y = s.y_cartesian_b()
    assert 2 * sum(x * x for x in y) == Fr(25, 3)
    bare = s.charge_vector_report(s.charge_vector(y, 1, {}))
    assert not bare["in_L*"] and not bare["in_L"]
    rep = s.charge_vector_report(s.charge_vector(y, 1, {"b4": 2}))
    assert rep == {"in_L*": True, "in_L": True, "Z^2": 6, "Z.V": 0}
    assert s.hidden_charge_search(y) == [(1, {"b4": 2}, 6)]
    assert 2 * sum(x * x for x in s.Y_3) == 3
    assert s.hidden_charge_search(list(s.Y_3)) == [(2, {"b2a": 1, "b3": 1}, 4)]


@SLOW
def test_r1606_the_72_fractional_states():
    a5 = (f.sm_block_vector(s.SM_ELEMENT_B), f.Z6, f.Z6, f.Z6)
    r = f.full("diagonal", a5, s.D4_B)
    fr = s.fractional_states(r["per_sector"], f.surviving_roots("diagonal", a5, s.D4_B))
    assert fr["total"] == 72 and fr["by_sector"] == {3: 27, 5: 45}
    assert fr["by_charge"] == {Fr(1, 3): 24, Fr(-1, 3): 24, Fr(2, 3): 12, Fr(-2, 3): 12}
    # every one is an SU(2) singlet and a triplet or antitriplet of the hidden SU(3) of block 4
    for (_, j, labs), _n in fr["reps"].items():
        assert j == 0 and labs[2] in ((1, 0), (0, 1))
    in_f_triplets = sum(k for (_, _, labs), (k, _) in fr["reps"].items() if labs[3] != (0, 0))
    assert in_f_triplets == 27
