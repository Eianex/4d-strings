"""Tests for strings4d.front_b31 (notes/front-b-31.md, R1710-R1717).

Fast tests take about 2 minutes with one CPU (the six sectors of the exact engine at V_W, the Lie
algebra at V_W and the theta^3 momenta). The comparison of the chiral index at the base point,
P* and V_W needs STRINGS4D_SLOW=1 (about 4 minutes more)."""

import os
from fractions import Fraction as Fr

import pytest

from strings4d import front_b28 as b28
from strings4d import front_b31 as m

HALF = Fr(1, 2)


def test_r1710_engine_at_vw_full_spectrum():
    assert m.orbifold_at().closure_defect([(3, 0), (3, 1), (1, 3), (2, 3)]) < 1e-9
    assert m.census() == {0: (22, 64, 64, 84), 1: (0, 81, 0, 81), 2: (0, 18, 18, 36),
                          3: (0, 55, 55, 110), 4: (0, 18, 18, 36), 5: (0, 0, 81, 81)}
    assert m.index_profile() == {(1, 5): {3: 27, -3: 27}, (3,): {1: 9, -1: 9}}
    assert m.u1_anomalies() == (0, 0)


def test_r1711_colour_content_at_vw_has_no_chiral_antitriplet():
    c = m.colour_chiral_content()
    assert c["theta_triplets"] == 27 and c["theta_mult3"]
    assert c["theta2_vectorlike"] and c["theta3_singlets"]
    # root states: gauginos 8 + 2, the colour 10 (8 roots + 2 oscillators) at phase -1/3, and the
    # zero-I-weight roots of D4_W + D4_W' (2 per theta eigenvalue)
    assert c["untwisted_phase_counts"] == {Fr(0): 10, Fr(2, 3): 10, Fr(5, 6): 2, HALF: 2}
    assert m.chiral_antitriplets() == 0
    t3 = m.theta3_at()
    assert t3["count"] == 79 and t3["norms"] == {1: 78, 0: 1}
    assert t3["blocks"][0] == {0.0: 79}


def test_r1713_root_blocks_and_w_cartan():
    rb = m.root_blocks()
    blocks = rb["blocks"]
    assert [b["size"] for b in blocks] == [24, 24, 24]
    assert blocks[0]["theta_to"] == [0] and blocks[0]["zero_I"] == 24
    assert blocks[1]["theta_to"] == [2] and blocks[2]["theta_to"] == [1]
    assert blocks[1]["classes"] == [(0, 0, 0, 0)] and blocks[1]["zero_I"] == 6
    assert rb["theta2_angles"] == [0, 0, Fr(1, 3), Fr(2, 3)] and rb["theta2_fixed_roots"] == 0
    split = m.w_coroot_split()
    assert len(split) == 6
    for pc, pr in split:
        assert abs(pc - 4 / 3) < 1e-3 and abs(pr - 2 / 3) < 1e-3


def test_r1713_i_currents_alone_give_fractional_weights():
    nw = m.naive_i_weights()
    assert all(x.denominator == 1 for h in nw[0] for x in h)
    assert any(x.denominator == 2 for h in nw[5] for x in h)
    assert any(x.denominator == 2 for h in nw[3] for x in h)


def test_r1714_w_multiplets_and_anomaly_budget():
    pat = m.w_patterns()
    assert pat[5] == {(1, (3,), None): 18, (3, (3, 3, 3), "3"): 3}
    assert pat[3] == {(1, (1,), None): 3, (3, (1, 2, 2), "3bar"): 6,
                      (7, (2, 2, 2, 2, 2, 2, 10), None): 1}
    assert pat[2] == {(1, (3,), None): 6} and pat[4] == {(1, (3,), None): 6}
    b = m.w_anomaly_budget()
    assert b["theta5"] == 9 and b["theta3_triangles"] == -6
    assert b["theta3_open"] == [(7, (2, 2, 2, 2, 2, 2, 10))]
    assert b["needed_from_open"] == -3


def test_r1715_hypercharge_in_i_span():
    fam = m.family_u1_values()
    assert len(fam[5]) == 3 and len(set(fam[5])) == 3          # three different family charges
    assert m.x_on_quarks_forced_zero()
    lep = m.lepton_x_search()
    assert lep["max_leptons"] == 2 and lep["theta3_triangles"] == 6
    assert lep["theta2_antitriplets"] == 6 < lep["needed_antiquarks"]


@pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="slow: two more engine spectra")
def test_r1712_chiral_index_same_at_base_pstar_vw_slow():
    ref = m.chiral_index(None)
    assert m.chiral_index(b28.V_PSTAR) == ref
    assert m.chiral_index() == ref
