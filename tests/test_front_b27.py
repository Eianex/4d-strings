"""Tests for strings4d.front_b27 (notes/front-b-27.md, R1470-R1477)."""

import numpy as np
import sympy as sp

from strings4d import front_b27 as m

TRIPLET, DOUBLET = 0.4444, 0.375


def test_r1470_standard_lift_rebuilt_independently():
    h = m.standard_lift_holonomies()
    assert h["eta_character_on_I"]
    assert np.allclose(h["std_on_I"], 1, atol=1e-9)
    # numerical holonomies (roots of unity): 1e-3 separates 1 from any other root of order <= 12;
    # float noise reaches ~2.5e-5 on some BLAS builds
    assert np.allclose(h["std"], 1, atol=1e-3) and np.allclose(h["physical"], 1, atol=1e-3)
    assert sorted(h["orbit_sizes"]) == [3] * 8 + [6] * 16


def test_r1470_trace_formula_and_twisted_vectors():
    assert m.vector_count_trace_formula() == 30
    assert m.twisted_vectors_any_point() == {k: 0 for k in range(1, 6)}


def test_r1471_untwisted_decomposition():
    assert max(m.ideal_closure_errors().values()) < 1e-10
    dec = m.untwisted_decomposition()
    zero = (0.0, 0.0, 0.0, 0.0, 0.0)

    def clean(c):
        return {tuple(abs(x) for x in k): v for k, v in c.items()}
    a3 = (0.0, 0.0, 0.0, TRIPLET, 0.0)
    b3 = (0.0, 0.0, 0.0, 0.0, TRIPLET)
    for j in (1, 5):
        assert clean(dec[j]) == {a3: 9, b3: 9}
    for j in (2, 4):
        assert clean(dec[j]) == {zero: 1, a3: 9, b3: 9, (DOUBLET, DOUBLET, DOUBLET, 0.0, 0.0): 8}
    assert clean(dec[3]) == {zero: 4, (0.0, 0.0, 0.0, 1.0, 0.0): 8, (0.0, 0.0, 0.0, 0.0, 1.0): 8}
    assert sum(dec[0].values()) == 30
    o = m.untwisted_triplet_orientation()
    for blk in ("A", "B"):
        assert o[(blk, 1)] == o[(blk, 4)] == "3bar" and o[(blk, 2)] == o[(blk, 5)] == "3"


def test_r1472_family_sector():
    t = m.family_sector_tests()
    assert t["su2_pairs"] == 0 and t["tri_A"] == 0 and t["tri_B"] > 0
    assert t["(3,2)"] == 0 and t["(3,3)_AB"] == 0
    assert t["orient_B"] == (0, 3)
    p = m.plane_profile()
    assert p["F"] == {sp.Rational(1, 9): 27}
    assert p["A"] == {0: 9, sp.Rational(1, 6): 18}
    assert p["B"] == {sp.Rational(2, 9): 9, sp.Rational(1, 18): 18}


def test_r1473_no_quark_doublet_pattern_in_any_twisted_sector():
    t3 = m.theta3_subball_momenta()
    assert (t3["rank"], t3["det"]) == (12, 1024)
    s = m.sector_supports()
    assert (len(s["theta"]), len(s["theta2"]), len(s["theta3"])) == (27, 6, 73)
    for st in s.values():
        assert m.pattern_tests(st)["(3,2)"] == 0
    p2 = m.pattern_tests(s["theta2"])
    assert p2["su2_pairs"] == p2["tri_A"] == p2["tri_B"] == 0


def test_r1474_edge_test_is_not_a_criterion():
    assert m.edge_paradox_count() == 18
    toy = m.toy_d4_paradox()
    assert toy[0][2] == 0 and all(toy[c][1] == 2 and toy[c][2] > 0 for c in (1, 2, 3, 4))


def test_r1475_theta3_so8_content_and_n2_coefficient():
    c = m.theta3_so8_content()
    assert c["so8_norms"] == {1: 24, 0: 240}
    assert list(c["complements_of_8s"].values()) == [24]
    assert m.nsv_theta3_degeneracy() == 2
    assert m.n2_coefficient_so8f() == 9


def test_r1476_su2_beta_options():
    tab = m.kac_eigen_table()
    assert sum(e["dim"] for e in tab.values()) == 24
    opts = m.su2_beta_options()
    vals = {tuple(sp.Rational(x) for x in v) for v in opts.values()}
    half = sp.Rational(7, 2)
    assert vals == {(4, 2, 2), (2, 2, 2), (0, 2, 2), (half, half, half), (4, 3, 3), (3, 4, 4)}


def test_r1477_racetrack_height():
    # two su(2): equal k = 1 and b' = 3, any b1 != b2: Im T* = 16 pi Re S
    assert abs(m.racetrack_height(2.0, 1, 2, 3, 1, 4, 3) - 32 * np.pi) < 1e-9
    assert m.racetrack_height(2.0, 1, 2, 3, 1, 4, 3) > 3.3
