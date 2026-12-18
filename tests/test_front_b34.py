"""Tests for strings4d.front_b34 (notes/front-b-34.md, R1740-R1747).

Fast tests (about 30 s with one CPU) check the Bakalov-Kac ground-state data: the lift of
(1 - sigma)^-1 (k - 1) alpha, the half-integral symmetric form Phi, the 64 / 1024 refinements and
the defects. The exact-engine tests (support tests, orbit closure, integrality, the twelve-sector
spectrum) need STRINGS4D_SLOW=1 (about 5 min more)."""

import os
from fractions import Fraction as Fr

import pytest

from strings4d import front_b34 as m

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="slow")
HALF = Fr(1, 2)


def test_r1740_twisted_ground_state_data():
    for a, n_eps, idx, d2 in ((1, 64, 1728, 9), (3, 1024, 1024, 4)):
        td = m.twist_data(a)
        assert td["lift_exists"] and td["well_defined"]
        assert td["symmetric"] and td["half_integral"]
        assert len(td["eps"]) == n_eps and td["l0_index"] == idx
        assert td["defect2"] == d2
    assert m.EPS1 in m.twist_data(1)["eps"] and m.EPS3 in m.twist_data(3)["eps"]


def test_r1740_families_never_split():
    f = m.fixed_points_untouched()
    assert f["k_trivial_on_H"]
    assert f["defect2_Gamma_prime"] == 1 and f["defect2_theta"] == 9
    assert f["defect2_theta3"] == 4


def test_r1740_phase_is_quadratic_not_constant():
    ph = m.ground_phase(1, m.EPS1)
    vals = set(ph.values())
    assert len(ph) == 1728
    assert len(vals) == 2 and (vals == {0, 2} or vals == {1, 3})   # c(p) = +-c0, both signs


@SLOW
def test_r1741_support_scan_theta_slow():
    sc = m.support_scan()
    passing = {e: v for e, v in sc.items() if v[1] == 0}
    assert len(passing) == 8
    assert sorted(v[0] for v in passing.values()) == [0, 0, 0, 0, 6, 6, 6, 6]
    assert sc[m.EPS1] == (6, 0)
    naive = [v for v in sc.values() if v[1] > 0]
    assert len(naive) == 56


@SLOW
def test_r1741_full_orbit_support_and_closure_slow():
    r1 = m.orbit_support(1, m.EPS1)
    assert r1["pairs"] == 48 and r1["outside"] == 0 and r1["closure"] < 1e-6
    passing = [e for e, v in m.support_scan().items() if v[1] == 0]
    full = [e for e in passing if m.orbit_support(1, e)["outside"] == 0]
    assert len(full) == 2 and m.EPS1 in full
    r3 = m.orbit_support(3, m.EPS3)
    assert r3["pairs"] == 6 and r3["outside"] == 0 and r3["closure"] < 1e-6
    assert m.support_test3(m.EPS3) == {(0, 1): (16, 0), (3, 1): (32, 0)}


@SLOW
def test_r1741_theta3_seed_is_locally_unique_slow():
    # every one-step neighbour of EPS3 in the 2^10 refinements fails a support test
    nb = m.neighbours3()
    assert len(nb) == 10
    for e in nb:
        s = m.support_test3(e)
        assert s != {(0, 1): (16, 0), (3, 1): (32, 0)}


@SLOW
def test_r1742_integrality_fixes_the_constants_slow():
    assert m.admissible_c((1, 0), m.EPS1, m.EPS3, 1, others=0) == [4, 10]
    for j1, j3 in m.TORSIONS.values():
        for g in ((3, 0), (0, 1), (3, 1)):
            assert m.admissible_c(g, m.EPS1, m.EPS3, 3, others=m.ROOTS[j1]) == [j3]


@SLOW
def test_r1743_spectrum_torsion_plus_slow():
    t = m.chirality_table(m.model("+"))
    th, thk = t[(1, 0)], t[(1, 1)]
    assert th["L"] == 51 and th["R"] == 0 and th["charges"] == 17 and th["mult"] == {3: 17}
    assert thk["L"] == 30 and thk["R"] == 0 and thk["charges"] == 10 and thk["mult"] == {3: 10}
    assert (t[(2, 0)]["L"], t[(2, 0)]["R"]) == (6, 12)
    assert (t[(2, 1)]["L"], t[(2, 1)]["R"]) == (12, 6)
    assert t[(0, 0)]["V"] == 6 and all(t[g]["V"] == 0 for g in t if g != (0, 0))
    assert all(v["S"] >= v["L"] + v["R"] for g, v in t.items() if g != (0, 0))  # N = 1 partners
    assert m.u1_anomaly(m.model("+"))["free"]


@SLOW
def test_r1744_fixed_point_triplets_slow():
    fp = m.fixed_point_anomaly(m.model("+"))
    # each Weyl fermion is counted in g and in g^-1: halve
    assert fp["total"] == 54
    by = fp["by_sector"]
    assert (by[(1, 0)], by[(1, 1)], by[(2, 0)], by[(2, 1)]) == (17, 10, 2, -2)
    assert m.fixed_point_anomaly(m.model("-"))["total"] == 54


@SLOW
def test_r1745_torsion_minus_has_one_anomalous_u1_slow():
    sp_ = m.model("-")
    u = m.u1_anomaly(sp_)
    assert not u["free"] and u["gs_ratios"] == {Fr(1, 4)}
    t = m.chirality_table(sp_)
    assert t[(1, 0)]["charges"] == 10 and t[(1, 1)]["charges"] == 13
    assert t[(0, 1)]["V"] == 4


@SLOW
def test_r1746_yukawa_channels_slow():
    y = m.yukawa_channels(m.model("+"))
    assert {k: v["channels"] for k, v in y.items()} == {
        ("θ", "θ²", "θ³"): 8, ("θ", "θ²k", "θ³k"): 16, ("θk", "θ²", "θ³k"): 6,
        ("θk", "θ²k", "θ³"): 12}
