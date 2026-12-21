"""Tests for core_twentysix (notes/core-26.md, R520-R524). Fast subset by default; the slow
ones (spectrum at the E7 point, N = 2 betas) need STRINGS4D_SLOW=1."""

from __future__ import annotations

import os
from fractions import Fraction as F

import pytest

from strings4d import core_twentysix as c

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"
K = c.BALANCED

E7_B2 = ((-2, -3, -4, -5), (-2, -3, -3, -5))
E8_B3 = ((-1, -1, 0, 0, 0, 0), (0, 1, 0, 0, 0, 0))


def _levels(pl):
    lr = c.left_roots(c.plane_rows(pl, K), K)
    g0 = c.g0_levels(lr, K)
    return c.root_name(lr), lr["det"], sorted((t, round(float(lv), 3)) for t, lv in g0["factors"])


def test_r520_gepner_point_levels():
    """Control: at the Gepner point Gamma_L = A2^2 + E6^3 (det 27) and g0 = su(2)_1^7 +
    su(3)_2^2 (R433, R461), from the factor-by-factor fixed algebras."""
    name, det, fac = _levels(c.gepner_block_planes(K))
    assert (name, det) == ("A2^2 + E6^3", 27)
    assert fac == [("su(2)", 1.0)] * 7 + [("su(3)", 2.0)] * 2


def test_r520_e7_point_level_one_colour():
    """B2 plane A1(-1)^2 (the square point of the B2 torus): Gamma_L = E6^2 + E7 (det 36) and
    g0 = su(2)_1^7 + su(3)_1^2; both su(3) come from the sigma-stable E7."""
    pl = {**c.gepner_block_planes(K), "B2": E7_B2}
    name, det, fac = _levels(pl)
    assert (name, det) == ("E6^2 + E7", 36)
    assert fac == [("su(2)", 1.0)] * 7 + [("su(3)", 1.0)] * 2
    import numpy as np

    b = c.block("B2", K)
    r = np.array(E7_B2)
    assert (r @ b["gram"] @ r.T).tolist() == [[-4, -2], [-2, -2]]  # A1(-1) + A1(-1)


def test_r520_e8_point():
    """B3 plane = its A2(-2) atom: Gamma_L = A2^2 + D4 + E6 + E8 (det 108); the sigma-stable E8
    gives su(3)_1 + su(6)_1, su(3)_A and su(3)_B stay at level 2, the D4 gives su(2)_3."""
    pl = {**c.gepner_block_planes(K), "B3": E8_B3}
    name, det, fac = _levels(pl)
    assert (name, det) == ("A2^2 + D4 + E6 + E8", 108)
    assert fac == [("su(2)", 1.0), ("su(2)", 3.0), ("su(3)", 1.0), ("su(3)", 2.0),
                   ("su(3)", 2.0), ("su(6)", 1.0)]


def test_r523_dkl_and_rescue():
    """DKL ingredients and the threshold rescue with the N = 2 betas of R522: Delta_3 - 2 Delta_2
    does not depend on the B3-plane modulus (24 - 2 x 12 = 0); with SM content the data need
    T_2 ~ 22 of the B2 plane, alpha_str^-1 ~ 21 and a hypercharge threshold b_Y^{G3} ~ 36."""
    from strings4d import core_twentyfour as c24

    assert abs(c.dkl_log(c.RHO) - (-2.0670)) < 1e-3
    assert abs(c.dkl_log(1j) - (-2.0882)) < 1e-3
    betas = {"su3_B": {"G3": {"b": 6}, "G2": {"b": 24}},
             "su2_7": {"G3": {"b": 30}, "G2": {"b": 12}}}
    d0 = c.thresholds(betas, t3=c.RHO, t2=2j)
    d1 = c.thresholds(betas, t3=c.RHO, t2=7j)
    assert abs((d0["su3_B"] - 2 * d0["su2_7"]) - (d1["su3_B"] - 2 * d1["su2_7"])) < 1e-9
    r = c.rescue(c24.sm_content(), False, betas)
    assert 21 < r["t2"] < 24 and 19 < r["alpha_str_inv"] < 23
    assert 30 < r["b_y_g3_needed"] < 40


@pytest.mark.skipif(not SLOW, reason="slow (~6 min); set STRINGS4D_SLOW=1")
def test_r522_n2_betas():
    """N = 2 beta coefficients at the Gepner point: su(3)_B (G3, G2) = (6, 24), su(2)_7 =
    (30, 12), su(3)_A = (-12, 0); T(g_L) = level x h of the ideal (24, 12, 6)."""
    b = c.n2_betas(K)
    assert (b["su3_B"]["G3"]["b"], b["su3_B"]["G2"]["b"]) == (6, 24)
    assert (b["su2_7"]["G3"]["b"], b["su2_7"]["G2"]["b"]) == (30, 12)
    assert (b["su3_A"]["G3"]["b"], b["su3_A"]["G2"]["b"]) == (-12, 0)
    assert (b["su3_B"]["T_gL"], b["su2_7"]["T_gL"], b["su3_A"]["T_gL"]) == (24, 12, 6)
    assert b["su3_B"]["G2"]["twisted"] == F(16)


@pytest.mark.skipif(not SLOW, reason="slow (~10 min); set STRINGS4D_SLOW=1")
def test_r521_e7_point_net_content():
    """chi-free spectrum at the E7 point: each su(3)_1 is anomaly free and the net content under
    su(3)_1 x su(3)_1 is (3, 3bar) + 3 (3bar, 1) + 3 (1, 3), whose conjugate diagonal is the
    6 + 7 3bar of su(3)_B; the stored theta^2/theta^3 helicity classes are those of R431."""
    assert c.gepner_classes(K) == c.CLASSES[K]
    c.POINTS["E7"] = {**c.gepner_block_planes(K), "B2": E7_B2}
    fi = c.factor_irreps("E7", K)
    su3 = [i for i, f in enumerate(fi["factors"]) if f == ("A2", 2)]
    assert len(su3) == 2 and all(fi["net"][i] == {} for i in su3)
    m = c.point_c21("E7", K)
    labs = [lb for s in fi["labels"] for lb in fi["labels"][s]]
    net = c.net_of(c.multi_peel(labs, tuple(su3), m, K))
    assert sorted(net.values()) == [1, 3, 3]
    assert {k for k, v in net.items() if v == 1} in ({((1, 0), (0, 1))}, {((0, 1), (1, 0))})
