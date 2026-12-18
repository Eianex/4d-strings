"""Tests for notes/front-a-23.md (R2060-R2066). The fast ones take about one minute with one CPU
(the shift frame of front_a18 and the engine-free lattice minimisation on MODEL_A and three
sampled Wilson lines). STRINGS4D_SLOW=1 adds the exact SL(2, Z) engine on MODEL_A (about two
minutes): massless minimum, anomaly-free minimum, doublet index, U(1) breaking."""
import os
from fractions import Fraction as Fr

import numpy as np
import pytest

from strings4d import front_a18 as G
from strings4d import front_a21 as W
from strings4d import front_a23 as H

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="set STRINGS4D_SLOW=1")


@pytest.fixture(scope="module")
def setup():
    e, a, s, grp, fr = H.base()
    kb = W.left_lattice(e)
    return e, a, s, fr, kb


def _vec(t):
    return np.array([float(x) for x in t])


# ---------------------------------------------------------------- R2061 (the formula)


def test_r2061_charge_vector_norms(setup):
    e, a, s, fr, kb = setup
    c = W.charge_vector(fr) - fr.y5
    assert abs(c @ c - 7 / 6) < 1e-12                       # |b/2|^2 + |(a1+2a2)/3|^2
    phi = W.charge_vector(fr)
    assert abs(phi @ phi - 2) < 1e-12                       # Y5: phi is a root of E8_1
    k, f = H.phi_norm_formula(fr, fr.y5)
    assert abs(k - 5 / 3) < 1e-12 and abs(f - 5 / 3) < 1e-12
    rx = H.x_vector(fr, fr.y5)                              # = r_X, the SU(5) X boson
    assert abs(rx @ rx - 2) < 1e-12 and np.allclose(rx, W.leptoquark_root(fr))
    assert abs(rx @ fr.y5 + 5 / 6) < 1e-12 and abs(abs(rx @ fr.b) - 1) < 1e-12
    assert H.allowed_ky(4) == [Fr(5, 3), Fr(17, 3), Fr(29, 3), Fr(41, 3)]


# ---------------------------------------------------------------- R2060 (the minimum)


def test_r2060_lattice_minimum_model_a(setup):
    e, a, s, fr, kb = setup
    av = _vec(W.MODEL_A)
    rts = W.full_roots(kb, s.v, av, 3)
    for plane in ("su6", "y5"):
        r = H.lattice_hypercharge(fr, kb, av, s.v, rts, plane)
        assert r["k_y"] == Fr(17, 3) and len(r["ys"]) == 1
    y = r["ys"][0]
    yh = y - fr.y5
    assert abs(yh @ fr.y5) < 1e-9 and abs(yh @ yh - 2) < 1e-9
    assert np.allclose(rts @ y, 0)                          # commutes with the whole group
    blocks = [float(yh[lo:hi] @ yh[lo:hi]) for lo, hi in e.blocks]
    assert sorted(round(b, 9) for b in blocks) == [0, 0, 2]   # a norm-2 vector of one hidden E8
    k, f = H.phi_norm_formula(fr, y)
    assert abs(k - 17 / 3) < 1e-9 and abs(f - 17 / 3) < 1e-9
    rx = H.x_vector(fr, y)
    assert abs(rx @ rx - 4) < 1e-9                          # no longer a root: no X boson
    # nothing at 5/3: the only |phi_Y|^2 = 2 candidate (Y5) fails on the Wilson-line coset
    assert abs(W.charge_vector(fr) @ av - round(W.charge_vector(fr) @ av)) > 0.3


def test_r2062_model_b_lattice(setup):
    e, a, s, fr, kb = setup
    av = _vec(H.MODEL_B)
    assert W.consistent(av, s.v, 3)
    rts = W.full_roots(kb, s.v, av, 3)
    assert W.sm_exact(rts, fr)
    r = H.lattice_hypercharge(fr, kb, av, s.v, rts)
    assert r["k_y"] == Fr(17, 3)
    yh = r["ys"][0] - fr.y5
    # y_h is a root of the hidden E8 that the same line removes: phi.A = 1/3, y_h.A = 2/3 mod 1
    assert H.in_lattice(kb, yh) and abs(yh @ yh - 2) < 1e-9
    phi = W.charge_vector(fr)
    assert abs((phi @ av) % 1 - 1 / 3) < 1e-9 and abs((yh @ av) % 1 - 2 / 3) < 1e-9
    lines = H.sample_lines(e, s, fr, kb, 10, seed=1)
    assert np.allclose(lines[9], av)


def test_r2060_sampled_lines(setup):
    e, a, s, fr, kb = setup
    lines = H.sample_lines(e, s, fr, kb, 3, seed=1)
    assert len(lines) == 3
    for av in lines:
        rts = W.full_roots(kb, s.v, av, 3)
        assert W.sm_exact(rts, fr)
        k = H.lattice_hypercharge(fr, kb, av, s.v, rts)["k_y"]
        assert k in H.allowed_ky(4) and k >= Fr(17, 3)


# ---------------------------------------------------------------- R2063 (couplings)


def test_r2063_couplings_fail_at_17_3():
    t = H.coupling_test(17 / 3)
    assert t["sin2_sm"] < 0 and t["sin2_mssm"] < 0.12        # measured 0.2312
    assert t["delta_sm"] > 30 and t["delta_mssm"] > 18
    t0 = H.coupling_test(5 / 3)
    assert t0["delta_mssm"] < 4


# ---------------------------------------------------------------- slow: the exact engine


@SLOW
def test_r2060_r2062_exact_model_a(setup):
    e, a, s, fr, kb = setup
    wm = H.build(e, a, _vec(W.MODEL_A))
    assert H.doublet_index(wm.net, fr) == -1                 # Y-blind: never 3 families
    r = H.minimal_hypercharge(wm, fr, kb, "all", anomaly_free=False)
    assert r["k_y"] == Fr(17, 3)
    assert H.minimal_hypercharge(wm, fr, kb, "colourless", anomaly_free=False)["k_y"] == Fr(17, 3)
    assert abs(float(r["ys"][0] @ wm.u_a)) > 0.1             # but this Y is anomalous
    ra = H.minimal_hypercharge(wm, fr, kb, "all", anomaly_free=True)
    assert ra["k_y"] == Fr(41, 3) and len(ra["ys"]) == 3
    y = ra["ys"][0]
    assert H.fractional_colourless(wm, fr, y) == 0
    assert H.sm_count(wm, fr, y) != G.FAMILIES
    br = H.u1_breaking(wm, fr, y)
    assert br["ok"] and br["found_rank"] == br["need"]


@SLOW
def test_r2062_exact_model_b_three_families(setup):
    from strings4d import front_a3 as fa
    from strings4d import front_a16 as F
    from strings4d import front_a20 as B
    e, a, s, fr, kb = setup
    av = _vec(H.MODEL_B)
    m = W.exact_wilson_model(e, a, av, 3)
    assert m.orb.closure_defect() < 1e-10
    assert fa.supersymmetries(m.orb, m.spec) == 1 and fa.tachyons(m.orb) == 0
    wm = H.build(e, a, av, "B")
    an = F.anomalies(wm.net, wm.grp, wm.rts)
    assert max(abs(x) for x in an["cubic"]) < 1e-9
    gs = an["gs"]
    assert abs(gs["trQ/24"] - gs["trQ3/3k"]) < 1e-9
    assert all(abs(x - gs["trQ/24"]) < 1e-9 for x in gs["mixed"])
    assert H.doublet_index(wm.net, fr) == 3
    r = H.minimal_hypercharge(wm, fr, kb, "all", anomaly_free=True)
    assert r["k_y"] == Fr(17, 3) and len(r["ys"]) == 1
    y = r["ys"][0]
    assert abs(float(y @ wm.u_a)) < 1e-9
    assert H.sm_count(wm, fr, y) == G.FAMILIES                # three families, no chiral exotic
    assert H.fractional_colourless(wm, fr, y) == 0
    phi_y = W.charge_vector(fr) - fr.y5 + y                    # integral on the whole lattice
    for g in H.dual_rows(H.wilson_lattice_generators(kb, av)):
        t = np.array([float(x) for x in g]) @ phi_y
        assert abs(t - round(t)) < 1e-9
    assert abs(phi_y @ s.v - round(phi_y @ s.v)) < 1e-9 and abs(phi_y @ phi_y - 4) < 1e-9
    mult = B.sm_multiplets(wm, B.Reading(tuple(fr.colour), fr.b, []), y)
    assert B.cubic_yukawa_terms(wm, mult, "Q", "uc", "Hu")     # an up-type cubic Yukawa
    assert B.cubic_yukawa_terms(wm, mult, "Q", "dc", "L")      # a down-type one
    br = H.u1_breaking(wm, fr, y)
    assert br["ok"] and br["need"] == 13
