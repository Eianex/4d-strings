"""Tests for strings4d.nosusy_unif (R370-R375, notes/nosusy-unif.md). About 1 min."""

from __future__ import annotations

import math
from functools import cache
from pathlib import Path

import pytest

from strings4d import nosusy_unif as N

DATA = Path(__file__).parent / "data"
SCALES = (1e3, 1e6, 1e10, 1e14, 1e30)          # M_S; 1e30 = no SUSY below M_string


@cache
def needed(k_y: float, m_s: float, two_loop: bool = False):
    r = N.string_match(k_y, m_s, two_loop=two_loop)
    return r["x"], r["y"]


def test_reproduces_r248_and_r283():
    """M_S = 1 TeV gives back the MSSM targets of R248 (one loop) and R283 (two loops)."""
    x, y = needed(5 / 3, 1e3)
    assert (x, y) == pytest.approx((3.2396, 1.7255), abs=2e-4)
    x2, y2 = needed(5 / 3, 1e3, True)
    assert (x2, y2) == pytest.approx((2.86, 2.31), abs=0.01)
    assert N.string_match(5 / 3, 1e3)["m_string"] == pytest.approx(3.97e17, rel=0.01)


@pytest.mark.parametrize("two_loop", [False, True])
def test_dropping_susy_shrinks_y_but_grows_x(two_loop):
    """R370: raising M_S lowers y but keeps it positive, and raises x (k_Y = 5/3)."""
    xs, ys = zip(*(needed(5 / 3, m, two_loop) for m in SCALES), strict=True)
    assert all(a < b for a, b in zip(xs, xs[1:], strict=False))
    assert all(a > b for a, b in zip(ys, ys[1:], strict=False))
    assert min(ys) > (0.6 if not two_loop else 1.4)
    assert xs[-1] == pytest.approx(11.88 if not two_loop else 11.81, abs=0.01)
    assert ys[-1] == pytest.approx(0.688 if not two_loop else 1.456, abs=0.01)


def test_pure_sm_prediction_k53():
    """R370: pure SM, k_Y = 5/3, no thresholds: sin^2 = 0.174, alpha_s = 2.27 at one loop."""
    p = N.predict(5 / 3, 1e30)
    assert p["sin2"] == pytest.approx(0.1735, abs=5e-4)
    assert p["alpha_s"] == pytest.approx(2.27, abs=0.02)


def test_ky_star():
    """R371: the k_Y that makes alpha_Y / k_Y meet alpha_2 at M_string, and what is left."""
    sm, sm2 = N.ky_star(1e30), N.ky_star(1e30, two_loop=True)
    assert sm["k_y"] == pytest.approx(1.2555, abs=5e-4)
    assert sm2["k_y"] == pytest.approx(1.2554, abs=5e-4)
    assert sm["y"] == pytest.approx(0.601, abs=0.005)
    assert sm2["y"] == pytest.approx(1.367, abs=0.005)
    assert N.ky_star(1e3)["k_y"] == pytest.approx(1.458, abs=1e-3)      # R242's 1.458
    p = N.predict(sm["k_y"], 1e30)
    assert p["sin2"] == pytest.approx(0.2312, abs=2e-4)
    assert p["alpha_s"] == pytest.approx(0.127, abs=0.001)


def test_sm_crossing_below_string_scale():
    """R371: in pure SM alpha_2 = alpha_3 at 1.0e17 (one loop) / 3.0e16 GeV (two loops),
    below M_string = g 5.27e17 = 2.7e17 GeV."""
    one, two = N.sm_crossing(), N.sm_crossing(True)
    assert one["m_23"] == pytest.approx(1.01e17, rel=0.02)
    assert two["m_23"] == pytest.approx(3.0e16, rel=0.03)
    assert one["m_string_kaplunovsky"] > 2.5 * one["m_23"]
    assert one["k_y"] == pytest.approx(1.29, abs=0.01)
    assert two["k_y"] == pytest.approx(1.34, abs=0.01)


def test_no_model_enters_the_threshold_cone():
    """R372: P2, the new k_Y = 5/3, the R327 rows and the 58 rows of R248 stay outside the
    cone X_2, X_3 >= 0 for every M_S (one loop)."""
    models = [N.P2, N.K53_NEW, N.R327_19_9, N.R327_8_3]
    models += N.r248_models(DATA / "astra_line14_screen.json")
    for m_s in (1e3, 1e10, 1e30):
        for m in models:
            x, y = needed(float(m.k_y), m_s)
            assert y > 0
            assert not N.fit_planes(m, x, y)["in_cone"], (m.name, m_s)


def test_candidate_needs_negative_thresholds_growing():
    """R372: the new k_Y = 5/3 needs X_2, X_3 < 0 at every M_S; |X_3| grows from 7.7 to 19.5."""
    fits = [N.fit_planes(N.K53_NEW, *needed(5 / 3, m)) for m in SCALES]
    assert all(f["X2"] < 0 and f["X3"] < 0 and f["residual"] < 1e-9 for f in fits)
    assert fits[0]["X3"] == pytest.approx(-7.70, abs=0.01)
    assert fits[-1]["X3"] == pytest.approx(-19.50, abs=0.01)


def test_candidate_plane2_split_is_pure_vector():
    """R373: on plane 2 of the new candidate colour sits in SU(6), weak in SU(2): the vector
    part -2(6 - 2) = -8 is the whole (b'_3 - b'_2), so the hypers cancel and any positive
    reweighting of the gauge-boson term (non-SUSY: -11/3 C instead of -2 C) keeps the sign."""
    c = N.K53_NEW.columns()
    assert c[1, 0] == N.plane2_colour_weak_vector_part(6, 2) == -8
    assert c[1, 1] == 0                       # plane 3: colour and weak in one SU(5)
    for r_v in (1.0, 11 / 6):
        assert r_v * c[1, 0] < 0


def test_p2_real_exotics_make_it_worse():
    """R374: with the 125 exotics of the R226 vacuum (fermions only below M_S) P2 has a Landau
    pole below M_string for M_S = 1 TeV, and without SUSY needs y > 4 (P2 cannot move y)."""
    ex = N.p2_exotics(DATA / "astra_line11_p2_edges.json")
    assert len(ex) == 125
    low = N.string_match(5 / 3, 1e3, ex)
    assert math.isnan(low["x"])
    high = N.string_match(5 / 3, 1e30, ex)
    assert high["y"] == pytest.approx(4.54, abs=0.02)
    c = N.P2.columns()
    assert c[1, 0] == 0 and c[1, 1] == 0      # neither plane moves y = Delta_3 - Delta_2
