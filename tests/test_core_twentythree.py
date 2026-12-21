"""Tests for R460-R463 (notes/core-23.md): the light spectrum of the R432 vacuum of the balanced
form 1^7 2^-5 3^-5 6^7 (keeps su(3)_B x su(2)_7), the hypercharge directions for its chiral
(3bar, 2), the net Standard-Model-group content, and the flipped 3-3-1 test there. Exact
arithmetic; the generic mass-matrix rank uses a fixed seed."""

import os
from collections import Counter
from fractions import Fraction as F

import pytest

from strings4d import core_twentythree as c

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"


def test_su3_cubic_anomalies():
    """A(3) = 1, A(3bar) = -1, A(6) = 7, A(8) = 0, A(10) = 27 from the weights."""
    assert [c.su3_anomaly(x) for x in [(1, 0), (0, 1), (2, 0), (1, 1), (3, 0)]] == \
        [1, -1, 7, 0, 27]


def test_r461_levels():
    """Kac-Moody levels of g0: the seven su(2) at level 1, su(3)_A and su(3)_B at level 2."""
    lv = c.levels()
    assert all(lv[i] == 1 for i in range(7)) and lv[c.SU3_A] == 2 and lv[c.SU3_B] == 2


@pytest.mark.skipif(not SLOW, reason="slow (~1.5 min); set STRINGS4D_SLOW=1")
def test_r460_light_spectrum_r432():
    """R432 vacuum: su(2)_1 and su(2)_4 broken (8 eaten), 132 fields, 28 massive, 96 light (272
    states); no anomaly under su(2)^5 + su(3)_A + su(3)_B + u(1)^5; the (3bar, 2) and (6bar, 2)
    stay light."""
    vd = c.vacuum()
    assert vd["broken"] == [1, 4]
    ls = c.light_spectrum()
    assert len(ls["eaten"]) == 8 and ls["fields"] == 132 and ls["massive_fields"] == 28
    ch = c.light_checks()
    assert ch["light_fields"] == 96 and ch["light_dof"] == 272
    assert ch["cubic_u1"] == 0 and ch["gravity"] == 0 and ch["mixed"] == 0
    assert ch["su3_cubic"] == {"A": 0, "B": 0} and not any(ch["witten"].values())
    assert ch["su3"]["B"] == {(1, 1): 1, (2, 0): 1, (0, 1): 6, (0, 2): 2, (1, 0): 13}
    qd = sorted(lab[-1] for lab, _, _ in c.quark_doublet())
    assert qd == [(0, 1), (0, 2)]


@pytest.mark.skipif(not SLOW, reason="slow (~1.5 min); set STRINGS4D_SLOW=1")
def test_r461_hypercharge():
    """Y(3bar, 2) = 1/6 and quark-singlet charges for every colour triplet: exactly two sign
    patterns, each with one free direction, both with k_min = 7/3; with Y(3bar, 2) = 1/6 alone
    k_min = 49/39. The R330 map is checked (mu . y = sum yc_k q_k)."""
    assert c.check_y_vector()
    res = c.hypercharge_search()
    assert len(res) == 2 and all(r[1] == F(7, 3) and len(r[3]) == 1 for r in res)
    assert c.k_min_doublet_only()[0] == F(49, 39)


@pytest.mark.skipif(not SLOW, reason="slow (~1.5 min); set STRINGS4D_SLOW=1")
def test_r462_net_sm_content():
    """Net content under su(3)_B x su(2)_7 x Y (both patterns): Q + 9 d^c + (6, 2)_{-1/6} +
    (6bar, 1)_{-1/3} + (1, 2)_{1/2} + e^c + 16 (1, 1)_{-1/2}; no net u^c, no net L; anomaly free.
    Charge quantisation: 56 colourless states with half-integer charge at the best point."""
    for _pat, _k, yc, _free in c.hypercharge_search():
        r = c.sm_net(yc)
        assert r["su3_cubic"] == 0 and r["Y_cubic"] == 0 and r["Y_gravity"] == 0
        assert r["net"] == {((0, 0), 1, F(-1, 2)): 16, ((0, 0), 1, F(1)): 1,
                            ((0, 0), 2, F(1, 2)): 1, ((0, 1), 2, F(1, 6)): 1,
                            ((0, 2), 2, F(-1, 6)): 1, ((1, 0), 1, F(1, 3)): 9,
                            ((2, 0), 1, F(-1, 3)): 1}
    best = min(c.best_quantisation(yc, free, dmax=6)[1] for _p, _k, yc, free in
               c.hypercharge_search())
    assert best == 56


@pytest.mark.skipif(not SLOW, reason="slow (~1.5 min); set STRINGS4D_SLOW=1")
def test_r463_no_flipped_331():
    """No U(1)_X in the R432 vacuum gives the flipped 3-3-1 charges, with or without T3 of
    su(2)_7, in either orientation of su(3)_B."""
    for t3 in (False, True):
        r = c.flipped331_r432(t3)
        assert r["solutions"] == []
        assert Counter(r["counts"]) == Counter({(0, 1): 6, (1, 0): 13, (1, 1): 1, (2, 0): 1,
                                                (0, 2): 2})


@pytest.mark.skipif(not SLOW, reason="slow (~2 min); set STRINGS4D_SLOW=1")
def test_r462_yukawas():
    """Quark Yukawas of the (3bar, 2) among light classes (R389 rules): both patterns allow a
    cubic down-type term Q d^c H_d; only one also allows a cubic up-type term Q u^c H_u."""
    ups, downs = [], []
    for _pat, _k, yc, _free in c.hypercharge_search():
        y = c.yukawas(yc)
        downs.append(y[(F(1, 3), F(-1, 2), 3)])
        ups.append(y[(F(-2, 3), F(1, 2), 3)])
    assert all(d >= 2 for d in downs) and sorted(ups) == [0, 1]
