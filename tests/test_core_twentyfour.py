"""Tests for R480-R483 (notes/core-24.md): the census of flat vacua that keep su(3)_B x su(2)_7
in the balanced form 1^7 2^-5 3^-5 6^7, the hypercharge scan per vacuum, and the running of the
couplings with the string levels k_3 = 2, k_2 = 1, k_Y. Fast: the general beta functions and the
running. Slow (STRINGS4D_SLOW=1): the census and the scans."""

import os
from fractions import Fraction as F

import numpy as np
import pytest

from strings4d import core_twentyfour as c
from strings4d import gauge_running as G

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"


def test_r483_betas_reproduce_sm_and_mssm():
    """The general one- and two-loop coefficients give the SM (one Higgs) and MSSM tables."""
    b, bb = c.betas(fermions=c.sm_content(3), scalars=c.HIGGS)
    assert np.allclose(b, G.SM_B) and np.allclose(bb, G.SM_BB)
    b, bb = c.betas(chiral=G.MSSM)
    mb, mbb = G.susy_betas(G.MSSM)
    assert np.allclose(b, mb) and np.allclose(bb, mbb)


def test_r483_sextet_and_octet_indices():
    """S(6) = 5/2, S(8) = 3: the R462 net content has b_3 = -3 + 13 = +4 with SUSY and
    -11 + 26/3 = -7/3 without."""
    b_s, _ = c.betas(chiral=c.r462_net_content())
    b_n, _ = c.betas(fermions=c.r462_net_content(), scalars=c.HIGGS)
    assert abs(b_s[2] - 4) < 1e-12 and abs(b_n[2] + 7 / 3) < 1e-12


def test_r483_r432_running():
    """R432 net content with k_3 = 2, k_2 = 1, k_Y = 7/3, no SUSY, one loop: sin^2 ~ 0.092 and
    alpha_s(M_Z) ~ 0.019, far below 0.231 and 0.118."""
    r = c.predict((2, 1, 7 / 3), c.r462_net_content(), susy=False, two_loop=False)
    assert abs(r["sin2"] - 0.0922) < 2e-3 and abs(r["alpha_s"] - 0.0185) < 1e-3
    r = c.predict((2, 1, 7 / 3), c.r462_net_content(), susy=True, two_loop=True)
    assert abs(r["sin2"] - 0.1384) < 2e-3 and abs(r["alpha_s"] - 0.0143) < 1e-3


def test_r483_levels_the_data_ask_for():
    """Bottom-up with SM content (no SUSY): k_3 ~ 1.03, k_Y ~ 1.25 at the Kaplunovsky scale."""
    r = c.needed_levels(c.sm_content(3), susy=False)
    assert abs(r["k3"] - 1.03) < 0.02 and abs(r["kY"] - 1.254) < 0.02


@pytest.mark.skipif(not SLOW, reason="slow (~1.5 min); set STRINGS4D_SLOW=1")
def test_r480_small_supports():
    """No D-flat support with 1-3 vevs; exactly 24 with 4, all F-flat to all orders and all
    keeping su(3)_B x su(2)_7 (two su(2) broken, u(1)^5 left)."""
    sup = c.small_supports(4)
    assert [len(sup[k]) for k in (1, 2, 3, 4)] == [0, 0, 0, 24]
    for s in sup[4][:4]:
        a = c.assess(s)
        assert a["all_orders"] and a["keeps_colour_weak"] and a["u1"] == 5
        assert len(a["broken"]) == 2 and not a["partial"]


@pytest.mark.skipif(not SLOW, reason="slow (~3 min); set STRINGS4D_SLOW=1")
def test_r481_r432_family_hypercharge():
    """R432 vacuum: a hypercharge with one complete net family exists, the smallest k_Y found
    for it is 79/12; the absolute minimum with Y(Q) = 1/6 is 49/39 (R461)."""
    from strings4d import core_twentyone as c21

    r = c.hypercharge_scan(c21._vacuum_states())
    fam = [s for s in r["kmin"] if s[0] >= 1]
    assert fam and abs(min(r["kmin"][s] for s in fam) - 79 / 12) < 1e-9
    assert abs(min(r["kmin"].values()) - 49 / 39) < 1e-9
    best = next(b for b in r["best"] if abs(b["k_Y"] - F(79, 12)) < 1e-12)
    assert best["score"][0] == 1 and best["net"]["Q"] == 1


@pytest.mark.skipif(not SLOW, reason="slow (~2 min); set STRINGS4D_SLOW=1")
def test_r481_r482_six_vev_vacuum():
    """A 6-vev vacuum, F-flat to all orders, keeps su(2)^4 + su(3)_A + su(3)_B + u(1)^4; its
    light spectrum (97 fields, 242 states) is anomaly free; the R461 hypercharge has k_Y = 4/3
    with the R462 net content."""
    from strings4d import core_twentythree as c23

    S = (6, 166, 190, 219, 224, 241)
    a = c.assess(S)
    assert a["all_orders"] and a["keeps_colour_weak"] and a["broken"] == (0, 3, 4)
    assert a["u1"] == 4 and a["w"] == [12] * 6 + [1]
    st = c.states_of(S)
    lc = c23.light_checks(st)
    assert lc["light_fields"] == 97 and lc["light_dof"] == 242
    assert lc["cubic_u1"] == 0 and lc["gravity"] == 0 and lc["mixed"] == 0
    hs = c23.hypercharge_search(st)
    assert [h[1] for h in hs] == [F(4, 3), F(13, 3)]
    net = c23.sm_net(hs[0][2], st)["net"]
    assert net[((1, 0), 1, F(1, 3))] == 9 and net[((0, 1), 2, F(1, 6))] == 1
    assert net[((0, 0), 1, F(-1, 2))] == 16 and net[((0, 0), 1, F(1))] == 1
