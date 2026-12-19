"""Tests for R610- (notes/core-31.md): exact all-orders selection rules at c49 (F-flatness and
Yukawas), the c48 diagonal-su(2)_L candidate (no vev reaches it; charge audit), running with
Kac-Moody levels and the nu^c couplings for non-supersymmetric Pati-Salam breaking.

Fast subset (about 30 s); the complete c49 branch search runs with STRINGS4D_SLOW=1 (~7 min)."""

import os
from fractions import Fraction as F

import pytest

from strings4d import core_thirtyone as m
from strings4d import core_twentynine as c29
from strings4d import core_twentyseven as c27
from strings4d import core_twentytwo as c22

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"


@pytest.fixture
def restore():
    yield
    c22.use_point(None)


def test_r610_exact_all_orders_f_test_at_c49(restore):
    """At c49 the vev weights of an LP vertex are independent, so F-flatness to all orders is
    exact: the R592 vacuum has no F source at any order, while two of the 16 distinct vertices
    left undecided by R592 (LP degree bound 27 > 9) have sources at degree 10 and 12."""
    c27.load(c29.C49_DATA)
    assert m.f_sources_exact(list(c29.C49_VACUUM)) == []
    s10 = m.f_sources_exact([65, 82, 91, 103, 157, 180])
    assert s10[0][0] == 10 and s10[0][1] == 97
    s12 = m.f_sources_exact([65, 82, 103, 153, 154, 180])
    assert s12[0][0] == 12
    # the exact test agrees with enumeration (core_twenty) where both apply
    assert c27._ct().flat_degree([65, 82, 91, 103, 157, 180], 10) == 9


@pytest.mark.skipif(not SLOW, reason="slow: complete branch search at c49 (~6 min)")
def test_r610_c49_complete_search_exact(restore):
    """With the exact F test the branch search over the 66 Pati-Salam singlets with Y = 0 is
    complete with no undecided leaves: exactly the 12 all-orders flat vacua of R592."""
    c27.load(c29.C49_DATA)
    c = c27._ct()
    cl = c.classes()
    v = c27.ps_vectors(*c29.C49_PS, 0, 1)
    ps = [i for i in range(len(cl)) if c.singlet_of(i, c29.C49_PS)
          and c.ip(cl[i][0][0], v["Y"]) == 0]
    r = m.branch_flat_exact(ps)
    assert r["complete"] and len(r["found"]) == 12 and tuple(c29.C49_VACUUM) in r["found"]


def test_r611_c49_yukawas(restore):
    """No up, down or lepton Yukawa at any order in the R592 vacuum (exact, all orders); over
    the SM singlets with B - L = 0 (any SM-preserving vacuum, superpositions included, flatness
    not imposed) the rules allow down at degree 4 (5 without the states that can never have a
    vev), up and lepton at degree 8."""
    c27.load(c29.C49_DATA)
    v = c27.ps_vectors(*c29.C49_PS, 0, 1)
    y = m.yukawa_exact(v, list(c29.C49_VACUUM))
    assert all(y[k]["degree"] is None for k in ("up", "down", "lepton"))
    pool = m.bl_zero_sm_singlets(v)
    assert len(pool) == 66
    ya = m.yukawa_any_vacuum(v, pool)
    assert {k: ya[k]["degree"] for k in ya} == {"up": 8, "down": 4, "lepton": 8}
    # the degree-4 down coupling needs a vev of 122, which has a cubic self-coupling (never a
    # vev); without the two self-sourced states down starts at degree 5
    bad = [i for i in pool if m.f_sources_pool([i])]
    assert bad == [121, 122]
    yb = m.yukawa_any_vacuum(v, [i for i in pool if i not in bad])
    assert {k: yb[k]["degree"] for k in yb} == {"up": 8, "down": 5, "lepton": 8}
    assert m.counts_by_type(v) == {"Q": 12, "d": 12, "L": 8, "Hd": 8, "u": 6, "Hu": 4, "e": 2}


def test_r612_c48_diagonal_su2_unreachable(restore):
    """c48: no massless state is charged under both su(2) factors 4 and 7, so no vev breaks
    them to the diagonal. The three-factor diagonal (4, 0, 7) gives the same index (3, 4, 4, 3, 4
    plus the exotics) at k_Y = 5/3 with su(2)_L of level 4, but factors 0 and 7 only meet in a
    (3, 2), which has no diagonal singlet: the only bidoublet singlet is of (4, 0)."""
    c27.load(c27.PS3_DATA)
    assert m.mixed_charges(4, 7) == 0
    assert m.mixed_charges(0, 4) == 8 and m.mixed_charges(0, 7) == 4
    emb = m.c48_diag_embedding((4, 0, 7))
    assert emb["k_Y"] == F(5, 3) and emb["k_2"] == 4
    assert emb["index"]["counts"] == {"Q": 3, "u": 4, "d": 4, "L": 3, "e": 4}
    it = m.c48_items(emb)
    assert {p for p, _ in it["bidoublet"]} == {(4, 0)}


def test_r613_c48_charge_audit(restore):
    """c48 with su(2)_L = diag(4, 7), k_Y = 5/3: colour-singlet states with fractional electric
    charge. 28 weight states (the chiral (1,1)_{-1/2} and (3,1)_{1/6} exotics among them) obey
    Q = 2 tau / 3 + d_3 / 2 mod 1 (bound to integer charge by a confining su(2)_3); 72 do not
    (vector-like (1, 2)_0 and (1, 1)_{+-1/2})."""
    c27.load(c27.PS3_DATA)
    emb = m.c48_diag_embedding()
    assert emb["k_Y"] == F(5, 3) and emb["k_2"] == 2
    au = m.charge_audit(emb)
    assert sum(au["confinable"].values()) == 28 and sum(au["free"].values()) == 72
    assert any(k[0] == (0, 0) and k[2] == F(-1, 2) for k in au["confinable"])


def test_r614_running_with_levels():
    """One loop, no thresholds: k_Y = 5/3, k_2 = 1 reproduces R545 (MSSM sin^2 = 0.215, SM
    0.173); a level-2 (4) su(2)_L gives sin^2 = 0.30-0.31 (0.37-0.45) and alpha_s not
    perturbative (measured 0.231, 0.118)."""
    r = m.levels_running(5 / 3, 1, 1, susy=True)
    assert r["sin2"] == pytest.approx(0.2152, abs=2e-3) and r["alpha_s"] == pytest.approx(
        0.213, abs=5e-3)
    assert m.levels_running(5 / 3, 1, 1)["sin2"] == pytest.approx(0.1733, abs=2e-3)
    for k2, lo in ((2, 0.29), (4, 0.37)):
        for susy in (False, True):
            r = m.levels_running(5 / 3, k2, 1, susy=susy)
            assert r["sin2"] > lo and r["alpha_s"] != r["alpha_s"]  # nan


def test_r615_nu_couplings_and_estimate(restore):
    """c49: the nu^c states have renormalisable couplings nu^c A B (sectors theta^4 theta^0
    theta^2) to doublets of the hidden su(2) factor 3; c52: nu^c L H_u. The D-term quartic is
    5/4 x0^2 at c49 too. A negative mass^2 -mu^2 then gives x0 = mu^2 / (g^2 5/4)."""
    c27.load(c29.C49_DATA)
    v = c27.ps_vectors(*c29.C49_PS, 0, 1)
    cub = m.nu_cubics(v)
    assert len(cub) == 4 and {x[3] for x in cub} == {(4, 0, 2), (4, 2, 0)}
    assert c29.d_energy_with_nu(v, 0.1) == pytest.approx(0.0125, rel=1e-6)
    c27.load(c27.PS_DATA)
    v = c27.ps_vectors(0, 2, 4, 0, 1)
    cl = c27._ct().classes()
    cub = m.nu_cubics(v)
    assert len(cub) == 2
    assert all({"L"} <= set(c29.sm_types(cl[a][0][0], v)) and "Hu" in
               c29.sm_types(cl[b][0][0], v) for _, a, b, _ in cub)
    e = m.ps_breaking_estimate(1.0)
    assert e["x0"] == pytest.approx(1 / (0.5 * 1.25))
