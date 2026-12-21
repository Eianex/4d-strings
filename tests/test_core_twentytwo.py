"""Tests for R440- (notes/core-22.md): 6A x Z6-I beyond the D4 points (su(4) at level one) and
every Standard-Model embedding at point B.

Fast: the saturated blocks, the root systems of Gamma_L at A, B and at the A2(-2)^2 plane
(A1^6 + E6 + E7), the gauge algebra with levels there (su(4) at level one, about 40 s), and
the SM index at point B (frozen spectrum of core_twenty). Slow (STRINGS4D_SLOW=1): the plane
census, the exhaustive vacuum search for one embedding, and the spectrum at the new point."""

import os
from collections import Counter
from fractions import Fraction as F

import pytest

from strings4d import core_twentytwo as c

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"

# the B6 plane A2(-2) + A2(-2) (saturated-block coordinates) and the B3 atom line
E7_PLANE = ((0, 0, -1, -1, 0, 0, 0, 0), (0, 0, 0, -1, 0, 0, 0, 0),
            (-1, -1, 0, 0, 0, 0, 0, 0), (0, -1, 0, 0, 0, 0, 0, 0))


def test_r440_blocks_and_known_points():
    """Saturated B3 and B6 equal the atom sums (det 15552, 576); the D4 points give
    A5^3 + E6 (A, det 12) and A1^3 + A11 + E6 (B, det 12)."""
    for blk, det in (("B3", 15552), ("B6", 576)):
        b = c.block(blk)
        assert b["det"] == b["atom_det"] == det
    a3 = c.atom_b3()
    ra = c.root_type(c.d4_point("A"), a3)
    rb = c.root_type(c.d4_point("B"), a3)
    assert (c.root_name(ra[0]), ra[1]) == ("A5^3 + E6", 12)
    assert (c.root_name(rb[0]), rb[1]) == ("A1^3 + A11 + E6", 12)


def test_r440_e7_plane_root_system():
    """The B6 plane A2(-2)^2 (det 144) with the B3 atom: Gamma_L = A1^6 + E6 + E7, det 432."""
    rt = c.root_type(E7_PLANE, c.atom_b3())
    assert (c.root_name(rt[0]), rt[1]) == ("A1^6 + E6 + E7", 432)


def test_r441_su4_level_one():
    """At that point g0 = su(4)_1 + su(2)_1^2 + sp(6)_1 + su(2)_3^2 + u(1)^4 (dim 52, rank 14);
    at B the levels of core-20 (su(4)_2) are reproduced."""
    name = c.register("E7", E7_PLANE, c.atom_b3())
    g = c.g0_levels(name)
    assert g["dim"] == 52 and g["rank"] == 14 and g["u1"] == 4
    assert sorted((t, round(float(k))) for t, k in g["factors"]) == [
        ("sp(6)", 1), ("su(2)", 1), ("su(2)", 1), ("su(2)", 3), ("su(2)", 3), ("su(4)", 1)]


def _embedding():
    s3 = c.su3_embeddings()[0]
    return s3, c.su2_embeddings(s3)[2]


def test_r443_sm_index_point_b():
    """Point B, su(3)_c in su(4)_2 (4 -> 3 + 1) and su(2)_L a short-root su(2) of sp(4): the
    index allows two SM families for a suitable hypercharge (Y orthogonal to t_A); with the
    R421 vacuum (Y(vev) = 0) none."""
    s3, s2 = _embedding()
    ct = c._ct()
    names = [f["type"] for f in ct.point_b()["factors"]]
    fac = {r: i for i, rs in enumerate(ct.factor_roots()) for r in rs}
    assert names[s3[2]] == "su(4)"
    assert names[fac[s2[0]]] == "sp(4)" and c._fip(s2[0], s2[0]) == 1  # short root
    net = c.sm_net(s3, s2)["net"]
    r = c.max_families(net, depth=0)
    assert r["k"] == 2 and r["flip"]
    assert c.max_families(net, depth=0, extra=c.vev_equations(s3, s2))["k"] == 0
    assert c.realizable(s3, s2)


def test_r443_diagonal_colour_not_realizable():
    """A diagonal su(3) in su(4) + sp(6) needs a state charged under both: none at point B."""
    diag = [s for s in c.su3_embeddings() if s[2] < 0]
    assert diag
    s2 = c.su2_embeddings(diag[0])[0]
    assert not c.realizable(diag[0], s2)


@pytest.mark.skipif(not SLOW, reason="slow: set STRINGS4D_SLOW=1 (about 5 min)")
def test_r444_no_vacuum_keeps_hypercharge():
    """Exhaustive flat search for the embedding of test_r443: no D-flat set of su(3)_c x
    su(2)_L-singlet vevs is neutral under any family hypercharge."""
    s3, s2 = _embedding()
    r = c.sm_vacuum_exhaustive(s3, s2)
    assert r["spaces"] == 72 and r["d_flat_flats"] == 0 and r["best"] == 0


@pytest.mark.skipif(not SLOW, reason="slow: set STRINGS4D_SLOW=1 (about 3 min)")
def test_r440_plane_census_small():
    """Planes with majorant <= 8: 481 B6 planes (432 D4, 48 det 36, 1 det 144)."""
    pl = c.b6_planes((-2, -4), 8)
    assert Counter(d for d, _ in pl) == Counter({4: 432, 36: 48, 144: 1})


def test_r444_flat_search_finds_vacua_without_hypercharge():
    """Control for R444: with no hypercharge condition the same flat search finds D-flat sets of
    su(3)_c x su(2)_L-singlet vevs (checked exactly), so its empty result in R444 is meaningful."""
    s3, s2 = _embedding()
    net, qs, dim = c.flat_search_inputs(s3, s2)
    r = c.flat_search(net, qs, c._targets(True), [], dim, max_nodes=200, stop_first=True)
    assert r["found"] and r["found"][0]["exact_feasible"]


@pytest.fixture
def e7_point():
    c.use_point(c.E7_DATA)
    yield
    c.use_point(None)


def test_r441_e7_spectrum_and_pati_salam(e7_point):
    """Frozen su(4)_1-point spectrum (frame (0, 2), level-matched): 374 chirals (100 + 32 +
    122 + 120), t_A central with |t_A|^2 = 2912; Pati-Salam index: at most one family
    (su(2)_L level 1, su(2)_R level 3: n_L = 3, n_R = 1); with both level-one su(2): 1 and 0."""
    ct = c._ct()
    st = ct.point_b()["states"]
    assert len(st) == 374
    assert Counter(t for _, t, _ in st) == Counter({0: 100, 1: 32, 2: 122, 3: 120})
    a = ct.anomalous()
    assert a["central"] and a["norm"] == 2912
    r = c.ps_index_frozen()
    assert r["families"] == 1 and r["level_su4"] == 1
    best = [p for p in r["pairs"] if min(p["n_L"], p["n_R"]) >= 1]
    assert {(p["L"][1], p["R"][1]) for p in best} == {("1", "3"), ("3", "1")}
    lv1 = [p for p in r["pairs"] if p["L"][1] == "1" and p["R"][1] == "1"]
    assert sorted(abs(p["n_L"]) + abs(p["n_R"]) for p in lv1) == [1, 1, 1, 1]


def test_r445_e7_standard_model_counts(e7_point):
    """Y = T3_R + (B - L)/2 with su(2)_L level 1 (factor 2), su(2)_R level 3 (factor 3):
    n_Q, n_u, n_d, n_L, n_e = 4, 1, 7, 10, 2 (one net family), k_Y = 11/3; with both su(2)
    at level 1 (factors 2, 4): k_Y = 5/3 and n_u = n_e = 0 in every orientation."""
    r = c.ps_hypercharge_counts(2, 3)
    assert r["k_Y"] == F(11, 3)
    assert r[(1, True)] == {"Q": 4, "u": 1, "d": 7, "L": 10, "e": 2}
    assert max(min(v.values()) for k, v in r.items() if k != "k_Y") == 1
    r = c.ps_hypercharge_counts(2, 4)
    assert r["k_Y"] == F(5, 3)
    assert all(v["u"] == 0 and v["e"] == 0 for k, v in r.items() if k != "k_Y")


def test_r441_e7_singlet_vacuum(e7_point):
    """Three full g0-singlet vevs (two untwisted E3, one theta^2) cancel the FI term exactly,
    F-flat by absence to all orders (bound 7); unbroken: the whole semisimple part + one
    anomaly-free u(1) (dim 49). The Pati-Salam index above survives."""
    ct = c._ct()
    S = [34, 36, 161]
    assert ct.exact_weights(S) == [24, 12, 24, 1]
    assert ct.all_orders_bound(S)["degree"] == 7 and ct.flat_degree(S, 7) == 7
    ub = ct.unbroken(S)
    assert ub["dim"] == 49 and ub["u1"] == 1
    an = ct.u1_anomalies_after(S)
    assert an["trQ"] == [0] and an["trQ3"] == [0]


@pytest.mark.skipif(not SLOW, reason="slow: set STRINGS4D_SLOW=1 (about 15 min)")
def test_r441_e7_frames_agree():
    """Only 4 of the 24 frame candidates are level-matched; two of them give the same net
    content, Green-Schwarz with kappa = 1/4 (Tr Q_A = 728, Tr Q_A^3 = 33124, h_A^2 = 182), and
    the frozen spectrum is that of frame (0, 2)."""
    import json

    from strings4d import core_seventeen as c17

    name = c.register("E7", E7_PLANE, c.atom_b3())
    assert [len(c17.n0_new(name, k, which=(0, 0))) for k in (1, 2)] == [0, 0]
    nets = []
    for w in ((0, 2), (2, 2)):
        rep = c17.point_report(name, which=w)
        assert rep["factorizes"] and rep["kappa"] == F(1, 4)
        assert (rep["trQA"], rep["trQA3"], rep["normA"]) == (728, 33124, 182)
        nets.append(sorted(c.net_semisimple(name, w)["net"].values()))
    assert nets[0] == nets[1] == [1, 1, 1, 1, 2]
    assert c.build_point(name, (0, 2)) == json.loads(c.E7_DATA.read_text())
