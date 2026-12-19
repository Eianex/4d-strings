"""Tests for R540- (notes/core-27.md): 6A x Z6-II at its rational points -- the core-17 frame
for Z6-II (with real -1 bosons), the census of enhanced points, the textbook Pati-Salam points,
their vacua, the Standard-Model index and the running with k_Y = 5/3.

Fast (about 2 min in total): census blocks and signatures, component-wise g0 levels at the
Gepner point and at point B, real-boson phases, everything on the frozen spectra
core_twentyseven_point_{gepner,ps,ps2}.json. Slow (STRINGS4D_SLOW=1): the PS point spectrum from
scratch (frame (0, 1), with one real -1 boson)."""

import os
from collections import Counter
from fractions import Fraction as F

import pytest

from strings4d import core_twentyseven as m
from strings4d import core_twentytwo as c22

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"


@pytest.fixture
def restore():
    yield
    c22.use_point(None)


def test_r540_gepner_levels_component_wise():
    """g0_fast (one sigma-orbit of g_L components at a time) reproduces core_twentytwo.g0_levels
    at the Z6-II Gepner point (su(4)_1^2 + sp(4)_1 + sp(6)_1 + su(2)_1^2 + u(1)^5, as core-14)
    and at the Z6-I point B (sp(4)_1 + su(4)_2 + sp(6)_1 + su(2)_3 + u(1)^3, as core-22)."""
    g = m.g0_fast("II-gepner")
    assert [(t, float(lv)) for t, lv in g["factors"]] == [
        ("sp(4)", 1.0), ("sp(6)", 1.0), ("su(2)", 1.0), ("su(2)", 1.0), ("su(4)", 1.0),
        ("su(4)", 1.0)]
    assert (g["u1"], g["dim"], g["rank"]) == (5, 72, 18)
    b = m.g0_fast("B")
    assert [(t, float(lv)) for t, lv in b["factors"]] == [
        ("sp(4)", 1.0), ("sp(6)", 1.0), ("su(2)", 3.0), ("su(4)", 2.0)]
    assert (b["u1"], b["rank"]) == (3, 12)


def test_r541_census_blocks_and_signatures():
    """Z6-II right planes: 97 A2(-k) lines in B6 (k <= 3), 265 in B3, 265 negative planes in B2
    (majorant <= 12); short-vector signatures by glue class collapse B6 and B2 to 5 classes
    each; the Gepner triple gives Gamma_L roots E6 + D7 + E7, det 27."""
    l6, l3, p2 = m.rotation_lines("B6"), m.rotation_lines("B3"), m.b2_planes()
    assert (len(l6), len(l3), len(p2)) == (97, 265, 265)
    assert Counter(k for k, _ in l6) == {1: 24, 2: 48, 3: 25}
    assert len(m.signature_classes("B6", tuple(l6))) == 5
    assert len(m.signature_classes("B2", tuple(p2))) == 5
    assert m.root_type(*m.gepner_triple()) == (((72, 6), (84, 7), (126, 7)), 27)


def test_r540_real_boson_phases():
    """A real boson twisted by -1: R = sqrt(eta / theta[1/2 + a, 1/2 + b]); the numerically fixed
    S and T constants square to core_twelve's complex-boson phases, and the untwisted constant
    is -i sqrt 2 (its square is core_twelve's -2 sin(pi/2))."""
    from strings4d.rootless_spectrum import e

    i = 1j
    for al, be in [(F(0), F(1, 2)), (F(1, 2), F(0)), (F(1, 2), F(-1)), (F(1, 2), F(3, 2))]:
        aa, bb = F(1, 2) + al, F(1, 2) + be
        rs = m._rb_value(al, be, i) / m._rb_value(be, -al - 1, i)
        assert abs(rs**2 - e(-aa * bb)) < 1e-9
        rt = m._rb_value(al, be, i + 1) / m._rb_value(al, be + al + 1, i)
        assert abs(rt**2 - e(F(1, 24)) / e(-aa * (aa + 1) / 2)) < 1e-9
    c0 = m._untwisted_real_target(i) / m._rb_value(F(0), F(1, 2), i)
    assert abs(c0 + 1j * 2**0.5) < 1e-9


def test_r540_gepner_frozen_spectrum(restore):
    """Z6-II Gepner point through the core-17 frame (frame (0, 2)): 136 + 64 + 32 + 144 + 58 = 434
    chirals sector by sector as core-14 (R332), t_A central with |t_A|^2 = 5760 (R333). No
    Pati-Salam or SM family for any su(4) x su(2) x su(2) choice with Y = T3_R + (B - L)/2."""
    m.load(m.GEPNER_DATA)
    c = m._ct()
    pb = c.point_b()
    assert Counter(t for _, t, _ in pb["states"]) == {0: 136, 1: 64, 2: 32, 3: 144, 4: 58}
    a = c.anomalous()
    assert a["norm"] == 5760 and a["central"]
    types = [f["type"] for f in pb["factors"]]
    s2 = [i for i, t in enumerate(types) if t == "su(2)"]
    best = 0
    for i4 in [i for i, t in enumerate(types) if t == "su(4)"]:
        for il in s2:
            for ir in s2:
                if il != ir:
                    best = max(best, max(r[3] for r in m.ps_sm_scan(i4, il, ir)))
    assert best == 0


def test_r542_pati_salam_point(restore):
    """The c52 point (B6 A2(-1) line, B3 A2(-3) line, B2 A1(-1)^2 plane; Gamma_L roots
    A1 + A2 + D6 + D8): g0 = su(4)_1^2 + su(2)_1^3 + u(1)^10, 345 chirals, Green-Schwarz.
    With su(4) = factor 0, su(2)_L = factor 2, su(2)_R = factor 4 and Y = T3_R + (B - L)/2:
    k_Y = 5/3 and the true SM index is exactly one family, with no other net SM irrep."""
    m.load(m.PS_DATA)
    c = m._ct()
    pb = c.point_b()
    assert [f["type"] for f in pb["factors"]] == ["su(4)", "su(4)", "su(2)", "su(2)", "su(2)"]
    assert all(c.ip(a, a) == 2 for f in pb["factors"] for a in f["simple"])  # all level 1
    assert Counter(t for _, t, _ in pb["states"]) == {0: 89, 1: 64, 2: 35, 3: 96, 4: 61}
    assert c.anomalous()["norm"] == 1120 and c.anomalous()["central"]
    v = m.ps_vectors(0, 2, 4, 0, 1)
    assert v["k_Y"] == F(5, 3)
    r = m.sm_index(v)
    assert r["counts"] == {"Q": 1, "u": 1, "d": 1, "L": 1, "e": 1} and r["other"] == {}
    assert max(x[3] for x in m.ps_sm_scan(0, 2, 4)) == 1


def test_r543_pati_salam_vacuum_and_obstruction(restore):
    """Three full g0-singlets (weights 12, 12, 36) cancel the FI term: D-flat, no F source up to
    degree 6 and the LP bound caps psi phi^n at n <= 2, so F-flat to all orders; the whole
    semisimple group survives with anomaly-free u(1)s. Breaking PS -> SM is D-obstructed: the
    only SM-singlet with B - L != 0 is the family's nu^c, so no D-flat vertex exists."""
    from strings4d import core_twentyfive as c25

    m.load(m.PS_DATA)
    c = m._ct()
    vac = [150, 151, 174]
    assert c.exact_weights(vac) == [12, 12, 36, 1]
    assert c.flat_degree(vac, 6) == 6
    assert c25.all_orders_lp(vac) == {"pointed": True, "degree": 3}
    ub = c.unbroken(vac)
    assert ub["types"] == ["su(2)", "su(2)", "su(2)", "su(4)", "su(4)"] and ub["u1"] == 7
    assert all(q == 0 for q in c.u1_anomalies_after(vac)["trQ"])
    v = m.ps_vectors(0, 2, 4, 0, 1)
    cl = c.classes()
    bl = [i for i in m.sm_singlets(v) if c.ip(cl[i][0][0], v["BL"])]
    assert len(bl) == 1 and cl[bl[0]][0][1] == 1
    assert m.ps_breaking_search(v, seeds=range(4)) == []


def test_r544_second_pati_salam_point(restore):
    """The c33 point (B6 A2(-2), B3 A2(-1), B2 A2(-2); Gamma_L roots A1^3 + A2^2 + A5 + D7):
    g0 = su(4)_1 + su(2)_1^6 + su(2)_3 + u(1)^8, 302 chirals; net content under the semisimple
    part only (4,2,1) + (4b,1,2): the SM index is exactly one family, k_Y = 5/3; a 3-singlet
    all-orders flat vacuum keeps it; the same B - L obstruction."""
    m.load(m.PS2_DATA)
    c = m._ct()
    assert Counter(t for _, t, _ in c.point_b()["states"]) == {0: 68, 1: 64, 2: 32, 3: 80,
                                                               4: 58}
    v = m.ps_vectors(0, 1, 2, 0, 1)
    assert v["k_Y"] == F(5, 3)
    r = m.sm_index(v)
    assert r["counts"] == {"Q": 1, "u": 1, "d": 1, "L": 1, "e": 1} and r["other"] == {}
    vac = [136, 142, 146]
    assert c.exact_weights(vac) == [12, 36, 36, 1] and c.flat_degree(vac, 6) == 6
    cl = c.classes()
    assert len([i for i in m.sm_singlets(v) if c.ip(cl[i][0][0], v["BL"])]) == 1


def test_r546_two_family_point(restore):
    """The c48 point (B6 A2(-3), B3 A2(-1), B2 A2(-1); Gamma_L roots A2^2 + A5 + D4 + E7):
    g0 = su(4)_1 + su(2)_1^6 + su(2)_2 + su(3)_2 + u(1)^6, 332 chirals. With su(2)_L = factor 1,
    su(2)_R = factor 5 and Y = T3_R + (B - L)/2: exactly two SM families (signed index 2, 2, 2,
    2, 2 read CP-conjugated), nothing else net, k_Y = 5/3. No vacuum of full g0-singlets (the
    FI cone is empty); a PS-singlet vacuum keeps the families, D-flat but F-flat only to
    degree 3 (the all-orders bound asks for 5)."""
    from strings4d import core_twentyfive as c25

    m.load(m.PS3_DATA)
    c = m._ct()
    assert Counter(t for _, t, _ in c.point_b()["states"]) == {0: 98, 1: 64, 2: 32, 3: 80,
                                                               4: 58}
    v = m.ps_vectors(2, 1, 5, 0, 1)
    assert v["k_Y"] == F(5, 3)
    r = m.sm_index(v)
    assert r["counts"] == {"Q": -2, "u": -2, "d": -2, "L": -2, "e": -2}
    assert r["families"] == 2 and r["other"] == {}
    assert c.lp_vertex(m.full_singlets()) is None
    vac = [54, 91, 92, 199]
    assert c.exact_weights(vac) == [96, 12, 12, 96, 1]
    assert all(c.ip(c.classes()[i][0][0], v["Y"]) == 0 for i in vac)
    assert c.flat_degree(vac, 5) == 3
    assert c25.all_orders_lp(vac) == {"pointed": True, "degree": 5}


def test_r545_running_ky_five_thirds():
    """R402 running with k_Y = 5/3 (both su(2) at level 1): MSSM above 1 TeV gives
    sin^2 = 0.216 (one loop), 0.218 (two loops), alpha_s = 0.21 / 0.24; SM only: 0.174 and
    alpha_s non-perturbative. No thresholds."""
    from strings4d import ky_running

    r = ky_running.both(5 / 3)
    assert abs(r["mssm_1l"]["sin2"] - 0.2155) < 1e-3 and abs(r["mssm_2l"]["sin2"] - 0.2178) < 1e-3
    assert 0.2 < r["mssm_1l"]["alpha_s"] < 0.25
    assert abs(r["sm_1l"]["sin2"] - 0.1735) < 1e-3


@pytest.mark.skipif(not SLOW, reason="slow: the PS point spectrum from scratch (~5 min)")
def test_r542_pati_salam_point_from_scratch():
    """Recompute the PS point: one real -1 boson, frame (0, 1) level-matched; the net
    semisimple content contains exactly one (4,2,1) + (4b,1,2) for su(4)_1 x su(2)_1 x su(2)_1;
    the frozen JSON agrees."""
    import json

    raw = json.loads(m.PS_DATA.read_text())
    name = m.register("II-ps", *[tuple(map(tuple, r)) for r in raw["rep"]])
    assert m._left_bosons(m.c17.frame(name, which=(0, 0)))[2] == 1
    assert m.level_matched_frames(name) == [(0, 1)]
    ns = c22.net_semisimple(name, (0, 1))
    fam = [r for r in m.ps_index(ns) if r[5] > 0 and r[6] > 0]
    assert fam and all(r[5] == r[6] == 1 for r in fam)
    assert len(m.build_point(name, (0, 1))["states"]) == len(raw["states"])
