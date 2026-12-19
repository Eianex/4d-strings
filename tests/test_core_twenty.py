"""Tests for R420-R423 (notes/core-20.md): 6A x Z6-I at the D4 point B -- FI term, a D/F-flat
vacuum with two g0-singlet vevs, the unbroken group, the light spectrum and the Pati-Salam test.

The fast tests read the frozen point-B spectrum (core_twenty_point_b.json, frame candidate
(0, 1) of R377); exact in the charges. The slow ones rebuild it from core_seventeen (about
2 minutes per frame) and repeat the vacuum in another frame candidate."""

import json
import os
from collections import Counter
from fractions import Fraction as F

import pytest

from strings4d import core_twenty as c

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"


def test_r420_fi_term_point_b():
    """374 chirals (100 + 32 + 122 + 120 by sector); t_A central with |t_A|^2 = 2176 = 16 x 136
    (t_A = 4 h_A, Tr q_A = 544); Tr Q_A = |t_A| ~ 46.6 and sqrt(xi)/M_P ~ 0.111 at g^2 = 1/2;
    net semisimple content as R377."""
    st = c.point_b()["states"]
    assert len(st) == 374
    assert Counter(t for _, t, _ in st) == Counter({0: 100, 1: 32, 2: 122, 3: 120})
    a = c.anomalous()
    assert a["central"] and a["norm"] == 2176
    assert abs(a["sqrt_xi_over_MP"] - 0.1109) < 1e-3
    nc = c.net_content([], keep_u1=False)
    assert nc["types"] == ["su(4)", "sp(4)", "sp(6)", "su(2)"]
    assert nc["levels"] == [2, 1, 1, 3]
    assert sorted((d, m) for (d, _, _), m in nc["net"].items()) == [
        ((4, 1, 1, 1), 4), ((4, 1, 1, 2), 2), ((4, 4, 1, 1), 2), ((10, 1, 1, 1), 2)]


def test_r421_vacuum_two_singlets():
    """Two g0-singlet vevs (theta^2 with Q_A = -5/204, untwisted E_3 with Q_A = -1/34 in units
    of |t_A|), w = (12, 24): D-flat exactly; F-flat by absence to all orders (bound 5); the whole
    semisimple part survives, only one u(1) left (anomaly free); the net chiral content under
    the semisimple part is that of R377."""
    S = c.vacuum_indices(c.VACUUM_B)
    assert all(c.singlet_of(i, (0, 1, 2, 3)) for i in S)
    assert [c.q_anomalous(c.classes()[i][0][0]) for i in S] == [F(-5, 204), F(-1, 34)]
    assert c.exact_weights(S) == [12, 24, 1] and not c.conflicts(S)
    b = c.all_orders_bound(S)
    assert b["degree"] == 5 and c.flat_degree(S, b["degree"]) == b["degree"]
    ub = c.unbroken(S)
    assert ub["types"] == ["sp(4)", "sp(6)", "su(2)", "su(4)"] and ub["dim"] == 50
    assert ub["u1"] == 1
    an = c.u1_anomalies_after(S)
    assert an["trQ"] == [0] and an["trQ3"] == [0] and not any(any(x) for x in an["mixed"])
    nc = c.net_content(S)
    assert nc["u1"] == 1 and nc["n_net"] == 10
    assert [round(x, 4) for x in c.vev_sizes(S)] == [0.0563, 0.0796]


def test_r422_light_spectrum():
    """All mass terms Phi Phi phi^n at the vacuum (degree <= 7 is all orders): only 8 of the 61
    g0 irreps get a mass (two 6 of sp(6), four su(2) doublets, two (5, 2) of sp(4) x su(2));
    53 irreps (334 states) stay massless, including the net content and vector-like
    2 (4 + 4b) + 3 [(4,2) + (4b,2)] + (4,4) + (4b,4) of su(4) x su(2) and su(4) x sp(4)."""
    S = c.vacuum_indices(c.VACUUM_B)
    assert c.mass_degree_bound(S) == 7
    ls = c.light_spectrum(S, dmax=7)
    assert (ls["n_irreps"], ls["rank"], ls["massless_states"]) == (61, 8, 334)
    lt = ls["light"]
    assert (lt[((4, 1, 1, 1), "R")], lt[((4, 1, 1, 1), "Rb")]) == (6, 2)
    assert (lt[((4, 1, 1, 2), "R")], lt[((4, 1, 1, 2), "Rb")]) == (5, 3)
    assert (lt[((4, 4, 1, 1), "R")], lt[((4, 4, 1, 1), "Rb")]) == (3, 1)
    assert lt[((10, 1, 1, 1), "Rb")] == 2
    assert dict(ls["massive"]) == {((1, 1, 6, 1), "R=Rb"): 2, ((1, 1, 1, 2), "R=Rb"): 4,
                                   ((1, 5, 1, 2), "R=Rb"): 2}


def test_r423_pati_salam():
    """su(4)_2 x [sp(2) x sp(2) = so(4) in sp(4)_1]: net 2 (4,2,1) + 2 (4,1,2) + 8 (4,1,1) +
    2 (10b,1,1): n_L = 2 but n_R = -2 (the su(2)_R doublets are 4, not 4b): no SM-like Pati-Salam
    family. Same with su(2)_L = the su(2)_3 factor; with su(2)_R in sp(6), n_R = 0."""
    for emb, lv, nr in (("sp4", [2, 1, 1], -2), ("su2+sp4", [2, 3, 1], -2),
                        ("su2+sp6", [2, 3, 1], 0)):
        p = c.pati_salam(emb)
        assert p["levels"] == lv and p["n_L"] == 2 and p["n_R"] == nr, emb
        assert p["net"][("10b", 1, 1)] == 2
        assert ("4b", 1, 2) not in p["net"] and ("4b", 2, 1) not in p["net"]


@pytest.mark.skipif(not SLOW, reason="slow; set STRINGS4D_SLOW=1")
def test_r420_frozen_data_matches_core_seventeen():
    """The frozen spectrum equals the one rebuilt from core_seventeen (frame (0, 1))."""
    b = c.build_point_b((0, 1))
    raw = json.loads(c.DATA.read_text())

    def key(st):
        return Counter((tuple(w), t, tuple(r)) for w, t, r in st)

    assert key(b["states"]) == key(raw["states"]) and b["fgram"] == raw["fgram"]
    assert sorted(map(tuple, b["roots"])) == sorted(map(tuple, raw["roots"]))


@pytest.mark.skipif(not SLOW, reason="slow; set STRINGS4D_SLOW=1")
def test_r421_r423_other_frame(tmp_path):
    """Frame candidate (3, 2): the best D-flat vertex is again two singlets with w = (24, 12),
    flat to all orders, unbroken semisimple part + u(1); same light count and Pati-Salam."""
    old = c.DATA
    try:
        p = tmp_path / "b32.json"
        p.write_text(json.dumps(c.build_point_b((3, 2))))
        c.use_data(p)
        r = c.search(list(range(len(c.classes()))), seeds=range(30), dmax=5)
        S = r[0]["S"]
        assert sorted(r[0]["w"][:-1]) == [12, 24] and r[0]["dim"] == 50 and r[0]["u1"] == 1
        assert c.flat_degree(S, c.all_orders_bound(S)["degree"]) == 5
        ls = c.light_spectrum(S, dmax=c.mass_degree_bound(S))
        assert (ls["rank"], ls["massless_states"]) == (8, 334)
        assert (c.pati_salam("sp4")["n_L"], c.pati_salam("sp4")["n_R"]) == (2, -2)
    finally:
        c.use_data(old)
