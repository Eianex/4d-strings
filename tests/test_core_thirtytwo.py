"""Tests for R620- (notes/core-32.md): the generic level-1-colour reducers reproduce core-30, the
three-u^c filter and its Cauchy-Schwarz anatomy (R624).

Fast (about 1-2 min): frozen spectra already in the repo only."""

import json
from fractions import Fraction as F

import pytest

from strings4d import core_thirty as c30
from strings4d import core_thirtytwo as m
from strings4d import core_twentyseven as c27
from strings4d import core_twentytwo as c22


@pytest.fixture
def restore():
    yield
    c22.use_point(None)


def _tri():
    raw = json.loads(c30.TRI_DATA.read_text())
    raw["name"] = "D4+E7+E8"
    return raw


def test_r620_reducers_reproduce_core30(restore):
    """bal_point at the E7 point (colour = factor 1, su(2)_L = factor 4) and at D4 + E7 + E8
    gives exactly the multiplets of core_thirty; the three-u^c price at E7 is 430/249 (R601)."""
    from strings4d import core_twentyeight as c28

    a = m.bal_point(m.e7_raw(), (c28.COLOUR, 0), (c28.SU2L, 0))
    assert a.mults == c30.e7_point().mults
    assert m.uc_price(a)["price"] == F(430, 249)
    b = m.bal_point(_tri(), (2, 0), (3, 0))
    assert b.mults == c30.tri_point(colour=2, weak=(3, 0)).mults


def test_r620_gen_point_c48(restore):
    """gen_point at the frozen c48 point (colour = a root A2 of the su(4)_1, su(2)_L = factor 1)
    has the multiplet kinds of core_thirty.ct_point (another, Weyl-conjugate A2); its
    CP-conjugate reading passes the u^c filter (652/393 < 1.7) even though three full families
    cost 239/30 (R602): the filter is necessary, not sufficient."""
    emb = [e for e in m.embeddings(c27.PS3_DATA) if e[1] == 2 and e[3] == 1]
    (a, b), i3, al, il = emb[0]
    pt = m.gen_point(c27.PS3_DATA, a, b, al, i3, il)
    ref = c30.ct_point("c48")
    assert sorted((h, n, k) for h, n, _, k in pt.mults) == sorted((h, n, k) for h, n, _, k
                                                                  in ref.mults)
    assert m.uc_price(c30.conjugate(pt))["price"] == F(652, 393)
    assert m.uc_price(c30.conjugate(ref))["price"] == F(652, 393)


def test_r624_cauchy_schwarz_anatomy():
    """Y . (r_1 + r_2 + r_3) = -2 gives k_Y >= 8 / |P|^2 with P the hypercharge-space part of
    p_1 + p_2 + p_3, and |P|^2 = 3 sum |p_i|^2 - sum |p_i - p_j|^2 - 6 - A^2 exactly (A: the
    anomalous charge of the triple). Three untwisted u^c (roots, |p|^2 = 2, p_i . p_j <= 1):
    k_Y >= 4/3, attained at D4 + E7 + E8; at E7 (CP-conjugate reading, su(2)_L = factor 0) the
    untwisted triple costs 176/129 with bound 80/59 (A^2 = 1/10)."""
    raw = _tri()
    an = m.uc_anatomy(m.bal_point(raw, (0, 0), (1, 0)))
    assert an["price"] == an["bound"] == an["cs_bound"] == "4/3"
    assert an["lattice_gram"] == [["2", "1", "1"], ["1", "2", "1"], ["1", "1", "2"]]
    assert an["A2"] == "0" and all(s == {"0": 3} for s in an["sectors"])
    e7 = c30.conjugate(m.bal_point(m.e7_raw(), (1, 0), (0, 0)))
    an = m.uc_anatomy(e7)
    assert an["price"] == "176/129" and an["bound"] == an["cs_bound"] == "80/59"
    assert an["A2"] == "1/10" and an["bound_no_tr"] == "4/3"
    # E7, direct reading of core-30: the anomalous charge lifts the bound from 16/11 to 720/431
    an = m.uc_anatomy(m.bal_point(m.e7_raw(), (1, 0), (4, 0)))
    assert an["price"] == "430/249" and an["bound"] == "720/431" and an["bound_no_tr"] == "16/11"


def test_r621_three_families_inside_su6():
    """D4 + E7 + E8, colour and su(2)_L inside su(6)_1 (SU(5)-like), CP-conjugate reading: the
    complete search gives 3 families at k_Y = 5/3 exactly (attained); at that Y the net SM
    content is exactly three families and nothing else, every free colour singlet has integer
    electric charge, and Y lies in the su(6) Cartan."""
    pt = m.su6_point()
    v = c30.verify(pt, m.SU6_FLAT, None, 3)
    assert v["exact"] == F(5, 3) and v["attained"]
    fam = {((1, 0), 1, F(1, 6)), ((0, 1), 0, F(-2, 3)), ((0, 1), 0, F(1, 3)),
           ((0, 0), 1, F(-1, 2)), ((0, 0), 0, F(1))}
    assert m.net_sm(pt, v["x"]) == {k: 3 for k in fam}
    lc = c30.light_charges(pt, v["x"])
    assert all((y + F(n, 2)).denominator == 1 for n, y in lc)


def test_r621_spectrum_anomaly_free():
    """Every Cartan U(1) with Tr q = 0 is anomaly-free on the chi-free D4 + E7 + E8 spectrum of
    core-30 (and, as a control, on the E7 point): Tr q1 q2 q3 = 0 exactly."""
    assert all(t == 0 for t in m.cubic_u1_traces(m.tri_raw(), trials=2))
    assert all(t == 0 for t in m.cubic_u1_traces(m.e7_raw(), trials=1))


def test_r622_su5_cannot_break():
    """At the 5/3 hypercharge every SM-singlet Y = 0 weight is orthogonal to the 10 positive
    roots of su(5) (SM + 6 leptoquark roots): no SM-preserving vacuum breaks SU(5). Forcing an
    SU(5)-charged SM singlet to Y = 0 (needed to break it) costs k_Y >= 2197/987 with three
    families (complete search; one of the five cases here)."""
    raw = m.tri_raw()
    pt = m.su6_point()
    x = c30.verify(pt, m.SU6_FLAT, None, 3)["x"]
    y = m.full_y(raw, m.SU6_COLOUR, m.SU6_WEAK, [-v for v in x])
    r = m.su5_unbroken_roots(raw, y)
    assert r["positive_roots"] == 15 and r["unbroken"] == 10
    f = c30.floor(pt, 3, extra=((m.SU5_BREAKERS[2], F(0)),))
    assert f["exact"] == F(2197, 987)


def test_r625_su6_net_content():
    """The su(6)_1 of D4 + E7 + E8 has its simple roots stored out of chain order (chain
    3 - 2 - 0 - 1 - 4). With the conjugation of that chain the net content is 3 x 15 + 6 x 6bar
    = 3 x (15 + 2 x 6bar), anomaly-free (3 x 2 - 6 x 1 = 0): three SU(6) families. Reversing the
    stored labels instead reproduces the anomalous 6 x 6bar + 10 x 15bar of R555."""
    r = m.factor_net(m.tri_raw(), 0)
    assert r["chain"] in ([3, 2, 0, 1, 4], [4, 1, 0, 2, 3])
    assert r["net"] == {(0, 1, 0, 0, 0): 3, (0, 0, 0, 1, 0): 6}
    assert r["naive"] == {(0, 0, 0, 0, 1): 6, (0, 0, 0, 1, 0): 10}
