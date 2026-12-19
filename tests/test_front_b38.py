"""Tests for strings4d.front_b38 (notes/front-b-38.md, R1940-R1947).

Fast tests (about 40 s with one CPU): k fixes the two Narain points, and the pattern test on a toy.
The exact-engine tests need STRINGS4D_SLOW=1 (about 6 min per point and torsion, 4 of them)."""

import os
from collections import Counter
from fractions import Fraction as Fr

import pytest

from strings4d import front_b31 as b31
from strings4d import front_b34 as b34
from strings4d import front_b38 as m

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="slow")
HALF = Fr(1, 2)


def _census(name, torsion):
    return m.census(m.point_data(name, torsion)["spec"])


def _lr(c):
    return {k: (v["L"], v["R"], v["charges"], v["V"]) for k, v in c.items()}


def test_r1940_k_fixes_vw_and_pstar():
    assert m.k_fixes_point(m.POINTS["V_W"])
    assert m.k_fixes_point(m.POINTS["P*"])


def test_patterns_detect_a_toy_quark_doublet():
    # A2 x A1 toy in 6 coordinates: a triangle times a pair is one (3,2) pattern per su(2) root
    a, b, r = (1, 0, 0, 0, 0, 0), (0, 1, 0, 0, 0, 0), (0, 0, 1, 0, 0, 0)
    roots = {a, b, m._add(a, b), r}
    roots |= {tuple(-x for x in w) for w in roots}
    tri = [(0,) * 6, a, m._add(a, b)]
    st = tri + [m._add(q, r) for q in tri]
    p = m.patterns(st, roots)
    assert p["triangles"] == 2 and p["quark_doublets"] == 2
    assert m.patterns(tri, roots)["quark_doublets"] == 0


@SLOW
@pytest.mark.parametrize("name", ["V_W", "P*"])
@pytest.mark.parametrize("torsion", ["+", "-"])
def test_r1940_phases_are_moduli_independent_slow(name, torsion):
    d = m.point_data(name, torsion)        # raises unless all 12 sectors are integral
    for s in (d["support1"], d["support3"]):
        assert s["outside"] == 0 and s["closure"] < 1e-6
    assert (d["support1"]["pairs"], d["support3"]["pairs"]) == (48, 6)


@SLOW
def test_r1941_vw_spectrum_torsion_plus_slow():
    c = _lr(_census("V_W", "+"))
    assert c["1"] == (42, 42, 7, 22)
    assert c["θ"] == (51, 0, 17, 0) and c["θk"] == (30, 0, 10, 0)
    assert c["θ²"] == (6, 12, 6, 0) and c["θ²k"] == (12, 6, 6, 0)
    assert c["θ³"] == (13, 13, 14, 0) and c["θ³k"] == (42, 42, 23, 0) and c["k"] == (22, 22, 7, 0)
    spec = m.point_data("V_W", "+")["spec"]
    assert {k: sum(v.values()) for k, v in m.vectors(spec).items()} == {"1": 22}
    assert m.charged_weights(spec) == frozenset(b31.w_roots())
    assert m.u1_anomaly("V_W", "+")["free"]
    # su(3)_F: the colour-10 root states (phase 2/3) survive k, the D4_W zero-weight ones do not
    assert m.untwisted_root_phases(spec) == {Fr(2, 3): 10, Fr(0): 10}
    assert b34.fixed_point_anomaly(spec)["total"] == 2 * 27     # theta and theta^5 both counted


@SLOW
def test_r1942_pstar_k_relocates_roots_slow():
    spec = m.point_data("P*", "+")["spec"]
    vec = m.vectors(spec)
    assert {k: sum(v.values()) for k, v in vec.items()} == {"1": 22, "k": 8}
    w0 = Counter()
    for (ch, r, _), n in b31.sector_at(0, m.POINTS["P*"]).items():
        if r[0] == 1 and not any(r[1:]):
            w0[ch] += n
    assert vec["1"] + vec["k"] == w0                    # same 30 vectors as <theta>
    assert sum(1 for q in vec["k"] if any(q)) == 8 and sum(1 for q in vec["1"] if any(q)) == 4
    assert m.u1_anomaly("P*", "+")["free"]
    c = _lr(_census("P*", "+"))
    assert c["θ"] == (51, 0, 17, 0) and c["θk"] == (30, 0, 10, 0)
    assert c["θ³"] == (85, 85, 34, 0) and c["θ³k"] == (82, 82, 33, 0)


@SLOW
def test_r1943_no_quark_doublet_no_antitriplet_slow():
    for name, tri6, tri_th in (("V_W", 3, 3), ("P*", 3, 0)):
        rep = m.multiplet_report(name, "+")
        assert rep["sixth"]["charges"] == 27 and rep["theta"]["charges"] == 17
        assert rep["sixth"]["triangles"] == tri6 and rep["theta"]["triangles"] == tri_th
        assert all(v["quark_doublets"] == 0 for v in rep.values())
        spec = m.point_data(name, "+")["spec"]
        assert m.patterns(m.third_left(spec), m.charged_weights(spec))["triangles"] == 0
    # the 27 charges of <theta> (theta sector at V_W) are exactly theta + theta k of G
    th = set(b31.fermions(1, -HALF, m.POINTS["V_W"]))
    sx = m.sixth_and_third(m.point_data("V_W", "+")["spec"])
    assert set(sx["theta"]) | set(sx["theta k"]) == th and not set(sx["theta"]) & set(sx["theta k"])


@SLOW
def test_r1944_torsion_minus_at_the_points_slow():
    for name, n_charged in (("V_W", 6), ("P*", 4)):
        spec = m.point_data(name, "-")["spec"]
        vec = m.vectors(spec)
        assert {k: sum(v.values()) for k, v in vec.items()} == {"1": 22, "k": 12}
        ch1 = {q for q in vec["1"] if any(q)}
        assert ch1 == {q for q in vec["k"] if any(q)} and len(ch1) == n_charged
        a = m.u1_anomaly(name, "-")
        assert not a["free"] and a["gs_ratios"] == {Fr(1, 4)}
        rep = m.multiplet_report(name, "-")
        assert all(v["quark_doublets"] == 0 and v["triangles"] == 0 for v in rep.values())


@SLOW
def test_r1945_yukawa_at_the_points_slow():
    yv = {k: v["channels"] for k, v in m.yukawa("V_W", "+").items()}
    assert yv == {("θ", "θ²", "θ³"): 0, ("θ", "θ²k", "θ³k"): 8, ("θk", "θ²", "θ³k"): 6,
                  ("θk", "θ²k", "θ³"): 4}
    yp = {k: v["channels"] for k, v in m.yukawa("P*", "+").items()}
    assert yp == {("θ", "θ²", "θ³"): 12, ("θ", "θ²k", "θ³k"): 22, ("θk", "θ²", "θ³k"): 6,
                  ("θk", "θ²k", "θ³"): 14}
    wy = m.w_invariant_yukawa(m.point_data("V_W", "+")["spec"])
    assert sum(v["full_couplings"] for v in wy.values()) == 0
    assert sum(v["triangles"] for v in wy.values()) == 6
    for name in ("V_W", "P*"):
        assert sum(v["channels"] for v in m.yukawa(name, "-").values()) == 24
