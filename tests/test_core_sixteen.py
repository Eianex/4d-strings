"""Tests for R345-R348 (notes/core-16.md): 6A x Z6-I against 6A x Z6-II. Exact in the charges
and counts; traces in floating point rounded to integers (as core_twelve); the Lie algebras
are numerical (tolerance 1e-6 on an exact algebra). The enhanced-point gauge algebras are slow
(set STRINGS4D_SLOW=1)."""

import os
from collections import Counter
from fractions import Fraction as F

import pytest

from strings4d import core_sixteen as c

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"


def test_r345_z6i_generic_spectrum_is_vector_like():
    """R345: 6A x Z6-I at a generic point. The traces reproduce the direct counts Z(1, 0) and
    Z(5, 0) and do not depend on the word; the rigid B2 momenta of theta^2, theta^4 (60 each,
    p^2/2 = 1/3) enter only N0. Twisted chiral multiplets 32 (theta) + 122 (theta^2 + theta^4)
    + 12 (theta^3) = 166, plus 8 neutral untwisted ones; the U(1)^6 spectrum is vector-like and
    Tr Q = Tr QQQ = 0."""
    m = c.instance()
    assert m.model()["checks"]["ok"] and m.model()["checks"]["D"] == [1, 3, 2, 3, 1]
    assert m._close(m.n0(1), m.trace(1, 0)) and m._close(m.n0(5), m.trace(5, 0))
    assert m._close(m.trace(2, 3, 0), m.trace(2, 3, 1))
    assert [len(c.rigid_momenta(k)) for k in (2, 3, 4)] == [60, 0, 60]
    assert {h for *_, h in c.rigid_momenta(2)} == {F(1, 3)}
    assert c.counts(m) == {1: 32, 2: 122, 3: 12}
    fs = m.chiral_fermions()
    assert len(fs) == 166 and c.vector_like(fs)
    a = m.anomalies()
    assert a["trQ_zero"] and a["cubic_zero"]
    assert c.untwisted_generic_chirals(c.V_Z6I) == 8
    assert c.untwisted_generic_chirals(c.z6ii.V) == 10


def test_r346_z6i_generic_gauge_group_su3():
    """R346: the rigid lattice R = Gamma ∩ (B1 + B2) (rank 10, det 3^7) has roots A2 + A2,
    exchanged by g; the generic gauge algebra is su(3) + u(1)^4 (dim 12, rank 6). The twisted
    matter is 4 (3) + 4 (3bar) + one 8 + 134 singlets, all su(3)-charged states neutral under
    u(1)^4: net su(3) index 0 and no cubic anomaly. Totals: 12 vectors and 174 chirals
    (Z6-II: 6 and 196)."""
    g = c.instance()
    gr = g.gepner_roots()
    assert gr["det"] == 3**7 and gr["components"] == [(6, 2), (6, 2)]
    ga = g.gauge_algebra()
    assert (ga["dim"], ga["rank"], ga["u1"]) == (12, 6, 4)
    assert [x[:2] for x in ga["components"]] == [(6, 2)]
    gm = c.generic_z6i_matter()
    assert gm["irreps"] == Counter({(0, 0): 134, (1, 0): 4, (0, 1): 4, (1, 1): 1})
    assert gm["index_3"] == 0 and gm["cubic_anomaly"] == 0
    zero = tuple(F(0) for _ in range(6))
    for dec in gm["sectors"].values():
        for (irr, perp), _ in dec.items():
            assert irr == (0, 0) or perp == zero
    assert gm["sectors"][2][((1, 0), zero)] == 3 and gm["sectors"][3][((1, 1), zero)] == 1
    assert c.generic_totals() == {"vectors": 12, "untwisted_chiral": 8, "twisted_chiral": 166,
                                  "chiral": 174, "chiral_minus_vector": 162}
    assert c.z6ii_generic_totals()["chiral_minus_vector"] == 190


def test_r347_no_a2_cubed_gepner_point_but_d4_points():
    """R347: B6 (Gram rank 2 mod 2, saturated) contains no two orthogonal A2(-1): Z6-I has no
    A2(-1)^3 Gepner point. It does contain g-stable D4(-1); with the A2(-1) of B3 they give left
    lattices of det 12 with roots A4^3 + E6 (point A) or A1^3 + E6 + A11 (point B)."""
    chk = c.b6_has_no_a2_pair()
    assert chk == {"saturation_det": 576, "block_det": 576, "rank_mod_2": 2, "no_a2_pair": True}
    for p in "AB":
        d = c.d4_point_check(p)
        assert d == {"det": 4, "negative": True, "norms": [-2] * 4, "g_stable": True}
    ga = c.instance("A").gepner_roots()
    assert ga["det"] == 12 and ga["components"] == [(30, 5), (30, 5), (30, 5), (72, 6)]


@pytest.mark.skipif(not SLOW, reason="slow; set STRINGS4D_SLOW=1")
def test_r347_enhanced_point_gauge_algebras():
    """R347: point A: g0 = sp(6)^2 + u(1)^2 (dim 44), 76 untwisted + 166 + 108 (theta^3) = 350
    chirals; point B: g0 = su(2) + sp(4) + su(4) + sp(6) + u(1)^3 (dim 52), 100 + 166 + 108 =
    374 chirals. Untwisted matter not self-conjugate at both."""
    a = c.point_summary("A")
    assert (a["dim"], a["rank"], a["u1"], a["vectors"]) == (44, 8, 2, 44)
    assert [x[:2] for x in a["components"]] == [(18, 3), (18, 3)]
    assert (a["untwisted_chiral"], a["theta3_extra"], a["chiral_total"]) == (76, 108, 350)
    assert a["extra_23_4"] == ({}, {}) and not a["E1_self_conjugate"]
    b = c.point_summary("B")
    assert c.instance("B").gepner_roots()["components"] == [(2, 1)] * 3 + [(72, 6), (132, 11)]
    assert (b["dim"], b["rank"], b["u1"], b["vectors"]) == (52, 12, 3, 52)
    assert [x[:2] for x in b["components"]] == [(2, 1), (8, 2), (12, 3), (18, 3)]
    assert (b["untwisted_chiral"], b["theta3_extra"], b["chiral_total"]) == (100, 108, 374)
    assert not b["E1_self_conjugate"] and not b["E3_self_conjugate"]
