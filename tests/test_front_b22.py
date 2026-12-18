"""Tests for notes/front-b-22.md (R1440-R1446). The fast ones take about 2 min on one CPU. The
full census of Z6-I models over the Niemeier lattices (E6^4 and D10E7^2, with consistency and
chirality of every D_1 = 3 model; about 15 min) needs STRINGS4D_SLOW=1."""
import os
from collections import Counter
from fractions import Fraction

import pytest

from strings4d import front_b19 as b19
from strings4d import front_b22 as f
from strings4d import niemeier_e6 as ne
from strings4d import z6ii_chirality as zc

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="set STRINGS4D_SLOW=1")


def _new_models():
    """The two kinds of D_1 = 3 Z6-I models on N(E6^4): D_L = i = 3 and D_L = i = 1."""
    ha, hb = f.e6_host_class((4, 0, 1, 0)), f.e6_host_class((2, 0, 2, 0))
    d4, a3 = ne.weyl_class("D4"), ne.weyl_class("3A2")
    return {"VI": (ha, d4, d4, a3), "VII": (hb, d4, d4, hb)}


# ---------------------------------------------------------------- R1440: D_1 = 3 D_L / i

def test_r1440_d1_formula_on_known_and_new_models():
    # front-b-19 elements I and IV: D_L = 4, 6 (det N^w = 81, 36) and i = 1, 3
    for name, dl, d1 in (("I", 4, 12), ("IV", 6, 6)):
        assert f.d_l_from_smith("E6^4", ne.element(name)) == dl
        assert b19.nsv(b19.z6i_model(name), 1) == d1
    for name, dl in (("VI", 3), ("VII", 1)):
        blocks = _new_models()[name]
        m = f.z6i_model_from_blocks("E6^4", blocks, 0)
        assert f.d_l_from_smith("E6^4", m.element) == dl
        assert [b19.nsv(m, k) for k in (1, 2, 3)] == [3, 9, 8]      # D_1 = 3 = 3 D_L / i


# ---------------------------------------------------------------- R1441: rootless plane => Z6-II

def test_r1441_rootless_even_plane_has_det_at_least_12():
    forms = f.small_even_binary_forms(11)
    assert forms and all(a == 2 for a, _, _ in forms)            # det <= 11 => a root
    assert (4, 2, 4) in f.small_even_binary_forms(12)            # A2(2), det 12, rootless


def test_r1441_theta_squared_helicities():
    # Z6-II: theta^2 has a fixed plane (2 x 1/2 = 1) -> both helicities, vector-like
    assert b19.ramond_helicities(b19.Z6II_V, 2) == [Fraction(-1, 2), Fraction(1, 2)]
    # Z6-I: theta^2 rotates every plane -> one helicity, the same as the 1/6 sector
    assert b19.ramond_helicities(b19.Z6I_V, 2) == b19.ramond_helicities(b19.Z6I_V, 1) \
        == [Fraction(-1, 2)]


# ---------------------------------------------------------------- R1442-R1443: Z6-I with D_1 = 3

def test_r1442_z6i_models_with_d1_three_are_consistent():
    for name, blocks in _new_models().items():
        m = f.z6i_model_from_blocks("E6^4", blocks, 0)
        assert m.is_even_unimodular() and m.preserved() and m.g_cubed_even(), name
        assert all(m.spin_quantised(k) for k in (1, 2, 3)), name
        _, g1 = zc.invariant_basis(m, 1)
        assert abs(g1.det()) == 432


def test_r1443_theta_squared_overcancels_the_three():
    m = f.z6i_model_from_blocks("E6^4", _new_models()["VI"], 0)
    sh = zc.shift_cosets(m)
    assert len(sh) == 9
    def unpaired(a):
        ch = zc.g_sector_charges(m, a)
        return [c for c in ch if tuple(-t for t in c) not in set(ch)]
    chiral = [a for a in sh.values() if unpaired(a)]
    assert len(chiral) == 8
    a = chiral[0]
    ch = set(zc.g_sector_charges(m, a))
    assert len(ch) == 9
    for k in (0, 3):                                             # no other sector carries +-q
        o = b19.sector_charges(m, a, k)
        assert not ch & (o | {tuple(-t for t in c) for c in o})
    two = Counter(c for c, nn in f.sector_momenta(m, a, 2))
    assert all(two[tuple(-t for t in q)] == 2 and two[q] == 0 for q in ch)   # one pair +-y each
    assert Counter(f.net_chirality_theta2(m, a).values()) == {-6: 9}      # 3 - 9 = -6


@SLOW
def test_r1443_census_of_d1_three_z6i_models():
    """Every consistent D_1 = 3 Z6-I model of the Weyl census in E6^4 and D10E7^2 has net
    chirality -6 per family charge (A11D7E6, A8^3, A17E7, D16E8, E8^3 have D_1 = 3 hits but none
    passes H1 + spin quantisation; A5^4D4 is not scanned)."""
    total = 0
    for name in ("E6^4", "D10E7^2"):
        seen = set()
        for h in f.census(name):
            if h.d1 != 3 or (h.host, h.classes) in seen:
                continue
            seen.add((h.host, h.classes))
            m = f.hit_model(h)
            if not (m.g_cubed_even() and all(m.spin_quantised(k) for k in (1, 2, 3))):
                continue
            total += 1
            for a in zc.shift_cosets(m).values():
                net = f.net_chirality_theta2(m, a)
                assert set(net.values()) <= {-6}
    assert total == 28


@SLOW
def test_r1442_census_profiles():
    prof = Counter((h.d_l, h.i, h.d1) for h in f.census("E6^4"))
    assert prof[(3, 3, 3)] == 216 and prof[(1, 1, 3)] == 372
    assert prof[(4, 1, 12)] == 24 and prof[(6, 3, 6)] == 120
    assert all(h.d1 * h.i == 3 * h.d_l for h in f.census("E6^4"))
    for name in ("D4^6", "A4^6", "A3^8", "A2^12", "A1^24", "D8^3", "A7^2D5^2"):
        assert f.census(name) == []


# ---------------------------------------------------------------- R1444: candidate principles

def test_r1444_d4_six_fixed_lattice_looks_like_leech():
    g0 = f.a2_tensor_d4_gram()
    t0 = f.theta_counts(g0, 8)
    assert t0 == {0: 1, 4: 72, 6: 192, 8: 504} == f.theta_counts(6 * g0.inv(), 8)
    w = f.d4_six_element()
    assert f.cyclotomic_mults(f._mat(w)) == (8, 4, 4, 2)
    _, g = f.fixed_lattice("D4^6", w)
    assert g.det() == 1296 and f.theta_counts(g, 8) == t0 == f.theta_counts(6 * g.inv(), 8)


def test_r1444_extra_gauge_bosons_with_roots():
    m = f.z6i_model_from_blocks("E6^4", _new_models()["VI"], 0)
    u, v = m.ku, m.kw
    orbits = f.root_orbits_in_l("E6^4", m.element, u, v)
    assert orbits == {6: 20, 3: 26, 2: 12, 1: 6}                 # 20 free orbits: unremovable


def test_r1444_automorphism_orders():
    o = f.automorphism_orders()
    co0 = o["Leech"][0]
    assert co0 == 8315553613086720000
    assert max(v[0] for v in o.values()) > co0                    # |O(N)| is not maximal for Leech
    assert all(v[1] < co0 for k, v in o.items() if k != "Leech")  # |O(N)/W(R)| is
