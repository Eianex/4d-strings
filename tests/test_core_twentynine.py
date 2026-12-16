"""Tests for R590- (notes/core-29.md): 6A x Z6-II beyond core-27 -- class representatives of the
census, the exhaustive hypercharge search with signed counts and a k_Y bound at the two-family
point c48, and the Pati-Salam -> SM D-obstruction (B - L charges of SM singlets, D-term cost).

Fast (about 3 min): everything on the frozen spectra of core_twentyseven."""

import os
from fractions import Fraction as F

import numpy as np
import pytest

from strings4d import core_twentynine as m
from strings4d import core_twentyseven as c27
from strings4d import core_twentytwo as c22

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"


@pytest.fixture
def restore():
    yield
    c22.use_point(None)


def test_r590_class_representatives():
    """The rebuilt R541 census: class labels by number of points reproduce core-27 (c48 =
    A2^2 + A5 + D4 + E7, det 27, the frozen c48 plane); c49 = A2^3 + D4 + E7 (det 108) and the
    so(10)_1 class c90 = A2 + D13 + D4 (det 432)."""
    assert c27.root_type(*m.CLASS_REPS["c48"]) == (((6, 2), (6, 2), (24, 4), (30, 5), (126, 7)), 27)
    assert c27.root_type(*m.CLASS_REPS["c49"]) == (((6, 2), (6, 2), (6, 2), (24, 4), (126, 7)), 108)
    assert c27.root_type(*m.CLASS_REPS["c90"]) == (((6, 2), (24, 4), (312, 13)), 432)
    import json

    raw = json.loads(c27.PS3_DATA.read_text())
    assert tuple(tuple(map(tuple, r)) for r in raw["rep"]) == m.CLASS_REPS["c48"]


def _c48_embedding():
    c27.load(c27.PS3_DATA)
    c = c27._ct()
    v = c27.ps_vectors(2, 1, 5, 0, 1)
    s3 = [s for s in c22.su3_embeddings() if s[2] == 2][0]
    r0 = c22.sm_net(s3, (v["su2L"],))
    z = r0["commutant"]
    g = np.array([[float(c.ip(a, b)) for b in z] for a in z])
    return r0, z, g


def test_r591_c48_no_three_families_at_ky_five_thirds(restore):
    """c48, Pati-Salam embedding (su(3) in the su(4)_1, su(2)_L = factor 1): the complete
    branch-and-bound over all hypercharges in the commutant with the true signed index finds two
    families with k_Y <= 5/3 (minimum exactly 5/3, the Pati-Salam Y) and proves that no
    hypercharge gives three families with k_Y <= 5/3."""
    r0, z, g = _c48_embedding()
    r2 = m.k_family_search(r0["net"], 2, 300, zgram=g, ky_max=5 / 3 + 1e-9)
    assert r2["found"] and r2["counts"] == {"Q": 2, "u": 2, "d": 2, "L": 2, "e": 2}
    assert m.min_ky(z, r2["eqs"])["k_Y"] == pytest.approx(5 / 3)
    r3 = m.k_family_search(r0["net"], 3, 300, zgram=g, ky_max=5 / 3 + 1e-9)
    assert r3["complete"] and not r3["found"]


def test_r593_bl_obstruction_and_d_cost(restore):
    """c52 and c33: the only SM singlet with B - L != 0 is one nu^c (B - L = +1); c48: two, both
    B - L = -1. B - L is orthogonal to t_A (no FI term), so no D-flat vev of any superposition
    breaks Pati-Salam to the SM. Forcing |nu^c|^2 = x0 costs the Cartan D-energy 5/4 x0^2."""
    for path, emb, ch in ((c27.PS_DATA, (0, 2, 4), {1: 1}), (c27.PS2_DATA, (0, 1, 2), {1: 1}),
                          (c27.PS3_DATA, (2, 1, 5), {-1: 2})):
        c27.load(path)
        v = c27.ps_vectors(*emb, 0, 1)
        ob = m.bl_obstruction(v)
        assert ob["charges"] == ch and ob["obstructed"] and ob["bl_orthogonal_to_tA"]
        assert m.d_energy_with_nu(v, 0.0) == pytest.approx(0.0, abs=1e-9)
        assert m.d_energy_with_nu(v, 0.1) == pytest.approx(0.0125, rel=1e-6)


def test_r592_c49_two_families_all_orders_vacuum(restore):
    """c49 (frame (0, 6)): g0 = su(4)_1 + su(3)_2 + su(2)_1^3 + su(2)_2, 324 chirals, t_A central;
    with su(4) = 0, su(2)_L = 2, su(2)_R = 4: exactly two SM families, nothing else net, k_Y = 5/3.
    The vacuum C49_VACUUM is D-flat (weights 28, 48, 16, 72, 32, 44), has no F source up to the
    LP all-orders degree 9 and keeps su(4) + su(2)^4 (Pati-Salam whole), so the families stay."""
    from collections import Counter

    from strings4d import core_twentyfive as c25

    c27.load(m.C49_DATA)
    c = c27._ct()
    pb = c.point_b()
    assert Counter(t for _, t, _ in pb["states"]) == {0: 90, 1: 64, 2: 32, 3: 80, 4: 58}
    assert c.anomalous()["norm"] == 3616 and c.anomalous()["central"]
    v = c27.ps_vectors(*m.C49_PS, 0, 1)
    assert v["k_Y"] == F(5, 3)
    r = c27.sm_index(v)
    assert r["counts"] == {"Q": 2, "u": 2, "d": 2, "L": 2, "e": 2} and r["other"] == {}
    s_ = list(m.C49_VACUUM)
    assert c.exact_weights(s_) == [28, 48, 16, 72, 32, 44, 1] and not c.conflicts(s_)
    assert c25.all_orders_lp(s_) == {"pointed": True, "degree": 9}
    assert c.flat_degree(s_, 9) == 9
    ub = c.unbroken(s_)
    assert ub["types"] == ["su(2)", "su(2)", "su(2)", "su(2)", "su(4)"] and ub["u1"] == 3
    assert all(c.ip(c.classes()[i][0][0], v["Y"]) == 0 for i in s_)
    assert m.bl_obstruction(v)["charges"] == {1: 2}


def test_r596_yukawas_at_one_family_points(restore):
    """The three-singlet vacua of c52 and c33 allow the up, down and lepton Yukawas at degree 3
    (renormalisable; family in theta, Higgs doublet in theta^4); the c49 vacuum allows none up
    to degree 5 (none up to 10 in notes/core-29.md)."""
    for path, emb, vac in ((c27.PS_DATA, (0, 2, 4), (150, 151, 174)),
                           (c27.PS2_DATA, (0, 1, 2), (136, 142, 146))):
        c27.load(path)
        y = m.yukawas(c27.ps_vectors(*emb, 0, 1), vac, 1)
        assert all(y[k]["degree"] == 3 for k in ("up", "down", "lepton"))
        assert (1, 1, 4) in y["up"]["sectors"]
    c27.load(m.C49_DATA)
    y = m.yukawas(c27.ps_vectors(*m.C49_PS, 0, 1), m.C49_VACUUM, 2)
    assert all(y[k]["degree"] is None for k in ("up", "down", "lepton"))


def test_r591_c48_three_families_with_diagonal_su2(restore):
    """c48 with su(3) in the su(4)_1 and su(2)_L the diagonal of the level-1 su(2) factors 4 and
    7 (level 2): a hypercharge with k_Y = 5/3 exactly and signed index 3, 4, 4, 3, 4, plus
    2 (1,1)_{-1/2} and 2 (3,1)_{1/6} (fractional electric charge), checked by grouping by Y only."""
    c27.load(c27.PS3_DATA)
    c = c27._ct()
    fac = {r: i for i, rs in enumerate(c.factor_roots()) for r in rs}
    s3 = [s for s in c22.su3_embeddings() if s[2] == 2][0]
    s2 = next(s for s in c22.su2_embeddings(s3)
              if len(s) == 2 and sorted(fac[x] for x in s) == [4, 7])
    r0 = c22.sm_net(s3, s2)
    z = r0["commutant"]
    g = np.array([[float(c.ip(a, b)) for b in z] for a in z])
    r = m.k_family_search(r0["net"], 3, 120, zgram=g, ky_max=5 / 3 + 1e-9)
    assert r["found"]
    mk = m.min_ky(z, r["eqs"])
    assert mk["k_Y"] == F(5, 3)
    res = m.sm_index_general(s3, s2, mk["Y"])
    assert res["counts"] == {"Q": 3, "u": 4, "d": 4, "L": 3, "e": 4} and res["families"] == 3
    assert res["other"] == {((0, 0), 1, F(-1, 2)): 2, ((1, 0), 1, F(1, 6)): 2}


@pytest.mark.skipif(not SLOW, reason="slow: four Z6-II spectra from scratch (~15 min)")
def test_r594_other_pati_salam_points_from_scratch():
    """c26 and c51: one level-1 Pati-Salam family; c19: two families with su(2)_L, su(2)_R of
    levels 3 and 2; so(10)_1 class c90: zero net 16s."""
    expect = {"c26": ((0, 1), 401, 1, (1, 1, 1)), "c51": ((0, 1), 347, 1, (1, 1, 1)),
              "c19": ((0, 1), 386, 2, (1, 3, 2))}
    for lab, (fr, n, fam, lev) in expect.items():
        ns = c22.net_semisimple(m.register(lab), fr)
        assert sum(v for k, v in ns["counts"].items() if k < 5) == n
        best, rows = m.best_ps(ns)
        assert best == fam and any(tuple(int(x) for x in r[4]) == lev for r in rows)
    ns = c22.net_semisimple(m.register("c90"), (0, 2))
    assert [r[2] for r in m.so10_index(ns)] == [0]
