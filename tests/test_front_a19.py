"""Tests for notes/front-a-19.md (R1860-R1866). The fast ones take about two minutes with one
CPU (shift-frame spectra of E8^3(a) and E8^3(b), one-loop LPs). STRINGS4D_SLOW=1 adds the
D10E7^2(a) split, the exact-engine check that no vector-like quark doublet exists, and the full
threshold table (about ten minutes)."""
import os
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
import pytest

from strings4d import core_sixtyfour as c64
from strings4d import front_a9 as a9
from strings4d import front_a14 as h
from strings4d import front_a16 as F
from strings4d import front_a17 as G
from strings4d import front_a19 as H

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="set STRINGS4D_SLOW=1")


def _setup(key):
    e = G.make_engine(key)
    a = F.chiral_lifts(e, 1)[0]
    s = e.spectrum(tuple(a))
    return e, a, s, F.Group.of(e, s.roots)


@pytest.fixture(scope="module")
def e8a():
    return _setup("E8^3/a")


def _three_family(e, s, grp, ci, wi):
    sc, sw = grp.factors[ci][1], grp.factors[wi][1]
    good = F.good_hypercharges(e, s, (sc[0], sc[1]), sw[0])
    return [x for x in good if h.sm_net_families(x["charges"]) == G.SM3]


# ---------------------------------------------------------------- R1860: the split


def test_r1860_split_e8a(e8a):
    e, _a, s, grp = e8a
    assert H.forced_weak_part() == Fr(1, 3)
    for ci, wi in ((1, 2), (2, 1), (0, 1)):
        f3 = _three_family(e, s, grp, ci, wi)
        assert Counter(x["kY"] for x in f3) == Counter({Fr(11, 3): 3, Fr(17, 3): 3,
                                                        Fr(35, 3): 3})
        for x in f3:
            sp = H.ky_split(x["y"], grp, s.roots, wi)
            assert sp["W"] == Fr(1, 3) and sp["H"] == 0 and sp["kY"] == Fr(1, 3) + sp["U"]


# ---------------------------------------------------------------- R1861: Cauchy-Schwarz


def test_r1861_field_norms_and_bounds(e8a):
    e, _a, s, grp = e8a
    y = _three_family(e, s, grp, 1, 2)[0]["y"]
    rows = H.field_norms(e, s, grp, 1, 2, y)
    q = [r for r in rows if r["colour"] == "3" and r["doublet"]]
    assert q and all(r["nU"] == 0 and r["Y"] == Fr(1, 6) and r["sectors"] == (0,) for r in q)
    uc = [r for r in rows if r["colour"] == "3b" and r["Y"] == Fr(-2, 3)]
    assert uc and all(r["nU"] == Fr(2, 3) and r["sectors"] == (1,) and r["bound"] == Fr(5, 3)
                      for r in uc)
    # every 1/6-sector SM field has rootless norm 2 - 2/3 - 2/3 = 2/3
    assert {r["nU"] for r in rows if r["sectors"] == (1,)} == {Fr(2, 3)}
    assert max(r["bound"] for r in rows if r["bound"] is not None) == Fr(5, 3)
    assert H.three_copy_bound(Fr(5, 3)) == Fr(29, 15) and H.three_copy_bound(Fr(2)) == Fr(5, 3)


# ---------------------------------------------------------------- R1862: the family Gram


def test_r1862_circulant_gram_reproduces_the_nine(e8a):
    _e, _a, s, grp = e8a
    fg = H.family_gram(s, grp, 1, 2)
    assert fg["circulant"] and len(fg["q"]) == len(fg["l"]) == len(fg["f"]) == 3
    assert (fg["n"], fg["m"], fg["g"]) == (Fr(2, 3), Fr(-1, 6), (Fr(0), Fr(1, 2), Fr(-1, 6)))
    # copies at distance 5/3 (R1556), in the rootless plane
    q = fg["q"]
    assert np.isclose((q[0] - q[1]) @ (q[0] - q[1]), 5 / 3)
    # the same Gram for the lepton triplets; each copy's q, l, f mutually orthogonal
    assert np.allclose(fg["l"] @ fg["l"].T, q @ q.T)
    # the six vectors q_i, l_i alone give the nine hypercharges of the exhaustive search
    assert H.ky_from_gram(fg["q"], fg["l"]) == Counter({Fr(11, 3): 3, Fr(17, 3): 3,
                                                        Fr(35, 3): 3})
    assert [H.ky_closed_form(fg["n"], fg["m"], fg["g"], d) for d in range(3)] == [
        Fr(17, 3), Fr(35, 3), Fr(11, 3)]
    # sum q = sum l (rank 5): the (1,1,1) Fourier mode carries no charge
    assert np.allclose(q.sum(0), fg["l"].sum(0))


# ---------------------------------------------------------------- R1863: GUT-like readings


@pytest.mark.parametrize("key,n_gut,n_prod", [("E8^3/a", 12, 18), ("E8^3/b", 24, 0)])
def test_r1863_su6_readings(key, n_gut, n_prod):
    e, _a, s, grp = _setup(key)
    rs = H.colour_in_factor_readings(e, s, grp)
    gut = [r for r in rs if r["ci"] == r["wi"]]
    prod = [r for r in rs if r["ci"] != r["wi"] and r["kY"]]
    assert len(gut) == n_gut and len(prod) == n_prod
    for r in gut:
        assert r["types"] == ("A5", "A5") and r["kY"] == [Fr(5, 3)]
        parts = r["parts"][0]
        assert parts[r["ci"]] == Fr(5, 3) and sum(parts) == Fr(5, 3)      # Y = Y_5 in SU(6)
    assert all(min(r["kY"]) == Fr(11, 3) for r in prod)
    # charges of the GUT reading are on the SM lattice (Q + t/3 integral) for every net state
    tot = h.total_net(s)
    for r in gut:
        assert any(F.charge_quantisation_ok(tot, y, r["colour"], r["b"], t)
                   for y in r["ys"] for t in (1, 2))


def test_r1864_level_one_cannot_break_su5():
    for a in (Fr(0), Fr(1, 5), Fr(-1, 7), Fr(2)):
        dirs = H.su6_singlet_directions(a)
        assert dirs and all(H.su5_invariant(d) for d in dirs)
    assert sorted(map(sorted, H.su6_singlet_directions())) == [
        [], [0, 1, 2, 3, 4], [0, 1, 2, 3, 4, 5], [5]]


# ---------------------------------------------------------------- R1865: running


def test_r1865_tree_and_one_loop_sin2():
    assert H.sin2_tree(Fr(5, 3)) == Fr(3, 8) and H.sin2_tree(Fr(11, 3)) == Fr(3, 14)
    assert H.sin2_tree(Fr(11, 3)) < c64.SIN2                       # already below 0.231
    assert H.sin2_one_loop(11 / 3) < 0.05 and H.sin2_one_loop(11 / 3, susy=True) < 0.16
    assert abs(H.sin2_one_loop(5 / 3, susy=True) - c64.SIN2) < 0.02


def test_r1865_what_fits_11_3():
    own = {k: (*v, "chiral_pair") for k, v in H.OWN_VL.items()}
    r = c64.ky_interval(own, H.OWN_COUNTS, susy=True, grid=80)
    assert r[1] < 1.6
    assert not c64.ky_fits(11 / 3, own, H.OWN_COUNTS, susy=True, delta=5.0, grid=80)
    assert c64.ky_fits(11 / 3, own, H.OWN_COUNTS, susy=True, delta=7.0, grid=80)
    # one vector-like Q pair (with D, L pairs) and superpartners fit 11/3 with |delta| <= 1
    one_q = {"Q": 1, "U": 0, "D": 2, "L": 1, "E": 0}
    r = c64.ky_interval(c64.MENU_SUSY, one_q, susy=True, grid=80)
    assert r[0] <= 11 / 3 <= r[1] < 17 / 3
    assert c64.ky_interval(c64.MENU_SUSY, {"Q": 0, "U": 3, "D": 5, "L": 4, "E": 3},
                           susy=True, grid=80)[1] < 11 / 3
    two_q = {"Q": 2, "U": 0, "D": 2, "L": 0, "E": 0}
    assert c64.ky_interval(c64.MENU_SUSY, two_q, susy=True, grid=80)[1] > 17 / 3


# ---------------------------------------------------------------- slow


@SLOW
def test_r1860_split_d10():
    e, _a, s, grp = _setup("D10E7^2/a")
    f3 = _three_family(e, s, grp, 3, 4)
    assert min(x["kY"] for x in f3) == Fr(14, 3)
    for x in f3:
        sp = H.ky_split(x["y"], grp, s.roots, 4)
        assert sp["W"] == Fr(1, 3) and sp["kY"] == Fr(1, 3) + sp["U"] + sp["H"]


@SLOW
@pytest.mark.parametrize("key,ci,wi", [("E8^3/a", 1, 2), ("D10E7^2/a", 3, 4)])
def test_r1865_no_vector_like_quark_doublets(key, ci, wi):
    e, a, _s, grp = _setup(key)
    sf = F.chiral_superfields(F.exact_model(e, a))
    sc, b = grp.factors[ci][1], grp.factors[wi][1][0]
    cnt = Counter()
    for (k, lab), n in sf.items():
        p = np.array(lab, float) / a9.SCALE
        t = int(round(float(p @ (sc[0] + 2 * sc[1])))) % 3
        if t and int(round(float(p @ b))) == 1:
            cnt[(k, t)] += n
    assert len(cnt) == 1 and next(iter(cnt))[0] == 0 and sum(cnt.values()) == 9


@SLOW
def test_r1865_threshold_table():
    t = H.threshold_table(11 / 3)
    assert t["SM"] > 20 and t["MSSM"] > 10 and t["SM + own VL"] > 15
    assert 5 < t["MSSM + own VL"] < 8 and 2 < t["SM + generic VL"] < 4
    assert t["MSSM + generic VL"] == 0.0
