"""Tests for notes/front-a-26.md (R2160-R2167): the hidden-centre lock of the level-one 11/3 and
14/3 readings, the running of the hidden SU(2), and the D10E7^2(a) chain. Fast tests: about
30 s with one CPU (the E8^3(a) lock in the shift frame and the running). STRINGS4D_SLOW=1 adds
the D10E7^2(a) chain (exact engine + breaking filter, about 2 min); the same numbers are printed
by scripts/front_a26_chain.py."""
import os
from fractions import Fraction as Fr

import pytest

from strings4d import core_sixtyfour as c64
from strings4d import front_a26 as Z

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="set STRINGS4D_SLOW=1")


# ---------------------------------------------------------------- R2160: the lock in E8^3(a)


def test_r2160_e8a_hidden_centre_lock():
    rows = Z.e8a_lock(1, 2)
    assert sorted(r["kY"] for r in rows) == [Fr(11, 3)] * 3 + [Fr(17, 3)] * 3 + [Fr(35, 3)] * 3
    pairs = set()
    for r in rows:
        assert r["violations"] == 0 and len(r["class"]) == 1          # unique class
        if r["kY"] == Fr(17, 3):
            assert r["class"] == [[]] and r["n_frac"] == 0
        else:
            cls = r["class"][0]
            # the diagonal centre (-1, -1) of two of the three hidden SU(2)s, nothing else
            assert len(cls) == 2 and all(t == "A1" for _i, t, _j in cls)
            assert r["n_frac"] == 16
            pairs.add(frozenset(i for i, _t, _j in cls))
    assert len(pairs) == 3                                             # each pair once


def test_r2160_coweights():
    import numpy as np
    s = np.array([[1.0, -1.0]])                                        # A1, root of norm 2
    assert np.allclose(Z.central_coweights("A1", s)[0], [0.5, -0.5])
    assert Z.central_coweights("D4", s) == []


# ---------------------------------------------------------------- R2162-R2164: the running


def test_r2162_beta_and_phases():
    assert Z.su2_b(0) == 6 and Z.su2_b(12) == 0 and Z.su2_b(18) == -3
    assert Z.su2_b(0, susy=False) == pytest.approx(22 / 3)
    assert Z.su2_b(18, susy=False) == pytest.approx(4 / 3)
    ph = {n: Z.susy_su2_phase(n) for n in range(0, 20, 2)}
    assert [n for n, p in ph.items() if p == "confining"] == [0, 4, 6]
    assert ph[2].startswith("runaway") and ph[8] == ph[10] == "conformal window"
    assert all(ph[n] == "IR free" for n in (12, 14, 16, 18))


def test_r2163_lambda_table():
    assert Z.m_string(24) == pytest.approx(3.81e17, rel=1e-2)
    t = Z.lambda_table(24.0)
    # with superpartners: TeV-safe confinement only with at most 2 light doublets
    assert t[(0, True)] == pytest.approx(4.6e6, rel=0.05)
    assert t[(2, True)] == pytest.approx(3.0e4, rel=0.05)
    assert 10 < t[(4, True)] < 30 and t[(6, True)] < 1e-3
    assert t[(12, True)] is None and t[(14, True)] is None
    # without superpartners (Weyl doublets only): asymptotically free up to 21 doublets
    assert t[(8, False)] == pytest.approx(3.5e3, rel=0.05)
    assert 1e-3 < t[(12, False)] < 1e-1 and t[(14, False)] < 1e-6
    assert Z.lambda_h(18, 24.0, susy=False) < 1e-20
    # all 14 doublets heavy at a tenth of M_s: pure SU(2) SYM confines near 10^6 GeV
    lam = Z.lambda_h(0, 24.0, True, m_heavy=Z.m_string(24) / 10, n_total=14)
    assert 3e5 < lam < 3e6


# ---------------------------------------------------------------- R2166: couplings at 14/3


def test_r2166_couplings_at_fourteen_thirds():
    base = {"E": (1, 1, Fr(1)), "D": (3, 1, Fr(1, 3)), "U": (3, 1, Fr(2, 3)),
            "L": (1, 2, Fr(1, 2)), "C": (1, 1, Fr(1, 2))}
    # vector-like content of the three 14/3 hypercharges of D10E7^2(a) (C: the 14 half-charged
    # hidden doublet pairs, counted as colourless Y = 1/2 pairs)
    for cnt in ({"C": 14, "E": 29, "D": 3, "U": 2, "L": 4}, {"C": 14, "E": 7, "D": 5, "L": 4}):
        menu = {k: v for k, v in base.items() if k in cnt}
        sm = c64.ky_interval({k: (*v, "vl") for k, v in menu.items()}, cnt)
        ss = c64.ky_interval({k: (*v, "chiral_pair") for k, v in menu.items()}, cnt, susy=True)
        assert sm[1] < 1.3 and ss[1] < 1.5
    # what 14/3 needs: superpartners and one vector-like quark-doublet pair (with 3 D pairs)
    assert c64.ky_interval(c64.MENU_SUSY, {"Q": 1, "D": 2, "L": 1}, susy=True)[1] < 14 / 3
    assert c64.ky_interval(c64.MENU_SUSY, {"Q": 1, "D": 3, "L": 1}, susy=True)[1] > 14 / 3
    assert c64.ky_interval(c64.MENU_VL, {"Q": 2, "D": 3, "L": 3})[1] < 11 / 3


# ---------------------------------------------------------------- R2161, R2165: D10E7^2(a)


@SLOW
def test_r2165_d10_chain():
    rows = Z.d10_chain()
    ks = sorted(r["kY"] for r in rows)
    assert ks == pytest.approx(sorted([11 / 3] + [14 / 3] * 3 + [17 / 3]))
    for r in rows:
        if abs(r["kY"] - 14 / 3) < 1e-9:
            # fractional <=> doublet of the hidden SU(2) #6, which the vevs leave unbroken
            assert r["frac"] == 28 and r["class"] == [[(6, "A1", 0)]]
            assert r["unbroken"][6] == (2, 2) and r["free_frac"] == 0
            n, rank = r["masses"][6]
            assert n == 28 and rank in (0, 4)                          # 12 or 14 light doublets
        elif abs(r["kY"] - 11 / 3) < 1e-9:
            # no hidden centre explains the charges; the vevs break every SU(2): free charges
            assert r["frac"] == 100 and r["class"] == [] and r["free_frac"] == 76
            assert r["unbroken"][6] == (2, 0)
        else:
            assert r["frac"] == 0 and r["class"] == [[]]


@SLOW
def test_r2162_hidden_doublet_counts():
    from strings4d import front_a20 as H
    e8 = Z.hidden_sum_t(H.model("E8^3/a"))
    assert [t for t, _ in e8] == ["A2", "A2", "A2", "A5", "A2", "A1", "A1", "A1"]
    assert [s for t, s in e8 if t == "A1"] == [9.0, 9.0, 9.0]          # 18 doublets each
    d10 = Z.hidden_sum_t(H.model("D10E7^2/a"))
    assert d10[6] == ("A1", 7.0)                                        # 14 doublets
