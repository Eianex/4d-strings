"""Tests for notes/front-a-24.md (R2100-R2106): the level-one hypercharge theorem, its witnesses
in the front-a-19 readings, and the level-six contrast. Fast tests: about 2 min with one CPU
(E8 census, one E8^3(a) reading, one frame on M24 and N(D4^6)). STRINGS4D_SLOW=1 adds the other
two E8^3(a) readings, D10E7^2(a) and nine frames per level-six model (about 4 min)."""
import os
from collections import Counter
from fractions import Fraction as Fr

import pytest

from strings4d import front_a24 as A

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="set STRINGS4D_SLOW=1")


# ---------------------------------------------------------------- R2100: the formula


def test_r2100_formula_and_schellekens_congruence():
    assert A.c_norm(1, 1) == Fr(7, 6) and A.c_norm(6, 6) == 7
    assert A.allowed_ky() == [Fr(5, 3), Fr(17, 3), Fr(29, 3), Fr(41, 3)]
    assert A.allowed_ky(6, 6, 3) == [Fr(2), Fr(6), Fr(10)]
    # |phi_Y|^2 even  <=>  3 k_Y + 3 k2 + 4 k3 = 0 mod 12
    for k2, k3 in ((1, 1), (6, 6), (2, 1), (1, 3)):
        for n in range(1, 12):
            ky = A.ky_from_phi(Fr(n), k2, k3)
            assert A.schellekens_ok(ky, k2, k3) == (n % 2 == 0)
    assert not A.schellekens_ok(Fr(11, 3)) and not A.schellekens_ok(Fr(14, 3))
    assert A.schellekens_ok(Fr(10), 6, 6)
    # the X-type charge vector has the norm of a root of the level: 2/k
    for k in (1, 2, 3, 6):
        assert A.x_norm(k) == Fr(2, k)


# ---------------------------------------------------------------- R2101: the E8 census


def test_r2101_e8_census():
    c = A.e8_census(6)
    assert c["ky"] == Counter({Fr(5, 3): 6, Fr(17, 3): 60, Fr(29, 3): 90})
    assert len(c["su5"]) == 6
    for d in c["su5"]:
        assert d["is_A4"] and d["det"] == 5 and d["rx2"] == 2
        assert d["Y_rx"] == pytest.approx(-5 / 6) and d["T3_rx"] == pytest.approx(-0.5)


# ---------------------------------------------------------------- R2102: front-a-19 witnesses


def _check_witnesses(rows, n_frac):
    for r in rows:
        even = r["phi2"].denominator == 1 and r["phi2"].numerator % 2 == 0
        assert A.ky_from_phi(r["phi2"]) == r["kY"]
        if even:
            assert r["phi_in_K"] and r["phi_V"].denominator == 1 and not r["fractional"]
        else:
            assert not r["phi_in_K"] or r["phi_V"].denominator > 1
            assert sum(r["fractional"].values()) >= n_frac
            # every witness is massless (|p|^2 = 2), an SU(2)_L singlet charged under a hidden
            # non-abelian factor
            assert all(p2 == 2 and xb == 0 and hid for (_k, xb, _y, p2, hid) in r["fractional"])


def test_r2102_e8a_eleven_thirds_witnesses():
    rows = A.level_one_witnesses("E8^3/a", 1, 2)
    assert Counter(r["kY"] for r in rows) == Counter({Fr(11, 3): 3, Fr(17, 3): 3,
                                                       Fr(35, 3): 3})
    _check_witnesses(rows, 16)
    for r in rows:
        if r["kY"] == Fr(11, 3):
            assert r["phi2"] == 3 and r["two_phi_in_K"]
            assert {y for (_k, _xb, y, _p2, _h) in r["fractional"]} == {Fr(1, 2), Fr(-1, 2)}
            assert {k for (k, *_rest) in r["fractional"]} == {0, 3}
            assert all(set(h) == {"A1"} for (*_r, h) in r["fractional"])


@SLOW
@pytest.mark.parametrize("key,ci,wi", [("E8^3/a", 2, 1), ("E8^3/a", 0, 1), ("D10E7^2/a", 3, 4)])
def test_r2102_other_readings(key, ci, wi):
    rows = A.level_one_witnesses(key, ci, wi)
    _check_witnesses(rows, 16)
    if key.startswith("D10"):
        ks = Counter(r["kY"] for r in rows)
        assert min(ks) == Fr(14, 3)
        assert {r["kY"] for r in rows if not r["fractional"]} == {Fr(17, 3), Fr(29, 3),
                                                                   Fr(41, 3)}


# ---------------------------------------------------------------- R2103-R2104: level six


def _check_level_six(rep):
    for rows in rep.values():
        for r in rows:
            lv = r["levels"]
            assert (lv["k2"], lv["k3"], lv["kY"], lv["phi2"]) == (6, 6, 10, 12)
            assert lv["formula"] == 10 and r["commutes"] and r["integral"]
            xs = r["x_type"]
            assert len(xs) == 3                        # one per colour
            for _q, n2, tri, in_istar in xs:
                assert n2 == Fr(1, 3) and tri == (1, 1, 1) and not in_istar


def test_r2103_level_six_m24_d4():
    _check_level_six(A.level_six_reports())


@SLOW
def test_r2103_level_six_more_frames():
    frames = [(i, j, a, b) for i, j in ((0, 1), (1, 2), (2, 0)) for a in range(3)
              for b in (0,)]
    _check_level_six(A.level_six_reports(frames=frames))
