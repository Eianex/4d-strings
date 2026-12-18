"""Tests for notes/front-a-20.md (R1900-R1905): the Standard-Model breaking filter (D-flat cone +
cubic F-flatness + the hypercharge leak lemma) on every three-family reading found so far.
The fast ones take about five minutes with one CPU (three exact-engine runs: E8^3(a),
D10E7^2(a) and the E6 model). STRINGS4D_SLOW=1 adds E8^3(b), the two SO(10) models of R1545 and
the six trinification readings of D10E7^2(a) (about fifteen minutes more);
scripts/front_a20_filter.py prints the whole table."""
import os
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
import pytest

from strings4d import front_a14 as a14
from strings4d import front_a18 as G
from strings4d import front_a20 as H

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="set STRINGS4D_SLOW=1")


@pytest.fixture(scope="module")
def e8a():
    return H.model("E8^3/a")


@pytest.fixture(scope="module")
def d10():
    md = H.model("D10E7^2/a")
    fac = md.grp.factors
    return md, H.reading(md, fac[3][1][0], fac[3][1][1], fac[4][1][0])


@pytest.fixture(scope="module")
def e6():
    return H.model("E6")


def _gut_summary(sv):
    return sorted((y["kY"], y["stuck"], y["B_D"], y["B_DF"]) for y in sv["Y"])


# ---------------------------------------------------------------- R1900: the filter


def test_r1900_filter_reproduces_r1822_r1825(e8a):
    rd = H.readings(e8a)["A5#3"]
    # the reading is front_a18's: colour and SU(2)_L inside the SU(6), nothing else visible
    assert [e8a.grp.factors[i][0] for i in rd.visible] == ["A5"]
    sv = H.survey(e8a, rd)
    # stage A (no hypercharge): D-flat breaking exists, also with cubic F-flatness
    assert sv["A_D"] == 3 and sv["A_DF"] == 4
    # three-family hypercharges: Georgi-Glashow (5/3) and two flipped (8/3), as in R1822; GG has
    # no D-flat breaking (R1823), the flipped ones only without F-flatness (R1825)
    assert _gut_summary(sv) == [(5 / 3, 6, None, None), (8 / 3, 0, 3, None),
                                (8 / 3, 0, 3, None)]


def test_r1900_independent_check_of_a_support(e8a):
    rd = H.readings(e8a)["A5#3"]
    r = H.breaking_filter(e8a, rd, f_flat=True)
    ck = H.check_support(e8a, rd, r.support)
    # SU(6) -> SU(3) x SU(2): 8 unbroken roots of SU(6) (6 colour + 2 weak), none extra
    assert ck == {"vis_unbroken": 8, "extra_unbroken": 0, "f_terms": [], "d_flat": True,
                  "y_on_support": None}
    r = H.breaking_filter(e8a, rd, f_flat=False)
    ck = H.check_support(e8a, rd, r.support)
    assert ck["d_flat"] and len(ck["f_terms"]) == 3          # the 15 . 20 . 6 term of R1825


def test_r1900_cone_lemma_examples():
    # 0 in the cone of the charges <=> D-flat; one orientation (all charges in a half-space) fails
    assert H.G.cone_contains_zero(np.array([[1.0, 2.0], [0.0, -5.0], [-1.0, 3.0]]))
    assert not H.G.cone_contains_zero(np.array([[1.0, 2.0], [0.0, 5.0], [1.0, -3.0]]))


# ---------------------------------------------------------------- R1901: the leak lemma


def test_r1901_leak_lemma(e8a, e6):
    for md, name in ((e8a, "A5#3"), (e6, "E6#2"), (e6, "A5#1")):
        rd = H.readings(md)[name]
        for h in H.hypercharges(md, rd):
            if not h["families"]:
                continue
            y = h["y0"]
            st = H.stuck_roots(md, rd, y)
            lk = H.leak(md, rd, y)
            # stuck roots appear exactly when Y lives inside the visible factor (no leak)
            assert (st > 0) == (lk < 1e-9)
            if st:
                assert abs(h["kY"] - 5 / 3) < 1e-9 and st == 6       # the X, Y bosons of SU(5)
                # the proof: every H-singlet with Y = 0 is orthogonal to the stuck roots
                hy = a14._span_projector(np.vstack([rd.h_roots(), y]))
                stuck = [r for r in H.roots_to_break(md, rd) if np.linalg.norm(hy @ r - r) < 1e-9]
                for i in H.h_singlets(md, rd):
                    x = md.fields[i][2]
                    if abs(x @ y) < 1e-9:
                        assert all(abs(x @ r) < 1e-9 for r in stuck)


# ---------------------------------------------------------------- R1902: E8^3(b)


@SLOW
def test_r1902_e83b_both_su6():
    md = H.model("E8^3/b")
    rds = H.readings(md)
    assert sorted(rds) == ["A5#0", "A5#2"]
    for rd in rds.values():
        sv = H.survey(md, rd)
        assert sv["A_D"] == 3 and sv["A_DF"] == 4
        assert _gut_summary(sv) == [(5 / 3, 6, None, None), (8 / 3, 0, 3, None),
                                    (8 / 3, 0, 3, None)]
        assert sorted(y["frac"] for y in sv["Y"]) == [0, 148, 148]


# ---------------------------------------------------------------- R1903: SO(10) and SU(9)


@SLOW
@pytest.mark.parametrize("key,names", [("SO10", ["A8#0", "D5#1"]), ("SO10b", ["D5#3"])])
def test_r1903_so10_models_only_georgi_glashow(key, names):
    md = H.model(key)
    rds = H.readings(md)
    assert sorted(rds) == names
    for rd in rds.values():
        sv = H.survey(md, rd)
        assert sv["A_D"] is not None                     # 16 + 16bar (or 9 + 9bar) exist
        assert sv["Y"] and all(y["kY"] == 5 / 3 and y["stuck"] == 6 and y["B_D"] is None
                               for y in sv["Y"])


# ---------------------------------------------------------------- R1904: E6


def test_r1904_e6_one_orientation(e6):
    assert [f[0] for f in e6.grp.factors] == ["A2", "A5", "E6", "A2"]
    rd = H.readings(e6)["E6#2"]
    sv = H.survey(e6, rd)
    assert sv["A_D"] is None and sv["A_DF"] is None
    assert _gut_summary(sv) == [(5 / 3, 6, None, None)] * 3
    # all E6-charged superfields: one (27, 3bar) of the untwisted plane 2, no 27bar
    st = Counter()
    for _k, _q, x in e6.fields:
        st[tuple(np.rint(x * H.SCALE).astype(int))] += 1
    reps = Counter()
    for (names, _q), n in H.F.decompose(st, e6.grp, e6.s.roots).items():
        if names[2] != "1":
            reps[names] += n
    assert reps == Counter({("1", "1", "E6:27", "3b"): 1})
    assert {(k, qb) for k, qb, x in e6.fields
            if np.linalg.norm(e6.grp.factors[2][2] @ x) > 1e-9} == {(0, (0, 1, 0))}
    # the H-singlets of the 27 project on the commutant C of SU(3) x SU(2) in E6 as three
    # linearly independent vectors (three copies each): 0 is not in their cone
    pr = e6.grp.factors[2][2]
    hp = a14._span_projector(rd.h_roots())
    cs = [pr @ e6.fields[i][2] - hp @ (pr @ e6.fields[i][2]) for i in H.h_singlets(e6, rd)]
    cs = np.array([c for c in cs if np.linalg.norm(c) > 1e-9])
    assert len(cs) == 9 and np.linalg.matrix_rank(cs, tol=1e-8) == 3
    assert not G.cone_contains_zero(cs)


def test_r1904_e6_model_su6_reading(e6):
    sv = H.survey(e6, H.readings(e6)["A5#1"])
    assert sv["A_D"] == 3 and sv["A_DF"] == 4
    assert _gut_summary(sv) == [(5 / 3, 6, None, None)]


# ---------------------------------------------------------------- R1905: D10E7^2(a) passes


def test_r1905_d10_passes_d_and_cubic_f(d10):
    md, rd = d10
    sv = H.survey(md, rd)
    assert sv["A_D"] == 3 and sv["A_DF"] == 6
    # without the 1/3 sector (theta^2, theta^4) not even the D-flat breaking survives
    assert not H.breaking_filter(md, rd, f_flat=False, exclude_sectors=(2, 4)).feasible
    ks = sorted(y["kY"] for y in sv["Y"])
    assert ks == sorted([11 / 3] + [14 / 3] * 3 + [17 / 3] * 3)
    clean = [y for y in sv["Y"] if y["frac"] == 0]
    assert all(y["kY"] == 17 / 3 for y in clean) and len(clean) == 3
    good = [y for y in clean if y["B_DF"] is not None]
    assert len(good) == 1
    g = good[0]
    assert g["B_DF"] == 6 and g["families_after"] and g["support_sectors"] == [2, 3, 4, 5, 5, 5]
    assert g["stuck"] == 0 and g["leak"] == 16 / 3
    r = H.breaking_filter(md, rd, f_flat=True, yfam=(g["y"], np.zeros((len(g["y"]), 0))))
    ck = H.check_support(md, rd, r.support, g["y"])
    assert ck["extra_unbroken"] == 0 and ck["f_terms"] == [] and ck["d_flat"]
    assert ck["y_on_support"] < 1e-9


@SLOW
def test_r1905_d10_all_six_readings(d10):
    md, _ = d10
    rds = H.readings(md, trinification=True)
    tri = {k: v for k, v in rds.items() if k.startswith("A2#")}
    assert len(tri) == 6
    for rd in tri.values():
        sv = H.survey(md, rd)
        assert sv["A_D"] == 3 and sv["A_DF"] == 6
        clean = [y for y in sv["Y"] if y["frac"] == 0]
        assert clean and all(y["kY"] == 17 / 3 for y in clean)
        assert any(y["B_DF"] is not None and y["families_after"] for y in clean)
        for y in clean:
            if y["B_DF"] is not None:
                assert {2, 4} & set(y["support_sectors"])          # always a 1/3-sector field


def _clean_y(md, rd):
    for h in H.hypercharges(md, rd):
        if h["families"] and abs(h["kY"] - 17 / 3) < 1e-9:
            r = H.breaking_filter(md, rd, yfam=(h["y0"], h["N"]))
            if r.feasible:
                return r.y
    raise AssertionError


def test_r1906_d10_couplings(d10):
    from strings4d import core_sixtyfour as c64
    md, rd = d10
    y = _clean_y(md, rd)
    vl = G.vector_like_sm(md, rd, y)
    assert vl == Counter({("1", "1", Fr(1)): 21, ("3", "1", Fr(1, 3)): 5, ("1", "2", Fr(1, 2)): 4})
    menu = {"E": (1, 1, Fr(1)), "D": (3, 1, Fr(1, 3)), "L": (1, 2, Fr(1, 2))}
    cnt = {"E": 21, "D": 5, "L": 4}
    sm = c64.ky_interval({k: (*v, "vl") for k, v in menu.items()}, cnt)
    ss = c64.ky_interval({k: (*v, "chiral_pair") for k, v in menu.items()}, cnt, susy=True)
    assert 1.25 < sm[1] < 1.3 and 1.45 < ss[1] < 1.5 and ss[1] < 17 / 3


def test_r1907_d10_no_cubic_quark_yukawa(d10):
    md, rd = d10
    for h in H.hypercharges(md, rd):
        if not h["families"]:
            continue
        m = H.sm_multiplets(md, rd, h["y0"])
        assert sorted(k for k, _ in m["Q"]) == [0, 0, 0]           # Q: untwisted only
        assert {k for k, _ in m["uc"]} <= {2, 5}                    # u^c: 1/6 or 1/3 sector
        assert H.cubic_yukawa_terms(md, m, "Q", "uc", "Hu") == []
        assert H.cubic_yukawa_terms(md, m, "Q", "dc", "L") == []


# ---------------------------------------------------------------- R1908: invariants versus W


def test_r1908_cubic_invariants_versus_w(e8a, d10, e6):
    # a gauge-invariant cubic monomial of visible-charged fields is a W-term exactly when its
    # three fields are not all in one plane (same q_b); E8^3(a): SU(6), D10E7^2(a): C x W, E6
    md, rd = d10
    cases = [(e8a, [3], {(0, 0, 0), (0, 3, 3)}), (md, rd.visible, {(0, 0, 0)}),
             (e6, [2], {(0, 0, 0)})]
    for model, idx, secs in cases:
        inv = H.visible_cubic_invariants(model, idx)
        assert {s for s, _ok, _same in inv} == secs
        for (_s, ok, same), n in inv.items():
            assert n > 0 and ok == (not same)
    # in the E8-block SU(6) both kinds occur; in D10E7^2(a) and E6 only one-plane ones
    assert any(ok for _s, ok, _same in H.visible_cubic_invariants(e8a, [3]))
    assert not any(ok for _s, ok, _same in H.visible_cubic_invariants(md, rd.visible))
    assert not any(ok for _s, ok, _same in H.visible_cubic_invariants(e6, [2]))
