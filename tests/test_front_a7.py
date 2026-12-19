"""Tests for notes/front-a-7.md (R1500-R1507). The fast ones take about 1 min; the N(E6^4) survey
(plane classes, rotation data and 25 sampled lifts per class, about 6 min) and the exact modular
closure of the D4^6 det-15552 model need STRINGS4D_SLOW=1."""
import os
import random
from collections import Counter
from fractions import Fraction as Fr

import pytest
import sympy as sp

from strings4d import front_a7 as a
from strings4d.niemeier_glue import niemeier

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="set STRINGS4D_SLOW=1")


def test_r1500_universal_kostant_norm():
    assert a.kostant_norm(a.SIX_A) == Fr(5, 3)
    for shape in (a.SIX_A, {1: 24}, {2: 12}, {1: 8, 3: 8}, {1: 6, 2: -6, 3: -6, 6: 6}):
        assert a.kostant_norm(shape) == 2 * a.twisted_energy(shape)
    basis, form = niemeier("D4^6")
    vk = a.to_root_row("D4^6", a.d4_6_kostant())
    assert (vk * form * vk.T)[0] == Fr(5, 3)
    assert all(x.is_integer for x in 6 * vk * basis.inv())
    basis, form = niemeier("E6^4")
    for el in ("IV", "I"):
        vk = a.e6_4_kostant(el)
        w = a.e6_4_element(el)
        f, _ = a.fixed_sublattice("E6^4", w)
        assert (vk * form * vk.T)[0] == Fr(5, 3)
        assert all(x.is_integer for x in 6 * vk * basis.inv())
        assert (vk * form * f.T).is_zero_matrix


def test_r1505_the_one_third_plane_is_forced():
    tw = a.order6_right_twists()
    assert set(tw) == {(1, 1, 2), (1, 2, 3)}               # Z6-I and Z6-II, nothing else
    for key, d in tw.items():
        assert d["third_plane"] and d["susy"] and key.count(2) == 1
    assert tw[(1, 1, 2)]["fixed_points"] == 3 and tw[(1, 2, 3)]["fixed_points"] == 12


def test_r1501_d4_6_has_the_two_leech_plane_classes():
    w = a.d4_6_element()
    assert a.cyclotomic_frame(w) == a.SIX_A
    ku, kw = a.d4_6_plane()
    assert a.plane_det("D4^6", w, ku, kw) == 1728
    r = a.rotation_data("D4^6", ku, kw, w)
    assert (r.d1, r.h1, r.det_i, r.a2_cube, r.chiral_cosets, r.states_per_chiral_coset) == \
        (3, True, 1728, True, 8, (27,))
    ku, kw = a.D4_6_PLANE_15552
    assert a.plane_det("D4^6", w, ku, kw) == 15552
    r = a.rotation_data("D4^6", ku, kw, w)
    assert (r.d1, r.h1, r.det_i, r.a2_cube, r.chiral_cosets) == (1, True, 15552, False, 0)


def test_r1501_d4_6_plane_census():
    w = a.d4_6_element()
    planes = a.a2_2_planes("D4^6", w)
    assert len(planes) == 720
    sample = planes[::12]
    dets = Counter(a.plane_det("D4^6", w, ku, kw) for ku, kw in sample)
    assert set(dets) == {1728, 15552}


def test_r1503_fibres_are_d1_copies_d4_6():
    w = a.d4_6_element()
    vk = a.to_root_row("D4^6", a.d4_6_kostant())
    ku, kw = a.d4_6_plane()
    # trivial lift: I-charges paired, 18 norm-1/3 charges x 3 + charge 0 x (2 oscillators x 3)
    m = a.ShiftFrameModel("D4^6", ku, kw, vk, w)
    assert a.fibre_profile(m) == (60, 60, 0, ((3, 18), (6, 1)))
    m = a.d4_6_shift_model(a.D4_6_CHIRAL_MU)
    assert a.fibre_profile(m) == (81, 81, 81, ((3, 27),))
    # D1 = 1 class: paired in the invariant charges, unpaired in the full Cartan (R1504)
    ku, kw = a.D4_6_PLANE_15552
    m = a.ShiftFrameModel("D4^6", ku, kw, vk, w)
    assert a.fibre_profile(m) == (74, 74, 0, ((1, 72), (2, 1)))


def test_r1503_all_lift_classes_d4_6():
    w = a.d4_6_element()
    vk = a.to_root_row("D4^6", a.d4_6_kostant())
    ku, kw = a.d4_6_plane()
    lifts = a.admissible_lifts("D4^6", w, ku, kw, vk)
    prof = Counter(a.fibre_profile(a.ShiftFrameModel("D4^6", ku, kw, vs[0], w))
                   for vs in lifts.values())
    assert prof == Counter({(81, 81, 81, ((3, 27),)): 8, (60, 60, 0, ((3, 18), (6, 1))): 1})


def test_r1506_r1507_family_grading_and_fffx():
    ku, kw = a.d4_6_plane()
    m = a.d4_6_shift_model(a.D4_6_CHIRAL_MU)
    basis, form = niemeier("D4^6")
    v = a.to_root_row("D4^6", [tuple(k + y for k, y in zip(
        kk, (Fr(a_, 6), Fr(b_, 6), Fr(b_, 6), Fr(b_, 6)), strict=True))
        for kk, (a_, b_) in zip(a.d4_6_kostant(),
                                [a.D4_6_CHIRAL_MU.get(i, (0, 0)) for i in range(6)],
                                strict=True)])
    third = (Fr(0), Fr(0)), (Fr(1, 3), Fr(2, 3)), (Fr(2, 3), Fr(1, 3))
    assert a.family_gradings(m, ku, kw, v) == Counter({third: 27})
    # the 6A element itself is not a symmetry of the 1/6 sector (translation-type family Z3)
    s = set(m.sixth_sector())
    assert {tuple(sp.Matrix([x]) * m.w ** 2) for x in s} != s
    r = a.fffx_couplings(m, ku, kw, v)
    assert r["patterns"] == Counter({"abc": 432})
    assert len(r["x_used"]) == 24 and len(r["x_net"]) == 109
    assert len(r["roots"]) == 18                            # SU(3)^3 x U(1)^16
    allx = set(r["x_net"]) | {tuple(-t for t in x) for x in r["x_net"]}
    for x in r["x_used"]:                                   # the X's that couple are singlets
        assert not any(tuple(sp.Matrix([x]) + al) in allx for al in r["roots"])
    for x in s:                                             # families are SU(3)^3 singlets
        assert all((sp.Matrix([x]) * form * al.T)[0] == 0 for al in r["roots"])


def test_r1502_e6_4_left_fixed_points():
    # det N^w = 36 and 81 instead of 1296 = det'(1 - w): D_L = 6 and 4, so D_1 = D_L * 12 / i can
    # reach 18 and 12 (R1262's formula with D_L > 1)
    for el, det, dl in (("IV", 36, 6), ("I", 81, 4)):
        w = a.e6_4_element(el)
        assert a.cyclotomic_frame(w) == a.SIX_A
        _, gf = a.fixed_sublattice("E6^4", w)
        assert gf.det() == det and dl ** 2 * det == 1296
    assert {6 * 12 // 4, 6 * 12 // 12, 4 * 12 // 4, 4 * 12 // 12} == {18, 6, 12, 4}


@SLOW
def test_r1504_d4_6_d1_one_model_is_modular_invariant():
    from strings4d import front_a3 as fa
    w = a.d4_6_element()
    vk = a.to_root_row("D4^6", a.d4_6_kostant())
    ku, kw = a.D4_6_PLANE_15552
    sm = a.ShiftFrameModel("D4^6", ku, kw, vk, w).sm
    orb = fa.Orbifold(6, sm.gram_l, sm.gram_r, sm.action, sm.h, (), fa.Z6II_ANGLES, fa.Z6II_V)
    assert orb.closure_defect() < 1e-10


E6_EXPECTED = {
    ("IV", 48): (18, (3,), {(54, 54, 54, ((18, 3),)), (144, 144, 0, ((18, 6), (36, 1)))}),
    ("IV", 432): (6, (9,), {(54, 54, 54, ((6, 9),)), (84, 84, 0, ((6, 12), (12, 1)))}),
    ("I", 108): (12, (6, 9), {(48, 48, 0, ((12, 4),)), (72, 72, 72, ((12, 6),)),
                              (96, 96, 0, ((12, 6), (24, 1))), (108, 108, 108, ((12, 9),))}),
    ("I", 972): (4, (), {(64, 64, 0, ((4, 16),)), (104, 104, 0, ((4, 24), (8, 1)))}),
}


@SLOW
def test_r1502_e6_4_survey():
    for el in ("IV", "I"):
        w = a.e6_4_element(el)
        vk = a.e6_4_kostant(el)
        assert a.cyclotomic_frame(w) == a.SIX_A
        planes = a.a2_2_planes("E6^4", w)
        random.Random(0).shuffle(planes)
        rep = {}
        for ku, kw in planes[:120]:
            rep.setdefault(a.plane_det("E6^4", w, ku, kw), (ku, kw))
        assert {d for (e, d) in E6_EXPECTED if e == el} == set(rep)
        for d, (ku, kw) in rep.items():
            d1, per, profiles = E6_EXPECTED[(el, d)]
            r = a.rotation_data("E6^4", ku, kw, w)
            assert r.d1 == d1 and r.h1 and r.states_per_chiral_coset == per
            assert (r.chiral_cosets > 0) == (d1 % 3 == 0)
            lifts = a.admissible_lifts("E6^4", w, ku, kw, vk, max_keys=25)
            got = {a.fibre_profile(a.ShiftFrameModel("E6^4", ku, kw, vs[0], w))
                   for vs in lifts.values()}
            assert got == profiles
