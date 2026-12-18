"""Tests for notes/front-a-9.md (R1510-R1515). The fast ones take about 1.5 min. The full scans of
the 15552 lifts of N(D4^6) and N(D8^3) (about 30 and 40 min) and the 6A survey of D8^3 and A8^3
(about 10 min) need STRINGS4D_SLOW=1."""
import os
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
import pytest

from strings4d import front_a9 as f

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="set STRINGS4D_SLOW=1")

D4_6_TYPES = (("p1", "p3"),) * 4 + (("n1", "n3"),) * 2
D8_3_TYPES = (("p1", "p1", "p3", "p3"), ("p1", "p3", "n1", "n3"), ("p1", "p3", "n1", "n3"))


def test_r1510_kostant_vector_sits_on_the_voronoi_boundary():
    # min over the weight lattice of |lambda - rho/h|^2 = |rho/h|^2 for every Coxeter piece used
    for kind, n in (("A", 1), ("A", 2), ("A", 5), ("D", 4)):
        best, kappa = f.kostant_voronoi_gap(kind, n)
        assert best == kappa
    assert [f.piece_kappa(c) for c in ("p1", "p2", "p3", "p6", "n1", "n3")] == \
        [0, Fr(1, 8), Fr(2, 9), Fr(35, 72), Fr(1, 8), Fr(19, 72)]
    for name, types in (("D4^6", D4_6_TYPES), ("D8^3", D8_3_TYPES)):
        assert sum(k for _, k in set(f.cycle_map(name, types))) == Fr(5, 3)


def _d4_6():
    e = f.d46_engine()
    # the engine's cycle data: components 0-3 are (p1, p3), 4-5 the D4 Coxeter pieces
    return e, f.cycle_map("D4^6", D4_6_TYPES)


def test_r1511_d4_6_colour_budget_below_a_triplet():
    e, cmap = _d4_6()
    groups, bounds = Counter(), set()
    seen = {}
    for a in e.admissible:
        rs = e.unbroken(a)
        key = tuple(map(tuple, np.rint(rs).astype(int)))
        if key not in seen:
            seen[key] = (tuple(sorted(f.gauge_group(rs).items())),
                         max([f.colour_budget_bound(np.array(p), cmap)
                              for p in f.a2_subsystems(rs)], default=Fr(0)))
        g, b = seen[key]
        groups[g] += 1
        bounds.add(b)
    assert groups == Counter({(("A2", 3),): 13824, (("A1", 9),): 1728})
    assert max(bounds) == Fr(5, 9) < Fr(2, 3)


def test_r1511_d4_6_families_are_colour_singlets_and_su2_doublets():
    e, _ = _d4_6()
    s = e.spectrum((0, 0, 0, 1, 0, 1), sectors=((1, -1), (3, 3)))
    assert sum(s.net[1].values()) == 81
    for a1, a2 in f.a2_subsystems(s.roots):
        assert f.su3_content(s.net[1], a1, a2) == Counter({"1": 81})
        c3 = f.su3_content(s.net[3], a1, a2)
        assert {c3["3"], c3["3b"]} == {6, 3}                 # the 1/2 sector is coloured
    # every 1/6-sector state has the minimal block norms (2/9, 1/3, 1/3, 1/3, 7/18, 7/18)
    for lab in s.net[1]:
        x = np.array(lab) / f.SCALE
        norms = [Fr(round(float(x[4 * b:4 * b + 4] @ x[4 * b:4 * b + 4]) * 72), 72)
                 for b in range(6)]
        assert norms == [Fr(2, 9)] + [Fr(1, 3)] * 3 + [Fr(7, 18)] * 2
    s = e.spectrum((0, 0, 0, 0, 0, 0), sectors=((1, -1),))
    assert f.gauge_group(s.roots) == Counter({"A1": 9})
    for comp in f.components(s.roots):
        al = comp[0]
        w = Counter(round(float(np.array(lab) @ al) / f.SCALE) for lab in s.net[1])
        assert w == Counter({0: 54, 1: 3, -1: 3})           # three doublets per SU(2)


def test_r1512_x_singlets_leave_a_three_dimensional_neutral_u1_space():
    import sympy as sp

    from strings4d import front_a7 as a7
    e, _ = _d4_6()
    ku, kw = a7.d4_6_plane()
    m = a7.d4_6_shift_model(a7.D4_6_CHIRAL_MU)
    v = a7.to_root_row("D4^6", [tuple(k + y for k, y in zip(
        kk, (Fr(a_, 6), Fr(b_, 6), Fr(b_, 6), Fr(b_, 6)), strict=True))
        for kk, (a_, b_) in zip(a7.d4_6_kostant(),
                                [a7.D4_6_CHIRAL_MU.get(i, (0, 0)) for i in range(6)],
                                strict=True)])
    r = a7.fffx_couplings(m, ku, kw, v)
    r2o = np.array(e.root_to_ortho.tolist(), dtype=float)
    xs = np.array([np.array([float(t) for t in sp.Matrix([list(x)])], dtype=float) @ r2o
                   for x in r["x_used"]])
    roots = np.array([np.array([float(t) for t in al], dtype=float) @ r2o for al in r["roots"]])
    assert len(xs) == 24 and np.allclose(xs @ roots.T, 0)
    # 22 Cartan directions = 6 (SU(3)^3) + 16 U(1); the X charges span 13 of the 16
    assert np.linalg.matrix_rank(xs) == 13 and np.linalg.matrix_rank(roots) == 6


def test_r1513_six_a_weyl_types_census():
    counts = {n: len(f.six_a_weyl_types(n)) for n in
              ("D24", "A24", "D12^2", "A15D9", "D8^3", "A12^2", "A9^2D6", "D6^4", "A8^3",
               "A7^2D5^2", "A6^4", "D4^6", "A4^6", "A3^8", "A2^12", "A1^24")}
    assert counts == {"D24": 5, "A24": 1, "D12^2": 36, "A15D9": 16, "D8^3": 51, "A12^2": 7,
                      "A9^2D6": 32, "D6^4": 156, "A8^3": 24, "A7^2D5^2": 21, "A6^4": 30,
                      "D4^6": 15, "A4^6": 0, "A3^8": 0, "A2^12": 0, "A1^24": 0}


def test_r1513_d8_3_has_a_d1_three_h1_class_a8_3_breaks_h1():
    r = f.survey_element("D8^3", D8_3_TYPES)
    assert r["det_fixed"] == 1296
    assert {d: (c["d1"], c["h1"]) for d, c in r["classes"].items()} == \
        {432: (6, True), 1728: (3, True), 3888: (2, True), 15552: (1, True)}
    r = f.survey_element("A8^3", (("p3", "p6"), ("p1", "p2", "p6"),
                                  ("p1", "p1", "p1", "p1", "p2", "p3")))
    assert r["classes"][1728]["d1"] == 3 and not r["classes"][1728]["h1"]


def test_r1514_d8_3_families_never_see_both_triplets_and_antitriplets():
    e = f.d83_engine()
    assert len(e.admissible) == 15552
    res, both = f.colour_scan(e, lifts=[(0, 1, 0, 0, 1, 1), (0, 0, 0, 0, 0, 0)])
    assert both == 0
    assert res == Counter({
        ((("A1", 4), ("A2", 1), ("A3", 2)), 81, (((0, 0), 9),)): 1,      # chiral: singlets
        ((("A1", 3), ("A2", 2), ("A3", 2)), 60, (((0, 3), 10),)): 1})    # triplets only
    # the colour budget allows triplets here (17/18 > 2/3): necessary, not sufficient
    cmap = f.cycle_map("D8^3", f.D8_3_TYPES)
    rs = e.unbroken((0, 1, 0, 0, 1, 1))
    assert max(f.colour_budget_bound(np.array(p), cmap) for p in f.a2_subsystems(rs)) \
        == Fr(17, 18)


def test_r1512_families_are_the_kostant_orbit_of_the_spacetime_component():
    e, _ = _d4_6()
    s = e.spectrum((0, 0, 0, 1, 0, 1), sectors=((1, -1),))
    blk0 = Counter(tuple(Fr(t, f.SCALE) for t in lab[:4]) for lab in s.net[1])
    t = Fr(1, 3)
    assert blk0 == Counter({(0, t, -t, 0): 27, (0, 0, t, -t): 27, (0, -t, 0, t): 27})


@SLOW
def test_r1511_d4_6_full_scan():
    res, both = f.colour_scan(f.d46_engine())
    assert both == 0
    assert res == Counter({((("A2", 3),), 81, (((0, 0), 3),)): 13824,
                           ((("A1", 9),), 60, ()): 1728})


@SLOW
def test_r1514_d8_3_full_scan():
    res, both = f.colour_scan(f.d83_engine())
    assert both == 0
    assert res == Counter({((("A1", 4), ("A2", 1), ("A3", 2)), 81, (((0, 0), 9),)): 13824,
                           ((("A1", 3), ("A2", 2), ("A3", 2)), 60, (((0, 3), 10),)): 1728})


@SLOW
def test_r1513_d8_3_a8_3_survey():
    cand = {}
    for name in ("D8^3", "A8^3"):
        for t in f.six_a_weyl_types(name):
            r = f.survey_element(name, t)
            for c in r["classes"].values():
                if c["h1"] and c["d1"] == 3:
                    cand.setdefault(name, set()).add(tuple(sorted(t)))
    assert cand == {"D8^3": {tuple(sorted(f.D8_3_TYPES))}}


def test_r1513_a7_2_d5_2_keeps_no_su3_in_any_lift():
    types = (("p1", "p1", "p3", "p3"), ("p1", "p1", "p3", "p3"), ("p1", "n1", "n3"),
             ("p1", "n1", "n3"))
    w = f.weyl_element("A7^2D5^2", types)
    planes = f.plane_classes("A7^2D5^2", w)[1728]
    assert len(planes) == 4
    ku, kw = planes[0]
    e = f.ShiftEngine("A7^2D5^2", w, ku, kw, f.kostant_vector("A7^2D5^2", types))
    groups, seen = Counter(), {}
    for a in e.admissible:
        rs = e.unbroken(a)
        key = tuple(map(tuple, np.rint(rs).astype(int)))
        if key not in seen:
            seen[key] = tuple(sorted(f.gauge_group(rs).items()))
        groups[seen[key]] += 1
    assert groups == Counter({(("A1", 2),): 13824, (("A1", 4),): 1728})
