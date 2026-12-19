"""Tests for notes/front-a-12.md (R1520-R1526). The fast ones take about 2 min. The full scans
(every lift of N(D4^6), N(D8^3) and of the three N(E6^4) classes with 3 | D_1) and the census of
the Niemeier lattices with E7 / E8 components need STRINGS4D_SLOW=1 (several hours in all)."""
import os
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
import pytest

from strings4d import front_a7 as a7
from strings4d import front_a9 as f
from strings4d import front_a12 as g

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="set STRINGS4D_SLOW=1")

D83_CHIRAL = (0, 1, 0, 0, 1, 1)


@pytest.fixture(scope="module")
def d83():
    return f.d83_engine()


@pytest.fixture(scope="module")
def d46():
    return f.d46_engine()


def test_r1520_families_at_the_coset_minimum_have_root_products_in_minus_one_zero_one(d83, d46):
    for e, a in ((d83, D83_CHIRAL), (d46, (0, 0, 0, 1, 0, 1))):
        s = e.spectrum(a, sectors=((1, -1),))
        x = g.states(s)
        assert len(x) == 81
        assert not [k for k in g.coset_shell(e, a) if k < 72]          # minimum is 2
        # every root of L, broken or not: |x.alpha| <= 1 (Voronoi), and +-1 occurs
        t = g.ties(x, e.roots)
        assert set(t) <= {-1, 0, 1}
        # the unbroken SU(3)s see only 1 (no 3, 3bar or 8)
        for a1, a2 in f.a2_subsystems(s.roots):
            assert f.su3_content(s.net[1], a1, a2) == Counter({"1": 81})


def test_r1521_chiral_iff_the_coset_minimum_is_two(d83, d46):
    for e in (d83, d46):
        prof = Counter(g.lift_profile(e, a) for a in g.sample(e, 24, seed=1))
        assert set(prof) == {(81, ()), (60, ((60, 3),))}
    # the three short vectors have x^2 = 5/3 = |V_K|^2 (R1500)
    assert a7.kostant_norm(a7.SIX_A) == Fr(60, 36)


def test_r1522_ties_only_on_half_integer_coordinates(d83, d46):
    s = d83.spectrum(D83_CHIRAL, sectors=((1, -1),))
    x = g.states(s)
    kinds = ["D"] * 3
    assert g.box_violations(x, d83.blocks, kinds) == 0
    for sup in g.tie_supports(x, s.roots):
        i, j = sorted(sup)
        assert np.all(np.abs(np.abs(x[:, [i, j]]) - 0.5) < 1e-9, axis=1).any()
    # per state and D block at most two coordinates with |x_i| = 1/2: no colour triplet
    h = np.abs(np.abs(x) - 0.5) < 1e-9
    for lo, hi in d83.blocks:
        assert h[:, lo:hi].sum(axis=1).max() <= 2
    # N(D4^6): from V alone, in every lift each D4 block has at most two coordinates of one
    # half class, so a colour triplet on box states is impossible in all 15552 lifts
    c = Counter(tuple(g.half_class_counts(d46, a)) for a in d46.admissible)
    assert max(max(k) for k in c) == 2
    # N(D8^3): from V alone a block can have three or four (so the per-state count is needed)
    c = Counter(tuple(g.half_class_counts(d83, a)) for a in d83.admissible)
    assert c == Counter({(2, 2, 2): 6912, (3, 2, 2): 6912, (4, 3, 3): 864, (2, 3, 3): 864})


def test_r1523_e6_a2_regular_shift_has_the_kostant_norm():
    from strings4d.rigid_wilson_lines import cartan
    v = g.regular_shift("E", 6, 2)
    assert (v * cartan("E", 6) * v.T)[0] == a7.kostant_norm({1: 1, 2: -2, 3: -1, 6: 2}) == Fr(1, 2)


@pytest.mark.parametrize("el,det", [("IV", 48), ("IV", 432), ("I", 108)])
def test_r1523_e6_4_colour_is_one_sided(el, det):
    e = g.e6_4_engine(el, det)
    lifts = g.sample(e, 8, seed=2)
    res, both = f.colour_scan(e, lifts)
    assert both == 0
    seen = {p for (_, _, prof) in res for (p, _) in prof}
    if el == "IV":
        assert (0, 6) in seen                     # triplets on the families, no antitriplets


def test_r1524_e6_classes_with_order_dividing_six():
    reps = g.e_component_elements(6, trials=1500)
    # Carter's list: 1, A1, 2A1, 3A1, 4A1, A2, A2+A1, A2+2A1, 2A2, 2A2+A1, 3A2, D4, A5, A5+A1,
    # E6(a2): 15 classes, separated by the invariants of e_class_key
    assert len(reps) == 15
    assert sum(1 for k in reps if k[0] == (0, 0, 1, 2)) == 1      # E6(a2) = c^2


# the coloured SU(3)s of one chiral lift of each census hit: (block, #3 or #3bar) multiset
HIT_COLOUR = {
    "D10E7^2/a": Counter({(1, 9): 3}),
    "E8^3/a": Counter({(0, 9): 3, (1, 27): 1}),
    "E8^3/b": Counter({(0, 27): 1, (1, 27): 1}),
}


@pytest.mark.parametrize("key", sorted(HIT_COLOUR))
def test_r1524_leech_recipe_with_e_blocks_colours_the_families_on_one_side(key):
    e = g.leech_recipe_engine(key)
    assert len(e.admissible) == 15552
    lifts = g.sample(e, 12, seed=3)
    chiral = [a for a in lifts if g.lift_profile(e, a) == (81, ())]
    assert chiral
    s = e.spectrum(tuple(chiral[0]), sectors=((1, -1),))
    assert set(g.ties(g.states(s), e.roots)) == {-1, 0, 1}
    got = Counter()
    for a1, a2 in f.a2_subsystems(s.roots):
        c = f.su3_content(s.net[1], a1, a2)
        n3, n3b = c.get("3", 0), c.get("3b", 0)
        assert n3 == 0 or n3b == 0
        if n3 or n3b:
            sup = np.nonzero(np.abs(np.array([a1, a2])).sum(axis=0) > 1e-9)[0]
            blk = {i for i, (lo, hi) in enumerate(e.blocks) if any(lo <= j < hi for j in sup)}
            assert len(blk) == 1
            got[(blk.pop(), n3 + n3b)] += 1
    assert got == HIT_COLOUR[key]
    _, both = f.colour_scan(e, lifts)
    assert both == 0


# ------------------------------------------------------------------ slow


@SLOW
def test_r1521_all_lifts_d4_6_and_d8_3():
    for e in (f.d46_engine(), f.d83_engine()):
        prof = Counter(g.lift_profile(e, a) for a in e.admissible)
        assert prof == Counter({(81, ()): 13824, (60, ((60, 3),)): 1728})


E6_FULL = {
    ("IV", 48): {
        ((("A1", 10), ("A2", 3)), 54, (((0, 6), 3),)): 2304,
        ((("A1", 4), ("A2", 6)), 54, (((0, 0), 3), ((0, 6), 3))): 1536,
        ((("A1", 4), ("A2", 5), ("D4", 1)), 144, (((0, 0), 16), ((0, 16), 3), ((0, 18), 2))): 48},
    ("IV", 432): {
        ((("A1", 4), ("A2", 5)), 54, (((0, 0), 2), ((0, 6), 3))): 1728,
        ((("A1", 7), ("A2", 3)), 54, (((0, 6), 3),)): 1728,
        ((("A1", 4), ("A2", 6)), 84, (((0, 0), 1), ((0, 4), 1), ((0, 6), 2), ((0, 12), 2))): 432},
    ("I", 108): {
        ((("A1", 9),), 72, ()): 7776,
        ((("A1", 10),), 48, ()): 972,
        ((("A1", 8), ("A2", 1)), 108, (((0, 0), 1),)): 864,
        ((("A1", 8), ("A2", 2)), 96, (((0, 0), 2),)): 108},
}


@SLOW
def test_r1523_e6_4_full_scans_one_sided():
    for (el, det), want in E6_FULL.items():
        e = g.e6_4_engine(el, det)
        res, both = f.colour_scan(e)
        assert both == 0
        assert res == Counter(want)


def _strip(labels):
    return tuple(tuple(x for x in lab if not str(x).startswith("#")) for lab in labels)


@SLOW
def test_r1524_e_lattice_census():
    reps = g.e_reps_default()
    assert {n: len(r) for n, r in reps.items()} == {6: 15, 7: 28, 8: 42}
    res = g.census(reps=reps)
    summ = g.census_summary(res)
    assert summ["elements"] == Counter({"D10E7^2": 95, "A11D7E6": 63, "E8^3": 62, "D16E8": 48,
                                        "A17E7": 14})
    assert len(summ["d1_three"]) == 130
    hits = {(n, _strip(lab), d) for n, lab, d in summ["d1_three_h1"]}
    assert hits == {
        ("D10E7^2", (("p1", "p1", "p1", "p3", "n1", "n3"), ("A2", "A2", "A2"), ("D4",)), 1728),
        ("E8^3", (("A2", "A2", "A2"), ("A2", "D4"), ("D4",)), 1728),
        ("E8^3", (("A2", "D4"), ("A2", "D4"), ("A2", "A2")), 1728),
    }
    for (n, lab), s in res.items():
        for d, cl in s["classes"].items():
            if (n, _strip(lab), d) in hits:
                assert cl["types"] == 1 and cl["h1_planes"] == 1


@SLOW
@pytest.mark.parametrize("key", sorted(HIT_COLOUR))
def test_r1524_leech_recipe_e_blocks_sample_of_lifts(key):
    e = g.leech_recipe_engine(key)
    lifts = g.sample(e, 1000, seed=4)
    prof = Counter(g.lift_profile(e, a) for a in lifts)
    assert set(prof) == {(81, ()), (60, ((60, 3),))}
    res, both = f.colour_scan(e, lifts)
    assert both == 0
