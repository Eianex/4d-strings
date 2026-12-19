"""Tests for notes/nosusy-angles.md (R360-R364, R398): right twists without spacetime SUSY."""

import os
from fractions import Fraction as F

import pytest

from strings4d import nosusy_angles as na

V = na._v
SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="slow (STRINGS4D_SLOW=1)")


def test_r360_twist_table():
    """19 rotating twists (angles in {0, 1/6, 1/3, 1/2} up to sign and order); 4D N from the
    untwisted sector: 3 with N = 2, 3 with N = 1, 13 with N = 0; the spinor order doubles
    (g^Nb = (-1)^F) exactly when an odd number of planes has angle 1/6 or 1/2."""
    rows = [r for r in na.twist_table() if r["n_rot"]]
    assert len(rows) == 19
    n4 = {r["v"]: r["Q"] // 4 for r in rows}
    assert sorted(v for v, n in n4.items() if n == 2) == sorted(
        [V("1/6", "1/6", 0), V("1/3", "1/3", 0), V("1/2", "1/2", 0)])
    assert sorted(v for v, n in n4.items() if n == 1) == sorted(
        [V("1/3", "1/6", "1/6"), V("1/2", "1/3", "1/6"), V("1/3", "1/3", "1/3")])
    assert sum(1 for n in n4.values() if n == 0) == 13
    for r in rows:
        odd = sum(1 for x in r["v"] if (6 * x) % 2 == 1)
        assert (r["M"] == 2 * r["Nb"]) == (odd % 2 == 1)
    doubled = [r for r in rows if r["M"] == 2 * r["Nb"]]
    assert len(doubled) == 10 and all(r["Q"] == 0 for r in doubled)
    # N = 0 twists that act with the same order on bosons and spinors
    assert sorted(r["v"] for r in rows if r["Q"] == 0 and r["M"] == r["Nb"]) == sorted(
        [V("1/3", 0, 0), V("1/2", "1/6", 0), V("1/2", "1/2", "1/3")])


def test_r361_vacuum_level_matching_sees_only_the_group_order():
    """6A level matches every one of the 19 twists; in D = 4 the set of level-matching shapes
    depends only on the group order T = lcm(6, M): 23 shapes for T = 6 (the R251 set), 51 for
    T = 12, and the 23 are among the 51."""
    rows = [r for r in na.twist_table() if r["n_rot"]]
    assert all(r["sixA"] for r in rows)
    sets = {r["v"]: set(na.census(r["v"], 4)) for r in rows}
    t6 = sets[V("1/6", "1/6", 0)]
    assert len(t6) == 23 and na.SIX_A_KEY in t6
    for v, s in sets.items():
        if na.group_order(na.SIX_A, v) == 6:
            assert s == t6
        else:
            assert len(s) == 51 and s > t6


def test_r362_lift_order_doubles_with_the_spinor_order():
    """For 6A the (-1)-eigenlattice of g^3 has signature (8, 2r), r = planes with angle 1/6 or
    1/2; an even 2-elementary lattice with delta = 0 has signature = 0 mod 4 (Nikulin), so r odd
    (exactly M = 2 Nb) forces lambda.g^3 lambda odd somewhere: the lift of g has order 12."""
    for r in na.twist_table():
        if not r["n_rot"]:
            continue
        p, q = na.minus_signature(na.SIX_A, r["v"])
        assert p == 8
        assert ((p - q) % 4 == 2) == (r["M"] == 2 * r["Nb"])


def test_r363_explicit_n0_lattices():
    """Explicit rootless 6A lattices with N = 0 right twists pass the lattice checks (even
    self-dual, isometry, char poly, momentum and vacuum level matching in all sectors)."""
    n0 = [(V("1/2", "1/6", 0), 4), (V("1/2", "1/2", "1/3"), 4), (V("1/3", 0, 0), 4),
          (V("1/2", "1/6", 0), 6), (V("1/3", 0, 0), 6)]
    for v, d in n0:
        assert na.susy_n(v) == 0
        c = na.realized_checks(v, d)
        assert c["ok"] and c["even_power"] and c["rootless"], (v, d)


def test_r364_l_without_susy():
    """L (a and b each transform like their own plane) without the SUSY condition: oriented
    spectra (0, 1/6, 1/3), (1/6, 1/6, 1/3), (1/6, 1/3, 1/3), (1/6, 1/3, 1/2), (1/6, 1/3, 2/3),
    (1/6, 1/3, 5/6) and, in D = 6, (1/6, 1/3).  The ones with M = Nb (no (-1)^F in the group)
    are exactly the three with N = 1; T still picks Z6-II alone."""
    cen3 = na.l_census(3)
    with_l = {t: r for t, r in cen3.items() if r["L"]}
    assert len(with_l) == 6
    same_order = {t for t, r in with_l.items() if r["M"] == r["Nb"]}
    assert same_order == {V("1/6", "1/6", "1/3"), V("1/6", "1/3", "1/2"),
                          V("1/6", "1/3", "5/6")}
    assert all(with_l[t]["Q"] == 4 for t in same_order)
    assert all(r["Q"] == 0 for t, r in with_l.items() if t not in same_order)
    assert [t for t, r in cen3.items() if r["T"]] == [V("1/6", "1/3", "1/2")]
    cen2 = na.l_census(2)
    assert cen2 == {V("1/6", "1/3"): {"L": 54, "Q": 0, "T": False, "M": 12, "Nb": 6}}


def test_r365_tachyon_flags():
    """Obvious tachyon candidates (left vacuum equal to a GSO-allowed negative right energy)
    in the three N = 0 twists with M = Nb; none for the SUSY ones."""
    def exact(v):
        return [(k, el) for k, el, er in na.tachyon_flags(na.SIX_A, v) if el == er]
    assert exact(V("1/3", 0, 0)) == [(2, F(-1, 3))]
    assert [k for k, _ in exact(V("1/2", "1/6", 0))] == [1, 2, 4, 5]
    assert [k for k, _ in exact(V("1/2", "1/2", "1/3"))] == [2, 4]
    for v in (V("1/6", "1/6", 0), V("1/3", "1/6", "1/6"), V("1/2", "1/3", "1/6")):
        assert na.tachyon_flags(na.SIX_A, v) == []


@SLOW
def test_r362_doubled_lift_in_a_library_lattice():
    """A glued library lattice for v = (1/2, 1/6, 1/6) (M = 12) has lambda.g^3 lambda odd."""
    v = V("1/2", "1/6", "1/6")
    m = na.first_build(v, 4)
    c = na.lattice_checks(m, na.SIX_A, 4, v)
    assert c["vacuum_M"] and not c["even_power"]
