"""R099. Continues astra's #130 while astra is offline (owner, 2026-12-15).

R095 broke one hidden E6 of the left-untwisted completion and found 6 or 0 net families. Every
Weyl left twist is a left shift (R092), so every completion of the visible E6 with a Weyl twist
is the left-untwisted orbifold with visible shift h = 000123 plus a hidden shift y; the visible
families are a function of y. Here y runs over all class-zero Kac points of copies 2 and 3
(level matched together): the net quark doublets reach 3 for both SU(2)'s.

The default tests check a few points (about 20 to 40 s each); the whole scan of the 389 points
(about 1.5 h on 2 shared CPUs) runs with STRINGS4D_SLOW=1.
"""

import os
from collections import Counter

import pytest
import sympy as sp

from strings4d.hidden_shift_scan import (
    kac_points_class_zero,
    level_matched,
    net_spectrum,
    shift_coordinates,
    two_copy_jobs,
)
from strings4d.niemeier_e6 import E6_CARTAN
from strings4d.niemeier_e6_shift import unbroken_factors
from test_left_completion import PERM
from test_orbit_twist import G
from test_other_completions import ORDER_SIX, chiral_content, doublet_quarks, glued, rows_for
from test_power_completions import anomaly

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"
_MODEL = []


def model():
    if not _MODEL:
        _MODEL.append(glued(None))
    return _MODEL[0]


def shift(s2, s3):
    ci = E6_CARTAN.inv()
    s = sp.zeros(1, 30)
    s[0, 6:12] = sp.Matrix([ORDER_SIX])*PERM.T
    s[0, 12:18] = sp.Matrix([s2])*ci
    s[0, 18:24] = sp.Matrix([s3])*ci
    return s


def families(total):
    _, b1, g1, _ = model()
    gi, rows = g1.inv(), rows_for(ORDER_SIX)
    lab = Counter()
    for q, n in total.items():
        for sign in (1, -1):
            lam = (sp.Matrix([[sign*v for v in q]])*gi*b1)[0, 6:12]*PERM
            lab[tuple(lam*G*rows.T)] += sign*n
    content = chiral_content({0: {k: v for k, v in lab.items() if v}})
    return (doublet_quarks(content, "s"), doublet_quarks(content, "t")), content


def run(s2, s3):
    a = shift_coordinates(model(), shift(s2, s3))
    assert a is not None and level_matched(model(), a)
    return families(net_spectrum(model(), a))


THREE = ((1, 0, 1, 0, 0, 0), (0, 1, 0, 0, 1, 1))


def test_kac_census():
    pts = kac_points_class_zero()
    assert len(pts) == 49
    assert Counter(n for _, _, n in pts) == {0: 10, 2: 9, 4: 7, 6: 7, 8: 12, 10: 4}
    assert len(two_copy_jobs()) == 389


def test_three_families():
    """Kac labels (1,0,1,0,0,0) on copy 2 and (0,1,0,0,1,1) on copy 3 (y^2 = 8 and 16 in units
    of 1/36, 8 + 16 = 0 mod 12): hidden SO(8) x SU(5) x SU(4) x U(1)^5, visible SU(3) x SU(2)^2
    x U(1)^2, anomaly free up to one Green-Schwarz U(1) in all 22 charges, and 3 net quark
    doublets for each SU(2) (R088 sign: -1 per family)."""
    m, _, g1, _ = model()
    s = shift(*THREE)
    assert [(x*E6_CARTAN*x.T)[0] for x in (s[0, 12:18], s[0, 18:24])] == [8, 16]
    factors = Counter((c, len(r)) for c, r in unbroken_factors(m, s/6))
    assert factors == {(0, 24): 1, (1, 6): 1, (1, 2): 2, (2, 20): 1, (3, 12): 1}
    a = shift_coordinates(model(), s)
    total = net_spectrum(model(), a)
    lin, gs = anomaly({q: sp.Rational(n.numerator, n.denominator) for q, n in total.items()}, g1)
    assert gs == 0 and lin != 0
    fam, content = families(total)
    assert fam == (-3, -3)
    cubic = sum(n*ds*dt*(1 if a2 == "3" else -1)
                for (a2, ds, dt, _, _), n in content.items() if a2 != "1")
    assert cubic == 0


@pytest.mark.parametrize("s2,s3,fam", [
    ((0, 0, 0, 0, 0, 0), (0, 0, 0, 0, 0, 0), (0, 0)),
    ((0, 1, 0, 0, 0, 0), (2, 0, 1, 0, 0, 1), (0, -3)),
    ((0, 0, 0, 0, 1, 1), (0, 1, 0, 0, 1, 1), (1, -2)),
])
def test_other_family_numbers(s2, s3, fam):
    assert run(s2, s3)[0] == fam


@pytest.mark.skipif(not SLOW, reason="whole two-copy scan, about 1.5 h (STRINGS4D_SLOW=1)")
def test_whole_two_copy_scan():
    got = Counter(run(s2, s3)[0] for s2, s3, _, _ in two_copy_jobs())
    assert got == SCAN
    assert all((s-t) % 3 == 0 for s, t in got)          # observed: s = t mod 3


# The whole scan (two workers, scratch run of 15 Dec 2026): (s, t) -> number of points.
SCAN = {(0, 0): 67, (-2, -2): 60, (-1, -1): 49, (1, 1): 39, (-4, -4): 36, (-3, 0): 30,
        (0, -3): 30, (-6, 0): 18, (0, -6): 18, (-3, -3): 12, (-6, -6): 6, (-1, -4): 6,
        (-4, -1): 6, (-2, 1): 6, (1, -2): 6}


def test_scan_table_is_complete():
    assert sum(SCAN.values()) == len(two_copy_jobs())
