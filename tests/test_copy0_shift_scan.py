"""R111 and R112. Continues astra's #130 while astra is offline (owner, 2026-12-15).

R112: the R099 scan extended to shifts on copy 0 (the copy of the plane F). A shift there must
be orthogonal to F, i.e. in the Cartan of the D4 = SO(8) of E6 roots orthogonal to F; it is a D4
Kac point y0 = sum s_i omega_i / 6. E6* ∩ F^perp is the D4 root lattice (the three minuscule
D4 classes have half-integral E6 Dynkin labels), so the glue classes (c, 0, c, c) contain no
shift orthogonal to F. With y0 there are 16172 level-matched points (y0, y2, y3) (389 of them
with y0 = 0, the R099 scan). Copy 0 alone already gives 3 families: D4 Kac labels (0,0,2,2) and
its triality images.

R111: the R099 regularity s = t mod 3 (net quark doublets of SU(2)_s and SU(2)_t) is false
once copy 0 is shifted: (2,0,0,4; 3,0,0,0,0,0; 0,0,0,0,2,2) gives (s, t) = (3, 1) families
(R088 sign: -1 per family), anomaly free up to Green-Schwarz.

The sample of 150 random points (seed 20261215) runs with STRINGS4D_SLOW=1.
"""

import os
import random
from collections import Counter

import numpy as np
import pytest
import sympy as sp

from strings4d.hidden_shift_scan import (
    MARKS_E6,
    copy0_shift,
    d4_fundamental_weights,
    d4_kac_points,
    level_matched,
    net_spectrum,
    shift_coordinates,
)
from strings4d.niemeier_e6 import E6_CARTAN
from test_power_completions import anomaly
from test_three_family_shift import families, model, shift

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"


def total_shift(s0, s2, s3):
    s = shift(s2, s3)
    s[0, :6] += copy0_shift(s0)
    return s


def run(s0, s2, s3):
    a = shift_coordinates(model(), total_shift(s0, s2, s3))
    assert a is not None and level_matched(model(), a)
    total = net_spectrum(model(), a)
    return families(total)[0], total


def e6_kac_points():
    from itertools import product
    return [s for s in product(range(7), repeat=6)
            if sum(a * b for a, b in zip(MARKS_E6, s, strict=True)) <= 6]


def level_matched_points():
    """All (s0, s2, s3) with 6 x total shift in Gamma^g and level matched (float membership test,
    exact enough: entries are multiples of 1/3 and the check is to 1e-6)."""
    _, b1, g1, _ = model()
    bm = np.array(b1.tolist(), dtype=float)
    proj = bm.T @ np.linalg.inv(bm @ bm.T)
    gm = np.array(g1.tolist(), dtype=float)
    base = np.array(shift((0,) * 6, (0,) * 6).tolist(), dtype=float)[0]
    ci = E6_CARTAN.inv()
    e6 = e6_kac_points()
    ys = [np.array((sp.Matrix([s]) * ci).tolist(), dtype=float)[0] for s in e6]
    out = []
    for s0 in d4_kac_points():
        y0 = np.array(copy0_shift(s0).tolist(), dtype=float)[0]
        for i2, s2 in enumerate(e6):
            for i3, s3 in enumerate(e6):
                v = base.copy()
                v[:6] += y0
                v[12:18] += ys[i2]
                v[18:24] += ys[i3]
                a = v @ proj
                if np.abs(a - np.round(a)).max() > 1e-6:
                    continue
                a = np.round(a)
                if np.abs(a @ bm - v).max() > 1e-6:
                    continue
                if int(round(a @ gm @ a)) % 12 == 0:
                    out.append((s0, s2, s3))
    return out


def test_copy0_lattice_facts():
    """The D4 of copy 0: 130 Kac points; its minuscule fundamental weights are not in E6*
    (half-integral E6 labels) and the central one is in the E6 root lattice, so
    E6* ∩ F^perp = D4 root lattice and no glue class reaches copy 0."""
    assert len(d4_kac_points()) == 130
    labels = [om * E6_CARTAN for om in d4_fundamental_weights()]
    integral = [all(x.is_integer for x in lab) for lab in labels]
    assert integral == [False, True, False, False]
    assert all(2 * x == int(2 * x) for lab in labels for x in lab)
    om = d4_fundamental_weights()[1]
    assert all(x.is_integer for x in om)                 # root coordinates: root lattice


def test_level_matched_census():
    """16172 level-matched points, 389 with y0 = 0 (R099); every one has copies 2 and 3 in the
    E6 root lattice (no glue class); 7 points shift copy 0 only."""
    pts = level_matched_points()
    assert len(pts) == 16172
    assert sum(1 for s0, _, _ in pts if not any(s0)) == 389
    ci = E6_CARTAN.inv()
    assert all(all(v.is_integer for v in sp.Matrix([s]) * ci) for _, s2, s3 in pts
               for s in (s2, s3))
    assert sum(1 for s0, s2, s3 in pts if any(s0) and not any(s2) and not any(s3)) == 7


COPY0_ONLY = {(0, 0, 0, 6): (0, 0), (0, 0, 2, 2): (-3, -3), (0, 0, 6, 0): (0, 0),
              (2, 0, 0, 2): (-3, -3), (2, 0, 2, 0): (-3, -3), (2, 0, 2, 2): (-3, -3),
              (6, 0, 0, 0): (0, 0)}


@pytest.mark.parametrize("s0", [(0, 0, 2, 2), (2, 0, 2, 2), (0, 0, 6, 0)])
def test_copy0_only_points(s0):
    """Copy 0 alone: (0,0,2,2), its triality images (2,0,0,2), (2,0,2,0) and (2,0,2,2) give 3
    net quark doublets for each SU(2); the three order-one-in-D4 shifts (6 on an outer node)
    give none."""
    zero = (0,) * 6
    assert run(s0, zero, zero)[0] == COPY0_ONLY[s0]


def test_mod_three_rule_fails():
    """(s, t) = (-3, -1): s - t is not a multiple of 3 (R099's regularity needs y0 = 0);
    anomaly free up to Green-Schwarz in all 22 charges."""
    fam, total = run((2, 0, 0, 4), (3, 0, 0, 0, 0, 0), (0, 0, 0, 0, 2, 2))
    assert fam == (-3, -1)
    lin, gs = anomaly({q: sp.Rational(n.numerator, n.denominator) for q, n in total.items()},
                      model()[2])
    assert gs == 0 and lin != 0


@pytest.mark.skipif(not SLOW, reason="random sample of 150 copy-0 points, ~40 min")
def test_copy0_sample():
    pts = level_matched_points()
    rest = [p for p in pts if any(p[0]) and (any(p[1]) or any(p[2]))]
    random.seed(20261215)
    got = Counter(run(*p)[0] for p in random.sample(rest, 150))
    assert got == SAMPLE


# (s, t) -> number of points in the 150-point random sample (scratch run of 15 Dec 2026).
SAMPLE = {(-1, -1): 51, (-2, -2): 16, (-2, -1): 16, (-1, -2): 14, (0, 0): 10, (1, 1): 8,
          (-3, -1): 6, (-3, -3): 3, (-1, -3): 3, (0, -1): 3, (-4, -1): 2, (-1, -4): 2,
          (0, -3): 2, (0, -2): 2, (1, 0): 2, (-6, 0): 1, (-5, -1): 1, (-4, -4): 1,
          (-3, -2): 1, (-3, 0): 1, (-2, -7): 1, (-2, 0): 1, (-1, 0): 1, (0, -6): 1,
          (2, 2): 1}
