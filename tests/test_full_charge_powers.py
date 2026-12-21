"""R097. Continues astra's #130 while astra is offline (owner, 2026-12-15).

The full 22-charge anomaly check of the non-6A completions IV^2 and IV^3 (R090 used only the
rank-10/14 charges of Gamma^g). R092 showed that the standard lift of IV^p is the left shift pW
(W of notes/niemeier-e6-z6ii.md S1), so the completion with left twist IV^p and visible shift h
is the left-untwisted asymmetric orbifold with total left shift pW + h. In that picture the left
action is trivial, Gamma^g has rank 22 and every state carries all its charges: visible (copy 1)
and hidden (copies 0, 2, 3). p = 1 (element IV, test_niemeier_e6_shift) is included as a check.

Cross-checks: the visible families agree with the twisted picture (R088: 1, R090: 0 and 2) and
the copy-3 E6 of IV^3 carries net 27 - 27b = -4 (R092).
"""

from collections import Counter
from functools import cache

import numpy as np
import pytest
import sympy as sp

from strings4d.hidden_shift_scan import fast_left
from strings4d.niemeier_e6 import OMEGA1
from strings4d.niemeier_e6_shift import (
    equivalent_shifts,
    unbroken_factors,
    untwisted_roots,
)
from strings4d.z6ii_anomaly import twisted_net, untwisted_net
from test_left_completion import PERM
from test_left_untwisted_spectrum import weyl_orbit_e6
from test_orbit_twist import G
from test_other_completions import (
    ORDER_SIX,
    ORDER_THREE,
    chiral_content,
    doublet_quarks,
    glued,
    rows_for,
)
from test_power_completions import anomaly


@cache
def model():
    return glued(None)


def total_shift(p, rep):
    """6 x (pW + h) in the 30 coordinates of the glued model (right part zero)."""
    (w,) = equivalent_shifts()
    s = sp.Matrix([[6*p*sp.Rational(x.numerator, x.denominator) for x in w]+[0]*6])
    s[0, 6:12] = sp.Matrix([rep])*PERM.T
    return s


@cache
def spectrum(p, rep):
    """Shift coordinates a, gauge factors per copy, net helicity per 22-dim charge (all sectors),
    and the visible labels."""
    m, b1, g1, _ = model()
    s = total_shift(p, rep)
    sol = s*b1.T*(b1*b1.T).inv()
    assert all(x.is_integer for x in sol) and (sol*b1-s).is_zero_matrix
    a = tuple(int(x) for x in sol)
    assert (sp.Matrix([a])*g1*sp.Matrix([a]).T)[0] % 12 == 0          # level matched
    factors = Counter((c, len(r)) for c, r in unbroken_factors(m, s/6))
    tw = twisted_net(m, a, left=fast_left)
    sectors = {0: untwisted_net(m, a, untwisted_roots(m)), 1: tw[1], 2: tw[2], 3: tw[3]}
    total = Counter()
    for src in sectors.values():
        for q, n in src.items():
            if abs(n) < 1e-9:
                continue
            assert abs(2*n-round(2*n)) < 1e-6
            total[q] += sp.Rational(round(2*n), 2)
    return a, factors, {q: n for q, n in total.items() if n}


def visible_families(total):
    _, b1, g1, _ = model()
    gi, rows = g1.inv(), rows_for(ORDER_SIX)
    lab = Counter()
    for q, n in total.items():
        for sign in (1, -1):
            lam = (sp.Matrix([[sign*v for v in q]])*gi*b1)[0, 6:12]*PERM
            lab[tuple(lam*G*rows.T)] += sign*n
    content = chiral_content({0: {k: v for k, v in lab.items() if v}})
    return doublet_quarks(content, "s"), doublet_quarks(content, "t")


def anomalous_direction(total):
    """Copies (0..3) on which the anomalous U(1) generator sum_n n q (left coordinates) lives."""
    _, b1, g1, _ = model()
    v = sum((n*sp.Matrix([q]) for q, n in total.items()), sp.zeros(1, 22))*g1.inv()*b1
    return {c for c in range(4) if any(v[0, 6*c:6*c+6])}


# (anomalous U(1)?, its copies) per (p, coset) and the hidden gauge factors (copy, roots).
EXPECTED = {
    (1, ORDER_THREE): (True, {0}),
    (1, ORDER_SIX): (True, {0, 1}),
    (2, ORDER_THREE): (False, set()),
    (2, ORDER_SIX): (False, set()),
    (3, ORDER_THREE): (False, set()),
    (3, ORDER_SIX): (True, {1}),
}
HIDDEN = {1: {(2, 2): 4, (3, 6): 3},
          2: {(0, 2): 3, (2, 24): 1, (3, 6): 3},
          3: {(0, 2): 4, (2, 2): 1, (2, 30): 1, (3, 72): 1}}


@pytest.mark.parametrize("p,rep", sorted(EXPECTED))
def test_all_22_charges(p, rep):
    """T(x) = L(x)|x|^2/4 identically in all 22 charges (every non-abelian, mixed and abelian
    anomaly cancels up to one universal Green-Schwarz U(1)); IV^2 has no anomalous U(1) and IV^3
    one only for 000123, purely visible (copy 1); IV has one for both cosets (000240: purely in
    copy 0, as notes/niemeier-e6-z6ii.md S5; 000123: copies 0 and 1). Hidden gauge factors as
    R092."""
    _, factors, total = spectrum(p, rep)
    assert {k: v for k, v in factors.items() if k[0] != 1} == HIDDEN[p]
    lin, gs = anomaly(total, model()[2])
    assert gs == 0
    anomalous, copies = EXPECTED[p, rep]
    assert (lin != 0) == anomalous
    if anomalous:
        assert anomalous_direction(total) == copies


@pytest.mark.parametrize("p,fam", [(1, (-1, -1)), (2, (0, 0)), (3, (-2, -2))])
def test_visible_families_agree_with_the_twisted_picture(p, fam):
    """Projected on copy 1 the shift picture gives the families of the twisted picture: IV 1
    (R088), IV^2 0 and IV^3 2 (R090), with the R088 sign (-1 per family)."""
    assert visible_families(spectrum(p, ORDER_SIX)[2]) == fam


def test_iv3_hidden_e6_chirality():
    """The unbroken copy-3 E6 of IV^3 with 000123: net 27 - 27b = -4 (R092), now with its full
    charges; for IV^3 with 000240 it is vector-like."""
    _, b1, g1, _ = model()
    gi = g1.inv()
    w27 = weyl_orbit_e6(list(OMEGA1))
    nets = {}
    for rep in (ORDER_THREE, ORDER_SIX):
        net = 0
        for q, n in spectrum(3, rep)[2].items():
            lam = tuple((sp.Matrix([q])*gi*b1)[0, 18:24])
            if lam in w27:
                net += n
            elif tuple(-v for v in lam) in w27:
                net -= n
        nets[rep] = net/27
    assert nets == {ORDER_THREE: 0, ORDER_SIX: -4}
    assert np.isclose(float(nets[ORDER_SIX]), -4)
