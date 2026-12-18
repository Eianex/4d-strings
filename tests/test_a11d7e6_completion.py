"""R094. Continues astra's #130 while astra is offline (owner, 2026-12-15).

A completion that is not of 6A type on another Niemeier lattice: A11D7E6. The visible E6 is the
E6 component (g = 1 there); the plane F = A2(2) sits in D7; the left twist is a product of Weyl
elements of A11 and D7 with the frame shapes of R090:

  order 3: (3^4 permutation of the 12 A11 coordinates, (123)(456) on D7) -> 1^6 3^6;
  order 2: (2^6 permutation on A11, two sign changes on D7)               -> 1^8 2^8.

The Z6-II rotation theta on the right is the same as in R083-R091. Test of R090's pattern and of
R093's factorisation: where g^k is trivial on the left, the twisted norm-two shell is the R067
diagnostic times the completion tables of R093, whatever the lattice and the hidden twist.
"""

from collections import Counter
from fractions import Fraction

import pytest
import sympy as sp

from strings4d.niemeier_completion import (
    GluedModelNiemeier,
    even_orbit_signs_trivial,
    hidden_fixed_algebra,
    massless_untwisted_roots,
    to_root_coordinates,
    weyl_from_signed_permutation,
)
from strings4d.niemeier_e6 import cyclotomic_profile
from strings4d.z6ii_anomaly import twisted_net, untwisted_net
from strings4d.z6ii_chirality import invariant_basis
from test_hidden_power_gauge import check_factorisation
from test_left_completion import PERM, diagnostic
from test_orbit_twist import G
from test_other_completions import (
    ORDER_SIX,
    chiral_content,
    consistent,
    det_prime,
    doublet_quarks,
    rows_for,
)
from test_power_completions import Shell, anomaly

VISIBLE = 18          # first column of the E6 component
SHAPES = {3: {1: 4, 3: 6}, 2: {1: 6, 2: 8}}   # left frame shapes without the light cone


def build(order):
    if order == 3:
        wa = weyl_from_signed_permutation("A", 11, [1, 2, 0, 4, 5, 3, 7, 8, 6, 10, 11, 9])
        wd = weyl_from_signed_permutation("D", 7, [1, 2, 0, 4, 5, 3, 6])
        u, w = (1, 1, 1, 0, 0, 0, 1), (0, 0, 0, 0, 0, 0, -2)
    else:
        wa = weyl_from_signed_permutation("A", 11, [1, 0, 3, 2, 5, 4, 7, 6, 9, 8, 11, 10])
        wd = weyl_from_signed_permutation("D", 7, list(range(7)), [-1, -1, 1, 1, 1, 1, 1])
        u, w = (0, 0, 1, 1, 1, 1, 0), (0, 0, -2, 0, 0, 0, 0)
    ku, kw = sp.zeros(1, 24), sp.zeros(1, 24)
    ku[0, 11:18] = to_root_coordinates("D", 7, u)
    kw[0, 11:18] = to_root_coordinates("D", 7, w)
    return GluedModelNiemeier("A11D7E6", ku, kw, sp.diag(wa, wd, sp.eye(6)))


def spectrum(m, order, rep):
    """As test_power_completions.completed, with the visible E6 in columns 18..23."""
    b1, g1 = invariant_basis(m, 1)
    target = sp.zeros(1, 30)
    target[0, VISIBLE:VISIBLE+6] = sp.Matrix([rep])*PERM.T
    a = target*m.form*b1.T*g1.inv()
    assert a*b1 == target and all(v.is_integer for v in a)
    a = tuple(int(v) for v in a)
    assert (sp.Matrix([a])*g1*sp.Matrix([a]).T)[0] % 12 == 0

    def left(_, shift):
        return Shell(g1, {tuple([0]*g1.rows): 1}, [Fraction(int(t), 6) for t in shift],
                     SHAPES[order], charge_matrix=g1)

    tw = twisted_net(m, a, left)
    sectors = {0: untwisted_net(m, a, massless_untwisted_roots(m)), 1: tw[1], 2: tw[2],
               3: tw[3]}
    rows, gi = rows_for(rep), g1.inv()
    out, two, norms, total = {}, {}, {}, Counter()
    for k, src in sectors.items():
        lab, lab2, norms[k] = Counter(), Counter(), set()
        for q, n in src.items():
            if abs(n) < 1e-9:
                continue
            n = sp.Rational(round(2*n), 2)
            total[q] += n
            for sign in (1, -1):
                lam = (sp.Matrix([[sign*v for v in q]])*gi*b1)[0, VISIBLE:VISIBLE+6]*PERM
                key, norm = tuple(lam*G*rows.T), (lam*G*lam.T)[0]
                lab[key] += sign*n
                norms[k].add(norm)
                if norm == 2:
                    lab2[key] += sign*n
        out[k] = {key: n for key, n in lab.items() if n}
        two[k] = {key: n for key, n in lab2.items() if n}
    return out, two, norms, total, g1


@pytest.fixture(scope="module")
def models():
    return {order: build(order) for order in (3, 2)}


def test_a11d7e6_completions_are_consistent(models):
    """Gamma even unimodular of signature (22, 6), g^3 even, spins quantised, standard lift
    without orbit signs, NSV degeneracies 9, 9, 4 (order 3) and 16, 1, 64 (order 2). Hidden
    algebra dimensions (fixed Cartan + root orbits): A11 3 + 44 = 47 = SU(4)^3 x U(1)^2 and
    5 + 66 = 71 = SU(6)^2 x U(1); D7 n F^perp (= A2 + A3) 1 + 6 = 7 and 3 + 12 = 15."""
    expect = {3: ({1: 12, 3: 6}, 10, [8748, 6561, 16], [972, 729, 4], {0: (3, 44), 1: (1, 6)}),
              2: ({1: 16, 2: 8}, 14, [3072, 9, 4096], [192, 9, 64], {0: (5, 66), 1: (3, 12)})}
    for order, (shape, rank, dets, discs, hidden) in expect.items():
        m = models[order]
        assert cyclotomic_profile(m.element) == shape
        assert consistent(m) and even_orbit_signs_trivial(m)
        assert invariant_basis(m, 1)[0].rows == rank
        assert [det_prime(m, k) for k in (1, 2, 3)] == dets
        assert [abs(m.invariant_lattice(k).det()) for k in (1, 2, 3)] == discs
        assert all(sp.sqrt(sp.Integer(d)/c).is_integer for d, c in zip(dets, discs, strict=True))
        got = hidden_fixed_algebra(m)
        assert {c: got[c] for c in (0, 1)} == hidden
        assert sum(got[2]) == 78                       # the visible E6, before the shift


def check(models, order):
    out, two, norms, total, g1 = spectrum(models[order], order, ORDER_SIX)
    rows = rows_for(ORDER_SIX)
    assert {key: -n for key, n in diagnostic(ORDER_SIX, rows, [0]).items()} == out[0]
    trivial = 3 if order == 3 else 2
    for k in (1, 2, 3):
        assert bool(two[k]) == (k == trivial)          # norm two only where g^k = 1 on L
        if k != trivial:
            assert max(norms[k] | {0}) < 2
    diag = diagnostic(ORDER_SIX, rows, sorted({trivial, 6-trivial}))
    ratios = Counter(two[trivial].get(key, 0)/n for key, n in diag.items())
    check_factorisation({trivial: two[trivial]}, ORDER_SIX)
    lin, gs = anomaly(total, g1)
    assert gs == 0 and lin != 0                       # one anomalous U(1), Green-Schwarz
    content = chiral_content(out)
    cubic = sum(n*ds*dt*(1 if a2 == "3" else -1)
                for (a2, ds, dt, _, _), n in content.items() if a2 != "1")
    assert cubic == 0
    return ratios, (doublet_quarks(content, "s"), doublet_quarks(content, "t"))


def test_order_three_twist(models):
    """1/2 sector: exactly one half of the R067 diagnostic on all its 24 labels (as IV^2);
    net quark doublets 0 for both SU(2)'s."""
    ratios, fam = check(models, 3)
    assert ratios == {sp.Rational(1, 2): 24}
    assert fam == (0, 0)


def test_order_two_twist(models):
    """1/3 sector: the diagnostic on 54 of its 162 labels and nothing on the others (as IV^3);
    net quark doublets 8 under SU(2)_s and 2 under SU(2)_t (R088 sign: -1 per family)."""
    ratios, fam = check(models, 2)
    assert ratios == {1: 54, 0: 108}
    assert fam == (-8, -2)
