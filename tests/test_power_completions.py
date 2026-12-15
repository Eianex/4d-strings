"""R090. Continues astra's #130 while astra is offline (owner, 2026-12-15).

R085 tested completions whose left twist has frame shape 6A (elements IV and V of N(E6^4))
and the left-untwisted one. Here the left twist is NOT 6A: g_L = IV^2 (frame shape 1^6 3^6,
order three) and g_L = IV^3 (1^8 2^8, order two), with the same plane F, the same visible E6
(copy 1, fixed) and the same Z6-II rotation theta on the right. The total twist still has
order six. In the sectors where g^k is trivial on the left (k = 3 for IV^2, k = 2 for IV^3)
the R085 frame-shape bound allows massless visible norm-two states, so these models test the
R083/R085 reading ("the twisted part of the R067/R080 diagnostic is not matter") in the
regime where the 6A mechanism does not apply.
"""

from collections import Counter
from fractions import Fraction

import pytest
import sympy as sp

from strings4d.niemeier_e6 import (
    GluedModelE6,
    a2_2_plane_in_component,
    cyclotomic_profile,
    element,
    massless_untwisted_roots,
)
from strings4d.z6ii_anomaly import twisted_net, untwisted_net
from strings4d.z6ii_chirality import invariant_basis
from strings4d.z6ii_g3 import Factor
from test_left_completion import PERM, diagnostic
from test_orbit_twist import G
from test_other_completions import (
    ORDER_SIX,
    ORDER_THREE,
    chiral_content,
    consistent,
    det_prime,
    doublet_quarks,
    rows_for,
)

# Left frame shapes with the two light-cone spacetime bosons removed (cf. z6ii_g3.left_factor).
SHAPES = {1: {2: 2, 3: 2, 6: 2}, 2: {1: 4, 3: 6}, 3: {1: 6, 2: 8}}


class Shell(Factor):
    """A massless left state has p^2/2 = -E_L - N <= 1: enumerate p^2 <= 2 only."""

    def _vectors(self, xs, bound):
        return super()._vectors(xs, min(bound, 2.0001))


def power_model(p):
    iv = element("IV")
    ku, kw = a2_2_plane_in_component(iv, 0)
    m = GluedModelE6(ku, kw, iv**p)
    b1, g1 = invariant_basis(m, 1)
    return m, b1, g1, massless_untwisted_roots(m)


def completed(model, p, rep):
    """Sector indices {k: labels}, the norm-two part of each sector, and the total net
    charges q (pairings with the basis of Gamma^g)."""
    m, b1, g1, roots = model
    target = sp.zeros(1, 30)
    target[0, 6:12] = sp.Matrix([rep])*PERM.T
    a = target*m.form*b1.T*g1.inv()
    assert a*b1 == target and all(v.is_integer for v in a)
    a = tuple(int(v) for v in a)
    assert (sp.Matrix([a])*g1*sp.Matrix([a]).T)[0] % 12 == 0      # level matched

    def left(_, shift):
        return Shell(g1, {tuple([0]*g1.rows): 1}, [Fraction(int(t), 6) for t in shift],
                     SHAPES[p], charge_matrix=g1)

    tw = twisted_net(m, a, left)
    sectors = {0: untwisted_net(m, a, roots), 1: tw[1], 2: tw[2], 3: tw[3]}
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
                lam = (sp.Matrix([[sign*v for v in q]])*gi*b1)[0, 6:12]*PERM
                key, norm = tuple(lam*G*rows.T), (lam*G*lam.T)[0]
                lab[key] += sign*n
                norms[k].add(norm)
                if norm == 2:
                    lab2[key] += sign*n
        out[k] = {key: n for key, n in lab.items() if n}
        two[k] = {key: n for key, n in lab2.items() if n}
    return out, two, norms, total


def anomaly(total, g1):
    """Linear form L and Green-Schwarz remainder T - L |x|^2/4 in all rank(Gamma^g) charges."""
    x = sp.Matrix(sp.symbols(f"x0:{g1.rows}"))
    t = lin = sp.Integer(0)
    for q, n in total.items():
        qx = (sp.Matrix([q])*x)[0]
        t += n*qx**3
        lin += n*qx
    return sp.expand(lin), sp.expand(t-lin*(x.T*g1*x)[0]/4)


@pytest.fixture(scope="module")
def runs():
    out = {}
    for p in (2, 3):
        model = power_model(p)
        out[p] = (model, {rep: completed(model, p, rep) for rep in (ORDER_THREE, ORDER_SIX)})
    return out


def test_non_6a_completions_are_consistent(runs):
    assert cyclotomic_profile(element("IV")**2) == {1: 12, 3: 6}      # frame shape 1^6 3^6
    assert cyclotomic_profile(element("IV")**3) == {1: 16, 2: 8}      # frame shape 1^8 2^8
    for p, rank, dets, discs in ((2, 10, [8748, 6561, 16], [108, 81, 4]),
                                 (3, 14, [3072, 9, 4096], [12, 9, 4])):
        m, b1, _, _ = runs[p][0]
        assert consistent(m) and b1.rows == rank
        assert [det_prime(m, k) for k in (1, 2, 3)] == dets
        assert [abs(m.invariant_lattice(k).det()) for k in (1, 2, 3)] == discs
        # NSV degeneracies D_k^2 = det'(1 - g^k)/|disc|: 81, 81, 4 and 256, 1, 1024.
        assert all(sp.sqrt(sp.Integer(d)//c).is_integer for d, c in zip(dets, discs, strict=True))


def test_twisted_norm_two_states_are_not_the_diagnostic(runs):
    """Massless visible norm-two twisted states appear exactly where g^k is trivial on the
    left (k = 3 for IV^2, k = 2 for IV^3), as the R085 bound says; the untwisted part is the
    k = 0 diagnostic, but no twisted sector (nor its norm-two part) is the R067 one."""
    expected = {
        (2, ORDER_THREE): {0: {2}, 1: {Fraction(2, 3)}, 2: {Fraction(2, 3)}, 3: {2}},
        (2, ORDER_SIX): {0: {2}, 1: {Fraction(1, 3), Fraction(2, 3)}, 2: {Fraction(2, 3)},
                         3: {1, 2}},
        (3, ORDER_THREE): {0: {2}, 1: {Fraction(2, 3)}, 2: {2, Fraction(2, 3)}, 3: set()},
        (3, ORDER_SIX): {0: {2}, 1: {1, Fraction(2, 3)}, 2: {2, Fraction(2, 3)}, 3: {1}},
    }
    for p in (2, 3):
        for rep in (ORDER_THREE, ORDER_SIX):
            out, two, norms, _ = runs[p][1][rep]
            assert norms == {k: {sp.Rational(v) for v in s} for k, s in expected[p, rep].items()}
            rows = rows_for(rep)
            assert {key: -n for key, n in diagnostic(rep, rows, [0]).items()} == out[0]
            for k in (1, 2, 3):
                diag = diagnostic(rep, rows, sorted({k, 6-k}))
                for sign in (1, -1):
                    assert out[k] != {key: sign*n for key, n in diag.items()}
                    assert two[k] != {key: sign*n for key, n in diag.items()}
                # The norm-two part lives only where g^k is trivial on the left ...
                left_trivial = (p == 2 and k == 3) or (p == 3 and k == 2)
                assert bool(two[k]) == left_trivial
                if not two[k]:
                    continue
                assert set(two[k]) <= set(diag)
                ratios = Counter(two[k].get(key, 0)/n for key, n in diag.items())
                if p == 2:
                    # ... and there it IS the R067 diagnostic, up to a factor one half
                    # (IV^2, the 1/2 sector, both shifts): the R083 reading fails here.
                    assert ratios == {sp.Rational(1, 2): len(diag)}
                else:
                    # IV^3, the 1/3 sector: the diagnostic with its own multiplicity on
                    # 54 of its 162 labels, and nothing on the other 108.
                    assert ratios == {1: 54, 0: 108}


def test_anomalies_and_families(runs):
    """All charges of Gamma^g: anomaly free up to the universal Green-Schwarz form. Net quark
    doublets of 000123 depend on the hidden twist: IV (R088) 1, IV^2 0, IV^3 2 (helicity sign
    as in R088: -1 per family)."""
    families = {}
    for p in (2, 3):
        g1 = runs[p][0][2]
        for rep in (ORDER_THREE, ORDER_SIX):
            out, _, _, total = runs[p][1][rep]
            lin, gs = anomaly(total, g1)
            assert gs == 0
            assert (lin == 0) == (rep == ORDER_THREE or p == 2)
        content = chiral_content(runs[p][1][ORDER_SIX][0])
        cubic = sum(n*ds*dt*(1 if a2 == "3" else -1)
                    for (a2, ds, dt, _, _), n in content.items() if a2 != "1")
        assert cubic == 0
        families[p] = (doublet_quarks(content, "s"), doublet_quarks(content, "t"))
    assert families == {2: (0, 0), 3: (-2, -2)}
