"""R083. Continues astra's #130 while astra is offline (owner, 2026-12-15).

A complete left side for the shifts 000240 and 000123 of R067/R080: the heterotic
N(E6^4) element-IV model of notes/niemeier-e6-z6ii.md, whose g-fixed copy 1 is the
left E6 of the symmetric example. We check modular invariance and the world-sheet
central charges first, and only then compare its net chiral index with the R067/R080
diagnostic, sector by sector.
"""

from collections import Counter

import numpy as np
import pytest
import sympy as sp

from strings4d.niemeier_e6 import (
    E6_CARTAN,
    GluedModelE6,
    a2_2_plane_in_component,
    element,
    massless_untwisted_roots,
)
from strings4d.z6ii_anomaly import anomaly_forms, twisted_net, untwisted_net
from strings4d.z6ii_chirality import invariant_basis
from test_orbit_index import LATTICE, METRIC, a, b, laurent, norm_two_index, s, t, x, y
from test_orbit_twist import G, invariant_simple_roots, weyl_orbit

# Bourbaki node j of niemeier_e6 -> node of astra's Gram G (chain 0-1-2-3-4, 5 on 2).
NODES = {0: 0, 2: 1, 3: 2, 4: 3, 5: 4, 1: 5}
PERM = sp.zeros(6, 6)
for j, i in NODES.items():
    PERM[j, i] = 1
CHARGES = sp.Matrix([[0, 0, 0, 1, 2, 0], [2, 4, 6, 4, 2, 3]])  # h3, h5 of R080


@pytest.fixture(scope="module")
def completion():
    g = element("IV")
    ku, kw = a2_2_plane_in_component(g, 0)
    m = GluedModelE6(ku, kw, g)
    b1, g1 = invariant_basis(m, 1)
    # The g-fixed lattice is the root lattice of copy 1 (coordinates 6..11).
    assert all(b1[i, j] == 0 for i in range(6) for j in range(30) if not 6 <= j < 12)
    assert abs(b1[:, 6:12].det()) == 1
    return m, b1, g1, massless_untwisted_roots(m)


def coset(b1, rep):
    """Coordinates in invariant_basis of astra's residue rep (root coordinates of G)."""
    h = sp.Matrix([rep])*PERM.T*b1[:, 6:12].inv()
    assert all(v.is_integer for v in h)
    return tuple(int(v) for v in h)


def complete_index(completion, rep, rows):
    """Net chiral index of the completed model per sector (0 = untwisted, k = g^-k),
    antisymmetrised, as labels (pairings with `rows`), plus total net charges."""
    m, b1, g1, roots = completion
    aa = coset(b1, rep)
    tw = twisted_net(m, aa)
    sectors = {0: untwisted_net(m, aa, roots), 1: tw[1], 2: tw[2], 3: tw[3]}
    out, norms, total = {}, {}, Counter()
    for k, src in sectors.items():
        lab = Counter()
        norms[k] = set()
        for q, n in src.items():
            if abs(n) < 1e-9:
                continue
            total[q] += n
            for sign in (1, -1):
                lam = (sp.Matrix([[sign*v for v in q]])*g1.inv()*b1)[0, 6:12]*PERM
                lab[tuple(lam*G*rows.T)] += sign*sp.Rational(round(2*n), 2)
                norms[k].add((lam*G*lam.T)[0])
        out[k] = {key: n for key, n in lab.items() if n}
    return out, norms, anomaly_forms(dict(total), g1)


def diagnostic(rep, rows, sectors):
    full = rows*LATTICE
    out = Counter()
    for p, n in norm_two_index(rep, 1, -6, sectors).items():
        out[tuple(sp.Matrix([p])*METRIC*full.T/12)] += n
    return {key: n for key, n in out.items() if n}


def test_left_completion_is_consistent(completion):
    m, b1, g1, _ = completion
    assert PERM.T*E6_CARTAN*PERM == G
    # Modular invariance: Gamma even and unimodular, g^3 even (order-six lift), spin
    # quantised in every twisted sector, and the shifts level matched (a.G.a = 0 mod 12).
    assert abs(m.gram.det()) == 1 and all(m.gram[i, i] % 2 == 0 for i in range(m.gram.rows))
    assert m.g_cubed_even() and all(m.spin_quantised(k) for k in (1, 2, 3))
    for rep in [(0, 0, 0, 2, 4, 0), (0, 0, 0, 1, 2, 3)]:
        aa = sp.Matrix([coset(b1, rep)])
        assert (aa*g1*aa.T)[0] % 12 == 0
    # World-sheet anomaly in the light cone: Gamma has signature (22, 6), so the left has
    # 22 + 2 = 24 transverse bosons (c = 24) and the right 6 + 2 bosons and 8 fermions
    # (c = 8 + 4 = 12), the bosonic and superstring values.
    eig = np.linalg.eigvalsh(np.array(m.gram.tolist(), dtype=float))
    assert (int((eig > 0).sum()), int((eig < 0).sum())) == (22, 6)
    assert 22+2 == 24 and (6+2)+sp.Rational(8, 2) == 12
    # The cosets (0,0,0,0,2,4) and (0,0,0,1,2,3) of the E6 note sit in the R067 orbits
    # of 000240 and 001230 (the latter a central translate of 000123).
    for opus, astra in [((0, 0, 0, 0, 2, 4), (0, 0, 0, 2, 4, 0)),
                        ((0, 0, 0, 1, 2, 3), (0, 0, 1, 2, 3, 0))]:
        image = tuple(int(v) % 6 for v in (sp.Matrix([opus])*b1)[0, 6:12]*PERM)
        assert astra in weyl_orbit(image, 6)


def test_completed_order_three_index(completion):
    rep = (0, 0, 0, 2, 4, 0)
    simple, _ = invariant_simple_roots(rep)
    rows = sp.Matrix(simple[[0, 5, 1, 2, 3, 4]])
    out, norms, forms = complete_index(completion, rep, rows)
    assert forms["L"] == 0 and forms["T"] == 0      # anomaly free, no U(1)
    # Untwisted: the diagnostic restricted to k = 0 is exactly the completed index.
    untwisted = diagnostic(rep, rows, [0])
    assert {key: -n for key, n in untwisted.items()} == out[0]
    # Twisted massless states have visible p^2 = 2/3 < 2 (hidden momentum takes the
    # rest), so none of the k != 0 norm-two shells of R067 is massless here.
    assert norms == {0: {2}, 1: set(), 2: {sp.Rational(2, 3)}, 3: set()}
    v = sp.symbols('a1 b1 a2 b2 a3 b3')
    tr = [v[0]+v[1]/v[0]+1/v[1], v[2]+v[3]/v[2]+1/v[3], v[4]+v[5]/v[4]+1/v[5]]
    cj = [1/v[0]+v[0]/v[1]+v[1], 1/v[2]+v[2]/v[3]+v[3], 1/v[4]+v[4]/v[5]+v[5]]
    poly = {k: sp.expand(laurent(lab, v)) for k, lab in out.items()}
    # One trifundamental, and nine triplets of each SU(3) in the 1/3 sector.
    assert sp.expand(poly[0]+tr[0]*tr[1]*cj[2]-cj[0]*cj[1]*tr[2]) == 0
    assert sp.expand(poly[2]-9*(tr[0]-cj[0]+tr[1]-cj[1]-tr[2]+cj[2])) == 0
    assert poly[1] == poly[3] == 0
    # The R067 form -3 (T - T*)^3 is not the completed index.
    r067 = -3*(tr[0]-cj[0])*(tr[1]-cj[1])*(tr[2]-cj[2])
    assert sp.expand(sum(poly.values())+r067) != 0 and sp.expand(sum(poly.values())-r067) != 0


def test_completed_order_six_index(completion):
    rep = (0, 0, 0, 1, 2, 3)
    simple, _ = invariant_simple_roots(rep)
    rows = sp.Matrix(simple).col_join(CHARGES)
    out, norms, forms = complete_index(completion, rep, rows)
    # One anomalous U(1), cancelled by the universal Green-Schwarz form.
    assert forms["L"] != 0 and forms["GS"] == 0
    untwisted = diagnostic(rep, rows, [0])
    assert {key: -n for key, n in untwisted.items()} == out[0]
    assert norms == {0: {2}, 1: {sp.Rational(1, 3)}, 2: {sp.Rational(2, 3)}, 3: {1}}
    variables = (s, t, a, b, x, y)
    poly = {k: sp.expand(laurent(lab, variables)) for k, lab in out.items()}
    triplet, conj = a+b/a+1/b, 1/a+a/b+b
    # 1/6 sector: 72 singlets of charge (h3, h5) = (1, -1). 1/2 sector: 8 triplets.
    assert sp.expand(poly[1]+72*(x/y-y/x)) == 0
    assert sp.expand(poly[3]+8*(x/y*triplet-y/x*conj)) == 0
    # 1/3 sector: nine weights with net nine each (and their conjugates).
    assert Counter(out[2].values()) == {9: 9, -9: 9}
    # Forgetting an abelian charge (x = 1 or y = 1) or the A2 charge (b = 1) cancels no
    # sector: the R080 cancellations come from the k != 0 norm-two shells, absent here.
    for k in range(4):
        for sub in ({x: 1}, {y: 1}, {b: 1}):
            assert sp.expand(poly[k].subs(sub)) != 0

