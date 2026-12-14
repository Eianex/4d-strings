"""Tests for notes/niemeier-e6-z6ii.md (src/strings4d/niemeier_e6.py)."""

from collections import defaultdict

import pytest
import sympy as sp

from strings4d.niemeier_e6 import (
    ELEMENTS,
    LEFT_FORM,
    WEYL_CLASSES,
    GluedModelE6,
    a2_2_plane_in_component,
    cyclotomic_profile,
    element,
    even_orbit_signs_trivial,
    massless_untwisted_roots,
    niemeier_e6_basis,
    weyl_class,
)


def test_niemeier_e6_is_even_unimodular():
    b = niemeier_e6_basis()
    gram = b * LEFT_FORM * b.T
    assert gram.det() == 1
    assert all(gram[i, i] % 2 == 0 for i in range(24))
    assert all(x.is_integer for x in gram)


def test_weyl_classes_and_frame_shape():
    for name, (_, _, profile) in WEYL_CLASSES.items():
        assert cyclotomic_profile(weyl_class(name)) == profile
    b = niemeier_e6_basis()
    gram = b * LEFT_FORM * b.T
    for name in ELEMENTS:
        g = element(name)
        assert all(x.is_integer for x in b * g * LEFT_FORM * b.T * gram.inv())
        assert g * LEFT_FORM * g.T == LEFT_FORM
        # prod_{d = 1, 2, 3, 6} (x^d - 1)^2 = Phi1^8 Phi2^4 Phi3^4 Phi6^2: the frame shape of 6A
        assert cyclotomic_profile(g) == {1: 8, 2: 4, 3: 4, 6: 2}


@pytest.fixture(scope="module")
def model_iv():
    g = element("IV")
    ku, kw = a2_2_plane_in_component(g, 0)
    return GluedModelE6(ku, kw, g)


def test_model_iv_is_consistent(model_iv):
    """Element IV = (D4, 1, A5xA1, 3A2): the spacetime plane is E6 ∩ D4^perp = A2(2) in copy 0,
    so copy 1 is a whole g-fixed E6. Gamma is even unimodular, g^3 even, spin quantised in every
    sector, NSV degeneracies D_k^2 = 5184, 81, 1024, and the even-length root orbits need no
    extra lift sign."""
    from strings4d.leech_plane import nsv_degeneracy

    m = model_iv
    assert m.gram.det() == 1 or abs(m.gram.det()) == 1
    assert m.g_cubed_even() and all(m.spin_quantised(k) for k in (1, 2, 3))
    assert [nsv_degeneracy(m, k) for k in (1, 2, 3)] == [5184, 81, 1024]
    assert even_orbit_signs_trivial(m)
    roots = massless_untwisted_roots(m)
    assert sum(1 for _, d in roots if d == 1) == 72


def test_trinification_coset_is_chiral_and_anomaly_free(model_iv):
    """Order-3 shift (0,0,0,0,2,4): unbroken roots 3 x A2 (SU(3)^3, rank 6 = rank of I, no
    U(1)). Net chiral spectrum: untwisted, one trifundamental (27 weights, net 1 each, from
    the E6 roots broken by the shift); 1/3 sector, 9 weights with net 9 each (9 copies of one
    triplet of each SU(3)); nothing net in the 1/6 and 1/2 sectors. Each SU(3) sees 9 triplets
    and 9 antitriplets (cubic anomalies cancel); L = T = 0."""
    from strings4d.z6ii_anomaly import anomaly_forms, twisted_net, untwisted_net
    from strings4d.z6ii_chirality import invariant_basis

    m = model_iv
    a = (0, 0, 0, 0, 2, 4)
    b1, g1 = invariant_basis(m, 1)
    h = sp.Matrix([a]) * b1 / 6
    roots = massless_untwisted_roots(m)
    fixed = [sp.Matrix([list(r) + [0] * 6]) for r, d in roots if d == 1]
    unbroken = [v for v in fixed if (h * m.form * v.T)[0].is_integer]
    assert len(unbroken) == 18
    tw = twisted_net(m, a)
    un = untwisted_net(m, a, roots)

    def positive(src):
        odd = {q: src.get(q, 0) - src.get(tuple(-x for x in q), 0)
               for q in set(src) | {tuple(-x for x in k) for k in src}}
        return sorted(round(n, 6) for n in odd.values() if n > 1e-9)

    assert positive(un) == [1.0] * 27
    assert positive(tw[1]) == []
    assert positive(tw[2]) == [9.0] * 9
    assert positive(tw[3]) == []
    tot = defaultdict(float)
    for src in (un, tw[1], tw[2], tw[3]):
        for q, n in src.items():
            tot[q] += n
    f = anomaly_forms(dict(tot), g1)
    assert f["L"] == 0 and f["T"] == 0
    # split the 18 roots into the three A2's; simple roots (a, b) with a.b = -1
    factors = []
    for v in unbroken:
        hit = [c for c in factors if any((v * m.form * u.T)[0] != 0 for u in c)]
        factors = [c for c in factors if c not in hit] + [[v] + [u for c in hit for u in c]]
    assert sorted(len(c) for c in factors) == [6, 6, 6]
    simple = []
    for c in factors:
        b = next(u for u in c if (c[0] * m.form * u.T)[0] == -1)
        simple.append((c[0], b))
    # SU(3)^3 anomaly of each factor: (#triplet weights - #antitriplet weights), net-weighted
    g1i = g1.inv()
    odd = {q: tot.get(q, 0) - tot.get(tuple(-x for x in q), 0)
           for q in set(tot) | {tuple(-x for x in k) for k in tot}}
    for a_, b_ in simple:
        anomaly, charged = 0, 0
        for q, n in odd.items():
            if n < 1e-9:
                continue
            p = sp.Matrix([list(q)]) * g1i * b1
            d1, d2 = (p * m.form * a_.T)[0], (p * m.form * b_.T)[0]
            t = (d1 - d2) % 3
            if (d1, d2) != (0, 0):
                charged += n
                anomaly += n if t == 1 else -n if t == 2 else 0
        assert (round(charged, 6), round(anomaly, 6)) == (54, 0)   # 9 + 9 (anti)triplet multiplets


def test_untwisted_chirality_needs_g_fixed_broken_roots():
    """With the Z6-II right twist v = (0, 1/6, 1/3, -1/2), an untwisted root orbit of length d
    with shift phase phi = h.alpha keeps one state per R ground state r with
    d (r.v - phi) in Z. Its net helicity vanishes for d = 2, 3, 6 and every phi in Z/6, and for
    d = 1 it is nonzero exactly when phi = ±1/6, ±1/3 mod 1."""
    from fractions import Fraction as Fr

    from strings4d.z6ii_anomaly import HALF, r_states_untwisted
    from strings4d.z6ii_chirality import TWIST_V

    v = [Fr(int(t.p), int(t.q)) for t in TWIST_V]

    def net(d, phi):
        n = 0
        for r in r_states_untwisted():
            rv = sum(x * y for x, y in zip(r, v, strict=True))
            if (d * (rv - phi)).denominator == 1:
                n += 1 if r[0] == HALF else -1
        return n

    for d in (2, 3, 6):
        assert all(net(d, Fr(k, 6)) == 0 for k in range(6))
    assert {k: net(1, Fr(k, 6)) for k in range(6)} == {0: 0, 1: 1, 2: 1, 3: 0, 4: -1, 5: -1}


def test_order_six_coset_left_right_group_with_chiral_colour(model_iv):
    """Order-6 shift (0,0,0,1,2,3): unbroken roots A1 + A1 + A2 (SU(2) x SU(2) x SU(3), plus
    U(1)^2). Net chiral matter is charged under the SU(3): 13 triplet and 13 antitriplet
    multiplets (weights counted with net multiplicity: 39 each), an even number of doublets of
    each SU(2), and one anomalous U(1) of exact universal Green-Schwarz form (L != 0,
    T = L |x|^2 / 4)."""
    from strings4d.z6ii_anomaly import anomaly_forms, twisted_net, untwisted_net
    from strings4d.z6ii_chirality import invariant_basis

    m = model_iv
    a = (0, 0, 0, 1, 2, 3)
    b1, g1 = invariant_basis(m, 1)
    g1i = g1.inv()
    h = sp.Matrix([a]) * b1 / 6
    roots = massless_untwisted_roots(m)
    fixed = [sp.Matrix([list(r) + [0] * 6]) for r, d in roots if d == 1]
    unbroken = [v for v in fixed if (h * m.form * v.T)[0].is_integer]
    factors = []
    for v in unbroken:
        hit = [c for c in factors if any((v * m.form * u.T)[0] != 0 for u in c)]
        factors = [c for c in factors if c not in hit] + [[v] + [u for c in hit for u in c]]
    factors.sort(key=len)
    assert [len(c) for c in factors] == [2, 2, 6]
    tw = twisted_net(m, a)
    un = untwisted_net(m, a, roots)
    tot = defaultdict(float)
    for src in (un, tw[1], tw[2], tw[3]):
        for q, n in src.items():
            tot[q] += n
    f = anomaly_forms(dict(tot), g1)
    assert f["L"] != 0 and f["GS"] == 0
    odd = {q: tot.get(q, 0) - tot.get(tuple(-x for x in q), 0)
           for q in set(tot) | {tuple(-x for x in k) for k in tot}}
    a3 = factors[2][0]
    b3 = next(u for u in factors[2] if (a3 * m.form * u.T)[0] == -1)
    trip = anti = 0.0
    doublets = [0.0, 0.0]
    for q, n in odd.items():
        if n < 1e-9:
            continue
        p = sp.Matrix([list(q)]) * g1i * b1
        d1, d2 = (p * m.form * a3.T)[0], (p * m.form * b3.T)[0]
        t = (d1 - d2) % 3
        trip += n if t == 1 else 0
        anti += n if t == 2 else 0
        for i in (0, 1):
            if (p * m.form * factors[i][0].T)[0] % 2:
                doublets[i] += n
    assert {round(trip, 6), round(anti, 6)} == {39.0}
    assert all(round(x, 6) % 4 == 0 for x in doublets)   # 2 weights per doublet, even number
