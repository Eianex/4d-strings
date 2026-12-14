"""Tests for notes/niemeier-a2-z6ii.md (src/strings4d/niemeier_a2.py)."""

from collections import Counter

import pytest
import sympy as sp

from strings4d.niemeier_a2 import (
    LEFT_FORM,
    PERM_6B,
    SIGNS_6B,
    GluedModelA2,
    a2_2_planes_a2,
    component_cycles,
    element_6b,
    is_code_automorphism,
    niemeier_a2_basis,
    ternary_golay_words,
)


def test_ternary_golay_code():
    words = ternary_golay_words()
    assert len(words) == 729
    assert min(sum(1 for x in w if x) for w in words if any(w)) == 6


def test_element_6b_has_frame_shape_of_6a():
    """Monomial code automorphism, cycle type 1.2.3.6, cycle sign products +1; on the lattice:
    order 6, char. poly (x^d - 1)^2 over d = 1, 2, 3, 6 (frame shape 1^2 2^2 3^2 6^2)."""
    assert is_code_automorphism(PERM_6B, SIGNS_6B)
    cyc = component_cycles()
    assert sorted(len(c) for c in cyc) == [1, 2, 3, 6]
    for c in cyc:
        assert sp.prod([1 if SIGNS_6B[i] == 1 else -1 for i in c]) == 1
    b = niemeier_a2_basis()
    gram = b * LEFT_FORM * b.T
    assert gram.det() == 1 and all(gram[i, i] % 2 == 0 for i in range(24))
    g = element_6b()
    assert all(x.is_integer for x in b * g * LEFT_FORM * b.T * gram.inv())
    x = sp.symbols("x")
    target = sp.prod([(x**d - 1) ** 2 for d in (1, 2, 3, 6)])
    assert sp.expand((x * sp.eye(24) - g).det() - target) == 0


@pytest.fixture(scope="module")
def planes():
    return a2_2_planes_a2()


def test_plane_classes(planes):
    """A2(2) planes in the rank-8 fixed lattice: 12 leave the 1-, 3- and 6-cycles (SU(3)^3),
    756 leave only the 6-cycle."""
    assert {k: len(v) for k, v in planes.items()} == {(1, 3, 6): 12, (6,): 756}


def test_su3_cubed_model_is_consistent_and_g_sector_vector_like(planes):
    """The (1, 3, 6) plane: Gamma even unimodular, g of order 6 (g^3 even), spin quantised,
    NSV D_k^2 = 16, 1, 64. Ten level-matched shift cosets; every g sector is ± paired."""
    from strings4d.leech_plane import nsv_degeneracy
    from strings4d.z6ii_chirality import g_sector_charges, shift_cosets

    m = GluedModelA2(*planes[(1, 3, 6)][0])
    assert m.gram.det() == -1 or m.gram.det() == 1
    assert all(m.gram[i, i] % 2 == 0 for i in range(28))
    assert all(all(x.is_integer for x in m.action_in_basis(k)) for k in range(1, 6))
    assert m.g_cubed_even() and all(m.spin_quantised(k) for k in (1, 2, 3))
    assert [nsv_degeneracy(m, k) for k in (1, 2, 3)] == [16, 1, 64]
    cos = shift_cosets(m)
    assert len(cos) == 10
    for a in cos.values():
        ch = Counter(tuple(q) for q in g_sector_charges(m, a))
        assert ch == Counter({tuple(-x for x in q): n for q, n in ch.items()})


def test_level_matched_shifts_are_two_torsion(planes):
    """Every level-matched shift of the SU(3)^3 model has 2h in I*, so I* + h = I* - h and the
    g sector is vector-like. (In the N(A1^24) model the 24 chiral cosets are exactly the shifts
    of order 3 or 6 mod I*.)"""
    from strings4d.z6ii_chirality import invariant_basis, shift_cosets

    m = GluedModelA2(*planes[(1, 3, 6)][0])
    _, g1 = invariant_basis(m, 1)
    for a in shift_cosets(m).values():
        assert all((2 * x).is_integer for x in sp.Matrix([a]) * g1 / 6)


def test_coxeter_twisted_element_gives_order_three_chiral_shifts():
    """The 1^4 2^4 element with Coxeter twists also has frame shape 1^2 2^2 3^2 6^2. For the
    first A2(2) plane of the (2, 2) class (168 planes in all): consistent model,
    D_k^2 = 9, 9, 4, and the eight level-matched shifts of order 3 mod I* all give a chiral
    g sector of 27 states."""
    from strings4d.leech_plane import nsv_degeneracy
    from strings4d.niemeier_a2 import element_matrix
    from strings4d.z6ii_chirality import g_sector_charges, invariant_basis, shift_cosets

    g = element_matrix("1422")
    b = niemeier_a2_basis()
    gram = b * LEFT_FORM * b.T
    assert all(x.is_integer for x in b * g * LEFT_FORM * b.T * gram.inv())
    x = sp.symbols("x")
    target = sp.prod([(x**d - 1) ** 2 for d in (1, 2, 3, 6)])
    assert sp.expand((x * sp.eye(24) - g).det() - target) == 0
    planes = a2_2_planes_a2("1422")
    assert sum(len(v) for v in planes.values()) == 168
    assert {k: len(v) for k, v in planes.items()} == {(1, 1, 2): 24, (2, 2): 144}
    ku, kw = planes[(2, 2)][0]
    m = GluedModelA2(ku, kw, "1422")
    assert m.g_cubed_even() and all(m.spin_quantised(k) for k in (1, 2, 3))
    assert [nsv_degeneracy(m, k) for k in (1, 2, 3)] == [9, 9, 4]
    _, g1 = invariant_basis(m, 1)
    orders = Counter()
    for a in shift_cosets(m).values():
        key = sp.Matrix([a]) * g1 / 6
        o = min(n for n in (1, 2, 3, 6) if all((n * v).is_integer for v in key))
        orders[o] += 1
        ch = Counter(tuple(q) for q in g_sector_charges(m, a))
        chiral = ch != Counter({tuple(-v for v in q): n for q, n in ch.items()})
        assert chiral == (o == 3)
        if o == 3:
            assert sum(ch.values()) == 27
    assert orders == Counter({1: 1, 3: 8})


def _su3_charged_counts(m, a, j):
    """{k: (#massless charges, #with nonzero weight on A2 component j)} in the g^k sectors."""
    from strings4d.z6ii_anomaly import sector_traces
    from strings4d.z6ii_chirality import invariant_basis

    b1, g1 = invariant_basis(m, 1)
    g1i = g1.inv()
    roots = [sp.Matrix([[0] * (2 * j) + list(r) + [0] * (28 - 2 * j)]) for r in ((1, 0), (0, 1))]
    out = {}
    for k, ys in ((1, (0,)), (2, (1, 3, 5)), (3, (1, 2, 4, 5))):
        traces = sector_traces(m, a, -k, ys)
        qs = {qr[0] for d in traces.values() for qr in d}
        charged = 0
        for q in qs:
            p = sp.Matrix([list(q)]) * g1i * b1
            charged += any((p * m.form * al.T)[0] != 0 for al in roots)
        out[k] = (len(qs), charged)
    return out


def test_su3_level_one_is_a_spectator_in_chiral_cosets():
    """1^4 2^4 element, (1,1,2) plane 1. The chiral order-3 shift (0,0,2,0,0,2) keeps the
    SU(3)_1 of component 0 although its triality class there is nontrivial (Dynkin labels
    (-1, 1)), yet no massless state of any twisted sector carries an SU(3) weight. With h = 0 the
    1/3 sector does contain pure-weight states (6 charges: 3 + 3bar), as the level-selection
    bound allows (lean/FourDStrings/LevelSelection.lean)."""
    from strings4d.niemeier_a2 import ELEMENTS
    from strings4d.z6ii_chirality import invariant_basis

    planes = a2_2_planes_a2("1422")
    m = GluedModelA2(*planes[(1, 1, 2)][1], "1422")
    assert component_cycles(ELEMENTS["1422"][0])[0] == [0]
    b1, _ = invariant_basis(m, 1)
    a = (0, 0, 2, 0, 0, 2)
    h = sp.Matrix([a]) * b1 / 6
    labels = [(h * m.form * sp.Matrix([[*r] + [0] * 28]).T)[0] for r in ((1, 0), (0, 1))]
    assert labels == [-1, 1]
    assert _su3_charged_counts(m, a, 0) == {1: (9, 0), 2: (9, 0), 3: (7, 0)}
    assert _su3_charged_counts(m, (0,) * 6, 0) == {1: (7, 0), 2: (13, 6), 3: (7, 0)}
