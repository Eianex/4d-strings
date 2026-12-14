"""Exact checks for the swapping order-six class of N(A8^3) (notes/niemeier-a8.md)."""

from collections import Counter

import numpy as np
import pytest
import sympy as sp

from strings4d.lattice_lift import StandardLift
from strings4d.niemeier_a8_model import (
    LEFT_FORM,
    GluedModelA8,
    a2_2_planes_a8,
    element_matrix,
    fixed_lattice_a8,
    niemeier_a8_basis,
    roots_orthogonal,
)


def _key(ku, kw):
    r = roots_orthogonal(ku, kw)
    return len(r), tuple(sorted(Counter(i // 9 for i, _ in r).items()))


@pytest.fixture(scope="module")
def plane_classes():
    out: dict = {}
    for ku, kw in a2_2_planes_a8():
        out.setdefault(_key(ku, kw), []).append((ku, kw))
    return out


def test_lattice_and_element():
    b = niemeier_a8_basis()
    gram = b * LEFT_FORM * b.T
    assert gram.det() == 1 and all(gram[i, i] % 2 == 0 for i in range(24))
    g = element_matrix()
    assert all(x.is_integer for x in b * g * LEFT_FORM * b.T * gram.inv())
    _, g8 = fixed_lattice_a8()
    assert g8.det() == 1296


def test_plane_classes(plane_classes):
    """384 A2(2) planes in four classes, labelled by the number of positive roots of A8^3
    orthogonal to F and their components."""
    assert {k: len(v) for k, v in plane_classes.items()} == {
        (54, ((0, 12), (1, 21), (2, 21))): 216,
        (58, ((0, 16), (1, 21), (2, 21))): 108,
        (58, ((0, 28), (1, 15), (2, 15))): 54,
        (66, ((0, 36), (1, 15), (2, 15))): 6,
    }


EXPECTED = {  # NSV D_k^2 for k = 1, 2, 3; number of shift cosets; untwisted gauge dimension
    (54, ((0, 12), (1, 21), (2, 21))): ([1, 1, 4], 1, 28),
    (58, ((0, 16), (1, 21), (2, 21))): ([4, 1, 16], 3, 32),
    (58, ((0, 28), (1, 15), (2, 15))): ([4, 1, 16], 3, 36),
    (66, ((0, 36), (1, 15), (2, 15))): ([16, 1, 64], 10, 44),
}


@pytest.mark.parametrize("key", sorted(EXPECTED))
def test_glued_models(plane_classes, key):
    """First plane of each class: Gamma even unimodular, g of order 6 with every power a standard
    lift, spin quantisation, NSV degeneracies, only 2-torsion shifts with a vector-like g sector
    under U(1)^6, and the dimension of the untwisted gauge algebra."""
    from strings4d.leech_plane import nsv_degeneracy
    from strings4d.z6ii_chirality import g_sector_charges, invariant_basis, shift_cosets

    ku, kw = plane_classes[key][0]
    m = GluedModelA8(ku, kw)
    assert abs(m.gram.det()) == 1 and all(m.gram[i, i] % 2 == 0 for i in range(28))
    assert all(all(x.is_integer for x in m.action_in_basis(k)) for k in range(1, 6))
    assert m.g_cubed_even() and all(m.spin_quantised(k) for k in (1, 2, 3))
    d, ncos, dim = EXPECTED[key]
    assert [nsv_degeneracy(m, k) for k in (1, 2, 3)] == d

    a = m.action_in_basis(1)
    lift = StandardLift(a, m.gram)
    for k in (2, 3, 6):
        _, chi = lift.power_character(k)
        assert not any(chi)            # g-hat^k is the standard lift of g^k

    _, g1 = invariant_basis(m, 1)
    cos = shift_cosets(m)
    assert len(cos) == ncos
    for sh in cos.values():
        assert all((2 * x).is_integer for x in sp.Matrix([sh]) * g1 / 6)
        ch = Counter(tuple(q) for q in g_sector_charges(m, sh))
        assert ch == Counter({tuple(-x for x in q): n for q, n in ch.items()})

    # Untwisted gauge bosons: 6 invariant currents + one per root orbit with trivial phase.
    ai = np.array(a.tolist(), dtype=np.int64)
    ortho = sp.diag(*([sp.eye(9)[:8, :] - sp.eye(9)[1:, :]] * 3))
    to_root = ortho.T * (ortho * ortho.T).inv()
    ci = m.gram.inv()
    roots = []
    for i, j in roots_orthogonal(ku, kw):
        for s in (1, -1):
            v = sp.zeros(1, 27)
            v[i], v[j] = s, -s
            c = sp.Matrix([list(v * to_root) + [0] * 6]) * m.form * m.coords.T * ci
            roots.append(np.array([int(t) for t in c], dtype=np.int64))
    seen, invariant = set(), 0
    for r in roots:
        if tuple(r) in seen:
            continue
        orb = [r]
        while not np.array_equal(orb[-1] @ ai, r):
            orb.append(orb[-1] @ ai)
        seen.update(tuple(o) for o in orb)
        invariant += lift.power_sign(r, len(orb)) == 0
    assert 6 + invariant == dim


def test_lift_code_reproduces_the_order_doubling():
    """Independent check of strings4d.lattice_lift on N(A8^3) alone: the sixth power of the
    standard lift is nontrivial exactly for the five classes with an odd root witness."""
    from strings4d.niemeier_a8 import frame_actions

    b = niemeier_a8_basis()
    gram = b * LEFT_FORM * b.T
    for act in frame_actions():
        a = b * element_matrix(act) * LEFT_FORM * b.T * gram.inv()
        lift = StandardLift(a, gram)
        _, chi = lift.power_character(6)
        assert any(chi) == (act.odd_root() is not None)


def test_repaired_lift_gives_chiral_order_three_shifts():
    """The class with returns 1^5 2^2 | 3 6 | 3 6 doubles its period in the standard lift. In
    its first A2(2) plane of type (18, 18, 18) a shift h0 in I/12 restores period six. The
    level-matched shifts form 27 cosets mod I*: 24 give a chiral g sector of 12 states, 3 a
    vector-like one of 8."""
    from strings4d.niemeier_a8 import frame_actions
    from strings4d.repaired_lift import RepairData, is_vector_like

    act = next(a for a in frame_actions() if a.cycles[0].returns == (1, 1, 1, 1, 1, 2, 2))
    ku, kw = next(p for p in a2_2_planes_a8(act)
                  if _key(*p) == (54, ((0, 18), (1, 18), (2, 18))))
    m = GluedModelA8(ku, kw, act)
    assert not m.g_cubed_even()
    rd = RepairData(m)
    assert rd.order_six_possible
    # g'^6 = 1: 6 h0 . p + (p . g^3 p)/2 is an integer on the basis of Gamma
    hg = rd.h0 * m.gram
    assert all((6 * hg[i] + sp.Rational(rd.c6[i], 2)).is_integer for i in range(28))
    cos: dict = {}
    for h in rd.admissible():
        cos.setdefault(rd.coset_key(h), h)
    res = Counter()
    for key, h in cos.items():
        ch = rd.g_sector(h)
        order = min(n for n in range(1, 13) if all((n * x) % 1 == 0 for x in key))
        res[len(ch), is_vector_like(ch), order] += 1
    # chiral <=> the shift has order 6 mod I* (a 3-part); vector-like cosets have order 2
    assert res == Counter({(12, False, 6): 24, (8, True, 2): 3})


SF_V = ['-7/18', '4/9', '-2/9', '5/18', '-2/9', '5/18', '-7/18', '-1/18', '5/18', '-1/3', '-1/3',
        '1/6', '-1/3', '-1/6', '0', '1/6', '1/3', '1/2', '25/18', '-5/18', '1/18', '-11/18',
        '-4/9', '-5/18', '-1/9', '1/18', '2/9']
SF_H = ['0', '-1/6', '-1/3', '5/12', '1', '1/2', '-2/3', '-1/12', '-1/6', '5/12', '1/3', '1/4',
        '1/6', '1/12', '1/3', '0', '-1/3', '5/12', '1/3', '1/4', '1/6', '1/12', '-5/6', '-1/2',
        '-2/3', '0', '1/12', '1/2']


def test_shift_frame_of_chiral_su3_model():
    """Class 1^4 2,3 | 1,2,6 | 3,6, plane with u = (-1,-1,0,0,1,1,0..), w = (1,1,-1,-1,0..): the
    chiral coset h keeps SU(3)_1 x SU(2)_1^4. In the shift frame V (twining character equal
    through q^2) the g sector has 72 = 24 x D1 states, the gauge dimension is 36, and every
    chiral state is an SU(3) singlet."""
    from strings4d.a8_shift_frame import ShiftFrame, dynkin_labels, positive, simple_components
    from strings4d.leech_plane import nsv_degeneracy
    from strings4d.niemeier_a8 import frame_actions
    from strings4d.niemeier_a8_model import to_orthonormal
    from strings4d.repaired_lift import RepairData, is_vector_like

    act = next(a for a in frame_actions() if a.cycles[0].returns == (1, 1, 1, 1, 2, 3))
    u0 = [-1, -1, 0, 0, 1, 1] + [0] * 21
    w0 = [1, 1, -1, -1] + [0] * 23
    ku, kw = next(p for p in a2_2_planes_a8(act)
                  if list(to_orthonormal(p[0])) == u0 and list(to_orthonormal(p[1])) == w0)
    m = GluedModelA8(ku, kw, act)
    rd = RepairData(m)
    h = sp.Matrix([[sp.Rational(x) for x in SF_H]])
    hg = h * m.gram
    assert all((6 * hg[i] + sp.Rational(rd.c6[i], 2)).is_integer for i in range(28))
    ch = rd.g_sector(h)
    assert len(ch) == 24 and not is_vector_like(ch)
    assert nsv_degeneracy(m, 1) == 9
    sf = ShiftFrame(m, act.coordinate_permutation(), rd, h)
    assert sorted(n for n, _, _ in sf.factors) == [2, 2, 2, 2, 3] and sf.gauge_dim == 36
    v = sp.Matrix([[sp.Rational(x) for x in SF_V]])
    assert sf.matches(v)
    states = sf.g_sector(v)
    assert len(states) == 72
    roots = positive(sf.unbroken_roots(v))
    assert 22 + 2 * len(roots) == 36
    comps = simple_components(roots)
    su3 = next(c for c in comps if len(c) == 3)
    assert dynkin_labels(states, su3) == Counter({(0, 0): 72})


def test_two_offset_phase_checks_predict_massless_count():
    """Two q² matches on the same plane differ on the exact order-six and neutral phases."""
    from strings4d.a8_shift_frame import ShiftFrame, find_shift_vectors
    from strings4d.niemeier_a8 import frame_actions
    from strings4d.repaired_lift import RepairData

    act = next(a for a in frame_actions() if a.cycles[0].returns == (1, 1, 1, 1, 1, 2, 2))
    ku = sp.Matrix([[-2, -4, -6, -5, -4, -3, -2, -1, 2, 4, 6, 5, 4, 3, 2, 1] + [0] * 8]) / 3
    kw = sp.Matrix([[0, 1, 2, 2, 2, 1] + [0] * 18])
    h = sp.Matrix([[-24, 12, -34, -30, 2, 3, 1, -12, -6, 5, 4, 3, 2, 1, 12, 6, 0,
                    5, 4, 3, 2, 1, 52, 0, 26, 0, 0, 0]]) / 12
    model = GluedModelA8(ku, kw, act)
    sf = ShiftFrame(model, act.coordinate_permutation(), RepairData(model), h)
    offsets = [sp.Rational(2, 3), 0]
    bad = sf.candidate((0, 0, 1), offsets)
    good = sf.candidate((0, 1, 1), offsets)
    assert sf.neutral_basis.rows == 2
    assert sf.matches(bad) and sf.matches(good)
    assert sf.phase_checks(bad) == (False, False)
    assert sf.phase_checks(good) == (True, True)
    assert not sf.g_sector(bad)
    assert len(sf.g_sector(good)) == 72
    selected, = find_shift_vectors(sf, denominator=3, limit=1, require_phases=True)
    assert sf.phase_checks(selected) == (True, True)
    assert not sf.weyl_equivalent_on_left(bad, good)
    # A nontrivial root reflection followed by a dual-lattice translation.
    i, j = next((i, j) for block in sf.blocks for i in block for j in block if good[i] != good[j])
    permuted = good.copy()
    permuted[i], permuted[j] = good[j], good[i]
    assert sf.weyl_equivalent_on_left(good, permuted + sf.bd.row(0))
    states = sf.g_sector(selected)
    assert len(states) == 72
    # The three positive roots are mutually orthogonal SU(2) factors.
    roots = [r for r in sf.unbroken_roots(selected) if next(x for x in r if x) > 0]
    basis = sp.Matrix.vstack(*roots)
    assert basis * basis.T == 2 * sp.eye(3)
    weights = Counter(tuple(p * basis.T) for p in states)
    expected = Counter({(0, 0, 0): 48})
    for i in range(3):
        unit = sp.eye(3).row(i)
        expected[tuple(unit)] = expected[tuple(-unit)] = 4
    assert weights == expected
