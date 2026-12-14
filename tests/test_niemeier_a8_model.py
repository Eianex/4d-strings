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


@pytest.mark.parametrize("index,offset,h12,colour", [
    (1, 0, [int(12 * sp.Rational(t)) for t in SF_H], (9, 11, 12)),
    (3, 8, [-24, 0, 6, 5, 4, 3, 2, 1, -32, 10, -10, 6, -4, -2, 0, -2,
            2, -15, -12, -9, -6, 3, -28, 18, -5, 0, 27, 27], (0, 1, 6)),
])
def test_cycle_colour_gap(index, offset, h12, colour):
    """No character fit. Check the glued sixth power, oriented charges and first colour shell."""
    from strings4d.a8_shift_frame import ShiftFrame, left27
    from strings4d.niemeier_a8 import frame_actions
    from strings4d.niemeier_a8_model import ORTHO
    from strings4d.repaired_lift import RepairData
    from strings4d.z6ii_chirality import shifted_vectors

    act = [a for a in frame_actions() if len(a.cycles) == 3][index]
    u, w = sp.zeros(1, 24), sp.zeros(1, 24)
    u[:, offset:offset+5] = sp.Matrix([[-1, -2, -2, -2, -1]])
    start = 0 if index == 1 else 10
    w[:, start:start+3] = sp.Matrix([[1, 2, 1]])
    m = GluedModelA8(u, w, act)
    rd = RepairData(m)
    h = sp.Matrix([h12]) / 12
    sf = ShiftFrame(m, act.coordinate_permutation(), rd, h)
    v = sf.cycle_shift()
    assert sf.phase_checks(v) == (True, True)
    right = sp.diag(sp.eye(24), m.theta)
    a = m.coords * right * m.form * m.coords.T * m.gram.inv()
    assert all(t.is_integer for t in a)
    lift = StandardLift(a, m.gram)
    for i in range(28):
        e = sp.eye(28).row(i)
        sign = lift.power_sign(list(e), 6)
        assert (6 * (v * left27(m, e).T)[0] + sp.Rational(sign, 2)).is_integer
    assert any(set(colour) <= set(block) for block in sf.blocks)
    assert len({v[i] % 1 for i in colour}) == 1
    # Finite differences of 3 ||V + n B||² for integral n, with B a basis of L*.
    assert (3 * v.dot(v)).is_integer
    assert all(t.is_integer for t in 6 * sf.gd)
    assert all(t.is_integer for t in 3 * sf.gd.diagonal().T + 6 * sf.bd * v.T)
    fixed = rd.k1 * m.coords[:, :24] * ORTHO
    charges = Counter()
    shells = Counter()
    center = v * sf.bd.T * sf.gd.inv()
    for c, norm in shifted_vectors(sf.gd, center, sp.Rational(7, 3)):
        p = c * sf.bd
        shells[norm, len({p[i] for i in colour}) > 1] += 1
        if norm == 2:
            charges[tuple(p * fixed.T)] += 1
    expected = Counter(rd.g_sector(h))
    assert charges == {q: n * (3 if index == 1 else 6) for q, n in expected.items()}
    assert charges != Counter({tuple(-x for x in q): n for q, n in charges.items()})
    assert shells[2, False] == 72 and shells[2, True] == 0
    assert shells[sp.Rational(7, 3), True] == 108


def test_hidden_abelian_chirality_without_three_plus_six():
    """No 3+6 return. The six old charges pair but an extra current separates all 64."""
    from strings4d.a8_shift_frame import ShiftFrame
    from strings4d.niemeier_a8 import frame_actions
    from strings4d.repaired_lift import RepairData, is_vector_like

    act = next(a for a in frame_actions() if len(a.cycles) == 3
               and a.cycles[1].returns == (1, 2, 3, 3))
    assert all(c.returns != (3, 6) for c in act.cycles)
    x = [2, -5, -12, -10, -8, -6, -4, -2]
    y = [8, 7, 6, 5, 4, 3, 2, 1]
    model = GluedModelA8(sp.Matrix([x+x+y])/9, -sp.Matrix([y+x+x])/9, act)
    rd = RepairData(model)
    h = sp.Matrix([[12, -12, 54, 10, -16, -12, -8, -4, 4, 1, 14, 10, -4, -18,
                    -12, -6, 9, 0, 0, 0, 0, 0, -2, -30, 16, 0, 3, -3]]) / 12
    assert all(t.is_integer for t in 6*h*model.gram + sp.Matrix([rd.c6])/2)
    for k, (dual, extra) in rd.sectors.items():
        gram = (6//k)*dual*model.gram*dual.T
        s = k*h + extra
        assert all(t.is_integer for t in gram)
        assert all(t.is_integer for t in gram.diagonal().T/2 + (6//k)*dual*model.gram*s.T)
        assert ((6//k)*(s*model.gram*s.T)[0]/2).is_integer
    original = rd.g_sector(h)
    assert len(original) == 32 and is_vector_like(original)
    sf = ShiftFrame(model, act.coordinate_permutation(), rd, h)
    v = sf.cycle_shift()
    blocks = sf.current_blocks(v)
    assert (3,) in blocks and (4,) in blocks and (9, 12, 16) in blocks
    basis = sf.abelian_basis(v)
    assert basis.rank() == 18
    witness = sp.eye(27).row(4) - sp.eye(27).row(3)
    assert basis.col_join(witness).rank() == 18
    states = sf.g_sector(v)
    assert len(states) == 64
    assert all((p[4] - p[3]) % 1 == sp.Rational(1, 6) for p in states)
    assert all(p[9] == p[12] == p[16] for p in states)
    assert not is_vector_like([tuple(p * basis.T) for p in states])
    _check_full_cartan_anomaly(sf, v, witness, states)


def _check_full_cartan_anomaly(sf, v, witness, states):
    """Use all modular images needed for the helicity index, then check every tensor entry."""
    from strings4d.niemeier_e6_shift import _CappedFactor
    from strings4d.z6ii_anomaly import r_states_untwisted, twisted_net
    from strings4d.z6ii_chirality import TWIST_V, _reduced

    transform, gram = _reduced(sf.gl)
    b = transform * sf.lb
    shift = v * b.T * gram.inv()
    assert all(t.is_integer for t in 6*shift)
    assert shift * b == v

    def left_factor(model, a):
        return _CappedFactor(gram, {(0,)*22: 1}, list(shift), {1: 22}, charge_matrix=gram)

    nets = twisted_net(sf.m, None, left=left_factor)
    # g^-1 has opposite helicity and charges compared with the direct g count.
    assert {q: n for q, n in nets[1].items() if n} == {
        q: -n for q, n in Counter(tuple(-p*b.T) for p in states).items()}
    # In the untwisted sector sum both orientations of every root. The helicity
    # itself is half the signed count, accounting for the self-conjugate sector.
    untwisted = Counter()
    for i, j in roots_orthogonal(sf.m.ku, sf.m.kw):
        for sign in (-1, 1):
            for r in r_states_untwisted():
                rv = sum(x*y for x, y in zip(r, TWIST_V, strict=True))
                if (sign*(v[i]-v[j])-rv) % 1 == 0:
                    untwisted[tuple(sign*(b[:, i]-b[:, j]))] += r[0]
    nets[0] = untwisted
    direction = witness * b.T * gram.inv()
    total = Counter()
    projected = Counter()
    for net in nets.values():
        for q, n in net.items():
            assert abs(2*n-round(2*n)) < 1e-7
            total[q] += round(2*n)
            projected[direction.dot(sp.Matrix(q))] += round(2*n)
    for charge, excess in [(sp.Rational(1, 6), 54), (-sp.Rational(5, 6), 10)]:
        assert projected[charge] - projected[-charge] == 2*excess

    # Scale charges by six and indices by two, then polarise T(x)=L(x) G(x,x)/4.
    # The coefficient for each of the three placements of L is 6²/(4*3) = 3.
    assert all((6*x).is_integer for q in total for x in q)
    z = np.array([[int(6*x) for x in q] for q in total], dtype=np.int64)
    weights = np.array(list(total.values()), dtype=np.int64)
    bound = int(abs(weights).sum()) * int(abs(z).max())
    assert bound * max(int(abs(z).max())**2, 9*max(map(abs, gram))) < 2**62
    linear = weights @ z
    assert direction.dot(sp.Matrix(linear)) == 12*4
    cubic = np.einsum("a,ai,aj,ak->ijk", weights, z, z, z)
    product = np.einsum("i,jk->ijk", linear, np.array(gram.tolist(), dtype=np.int64))
    assert np.array_equal(cubic, 3*(product + product.transpose(1, 0, 2)
                                    + product.transpose(1, 2, 0)))

    # Resolve conjugates before forgetting abelian charges. Positive excesses
    # are counted once, at fixed full Cartan weight, including both weak factors.
    colour = (sp.eye(27)[[9, 12], :] - sp.eye(27)[[12, 16], :]) * b.T * gram.inv()
    weak = (sp.eye(27)[[13, 14], :] - sp.eye(27)[[17, 15], :]) * b.T * gram.inv()
    excess = Counter()
    for q in set(total) | {tuple(-x for x in q) for q in total}:
        diff = total[q] - total[tuple(-x for x in q)]
        assert diff % 2 == 0
        labels = tuple(colour * sp.Matrix(q))
        if diff > 0 and any(labels):
            excess[labels, tuple(weak * sp.Matrix(q))] += diff // 2
    triplet = {(1, 0), (-1, 1), (0, -1)}
    antitriplet = {(-a, -b) for a, b in triplet}
    expected = Counter((c, (0, t)) for c in triplet for t in (-1, 0, 1))
    expected.update((c, (t, 0)) for c in antitriplet for t in (-1, 0, 1))
    assert excess == expected
    _check_twisted_channels(sf.m, v)
    net = {}
    for q in set(total) | {tuple(-x for x in q) for q in total}:
        diff = total[q] - total[tuple(-x for x in q)]
        if diff > 0:
            net[q] = diff // 2
    for choice in (0, 1):
        _check_family(b, gram, net, sp.Matrix(linear)/12, choice)


def _check_family(b, gram, net, trace, choice):
    from strings4d.a8_family import family_currents, projected_index, singlet_momenta

    currents = family_currents(choice)
    y = currents.row(3)/6
    coeff = y*b.T*gram.inv()
    assert coeff*b == y and all(t.is_integer for t in 6*coeff)
    assert 2*y.dot(y) == sp.Rational(5, 3)
    assert coeff.dot(trace) == 0
    assert currents[:3, :] * y.T == sp.zeros(3, 1)
    triplet = [(1, 0), (-1, 1), (0, -1)]
    family = [(a, c, t, 1) for a, c in triplet for t in (-1, 1)]
    family += [(-a, -c, 0, h) for a, c in triplet for h in (-4, 2)]
    family += [(0, 0, 1, -3), (0, 0, -1, -3), (0, 0, 0, 6)]
    expected = Counter(family)
    for weight in family:
        expected[tuple(-x for x in weight)] -= 1
    assert projected_index(b, net, choice) == dict(expected)

    p = singlet_momenta()
    q = p*b.T
    assert q*gram.inv()*b == p
    assert all(net[tuple(row)] == 1 for row in q.tolist())
    assert p*y.T == sp.zeros(4, 1)
    assert p[:, 9] == p[:, 12] == p[:, 16]
    assert p[:, 13] == p[:, 17] and p[:, 14] == p[:, 15]
    assert 12*q.T*sp.ones(4, 1) == -trace
    assert 3*p*p.T == sp.Matrix([[6, -2, 0, -2], [-2, 6, -2, 0],
                                 [0, -2, 6, -2], [-2, 0, -2, 6]])


def _check_twisted_channels(model, v):
    """Reconstruct actual projected multiplicities, including conjugate pairs."""
    from strings4d.a8_family import family_currents, singlet_momenta
    from strings4d.niemeier_a5d4_cubic import PhaseVertices, yukawas_from_momenta
    from strings4d.niemeier_a8 import ComponentCycle, FrameAction
    from strings4d.niemeier_a8_model import ORTHO
    from strings4d.niemeier_e6_shift import shift_counts
    from strings4d.z6ii_chirality import invariant_basis
    from strings4d.z6ii_flat import left_handed_with_r

    class InnerModel(GluedModelA8):
        @property
        def element(self):
            return self.action()[:24, :24]

    identity = FrameAction(1, (ComponentCycle(1, (1,)*9),)*3)
    shifted = InnerModel(model.ku, model.kw, identity)
    b1, gram = invariant_basis(shifted, 1)
    basis = b1[:, :24]*ORTHO
    a = 6*v*basis.T*gram.inv()
    assert a*basis == 6*v and all(t.is_integer for t in a)
    sectors = {k: shift_counts(shifted, tuple(map(int, a)), k) for k in (1, 2, 3)}
    fields = left_handed_with_r(sectors)
    assert all(n == 1 for n in fields.values())
    assert Counter(t for _, t, _ in fields) == {1: 64, 2: 14, 3: 80, 4: 22}
    triples = []
    for q, t, r in fields:
        if t != 1:
            continue
        for p, u, s in fields:
            if u != 2:
                continue
            third = tuple(-x-y for x, y in zip(q, p, strict=True))
            h = tuple(1-x-y for x, y in zip(r, s, strict=True))
            if (third, 3, h) in fields:
                triples.append((q, p, third))
    assert len(triples) == 24
    assert [len({row[i] for row in triples}) for i in range(3)] == [16, 6, 24]
    for i in (0, 2):
        vev = tuple(singlet_momenta().row(i) * basis.T)
        assert sum(p == vev for _, p, _ in triples) == 4
    for choice in (0, 1):
        labels = family_currents(choice)*basis.T*gram.inv()
        assert all(not any(labels[:3, :]*sp.Matrix(q)) for row in triples for q in row)

    # Independent right Cartan realisation. Reuse only the lattice-independent
    # shell and projection routines, never the A5-specific oscillator map.
    phases = PhaseVertices(shifted, a*b1[:, :24]/6)
    assert phases.level_difference == sp.Rational(28, 3)
    vertices = {k: phases.matter_vertices(k) for k in range(1, 6)}

    def charge(vertex):
        return tuple(sp.Matrix([vertex.left]) * shifted.form[:24, :24] * b1[:, :24].T)

    assert Counter((charge(f), k, f.scalar_h)
                   for k, states in vertices.items() for f in states) == fields
    terms = yukawas_from_momenta(vertices[1], vertices[2], vertices[3])
    assert Counter(tuple(map(charge, row)) for row in terms) == Counter(triples)
    active = {tuple(singlet_momenta().row(i) * basis.T) for i in (0, 2)}
    pairs = [(first, third) for first, second, third in terms if charge(second) in active]
    assert len(pairs) == len({x for x, _ in pairs}) == len({y for _, y in pairs}) == 8
    _check_shift_exchange(shifted, v)
    from strings4d.a8_masses import untwisted_matter

    matter = [a for sector in vertices.values() for a in sector]
    matter.extend(untwisted_matter(shifted, v))
    _check_mass_support(matter, terms)


def _check_shift_exchange(model, v):
    from strings4d.a8_balance import current_roots
    from strings4d.a8_family import FIRST, SECOND
    from strings4d.a8_masses import exchange
    from strings4d.niemeier_a5d4_cubic import RIGHT_CARTESIAN, RIGHT_PHASE_SIXTHS
    from strings4d.niemeier_a8_model import ORTHO

    t = exchange()
    for plane, count in enumerate((5, 3, 6)):
        roots = current_roots(plane)
        assert len(roots) == count
        assert set(map(tuple, (sp.Matrix(roots)*t[27:, 27:]).tolist())) == set(roots)
    assert t*t == sp.eye(34)
    assert tuple(sp.Matrix([FIRST])*t[:27, :27]) == SECOND
    lat = model.coords * sp.diag(ORTHO, RIGHT_CARTESIAN)
    metric = sp.diag(sp.eye(27), -sp.eye(7))
    assert t*metric*t.T == metric
    assert lat*metric*lat.T == model.gram
    shift = v.row_join(sp.Matrix([RIGHT_PHASE_SIXTHS])/6)
    delta = shift*t-shift
    # Check actual membership, including the glue and the ambient constraints.
    image = (lat*t).col_join(delta)
    coords = image*metric*lat.T*model.gram.inv()
    assert coords*lat == image and all(x.is_integer for x in coords)
    assert all(x.is_integer for x in lat*metric*delta.T)
    assert (delta*metric*shift.T)[0] == -10


def _check_mass_support(fields, terms):
    import networkx as nx

    from strings4d.a8_family import family_currents, singlet_momenta
    from strings4d.a8_masses import exchange, h_total, vacuum_pairs
    from strings4d.niemeier_a5d4_cubic import yukawas_from_momenta
    from strings4d.niemeier_a8_model import ORTHO

    p = sp.Matrix([a.left for a in fields])*ORTHO
    assert len(set(fields)) == len(fields) == 238
    assert all(p.row(i).dot(p.row(i)) == 2 for i in range(len(fields)))
    momenta = list(map(tuple, p.tolist()))
    vevs = [fields[momenta.index(tuple(row))] for row in singlet_momenta().tolist()]
    assert all(momenta.count(tuple(row)) == 1 for row in singlet_momenta().tolist())
    data = p.row_join(sp.Matrix([a.right for a in fields])/6)
    spins = sp.Matrix([a.scalar_h for a in fields])
    assert Counter(map(tuple, (data*exchange()).row_join(spins).tolist())) == Counter(
        map(tuple, data.row_join(spins).tolist()))
    candidates = list(vacuum_pairs(momenta))
    assert Counter(sum(n) for _, _, n in candidates) == {1: 16, 2: 6}
    cubic = set()
    for i, j, n in candidates:
        insertions = [a for a, count in zip(vevs, n, strict=True) for _ in range(count)]
        if sum(n) == 2:
            assert h_total(fields[i], fields[j], *insertions) == (2, 2, 0)
        else:
            assert yukawas_from_momenta(insertions, [fields[i]], [fields[j]])
            cubic.add((i, j))
    graph = nx.Graph(list(cubic))
    assert graph.number_of_edges() == 16 and nx.is_forest(graph)
    assert Counter(map(len, nx.connected_components(graph))) == {2: 8, 3: 4}
    untouched = set(fields)-set(vevs)-{fields[i] for i in graph}
    assert sum(set(row) <= untouched for row in terms) == 8
    _check_extended_support(p, fields)
    for choice in (0, 1):
        labels = list(map(tuple, (p*family_currents(choice).T).tolist()))
        assert all(labels[i][:3] == (0, 0, 0) for i in graph)
        _check_fractional(fields, momenta, labels, untouched)


def _check_fractional(fields, momenta, labels, untouched):
    import networkx as nx

    from strings4d.a8_masses import h_total, pair_index
    from strings4d.niemeier_a5d4_cubic import yukawas_from_momenta

    plus, minus, neutral = [[i for i, q in enumerate(labels) if q == (0, 0, 0, y)]
                            for y in (1, -1, 0)]
    assert (len(plus), len(minus), len(neutral)) == (32, 32, 75)
    assert all(fields[i] in untouched for i in plus+minus)
    triples = yukawas_from_momenta(*[[fields[i] for i in ids] for ids in (plus, minus, neutral)])
    graph = nx.Graph()
    graph.add_nodes_from(plus+minus)
    graph.add_edges_from((fields.index(x), fields.index(y)) for x, y, _ in triples)

    def verify_bound(edges, rank):
        matching = nx.bipartite.maximum_matching(graph, top_nodes=plus)
        cover = nx.bipartite.to_vertex_cover(graph, matching, top_nodes=plus)
        assert graph.number_of_edges() == edges and len(matching) == 2*rank
        assert len(cover) == rank and all(i in cover or j in cover for i, j in graph.edges)

    verify_bound(36, 12)
    pairs = pair_index(momenta, neutral)
    for i in plus:
        for j in minus:
            target = tuple(-x-y for x, y in zip(momenta[i], momenta[j], strict=True))
            for k, m in pairs.get(target, ()):
                if sorted(h_total(fields[i], fields[j], fields[k], fields[m])) == [1, 1, 2]:
                    graph.add_edge(i, j)
    verify_bound(68, 18)


def _check_extended_support(p, fields):
    from strings4d.a8_balance import BALANCE, SUPPORT, pairing_deficit, source_counts
    from strings4d.a8_family import family_currents, singlet_momenta
    from strings4d.a8_masses import exchange

    four = singlet_momenta()
    for choice in (0, 1):
        c = family_currents(choice)
        labels = (p*c.T).tolist()
        hidden = family_currents(1-choice).row(2)
        neutral = [i for i, q in enumerate(labels) if not any(q)]
        both = sorted((i for i in neutral if not p.row(i).dot(hidden)),
                      key=lambda i: tuple(p.row(i)))
        assert (len(neutral), len(both)) == (75, 74)
        if choice == 0:
            selected = [both[i] for i in SUPPORT]
            support = p[selected, :]
            colour_pair = [i for i, (a, b, w, _) in enumerate(labels)
                           if abs(a) == 1 and b == w == 0 and not p.row(i).dot(hidden)]
            assert len(colour_pair) == 2
            witnesses = []
            counts = source_counts(p, fields, selected, colour_pair, witnesses=witnesses)
            assert _picture_profile(fields, witnesses) == (3, 0)
            assert {k: v for k, v in counts.items() if k[1] in ("pair", "pair_H", "zero")} == {
                (4, "pair"): 1
            }
            assert [(counts[d, "left"], counts[d, "H"], counts[d, "right"])
                    for d in range(3, 10)] == [
                (0, 0, 0), (3, 0, 0), (1, 1, 0), (0, 0, 0),
                (0, 0, 0), (1, 1, 0), (4, 4, 3)]
        else:
            support = support*exchange()[:27, :27]
        assert all(row in p[both, :].tolist() for row in support.tolist())
        assert all(row in support.tolist() for row in four.tolist())
        assert support.rank() == 16 and min(BALANCE) > 0
        assert not any(sp.Matrix([BALANCE])*support)

        # Three flavours with the same colour weight. Subtract three times
        # that weight to get the determinant's total Cartan charge.
        baryons = []
        for sign in (-1, 1):
            reps = [i for i, q in enumerate(labels) if q[:2] == [sign, 0]]
            assert len(reps) == 3
            b = sp.ones(1, 3)*p[reps, :]-sign*(2*c.row(0)+c.row(1))
            assert not any(b*c.T) and not b.dot(hidden)
            baryons.append(b)
        pair = sp.Matrix.vstack(*baryons)
        assert not any(sp.ones(1, 2)*pair+sp.ones(1, 4)*four)
        assert support.col_join(pair).rank() == 17
        frac = [i for i, (a, b, w, y) in enumerate(labels)
                if a == b == 0 and (3*w+y) % 6]
        assert len(frac) == 134
        weights = p[frac, :]
        assert pairing_deficit(weights, four) == (90, 94)
        assert pairing_deficit(weights, four.col_join(pair)) == (90, 94)
        assert pairing_deficit(weights, p[neutral, :]) == (4, 8)
        assert pairing_deficit(weights, support) == (4, 8)
        assert pairing_deficit(weights, support.col_join(pair)) == (0, 0)
        _check_light_blocks(p, choice, labels, pair, support)
        if choice == 0:
            _check_electroweak(p, fields, labels, selected, colour_pair)


def _check_light_blocks(p, choice, labels, pair, support):
    from strings4d.a8_family import family_currents
    from strings4d.a8_light import baryon_current, charged_blocks, mixed_traces

    x = baryon_current(p, choice)
    charges = p*x.T
    assert all(t.is_integer for t in charges)
    assert not any(support*x.T)
    assert tuple(pair*x.T) == (-3, 3)
    assert not any(family_currents(choice)[:3, :]*x.T)
    assert not family_currents(1-choice).row(2).dot(x)
    colour, frac, ordinary = [], [], []
    for i, (a, b, w, y) in enumerate(labels):
        q = 3*w+y
        assert (charges[i]-q) % 3 == 0
        if a or b:
            assert (q-4*(a+2*b)) % 6 == 0
            colour.append(i)
        elif q % 6:
            frac.append(i)
        else:
            assert charges[i] == 0
            ordinary.append(i)
    assert (len(colour), len(frac), len(ordinary)) == (18, 134, 86)
    for group, sign in ((colour, 1), (frac, -1), (ordinary, 0)):
        assert mixed_traces(labels, charges, group) == {
            "weak": 3*sign, "hypercharge": -54*sign, "colour": 0,
            "linear": 0, "cubic": 0, "squared": 0,
        }

    # After transposing where necessary one entire exceptional row
    # requires X compensation. All other lines have zero X sum.
    for (q, weak), block in charged_blocks(labels, charges).items():
        size = 25 if (q, weak) == (2, 0) else 2
        assert block.shape == (size, size)
        if (q, weak) in ((2, 1), (4, 0)):
            block = block.T
        expected = 3 if weak == 0 else -3
        assert Counter(map(tuple, block.tolist())) == {
            (0,)*size: size-1, (expected,)*size: 1,
        }


def _check_electroweak(p, fields, labels, selected, colour_pair):
    from strings4d.a8_balance import pairing_deficit, source_counts
    from strings4d.a8_family import family_currents
    from strings4d.a8_light import EW_BALANCE, baryon_current

    c = family_currents(0)
    hidden = p*family_currents(1).row(2).T
    neutral = [i for i, (a, b, w, y) in enumerate(labels) if a == b == 3*w+y == 0]
    assert len(neutral) == 80 and p[neutral, :].rank() == 18
    extra = []
    for w, h in ((1, 0), (0, 1), (-1, -1)):
        i, = [j for j in neutral if labels[j][2] == w and hidden[j] == h
              and fields[j].scalar_h[0] != 0]
        extra.append(i)
    extended = selected+extra
    u = p[extended, :]
    assert min(EW_BALANCE) > 0 and not any(sp.Matrix([EW_BALANCE])*u)
    assert u.rank() == 18
    residual = sp.Matrix.vstack(c[:2, :], 3*c.row(2)+c.row(3), baryon_current(p, 0))
    assert residual.rank() == 4 and not any(p[neutral, :]*residual.T)
    charged = [i for i, (_, _, w, y) in enumerate(labels) if 3*w+y]
    assert pairing_deficit(p[charged, :], u) == (0, 0)
    counts = source_counts(p, fields, extended, colour_pair)
    assert [counts[d, "right"] for d in range(3, 10)] == [0, 0, 0, 0, 0, 0, 8]
    assert [counts[d, "pair_H"] for d in range(3, 10)] == [0, 0, 0, 0, 0, 0, 1]
    assert not any(counts[d, "pair_right"] for d in range(3, 10))
    fourth, = [j for j in neutral if labels[j][2] == hidden[j] == 1
               and fields[j].scalar_h[0] != 0]
    _check_weak_costs(p, labels, hidden, selected, extra, fourth)
    enlarged = source_counts(p, fields, [*extended, fourth], colour_pair, max_degree=8)
    assert [enlarged[d, "right"] for d in range(3, 9)] == [0, 0, 0, 0, 0, 2]
    _check_reduced(p, fields, [*extended, fourth], charged, colour_pair)


def _check_reduced(p, fields, enlarged, charged, colour_pair):
    from strings4d.a8_balance import pairing_deficit, source_counts
    from strings4d.a8_family import singlet_momenta
    from strings4d.a8_light import OMIT, REDUCED_BALANCE

    partial = [i for k, i in enumerate(enlarged) if k not in (4, 5)]
    kernel = p[partial, :].T.nullspace()
    forced = [i for k, i in enumerate(partial) if all(v[k] == 0 for v in kernel)]
    assert forced == [enlarged[k] for k in (2, 3, 17)]
    selected = [i for k, i in enumerate(enlarged) if k not in OMIT]
    u = p[selected, :]
    assert u.rank() == 15 and all(row in u.tolist() for row in singlet_momenta().tolist())
    _check_reduced_costs(p, u, fields, selected)
    assert min(REDUCED_BALANCE) > 0 and not any(sp.Matrix([REDUCED_BALANCE])*u)
    assert pairing_deficit(p[charged, :], u) == (0, 0)
    witnesses = []
    counts = source_counts(p, fields, selected, colour_pair, witnesses=witnesses)
    assert [counts[d, "right"] for d in range(3, 10)] == [0, 0, 0, 0, 0, 0, 9]
    assert _picture_profile(fields, witnesses) == (8, 1)
    assert len({target for _, target in witnesses}) == 9
    assert set.intersection(*(set(ins) for ins, _ in witnesses)) == {selected[0], selected[14]}
    _check_neutral_swap(p, selected, u)
    _check_double_swaps(p, fields, selected, charged, colour_pair)
    assert not any(counts[d, "pair_right"] for d in range(3, 10))


def _check_weak_costs(p, labels, hidden, selected, extra, fourth):
    import networkx as nx

    from strings4d.a8_light import EW_FOUR, weak_costs

    assert min(EW_FOUR) > 0
    sizes = {1: 32, 2: 27, 3: 4, 4: 4, 6: 3}
    for additional in (None, fourth):
        blocks = weak_costs(p, labels, hidden, selected, extra, additional)
        assert blocks.keys() == sizes.keys()
        for q, edges in blocks.items():
            ranks = []
            for limit in range(3):
                graph = nx.Graph(edge for edge, cost in edges.items() if cost <= limit)
                ranks.append(len(nx.max_weight_matching(graph, maxcardinality=True)))
            n = sizes[q]
            first = {2: 2, 4: 2, 6: 1}.get(q, 0)
            second = int(additional is None and q in (2, 4))
            assert ranks == [n-first, n-second, n]
            graph = nx.Graph()
            graph.add_weighted_edges_from((i, j, cost) for (i, j), cost in edges.items())
            pairs = nx.min_weight_matching(graph)
            assert len(pairs) == n
            assert sum(graph[i][j]["weight"] for i, j in pairs) == first+second+int(
                q == 6 and additional is None)


def _check_reduced_costs(p, support, fields, selected):
    import networkx as nx

    from strings4d.a8_family import family_currents
    from strings4d.a8_light import reduced_costs

    labels = (p*family_currents(0).T).tolist()
    blocks = reduced_costs(p, labels, support)
    expected = {
        1: ([32]*7, 0),
        2: ([21, 23, 25, 25, 25, 25, 27], 22),
        3: ([4]*7, 0),
        4: ([0, 2, 4, 4, 4, 4, 4], 6),
        6: ([2, 3, 3, 3, 3, 3, 3], 1),
    }
    assert blocks.keys() == expected.keys()
    for q, (ranks, total) in expected.items():
        edges = blocks[q]
        graph = nx.Graph()
        for limit, rank in enumerate(ranks):
            graph.add_weighted_edges_from((i, j, w) for (i, j), w in edges.items() if w == limit)
            assert len(nx.max_weight_matching(graph, maxcardinality=True)) == rank
        graph.add_weighted_edges_from((i, j, w) for (i, j), w in edges.items())
        pairs = nx.min_weight_matching(graph)
        assert len(pairs) == ranks[-1]
        assert sum(graph[i][j]["weight"] for i, j in pairs) == total
    assert blocks[2] == _enumerate_thirds(p, labels, support)
    thirds = nx.Graph()
    thirds.add_weighted_edges_from((i, j, w) for (i, j), w in blocks[2].items())
    obstacles = []
    for component in nx.connected_components(thirds):
        sub = thirds.subgraph(component)
        costs = sorted(w for _, _, w in sub.edges(data="weight"))
        if 6 in costs:
            obstacles.append(costs)
    assert sorted(obstacles) == [[0]*5+[6]*4, [6]]
    pair, = [(i, j) for (i, j), cost in blocks[2].items()
             if cost == 6 and thirds.degree(i) == thirds.degree(j) == 1]
    _check_isolated_pair(p, support, fields, selected, pair)


def _enumerate_thirds(p, labels, support):
    """Independent enumeration through six, solving only for the 15 neutral fields."""
    from itertools import combinations_with_replacement

    neutral = support[:15, :]
    basis = neutral[:13, :]
    dual = basis.T*(basis*basis.T).inv()
    kernel = neutral.T.nullspace()
    assert all(v[4] == 0 for v in kernel)
    positive = kernel[0]+3*kernel[1]
    assert all(positive[i] > 0 for i in range(15) if i != 4)
    assert all(v.is_integer for vector in kernel for v in vector)
    assert neutral.T.rref()[1] == tuple(range(13))

    # Group all weak sums by their residual outside the neutral span.
    # Within each coset, slot 4 is the only sign constraint.
    def key(row, coeff):
        return tuple(row-coeff*basis), tuple(c % 1 for c in coeff)

    sums = {}
    for degree in range(7):
        for ins in combinations_with_replacement(range(15, 19), degree):
            row = sum((support.row(k) for k in ins), sp.zeros(1, p.cols))
            coeff = row*dual
            sums.setdefault(key(row, coeff), []).append((degree, coeff[4]))
    edges = {}
    positive_rows, negative_rows = [
        [i for i, (a, b, w, y) in enumerate(labels) if not a and not b and 3*w+y == q]
        for q in (2, -2)
    ]
    for i in positive_rows:
        for j in negative_rows:
            row = -p.row(i)-p.row(j)
            coeff = row*dual
            for degree, required in sums.get(key(row, coeff), []):
                if coeff[4] >= required:
                    edges[i, j] = degree
                    break
    return edges


def _check_isolated_pair(p, support, fields, selected, pair):
    """R021. An affine degree certificate and a right-root witness at degree 27."""
    from strings4d.a8_balance import right_sums
    from strings4d.a8_masses import h_total

    first = (2, 0, 0, 1, 0, 2, 0, 1, 0, 3, 2, 1, 0, 0, 2, 2, 2, 2, 0)
    second = (3, 1, 1, 1, 0, 2, 0, 0, 0, 3, 2, 1, 1, 1, 3, 2, 2, 2, 0)
    # Differences between solutions lie in this kernel. The four named
    # multiplicities determine a solution, and raising any costs at least five.
    slots = [13, 4, 18, 6]
    kernel = sp.Matrix.hstack(*support.T.nullspace())
    free = kernel[slots, :]
    assert free.shape == (4, 4) and free.det() != 0
    assert sp.ones(1, 19)*kernel == sp.Matrix([[5, 5, 8, 10]])*free
    assert all(first[k] == 0 for k in slots)

    def required(counts, degree, expected_h):
        assert min(counts) >= 0 and sum(counts[15:]) == 6
        assert not any(sp.Matrix([counts])*support + p.row(pair[0]) + p.row(pair[1]))
        term = [fields[i] for i in pair]
        for i, n in zip(selected, counts, strict=True):
            term.extend([fields[i]]*n)
        assert len(term) == degree and h_total(*term) == expected_h
        return tuple(-sum(row) for row in zip(*(f.right for f in term), strict=True))

    need = required(first, 22, (10, 6, 6))
    roots = [right_sums(e) for e in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]
    # Linear functional on the A2 coordinates in Cartesian sixths.
    assert [max(r[2]-r[0] for r in plane) for plane in roots] == [0, 6, 0]
    assert need[2]-need[0] == 36 > 5*6

    need = required(second, 27, (11, 8, 8))
    # Counts in lexicographic root order for each plane.
    witness = [(0, 0, 3, 5, 2), (2, 2, 0, 0, 0, 3, 0), (6, 0, 0, 0, 0, 1)]
    assert [sum(row) for row in witness] == [10, 7, 7]
    total = sp.zeros(1, 7)
    for plane, counts in zip(roots, witness, strict=True):
        assert len(plane) == len(counts) and min(counts) >= 0
        total += sp.Matrix([counts])*sp.Matrix(sorted(plane))
    assert tuple(total) == need
    term = [fields[i] for i in pair]
    term.extend(fields[i] for i, n in zip(selected, second, strict=True) for _ in range(n))
    _check_picture_surplus(term, need)


def _check_picture_surplus(term, need):
    """R035: one root multiset works after removing any three positions."""
    from strings4d.a8_balance import current_roots

    counts = ((5, 1, 4, 0, 0), (3, 3, 1), (0, 0, 2, 0, 2, 3))
    assert len(term) == 27 and tuple(map(sum, counts)) == (10, 7, 7)
    total = sp.zeros(1, 7)
    subsets = [(0, 0)]
    for plane, row in enumerate(counts):
        roots = current_roots(plane)
        total += sp.Matrix([row])*sp.Matrix(roots)
        for root, copies in zip(roots, row, strict=True):
            if not copies:
                continue
            available = sum(
                1 << j for j, v in enumerate(term)
                if sum(x*y for x, y in zip(root, v.right, strict=True)) == 36*(v.scalar_h[plane]-1)
            )
            # Identical copies share all neighbours, so taking all is worst.
            subsets += [(mask | available, n+copies) for mask, n in subsets]
    assert tuple(total) == need
    assert len(subsets) == 2**9
    assert min(mask.bit_count()-n for mask, n in subsets if n) == 3


def _check_neutral_swap(p, selected, support):
    """R022. The only possible replacements by sign force a zero sum of three slots."""
    from strings4d.a8_family import family_currents

    currents = family_currents(0).col_join(family_currents(1).row(2))
    unused = [i for i, row in enumerate((p*currents.T).tolist())
              if not any(row) and i not in selected]
    assert len(unused) == 59
    basis = support[list(support.T.rref()[1]), :]
    dual = basis.T*(basis*basis.T).inv()
    projection = support*dual[:, 0]
    assert projection == sp.eye(19).col(0)-sp.eye(19).col(14)
    # A single new row outside the span would have to carry zero coefficient.
    coords = p[unused, :]*dual
    residual = p[unused, :]-coords*basis
    inside = [i for i in range(len(unused)) if not any(residual.row(i))]
    assert Counter(coords[i, 0] for i in inside) == {-1: 1, 0: 17, 1: 1}
    for slot, sign in ((0, 1), (14, -1)):
        replacement, = [unused[i] for i in inside if coords[i, 0] == sign]
        swapped = support.copy()
        swapped[slot, :] = p.row(replacement)
        kernel = sp.Matrix.hstack(*swapped.T.nullspace())
        assert not any(kernel.row(1)+kernel.row(3)+kernel.row(4))


def _check_double_swaps(p, fields, selected, charged, colour_pair):
    from strings4d.a8_balance import pairing_deficit, source_counts
    from strings4d.a8_family import family_currents, singlet_momenta
    from strings4d.a8_light import double_swaps

    currents = family_currents(0).col_join(family_currents(1).row(2))
    unused = sorted((i for i, row in enumerate((p*currents.T).tolist())
                     if not any(row) and i not in selected), key=lambda i: tuple(p.row(i)))
    fixed = [i for k, i in enumerate(selected) if k not in (0, 14)]
    assert len(unused) == 59 and p[fixed, :].rank() == 14
    four = singlet_momenta()
    assert all(row in p[fixed, :].tolist() for row in four.tolist())
    baseline = source_counts(p, fields, fixed, colour_pair)
    assert not any(baseline[d, "right"] for d in range(3, 10))
    counts, pairs = double_swaps(p, fixed, unused, sp.ones(1, 4)*four)
    assert counts == [227, 67, 8, 4]
    # The last two coefficients apply to the variable field and slot 37.
    certificates = {
        26: (1, 1, 4, 1, 2, 1, 4, 1, 3, 8, 4, 1, 1, 1, 1, 2, 1, 6, 3),
        28: (1, 1, 4, 1, 8, 1, 10, 1, 9, 8, 4, 1, 1, 1, 1, 8, 7, 6, 3),
        34: (1, 1, 4, 1, 8, 1, 4, 1, 3, 8, 4, 1, 1, 1, 1, 2, 1, 6, 3),
        35: (1, 1, 4, 1, 8, 1, 4, 1, 3, 2, 4, 1, 1, 1, 1, 2, 1, 6, 3),
    }
    assert pairs == [(i, 37) for i in certificates]
    for i, j in pairs:
        active = fixed+[unused[i], unused[j]]
        u = p[active, :]
        balance = certificates[i]
        assert u.rank() == 14 and min(balance) > 0 and not any(sp.Matrix([balance])*u)
        assert pairing_deficit(p[charged, :], u) == (0, 0)
        witnesses = []
        degree = 8 if i == 28 else 3
        source_counts(p, fields, active, colour_pair, max_degree=degree, witnesses=witnesses)
        assert len(witnesses) == (3 if i == 28 else 2)
        assert len({target for _, target in witnesses}) == len(witnesses)
        assert all(len(ins)+1 == degree and unused[i] in ins for ins, _ in witnesses)

    # R024: existence only, without classifying all three-field additions.
    examples = {
        (6, 54, 28): (1, 1, 1, 1, 5, 1, 10, 1, 6, 5, 1, 1, 1, 1, 1, 8, 7, 3, 3, 6),
        (20, 42, 28): (1, 1, 1, 1, 5, 1, 10, 1, 9, 5, 1, 1, 1, 1, 1, 8, 7, 3, 3, 3),
    }
    for triple, balance in examples.items():
        active = fixed+[unused[i] for i in triple]
        u = p[active, :]
        assert u.rank() == 15 and min(balance) > 0 and not any(sp.Matrix([balance])*u)
        assert pairing_deficit(p[charged, :], u) == (0, 0)
        witnesses = []
        counts = source_counts(p, fields, active, colour_pair, witnesses=witnesses)
        _check_triple_costs(p, fixed, active, witnesses, triple, fields)
        assert [counts[d, "right"] for d in range(3, 10)] == [0, 0, 0, 0, 0, 0, 13]
        assert counts[9, "pair_H"] == 1 and counts[9, "pair_right"] == 0


def _check_triple_costs(p, fixed, active, witnesses, triple, fields):
    import networkx as nx

    from strings4d.a8_family import family_currents
    from strings4d.a8_light import triple_third_costs

    ranks, total, internal = {
        (6, 54, 28): ([17, 19, 25, 27], 22, 8),
        (20, 42, 28): ([18, 20, 24, 26, 27], 20, 9),
    }[triple]
    assert len({target for _, target in witnesses}) == 13
    assert not set.intersection(*(set(ins) for ins, _ in witnesses))
    terms = Counter(tuple(sorted((*ins, target))) for ins, target in witnesses)
    assert sorted(terms.values()) == [1]*(13-internal)+[internal]
    term, = [term for term in terms if set(term) <= set(active)]
    assert len(set(term)) == terms[term] == internal
    assert _picture_profile(fields, witnesses) == (13-internal, 1)
    assert not _passes_pictures([fields[i] for i in term])

    # Move the three new neutral fields before the four weak fields.
    order = fixed[:13]+active[-3:]+fixed[13:]
    labels = (p*family_currents(0).T).tolist()
    edges = triple_third_costs(p, labels, p[order, :])
    graph = nx.Graph()
    for limit, rank in enumerate(ranks):
        graph.add_weighted_edges_from((i, j, w) for (i, j), w in edges.items() if w == limit)
        assert len(nx.max_weight_matching(graph, maxcardinality=True)) == rank
    graph.add_weighted_edges_from((i, j, w) for (i, j), w in edges.items())
    pairs = nx.min_weight_matching(graph)
    assert len(pairs) == 27 and sum(graph[i][j]["weight"] for i, j in pairs) == total


def _picture_profile(fields, witnesses):
    """Count distinct surviving and rejected monomials, not derivatives."""
    terms = {tuple(sorted((*ins, target))) for ins, target in witnesses}
    passed = sum(_passes_pictures([fields[i] for i in term]) for term in terms)
    return passed, len(terms)-passed


def _passes_pictures(term):
    from itertools import combinations

    from strings4d.a8_balance import picture_masks
    from strings4d.a8_masses import h_total
    from strings4d.class_v_sources import factor_allowed

    assert len(term) == 9
    masks = picture_masks(term)
    if factor_allowed(term):
        assert masks == {sum(1 << i for i in subset) for subset in combinations(range(9), 6)}
        return True
    assert not masks
    assert h_total(*term) == (5, 2, 2)
    assert not any(sum(v.right[i] for v in term) for i in range(3))
    return False
