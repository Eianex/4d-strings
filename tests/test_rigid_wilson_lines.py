"""Discrete Wilson lines of the rigid Z6-II models (notes/rigid-wilson-lines.md).

opus-5.5-high (subagent), 2026-12-15. Exact arithmetic except where a float is only used to pick
a generic chamber. About one minute.

1. The Wilson-line group. A right translation mu commutes with g = (s; theta) modulo the lattice iff
   (1 - theta) mu ∈ N; the classes form N*/N ≅ N/(1 - theta)N ≅ Z3 x Z2^2: one order-3 Wilson line
   (A2, the Phi3 plane) and two of order 2 (the -1 plane in D4), none on the Phi6 plane.
2. In a rigid model these Wilson lines are the glue I*/I ≅ N*/N of the Narain lattice: they are
   fixed by Gamma. A new Wilson-line background is a new left lattice I = F^perp, F ≅ A2(2), in a
   Niemeier lattice; the gluing is unique up to the centraliser of theta, which realises all of
   O(q_N) (order 12). A2(2) is the only rank-2 even lattice that glues.
3. No Wilson line (E8^3, F inside one E8): I = E8 + E8 + D4 + A2 has no nontrivial central shift,
   so the rigid model is the unshifted, non-chiral one. No plane of E8^3 gives an order-6 class.
4. The repository's A8^3 model is one Wilson-line background among many (same I, 72 central classes,
   12 level-matched order-6 classes up to sign).
5. A new background from N(E6^4): gauge group E6 x SO(10) x SU(5)^2 x U(1)^3 and, with an order-6
   central shift, net chiral content 4 x 27 of E6 (four E6 families), anomaly free.
"""

from collections import Counter
from fractions import Fraction

import numpy as np
import pytest
import sympy as sp

import strings4d.rigid_wilson_lines as W

_E8_PLANES = {
    "E8 E8 D4 A2": ((0,) * 16 + (-3, -5, -6, -9, -7, -6, -4, -2),
                    (0,) * 17 + (1, 0, 0, -1, 0, 0, 0)),
    "E8 E7 D6": ((0,) * 16 + (-3, -5, -6, -9, -7, -6, -4, -2),
                 (0,) * 8 + (-2, -3, -4, -6, -5, -4, -3, -2, 1, 2, 2, 3, 2, 2, 1, 0)),
    "E7 E7 E7": ((0,) * 8 + (-2, -3, -4, -6, -5, -4, -3, -2) * 2,
                 (-2, -3, -4, -6, -5, -4, -3, -2, 2, 3, 4, 6, 5, 4, 3, 2) + (0,) * 8),
    "E8 E6 E6": ((0,) * 8 + (-2, -3, -4, -6, -5, -4, -3, -2) * 2,
                 (0,) * 15 + (1,) + (0,) * 7 + (1,)),
}

_T = Fraction
_E6_U = (0,) * 13 + (1,) + (0,) * 5 + (1, 0, 0, 0, 0)
_E6_W = tuple(_T(x) for x in ("-4/3", "-1", "-5/3", "-2", "-4/3", "-2/3", "0", "0", "0", "0", "0",
                              "0", "-1/3", "0", "1/3", "1", "2/3", "1/3", "-1/3", "0", "1/3", "1",
                              "2/3", "1/3"))
_E6_SHIFT = (0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 4, 0, 0, 4, 2, 0, 0, 0, 0, 0, 0)


def _classes(name, m):
    _, g1 = W.invariant_data(m)
    reps = W.central_shift_classes(W.root_charges(name, m), g1)
    o6 = [a for a in reps if W.order(a, g1) == 6 and W.level_matched(a, g1)]
    return g1, reps, o6, W.classes_up_to_sign(o6, g1)


def test_wilson_line_group_is_z3_times_z2_squared():
    smith = W.wilson_line_group()
    assert smith == {"N": [1, 1, 1, 1, 2, 6], "A2": [1, 3], "D4": [1, 1, 2, 2]}
    assert W.one_minus_theta_maps_dual_onto_lattice()      # (1 - theta) N* = N
    gn, th = W.right_lattice()
    assert abs(gn.det()) == 12                               # |N*/N| = |N/(1 - theta)N| = 12
    assert (sp.eye(6) - th).det() != 0                       # right shifts are conjugate to zero


def test_glue_is_unique_and_a2_2_is_the_only_partner():
    cent, image, disc = W.theta_centraliser_on_discriminant()
    assert (image, disc) == (12, 12) and cent > 0            # C(theta) -> O(q_N) is onto
    gn, _ = W.right_lattice()
    assert W.find_anti_isometry(sp.Matrix([[4, -2], [-2, 4]]), gn) is not None
    assert W.find_anti_isometry(sp.Matrix([[2, 0], [0, 6]]), gn) is None
    # every even positive binary form of determinant 12 is one of these two up to GL(2, Z)
    forms = {(2 * a, b, 2 * c) for a in range(1, 4) for c in range(a, 7) for b in range(0, a + 1)
             if 4 * a * c - b * b == 12}
    assert forms == {(2, 0, 6), (4, 2, 4)}


def test_no_wilson_line_lattice_is_non_chiral_and_e8_cubed_has_no_order_6_class():
    for dyn, (u, w) in _E8_PLANES.items():
        m = W.model("E8^3", u, w)
        assert m.is_even_unimodular() and m.preserved()
        assert " ".join(W.dynkin("E8^3", m)) == dyn
        g1, reps, o6, _ = _classes("E8^3", m)
        assert abs(g1.det()) == 12 and not o6
        if dyn == "E8 E8 D4 A2":
            assert reps == [(0,) * 22]                       # only the unshifted model


def test_the_a8_model_is_one_wilson_line_background():
    from test_rigid_non_chiral import _rigid_model

    m0, sh = _rigid_model()
    basis, form = W.lattice("A8^3")
    m = W.RigidModel(basis, form, m0.ku, m0.kw)
    b1, g1 = W.invariant_data(m)
    assert (b1, g1) == W.invariant_data(sh)
    assert W.dynkin("A8^3", m) == ["A6", "A5", "A5", "A1", "A1", "A1"]
    _, reps, o6, o6s = _classes("A8^3", m)
    assert (len(reps), len(o6), len(o6s)) == (72, 24, 12)
    from strings4d.niemeier_e6_shift import nsv_shift

    assert nsv_shift(m, 1) == 1                            # one "fixed point" = 12 glue cosets
    assert Counter(W.order(a, g1) for a in reps) == {1: 1, 2: 7, 3: 8, 6: 56}


def _component(rq, gi, size):
    """Indices of the roots of a simple factor with `size` roots (first one found)."""
    adj = np.abs(rq @ gi @ rq.T) > 1e-9
    for s in range(len(rq)):
        comp, todo = {s}, [s]
        while todo:
            x = todo.pop()
            for y in np.nonzero(adj[x])[0]:
                if int(y) not in comp:
                    comp.add(int(y))
                    todo.append(int(y))
        if len(comp) == size:
            return sorted(comp)
    raise AssertionError(size)


def _net_dominant(fields, m, name, factor_size):
    """{Dynkin labels: n} of the net chiral weights on the simple factor with factor_size roots."""
    _, g1 = W.invariant_data(m)
    gi = np.array([[float(x) for x in r] for r in g1.inv().tolist()])
    rq = np.array([[float(x) for x in r] for r in W.root_charges(name, m).tolist()])
    best = _component(rq, gi, factor_size)
    rs = rq[best]
    f = np.random.default_rng(1).normal(size=rs.shape[1])
    pos = rs[rs @ gi @ f > 0]
    keys = {tuple(np.round(p, 6)) for p in pos}
    simple = [p for p in pos if not any(tuple(np.round(p - q, 6)) in keys for q in pos)]
    net = Counter()
    for q, _, _ in fields:
        net[tuple(q)] += 1
        net[tuple(-x for x in q)] -= 1
    dom = Counter()
    for q, n in net.items():
        qa = np.array([float(x) for x in q])
        lab = tuple(int(round(x)) for x in np.array(simple) @ gi @ qa)
        if n > 0 and any(lab) and all(x >= 0 for x in lab):
            dom[lab] += n
    return len(simple), dom


def test_an_e6_wilson_line_background_gives_four_e6_families():
    m = W.model("E6^4", _E6_U, _E6_W)
    assert m.is_even_unimodular() and m.preserved()
    assert W.dynkin("E6^4", m) == ["E6", "D5", "A4", "A4"]   # E6 x SO(10) x SU(5)^2 x U(1)^3
    g1, reps, o6, o6s = _classes("E6^4", m)
    assert (len(reps), len(o6s)) == (18, 1) and o6s == [_E6_SHIFT]
    fields = W.fields(m, _E6_SHIFT)
    assert len(fields) == 248 and Counter(t for _, t, _ in fields) == {1: 54, 3: 194}
    assert W.chiral_weights(fields) == 108
    assert sum(sum(sp.Rational(q[i]) for q, _, _ in fields) != 0 for i in range(22)) == 0
    assert W.green_schwarz_ok(fields, g1)                    # here: T = 0, no anomalous U(1)
    rank, dom = _net_dominant(fields, m, "E6^4", 72)
    assert rank == 6 and len(dom) == 1 and sum(dom.values()) == 4  # net 4 x 27 (one highest weight)
    (lab,) = dom
    assert sorted(lab) == [0, 0, 0, 0, 0, 1]
    # every E6-charged massless field is one of these 108 weights: four 27s and no 27bar. For a
    # hypercharge inside E6 the Y = 0 Standard-Model singlets of a 27 are two weights c1, c2 (never
    # opposite), so h = c1 + c2 is a Cartan generator positive on them and zero on E6 singlets: with
    # no Fayet-Iliopoulos term, D_h = 0 switches every 27 vev off and E6 stays unbroken.
    _, g1 = W.invariant_data(m)
    gi = np.array([[float(x) for x in r] for r in g1.inv().tolist()])
    rq = np.array([[float(x) for x in r] for r in W.root_charges("E6^4", m).tolist()])
    qs = np.array([[float(x) for x in q] for q, _, _ in fields])
    e6 = rq[_component(rq, gi, 72)]
    assert int(np.any(np.abs(qs @ gi @ e6.T) > 1e-9, axis=1).sum()) == 108


@pytest.mark.parametrize("name", ["E8^3"])
def test_lattice_helpers(name):
    basis, form = W.lattice(name)
    assert abs((basis * form * basis.T).det()) == 1
    assert len(W.roots_of(name)) == 720
