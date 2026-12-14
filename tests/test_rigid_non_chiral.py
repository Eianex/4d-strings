"""Rigid Z6-II models are non-chiral (evidence and the symmetry behind it).

opus-5.5-high, 2026-12-14; notes/d4-rigidity.md section 5. A rigid model (g trivial on the left
current algebra, Z6-II on the right) has the automorphism tau = (-1 on the left, -u on the right)
with u w u^-1 = w^-1, det u = +1, u trivial on the discriminant: tau maps g to g^-1, keeps 4D
chirality and flips every gauge charge, so the massless spectrum is vector-like (up to the lift
of tau to the vertex algebra). Checked here: u exists for both right twists used in the repo, and
the rigid A8^3 lattice model with no shift, with an order-3 and with an order-2 central shift is
non-chiral. The slow test (STRINGS4D_SLOW=1, ~40 min) rebuilds the group of central shifts mod 6
(order 864 = 32 x 27) and checks every shift of order 2 or 3; the order-6 scan lives in
agents/opus-5.5-high/rigid/.
"""

import os
import sys
from collections import Counter
from pathlib import Path

import pytest
import sympy as sp

from strings4d.leech import short_vectors
from strings4d.leech_plane import right_lattice
from strings4d.niemeier_e6 import E6_CARTAN, simple_reflection, weyl_class

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"


def _find_u(w, gens, gram, depth):
    winv = w.inv()
    seen = {tuple(sp.eye(w.rows))}
    frontier = [sp.eye(w.rows)]
    for _ in range(depth):
        nxt = []
        for u in frontier:
            for g in gens:
                v = u * g
                if tuple(v) in seen:
                    continue
                seen.add(tuple(v))
                nxt.append(v)
                if v.det() == 1 and v * w * v.inv() == winv:
                    assert v * gram * v.T == gram
                    return v
        frontier = nxt
    return None


def test_inverting_symmetry_exists_for_both_right_twists():
    w = weyl_class("A5xA1")
    assert _find_u(w, [simple_reflection(i) for i in range(6)], E6_CARTAN, 10) is not None
    gn, th = right_lattice()
    roots = [sp.Matrix([z]) for z in short_vectors(gn.tolist(), 2.0) if any(z)]
    roots = [a for a in roots if (a * gn * a.T)[0] == 2]
    gens = [sp.eye(gn.rows) - gn * a.T * a for a in roots]
    assert len(roots) == 30
    assert _find_u(th, gens, gn, 8) is not None


def _rigid_model():
    sys.path.insert(0, str(Path(__file__).parent))
    import test_a8_colour_dynamics as cd
    from strings4d.niemeier_a8 import ComponentCycle, FrameAction
    from strings4d.niemeier_a8_model import GluedModelA8

    sf, _ = cd._model()

    class InnerModel(GluedModelA8):
        @property
        def element(self):
            return self.action()[:24, :24]

    m = sf.m
    return m, InnerModel(m.ku, m.kw, FrameAction(1, (ComponentCycle(1, (1,) * 9),) * 3))


def _rigid_fields(a):
    from strings4d.niemeier_e6_shift import shift_counts
    from strings4d.z6ii_flat import left_handed_with_r

    _, sh = _rigid_model()
    return left_handed_with_r({k: shift_counts(sh, a, k) for k in (1, 2, 3)})


def _vector_like(fields):
    qs = Counter(tuple(q) for q, _, _ in fields)
    return all(n == qs.get(tuple(-x for x in q), 0) for q, n in qs.items())


def test_rigid_a8_lattice_models_are_non_chiral():
    fields = _rigid_fields((0,) * 22)
    assert Counter(tw for _, tw, _ in fields) == {1: 109, 2: 109, 3: 109}
    assert _vector_like(fields)
    a3 = (0,) * 17 + (2, 0, 0, 4, 0)  # an order-3 central shift (S.alpha integral on all roots)
    fields = _rigid_fields(a3)
    assert len(fields) == 327 and _vector_like(fields)
    a2 = (0,) * 10 + (3, 3, 0, 3, 0, 3) + (0,) * 6  # an order-2 central shift
    fields = _rigid_fields(a2)
    assert Counter(tw for _, tw, _ in fields) == {1: 204, 2: 109, 3: 204}
    assert _vector_like(fields)


def _central_shifts():
    """The group of central shifts mod 6 (S.alpha integral on every root of the rigid model)."""
    from strings4d.lattice_lift import integer_kernel
    from strings4d.niemeier_a8_model import ORTHO, roots_orthogonal
    from strings4d.z6ii_chirality import invariant_basis

    m, sh = _rigid_model()
    b1, _ = invariant_basis(sh, 1)
    B = b1[:, :24] * ORTHO
    E = sp.eye(27)
    R = sp.Matrix.hstack(*[B * (E.row(i) - E.row(j)).T for i, j in roots_orthogonal(m.ku, m.kw)]).T
    ker = integer_kernel(sp.Matrix.vstack(R.T, 6 * sp.eye(R.rows)))
    gens = [tuple(int(x) % 6 for x in r[: R.cols]) for r in ker.tolist()]
    group, frontier = {(0,) * R.cols}, [(0,) * R.cols]
    while frontier:
        nxt = []
        for x in frontier:
            for g in gens:
                y = tuple((a + b) % 6 for a, b in zip(x, g, strict=True))
                if y not in group:
                    group.add(y)
                    nxt.append(y)
        frontier = nxt
    for a in group:
        assert all(x % 1 == 0 for x in R * sp.Matrix(a) / 6)
    return group


@pytest.mark.skipif(not SLOW, reason="slow; set STRINGS4D_SLOW=1")
def test_every_central_shift_of_order_2_or_3_is_non_chiral():
    group = _central_shifts()
    assert len(group) == 864
    order2 = [a for a in group if any(a) and all(x % 3 == 0 for x in a)]
    order3 = [a for a in group if any(a) and all(x % 2 == 0 for x in a)]
    assert (len(order2), len(order3)) == (31, 26)
    for a in order2 + order3:
        assert _vector_like(_rigid_fields(a)), a


def test_inverting_symmetry_lifts_with_a_minus_sign_on_spinors():
    """u w u^-1 = w^-1 lifts to Spin(6) as u~ w~ u~^-1 = -w~^-1 (notes/d4-rigidity.md section 5).
    Conjugation keeps the phases of w~ on the internal spinors of one 4D helicity; they match those
    of -w~^-1 and not those of w~^-1. So tau maps g to (-1)^F g^-1."""
    from fractions import Fraction as Fr
    from itertools import product

    from strings4d.z6ii_g3 import TWIST

    v = TWIST[1:]
    half = (Fr(1, 2), Fr(-1, 2))
    spinors = [s for s in product(half, repeat=3) if sum(x < 0 for x in s) % 2 == 0]

    def phases(sign, shift):
        dots = [sum(a * b for a, b in zip(s, v, strict=True)) for s in spinors]
        return Counter((sign * d + shift) % 1 for d in dots)

    w, w_inv, minus_w_inv = phases(1, 0), phases(-1, 0), phases(-1, Fr(1, 2))
    assert w != w_inv and w == minus_w_inv
