"""Rigid Z6-II models are non-chiral (evidence and the symmetry behind it).

opus-5.5-high, 2026-12-14; notes/d4-rigidity.md section 5. A rigid model (g trivial on the left
current algebra, Z6-II on the right) has the automorphism tau = (-1 on the left, -u on the right)
with u w u^-1 = w^-1, det u = +1, u trivial on the discriminant: tau maps g to g^-1, keeps 4D
chirality and flips every gauge charge, so the massless spectrum is vector-like (up to the lift
of tau to the vertex algebra). Checked here: u exists for both right twists used in the repo, and
the rigid A8^3 lattice model with no shift and with an order-3 central shift is non-chiral (the
exhaustive scan of all 26 order-3 central shifts, ~1 min each, lives in agents/opus-5.5-high/).
"""

import sys
from collections import Counter
from pathlib import Path

import sympy as sp

from strings4d.leech import short_vectors
from strings4d.leech_plane import right_lattice
from strings4d.niemeier_e6 import E6_CARTAN, simple_reflection, weyl_class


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


def _rigid_fields(a):
    sys.path.insert(0, str(Path(__file__).parent))
    import test_a8_colour_dynamics as cd
    from strings4d.niemeier_a8 import ComponentCycle, FrameAction
    from strings4d.niemeier_a8_model import GluedModelA8
    from strings4d.niemeier_e6_shift import shift_counts
    from strings4d.z6ii_flat import left_handed_with_r

    sf, _ = cd._model()

    class InnerModel(GluedModelA8):
        @property
        def element(self):
            return self.action()[:24, :24]

    m = sf.m
    sh = InnerModel(m.ku, m.kw, FrameAction(1, (ComponentCycle(1, (1,) * 9),) * 3))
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
