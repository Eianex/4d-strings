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

import functools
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


def _level_matched(a) -> bool:
    """Vafa's condition for the central shift s = a/6 (I-coordinates, Gram g1) commuting with the
    order-6 element: N s^2 / 2 in Z with N = 6, i.e. a.g1.a = 0 mod 12 (the unshifted model is
    level matched)."""
    from strings4d.z6ii_chirality import invariant_basis

    _, sh = _rigid_model()
    _, g1 = invariant_basis(sh, 1)
    v = sp.Matrix(a)
    return (v.T * g1 * v)[0] % 12 == 0


@functools.lru_cache(maxsize=4)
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
    assert _level_matched(a3) and _level_matched(a2)
    fields = _rigid_fields(a2)
    assert Counter(tw for _, tw, _ in fields) == {1: 204, 2: 109, 3: 204}
    assert _vector_like(fields)


def _root_charges():
    """Charges (pairings with the invariant basis) of the gauge roots of the rigid model."""
    from strings4d.niemeier_a8_model import ORTHO, roots_orthogonal
    from strings4d.z6ii_chirality import invariant_basis

    m, sh = _rigid_model()
    b1, _ = invariant_basis(sh, 1)
    B = b1[:, :24] * ORTHO
    E = sp.eye(27)
    cols = [B * (E.row(i) - E.row(j)).T for i, j in roots_orthogonal(m.ku, m.kw)]
    return sp.Matrix.hstack(*cols).T


def _central_shifts():
    """The group of central shifts mod 6 (S.alpha integral on every root of the rigid model)."""
    from strings4d.lattice_lift import integer_kernel

    R = _root_charges()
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
def test_every_level_matched_central_shift_of_order_2_or_3_is_non_chiral():
    group = _central_shifts()
    assert len(group) == 864
    order2 = [a for a in group if any(a) and all(x % 3 == 0 for x in a)]
    order3 = [a for a in group if any(a) and all(x % 2 == 0 for x in a)]
    assert (len(order2), len(order3)) == (31, 26)
    order2 = [a for a in order2 if _level_matched(a)]
    order3 = [a for a in order3 if _level_matched(a)]
    assert (len(order2), len(order3)) == (15, 26)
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


def test_an_order_6_central_shift_gives_a_chiral_anomaly_free_rigid_model():
    """R016. The rigid model keeps SU(7) x SU(6)^2 x SU(2)^3 x U(1)^3 (19 simple roots, rank 22).
    With this central shift of order 6 its massless spectrum is chiral under the non-abelian
    factors: 168 chiral weights in six multiplets (6, 6, 36, 36, 42, 42 weights), with vanishing
    cubic and mixed-gravitational anomaly tensors (no anomalous U(1)) and no gauge-neutral
    twisted field (no twisted modulus)."""
    import numpy as np

    R = _root_charges()
    a = (0, 0, 0, 3) + (0,) * 7 + (1, 2, 3, 4, 5, 0, 0, 2, 0, 2, 0)
    assert all(x % 6 == 0 for x in R * sp.Matrix(a))  # central: S.alpha integral on every root
    assert _level_matched(a)
    fields = _rigid_fields(a)
    assert len(fields) == 288
    assert all(any(q) for q, _, _ in fields)  # no gauge-neutral twisted field
    Q = np.array([[float(x) for x in q] for q, _, _ in fields])
    assert abs(np.einsum("ni,nj,nk->ijk", Q, Q, Q)).max() < 1e-6
    assert abs(Q.sum(0)).max() < 1e-6
    qs = Counter(tuple(q) for q, _, _ in fields)
    chiral = {q for q, n in qs.items() if n > qs.get(tuple(-x for x in q), 0)}
    assert len(chiral) == 168
    roots = {tuple(R.row(i)) for i in range(R.rows)}
    roots |= {tuple(-x for x in r) for r in roots}
    parent = {q: q for q in chiral}

    def find(q):
        while parent[q] != q:
            q = parent[q]
        return q

    for q in chiral:
        for r in roots:
            p = tuple(x + y for x, y in zip(q, r, strict=True))
            if p in chiral:
                parent[find(q)] = find(p)
    sizes = sorted(Counter(find(q) for q in chiral).values())
    assert sizes == [6, 6, 36, 36, 42, 42]


def test_a_central_shift_that_fails_level_matching_gives_an_anomalous_spectrum():
    """Control for R016: for the central shifts of order 6 with a.g1.a != 0 mod 12 the projection
    formula still returns integers, but the result is not a consistent model. Here: 104 fields,
    all unpaired, with a cubic anomaly tensor that is not of Green-Schwarz form."""
    import numpy as np

    from strings4d.z6ii_chirality import invariant_basis

    a = (2, 4, 2, 2, 4) + (0,) * 6 + (1, 2, 3, 4, 5, 0, 2, 1, 4, 4, 0)
    assert not _level_matched(a)
    fields = _rigid_fields(a)
    assert len(fields) == 104
    Q = np.array([[float(x) for x in q] for q, _, _ in fields])
    T = np.einsum("ni,nj,nk->ijk", Q, Q, Q)
    L = Q.sum(0)
    _, sh = _rigid_model()
    G = np.array(invariant_basis(sh, 1)[1].tolist(), dtype=float)
    gs = sum(np.einsum(f, L, G) for f in ("i,jk->ijk", "j,ik->ijk", "k,ij->ijk")) / 12
    assert abs(T - gs).max() > 1.0


def test_a_green_schwarz_class_is_consistent():
    """R016, class V of notes/d4-rigidity.md section 6: a level-matched central shift of order 6
    with 420 massless twisted fields, 240 chiral weights and one anomalous U(1). The cubic anomaly
    tensor is exactly of Green-Schwarz form T(x) = L(x)|x|^2/4 with L = sum of the charges."""
    import numpy as np

    from strings4d.z6ii_chirality import invariant_basis

    a = (2, 4, 2, 5, 4) + (0,) * 6 + (1, 2, 3, 4, 5, 0, 0, 1, 4, 0, 0)
    assert _level_matched(a)
    fields = _rigid_fields(a)
    assert len(fields) == 420
    qs = Counter(tuple(q) for q, _, _ in fields)
    excess = [n - qs.get(tuple(-x for x in q), 0) for q, n in qs.items()]
    assert sum(e for e in excess if e > 0) == 240
    Q = np.array([[float(x) for x in q] for q, _, _ in fields])
    T = np.einsum("ni,nj,nk->ijk", Q, Q, Q)
    L = Q.sum(0)
    _, sh = _rigid_model()
    G = np.array(invariant_basis(sh, 1)[1].tolist(), dtype=float)
    gs = sum(np.einsum(f, L, G) for f in ("i,jk->ijk", "j,ik->ijk", "k,ij->ijk")) / 12
    assert abs(L).max() > 1.0  # an anomalous U(1)
    assert abs(T - gs).max() < 1e-6


# R020: a D-flat vacuum of class V that cancels the Fayet-Iliopoulos term (vev weights, charges)
_SU5_VACUUM = [
    tuple(sp.Rational(x) for x in row.split())
    for row in (
        "0 0 -5/3 0 0 -1 0 0 0 1 0 0 0 0 0 10/3 -2 -44 122/3 0 -33 0",
        "0 0 -5/6 -1 1/2 0 0 0 0 -1 0 0 0 0 0 -10/3 1/2 24 -62/3 0 10 0",
        "0 0 -1/3 1 -2 0 0 0 0 0 1 0 0 0 0 2/3 -1 -22 64/3 0 -17 0",
        "0 0 1/3 0 0 0 0 0 0 0 -1 0 0 0 0 10/3 -1 -34 92/3 0 -18 0",
        "0 0 2/3 1 0 0 0 0 0 0 0 0 0 0 0 14/3 -1 -32 82/3 0 -18 0",
        "0 0 4/3 0 -2 1 0 0 0 0 0 0 0 0 0 -2/3 0 -2 8/3 0 -1 0",
        "0 0 13/6 1 -3/2 1 0 0 0 0 0 0 0 0 0 -10/3 3/2 32 -86/3 0 24 0",
    )
]
_SU5_WEIGHTS = (42, 42, 6, 6, 6, 12, 30)  # |vev|^2 ratios (the unique solution)


def test_a_fayet_iliopoulos_vacuum_leaves_two_su5_families():
    """R025. Class V (420 fields, one Green-Schwarz U(1)). Vevs on seven weights with |vev|^2 in the
    ratios 42 : 42 : 6 : 6 : 6 : 12 : 30 (the unique solution) cancel the FI term (sum w q = -L) and
    every D-term: the Cartan D-terms by construction, the others because no two vev weights differ
    by a root. Exact arithmetic: SU(7) -> SU(5), SU(2)^3 broken, both SU(6) unbroken; the unbroken
    group is SU(5) x SU(6)^2 x U(1) (80 roots, rank 15). The whole net chiral content is two 10s and
    two 5-dimensional multiplets of SU(5), singlets of both SU(6): SU(5) anomaly cancellation makes
    them 2 x (10 + 5bar), two Georgi-Glashow families. F-flatness fails the charge test here: two
    cubic candidates (psi phi1 phi7, psi phi1 phi2) pass gauge, Z6 and H rules (#106); see R029."""
    from strings4d.z6ii_chirality import invariant_basis

    a = (2, 4, 2, 5, 4) + (0,) * 6 + (1, 2, 3, 4, 5, 0, 0, 1, 4, 0, 0)
    fields = _rigid_fields(a)
    _, sh = _rigid_model()
    gi = invariant_basis(sh, 1)[1].inv()
    keys = {tuple(q) for q, _, _ in fields}
    assert all(q in keys for q in _SU5_VACUUM)
    B = sp.Matrix([list(q) for q in _SU5_VACUUM])
    L = sum((sp.Matrix([q]) for q, _, _ in fields), sp.zeros(1, 22))
    assert sp.Matrix([_SU5_WEIGHTS]) * B == -L
    R = _root_charges()
    roots = {tuple(R.row(i)) for i in range(R.rows)}
    roots |= {tuple(-x for x in r) for r in roots}
    for p in _SU5_VACUUM:
        for q in _SU5_VACUUM:
            assert p == q or tuple(x - y for x, y in zip(p, q, strict=True)) not in roots
    unbroken = [r for r in roots if not any(sp.Matrix([r]) * gi * B.T)]
    assert len(unbroken) == 80 and B.rank() == 7  # SU(5) x SU(6)^2, rank 22 - 7 = 15
    parent = {r: r for r in unbroken}

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x

    ub = set(unbroken)
    for r in unbroken:
        for t in unbroken:
            if tuple(x + y for x, y in zip(r, t, strict=True)) in ub:
                parent[find(r)] = find(t)
    comps = Counter(find(r) for r in unbroken)
    assert sorted(comps.values()) == [20, 30, 30]
    su5 = [r for r in unbroken if comps[find(r)] == 20]
    mi = (B * gi * B.T).inv()

    def proj(q):
        q = sp.Matrix([q])
        return tuple(q - (q * gi * B.T) * mi * B)

    P = Counter(proj(q) for q, _, _ in fields)
    chiral = {q: n - P.get(tuple(-x for x in q), 0) for q, n in P.items()}
    chiral = {q: n for q, n in chiral.items() if n > 0}
    assert sum(chiral.values()) == 30
    orbits, seen = Counter(), set()
    for q in chiral:
        if q in seen:
            continue
        orbit, todo = {q}, [q]
        while todo:
            x = todo.pop()
            for r in unbroken:
                y = tuple(u + v for u, v in zip(x, r, strict=True))
                if y in chiral and y not in orbit:
                    orbit.add(y)
                    todo.append(y)
        seen |= orbit
        only_su5 = all(
            tuple(u + v for u, v in zip(x, r, strict=True)) not in orbit
            for x in orbit
            for r in unbroken
            if r not in su5
        )
        orbits[(len(orbit), only_su5)] += chiral[q]
    assert orbits == {(10, True): 2, (5, True): 2}


_FLAT_VACUUM = [
    "0 0 -5/2 -1 1/2 -1 0 0 0 0 0 0 0 0 0 0 -3/2 -20 20 0 -23 0",  # g^3 sector
    "0 0 1/6 1 -1/2 0 0 0 -1 1 0 0 0 0 0 -10/3 1/2 20 -50/3 0 9 0",  # g^1 sector
    "0 0 1/2 1 -3/2 0 0 0 1 -1 0 0 0 0 0 0 -1/2 -12 12 0 -9 0",  # g^3 sector
    "0 0 4/3 0 -2 1 0 0 0 0 0 0 0 0 0 -2/3 0 -2 8/3 0 -1 0",  # g^2 sector
]
_FLAT_WEIGHTS = (2, 1, 1, 2)  # |vev|^2 ratios (the unique solution on this support)


def test_a_four_vev_vacuum_has_no_superpotential_source_of_degree_three_or_more():
    """R029. Class V again (a as in R025). Four vevs, from the g^3, g^1, g^3 and g^2 sectors, with
    |vev|^2 in the ratios 2 : 1 : 1 : 2, cancel the FI term and all D-terms. Exact arithmetic:
    - charge test of F-flatness: the rows are independent, so no monomial in the vevs alone is
      gauge invariant, and every external field psi has at most one monomial psi * prod phi^n with
      n >= 0; only two such n exist, both bilinears psi * phi (degree 2), none of degree >= 3;
    - unbroken group SU(5) x SU(6)^2 x SU(2)^2 x U(1)^2 (rank 18); both U(1)s are free of cubic and
      gravitational anomalies;
    - net chiral content 135 weights: under SU(5), 2 x 10 + 2 x 5 + one (5bar, 2, 2), so the SU(5)
      net index is again two families 2 x (10 + 5bar) plus two (5 + 5bar) pairs that are chiral only
      under SU(2)^2; the rest is hidden (SU(6) 6s, 6bars and 20s, SU(2) doublets, one singlet)."""
    from strings4d.z6ii_chirality import invariant_basis

    a = (2, 4, 2, 5, 4) + (0,) * 6 + (1, 2, 3, 4, 5, 0, 0, 1, 4, 0, 0)
    fields = [(tuple(q), t, tuple(r)) for q, t, r in _rigid_fields(a)]
    vev = [tuple(sp.Rational(x) for x in row.split()) for row in _FLAT_VACUUM]
    _, sh = _rigid_model()
    gi = invariant_basis(sh, 1)[1].inv()
    sectors = {q: {t for p, t, _ in fields if p == q} for q in vev}
    assert [sectors[q] for q in vev] == [{3}, {1}, {3}, {2}]
    B = sp.Matrix([list(q) for q in vev])
    L = sum((sp.Matrix([q]) for q, _, _ in fields), sp.zeros(1, 22))
    assert sp.Matrix([_FLAT_WEIGHTS]) * B == -L / 12 and B.rank() == 4
    R = _root_charges()
    roots = {tuple(R.row(i)) for i in range(R.rows)}
    roots |= {tuple(-x for x in r) for r in roots}
    for p in vev:
        for q in vev:
            assert p == q or tuple(x - y for x, y in zip(p, q, strict=True)) not in roots
    # F-flatness, charge test: elementary sources psi * prod phi_i^{n_i}
    sources = []
    for q, t, _ in fields:
        if q in vev:
            continue
        try:
            n, free = B.T.gauss_jordan_solve(-sp.Matrix(q))
        except ValueError:
            continue
        assert free.shape[0] == 0
        if all(x.is_integer and x >= 0 for x in n):
            sources.append((sum(n), t))
    assert sorted(sources) == [(1, 3), (1, 3)]  # two bilinears with a twist-3 partner, nothing else
    # unbroken group
    unbroken = [r for r in roots if not any(sp.Matrix([r]) * gi * B.T)]
    parent = {r: r for r in unbroken}

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x

    ub = set(unbroken)
    for r in unbroken:
        for t in unbroken:
            if tuple(x + y for x, y in zip(r, t, strict=True)) in ub:
                parent[find(r)] = find(t)
    comps = Counter(find(r) for r in unbroken)
    assert sorted(comps.values()) == [1, 1, 1, 1, 20, 30, 30]  # SU(2)^2 x SU(5) x SU(6)^2
    positive = [tuple(R.row(i)) for i in range(R.rows)]
    M = sp.Matrix.vstack(B * gi, *[sp.Matrix([r]) * gi for r in positive if r in ub])
    u1 = [gi * v for v in M.nullspace()]
    assert len(u1) == 2  # rank 18 = 16 + 2
    charges = [[(sp.Matrix([q]) * u)[0] for u in u1] for q, _, _ in fields]
    for i in range(2):
        assert sum(c[i] for c in charges) == 0
        for j in range(2):
            for k in range(2):
                assert sum(c[i] * c[j] * c[k] for c in charges) == 0
    # net chiral content
    mi = (B * gi * B.T).inv()

    def proj(q):
        q = sp.Matrix([q])
        return tuple(q - (q * gi * B.T) * mi * B)

    P = Counter(proj(q) for q, _, _ in fields)
    chiral = {q: n - P.get(tuple(-x for x in q), 0) for q, n in P.items()}
    chiral = {q: n for q, n in chiral.items() if n > 0}
    assert sum(chiral.values()) == 135
    su5 = [r for r in unbroken if comps[find(r)] == 20]
    h = gi * sum((k * k * sp.Matrix(r) for k, r in enumerate(sorted(su5), 3)), sp.zeros(22, 1))
    tens = []

    def orbit(q, rts):
        o, todo = {q}, [q]
        while todo:
            x = todo.pop()
            for r in rts:
                y = tuple(u + v for u, v in zip(x, r, strict=True))
                if y in chiral and y not in o:
                    o.add(y)
                    todo.append(y)
        return o

    sizes, su5_reps, seen, xs = Counter(), Counter(), set(), Counter()
    for q in chiral:
        if q in seen:
            continue
        o = orbit(q, unbroken)
        seen |= o
        sizes[len(o)] += chiral[q]
        d = len(orbit(q, su5))
        if d > 1:
            anomaly = sum((sp.Matrix([x]) * h)[0] ** 3 for x in o) * chiral[q]
            su5_reps[(d, len(o) // d, sp.sign(anomaly))] += chiral[q]
            x1, x2 = ((sp.Matrix([q]) * u)[0] for u in u1)
            xs[(d, sp.sign(anomaly), x1 / x2)] += 1
            if d == 10:
                tens.append(x1)
    assert sizes == {2: 8, 1: 1, 6: 4, 20: 3, 5: 2, 10: 2, 4: 1}
    s = next(sign for (d, _, sign) in su5_reps if d == 10)
    assert su5_reps == {(10, 1, s): 2, (5, 1, s): 2, (5, 4, -s): 1}  # 2x10 + 2x5 + (5bar,2,2)
    # R030: on SU(5) matter the two U(1)s act through one combination X (fixed ratio), and the two
    # chiral 10s have different X. So no hypercharge Y = c T24 + b X gives both Q's Y = 1/6 unless
    # b = 0, and then the SM-singlet (1,1) of any 10 has Y = c != 0: no vev of a light field breaks
    # SU(5) to SU(3) x SU(2) x U(1) with both families standard.
    assert len({r for (_, _, r) in xs}) == 1
    assert len(tens) == 2 and tens[0] != tens[1]


_PS_VACUUM = [
    "-1 0 -1/2 -1 1/2 0 0 0 0 0 0 0 0 0 0 2 -1/2 -15 13 1 -12 0",  # g^3
    "0 -1 -1/2 -1 1/2 0 0 0 0 0 0 0 0 0 0 -2 1/2 19 -17 -1 13 1",  # g^3
    "0 0 -2/3 0 -1 0 0 0 0 0 0 0 0 0 0 4/3 -1 -24 68/3 0 -17 0",  # g^2
    "0 0 1/6 1 -1/2 0 0 0 0 0 0 0 0 0 0 -4/3 1/2 10 -26/3 0 8 0",  # g^1
    "0 0 1/2 1 -3/2 0 0 0 0 0 0 0 0 0 0 -2 -1/2 -2 4 0 -8 0",  # g^3
    "0 1 -1/2 -1 1/2 0 0 0 0 0 0 0 0 0 0 -2 1/2 19 -17 0 13 -1",  # g^3
    "1 0 -1/2 -1 1/2 0 0 0 0 0 0 0 0 0 0 2 -1/2 -15 13 0 -12 0",  # g^3
]
_PS_WEIGHTS = (1, 1, 2, 1, 3, 1, 1)  # |vev|^2 ratios


def test_an_f_safe_vacuum_carries_exactly_two_standard_model_families():
    """R036. Class V again. Seven vevs (|vev|^2 ratios 1:1:2:1:3:1:1) cancel the FI term and all
    D-terms, and no superpotential source of degree >= 3 exists (independent rows, unique n).
    SU(7) -> SU(6), SU(6)_a x SU(6)_b -> one SU(6); unbroken SU(6) x SU(6) x SU(2)^2 x U(1)^3,
    rank 15. The whole net chiral content is 2 x 15bar + (6, 2, 2) of the SU(6) from SU(7), neutral
    under the three U(1)s. With SU(6) > SU(4) x SU(2)_L (Pati-Salam colour SU(4) = indices 1,2,3,6)
    and one extra SU(2) as SU(2)_R, the hypercharge Y = (B - L)/2 + T3_R, i.e.
    diag(1/6, 1/6, 1/6, 0, 0, -1/2) + T3_R, turns it into exactly two Standard-Model families:
    2 x (Q + u^c + d^c + L + e^c), nothing else chiral. The hypercharge has the GUT normalization
    k_Y = 5/3, so sin^2 theta_W = 1/(1 + k_Y) = 3/8 at the string scale."""
    from strings4d.z6ii_chirality import invariant_basis

    a = (2, 4, 2, 5, 4) + (0,) * 6 + (1, 2, 3, 4, 5, 0, 0, 1, 4, 0, 0)
    fields = [(tuple(q), t, tuple(r)) for q, t, r in _rigid_fields(a)]
    vev = [tuple(sp.Rational(x) for x in row.split()) for row in _PS_VACUUM]
    _, sh = _rigid_model()
    gi = invariant_basis(sh, 1)[1].inv()

    def ip(x, y):
        return (sp.Matrix([x]) * gi * sp.Matrix(y))[0]

    def sub(x, y):
        return tuple(p - q for p, q in zip(x, y, strict=True))

    B = sp.Matrix([list(q) for q in vev])
    L = sum((sp.Matrix([q]) for q, _, _ in fields), sp.zeros(1, 22))
    assert sp.Matrix([_PS_WEIGHTS]) * B == -L / 12 and B.rank() == 7
    R = _root_charges()
    pos = [tuple(R.row(i)) for i in range(R.rows)]
    roots = set(pos) | {tuple(-x for x in r) for r in pos}
    assert all(p == q or sub(p, q) not in roots for p in vev for q in vev)
    for q, _, _ in fields:  # F-flatness charge test: no source of degree >= 3
        if q in vev:
            continue
        try:
            n, free = B.T.gauss_jordan_solve(-sp.Matrix(q))
        except ValueError:
            continue
        assert free.shape[0] == 0
        assert not (all(x.is_integer and x >= 0 for x in n) and sum(n) >= 2)
    unbroken = [r for r in roots if not any(sp.Matrix([r]) * gi * B.T)]
    ub = set(unbroken)
    parent = {r: r for r in unbroken}

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x

    for r in unbroken:
        for s in unbroken:
            if tuple(x + y for x, y in zip(r, s, strict=True)) in ub:
                parent[find(r)] = find(s)
    comps = {}
    for r in unbroken:
        comps.setdefault(find(r), []).append(r)
    assert sorted(len(c) for c in comps.values()) == [1, 1, 1, 1, 30, 30]
    mi = (B * gi * B.T).inv()
    P = Counter(tuple(sp.Matrix([q]) - (sp.Matrix([q]) * gi * B.T) * mi * B) for q, _, _ in fields)
    chiral = {q: n - P.get(tuple(-x for x in q), 0) for q, n in P.items()}
    chiral = {q: n for q, n in chiral.items() if n > 0}
    assert sum(chiral.values()) == 54  # 2 x 15 + 24
    M = sp.Matrix.vstack(B * gi, *[sp.Matrix([r]) * gi for r in pos if r in ub])
    for v in M.nullspace():  # the three U(1)s do not act on the chiral matter
        assert all((sp.Matrix([q]) * gi * v)[0] == 0 for q in chiral)
    s6 = next(
        c for c in comps.values() if len(c) == 30 and any(ip(q, r) for q in chiral for r in c)
    )
    su2 = [c[0] for c in comps.values() if len(c) == 1]
    su2 = [x for x in su2 if x > tuple(-v for v in x)]
    s6set = set(s6)
    q0 = next(q for q in chiral if all(ip(q, e) != 0 for e in su2)
              and sum(1 for y in chiral if sub(y, q) in s6set) == 5)
    mus = [q0] + [y for y in chiral if sub(y, q0) in s6set]
    family = {(1, 1, sp.Rational(1, 6)): 6, (2, 0, sp.Rational(-2, 3)): 3,
              (2, 0, sp.Rational(1, 3)): 3, (0, 1, sp.Rational(-1, 2)): 2, (0, 0, 1): 1}
    basis = sp.Matrix.hstack(*[sp.Matrix(x) for x in s6]).columnspace()[:5]
    lam = sp.symbols("l0:6")
    pair, colour = (3, 4), (0, 1, 2)  # index 5 is the lepton index of SU(4)
    found = False
    for e in su2:
        y = [sp.Rational(1, 6)] * 3 + [0, 0, sp.Rational(-1, 2)]
        v = sum((x * b for x, b in zip(lam[:5], basis, strict=True)), sp.zeros(22, 1))
        v += lam[5] * sp.Matrix(e)
        eqs = [ip(mus[i], v) - ip(mus[0], v) - (y[i] - y[0]) for i in range(1, 6)]
        eqs += [ip(e, v) - 1, ip(mus[0], v) - y[0] - sp.sign(ip(mus[0], e)) / 2]
        sol = sp.solve(eqs, lam, dict=True)
        if not sol:
            continue
        yv = v.subs(sol[0]).subs({x: 0 for x in lam})
        a1, a2 = sub(mus[colour[0]], mus[colour[1]]), sub(mus[colour[1]], mus[colour[2]])
        w = sub(mus[pair[0]], mus[pair[1]])
        net = Counter()
        for q, n in chiral.items():
            key = (int((ip(q, a1) + 2 * ip(q, a2)) % 3), int(ip(q, w) % 2), ip(q, yv))
            net[key] += n
            net[((3 - key[0]) % 3, key[1], -key[2])] -= n
        net = {k: n for k, n in net.items() if n > 0}
        conj = {((3 - t) % 3, d, -Y): 2 * n for (t, d, Y), n in family.items()}
        ok = net == conj or net == {k: 2 * n for k, n in family.items()}
        if ok:  # level-1 normalization: k_Y = |Y|^2 / |T3_L|^2 = 5/3, so sin^2 theta_W = 3/8
            assert (yv.T * gi * yv)[0] / (ip(w, w) / 4) == sp.Rational(5, 3)
        found |= ok
    assert found


_PS_FIFTEENS = [  # weak-weak (Y = 0) components of a 15bar and a 15 of the SU(6), both g^2
    "0 0 1/3 0 -1 0 0 0 1 0 0 0 0 0 0 10/3 -1 -32 86/3 0 -18 0",
    "0 0 -2/3 0 1 0 0 0 -1 0 0 0 0 0 0 4/3 0 -4 8/3 0 0 0",
]


def test_pati_salam_reaches_su4_x_su2_x_su2_but_not_the_standard_model():
    """R038. Second stage of the R036 vacuum (class V), Pati-Salam -> Standard Model.
    - Obstruction (both choices of SU(2)_R): every light SU(3) x SU(2)_L singlet with Y = 0 has
      T3_R in {0, 1/2}; exactly two (the nu^c-like lepton components of the chiral (6, 2, 2)) have
      T3_R = 1/2, and nothing has -1/2. T3_R is a Cartan generator of an unbroken non-abelian
      factor (no FI term along it), so D_{T3_R} = sum T3_R |vev|^2 = 0 forces T3_R = 0 on every vev;
      then B - L = 2 (Y - T3_R) = 0 too and the vev is a singlet of SU(4)_C and SU(2)_R. Stronger:
      every SU(3) x SU(2)_L singlet with B - L != 0 is neutral under the three extra U(1)s, and
      those with B - L = +1 have T3_R = 0, so no Y' = Y + (U(1)s) helps either: D_{B-L} < 0.
    - What does work: a 15bar + 15 pair (weak-weak components, both from g^2) added to the seven
      vevs. One relation k = (1,1,-2,2,2,1,1,2,2) with mixed signs: no monomial of vevs alone; the
      D-terms vanish with |vev|^2 ratios 3:3:2:4:8:3:3:2:2. The charge test leaves bilinears and ONE
      cubic source psi * phi_5 * phi_9 (fractional step s = 1/2): F-flat only if its coefficient
      vanishes (correction found by the ps-yukawa subagent, notes 7.5).
      Unbroken SU(4)_C x SU(2)_L x SU(2)_R x SU(2)' x SU(6)_h x U(1)^3, rank 14, and the net chiral
      content is exactly two Pati-Salam families, 2 x (4, 2, 1) + (4bar, 1, 2, 2) with SU(2)' acting
      as a family symmetry on the right-handed part; the U(1)s do not act on it. The other two
      15bar + 15 pairs fail: their relations are all non-negative (vev-only monomials of degree 3,
      allowed by Z6 and H-momentum, and of degree 10)."""
    from strings4d.z6ii_chirality import invariant_basis

    a = (2, 4, 2, 5, 4) + (0,) * 6 + (1, 2, 3, 4, 5, 0, 0, 1, 4, 0, 0)
    fields = [(tuple(q), t, tuple(r)) for q, t, r in _rigid_fields(a)]
    info = {q: (t, r) for q, t, r in fields}
    vev = [tuple(sp.Rational(x) for x in row.split()) for row in _PS_VACUUM]
    new = [tuple(sp.Rational(x) for x in row.split()) for row in _PS_FIFTEENS]
    _, sh = _rigid_model()
    gi = invariant_basis(sh, 1)[1].inv()

    def ip(x, y):
        return (sp.Matrix([x]) * gi * sp.Matrix(y))[0]

    def sub(x, y):
        return tuple(p - q for p, q in zip(x, y, strict=True))

    def neg(x):
        return tuple(-p for p in x)

    def components(B, roots):
        unbroken = {r for r in roots if not any(sp.Matrix([r]) * gi * B.T)}
        parent = {r: r for r in unbroken}

        def find(x):
            while parent[x] != x:
                x = parent[x]
            return x

        for r in unbroken:
            for s in unbroken:
                if tuple(x + y for x, y in zip(r, s, strict=True)) in unbroken:
                    parent[find(r)] = find(s)
        comps = {}
        for r in unbroken:
            comps.setdefault(find(r), []).append(r)
        return unbroken, list(comps.values())

    def projected(B):
        rows = sp.Matrix.vstack(*B.rowspace())
        mi = (rows * gi * rows.T).inv()
        P = Counter(
            tuple(sp.Matrix([q]) - (sp.Matrix([q]) * gi * rows.T) * mi * rows) for q, _, _ in fields
        )
        chiral = {q: n - P.get(neg(q), 0) for q, n in P.items()}
        return P, {q: n for q, n in chiral.items() if n > 0}

    R = _root_charges()
    pos = [tuple(R.row(i)) for i in range(R.rows)]
    roots = set(pos) | {neg(r) for r in pos}
    B = sp.Matrix([list(q) for q in vev])
    L = sum((sp.Matrix([q]) for q, _, _ in fields), sp.zeros(1, 22))
    ub, comps = components(B, roots)
    _, chiral = projected(B)
    M = sp.Matrix.vstack(B * gi, *[sp.Matrix([r]) * gi for r in pos if r in ub])
    xs = [gi * v for v in M.nullspace()]  # the three extra U(1)s of stage one
    assert len(xs) == 3
    s6 = next(
        c for c in comps if len(c) == 30 and any(ip(q, r) for q in chiral for r in c)
    )
    s6set = set(s6)
    su2 = [c[0] for c in comps if len(c) == 1]
    su2 = [x for x in su2 if x > neg(x)]
    q0 = next(q for q in chiral if all(ip(q, e) != 0 for e in su2)
              and sum(1 for y in chiral if sub(y, q) in s6set) == 5)
    mus = [q0] + [y for y in chiral if sub(y, q0) in s6set]
    # label the six SU(6) indices so that the 15 vev is the weak-weak component: the pair is the
    # class of size 2 under a -> <new, mu_a - mu_0> (the Weyl group of the unbroken SU(6) fixes
    # the stage-one vevs and permutes the spectrum, so any labelling is equivalent for the rest)
    cls = Counter(ip(new[0], sub(m, mus[0])) for m in mus)
    two = next(c for c, n in cls.items() if n == 2)
    pair = tuple(i for i in range(6) if ip(new[0], sub(mus[i], mus[0])) == two)
    rest = [i for i in range(6) if i not in pair]
    colour, lepton = tuple(rest[:3]), rest[3]
    perm = list(colour) + list(pair) + [lepton]
    mus = [mus[i] for i in perm]
    colour, pair, lepton = (0, 1, 2), (3, 4), 5
    c3 = [sub(mus[i], mus[j]) for i in colour for j in colour if i != j]
    c2 = [sub(mus[pair[0]], mus[pair[1]])]
    su4 = [sub(mus[i], mus[j]) for i in colour + (lepton,) for j in colour + (lepton,) if i != j]
    basis = sp.Matrix.hstack(*[sp.Matrix(x) for x in s6]).columnspace()[:5]
    lam = sp.symbols("l0:6")
    singlets = [(q, t) for q, t, _ in fields if q not in vev and not any(ip(q, r) for r in c3 + c2)]
    for e in su2:  # either SU(2) as SU(2)_R: Y = diag(1/6,1/6,1/6,0,0,-1/2) + T3_R (as in R036)
        y = [sp.Rational(1, 6)] * 3 + [0, 0, sp.Rational(-1, 2)]
        v = sum((x * b for x, b in zip(lam[:5], basis, strict=True)), sp.zeros(22, 1))
        v += lam[5] * sp.Matrix(e)
        eqs = [ip(mus[i], v) - ip(mus[0], v) - (y[i] - y[0]) for i in range(1, 6)]
        eqs += [ip(e, v) - 1, ip(mus[0], v) - y[0] - sp.sign(ip(mus[0], e)) / 2]
        yv = v.subs(sp.solve(eqs, lam, dict=True)[0]).subs({x: 0 for x in lam})
        assert ip(L, e) == 0 and ip(L, yv) == 0  # no FI term along T3_R or Y
        t3 = Counter(ip(q, e) / 2 for q, _ in singlets if ip(q, yv) == 0)
        assert t3 == {0: 229, sp.Rational(1, 2): 2}  # sign definite: D_{T3_R} > 0 if used
        for q, _ in singlets:
            if ip(q, yv) == 0 and ip(q, e) == 0:  # B - L = 0: SU(4)_C x SU(2)_R singlet
                assert not any(ip(q, r) for r in su4)
            bl = 2 * (ip(q, yv) - ip(q, e) / 2)
            if bl != 0:  # B - L carriers: blind to the U(1)s, and none has Y = 0 with B - L = +1
                assert all((sp.Matrix([q]) * x)[0] == 0 for x in xs)
                assert bl in (-1, 1) and not (bl == 1 and ip(q, yv) == 0)
    # the 15bar + 15 extension
    assert all(info[q][0] == 2 for q in new)
    V = vev + new
    assert all(p == q or sub(p, q) not in roots for p in V for q in V)
    M = sp.Matrix([list(q) for q in V])
    (k,) = M.T.nullspace()
    k = k * sp.ilcm(*[sp.fraction(x)[1] for x in k])
    assert list(k) == [1, 1, -2, 2, 2, 1, 1, 2, 2]  # mixed signs: no vev-only monomial
    w = [sp.Rational(3), 3, 2, 4, 8, 3, 3, 2, 2]  # |vev|^2 ratios
    assert sp.Matrix([w]) * M == -L / 6 and all(x > 0 for x in w)
    tw = [info[q][0] for q in V]
    sources = []
    for q, _, _ in fields:  # charge test with one relation: n = n0 + s k
        if q in V:
            continue
        try:
            n0, free = M.T.gauss_jordan_solve(-sp.Matrix(q))
        except ValueError:
            continue
        n0 = n0.subs({f: 0 for f in free})
        lo = max(-a / b for a, b in zip(n0, k, strict=True) if b > 0)
        hi = min(-a / b for a, b in zip(n0, k, strict=True) if b < 0)
        s0 = -n0[0]  # k[0] = 1, so an integer n needs s = -n0[0] mod 1 (s may be fractional)
        for j in range(int(sp.ceiling(lo - s0)), int(sp.floor(hi - s0)) + 1):
            n = n0 + (s0 + j) * k
            if all(x.is_integer and x >= 0 for x in n) and sum(n) >= 2:
                sources.append((1 + sum(n), info[q][0], tuple(n)))
    # beyond bilinears exactly one source survives: psi * phi_5 * phi_9 (g^1 singlet, s = 1/2),
    # allowed by Z6 (1 + 3 + 2) and H-momentum: F-flatness needs its coefficient to vanish
    assert [(d, t) for d, t, _ in sources] == [(3, 1)]
    assert sources[0][2] == (0, 0, 0, 0, 1, 0, 0, 0, 1)
    for other in [
        "0 0 7/6 1 -1/2 0 0 0 1 0 0 0 0 0 0 2/3 1/2 2 -8/3 0 7 0",
        "0 0 1/6 -1 1/2 0 0 0 1 0 0 0 0 0 0 2/3 1/2 6 -20/3 0 8 0",
    ]:  # the two g^1 15bars: the relation with the 15 is non-negative
        q = tuple(sp.Rational(x) for x in other.split())
        assert info[q][0] == 1
        (k2,) = sp.Matrix([list(p) for p in [*vev, q, new[1]]]).T.nullspace()
        k2 = k2 * sp.ilcm(*[sp.fraction(x)[1] for x in k2])
        assert all(x >= 0 for x in k2)
        assert sum(x * t for x, t in zip(k2, tw[:7] + [1, 2], strict=True)) % 6 == 0
        if sum(k2) == 3:  # phi_5 * 15bar * 15: also allowed by H-momentum
            mono = [p for x, p in zip(k2, [*vev, q, new[1]], strict=True) if x]
            hs = [sum(sp.Rational(info[p][1][i]) for p in mono) for i in range(3)]
            assert hs == [1, 1, 1]
    # stage two: unbroken group and chiral content
    ub2, comps2 = components(M, roots)
    assert sorted(len(c) for c in comps2) == [1, 1, 1, 1, 1, 1, 12, 30]  # SU(2)^3 SU(4) SU(6)
    M2 = sp.Matrix.vstack(M * gi, *[sp.Matrix([r]) * gi for r in pos if r in ub2])
    u1 = M2.nullspace()
    assert len(u1) == 3  # rank 3 + 3 + 5 + 3 = 14 = 22 - 8
    _, chiral = projected(M)
    assert sum(chiral.values()) == 32
    assert all((sp.Matrix([q]) * gi * x)[0] == 0 for q in chiral for x in u1)
    fam = {(1, 6): 12, (-2, 3): 6, (1, 3): 6, (-1, 2): 4, (1, 1): 2, (0, 1): 2}  # two families
    ys = Counter()
    for q, n in chiral.items():
        ys[ip(q, yv)] += n
    assert ys in [{sp.Rational(s * a, b): n for (a, b), n in fam.items()} for s in (1, -1)]
    s4 = next(c for c in comps2 if len(c) == 12)

    def orbit(q, rts):
        o, todo = {q}, [q]
        while todo:
            x = todo.pop()
            for r in rts:
                z = tuple(p + d for p, d in zip(x, r, strict=True))
                if z in chiral and z not in o:
                    o.add(z)
                    todo.append(z)
        return len(o)

    groups = [s4, c2 + [neg(c2[0])], [su2[0], neg(su2[0])], [su2[1], neg(su2[1])]]
    dims = Counter()
    for q, n in chiral.items():
        dims[tuple(orbit(q, g) for g in groups)] += n
    # 2 x (4, 2, 1, 1) + (4bar, 1, 2, 2): two families, SU(2)' a family symmetry of the right part
    assert dims == {(4, 2, 1, 1): 16, (4, 1, 2, 2): 16}
