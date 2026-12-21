"""Conjugate current frame, exact momentum veto and one chiral factor of A29."""
import json
from collections import Counter
from itertools import permutations, product
from pathlib import Path

import numpy as np
import sympy as sp

from strings4d.tri_cycle_right import ROOTS, SHIFT, RightScreen, current_roots
from strings4d.tri_cycle_vacua import FrameScreen, Spectrum, Support, independent_supports

DATA = Path(__file__).parent / "data"
IDS = (43, 80, 90, 105, 111, 117)


def load(name):
    return json.loads((DATA / f"tri_cycle_{name}.json").read_text())


def test_signed_rotation_to_shift():
    geom = load("lattice")
    g, a, i, h, r = (sp.Matrix(geom[k][1])/geom[k][0]
                     for k in ("gram", "action", "fixed", "shift", "right"))
    dual = -r.T * g.inv()
    w = sp.Matrix([[0, 1, 0, 0], [0, 0, 1, 0], [-1, 0, 0, 0], [0, 0, 0, -1]])
    assert dual * r == sp.eye(4) and i*r == sp.zeros(10, 4)
    assert a*r == r*w and w**3 == -sp.eye(4)
    assert all(x.is_Integer for x in sp.Matrix(ROOTS) * dual)
    new = a*(sp.eye(28)-r*dual) + r*dual
    shift = h + sp.Matrix([SHIFT])*dual/6
    assert new**3 == sp.eye(28) and all(x.is_Integer for x in new)
    assert new*g*new.T == g and shift*new == shift
    assert all(x.is_Integer for x in 6*shift)
    # Weyl lift on the eight vector weights. Its two signed cycles in
    # four dimensions become cycles of lengths six and two on the weights.
    weights = sp.eye(4).col_join(-sp.eye(4))
    perm = weights*w
    perm_matrix = sp.Matrix(8, 8, lambda j, k: int(perm.row(j) == weights.row(k)))
    t = sp.Symbol("t")
    assert perm_matrix.charpoly(t).as_expr().expand() == ((t**6-1)*(t**2-1)).expand()
    assert sorted(x % 6 for x in (*SHIFT, *(-v for v in SHIFT))) == [0, 0, 1, 2, 3, 3, 4, 5]


def test_refined_spectrum_and_energy():
    rows = load("right")
    assert [r[:5] for r in rows] == load("mixed")
    assert len(rows) == 83 and sum(r[4] for r in rows) == 190
    for k, _, _, _, _, p in rows:
        # p - k delta lies in D4 dual. The new momentum exhausts
        # the previous twisted bosonic vacuum energy for both planes.
        assert len({(x-k*d) % 6 for x, d in zip(p, SHIFT, strict=True)}) == 1
        assert p[0] % 3 == 0
        assert sum(x*x for x in p) == sum((a % 6)*(6-a % 6) for a in (k, 3*k))


def test_source_veto_and_free_directions():
    base = load("boost")
    right = RightScreen(base, load("right"))
    s = Spectrum(base, load("mixed"))
    vac = Support(s, IDS)
    allowed = vac.allowed((i,) for i in s.neutral)
    assert len(allowed) == 8
    hits = right.surviving(IDS, allowed)
    assert hits == {
        (2,): [(((0, 1, -1, 0),), ((1, 0, 0, -1),))],
        (3,): [(((0, 1, -1, 0),), ((0, 1, 1, 0),))],
    }
    assert {ix: allowed[ix][-4:] for ix in hits} == {(2,): (3, 1, 0, 2), (3,): (3, 1, 2, 0)}
    # Independent coarse rotation check. Five fail the phase, one more
    # passes the phase but cannot supply the needed two roots.
    residues = {}
    for (i,), powers in allowed.items():
        fields = [i, *np.repeat(IDS, powers)]
        h = sum(right.h[j] for j in fields)//6 - 1
        momentum = sum(right.p[j] for j in fields)
        assert not any(momentum % 6)
        residues[i] = (np.dot(SHIFT, momentum//6) - h[0] + 3*h[2]) % 6
    assert residues == {0: 4, 2: 0, 3: 0, 4: 0, 65: 4, 69: 4, 73: 4, 77: 4}
    up = right.surviving(IDS, vac.allowed(s.yukawas(True)))
    assert up == {(51, 60, 94): [(((0, 0, 1, -1), (0, 1, -1, 0)), ())]}


def test_all_minimal_candidates():
    base = load("boost")
    right = RightScreen(base, load("right"))
    s = Spectrum(base, load("mixed"))
    _, ids = independent_supports(s)
    mask = (FrameScreen(s, ids).degrees(s.yukawas(True)) == 7).any(axis=1)
    counts = Counter()
    for support in ids[mask]:
        vac = Support(s, support)
        candidates = {t: n for t, n in vac.allowed(s.yukawas(True)).items() if sum(n) == 4}
        assert len(candidates) == 1
        hits = right.surviving(support, candidates)
        assert hits.keys() == candidates.keys()
        sources = vac.allowed((i,) for i in s.neutral)
        counts[len(sources), len(right.surviving(support, sources))] += 1
    assert counts == {(6, 3): 32, (8, 2): 24, (9, 3): 8}


def test_first_plane_current_and_cross_ratio():
    roots = current_roots(1)
    assert len(roots) == 5 and len(current_roots(-3)) == 6
    # No off-diagonal root channel in the simple pole of [J,J*].
    assert all(tuple(x-y for x, y in zip(a, b, strict=True)) not in ROOTS
               for a, b in permutations(roots, 2))
    r, t = (0, 0, 1, -1), (0, 1, -1, 0)
    null, = sp.Matrix(roots).T.nullspace()
    assert list(null/null[0]) == [2 if v == t else 1 for v in roots]
    assert np.dot(r, t) == -1
    right = RightScreen(load("boost"), load("right"))
    fields = [51, 60, 94, 80, 90, 90, 105]
    assert right.assignments(fields) == [((r, t), ())]
    assert [tuple(x+y for x, y in zip(a, b, strict=True))
            for a, b in product(roots, repeat=2)
            if np.array_equal(np.add(a, b), [0, 1, 0, -1])] == [(0, 1, 0, -1)]*2
    exponents = [np.dot(np.subtract(r, t), right.p[j]) for j in fields]
    assert exponents == [-6, -6, 6, 0, 6, 6, -6]
