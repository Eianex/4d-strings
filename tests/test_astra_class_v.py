"""R027: compare two Cartan supports in the rigid class V spectrum (#106)."""

from collections import Counter
from itertools import combinations

import sympy as sp

from strings4d.niemeier_a8 import ComponentCycle, FrameAction
from strings4d.niemeier_a8_model import ORTHO, GluedModelA8, roots_orthogonal
from strings4d.niemeier_e6_shift import shift_counts
from strings4d.z6ii_chirality import invariant_basis
from strings4d.z6ii_flat import left_handed_with_r


class _IdentityFrame(GluedModelA8):
    @property
    def element(self):
        return self.action()[:24, :24]


def _sources(q, support):
    """Unique rational preimage on the span, then exact sign and lattice tests."""
    coeff = -q*support.T*(support*support.T).inv()
    residual = q+coeff*support
    return {i: tuple(row) for i, row in enumerate(coeff.tolist())
            if not any(residual.row(i)) and all(x.is_integer and x >= 0 for x in row)}


def _index(q, inverse, support):
    projected = q-q*inverse*support.T*(support*inverse*support.T).inv()*support
    counts = Counter(map(tuple, projected.tolist()))
    return counts-Counter({tuple(-x for x in row): n for row, n in counts.items()})


def test_same_plane_without_higher_elementary_sources():
    x = [2, -5, -12, -10, -8, -6, -4, -2]
    y = [8, 7, 6, 5, 4, 3, 2, 1]
    frame = FrameAction(1, (ComponentCycle(1, (1,)*9),)*3)
    model = _IdentityFrame(sp.Matrix([x+x+y])/9, -sp.Matrix([y+x+x])/9, frame)
    a = (2, 4, 2, 5, 4)+(0,)*6+(1, 2, 3, 4, 5, 0, 0, 1, 4, 0, 0)
    basis, gram = invariant_basis(model, 1)
    assert (sp.Matrix(a).T*gram*sp.Matrix(a))[0] == 7044 == 587*12
    fields = left_handed_with_r({k: shift_counts(model, a, k) for k in (1, 2, 3)})
    assert len(fields) == 420 and set(fields.values()) == {1}
    ordered = sorted(fields)
    q = sp.Matrix([row for row, _, _ in ordered])
    original = q[[56, 83, 186, 241, 305, 335, 368], :]
    alternative = q[[221, 306, 305, 241, 76, 290, 48], :]
    target = -sp.ones(1, q.rows)*q
    assert sp.Matrix([[42, 42, 6, 6, 6, 12, 30]])*original == target
    assert sp.Matrix([[24, 24, 12, 12, 12, 24, 24]])*alternative == target
    assert original.rank() == alternative.rank() == original.col_join(alternative).rank() == 7

    cartan = basis[:, :24]*ORTHO
    roots = sp.Matrix.hstack(*(cartan.col(i)-cartan.col(j)
                               for i, j in roots_orthogonal(model.ku, model.kw))).T
    root_set = set(map(tuple, roots.tolist())) | set(map(tuple, (-roots).tolist()))
    inverse = gram.inv()
    for support in (original, alternative):
        assert all(tuple(support.row(i)-support.row(j)) not in root_set
                   for i in range(7) for j in range(i))
        assert sum(not any(row) for row in (roots*inverse*support.T).tolist()) == 40
    index = _index(q, inverse, original)
    assert sum(index.values()) == 30 and _index(q, inverse, alternative) == index
    assert sorted(map(sum, _sources(q, original).values())) == [2, 2, 3]
    assert _sources(q, alternative) == {
        156: (0, 0, 0, 0, 0, 1, 0),
        371: (0, 0, 0, 0, 0, 0, 1),
    }
    assert all(ordered[i][1] == 3 for i in (156, 371, 290, 48))
    _check_bilinear_bound(q, original)
    _check_standard_breaking(q, original, cartan, inverse, root_set, index)

    _check_plane_momenta(model, basis, a, ordered, q, original, root_set)

    # The degree-five bound is sharp even with no bilinear candidates.
    third = q[[50, 76, 83, 202, 215, 305, 368], :]
    assert third.rank() == third.col_join(original).rank() == 7
    assert sp.Matrix([[168, 72, 168, 72, 120, 192, 168]])*third == target
    assert all(tuple(third.row(i)-third.row(j)) not in root_set
               for i in range(7) for j in range(i))
    assert _index(q, inverse, third) == index
    low = {i: n for i, n in _sources(q, third).items() if sum(n) <= 4}
    assert low == {251: (1, 1, 0, 0, 0, 1, 1)}
    h = sp.Matrix([ordered[i][2] for i in (251, 50, 76, 305, 368)])
    assert tuple(sp.ones(1, 5)*h) == (2, 2, 1)


def _check_bilinear_bound(q, original):
    from strings4d.class_v_sources import plane_coordinates, remaining_sevens

    rows = plane_coordinates(q, original)
    assert len(rows) == len(set(rows)) == 36
    assert sum(tuple(-x for x in row) in rows for row in rows) == 8
    candidates = list(remaining_sevens(rows, (42, 42, 6, 6, 6, 12, 30)))
    assert len(candidates) == 8
    assert all(sp.Matrix([rows[i] for i in indices]).rank() < 7 for indices in candidates)


def _check_standard_breaking(q, support, cartan, inverse, roots, index):
    """R031: all candidate singlets see the missing SU(5) Cartan direction."""
    slots = [9, 13, 14, 15, 16]
    simple = sp.Matrix.hstack(*(cartan.col(i)-cartan.col(j)
                               for i, j in zip(slots[:-1], slots[1:], strict=True))).T
    su5 = {tuple(cartan.col(i)-cartan.col(j)) for i in slots for j in slots if i != j}
    assert len(su5) == 20 and su5 <= roots
    assert not any(simple*inverse*support.T)
    labels = (q*inverse*simple.T).tolist()
    colours_weak = simple[[0, 1, 3], :]
    fixed = support.col_join(colours_weak)
    full = fixed.col_join(simple)
    assert (fixed.rank(), full.rank()) == (10, 11)
    candidates = [i for i, (a, b, c, d) in enumerate(labels) if not (a or b or d) and c]
    assert len(candidates) == 6
    for i in candidates:
        assert fixed.col_join(q.row(i)).rank() == 11
        assert full.col_join(q.row(i)).rank() == 11
    # Zero labels alone would not exclude the zero weight of an adjoint.
    # No projected SU(5) weight equals a root, so no ladder can act on it.
    root_labels = {tuple(sp.Matrix([row])*inverse*simple.T) for row in su5}
    assert all(tuple(row) not in root_labels for row in labels)
    # Distinguish the two tens (squared SU(5) length 6/5) from the fives.
    metric = (simple*inverse*simple.T).inv()
    content = Counter()
    for row, multiplicity in index.items():
        weight = sp.Matrix([row])
        label = weight*inverse*simple.T
        length = (label*metric*label.T)[0]
        content[length, simple.col_join(weight).rank()] += multiplicity
    assert content == {(sp.Rational(6, 5), 4): 20, (sp.Rational(4, 5), 5): 10}


def _check_plane_momenta(model, basis, a, ordered, q, original, roots):
    """R032: reconstruct the vertices independently of the charge enumeration."""
    from strings4d.a8_balance import _right_allowed, right_sums
    from strings4d.a8_masses import h_total, untwisted_matter
    from strings4d.class_v_sources import plane_data, remaining_sevens
    from strings4d.niemeier_a5d4_cubic import PhaseVertices

    left = basis[:, :24]
    assert not list(untwisted_matter(model, sp.Matrix([a])*left*ORTHO/6))
    phases = PhaseVertices(model, sp.Matrix([a])*left/6)
    assert phases.level_difference == sp.Rational(584, 3)
    vertices = {}
    for k in range(1, 6):
        for v in phases.matter_vertices(k):
            charge = tuple(sp.Matrix([v.left])*model.form[:24, :24]*left.T)
            key = (charge, k, v.scalar_h)
            assert key not in vertices
            vertices[key] = v
    assert sorted(vertices) == ordered
    fields = [vertices[key] for key in ordered]
    _check_cubic_bridge(ordered, fields)
    quintic = [fields[i] for i in (251, 50, 76, 305, 368)]
    assert h_total(*quintic) == (2, 2, 1)
    need = tuple(-sum(row) for row in zip(*(v.right for v in quintic), strict=True))
    assert {(r, t) for r in right_sums((1, 0, 0)) for t in right_sums((0, 1, 0))
            if tuple(x+y for x, y in zip(r, t, strict=True)) == need} == {
        ((0, 0, 0, -6, 0, 0, 6), (6, 0, -6, 0, 0, 0, 0))
    }

    def allowed(term):
        h = h_total(*term)
        return all(x.is_integer and x >= 1 for x in h) and _right_allowed(term, h)

    inside, rows = plane_data(q, original)
    target = (42, 42, 6, 6, 6, 12, 30)
    candidates = list(remaining_sevens(
        rows, target, passes=lambda ids: allowed([fields[inside[i]] for i in ids])
    ))
    assert len(candidates) == 34
    balanced = 0
    survivors = {}
    for ids in candidates:
        matrix = sp.Matrix([rows[i] for i in ids])
        if not matrix.det():
            continue
        weights = 4*sp.Matrix([target])*matrix.inv()
        if min(weights) <= 0:
            continue
        balanced += 1
        active = tuple(inside[i] for i in ids)
        if any(tuple(q.row(i)-q.row(j)) in roots for i, j in combinations(active, 2)):
            continue
        sources = []
        for j, powers in _sources(q, q[list(active), :]).items():
            degree = 1+sum(powers)
            if degree == 2 or (3 <= degree <= 9 and allowed(
                [fields[j]] + [fields[i] for i, n in zip(active, powers, strict=True)
                               for _ in range(n)]
            )):
                sources.append((j, degree))
        assert sorted(d for _, d in sources) == [2, 9, 9]
        assert (255, 9) in sources
        survivors[active] = (tuple(weights), sources)
    assert balanced == 16 and len(survivors) == 8
    assert survivors[48, 86, 99, 215, 221, 306, 334] == (
        (60, 72, 48, 72, 48, 108, 72), [(255, 9), (369, 9), (371, 2)]
    )
    _check_factor_currents(fields, rows, inside, target, q, roots, quintic)
    _check_ps_plane(q, fields, roots, original)


def _check_factor_currents(fields, rows, inside, target, q, roots, quintic):
    from strings4d.a8_balance import right_sums
    from strings4d.class_v_sources import factor_allowed, remaining_sevens

    first = sorted(right_sums((1, 0, 0)))
    second = sorted(r for r in right_sums((0, 1, 0)) if any(r[:3]))
    assert second == [(-6, 6, 0, 0, 0, 0, 0), (0, -6, 6, 0, 0, 0, 0), (6, 0, -6, 0, 0, 0, 0)]
    # Cartan component of [J,J†] vanishes. The unique normalized squared
    # magnitudes are the positive null vectors divided by their entry sums.
    assert sp.Matrix(first).T.nullspace() == [sp.Matrix([1, 1, 2, 1, 1])]
    assert sp.Matrix(second).T.nullspace() == [sp.ones(3, 1)]
    assert factor_allowed(quintic)
    candidates = list(remaining_sevens(
        rows, target, passes=lambda ids: factor_allowed([fields[inside[i]] for i in ids])
    ))
    assert len(candidates) == 127
    balanced = 0
    outcomes = Counter()
    clear = {}
    for ids in candidates:
        matrix = sp.Matrix([rows[i] for i in ids])
        if not matrix.det():
            continue
        weights = 4*sp.Matrix([target])*matrix.inv()
        if min(weights) <= 0:
            continue
        balanced += 1
        active = tuple(inside[i] for i in ids)
        if any(tuple(q.row(i)-q.row(j)) in roots for i, j in combinations(active, 2)):
            continue
        sources = _sources(q, q[list(active), :])
        degrees = []
        for j, powers in sources.items():
            term = [fields[j]] + [fields[i] for i, n in zip(active, powers, strict=True)
                                  for _ in range(n)]
            if len(term) <= 2 or factor_allowed(term):
                degrees.append(len(term))
        outcomes[min(degrees, default=None)] += 1
        if not degrees:
            clear[active] = (tuple(weights), {j: 1+sum(n) for j, n in sources.items()})
    assert balanced == 84
    assert outcomes == {2: 16, 11: 16, None: 8}
    assert clear[50, 83, 111, 186, 241, 334, 368] == (
        (96, 96, 36, 48, 36, 48, 96), {121: 4, 224: 5, 251: 4, 301: 8, 332: 5, 353: 10}
    )


def _check_ps_plane(q, fields, roots, original):
    """R037. Reconstruct the plane of #124 in the independent R027 ordering."""
    from strings4d.class_v_sources import _positive_cuts, factor_allowed, plane_data

    base = [2, 33, 109, 222, 289, 373, 406]
    b = q[base, :]
    target = (1, 1, 2, 1, 3, 1, 1)
    assert 12*sp.Matrix([target])*b == -sp.ones(1, q.rows)*q
    assert b.rank() == 7 and original.col_join(b).rank() == 11
    inside, rows = plane_data(q, b)
    assert len(inside) == len(set(rows)) == 32
    # Only 109 has a nonzero third coordinate. Fix it and choose six of 31.
    assert [i for i, row in zip(inside, rows, strict=True) if row[2]] == [109]
    fixed = inside.index(109)
    others = [i for i in range(len(rows)) if i != fixed]
    bits = [1 << i for i in range(len(rows))]
    forbidden = [sum(bits[j] for j in range(i)
                     if tuple(q.row(inside[i])-q.row(inside[j])) in roots)
                 for i in range(len(rows))]
    cuts = sorted(_positive_cuts(rows, target), key=int.bit_count)
    candidates = 0
    profiles = Counter()
    cubics = Counter()
    clear = {}
    for six in combinations(others, 6):
        ids = (*six, fixed)
        mask = sum(bits[i] for i in ids)
        if any(forbidden[i] & mask for i in ids) or not all(cut & mask for cut in cuts):
            continue
        candidates += 1
        matrix = sp.Matrix([rows[i] for i in ids])
        if not matrix.det():
            continue
        inverse = matrix.inv()
        weights = 4*sp.Matrix([target])*inverse
        if min(weights) <= 0:
            continue
        active = tuple(inside[i] for i in ids)
        # No external charge outside the span can be cancelled by these seven.
        pairs, higher, passed = [], [], []
        for j, powers in zip(inside, (-sp.Matrix(rows)*inverse).tolist(), strict=True):
            if not all(n.is_integer and n >= 0 for n in powers):
                continue
            assert sum(powers) >= 1
            if sum(powers) == 1:
                pairs.append(j)
                continue
            term = [fields[j]] + [fields[i] for i, n in zip(active, powers, strict=True)
                                  for _ in range(n)]
            higher.append(len(term))
            if factor_allowed(term):
                passed.append((j, len(term)))
                if len(term) == 3:
                    pair = tuple(sorted(i for i, n in zip(active, powers, strict=True)
                                        for _ in range(n)))
                    cubics[pair] += 1
        profiles[len(pairs), tuple(passed)] += 1
        if not passed:
            clear[tuple(sorted(active))] = (
                tuple(w for _, w in sorted(zip(active, weights, strict=True))),
                pairs, sorted(higher)
            )
    assert candidates == 224
    assert cubics == {(84, 289): 62, (144, 222): 62}
    assert profiles == {
        (5, ()): 4, (4, ()): 16, (5, ((255, 7),)): 16,
        (2, ((255, 3),)): 16, (3, ((255, 3),)): 24,
        (4, ((255, 3),)): 64, (5, ((255, 3),)): 20,
    }
    assert Counter((len(p), len(h)) for _, p, h in clear.values()) == {(5, 0): 4, (4, 4): 16}
    assert clear[tuple(base)] == (target, [13, 46, 157, 386, 417], [])
    assert clear[2, 33, 109, 222, 289, 373, 414] == (
        (2, 2, 2, 2, 4, 2, 2), [46, 157, 386, 417], [6, 6, 6, 8]
    )


def _check_cubic_bridge(ordered, fields):
    """R040: compare neutral triples, internal H and both momentum sums."""
    from itertools import combinations_with_replacement

    from strings4d.niemeier_a5d4_cubic import yukawas_from_momenta

    sectors = {k: [] for k in range(1, 6)}
    for (_, k, h), v in zip(ordered, fields, strict=True):
        assert tuple(6*x for x in h) == tuple(k*m % 6 for m in (1, 2, -3))
        sectors[k].append(v)
    assert [len(v) for v in sectors.values()] == [124, 96, 192, 8, 0]
    allowed = {}
    for t in combinations_with_replacement(range(1, 6), 3):
        if sum(t) % 6 or not all(sectors[k] for k in t):
            continue
        if all(sum(k*m % 6 for k in t) == 6 for m in (1, 2, -3)):
            allowed[t] = yukawas_from_momenta(*(sectors[k] for k in t))
    assert {t: len(v) for t, v in allowed.items()} == {(1, 1, 4): 0, (1, 2, 3): 448}
    triples = set(allowed[1, 2, 3])
    assert len(triples) == 448
    assert sum(b == fields[255] for _, b, _ in triples) == 14
    for i, j in ((84, 289), (222, 144)):
        assert (fields[i], fields[255], fields[j]) in triples
