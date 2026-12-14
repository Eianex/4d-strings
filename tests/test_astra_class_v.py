"""R027: compare two Cartan supports in the rigid class V spectrum (#106)."""

from collections import Counter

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
