"""Translation pairing, character multiplicities and explicit covariants of A29."""
import json
from itertools import product
from pathlib import Path

import sympy as sp

from strings4d.mixed_six_translations import (
    moved_quotient,
    order_three_characters,
    rank_mod_three,
    translation_commutator,
)
from strings4d.tri_cycle_family import LABELS, character_counts, matrix_term, weyl

DATA = Path(__file__).parent / "data"


def test_family_component_group():
    raw = json.loads((DATA / "tri_cycle_lattice.json").read_text())
    gram, a, i, shift = [sp.Matrix(raw[k][1])/raw[k][0]
                         for k in ("gram", "action", "fixed", "shift")]
    assert gram.det() == 1 and gram == gram.T and all(x % 2 == 0 for x in gram.diagonal())
    assert a * gram * a.T == gram and a**6 == sp.eye(28)
    assert i * a == i and shift * a == shift and (sp.eye(28)-a).rank() == 18
    assert (i * gram * i.T).det() == 972
    assert [moved_quotient(a**k) for k in (1, 2, 3)] == [(3, 3), (3, 3), (2, 2)]
    rows = order_three_characters(a)
    assert rows.shape == (12, 28)
    assert rank_mod_three(i) == 10 and rank_mod_three(i.col_join(rows)) == 12
    all_rows = i.col_join(rows)
    form = translation_commutator(a, gram, 1, all_rows)
    assert rank_mod_three(form) == 2 and form[:10, :] == sp.zeros(10, 22)
    assert (form + form.T).applyfunc(lambda x: x % 3) == sp.zeros(22)
    for k in range(1, 7):
        assert translation_commutator(a, gram, k, all_rows) == (k*form).applyfunc(lambda x: x % 3)
    # Choose representatives fixed by the order-two action, without changing
    # their class modulo three.
    reps = -rows * (sp.eye(28) + a**3)
    assert reps * a**3 == reps and (reps-rows).applyfunc(lambda x: x % 3) == sp.zeros(12, 28)
    assert translation_commutator(a, gram, 1, reps) == form[10:, 10:]


def test_triplicate_legs():
    raw = json.loads((DATA / "tri_cycle_lattice.json").read_text())
    g, i = [sp.Matrix(raw[k][1])/raw[k][0] for k in ("gram", "fixed")]
    inv = (i*g*i.T).inv()
    data = json.loads((DATA / "tri_cycle_boost.json").read_text())
    mixed = json.loads((DATA / "tri_cycle_mixed.json").read_text())
    legs = [data[j] for j in (51, 60, 105, 94, 90, 90, 80)]
    assert all(row in mixed for row in legs)
    assert [r[0] for r in legs] == [2, 2, 5, 4, 4, 4, 3]
    assert [r[4] for r in legs] == [3]*6 + [1]
    # No projected left energy beyond the fixed momentum on any leg.
    for _, q, _, energy, _ in legs:
        assert (sp.Matrix([q])*inv*sp.Matrix(q))[0] == 12*energy


def reduce_root(matrix, z):
    return matrix.applyfunc(lambda x: sp.rem(sp.expand(x), z*z + z + 1, z))


def test_weyl_characters_and_basis():
    assert character_counts() == dict.fromkeys(LABELS, 54)
    assert character_counts(symmetric_quarks=True) == dict.fromkeys(LABELS, 36)
    z = sp.Symbol("z")
    clock, inverse, shift = (weyl(t, z) for t in ((0, 1), (0, 2), (1, 0)))
    w = [weyl(label, z) for label in LABELS]
    for (a, b), m in zip(LABELS, w, strict=True):
        assert reduce_root(clock.T * m * inverse - z**a*m, z) == sp.zeros(3)
        assert reduce_root(shift.T * m * shift - z**b*m, z) == sp.zeros(3)
    basis = sp.Matrix.vstack(*(m.reshape(1, 9) for m in w))
    assert reduce_root(basis * basis.subs(z, z*z).T, z) == 3*sp.eye(9)


def test_matrix_units_in_every_character():
    # V=C=e_0 and H=(1,1,1) realize all matrix units for any total character.
    # The general nonzero V,C argument uses the tested Weyl basis in the note.
    z = sp.Symbol("z")
    v, h = [1, 0, 0], [1, 1, 1]
    for label, i, j in product(LABELS, range(3), range(3)):
        m = matrix_term((i, 0), (j, 0), label, v, v, h, z)
        expected = sp.zeros(3)
        expected[i, j] = 1
        assert reduce_root(m*m.subs(z, z*z).T, z) == expected*expected.T
        assert reduce_root(m.subs(z, z*z).T*m, z) == expected.T*expected
