"""R039: obstruction residues and rank-three construction, exact arithmetic."""

from itertools import product

import sympy as sp

from strings4d.intrinsic_fusion import DUAL, GRAM, A, B, grade, gradings, low_shells


def test_parity_obstructions():
    # m,n are pairings with A,B. Twice the projected norm is 6m²+3n².
    assert [(m, n) for m, n in product(range(2), repeat=2)
            if (6*m*m+3*n*n) % 4 == 0] == [(0, 0)]
    # If two complementary vectors on one line had twice-norms 2 and
    # odd modulo four, their doubled inner product would square to 2 mod 4.
    assert {(2*k) % 4 for k in (1, 3)} == {2}
    assert {k*k % 4 for k in range(4)} == {0, 1}
    assert [k for k in range(6) if 2*k % 6 == 2] == [1, 4]


def test_global_sixth_grading():
    assert GRAM == GRAM.T and GRAM.is_positive_definite
    assert all(x % 2 == 0 for x in GRAM.diagonal())
    assert GRAM.det() == 72
    shells = dict(low_shells())
    assert shells[A] == 2 and shells[B] == 4
    assert (sp.Matrix([A])*DUAL*sp.Matrix(B))[0] == 0
    assert set(gradings()) == set(product((2, 5), (1, 4), (3,)))
    for chi in gradings():
        channels = set()
        for a, b in product(shells, repeat=2):
            if (shells[a], shells[b]) != (2, 4) or (grade(chi, a), grade(chi, b)) != (1, 2):
                continue
            c = tuple(-x-y for x, y in zip(a, b, strict=True))
            if shells.get(c) == 6:
                assert grade(chi, c) == 3
                channels.add((a, b, c))
        assert len(channels) == 2
        assert (A, B, (-2, -2, -1)) in channels
        assert shells[0, 1, 0] == 1 and grade(chi, (0, 1, 0)) in (1, 4)


def test_neutral_cubic_labels():
    from itertools import combinations_with_replacement

    neutral = {t for t in combinations_with_replacement(range(1, 6), 3) if sum(t) % 6 == 0}
    assert len(neutral) == 6
    shells = dict(low_shells())
    for chi in gradings():
        found = set()
        for a, b in combinations_with_replacement(shells, 2):
            c = tuple(-x-y for x, y in zip(a, b, strict=True))
            if c not in shells or shells[a]+shells[b]+shells[c] != 12:
                continue
            labels = tuple(sorted(grade(chi, p) for p in (a, b, c)))
            if labels[0]:
                found.add(labels)
        assert found == neutral
