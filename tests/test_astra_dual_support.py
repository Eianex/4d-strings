"""Finite charge certificates on the order6 snapshot, no spectrum engine needed."""

import json
from pathlib import Path

from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form

ROWS = json.loads(
    (Path(__file__).resolve().parents[1] / "agents/astra/dual_support.json").read_text()
)


def test_initial_pairs():
    assert len(ROWS) == 10 and len({tuple(row["id"]) for row in ROWS}) == 9
    for row, count in zip(ROWS, [1, 2, 2, 1, 1, 0, 0, 0, 0, 1], strict=True):
        assert row["bar"] == [[0, 1]] * count
        assert row["Q"][:-1] == row["bar"]
        assert row["Q"][-1] in ([1, 3], [2, 3])


def test_spectator_parity():
    # A gauge-neutral integer relation with odd parity rules out compensation.
    # The last column allows adding even parity. In the remaining row the
    # the parity row is in the rational charge row span, so this restricted test cannot decide.
    blocked = []
    for row in ROWS:
        cols = [p + [h] for _, h, p in row["spectators"]]
        target = Matrix([0] * 16 + [1])
        a = Matrix(cols + [[0] * 16 + [2]]).T
        blocked.append(hermite_normal_form(a) == hermite_normal_form(a.row_join(target)))
        if not blocked[-1]:
            assert a[:-1, :-1].rank() == a[:, :-1].rank() == 9
    assert blocked == [True] * 6 + [False] + [True] * 3


def test_minimal_pair_witnesses():
    for idx, labels in [(1, [1, 27, 31]), (2, [3, 18, 25])]:
        row = ROWS[idx]
        assert row["id"] == [314, 1424, idx - 1, 2 - idx, 0]
        triple = [(h, p) for i, h, p in row["spectators"] if i in labels]
        assert sorted(h for h, _ in triple) == [0, 0, 1]
        assert all(sum(p[j] for _, p in triple) == 0 for j in range(16))
