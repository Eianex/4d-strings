"""Integer orbit and charge certificates for the two 314 supports."""

import json
from collections import Counter
from pathlib import Path

from sympy import Matrix, eye

DATA = json.loads(
    (Path(__file__).resolve().parents[1] / "agents/astra/parity_balance.json").read_text()
)
# Twice the three simple roots, followed by twice the commuting A1 root.
A = Matrix([0] * 8 + [2, 2, 0, 0, 0, 0, 0, 0])
B = Matrix([0] * 8 + [-1] * 8)
C = Matrix([0] * 8 + [0, 0, 0, 0, 0, 2, 2, 0])
D = Matrix([0] * 6 + [2, -2] + [0] * 8)
Z = Matrix([0] * 8 + [-2, -2, -1, -1, -1, 0, 0, -1])


def reflection(v):
    return eye(16) - v * v.T / 4


def cycles():
    x, y, z = map(reflection, [A, B, C])
    group = {tuple(eye(16))}
    todo = [eye(16)]
    while todo:
        g = todo.pop()
        for s in (x, y, z):
            h = g * s
            if tuple(h) not in group:
                group.add(tuple(h))
                todo.append(h)
    assert len(group) == 24
    return [g for t in group if (g := Matrix(16, 16, t)) ** 2 != eye(16) and g**4 == eye(16)]


def charge(p):
    q = Z.dot(Matrix(p))
    assert q % 12 == 0
    return (q // 12) % 4


def test_cycle_support():
    roots = Matrix.hstack(A, B, C, D)
    assert roots.T * roots == 4 * Matrix(
        [[2, -1, 0, 0], [-1, 2, -1, 0], [0, -1, 2, 0], [0, 0, 0, 2]]
    )
    assert 2 * Z == -A + 2 * B + C
    assert all(x % 8 == 0 for x in roots.T * Z)
    # Twice the three order-three shift numerators in the archived pair.
    shifts = Matrix(
        [
            [0] * 5 + [4, -2, -2, 2, -2] + [0] * 6,
            [0] * 5 + [4, 2, 2, 2, -2, 4, -2, -2, 0, 0, 0],
            [0, 0, 0, -2, 2, 0, 0, 0, 0, 0, 2, -2, 0, 2, -2, 0],
        ]
    )
    assert all(x % 12 == 0 for x in shifts * roots)
    group = cycles()
    assert len(group) == 6
    for i, m in enumerate(DATA):
        assert Matrix(m["roots"]) * roots == Matrix.zeros(3, 4)
        y = Matrix([2, -2, -2, -3, 3] + [0] * 5 + [[6, -6, 0], [-6, 0, 6]][i] + [0] * 3)
        assert not any(roots.T * y)
        support = set(map(tuple, m["support"]))

        for g in group:
            for flip in range(2):
                w = g * reflection(D) ** flip
                active = support.copy()
                for _ in range(3):
                    active.intersection_update(map(tuple, (w * Matrix(list(active)).T).T.tolist()))
                assert len(active) == [[24, 24], [22, 15]][i][flip]
                assert all(charge(p) == 0 for p in active)
                assert all(not any(roots[:, :3].T * Matrix(p)) for p in active)


def test_center_index():
    for i, m in enumerate(DATA):
        leptons = Counter()
        for name, s, p, _, n, _ in m["fields"]:
            if name in ("Q", "d"):
                assert charge(p) == 0
            else:
                assert name == "e"
                leptons[s, charge(p)] += n
        assert (
            leptons
            == [
                {(1, 0): 28, (-1, 0): 25, (1, 1): 4, (-1, 1): 4},
                {(1, 0): 41, (-1, 0): 36, (1, 2): 6, (-1, 3): 8},
            ][i]
        )
        indices = [leptons[1, k] - leptons[-1, (-k) % 4] for k in range(4)]
        assert indices == [[3, 4, 0, -4], [5, -8, 6, 0]][i]
