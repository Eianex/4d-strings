from fractions import Fraction as F

from agents.astra.scripts.hidden_families import (
    HD,
    HQ,
    HU,
    D,
    E,
    L,
    Q,
    U,
    X,
    classes,
    cost,
    electric,
    matrix,
    threshold,
)
from sympy import Matrix, zeros

FAMILY = {Q, U, D, L, E}
K = F(5, 3)


def test_visible():
    for k in (1, K):
        fields = sorted(classes(k))
        assert set(fields) == FAMILY | ({X} if k == K else set())
        assert matrix(fields).nullspace() == [Matrix([int(f in FAMILY) for f in fields])]
    fields = classes(F(8, 3))
    assert fields == FAMILY | {X, (-1, 1, 1, 8)}
    assert len(matrix(sorted(fields)).nullspace()) == 2


def test_hidden_intervals():
    allowed = classes(F(8, 3), True)
    breaks = {threshold(f) for f in allowed if threshold(f) >= 1}
    assert breaks == {1, K, 2, F(8, 3)}
    for k in (1, K, 2):
        fields = sorted(classes(k, True))
        joint = matrix(fields).col_join(electric(fields))
        assert len(joint.nullspace()) == 1 + (k >= K)
        assert all(
            v[fields.index(Q)] - v[fields.index(L)] == 4 * v[fields.index(HQ)]
            for v in joint.nullspace()
        )
        assert joint * Matrix([int(f in FAMILY) for f in fields]) == zeros(joint.rows, 1)
    assert threshold(HD) == K


def test_exception():
    fields = [Q, U, D, HQ, HU, HD]
    n = Matrix([4, 4, 4, 1, 1, 1])
    assert matrix(fields) * n == zeros(6, 1)
    assert electric(fields) * n == zeros(electric(fields).rows, 1)
    assert [cost(f) + F(f[3] ** 2, 36) / K for f in fields[3:]] == [F(9, 10), F(3, 5), 1]
    assert all((y + 2 * c + 3 * (w + h - 2)) % 6 == 0 for c, w, h, y in fields)
    assert sum(3 * w * n[i] for i, (_, w, h, _) in enumerate(fields) if h == 2) == 12
    assert sum(3 * h * n[i] for i, (_, w, h, _) in enumerate(fields) if w == 2) == 18
