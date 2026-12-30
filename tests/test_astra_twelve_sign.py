from fractions import Fraction as F

from agents.astra.scripts.twelve_sign import (
    ZERO,
    C,
    D,
    J,
    T,
    V,
    W,
    Y,
    add,
    basis,
    check_state,
    delta,
    dot,
    in_e8,
    roots,
    scale,
    v,
)


def test_root_and_defect():
    assert in_e8(J) and in_e8(add(scale(V[:8], 2), scale(C, -1)))
    assert dot(J, C) == F(7, 6)
    assert {(dot(J, C) / 2 + F(n, 2)) % 1 for n in range(2)} == {F(1, 12), F(7, 12)}
    assert all((n + 6 * s) % 12 for n in (1, 7) for s in (0, 1))
    assert tuple((2 * a) % 1 for a in v) == (F(1, 6), F(2, 3), F(1, 6))
    assert tuple((6 * a) % 1 for a in v) == (F(1, 2), 0, F(1, 2))


def test_level():
    assert in_e8(T) and in_e8(D) and in_e8(W)
    assert (dot(T, T), dot(D, D), dot(v, v)) == (30, 84, F(7, 24))
    assert 12 * delta == 6
    assert all(not in_e8(scale(V[8:], n)) for n in range(1, 12))
    assert dot(J + W, V) == 0 and dot(J + ZERO, V) == -F(5, 12)
    assert 2 * dot(Y + W, Y + W) == F(17, 3)
    # A pure sign added to this visible root can never repair the odd test.
    assert 12 * (dot(V[:8], V[:8]) - dot(v, v)) == -1


def test_currents():
    rs = set(roots())
    assert len(rs) == 240 and all(in_e8(r) and dot(r, r) == 2 for r in rs)
    active = [{r for r in rs if dot(r, t) % 12 == 0} for t in (T, D)]
    assert [len(x) for x in active] == [28, 14]
    assert all(dot(r, y) == 0 for block, y in zip(active, (Y, W), strict=True) for r in block)
    for i, j in [(0, 1), (1, 2), (3, 4)]:
        assert add(basis(i), scale(basis(j), -1)) in active[0]


def test_states():
    for i in range(3):
        for j in (3, 4):
            q = add(basis(i), basis(j))
            assert dot(C, q) % 1 == F(5, 6)
            assert check_state(q + ZERO, (-1, 0, 0), 0) == (F(1, 6), F(1, 6))
    for sign in (-1, 1):
        p = add(scale(basis(0), -1), scale(basis(7), sign))
        assert check_state(ZERO + p, (0, 0, 1), 1) == (-F(5, 12), F(sign - 1, 2))


def test_extension():
    counts = [[sum(k * dot(r, t) % 12 == 0 for r in roots()) for t in (T, D)] for k in (1, 2)]
    assert counts == [[28, 14], [38, 34]]
    assert all(any(k * a % 1 for a in v) for k in range(1, 12))
    assert 2 * dot(Y, Y) == F(5, 3)
    # Half of 1/12 mod 1 has exact order 24 in both branches.
    from math import gcd

    assert {x for x in range(24) if 2 * x % 24 == 2} == {1, 13}
    assert sum(gcd(x, 24) == 1 for x in range(24)) == 8
