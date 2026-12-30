from collections import Counter
from fractions import Fraction as F
from math import lcm

from agents.astra.scripts.sixth_criterion import (
    EXTRA,
    E,
    R,
    Z,
    character_group,
    multiplicities,
    odd_turns,
    row,
)
from agents.astra.scripts.thirds_lock import vacuum
from sympy import Matrix, diag, eye


def test_cyclotomic():
    turns = set(odd_turns())
    assert Counter(lcm(*(x.denominator for x in t)) for t in turns) == {1: 1, 3: 3, 7: 2}
    assert {tuple(int(7 * x) for x in t) for t in turns if t[0].denominator == 7} == {
        (1, 2, 4),
        (3, 5, 6),
    }
    assert {tuple(int(3 * x) for x in t) for t in turns if t[0].denominator != 7} == {
        (0, 0, 0),
        (0, 1, 2),
        (1, 1, 1),
        (2, 2, 2),
    }


def test_seven():
    # Only multipliers of odd order stabilize the holomorphic three eigenvalues.
    for triple in [(1, 2, 4), (3, 5, 6)]:
        assert [a for a in range(1, 7) if sorted(x * a % 7 for x in triple) == list(triple)] == [
            1,
            2,
            4,
        ]
    # In a rational two-plane only orders 1 or 3 occur among the odd orders above.
    assert all(len({x for x in t}) == 3 for t in odd_turns() if any(x.denominator == 7 for x in t))


def outcomes(gens):
    c = multiplicities(gens)
    return c[0, 0], c[0, 1], sum(c[1, p] - c[-1, p] for p in (0, 1))


def test_opposite_and_scalar():
    assert outcomes([E, R]) == (1, 0, 0)
    assert outcomes([row(6, 3, 0, 3, 3, 0), R]) == (0, 1, 0)
    assert outcomes([E, Z]) == (0, 0, 3)
    assert outcomes([E, Z, R]) == (0, 0, 1)
    g = character_group([E, Z])
    assert (F(1, 6), F(1, 6), F(2, 3)) in {x[:3] for x in g}
    assert vacuum((0, 1, 1, 4)) == -F(1, 6)


def test_extra_half():
    # One hexagon per plane: a sixty-degree turn in a triangular basis.
    r = Matrix([[0, -1], [1, 1]])
    gram = Matrix([[2, 1], [1, 2]])
    assert r**3 == -eye(2) and r.T * gram * r == gram
    gens = [E, R, EXTRA]
    assert outcomes(gens) == (0, 0, 1)
    group = character_group(gens)
    assert len(group) == 12 and all(sum(x[:3]) % 1 == 0 for x in group)
    assert not any(
        sorted(min(t, 1 - t) for t in x[:3]) == [F(1, 6), F(1, 6), F(1, 3)] for x in group
    )
    assert {
        vacuum((0, *(int(6 * t) for t in x[:3])))
        for x in group
        if lcm(*(t.denominator for t in x[:3])) == 6
    } == {F(0), F(-1, 3)}


def test_nonabelian():
    # The monomial group of 27 matrices, extended by a signed transposition.
    w = Matrix([[0, -1], [1, -1]])
    d = diag(eye(2), w, w**2)
    s = eye(6)[:, [2, 3, 4, 5, 0, 1]]
    e = -eye(6)[:, [2, 3, 0, 1, 4, 5]]
    z = diag(w, w, w)
    assert s * d * s.T * d.inv() in (z, z**2)
    H = {tuple(z**a * d**b * s**c) for a in range(3) for b in range(3) for c in range(3)}
    assert len(H) == 27 and all(tuple(e * g * e) in H for g in [d, s, z])
    assert e**2 == eye(6) and (e * z) ** 3 == e and (e * z) ** 4 == z


def test_eighths():
    from math import gcd

    def cycle(n):
        m = eye(n)[:, list(range(1, n)) + [0]]
        m[:, n - 1] = -m[:, n - 1]
        return m

    g = diag(cycle(4), cycle(2))
    assert g.T * g == eye(6) and g**8 == eye(6)
    assert g.charpoly().all_coeffs() == [1, 0, 1, 0, 1, 0, 1]
    assert sum((1, 2, -3)) == 0
    assert (
        sum(int((eye(6) - g ** gcd(i, j, 8)).det()) for i in range(8) for j in range(8)) == 8 * 48
    )
    levels = {
        -F(1, 2) + sum(min(F(t * j, 8) % 1, F(-t * j, 8) % 1) for t in (1, 2, -3)) / 2
        for j in range(8)
    }
    assert levels == {-F(1, 2), -F(1, 8), F(0)}
