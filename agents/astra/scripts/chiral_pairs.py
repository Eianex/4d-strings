"""Common fixed axes, charge traces and rational supersymmetric turns."""

from fractions import Fraction
from itertools import product
from math import gcd, lcm

from sympy import Matrix, eye


def closure(gens):
    group = {eye(3).as_immutable()}
    todo = list(group)
    while todo:
        g = todo.pop()
        for h in gens:
            k = (g * h).as_immutable()
            if k not in group:
                group.add(k)
                todo.append(k)
    return group


def fixed(*elements):
    return 3 - Matrix.vstack(*(g - eye(3) for g in elements)).rank()


def pair_counts(group):
    commuting = [(g, h) for g, h in product(group, repeat=2) if g * h == h * g]
    return len(group), fixed(*group), len(commuting), sum(fixed(g, h) == 0 for g, h in commuting)


def rotations():
    """Each irreducible rational block uses phi(m) real directions."""
    blocks = []
    for m in range(2, 73):
        angles = tuple(Fraction(k, m) for k in range(1, m // 2 + 1) if gcd(k, m) == 1)
        if len(angles) <= 3:
            blocks.append(angles)

    def extend(turn):
        if turn and any(
            sum(x * y for x, y in zip(turn, signs, strict=True)) % 1 == 0
            for signs in product((-1, 1), repeat=len(turn))
        ):
            order = lcm(*(x.denominator for x in turn))
            if len([p for p in (2, 3, 5, 7) if order % p == 0]) >= 2:
                yield order, tuple(sorted(int(x * order) for x in turn))
        for b in blocks:
            if len(turn) + len(b) <= 3:
                yield from extend(turn + b)

    return set(extend(()))


def candidate_pairs(n, angles):
    """Ordered torus insertions with no common internal fixed vector."""
    return {
        (a, b)
        for a, b in product(range(n), repeat=2)
        if all(a * k % n or b * k % n for k in angles)
    }
