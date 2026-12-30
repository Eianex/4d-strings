"""R8397: finite checks for the lattice-independent trace criterion."""

from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import gcd, lcm


def odd_blocks():
    # phi(d)<=6, d odd: primes 3,5,7 and possible 3^2.
    for d in (1, 3, 5, 7, 9):
        if d == 1:
            yield (F(0),)
            continue
        half = [F(j, d) for j in range(1, d // 2 + 1) if gcd(j, d) == 1]
        for signs in product((-1, 1), repeat=len(half)):
            yield tuple(s * x % 1 for s, x in zip(signs, half, strict=True))


def odd_turns():
    """Choose one eigenvalue per complex pair of an integral real rotation."""
    for size in (1, 2, 3):
        for blocks in combinations_with_replacement(odd_blocks(), size):
            angles = sum(blocks, ())
            if len(angles) == 3 and sum(angles) % 1 == 0:
                yield tuple(sorted(angles))


def add(x, y):
    return tuple((a + b) % 1 for a, b in zip(x, y, strict=True))


def character_group(gens):
    zero = tuple(F(0) for _ in gens[0])
    rows = {zero}
    for g in gens:
        rows = {
            add(x, tuple(n * t for t in g))
            for x in rows
            for n in range(lcm(*(v.denominator for v in g)))
        }
    return rows


def multiplicities(gens):
    """Rows: three right phases, exchange sign, charge. In turns."""
    group = character_group(gens)

    def count(s, p):
        return sum(
            all((row[i] + s * row[4] + p * row[3]) % 1 == 0 for row in group) for i in range(3)
        )

    return {(s, p): count(s, p) for s, p in product((0, 1, -1), (0, 1))}


def row(n, *values):
    return tuple(F(x, n) for x in values)


E = row(6, 3, 3, 0, 3, 0)
Z = row(6, 2, 2, 2, 0, -2)
R = row(6, 2, -2, 0, 0, -2)
EXTRA = row(6, 0, 3, 3, 0, 0)
