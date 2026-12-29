"""Comprobación dirigida del plan 2 × 3. Un solo lado, sin proyecciones."""

from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import gcd


def cycles(step):
    return [d // gcd(d, step) for d in (1, 2, 3, 6) * 2 for _ in range(gcd(d, step))]


def energy(t):
    return -F(1, 12) + t * (1 - t) / 2, -F(1, 24) + t * t / 2


def counts(modes):
    # Primeros dos niveles en sextos. Cada oscilador fermiónico se ocupa una vez.
    a = [1, 0, 0]
    for cost, fermion in modes:
        for i in range(2, cost - 1, -1) if fermion else range(cost, 3):
            a[i] += a[i - cost]
    return a


def test_prime_steps():
    for step, vacuum, fixed, size in [
        (0, 1, 24, 24),
        (3, F(1, 2), 8, 16),
        (1, F(1, 6), 2, 8),
        (4, F(1, 3), 6, 12),
    ]:
        ds = cycles(step)
        assert sum(ds) == 24 and len(ds) == size and ds.count(1) == fixed
        assert sum(F(1, 24 * d) for d in ds) == vacuum
    assert energy(F(1, 6)) == (-F(1, 72), -F(1, 36))
    # Control discreto de la deducción continua, en unidades de 1/24 de vuelta.
    solutions = []
    for turns in combinations_with_replacement([F(i, 24) for i in range(12)], 4):
        if min(t or 1 for t in turns) != F(1, 6) or max(turns) != F(1, 3):
            continue
        if sum(sum(energy(t)) for t in turns) == -F(1, 6):
            solutions.append(turns)
    assert solutions == [(0, F(1, 6), F(1, 6), F(1, 3))]
    left = [(6 * k // d, False) for d in cycles(1) for k in (1, 2) if 6 * k <= 2 * d]
    right = []
    for t in solutions[0]:
        for cost, fermion in [
            (t or 1, False),
            (1 - t, False),
            (F(1, 2) - t, True),
            (F(1, 2) + t, True),
        ]:
            if cost <= F(1, 3):
                assert (6 * cost).denominator == 1
                right.append((int(6 * cost), fermion))
    assert counts(left) == [1, 2, 7]
    assert counts(right) == [1, 3, 8]


if __name__ == "__main__":
    test_prime_steps()
