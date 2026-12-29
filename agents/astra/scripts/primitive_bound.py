"""Primitive torus orbit and eta exponents at saturation, all arithmetic exact."""

from fractions import Fraction
from math import gcd


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def mobius(n):
    if n == 1:
        return 1
    return -sum(mobius(d) for d in divisors(n) if d < n)


def orbit(n):
    return [(a, b) for a in range(n) for b in range(n) if gcd(a, b, n) == 1]


def ceiling(n):
    pairs = orbit(n)
    return Fraction(24 * sum(a == 0 for a, b in pairs), len(pairs))


def exponents(n):
    return {n // d: Fraction(-24 * n * mobius(d), d * len(orbit(n))) for d in divisors(n)}


def cusp(n, c):
    """Leading exponent in q after slash, before multiplying by cusp width."""
    return sum(r * Fraction(gcd(c, m) ** 2, 24 * m) for m, r in exponents(n).items())


def trace(n):
    return -exponents(n)[1]
