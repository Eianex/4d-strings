"""Covering genera and cylinder vacuum energies for cyclic permutations."""
from fractions import Fraction
from math import gcd

from .divisor_profile import divisors


def cubic_cover_genus(n: int, exponents: tuple[int, int, int]) -> int:
    """Genus over one n-cycle for neutral holonomies with a primitive leg."""
    if n < 2 or sum(exponents) % n or not any(gcd(n, a) == 1 for a in exponents):
        raise ValueError("need a neutral triple with a primitive leg on an n-cycle")
    return (n + 2 - sum(gcd(n, a) for a in exponents)) // 2


def minimum_mixed_cover(n: int) -> tuple[int, tuple[int, int, int]] | None:
    """Minimum genus and example of (primitive, proper, proper) exponents.

    Both proper legs must be nonidentity. Return None if no such triple exists.
    """
    if n < 2:
        raise ValueError("the cycle length must be at least two")
    for d in divisors(n):
        if 1 < d < n and gcd(d, n // d) == 1:
            q, r = d, n // d
            triple = (-(q + r) % n, q, r)
            return cubic_cover_genus(n, triple), triple
    return None


def power_vacuum_ratio(n: int, a: int) -> Fraction:
    """E0(g^a)/E0(g) with equal multiplicity of each cycle length dividing n."""
    ds = divisors(n)
    return sum(Fraction(gcd(d, a)**2, d) for d in ds) / sum(Fraction(1, d) for d in ds)
