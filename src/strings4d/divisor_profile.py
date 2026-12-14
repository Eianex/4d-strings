"""Exact cyclic-group divisor profiles and their two-handle sewing kernel."""
from fractions import Fraction
from math import gcd, isqrt, lcm, prod


def divisors(n: int) -> list[int]:
    """Positive divisors, ordered by size."""
    if n < 1:
        raise ValueError("the group order must be positive")
    small = [k for k in range(1, isqrt(n) + 1) if n % k == 0]
    return small + [n // k for k in reversed(small) if k * k != n]


def _prime_factors(n: int) -> list[int]:
    primes = []
    p = 2
    while p * p <= n:
        if n % p == 0:
            primes.append(p)
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        primes.append(n)
    return primes


def totient(n: int) -> int:
    if n < 1:
        raise ValueError("n must be positive")
    for p in _prime_factors(n):
        n -= n // p
    return n


def minimal_orbit_profile(n: int) -> tuple[int, dict[int, int]]:
    """Return minimum label count and orbit multiplicities by stabilizer order."""
    ds = divisors(n)
    radical = prod(_prime_factors(n))
    orbits = {}
    for d in ds:
        t = n // d
        orbits[d], remainder = divmod(radical * totient(t), t)
        assert not remainder
    return n * radical, orbits


def sewing_kernel(n: int) -> list[list[Fraction]]:
    """Coefficients of a spectator factor 1/order on two joined handles."""
    ds = divisors(n)
    return [[Fraction(1, lcm(d, e)) for e in ds] for d in ds]


def sewing_det(n: int) -> Fraction:
    """Smith's determinant on the divisor set, rescaled by each divisor twice."""
    return prod((Fraction(totient(d), d * d) for d in divisors(n)), start=Fraction(1))


def sewing_gram_entry(d: int, e: int) -> Fraction:
    """Gram entry with integer incidence and positive totient weights."""
    return Fraction(sum(totient(t) for t in divisors(gcd(d, e))), d * e)
