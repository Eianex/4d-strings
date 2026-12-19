"""A2' on the type IIA side of CHL Z6: fixed points, orbit strata and D = 4, 5, 6 observables.

Author: opus-5.5-high (2026-12-16). Note: notes/core-iia.md (R210-R214).

R192 read the assumption A2' ("D - 2 = twisted index") through heterotic(T^4)/IIA(K3) duality as
"D - 2 = number of fixed points of the dual symplectic automorphism g of K3". This module checks,
with exact arithmetic only (Fractions, integers; sympy for one cyclotomic identity):

1. The fixed-point counts F(d) = 24/psi(d) follow from requiring that every K3/Z_d (d | N) has the
   string-orbifold Euler number 24 (each orbifold is again a K3).  psi is the Dedekind psi
   function, psi(d) = [SL(2,Z) : Gamma_0(d)], equal to sigma(d) for squarefree d.
2. The frame shape of g on H*(K3) is the orbit-type decomposition of chi(K3) = 24:
   m_d = chi(points whose g-orbit has d elements)/d.  For 6A: 2 fixed points, 2 orbits of size 2,
   2 of size 3, and a free part of Euler number 12 = 2 x 6.
3. The singular strata of K3/<g> (A5, A5, A2, A2, A1, A1 for 6A) have total rank 16 = 24 - 8, the
   rank of the coinvariant lattice: these are the would-be twisted moduli that the Schwarz-Sen RR
   embedding must remove.
4. Holomorphic Lefschetz: a fixed point of local type (z, 1/z) contributes 1/|1 - z|^2, and the sum
   is chi(O_K3) = 2.  Only for local rotation angle 60 degrees (order 6) is each contribution 1.
5. The CHL Z6 observables in D = 4, 5, 6: which depend on D, and whether any ties D - 2 to the 2.

Only the primes 2 and 3 (orders 2, 3, 4, 6, 8).
"""

from __future__ import annotations

from fractions import Fraction
from math import gcd

import sympy as sp

# Frame shapes of the symplectic automorphisms of K3 of order 2, 3, 4, 6, 8 on H*(K3, Q) = Q^24
# (Mukai, Invent. Math. 94 (1988) 183: M23 classes 2A, 3A, 4B, 6A, 8A).  {cycle length: count}.
SYMPLECTIC_SHAPES: dict[int, dict[int, int]] = {
    2: {1: 8, 2: 8},
    3: {1: 6, 3: 6},
    4: {1: 4, 2: 2, 4: 4},
    6: {1: 2, 2: 2, 3: 2, 6: 2},
    8: {1: 2, 2: 1, 4: 1, 8: 2},
}

# Local types of the fixed points of a generator g of order N: (a, count) means `count` points where
# g acts on the tangent plane as (zeta^a, zeta^-a), zeta = exp(2 pi i / N) (Nikulin 1979).
LOCAL_TYPES: dict[int, list[tuple[int, int]]] = {
    2: [(1, 8)],
    3: [(1, 6)],
    4: [(1, 4)],
    6: [(1, 2)],
    8: [(1, 1), (3, 1)],
}

CHI_K3 = 24
CHI_O_K3 = 2  # holomorphic Euler characteristic h^{0,0} + h^{0,2}


def divisors(n: int) -> list[int]:
    return [d for d in range(1, n + 1) if n % d == 0]


def prime_factors(n: int) -> list[int]:
    out, p = [], 2
    while p * p <= n:
        if n % p == 0:
            out.append(p)
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        out.append(n)
    return out


def mobius(n: int) -> int:
    ps, m = prime_factors(n), n
    for p in ps:
        m //= p
        if m % p == 0:
            return 0
    return (-1) ** len(ps)


def psi(n: int) -> int:
    """Dedekind psi: n prod_{p | n} (1 + 1/p) = index of Gamma_0(n) in SL(2, Z)."""
    r = Fraction(n)
    for p in prime_factors(n):
        r *= Fraction(p + 1, p)
    return int(r)


def sigma(n: int) -> int:
    """Sum of the divisors of n, e.g. sigma(6) = 1 + 2 + 3 + 6 = 12."""
    return sum(divisors(n))


def jordan2(n: int) -> int:
    """Number of pairs (a, b) in Z_n^2 that generate Z_n: n^2 prod_{p | n} (1 - 1/p^2)."""
    r = Fraction(n * n)
    for p in prime_factors(n):
        r *= Fraction(p * p - 1, p * p)
    return int(r)


def fixed_points_from_orbifold_euler(n: int) -> dict[int, Fraction]:
    """F(d) for d | n from the condition chi_orb(K3/Z_d) = 24 for every d | n.

    chi_orb(X/Z_d) = (1/d) sum_{(a,b) in Z_d^2} chi(Fix<g^a, g^b>), and the pairs generating the
    subgroup of order e are jordan2(e) in number, so 24 d = sum_{e | d} jordan2(e) F(e), F(1) = 24.
    """
    f: dict[int, Fraction] = {1: Fraction(CHI_K3)}
    for d in divisors(n)[1:]:
        rest = sum(jordan2(e) * f[e] for e in divisors(d) if e < d)
        f[d] = (CHI_K3 * d - rest) / jordan2(d)
    return f


def orbit_type_shape(n: int) -> dict[int, Fraction]:
    """m_d = chi(stratum of orbit size d)/d from the fixed-point counts (Mobius inversion).

    Points fixed by the subgroup of order s are those whose stabiliser order t is a multiple of s:
    F(s) = sum_{s | t | n} P(t), so P(s) = sum_{s | t | n} mu(t/s) F(t); orbit size d = n/s.
    """
    f = fixed_points_from_orbifold_euler(n)
    shape = {}
    for s in divisors(n):
        p = sum(mobius(t // s) * f[t] for t in divisors(n) if t % s == 0)
        shape[n // s] = p / (n // s)
    return shape


def lefschetz_traces(shape: dict[int, int], order: int) -> list[int]:
    """Tr(g^k | H*) = sum_{d | k} d m_d for k = 1, ..., order."""
    return [sum(d * m for d, m in shape.items() if k % d == 0) for k in range(1, order + 1)]


def singular_strata(n: int) -> list[tuple[int, int]]:
    """(stabiliser order s, number of singular points of K3/Z_n of type A_{s-1}), s > 1."""
    shape = orbit_type_shape(n)
    return [(n // d, int(m)) for d, m in sorted(shape.items()) if d < n and m]


def strata_rank(n: int) -> int:
    """Total rank of the A_{s-1} singularities = number of would-be twisted moduli."""
    return sum((s - 1) * count for s, count in singular_strata(n))


def local_contribution(n: int, a: int) -> sp.Expr:
    """1/((1 - z)(1 - 1/z)) for z = exp(2 pi i a/n): holomorphic Lefschetz term of one point."""
    z = sp.exp(2 * sp.pi * sp.I * a / n)
    return sp.nsimplify(sp.simplify(1 / sp.expand_complex((1 - z) * (1 - 1 / z))))


def holomorphic_lefschetz(n: int) -> sp.Expr:
    return sp.simplify(sum(c * local_contribution(n, a) for a, c in LOCAL_TYPES[n]))


def chl_observables(dim: int, shape: dict[int, int] | None = None) -> dict:
    """CHL Z_N with frame shape `shape` (default 6A) on the 24 light-cone left bosons, in D = dim.

    The 4 always-fixed bosons are the D - 2 transverse ones plus 6 - D left torus directions
    (R192), so the frame shape on 24 is the same for D = 4, 5, 6.  Untwisted invariant left
    internal oscillators: (number of cycles) - (D - 2); right-moving graviphotons: 10 - D.
    """
    shape = shape or SYMPLECTIC_SHAPES[6]
    cycles = sum(shape.values())
    m1 = shape[1]
    n_v = cycles - (dim - 2)
    return {
        "D": dim,
        "m1 (Lefschetz)": m1,
        "internal m1 = m1 - (D-2)": m1 - (dim - 2),
        "vector multiplets": n_v,
        "graviphotons": 10 - dim,
        "rank": n_v + 10 - dim,
        "half-BPS eta weight": Fraction(cycles, 2),
        "twisted vacua": [Fraction(-1, 24) * sum(Fraction(m * gcd(d, k) ** 2, d)
                                                 for d, m in shape.items())
                          for k in (1, 2, 3)],
        "electric-magnetic S-duality": dim == 4,
    }



def siegel_weight(shape: dict[int, int]) -> int:
    """k with k + 2 = weight of the eta product = (number of cycles)/2 (David-Jatkar-Sen)."""
    return sum(shape.values()) // 2 - 2


def coincidences() -> dict[int, dict[str, int]]:
    """For each order: m1, Siegel weight k, chi(O_K3); 6A is the only one with k = m1."""
    return {n: {"m1": s[1], "k": siegel_weight(s), "chi_O": CHI_O_K3}
            for n, s in SYMPLECTIC_SHAPES.items()}
