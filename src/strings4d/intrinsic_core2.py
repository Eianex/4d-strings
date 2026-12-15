"""R125-R127, R129: the assumptions P1, A2 and F of the intrinsic-4D chain (R124), re-examined.

* R125: P1 (twisted vacuum exactly -1/N) is replaced by level matching (N E_g in Z, the only
  condition modular invariance imposes on a cyclic orbifold) together with D_left = D_right,
  where the right-moving side allows only D in {2, 4, 6, 8} (R120: GSO by spectral flow needs
  c_R in 3Z, the weight-1/2 chiral primary needs c_R >= 3).
* R126: A2 (spacetime bosons = the 1-cycles of the permutation) is an ansatz. Every cycle has an
  invariant diagonal, so the g-invariant subspace has dimension sum_d m_d, and for generalised
  automorphisms (characteristic polynomial prod (x^d - 1)^{m_d}, any m_d in Z) the honest
  counting is by eigenvalue multiplicities.
* R127: F (no twisted sector trivial on the left), what is lost without it.

Conventions as in frame_shapes: light-cone, a periodic boson has vacuum energy -1/24.
Only the primes 2 and 3 (owner direction, MANDATE section 4).
"""

from __future__ import annotations

from collections.abc import Iterator
from fractions import Fraction
from math import gcd, lcm

from sympy import divisors, mobius, totient

from strings4d.frame_shapes import Shape, fixed_points, level_matching_ok, order, twisted_vacuum
from strings4d.intrinsic_core import RIGHT_C, power, shapes


def right_dimensions() -> list[int]:
    """D allowed by the right-moving side of R120: c_R = 12 - 3(D - 2)/2 in 3Z (spectral-flow
    GSO) and c_R >= 3 (a chiral primary of weight 1/2 needs h <= c/6)."""
    out = []
    for d in range(2, 11):
        c = Fraction(2 * RIGHT_C - 3 * (d - 2), 2)
        if c.denominator == 1 and c % 3 == 0 and c >= 3:
            out.append(d)
    return out


def vacuum_quanta(shape: Shape) -> Fraction:
    """k = -N E_g: the twisted vacuum in units of the smallest mode 1/N (P1 is k = 1)."""
    return -order(shape) * twisted_vacuum(shape)


def level_matched_all_powers(shape: Shape) -> bool:
    return all(level_matching_ok(power(shape, j)) for j in range(1, order(shape)))


def cycles(shape: Shape) -> int:
    """Dimension of the g-invariant subspace of a permutation: one diagonal per cycle."""
    return sum(shape.values())


def level_matched_census(divisible_by: int = 6, divides: int | None = None):
    """Genuine 2,3-smooth permutations of the 24 left bosons with level matching N E_g in Z and
    6 | N (or N | ``divides``). Rows: (shape, N, k = -N E_g, m_1, cycles, all powers matched)."""
    out = []
    for s in shapes():
        n = order(s)
        if divides is not None:
            if divides % n:
                continue
        elif n % divisible_by:
            continue
        if not level_matching_ok(s):
            continue
        out.append((dict(sorted(s.items())), n, int(vacuum_quanta(s)), fixed_points(s), cycles(s),
                    level_matched_all_powers(s)))
    return sorted(out, key=lambda r: (r[2], r[1], -r[3]))


# ------------------------------------------------- generalised automorphisms (R126, reading iv)

def eigen_energy(k: int) -> Fraction:
    """Twisted vacuum of one block with the primitive k-th roots of unity as eigenvalues
    (a real boson with eigenvalue e^{2 pi i t}, 0 <= t < 1, gives -1/24 + t(1 - t)/4)."""
    return sum((Fraction(-1, 24) + Fraction(j, k) * (1 - Fraction(j, k)) / 4
                for j in range(k) if gcd(j, k) == 1), Fraction(0))


def generalised_frames(n: int, dim: int = 24) -> Iterator[tuple[dict[int, int], dict[int, int]]]:
    """All automorphisms of order exactly n of a ``dim``-dimensional real space with rational
    characteristic polynomial, as (a, m): a_k >= 0 the multiplicity of the cyclotomic factor
    Phi_k (eigenvalue multiplicity per primitive k-th root), m_d the generalised frame shape
    (prod (x^d - 1)^{m_d}, m_d in Z), related by Moebius inversion."""
    ks = [int(k) for k in divisors(n)]

    def rec(i: int, rest: int) -> Iterator[dict[int, int]]:
        if i == len(ks):
            if rest == 0:
                yield {}
            return
        k, ph = ks[i], int(totient(ks[i]))
        for a in range(rest // ph + 1):
            for tail in rec(i + 1, rest - a * ph):
                yield ({k: a} | tail) if a else tail

    for a in rec(0, dim):
        if not a or lcm(*a) != n:
            continue
        m = {d: sum(int(mobius(e // d)) * a.get(e, 0) for e in ks if e % d == 0) for d in ks}
        yield a, {d: v for d, v in m.items() if v}


def generalised_p1(n: int) -> list[tuple[dict[int, int], int, int]]:
    """Generalised automorphisms of order n with P1 (vacuum -1/n). Rows (m, D_inv, D_fix):
    D_inv = 2 + dim of the invariant subspace (spacetime = all invariant directions, internal
    twist fixed-point free), D_fix = 2 + m_1 (the A2 count)."""
    out = []
    for a, m in generalised_frames(n):
        e = sum((v * eigen_energy(k) for k, v in a.items()), Fraction(0))
        if e == Fraction(-1, n):
            out.append((m, 2 + a.get(1, 0), 2 + m.get(1, 0)))
    return out
