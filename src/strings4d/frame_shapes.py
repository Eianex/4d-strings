"""Permutation-twisted bosons ("long strings") and cycle shapes of permutations.

A *cycle shape* (frame shape) is a mapping ``{cycle length: multiplicity}``, e.g. the M24 class
6A is ``{1: 2, 2: 2, 3: 2, 6: 2}`` (written 1^2 2^2 3^2 6^2). See
``notes/permutation-twist-mechanism.md`` and ``lean/FourDStrings/PermutationTwist.lean``.

Conventions: light-cone gauge, one chiral (left-moving) side, energies in units where a free
periodic boson has zero-point energy -1/24.
"""

from __future__ import annotations

from collections.abc import Mapping
from fractions import Fraction
from math import lcm

Shape = Mapping[int, int]


def strands(shape: Shape) -> int:
    """Number of permuted points (bosons)."""
    return sum(length * mult for length, mult in shape.items())


def order(shape: Shape) -> int:
    """Order of the permutation: lcm of the cycle lengths."""
    return lcm(*shape) if shape else 1


def fixed_points(shape: Shape) -> int:
    return shape.get(1, 0)


def twisted_vacuum(shape: Shape) -> Fraction:
    """Zero-point energy of the twisted sector: -(1/24) * sum over cycles of 1/length."""
    return -sum(Fraction(mult, 24 * length) for length, mult in shape.items())


def is_balanced(shape: Shape) -> bool:
    """Conway-Norton balanced: every length divides N and m_l = m_{N/l}."""
    n = order(shape)
    return all(n % ln == 0 and shape[ln] == shape.get(n // ln, 0) for ln in shape)


def level_matching_ok(shape: Shape) -> bool:
    """Orbifold consistency ("type 0") for a holomorphic c = 24 theory: the conformal weight
    of the twisted vacuum, 1 + twisted_vacuum, lies in (1/N) Z."""
    rho = 1 + twisted_vacuum(shape)
    return (rho * order(shape)).denominator == 1


def twisted_degeneracies(shape: Shape, max_level_steps: int) -> list[tuple[Fraction, int]]:
    """Chiral twisted-sector spectrum: [(L0 - 1 eigenvalue, number of states), ...].

    Generating function q^{E} * prod_l prod_{n>=1} (1 - q^{n/l})^{-m_l}, expanded in t = q^{1/N}
    up to ``max_level_steps`` steps of 1/N above the twisted vacuum.
    """
    n_ord = order(shape)
    coeffs = [0] * (max_level_steps + 1)
    coeffs[0] = 1
    for length, mult in shape.items():
        step = n_ord // length  # exponent of t for one mode 1/length
        for _ in range(mult):
            # multiply by prod_{k>=1} 1/(1 - t^{k*step}): one free boson's oscillators
            for k in range(1, max_level_steps // step + 1):
                e = k * step
                for i in range(e, max_level_steps + 1):
                    coeffs[i] += coeffs[i - e]
    e0 = twisted_vacuum(shape)
    return [(e0 + Fraction(i, n_ord), c) for i, c in enumerate(coeffs) if c]


def rule_shape(n: int, mult: int) -> dict[int, int]:
    """Uniform shape of the divisor rule: every divisor of n with the same multiplicity."""
    return {d: mult for d in range(1, n + 1) if n % d == 0}


M6A: dict[int, int] = {1: 2, 2: 2, 3: 2, 6: 2}
