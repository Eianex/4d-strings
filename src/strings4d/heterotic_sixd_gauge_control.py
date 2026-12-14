"""Six-dimensional control with order three on geometry and order six on gauge."""

from collections import Counter
from functools import cache

from .e8_lattice import shifted_e8_momenta
from .heterotic_mirror import _dot, bosonic_twist_weight, oscillator_character

# All shift and momentum coordinates are in sixths.
FIRST_SHIFT = (3, 3, 2, -2, 1, -1, 0, 0)
SECOND_SHIFT = (2, -2, 0, 2, -2, 0, 0, 0)
TANGENT_SHIFT = (2, -2)
LEVEL_DIFFERENCE = _dot(FIRST_SHIFT, FIRST_SHIFT) + _dot(SECOND_SHIFT, SECOND_SHIFT) - (
    _dot(TANGENT_SHIFT, TANGENT_SHIFT)
)
ZERO_GAUGE = (0,) * 8
ZERO_GEOMETRY = (0, 0)


def phase_numerator(k: int, first: tuple[int, ...], second: tuple[int, ...],
                    right: tuple[int, ...]) -> int:
    """Insertion phase in units of 1/72 turns before oscillator and fixed-point phases."""
    return (2 * (_dot(first, FIRST_SHIFT) + _dot(second, SECOND_SHIFT) - _dot(right, TANGENT_SHIFT))
            - k * LEVEL_DIFFERENCE) % 72


@cache
def gauge_shell(k: int) -> tuple[tuple[tuple[int, ...], tuple[int, ...], int], ...]:
    """Shifted momenta and unused left oscillator budget in units of 1/72."""
    tangent = tuple(k * a for a in TANGENT_SHIFT)
    first = tuple(k * a for a in FIRST_SHIFT)
    second = tuple(k * a for a in SECOND_SHIFT)
    bound = 72 - bosonic_twist_weight(tangent)
    return tuple(
        (p, q, bound - n - m)
        for p, n in shifted_e8_momenta(first, bound)
        for q, m in shifted_e8_momenta(second, bound - n)
    )


def vector_roots() -> tuple[tuple[int, ...], ...]:
    """All norm-two gauge currents, with the torus in its geometric vacuum."""
    return tuple(
        p + q for k in (0, 3) for p, q, remaining in gauge_shell(k)
        if remaining == 0 and phase_numerator(k, p, q, ZERO_GEOMETRY) == 0
    )


def hyper_weights(k: int) -> Counter[tuple[int, ...]]:
    """One external hyperino polarization, resolved by gauge weight.

    Conjugate weights enter the hypermultiplet count with a factor one half.
    """
    weights: Counter[tuple[int, ...]] = Counter()
    if k % 3 == 0:
        for p, q, remaining in gauge_shell(k):
            if remaining == 0:
                weights[p + q] += sum(phase_numerator(k, p, q, h) == 0
                                      for h in ((-3, 3), (3, -3)))
        if k == 0:
            weights[ZERO_GAUGE * 2] += 4
        return +weights

    spin = (-1, 1) if k % 3 == 1 else (1, -1)
    oscillators = oscillator_character(tuple(k * a for a in TANGENT_SHIFT), TANGENT_SHIFT)
    for p, q, remaining in gauge_shell(k):
        if remaining % 12 == 0:
            weights[p + q] += 9 * sum(
                oscillators[remaining // 12, exponent]
                for exponent in range(6)
                if (phase_numerator(k, p, q, spin) + 12 * exponent) % 72 == 0
            )
    return +weights
