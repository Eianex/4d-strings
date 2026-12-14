"""Cartesian E8 lattice moments, with shifts and momenta in sixths."""

from functools import cache
from itertools import product
from math import isqrt


@cache
def shifted_e8_momenta(
    shift: tuple[int, ...], bound: int
) -> tuple[tuple[tuple[int, ...], int], ...]:
    """Return (6p, 36 p²) for p in E8 + shift/6 with 36 p² ≤ bound."""
    if bound < 0:
        return ()
    radius = isqrt(bound)
    shift_sum = sum(shift)
    moments = []
    for parity in (0, 3):
        # 6(p - shift/6) has entries all 0 or all 3 modulo 6.
        options = [range(-radius + (v + parity + radius) % 6, radius + 1, 6) for v in shift]
        for p in product(*options):
            if (sum(p) - shift_sum) % 12:
                continue
            norm = sum(x * x for x in p)
            if norm <= bound:
                moments.append((p, norm))
    return tuple(moments)
