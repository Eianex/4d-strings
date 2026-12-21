"""Charge-only diagnostic on three triangular planes. See notes/triangle-quarks.md."""

from collections.abc import Mapping
from itertools import product

Vector = tuple[int, int]
Weight = tuple[Vector, Vector, Vector]  # weak, right, colour
TRIANGLE = ((1, 0), (0, 1), (-1, -1))


def length9(v: Vector) -> int:
    """Nine times squared length, in the basis of two triangle vertices."""
    x, y = v
    return x*x - x*y + y*y


def third_turn() -> tuple[Weight, ...]:
    """Full projected charge envelope, before oscillators or projection phases."""
    # 4 length9 >= 3 x^2 and similarly for y. Each length9 <= 6.
    line = [(x, y) for x, y in product(range(-2, 3), repeat=2)
            if (x+y) % 3 == 2 and length9((x, y)) <= 6]
    return tuple(w for w in product(line, repeat=3) if sum(map(length9, w)) <= 6)


def y6(left: Vector, right: Vector) -> int:
    """Six times Y in the colour reading of the three planes."""
    x, y = left
    a, b = right
    return -x-y + 2*a-4*b


def quark_counts(weights: Mapping[Weight, int]) -> tuple[int, int, int]:
    """Return anti-Q, anti-up, anti-down counts for a third-turn character.

    Input is Weyl invariant, one multiplicity per Cartan weight, with the
    fourth sector subtracted after conjugation if using signed counts.
    """
    if not weights.keys() <= set(third_turn()):
        raise ValueError("outside third-turn envelope")

    def count(weak: int, charge: int) -> int:
        # Anti-triplet highest weight -u_2 also occurs in the symmetric
        # sextet. Subtract the multiplicity at its highest weight 2u_0.
        total = 0
        for (left, right, colour), n in weights.items():
            if y6(left, right) != charge:
                continue
            spin = left[0]-left[1]
            total += n * ((spin == weak) - (spin == weak+2)) * (
                (colour == (1, 1)) - (colour == (2, 0)))
        return total

    return count(1, -1), count(0, -4), count(0, 2)


def net_quarks(weights: Mapping[Weight, int]) -> tuple[int, int, int]:
    """Net Q, anti-up, anti-down after three copies of the first-turn cube."""
    anti_q, anti_u, anti_d = quark_counts(weights)
    return 6-anti_q, anti_u-6, anti_d-3
