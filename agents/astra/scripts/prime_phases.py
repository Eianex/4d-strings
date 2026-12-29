"""One twisted chiral NS oscillator space. Energies in sixths except vacuum()."""

from collections import Counter
from itertools import combinations_with_replacement
from math import gcd


def vacuum(angles, power=1):
    """Energy in units of the untwisted bosonic oscillator."""
    from fractions import Fraction

    from scripts.prime_steps import energy

    return sum(sum(energy(Fraction(min(k * power % 6, -k * power % 6), 6))) for k in angles)


def candidates():
    for angles in combinations_with_replacement(range(3), 4):
        if gcd(6, *angles) != 1:
            continue
        boson = min(k or 6 for k in angles)
        fermion = 3 - max(angles)
        if fermion == -6 * vacuum(angles):
            yield angles, boson, fermion


def character(angles=(0, 1, 1, 2), limit=12):
    """(level, twist charge, fermion parity) -> count relative to a single vacuum."""
    if any(k not in (0, 1, 2) for k in angles):
        raise ValueError("Use magnitudes below a half-turn, without fermion zero modes")
    states = Counter({(0, 0, 0): 1})
    for k in angles:
        for charge in (k, -k):
            for fermion in (0, 1):
                start = (charge + 3 * fermion) % 6 or 6
                for cost in range(start, limit + 1, 6):
                    old = states.copy()
                    for (level, phase, parity), count in old.items():
                        cap = (limit - level) // cost
                        for n in range(1, (min(cap, 1) if fermion else cap) + 1):
                            states[
                                level + n * cost,
                                (phase + n * charge) % 6,
                                (parity + n * fermion) % 2,
                            ] += count
    return states
