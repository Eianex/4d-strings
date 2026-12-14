"""Exact low levels for the nine-cubic orbifold with four simultaneous swaps.

Weights use units of 1/48 and charges use units of 1/6. All level truncations
apply separately to left and right weights. The geometric lift and diagonal
spin choices are described in the accompanying research note.
"""

from collections import Counter
from collections.abc import Iterator
from math import gcd, isqrt
from typing import NamedTuple

WEIGHT_BOUND = 80


class State(NamedTuple):
    left_weight: int
    right_weight: int
    left_charge: int
    right_charge: int


Spectrum = Counter[State]
VACUUM = State(0, 0, 0, 0)


def _oscillator_counts(max_level: int, colors: int) -> list[int]:
    counts = [1] + [0] * max_level
    for _ in range(colors):
        for weight in range(1, max_level + 1):
            for level in range(weight, max_level + 1):
                counts[level] += counts[level - weight]
    return counts


def _seed_states(phase: int, ramond: bool, bound: int) -> Iterator[tuple[State, int, int]]:
    """Yield the state, oscillator multiplicity and full spin parity.

    The seed lattice is Γ={(nL,nR) in Z²: nL−nR in 3Z}. Its spatial coset
    is Γ+r(1,1)/2−phase(2,−2), with r=1 for Ramond. Here left and right
    are twice the lattice momenta, which are also charges in sixths.
    """
    momentum_bound = isqrt(bound // 2)
    momenta = [n for n in range(-momentum_bound, momentum_bound + 1) if n % 2 == ramond]
    descendants = _oscillator_counts(bound // 48, colors=1)
    for left in momenta:
        for right in momenta:
            difference = (left - right) // 2
            if (difference + phase) % 3:
                continue
            parity = (-1) if ((difference + 4 * phase) // 3 + ramond) % 2 else 1
            for left_level, left_count in enumerate(descendants):
                left_weight = 2 * left**2 + 48 * left_level
                for right_level, right_count in enumerate(descendants):
                    right_weight = 2 * right**2 + 48 * right_level
                    if left_weight <= bound and right_weight <= bound:
                        state = State(left_weight, right_weight, left, right)
                        yield state, left_count * right_count, parity


def _multiply(first: Spectrum, second: Spectrum, bound: int) -> Spectrum:
    product: Spectrum = Counter()
    for a, first_count in first.items():
        for b, second_count in second.items():
            left = a.left_weight + b.left_weight
            right = a.right_weight + b.right_weight
            if left <= bound and right <= bound:
                state = State(left, right, a.left_charge + b.left_charge,
                              a.right_charge + b.right_charge)
                product[state] += first_count * second_count
    return product


def _pair_traces(spatial_power: int, ramond: bool, bound: int,
                 singleton: Spectrum) -> tuple[Spectrum, Spectrum]:
    if spatial_power % 2 == 0:
        pair_swap = Counter({
            State(*(2 * value for value in state)): count * parity
            for state, count, parity in _seed_states(spatial_power, ramond, bound // 2)
        })
        return _multiply(singleton, singleton, bound), pair_swap

    pair: Spectrum = Counter()
    pair_swap: Spectrum = Counter()
    if bound < 3:
        return pair, pair_swap
    # A spatial double cover is Ramond. Its base weight is h_cover/2+1/16.
    for state, count, parity in _seed_states(2 * spatial_power, True, 2 * bound - 6):
        lh, rh, lq, rq = state
        covered = State(lh // 2 + 3, rh // 2 + 3, lq, rq)
        # A+B lifts the temporal exchange to a deck half-turn and J^spatial_power.
        half_turn = lh - rh + 32 * spatial_power * (lq + rq)
        if half_turn % 48:
            raise ArithmeticError("nonintegral exchange parity on the double cover")
        deck_sign = -1 if (half_turn // 48) % 2 else 1
        # A+B has periodic time precisely when the base spatial circle is NS.
        pair[covered] += count
        pair_swap[covered] += count * deck_sign * (1 if ramond else parity)
    return pair, pair_swap


def internal_traces(spatial_power: int, ramond: bool, bound: int = WEIGHT_BOUND
                    ) -> tuple[Spectrum, Spectrum]:
    """Return the ordinary and exchange-inserted traces, before projection."""
    if bound < 0:
        raise ValueError("weight bound must be nonnegative")
    spatial_power %= 6
    singleton = Counter({state: count for state, count, _ in
                         _seed_states(spatial_power, ramond, bound)})
    pair, pair_swap = _pair_traces(spatial_power, ramond, bound, singleton)
    uninserted = permutation_inserted = singleton
    for _ in range(4):
        uninserted = _multiply(uninserted, pair, bound)
        permutation_inserted = _multiply(permutation_inserted, pair_swap, bound)
    return uninserted, permutation_inserted


def scalar_invariants(trace: Spectrum) -> Spectrum:
    """Retain states invariant under the diagonal cubic phase J."""
    return Counter({state: count for state, count in trace.items()
                    if (state.left_charge + state.right_charge) % 6 == 0})


def permutation_invariants(uninserted: Spectrum, inserted: Spectrum) -> Spectrum:
    """Apply the order-two projector to an ordinary and an inserted trace."""
    projected: Spectrum = Counter()
    for state, count in uninserted.items():
        numerator = count + inserted[state]
        if not 0 <= numerator <= 2 * count or numerator % 2:
            raise ArithmeticError("exchange trace is incompatible with a sign projection")
        if numerator:
            projected[state] = numerator // 2
    return projected


def _external_modes(ramond: bool, bound: int) -> Iterator[tuple[int, int, int]]:
    charge_bound = isqrt(bound // 6)
    descendants = _oscillator_counts(bound // 48, colors=3)
    for charge in range(-charge_bound, charge_bound + 1):
        if charge % 2 == ramond:
            for level, count in enumerate(descendants):
                weight = 6 * charge**2 + 48 * level
                if weight <= bound:
                    yield weight, 3 * charge, count


def physical_levels(spatial_power: int, ramond: bool, bound: int = WEIGHT_BOUND
                    ) -> Counter[int]:
    """Count level-matched NS–NS or RR states after the transverse GSO filter."""
    ordinary, inserted = internal_traces(spatial_power, ramond, bound)
    internal = permutation_invariants(scalar_invariants(ordinary), scalar_invariants(inserted))
    external = tuple(_external_modes(ramond, bound))
    levels: Counter[int] = Counter()
    for (lh, rh, lq, rq), count in internal.items():
        for left_weight, left_charge, left_count in external:
            total_weight = lh + left_weight
            if total_weight > bound or (lq + left_charge) % 12 != 6:
                continue
            for right_weight, right_charge, right_count in external:
                if total_weight == rh + right_weight and (rq + right_charge) % 12 == 6:
                    levels[total_weight] += count * left_count * right_count
    return levels


def raw_ns_vacuum_by_order() -> Counter[int]:
    """Count q^(-1/2) q̄^(-1/2) coefficients in the raw NS label orbits."""
    by_order: Counter[int] = Counter()
    for a in range(6):
        ordinary, inserted = internal_traces(a, ramond=False, bound=0)
        for b in range(6):
            by_order[6 // gcd(a, b, 6)] += (inserted if b % 2 else ordinary)[VACUUM]
    return by_order
