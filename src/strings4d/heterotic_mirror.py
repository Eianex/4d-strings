"""Charged Ramond spectrum of the geometric standard embedding on E³/(S3 × C3).

The transverse helicity is fixed. Energies are in 1/72 and visible U(1)
charges in 1/6 units. The calculation uses generic invariant torus radii
with zero Wilson lines and the geometric lift without discrete torsion.
"""

from collections import Counter
from collections.abc import Callable, Iterable
from functools import cache
from itertools import product
from typing import NamedTuple, TypeVar

from .cubic_mirror import IDENTITY, Holonomy
from .e8_lattice import shifted_e8_momenta

ZERO_GAUGE = (0,) * 8
Weight = TypeVar("Weight")


class CartanShift(NamedTuple):
    """Geometric right angle and both left gauge shifts in sixths."""

    right: tuple[int, ...]
    first: tuple[int, ...]
    second: tuple[int, ...]


class Charge(NamedTuple):
    sixths: int
    e6_vector: int


def _signed_angles(element: Holonomy) -> tuple[int, ...]:
    """Cartan angles in sixths in a joint eigenbasis of a commuting pair."""
    if element.exchange:
        center_phase = 2 * element.third
        powers = (center_phase, center_phase + 3, center_phase + 3)
    else:
        powers = tuple(2 * phase for phase in element[:3])
    residues = tuple(v % 6 for v in powers)
    reduce_count = sum(residues) // 6
    reduction = sorted(range(3), key=residues.__getitem__, reverse=True)[:reduce_count]
    return tuple(v - (6 if i in reduction else 0) for i, v in enumerate(residues))


def fixed_component_trace(spatial: Holonomy, temporal: Holonomy) -> int:
    """Number of components of the spatial fixed locus preserved by a commuting insertion."""
    if spatial == IDENTITY:
        return 1
    if spatial.exchange:
        if spatial.third:
            return 3
        return 1 if temporal.third else 4
    if spatial.first == spatial.second == spatial.third:
        return 3 if temporal.exchange else 27
    return 9


def bosonic_twist_weight(angles: tuple[int, ...]) -> int:
    """Zero-point conformal weight in units of 1/72."""
    return sum((n % 6) * (6 - n % 6) for n in angles)


@cache
def ramond_ground_spins(angles: tuple[int, ...]) -> tuple[tuple[int, ...], ...]:
    """Internal shifted H momenta in sixths at external helicity +1/2."""
    bound = 27 - bosonic_twist_weight(angles)
    if bound < 0:
        return ()
    options = [range(-5 + (v + 3 + 5) % 6, 6, 6) for v in angles]
    return tuple(
        spin
        for spin in product(*options)
        if (sum(spin) - sum(angles) + 3) % 12 == 0 and sum(p * p for p in spin) == bound
    )


@cache
def oscillator_character(
    spatial: tuple[int, ...], temporal: tuple[int, ...],
) -> Counter[tuple[int, int]]:
    """Coefficients by level and temporal phase, both in sixths, up to level one."""
    states = Counter({(0, 0): 1})
    for twist, insertion in zip(spatial, temporal, strict=True):
        for sign in (-1, 1):
            level = (sign * twist) % 6 or 6
            for energy in range(level, 7):
                for phase in range(6):
                    states[energy, phase] += states[energy - level, (phase - sign * insertion) % 6]
    return states


SIXTH_ROOT_COEFFICIENTS = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))


def _dot(left: tuple[int, ...], right: tuple[int, ...]) -> int:
    return sum(a * b for a, b in zip(left, right, strict=True))


def _projection_traces(
    spatial: Holonomy,
    shifts: Callable[[Holonomy, bool], CartanShift],
    weight: Callable[[tuple[int, ...], tuple[int, ...]], Weight | None],
) -> Counter[Weight]:
    """Project the lattice and geometric Ramond states at one external helicity.

    The common gauge charges must be defined in both Cartan descriptions.
    Lattice-independent gauge oscillators at zero momentum carry zero such
    charge and are immaterial when `weight` selects nonzero weights.
    """
    centralizer = spatial.centralizer()
    terms = []
    for temporal in centralizer:
        cyclic = bool(spatial.exchange or temporal.exchange)
        terms.append((
            shifts(spatial, cyclic), shifts(temporal, cyclic),
            fixed_component_trace(spatial, temporal),
        ))
    return project_cartan_characters(
        terms, len(centralizer), lambda first, second, _level: weight(first, second),
    )


def project_cartan_characters(
    terms: Iterable[tuple[CartanShift, CartanShift, int]],
    centralizer_order: int,
    weight: Callable[[tuple[int, ...], tuple[int, ...], int], Weight | None],
    *,
    oscillators: Callable[[tuple[int, ...], tuple[int, ...]], Counter[tuple[int, int]]] = (
        oscillator_character
    ),
) -> Counter[Weight]:
    """Average shift characters with the fixed-component traces and oscillator levels."""
    weighted_terms = (
        (spatial, temporal, Counter({
            key: fixed * n for key, n in oscillators(spatial.right, temporal.right).items() if n
        }))
        for spatial, temporal, fixed in terms if fixed
    )
    return project_weighted_cartan_characters(weighted_terms, centralizer_order, weight)


def project_weighted_cartan_characters(
    terms: Iterable[tuple[CartanShift, CartanShift, Counter[tuple[int, int]]]],
    centralizer_order: int,
    weight: Callable[[tuple[int, ...], tuple[int, ...], int], Weight | None],
) -> Counter[Weight]:
    """Project when the oscillator characters already include geometric trace weights."""
    constant: Counter[Weight] = Counter()
    root: Counter[Weight] = Counter()
    for (twist, first, second), (insertion, first_insert, second_insert), oscillator in terms:
        spins = ramond_ground_spins(twist)
        if not spins:
            continue
        cocycle = _dot(first, first_insert) + _dot(second, second_insert) - _dot(twist, insertion)
        bound = 72 - bosonic_twist_weight(twist)
        for p1, n1 in shifted_e8_momenta(first, bound):
            for p2, n2 in shifted_e8_momenta(second, bound - n1):
                energy, remainder = divmod(bound - n1 - n2, 12)
                if remainder:
                    continue
                charge = weight(p1, p2, energy)
                if charge is None:
                    continue
                gauge_phase = _dot(p1, first_insert) + _dot(p2, second_insert)
                for spin in spins:
                    numerator = 2 * (gauge_phase - _dot(spin, insertion)) - cocycle
                    if numerator % 12:
                        raise ArithmeticError("nonintegral sixth-root phase")
                    for phase in range(6):
                        count = oscillator[energy, phase]
                        a, b = SIXTH_ROOT_COEFFICIENTS[(numerator // 12 + phase) % 6]
                        constant[charge] += a * count
                        root[charge] += b * count
    if any(root.values()) or any(n < 0 or n % centralizer_order for n in constant.values()):
        raise ArithmeticError("centralizer projection did not give nonnegative integers")
    return Counter({q: n // centralizer_order for q, n in constant.items() if n})


def _standard_shift(element: Holonomy, _cyclic: bool) -> CartanShift:
    right = _signed_angles(element)
    return CartanShift(right, right + (0,) * 5, ZERO_GAUGE)


def _standard_charge(first: tuple[int, ...], _second: tuple[int, ...]) -> Charge | None:
    abelian = first[0] + first[1] - 2 * first[2]
    trace = sum(first[:3])
    vector = trace // 6 if first[3:] == (6, 0, 0, 0, 0) and abs(trace) == 6 else 0
    return Charge(abelian, vector) if abelian or vector else None


def projected_charged_spectrum(spatial: Holonomy) -> Counter[Charge]:
    """Trace every state of nonzero Q and mark one vector weight per E6 multiplet."""
    return _projection_traces(spatial, _standard_shift, _standard_charge)
