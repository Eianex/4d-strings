"""Cartan and space-group constraints on cubic terms along the mirror direction."""

from collections import Counter
from functools import cache
from itertools import product
from typing import NamedTuple

import sympy as sp

from .cubic_mirror import CLASS_REPRESENTATIVES, ELEMENTS, IDENTITY, Holonomy
from .heterotic_mirror import _dot, project_cartan_characters, ramond_ground_spins
from .heterotic_mirror_hypercharge import mixed_dflat_support
from .heterotic_mirror_six_a import _shift
from .heterotic_mirror_wilson import (
    _TRANSLATION,
    WilsonWeight,
    _cover_rotation,
    _fixed_components,
    _projection_terms,
    _weight,
    _wilson_shift,
    wilson_a2_factors,
)

_ZERO_GAUGE = (0,) * 8


class CubicVertex(NamedTuple):
    spatial: Holonomy
    translation: int
    weight: WilsonWeight


@cache
def _conjugates(spatial: Holonomy) -> frozenset[Holonomy]:
    return frozenset(h.compose(spatial).compose(h.inverse()) for h in ELEMENTS)


@cache
def _inverse_product_classes(first: Holonomy, second: Holonomy) -> tuple[Holonomy, ...]:
    inverse_products = {a.compose(b).inverse()
                        for a, b in product(_conjugates(first), _conjugates(second))}
    return tuple(g for g in CLASS_REPRESENTATIVES if inverse_products & _conjugates(g))


def _scalar_weight(first: tuple[int, ...], second: tuple[int, ...], level: int) -> WilsonWeight:
    neutral = WilsonWeight((0,) * 6, ((0, 0),) * 4, 0, level)
    return _weight(first, second, level) or neutral


def _untwisted_geometric_weight(
    first: tuple[int, ...], second: tuple[int, ...], level: int,
) -> WilsonWeight | None:
    # The charged untwisted weights are gauge roots. At level one retain
    # only the neutral states from geometric oscillators.
    return _scalar_weight(first, second, level) if level == 6 else None


@cache
def _projected_scalars(spatial: Holonomy, translation: int) -> Counter[WilsonWeight]:
    centralizer = spatial.centralizer()
    terms = _projection_terms(spatial, translation, centralizer)
    weight = _untwisted_geometric_weight if spatial == IDENTITY else _scalar_weight
    return project_cartan_characters(terms, 3 * len(centralizer), weight)


def _charges(weight: WilsonWeight) -> tuple[int, ...]:
    return (*weight.hidden, *(q for factor in weight.visible for q in factor), weight.abelian)


def cubic_partners(first: CubicVertex, second: CubicVertex) -> Counter[CubicVertex]:
    """Third legs allowed by the preserved Cartans and finite holonomy.

    The untwisted entry includes geometric chiral multiplets. A general
    coupling also requires fixed-component labels, right spin and a
    nonzero correlator.
    """
    required = tuple(-a - b for a, b in zip(_charges(first.weight), _charges(second.weight),
                                          strict=True))
    translation = -(first.translation + second.translation) % 3
    return Counter({
        CubicVertex(spatial, translation, weight): count
        for spatial in _inverse_product_classes(first.spatial, second.spatial)
        for weight, count in _projected_scalars(spatial, translation).items()
        if _charges(weight) == required
    })


def marked_yukawa_vertices() -> tuple[CubicVertex, CubicVertex, CubicVertex]:
    """The three original vertices, with the oscillator levels in sixths."""
    g = CLASS_REPRESENTATIVES[-1]
    g2 = g.compose(g)
    _, first, second = _shift(g, True)
    opposite_first = tuple(-a for a in first)
    opposite_second = tuple(-a for a in second)
    return (
        CubicVertex(g, 0, _weight(first, second, 1)),
        CubicVertex(g2, 0, _weight(_ZERO_GAUGE, opposite_second, 2)),
        CubicVertex(g2.compose(g), 0, _weight(opposite_first, _ZERO_GAUGE, 3)),
    )


class CentralCubicOrbit(NamedTuple):
    size: int
    allowed: tuple[bool, ...]
    phase_product_trivial: bool


def _central_cubic_momenta(vertices: tuple[CubicVertex, ...]) -> tuple[tuple[int, ...], ...]:
    roots = sp.Matrix([root for factor in wilson_a2_factors() for root in factor])
    inverse = 12 * roots.inv()
    moments = [inverse * sp.Matrix([q for factor in v.weight.visible for q in factor])
               for v in vertices]
    if any(not q.is_integer for p in moments for q in p):
        raise ArithmeticError("nonintegral sixths in the second gauge momentum")
    return tuple(tuple(map(int, momentum)) for momentum in moments)


def _order_three_ground_phases(
    spatial: Holonomy, translation: int, temporal: Holonomy, insertion: int,
    moments: tuple[tuple[int, ...], ...],
) -> tuple[int, ...]:
    cyclic = bool(temporal.exchange)
    twist, first, second = _wilson_shift(spatial, translation, cyclic)
    angle, first_insert, second_insert = _wilson_shift(temporal, insertion, cyclic)
    spin, = ramond_ground_spins(twist)
    cocycle = _dot(first, first_insert) + _dot(second, second_insert) - _dot(twist, angle)
    numerators = [2 * (_dot(p, second_insert) - _dot(spin, angle)) - cocycle for p in moments]
    if any(n % 12 for n in numerators):
        raise ArithmeticError("nonintegral sixth-root phase")
    return tuple(n // 12 % 6 for n in numerators)


def central_cubic_orbits() -> tuple[CentralCubicOrbit, ...]:
    """Fixed-point orbits for the surviving cubic source of the six-field direction."""
    fields = mixed_dflat_support()
    a = CubicVertex(*fields[0][:3])
    c = CubicVertex(*fields[4][:3])
    partner, = cubic_partners(a, c)
    moments = _central_cubic_momenta((a, c, partner))
    if any(sum(coordinate) for coordinate in zip(*moments, strict=True)):
        raise ArithmeticError("the three gauge momenta must sum to zero")
    spatial, translation, _ = a
    points, rank, basis = _fixed_components(spatial, translation)
    if rank != 6:
        raise ArithmeticError("the central cubic requires isolated fixed points")
    labels = {tuple(x % 1 for x in point): i for i, point in enumerate(points)}
    inverse = basis.inv()
    actions = []
    for temporal, insertion in product(spatial.centralizer(), range(3)):
        linear = basis * _cover_rotation(temporal) * inverse
        offset = insertion * _TRANSLATION * inverse
        permutation = tuple(labels[tuple(x % 1 for x in point * linear + offset)]
                            for point in points)
        phases = _order_three_ground_phases(spatial, translation, temporal, insertion, moments)
        actions.append((permutation, phases))

    phase_trivial = all(sum(phases) % 6 == 0 for _, phases in actions)
    seen: set[int] = set()
    orbits = []
    for seed in range(len(points)):
        if seed in seen:
            continue
        orbit = {permutation[seed] for permutation, _ in actions}
        stabilizer = [phase for permutation, phase in actions if permutation[seed] == seed]
        allowed = tuple(all(exponent == 0 for exponent in character)
                        for character in zip(*stabilizer, strict=True))
        orbits.append(CentralCubicOrbit(len(orbit), allowed, phase_trivial))
        seen.update(orbit)
    return tuple(orbits)
