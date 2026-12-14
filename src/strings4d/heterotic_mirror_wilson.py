"""A commuting order-three Wilson line on the nonabelian toroidal mirror."""

from collections import Counter
from functools import cache
from itertools import product
from typing import NamedTuple

import numpy as np
import sympy as sp
from sympy.matrices.normalforms import smith_normal_decomp

from .cubic_mirror import Holonomy
from .e8_alcove import SIMPLE_DOUBLED
from .e8_lattice import shifted_e8_momenta
from .heterotic_mirror import CartanShift, _dot, project_cartan_characters
from .heterotic_mirror_six_a import (
    ABELIAN_GENERATOR,
    E6_SIMPLE_FIRST_DOUBLED,
    E6_SIMPLE_SECOND_DOUBLED,
    ORDER_SIX_SECOND_SHIFT,
    _shift,
)
from .mixed_six_cusp import root_components

WILSON_DOUBLED = (0, 0, 0, 0, -2, -2, 4, 0)
CENTRAL_DOUBLED = tuple(-x for x in ORDER_SIX_SECOND_SHIFT)

_COVER_BASIS = sp.eye(6)
_COVER_BASIS[0, 0] = 3
for _coordinate in (1, 2, 3):
    _COVER_BASIS[_coordinate, 0] = -1
_COVER_INVERSE = _COVER_BASIS.inv()
_TRANSLATION = sp.eye(6).row(0) * _COVER_INVERSE
_OMEGA = sp.Matrix([[0, 1], [-1, -1]])
_EXCHANGE = sp.eye(6)
_EXCHANGE.row_swap(0, 2)
_EXCHANGE.row_swap(1, 3)
_EXCHANGE[4, 4] = _EXCHANGE[5, 5] = -1


def _central_roots() -> tuple[tuple[int, ...], ...]:
    """Doubled roots invariant under the original central order-three shift."""
    roots = (tuple(x // 3 for x in p) for p, norm in shifted_e8_momenta((0,) * 8, 72)
             if norm == 72)
    return tuple(r for r in roots if _dot(r, CENTRAL_DOUBLED) % 12 == 0)


def _inside_e6(root: tuple[int, ...]) -> bool:
    return any(_dot(root, simple) for simple in E6_SIMPLE_SECOND_DOUBLED)


def wilson_root_census() -> Counter:
    """Count allowed E8/3E8 residues by the two surviving root systems."""
    simple = np.array(SIMPLE_DOUBLED, dtype=np.int64)
    representatives = np.array(list(product(range(3), repeat=8)), dtype=np.int64) @ simple
    valid = (np.einsum("ij,ij->i", representatives, representatives) % 24 == 0)
    valid &= (representatives @ np.array(CENTRAL_DOUBLED, dtype=np.int64) % 12 == 0)
    roots = _central_roots()
    inside = [_inside_e6(r) for r in roots]
    root_array = np.array(roots, dtype=np.int64)
    census: Counter = Counter()
    for selected in (representatives[valid] @ root_array.T % 12 == 0):
        labels = []
        for in_e6 in (True, False):
            part = [r for r, keep, e6 in zip(roots, selected, inside, strict=True)
                    if keep and e6 == in_e6]
            labels.append(root_components(sp.eye(8), part) if part else ())
        census[tuple(labels)] += 1
    return census


@cache
def wilson_a2_factors() -> tuple[tuple[tuple[int, ...], ...], ...]:
    """Doubled simple roots of A2³ in E6 followed by the spectator A2."""
    roots = {r for r in _central_roots() if _dot(r, WILSON_DOUBLED) % 12 == 0}
    components = []
    while roots:
        seed = min(roots)
        roots.remove(seed)
        frontier, component = [seed], {seed}
        while frontier:
            root = frontier.pop()
            adjacent = {r for r in roots if _dot(r, root)}
            roots.difference_update(adjacent)
            component.update(adjacent)
            frontier.extend(adjacent)
        positive = {r for r in component if next(x for x in r if x) > 0}
        decomposable = {
            tuple(x + y for x, y in zip(a, b, strict=True)) for a, b in product(positive, repeat=2)
        }
        components.append(tuple(sorted(positive - decomposable)))
    return tuple(sorted(components, key=lambda group: (not _inside_e6(group[0]), group)))


def hexagonal_rotation(element: Holonomy) -> sp.Matrix:
    """Row action on the three copies of the hexagonal torus lattice."""
    return _EXCHANGE**element.exchange * sp.diag(*(_OMEGA**phase for phase in element[:3]))


@cache
def _cover_rotation(element: Holonomy) -> sp.Matrix:
    return _COVER_BASIS * hexagonal_rotation(element) * _COVER_INVERSE


@cache
def _fixed_components(element: Holonomy, translation: int):
    diagonal, left, right = smith_normal_decomp(sp.eye(6) - _cover_rotation(element), domain=sp.ZZ)
    factors = tuple(diagonal.diagonal())
    rank = sum(d != 0 for d in factors)
    response = translation * _TRANSLATION * right
    if any(x % 1 for x in response[rank:]):
        return (), rank, left
    points = tuple(
        sp.Matrix([[(response[i] + offset) / factors[i] for i, offset in enumerate(offsets)]
                   + [0] * (6 - rank)])
        for offsets in product(*(range(abs(d)) for d in factors[:rank]))
    )
    return points, rank, left


@cache
def affine_fixed_trace(
    spatial: Holonomy, a: int, temporal: Holonomy, b: int, third_turns: int = 0,
    *, invert_third: bool = False,
) -> int:
    """Fixed components under an insertion and optional rotation of the third torus."""
    points, rank, basis = _fixed_components(spatial, a)
    inverse = basis.inv()
    rotation = _cover_rotation(temporal)
    if third_turns or invert_third:
        third = -_OMEGA**third_turns if invert_third else _OMEGA**third_turns
        rotation = rotation * sp.diag(sp.eye(4), third)
    linear = basis * rotation * inverse
    offset = b * _TRANSLATION * inverse
    return sum(int(not any(x % 1 for x in (point * linear + offset - point)[:rank]))
               for point in points)


class WilsonWeight(NamedTuple):
    hidden: tuple[int, ...]
    visible: tuple[tuple[int, ...], ...]
    abelian: int
    level: int


def _weight(first: tuple[int, ...], second: tuple[int, ...], level: int) -> WilsonWeight | None:
    hidden = tuple(_dot(first, root) // 12 for root in E6_SIMPLE_FIRST_DOUBLED)
    visible = tuple(tuple(_dot(second, root) // 12 for root in simple)
                    for simple in wilson_a2_factors())
    abelian = _dot(first, ABELIAN_GENERATOR)
    if abelian or any(hidden) or any(map(any, visible)):
        return WilsonWeight(hidden, visible, abelian, level)
    return None


def _wilson_shift(element: Holonomy, translation: int, cyclic: bool) -> CartanShift:
    angles, first, second = _shift(element, cyclic)
    extended = tuple(x + translation * u for x, u in zip(second, WILSON_DOUBLED, strict=True))
    return CartanShift(angles, first, extended)


def _projection_terms(spatial: Holonomy, translation: int, centralizer: tuple[Holonomy, ...]):
    for temporal, b in product(centralizer, range(3)):
        cyclic = bool(spatial.exchange or temporal.exchange)
        yield (
            _wilson_shift(spatial, translation, cyclic),
            _wilson_shift(temporal, b, cyclic),
            affine_fixed_trace(spatial, translation, temporal, b),
        )


@cache
def projected_wilson_weights(spatial: Holonomy, translation: int) -> Counter[WilsonWeight]:
    """One-helicity charged spectrum of an affine sector at generic large radii."""
    centralizer = spatial.centralizer()
    terms = _projection_terms(spatial, translation, centralizer)
    return project_cartan_characters(terms, 3 * len(centralizer), _weight)
