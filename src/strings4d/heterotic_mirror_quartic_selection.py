"""Full even-sector momentum and third-torus oscillator selection."""

from collections import Counter, defaultdict
from functools import cache, reduce
from itertools import product
from typing import NamedTuple

from .cubic_mirror import CLASS_REPRESENTATIVES, IDENTITY, Holonomy
from .e8_lattice import shifted_e8_momenta
from .heterotic_mirror import (
    bosonic_twist_weight,
    project_cartan_characters,
    ramond_ground_spins,
)
from .heterotic_mirror_cubic_selection import (
    CubicVertex,
    _charges,
    _conjugates,
    _projected_scalars,
    _scalar_weight,
)
from .heterotic_mirror_wilson import _projection_terms, _wilson_shift

_REPRESENTATIVE = {g: rep for rep in CLASS_REPRESENTATIVES for g in _conjugates(rep)}


@cache
def even_sector_momenta(vertex: CubicVertex) -> tuple[tuple[int, ...], ...]:
    """Lift a vertex to sixteen gauge momenta in the diagonal even-sector frame."""
    if vertex.spatial.exchange:
        raise ValueError("the even-sector frame requires an unexchanged rotation")
    twist, first, second = _wilson_shift(vertex.spatial, vertex.translation, False)
    level = vertex.weight.level
    bound = 72 - bosonic_twist_weight(twist) - 12 * level
    return tuple(
        p + q
        for p, n in shifted_e8_momenta(first, bound)
        for q, m in shifted_e8_momenta(second, bound - n)
        if n + m == bound and _scalar_weight(p, q, level) == vertex.weight
    )


def _picture_changing_deficits(rotations: tuple[Holonomy, ...]) -> set[tuple[int, ...]]:
    twists = [_wilson_shift(g, 0, False).right for g in rotations]
    spins = [ramond_ground_spins(twist) for twist in twists]
    # Two bosons and two fermions add one unit to the all-fermion sum.
    deficits = {tuple(6 + sum(col) for col in zip(*ss, strict=True))
                for ss in product(*spins)}
    return {deficit for deficit in deficits if sum(map(abs, deficit)) == 6}


class QuarticPartner(NamedTuple):
    vertex: CubicVertex
    multiplicity: int
    picture_changing_deficits: frozenset[tuple[int, ...]]


def quartic_partners(vevs: tuple[CubicVertex, ...]) -> tuple[QuarticPartner, ...]:
    """Possible external legs with three even-sector VEVs and one picture change."""
    if len(vevs) != 3 or any(v.spatial.exchange for v in vevs):
        raise ValueError("three even-sector VEVs are required")
    charges = [_charges(v.weight) for v in vevs]
    required = tuple(-sum(col) for col in zip(*charges, strict=True))
    translation = -sum(v.translation for v in vevs) % 3
    matched: dict[CubicVertex, set[tuple[int, ...]]] = defaultdict(set)
    multiplicities: dict[CubicVertex, int] = {}
    for rotations in product(*(_conjugates(v.spatial) for v in vevs)):
        target = reduce(Holonomy.compose, rotations, IDENTITY).inverse()
        deficits = _picture_changing_deficits((*rotations, target))
        if not deficits:
            continue
        branches = [v._replace(spatial=g) for v, g in zip(vevs, rotations, strict=True)]
        momenta = [even_sector_momenta(v) for v in branches]
        representative = _REPRESENTATIVE[target]
        for weight, count in _projected_scalars(representative, translation).items():
            if _charges(weight) != required:
                continue
            external = CubicVertex(target, translation, weight)
            possible = (*momenta, even_sector_momenta(external))
            if any(not any(map(sum, zip(*ps, strict=True))) for ps in product(*possible)):
                vertex = external._replace(spatial=representative)
                matched[vertex].update(deficits)
                multiplicities[vertex] = count
    return tuple(QuarticPartner(v, multiplicities[v], frozenset(matched[v]))
                 for v in sorted(matched))


def _third_holomorphic_character(
    twist: tuple[int, ...], insertion: tuple[int, ...],
) -> Counter[tuple[int, int]]:
    return Counter({(2, insertion[2] % 6): 1}) if twist[2] % 6 == 2 else Counter()


def third_holomorphic_multiplicity(vertex: CubicVertex) -> int:
    """Project the single holomorphic 1/3 oscillator of the third complex plane."""
    if vertex.spatial.exchange or vertex.spatial.third != 1 or vertex.weight.level != 2:
        return 0
    centralizer = vertex.spatial.centralizer()
    terms = _projection_terms(vertex.spatial, vertex.translation, centralizer)
    counts = project_cartan_characters(terms, 3 * len(centralizer), _scalar_weight,
                                      oscillators=_third_holomorphic_character)
    return counts[vertex.weight]
