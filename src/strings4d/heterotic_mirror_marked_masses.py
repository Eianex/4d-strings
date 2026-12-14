"""Third-torus rotation constraints on masses of the marked mirror modes."""

from collections import Counter
from functools import cache
from itertools import product
from typing import NamedTuple

from .cubic_mirror import CLASS_REPRESENTATIVES, IDENTITY, Holonomy
from .heterotic_mirror import oscillator_character, project_weighted_cartan_characters
from .heterotic_mirror_cubic_selection import CubicVertex, _projected_scalars, _scalar_weight
from .heterotic_mirror_transverse import _transverse_base_powers, third_rotation_weights
from .heterotic_mirror_wilson import WilsonWeight, _wilson_shift, affine_fixed_trace


@cache
def scalar_rotation_weights(
    spatial: Holonomy, translation: int, rotation: int,
) -> Counter[WilsonWeight]:
    """Project the third rotation on oscillators and geometric components."""
    if spatial == IDENTITY:
        # The invariant untwisted Kähler moduli have zero scalar R charge.
        return _projected_scalars(spatial, translation) if rotation == 0 else Counter()
    if not spatial.exchange:
        return third_rotation_weights(spatial, translation, rotation)

    centralizer = spatial.centralizer()
    shift = _wilson_shift(spatial, translation, True)
    terms = []
    for temporal, insert, turn in product(centralizer, range(3), range(3)):
        fixed = affine_fixed_trace(spatial, translation, temporal, insert, turn)
        if not fixed:
            continue
        insertion = _wilson_shift(temporal, insert, True)
        angle = insertion.right
        geometric_angle = (*angle[:2], angle[2] + 2 * turn)
        oscillators = oscillator_character(shift.right, geometric_angle)
        weighted = Counter({
            (level, (phase - 2 * rotation * turn) % 6): fixed * count
            for (level, phase), count in oscillators.items() if count
        })
        terms.append((shift, insertion, weighted))
    return project_weighted_cartan_characters(terms, 9 * len(centralizer), _scalar_weight)


def _third_scalar_momentum(spatial: Holonomy) -> int:
    return (2 * spatial.third + 3 * spatial.exchange) % 6


def _combined_weight(first: WilsonWeight, second: WilsonWeight) -> WilsonWeight:
    hidden = tuple(a + b for a, b in zip(first.hidden, second.hidden, strict=True))
    visible = tuple(tuple(a + b for a, b in zip(left, right, strict=True))
                    for left, right in zip(first.visible, second.visible, strict=True))
    return WilsonWeight(hidden, visible, first.abelian + second.abelian, 0)


def _minimum_degree_with_vev(base: tuple[int, ...]) -> int:
    _, _, b, c1, c2, s = base
    minimum_pair = max(0, -c1) + max(0, -c2)
    total = max(minimum_pair, -b, -s)
    degree = sum(base) + 4 * total + 2
    # At zero VEV the levels enumerated here are massless. Adding a neutral
    # quartic gives the first term with at least one VEV for a degree-two pair.
    return degree if degree > 2 else degree + 4


class MassPartner(NamedTuple):
    vertex: CubicVertex
    rotation: int
    multiplicity: int
    minimum_degree: int


def marked_mass_partners(leg: CubicVertex, rotation: int) -> tuple[MassPartner, ...]:
    """All-degree Cartan, affine and R constraints on pairs involving one leg."""
    records = []
    for spatial, translation, phase in product(CLASS_REPRESENTATIVES, range(3), range(3)):
        if spatial.exchange != leg.spatial.exchange:
            continue
        for weight, count in scalar_rotation_weights(spatial, translation, phase).items():
            base = _transverse_base_powers(_combined_weight(leg.weight, weight))
            if base is None:
                continue
            _, _, b, c1, c2, s = base
            centre = leg.spatial.third + spatial.third + c1 + c2 + s
            affine = leg.translation + translation + b + c1 + c2
            r = (6 * (rotation + phase) - _third_scalar_momentum(leg.spatial)
                 - _third_scalar_momentum(spatial) - 2 * (c1 + c2) + 4 * s)
            if centre % 3 == affine % 3 == (r + 6) % 18 == 0:
                v = CubicVertex(spatial, translation, weight)
                records.append(MassPartner(v, phase, count, _minimum_degree_with_vev(base)))
    return tuple(sorted(records))
