"""Mass blocks on the inversion-preserving six-VEV mirror direction."""

from collections import Counter
from functools import cache
from itertools import product
from typing import NamedTuple

from .cubic_mirror import CLASS_REPRESENTATIVES, IDENTITY, Holonomy
from .heterotic_mirror import oscillator_character, project_weighted_cartan_characters
from .heterotic_mirror_cubic_selection import CubicVertex, _scalar_weight
from .heterotic_mirror_hypercharge import (
    MIXED_DFLAT_FRAME,
    MIXED_HYPERCHARGE,
    standard_model_weight,
)
from .heterotic_mirror_marked_masses import _third_scalar_momentum
from .heterotic_mirror_wilson import WilsonWeight, _wilson_shift, affine_fixed_trace


@cache
def sixth_rotation_weights(
    spatial: Holonomy, translation: int, phase: int,
) -> Counter[WilsonWeight]:
    """Twisted weights of geometric eigenvalue exp(2 pi i phase/6) on the third torus."""
    if spatial == IDENTITY:
        raise ValueError("the sixth-rotation census is for twisted chiral fields")
    centralizer = spatial.centralizer()
    terms = []
    for temporal, insert, turn in product(centralizer, range(3), range(6)):
        # Rotation by pi/3 is a 240-degree rotation followed by inversion.
        fixed = affine_fixed_trace(
            spatial, translation, temporal, insert, (2 * turn) % 3, invert_third=bool(turn % 2),
        )
        if not fixed:
            continue
        cyclic = bool(spatial.exchange or temporal.exchange)
        shift = _wilson_shift(spatial, translation, cyclic)
        insertion = _wilson_shift(temporal, insert, cyclic)
        angle = (*insertion.right[:2], insertion.right[2] + turn)
        oscillators = oscillator_character(shift.right, angle)
        weighted = Counter({
            (level, (exponent - phase * turn) % 6): fixed * count
            for (level, exponent), count in oscillators.items() if count
        })
        terms.append((shift, insertion, weighted))
    return project_weighted_cartan_characters(terms, 18 * len(centralizer), _scalar_weight)


class ResidualCharge(NamedTuple):
    cartan: tuple[int, ...]
    exchange: int
    affine: int
    centre: int
    rotation: int

    def mass_partner(self) -> "ResidualCharge":
        """The charges whose sum with this field has the superpotential phase."""
        return ResidualCharge(
            tuple(-q for q in self.cartan), self.exchange,
            -self.affine % 3, -self.centre % 3, (-6 - self.rotation) % 36,
        )


def rotation_gauge_weight(left: tuple[int, ...], right: tuple[int, ...],
                          spectator: tuple[int, ...]) -> int:
    """Integer Cartan compensation of the third-torus rotation, in 36ths."""
    return 4 * (left[1] - right[1] - spectator[0]) - 2 * right[0]


def residual_charge(vertex: CubicVertex, phase: int) -> ResidualCharge:
    """Continuous and discrete charges after compensating the VEV phases by Cartans."""
    spatial, translation, weight = vertex
    (_, left, right, spectator) = MIXED_DFLAT_FRAME.orient(weight.visible)
    ((colour, weak), y) = standard_model_weight(weight, MIXED_DFLAT_FRAME, MIXED_HYPERCHARGE)
    affine_gauge = left[1] + right[0] + 2 * right[1]
    centre_gauge = affine_gauge - spectator[0]
    rotation_gauge = rotation_gauge_weight(left, right, spectator)
    return ResidualCharge(
        (*weight.hidden, weight.abelian, *colour, *weak, y),
        spatial.exchange, (translation - affine_gauge) % 3, (spatial.third - centre_gauge) % 3,
        (6 * phase - _third_scalar_momentum(spatial) - rotation_gauge) % 36,
    )


class RotationWeight(NamedTuple):
    vertex: CubicVertex
    phase: int
    multiplicity: int


def charged_mass_block(
    vertex: CubicVertex, phase: int,
) -> tuple[tuple[RotationWeight, ...], tuple[RotationWeight, ...]]:
    """Twisted sides of the Hessian block of a field with surviving Y or T charge."""
    target = residual_charge(vertex, phase)
    if not (vertex.weight.abelian or target.cartan[-1]):
        raise ValueError("the census excludes untwisted chiral singlets")
    partner = target.mass_partner()
    matches: dict[ResidualCharge, list[RotationWeight]] = {target: [], partner: []}
    sectors = (g for g in CLASS_REPRESENTATIVES if g != IDENTITY and g.exchange == target.exchange)
    for spatial, translation, turn in product(sectors, range(3), range(6)):
        for weight, count in sixth_rotation_weights(spatial, translation, turn).items():
            candidate = CubicVertex(spatial, translation, weight)
            charge = residual_charge(candidate, turn)
            if charge in matches:
                matches[charge].append(RotationWeight(candidate, turn, count))
    return tuple(matches[target]), tuple(matches[partner])
