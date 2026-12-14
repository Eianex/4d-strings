"""Transverse F selection when both hidden-T weights have VEVs."""

from itertools import product
from typing import NamedTuple

from .cubic_mirror import CLASS_REPRESENTATIVES, IDENTITY
from .heterotic_mirror_cubic_selection import CubicVertex
from .heterotic_mirror_mass_blocks import residual_charge, sixth_rotation_weights
from .heterotic_mirror_transverse import _transverse_base_powers


class TBreakingSource(NamedTuple):
    degree: int
    vertex: CubicVertex
    phase: int
    multiplicity: int


def _minimum_interaction_degree(
    base: tuple[int, ...], rotation: int, charged_vevs: int,
) -> int | None:
    """Minimize over the two neutral quartics and the pair of opposite T charges."""
    _, _, b, c1, c2, s = base
    quartic_minimum = max(max(0, -c1) + max(0, -c2), -b, -s)
    # S is inversion-odd on its fixed labels. It contributes 18 in the
    # sixth-rotation units. The last two VEVs each contribute 21.
    deficit = -6 - rotation - 21 * charged_vevs - 18 * s
    if deficit % 6:
        return None
    degrees = []
    for quartics in (quartic_minimum, quartic_minimum + 1):
        pairs = (deficit - 18 * quartics) % 36 // 6
        degree = 1 + sum(base) + 4 * quartics + charged_vevs + 2 * pairs
        # The orbifold fields are massless. Two additional quartics
        # preserve the rotation and give the next degree on this branch.
        degrees.append(degree if degree >= 3 else degree + 8)
    return min(degrees)


def t_breaking_f_sources() -> tuple[TBreakingSource, ...]:
    """Lowest possible interaction degree for each twisted transverse weight."""
    twisted = (g for g in CLASS_REPRESENTATIVES if g != IDENTITY)
    sources = []
    for spatial, translation, phase in product(twisted, range(3), range(6)):
        for weight, multiplicity in sixth_rotation_weights(spatial, translation, phase).items():
            if weight.abelian % 9:
                continue
            charged_vevs = abs(weight.abelian) // 9
            if (spatial.exchange - charged_vevs) % 2:
                continue
            base = _transverse_base_powers(weight._replace(abelian=0))
            if base is None:
                continue
            vertex = CubicVertex(spatial, translation, weight)
            charge = residual_charge(vertex, phase)
            if charge.affine or charge.centre:
                continue
            degree = _minimum_interaction_degree(base, charge.rotation, charged_vevs)
            if degree is not None:
                sources.append(TBreakingSource(degree, vertex, phase, multiplicity))
    return tuple(sorted(sources))
