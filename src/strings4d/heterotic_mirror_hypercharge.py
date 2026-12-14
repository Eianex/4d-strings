"""Standard Model branching and a mixed-hypercharge D-flat support."""

from collections import Counter
from fractions import Fraction
from itertools import product
from typing import NamedTuple

from .cubic_mirror import CLASS_REPRESENTATIVES, IDENTITY, Holonomy
from .heterotic_mirror_wilson import WilsonWeight, projected_wilson_weights
from .lie_weights import decompose


class TrinificationFrame(NamedTuple):
    """Select the colour, left and right A2 factors and their fundamental conventions."""

    order: tuple[int, int, int]
    conjugate: tuple[bool, bool, bool]

    def orient(self, visible: tuple[tuple[int, ...], ...]) -> tuple[tuple[int, ...], ...]:
        colour_left_right = tuple(
            visible[index][::-1] if flip else visible[index]
            for index, flip in zip(self.order, self.conjugate, strict=True)
        )
        return (*colour_left_right, visible[3])

    def restore(self, oriented: tuple[tuple[int, ...], ...]) -> tuple[tuple[int, ...], ...]:
        visible = [(), (), (), oriented[3]]
        for weight, index, flip in zip(oriented[:3], self.order, self.conjugate, strict=True):
            visible[index] = weight[::-1] if flip else weight
        return tuple(visible)


TRINIFICATION_FRAMES = (
    TrinificationFrame((0, 1, 2), (True, False, True)),
    TrinificationFrame((0, 2, 1), (False, False, True)),
    TrinificationFrame((1, 0, 2), (True, False, False)),
    TrinificationFrame((1, 2, 0), (False, True, True)),
    TrinificationFrame((2, 0, 1), (True, True, False)),
    TrinificationFrame((2, 1, 0), (False, True, False)),
)
MIXED_DFLAT_FRAME = TRINIFICATION_FRAMES[3]
MIXED_HYPERCHARGE = (2, 2)


def _hypercharge_sixths(left, right, spectator, mixing: tuple[int, int]) -> int:
    left_charge = left[0] + 2 * left[1]
    right_charge = right[0] + 2 * right[1]
    return -left_charge + 2 * right_charge + mixing[0] * spectator[0] + mixing[1] * spectator[1]


def hypercharge_level(mixing: tuple[int, int] = (0, 0)) -> Fraction:
    """Return twice the squared hypercharge norm for roots of length squared two."""
    p, q = mixing
    return Fraction(5, 3) + Fraction(p * p - p * q + q * q, 9)


def standard_model_weight(
    weight: WilsonWeight, frame: TrinificationFrame, mixing: tuple[int, int] = (0, 0),
) -> tuple[tuple[tuple[int, ...], tuple[int]], int]:
    """Return the two nonabelian Dynkin weights and six times hypercharge."""
    colour, left, right, spectator = frame.orient(weight.visible)
    return (colour, (left[0],)), _hypercharge_sixths(left, right, spectator, mixing)


def _charged_matter():
    # The untwisted charged Ramond states are precisely the gauginos.
    twisted = (g for g in CLASS_REPRESENTATIVES if g != IDENTITY)
    for spatial, translation in product(twisted, range(3)):
        yield from projected_wilson_weights(spatial, translation).items()


def standard_model_multiplets(
    frame: TrinificationFrame, mixing: tuple[int, int] = (0, 0),
) -> Counter:
    """Branch the charged orbifold matter, omitting full-gauge singlets."""
    weights: Counter = Counter()
    for weight, count in _charged_matter():
        weights[standard_model_weight(weight, frame, mixing)] += count
    return decompose(weights, (2, 1))


def standard_model_chiral_index(
    frame: TrinificationFrame, mixing: tuple[int, int] = (0, 0),
) -> Counter:
    """Unpaired SM representations, with conjugate weights removed."""
    multiplets = standard_model_multiplets(frame, mixing)
    net: Counter = Counter()
    for ((colour, weak), y), count in multiplets.items():
        excess = count - multiplets[(colour[::-1], weak), -y]
        if excess > 0:
            net[(colour, weak), y] = excess
    return net


def canonical_neutral_left_charges(frame: TrinificationFrame) -> Counter[int]:
    """Left Cartan charges on all colour, weak and hypercharge zero weights."""
    counter: Counter[int] = Counter()
    for weight, count in _charged_matter():
        if standard_model_weight(weight, frame) == (((0, 0), (0,)), 0):
            left = frame.orient(weight.visible)[1]
            counter[left[0] + 2 * left[1]] += count
    return counter


class DFlatScalar(NamedTuple):
    spatial: Holonomy
    translation: int
    weight: WilsonWeight
    norm_squared: int


def mixed_dflat_support() -> tuple[DFlatScalar, ...]:
    """Eight one-weight VEVs in the frame with the mixed spectator hypercharge."""
    # Each row has class, affine label, oscillator level, left charge divided
    # by two, right and spectator Dynkin labels, abelian charge, and VEV norm².
    rows = (
        (1, 1, 0, -1, (-1, 0), (0, 0), 0, 1),
        (4, 1, 0, -1, (1, -1), (0, 0), 0, 1),
        (3, 1, 0, 1, (0, 0), (1, 0), 0, 2),
        (1, 1, 0, 0, (-1, 1), (0, -1), 0, 1),
        (1, 1, 0, 0, (1, 0), (0, -1), 0, 1),
        (4, 0, 2, 0, (0, 0), (-1, 1), 0, 2),
        (6, 0, 0, 0, (0, 0), (0, 0), -9, 1),
        (6, 0, 0, 0, (0, 0), (0, 0), 9, 1),
    )
    support = []
    for sector, affine, level, left, right, spectator, abelian, norm in rows:
        visible = MIXED_DFLAT_FRAME.restore(((0, 0), (0, left), right, spectator))
        weight = WilsonWeight((0,) * 6, visible, abelian, level)
        support.append(DFlatScalar(CLASS_REPRESENTATIVES[sector], affine, weight, norm))
    return tuple(support)
