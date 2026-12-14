"""Third-torus R selection for transverse F terms of the six-field direction."""

from collections import Counter
from functools import cache
from itertools import product

from .cubic_mirror import CLASS_REPRESENTATIVES, IDENTITY, Holonomy
from .heterotic_mirror import oscillator_character, project_cartan_characters
from .heterotic_mirror_cubic_selection import CubicVertex, _scalar_weight
from .heterotic_mirror_hypercharge import MIXED_DFLAT_FRAME, mixed_dflat_support
from .heterotic_mirror_wilson import WilsonWeight, _projection_terms


@cache
def _oscillators_by_third_rotation(
    twist: tuple[int, ...], insertion: tuple[int, ...],
) -> tuple[Counter[tuple[int, int]], ...]:
    first_two = oscillator_character(twist[:2], insertion[:2])
    plus = twist[2] % 6 or 6
    minus = (-twist[2]) % 6 or 6
    sectors: tuple[Counter[tuple[int, int]], ...] = (Counter(), Counter(), Counter())
    for n_plus, n_minus in product(range(1 + 6 // plus), range(1 + 6 // minus)):
        level = n_plus * plus + n_minus * minus
        exponent = n_plus - n_minus
        phase = exponent * insertion[2]
        for (other_level, other_phase), n in first_two.items():
            total = level + other_level
            if n and total <= 6:
                sectors[exponent % 3][total, (phase + other_phase) % 6] += n
    return sectors


@cache
def third_rotation_weights(
    spatial: Holonomy, translation: int, rotation: int,
) -> Counter[WilsonWeight]:
    """Twisted even-sector weights with a selected third-coordinate oscillator phase."""
    if spatial == IDENTITY or spatial.exchange:
        raise ValueError("the third labels must be fixed by the geometric rotation")
    centralizer = spatial.centralizer()
    terms = _projection_terms(spatial, translation, centralizer)

    def oscillators(twist: tuple[int, ...], insertion: tuple[int, ...]):
        return _oscillators_by_third_rotation(twist, insertion)[rotation]

    return project_cartan_characters(terms, 3 * len(centralizer), _scalar_weight,
                                    oscillators=oscillators)


def _transverse_base_powers(weight: WilsonWeight) -> tuple[int, ...] | None:
    colour, left, right, spectator = MIXED_DFLAT_FRAME.orient(weight.visible)
    if any(weight.hidden + colour) or left[0] or weight.abelian:
        return None
    h, r1, r2, d1, d2 = (-q for q in (left[1], *right, *spectator))
    if d2 != h - d1 - r1 - 2 * r2:
        return None
    # General solution adds A1 B C2 S and A2 B C1 S to this integer solution.
    return 0, 0, h, r2, r1 + r2, h - d1


def transverse_f_sources() -> Counter[CubicVertex]:
    """Possible twisted transverse sources at any degree before the correlator."""
    result: Counter[CubicVertex] = Counter()
    fields = mixed_dflat_support()[:6]
    even_twisted = (g for g in CLASS_REPRESENTATIVES if g != IDENTITY and not g.exchange)
    vev_thirds = tuple(v.spatial.third for v in fields)
    vev_affine = tuple(v.translation for v in fields)
    # Tripled scalar R charges of A1, A2, B, C1, C2 and S.
    vev_r = (-1, -1, 0, -1, -1, 2)
    for spatial, translation, rotation in product(even_twisted, range(3), range(3)):
        for weight, n in third_rotation_weights(spatial, translation, rotation).items():
            base = _transverse_base_powers(weight)
            if base is None:
                continue
            centre = spatial.third + sum(p * q for p, q in zip(base, vev_thirds, strict=True))
            affine = translation + sum(p * q for p, q in zip(base, vev_affine, strict=True))
            r = 3 * rotation - spatial.third + sum(p * q for p, q in zip(base, vev_r, strict=True))
            if centre % 3 == affine % 3 == (r + 3) % 9 == 0:
                result[CubicVertex(spatial, translation, weight)] += n
    return result
