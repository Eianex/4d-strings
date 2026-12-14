"""Affine E8 conjugacy classes at denominator six and their lowest momenta."""

from functools import cache
from itertools import combinations_with_replacement, product

from sympy import Matrix

# Bourbaki simple roots, doubled so the first (spinorial) root has integer entries.
SIMPLE_DOUBLED = (
    (1, -1, -1, -1, -1, -1, -1, 1),
    (2, 2, 0, 0, 0, 0, 0, 0),
    (-2, 2, 0, 0, 0, 0, 0, 0),
    (0, -2, 2, 0, 0, 0, 0, 0),
    (0, 0, -2, 2, 0, 0, 0, 0),
    (0, 0, 0, -2, 2, 0, 0, 0),
    (0, 0, 0, 0, -2, 2, 0, 0),
    (0, 0, 0, 0, 0, -2, 2, 0),
)
MARKS = (2, 3, 4, 6, 5, 4, 3, 2)
HIGHEST_DOUBLED = tuple(sum(a * r for a, r in zip(MARKS, column, strict=True))
                        for column in zip(*SIMPLE_DOUBLED, strict=True))
_FUNDAMENTAL_DOUBLED = 4 * Matrix(SIMPLE_DOUBLED).inv()


def _dot(left, right) -> int:
    return sum(a * b for a, b in zip(left, right, strict=True))


@cache
def doubled_shift(labels: tuple[int, ...]) -> tuple[int, ...]:
    """Return 12V for 6V = Σ labels[i] ω_i."""
    return tuple(map(int, _FUNDAMENTAL_DOUBLED * Matrix(labels)))


def alcove_labels(vector: tuple[int, ...]) -> tuple[int, ...]:
    """Move 12V to the affine alcove by reflections, with 6V in the E8 lattice."""
    while True:
        for root in SIMPLE_DOUBLED:
            pairing = _dot(vector, root)
            if pairing < 0:
                vector = tuple(v - pairing // 4 * x for v, x in zip(vector, root, strict=True))
                break
        else:
            excess = _dot(vector, HIGHEST_DOUBLED) - 24
            if excess <= 0:
                return tuple(_dot(vector, root) // 4 for root in SIMPLE_DOUBLED)
            vector = tuple(
                v - excess // 4 * x for v, x in zip(vector, HIGHEST_DOUBLED, strict=True)
            )


@cache
def alcove_minimum(labels: tuple[int, ...], power: int = 1) -> int:
    """Minimum of 36 p² over p in E8 + power*V, for alcove labels of 6V."""
    scaled = tuple(power * x for x in doubled_shift(labels))
    representative = doubled_shift(alcove_labels(scaled))
    return _dot(representative, representative) // 4


def denominator_six_alcove() -> tuple[tuple[int, ...], ...]:
    """All conjugacy classes of an E8 gauge element of order dividing six."""
    return tuple(
        labels
        for labels in product(*(range(1 + 6 // a) for a in MARKS))
        if _dot(labels, MARKS) <= 6
    )


def primitive_oscillator_embeddings() -> tuple[tuple[tuple[int, ...], tuple[int, ...]], ...]:
    """Pairs allowing a geometric 1/6 oscillator at the primitive minimum in Z6-I."""
    return tuple(
        (a, b)
        for a, b in combinations_with_replacement(denominator_six_alcove(), 2)
        if alcove_minimum(a) + alcove_minimum(b) == 42
    )


def latter_sector_minima(pair: tuple[tuple[int, ...], tuple[int, ...]]) -> tuple[int, int]:
    """Squared-norm numerators in sectors g² and g³, summed over the two E8 factors."""
    a, b = pair
    return alcove_minimum(a, 2) + alcove_minimum(b, 2), alcove_minimum(a, 3) + alcove_minimum(b, 3)
