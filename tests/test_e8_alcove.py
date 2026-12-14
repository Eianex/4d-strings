"""Independent exact shell checks of affine-alcove minima and the Z6-I census."""

from collections import Counter
from itertools import product
from math import isqrt

from strings4d.e8_alcove import (
    HIGHEST_DOUBLED,
    MARKS,
    SIMPLE_DOUBLED,
    alcove_labels,
    alcove_minimum,
    denominator_six_alcove,
    doubled_shift,
    latter_sector_minima,
    primitive_oscillator_embeddings,
)


def test_affine_minima_agree_with_cartesian_e8_shells():
    assert tuple(sum(a * b for a, b in zip(HIGHEST_DOUBLED, root, strict=True))
                 for root in SIMPLE_DOUBLED) == (0, 0, 0, 0, 0, 0, 0, 4)
    classes = denominator_six_alcove()
    assert len(classes) == 27
    for labels in classes:
        shift = doubled_shift(labels)
        assert alcove_labels(shift) == labels
        assert sum(a * b for a, b in zip(labels, MARKS, strict=True)) <= 6
        for power in (1, 2, 3):
            bound = 4 * alcove_minimum(labels, power)
            # Enumerate 12p in both Cartesian parity classes of E8 + power*V.
            center = tuple(power * x for x in shift)
            radius = isqrt(bound)
            options = (
                [tuple(a for a in range(-radius, radius + 1) if (a - v) % 12 == parity)
                 for v in center]
                for parity in (0, 6)
            )
            observed = min(
                sum(a * a for a in point)
                for grid in options
                for point in product(*grid)
                if (sum(point) - sum(center)) % 24 == 0
            )
            assert observed == bound


def test_only_two_primitive_embeddings_allow_all_three_frequencies():
    pairs = primitive_oscillator_embeddings()
    assert len(pairs) == 18
    assert Counter(map(latter_sector_minima, pairs)) == {
        (24, 18): 2,
        (24, 54): 7,
        (48, 18): 3,
        (48, 54): 6,
    }
    witnesses = (
        ((3, 3, 0, 0, 2, -2, 0, 0), (2, -2, 0, 2, -2, 0, 0, 0)),
        ((3, 3, 0, 0, 0, 0, 0, 0), (-2, -2, 4, 0, 0, 0, 0, 0)),
    )
    assert {pair for pair in pairs if latter_sector_minima(pair) == (24, 18)} == {
        tuple(sorted(alcove_labels(tuple(2 * v for v in shift)) for shift in witness))
        for witness in witnesses
    }
