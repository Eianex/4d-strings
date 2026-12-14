"""Exact root enumeration for the pure-gauge heterotic Z6 shift."""

from collections import defaultdict
from itertools import product
from math import isqrt

SCALE = 18
ROOT_NORM = 2 * SCALE**2
FIRST = (10, -2, 4, 4, -8, -2, 4, -8, -2)
SECOND = (9, 9, 6, -6, 3, -3, 0, 0)


def _dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def _bounded_vectors(offsets):
    """Enumerate all vectors of squared norm at most ROOT_NORM in one coset."""
    limit = isqrt(ROOT_NORM)
    choices = [
        sorted(range(-limit + (offset + limit) % SCALE, limit + 1, SCALE),
               key=lambda value: value**2)
        for offset in offsets
    ]
    tail_minimum = [0] * (len(choices) + 1)
    for i in range(len(choices) - 1, -1, -1):
        tail_minimum[i] = tail_minimum[i + 1] + choices[i][0] ** 2

    def visit(prefix, remaining):
        i = len(prefix)
        if i == len(choices):
            yield ROOT_NORM - remaining, prefix
            return
        allowed = remaining - tail_minimum[i + 1]
        for value in choices[i]:
            if value**2 > allowed:
                break
            yield from visit((*prefix, value), remaining - value**2)

    yield from visit((), ROOT_NORM)


def _sector_vectors(shift, sector, cosets, sum_modulus=None):
    vectors = defaultdict(list)
    shifted_sum = sector * sum(shift)
    for residue in cosets:
        offsets = [sector * x + residue for x in shift]
        for norm, vector in _bounded_vectors(offsets):
            bare_sum = sum(vector) - shifted_sum
            if (bare_sum if sum_modulus is None else bare_sum % sum_modulus) == 0:
                vectors[norm].append(vector)
    return vectors


def _component_sizes(roots):
    remaining = set(roots)
    sizes = []
    while remaining:
        component = [remaining.pop()]
        for root in component:
            neighbors = {candidate for candidate in remaining if _dot(root, candidate)}
            component.extend(neighbors)
            remaining.difference_update(neighbors)
        sizes.append(len(component))
    return sorted(sizes)


def test_pure_gauge_minima_and_projected_root_system():
    shift_half = (_dot(FIRST, FIRST) + _dot(SECOND, SECOND)) // 2
    counts = []
    minima = []
    roots = set()
    for sector in range(6):
        # A8 has the common-third cosets and exact zero sum.
        left = _sector_vectors(FIRST, sector, (0, 6, 12))
        # D8 has the integer and half-integer cosets and even sum.
        right = _sector_vectors(SECOND, sector, (0, 9), sum_modulus=2 * SCALE)
        minima.append(min(left) + min(right))
        sector_roots = {
            (*a, *b)
            for norm, group in left.items()
            for a, b in product(group, right.get(ROOT_NORM - norm, ()))
            if (_dot(a, FIRST) + _dot(b, SECOND) - sector * shift_half) % SCALE**2 == 0
        }
        counts.append(len(sector_roots))
        assert roots.isdisjoint(sector_roots)
        roots.update(sector_roots)
    assert minima == [0, 540, 432, 324, 432, 540]
    assert counts == [108, 72, 90, 48, 90, 72]
    assert _component_sizes(roots) == [480]
