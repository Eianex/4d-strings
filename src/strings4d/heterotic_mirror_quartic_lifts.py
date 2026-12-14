"""Finite energy shells of the commuting quartic at cross ratio 1/2."""

from collections.abc import Iterator
from itertools import product
from math import isqrt
from typing import NamedTuple

import mpmath as mp

Eisenstein = tuple[int, int]
Point = tuple[Eisenstein, Eisenstein, Eisenstein]


def _add(first: Eisenstein, second: Eisenstein) -> Eisenstein:
    return first[0] + second[0], first[1] + second[1]


def _sub(first: Eisenstein, second: Eisenstein) -> Eisenstein:
    return first[0] - second[0], first[1] - second[1]


def _scale(value: int, pair: Eisenstein) -> Eisenstein:
    return value * pair[0], value * pair[1]


def _norm(pair: Eisenstein) -> int:
    a, b = pair
    return a * a - a * b + b * b


def _multiply_one_plus_twice_omega(pair: Eisenstein) -> Eisenstein:
    a, b = pair
    return a - 2 * b, 2 * a - b


def _holomorphic_energy(first: Eisenstein, second: Eisenstein) -> int:
    a, b = first
    c, d = second
    return 2 * (_norm(first) + _norm(second)) + a * c + b * d - 2 * a * d + b * c


def _energy(first: Point, second: Point) -> int:
    symmetric = _norm(_add(*first[:2])) + _norm(_add(*second[:2]))
    antisymmetric = _holomorphic_energy(_sub(*first[:2]), _sub(*second[:2]))
    return 3 * symmetric + antisymmetric + 2 * _holomorphic_energy(first[2], second[2])


def _required_infinity(anchor: Point, first: Point, second: Point) -> Point:
    """The required fourth point, in sixths of the input coordinate units."""
    middle = tuple(_add(a, b) for a, b in zip(anchor, first, strict=True))
    net = tuple(_add(a, b) for a, b in zip(first, second, strict=True))
    symmetric = _scale(3, _add(_add(*anchor[:2]), _add(*second[:2])))
    antisymmetric = _add(
        _scale(3, _sub(*middle[:2])), _multiply_one_plus_twice_omega(_sub(*net[:2])),
    )
    third = _scale(2, _add(_scale(3, middle[2]), _multiply_one_plus_twice_omega(net[2])))
    return _add(symmetric, antisymmetric), _sub(symmetric, antisymmetric), third


def _bounded_displacements(residue: Eisenstein, bound: int) -> tuple[tuple[int, Eisenstein], ...]:
    limit = isqrt(4 * bound // 3)
    grid = (range(-limit + (limit + value) % 3, limit + 1, 3) for value in residue)
    return tuple(sorted((_norm(pair), pair) for pair in product(*grid) if _norm(pair) <= bound))


class QuarticLift(NamedTuple):
    energy: int
    wilson_turn: int
    first: Point
    second: Point

    def complex_displacements(self):
        """The two periods in each of the orthonormal target planes."""
        omega = mp.expjpi(mp.mpf(2) / 3)
        norm = 3 * mp.sqrt(2)

        def as_complex(pair: Eisenstein):
            return pair[0] + omega * pair[1]

        return (
            tuple(as_complex(_add(*point[:2])) / norm for point in (self.first, self.second)),
            tuple(as_complex(_sub(*point[:2])) / norm for point in (self.first, self.second)),
            tuple(as_complex(point[2]) / 3 for point in (self.first, self.second)),
        )


def midpoint_lifts(
    centres: tuple[Point, Point, Point, Point], maximum: int,
) -> Iterator[QuarticLift]:
    """Enumerate all ordered affine lifts through a midpoint energy bound.

    Centres are ordered as 0, 1/2, 1, infinity, with coordinates in
    thirds of the original hexagonal lattice. Fix the lift at 0 by
    common translation. Energy units are sqrt(3)/108 for equal metrics.
    The Wilson turn records the cover translation of the second centre.
    """
    anchor, at_cross, at_one, at_infinity = centres
    base_first = tuple(_sub(b, a) for a, b in zip(anchor, at_cross, strict=True))
    base_second = tuple(_sub(b, a) for a, b in zip(at_cross, at_one, strict=True))
    # Each Hermitian energy dominates sqrt(3)/6 times the sum of
    # the squared displacements. In the integer units of _energy
    # this bounds twice that sum of Eisenstein norms by maximum.
    residues = (*base_first, *base_second)
    choices = tuple(_bounded_displacements(base, maximum // 2) for base in residues)

    def visit(remaining: int, chosen: tuple[Eisenstein, ...]) -> Iterator[QuarticLift]:
        if len(chosen) < 6:
            for norm, displacement in choices[len(chosen)]:
                if norm > remaining:
                    break
                yield from visit(remaining - norm, (*chosen, displacement))
            return

        first = chosen[:3]
        second = chosen[3:]
        energy = _energy(first, second)
        if energy > maximum:
            return
        required = _required_infinity(anchor, first, second)
        if any(residue % 18 for value, target in zip(required, at_infinity, strict=True)
               for residue in _sub(value, _scale(6, target))):
            return
        # Translation by the sum of the first four integers modulo
        # three moves to that sheet of the index-three cover.
        wilson_turn = sum(sum(_sub(value, base)) // 3
                          for value, base in zip(first[:2], base_first[:2], strict=True)) % 3
        yield QuarticLift(energy, wilson_turn, first, second)

    yield from visit(maximum // 2, ())
