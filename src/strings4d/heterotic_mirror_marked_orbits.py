"""Fixed-point flavours and lift conditions for the marked mirror cubic."""

from collections import Counter
from functools import cache, reduce
from itertools import combinations, product
from typing import NamedTuple

import sympy as sp
from sympy.matrices.normalforms import smith_normal_decomp

from .cubic_mirror import IDENTITY, Holonomy
from .e8_lattice import shifted_e8_momenta
from .heterotic_mirror import _dot, bosonic_twist_weight, ramond_ground_spins
from .heterotic_mirror_cubic_selection import CubicVertex
from .heterotic_mirror_wilson import (
    _COVER_BASIS,
    _OMEGA,
    _TRANSLATION,
    _cover_rotation,
    _fixed_components,
    _weight,
    _wilson_shift,
)


class FixedPointOrbit(NamedTuple):
    sites: tuple[tuple, ...]
    inverted_sites: tuple[tuple, ...]
    inversion_phase: int | None
    rotation_phase: int


@cache
def marked_gauge_momenta(
    vertex: CubicVertex, cyclic: bool,
) -> tuple[tuple[int, ...], tuple[int, ...]]:
    """The two shifted momenta in sixths in the selected common Cartans."""
    spatial, affine, weight = vertex
    twist, first, second = _wilson_shift(spatial, affine, cyclic)
    bound = 72 - bosonic_twist_weight(twist) - 12 * weight.level
    moment, = (
        (p, q)
        for p, pn in shifted_e8_momenta(first, bound)
        for q, qn in shifted_e8_momenta(second, bound - pn)
        if pn + qn == bound and _weight(p, q, weight.level) == weight
    )
    return moment


def _marked_phase(vertex: CubicVertex, temporal: Holonomy, insertion: int, sign: int) -> int:
    spatial, affine, _ = vertex
    cyclic = bool(spatial.exchange or temporal.exchange)
    twist, first, second = _wilson_shift(spatial, affine, cyclic)
    angle, first_insert, second_insert = _wilson_shift(temporal, insertion, cyclic)
    spin, = ramond_ground_spins(twist)
    p, q = marked_gauge_momenta(vertex, cyclic)
    cocycle = _dot(first, first_insert) + _dot(second, second_insert) - _dot(twist, angle)
    gauge = _dot(p, first_insert) + _dot(q, second_insert)
    numerator = 2 * (gauge - _dot(spin, angle)) - cocycle
    if numerator % 12:
        raise ArithmeticError("nonintegral sixth-root phase")
    # The odd sectors use the antisymmetric oscillator of the exchanged tori.
    # It and the third oscillator have the same eigenphase on the centralizer.
    return (numerator // 12 + sign * angle[2]) % 6


def marked_fixed_orbits(vertex: CubicVertex, sign: int) -> tuple[FixedPointOrbit, ...]:
    """Resolve the geometric flavours of a chosen single-oscillator vertex."""
    spatial, translation, _ = vertex
    points, rank, basis = _fixed_components(spatial, translation)
    labels = {tuple(x % 1 for x in p[:rank]): i for i, p in enumerate(points)}
    original = [tuple(x % 1 for x in point * basis * _COVER_BASIS) for point in points]
    inverse = basis.inv()

    def permutation(rotation: sp.Matrix, offset: sp.Matrix | None = None) -> tuple[int, ...]:
        if offset is None:
            offset = sp.zeros(1, 6)
        action = basis * rotation * inverse
        return tuple(labels[tuple(x % 1 for x in (p * action + offset)[:rank])]
                     for p in points)

    invert = permutation(sp.diag(sp.eye(4), -sp.eye(2)))
    rotate = permutation(sp.diag(sp.eye(4), _OMEGA))
    actions = []
    for temporal, b in product(spatial.centralizer(), range(3)):
        geom = permutation(_cover_rotation(temporal), b * _TRANSLATION * inverse)
        actions.append((geom, _marked_phase(vertex, temporal, b, sign)))

    seen: set[int] = set()
    orbits = []
    for seed in range(len(points)):
        if seed in seen:
            continue
        orbit = {geom[seed] for geom, _ in actions}
        seen.update(orbit)
        if any(exponent for geom, exponent in actions if geom[seed] == seed):
            continue
        inverted_orbit = {invert[i] for i in orbit}
        rotation_phase, = {(-phase) % 6 for geom, phase in actions if geom[seed] == rotate[seed]}
        inverse_phases = {(-phase) % 6 for geom, phase in actions if geom[seed] == invert[seed]}
        inversion_phase, = inverse_phases or {None}
        orbits.append(FixedPointOrbit(
            tuple(sorted({original[i] for i in orbit})),
            tuple(sorted({original[i] for i in inverted_orbit})),
            inversion_phase,
            rotation_phase,
        ))
    return tuple(orbits)


def space_group_fixed_lifts(
    vertices: tuple[CubicVertex, ...],
    selected: tuple[set[tuple], ...] | None = None,
) -> Counter:
    """Count fixed-label lifts with identity affine product in the specified order.

    The space-group rotations need not commute. With the row-action convention,
    each translation is transported by the reversed prefix of preceding rotations.
    """
    spatial = tuple(v.spatial for v in vertices)
    if reduce(Holonomy.compose, spatial, IDENTITY) != IDENTITY:
        raise ValueError("the ordered rotations must multiply to the identity")
    identity = sp.eye(6)
    transport = identity
    relations = []
    for g in spatial:
        rotation = _cover_rotation(g)
        relations.append((identity - rotation) * transport)
        transport = rotation * transport
    diagonal, _, right = smith_normal_decomp(sp.Matrix.vstack(*relations), domain=sp.ZZ)
    factors = tuple(diagonal.diagonal())

    sites = []
    for i, (v, relation) in enumerate(zip(vertices, relations, strict=True)):
        points, _, basis = _fixed_components(v.spatial, v.translation)
        displacement = basis * relation * right
        original_basis = basis * _COVER_BASIS
        choices: Counter = Counter()
        for point in points:
            original = tuple(x % 1 for x in point * original_basis)
            if selected is not None and original not in selected[i]:
                continue
            residue = tuple(x % d if d else x
                            for x, d in zip(point * displacement, factors, strict=True))
            choices[original, residue] += 1
        sites.append(choices)

    counts: Counter = Counter()
    for branches in product(*(choices.items() for choices in sites)):
        labels, multiplicities = zip(*branches, strict=True)
        original, displacements = zip(*labels, strict=True)
        total = map(sum, zip(*displacements, strict=True))
        if all((x % d == 0) if d else (x == 0) for x, d in zip(total, factors, strict=True)):
            counts[original] += sp.prod(multiplicities)
    return counts


def commuting_fixed_lifts(vertices: tuple[CubicVertex, ...]) -> Counter:
    """Count lifts of fixed labels for commuting rotations of product one."""
    spatial = tuple(v.spatial for v in vertices)
    if any(g.compose(h) != h.compose(g) for g, h in combinations(spatial, 2)):
        raise ValueError("the rotations must commute")
    return space_group_fixed_lifts(vertices)
