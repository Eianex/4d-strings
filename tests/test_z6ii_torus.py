"""Exact lattice and modular-group checks for the Niemeier A1^24 one-loop trace."""

from collections import Counter
from math import gcd

import pytest
import sympy as sp

from strings4d.leech import ELEMENT_6A, power
from strings4d.niemeier_a1 import a2_2_planes, cycles, model
from strings4d.z6ii_chirality import admissible_shifts, invariant_basis
from strings4d.z6ii_spectrum import fibre_dims
from strings4d.z6ii_torus import (
    IDENTITY,
    FixedLatticeTrace,
    S,
    T,
    cusp_representatives,
    cusp_spin_phases,
    inverse,
    multiply,
    trace_representatives,
)


@pytest.fixture(scope="module")
def glued():
    return model(*a2_2_planes()[1, 1, 2, 3, 3, 6][0])


def test_holonomy_orbits():
    representatives = trace_representatives()
    assert len(representatives) == 36
    assert Counter(k for k, _ in representatives.values()) == {0: 1, 1: 24, 2: 8, 3: 3}
    for (a, b), (k, (aa, bb, cc, dd)) in representatives.items():
        assert k == gcd(a, b, 6) % 6
        assert aa * dd - bb * cc == 1
        assert (a, b) == (k * cc % 6, k * dd % 6)


def _projective(matrix):
    sign = 1 if next(x for x in matrix if x) > 0 else -1
    return tuple(sign * x for x in matrix)


@pytest.mark.parametrize(("order", "index"), [(2, 3), (3, 4), (6, 12)])
def test_cusp_parabolics_generate_projective_stabilizer(order, index):
    def coset(matrix):
        return min(
            (u * matrix[2] % order, u * matrix[3] % order)
            for u in range(order) if gcd(u, order) == 1
        )

    reps = {coset(IDENTITY): IDENTITY}
    queue = [IDENTITY]
    for matrix in queue:
        for g in (S, T):
            image = multiply(matrix, g)
            label = coset(image)
            if label not in reps:
                reps[label] = image
                queue.append(image)
    assert len(reps) == index

    schreier_generators = set()
    for matrix in reps.values():
        for g in (S, T):
            image = multiply(matrix, g)
            schreier_generators.add(_projective(multiply(image, inverse(reps[coset(image)]))))

    parabolics = [
        multiply(multiply(matrix, (1, width, 0, 1)), inverse(matrix))
        for matrix, width in cusp_representatives(order)
    ]
    assert all((a % order, c % order, d % order) == (1, 0, 1) for a, _, c, d in parabolics)
    moves = parabolics + [inverse(g) for g in parabolics]
    words = {IDENTITY}
    frontier = {IDENTITY}
    for _ in range(3):
        frontier = {_projective(multiply(x, g)) for x in frontier for g in moves} - words
        words.update(frontier)
    assert schreier_generators <= words


@pytest.mark.parametrize(
    ("k", "rank", "determinant", "multiplicity", "supports"),
    [(1, 6, 432, 6, (1, 432, 27, 16)), (2, 12, 729, 3, (1, 729)), (3, 16, 256, 4, (1, 256))],
)
def test_trace_cusp_phases_and_eta_normalizations(
    glued, k, rank, determinant, multiplicity, supports
):
    trace = FixedLatticeTrace.from_model(glued, k)
    assert trace.gram.rows == rank
    assert abs(trace.gram.det()) == determinant
    assert trace.poisson_multiplicity == multiplicity
    for (matrix, width), n_classes in zip(cusp_representatives(6 // k), supports, strict=True):
        assert cusp_spin_phases(trace, matrix, width) == (n_classes, {0})

    x = sp.Symbol("x")
    left, right = trace.frame_shapes
    left_cycles = Counter(map(len, cycles(power(ELEMENT_6A, k))))
    left_cycles[1] -= 2
    assert left == dict(+left_cycles)
    right_polynomial = sp.prod((x**length - 1)**m for length, m in right.items())
    assert sp.cancel(right_polynomial - (glued.theta**k).charpoly(x).as_expr()) == 0


def test_standard_lift_and_gauge_shifts(glued):
    assert abs(glued.gram.det()) == 1
    assert all(glued.gram[i, i] % 2 == 0 for i in range(glued.gram.rows))
    assert glued.g_cubed_even()
    assert glued.action(6).is_Identity
    assert all(a.is_integer for a in glued.action_in_basis())
    _, g1 = invariant_basis(glued, 1)
    g1 = [[int(a) for a in row] for row in g1.tolist()]
    for a in admissible_shifts(glued):
        assert sum(p * g1[i][j] * q for i, p in enumerate(a) for j, q in enumerate(a)) % 12 == 0


@pytest.mark.parametrize(
    ("shift", "k", "multiplicity_sum", "neutral"),
    [
        ((0,) * 6, 2, 42, 18),
        ((0,) * 6, 3, 192, 32),
        ((0, 0, 1, 1, 3, 2), 2, 51, 0),
        ((0, 0, 1, 1, 3, 2), 3, 128, 0),
    ],
)
def test_s_trace_recovers_massless_fibre_dimensions(glued, shift, k, multiplicity_sum, neutral):
    trace = FixedLatticeTrace.from_model(glued, k)
    coefficients = trace.left_massless_ramond_coefficients(shift)
    assert coefficients == fibre_dims(glued, shift, k)
    assert sum(coefficients.values()) == multiplicity_sum
    assert coefficients.get((0,) * 6, 0) == neutral
