"""Both Cartans and the projected mixed Yukawa in N(A5^4 D4)."""

from collections import Counter
from fractions import Fraction
from itertools import product

import sympy as sp

from strings4d.leech import short_vectors_exact
from strings4d.niemeier_a5d4 import (
    LEFT_FORM,
    GluedA5D4,
    colour_example_shift,
    d4_plane,
    diagonal_example_shift,
    diagonal_plane,
)
from strings4d.niemeier_a5d4_cubic import PhaseVertices, yukawas_from_momenta
from strings4d.niemeier_a5d4_vacuum import VEV_NUMERATORS
from strings4d.niemeier_e6_shift import shift_counts
from strings4d.z6ii_chirality import invariant_basis
from strings4d.z6ii_flat import left_handed_with_r


def test_exact_shell_includes_boundary_with_a_fractional_centre():
    gram = [[2, -1], [-1, 2]]
    centre = Fraction(1, 2), Fraction(-1, 3)
    bound = Fraction(19, 18)
    expected = set()
    for x, y in product(range(-3, 4), repeat=2):
        a, b = x - centre[0], y - centre[1]
        if 2*(a*a - a*b + b*b) <= bound:
            expected.add((x, y))
    assert set(map(tuple, short_vectors_exact(gram, bound, centre))) == expected


def test_shifted_right_cartan_reproduces_modular_multiplicities_and_yukawas_from_momenta():
    model = GluedA5D4(diagonal_plane(), sp.eye(24))
    shift = diagonal_example_shift()
    data = PhaseVertices(model, shift)
    sectors = {k: data.matter_vertices(k) for k in range(1, 6)}
    assert [len(sectors[k]) for k in range(1, 6)] == [72, 54, 72, 36, 0]

    b1, gram = invariant_basis(model, 1)
    pairing = LEFT_FORM * b1[:, :24].T
    coefficients = tuple(6 * shift * pairing * gram.inv())
    modular = left_handed_with_r({k: shift_counts(model, coefficients, k) for k in (1, 2, 3)})
    from_both_shifts = Counter(
        (tuple(sp.Matrix([v.left]) * pairing), k, v.scalar_h)
        for k, vertices in sectors.items()
        for v in vertices
    )
    assert from_both_shifts == modular

    marked = data.primitive_ascents()
    assert len(marked) == 12
    assert Counter(n for _, n in data.left_shell(1, 2)) == {sp.Rational(5, 3): 6, 2: 72}
    triples = yukawas_from_momenta(sectors[1], sectors[2], sectors[3])
    support = Counter(a.left for a, b, c in triples)
    columns = {(b, c): a.left for a, b, c in triples}
    assert len(triples) == 108 and len(columns) == 108
    assert len(support) == 72
    assert all(support[p] == 2 for p in marked)


def test_two_cubic_masses_in_the_colour_vacuum_have_right_momentum_conservation():
    model = GluedA5D4(d4_plane(), sp.eye(24))
    vertices = PhaseVertices(model, colour_example_shift())
    first, second, third = (vertices.matter_vertices(k) for k in (0, 2, 4))
    vevs = {tuple(sp.Rational(x, 3) for x in p) for p in VEV_NUMERATORS[1:]}
    permitted = yukawas_from_momenta(first, second, third)
    triples = [(a, b, c) for a, b, c in permitted if b.left in vevs]
    assert Counter(b.left for _, b, _ in triples) == dict.fromkeys(vevs, 3)
    assert len({a.left for a, _, _ in triples}) == len({c.left for _, _, c in triples}) == 6
