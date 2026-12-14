from itertools import combinations
from math import prod

from sympy import Matrix, zeros

from strings4d.mixed_six_cyclotomic_glue import (
    ORDERS,
    cut_indices,
    cyclotomic_lattices,
    discriminant_invariants,
    moving_det,
    saturation_invariants,
)
from strings4d.mixed_six_modules import fixed_lattice, poisson_multiplicity
from strings4d.z6ii_chirality import model


def test_1728_cyclotomic_glue_is_a_connected_two_prime_cycle():
    m = model(1728)
    g, gram = m.action_in_basis(), m.gram
    blocks = cyclotomic_lattices(g)
    assert [b.rows for b in blocks.values()] == [6, 6, 10, 6]
    for d, e in combinations(ORDERS, 2):
        a, b = blocks[d], blocks[e]
        assert a * gram * b.T == zeros(a.rows, b.rows)
    big, small = ((2, 2, 2, 6, 6, 6), (2, 6, 6, 6))
    assert tuple(discriminant_invariants(gram, b) for b in blocks.values()) == (
        big,
        big,
        small,
        small,
    )
    pairs = {de: saturation_invariants(blocks, de) for de in combinations(ORDERS, 2)}
    assert pairs == {
        (1, 2): (2,) * 6,
        (1, 3): (3,) * 3,
        (1, 6): (),
        (2, 3): (),
        (2, 6): (3,) * 3,
        (3, 6): (2,) * 4,
    }
    full = saturation_invariants(blocks, ORDERS)
    assert full == (2,) * 4 + (6,) * 6
    assert prod(full) == prod(prod(group) for group in pairs.values())
    assert cut_indices(blocks) == {
        (1,): 1728,
        (1, 2): 729,
        (1, 3): 1024,
        (1, 6): 746496,
        (1, 2, 3): 432,
        (1, 2, 6): 432,
        (1, 3, 6): 1728,
    }
    expect = [(1728, 15552, 3), (729, 6561, 3), (1024, 4096, 2)]
    for k, (f0, mv0, mult0) in enumerate(expect, 1):
        ids = tuple(d for d in ORDERS if k % d == 0)
        fixed = fixed_lattice(g**k)
        f = abs((fixed * gram * fixed.T).det())
        glued = prod(saturation_invariants(blocks, ids))
        raw = Matrix.vstack(*(blocks[d] for d in ids))
        assert abs((raw * gram * raw.T).det()) == f * glued**2
        mv = moving_det(g, gram, blocks, k)
        assert (f, mv, poisson_multiplicity(mv, f)) == (f0, mv0, mult0)
