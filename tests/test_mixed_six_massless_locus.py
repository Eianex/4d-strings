"""Exact shell geometry and its location relative to the pure cover."""

from itertools import product

from sympy import Matrix, diag, eye, ilcm

from strings4d.leech import ELEMENT_6A, _int_row_reduce
from strings4d.leech_plane import D4_BASIS
from strings4d.mixed_six_cusp import cusp_graph
from strings4d.mixed_six_cyclotomic_glue import cyclotomic_lattices
from strings4d.mixed_six_massless_locus import shared_odd_configuration
from strings4d.mixed_six_neutral import GRAM3
from strings4d.z6ii_chirality import _reduced, invariant_basis, model


def first_cycle(perm, size):
    for i in range(len(perm)):
        orbit, j = [i], perm[i]
        while j != i:
            orbit.append(j)
            j = perm[j]
        if len(orbit) == size:
            return tuple(orbit)
    raise ValueError(size)


def test_all_chiral_cosets_share_two_orthogonal_a2_triangles():
    rows, parts = shared_odd_configuration()
    assert len(rows) == 6 and list(map(len, parts)) == [3, 3]
    v = Matrix(rows)
    assert v.rank() == 4
    gram6 = 2 * v * Matrix(GRAM3) * v.T
    assert list(gram6.diagonal()) == [2] * 6
    for part in parts:
        g = gram6.extract(part, part)
        assert g.rank() == 2
        assert all(abs(g[i, j]) == 1 for i in range(3) for j in range(i))
    # Enumerate restrictions of a rational covector to the two planes.
    # A second covector cannot give more possibilities: 2 lines imply 3.
    a, b = parts
    frame = Matrix([rows[i] for i in (*a[:2], *b[:2])])
    relation = v * frame.T * (frame * frame.T).inv()
    assert relation * frame == v
    counts = set()
    for values in product(range(-1, 2), repeat=4):
        counts.add(sum(x == 0 for x in relation * Matrix(values)))
    assert counts == {0, 1, 2, 3, 4, 6}


def test_pure_cover_cubic_uses_one_entire_triangle():
    m = model(1728)
    blocks = [b * m.coords for b in cyclotomic_lattices(m.action_in_basis()).values()]
    assert [(b[:, :24].rank(), b[:, 24:].rank()) for b in blocks] == [
        (6, 0),
        (4, 2),
        (8, 2),
        (4, 2),
    ]
    i2, g2 = invariant_basis(m, 2)
    d = g2.inv() * i2

    den = ilcm(*[z.q for z in d[:, 24:]])
    _, t, rank = _int_row_reduce((den * d[:, 24:]).tolist())
    basis = Matrix(t[rank:]) * d
    t, j = _reduced(basis * m.form * basis.T)
    basis = t * basis
    assert 3 * j == Matrix(GRAM3)

    plus = cusp_graph(first_cycle(ELEMENT_6A, 2), first_cycle(ELEMENT_6A, 6))
    plus = plus * diag(eye(26), D4_BASIS.inv())
    minus = plus * diag(eye(24), -eye(6))
    compact_basis = Matrix.vstack(plus, minus)
    rows, parts = shared_odd_configuration()
    pure = tuple(
        i for i, row in enumerate(rows) if not any(Matrix([row]) * basis * m.form * compact_basis.T)
    )
    assert pure in parts
