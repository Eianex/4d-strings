"""Tests for notes/niemeier-a1-z6ii.md (src/strings4d/niemeier_a1.py). Exact arithmetic."""

import pytest
import sympy as sp

from strings4d.leech import gram
from strings4d.leech_plane import fixed_lattice_of, massless_g_sector, nsv_degeneracy
from strings4d.niemeier_a1 import a2_2_planes, model, niemeier_a1_basis, roots_of_left_lattice


def test_niemeier_a1_lattice():
    b = niemeier_a1_basis()
    g = sp.Matrix(gram(b).tolist())
    assert g.det() == 1 and all(g[i, i] % 2 == 0 for i in range(24))
    _, g8 = fixed_lattice_of(b)
    assert g8.rows == 8 and g8.det() == 1296          # same det as the Leech fixed lattice


@pytest.fixture(scope="module")
def planes():
    return a2_2_planes()


def test_a2_2_planes_and_gauge_algebras(planes):
    assert {k: len(v) for k, v in planes.items()} == {
        (1, 1, 2, 3, 3, 6): 24, (1, 3, 6, 6): 192, (2, 2, 6, 6): 48, (6, 6): 384}


def test_largest_gauge_algebra_model_is_consistent(planes):
    u, w = planes[(1, 1, 2, 3, 3, 6)][0]
    m = model(u, w)
    assert m.gram.det() == 1
    assert all(m.gram[i, i] % 2 == 0 for i in range(28))
    for k in range(1, 6):
        assert all(x.is_integer for x in m.action_in_basis(k))
    assert m.g_cubed_even()
    assert all(m.spin_quantised(k) for k in (1, 2, 3))
    assert [nsv_degeneracy(m, k) for k in (1, 2, 3)] == [36, 9, 16]   # D = 6, 3, 4
    assert m.invariant_lattice(1).det() == 432
    # L keeps the 16 A1 roots of the surviving cycles (1+1+2+3+3+6 strands)
    assert len(roots_of_left_lattice(m)) == 32
    assert massless_g_sector(m) > 2


def test_chiral_shift_cosets(planes):
    from strings4d.niemeier_a1 import cycles
    from strings4d.z6ii_chirality import g_sector_charges, invariant_basis, shift_cosets

    u, w = planes[(1, 1, 2, 3, 3, 6)][0]
    m = model(u, w)
    b1, _ = invariant_basis(m, 1)
    cs = [c for c in cycles()
          if all((k * sp.Matrix([1 if i in c else 0 for i in range(24)]))[0] == 0
                 for k in (m.ku, m.kw))]
    tally = {}
    for a in shift_cosets(m).values():
        h = sp.Matrix([a]) * b1 / 6
        unbroken = tuple(sorted(len(c) for c in cs if (h[c[0]] / 2) % 1 == 0))
        s = g_sector_charges(m, a)
        paired = {tuple(-x for x in v) for v in s} == set(s)
        key = (len(s), paired, unbroken)
        tally[key] = tally.get(key, 0) + 1
    assert tally == {(10, True, (1, 1, 2, 3, 3, 6)): 1, (8, True, (2, 6)): 2,
                     (15, False, (1, 3, 6)): 4, (15, False, (1, 6)): 4, (12, False, (6,)): 16}


def test_s_transform_reproduces_d1(planes):
    from strings4d.z6ii_g3 import MASSLESS, boson_factor, fermion_factor, left_factor, sector_trace

    u, w = planes[(1, 1, 2, 3, 3, 6)][0]
    m = model(u, w)
    z, ll, _ = sector_trace(left_factor(m, (0,) * 6), fermion_factor(), boson_factor(),
                            (0, -1, 1, 0), MASSLESS, MASSLESS)
    vals = sorted(round(abs(v), 9) for k, v in z.items()
                  if k[0] == k[2] == MASSLESS and abs(v) > 1e-9)
    assert vals == [6.0] * 20 + [12.0] * 2
