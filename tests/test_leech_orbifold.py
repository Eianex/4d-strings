"""Leech lattice, the 6A element of M24 and the 6A orbifold (notes/leech-6a-orbifold.md)."""

import os
from fractions import Fraction

import pytest
import sympy as sp

from strings4d.leech import (
    ELEMENT_6A,
    cycle_shape,
    fixed_sublattice,
    golay_basis,
    gram,
    leech_basis,
    lift_order_doubles,
    m24_generators,
    power,
    preserves_code,
    weight_enumerator,
)

SLOW = pytest.mark.skipif(os.environ.get("STRINGS4D_SLOW") != "1",
                          reason="slow; set STRINGS4D_SLOW=1 (run locally, see the note)")


@pytest.fixture(scope="module")
def leech():
    return leech_basis()


def test_golay_code():
    assert weight_enumerator(golay_basis()) == {0: 1, 8: 759, 12: 2576, 16: 759, 24: 1}


def test_m24_generators_and_6a_element():
    code = golay_basis()
    assert all(preserves_code(p, code) for p in m24_generators())
    assert preserves_code(ELEMENT_6A, code)
    assert cycle_shape(ELEMENT_6A) == {1: 2, 2: 2, 3: 2, 6: 2}
    assert cycle_shape(power(ELEMENT_6A, 2)) == {1: 6, 3: 6}   # 3A
    assert cycle_shape(power(ELEMENT_6A, 3)) == {1: 8, 2: 8}   # 2A


def test_leech_even_unimodular(leech):
    g = gram(leech)
    assert sp.Matrix(g.tolist()).det() == 1
    assert all(int(g[i, i]) % 2 == 0 for i in range(24))


def test_fixed_lattices_and_lift(leech):
    # rank = number of cycles, det = prod l^{m_l}: one twisted ground state in each sector
    expected = {1: (8, 1296), 2: (12, 729), 3: (16, 256)}
    for c, (rank, det) in expected.items():
        f = fixed_sublattice(leech, power(ELEMENT_6A, c))
        assert f.shape[0] == rank
        assert sp.Matrix(gram(f).tolist()).det() == det
    assert not lift_order_doubles(leech, ELEMENT_6A, 6)


@pytest.fixture(scope="module")
def plain_orbifold():
    from strings4d.leech_orbifold import SixAOrbifold
    return SixAOrbifold.build()


def test_plain_lift_weight_one(plain_orbifold):
    """Standard lift (h = 0): invariant weight-one states per sector are 8, 2, 4, 4, 4, 2, the
    multiplicities of the eigenvalues e(a/6) of g on R^24; all have charge 0 (dim V_1 = 24)."""
    ch = plain_orbifold.invariant_character(by_sector=True)
    zero = tuple([Fraction(0)] * 8)
    per_sector = {}
    for (a, ex, charge), v in ch.items():
        if ex == 0:
            assert charge == zero
            per_sector[a] = per_sector.get(a, 0) + v.real
    assert {a: round(v, 6) for a, v in per_sector.items()} == {0: 8, 1: 2, 2: 4, 3: 4, 4: 4, 5: 2}
    for v in ch.values():
        assert abs(v.imag) < 1e-6 and abs(v.real - round(v.real)) < 1e-6 and round(v.real) >= 0


# h = lam/6, lam given by its coordinates in the LLL basis of Leech^g used by the module
DEEP_HOLE = [5, 1, 3, 4, 2, 5, 4, 0]


def test_deep_hole_gives_a5_c2_a1():
    """Inner-shifted lift: dim V_1 = 48 (the Moller-Scheithauer bound), Cartan = the 8 invariant
    currents, roots: A_5 (30 roots, norm 1/3 -> level 6), C_2 (4 long of norm 2/3 -> level 3,
    4 short), A_1 (2 roots of norm 1 -> level 2)."""
    from strings4d.leech_orbifold import SixAOrbifold, weight_one_summary
    s = weight_one_summary(SixAOrbifold.build(h_lambda=DEEP_HOLE))
    assert s["dim"] == 48 and s["charge0"] == 8
    third, two_thirds = Fraction(1, 3), Fraction(2, 3)
    assert s["components"] == [(30, 5, {third: 30}), (8, 2, {third: 4, two_thirds: 4}),
                               (2, 1, {Fraction(1): 2})]
    # A_1 (level 2) roots come from the g^3 sector (twist 1/2); the long C_2 roots (level 3)
    # from the g^2, g^4 sectors (twist 1/3)
    by_norm = {}
    for a, nrm in s["root_norms"]:
        by_norm.setdefault(nrm, set()).add(a)
    assert by_norm[Fraction(1)] == {3}
    assert by_norm[two_thirds] == {2, 4}
    # the 30 A_5 roots are spread evenly: 6 in each twisted sector g, ..., g^5
    a5 = [a for (a, _), k in zip(s["roots"], s["root_component"], strict=True) if k == 0]
    assert sorted(a5) == sorted([1, 2, 3, 4, 5] * 6)


@SLOW
@pytest.mark.parametrize("h_lambda", [None, DEEP_HOLE])
def test_orbifolds_are_holomorphic(h_lambda):
    """Character J + dim V_1 up to q^1 (coefficient 196884): both orbifolds are holomorphic c = 24
    theories. With dim V_1 = 24 the plain one is the Leech theory again (Dong-Mason)."""
    from strings4d.leech_orbifold import SixAOrbifold
    o = SixAOrbifold.build(h_lambda=h_lambda, cut=Fraction(1))
    tot = {}
    for (ex, _), v in o.invariant_character().items():
        tot[ex] = tot.get(ex, 0) + v
    dim_v1 = 24 if h_lambda is None else 48
    assert {ex: round(v.real, 6) for ex, v in tot.items()} == {-1: 1, 0: dim_v1, 1: 196884}
