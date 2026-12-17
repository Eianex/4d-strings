"""Fast tests for notes/front-b-2.md (R1210-R1216). Runtime about 15 s."""

from fractions import Fraction

import pytest

from strings4d.front_b2 import (
    HYPERCHARGE_SU5,
    HYPERCHARGE_SU6,
    WEYL_6A,
    crt_blocks,
    eigen_multiplicities_by_order,
    fixed_dimension,
    huybrechts_trace_sum,
    hypercharge_vector,
    inner_orbifold_lattice,
    is_abelian_fixed,
    is_type_zero,
    k3_fixed_points,
    kac_coordinates,
    lattice_checks,
    min_order_abelian_fixed,
    niemeier_a5_4_d4,
    principal_angles,
    root_system,
    roots,
    twining_6a_two_forms,
    weyl_frame_shape,
)


def test_standard_model_element_is_not_principal():
    """R1210/R1211: the dual Z6 of a Leech orbifold fixes an abelian algebra; on su(6) at order 6
    that is only the principal grading (fixed dim 5); exp(2 pi i Y) fixes su3+su2+u1(+u1)."""
    assert kac_coordinates(principal_angles(6)) == (1,) * 6
    assert is_abelian_fixed(principal_angles(6)) and fixed_dimension(principal_angles(6)) == 5
    assert kac_coordinates(HYPERCHARGE_SU6) == (2, 0, 0, 1, 0, 3)
    assert kac_coordinates(HYPERCHARGE_SU5) == (5, 0, 0, 1, 0)
    assert not is_abelian_fixed(HYPERCHARGE_SU6) and not is_abelian_fixed(HYPERCHARGE_SU5)
    assert fixed_dimension(HYPERCHARGE_SU6) == 13 and fixed_dimension(HYPERCHARGE_SU5) == 12
    # order >= Coxeter number for abelian fixed algebra: A5 (marks 1^6), C2 (1,2,1), A1 (1,1)
    assert [min_order_abelian_fixed(m) for m in ((1,) * 6, (1, 2, 1), (1, 1))] == [6, 4, 2]
    # brute force over all order-6 elements of PSU(6) with angles in (1/6)Z
    from itertools import product
    for ks in product(range(6), repeat=5):
        ang = (Fraction(0),) + tuple(Fraction(k, 6) for k in ks)
        if is_abelian_fixed(ang):
            assert sorted(ang) == list(principal_angles(6))


def test_crt_splitting_and_adjoint_eigenvalues():
    """R1211: the colour/isospin pattern of R1205 is the CRT split of the principal grading
    (order-2 part 3+3, order-3 part 2+2+2); the SM element splits 4+2 and 3+3 instead.
    The three clusters of exp(2 pi i Y) in SU(6) are separated by arcs 1/2, 1/6, 1/3."""
    p = principal_angles(6)
    assert crt_blocks(p, 3) == [3, 3] and crt_blocks(p, 2) == [2, 2, 2]
    assert crt_blocks(HYPERCHARGE_SU6, 3) == [4, 2] and crt_blocks(HYPERCHARGE_SU6, 2) == [3, 3]
    assert eigen_multiplicities_by_order(HYPERCHARGE_SU5) == {1: 12, 6: 12}
    assert [s for s in kac_coordinates(HYPERCHARGE_SU6) if s] == [2, 1, 3]  # 6*(1/3, 1/6, 1/2)


@pytest.fixture(scope="module")
def a5d4():
    return niemeier_a5_4_d4()


def test_niemeier_a5_4_d4(a5d4):
    assert lattice_checks(a5d4) == (1, True)
    assert root_system(roots(a5d4)) == ["A5"] * 4 + ["D4"]


def test_hypercharge_orbifold_gives_d4_6(a5d4):
    """R1212: orbifold of V_{A5^4 D4} (lambency 6) by exp(2 pi i Y) in all four su(6) is
    V_{D4^6} (lambency 6+3); in two copies it is A5^4 D4 again."""
    h = hypercharge_vector((0, 1, 2, 3))
    assert is_type_zero(h)
    lp = inner_orbifold_lattice(a5d4, h)
    assert lattice_checks(lp) == (1, True)
    assert root_system(roots(lp)) == ["D4"] * 6
    assert not is_type_zero(hypercharge_vector((0,)))
    assert not is_type_zero(hypercharge_vector((0, 1, 2)))


def test_weyl_element_has_6a_frame_shape():
    """R1213: an (inner) Weyl element of A5^4 D4 has Frame shape 1^2 2^2 3^2 6^2 on the Cartan."""
    assert weyl_frame_shape(WEYL_6A, {1: 4}) == {1: 2, 2: 2, 3: 2, 6: 2}


def test_k3_fixed_points_and_6a_twining_genus():
    """R1214/R1215: Nikulin-Mukai fixed points 24/psi(n); the two printed forms of the 6A twining
    genus agree; Z(tau, 0) = chi(6A) = 2."""
    assert [k3_fixed_points(n) for n in range(2, 9)] == [8, 6, 4, 4, 2, 3, 2]
    assert huybrechts_trace_sum(6) == 6 * 8
    for tau, z in ((0.13 + 0.9j, 0.21 + 0.05j), (-0.3 + 1.3j, 0.4 - 0.1j)):
        a, b = twining_6a_two_forms(tau, z)
        assert abs(a - b) < 1e-10 * max(1.0, abs(a))
    a, b = twining_6a_two_forms(0.1 + 1.1j, 1e-12)
    assert abs(a - 2) < 1e-9 and abs(b - 2) < 1e-9
