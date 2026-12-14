"""Exact pole kinematics for the Yukawa mixing the proper sectors of order six."""

from math import gcd

from sympy import Matrix, zeros


def bracket(a, b):
    return Matrix.hstack(a, b).det()


def test_yukawa_scalar_and_fermion_residue_factors_can_both_be_nonzero():
    # Integral coordinates in the complexified four-dimensional light cone.
    # All p_i outgoing; S=det(p1+p2), up to a common signature convention.
    left = [Matrix(v) for v in [(1, 1), (0, -1), (1, 0), (1, 0)]]
    right = [Matrix(v) for v in [(1, 0), (1, 0), (-1, 1), (0, -1)]]
    p1, p2, p3, p4 = (a * b.T for a, b in zip(left, right, strict=True))
    assert p1 + p2 + p3 + p4 == zeros(2)
    assert all(p.det() == 0 and p != zeros(2) for p in (p1, p2, p3, p4))
    pole = p1 + p2
    ell = right_pole = Matrix([1, 0])
    assert pole == ell * right_pole.T and pole.det() == 0
    assert (p1 + p3).det() == -1 and (p1 + p4).det() == 1
    assert bracket(left[0], left[1]) * bracket(right[2], right[3]) == -1
    assert bracket(left[0], ell) * bracket(right_pole, right[2]) == -1


def test_exchange_grade_has_the_missing_order():
    # Pair of external sectors, incoming intermediate grade, its order.
    expected = {(1, 2): (3, 2), (1, 3): (4, 3), (2, 3): (5, 6)}
    for (a, b), (k, order) in expected.items():
        assert (a + b) % 6 == k
        assert 6 // gcd(k, 6) == order
