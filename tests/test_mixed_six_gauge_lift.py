from sympy import Matrix, Rational, eye, zeros

from strings4d.mixed_six_gauge_lift import (
    RootLiftTest,
    partition_roots,
    section_order_with_vector,
)


def test_lift_of_a_fixed_vector_can_be_obstructed_mod_two():
    test = RootLiftTest(Matrix([[-1]]),eye(1),Matrix([[Rational(1,2)]]))
    assert not test.liftable(Matrix([[1]]))
    assert test.liftable(Matrix([[2]]))


def test_a_vector_constraint_can_prevent_an_unconstrained_split():
    assert section_order_with_vector(eye(1),eye(1),zeros(1),eye(1),eye(1)) == 1
    assert section_order_with_vector(eye(1),eye(1),zeros(1),eye(1),
                                     Matrix([[Rational(1,2)]])) == 2
    assert section_order_with_vector(eye(1),eye(1),zeros(1),zeros(1),eye(1)) is None

    assert section_order_with_vector(eye(1),eye(1),zeros(1),eye(1),
                                     Matrix([[Rational(1,2)]]),
                                     moves=Matrix([[Rational(1,2)]])) == 1


def test_empty_root_set_and_orthogonal_components():
    assert partition_roots(eye(1),())==()
    assert sorted(map(len,partition_roots(eye(2),((1,0),(-1,0),(0,1),(0,-1)))))==[2,2]
