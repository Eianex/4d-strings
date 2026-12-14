from sympy import Matrix, diag, eye

from strings4d.mixed_six_wilson import (
    common_fixed_points,
    fusion_label_pairs,
    section_equations,
    winding_right_inverse,
)


def test_same_point_selection_for_two_coprime_components():
    action = diag(Matrix([[0, -1], [1, -1]]), -eye(1))
    got = common_fixed_points(action)
    assert len(got) == 6
    expect = {(two, three): one for _, (one, two, three) in got}
    assert len(expect) == 6 and expect == fusion_label_pairs(action)


def test_integral_right_inverse_and_section_equations():
    pairing = Matrix([[2, 1], [1, 1], [1, 0]])
    assert winding_right_inverse(pairing) * pairing == eye(2)
    a = Matrix([[-1]])
    e, r = section_equations(a, eye(1), Matrix([[2]]))
    assert e == Matrix([[-2]]) and r == Matrix([[-2]])
