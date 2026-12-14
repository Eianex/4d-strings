import pytest
from sympy import Matrix, diag, eye

from strings4d.mixed_six_lift import lift_parity, orthogonal_factors


def test_separated_factors_and_standard_lift_parity():
    a2 = Matrix([[2, -1], [-1, 2]])
    # Reflection in the first simple root of A2.
    s = Matrix([[-1, 0], [1, 1]])
    action = diag(-eye(2), s)
    g = diag(a2, a2)
    r, n = orthogonal_factors(g, action, Matrix([[0, 0, 1, 0], [0, 0, 0, 1]]))
    assert r == diag(-eye(2), eye(2))
    assert n == diag(eye(2), s)
    assert lift_parity(g, r, 2) == (0, 0, 0, 0)
    assert lift_parity(g, n, 2) == (0, 0, 0, 1)


def test_integrality_must_be_checked_on_the_glued_lattice():
    g = Matrix([[2, -1], [-1, 2]])
    # On a rational orthogonal splitting, refl in (1, -1) exchanges
    # the simple roots and happens to be integral, whereas a single
    # flip of the length-14 line spanned by (1,-2) is not.
    assert orthogonal_factors(g, -eye(2), Matrix([[1, -1]]))[1] == Matrix([[0, 1], [1, 0]])
    with pytest.raises(ValueError, match="glue"):
        orthogonal_factors(g, -eye(2), Matrix([[1, -2]]))
