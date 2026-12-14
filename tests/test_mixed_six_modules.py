from sympy import Matrix, Rational, diag, eye

from strings4d.mixed_six_modules import (
    dual_charge_has_no_winding,
    fixed_lattice,
    poisson_multiplicity,
    projected_residues,
    zero_winding_rows,
)


def test_zero_winding_removes_a_glued_gauge_coset():
    # Coordinates (n,m,q). L=<n>; w=m. The gauge span has primitive
    # vector (1,0,2); the zero-winding vector (0,0,1) projects to half of it.
    g = Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 2]])
    momentum = Matrix([[1, 0, 0]])
    gauge = Matrix([[1, 0, 2]])
    fixed = fixed_lattice(eye(3))
    zero = zero_winding_rows(fixed, g, momentum)
    assert projected_residues(zero, g, gauge) == {(0,), (Rational(1, 2),)}
    q = gauge / 8  # dual norm to the primitive gauge generator
    assert not dual_charge_has_no_winding(q, zero, g)
    assert dual_charge_has_no_winding(2 * q, zero, g)
    # A pure momentum correction restores full integrality for 2q.
    p = 2 * q - momentum / 4
    assert all(v.is_integer for v in p * g * fixed.T)


def test_zero_dimensional_fixed_or_zero_winding_spaces():
    assert fixed_lattice(-eye(2)).shape == (0, 2)
    assert zero_winding_rows(eye(2), eye(2), eye(2)).shape == (0, 2)
    assert projected_residues(fixed_lattice(diag(1, -1)), 2 * eye(2), Matrix([[1, 0]])) == {(0,)}


def test_poisson_multiplicities_of_spatial_factors():
    assert [poisson_multiplicity(x, y) for x, y in [(144, 16), (81, 9), (256, 256)]] == [3, 3, 1]
