from sympy import Matrix, Rational, diag, eye

from strings4d.mixed_six_modules import fixed_lattice
from strings4d.mixed_six_rotation_aux_e8 import (
    auxiliary_e8,
    auxiliary_lift_traces,
    auxiliary_primitive_triples,
    discriminant_image,
    matching_e8_shifts,
)


def test_auxiliary_e8_has_a_nonzero_rootless_primitive_channel():
    p, extra, simple, r, positive = auxiliary_e8()
    assert p * p.T == Matrix([[4, -2], [-2, 4]])
    assert extra * extra.T == Matrix([[2, -1], [-1, 2]])
    joined = Matrix.vstack(p, extra)
    assert joined * joined.T == diag(p * p.T, extra * extra.T)
    assert abs(joined.det()) == 6  # index 3 in Cartesian D4
    h = simple * simple.T
    assert len(positive) == 120 and h.det() == 1
    assert all(x.is_integer for x in r) and r * h * r.T == h and r**6 == eye(8)
    f = fixed_lattice(r)
    assert f.rows == 2 and (f * h * f.T).det() == 3
    assert (r**2).trace() == 2 and (r**3).trace() == 0
    assert auxiliary_lift_traces(h, r, positive) == (6, 14, 24)
    ((labels, delta),) = tuple(matching_e8_shifts(h, positive, (6, 14, 24)))
    assert labels == (0, 0, 0, 1, 0, 1, 0, 0)
    assert delta * simple == Matrix(
        [[0, 0, 0, 0, Rational(1, 6), Rational(1, 6), Rational(1, 3), Rational(2, 3)]]
    )
    shells, bottom, excited = auxiliary_primitive_triples(h, delta)
    assert tuple(map(len, shells)) == (2, 1, 2, 2)
    assert not bottom and len(excited) == 2
    assert all(not any(a + b + c) for a, b, c in excited)


def test_auxiliary_binary_and_ternary_defect_labels():
    h = Matrix([[4, -2], [-2, 4]])
    rho = Matrix([[0, 1], [-1, -1]])
    assert tuple(len(discriminant_image(h, (-rho) ** k)) for k in (1, 2, 3)) == (12, 4, 3)
