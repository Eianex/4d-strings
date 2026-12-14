from sympy import Matrix, Rational, eye, zeros

from strings4d.mixed_six_cover import cover_windings, equivariant_winding, winding_obstruction_order


def test_index_four_wilson_cover():
    wilson = Matrix([[1, 0], [1, 1], [0, 0]]) / 2
    n = cover_windings(wilson)
    assert abs(n.det()) == 4
    assert all(x.is_integer for x in n * wilson)


def test_integral_skew_change_makes_winding_section_equivariant():
    unit = eye(2)
    zero = zeros(2)
    g = Matrix.vstack(Matrix.hstack(zero, unit), Matrix.hstack(unit, zero))
    a = Matrix([[0, 1], [1, 0]])
    action = Matrix.diag(a, a)
    p = unit.row_join(zero)
    u = zero.row_join(unit)
    skew = Matrix([[0, 1], [-1, 0]])
    changed = u + skew * p
    shifts = u / 2
    got = equivariant_winding(g, action, p, changed, shifts)
    assert got == u
    assert all(x % 1 == 0 for x in shifts * g * got.T)
    assert Rational(1, 2) in shifts * g * changed.T


def test_removing_the_b_jump_can_force_a_dual_shift():
    unit = eye(2)
    zero = zeros(2)
    g = Matrix.vstack(Matrix.hstack(zero, unit), Matrix.hstack(unit, zero))
    a = Matrix([[0, 1], [1, 0]])
    action = Matrix.diag(a, a)
    p = unit.row_join(zero)
    u = zero.row_join(unit)
    skew = Matrix([[0, 1], [-1, 0]])
    changed = u + skew * p
    shifts = changed / 2
    assert winding_obstruction_order(g, action, p, changed, shifts) == 2
    assert winding_obstruction_order(g, action, p, changed, zero.row_join(zero)) == 1
