"""Exact checks of local period geometry and full Narain reflection obstructions."""

from sympy import I, Matrix, conjugate, eye, ilcm, symbols, zeros

from strings4d.mixed_six_cusp_glue import restriction
from strings4d.mixed_six_cyclotomic_glue import cyclotomic_lattices
from strings4d.mixed_six_reflectors import (
    discriminant_p_rows,
    embedded_wall_normals,
    reflection_matrix,
)
from strings4d.mixed_six_translations import rank_mod_three
from strings4d.z6ii_chirality import model


def test_wall_reflections_are_integral_only_within_their_block():
    m = model(1728)
    g, gram = m.action_in_basis(), m.gram
    blocks = cyclotomic_lattices(g)
    l2, l6 = blocks[2], blocks[6]
    d2, d6 = (discriminant_p_rows(b * gram * b.T, 3) for b in (l2, l6))
    assert d2.rows == d6.rows == 3
    g6 = restriction(l6, g)
    assert rank_mod_three(d6 * (g6 + eye(l6.rows))) == 0

    normals = embedded_wall_normals(m)
    assert normals * g == -normals
    assert list((3 * normals * gram * normals.T).diagonal()) == [1] * 6
    for i in range(normals.rows):
        v = normals[i, :]
        r = reflection_matrix(v, gram)
        assert r * gram * r.T == gram and r**2 == eye(g.rows) and r * g == g * r
        assert ilcm(*[a.q for a in r]) == 6
        a2 = restriction(l2, r)
        assert all(a.is_integer for a in a2)
        assert rank_mod_three(d2 * (a2 - eye(l2.rows))) == 1
        assert rank_mod_three(d2 * (a2 + eye(l2.rows))) == 2


def test_type_iv_period_gives_exact_linear_wall_equations():
    x = Matrix([symbols("x0:4", real=True)])
    y = Matrix([symbols("y0:4", real=True)])
    z = x + I * y
    metric = eye(6)
    metric[4, 4] = metric[5, 5] = -1
    omega0 = zeros(1, 6)
    omega0[0, 4], omega0[0, 5] = 1, I
    omega = omega0 + z.row_join(zeros(1, 2)) + (z * z.T)[0] * conjugate(omega0) / 4
    (square,) = omega * metric * omega.T
    assert square.expand() == 0
    hermitian = -(omega * metric * conjugate(omega).T)[0]
    expected = 2 - (z * conjugate(z).T)[0] + (z * z.T)[0] * (conjugate(z) * conjugate(z).T)[0] / 8
    assert (hermitian - expected).expand() == 0
    v = Matrix([symbols("v0:4", real=True)])
    assert (v.row_join(zeros(1, 2)) * metric * omega.T)[0] == (v * z.T)[0]
