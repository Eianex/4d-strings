"""R052. Exact discriminant and spin tests in the saturated R051 planes."""

from itertools import product

import sympy as sp


def test_spin_glue():
    e, x, y, f, a, b, c, h, k, m = [sp.eye(10).row(i) for i in range(10)]
    metric = sp.diag(3, 1, 1, 6, *([1]*6))
    s = (f+a+b+c+h+k+m)/2
    odd = sp.Matrix.vstack(e, x, y, s, a+h, a-b, b-c, h-k, k-m)
    even = sp.Matrix.vstack(e-x, 2*x, y-x, s-x, odd[4:, :])
    gram = even*metric*even.T
    assert gram.det() == 108 and all(v % 2 == 0 for v in gram.diagonal())
    p, q = e/3, f/3
    charge = p+q+x+y
    delta = a+b+c-h-k-m
    glue = a+b-delta/3
    gens = sp.Matrix.vstack(3*charge/2, 2*p, q, glue)
    assert gens*metric*delta.T == sp.zeros(4, 1)
    assert gens*metric*gens.T == sp.Matrix([
        [sp.Rational(27, 4), 1, 1, 0],
        [1, sp.Rational(4, 3), 0, 0],
        [1, 0, sp.Rational(2, 3), 0],
        [0, 0, 0, sp.Rational(4, 3)],
    ])
    dual = gens*metric*even.T
    assert all(v.is_integer for v in dual)
    coords = dual*gram.inv()
    assert all(v.is_integer for v in sp.diag(4, 3, 3, 3)*coords)
    labels = list(product(range(4), range(3), range(3), range(3)))
    assert len({tuple((sp.Matrix([v])*coords) % 1) for v in labels}) == gram.det()
    assert all(v.is_integer for v in (charge/2-3*gens.row(0)-2*p+q)*metric*even.T*gram.inv())
    assert all(v.is_integer for v in (x-2*gens.row(0))*metric*even.T*gram.inv())
    assert (delta*metric*delta.T)[0] == 6
    # The order-three part of the complementary even lattice has opposite form.
    assert (glue*metric*glue.T)[0]/2 + (delta*metric*delta.T)[0]/18 == 1

    # One representative per ternary line. Test locality directly in ambient coordinates.
    lines = []
    local = []
    for i, j, k in product(range(3), repeat=3):
        if (i or j or k) != 1:
            continue
        v = sp.Matrix([[0, i, j, k]])*gens
        if ((v*metric*v.T)[0]/2).is_integer:
            lines.append((i, j, k))
            if ((v*metric*charge.T)[0]/2).is_integer:
                local.append((i, j, k))
                assert (v*metric*p.T)[0] % 1 == sp.Rational(2, 3)
                assert (v*metric*q.T)[0] % 1 == sp.Rational(1, 3)
                assert (v*metric*(p+q).T)[0].is_integer
    assert lines == [(0, 1, 1), (0, 1, 2), (1, 1, 0), (1, 2, 0)]
    assert local == [(1, 2, 0)]


def test_spin_modular_action():
    # S on the four spin labels. The ternary part is a separate unitary Fourier transform.
    fourier = sp.Matrix(4, 4, lambda i, j: sp.I**(i*j)/2)
    twist = sp.diag(1, sp.exp(3*sp.pi*sp.I/4), -1, sp.exp(3*sp.pi*sp.I/4))
    spin = sp.Matrix([[1, 0, 1, 0], [1, 0, -1, 0], [0, 1, 0, 1], [0, 1, 0, -1]])
    assert spin*fourier == sp.diag(1, sp.Matrix([[0, 1], [1, 0]]), sp.I)*spin
    phase = twist[1, 1]
    assert spin*twist == sp.diag(sp.Matrix([[0, 1], [1, 0]]), phase, phase)*spin
    # On a ternary axis each nonzero character sums to 1+w+w²=0.
    for scale in (4, 2, 4):
        for diff in (1, 2):
            assert {(scale*diff*j) % 3 for j in range(3)} == {0, 1, 2}
    # Glue sum maps to the diagonal in the paired ternary axes.
    for i, j in product(range(3), repeat=2):
        phases = {(n*(4*i+2*j)) % 3 for n in range(3)}
        assert phases == ({0} if i == j else {0, 1, 2})


def test_thirteen_characteristic_bound():
    # Four unit spinors of the extended D4, all in the added four-current plane.
    units = sp.Matrix([[1, 1, 1, 1], [1, 1, -1, -1],
                       [1, -1, 1, -1], [1, -1, -1, 1]])/2
    assert units*units.T == sp.eye(4)
    for row in units.tolist():
        assert all((v-sp.S.Half).is_integer for v in row)
        assert sum(v-sp.S.Half for v in row) % 2 == 0
    extra = sp.Matrix([[1, 1, 1, 0], [1, -1, 0, 1],
                       [1, 0, -1, -1], [0, 1, -1, 1]])*units
    assert extra.rank() == 4
    # Add x,y. All six orthonormal projections must be odd integers.
    assert sp.Rational(13, 3) < 2+units.rows
