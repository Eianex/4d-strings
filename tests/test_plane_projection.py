"""R2302. Exact local calculation in the D4 shift frame of R1501."""

from itertools import product

import sympy as sp


def surviving(shift6):
    """Roots with integral phase, in orthonormal coordinates."""
    return [sp.Matrix(r) for r in product((-1, 0, 1), repeat=4)
            if sum(x*x for x in r) == 2 and sp.Matrix(r).dot(shift6) % 6 == 0]


def test_two_signs_and_all_dual_translations():
    # Fixed plane (x,y,y,y). In sixths its dual translations are generated
    # by (3,1) and (0,2). All phases only depend on residues modulo six.
    plane = sp.Matrix([[1, 0, 0, 0], [0, 1, 1, 1]])
    projection = plane.T * (plane * plane.T).inv() * plane
    signs = {}
    for sign in (-1, 1):
        lifts = {((2*sign+3*i) % 6, (i+2*j) % 6)
                 for i in range(2) for j in range(3)}
        signs[sign] = lifts
        assert len(lifts) == 6
        for a, b in lifts:
            roots = surviving((a, b+2, b, b-2))
            assert len(roots) == 6
            u = roots[0]
            v = next(r for r in roots if r.dot(u) == -1)
            assert {tuple(r) for r in roots} == {
                tuple(r) for r in (u, v, u+v, -u, -v, -u-v)}
            basis = sp.Matrix.hstack(u, v)
            assert 3*basis.T*projection*basis == 2*basis.T*basis
            assert {tuple(plane*r) for r in roots} == {
                (1, 1), (1, -1), (-1, 1), (-1, -1), (0, 2), (0, -2)}
    assert signs[1].isdisjoint(signs[-1])
    assert len(list(product(signs, repeat=3))) == 8

    # In the spacetime block only roots perpendicular to the plane count.
    assert not [r for r in surviving((0, 2, 0, -2)) if plane*r == sp.zeros(2, 1)]
    assert not surviving((3, 2, 1, 0))  # both remaining Coxeter blocks


def test_no_projected_root_step():
    # Six times the three vertices of a fixed-plane triangle.
    vertices = ((2, 0), (-1, 1), (-1, -1))
    for signs in product((-1, 1), repeat=3):
        cube = {tuple((s*x, s*y) for s, (x, y) in zip(signs, row, strict=True))
                for row in product(vertices, repeat=3)}
        assert len(cube) == 27
        for p, q in product(cube, repeat=2):
            lengths36 = [(x-u)**2 + 3*(y-v)**2
                         for (x, y), (u, v) in zip(p, q, strict=True)]
            assert set(lengths36) <= {0, 12}
            assert sum(lengths36) < 48  # every projected root has squared length 48/36
