"""Finite charge-preserving radius locus: exact lattice inputs to its rank bound."""

from math import lcm

from sympy import Matrix, eye, kronecker_product
from sympy import Rational as R

from test_mixed_six_a24_cusp import G
from test_mixed_six_a24_phi6_complement import atlas, cartan, coordinates, gram, projector
from test_mixed_six_a24_phi6_elliptic_fi import chiral, marked_fibers


def test_a24_elliptic_charge_preserving_radius_locus():
    g, lattice, f, pl, pr, (_, r3, n) = chiral()
    left, right = atlas(pl, lattice), atlas(pr, lattice)
    gl, gr = coordinates(left, g*left), coordinates(right, g*right)
    kron = kronecker_product
    constraints = kron(eye(left.cols), gr)-kron(gl.T, eye(right.cols))
    moduli = Matrix.hstack(*constraints.nullspace())
    assert moduli.cols == 6

    p, q, a = marked_fibers()
    p2, p3 = cartan(1)[4:6]
    assert f*p == p and (f+p2)*q == q and (f+p3-r3)*a == a
    assert any(p2*q) and any((p3-r3)*a)
    # Both allowed A charge representatives differ only in the fixed b direction.
    left_sign = atlas(pl*p2, lattice)*Matrix([[1, 2], [-513, -1025]])
    right_sign = atlas(pr*p2, lattice)*Matrix([[1, 0], [261, 1]])
    assert p2*q == left_sign[:, 1]/6
    w = left_sign[:, 0].row_join(right_sign)
    cut = projector(w)
    assert gram(w) == Matrix.diag(6, -4, -6)
    assert g*w == -w
    assert not any(cut*Matrix.hstack(p, q, a))
    assert pr*p3 == r3 and pr*(eye(g.rows)-f-p2-p3) == n
    assert p3.rank() == 4 and (p3-r3).rank() == 2

    effect = [kron(coordinates(left, v).T, eye(right.cols))*moduli for v in (p, q, a)]
    assert [mat.rank() for mat in effect] == [0, 2, 2]
    surviving = Matrix.vstack(*effect)
    assert surviving.rank() == 4
    for v in surviving.nullspace():
        mode = moduli*v
        boost = Matrix(right.cols, left.cols, lambda i, j, mode=mode: mode[j*right.cols+i])
        assert (right*boost).rank() == 1
        assert p2*right*boost == right*boost
        assert boost*coordinates(left, (pl-cut)*left) == Matrix.zeros(right.cols, left.cols)

    # E of the orthogonal complement is fixed at every point of the locus.
    # Therefore any nonzero frozen projection costs at least 1/12 in E.
    frozen = (eye(g.rows)-cut)*lattice
    metric = frozen.T*G*(pl-pr)*frozen
    assert lcm(*((metric[i, j]*(2 if i != j else 1)).q
                 for i in range(metric.rows) for j in range(i+1))) == 12

    # A null ray of the mutable W is integral and exchanged with its negative.
    d = (w[:, 0]-w[:, 2])/3
    assert all(x.q == 1 for x in coordinates(lattice, d))
    assert gram(d)[0] == 0 and g*d == -d
    assert (d.T*G*(pl-pr)*d)[0] == R(4, 3)
